"""
Lift point variants between genome builds with a UCSC chain block table, in polars.

Positions in the variant table are 1-based (VCF convention). Chain blocks are 0-based
half-open (see ChainSegments). A variant at 1-based position pos with alleles EA and NEA
covers the 0-based source bases pos0 = pos - 1 through end0 = pos0 + span - 1, where
span = max(len(EA), len(NEA)). Using the longer allele is conservative when the table is not
yet oriented to the reference: an indel is called span_broken slightly more often than
needed, never less.

A variant maps only if pos0 and end0 fall in the same block. On a forward block the destination
0-based position of source base x is dst_start + (x - src_start). On a reverse block it is
dst_start + (src_end - 1 - x), so the destination-leftmost base of a multi-base variant comes from
its source-rightmost base, end0. Equal-length alleles (SNVs, MNPs) on a reverse block are
reverse-complemented. Indels on a reverse block are not lifted, because the VCF anchor base
cannot be reconstructed without the destination sequence.

Every row gets a LiftoverStatus, the first that applies in this order:
- unsupported_chrom: the source chromosome is not 1-22 or X (23);
- unmapped: pos0 is in no block;
- span_broken: end0 is in no block, or in a different block from pos0;
- cross_chrom: the destination is a non-primary contig, or another chromosome unless
  allow_cross_chrom is set;
- reverse_strand_indel: an indel on a reverse block;
- destination_collision: another row of the same call lifts to the same destination (CHR, POS, EA, NEA),
  the key GenomeReferenceHarmonizationTask requires to be unique. Every row of such a group
  gets this status. Distinct source variants can collide because chain blocks are disjoint on
  the source but not on the destination;
- mapped.

The block lookups and status run on a narrow frame of integer keys; the wide input columns are
reused, not copied, so memory is a small multiple of the key columns plus the new columns.
"""

from typing import get_args

import polars as pl
from attrs import frozen

from mecfs_bio.build_system.task.genome_reference_harmonization.allele_classes import (
    reverse_complement_expr,
)
from mecfs_bio.build_system.task.liftover.chain_parsing import ChainSegments
from mecfs_bio.constants.gwaslab_constants import (
    GWASLAB_CHROM_COL,
    GWASLAB_EFFECT_ALLELE_COL,
    GWASLAB_NON_EFFECT_ALLELE_COL,
    GWASLAB_POS_COL,
)
from mecfs_bio.constants.liftover_constants import (
    CHAIN_DST_CHROM_COL,
    CHAIN_DST_START_COL,
    CHAIN_REVERSE_COL,
    CHAIN_SRC_CHROM_COL,
    CHAIN_SRC_END_COL,
    CHAIN_SRC_START_COL,
    LIFTOVER_REVERSE_COL,
    LIFTOVER_SRC_CHROM_COL,
    LIFTOVER_SRC_POS_COL,
    LIFTOVER_STATUS_COL,
    SUPPORTED_LIFTOVER_CHROMS,
    LiftoverStatus,
)

LIFTOVER_STATUS_DTYPE = pl.Enum(get_args(LiftoverStatus))
LIFTOVER_ADDED_COLUMNS = (
    LIFTOVER_SRC_CHROM_COL,
    LIFTOVER_SRC_POS_COL,
    LIFTOVER_REVERSE_COL,
    LIFTOVER_STATUS_COL,
)

_ROW = "_liftover_row"
_CHROM = "_liftover_chrom"
_POS0 = "_liftover_pos0"
_END0 = "_liftover_end0"
_BLOCK = "_liftover_block"
_START_BLOCK = "_liftover_start_block"
_END_BLOCK = "_liftover_end_block"
_EQUAL_LENGTH = "_liftover_equal_length"
_DST_CHROM = "_liftover_dst_chrom"
_DST_POS = "_liftover_dst_pos"
_COMPLEMENT = "_liftover_complement"
_OUT_EA = "_liftover_out_ea"
_OUT_NEA = "_liftover_out_nea"
_ACGT = "^[ACGT]+$"


@frozen(slots=True)
class LiftoverColumns:
    """
    Names of the variant table's columns that hold the chromosome, the 1-based position, the
    effect allele and the non-effect allele.
    """

    chrom: str = GWASLAB_CHROM_COL
    pos: str = GWASLAB_POS_COL
    ea: str = GWASLAB_EFFECT_ALLELE_COL
    nea: str = GWASLAB_NON_EFFECT_ALLELE_COL


@frozen(slots=True)
class LiftoverOptions:
    """
    Options that control which rows a liftover keeps.

    keep_failed: If true, every row is emitted together with its LIFTOVER_STATUS. If false,
        only mapped rows are emitted.
    allow_cross_chrom: If true, rows whose destination is another primary chromosome (1-22, X) are
        lifted. Rows whose destination is a non-primary contig are always marked cross_chrom.
    min_mapped_fraction: LiftoverTask fails if fewer than this fraction of rows map. A low
        fraction usually means that the chain direction or the source build is wrong.
    """

    keep_failed: bool = False
    allow_cross_chrom: bool = False
    min_mapped_fraction: float = 0.99

    def __attrs_post_init__(self) -> None:
        assert 0 < self.min_mapped_fraction <= 1, (
            f"min_mapped_fraction must be in (0, 1], got {self.min_mapped_fraction}"
        )


def assert_liftover_input_schema(schema: pl.Schema, columns: LiftoverColumns) -> None:
    """
    Assert that a variant table with this schema can be lifted. The following must hold:
    - the chromosome, position and two allele columns are present;
    - the chromosome and position columns are integers;
    - the allele columns hold strings (String, or Categorical as in gwaslab dumps);
    - the table has not been lifted already, so it has none of the liftover output columns.
    """
    for name in (columns.chrom, columns.pos, columns.ea, columns.nea):
        assert name in schema, f"liftover input lacks column {name}: {schema.names()}"
    for name in (columns.chrom, columns.pos):
        assert schema[name].is_integer(), (
            f"liftover input column {name} must be integer-coded (chromosomes 1-22, X = 23), "
            f"got {schema[name]}"
        )
    for name in (columns.ea, columns.nea):
        assert schema[name] in (pl.String, pl.Categorical) or isinstance(
            schema[name], pl.Enum
        ), f"liftover input allele column {name} must be strings, got {schema[name]}"
    already = [name for name in LIFTOVER_ADDED_COLUMNS if name in schema]
    assert not already, (
        f"liftover input already has liftover columns {already}; lifting again would "
        "overwrite the original source coordinates"
    )


def lift_with_status(
    variants: pl.DataFrame,
    segments: ChainSegments,
    columns: LiftoverColumns,
    options: LiftoverOptions,
) -> pl.DataFrame:
    """
    Lift every row of variants and record why each row that does not map fails.

    The result has one row per input row, in input order. It has all the input columns, plus:
    - LIFTOVER_SRC_CHROM and LIFTOVER_SRC_POS, the input chromosome and position;
    - LIFTOVER_REVERSE, whether the row's chain block is on the reverse strand;
    - LIFTOVER_STATUS, the row's LiftoverStatus.
    The chromosome and position columns hold the destination coordinates for mapped rows and are
    null for all other rows. The allele columns are returned as String.

    The input rows need not be sorted. The block lookups sort internally, and the input order
    is restored afterwards.
    """
    assert_liftover_input_schema(variants.schema, columns)
    variants = variants.with_columns(pl.col(columns.ea, columns.nea).cast(pl.String))
    _assert_variant_values(variants, columns)
    # Nested so that each narrow intermediate is released once the next is built.
    destinations = _with_status_and_destination(
        _locate_blocks(_source_keys(variants, columns), segments), options
    )
    with_alleles = _with_destination_alleles(
        variants.hstack(destinations.get_columns()), columns
    )
    del destinations
    return _to_output(
        _mark_destination_collisions(with_alleles, columns), variants, columns
    )


def drop_failed_unless_kept(
    lifted: pl.DataFrame, options: LiftoverOptions
) -> pl.DataFrame:
    """
    Return lifted unchanged if keep_failed is set. Otherwise keep only the mapped rows and drop
    the status column.
    """
    if options.keep_failed:
        return lifted
    return lifted.filter(pl.col(LIFTOVER_STATUS_COL) == "mapped").drop(
        LIFTOVER_STATUS_COL
    )


def liftover_variants(
    variants: pl.DataFrame,
    segments: ChainSegments,
    columns: LiftoverColumns,
    options: LiftoverOptions,
) -> pl.DataFrame:
    """
    Lift an in-memory variant table. The module docstring describes the statuses and the
    coordinate arithmetic.
    """
    return drop_failed_unless_kept(
        lift_with_status(variants, segments, columns, options), options
    )


def mark_destination_collisions(
    lifted: pl.DataFrame, columns: LiftoverColumns
) -> pl.DataFrame:
    """
    Check again for destination collisions among rows produced by lift_with_status. The rows may
    come from several calls; LiftoverTask, for example, combines the rows lifted from a
    chromosome with the rows moved onto it from other chromosomes.

    A mapped row that shares its destination (CHR, POS, EA, NEA) with another mapped row becomes
    destination_collision, and its destination coordinates are set to null. If its alleles were
    reverse-complemented, they are complemented back, so they equal the input alleles,
    uppercased.
    """
    key = [columns.chrom, columns.pos, columns.ea, columns.nea]
    collided = (pl.col(LIFTOVER_STATUS_COL) == "mapped") & pl.struct(
        key
    ).is_duplicated()
    if not lifted.select(collided.any()).item():
        return lifted
    restore = collided & pl.col(LIFTOVER_REVERSE_COL)
    return lifted.with_columns(
        pl.when(collided)
        .then(pl.lit("destination_collision", dtype=LIFTOVER_STATUS_DTYPE))
        .otherwise(pl.col(LIFTOVER_STATUS_COL))
        .alias(LIFTOVER_STATUS_COL),
        pl.when(collided)
        .then(None)
        .otherwise(pl.col(columns.chrom))
        .alias(columns.chrom),
        pl.when(collided).then(None).otherwise(pl.col(columns.pos)).alias(columns.pos),
        pl.when(restore)
        .then(reverse_complement_expr(columns.ea))
        .otherwise(pl.col(columns.ea))
        .alias(columns.ea),
        pl.when(restore)
        .then(reverse_complement_expr(columns.nea))
        .otherwise(pl.col(columns.nea))
        .alias(columns.nea),
    )


def _assert_variant_values(variants: pl.DataFrame, columns: LiftoverColumns) -> None:
    key_columns = [columns.chrom, columns.pos, columns.ea, columns.nea]
    null_counts = variants.select(pl.col(key_columns).null_count()).row(0, named=True)
    assert not any(null_counts.values()), (
        f"liftover input has nulls in key columns: {null_counts}"
    )
    nonpositive = variants.filter(pl.col(columns.pos) < 1)
    assert nonpositive.height == 0, (
        f"{nonpositive.height} liftover input rows have 1-based position < 1:\n"
        f"{nonpositive.head()}"
    )


def _source_keys(variants: pl.DataFrame, columns: LiftoverColumns) -> pl.DataFrame:
    """
    Produce a narrow dataframe with one row per variant, in input order, and these columns:
    - the row index;
    - the source chromosome;
    - the 0-based first source base the variant covers;
    - the 0-based last source base the variant covers;
    - whether the variant's two alleles have equal length.
    """
    ea_len = pl.col(columns.ea).str.len_chars()
    nea_len = pl.col(columns.nea).str.len_chars()
    pos0 = pl.col(columns.pos).cast(pl.Int64) - 1
    return variants.select(
        pl.int_range(pl.len(), dtype=pl.UInt32).alias(_ROW),
        pl.col(columns.chrom).cast(pl.Int64).alias(_CHROM),
        pos0.alias(_POS0),
        (pos0 + pl.max_horizontal(ea_len, nea_len) - 1).alias(_END0),
        (ea_len == nea_len).alias(_EQUAL_LENGTH),
    )


def _block_lookup(keys: pl.DataFrame, blocks: pl.DataFrame, position: str) -> pl.Series:
    """
    Find, for each row of keys, the index of the block that contains the row's 0-based
    position, read from the column named by position. The result is a series in keys order,
    null where no block contains the position.

    join_asof needs both sides sorted by the join key, so both are sorted here. The blocks are
    disjoint on the source, so the last block starting at or before the position is the only
    candidate. That block contains the position if and only if the position is before its end.
    """
    matched = (
        keys.select(_ROW, _CHROM, position)
        .sort(position)
        .join_asof(
            blocks.select(
                pl.col(CHAIN_SRC_CHROM_COL).alias(_CHROM),
                CHAIN_SRC_START_COL,
                CHAIN_SRC_END_COL,
                _BLOCK,
            ).sort(CHAIN_SRC_START_COL),
            left_on=position,
            right_on=CHAIN_SRC_START_COL,
            by=_CHROM,
            strategy="backward",
            check_sortedness=False,
        )
        .sort(_ROW)
    )
    assert matched.height == keys.height
    return matched.select(
        pl.when(pl.col(position) < pl.col(CHAIN_SRC_END_COL)).then(pl.col(_BLOCK))
    ).to_series()


def _locate_blocks(keys: pl.DataFrame, segments: ChainSegments) -> pl.DataFrame:
    """
    Add to keys the index of the block containing each variant's first base, the index of the
    block containing its last base, and the source start, source end, destination chromosome,
    destination start and strand of the first base's block. Rows keep their order in keys.
    """
    blocks = segments.blocks.with_row_index(_BLOCK)
    with_blocks = keys.with_columns(
        _block_lookup(keys, blocks, _POS0).alias(_START_BLOCK),
        _block_lookup(keys, blocks, _END0).alias(_END_BLOCK),
    )
    return with_blocks.join(
        blocks.select(
            pl.col(_BLOCK).alias(_START_BLOCK),
            CHAIN_SRC_START_COL,
            CHAIN_SRC_END_COL,
            CHAIN_DST_CHROM_COL,
            CHAIN_DST_START_COL,
            CHAIN_REVERSE_COL,
        ),
        on=_START_BLOCK,
        how="left",
        maintain_order="left",
    )


def _with_status_and_destination(
    located: pl.DataFrame, options: LiftoverOptions
) -> pl.DataFrame:
    """
    Produce a narrow dataframe with one row per variant, in input order, and these columns:
    - the status, before destination collisions are checked;
    - the destination chromosome, null unless the row is mapped;
    - the 1-based destination position, null unless the row is mapped;
    - whether the row's block is on the reverse strand;
    - whether the alleles are to be reverse-complemented, which holds for mapped rows on a
      reverse block.
    """
    reverse = pl.col(CHAIN_REVERSE_COL)
    other_chrom = pl.col(CHAIN_DST_CHROM_COL) != pl.col(_CHROM)
    cross_chrom = pl.col(CHAIN_DST_CHROM_COL).is_null() | (
        other_chrom & pl.lit(not options.allow_cross_chrom)
    )
    status = (
        pl.when(~pl.col(_CHROM).is_in(sorted(SUPPORTED_LIFTOVER_CHROMS)))
        .then(pl.lit("unsupported_chrom"))
        .when(pl.col(_START_BLOCK).is_null())
        .then(pl.lit("unmapped"))
        .when(
            pl.col(_END_BLOCK).is_null() | (pl.col(_END_BLOCK) != pl.col(_START_BLOCK))
        )
        .then(pl.lit("span_broken"))
        .when(cross_chrom)
        .then(pl.lit("cross_chrom"))
        .when(reverse & ~pl.col(_EQUAL_LENGTH))
        .then(pl.lit("reverse_strand_indel"))
        .otherwise(pl.lit("mapped"))
        .cast(LIFTOVER_STATUS_DTYPE)
    )
    dst0 = (
        pl.when(reverse)
        .then(
            pl.col(CHAIN_DST_START_COL)
            + (pl.col(CHAIN_SRC_END_COL) - 1 - pl.col(_END0))
        )
        .otherwise(
            pl.col(CHAIN_DST_START_COL) + (pl.col(_POS0) - pl.col(CHAIN_SRC_START_COL))
        )
    )
    mapped = pl.col(LIFTOVER_STATUS_COL) == "mapped"
    return located.with_columns(status.alias(LIFTOVER_STATUS_COL)).select(
        LIFTOVER_STATUS_COL,
        pl.when(mapped).then(pl.col(CHAIN_DST_CHROM_COL)).alias(_DST_CHROM),
        pl.when(mapped).then(dst0 + 1).alias(_DST_POS),
        reverse.alias(LIFTOVER_REVERSE_COL),
        (mapped & reverse).fill_null(False).alias(_COMPLEMENT),
    )


def _with_destination_alleles(
    frame: pl.DataFrame, columns: LiftoverColumns
) -> pl.DataFrame:
    """
    Add the destination alleles. They equal the input alleles, except on rows marked _COMPLEMENT,
    where they are uppercased and reverse-complemented.

    Only the marked rows (those on reverse blocks, a few percent) are transformed, then
    scattered into copies of the input columns; transforming every row and masking would
    materialize several full string columns.
    """
    rows = frame.select(pl.col(_COMPLEMENT).arg_true()).to_series()
    marked = frame.select(
        pl.col(columns.chrom, columns.pos, columns.ea, columns.nea).gather(rows),
        pl.col(columns.ea).gather(rows).str.to_uppercase().alias(_OUT_EA),
        pl.col(columns.nea).gather(rows).str.to_uppercase().alias(_OUT_NEA),
    )
    _assert_complementable(marked, columns)
    complemented = marked.select(
        reverse_complement_expr(_OUT_EA), reverse_complement_expr(_OUT_NEA)
    )
    return frame.with_columns(
        frame[columns.ea].clone().scatter(rows, complemented[_OUT_EA]).alias(_OUT_EA),
        frame[columns.nea]
        .clone()
        .scatter(rows, complemented[_OUT_NEA])
        .alias(_OUT_NEA),
    )


def _assert_complementable(marked: pl.DataFrame, columns: LiftoverColumns) -> None:
    bad = marked.filter(
        ~(pl.col(_OUT_EA).str.contains(_ACGT) & pl.col(_OUT_NEA).str.contains(_ACGT))
    )
    assert bad.height == 0, (
        f"{bad.height} variants on reverse-strand blocks have alleles that are not "
        f"[ACGT]+ and cannot be complemented:\n"
        f"{bad.select(columns.chrom, columns.pos, columns.ea, columns.nea).head()}"
    )


def _mark_destination_collisions(
    frame: pl.DataFrame, columns: LiftoverColumns
) -> pl.DataFrame:
    """
    Mark destination collisions. A mapped row that shares its destination (CHR, POS, EA, NEA) with
    another mapped row becomes destination_collision; its destination coordinates are set to null and its
    alleles are reset to the input alleles.

    Candidates are first found on the integer destination coordinates alone; the allele strings
    are compared only for those few rows.
    """
    # One integer per destination position (positions are below 2**32), cheaper to hash than a
    # struct of chromosome and position.
    packed_position = pl.col(_DST_CHROM) * 2**32 + pl.col(_DST_POS)
    same_position = (
        pl.col(LIFTOVER_STATUS_COL) == "mapped"
    ) & packed_position.is_duplicated()
    candidates = frame.select(same_position.arg_true()).to_series()
    key = [_DST_CHROM, _DST_POS, _OUT_EA, _OUT_NEA]
    rows = (
        frame.select(pl.col(key).gather(candidates), candidates.alias(_ROW))
        .filter(pl.struct(key).is_duplicated())
        .get_column(_ROW)
    )
    if rows.len() == 0:
        return frame
    collision = pl.repeat(
        "destination_collision", rows.len(), dtype=LIFTOVER_STATUS_DTYPE, eager=True
    )
    return frame.with_columns(
        frame[LIFTOVER_STATUS_COL].clone().scatter(rows, collision),
        frame[_DST_CHROM].clone().scatter(rows, None),
        frame[_DST_POS].clone().scatter(rows, None),
        frame[_OUT_EA].clone().scatter(rows, frame[columns.ea].gather(rows)),
        frame[_OUT_NEA].clone().scatter(rows, frame[columns.nea].gather(rows)),
    )


def _to_output(
    frame: pl.DataFrame, variants: pl.DataFrame, columns: LiftoverColumns
) -> pl.DataFrame:
    key_columns = {columns.chrom, columns.pos, columns.ea, columns.nea}
    return frame.select(
        *[pl.col(name) for name in variants.columns if name not in key_columns],
        pl.col(_DST_CHROM).cast(variants.schema[columns.chrom]).alias(columns.chrom),
        pl.col(_DST_POS).cast(variants.schema[columns.pos]).alias(columns.pos),
        pl.col(_OUT_EA).alias(columns.ea),
        pl.col(_OUT_NEA).alias(columns.nea),
        pl.col(columns.chrom).alias(LIFTOVER_SRC_CHROM_COL),
        pl.col(columns.pos).alias(LIFTOVER_SRC_POS_COL),
        pl.col(LIFTOVER_REVERSE_COL),
        pl.col(LIFTOVER_STATUS_COL),
    ).select(*variants.columns, *LIFTOVER_ADDED_COLUMNS)
