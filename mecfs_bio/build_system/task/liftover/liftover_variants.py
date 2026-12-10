"""
Lift point variants between genome builds with a UCSC chain block table, in polars.

Positions in the variant table are 1-based (VCF convention). Chain blocks are 0-based
half-open (see ChainSegments). A variant at 1-based position pos with alleles EA and NEA
covers the 0-based source bases pos0 = pos - 1 through end0 = pos0 + span - 1, where
span = max(len(EA), len(NEA)). Using the longer allele is conservative when the table is not
yet oriented to the reference: an indel is called span_broken slightly more often than
needed, never less.

A variant maps only if pos0 and end0 fall in the same block. On a forward block the target
0-based position of source base x is tgt_start + (x - src_start). On a reverse block it is
tgt_start + (src_end - 1 - x), so the target-leftmost base of a multi-base variant comes from
its source-rightmost base, end0. Equal-length alleles (SNVs, MNPs) on a reverse block are
reverse-complemented. Indels on a reverse block are not lifted, because the VCF anchor base
cannot be reconstructed without the target sequence.

Every row gets a LiftoverStatus, the first that applies in this order:
- unsupported_chrom: the source chromosome is not 1-22 or X (23);
- unmapped: pos0 is in no block;
- span_broken: end0 is in no block, or in a different block from pos0;
- cross_chrom: the target is a non-primary contig, or another chromosome unless
  allow_cross_chrom is set;
- reverse_strand_indel: an indel on a reverse block;
- target_collision: another row of the same call lifts to the same target (CHR, POS, EA, NEA),
  the key GenomeReferenceHarmonizationTask requires to be unique. Every row of such a group
  gets this status. Distinct source variants can collide because chain blocks are disjoint on
  the source but not on the target;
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
    CHAIN_REVERSE_COL,
    CHAIN_SRC_CHROM_COL,
    CHAIN_SRC_END_COL,
    CHAIN_SRC_START_COL,
    CHAIN_TGT_CHROM_COL,
    CHAIN_TGT_START_COL,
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
_TGT_CHROM = "_liftover_tgt_chrom"
_TGT_POS = "_liftover_tgt_pos"
_COMPLEMENT = "_liftover_complement"
_OUT_EA = "_liftover_out_ea"
_OUT_NEA = "_liftover_out_nea"
_ACGT = "^[ACGT]+$"


@frozen(slots=True)
class LiftoverColumns:
    """Names of the chromosome, 1-based position, effect allele and non-effect allele columns."""

    chrom: str = GWASLAB_CHROM_COL
    pos: str = GWASLAB_POS_COL
    ea: str = GWASLAB_EFFECT_ALLELE_COL
    nea: str = GWASLAB_NON_EFFECT_ALLELE_COL


@frozen(slots=True)
class LiftoverOptions:
    """
    keep_failed: emit every row with its LIFTOVER_STATUS, rather than only mapped rows.
    allow_cross_chrom: lift rows whose target is another primary chromosome (1-22, X).
        Rows whose target is a non-primary contig stay cross_chrom.
    min_mapped_fraction: LiftoverTask fails if fewer than this fraction of rows map. A low
        fraction usually means a wrong chain direction or source build.
    """

    keep_failed: bool = False
    allow_cross_chrom: bool = False
    min_mapped_fraction: float = 0.99

    def __attrs_post_init__(self) -> None:
        assert 0 < self.min_mapped_fraction <= 1, (
            f"min_mapped_fraction must be in (0, 1], got {self.min_mapped_fraction}"
        )


def assert_liftover_input_schema(schema: pl.Schema, columns: LiftoverColumns) -> None:
    """The four variant columns are present, chrom and pos are integers, the alleles are
    strings (String, or Categorical as in gwaslab dumps), and the table has not been lifted
    already (no liftover output columns)."""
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
    Every input row, in input order, with all input columns plus LIFTOVER_SRC_CHROM,
    LIFTOVER_SRC_POS (the input chrom and pos), LIFTOVER_REVERSE and LIFTOVER_STATUS.
    Chrom and pos hold target coordinates for mapped rows and are null otherwise. Allele
    columns are returned as String. Rows may arrive in any order: the lookups sort internally
    and the input order is restored.
    """
    assert_liftover_input_schema(variants.schema, columns)
    variants = variants.with_columns(pl.col(columns.ea, columns.nea).cast(pl.String))
    _assert_variant_values(variants, columns)
    # Nested so that each narrow intermediate is released once the next is built.
    targets = _with_status_and_target(
        _locate_blocks(_source_keys(variants, columns), segments), options
    )
    with_alleles = _with_target_alleles(variants.hstack(targets.get_columns()), columns)
    del targets
    return _to_output(_mark_target_collisions(with_alleles, columns), variants, columns)


def drop_failed_unless_kept(
    lifted: pl.DataFrame, options: LiftoverOptions
) -> pl.DataFrame:
    """Unless keep_failed, keep only mapped rows and drop the status column."""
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
    """Lift an in-memory variant table; see the module docstring for statuses and arithmetic."""
    return drop_failed_unless_kept(
        lift_with_status(variants, segments, columns, options), options
    )


def mark_target_collisions(
    lifted: pl.DataFrame, columns: LiftoverColumns
) -> pl.DataFrame:
    """
    Re-check target collisions on rows produced by lift_with_status, possibly from several
    calls (as LiftoverTask combines rows lifted onto a chromosome from other chromosomes).

    Mapped rows sharing their target (CHR, POS, EA, NEA) with another mapped row become
    target_collision with null target coordinates. Their complemented alleles are
    complemented back, so they carry the input alleles, uppercased.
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
        .then(pl.lit("target_collision", dtype=LIFTOVER_STATUS_DTYPE))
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
    """Narrow frame, in input order: row index, chromosome, 0-based first and last source base
    of each variant, and whether its alleles have equal length."""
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
    """Per row of keys, in keys order: index of the block containing the 0-based position, or
    null.

    join_asof needs both sides sorted by the join key, so both are sorted here. Blocks are
    disjoint on the source, so the last block starting at or before the position is the only
    candidate; it contains the position iff the position is before its end.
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
    """keys plus the start and end blocks and the start block's attributes, in keys order."""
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
            CHAIN_TGT_CHROM_COL,
            CHAIN_TGT_START_COL,
            CHAIN_REVERSE_COL,
        ),
        on=_START_BLOCK,
        how="left",
        maintain_order="left",
    )


def _with_status_and_target(
    located: pl.DataFrame, options: LiftoverOptions
) -> pl.DataFrame:
    """Narrow frame, in input order: status before collision checks, target chromosome and
    1-based position (null unless mapped), whether the block is reverse, and whether the
    alleles are to be reverse-complemented (mapped rows on a reverse block)."""
    reverse = pl.col(CHAIN_REVERSE_COL)
    other_chrom = pl.col(CHAIN_TGT_CHROM_COL) != pl.col(_CHROM)
    cross_chrom = pl.col(CHAIN_TGT_CHROM_COL).is_null() | (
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
    tgt0 = (
        pl.when(reverse)
        .then(
            pl.col(CHAIN_TGT_START_COL)
            + (pl.col(CHAIN_SRC_END_COL) - 1 - pl.col(_END0))
        )
        .otherwise(
            pl.col(CHAIN_TGT_START_COL) + (pl.col(_POS0) - pl.col(CHAIN_SRC_START_COL))
        )
    )
    mapped = pl.col(LIFTOVER_STATUS_COL) == "mapped"
    return located.with_columns(status.alias(LIFTOVER_STATUS_COL)).select(
        LIFTOVER_STATUS_COL,
        pl.when(mapped).then(pl.col(CHAIN_TGT_CHROM_COL)).alias(_TGT_CHROM),
        pl.when(mapped).then(tgt0 + 1).alias(_TGT_POS),
        reverse.alias(LIFTOVER_REVERSE_COL),
        (mapped & reverse).fill_null(False).alias(_COMPLEMENT),
    )


def _with_target_alleles(frame: pl.DataFrame, columns: LiftoverColumns) -> pl.DataFrame:
    """Add the target alleles: the input alleles, except uppercased and reverse-complemented
    on rows marked _COMPLEMENT.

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


def _mark_target_collisions(
    frame: pl.DataFrame, columns: LiftoverColumns
) -> pl.DataFrame:
    """Mapped rows sharing their target (CHR, POS, EA, NEA) with another mapped row become
    target_collision, with null target coordinates and their input alleles.

    Candidates are first found on the integer target coordinates alone; the allele strings
    are compared only for those few rows.
    """
    # One integer per target position (positions are below 2**32), cheaper to hash than a
    # struct of chromosome and position.
    packed_position = pl.col(_TGT_CHROM) * 2**32 + pl.col(_TGT_POS)
    same_position = (
        pl.col(LIFTOVER_STATUS_COL) == "mapped"
    ) & packed_position.is_duplicated()
    candidates = frame.select(same_position.arg_true()).to_series()
    key = [_TGT_CHROM, _TGT_POS, _OUT_EA, _OUT_NEA]
    rows = (
        frame.select(pl.col(key).gather(candidates), candidates.alias(_ROW))
        .filter(pl.struct(key).is_duplicated())
        .get_column(_ROW)
    )
    if rows.len() == 0:
        return frame
    collision = pl.repeat(
        "target_collision", rows.len(), dtype=LIFTOVER_STATUS_DTYPE, eager=True
    )
    return frame.with_columns(
        frame[LIFTOVER_STATUS_COL].clone().scatter(rows, collision),
        frame[_TGT_CHROM].clone().scatter(rows, None),
        frame[_TGT_POS].clone().scatter(rows, None),
        frame[_OUT_EA].clone().scatter(rows, frame[columns.ea].gather(rows)),
        frame[_OUT_NEA].clone().scatter(rows, frame[columns.nea].gather(rows)),
    )


def _to_output(
    frame: pl.DataFrame, variants: pl.DataFrame, columns: LiftoverColumns
) -> pl.DataFrame:
    key_columns = {columns.chrom, columns.pos, columns.ea, columns.nea}
    return frame.select(
        *[pl.col(name) for name in variants.columns if name not in key_columns],
        pl.col(_TGT_CHROM).cast(variants.schema[columns.chrom]).alias(columns.chrom),
        pl.col(_TGT_POS).cast(variants.schema[columns.pos]).alias(columns.pos),
        pl.col(_OUT_EA).alias(columns.ea),
        pl.col(_OUT_NEA).alias(columns.nea),
        pl.col(columns.chrom).alias(LIFTOVER_SRC_CHROM_COL),
        pl.col(columns.pos).alias(LIFTOVER_SRC_POS_COL),
        pl.col(LIFTOVER_REVERSE_COL),
        pl.col(LIFTOVER_STATUS_COL),
    ).select(*variants.columns, *LIFTOVER_ADDED_COLUMNS)
