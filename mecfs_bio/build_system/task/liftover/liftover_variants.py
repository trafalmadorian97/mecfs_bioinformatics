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
- mapped.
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
_TGT0 = "_liftover_tgt0"
_UPPER_EA = "_liftover_upper_ea"
_UPPER_NEA = "_liftover_upper_nea"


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
    """The four variant columns are present, chrom and pos are integers, and the table has
    not been lifted already (no liftover output columns)."""
    for name in (columns.chrom, columns.pos, columns.ea, columns.nea):
        assert name in schema, f"liftover input lacks column {name}: {schema.names()}"
    for name in (columns.chrom, columns.pos):
        assert schema[name].is_integer(), (
            f"liftover input column {name} must be integer-coded (chromosomes 1-22, X = 23), "
            f"got {schema[name]}"
        )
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
    Chrom and pos hold target coordinates for mapped rows and are null otherwise. Rows may
    arrive in any order: the lookups sort internally and the input order is restored.
    """
    assert_liftover_input_schema(variants.schema, columns)
    _assert_variant_values(variants, columns)
    located = _locate_blocks(_with_source_coordinates(variants, columns), segments)
    with_status = _with_status(located, columns, options)
    _assert_complementable(with_status, columns)
    return _to_output(with_status, variants, columns)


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


def _with_source_coordinates(
    variants: pl.DataFrame, columns: LiftoverColumns
) -> pl.DataFrame:
    span = pl.max_horizontal(
        pl.col(columns.ea).str.len_chars(), pl.col(columns.nea).str.len_chars()
    )
    pos0 = pl.col(columns.pos).cast(pl.Int64) - 1
    return variants.with_row_index(_ROW).with_columns(
        pl.col(columns.chrom).cast(pl.Int64).alias(_CHROM),
        pos0.alias(_POS0),
        (pos0 + span - 1).alias(_END0),
        (
            pl.col(columns.ea).str.len_chars() == pl.col(columns.nea).str.len_chars()
        ).alias(_EQUAL_LENGTH),
    )


def _block_lookup(
    variants: pl.DataFrame, blocks: pl.DataFrame, position: str, out: str
) -> pl.DataFrame:
    """Add column out: index of the block containing 0-based position, or null.

    join_asof needs both sides sorted by the join key, so both are sorted here. Blocks are
    disjoint on the source, so the last block starting at or before the position is the only
    candidate; it contains the position iff the position is before its end.
    """
    matched = (
        variants.select(_ROW, _CHROM, position)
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
        .select(
            _ROW,
            pl.when(pl.col(position) < pl.col(CHAIN_SRC_END_COL))
            .then(pl.col(_BLOCK))
            .alias(out),
        )
    )
    return variants.join(matched, on=_ROW, how="left")


def _locate_blocks(variants: pl.DataFrame, segments: ChainSegments) -> pl.DataFrame:
    blocks = segments.blocks.with_row_index(_BLOCK)
    with_start = _block_lookup(variants, blocks, _POS0, _START_BLOCK)
    with_end = _block_lookup(with_start, blocks, _END0, _END_BLOCK)
    return with_end.join(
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
    ).sort(_ROW)


def _with_status(
    located: pl.DataFrame, columns: LiftoverColumns, options: LiftoverOptions
) -> pl.DataFrame:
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
    return located.with_columns(
        status.alias(LIFTOVER_STATUS_COL),
        tgt0.alias(_TGT0),
        pl.col(columns.ea).str.to_uppercase().alias(_UPPER_EA),
        pl.col(columns.nea).str.to_uppercase().alias(_UPPER_NEA),
    )


def _complemented_rows() -> pl.Expr:
    return (pl.col(LIFTOVER_STATUS_COL) == "mapped") & pl.col(CHAIN_REVERSE_COL)


def _assert_complementable(with_status: pl.DataFrame, columns: LiftoverColumns) -> None:
    acgt = "^[ACGT]+$"
    bad = with_status.filter(
        _complemented_rows()
        & ~(
            pl.col(_UPPER_EA).str.contains(acgt) & pl.col(_UPPER_NEA).str.contains(acgt)
        )
    )
    assert bad.height == 0, (
        f"{bad.height} variants on reverse-strand blocks have alleles that are not "
        f"[ACGT]+ and cannot be complemented:\n"
        f"{bad.select(columns.chrom, columns.pos, columns.ea, columns.nea).head()}"
    )


def _to_output(
    with_status: pl.DataFrame, variants: pl.DataFrame, columns: LiftoverColumns
) -> pl.DataFrame:
    mapped = pl.col(LIFTOVER_STATUS_COL) == "mapped"
    complement = _complemented_rows()
    key_columns = {columns.chrom, columns.pos, columns.ea, columns.nea}
    return with_status.select(
        *[pl.col(name) for name in variants.columns if name not in key_columns],
        pl.when(mapped)
        .then(pl.col(CHAIN_TGT_CHROM_COL))
        .cast(variants.schema[columns.chrom])
        .alias(columns.chrom),
        pl.when(mapped)
        .then(pl.col(_TGT0) + 1)
        .cast(variants.schema[columns.pos])
        .alias(columns.pos),
        pl.when(complement)
        .then(reverse_complement_expr(_UPPER_EA))
        .otherwise(pl.col(columns.ea))
        .alias(columns.ea),
        pl.when(complement)
        .then(reverse_complement_expr(_UPPER_NEA))
        .otherwise(pl.col(columns.nea))
        .alias(columns.nea),
        pl.col(_CHROM)
        .cast(variants.schema[columns.chrom])
        .alias(LIFTOVER_SRC_CHROM_COL),
        pl.col(columns.pos).alias(LIFTOVER_SRC_POS_COL),
        pl.col(CHAIN_REVERSE_COL).alias(LIFTOVER_REVERSE_COL),
        pl.col(LIFTOVER_STATUS_COL),
    ).select(*variants.columns, *LIFTOVER_ADDED_COLUMNS)
