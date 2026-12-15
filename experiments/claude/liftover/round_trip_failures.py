"""
Explain the rows of the DecodeME hg38 -> hg19 liftover that do not return to their original
hg38 position when lifted back with hg19ToHg38.

Reads the validation asset written by validate_polars_liftover.py and the two cached block
tables. For each failing row, reports the status of the return lift and whether the hg19
position is covered by more than one hg38ToHg19 block on the destination, which is where that
chain file is not injective.

Run:
    pixi r python experiments/claude/liftover/round_trip_failures.py 2>&1 | tee experiments/claude/logs/round_trip_failures.log
"""

import polars as pl
from attrs import frozen
from validate_polars_liftover import POLARS_LIFTOVER_TO_37

from mecfs_bio.analysis.runner.default_runner import DEFAULT_RUNNER
from mecfs_bio.assets.reference_data.liftover_chains.processed.hg19_to_hg38_chain_segments import (
    HG19_TO_HG38_CHAIN_SEGMENTS,
)
from mecfs_bio.assets.reference_data.liftover_chains.processed.hg38_to_hg19_chain_segments import (
    HG38_TO_HG19_CHAIN_SEGMENTS,
)
from mecfs_bio.build_system.task.liftover.chain_parsing import load_chain_segments
from mecfs_bio.build_system.task.liftover.liftover_variants import (
    LiftoverColumns,
    LiftoverOptions,
    lift_with_status,
)
from mecfs_bio.constants.gwaslab_constants import (
    GWASLAB_CHROM_COL,
    GWASLAB_EFFECT_ALLELE_COL,
    GWASLAB_NON_EFFECT_ALLELE_COL,
    GWASLAB_POS_COL,
    GWASLAB_SNPID_COL,
)
from mecfs_bio.constants.liftover_constants import (
    CHAIN_DST_CHROM_COL,
    CHAIN_DST_START_COL,
    CHAIN_SRC_END_COL,
    CHAIN_SRC_START_COL,
    LIFTOVER_SRC_CHROM_COL,
    LIFTOVER_SRC_POS_COL,
    LIFTOVER_STATUS_COL,
)


def destination_intervals(blocks: pl.DataFrame) -> pl.DataFrame:
    """The destination interval [d0, d1) of each block, with its destination chromosome."""
    return blocks.filter(pl.col(CHAIN_DST_CHROM_COL).is_not_null()).select(
        pl.col(CHAIN_DST_CHROM_COL).alias(GWASLAB_CHROM_COL),
        pl.col(CHAIN_DST_START_COL).alias("d0"),
        (
            pl.col(CHAIN_DST_START_COL)
            + pl.col(CHAIN_SRC_END_COL)
            - pl.col(CHAIN_SRC_START_COL)
        ).alias("d1"),
    )


def destination_coverage(points: pl.DataFrame, intervals: pl.DataFrame) -> pl.Series:
    """
    Count, for each (CHR, POS) row of points, the blocks whose destination interval contains
    the 0-based position POS - 1. A count above one means several source bases map there.
    Meant for a few thousand points: it joins each point to every block on its chromosome.
    """
    counted = (
        points.select(GWASLAB_CHROM_COL, GWASLAB_POS_COL)
        .with_row_index("i")
        .join(intervals, on=GWASLAB_CHROM_COL, how="inner")
        .filter(
            (pl.col("d0") <= pl.col(GWASLAB_POS_COL) - 1)
            & (pl.col(GWASLAB_POS_COL) - 1 < pl.col("d1"))
        )
        .group_by("i")
        .len()
    )
    return (
        pl.DataFrame({"i": range(points.height)}, schema={"i": pl.UInt32})
        .join(counted, on="i", how="left")["len"]
        .fill_null(0)
    )


@frozen(slots=True)
class DestinationCoverage:
    """Destination bases covered by at least one block, and by more than one block."""

    covered: int
    multiple: int


def multiply_covered_bases(intervals: pl.DataFrame) -> DestinationCoverage:
    """
    Sweep the destination intervals and return the number of destination bases covered by at
    least one block and by more than one block.
    """
    events = pl.concat(
        [
            intervals.select(
                GWASLAB_CHROM_COL, pl.col("d0").alias("x"), pl.lit(1).alias("step")
            ),
            intervals.select(
                GWASLAB_CHROM_COL, pl.col("d1").alias("x"), pl.lit(-1).alias("step")
            ),
        ]
    )
    swept = (
        events.group_by(GWASLAB_CHROM_COL, "x")
        .agg(pl.col("step").sum())
        .sort(GWASLAB_CHROM_COL, "x")
        .with_columns(
            pl.col("step").cum_sum().over(GWASLAB_CHROM_COL).alias("depth"),
            (pl.col("x").shift(-1).over(GWASLAB_CHROM_COL) - pl.col("x")).alias(
                "width"
            ),
        )
        .drop_nulls("width")
    )
    covered = swept.filter(pl.col("depth") >= 1)["width"].sum()
    multiple = swept.filter(pl.col("depth") > 1)["width"].sum()
    return DestinationCoverage(covered=int(covered), multiple=int(multiple))


def main() -> None:
    tasks = [
        POLARS_LIFTOVER_TO_37,
        HG19_TO_HG38_CHAIN_SEGMENTS,
        HG38_TO_HG19_CHAIN_SEGMENTS,
    ]
    assets = DEFAULT_RUNNER.run(targets=tasks)
    lifted = pl.read_parquet(assets[POLARS_LIFTOVER_TO_37.asset_id].path)
    back_segments = load_chain_segments(
        assets[HG19_TO_HG38_CHAIN_SEGMENTS.asset_id].path
    )
    forward_blocks = load_chain_segments(
        assets[HG38_TO_HG19_CHAIN_SEGMENTS.asset_id].path
    ).blocks
    mapped = lifted.filter(pl.col(LIFTOVER_STATUS_COL) == "mapped").select(
        GWASLAB_SNPID_COL,
        GWASLAB_CHROM_COL,
        GWASLAB_POS_COL,
        GWASLAB_EFFECT_ALLELE_COL,
        GWASLAB_NON_EFFECT_ALLELE_COL,
        pl.col(LIFTOVER_SRC_CHROM_COL).alias("orig_chrom"),
        pl.col(LIFTOVER_SRC_POS_COL).alias("orig_pos"),
    )
    intervals = destination_intervals(forward_blocks)
    coverage = multiply_covered_bases(intervals)
    covered, multiple = coverage.covered, coverage.multiple
    print(
        f"hg38ToHg19 destination (hg19, primary chromosomes): {covered} bases covered, "
        f"{multiple} covered by more than one block ({multiple / covered:.5%})"
    )
    back = lift_with_status(
        mapped,
        back_segments,
        LiftoverColumns(),
        LiftoverOptions(keep_failed=True, allow_cross_chrom=True),
    )
    status = pl.col(LIFTOVER_STATUS_COL).cast(pl.String)
    returned = (
        (status == "mapped")
        & (pl.col(GWASLAB_CHROM_COL) == pl.col("orig_chrom"))
        & (pl.col(GWASLAB_POS_COL) == pl.col("orig_pos"))
    )
    failing = back.filter(~returned)
    failing = failing.with_columns(
        destination_coverage(failing, intervals).alias("hg19_coverage")
    ).with_columns(
        pl.when(status != "mapped")
        .then(pl.lit("no return: ") + status)
        .when(pl.col(GWASLAB_CHROM_COL) != pl.col("orig_chrom"))
        .then(pl.lit("returns to another chromosome"))
        .otherwise(pl.lit("returns elsewhere on the same chromosome"))
        .alias("outcome"),
        (pl.col("hg19_coverage") > 1).alias("hg38ToHg19_not_injective_here"),
        (pl.col(GWASLAB_POS_COL) - pl.col("orig_pos")).abs().alias("distance"),
    )
    print(f"mapped rows lifted back: {mapped.height}; not returning: {failing.height}")
    with pl.Config(tbl_rows=30, fmt_str_lengths=60):
        print(
            failing.group_by("outcome", "hg38ToHg19_not_injective_here")
            .len()
            .sort("outcome", "hg38ToHg19_not_injective_here")
        )
        same_chrom = failing.filter(
            pl.col("outcome") == "returns elsewhere on the same chromosome"
        )
        print("distance of same-chromosome returns (bp):")
        print(same_chrom["distance"].describe())
        print(
            same_chrom.group_by("orig_chrom").len().sort("len", descending=True).head(8)
        )


if __name__ == "__main__":
    main()
