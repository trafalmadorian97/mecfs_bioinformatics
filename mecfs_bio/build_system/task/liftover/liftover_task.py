"""
Task that lifts a GWAS table to another genome build with liftover_variants, one chromosome at
a time.

Peak memory is bounded by the largest chromosome of the input rather than the whole table:
each chromosome is filtered from the lazy scan, collected, lifted, and appended to the output
through one parquet writer.
"""

from collections.abc import Mapping, Sequence
from pathlib import Path

import polars as pl
import pyarrow
import pyarrow.parquet
import structlog
from attrs import frozen

from mecfs_bio.build_system.asset.base_asset import Asset
from mecfs_bio.build_system.asset.file_asset import FileAsset
from mecfs_bio.build_system.meta.asset_id import AssetId
from mecfs_bio.build_system.meta.filtered_gwas_data_meta import FilteredGWASDataMeta
from mecfs_bio.build_system.meta.gwas_summary_file_meta import GWASSummaryDataFileMeta
from mecfs_bio.build_system.meta.read_spec.dataframe_read_spec import (
    DataFrameParquetFormat,
    DataFrameReadSpec,
)
from mecfs_bio.build_system.rebuilder.fetch.base_fetch import Fetch
from mecfs_bio.build_system.task.base_task import Task
from mecfs_bio.build_system.task.dataframe_output import (
    open_parquet_writer,
    parquet_encoding,
)
from mecfs_bio.build_system.task.genome_reference_harmonization.genome_reference_harmonization_task import (
    scan_sumstats_as_polars,
)
from mecfs_bio.build_system.task.liftover.chain_parsing import (
    ChainSegments,
    load_chain_segments,
)
from mecfs_bio.build_system.task.liftover.chain_segments_task import (
    ChainSegmentsTask,
)
from mecfs_bio.build_system.task.liftover.liftover_variants import (
    LiftoverColumns,
    LiftoverOptions,
    assert_liftover_input_schema,
    drop_failed_unless_kept,
    lift_with_status,
)
from mecfs_bio.build_system.task.pipes.identity_pipe import IdentityPipe
from mecfs_bio.build_system.wf.base_wf import WF
from mecfs_bio.constants.liftover_constants import LIFTOVER_STATUS_COL, LiftoverStatus

LIFTED_FILENAME = "lifted.parquet"

logger = structlog.get_logger()


@frozen(slots=True)
class LiftoverStatusCounts:
    """Number of input rows per LiftoverStatus, accumulated over chromosomes."""

    counts: Mapping[LiftoverStatus, int]

    def add(self, more: Mapping[LiftoverStatus, int]) -> "LiftoverStatusCounts":
        merged = dict(self.counts)
        for status, count in more.items():
            merged[status] = merged.get(status, 0) + count
        return LiftoverStatusCounts(counts=merged)

    @property
    def total(self) -> int:
        return sum(self.counts.values())

    @property
    def mapped(self) -> int:
        return self.counts.get("mapped", 0)


@frozen(slots=True)
class ChromosomeLiftover:
    """The rows of one chromosome to write, and its status counts over all its input rows."""

    kept: pl.DataFrame
    counts: Mapping[LiftoverStatus, int]


@frozen(slots=True)
class LiftoverTask(Task):
    """
    Lifts the table of source_task from chain_task.source_build to chain_task.target_build.
    The output keeps every input column and adds the source coordinates; see liftover_variants
    for the per-row statuses. Fails if fewer than options.min_mapped_fraction of the input
    rows map.
    """

    meta: FilteredGWASDataMeta
    source_task: Task
    chain_task: ChainSegmentsTask
    columns: LiftoverColumns
    options: LiftoverOptions

    @property
    def deps(self) -> list[Task]:
        return [self.source_task, self.chain_task]

    def execute(self, scratch_dir: Path, fetch: Fetch, wf: WF) -> Asset:
        source = scan_sumstats_as_polars(
            fetch(self.source_task.asset_id), self.source_task.meta, IdentityPipe()
        )
        assert_liftover_input_schema(source.collect_schema(), self.columns)
        segments = _load_segments(fetch, self.chain_task)
        chromosomes = _chromosomes_present(source, self.columns)
        out_path = scratch_dir / LIFTED_FILENAME
        counts = _lift_chromosomes_to_parquet(
            source, chromosomes, segments, self.columns, self.options, out_path
        )
        logger.info("liftover status counts", counts=dict(counts.counts))
        _assert_mapped_fraction(counts, self.options)
        return FileAsset(out_path)

    @classmethod
    def create(
        cls,
        asset_id: str,
        source_task: Task,
        chain_task: ChainSegmentsTask,
        columns: LiftoverColumns = LiftoverColumns(),
        options: LiftoverOptions = LiftoverOptions(),
    ) -> "LiftoverTask":
        """Build the Task; trait and project come from the source meta, and the output build
        is the chain's target build.

        The source meta must record a genome build equal to the chain's source build. The
        output has no harmonization_info: the target build's reference alleles are not
        checked, so run GenomeReferenceHarmonizationTask next.
        """
        source_meta = source_task.meta
        assert isinstance(
            source_meta, FilteredGWASDataMeta | GWASSummaryDataFileMeta
        ), (
            f"liftover source {source_task.asset_id} must have a FilteredGWASDataMeta or "
            f"GWASSummaryDataFileMeta (which record a genome build), got "
            f"{type(source_meta).__name__}"
        )
        assert source_meta.genome_build is not None, (
            f"liftover source {source_task.asset_id} has genome_build=None; set the build in "
            "that asset's meta"
        )
        assert source_meta.genome_build == chain_task.source_build, (
            f"liftover source {source_task.asset_id} is build {source_meta.genome_build}, "
            f"but chain {chain_task.asset_id} lifts from build {chain_task.source_build}"
        )
        return cls(
            meta=FilteredGWASDataMeta(
                id=AssetId(asset_id),
                trait=source_meta.trait,
                project=source_meta.project,
                sub_dir="processed",
                read_spec=DataFrameReadSpec(DataFrameParquetFormat()),
                genome_build=chain_task.target_build,
                harmonization_info=None,
            ),
            source_task=source_task,
            chain_task=chain_task,
            columns=columns,
            options=options,
        )


def _load_segments(fetch: Fetch, chain_task: ChainSegmentsTask) -> ChainSegments:
    asset = fetch(chain_task.asset_id)
    assert isinstance(asset, FileAsset), (
        f"expected {chain_task.asset_id} to be a FileAsset, got {type(asset).__name__}"
    )
    return load_chain_segments(asset.path)


def _chromosomes_present(source: pl.LazyFrame, columns: LiftoverColumns) -> list[int]:
    """The distinct chromosome codes of a non-empty source with no null chromosomes."""
    chromosomes = (
        source.select(pl.col(columns.chrom).unique())
        .collect(engine="streaming")[columns.chrom]
        .to_list()
    )
    assert chromosomes, "liftover source is empty"
    assert None not in chromosomes, f"liftover source has null {columns.chrom} values"
    return sorted(chromosomes)


def _lift_chromosomes_to_parquet(
    source: pl.LazyFrame,
    chromosomes: Sequence[int],
    segments: ChainSegments,
    columns: LiftoverColumns,
    options: LiftoverOptions,
    out_path: Path,
) -> LiftoverStatusCounts:
    """Lift one chromosome at a time and append its kept rows to out_path.

    The writer is opened on the first chromosome, whose schema every later chromosome shares.
    The output is always written, with zero rows when no chromosome keeps any.
    """
    counts = LiftoverStatusCounts(counts={})
    writer: pyarrow.parquet.ParquetWriter | None = None
    try:
        for chrom in chromosomes:
            lifted = _lift_chromosome(source, chrom, segments, columns, options)
            counts = counts.add(lifted.counts)
            table = lifted.kept.to_arrow()
            if writer is None:
                writer = open_parquet_writer(
                    out_path,
                    table.schema,
                    parquet_encoding(
                        table.schema.names,
                        compression="zstd",
                        compression_level=None,
                        byte_stream_split_columns=(),
                    ),
                )
            writer.write_table(table.cast(writer.schema))
    finally:
        if writer is not None:
            writer.close()
    return counts


def _lift_chromosome(
    source: pl.LazyFrame,
    chrom: int,
    segments: ChainSegments,
    columns: LiftoverColumns,
    options: LiftoverOptions,
) -> ChromosomeLiftover:
    variants = source.filter(pl.col(columns.chrom) == chrom).collect(engine="streaming")
    with_status = lift_with_status(variants, segments, columns, options)
    counts: dict[LiftoverStatus, int] = dict(
        with_status[LIFTOVER_STATUS_COL].cast(pl.String).value_counts().iter_rows()
    )
    return ChromosomeLiftover(
        kept=drop_failed_unless_kept(with_status, options), counts=counts
    )


def _assert_mapped_fraction(
    counts: LiftoverStatusCounts, options: LiftoverOptions
) -> None:
    assert counts.total > 0, "liftover source is empty"
    fraction = counts.mapped / counts.total
    assert fraction >= options.min_mapped_fraction, (
        f"only {counts.mapped} of {counts.total} rows ({fraction:.4f}) lifted, below "
        f"min_mapped_fraction {options.min_mapped_fraction}; status counts "
        f"{dict(counts.counts)}. Wrong chain direction or source build?"
    )
