"""
For each row of a query table naming a genomic window and a protein, the protein's strongest
association in one study with any of the study's index variants inside the window, as -log10 of
the two-sided p-value of z = BETA/SE.

The protein's assays are the row's assay when its assay column is set, and otherwise every assay
of the study whose UniProt accession is the row's; the strongest of them is reported. The value
is null when there is no such assay, or when the window holds no index variant with a z-score
for any of them. Only the study's index variants are seen (for a HapMap3 database, only HapMap3
variants), so the value is a lower bound on the window's strongest association in the full
summary statistics.
"""

from collections import defaultdict
from collections.abc import Mapping
from pathlib import Path
from typing import Self

import numpy as np
import polars as pl
import structlog
from attrs import frozen

from mecfs_bio.build_system.asset.base_asset import Asset
from mecfs_bio.build_system.asset.file_asset import FileAsset
from mecfs_bio.build_system.meta.meta import Meta
from mecfs_bio.build_system.meta.read_spec.dataframe_read_spec import (
    DataFrameParquetFormat,
    DataFrameReadSpec,
)
from mecfs_bio.build_system.meta.result_table_meta import ResultTableMeta
from mecfs_bio.build_system.rebuilder.fetch.base_fetch import Fetch
from mecfs_bio.build_system.task.base_task import GeneratingTask, Task
from mecfs_bio.build_system.task.batched_protein_ldsc.heritability_common import (
    read_table,
)
from mecfs_bio.build_system.task.cross_study_protein_ldsc.protein_study import (
    ProteinStudy,
)
from mecfs_bio.build_system.task.protein_coloc.protein_hit_table_task import (
    two_sided_mlog10p,
)
from mecfs_bio.build_system.task.task_util import produces_dataframe
from mecfs_bio.build_system.wf.base_wf import WF
from mecfs_bio.constants.genomic_coordinate_constants import GenomeBuild
from mecfs_bio.constants.gwaslab_constants import GWASLAB_CHROM_COL, GWASLAB_POS_COL
from mecfs_bio.constants.vocabulary_classes.genomic_interval import GenomicInterval

logger = structlog.get_logger()


@frozen(slots=True)
class ProteinWindowSignalColumns:
    """
    Column names of the query table, and of the column the task adds.

    chrom, start, end: the window; chromosome as an integer, start and end inclusive positions
        on the study's genome build.
    uniprot: the protein's UniProt accession.
    assay: the study's assay id, or null to use every assay of the study with the accession.
    out_mlog10p: the added column.
    """

    chrom: str
    start: str
    end: str
    uniprot: str
    assay: str
    out_mlog10p: str


@frozen(slots=True)
class _Target:
    """One row's question: the strongest association of these assays inside this window."""

    window: GenomicInterval
    assays: tuple[str, ...]


@frozen(slots=True)
class ProteinWindowSignalTask(GeneratingTask):
    """
    study: the study whose assays are read.
    query_task: the query table; every column is kept and out_mlog10p is appended.
    columns: the query table's column names.
    """

    meta: Meta
    study: ProteinStudy
    query_task: Task
    columns: ProteinWindowSignalColumns

    @property
    def deps(self) -> list[Task]:
        tasks = [self.query_task, *self.study.deps()]
        return list({t.asset_id: t for t in tasks}.values())

    def execute(self, scratch_dir: Path, fetch: Fetch, wf: WF) -> Asset:
        query = read_table(self.query_task, fetch)
        targets = _row_targets(query, self.columns, self.study.assay_to_uniprot())
        window_rows = _window_index_rows(
            {t.window for t in targets if t is not None},
            _read_index_positions(self.study.index_task, fetch),
        )
        signal = _assay_window_signal(targets, window_rows, self.study, fetch)
        out = query.with_columns(
            pl.Series(
                self.columns.out_mlog10p,
                _row_signal(targets, signal),
                dtype=pl.Float64,
            )
        )
        out_path = scratch_dir / f"{self.meta.asset_id}.parquet"
        out.write_parquet(out_path)
        return FileAsset(out_path)

    @classmethod
    def create(
        cls,
        asset_id: str,
        *,
        study: ProteinStudy,
        query_task: Task,
        columns: ProteinWindowSignalColumns,
        query_genome_build: GenomeBuild,
    ) -> Self:
        """query_genome_build: the build of the query windows; must be the study's."""
        assert query_genome_build == study.genome_build, (
            f"Query windows are on build {query_genome_build}, study "
            f"{study.study_name} on {study.genome_build}"
        )
        assert produces_dataframe(query_task), (
            f"query_task {query_task.asset_id} must produce a dataframe"
        )
        source_meta = query_task.meta
        assert isinstance(source_meta, ResultTableMeta), (
            f"query_task {query_task.asset_id} must have ResultTableMeta, got "
            f"{type(source_meta).__name__}"
        )
        return cls(
            meta=ResultTableMeta(
                id=asset_id,
                trait=source_meta.trait,
                project=source_meta.project,
                sub_dir=source_meta.sub_dir,
                extension=".parquet",
                read_spec=DataFrameReadSpec(DataFrameParquetFormat()),
            ),
            study=study,
            query_task=query_task,
            columns=columns,
        )


def _row_targets(
    query: pl.DataFrame,
    columns: ProteinWindowSignalColumns,
    assay_to_uniprot: Mapping[str, str],
) -> list[_Target | None]:
    """Each row's window and assays; None for a row with no assay of the study."""
    window_cols = [columns.chrom, columns.start, columns.end]
    null_windows = query.select(pl.any_horizontal(pl.col(window_cols).is_null()).sum())
    assert null_windows.item() == 0, (
        f"{null_windows.item()} query rows have a null {window_cols} value"
    )
    unknown = sorted(
        set(query[columns.assay].drop_nulls().to_list()) - set(assay_to_uniprot)
    )
    assert not unknown, (
        f"{len(unknown)} {columns.assay} values are not assays of the study, "
        f"e.g. {unknown[:5]}"
    )
    by_uniprot: dict[str, list[str]] = defaultdict(list)
    for assay, uniprot in sorted(assay_to_uniprot.items()):
        by_uniprot[uniprot].append(assay)
    targets: list[_Target | None] = []
    for chrom, start, end, uniprot, assay in query.select(
        *window_cols, columns.uniprot, columns.assay
    ).iter_rows():
        assays = (assay,) if assay is not None else tuple(by_uniprot.get(uniprot, ()))
        targets.append(
            _Target(
                window=GenomicInterval(chrom=int(chrom), start=start, end=end),
                assays=assays,
            )
            if assays
            else None
        )
    return targets


def _read_index_positions(index_task: Task, fetch: Fetch) -> pl.DataFrame:
    return read_table(index_task, fetch).select(
        pl.col(GWASLAB_CHROM_COL).cast(pl.Int64),
        pl.col(GWASLAB_POS_COL).cast(pl.Int64),
    )


def _window_index_rows(
    windows: set[GenomicInterval], index: pl.DataFrame
) -> dict[GenomicInterval, np.ndarray]:
    """Each window's index rows: (V,) int64, the rows whose variant lies inside it."""
    chrom = index[GWASLAB_CHROM_COL].to_numpy()
    pos = index[GWASLAB_POS_COL].to_numpy()
    return {
        w: np.flatnonzero((chrom == w.chrom) & (pos >= w.start) & (pos <= w.end))
        for w in windows
    }


def _assay_window_signal(
    targets: list[_Target | None],
    window_rows: Mapping[GenomicInterval, np.ndarray],
    study: ProteinStudy,
    fetch: Fetch,
) -> dict[tuple[str, GenomicInterval], float | None]:
    """
    The strongest -log10 p of each (assay, window) pair the targets need, reading each assay
    once at the union of its windows' rows.
    """
    windows_by_assay: dict[str, set[GenomicInterval]] = defaultdict(set)
    for target in targets:
        if target is not None:
            for assay in target.assays:
                windows_by_assay[assay].add(target.window)
    logger.info(
        "reading window signal",
        study=study.study_name,
        n_assays=len(windows_by_assay),
        n_windows=len(window_rows),
    )
    out: dict[tuple[str, GenomicInterval], float | None] = {}
    for assay, windows in sorted(windows_by_assay.items()):
        out.update(
            _one_assay_signal(
                assay, sorted(windows, key=_window_key), window_rows, study, fetch
            )
        )
    return out


def _window_key(window: GenomicInterval) -> tuple[int, int, int]:
    return (window.chrom, window.start, window.end)


def _one_assay_signal(
    assay: str,
    windows: list[GenomicInterval],
    window_rows: Mapping[GenomicInterval, np.ndarray],
    study: ProteinStudy,
    fetch: Fetch,
) -> dict[tuple[str, GenomicInterval], float | None]:
    rows = np.concatenate([window_rows[w] for w in windows])
    mlog10p = two_sided_mlog10p(study.read_assays([assay], rows, fetch).z[:, 0])
    out: dict[tuple[str, GenomicInterval], float | None] = {}
    offset = 0
    for w in windows:
        values = mlog10p[offset : offset + len(window_rows[w])]
        offset += len(window_rows[w])
        finite = values[np.isfinite(values)]
        out[(assay, w)] = float(finite.max()) if finite.size else None
    return out


def _row_signal(
    targets: list[_Target | None],
    signal: Mapping[tuple[str, GenomicInterval], float | None],
) -> list[float | None]:
    """Each row's strongest value over its assays; None when no assay has one."""
    out: list[float | None] = []
    for target in targets:
        values = (
            []
            if target is None
            else [
                v
                for a in target.assays
                if (v := signal[(a, target.window)]) is not None
            ]
        )
        out.append(max(values) if values else None)
    return out
