from collections.abc import Sequence
from pathlib import Path, PurePath

import numpy as np
import polars as pl
import pytest
from attrs import field, frozen

from mecfs_bio.build_system.asset.base_asset import Asset
from mecfs_bio.build_system.asset.file_asset import FileAsset
from mecfs_bio.build_system.meta.asset_id import AssetId
from mecfs_bio.build_system.meta.read_spec.dataframe_read_spec import (
    DataFrameParquetFormat,
    DataFrameReadSpec,
)
from mecfs_bio.build_system.meta.result_table_meta import ResultTableMeta
from mecfs_bio.build_system.rebuilder.fetch.base_fetch import Fetch
from mecfs_bio.build_system.task.base_task import Task
from mecfs_bio.build_system.task.cross_study_protein_ldsc.protein_study import (
    AssayBatch,
    ProteinStudy,
)
from mecfs_bio.build_system.task.cross_study_protein_ldsc.protein_window_signal_task import (
    ProteinWindowSignalColumns,
    ProteinWindowSignalTask,
)
from mecfs_bio.build_system.task.fake_task import FakeTask
from mecfs_bio.build_system.task.protein_coloc.protein_hit_table_task import (
    two_sided_mlog10p,
)
from mecfs_bio.build_system.wf.base_wf import make_wf
from mecfs_bio.constants.genomic_coordinate_constants import GenomeBuild
from mecfs_bio.constants.gwaslab_constants import GWASLAB_CHROM_COL, GWASLAB_POS_COL
from mecfs_bio.constants.vocabulary_classes.genomic_interval import GenomicInterval

_COLUMNS = ProteinWindowSignalColumns(
    chrom="chrom",
    start="start",
    end="end",
    uniprot="uniprot",
    assay="assay",
    out_mlog10p="mlog10p",
)
# Index rows: chr1 at 100, 200, 300, 400 and chr2 at 200.
_INDEX = pl.DataFrame(
    {
        GWASLAB_CHROM_COL: [1, 1, 1, 1, 2],
        GWASLAB_POS_COL: [100, 200, 300, 400, 200],
    }
)
# a1 and a2 measure protein P1; b1 measures P2.
_Z = {
    "a1": np.array([1.0, -6.0, np.nan, 9.0, 20.0]),
    "a2": np.array([0.5, 2.0, -7.0, 0.0, 0.0]),
    "b1": np.array([3.0, 0.0, 0.0, 0.0, 0.0]),
}
_UNIPROT = {"a1": "P1", "a2": "P1", "b1": "P2"}


def _meta(asset_id: str) -> ResultTableMeta:
    return ResultTableMeta(
        id=AssetId(asset_id),
        trait="t",
        project="p",
        sub_dir=PurePath("x"),
        extension=".parquet",
        read_spec=DataFrameReadSpec(DataFrameParquetFormat()),
    )


@frozen(slots=True)
class _FakeStudy(ProteinStudy):
    index_task: Task
    z_by_assay: dict[str, np.ndarray] = field(eq=False, hash=False)

    @property
    def study_name(self) -> str:
        return "x"

    @property
    def genome_build(self) -> GenomeBuild:
        return "38"

    def deps(self) -> list[Task]:
        return [self.index_task]

    def assay_to_uniprot(self) -> dict[str, str]:
        return dict(_UNIPROT)

    def read_assays(
        self, assay_ids: Sequence[str], row_pos: np.ndarray, fetch: Fetch
    ) -> AssayBatch:
        z = np.column_stack([self.z_by_assay[a][row_pos] for a in assay_ids])
        return AssayBatch(z=z, n=np.ones_like(z))

    def gene_windows(self, fetch: Fetch) -> dict[str, GenomicInterval]:
        return {}


def _run(tmp_path: Path, query: pl.DataFrame) -> pl.DataFrame:
    index_task = FakeTask(_meta("index"))
    query_task = FakeTask(_meta("query"))
    assets: dict[AssetId, Asset] = {}
    for task, frame in ((index_task, _INDEX), (query_task, query)):
        path = tmp_path / f"{task.asset_id}.parquet"
        frame.write_parquet(path)
        assets[task.asset_id] = FileAsset(path)
    task = ProteinWindowSignalTask.create(
        "signal",
        study=_FakeStudy(index_task=index_task, z_by_assay=_Z),
        query_task=query_task,
        columns=_COLUMNS,
        query_genome_build="38",
    )
    scratch = tmp_path / "scratch"
    scratch.mkdir()
    result = task.execute(
        scratch, fetch=lambda asset_id: assets[asset_id], wf=make_wf()
    )
    assert isinstance(result, FileAsset)
    return pl.read_parquet(result.path)


def _query(rows: list[tuple[int, int, int, str, str | None]]) -> pl.DataFrame:
    return pl.DataFrame(
        rows,
        schema={
            "chrom": pl.Int32,
            "start": pl.Int32,
            "end": pl.Int32,
            "uniprot": pl.String,
            "assay": pl.String,
        },
        orient="row",
    )


def test_strongest_association_in_window(tmp_path: Path) -> None:
    out = _run(
        tmp_path,
        _query(
            [
                # a1 inside chr1 [100, 300]: |z| 1 and 6, NaN skipped; chr2 and 400 outside.
                (1, 100, 300, "P1", "a1"),
                # No assay: the stronger of a1 (|z| 6) and a2 (|z| 7) in the same window.
                (1, 100, 300, "P1", None),
                # The study has no assay for P9.
                (1, 100, 300, "P9", None),
                # No index variant in the window.
                (1, 500, 900, "P2", "b1"),
            ]
        ),
    )
    expected = two_sided_mlog10p(np.array([6.0, 7.0]))
    assert out["mlog10p"].to_list()[:2] == pytest.approx(list(expected))
    assert out["mlog10p"].to_list()[2:] == [None, None]
    assert out.columns == ["chrom", "start", "end", "uniprot", "assay", "mlog10p"]


def test_unknown_assay_fails(tmp_path: Path) -> None:
    with pytest.raises(AssertionError, match="zz9"):
        _run(tmp_path, _query([(1, 100, 300, "P1", "zz9")]))
