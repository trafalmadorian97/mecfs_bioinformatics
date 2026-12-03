from pathlib import Path

import polars as pl

from mecfs_bio.build_system.asset.base_asset import Asset
from mecfs_bio.build_system.asset.file_asset import FileAsset
from mecfs_bio.build_system.meta.asset_id import AssetId
from mecfs_bio.build_system.meta.read_spec.dataframe_read_spec import (
    DataFrameParquetFormat,
    DataFrameReadSpec,
)
from mecfs_bio.build_system.meta.result_table_meta import ResultTableMeta
from mecfs_bio.build_system.task.dataframe_histogram_task import (
    DataFrameHistogramTask,
    HistogramConfig,
)
from mecfs_bio.build_system.task.fake_task import FakeTask
from mecfs_bio.build_system.wf.base_wf import make_wf

_SOURCE_ID = AssetId("source_table")
_VALUE_COL = "rg"


def _render(tmp_path: Path, name: str, values: list[float]) -> FileAsset:
    table_path = tmp_path / f"{name}.parquet"
    pl.DataFrame({_VALUE_COL: values}).write_parquet(table_path)
    source = FakeTask(
        ResultTableMeta(
            id=_SOURCE_ID,
            trait="trait",
            project="project",
            extension=".parquet",
            read_spec=DataFrameReadSpec(DataFrameParquetFormat()),
        )
    )
    task = DataFrameHistogramTask.create(
        "histogram",
        source_task=source,
        config=HistogramConfig(
            column=_VALUE_COL, x_label="Genetic correlation", reference_lines=(0, 1)
        ),
    )

    def fetch(asset_id: AssetId) -> Asset:
        assert asset_id == _SOURCE_ID
        return FileAsset(table_path)

    scratch = tmp_path / f"{name}_scratch"
    scratch.mkdir()
    result = task.execute(scratch_dir=scratch, fetch=fetch, wf=make_wf())
    assert isinstance(result, FileAsset)
    return result


def test_renders_svg(tmp_path: Path) -> None:
    result = _render(tmp_path, "a", [0.1, 0.5, 0.7, 0.9, 1.2])
    head = result.path.read_bytes()[:256].lstrip()
    assert head.startswith(b"<svg") or head.startswith(b"<?xml")


def test_non_finite_values_are_skipped(tmp_path: Path) -> None:
    _render(tmp_path, "a", [0.1, float("nan"), 0.7, float("inf")])


def test_rerendering_is_byte_identical(tmp_path: Path) -> None:
    values = [0.1, 0.5, 0.7, 0.9, 1.2]
    first = _render(tmp_path, "first", values)
    second = _render(tmp_path, "second", values)
    assert first.path.read_bytes() == second.path.read_bytes()
