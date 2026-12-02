from pathlib import Path, PurePath

import numpy as np
import polars as pl
import pytest

from mecfs_bio.build_system.asset.base_asset import Asset
from mecfs_bio.build_system.asset.file_asset import FileAsset
from mecfs_bio.build_system.meta.asset_id import AssetId
from mecfs_bio.build_system.meta.read_spec.dataframe_read_spec import (
    DataFrameParquetFormat,
    DataFrameReadSpec,
)
from mecfs_bio.build_system.meta.result_table_meta import ResultTableMeta
from mecfs_bio.build_system.task.base_task import Task
from mecfs_bio.build_system.task.cross_study_protein_ldsc.h2_comparison import (
    CrossStudyH2SummaryTask,
    cross_study_h2_comparison,
)
from mecfs_bio.build_system.task.fake_task import FakeTask
from mecfs_bio.build_system.task.pipes.identity_pipe import IdentityPipe
from mecfs_bio.build_system.wf.base_wf import make_wf


def _meta(asset_id: str) -> ResultTableMeta:
    return ResultTableMeta(
        id=AssetId(asset_id),
        trait="t",
        project="p",
        sub_dir=PurePath("x"),
        extension=".parquet",
        read_spec=DataFrameReadSpec(DataFrameParquetFormat()),
    )


class _Store:
    def __init__(self, tmp_path: Path) -> None:
        self.tmp_path = tmp_path
        self.assets: dict[AssetId, Asset] = {}

    def put(self, task: Task, frame: pl.DataFrame) -> None:
        path = self.tmp_path / f"{task.asset_id}.parquet"
        frame.write_parquet(path)
        self.assets[task.asset_id] = FileAsset(path)

    def run(self, task: Task) -> pl.DataFrame:
        scratch = self.tmp_path / f"scratch_{task.asset_id}"
        scratch.mkdir()
        asset = task.execute(
            scratch, fetch=lambda asset_id: self.assets[asset_id], wf=make_wf()
        )
        assert isinstance(asset, FileAsset)
        self.assets[task.asset_id] = asset
        return pl.read_parquet(asset.path)


def _h2_table(assays: list[str], h2: list[float]) -> pl.DataFrame:
    """A generic-schema h2 table with both variant sets for every assay."""
    rows = []
    for variant_set, scale in (("all_variants", 1.0), ("cis_excluded", 0.5)):
        for assay, value in zip(assays, h2):
            rows.append(
                {
                    "assay_id": assay,
                    "gene": f"G_{assay}",
                    "variant_set": variant_set,
                    "h2": value * scale,
                    "h2_se": 0.01,
                    "h2_intercept": 1.0,
                    "n_bar": 1000.0,
                    "n_snps": 100,
                }
            )
    return pl.DataFrame(rows)


def test_comparison_joins_pairs_to_both_studies(tmp_path: Path) -> None:
    store = _Store(tmp_path)
    pairs_task = FakeTask(_meta("pairs"))
    h2_a_task = FakeTask(_meta("h2_a"))
    h2_b_task = FakeTask(_meta("h2_b"))
    store.put(
        pairs_task,
        pl.DataFrame(
            {
                "x_assay_id": ["o1", "o1", "o9"],
                "y_assay_id": ["s1", "s2", "s3"],
                "uniprot": ["P1", "P1", "P9"],
                "is_representative_pair": [True, False, True],
            }
        ),
    )
    store.put(h2_a_task, _h2_table(["o1"], [0.30]))
    store.put(h2_b_task, _h2_table(["s1", "s2", "s3"], [0.10, 0.20, 0.30]))
    comparison = cross_study_h2_comparison(
        "cmp",
        pairs_task=pairs_task,
        study_a_name="x",
        h2_a_task=h2_a_task,
        h2_a_pipe=IdentityPipe(),
        study_b_name="y",
        h2_b_task=h2_b_task,
        h2_b_pipe=IdentityPipe(),
    )
    assert comparison.meta.asset_id == "cmp"
    (joined_a,) = [t for t in comparison.deps if t.asset_id == "cmp_a_joined"]
    store.run(joined_a)
    out = store.run(comparison)
    assert out.height == 4
    assert {"x_h2", "y_h2_se", "x_gene", "h2_diff_z", "is_representative_pair"} <= set(
        out.columns
    )
    assert "o9" not in out["x_assay_id"].to_list()
    row = out.filter(
        (pl.col("y_assay_id") == "s1") & (pl.col("variant_set") == "cis_excluded")
    )
    assert row["x_h2"][0] == pytest.approx(0.15)
    assert row["y_h2"][0] == pytest.approx(0.05)
    assert row["h2_diff_z"][0] == pytest.approx(0.10 / np.sqrt(2 * 0.01**2))


def test_summary_statistics(tmp_path: Path) -> None:
    store = _Store(tmp_path)
    comparison_task = FakeTask(_meta("cmp"))
    x_h2 = np.array([0.10, 0.20, 0.30, 0.40, 0.50])
    y_h2 = np.array([0.12, 0.18, 0.35, 0.20, 0.55])
    se = np.array([0.01, 0.01, 0.01, 0.10, 0.01])
    diff_z = (x_h2 - y_h2) / np.sqrt(2 * se**2)
    store.put(
        comparison_task,
        pl.DataFrame(
            {
                "variant_set": ["all_variants"] * 5,
                "is_representative_pair": [True, True, True, True, False],
                "x_h2": x_h2,
                "x_h2_se": se,
                "y_h2": y_h2,
                "y_h2_se": se,
                "abs_h2_diff": np.abs(x_h2 - y_h2),
                "h2_diff_z": diff_z,
            }
        ),
    )
    task = CrossStudyH2SummaryTask.create(
        "summary", comparison_task=comparison_task, study_a_name="x", study_b_name="y"
    )
    out = store.run(task)
    by_subset = {row["subset"]: row for row in out.iter_rows(named=True)}
    assert set(by_subset) == {
        "all_pairs",
        "representative",
        "representative_well_estimated",
    }
    assert by_subset["all_pairs"]["n"] == 5
    rep = by_subset["representative"]
    assert rep["n"] == 4
    assert rep["pearson_r"] == pytest.approx(
        np.corrcoef(x_h2[:4], y_h2[:4])[0, 1], abs=1e-12
    )
    assert rep["frac_abs_h2_diff_z_gt_1_96"] == pytest.approx(
        np.mean(np.abs(diff_z[:4]) > 1.96)
    )
    assert rep["abs_h2_diff_q50"] == pytest.approx(np.median(np.abs(x_h2 - y_h2)[:4]))
    # Row 4 has h2 z = 0.4/0.1 = 4 on x and 2 on y, so it is not well estimated.
    assert by_subset["representative_well_estimated"]["n"] == 3
