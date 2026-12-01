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
from mecfs_bio.build_system.task.consolidate_ld_scores_task import (
    LD_SCORE_CHROM_COL,
    LD_SCORE_LD_SCORE_COL,
    LD_SCORE_M_5_50_COL,
    LD_SCORE_RSID_COL,
)
from mecfs_bio.build_system.task.cross_study_protein_ldsc.cross_study_rg_task import (
    CrossStudyProteinRgTask,
    CrossStudyRgConfig,
)
from mecfs_bio.build_system.task.cross_study_protein_ldsc.protein_study import (
    AssayBatch,
    ProteinStudy,
)
from mecfs_bio.build_system.task.fake_task import FakeTask
from mecfs_bio.build_system.wf.base_wf import make_wf
from mecfs_bio.constants.genomic_coordinate_constants import GenomeBuild
from mecfs_bio.constants.gwaslab_constants import (
    GWASLAB_CHROM_COL,
    GWASLAB_EFFECT_ALLELE_COL,
    GWASLAB_NON_EFFECT_ALLELE_COL,
    GWASLAB_POS_COL,
    GWASLAB_RSID_COL,
)
from mecfs_bio.constants.ppp_database_constants import PPP_INDEX_IS_STRAND_AMBIGUOUS_COL
from mecfs_bio.constants.protein_ldsc_constants import (
    PROTEIN_VARIANT_SET_ALL,
    PROTEIN_VARIANT_SET_CIS_EXCLUDED,
    ProteinVariantSet,
)
from mecfs_bio.constants.vocabulary_classes.genomic_interval import GenomicInterval

_S = 3_000
_M = 100_000.0
_N = 10_000.0
_CONFIG = CrossStudyRgConfig(n_blocks=20, batch_size=1)
# A's gene window for a1: chr1 [1.0 Mb, 1.01 Mb], so with the 1 Mb cis window every SNP at
# position <= 2.01 Mb is cis.
_A1_WINDOW = GenomicInterval(chrom=1, start=1_000_000, end=1_010_000)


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
    """Test-only study backed by in-memory z-scores in the study's own index row order."""

    name: str
    index_task: Task
    z_by_assay: dict[str, np.ndarray] = field(eq=False, hash=False)
    windows: tuple[tuple[str, GenomicInterval], ...] = ()

    @property
    def study_name(self) -> str:
        return self.name

    @property
    def genome_build(self) -> GenomeBuild:
        return "38"

    def deps(self) -> list[Task]:
        return [self.index_task]

    def assay_to_uniprot(self) -> dict[str, str]:
        return {a: f"U_{a}" for a in self.z_by_assay}

    def read_assays(
        self, assay_ids: Sequence[str], row_pos: np.ndarray, fetch: Fetch
    ) -> AssayBatch:
        missing = [a for a in assay_ids if a not in self.z_by_assay]
        assert not missing, f"unknown assays {missing}"
        z = np.column_stack([self.z_by_assay[a][row_pos] for a in assay_ids])
        return AssayBatch(z=z, n=np.broadcast_to(np.float64(_N), z.shape))

    def gene_windows(self, fetch: Fetch) -> dict[str, GenomicInterval]:
        return dict(self.windows)


class _World:
    """Two studies on the same 3,000 SNPs. B's index is a permutation of A's with about a
    third of the alleles swapped, and B's z negated at those rows."""

    def __init__(self, tmp_path: Path) -> None:
        self.tmp_path = tmp_path
        self.assets: dict[AssetId, Asset] = {}
        rng = np.random.default_rng(0)
        ld = rng.uniform(1.0, 50.0, size=_S)
        rsids = [f"rs{i}" for i in range(_S)]
        pos = 10_000 * np.arange(1, _S + 1)
        self.pos = pos

        genetic = rng.standard_normal(_S) * np.sqrt(0.1 * ld)
        z_a1 = genetic + rng.standard_normal(_S)
        z_b1 = genetic + rng.standard_normal(_S)
        z_a2 = rng.standard_normal(_S) * np.sqrt(0.1 * ld) + rng.standard_normal(_S)

        perm = rng.permutation(_S)
        swapped = rng.random(_S) < 0.3
        index_a = pl.DataFrame(
            {
                GWASLAB_CHROM_COL: np.ones(_S, dtype=np.int64),
                GWASLAB_POS_COL: pos,
                GWASLAB_RSID_COL: rsids,
                GWASLAB_EFFECT_ALLELE_COL: ["A"] * _S,
                GWASLAB_NON_EFFECT_ALLELE_COL: ["C"] * _S,
                PPP_INDEX_IS_STRAND_AMBIGUOUS_COL: np.zeros(_S, dtype=bool),
            }
        )
        index_b = pl.DataFrame(
            {
                GWASLAB_CHROM_COL: np.ones(_S, dtype=np.int64),
                GWASLAB_POS_COL: pos,
                GWASLAB_RSID_COL: rsids,
                GWASLAB_EFFECT_ALLELE_COL: np.where(swapped, "C", "A"),
                GWASLAB_NON_EFFECT_ALLELE_COL: np.where(swapped, "A", "C"),
            }
        )[perm]
        b_z_in_b_order = np.where(swapped, -z_b1, z_b1)[perm]

        self.index_a_task = FakeTask(_meta("index_a"))
        self.index_b_task = FakeTask(_meta("index_b"))
        self.ld_task = FakeTask(_meta("ld"))
        self.pairs_task = FakeTask(_meta("pairs"))
        self._put(self.index_a_task, index_a)
        self._put(self.index_b_task, index_b)
        self._put(
            self.ld_task,
            pl.DataFrame(
                {
                    LD_SCORE_RSID_COL: rsids,
                    LD_SCORE_CHROM_COL: np.ones(_S, dtype=np.int64),
                    LD_SCORE_LD_SCORE_COL: ld,
                    LD_SCORE_M_5_50_COL: np.full(_S, _M),
                }
            ),
        )
        self.z_a = {"a1": z_a1, "a2": z_a2}
        self.z_b = {"b1": b_z_in_b_order}

    def _put(self, task: Task, frame: pl.DataFrame) -> None:
        path = self.tmp_path / f"{task.asset_id}.parquet"
        frame.write_parquet(path)
        self.assets[task.asset_id] = FileAsset(path)

    def study_a(
        self, windows: tuple[tuple[str, GenomicInterval], ...] = ()
    ) -> _FakeStudy:
        return _FakeStudy(
            name="x", index_task=self.index_a_task, z_by_assay=self.z_a, windows=windows
        )

    def study_b(self) -> _FakeStudy:
        return _FakeStudy(name="y", index_task=self.index_b_task, z_by_assay=self.z_b)

    def put_pairs(self, a_ids: list[str], b_ids: list[str]) -> None:
        self._put(
            self.pairs_task,
            pl.DataFrame(
                {
                    "x_assay_id": a_ids,
                    "y_assay_id": b_ids,
                    "uniprot": [f"P{i}" for i in range(len(a_ids))],
                }
            ),
        )

    def run(self, task: CrossStudyProteinRgTask) -> pl.DataFrame:
        scratch = self.tmp_path / f"scratch_{task.asset_id}"
        scratch.mkdir()
        result = task.execute(
            scratch, fetch=lambda asset_id: self.assets[asset_id], wf=make_wf()
        )
        assert isinstance(result, FileAsset)
        return pl.read_parquet(result.path)


def _task(
    world: _World,
    variant_set: ProteinVariantSet,
    study_a: _FakeStudy,
    asset_id: str = "rg",
) -> CrossStudyProteinRgTask:
    return CrossStudyProteinRgTask.create(
        asset_id,
        study_a=study_a,
        study_b=world.study_b(),
        pairs_task=world.pairs_task,
        ld_scores_task=world.ld_task,
        variant_set=variant_set,
        config=_CONFIG,
    )


def test_identical_signal_gives_rg_near_one(tmp_path: Path) -> None:
    world = _World(tmp_path)
    # B's assay b1 is shared by both pairs; a1 shares b1's genetic signal, a2 is independent.
    world.put_pairs(["a1", "a2"], ["b1", "b1"])
    out = world.run(_task(world, PROTEIN_VARIANT_SET_ALL, world.study_a()))
    assert out.columns[:3] == ["x_assay_id", "y_assay_id", "uniprot"]
    assert "x_h2_se" in out.columns
    assert "y_n_snps" in out.columns
    assert out.height == 2
    r1 = out.filter(pl.col("x_assay_id") == "a1")
    assert r1["rg"][0] == pytest.approx(1.0, abs=0.1)
    assert abs(out.filter(pl.col("x_assay_id") == "a2")["rg"][0]) < 0.3
    # b1's h2 does not depend on which A assay it is paired with.
    assert out["y_h2"][0] == pytest.approx(out["y_h2"][1], rel=1e-12)


def test_cis_excluded_uses_union_and_skips_windowless(tmp_path: Path) -> None:
    world = _World(tmp_path)
    # Pair (a1, b1): only A has a window. Pair (a2, b1): neither side has one.
    world.put_pairs(["a1", "a2"], ["b1", "b1"])
    study_a = world.study_a(windows=(("a1", _A1_WINDOW),))
    all_out = world.run(_task(world, PROTEIN_VARIANT_SET_ALL, study_a, "rg_all"))
    cis_out = world.run(
        _task(world, PROTEIN_VARIANT_SET_CIS_EXCLUDED, study_a, "rg_cis")
    )
    assert cis_out["x_assay_id"].to_list() == ["a1"]
    n_cis = int(np.sum(world.pos <= _A1_WINDOW.end + 1_000_000))
    all_a1 = all_out.filter(pl.col("x_assay_id") == "a1")
    # The union mask drops A's cis SNPs from both sides of the pair.
    for col in ("x_n_snps", "y_n_snps", "n_snps_cov"):
        assert all_a1[col][0] - cis_out[col][0] == n_cis


def test_pair_with_unknown_assay_fails(tmp_path: Path) -> None:
    world = _World(tmp_path)
    world.put_pairs(["a1", "zz9"], ["b1", "b1"])
    with pytest.raises(AssertionError, match="zz9"):
        world.run(_task(world, PROTEIN_VARIANT_SET_ALL, world.study_a()))


def test_create_rejects_same_study_names(tmp_path: Path) -> None:
    world = _World(tmp_path)
    with pytest.raises(AssertionError):
        CrossStudyProteinRgTask.create(
            "rg",
            study_a=world.study_a(),
            study_b=_FakeStudy(name="x", index_task=world.index_b_task, z_by_assay={}),
            pairs_task=world.pairs_task,
            ld_scores_task=world.ld_task,
            variant_set=PROTEIN_VARIANT_SET_ALL,
        )


def test_duplicated_pair_fails(tmp_path: Path) -> None:
    world = _World(tmp_path)
    world.put_pairs(["a1", "a2", "a1"], ["b1", "b1", "b1"])
    with pytest.raises(AssertionError, match="a1"):
        world.run(_task(world, PROTEIN_VARIANT_SET_ALL, world.study_a()))
