from pathlib import Path, PurePath

import numpy as np
import polars as pl
import pytest

from mecfs_bio.build_system.asset.base_asset import Asset
from mecfs_bio.build_system.asset.directory_asset import DirectoryAsset
from mecfs_bio.build_system.asset.file_asset import FileAsset
from mecfs_bio.build_system.meta.asset_id import AssetId
from mecfs_bio.build_system.meta.read_spec.dataframe_read_spec import (
    DataFrameParquetFormat,
    DataFrameReadSpec,
)
from mecfs_bio.build_system.meta.result_table_meta import ResultTableMeta
from mecfs_bio.build_system.rebuilder.fetch.base_fetch import Fetch
from mecfs_bio.build_system.task.base_task import Task
from mecfs_bio.build_system.task.batched_protein_ldsc.gene_coords import (
    ST3_GENE_CHROM_COL,
    ST3_GENE_END_COL,
    ST3_GENE_START_COL,
    ST3_OLINK_ID_COL,
)
from mecfs_bio.build_system.task.cross_study_protein_ldsc.decode_protein_study import (
    DecodeProteinStudy,
)
from mecfs_bio.build_system.task.cross_study_protein_ldsc.ppp_protein_study import (
    PppProteinStudy,
)
from mecfs_bio.build_system.task.decode_database.build_decode_somascan_protein_task import (
    DECODE_SLIM_FILENAME,
    BuildDecodeSomascanProteinTask,
)
from mecfs_bio.build_system.task.decode_database.decode_somascan_protein import (
    DecodeSomascanProtein,
)
from mecfs_bio.build_system.task.fake_task import FakeTask
from mecfs_bio.build_system.task.ppp_database.build_slim_protein_parquet_task import (
    BuildSlimProteinParquetTask,
    PppProteinFile,
)
from mecfs_bio.build_system.task.ppp_database.protein_sample_size_task import (
    PppProteinRef,
    PppProteinSampleSizeTask,
)
from mecfs_bio.build_system.task.susie_stacked_plot_task import (
    GENE_INFO_CHROM_COL,
    GENE_INFO_END_COL,
    GENE_INFO_ENTREZ_ID_COL,
    GENE_INFO_NAME_COL,
    GENE_INFO_START_COL,
    GENE_INFO_STRAND_COL,
)
from mecfs_bio.build_system.wf.s3_access import S3Endpoint, S3ObjectRef
from mecfs_bio.constants.csf_database_constants import EntrezGeneId, SeqId, UniProtId
from mecfs_bio.constants.gwaslab_constants import (
    GWASLAB_BETA_COL,
    GWASLAB_SAMPLE_SIZE_COLUMN,
    GWASLAB_SE_COL,
)
from mecfs_bio.constants.ppp_database_constants import Oid, SynID
from mecfs_bio.constants.protein_ldsc_constants import (
    PPP_N_GENE_COL,
    PPP_N_OID_COL,
    PPP_N_SAMPLE_SIZE_COL,
    PPP_N_SYNID_COL,
)

_N_ROWS = 100
_ROWS = np.array([5, 2, 7])
_ENDPOINT = S3Endpoint(url="https://fake.example", region="r", credentials_profile="p")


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
    """Assets written to tmp parquet, served by a dict-backed fetch."""

    def __init__(self, tmp_path: Path) -> None:
        self.tmp_path = tmp_path
        self.assets: dict[AssetId, Asset] = {}

    def put_file(self, task: Task, frame: pl.DataFrame) -> None:
        path = self.tmp_path / f"{task.asset_id}.parquet"
        frame.write_parquet(path)
        self.assets[task.asset_id] = FileAsset(path)

    def put_dir(self, task: Task, member: str, frame: pl.DataFrame) -> None:
        directory = self.tmp_path / task.asset_id
        directory.mkdir()
        frame.write_parquet(directory / member)
        self.assets[task.asset_id] = DirectoryAsset(directory)

    @property
    def fetch(self) -> Fetch:
        return lambda asset_id: self.assets[asset_id]


def _decode_protein(
    seq_id: str, entrez: str | None, uniprot: str
) -> DecodeSomascanProtein:
    return DecodeSomascanProtein(
        seq_id=SeqId(seq_id),
        gene_symbol=f"G{seq_id}",
        target_name="t",
        uniprot=UniProtId(uniprot),
        entrez_gene_id=None if entrez is None else EntrezGeneId(entrez),
        ref=S3ObjectRef(endpoint=_ENDPOINT, bucket="b", key=f"{seq_id}.txt.gz"),
        size=1,
        md5="0" * 32,
    )


def _decode_study(store: _Store) -> tuple[DecodeProteinStudy, dict[str, pl.DataFrame]]:
    rng = np.random.default_rng(0)
    index_task = FakeTask(_meta("decode_index"))
    magma_task = FakeTask(_meta("magma"))
    store.put_file(
        magma_task,
        pl.DataFrame(
            {
                GENE_INFO_ENTREZ_ID_COL: [348],
                GENE_INFO_CHROM_COL: ["1"],
                GENE_INFO_START_COL: [15_000_000],
                GENE_INFO_END_COL: [15_010_000],
                GENE_INFO_STRAND_COL: ["+"],
                GENE_INFO_NAME_COL: ["APOE"],
            }
        ),
    )
    protein_tasks = []
    slims = {}
    for seq_id, entrez, uniprot in (("1-1", "348", "P1"), ("2-1", None, "P2")):
        task = BuildDecodeSomascanProteinTask.create(
            index_task=index_task,
            protein=_decode_protein(seq_id, entrez, uniprot),
            asset_id=f"decode_{seq_id}",
            index_name="test",
            group="smp",
        )
        slim = pl.DataFrame(
            {
                GWASLAB_BETA_COL: rng.normal(size=_N_ROWS),
                GWASLAB_SE_COL: rng.uniform(0.5, 1.5, size=_N_ROWS),
                GWASLAB_SAMPLE_SIZE_COLUMN: rng.uniform(30_000, 36_000, size=_N_ROWS),
            }
        ).cast(pl.Float32)
        store.put_dir(task, DECODE_SLIM_FILENAME, slim)
        slims[seq_id] = slim
        protein_tasks.append(task)
    study = DecodeProteinStudy(
        protein_tasks=tuple(protein_tasks),
        index_task=index_task,
        gene_coords_task=magma_task,
    )
    return study, slims


_PPP_PROTEINS = (
    PppProteinFile(
        gene="AAA",
        uniprot="Q1",
        oid=Oid("OID1"),
        version="v1",
        panel="x",
        synid=SynID("syn1"),
    ),
    PppProteinFile(
        gene="BBB",
        uniprot="Q2",
        oid=Oid("OID2"),
        version="v1",
        panel="x",
        synid=SynID("syn2"),
    ),
)


def _ppp_study(store: _Store) -> tuple[PppProteinStudy, dict[str, pl.DataFrame]]:
    rng = np.random.default_rng(1)
    index_task = FakeTask(_meta("ppp_index"))
    st3_task = FakeTask(_meta("st3"))
    store.put_file(
        st3_task,
        pl.DataFrame(
            {
                ST3_OLINK_ID_COL: ["OID1"],
                ST3_GENE_CHROM_COL: ["1"],
                ST3_GENE_START_COL: ["50000"],
                ST3_GENE_END_COL: ["60000"],
            }
        ),
    )
    sample_size_task = PppProteinSampleSizeTask.create(
        asset_id="sample_sizes",
        protein_refs=tuple(
            PppProteinRef(oid=str(p.oid), gene=p.gene, synid=str(p.synid))
            for p in _PPP_PROTEINS
        ),
    )
    store.put_file(
        sample_size_task,
        pl.DataFrame(
            {
                PPP_N_OID_COL: [str(p.oid) for p in _PPP_PROTEINS],
                PPP_N_GENE_COL: [p.gene for p in _PPP_PROTEINS],
                PPP_N_SYNID_COL: [str(p.synid) for p in _PPP_PROTEINS],
                PPP_N_SAMPLE_SIZE_COL: [34_000, 34_000],
            }
        ),
    )
    protein_tasks = []
    slims = {}
    for protein in _PPP_PROTEINS:
        task = BuildSlimProteinParquetTask.create(
            index_task=index_task,
            protein=protein,
            asset_id=f"slim_{protein.oid}",
            index_name="test",
        )
        slim = pl.DataFrame(
            {
                GWASLAB_BETA_COL: rng.normal(size=_N_ROWS),
                GWASLAB_SE_COL: rng.uniform(0.5, 1.5, size=_N_ROWS),
            }
        )
        store.put_file(task, slim)
        slims[str(protein.oid)] = slim
        protein_tasks.append(task)
    study = PppProteinStudy(
        protein_tasks=tuple(protein_tasks),
        index_task=index_task,
        sample_size_task=sample_size_task,
        gene_coords_task=st3_task,
    )
    return study, slims


def _z(slim: pl.DataFrame) -> np.ndarray:
    return slim[GWASLAB_BETA_COL].to_numpy().astype(float) / slim[
        GWASLAB_SE_COL
    ].to_numpy().astype(float)


def test_decode_study_reads_z_and_median_n_at_rows(tmp_path: Path) -> None:
    store = _Store(tmp_path)
    study, slims = _decode_study(store)
    batch = study.read_assays(["2-1", "1-1"], _ROWS, store.fetch)
    assert batch.z.shape == (3, 2)
    assert batch.n.shape == (3, 2)
    for j, seq_id in enumerate(("2-1", "1-1")):
        np.testing.assert_allclose(batch.z[:, j], _z(slims[seq_id])[_ROWS])
        n_at_rows = slims[seq_id][GWASLAB_SAMPLE_SIZE_COLUMN].to_numpy()[_ROWS]
        np.testing.assert_allclose(batch.n[:, j], np.median(n_at_rows.astype(float)))


def test_ppp_study_reads_z_and_constant_n(tmp_path: Path) -> None:
    store = _Store(tmp_path)
    study, slims = _ppp_study(store)
    batch = study.read_assays(["OID2", "OID1"], _ROWS, store.fetch)
    np.testing.assert_allclose(batch.z[:, 0], _z(slims["OID2"])[_ROWS])
    np.testing.assert_allclose(batch.z[:, 1], _z(slims["OID1"])[_ROWS])
    np.testing.assert_array_equal(batch.n, np.full((3, 2), 34_000.0))


def test_unknown_assay_fails(tmp_path: Path) -> None:
    store = _Store(tmp_path)
    study, _ = _ppp_study(store)
    with pytest.raises(AssertionError, match="nope"):
        study.read_assays(["OID1", "nope"], _ROWS, store.fetch)


def test_assay_to_uniprot_and_gene_windows(tmp_path: Path) -> None:
    store = _Store(tmp_path)
    decode, _ = _decode_study(store)
    ppp, _ = _ppp_study(store)
    assert decode.assay_to_uniprot() == {"1-1": "P1", "2-1": "P2"}
    assert ppp.assay_to_uniprot() == {"OID1": "Q1", "OID2": "Q2"}
    assert set(decode.gene_windows(store.fetch)) == {"1-1"}
    assert set(ppp.gene_windows(store.fetch)) == {"OID1"}
    assert ppp.gene_windows(store.fetch)["OID1"].start == 50_000
    assert decode.study_name == "decode"
    assert ppp.study_name == "ppp"
