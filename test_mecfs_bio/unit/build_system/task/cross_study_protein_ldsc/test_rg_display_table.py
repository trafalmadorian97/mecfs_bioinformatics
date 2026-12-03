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
from mecfs_bio.build_system.task.cross_study_protein_ldsc.rg_display_table import (
    cross_study_rg_display_table,
)
from mecfs_bio.build_system.task.fake_task import FakeTask
from mecfs_bio.build_system.wf.base_wf import make_wf
from mecfs_bio.constants.hgnc_constants import (
    HGNC_NAME_COL,
    HGNC_SYMBOL_COL,
    HGNC_UNIPROT_ID_COL,
)


def _parquet_task(asset_id: str) -> FakeTask:
    return FakeTask(
        ResultTableMeta(
            id=AssetId(asset_id),
            trait="trait",
            project="project",
            extension=".parquet",
            read_spec=DataFrameReadSpec(DataFrameParquetFormat()),
        )
    )


def test_keeps_rows_and_joins_symbols_of_duplicated_genes(tmp_path: Path) -> None:
    rg = pl.DataFrame(
        {
            "a_assay_id": ["A2", "A1", "A3"],
            "b_assay_id": ["B2", "B1", "B3"],
            "uniprot": ["P2", "P1", "P9"],
            "rg": [0.5, 0.9, 0.1],
            "rg_se": [0.1, 0.1, 0.2],
            "rg_z": [5.0, 9.0, 0.5],
            "rg_p": [1e-6, 1e-9, 0.6],
            "gcov_intercept": [0.0, 0.01, 0.02],
            "gcov_intercept_se": [0.01, 0.01, 0.01],
            "a_h2": [0.1, 0.2, 0.3],
            "a_h2_se": [0.01, 0.02, 0.03],
            "b_h2": [0.4, 0.5, 0.6],
            "b_h2_se": [0.04, 0.05, 0.06],
        }
    )
    genes = pl.DataFrame(
        {
            HGNC_UNIPROT_ID_COL: ["P1", "P2", "P2"],
            HGNC_SYMBOL_COL: ["GENE1", "DEFA1B", "DEFA1"],
            HGNC_NAME_COL: ["one", "two", "two b"],
        }
    )
    paths = {"rg": tmp_path / "rg.parquet", "genes": tmp_path / "genes.parquet"}
    rg.write_parquet(paths["rg"])
    genes.write_parquet(paths["genes"])
    task = cross_study_rg_display_table(
        "display",
        rg_task=_parquet_task("rg"),
        study_a_name="a",
        study_b_name="b",
        uniprot_genes_task=_parquet_task("genes"),
    )

    def fetch(asset_id: AssetId) -> Asset:
        return FileAsset(paths[str(asset_id)])

    scratch = tmp_path / "scratch"
    scratch.mkdir()
    result = task.execute(scratch_dir=scratch, fetch=fetch, wf=make_wf())
    assert isinstance(result, FileAsset)
    table = pl.read_parquet(result.path)

    assert table["a_assay_id"].to_list() == ["A1", "A2", "A3"]
    assert table["gene_symbol"].to_list() == ["GENE1", "DEFA1 | DEFA1B", None]
    assert "rg_z" not in table.columns
