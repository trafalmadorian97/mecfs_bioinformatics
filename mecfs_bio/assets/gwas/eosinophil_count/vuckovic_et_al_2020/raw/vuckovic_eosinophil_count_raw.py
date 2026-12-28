"""
UK Biobank eosinophil count from Vuckovic et al. (2020), doi:10.1016/j.cell.2020.08.008.

GCST90002381 is the count phenotype. GCST90002382 is the percentage of white cells.
https://www.ebi.ac.uk/gwas/studies/GCST90002381
"""

from pathlib import PurePath

import polars as pl

from mecfs_bio.build_system.meta.asset_id import AssetId
from mecfs_bio.build_system.meta.gwas_summary_file_meta import GWASSummaryDataFileMeta
from mecfs_bio.build_system.meta.read_spec.dataframe_read_spec import (
    DataFrameReadSpec,
    DataFrameTextFormat,
)
from mecfs_bio.build_system.task.download_file_task import DownloadFileTask
from mecfs_bio.constants.gwas_ssf_constants import GWAS_SSF_CHROM_COL

VUCKOVIC_EOSINOPHIL_COUNT_RAW = DownloadFileTask(
    meta=GWASSummaryDataFileMeta(
        id=AssetId("vuckovic_et_al_2020_eosinophil_count_raw"),
        trait="eosinophil_count",
        project="vuckovic_et_al_2020",
        sub_dir="raw",
        project_path=PurePath("GCST90002381.h.tsv.gz"),
        genome_build="38",
        read_spec=DataFrameReadSpec(
            format=DataFrameTextFormat(
                separator="\t",
                null_values=["NA", "."],
                schema_overrides={GWAS_SSF_CHROM_COL: pl.String()},
            ),
        ),
    ),
    url="https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90002001-GCST90003000/GCST90002381/harmonised/GCST90002381.h.tsv.gz",
    md5_hash="1423b8c1e37cca0a73690b6056dc6bd7",
    connections=16,
)
