"""
Davies et al. (2018), doi:10.1038/s41467-018-04362-x. UK Biobank reaction time.

The submitted GRCh37 file uses the same build as the European HapMap3 reference.
https://www.ebi.ac.uk/gwas/studies/GCST006268
"""

from pathlib import PurePath

from mecfs_bio.build_system.meta.asset_id import AssetId
from mecfs_bio.build_system.meta.gwas_summary_file_meta import GWASSummaryDataFileMeta
from mecfs_bio.build_system.meta.read_spec.dataframe_read_spec import (
    DataFrameReadSpec,
    DataFrameTextFormat,
)
from mecfs_bio.build_system.task.download_file_task import DownloadFileTask

DAVIES_REACTION_TIME_RAW = DownloadFileTask(
    meta=GWASSummaryDataFileMeta(
        id=AssetId("davies_et_al_2018_reaction_time_raw"),
        trait="reaction_time",
        project="davies_et_al_2018",
        sub_dir="raw",
        project_path=PurePath("Davies2018_UKB_RT_summary_results_29052018.txt"),
        genome_build="19",
        read_spec=DataFrameReadSpec(
            format=DataFrameTextFormat(separator=" ", null_values=["NA"]),
        ),
    ),
    url="https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006268/Davies2018_UKB_RT_summary_results_29052018.txt",
    md5_hash="4503733b53aad4d1078a70fc4e3ae584",
    connections=16,
)
