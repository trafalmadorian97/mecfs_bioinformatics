"""
UCSC liftover chain from hg38 to hg19, pinned by md5.

The md5 equals that of the copy bundled with gwaslab (measured 2026-12-09), so the polars
liftover and gwaslab's liftover use identical chains.
"""

from pathlib import PurePath

from mecfs_bio.build_system.meta.reference_meta.reference_file_meta import (
    ReferenceFileMeta,
)
from mecfs_bio.build_system.task.download_file_task import DownloadFileTask

UCSC_HG38_TO_HG19_CHAIN = DownloadFileTask(
    meta=ReferenceFileMeta(
        id="ucsc_hg38_to_hg19_chain",
        group="liftover_chains",
        sub_group="hg38_to_hg19",
        sub_folder=PurePath("raw"),
        extension=".gz",
        filename="hg38ToHg19.over.chain",
    ),
    url="https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz",
    md5_hash="ff3031d93792f4cbb86af44055efd903",
)
