"""
UCSC liftover chain from hg19 to hg38, pinned by md5.

The md5 equals that of the copy bundled with gwaslab (measured 2026-12-09), so the polars
liftover and gwaslab's liftover use identical chains.
"""

from pathlib import PurePath

from mecfs_bio.build_system.meta.reference_meta.reference_file_meta import (
    ReferenceFileMeta,
)
from mecfs_bio.build_system.task.download_file_task import DownloadFileTask

UCSC_HG19_TO_HG38_CHAIN = DownloadFileTask(
    meta=ReferenceFileMeta(
        id="ucsc_hg19_to_hg38_chain",
        group="liftover_chains",
        sub_group="hg19_to_hg38",
        sub_folder=PurePath("raw"),
        extension=".gz",
        filename="hg19ToHg38.over.chain",
    ),
    url="https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz",
    md5_hash="35887f73fe5e2231656504d1f6430900",
)
