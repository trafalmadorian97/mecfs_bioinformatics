"""Block table of the UCSC hg19 to hg38 liftover chain, for the polars liftover."""

from mecfs_bio.assets.reference_data.liftover_chains.raw.ucsc_hg19_to_hg38_chain import (
    UCSC_HG19_TO_HG38_CHAIN,
)
from mecfs_bio.build_system.task.liftover.chain_segments_task import (
    ChainSegmentsTask,
)

HG19_TO_HG38_CHAIN_SEGMENTS = ChainSegmentsTask.create(
    asset_id="hg19_to_hg38_chain_segments",
    chain_file_task=UCSC_HG19_TO_HG38_CHAIN,
    source_build="19",
    destination_build="38",
)
