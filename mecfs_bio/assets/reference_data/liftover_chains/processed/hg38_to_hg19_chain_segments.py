"""Block table of the UCSC hg38 to hg19 liftover chain, for the polars liftover."""

from mecfs_bio.assets.reference_data.liftover_chains.raw.ucsc_hg38_to_hg19_chain import (
    UCSC_HG38_TO_HG19_CHAIN,
)
from mecfs_bio.build_system.task.liftover.chain_segments_task import (
    ChainSegmentsTask,
)

HG38_TO_HG19_CHAIN_SEGMENTS = ChainSegmentsTask.create(
    asset_id="hg38_to_hg19_chain_segments",
    chain_file_task=UCSC_HG38_TO_HG19_CHAIN,
    source_build="38",
    destination_build="19",
)
