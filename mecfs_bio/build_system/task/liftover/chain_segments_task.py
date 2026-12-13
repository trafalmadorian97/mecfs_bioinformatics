"""
Task that parses a UCSC chain file into a cached parquet table of ungapped alignment blocks.

The chain format is specified at https://genome.ucsc.edu/goldenPath/help/chain.html. The block
columns, and how each derives from the chain fields, are documented on ChainSegments.
"""

from pathlib import Path, PurePath

from attrs import frozen

from mecfs_bio.build_system.asset.base_asset import Asset
from mecfs_bio.build_system.asset.file_asset import FileAsset
from mecfs_bio.build_system.meta.read_spec.dataframe_read_spec import (
    DataFrameParquetFormat,
    DataFrameReadSpec,
)
from mecfs_bio.build_system.meta.reference_meta.reference_file_meta import (
    ReferenceFileMeta,
)
from mecfs_bio.build_system.rebuilder.fetch.base_fetch import Fetch
from mecfs_bio.build_system.task.base_task import Task
from mecfs_bio.build_system.task.liftover.chain_parsing import parse_chain
from mecfs_bio.build_system.wf.base_wf import WF
from mecfs_bio.constants.genomic_coordinate_constants import GenomeBuild

CHAIN_BLOCKS_FILENAME = "chain_blocks.parquet"


@frozen(slots=True)
class ChainSegmentsTask(Task):
    """
    Parses the chain file produced by chain_file_task, a liftover chain from source_build to
    destination_build in the UCSC chain format (https://genome.ucsc.edu/goldenPath/help/chain.html),
    and stores its block table. Parsing asserts that blocks are disjoint on the source.
    """

    meta: ReferenceFileMeta
    chain_file_task: Task
    source_build: GenomeBuild
    destination_build: GenomeBuild

    @property
    def deps(self) -> list[Task]:
        return [self.chain_file_task]

    def execute(self, scratch_dir: Path, fetch: Fetch, wf: WF) -> Asset:
        chain_asset = fetch(self.chain_file_task.asset_id)
        assert isinstance(chain_asset, FileAsset), (
            f"expected {self.chain_file_task.asset_id} to be a FileAsset, "
            f"got {type(chain_asset).__name__}"
        )
        out_path = scratch_dir / CHAIN_BLOCKS_FILENAME
        parse_chain(chain_asset.path).blocks.write_parquet(out_path)
        return FileAsset(out_path)

    @classmethod
    def create(
        cls,
        asset_id: str,
        chain_file_task: Task,
        source_build: GenomeBuild,
        destination_build: GenomeBuild,
    ) -> "ChainSegmentsTask":
        assert source_build != destination_build, (
            f"a liftover chain needs different builds, got {source_build} for both"
        )
        return cls(
            meta=ReferenceFileMeta(
                group="liftover_chains",
                sub_group=f"hg{source_build}_to_hg{destination_build}",
                sub_folder=PurePath("processed"),
                id=asset_id,
                extension=".parquet",
                read_spec=DataFrameReadSpec(DataFrameParquetFormat()),
            ),
            chain_file_task=chain_file_task,
            source_build=source_build,
            destination_build=destination_build,
        )
