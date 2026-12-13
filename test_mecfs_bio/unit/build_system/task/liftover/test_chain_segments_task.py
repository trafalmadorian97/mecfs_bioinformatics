from pathlib import Path, PurePath

import pytest

from mecfs_bio.build_system.asset.base_asset import Asset
from mecfs_bio.build_system.asset.file_asset import FileAsset
from mecfs_bio.build_system.meta.asset_id import AssetId
from mecfs_bio.build_system.meta.reference_meta.reference_file_meta import (
    ReferenceFileMeta,
)
from mecfs_bio.build_system.task.fake_task import FakeTask
from mecfs_bio.build_system.task.liftover.chain_parsing import (
    load_chain_segments,
    parse_chain,
)
from mecfs_bio.build_system.task.liftover.chain_segments_task import (
    ChainSegmentsTask,
)
from mecfs_bio.build_system.wf.base_wf import make_wf
from test_mecfs_bio.unit.build_system.task.liftover.liftover_fixtures import (
    FORWARD_TWO_BLOCKS,
    write_chain,
)

_CHAIN_FILE_TASK = FakeTask(
    ReferenceFileMeta(
        group="liftover_chains",
        sub_group="synthetic",
        sub_folder=PurePath("raw"),
        extension=".chain",
        id="chain_file",
    )
)


def test_chain_segments_task_round_trips_through_parquet(tmp_path: Path) -> None:
    chain_path = write_chain(tmp_path / "c.chain", FORWARD_TWO_BLOCKS)
    task = ChainSegmentsTask.create(
        "segments", _CHAIN_FILE_TASK, source_build="19", destination_build="38"
    )

    def fetch(asset_id: AssetId) -> Asset:
        assert asset_id == _CHAIN_FILE_TASK.asset_id
        return FileAsset(chain_path)

    scratch = tmp_path / "scratch"
    scratch.mkdir()
    result = task.execute(scratch_dir=scratch, fetch=fetch, wf=make_wf())
    assert isinstance(result, FileAsset)
    assert load_chain_segments(result.path).blocks.equals(
        parse_chain(chain_path).blocks
    )


def test_same_source_and_destination_build_is_refused() -> None:
    with pytest.raises(AssertionError):
        ChainSegmentsTask.create(
            "segments", _CHAIN_FILE_TASK, source_build="19", destination_build="19"
        )
