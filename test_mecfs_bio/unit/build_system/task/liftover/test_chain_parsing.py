import gzip
from pathlib import Path

import pytest

from mecfs_bio.build_system.task.liftover.chain_parsing import (
    ChainSegments,
    parse_chain,
)
from mecfs_bio.constants.liftover_constants import (
    CHAIN_DST_CHROM_COL,
    CHAIN_DST_CONTIG_COL,
    CHAIN_DST_START_COL,
    CHAIN_REVERSE_COL,
    CHAIN_SRC_CHROM_COL,
    CHAIN_SRC_END_COL,
    CHAIN_SRC_START_COL,
)
from test_mecfs_bio.unit.build_system.task.liftover.liftover_fixtures import (
    ABUTTING_CHAINS,
    FORWARD_TWO_BLOCKS,
    INCONSISTENT_END,
    NON_PRIMARY,
    OVERLAPPING_CHAINS,
    REVERSE_ONE_BLOCK,
    toy_segments,
    write_chain,
)


def test_forward_chain_blocks_advance_by_gaps(tmp_path: Path) -> None:
    segs = parse_chain(write_chain(tmp_path / "c.chain", FORWARD_TWO_BLOCKS))
    rows = segs.blocks.select(
        CHAIN_SRC_START_COL, CHAIN_SRC_END_COL, CHAIN_DST_START_COL
    ).rows()
    assert rows == [(100, 150, 500), (160, 230, 570)]


def test_reverse_chain_stores_forward_destination_start(tmp_path: Path) -> None:
    segs = parse_chain(write_chain(tmp_path / "c.chain", REVERSE_ONE_BLOCK))
    assert segs.blocks[CHAIN_DST_START_COL].to_list() == [750]
    assert segs.blocks[CHAIN_REVERSE_COL].to_list() == [True]


def test_non_primary_destination_has_null_chrom_and_keeps_contig(
    tmp_path: Path,
) -> None:
    segs = parse_chain(write_chain(tmp_path / "c.chain", NON_PRIMARY))
    row = segs.blocks.row(0, named=True)
    assert segs.blocks.height == 1
    assert row[CHAIN_SRC_CHROM_COL] == 23
    assert row[CHAIN_DST_CONTIG_COL] == "chr6_GL000250v2_alt"
    assert row[CHAIN_DST_CHROM_COL] is None


def test_gzipped_chain_parses_like_plain(tmp_path: Path) -> None:
    gz_path = tmp_path / "c.chain.gz"
    with gzip.open(gz_path, "wt") as handle:
        handle.write(FORWARD_TWO_BLOCKS)
    plain = parse_chain(write_chain(tmp_path / "c.chain", FORWARD_TWO_BLOCKS))
    assert parse_chain(gz_path).blocks.equals(plain.blocks)


def test_overlapping_source_blocks_fail(tmp_path: Path) -> None:
    with pytest.raises(AssertionError):
        parse_chain(write_chain(tmp_path / "c.chain", OVERLAPPING_CHAINS))


def test_abutting_source_blocks_are_accepted(tmp_path: Path) -> None:
    segs = parse_chain(write_chain(tmp_path / "c.chain", ABUTTING_CHAINS))
    assert segs.blocks.height == 2


def test_chain_whose_blocks_miss_the_header_end_fails(tmp_path: Path) -> None:
    with pytest.raises(AssertionError):
        parse_chain(write_chain(tmp_path / "c.chain", INCONSISTENT_END))


def test_chains_out_of_order_in_the_file_are_sorted_by_source(tmp_path: Path) -> None:
    later_chain_first = "\n\n".join(reversed(ABUTTING_CHAINS.strip().split("\n\n")))
    segs = parse_chain(write_chain(tmp_path / "c.chain", later_chain_first))
    assert segs.blocks[CHAIN_SRC_START_COL].to_list() == [100, 150]


def test_unsorted_blocks_are_rejected() -> None:
    with pytest.raises(AssertionError):
        ChainSegments(blocks=toy_segments().blocks.reverse())


def test_chain_truncated_before_its_last_line_fails(tmp_path: Path) -> None:
    truncated = FORWARD_TWO_BLOCKS.split("70")[0]
    with pytest.raises(AssertionError):
        parse_chain(write_chain(tmp_path / "c.chain", truncated))
