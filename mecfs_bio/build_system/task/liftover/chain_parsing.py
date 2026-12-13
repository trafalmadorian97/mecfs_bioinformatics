"""
Parse a UCSC chain file into a table of ungapped alignment blocks.

Chain format specification: https://genome.ucsc.edu/goldenPath/help/chain.html.

A chain starts with a header line

    chain score tName tSize tStrand tStart tEnd qName qSize qStrand qStart qEnd id

followed by data lines "size dt dq" and a final line "size". Here size is the length of an
ungapped block, dt the gap on the t (reference, here the liftover source) side before the next
block and dq the gap on the q (query, here the liftover destination) side. Coordinates are 0-based
half-open. When qStrand is "-", q coordinates count from the end of the reverse-complemented
q sequence, so a block at q position p of length size covers the forward-strand interval
[qSize - (p + size), qSize - p).
"""

import gzip
from collections.abc import Iterator
from pathlib import Path
from typing import TextIO

import polars as pl
from attrs import frozen

from mecfs_bio.constants.liftover_constants import (
    CHAIN_DST_CHROM_COL,
    CHAIN_DST_CONTIG_COL,
    CHAIN_DST_START_COL,
    CHAIN_ID_COL,
    CHAIN_REVERSE_COL,
    CHAIN_SCORE_COL,
    CHAIN_SRC_CHROM_COL,
    CHAIN_SRC_END_COL,
    CHAIN_SRC_START_COL,
)

CHAIN_BLOCK_SCHEMA = pl.Schema(
    {
        CHAIN_SRC_CHROM_COL: pl.Int64,
        CHAIN_SRC_START_COL: pl.Int64,
        CHAIN_SRC_END_COL: pl.Int64,
        CHAIN_DST_CONTIG_COL: pl.String,
        CHAIN_DST_CHROM_COL: pl.Int64,
        CHAIN_DST_START_COL: pl.Int64,
        CHAIN_REVERSE_COL: pl.Boolean,
        CHAIN_ID_COL: pl.Int64,
        CHAIN_SCORE_COL: pl.Int64,
    }
)

_X_CHROM_CODE = 23
_NUM_AUTOSOMES = 22

BlockRow = dict[str, int | str | bool | None]


def ucsc_contig_to_chrom(contig: str) -> int | None:
    """
    Convert a UCSC contig name to the repo's chromosome code. chr1-chr22 become 1-22 and chrX
    becomes 23. Every other contig gives None.
    """
    if contig == "chrX":
        return _X_CHROM_CODE
    suffix = contig.removeprefix("chr")
    if suffix != contig and suffix.isdigit() and 1 <= int(suffix) <= _NUM_AUTOSOMES:
        return int(suffix)
    return None


@frozen(slots=True)
class ChainSegments:
    """
    The ungapped blocks of a UCSC chain file, one row per block, restricted to source
    chromosomes 1-22 and X.

    Columns, derived from the chain fields of the UCSC chain format
    (https://genome.ucsc.edu/goldenPath/help/chain.html):
    - src_chrom: repo code (1-22, X = 23) of the header's tName.
    - src_start, src_end: the block on the source, 0-based half-open. The first block starts at
      tStart; each later block starts size + dt after the previous block's start.
    - dst_contig: the header's qName, as written (for example chr6_GL000250v2_alt).
    - dst_chrom: repo code of qName, null when qName is not chr1-chr22 or chrX.
    - dst_start: forward-strand 0-based start of the block on the destination. On the q strand the
      first block starts at qStart and each later block size + dq after the previous one; when
      qStrand is "-" this is converted to forward strand as qSize - (q position + size).
    - reverse: whether qStrand is "-", that is, the block maps the source onto the reverse
      strand of the destination.
    - chain_id, chain_score: the header's id and score.

    Invariants: every block has positive length; rows are sorted by (src_chrom, src_start);
    and blocks are disjoint on the source within each chromosome, across all chains.
    Disjointness means each source position lies in at most one block, so a lookup returns at
    most one destination.
    """

    blocks: pl.DataFrame

    def __attrs_post_init__(self) -> None:
        assert self.blocks.schema == CHAIN_BLOCK_SCHEMA, (
            f"chain block schema {self.blocks.schema} != expected {CHAIN_BLOCK_SCHEMA}"
        )
        empty_blocks = self.blocks.filter(
            pl.col(CHAIN_SRC_END_COL) <= pl.col(CHAIN_SRC_START_COL)
        )
        assert empty_blocks.height == 0, (
            f"chain blocks with non-positive length:\n{empty_blocks.head()}"
        )
        _assert_sorted_and_source_disjoint(self.blocks)


def _assert_sorted_and_source_disjoint(blocks: pl.DataFrame) -> None:
    chrom = pl.col(CHAIN_SRC_CHROM_COL)
    start = pl.col(CHAIN_SRC_START_COL)
    same_chrom = chrom == chrom.shift(1)
    unsorted = blocks.filter(
        (chrom < chrom.shift(1)) | (same_chrom & (start < start.shift(1)))
    )
    assert unsorted.height == 0, (
        f"{unsorted.height} chain blocks are not sorted by "
        f"({CHAIN_SRC_CHROM_COL}, {CHAIN_SRC_START_COL}); first:\n{unsorted.head(1)}"
    )
    previous_end = "previous_src_end"
    previous_chain = "previous_chain_id"
    overlaps = blocks.with_columns(
        pl.col(CHAIN_SRC_END_COL).shift(1).alias(previous_end),
        pl.col(CHAIN_ID_COL).shift(1).alias(previous_chain),
    ).filter(same_chrom & (start < pl.col(previous_end)))
    assert overlaps.height == 0, (
        f"{overlaps.height} chain blocks overlap the previous block on the source; first: "
        f"{overlaps.select(CHAIN_SRC_CHROM_COL, CHAIN_SRC_START_COL, previous_end, CHAIN_ID_COL, previous_chain).row(0, named=True)}. "
        "Overlapping source blocks (multi-hits) are not supported."
    )


@frozen(slots=True)
class _ChainHeader:
    """
    A chain header line, "chain score tName tSize tStrand tStart tEnd qName qSize qStrand
    qStart qEnd id", with tName and qName also converted to repo chromosome codes.

    Fields keep the format's t and q prefixes. UCSC calls t the reference or target and q the
    query. In a liftover chain, t is the source build and q the destination build, so the q
    fields describe the destination.
    """

    score: int
    src_chrom: int | None
    t_start: int
    t_end: int
    q_name: str
    dst_chrom: int | None
    q_size: int
    q_reverse: bool
    q_start: int
    q_end: int
    chain_id: int


@frozen(slots=True)
class _DataLine:
    """
    A chain data line "size dt dq". The chain's last line is "size" alone, with no gap after
    it, and is read as dt = dq = 0.
    """

    size: int
    dt: int
    dq: int
    is_last: bool


def parse_chain(path: Path) -> ChainSegments:
    """
    Read a gzipped or plain UCSC chain file into its block table.

    See https://genome.ucsc.edu/goldenPath/help/chain.html for the format and ChainSegments for
    how each block column derives from the chain fields. Chains whose source contig (tName) is
    not chr1-chr22 or chrX are skipped, including chrY.
    """
    rows: list[BlockRow] = []
    with _open_text(path) as lines:
        for line in lines:
            if not line.strip():
                continue  # blank lines separate chains
            header = _parse_header(line)
            chain_rows = _read_chain_blocks(header, lines)
            if header.src_chrom is not None:
                rows.extend(chain_rows)
    blocks = pl.DataFrame(rows, schema=CHAIN_BLOCK_SCHEMA)
    return ChainSegments(blocks=blocks.sort(CHAIN_SRC_CHROM_COL, CHAIN_SRC_START_COL))


def _read_chain_blocks(header: _ChainHeader, lines: Iterator[str]) -> list[BlockRow]:
    """
    Read the data lines of one chain from lines, up to and including the chain's last line.
    Return one row per alignment block.
    """
    rows: list[BlockRow] = []
    t_pos, q_pos = header.t_start, header.q_start
    for line in lines:
        data = _parse_data_line(line)
        rows.append(_block_row(header, t_pos=t_pos, q_pos=q_pos, size=data.size))
        t_pos += data.size + data.dt
        q_pos += data.size + data.dq
        if data.is_last:
            assert (t_pos, q_pos) == (header.t_end, header.q_end), (
                f"chain {header.chain_id} blocks do not end at tEnd/qEnd"
            )
            return rows
    raise AssertionError(f"chain {header.chain_id} ends before its last line")


def _block_row(header: _ChainHeader, *, t_pos: int, q_pos: int, size: int) -> BlockRow:
    return {
        CHAIN_SRC_CHROM_COL: header.src_chrom,
        CHAIN_SRC_START_COL: t_pos,
        CHAIN_SRC_END_COL: t_pos + size,
        CHAIN_DST_CONTIG_COL: header.q_name,
        CHAIN_DST_CHROM_COL: header.dst_chrom,
        CHAIN_DST_START_COL: header.q_size - (q_pos + size)
        if header.q_reverse
        else q_pos,
        CHAIN_REVERSE_COL: header.q_reverse,
        CHAIN_ID_COL: header.chain_id,
        CHAIN_SCORE_COL: header.score,
    }


def _parse_header(line: str) -> _ChainHeader:
    match line.split():
        case [
            "chain",
            score,
            t_name,
            _t_size,
            "+",
            t_start,
            t_end,
            q_name,
            q_size,
            ("+" | "-") as q_strand,
            q_start,
            q_end,
            chain_id,
        ]:
            return _ChainHeader(
                score=int(score),
                src_chrom=ucsc_contig_to_chrom(t_name),
                t_start=int(t_start),
                t_end=int(t_end),
                q_name=q_name,
                dst_chrom=ucsc_contig_to_chrom(q_name),
                q_size=int(q_size),
                q_reverse=q_strand == "-",
                q_start=int(q_start),
                q_end=int(q_end),
                chain_id=int(chain_id),
            )
        case _:
            raise AssertionError(
                f"expected a chain header with 13 fields and source strand '+': {line!r}"
            )


def _parse_data_line(line: str) -> _DataLine:
    match line.split():
        case [size]:
            return _DataLine(size=int(size), dt=0, dq=0, is_last=True)
        case [size, dt, dq]:
            return _DataLine(size=int(size), dt=int(dt), dq=int(dq), is_last=False)
        case _:
            raise AssertionError(f"malformed chain data line: {line!r}")


def _open_text(path: Path) -> TextIO:
    """
    Open a gzipped or plain text file for reading. Gzip is detected from the file's first two
    bytes.
    """
    with path.open("rb") as raw:
        is_gzip = raw.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if is_gzip else path.open()


def load_chain_segments(path: Path) -> ChainSegments:
    """
    Read a block table written by ChainSegmentsTask. The ChainSegments invariants are checked
    again on load.
    """
    return ChainSegments(blocks=pl.read_parquet(path))
