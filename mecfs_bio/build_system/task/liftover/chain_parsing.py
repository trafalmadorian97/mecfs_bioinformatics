"""
Parse a UCSC chain file into a table of ungapped alignment blocks.

Chain format specification: https://genome.ucsc.edu/goldenPath/help/chain.html.

A chain starts with a header line

    chain score tName tSize tStrand tStart tEnd qName qSize qStrand qStart qEnd id

followed by data lines "size dt dq" and a final line "size". Here size is the length of an
ungapped block, dt the gap on the t (reference, here the liftover source) side before the next
block and dq the gap on the q (query, here the liftover target) side. Coordinates are 0-based
half-open. When qStrand is "-", q coordinates count from the end of the reverse-complemented
q sequence, so a block at q position p of length size covers the forward-strand interval
[qSize - (p + size), qSize - p).
"""

import gzip
from collections.abc import Iterator
from pathlib import Path

import polars as pl
from attrs import frozen

from mecfs_bio.constants.liftover_constants import (
    CHAIN_ID_COL,
    CHAIN_REVERSE_COL,
    CHAIN_SCORE_COL,
    CHAIN_SRC_CHROM_COL,
    CHAIN_SRC_END_COL,
    CHAIN_SRC_START_COL,
    CHAIN_TGT_CHROM_COL,
    CHAIN_TGT_CONTIG_COL,
    CHAIN_TGT_START_COL,
)

CHAIN_BLOCK_SCHEMA = pl.Schema(
    {
        CHAIN_SRC_CHROM_COL: pl.Int64,
        CHAIN_SRC_START_COL: pl.Int64,
        CHAIN_SRC_END_COL: pl.Int64,
        CHAIN_TGT_CONTIG_COL: pl.String,
        CHAIN_TGT_CHROM_COL: pl.Int64,
        CHAIN_TGT_START_COL: pl.Int64,
        CHAIN_REVERSE_COL: pl.Boolean,
        CHAIN_ID_COL: pl.Int64,
        CHAIN_SCORE_COL: pl.Int64,
    }
)

_X_CHROM_CODE = 23
_NUM_AUTOSOMES = 22
_HEADER_FIELD_COUNT = 13


def ucsc_contig_to_chrom(contig: str) -> int | None:
    """Repo chromosome code of a UCSC contig name: chr1-chr22 to 1-22, chrX to 23, else None."""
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
    - tgt_contig: the header's qName, as written (for example chr6_GL000250v2_alt).
    - tgt_chrom: repo code of qName, null when qName is not chr1-chr22 or chrX.
    - tgt_start: forward-strand 0-based start of the block on the target. On the q strand the
      first block starts at qStart and each later block size + dq after the previous one; when
      qStrand is "-" this is converted to forward strand as qSize - (q position + size).
    - reverse: whether qStrand is "-", that is, the block maps the source onto the reverse
      strand of the target.
    - chain_id, chain_score: the header's id and score.

    Invariants: every block has positive length, and blocks are disjoint on the source within
    each chromosome, across all chains. Disjointness means each source position lies in at
    most one block, so a lookup returns at most one target.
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
        _assert_source_disjoint(self.blocks)


def _assert_source_disjoint(blocks: pl.DataFrame) -> None:
    previous_end = "previous_src_end"
    previous_chain = "previous_chain_id"
    overlaps = (
        blocks.sort(CHAIN_SRC_CHROM_COL, CHAIN_SRC_START_COL)
        .with_columns(
            pl.col(CHAIN_SRC_END_COL)
            .shift(1)
            .over(CHAIN_SRC_CHROM_COL)
            .alias(previous_end),
            pl.col(CHAIN_ID_COL)
            .shift(1)
            .over(CHAIN_SRC_CHROM_COL)
            .alias(previous_chain),
        )
        .filter(pl.col(CHAIN_SRC_START_COL) < pl.col(previous_end))
    )
    assert overlaps.height == 0, (
        f"{overlaps.height} chain blocks overlap the previous block on the source; first: "
        f"{overlaps.select(CHAIN_SRC_CHROM_COL, CHAIN_SRC_START_COL, previous_end, CHAIN_ID_COL, previous_chain).row(0, named=True)}. "
        "Overlapping source blocks (multi-hits) are not supported."
    )


def _open_text(path: Path) -> Iterator[str]:
    with path.open("rb") as raw:
        is_gzip = raw.read(2) == b"\x1f\x8b"
    opener = gzip.open if is_gzip else open
    with opener(path, "rt") as handle:
        yield from handle


def parse_chain(path: Path) -> ChainSegments:
    """
    Read a gzipped or plain UCSC chain file into its block table.

    See https://genome.ucsc.edu/goldenPath/help/chain.html for the format and ChainSegments for
    how each block column derives from the chain fields. Chains whose source contig (tName) is
    not chr1-chr22 or chrX are skipped, including chrY.
    """
    columns: dict[str, list[int | str | bool | None]] = {
        name: [] for name in CHAIN_BLOCK_SCHEMA.names()
    }
    header: list[str] | None = None
    src_pos = 0
    q_pos = 0
    for line in _open_text(path):
        fields = line.split()
        if not fields:
            continue
        if fields[0] == "chain":
            assert len(fields) == _HEADER_FIELD_COUNT, (
                f"malformed chain header: {line!r}"
            )
            assert fields[4] == "+", f"source strand must be '+': {line!r}"
            header = fields
            src_pos = int(fields[5])
            q_pos = int(fields[10])
            continue
        assert header is not None, f"chain data line before any header: {line!r}"
        size = int(fields[0])
        src_chrom = ucsc_contig_to_chrom(header[2])
        if src_chrom is not None:
            reverse = header[9] == "-"
            q_size = int(header[8])
            columns[CHAIN_SRC_CHROM_COL].append(src_chrom)
            columns[CHAIN_SRC_START_COL].append(src_pos)
            columns[CHAIN_SRC_END_COL].append(src_pos + size)
            columns[CHAIN_TGT_CONTIG_COL].append(header[7])
            columns[CHAIN_TGT_CHROM_COL].append(ucsc_contig_to_chrom(header[7]))
            columns[CHAIN_TGT_START_COL].append(
                q_size - (q_pos + size) if reverse else q_pos
            )
            columns[CHAIN_REVERSE_COL].append(reverse)
            columns[CHAIN_ID_COL].append(int(header[12]))
            columns[CHAIN_SCORE_COL].append(int(header[1]))
        assert len(fields) in (1, 3), f"malformed chain data line: {line!r}"
        if len(fields) == 3:
            src_pos += size + int(fields[1])
            q_pos += size + int(fields[2])
        else:
            assert (src_pos + size, q_pos + size) == (
                int(header[6]),
                int(header[11]),
            ), f"chain {header[12]} blocks do not end at tEnd/qEnd"
            header = None
    return ChainSegments(blocks=pl.DataFrame(columns, schema=CHAIN_BLOCK_SCHEMA))


def load_chain_segments(path: Path) -> ChainSegments:
    """Read a block table written by ChainSegmentsTask; the invariants are rechecked."""
    return ChainSegments(blocks=pl.read_parquet(path))
