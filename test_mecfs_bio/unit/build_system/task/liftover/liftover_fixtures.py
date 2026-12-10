"""Hand-written UCSC chain files and helpers for liftover tests.

Chain header fields: chain score tName tSize tStrand tStart tEnd qName qSize qStrand qStart
qEnd id; then data lines "size dt dq" and a final "size". The t side is the source build and
the q side the target build. See https://genome.ucsc.edu/goldenPath/help/chain.html.
"""

import tempfile
from collections.abc import Sequence
from functools import cache
from pathlib import Path

import polars as pl
from attrs import frozen

from mecfs_bio.build_system.task.liftover.chain_parsing import (
    ChainSegments,
    parse_chain,
)
from mecfs_bio.build_system.task.liftover.liftover_variants import (
    LiftoverColumns,
    LiftoverOptions,
    liftover_variants,
)
from mecfs_bio.constants.gwaslab_constants import (
    GWASLAB_BETA_COL,
    GWASLAB_CHROM_COL,
    GWASLAB_EFFECT_ALLELE_COL,
    GWASLAB_NON_EFFECT_ALLELE_COL,
    GWASLAB_POS_COL,
)
from mecfs_bio.constants.liftover_constants import LIFTOVER_STATUS_COL

# chr1 [100, 150) -> chr1 500, gap of 10 on the source and 20 on the target,
# then chr1 [160, 230) -> chr1 570.
FORWARD_TWO_BLOCKS = """chain 100 chr1 1000 + 100 230 chr1 1000 + 500 640 1
50 10 20
70

"""

# chr1 [300, 350) on the reverse target strand, q start 200: forward target start
# 1000 - (200 + 50) = 750.
REVERSE_ONE_BLOCK = """chain 100 chr1 1000 + 300 350 chr1 1000 - 200 250 2
50

"""

# chrX [100, 120) -> an alt contig; chrY and a source alt contig are dropped.
NON_PRIMARY = """chain 100 chrX 1000 + 100 120 chr6_GL000250v2_alt 500 + 0 20 3
20

chain 90 chrY 1000 + 100 120 chrY 1000 + 100 120 4
20

chain 80 chr6_ssto_hap7 1000 + 100 120 chr6 1000 + 100 120 5
20

"""

# Two chains whose chr1 source intervals overlap by one base (149).
OVERLAPPING_CHAINS = """chain 100 chr1 1000 + 100 150 chr1 1000 + 100 150 1
50

chain 90 chr1 1000 + 149 200 chr2 1000 + 0 51 2
51

"""

# Block A ends at 150 and block B, in another chain, starts at 150.
ABUTTING_CHAINS = """chain 100 chr1 1000 + 100 150 chr1 1000 + 100 150 1
50

chain 90 chr1 1000 + 150 200 chr2 1000 + 0 50 2
50

"""


def write_chain(path: Path, text: str) -> Path:
    path.write_text(text)
    return path


# Header says tEnd 240 but the blocks end at 230.
INCONSISTENT_END = FORWARD_TWO_BLOCKS.replace("+ 100 230 chr1", "+ 100 240 chr1")

# 0-based half-open source blocks on chr1:
#   [100, 150) -> chr1 500 forward; gap [150, 160); [160, 230) -> chr1 570 forward
#   [300, 350) -> chr1 reverse, forward target start 1000 - (200 + 50) = 750
#   [400, 420) -> chr2 10 forward
#   [450, 470) -> chr6_GL000250v2_alt 0 forward
TOY_CHAIN = (
    FORWARD_TWO_BLOCKS
    + REVERSE_ONE_BLOCK
    + """chain 70 chr1 1000 + 400 420 chr2 1000 + 10 30 3
20

chain 60 chr1 1000 + 450 470 chr6_GL000250v2_alt 500 + 0 20 4
20

"""
)


@cache
def toy_segments() -> ChainSegments:
    with tempfile.TemporaryDirectory() as directory:
        return parse_chain(write_chain(Path(directory) / "toy.chain", TOY_CHAIN))


@frozen(slots=True)
class Row:
    chrom: int
    pos: int | None
    ea: str
    nea: str
    beta: float = 0.1


def snv(chrom: int, pos: int | None, ea: str = "A", nea: str = "G") -> Row:
    return Row(chrom=chrom, pos=pos, ea=ea, nea=nea)


def mnp(chrom: int, pos: int, ea: str, nea: str) -> Row:
    assert len(ea) == len(nea) > 1
    return Row(chrom=chrom, pos=pos, ea=ea, nea=nea)


def indel(chrom: int, pos: int, ea: str, nea: str) -> Row:
    assert len(ea) != len(nea)
    return Row(chrom=chrom, pos=pos, ea=ea, nea=nea)


def frame(rows: Sequence[Row]) -> pl.DataFrame:
    return pl.DataFrame(
        {
            GWASLAB_CHROM_COL: [r.chrom for r in rows],
            GWASLAB_POS_COL: [r.pos for r in rows],
            GWASLAB_EFFECT_ALLELE_COL: [r.ea for r in rows],
            GWASLAB_NON_EFFECT_ALLELE_COL: [r.nea for r in rows],
            GWASLAB_BETA_COL: [r.beta for r in rows],
        },
        schema={
            GWASLAB_CHROM_COL: pl.Int64,
            GWASLAB_POS_COL: pl.Int64,
            GWASLAB_EFFECT_ALLELE_COL: pl.String,
            GWASLAB_NON_EFFECT_ALLELE_COL: pl.String,
            GWASLAB_BETA_COL: pl.Float64,
        },
    )


def lift(
    rows: Sequence[Row], keep_failed: bool = False, allow_cross_chrom: bool = False
) -> pl.DataFrame:
    return liftover_variants(
        frame(rows),
        toy_segments(),
        LiftoverColumns(),
        LiftoverOptions(keep_failed=keep_failed, allow_cross_chrom=allow_cross_chrom),
    )


def statuses(lifted: pl.DataFrame) -> list[str]:
    return lifted[LIFTOVER_STATUS_COL].cast(pl.String).to_list()
