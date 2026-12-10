"""Hand-written UCSC chain files and helpers for liftover tests.

Chain header fields: chain score tName tSize tStrand tStart tEnd qName qSize qStrand qStart
qEnd id; then data lines "size dt dq" and a final "size". The t side is the source build and
the q side the target build. See https://genome.ucsc.edu/goldenPath/help/chain.html.
"""

from pathlib import Path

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
