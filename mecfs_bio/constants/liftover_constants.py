"""
Column names and status vocabulary for the polars liftover.

The LIFTOVER_* columns are added to a lifted variant table. The CHAIN_* columns are those of
the chain block table produced by parse_chain: one row per ungapped alignment block of a
UCSC chain file, in 0-based half-open coordinates.
"""

from typing import Literal

LiftoverStatus = Literal[
    "unsupported_chrom",
    "unmapped",
    "span_broken",
    "cross_chrom",
    "reverse_strand_indel",
    "destination_collision",
    "mapped",
]
"""Per-row liftover outcome. Listed in priority order: a row takes the first that applies."""

LIFTOVER_STATUS_COL = "LIFTOVER_STATUS"
LIFTOVER_SRC_CHROM_COL = "LIFTOVER_SRC_CHROM"
LIFTOVER_SRC_POS_COL = "LIFTOVER_SRC_POS"
LIFTOVER_REVERSE_COL = "LIFTOVER_REVERSE"

SUPPORTED_LIFTOVER_CHROMS: frozenset[int] = frozenset(range(1, 24))
"""Chromosomes 1-22 and X (coded 23). Y, MT and other contigs are not lifted."""

CHAIN_SRC_CHROM_COL = "src_chrom"
CHAIN_SRC_START_COL = "src_start"
CHAIN_SRC_END_COL = "src_end"
CHAIN_DST_CONTIG_COL = "dst_contig"
CHAIN_DST_CHROM_COL = "dst_chrom"
CHAIN_DST_START_COL = "dst_start"
CHAIN_REVERSE_COL = "reverse"
CHAIN_ID_COL = "chain_id"
CHAIN_SCORE_COL = "chain_score"
