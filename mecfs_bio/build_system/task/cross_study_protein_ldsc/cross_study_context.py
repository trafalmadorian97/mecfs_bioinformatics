"""
Align a second study's variant index (study B) onto the LDSC regression context of a first
study's index (study A), so that both studies' z-scores can be regressed on one SNP set.

The reference context is study A's ProteinLdscContext (A's index joined to the LD scores,
genome-sorted). Each reference variant is looked up in B's index by rsID. A match counts only
when CHR and POS agree and B's (EA, NEA) is A's pair, either as is (sign +1) or swapped (sign -1);
anything else leaves the variant absent for B. B's z-scores are then oriented to A's effect
allele by multiplying by the sign.
"""

import numpy as np
import polars as pl
import structlog
from attrs import frozen

from mecfs_bio.build_system.task.batched_protein_ldsc.protein_ldsc_context import (
    ProteinLdscContext,
    build_protein_ldsc_context,
)
from mecfs_bio.build_system.task.cross_study_protein_ldsc.protein_study import (
    AssayBatch,
)
from mecfs_bio.constants.genomic_coordinate_constants import GenomeBuild
from mecfs_bio.constants.gwaslab_constants import (
    GWASLAB_CHROM_COL,
    GWASLAB_EFFECT_ALLELE_COL,
    GWASLAB_NON_EFFECT_ALLELE_COL,
    GWASLAB_POS_COL,
    GWASLAB_RSID_COL,
)

logger = structlog.get_logger()

_REF_ORDER_COL = "_ref_order"
_B_ROW_COL = "_b_row"
_B_SUFFIX = "_b"


@frozen(slots=True)
class CrossStudyLdscContext:
    """
    reference: study A's regression context (S variants, genome-sorted).
    b_row_pos: (S,) int64. Row of each reference variant in study B's index, -1 where B lacks it.
    b_sign: (S,) float. +1 where B's effect allele is A's, -1 where swapped, NaN where absent.
    """

    reference: ProteinLdscContext
    b_row_pos: np.ndarray
    b_sign: np.ndarray

    def __attrs_post_init__(self) -> None:
        s = self.reference.n_snps
        assert self.b_row_pos.shape == (s,), f"b_row_pos must be ({s},)"
        assert self.b_sign.shape == (s,), f"b_sign must be ({s},)"
        assert self.b_row_pos.dtype.kind == "i", "b_row_pos must be int"
        assert self.b_sign.dtype.kind == "f", "b_sign must be float"
        absent = self.b_row_pos < 0
        assert np.all(np.isnan(self.b_sign[absent])), "b_sign must be NaN where absent"
        assert np.all(np.isin(self.b_sign[~absent], (-1.0, 1.0))), (
            "b_sign must be +1 or -1 where present"
        )

    @property
    def b_read_rows(self) -> np.ndarray:
        """Rows of B's index to read.

        Returns: (S,) int64. b_row_pos, with 0 standing in where absent (those rows are masked
            by orient_b).
        """
        return np.where(self.b_row_pos >= 0, self.b_row_pos, 0)


@frozen(slots=True)
class AlignmentGuards:
    """
    min_b_matched_fraction: least fraction of reference variants whose rsID is in B's index.
    max_b_allele_mismatch_fraction: most fraction of position-concordant matches whose alleles
        are neither A's nor swapped.
    min_position_concordance: least fraction of rsID matches with the same CHR and POS.
    """

    min_b_matched_fraction: float = 0.9
    max_b_allele_mismatch_fraction: float = 0.01
    min_position_concordance: float = 0.999


def build_cross_study_context(
    *,
    index_a: pl.DataFrame,
    index_b: pl.DataFrame,
    ld_df: pl.DataFrame,
    build: GenomeBuild,
    guards: AlignmentGuards,
) -> CrossStudyLdscContext:
    """
    index_a, index_b: the two studies' variant indexes in their canonical row orders, with CHR,
        POS, rsID, EA and NEA (index_a also needs is_strand_ambiguous). Both must use build.
    ld_df: consolidated reference LD scores (CHR, SNP, L2, M_5_50).
    Fails with an AssertionError if B has duplicate rsIDs or any guard is violated.
    """
    reference = build_protein_ldsc_context(index_df=index_a, ld_df=ld_df, build=build)
    _assert_unique_rsids(index_b)
    joined = _join_reference_to_b(index_a, reference, index_b)
    assert joined.height == reference.n_snps, (
        f"Joining the reference to B changed the variant count from {reference.n_snps} to "
        f"{joined.height}; are rsIDs unique in study A's index?"
    )
    _check_guards(joined, guards)
    sign = joined["sign"].to_numpy().astype(float)
    b_row = joined[_B_ROW_COL].fill_null(-1).to_numpy().astype(np.int64)
    return CrossStudyLdscContext(
        reference=reference,
        b_row_pos=np.where(np.isnan(sign), -1, b_row).astype(np.int64),
        b_sign=sign,
    )


def orient_b(ctx: CrossStudyLdscContext, batch: AssayBatch) -> AssayBatch:
    """Orient B's batch, read at ctx.b_read_rows, to A's effect allele; NaN where B lacks the
    variant. N is passed through unchanged."""
    assert batch.z.shape[0] == ctx.reference.n_snps, (
        f"batch has {batch.z.shape[0]} rows, expected {ctx.reference.n_snps}"
    )
    return AssayBatch(z=batch.z * ctx.b_sign[:, None], n=batch.n)


def _assert_unique_rsids(index_b: pl.DataFrame) -> None:
    dups = (
        index_b.group_by(GWASLAB_RSID_COL)
        .len()
        .filter(pl.col("len") > 1)[GWASLAB_RSID_COL]
        .sort()
        .head(5)
        .to_list()
    )
    assert not dups, f"Study B's index has duplicate rsIDs, e.g. {dups}"


def _join_reference_to_b(
    index_a: pl.DataFrame, reference: ProteinLdscContext, index_b: pl.DataFrame
) -> pl.DataFrame:
    """One row per reference variant, in reference order, with B's row and the sign."""
    cols = [
        GWASLAB_RSID_COL,
        GWASLAB_CHROM_COL,
        GWASLAB_POS_COL,
        GWASLAB_EFFECT_ALLELE_COL,
        GWASLAB_NON_EFFECT_ALLELE_COL,
    ]
    ref = (
        index_a.select(cols)[reference.row_pos]
        .with_row_index(_REF_ORDER_COL)
        .with_columns(
            pl.col(GWASLAB_CHROM_COL).cast(pl.Int64),
            pl.col(GWASLAB_POS_COL).cast(pl.Int64),
        )
    )
    b = (
        index_b.select(cols)
        .with_row_index(_B_ROW_COL)
        .with_columns(
            pl.col(GWASLAB_CHROM_COL).cast(pl.Int64),
            pl.col(GWASLAB_POS_COL).cast(pl.Int64),
        )
    )
    joined = ref.join(b, on=GWASLAB_RSID_COL, how="left", suffix=_B_SUFFIX).sort(
        _REF_ORDER_COL
    )
    ea, nea = GWASLAB_EFFECT_ALLELE_COL, GWASLAB_NON_EFFECT_ALLELE_COL
    matched = pl.col(_B_ROW_COL).is_not_null()
    same_pos = (pl.col(GWASLAB_CHROM_COL) == pl.col(GWASLAB_CHROM_COL + _B_SUFFIX)) & (
        pl.col(GWASLAB_POS_COL) == pl.col(GWASLAB_POS_COL + _B_SUFFIX)
    )
    same = (pl.col(ea) == pl.col(ea + _B_SUFFIX)) & (
        pl.col(nea) == pl.col(nea + _B_SUFFIX)
    )
    swapped = (pl.col(ea) == pl.col(nea + _B_SUFFIX)) & (
        pl.col(nea) == pl.col(ea + _B_SUFFIX)
    )
    return joined.with_columns(
        matched.alias("matched"),
        (matched & same_pos).fill_null(False).alias("same_pos"),
        (matched & same_pos & ~same & ~swapped).fill_null(False).alias("allele_bad"),
        pl.when(matched & same_pos & same)
        .then(1.0)
        .when(matched & same_pos & swapped)
        .then(-1.0)
        .otherwise(None)
        .fill_null(float("nan"))
        .alias("sign"),
    )


def _check_guards(joined: pl.DataFrame, guards: AlignmentGuards) -> None:
    n_ref = joined.height
    n_matched = int(joined["matched"].sum())
    n_same_pos = int(joined["same_pos"].sum())
    n_allele_bad = int(joined["allele_bad"].sum())
    matched_fraction = n_matched / max(n_ref, 1)
    position_concordance = n_same_pos / max(n_matched, 1)
    allele_mismatch = n_allele_bad / max(n_same_pos, 1)
    logger.info(
        "aligned study B to reference",
        n_reference=n_ref,
        matched_fraction=matched_fraction,
        position_concordance=position_concordance,
        allele_mismatch_fraction=allele_mismatch,
    )
    assert matched_fraction >= guards.min_b_matched_fraction, (
        f"Only {matched_fraction:.4f} of reference variants matched B's index by rsID "
        f"(minimum {guards.min_b_matched_fraction})"
    )
    assert position_concordance >= guards.min_position_concordance, (
        f"Only {position_concordance:.4f} of rsID matches share CHR and position "
        f"(minimum {guards.min_position_concordance}); are both indexes on the same build?"
    )
    assert allele_mismatch <= guards.max_b_allele_mismatch_fraction, (
        f"{allele_mismatch:.4f} of position-concordant matches have alleles that are neither "
        f"equal nor swapped (maximum {guards.max_b_allele_mismatch_fraction})"
    )
