import numpy as np
import polars as pl
import pytest

from mecfs_bio.build_system.task.consolidate_ld_scores_task import (
    LD_SCORE_CHROM_COL,
    LD_SCORE_LD_SCORE_COL,
    LD_SCORE_M_5_50_COL,
    LD_SCORE_RSID_COL,
)
from mecfs_bio.build_system.task.cross_study_protein_ldsc.cross_study_context import (
    AlignmentGuards,
    CrossStudyLdscContext,
    build_cross_study_context,
    orient_b,
)
from mecfs_bio.build_system.task.cross_study_protein_ldsc.protein_study import (
    AssayBatch,
)
from mecfs_bio.constants.gwaslab_constants import (
    GWASLAB_CHROM_COL,
    GWASLAB_EFFECT_ALLELE_COL,
    GWASLAB_NON_EFFECT_ALLELE_COL,
    GWASLAB_POS_COL,
    GWASLAB_RSID_COL,
)
from mecfs_bio.constants.ppp_database_constants import PPP_INDEX_IS_STRAND_AMBIGUOUS_COL

_PERMISSIVE = AlignmentGuards(
    min_b_matched_fraction=0.0,
    max_b_allele_mismatch_fraction=1.0,
    min_position_concordance=0.0,
)


def _index(
    rsids: list[str], pos: list[int], ea: list[str], nea: list[str]
) -> pl.DataFrame:
    return pl.DataFrame(
        {
            GWASLAB_CHROM_COL: [1] * len(rsids),
            GWASLAB_POS_COL: pos,
            GWASLAB_RSID_COL: rsids,
            GWASLAB_EFFECT_ALLELE_COL: ea,
            GWASLAB_NON_EFFECT_ALLELE_COL: nea,
            PPP_INDEX_IS_STRAND_AMBIGUOUS_COL: [False] * len(rsids),
        }
    )


def _index_a() -> pl.DataFrame:
    return _index(
        ["rs1", "rs2", "rs3", "rs4", "rs5"],
        [100, 200, 300, 400, 500],
        ["A", "A", "A", "A", "A"],
        ["C", "C", "C", "G", "C"],
    )


def _index_b() -> pl.DataFrame:
    # rs9 is extra; rs5 has a different POS; rs3 is swapped; rs2 agrees; rs4 has other alleles.
    return _index(
        ["rs9", "rs5", "rs3", "rs2", "rs4"],
        [900, 501, 300, 200, 400],
        ["A", "A", "C", "A", "C"],
        ["C", "C", "A", "C", "T"],
    )


def _ld() -> pl.DataFrame:
    rsids = ["rs1", "rs2", "rs3", "rs4", "rs5"]
    return pl.DataFrame(
        {
            LD_SCORE_RSID_COL: rsids,
            LD_SCORE_CHROM_COL: [1] * 5,
            LD_SCORE_LD_SCORE_COL: [1.0, 2.0, 3.0, 4.0, 5.0],
            LD_SCORE_M_5_50_COL: [10.0] * 5,
        }
    )


def _ctx(
    index_b: pl.DataFrame, guards: AlignmentGuards = _PERMISSIVE
) -> CrossStudyLdscContext:
    return build_cross_study_context(
        index_a=_index_a(), index_b=index_b, ld_df=_ld(), build="38", guards=guards
    )


def test_signs_and_row_positions() -> None:
    ctx = _ctx(_index_b())
    np.testing.assert_array_equal(ctx.b_sign, [np.nan, 1.0, -1.0, np.nan, np.nan])
    np.testing.assert_array_equal(ctx.b_row_pos, [-1, 3, 2, -1, -1])
    np.testing.assert_array_equal(ctx.reference.row_pos, [0, 1, 2, 3, 4])


def test_orient_b_flips_and_masks() -> None:
    ctx = _ctx(_index_b())
    # Study B's z read at the gathered rows: row r of B's index has z = 10 + r.
    z_b_rows = 10.0 + ctx.b_read_rows.astype(float)
    batch = AssayBatch(
        z=np.column_stack([z_b_rows, 2 * z_b_rows]),
        n=np.broadcast_to(np.float64(1000.0), (5, 2)),
    )
    oriented = orient_b(ctx, batch)
    np.testing.assert_array_equal(
        oriented.z[:, 0], [np.nan, 13.0, -12.0, np.nan, np.nan]
    )
    np.testing.assert_array_equal(
        oriented.z[:, 1], [np.nan, 26.0, -24.0, np.nan, np.nan]
    )


def test_duplicate_rsid_in_b_fails() -> None:
    index_b = pl.concat(
        [_index_b(), _index_b().filter(pl.col(GWASLAB_RSID_COL) == "rs2")]
    )
    with pytest.raises(AssertionError, match="rs2"):
        _ctx(index_b)


def test_guard_matched_fraction_fires() -> None:
    # 4 of the 5 reference variants are in B.
    with pytest.raises(AssertionError, match="matched"):
        _ctx(_index_b(), AlignmentGuards(min_b_matched_fraction=0.99))


def test_guard_position_concordance_fires() -> None:
    # 3 of the 4 rsID-matched variants share CHR and POS.
    with pytest.raises(AssertionError, match="position"):
        _ctx(
            _index_b(),
            AlignmentGuards(
                min_b_matched_fraction=0.0,
                max_b_allele_mismatch_fraction=1.0,
                min_position_concordance=0.9,
            ),
        )


def test_guard_allele_mismatch_fires() -> None:
    # 1 of the 3 position-concordant variants has alleles that are neither equal nor swapped.
    with pytest.raises(AssertionError, match="allele"):
        _ctx(
            _index_b(),
            AlignmentGuards(
                min_b_matched_fraction=0.0,
                max_b_allele_mismatch_fraction=0.2,
                min_position_concordance=0.0,
            ),
        )
