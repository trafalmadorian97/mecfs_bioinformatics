import polars as pl
import pytest

from mecfs_bio.build_system.task.cross_study_protein_ldsc.pipe_factories import (
    mark_representative_pair_pipe,
    match_pairs_to_study_pipe,
)
from mecfs_bio.constants.cross_study_protein_constants import (
    H2_FIELD,
    PAIR_IS_REPRESENTATIVE_COL,
    assert_distinct_study_names,
    assert_valid_study_name,
    study_col,
)


def _pairs() -> pl.DataFrame:
    return pl.DataFrame(
        {
            "uniprot": ["P1", "P1", "P1", "P2", "P2", "P3"],
            "x_assay_id": ["o1", "o1", "o2", "o3", "o3", "o4"],
            # P2 rows are deliberately out of tie-break order.
            "y_assay_id": ["s1", "s2", "s3", "s5", "s4", "s6"],
            "corr": [0.2, 0.6, None, None, None, 0.1],
        }
    )


def _representatives(out: pl.DataFrame) -> list[str]:
    return out.filter(pl.col(PAIR_IS_REPRESENTATIVE_COL))["y_assay_id"].sort().to_list()


def test_representative_is_highest_rank_nulls_last_ties_by_ids() -> None:
    out = mark_representative_pair_pipe(
        group_col="uniprot",
        rank_col="corr",
        tie_break_cols=("x_assay_id", "y_assay_id"),
    ).process_eager_polars(_pairs().reverse())
    assert _representatives(out) == ["s2", "s4", "s6"]
    assert out.height == 6


def test_representative_without_rank_col_uses_tie_break() -> None:
    out = mark_representative_pair_pipe(
        group_col="uniprot", rank_col=None, tie_break_cols=("x_assay_id", "y_assay_id")
    ).process_eager_polars(_pairs().reverse())
    assert _representatives(out) == ["s1", "s4", "s6"]
    assert out.columns == [*_pairs().columns, PAIR_IS_REPRESENTATIVE_COL]


def test_match_pairs_drops_unknown_assays_and_flags_uniprot_agreement() -> None:
    df = pl.DataFrame({"uniprot": ["P1", "P2", "P3"], "x_assay_id": ["o1", "o2", "o9"]})
    out = match_pairs_to_study_pipe(
        study_name="x", assay_to_uniprot={"o1": "P1", "o2": "Q2"}
    ).process_eager_polars(df)
    assert out["x_assay_id"].to_list() == ["o1", "o2"]
    assert out["x_uniprot_agrees"].to_list() == [True, False]


def test_study_name_validation() -> None:
    assert study_col("ppp", H2_FIELD) == "ppp_h2"
    with pytest.raises(AssertionError):
        assert_valid_study_name("PPP")
    with pytest.raises(AssertionError):
        assert_distinct_study_names(name_a="x", name_b="x")
