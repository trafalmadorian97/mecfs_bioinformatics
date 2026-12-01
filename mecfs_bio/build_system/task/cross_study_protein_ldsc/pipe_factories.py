"""
Factories that build cross-study protein pipes from existing generic pipes.

Each factory works out study-prefixed column names and expressions, then returns a pipe composed
of generic pipes. No factory defines a new pipe class.
"""

from collections.abc import Mapping

import narwhals as nw

from mecfs_bio.build_system.task.pipes.composite_pipe import CompositePipe
from mecfs_bio.build_system.task.pipes.drop_col_pipe import DropColPipe
from mecfs_bio.build_system.task.pipes.expr_pipe import ExprPipe
from mecfs_bio.build_system.task.pipes.filter_rows_by_value import FilterRowsByValue
from mecfs_bio.build_system.task.pipes.set_col_pipe import SetColToConstantPipe
from mecfs_bio.build_system.task.pipes.sort_pipe import SortPipe
from mecfs_bio.constants.cross_study_protein_constants import (
    ASSAY_ID_FIELD,
    PAIR_IS_REPRESENTATIVE_COL,
    PAIR_UNIPROT_COL,
    UNIPROT_AGREES_FIELD,
    study_col,
)

_CONSTANT_RANK_COL = "_representative_constant_rank"


def mark_representative_pair_pipe(
    *, group_col: str, rank_col: str | None, tie_break_cols: tuple[str, ...]
) -> CompositePipe:
    """
    Flag exactly one representative row per group in a boolean is_representative_pair column.

    The representative has the highest rank_col value, with nulls ranked last. Ties, and every
    row when rank_col is None, are broken by the smallest tie_break_cols values. Rows are sorted
    by tie_break_cols first; ordinal rank then breaks ties by that row order.
    """
    assert len(tie_break_cols) > 0, "Need at least one tie-break column"
    pre_pipes = []
    post_pipes = []
    if rank_col is None:
        rank_col = _CONSTANT_RANK_COL
        pre_pipes.append(SetColToConstantPipe(col_name=rank_col, constant=0.0))
        post_pipes.append(DropColPipe(cols_to_drop=[rank_col]))
    rank_expr = (
        nw.col(rank_col)
        .fill_null(float("-inf"))
        .rank("ordinal", descending=True)
        .over(group_col)
    )
    return CompositePipe(
        [
            *pre_pipes,
            SortPipe(by=list(tie_break_cols)),
            ExprPipe((rank_expr == 1).alias(PAIR_IS_REPRESENTATIVE_COL)),
            *post_pipes,
        ]
    )


def match_pairs_to_study_pipe(
    *, study_name: str, assay_to_uniprot: Mapping[str, str]
) -> CompositePipe:
    """
    Keep only pairs whose assay for this study is in the study, and flag UniProt agreement.

    Adds {study_name}_uniprot_agrees: whether the study's own UniProt for the assay equals the
    pair's uniprot column.
    """
    assay_col = study_col(study_name, ASSAY_ID_FIELD)
    known = tuple(sorted(assay_to_uniprot))
    uniprots = tuple(assay_to_uniprot[a] for a in known)
    agrees = nw.col(assay_col).replace_strict(known, uniprots) == nw.col(
        PAIR_UNIPROT_COL
    )
    return CompositePipe(
        [
            FilterRowsByValue(target_column=assay_col, valid_values=known),
            ExprPipe(agrees.alias(study_col(study_name, UNIPROT_AGREES_FIELD))),
        ]
    )
