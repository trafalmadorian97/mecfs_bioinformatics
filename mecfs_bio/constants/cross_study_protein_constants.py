"""
Column names and helpers for comparing proteins measured in two proteomic GWAS studies.

Study-specific columns are named study_col(study_name, field), for example "ppp_h2". Pair-level
columns (one value per assay pair, such as rg) carry no study prefix.
"""

import re

ASSAY_ID_FIELD = "assay_id"
GENE_FIELD = "gene"
H2_FIELD = "h2"
H2_SE_FIELD = "h2_se"
H2_Z_FIELD = "h2_z"
H2_INTERCEPT_FIELD = "h2_intercept"
N_BAR_FIELD = "n_bar"
N_SNPS_FIELD = "n_snps"
UNIPROT_AGREES_FIELD = "uniprot_agrees"

# The generic per-study h2 schema, minus variant_set (which is shared by both studies and so is
# never prefixed).
NORMALIZED_H2_FIELDS: tuple[str, ...] = (
    ASSAY_ID_FIELD,
    GENE_FIELD,
    H2_FIELD,
    H2_SE_FIELD,
    H2_INTERCEPT_FIELD,
    N_BAR_FIELD,
    N_SNPS_FIELD,
)

PAIR_UNIPROT_COL = "uniprot"
# HGNC symbols of the genes encoding the pair's UniProt accession.
PAIR_GENE_SYMBOL_COL = "gene_symbol"
PAIR_IS_REPRESENTATIVE_COL = "is_representative_pair"
H2_DIFF_COL = "h2_diff"
ABS_H2_DIFF_COL = "abs_h2_diff"
H2_DIFF_Z_COL = "h2_diff_z"
RG_COL = "rg"
RG_SE_COL = "rg_se"
RG_Z_COL = "rg_z"
RG_P_COL = "rg_p"
GCOV_COL = "gcov"
GCOV_SE_COL = "gcov_se"
GCOV_INTERCEPT_COL = "gcov_intercept"
GCOV_INTERCEPT_SE_COL = "gcov_intercept_se"
N_SNPS_COV_COL = "n_snps_cov"

# Default minimum h2 z-score, on both studies, for a pair to count as well estimated.
DEFAULT_MIN_H2_Z = 4.0

_STUDY_NAME_PATTERN = re.compile(r"^[a-z][a-z0-9_]*$")


def assert_valid_study_name(name: str) -> None:
    """Fail unless name is lower snake case, so it is safe as a column-name prefix."""
    assert _STUDY_NAME_PATTERN.match(name), (
        f"Study name {name!r} must match {_STUDY_NAME_PATTERN.pattern}"
    )


def assert_distinct_study_names(*, name_a: str, name_b: str) -> None:
    """Fail unless both names are valid and differ, so their prefixed columns cannot collide."""
    assert_valid_study_name(name_a)
    assert_valid_study_name(name_b)
    assert name_a != name_b, (
        f"The two studies must have distinct names, got {name_a!r} twice"
    )


def study_col(study_name: str, field: str) -> str:
    """The column holding field for the given study, e.g. study_col("ppp", "h2") is "ppp_h2"."""
    assert_valid_study_name(study_name)
    return f"{study_name}_{field}"


PPP_HM3_MAX_MLOG10P_COL = "ppp_hm3_max_mlog10p"
DECODE_HM3_MAX_MLOG10P_COL = "decode_hm3_max_mlog10p"
