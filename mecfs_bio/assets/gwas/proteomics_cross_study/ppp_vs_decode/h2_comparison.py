"""
Per-pair comparison of UKB-PPP Olink and deCODE SomaScan protein SNP heritability (HapMap3 LDSC,
all variants and cis-excluded), and its summary: correlations of the two platforms' h2, and the
distribution of their absolute and standardized differences.
"""

from mecfs_bio.assets.gwas.decode_somascan.decode_somascan_database.hapmap3.hapmap3_decode_smp_heritability import (
    HAPMAP_3_DECODE_SMP_HERITABILITY,
)
from mecfs_bio.assets.gwas.proteomics_cross_study.ppp_vs_decode.assay_pairs import (
    PPP_DECODE_ASSAY_PAIRS,
)
from mecfs_bio.assets.gwas.proteomics_cross_study.ppp_vs_decode.studies import (
    DECODE_STUDY,
    PPP_STUDY,
)
from mecfs_bio.assets.gwas.ukbb_ppp.ppp_database.hapmap3.eur_discovery_hapmap3_ppp_heritability import (
    HAPMAP_3_PPP_HERITABILITY,
)
from mecfs_bio.build_system.task.cross_study_protein_ldsc.h2_comparison import (
    CrossStudyH2SummaryTask,
    cross_study_h2_comparison,
)
from mecfs_bio.build_system.task.pipes.composite_pipe import CompositePipe
from mecfs_bio.build_system.task.pipes.rename_col_pipe import RenameColPipe
from mecfs_bio.build_system.task.pipes.select_pipe import SelectColPipe
from mecfs_bio.constants.cross_study_protein_constants import (
    ASSAY_ID_FIELD,
    H2_INTERCEPT_FIELD,
    NORMALIZED_H2_FIELDS,
)
from mecfs_bio.constants.decode_somascan_constants import DECODE_H2_PROTEIN_ID_COL
from mecfs_bio.constants.protein_ldsc_constants import (
    PROTEIN_H2_INTERCEPT_COL,
    PROTEIN_H2_OID_COL,
    PROTEIN_H2_VARIANT_SET_COL,
)


def _normalize_h2(assay_id_col: str) -> CompositePipe:
    """Rename a protein h2 table's assay id and intercept to the generic schema and keep only
    the generic columns."""
    return CompositePipe(
        [
            RenameColPipe(old_name=assay_id_col, new_name=ASSAY_ID_FIELD),
            RenameColPipe(
                old_name=PROTEIN_H2_INTERCEPT_COL, new_name=H2_INTERCEPT_FIELD
            ),
            SelectColPipe(
                cols_to_select=[*NORMALIZED_H2_FIELDS, PROTEIN_H2_VARIANT_SET_COL]
            ),
        ]
    )


PPP_DECODE_H2_COMPARISON = cross_study_h2_comparison(
    "ppp_decode_h2_comparison",
    pairs_task=PPP_DECODE_ASSAY_PAIRS,
    study_a_name=PPP_STUDY.study_name,
    h2_a_task=HAPMAP_3_PPP_HERITABILITY,
    h2_a_pipe=_normalize_h2(PROTEIN_H2_OID_COL),
    study_b_name=DECODE_STUDY.study_name,
    h2_b_task=HAPMAP_3_DECODE_SMP_HERITABILITY,
    h2_b_pipe=_normalize_h2(DECODE_H2_PROTEIN_ID_COL),
)

PPP_DECODE_H2_SUMMARY = CrossStudyH2SummaryTask.create(
    "ppp_decode_h2_summary",
    comparison_task=PPP_DECODE_H2_COMPARISON,
    study_a_name=PPP_STUDY.study_name,
    study_b_name=DECODE_STUDY.study_name,
)
