"""
Per-pair genetic correlation between UKB-PPP Olink and deCODE SomaScan protein GWAS (cross-study
LDSC on the PPP HapMap3 regression SNP set), for all variants and cis-excluded.

The raw tables hold every pair. The well-estimated views keep pairs with h2 z >= 4 in both
studies and add the pair covariates (Olink-SomaScan correlation, confidence tier, representative
flag, UniProt agreement). The histograms show the rg distribution of the well-estimated views,
and the display tables reduce them to the columns shown on the docs site, with gene symbols.
"""

from mecfs_bio.assets.gwas.proteomics_cross_study.ppp_vs_decode.assay_pairs import (
    DECODE_ASSAY_COL,
    DECODE_UNIPROT_AGREES_COL,
    PAIR_COVARIATE_COLS,
    PPP_ASSAY_COL,
    PPP_DECODE_ASSAY_PAIRS,
    PPP_UNIPROT_AGREES_COL,
)
from mecfs_bio.assets.gwas.proteomics_cross_study.ppp_vs_decode.studies import (
    DECODE_STUDY,
    PPP_STUDY,
)
from mecfs_bio.assets.reference_data.hgnc.hgnc_complete_set import HGNC_UNIPROT_GENES
from mecfs_bio.assets.reference_data.linkage_disequilibrium_score_reference_data.extracted.eur_ld_scores_thousand_genomes_phase_3_v1_consolidated import (
    THOUSAND_GENOME_EUR_LD_REFERENCE_DATA_V1_CONSOLIDATE,
)
from mecfs_bio.build_system.task.cross_study_protein_ldsc.cross_study_rg_task import (
    CrossStudyProteinRgTask,
)
from mecfs_bio.build_system.task.cross_study_protein_ldsc.h2_comparison import (
    cross_study_meta,
)
from mecfs_bio.build_system.task.cross_study_protein_ldsc.pipe_factories import (
    filter_both_studies_h2_z_pipe,
)
from mecfs_bio.build_system.task.cross_study_protein_ldsc.rg_display_table import (
    cross_study_rg_display_table,
)
from mecfs_bio.build_system.task.dataframe_histogram_task import (
    DataFrameHistogramTask,
    HistogramConfig,
)
from mecfs_bio.build_system.task.dataframe_output import ParquetOutFormat
from mecfs_bio.build_system.task.join_dataframes_task import JoinDataFramesTask
from mecfs_bio.build_system.task.pipes.select_pipe import SelectColPipe
from mecfs_bio.constants.cross_study_protein_constants import (
    PAIR_IS_REPRESENTATIVE_COL,
    RG_COL,
)
from mecfs_bio.constants.protein_ldsc_constants import (
    PROTEIN_VARIANT_SET_ALL,
    PROTEIN_VARIANT_SET_CIS_EXCLUDED,
    ProteinVariantSet,
)

_NAMES = dict(study_a_name=PPP_STUDY.study_name, study_b_name=DECODE_STUDY.study_name)


def _rg_task(asset_id: str, variant_set: ProteinVariantSet) -> CrossStudyProteinRgTask:
    return CrossStudyProteinRgTask.create(
        asset_id,
        study_a=PPP_STUDY,
        study_b=DECODE_STUDY,
        pairs_task=PPP_DECODE_ASSAY_PAIRS,
        ld_scores_task=THOUSAND_GENOME_EUR_LD_REFERENCE_DATA_V1_CONSOLIDATE,
        variant_set=variant_set,
    )


def _well_estimated(
    asset_id: str, rg_task: CrossStudyProteinRgTask
) -> JoinDataFramesTask:
    """The rg pairs with h2 z >= 4 in both studies, joined to the pair covariates."""
    keys = [PPP_ASSAY_COL, DECODE_ASSAY_COL]
    return JoinDataFramesTask(
        df_1_task=rg_task,
        df_2_task=PPP_DECODE_ASSAY_PAIRS,
        how="inner",
        left_on=keys,
        right_on=keys,
        meta=cross_study_meta(asset_id, **_NAMES),
        out_format=ParquetOutFormat(),
        df_1_pipe=filter_both_studies_h2_z_pipe(
            study_a=PPP_STUDY.study_name, study_b=DECODE_STUDY.study_name
        ),
        df_2_pipe=SelectColPipe(
            cols_to_select=[
                *keys,
                *PAIR_COVARIATE_COLS,
                PAIR_IS_REPRESENTATIVE_COL,
                PPP_UNIPROT_AGREES_COL,
                DECODE_UNIPROT_AGREES_COL,
            ]
        ),
    )


def _rg_histogram(
    asset_id: str, well_estimated_task: JoinDataFramesTask, variant_set_label: str
) -> DataFrameHistogramTask:
    return DataFrameHistogramTask.create(
        asset_id,
        source_task=well_estimated_task,
        config=HistogramConfig(
            column=RG_COL,
            x_label="Genetic correlation (rg), UKB-PPP Olink vs deCODE SomaScan",
            title=f"Cross-platform protein rg, {variant_set_label} (h² z ≥ 4 in both)",
            reference_lines=(0.0, 1.0),
        ),
    )


def _rg_display_table(asset_id: str, rg_task: JoinDataFramesTask) -> JoinDataFramesTask:
    return cross_study_rg_display_table(
        asset_id,
        rg_task=rg_task,
        uniprot_genes_task=HGNC_UNIPROT_GENES,
        **_NAMES,
    )


PPP_DECODE_RG_ALL_VARIANTS = _rg_task(
    "ppp_decode_rg_all_variants", PROTEIN_VARIANT_SET_ALL
)
PPP_DECODE_RG_CIS_EXCLUDED = _rg_task(
    "ppp_decode_rg_cis_excluded", PROTEIN_VARIANT_SET_CIS_EXCLUDED
)
PPP_DECODE_RG_ALL_VARIANTS_WELL_ESTIMATED = _well_estimated(
    "ppp_decode_rg_all_variants_well_estimated", PPP_DECODE_RG_ALL_VARIANTS
)
PPP_DECODE_RG_CIS_EXCLUDED_WELL_ESTIMATED = _well_estimated(
    "ppp_decode_rg_cis_excluded_well_estimated", PPP_DECODE_RG_CIS_EXCLUDED
)
PPP_DECODE_RG_ALL_VARIANTS_HISTOGRAM = _rg_histogram(
    "ppp_decode_rg_all_variants_histogram",
    PPP_DECODE_RG_ALL_VARIANTS_WELL_ESTIMATED,
    "all variants",
)
PPP_DECODE_RG_CIS_EXCLUDED_HISTOGRAM = _rg_histogram(
    "ppp_decode_rg_cis_excluded_histogram",
    PPP_DECODE_RG_CIS_EXCLUDED_WELL_ESTIMATED,
    "cis variants excluded",
)
PPP_DECODE_RG_ALL_VARIANTS_DISPLAY_TABLE = _rg_display_table(
    "ppp_decode_rg_all_variants_display_table",
    PPP_DECODE_RG_ALL_VARIANTS_WELL_ESTIMATED,
)
PPP_DECODE_RG_CIS_EXCLUDED_DISPLAY_TABLE = _rg_display_table(
    "ppp_decode_rg_cis_excluded_display_table",
    PPP_DECODE_RG_CIS_EXCLUDED_WELL_ESTIMATED,
)
