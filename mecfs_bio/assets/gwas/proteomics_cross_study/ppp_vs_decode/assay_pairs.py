"""
UKB-PPP Olink to deCODE SomaScan assay pairs, from ST29 of Eldjarn et al. 2023.

One row per distinct (OID, SeqId) pair that ST29 lists for the same protein, restricted to assays present
in both HapMap3 databases. Each pair carries ST29's Olink-SomaScan correlation in the deCODE
samples, its confidence tier, whether each study's own UniProt accession for its assay agrees
with ST29's, and a flag marking one representative pair per UniProt accession: the highest
correlation, with missing correlations last and ties broken by the assay ids.
"""

import narwhals

from mecfs_bio.assets.gwas.proteomics_cross_study.ppp_vs_decode.studies import (
    DECODE_STUDY,
    PPP_STUDY,
)
from mecfs_bio.assets.reference_data.research_paper_supplementary_material.eldjarn_et_al_2023.processed.eldjarn_et_al_2023_st29_extracted import (
    ELDJARN_ET_AL_2023_ST29_EXTRACTED,
    ST29_CIS_PQTL_BOTH_HIGH_CORR_COL,
    ST29_CONFIDENCE_TIER_COL,
    ST29_OLINK_ID_COL,
    ST29_OLINK_SMP_CORR_COL,
    ST29_SEQ_ID_COL,
    ST29_TARGETED_SOMA_COL,
    ST29_UNIPROT_COL,
)
from mecfs_bio.build_system.task.cross_study_protein_ldsc.pipe_factories import (
    mark_representative_pair_pipe,
    match_pairs_to_study_pipe,
)
from mecfs_bio.build_system.task.dataframe_output import ParquetOutFormat
from mecfs_bio.build_system.task.pipe_dataframe_task import PipeDataFrameTask
from mecfs_bio.build_system.task.pipes.cast_pipe import CastPipe
from mecfs_bio.build_system.task.pipes.drop_null_pipe import DropNullsPipe
from mecfs_bio.build_system.task.pipes.filter_rows_by_value import FilterRowsByValue
from mecfs_bio.build_system.task.pipes.rename_col_pipe import RenameColPipe
from mecfs_bio.build_system.task.pipes.select_pipe import SelectColPipe
from mecfs_bio.build_system.task.pipes.str_replace_pipe import StrReplacePipe
from mecfs_bio.build_system.task.pipes.uniquepipe import UniquePipe
from mecfs_bio.constants.cross_study_protein_constants import (
    ASSAY_ID_FIELD,
    PAIR_UNIPROT_COL,
    UNIPROT_AGREES_FIELD,
    study_col,
)

PPP_ASSAY_COL = study_col(PPP_STUDY.study_name, ASSAY_ID_FIELD)
DECODE_ASSAY_COL = study_col(DECODE_STUDY.study_name, ASSAY_ID_FIELD)
OLINK_SMP_CORR_COL = "olink_smp_corr"
CONFIDENCE_TIER_COL = "confidence_tier"
CIS_PQTL_BOTH_HIGH_CORR_COL = "cis_pqtl_both_high_corr"

# Pair-level covariates, beyond the two assay ids and uniprot.
PAIR_COVARIATE_COLS = [
    OLINK_SMP_CORR_COL,
    CONFIDENCE_TIER_COL,
    CIS_PQTL_BOTH_HIGH_CORR_COL,
]

_RENAMES = {
    ST29_OLINK_ID_COL: PPP_ASSAY_COL,
    ST29_SEQ_ID_COL: DECODE_ASSAY_COL,
    ST29_UNIPROT_COL: PAIR_UNIPROT_COL,
    ST29_OLINK_SMP_CORR_COL: OLINK_SMP_CORR_COL,
    ST29_CONFIDENCE_TIER_COL: CONFIDENCE_TIER_COL,
    ST29_CIS_PQTL_BOTH_HIGH_CORR_COL: CIS_PQTL_BOTH_HIGH_CORR_COL,
}

PPP_DECODE_ASSAY_PAIRS = PipeDataFrameTask.create(
    source_task=ELDJARN_ET_AL_2023_ST29_EXTRACTED,
    asset_id="ppp_decode_assay_pairs",
    out_format=ParquetOutFormat(),
    backend="polars",
    pipes=[
        DropNullsPipe(subset=[ST29_OLINK_ID_COL, ST29_SEQ_ID_COL]),
        FilterRowsByValue(target_column=ST29_TARGETED_SOMA_COL, valid_values=["Y"]),
        # ST29 writes seq ids as 10001_7; the deCODE database uses 10001-7.
        StrReplacePipe(
            target_column=ST29_SEQ_ID_COL,
            new_column_name=ST29_SEQ_ID_COL,
            replace_what="_",
            replace_with="-",
        ),
        *[RenameColPipe(old_name=old, new_name=new) for old, new in _RENAMES.items()],
        CastPipe(
            target_column=OLINK_SMP_CORR_COL,
            type=narwhals.Float64(),
            new_col_name=OLINK_SMP_CORR_COL,
        ),
        CastPipe(
            target_column=CONFIDENCE_TIER_COL,
            type=narwhals.Int32(),
            new_col_name=CONFIDENCE_TIER_COL,
        ),
        SelectColPipe(cols_to_select=list(_RENAMES.values())),
        # ST29 has rows that differ only in columns not kept here (e.g. "PAV olink"), which
        # become exact duplicates after the select.
        UniquePipe(by=list(_RENAMES.values()), keep="any"),
        match_pairs_to_study_pipe(
            study_name=PPP_STUDY.study_name,
            assay_to_uniprot=PPP_STUDY.assay_to_uniprot(),
        ),
        match_pairs_to_study_pipe(
            study_name=DECODE_STUDY.study_name,
            assay_to_uniprot=DECODE_STUDY.assay_to_uniprot(),
        ),
        mark_representative_pair_pipe(
            group_col=PAIR_UNIPROT_COL,
            rank_col=OLINK_SMP_CORR_COL,
            tie_break_cols=(PPP_ASSAY_COL, DECODE_ASSAY_COL),
        ),
    ],
)

PPP_UNIPROT_AGREES_COL = study_col(PPP_STUDY.study_name, UNIPROT_AGREES_FIELD)
DECODE_UNIPROT_AGREES_COL = study_col(DECODE_STUDY.study_name, UNIPROT_AGREES_FIELD)
