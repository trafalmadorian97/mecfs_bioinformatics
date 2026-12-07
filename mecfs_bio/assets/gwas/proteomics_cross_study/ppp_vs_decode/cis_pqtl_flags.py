"""
Whether each study has a cis pQTL for a protein, from ST29 of Eldjarn et al. 2023.

ST29 flags each Olink assay (cis pQTL in the UKB British-Irish Olink pQTL scan) and each SomaScan
assay (cis pQTL in the deCODE SomaScan pQTL scan). Each study's assays are mapped to the UniProt
accession that study lists for them, and a protein has a cis pQTL in a study when any of the
study's assays for that accession does. One row per accession of either study; a study's column
is null for an accession none of its ST29-flagged assays carries.
"""

from collections.abc import Mapping

import narwhals as nw

from mecfs_bio.assets.gwas.proteomics_cross_study.ppp_vs_decode.studies import (
    DECODE_STUDY,
    PPP_STUDY,
)
from mecfs_bio.assets.reference_data.research_paper_supplementary_material.eldjarn_et_al_2023.processed.eldjarn_et_al_2023_st29_extracted import (
    ELDJARN_ET_AL_2023_ST29_EXTRACTED,
    ST29_CIS_PQTL_OLINK_COL,
    ST29_CIS_PQTL_SOMA_COL,
    ST29_OLINK_ID_COL,
    ST29_SEQ_ID_COL,
)
from mecfs_bio.build_system.task.dataframe_output import ParquetOutFormat
from mecfs_bio.build_system.task.join_dataframes_task import JoinDataFramesTask
from mecfs_bio.build_system.task.pipes.composite_pipe import CompositePipe
from mecfs_bio.build_system.task.pipes.data_processing_pipe import DataProcessingPipe
from mecfs_bio.build_system.task.pipes.drop_col_pipe import DropColPipe
from mecfs_bio.build_system.task.pipes.drop_null_pipe import DropNullsPipe
from mecfs_bio.build_system.task.pipes.expr_pipe import ExprPipe
from mecfs_bio.build_system.task.pipes.identity_pipe import IdentityPipe
from mecfs_bio.build_system.task.pipes.select_pipe import SelectColPipe
from mecfs_bio.build_system.task.pipes.str_replace_pipe import StrReplacePipe
from mecfs_bio.build_system.task.pipes.uniquepipe import UniquePipe
from mecfs_bio.constants.cross_study_protein_constants import (
    PAIR_UNIPROT_COL,
    study_col,
)

CIS_PQTL_FIELD = "st29_cis_pqtl"
PPP_CIS_PQTL_COL = study_col(PPP_STUDY.study_name, CIS_PQTL_FIELD)
DECODE_CIS_PQTL_COL = study_col(DECODE_STUDY.study_name, CIS_PQTL_FIELD)

_PPP_UNIPROT_COL = study_col(PPP_STUDY.study_name, PAIR_UNIPROT_COL)
_DECODE_UNIPROT_COL = study_col(DECODE_STUDY.study_name, PAIR_UNIPROT_COL)


def _study_cis_pqtl_pipe(
    *,
    st29_assay_col: str,
    st29_flag_col: str,
    assay_to_uniprot: Mapping[str, str],
    uniprot_col: str,
    out_col: str,
    normalize_assay_ids: DataProcessingPipe,
) -> CompositePipe:
    """
    One row per accession of the study's ST29-flagged assays, with whether any of them has a
    cis pQTL.
    """
    assays = tuple(sorted(assay_to_uniprot))
    return CompositePipe(
        [
            DropNullsPipe(subset=[st29_assay_col]),
            normalize_assay_ids,
            SelectColPipe(cols_to_select=[st29_assay_col, st29_flag_col]),
            ExprPipe(
                nw.col(st29_assay_col)
                .replace_strict(
                    assays,
                    tuple(assay_to_uniprot[a] for a in assays),
                    default=None,
                    return_dtype=nw.String(),
                )
                .alias(uniprot_col)
            ),
            DropNullsPipe(subset=[uniprot_col]),
            ExprPipe(
                (nw.col(st29_flag_col) == "Y").any().over(uniprot_col).alias(out_col)
            ),
            SelectColPipe(cols_to_select=[uniprot_col, out_col]),
            UniquePipe(by=[uniprot_col], keep="any"),
        ]
    )


PPP_DECODE_CIS_PQTL_FLAGS = JoinDataFramesTask.create_from_result_df(
    asset_id="ppp_decode_st29_cis_pqtl_flags",
    result_df_task=ELDJARN_ET_AL_2023_ST29_EXTRACTED,
    reference_df_task=ELDJARN_ET_AL_2023_ST29_EXTRACTED,
    how="full",
    left_on=[_PPP_UNIPROT_COL],
    right_on=[_DECODE_UNIPROT_COL],
    out_format=ParquetOutFormat(),
    df_1_pipe=_study_cis_pqtl_pipe(
        st29_assay_col=ST29_OLINK_ID_COL,
        st29_flag_col=ST29_CIS_PQTL_OLINK_COL,
        assay_to_uniprot=PPP_STUDY.assay_to_uniprot(),
        uniprot_col=_PPP_UNIPROT_COL,
        out_col=PPP_CIS_PQTL_COL,
        normalize_assay_ids=IdentityPipe(),
    ),
    df_2_pipe=_study_cis_pqtl_pipe(
        st29_assay_col=ST29_SEQ_ID_COL,
        st29_flag_col=ST29_CIS_PQTL_SOMA_COL,
        assay_to_uniprot=DECODE_STUDY.assay_to_uniprot(),
        uniprot_col=_DECODE_UNIPROT_COL,
        out_col=DECODE_CIS_PQTL_COL,
        # ST29 writes seq ids as 10001_7; the deCODE database uses 10001-7.
        normalize_assay_ids=StrReplacePipe(
            target_column=ST29_SEQ_ID_COL,
            new_column_name=ST29_SEQ_ID_COL,
            replace_what="_",
            replace_with="-",
        ),
    ),
    out_pipe=CompositePipe(
        [
            ExprPipe(
                nw.coalesce(
                    nw.col(_PPP_UNIPROT_COL), nw.col(_DECODE_UNIPROT_COL)
                ).alias(PAIR_UNIPROT_COL)
            ),
            DropColPipe(cols_to_drop=[_PPP_UNIPROT_COL, _DECODE_UNIPROT_COL]),
        ]
    ),
)
