"""
Cross-platform comparison of the exploratory DecodeME colocalizations at the chr12 locus around
the trait lead chr12:123924955 (GRCh38): UKB-PPP Olink (DECODE_ME_PPP_COLOC_EXPLORATORY_2) against
deCODE SomaScan SMP (DECODE_ME_DECODE_SOMASCAN_SMP_COLOC_LEAD_P_1E_5). Both runs define this
locus identically, and each tests every protein with a genome-wide significant pQTL in it.

One row per tested pair of the locus, PPP and deCODE rows matched on the UniProt accession each
study lists for its assay (a full join, so a protein tested on only one platform keeps its row
with nulls for the other). A protein with several assays on one platform gives one row per
assay combination. Null PP.H4 on a platform means the protein was not tested there: either the
platform does not measure it, or it has no genome-wide significant pQTL at the locus. The
display symbol is the HGNC approved symbol of the accession; a multi-protein target, whose
accession field lists several accessions, gets none.
"""

from pathlib import PurePath

import narwhals as nw

from mecfs_bio.asset_generator.protein_coloc_asset_generator import ColocTaskGroup
from mecfs_bio.assets.gwas.me_cfs.decode_me.analysis.decode_me_decode_somascan_coloc_exploratory import (
    DECODE_ME_DECODE_SOMASCAN_SMP_COLOC_LEAD_P_1E_5,
)
from mecfs_bio.assets.gwas.me_cfs.decode_me.analysis.decode_me_ppp_coloc import (
    DECODE_ME_PPP_COLOC_EXPLORATORY_2,
)
from mecfs_bio.assets.gwas.proteomics_cross_study.ppp_vs_decode.studies import (
    DECODE_STUDY,
    PPP_STUDY,
)
from mecfs_bio.assets.reference_data.hgnc.hgnc_complete_set import HGNC_UNIPROT_GENES
from mecfs_bio.build_system.meta.read_spec.dataframe_read_spec import (
    DataFrameParquetFormat,
    DataFrameReadSpec,
)
from mecfs_bio.build_system.task.copy_file_from_directory_task import (
    CopyFileFromDirectoryTask,
)
from mecfs_bio.build_system.task.dataframe_output import (
    ParquetOutFormat,
    ParquetWriteOptions,
)
from mecfs_bio.build_system.task.join_dataframes_task import JoinDataFramesTask
from mecfs_bio.build_system.task.pipes.composite_pipe import CompositePipe
from mecfs_bio.build_system.task.pipes.drop_col_pipe import DropColPipe
from mecfs_bio.build_system.task.pipes.expr_pipe import ExprPipe
from mecfs_bio.build_system.task.pipes.filter_rows_by_value import FilterRowsByValue
from mecfs_bio.build_system.task.pipes.rename_col_pipe import RenameColPipe
from mecfs_bio.build_system.task.pipes.select_pipe import SelectColPipe
from mecfs_bio.build_system.task.pipes.sort_pipe import SortPipe
from mecfs_bio.constants.hgnc_constants import HGNC_SYMBOL_COL, HGNC_UNIPROT_ID_COL
from mecfs_bio.constants.protein_coloc_constants import (
    LOCUS_ID_COL,
    PP_H4_COL,
    PROTEIN_ID_COL,
    RAW_RESULTS_FILENAME,
    STATUS_COL,
    STATUS_TESTED,
    format_locus_id,
)
from mecfs_bio.constants.vocabulary_classes.genomic_interval import GenomicInterval

CHR12_LOCUS_ID = format_locus_id(
    GenomicInterval(chrom=12, start=123_424_955, end=124_424_955)
)

PROTEIN_COL = "protein"
UNIPROT_COL = "uniprot_id"
OLINK_ASSAY_COL = "olink_assay_id"
SOMASCAN_ASSAY_COL = "somascan_assay_id"
PPP_PP_H4_COL = "ppp_pp_h4"
DECODE_PP_H4_COL = "decode_pp_h4"

_PPP_UNIPROT_COL = "ppp_uniprot_id"
_DECODE_UNIPROT_COL = "decode_uniprot_id"
_BEST_PP_H4_COL = "best_pp_h4"

_RAW_RESULTS_READ_SPEC = DataFrameReadSpec(DataFrameParquetFormat())


def _raw_results_task(
    asset_id: str, group: ColocTaskGroup
) -> CopyFileFromDirectoryTask:
    return CopyFileFromDirectoryTask.create_result_table(
        asset_id=asset_id,
        source_directory_task=group.coloc_task,
        path_inside_directory=PurePath(RAW_RESULTS_FILENAME),
        extension=".parquet",
        read_spec=_RAW_RESULTS_READ_SPEC,
    )


def _locus_pairs_pipe(
    *,
    assay_to_uniprot: dict[str, str],
    assay_col: str,
    uniprot_col: str,
    pp_h4_col: str,
) -> CompositePipe:
    """The locus's tested pairs of one run, as (assay id, UniProt accession, PP.H4)."""
    assays = tuple(sorted(assay_to_uniprot))
    return CompositePipe(
        [
            FilterRowsByValue(
                target_column=LOCUS_ID_COL, valid_values=[CHR12_LOCUS_ID]
            ),
            FilterRowsByValue(target_column=STATUS_COL, valid_values=[STATUS_TESTED]),
            ExprPipe(
                nw.col(PROTEIN_ID_COL)
                .replace_strict(assays, tuple(assay_to_uniprot[a] for a in assays))
                .alias(uniprot_col)
            ),
            SelectColPipe(cols_to_select=[PROTEIN_ID_COL, uniprot_col, PP_H4_COL]),
            RenameColPipe(old_name=PROTEIN_ID_COL, new_name=assay_col),
            RenameColPipe(old_name=PP_H4_COL, new_name=pp_h4_col),
        ]
    )


DECODE_ME_PPP_COLOC_EXPLORATORY_2_RAW_RESULTS = _raw_results_task(
    asset_id="decode_me_gwas_1_exploratory_2_ppp_coloc_raw_results",
    group=DECODE_ME_PPP_COLOC_EXPLORATORY_2,
)

DECODE_ME_DECODE_SOMASCAN_SMP_COLOC_LEAD_P_1E_5_RAW_RESULTS = _raw_results_task(
    asset_id="decode_me_gwas_1_lead_p_1e_5_decode_somascan_smp_coloc_raw_results",
    group=DECODE_ME_DECODE_SOMASCAN_SMP_COLOC_LEAD_P_1E_5,
)

DECODE_ME_CHR12_PPP_DECODE_COLOC_PAIRS = JoinDataFramesTask.create_from_result_df(
    asset_id="decode_me_gwas_1_chr12_ppp_decode_coloc_pairs",
    result_df_task=DECODE_ME_PPP_COLOC_EXPLORATORY_2_RAW_RESULTS,
    reference_df_task=DECODE_ME_DECODE_SOMASCAN_SMP_COLOC_LEAD_P_1E_5_RAW_RESULTS,
    how="full",
    left_on=[_PPP_UNIPROT_COL],
    right_on=[_DECODE_UNIPROT_COL],
    out_format=ParquetOutFormat(),
    df_1_pipe=_locus_pairs_pipe(
        assay_to_uniprot=PPP_STUDY.assay_to_uniprot(),
        assay_col=OLINK_ASSAY_COL,
        uniprot_col=_PPP_UNIPROT_COL,
        pp_h4_col=PPP_PP_H4_COL,
    ),
    df_2_pipe=_locus_pairs_pipe(
        assay_to_uniprot=DECODE_STUDY.assay_to_uniprot(),
        assay_col=SOMASCAN_ASSAY_COL,
        uniprot_col=_DECODE_UNIPROT_COL,
        pp_h4_col=DECODE_PP_H4_COL,
    ),
    out_pipe=CompositePipe(
        [
            ExprPipe(
                nw.coalesce(
                    nw.col(_PPP_UNIPROT_COL), nw.col(_DECODE_UNIPROT_COL)
                ).alias(UNIPROT_COL)
            ),
            DropColPipe(cols_to_drop=[_PPP_UNIPROT_COL, _DECODE_UNIPROT_COL]),
        ]
    ),
)

DECODE_ME_CHR12_CROSS_PLATFORM_COLOC_TABLE = JoinDataFramesTask.create_from_result_df(
    asset_id="decode_me_gwas_1_chr12_cross_platform_coloc_table",
    result_df_task=DECODE_ME_CHR12_PPP_DECODE_COLOC_PAIRS,
    reference_df_task=HGNC_UNIPROT_GENES,
    how="left",
    left_on=[UNIPROT_COL],
    right_on=[HGNC_UNIPROT_ID_COL],
    out_format=ParquetOutFormat(ParquetWriteOptions(byte_stream_split_floats=True)),
    df_2_pipe=SelectColPipe(cols_to_select=[HGNC_UNIPROT_ID_COL, HGNC_SYMBOL_COL]),
    out_pipe=CompositePipe(
        [
            RenameColPipe(old_name=HGNC_SYMBOL_COL, new_name=PROTEIN_COL),
            ExprPipe(
                nw.max_horizontal(
                    nw.col(PPP_PP_H4_COL), nw.col(DECODE_PP_H4_COL)
                ).alias(_BEST_PP_H4_COL)
            ),
            SortPipe(by=[_BEST_PP_H4_COL], desc=True),
            SelectColPipe(
                cols_to_select=[
                    PROTEIN_COL,
                    UNIPROT_COL,
                    OLINK_ASSAY_COL,
                    SOMASCAN_ASSAY_COL,
                    PPP_PP_H4_COL,
                    DECODE_PP_H4_COL,
                ]
            ),
        ]
    ),
)
