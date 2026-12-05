"""
A display table of a cross-study protein rg table, for the docs site: the assay ids, the UniProt
accession and gene symbol, the rg estimate, the cross-trait intercept and each study's h2.
"""

from mecfs_bio.build_system.task.base_task import Task
from mecfs_bio.build_system.task.cross_study_protein_ldsc.h2_comparison import (
    cross_study_meta,
)
from mecfs_bio.build_system.task.dataframe_output import (
    ParquetOutFormat,
    ParquetWriteOptions,
)
from mecfs_bio.build_system.task.join_dataframes_task import JoinDataFramesTask
from mecfs_bio.build_system.task.pipes.composite_pipe import CompositePipe
from mecfs_bio.build_system.task.pipes.join_distinct_values_by_key_pipe import (
    JoinDistinctValuesByKeyPipe,
)
from mecfs_bio.build_system.task.pipes.rename_col_pipe import RenameColPipe
from mecfs_bio.build_system.task.pipes.select_pipe import SelectColPipe
from mecfs_bio.build_system.task.pipes.sort_pipe import SortPipe
from mecfs_bio.constants.cross_study_protein_constants import (
    ASSAY_ID_FIELD,
    GCOV_INTERCEPT_COL,
    GCOV_INTERCEPT_SE_COL,
    H2_FIELD,
    H2_SE_FIELD,
    PAIR_GENE_SYMBOL_COL,
    PAIR_UNIPROT_COL,
    RG_COL,
    RG_P_COL,
    RG_SE_COL,
    assert_distinct_study_names,
    study_col,
)
from mecfs_bio.constants.gene_info_constants import GENE_INFO_SEPARATOR
from mecfs_bio.constants.hgnc_constants import HGNC_SYMBOL_COL, HGNC_UNIPROT_ID_COL


def cross_study_rg_display_table(
    asset_id: str,
    *,
    rg_task: Task,
    study_a_name: str,
    study_b_name: str,
    uniprot_genes_task: Task,
) -> JoinDataFramesTask:
    """
    rg_task: a cross-study rg table (CrossStudyProteinRgTask output, or a filtered view of it)
    with a PAIR_UNIPROT_COL column.
    uniprot_genes_task: the HGNC UniProt-to-gene table (HGNC_UNIPROT_GENES).

    The output keeps every row of rg_task, sorted by the two assay ids. An accession encoded by
    several genes gets their symbols joined by GENE_INFO_SEPARATOR; an accession missing from
    HGNC gets a null symbol.
    """
    assert_distinct_study_names(name_a=study_a_name, name_b=study_b_name)
    assay_cols = [
        study_col(study_a_name, ASSAY_ID_FIELD),
        study_col(study_b_name, ASSAY_ID_FIELD),
    ]
    display_cols = [
        *assay_cols,
        PAIR_UNIPROT_COL,
        PAIR_GENE_SYMBOL_COL,
        RG_COL,
        RG_SE_COL,
        RG_P_COL,
        GCOV_INTERCEPT_COL,
        GCOV_INTERCEPT_SE_COL,
        *[
            study_col(name, field)
            for name in (study_a_name, study_b_name)
            for field in (H2_FIELD, H2_SE_FIELD)
        ],
    ]
    return JoinDataFramesTask(
        df_1_task=rg_task,
        df_2_task=uniprot_genes_task,
        how="left",
        left_on=[PAIR_UNIPROT_COL],
        right_on=[HGNC_UNIPROT_ID_COL],
        meta=cross_study_meta(
            asset_id, study_a_name=study_a_name, study_b_name=study_b_name
        ),
        out_format=ParquetOutFormat(ParquetWriteOptions(byte_stream_split_floats=True)),
        df_2_pipe=CompositePipe(
            [
                JoinDistinctValuesByKeyPipe(
                    key_col=HGNC_UNIPROT_ID_COL,
                    value_col=HGNC_SYMBOL_COL,
                    separator=GENE_INFO_SEPARATOR,
                ),
                RenameColPipe(old_name=HGNC_SYMBOL_COL, new_name=PAIR_GENE_SYMBOL_COL),
            ]
        ),
        out_pipe=CompositePipe(
            [
                SelectColPipe(cols_to_select=display_cols),
                SortPipe(by=[RG_P_COL], desc=False),
            ]
        ),
    )
