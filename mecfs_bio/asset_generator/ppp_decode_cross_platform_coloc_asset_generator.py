"""
Asset generator comparing, locus by locus, one trait's colocalization with the UKB-PPP Olink
proteins and with the deCODE SomaScan SMP proteins. Both runs must share the trait and its locus
definition (lead p threshold and MHC handling), so that a locus id names the same window in each.

One row per (locus, protein) candidate pair of either run, at every locus of the runs. PPP and deCODE
pairs are matched on the UniProt accession each study lists for its assay (a full join on locus
and accession), so a protein seen on only one platform keeps its row. A protein with several
assays on one platform gives one row per assay combination. The display symbol is the HGNC
approved symbol of the accession; a multi-protein target, whose accession field lists several
accessions, gets none and matches nothing on the other platform.

Each platform's status column says why its PP.H4 is or is not there:
- tested, not_selected_budget, failed: the pair's status in that run's raw results.
- no_pqtl_in_window: the platform measures the protein (its HapMap3 database has an assay with
  this accession), but no genome-wide significant hit segment of it overlaps the locus window,
  so the run made no candidate pair.
- not_measured: no assay of the platform has this accession.

The outputs are the pairs table and two docs-facing display tables: the full one, and a
filtered one holding only rows with PP.H4 at or above a threshold on at least one platform.
"""

from collections.abc import Iterable, Mapping
from pathlib import PurePath

import narwhals as nw
from attrs import frozen

from mecfs_bio.asset_generator.protein_coloc_asset_generator import ColocTaskGroup
from mecfs_bio.assets.gwas.proteomics_cross_study.ppp_vs_decode.studies import (
    DECODE_STUDY,
    PPP_STUDY,
)
from mecfs_bio.assets.reference_data.hgnc.hgnc_complete_set import HGNC_UNIPROT_GENES
from mecfs_bio.build_system.meta.read_spec.dataframe_read_spec import (
    DataFrameParquetFormat,
    DataFrameReadSpec,
)
from mecfs_bio.build_system.task.base_task import Task
from mecfs_bio.build_system.task.copy_file_from_directory_task import (
    CopyFileFromDirectoryTask,
)
from mecfs_bio.build_system.task.dataframe_output import (
    ParquetOutFormat,
    ParquetWriteOptions,
)
from mecfs_bio.build_system.task.join_dataframes_task import JoinDataFramesTask
from mecfs_bio.build_system.task.pipe_dataframe_task import PipeDataFrameTask
from mecfs_bio.build_system.task.pipes.composite_pipe import CompositePipe
from mecfs_bio.build_system.task.pipes.drop_col_pipe import DropColPipe
from mecfs_bio.build_system.task.pipes.drop_rows_by_value import DropRowsByValue
from mecfs_bio.build_system.task.pipes.expr_pipe import ExprPipe
from mecfs_bio.build_system.task.pipes.filter_rows_by_min_in_col import (
    FilterRowsByMinInCol,
)
from mecfs_bio.build_system.task.pipes.rename_col_pipe import RenameColPipe
from mecfs_bio.build_system.task.pipes.select_pipe import SelectColPipe
from mecfs_bio.build_system.task.pipes.sort_pipe import SortPipe
from mecfs_bio.constants.hgnc_constants import HGNC_SYMBOL_COL, HGNC_UNIPROT_ID_COL
from mecfs_bio.constants.protein_coloc_constants import (
    LOCUS_CHR_COL,
    LOCUS_ID_COL,
    LOCUS_START_COL,
    PP_H4_COL,
    PROTEIN_ID_COL,
    RAW_RESULTS_FILENAME,
    STATUS_COL,
    STATUS_EXCLUDED_MHC,
    STATUS_NO_CANDIDATES,
)

LOCUS_COL = "locus"
# The locus window's chromosome (X as 23) and start, for ordering loci along the genome.
LOCUS_CHROM_COL = "locus_chrom"
LOCUS_START_POS_COL = "locus_start"
PROTEIN_COL = "protein"
UNIPROT_COL = "uniprot_id"
OLINK_ASSAY_COL = "olink_assay_id"
SOMASCAN_ASSAY_COL = "somascan_assay_id"
PPP_PP_H4_COL = "ppp_pp_h4"
DECODE_PP_H4_COL = "decode_pp_h4"
PPP_STATUS_COL = "ppp_status"
DECODE_STATUS_COL = "decode_status"

NO_PQTL_IN_WINDOW = "no_pqtl_in_window"
NOT_MEASURED = "not_measured"

DISPLAY_COLS = [
    LOCUS_COL,
    PROTEIN_COL,
    UNIPROT_COL,
    OLINK_ASSAY_COL,
    SOMASCAN_ASSAY_COL,
    PPP_PP_H4_COL,
    DECODE_PP_H4_COL,
    PPP_STATUS_COL,
    DECODE_STATUS_COL,
]

_BEST_PP_H4_COL = "best_pp_h4"
_RAW_RESULTS_READ_SPEC = DataFrameReadSpec(DataFrameParquetFormat())
_DOCS_PARQUET = ParquetOutFormat(ParquetWriteOptions(byte_stream_split_floats=True))


@frozen(slots=True)
class _PlatformColumns:
    """The names one platform's columns get before the join."""

    locus: str
    chrom: str
    start: str
    uniprot: str
    assay: str
    pp_h4: str
    status: str


_PPP_COLUMNS = _PlatformColumns(
    locus="ppp_locus",
    chrom="ppp_locus_chrom",
    start="ppp_locus_start",
    uniprot="ppp_uniprot_id",
    assay=OLINK_ASSAY_COL,
    pp_h4=PPP_PP_H4_COL,
    status=PPP_STATUS_COL,
)
_DECODE_COLUMNS = _PlatformColumns(
    locus="decode_locus",
    chrom="decode_locus_chrom",
    start="decode_locus_start",
    uniprot="decode_uniprot_id",
    assay=SOMASCAN_ASSAY_COL,
    pp_h4=DECODE_PP_H4_COL,
    status=DECODE_STATUS_COL,
)


@frozen(slots=True)
class CrossPlatformColocTaskGroup:
    """
    pairs_task: every locus's pairs, before the display symbols are added.
    full_display_table: every pair, ordered by locus position (chromosome, then window start)
        and then by the better PP.H4.
    filtered_display_table: the rows of full_display_table with PP.H4 at or above the
        threshold on at least one platform.
    """

    pairs_task: JoinDataFramesTask
    full_display_table: JoinDataFramesTask
    filtered_display_table: PipeDataFrameTask

    def terminal_tasks(self) -> list[Task]:
        return [self.full_display_table, self.filtered_display_table]


def generate_ppp_decode_cross_platform_coloc_tasks(
    base_name: str,
    ppp_group: ColocTaskGroup,
    decode_group: ColocTaskGroup,
    h4_threshold: float = 0.8,
) -> CrossPlatformColocTaskGroup:
    """
    base_name: prefix of the asset ids.
    ppp_group: the trait's UKB-PPP coloc run.
    decode_group: the trait's deCODE SomaScan SMP coloc run.
    h4_threshold: the PP.H4 a row of the filtered display table reaches on some platform.
    """
    assert 0.0 <= h4_threshold <= 1.0, f"h4_threshold must be in [0, 1]: {h4_threshold}"
    pairs_task = JoinDataFramesTask.create_from_result_df(
        asset_id=f"{base_name}_ppp_decode_coloc_pairs",
        result_df_task=_raw_results_task(
            f"{base_name}_ppp_coloc_raw_results", ppp_group
        ),
        reference_df_task=_raw_results_task(
            f"{base_name}_decode_somascan_smp_coloc_raw_results", decode_group
        ),
        how="full",
        left_on=[_PPP_COLUMNS.locus, _PPP_COLUMNS.uniprot],
        right_on=[_DECODE_COLUMNS.locus, _DECODE_COLUMNS.uniprot],
        out_format=ParquetOutFormat(),
        df_1_pipe=_platform_pairs_pipe(
            assay_to_uniprot=PPP_STUDY.assay_to_uniprot(),
            columns=_PPP_COLUMNS,
        ),
        df_2_pipe=_platform_pairs_pipe(
            assay_to_uniprot=DECODE_STUDY.assay_to_uniprot(),
            columns=_DECODE_COLUMNS,
        ),
        out_pipe=_combine_platforms_pipe(),
    )
    table_task = JoinDataFramesTask.create_from_result_df(
        asset_id=f"{base_name}_ppp_decode_coloc_table",
        result_df_task=pairs_task,
        reference_df_task=HGNC_UNIPROT_GENES,
        how="left",
        left_on=[UNIPROT_COL],
        right_on=[HGNC_UNIPROT_ID_COL],
        out_format=_DOCS_PARQUET,
        df_2_pipe=SelectColPipe(cols_to_select=[HGNC_UNIPROT_ID_COL, HGNC_SYMBOL_COL]),
        out_pipe=_display_pipe(),
    )
    return CrossPlatformColocTaskGroup(
        pairs_task=pairs_task,
        full_display_table=table_task,
        filtered_display_table=PipeDataFrameTask.create(
            source_task=table_task,
            asset_id=f"{base_name}_ppp_decode_coloc_table_filtered",
            out_format=_DOCS_PARQUET,
            backend="polars",
            pipes=[
                _best_pp_h4_pipe(),
                FilterRowsByMinInCol(min_value=h4_threshold, col=_BEST_PP_H4_COL),
                SelectColPipe(cols_to_select=DISPLAY_COLS),
            ],
        ),
    )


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


def _platform_pairs_pipe(
    *,
    assay_to_uniprot: Mapping[str, str],
    columns: _PlatformColumns,
) -> CompositePipe:
    """One run's candidate pairs, with each assay's UniProt accession."""
    assays = tuple(sorted(assay_to_uniprot))
    return CompositePipe(
        [
            # Loci without pairs hold one row with no protein.
            DropRowsByValue(
                target_column=STATUS_COL,
                values_to_drop=[STATUS_NO_CANDIDATES, STATUS_EXCLUDED_MHC],
            ),
            ExprPipe(
                nw.col(PROTEIN_ID_COL)
                .replace_strict(assays, tuple(assay_to_uniprot[a] for a in assays))
                .alias(columns.uniprot)
            ),
            SelectColPipe(
                cols_to_select=[
                    LOCUS_ID_COL,
                    LOCUS_CHR_COL,
                    LOCUS_START_COL,
                    PROTEIN_ID_COL,
                    columns.uniprot,
                    PP_H4_COL,
                    STATUS_COL,
                ]
            ),
            RenameColPipe(old_name=LOCUS_ID_COL, new_name=columns.locus),
            RenameColPipe(old_name=LOCUS_CHR_COL, new_name=columns.chrom),
            RenameColPipe(old_name=LOCUS_START_COL, new_name=columns.start),
            RenameColPipe(old_name=PROTEIN_ID_COL, new_name=columns.assay),
            RenameColPipe(old_name=PP_H4_COL, new_name=columns.pp_h4),
            RenameColPipe(old_name=STATUS_COL, new_name=columns.status),
        ]
    )


def _combine_platforms_pipe() -> CompositePipe:
    """Merge the two sides' join keys and give every row a status on both platforms."""
    return CompositePipe(
        [
            ExprPipe(
                nw.coalesce(
                    nw.col(_PPP_COLUMNS.locus), nw.col(_DECODE_COLUMNS.locus)
                ).alias(LOCUS_COL)
            ),
            ExprPipe(
                nw.coalesce(
                    nw.col(_PPP_COLUMNS.chrom), nw.col(_DECODE_COLUMNS.chrom)
                ).alias(LOCUS_CHROM_COL)
            ),
            ExprPipe(
                nw.coalesce(
                    nw.col(_PPP_COLUMNS.start), nw.col(_DECODE_COLUMNS.start)
                ).alias(LOCUS_START_POS_COL)
            ),
            ExprPipe(
                nw.coalesce(
                    nw.col(_PPP_COLUMNS.uniprot), nw.col(_DECODE_COLUMNS.uniprot)
                ).alias(UNIPROT_COL)
            ),
            _fill_status_pipe(
                status_col=PPP_STATUS_COL,
                measured_uniprots=PPP_STUDY.assay_to_uniprot().values(),
            ),
            _fill_status_pipe(
                status_col=DECODE_STATUS_COL,
                measured_uniprots=DECODE_STUDY.assay_to_uniprot().values(),
            ),
            DropColPipe(
                cols_to_drop=[
                    _PPP_COLUMNS.locus,
                    _DECODE_COLUMNS.locus,
                    _PPP_COLUMNS.chrom,
                    _DECODE_COLUMNS.chrom,
                    _PPP_COLUMNS.start,
                    _DECODE_COLUMNS.start,
                    _PPP_COLUMNS.uniprot,
                    _DECODE_COLUMNS.uniprot,
                ]
            ),
        ]
    )


def _fill_status_pipe(*, status_col: str, measured_uniprots: Iterable[str]) -> ExprPipe:
    """A row the platform has no pair for: no_pqtl_in_window if it measures the accession."""
    measured = sorted(set(measured_uniprots))
    return ExprPipe(
        nw.coalesce(
            nw.col(status_col),
            nw.when(nw.col(UNIPROT_COL).is_in(measured))
            .then(nw.lit(NO_PQTL_IN_WINDOW))
            .otherwise(nw.lit(NOT_MEASURED)),
        ).alias(status_col)
    )


def _best_pp_h4_pipe() -> ExprPipe:
    """The better of the two PP.H4 values; null when neither platform tested the pair."""
    return ExprPipe(
        nw.max_horizontal(nw.col(PPP_PP_H4_COL), nw.col(DECODE_PP_H4_COL)).alias(
            _BEST_PP_H4_COL
        )
    )


def _display_pipe() -> CompositePipe:
    """
    Rows ordered by locus position (chromosome, then window start), then by the better of the
    two PP.H4 values, untested last.
    """
    return CompositePipe(
        [
            RenameColPipe(old_name=HGNC_SYMBOL_COL, new_name=PROTEIN_COL),
            _best_pp_h4_pipe(),
            SortPipe(
                by=[
                    LOCUS_CHROM_COL,
                    LOCUS_START_POS_COL,
                    _BEST_PP_H4_COL,
                    UNIPROT_COL,
                ],
                desc=[False, False, True, False],
                nulls_last=True,
            ),
            SelectColPipe(cols_to_select=DISPLAY_COLS),
        ]
    )
