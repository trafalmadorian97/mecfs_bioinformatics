"""
Compare per-protein SNP heritability between two proteomic GWAS studies.

cross_study_h2_comparison builds a two-step join: the assay pairs table joined to study A's h2
table on A's assay id, then to study B's h2 table on (B's assay id, variant_set). Each study's
h2 table is first normalized to the generic schema (assay_id, gene, variant_set, h2, h2_se,
h2_intercept, n_bar, n_snps) by a caller-supplied pipe, then its columns are prefixed with the
study name. The result carries the h2 difference, its absolute value and the standardized
difference h2_diff_z = (h2_a - h2_b) / sqrt(se_a^2 + se_b^2), valid because the two studies'
samples are independent.

CrossStudyH2SummaryTask summarizes the comparison per (variant_set, subset).
"""

from pathlib import Path, PurePath
from typing import Self

import numpy as np
import polars as pl
from attrs import frozen
from scipy.stats import pearsonr, spearmanr

from mecfs_bio.build_system.asset.base_asset import Asset
from mecfs_bio.build_system.asset.file_asset import FileAsset
from mecfs_bio.build_system.meta.asset_id import AssetId
from mecfs_bio.build_system.meta.meta import Meta
from mecfs_bio.build_system.meta.read_spec.dataframe_read_spec import (
    DataFrameParquetFormat,
    DataFrameReadSpec,
)
from mecfs_bio.build_system.meta.result_table_meta import ResultTableMeta
from mecfs_bio.build_system.rebuilder.fetch.base_fetch import Fetch
from mecfs_bio.build_system.task.base_task import GeneratingTask, Task
from mecfs_bio.build_system.task.batched_protein_ldsc.heritability_common import (
    read_table,
)
from mecfs_bio.build_system.task.cross_study_protein_ldsc.pipe_factories import (
    filter_both_studies_h2_z_pipe,
    h2_difference_pipe,
    prefix_columns_pipe,
)
from mecfs_bio.build_system.task.dataframe_output import ParquetOutFormat
from mecfs_bio.build_system.task.join_dataframes_task import JoinDataFramesTask
from mecfs_bio.build_system.task.pipes.composite_pipe import CompositePipe
from mecfs_bio.build_system.task.pipes.data_processing_pipe import DataProcessingPipe
from mecfs_bio.build_system.wf.base_wf import WF
from mecfs_bio.constants.cross_study_protein_constants import (
    ABS_H2_DIFF_COL,
    ASSAY_ID_FIELD,
    DEFAULT_MIN_H2_Z,
    H2_DIFF_Z_COL,
    H2_FIELD,
    NORMALIZED_H2_FIELDS,
    PAIR_IS_REPRESENTATIVE_COL,
    assert_distinct_study_names,
    study_col,
)
from mecfs_bio.constants.protein_ldsc_constants import PROTEIN_H2_VARIANT_SET_COL

CROSS_STUDY_TRAIT = "proteomics_cross_study"

SUBSET_COL = "subset"
SUBSET_ALL_PAIRS = "all_pairs"
SUBSET_REPRESENTATIVE = "representative"
SUBSET_REPRESENTATIVE_WELL_ESTIMATED = "representative_well_estimated"

_ABS_DIFF_QUANTILES = (0.25, 0.50, 0.75, 0.90)
_DIFF_Z_QUANTILES = (0.05, 0.25, 0.50, 0.75, 0.95)
_Z_CRITICAL = 1.96


def cross_study_meta(
    asset_id: str, *, study_a_name: str, study_b_name: str
) -> ResultTableMeta:
    """Parquet result-table meta for a comparison of study A with study B."""
    return ResultTableMeta(
        id=AssetId(asset_id),
        trait=CROSS_STUDY_TRAIT,
        project=f"{study_a_name}_vs_{study_b_name}",
        sub_dir=PurePath("analysis"),
        extension=".parquet",
        read_spec=DataFrameReadSpec(DataFrameParquetFormat()),
    )


def cross_study_h2_comparison(
    asset_id: str,
    *,
    pairs_task: Task,
    study_a_name: str,
    h2_a_task: Task,
    h2_a_pipe: DataProcessingPipe,
    study_b_name: str,
    h2_b_task: Task,
    h2_b_pipe: DataProcessingPipe,
) -> JoinDataFramesTask:
    """
    pairs_task: one row per assay pair, with {a}_assay_id and {b}_assay_id columns.
    h2_a_task, h2_b_task: each study's per-assay h2 table, one row per (assay, variant_set).
    h2_a_pipe, h2_b_pipe: normalize the matching h2 table to the generic schema.
    The intermediate join of the pairs with study A is asset {asset_id}_a_joined.
    """
    assert_distinct_study_names(name_a=study_a_name, name_b=study_b_name)
    names = dict(study_a_name=study_a_name, study_b_name=study_b_name)
    a_assay = study_col(study_a_name, ASSAY_ID_FIELD)
    b_assay = study_col(study_b_name, ASSAY_ID_FIELD)
    joined_a = JoinDataFramesTask(
        df_1_task=pairs_task,
        df_2_task=h2_a_task,
        how="inner",
        left_on=[a_assay],
        right_on=[a_assay],
        meta=cross_study_meta(f"{asset_id}_a_joined", **names),
        out_format=ParquetOutFormat(),
        df_2_pipe=_normalize_and_prefix(h2_a_pipe, study_a_name),
    )
    return JoinDataFramesTask(
        df_1_task=joined_a,
        df_2_task=h2_b_task,
        how="inner",
        left_on=[b_assay, PROTEIN_H2_VARIANT_SET_COL],
        right_on=[b_assay, PROTEIN_H2_VARIANT_SET_COL],
        meta=cross_study_meta(asset_id, **names),
        out_format=ParquetOutFormat(),
        df_2_pipe=_normalize_and_prefix(h2_b_pipe, study_b_name),
        out_pipe=h2_difference_pipe(study_a=study_a_name, study_b=study_b_name),
    )


def _normalize_and_prefix(pipe: DataProcessingPipe, study_name: str) -> CompositePipe:
    return CompositePipe(
        [pipe, prefix_columns_pipe(study_name=study_name, fields=NORMALIZED_H2_FIELDS)]
    )


@frozen(slots=True)
class CrossStudyH2SummaryTask(GeneratingTask):
    """
    Summary of a cross_study_h2_comparison table: one row per (variant_set, subset), where the
    subsets are every pair, the representative pair of each protein, and the representative
    pairs with h2 z >= min_h2_z in both studies. Reports n, the Pearson and Spearman
    correlations of the two studies' h2, quantiles of |h2_a - h2_b| and of h2_diff_z, and the
    fraction of pairs with |h2_diff_z| > 1.96.
    """

    meta: Meta
    comparison_task: Task
    study_a_name: str
    study_b_name: str
    min_h2_z: float = DEFAULT_MIN_H2_Z

    @property
    def deps(self) -> list[Task]:
        return [self.comparison_task]

    def execute(self, scratch_dir: Path, fetch: Fetch, wf: WF) -> Asset:
        table = read_table(self.comparison_task, fetch)
        rows = [
            {
                PROTEIN_H2_VARIANT_SET_COL: variant_set,
                SUBSET_COL: subset,
                **_summarize(
                    frame,
                    study_a_name=self.study_a_name,
                    study_b_name=self.study_b_name,
                ),
            }
            for (variant_set,), group in table.group_by(
                PROTEIN_H2_VARIANT_SET_COL, maintain_order=True
            )
            for subset, frame in _subsets(
                group,
                study_a_name=self.study_a_name,
                study_b_name=self.study_b_name,
                min_h2_z=self.min_h2_z,
            )
        ]
        out_path = scratch_dir / f"{self.meta.asset_id}.parquet"
        pl.DataFrame(rows).write_parquet(out_path)
        return FileAsset(out_path)

    @classmethod
    def create(
        cls,
        asset_id: str,
        *,
        comparison_task: Task,
        study_a_name: str,
        study_b_name: str,
        min_h2_z: float = DEFAULT_MIN_H2_Z,
    ) -> Self:
        assert_distinct_study_names(name_a=study_a_name, name_b=study_b_name)
        return cls(
            meta=cross_study_meta(
                asset_id, study_a_name=study_a_name, study_b_name=study_b_name
            ),
            comparison_task=comparison_task,
            study_a_name=study_a_name,
            study_b_name=study_b_name,
            min_h2_z=min_h2_z,
        )


def _subsets(
    group: pl.DataFrame, *, study_a_name: str, study_b_name: str, min_h2_z: float
) -> list[tuple[str, pl.DataFrame]]:
    representative = group.filter(pl.col(PAIR_IS_REPRESENTATIVE_COL))
    well_estimated = filter_both_studies_h2_z_pipe(
        study_a=study_a_name, study_b=study_b_name, min_h2_z=min_h2_z
    ).process_eager_polars(representative)
    return [
        (SUBSET_ALL_PAIRS, group),
        (SUBSET_REPRESENTATIVE, representative),
        (SUBSET_REPRESENTATIVE_WELL_ESTIMATED, well_estimated),
    ]


def _summarize(frame: pl.DataFrame, *, study_a_name: str, study_b_name: str) -> dict:
    h2_a = frame[study_col(study_a_name, H2_FIELD)].to_numpy().astype(float)
    h2_b = frame[study_col(study_b_name, H2_FIELD)].to_numpy().astype(float)
    abs_diff = frame[ABS_H2_DIFF_COL].to_numpy().astype(float)
    diff_z = frame[H2_DIFF_Z_COL].to_numpy().astype(float)
    n = frame.height
    # Correlations need at least 3 points to have a p-value worth reporting.
    enough = n >= 3
    pearson = pearsonr(h2_a, h2_b) if enough else None
    spearman = spearmanr(h2_a, h2_b) if enough else None
    return {
        "n": n,
        "pearson_r": float(pearson.statistic) if pearson else float("nan"),
        "pearson_p": float(pearson.pvalue) if pearson else float("nan"),
        "spearman_rho": float(spearman.statistic) if spearman else float("nan"),
        "spearman_p": float(spearman.pvalue) if spearman else float("nan"),
        **_quantiles("abs_h2_diff", abs_diff, _ABS_DIFF_QUANTILES),
        **_quantiles("h2_diff_z", diff_z, _DIFF_Z_QUANTILES),
        "frac_abs_h2_diff_z_gt_1_96": float(np.mean(np.abs(diff_z) > _Z_CRITICAL))
        if n
        else float("nan"),
    }


def _quantiles(prefix: str, values: np.ndarray, qs: tuple[float, ...]) -> dict:
    return {
        f"{prefix}_q{round(q * 100):02d}": float(np.quantile(values, q))
        if values.size
        else float("nan")
        for q in qs
    }
