"""
Per-protein SNP heritability for the UKB-PPP database via batched LD-score regression.

For every protein this produces two heritabilities: one on all regression variants, and one
excluding cis variants (within a window of the protein's gene, from Sun et al. 2023 ST3 hg38
gene coordinates). All proteins share one variant-index row order, so the index<->LD-score
alignment, LD scores, M and jackknife blocks are built once (ProteinLdscContext) and the per-
protein work is a cheap batched weighted regression (batched_ldsc_h2).

Output: a long table with two rows per protein (all_variants / cis_excluded), except proteins
absent from ST3 which get only the all_variants row.
"""

from __future__ import annotations

from pathlib import Path, PurePath

import numpy as np
import polars as pl
import structlog
from attrs import frozen

from mecfs_bio.build_system.asset.base_asset import Asset
from mecfs_bio.build_system.asset.file_asset import FileAsset
from mecfs_bio.build_system.meta.meta import Meta
from mecfs_bio.build_system.meta.read_spec.dataframe_read_spec import (
    DataFrameParquetFormat,
    DataFrameReadSpec,
)
from mecfs_bio.build_system.meta.read_spec.read_dataframe import scan_dataframe_asset
from mecfs_bio.build_system.meta.result_table_meta import ResultTableMeta
from mecfs_bio.build_system.rebuilder.fetch.base_fetch import Fetch
from mecfs_bio.build_system.task.base_task import (
    GeneratingTask,
    Task,
)
from mecfs_bio.build_system.task.batched_protein_ldsc.batched_ldsc_h2 import (
    BatchedH2Result,
    batched_h2,
)
from mecfs_bio.build_system.task.batched_protein_ldsc.gene_coords import (
    read_gene_coords,
)
from mecfs_bio.build_system.task.batched_protein_ldsc.heritability_common import (
    ProteinHeritabilityConfig,
    build_cis_exclude,
    build_context,
    read_table,
)
from mecfs_bio.build_system.task.batched_protein_ldsc.protein_ldsc_context import (
    ProteinLdscContext,
)
from mecfs_bio.build_system.task.ppp_database.build_slim_protein_parquet_task import (
    BuildSlimProteinParquetTask,
)
from mecfs_bio.build_system.task.ppp_database.protein_sample_size_task import (
    PppProteinSampleSizeTask,
)
from mecfs_bio.build_system.task.task_util import produces_dataframe
from mecfs_bio.build_system.wf.base_wf import WF
from mecfs_bio.constants.gwaslab_constants import (
    GWASLAB_BETA_COL,
    GWASLAB_SAMPLE_SIZE_COLUMN,
    GWASLAB_SE_COL,
)
from mecfs_bio.constants.ppp_database_constants import (
    Oid,
    SynID,
)
from mecfs_bio.constants.protein_ldsc_constants import (
    PPP_N_SAMPLE_SIZE_COL,
    PPP_N_SYNID_COL,
    PROTEIN_H2_GENE_COL,
    PROTEIN_H2_H2_COL,
    PROTEIN_H2_H2_SE_COL,
    PROTEIN_H2_INTERCEPT_COL,
    PROTEIN_H2_LAMBDA_GC_COL,
    PROTEIN_H2_MEAN_CHI2_COL,
    PROTEIN_H2_N_BAR_COL,
    PROTEIN_H2_N_SNPS_COL,
    PROTEIN_H2_OID_COL,
    PROTEIN_H2_VARIANT_SET_COL,
    PROTEIN_VARIANT_SET_ALL,
    PROTEIN_VARIANT_SET_CIS_EXCLUDED,
)
from mecfs_bio.constants.vocabulary_classes.genomic_interval import GenomicInterval

logger = structlog.get_logger()

# Stable phrase in constant_sample_size's failure message, shared with the test so the
# wording lives in one place.
NON_CONSTANT_SAMPLE_SIZE_ERR = "distinct sample sizes"


def constant_sample_size(n_at_context: np.ndarray, label: str) -> float:
    """The single N shared by every present variant. Absent variants are NaN; the present
    ones must all agree (UKB-PPP N is constant per protein), else something is wrong. label
    identifies the protein in the failure message."""
    finite = n_at_context[np.isfinite(n_at_context)]
    unique = np.unique(finite)
    assert unique.size == 1, (
        f"protein {label} has {unique.size} {NON_CONSTANT_SAMPLE_SIZE_ERR} "
        f"({unique.tolist()}) among its context variants; expected exactly one constant N"
    )
    return float(unique[0])


@frozen(slots=True)
class PppProteinHeritabilityTask(GeneratingTask):
    """Compute all-variants and cis-excluded LDSC heritability for every UKB-PPP protein.

    protein_tasks: the slim per-protein beta/se tasks (aligned to index_task).
    index_task: the shared ConstructPppVariantIndexTask (variant identity / rsID / alleles).
    ld_scores_task: consolidated reference LD scores (ConsolidateLDScoresTask: CHR, SNP, L2,
        M_5_50).
    sample_size_task: the per-protein N table (PppProteinSampleSizeTask), or None to read the
        constant per-protein N from the slim parquet's sample-size column instead (which fails
        if the slim files were built without one, i.e. include_sample_size=False).
    gene_coords_task: the extracted Sun et al. 2023 ST3 sheet (hg38 gene coordinates).
    """

    meta: Meta
    protein_tasks: tuple[BuildSlimProteinParquetTask, ...]
    index_task: Task
    ld_scores_task: Task
    sample_size_task: PppProteinSampleSizeTask | None
    gene_coords_task: Task
    config: ProteinHeritabilityConfig

    @property
    def deps(self) -> list[Task]:
        tasks: list[Task] = [
            *self.protein_tasks,
            self.index_task,
            self.ld_scores_task,
            self.gene_coords_task,
        ]
        if self.sample_size_task is not None:
            tasks.append(self.sample_size_task)
        return tasks

    def execute(self, scratch_dir: Path, fetch: Fetch, wf: WF) -> Asset:
        context = build_context(
            self.index_task, self.ld_scores_task, self.config, fetch
        )
        sample_sizes = (
            _read_sample_sizes(self.sample_size_task, fetch)
            if self.sample_size_task is not None
            else None
        )
        gene_coords = read_gene_coords(read_table(self.gene_coords_task, fetch))
        logger.info(
            "built ppp ldsc context",
            n_snps=context.n_snps,
            m=context.m,
            n_proteins=len(self.protein_tasks),
        )

        rows: list[dict] = []
        tasks = list(self.protein_tasks)
        for start in range(0, len(tasks), self.config.batch_size):
            batch = tasks[start : start + self.config.batch_size]
            rows.extend(
                _process_batch(
                    batch, context, sample_sizes, gene_coords, self.config, fetch
                )
            )

        table = pl.DataFrame(rows)
        out_path = scratch_dir / f"{self.meta.asset_id}.parquet"
        table.write_parquet(out_path)
        return FileAsset(out_path)

    @classmethod
    def create(
        cls,
        asset_id: str,
        protein_tasks: tuple[BuildSlimProteinParquetTask, ...],
        index_task: Task,
        ld_scores_task: Task,
        sample_size_task: PppProteinSampleSizeTask | None,
        gene_coords_task: Task,
        config: ProteinHeritabilityConfig = ProteinHeritabilityConfig(),
    ) -> PppProteinHeritabilityTask:
        assert produces_dataframe(ld_scores_task), (
            f"ld_scores_task {ld_scores_task.asset_id} must produce a dataframe "
        )
        assert produces_dataframe(gene_coords_task), (
            f"gene_coords_task {gene_coords_task.asset_id} must produce a dataframe "
        )
        meta = ResultTableMeta(
            id=asset_id,
            trait="ukbb_ppp",
            project="ppp_heritability",
            sub_dir=PurePath("analysis"),
            extension=".parquet",
            read_spec=DataFrameReadSpec(DataFrameParquetFormat()),
        )
        return cls(
            meta=meta,
            protein_tasks=protein_tasks,
            index_task=index_task,
            ld_scores_task=ld_scores_task,
            sample_size_task=sample_size_task,
            gene_coords_task=gene_coords_task,
            config=config,
        )


def _read_sample_sizes(
    sample_size_task: PppProteinSampleSizeTask, fetch: Fetch
) -> dict[SynID, int]:
    """Synapse id -> sample size N from the sample-size table. The oid/gene it also carries
    are ignored here: they come from each protein task's structured identity instead."""
    table = (
        scan_dataframe_asset(
            fetch(sample_size_task.asset_id),
            meta=sample_size_task.meta,
            parquet_backend="polars",
        )
        .to_native()
        .collect()
    )
    return {
        row[PPP_N_SYNID_COL]: int(row[PPP_N_SAMPLE_SIZE_COL])
        for row in table.iter_rows(named=True)
    }


def _process_batch(
    batch: list[BuildSlimProteinParquetTask],
    context: ProteinLdscContext,
    sample_sizes: dict[SynID, int] | None,
    gene_coords: dict[Oid, GenomicInterval],
    config: ProteinHeritabilityConfig,
    fetch: Fetch,
) -> list[dict]:
    oids, genes, n_vec, chi2_cols = [], [], [], []
    for protein_task in batch:
        chi2_col, parquet_n = _read_protein_chi2(
            protein_task, context, fetch, read_sample_size=sample_sizes is None
        )
        # oid/gene always come from the protein's structured identity; only N's source
        # differs (the sample-size table when provided, else the slim parquet).
        oids.append(protein_task.protein.oid)
        genes.append(protein_task.protein.gene)
        if sample_sizes is not None:
            n_vec.append(float(sample_sizes[protein_task.protein.synid]))
        else:
            assert parquet_n is not None
            n_vec.append(parquet_n)
        chi2_cols.append(chi2_col)
    chi2 = np.column_stack(chi2_cols)
    n_arr = np.asarray(n_vec)

    cis_exclude = build_cis_exclude(oids, context, gene_coords, config.cis_window_bp)
    has_coords = [oid in gene_coords for oid in oids]

    all_res = batched_h2(chi2, context.ld, n_arr, context.m, n_blocks=config.n_blocks)
    cis_excluded_res = batched_h2(
        chi2,
        context.ld,
        n_arr,
        context.m,
        n_blocks=config.n_blocks,
        exclude=cis_exclude,
    )

    rows: list[dict] = []
    for j in range(len(oids)):
        rows.append(
            _make_row(oids[j], genes[j], n_arr[j], PROTEIN_VARIANT_SET_ALL, all_res, j)
        )
        if has_coords[j]:
            rows.append(
                _make_row(
                    oids[j],
                    genes[j],
                    n_arr[j],
                    PROTEIN_VARIANT_SET_CIS_EXCLUDED,
                    cis_excluded_res,
                    j,
                )
            )
    return rows


def _read_protein_chi2(
    protein_task: BuildSlimProteinParquetTask,
    context: ProteinLdscContext,
    fetch: Fetch,
    *,
    read_sample_size: bool,
) -> tuple[np.ndarray, float | None]:
    """Return the protein's chi^2 at the context SNPs, plus its constant sample size N when
    read_sample_size (else None). Reading N requires the slim parquet to carry a sample-size
    column (i.e. built with include_sample_size=True)."""
    lazy = scan_dataframe_asset(
        fetch(protein_task.asset_id),
        meta=protein_task.meta,
        parquet_backend="polars",
    ).to_native()
    columns = [GWASLAB_BETA_COL, GWASLAB_SE_COL]
    if read_sample_size:
        available = lazy.collect_schema().names()
        assert GWASLAB_SAMPLE_SIZE_COLUMN in available, (
            f"protein {protein_task.asset_id} slim parquet has no "
            f"'{GWASLAB_SAMPLE_SIZE_COLUMN}' column; rebuild it with include_sample_size=True "
            "or pass a sample_size_task"
        )
        columns.append(GWASLAB_SAMPLE_SIZE_COLUMN)
    frame = lazy.select(*columns).collect()

    beta = frame[GWASLAB_BETA_COL].to_numpy().astype(float)[context.row_pos]
    se = frame[GWASLAB_SE_COL].to_numpy().astype(float)[context.row_pos]
    with np.errstate(invalid="ignore", divide="ignore"):
        chi2 = (beta / se) ** 2

    n: float | None = None
    if read_sample_size:
        n_at_context = (
            frame[GWASLAB_SAMPLE_SIZE_COLUMN].to_numpy().astype(float)[context.row_pos]
        )
        n = constant_sample_size(n_at_context, protein_task.asset_id)
    return chi2, n


def _make_row(
    oid: str,
    gene: str,
    n: float,
    variant_set: str,
    res: BatchedH2Result,
    j: int,
) -> dict:
    return {
        PROTEIN_H2_OID_COL: oid,
        PROTEIN_H2_GENE_COL: gene,
        PROTEIN_H2_VARIANT_SET_COL: variant_set,
        PROTEIN_H2_H2_COL: float(res.h2[j]),
        PROTEIN_H2_H2_SE_COL: float(res.h2_se[j]),
        PROTEIN_H2_INTERCEPT_COL: float(res.intercept[j]),
        PROTEIN_H2_MEAN_CHI2_COL: float(res.mean_chi2[j]),
        PROTEIN_H2_LAMBDA_GC_COL: float(res.lambda_gc[j]),
        PROTEIN_H2_N_SNPS_COL: int(res.n_snps[j]),
        PROTEIN_H2_N_BAR_COL: float(n),
    }
