"""
Per-pair genetic correlation (rg) between two proteomic GWAS studies, for proteins measured in
both, via cross-trait LD-score regression.

Each row of the pairs table names one assay in study A and one in study B. Study B's z-scores
are aligned onto study A's regression context (CrossStudyLdscContext), and every batch of pairs
goes through the symmetric paired_rg kernel: both heritabilities on each side's own kept set,
the genetic covariance on the intersection, and a free cross-trait intercept, which is reported
unconstrained. No filtering on h2 is applied; pairs with h2 <= 0 on either side keep their h2
columns and get rg NaN.

In the cis_excluded variant set, the SNPs excluded for a pair are the union of both sides' gene
windows; a pair with no window on either side is skipped.
"""

from pathlib import Path, PurePath
from typing import Self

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
from mecfs_bio.build_system.task.base_task import GeneratingTask, Task
from mecfs_bio.build_system.task.batched_protein_ldsc.batched_ldsc_rg import (
    PairedRgResult,
    paired_rg,
)
from mecfs_bio.build_system.task.batched_protein_ldsc.heritability_common import (
    ProteinHeritabilityConfig,
    read_table,
)
from mecfs_bio.build_system.task.batched_protein_ldsc.protein_ldsc_context import (
    ProteinLdscContext,
    build_cis_mask,
)
from mecfs_bio.build_system.task.cross_study_protein_ldsc.cross_study_context import (
    AlignmentGuards,
    CrossStudyLdscContext,
    build_cross_study_context,
    orient_b,
)
from mecfs_bio.build_system.task.cross_study_protein_ldsc.protein_study import (
    ProteinStudy,
)
from mecfs_bio.build_system.task.task_util import produces_dataframe
from mecfs_bio.build_system.wf.base_wf import WF
from mecfs_bio.constants.cross_study_protein_constants import (
    ASSAY_ID_FIELD,
    GCOV_COL,
    GCOV_INTERCEPT_COL,
    GCOV_INTERCEPT_SE_COL,
    GCOV_SE_COL,
    H2_FIELD,
    H2_INTERCEPT_FIELD,
    H2_SE_FIELD,
    N_BAR_FIELD,
    N_SNPS_COV_COL,
    N_SNPS_FIELD,
    PAIR_UNIPROT_COL,
    RG_COL,
    RG_P_COL,
    RG_SE_COL,
    RG_Z_COL,
    assert_distinct_study_names,
    study_col,
)
from mecfs_bio.constants.gwaslab_constants import (
    GWASLAB_CHROM_COL,
    GWASLAB_EFFECT_ALLELE_COL,
    GWASLAB_NON_EFFECT_ALLELE_COL,
    GWASLAB_POS_COL,
    GWASLAB_RSID_COL,
)
from mecfs_bio.constants.ppp_database_constants import PPP_INDEX_IS_STRAND_AMBIGUOUS_COL
from mecfs_bio.constants.protein_ldsc_constants import (
    PROTEIN_VARIANT_SET_CIS_EXCLUDED,
    ProteinVariantSet,
)
from mecfs_bio.constants.vocabulary_classes.genomic_interval import GenomicInterval

logger = structlog.get_logger()

_INDEX_B_COLUMNS = [
    GWASLAB_CHROM_COL,
    GWASLAB_POS_COL,
    GWASLAB_RSID_COL,
    GWASLAB_EFFECT_ALLELE_COL,
    GWASLAB_NON_EFFECT_ALLELE_COL,
]
_INDEX_A_COLUMNS = [*_INDEX_B_COLUMNS, PPP_INDEX_IS_STRAND_AMBIGUOUS_COL]
_DEFAULTS = ProteinHeritabilityConfig()


@frozen(slots=True)
class CrossStudyRgConfig:
    cis_window_bp: int = _DEFAULTS.cis_window_bp
    n_blocks: int = _DEFAULTS.n_blocks
    # Pairs processed together per batched regression.
    batch_size: int = _DEFAULTS.batch_size
    guards: AlignmentGuards = AlignmentGuards()


@frozen(slots=True)
class _Pair:
    a_assay_id: str
    b_assay_id: str
    uniprot: str


@frozen(slots=True)
class CrossStudyProteinRgTask(GeneratingTask):
    """
    study_a, study_b: the two studies; study A's index is the reference the regression runs on.
    pairs_task: a dataframe with columns {a}_assay_id, {b}_assay_id and uniprot, one row per
        assay pair, where {a} and {b} are the study names.
    ld_scores_task: consolidated reference LD scores (ConsolidateLDScoresTask).
    variant_set: all_variants, or cis_excluded (drop SNPs in either side's gene window).
    """

    meta: Meta
    study_a: ProteinStudy
    study_b: ProteinStudy
    pairs_task: Task
    ld_scores_task: Task
    variant_set: ProteinVariantSet
    config: CrossStudyRgConfig

    @property
    def deps(self) -> list[Task]:
        tasks = [
            self.pairs_task,
            self.ld_scores_task,
            *self.study_a.deps(),
            *self.study_b.deps(),
        ]
        return list({t.asset_id: t for t in tasks}.values())

    def execute(self, scratch_dir: Path, fetch: Fetch, wf: WF) -> Asset:
        pairs = _read_pairs(self.pairs_task, self.study_a, self.study_b, fetch)
        ctx = _build_context(
            self.study_a, self.study_b, self.ld_scores_task, self.config, fetch
        )
        windows = _pair_windows(
            pairs, self.study_a, self.study_b, self.variant_set, fetch
        )
        pairs = [p for p in pairs if windows is None or p in windows]
        rows = [
            row
            for start in range(0, len(pairs), self.config.batch_size)
            for row in _process_batch(
                pairs[start : start + self.config.batch_size],
                study_a=self.study_a,
                study_b=self.study_b,
                ctx=ctx,
                windows=windows,
                n_blocks=self.config.n_blocks,
                cis_window_bp=self.config.cis_window_bp,
                fetch=fetch,
            )
        ]
        out_path = scratch_dir / f"{self.meta.asset_id}.parquet"
        pl.DataFrame(
            rows, schema=_output_schema(self.study_a, self.study_b)
        ).write_parquet(out_path)
        return FileAsset(out_path)

    @classmethod
    def create(
        cls,
        asset_id: str,
        *,
        study_a: ProteinStudy,
        study_b: ProteinStudy,
        pairs_task: Task,
        ld_scores_task: Task,
        variant_set: ProteinVariantSet,
        config: CrossStudyRgConfig = CrossStudyRgConfig(),
    ) -> Self:
        a, b = study_a.study_name, study_b.study_name
        assert_distinct_study_names(name_a=a, name_b=b)
        assert study_a.genome_build == study_b.genome_build, (
            f"Studies are on builds {study_a.genome_build} and {study_b.genome_build}"
        )
        assert produces_dataframe(ld_scores_task), (
            f"ld_scores_task {ld_scores_task.asset_id} must produce a dataframe"
        )
        assert produces_dataframe(pairs_task), (
            f"pairs_task {pairs_task.asset_id} must produce a dataframe"
        )
        return cls(
            meta=ResultTableMeta(
                id=asset_id,
                trait="proteomics_cross_study",
                project=f"{a}_vs_{b}",
                sub_dir=PurePath("analysis"),
                extension=".parquet",
                read_spec=DataFrameReadSpec(DataFrameParquetFormat()),
            ),
            study_a=study_a,
            study_b=study_b,
            pairs_task=pairs_task,
            ld_scores_task=ld_scores_task,
            variant_set=variant_set,
            config=config,
        )


def _read_pairs(
    pairs_task: Task, study_a: ProteinStudy, study_b: ProteinStudy, fetch: Fetch
) -> list[_Pair]:
    """The pairs, after checking that every assay is in its study and no pair repeats."""
    a_col = study_col(study_a.study_name, ASSAY_ID_FIELD)
    b_col = study_col(study_b.study_name, ASSAY_ID_FIELD)
    table = read_table(pairs_task, fetch).select(a_col, b_col, PAIR_UNIPROT_COL)
    for study, col in ((study_a, a_col), (study_b, b_col)):
        known = study.assay_to_uniprot()
        missing = sorted(set(table[col].to_list()) - set(known))
        assert not missing, (
            f"{len(missing)} {col} values are not assays of study "
            f"{study.study_name}, e.g. {missing[:5]}"
        )
    duplicated = (
        table.filter(pl.struct(a_col, b_col).is_duplicated())
        .select(a_col, b_col)
        .unique()
        .sort(a_col, b_col)
    )
    assert duplicated.is_empty(), (
        f"{duplicated.height} ({a_col}, {b_col}) pairs appear more than once, e.g. "
        f"{duplicated.head(5).rows()}"
    )
    return [_Pair(*row) for row in table.iter_rows()]


def _read_index(task: Task, columns: list[str], fetch: Fetch) -> pl.DataFrame:
    return (
        scan_dataframe_asset(
            fetch(task.asset_id), meta=task.meta, parquet_backend="polars"
        )
        .to_native()
        .select(columns)
        .collect()
    )


def _build_context(
    study_a: ProteinStudy,
    study_b: ProteinStudy,
    ld_scores_task: Task,
    config: CrossStudyRgConfig,
    fetch: Fetch,
) -> CrossStudyLdscContext:
    ctx = build_cross_study_context(
        index_a=_read_index(study_a.index_task, _INDEX_A_COLUMNS, fetch),
        index_b=_read_index(study_b.index_task, _INDEX_B_COLUMNS, fetch),
        ld_df=read_table(ld_scores_task, fetch),
        build=study_a.genome_build,
        guards=config.guards,
    )
    logger.info(
        "built cross-study ldsc context",
        n_snps=ctx.reference.n_snps,
        m=ctx.reference.m,
        n_in_b=int((ctx.b_row_pos >= 0).sum()),
    )
    return ctx


def _pair_windows(
    pairs: list[_Pair],
    study_a: ProteinStudy,
    study_b: ProteinStudy,
    variant_set: ProteinVariantSet,
    fetch: Fetch,
) -> dict[_Pair, tuple[GenomicInterval, ...]] | None:
    """For cis_excluded, each pair's gene windows (A's and/or B's), omitting pairs with none;
    None for all_variants."""
    if variant_set != PROTEIN_VARIANT_SET_CIS_EXCLUDED:
        return None
    windows_a = study_a.gene_windows(fetch)
    windows_b = study_b.gene_windows(fetch)
    out = {}
    for pair in pairs:
        found = tuple(
            w
            for w in (windows_a.get(pair.a_assay_id), windows_b.get(pair.b_assay_id))
            if w is not None
        )
        if found:
            out[pair] = found
    logger.info(
        "pairs without a gene window on either side are skipped",
        n_skipped=len(pairs) - len(out),
        n_kept=len(out),
    )
    return out


def _cis_exclude(
    pairs: list[_Pair],
    windows: dict[_Pair, tuple[GenomicInterval, ...]],
    reference: ProteinLdscContext,
    window_bp: int,
) -> np.ndarray:
    """Cis-exclusion mask over the reference variants (S) for the pairs (K).

    Returns: (S, K) bool. True where the SNP is within window_bp of either side's gene for
        pair k.
    """
    exclude = np.zeros((reference.n_snps, len(pairs)), dtype=bool)
    for k, pair in enumerate(pairs):
        for w in windows[pair]:
            exclude[:, k] |= build_cis_mask(
                reference, w.chrom, w.start, w.end, window_bp
            )
    return exclude


def _process_batch(
    pairs: list[_Pair],
    *,
    study_a: ProteinStudy,
    study_b: ProteinStudy,
    ctx: CrossStudyLdscContext,
    windows: dict[_Pair, tuple[GenomicInterval, ...]] | None,
    n_blocks: int,
    cis_window_bp: int,
    fetch: Fetch,
) -> list[dict]:
    batch_a = study_a.read_assays(
        [p.a_assay_id for p in pairs], ctx.reference.row_pos, fetch
    )
    batch_b = orient_b(
        ctx,
        study_b.read_assays([p.b_assay_id for p in pairs], ctx.b_read_rows, fetch),
    )
    res = paired_rg(
        z_a=batch_a.z,
        n_a=batch_a.n,
        z_b=batch_b.z,
        n_b=batch_b.n,
        ld=ctx.reference.ld,
        m=ctx.reference.m,
        n_blocks=n_blocks,
        exclude=None
        if windows is None
        else _cis_exclude(pairs, windows, ctx.reference, cis_window_bp),
    )
    return [
        _make_row(pair, res, k, name_a=study_a.study_name, name_b=study_b.study_name)
        for k, pair in enumerate(pairs)
    ]


def _output_schema(study_a: ProteinStudy, study_b: ProteinStudy) -> dict:
    a, b = study_a.study_name, study_b.study_name
    side = [
        (H2_FIELD, pl.Float64),
        (H2_SE_FIELD, pl.Float64),
        (H2_INTERCEPT_FIELD, pl.Float64),
        (N_BAR_FIELD, pl.Float64),
        (N_SNPS_FIELD, pl.Int64),
    ]
    return {
        study_col(a, ASSAY_ID_FIELD): pl.String,
        study_col(b, ASSAY_ID_FIELD): pl.String,
        PAIR_UNIPROT_COL: pl.String,
        RG_COL: pl.Float64,
        RG_SE_COL: pl.Float64,
        RG_Z_COL: pl.Float64,
        RG_P_COL: pl.Float64,
        GCOV_COL: pl.Float64,
        GCOV_SE_COL: pl.Float64,
        GCOV_INTERCEPT_COL: pl.Float64,
        GCOV_INTERCEPT_SE_COL: pl.Float64,
        **{study_col(a, f): t for f, t in side},
        **{study_col(b, f): t for f, t in side},
        N_SNPS_COV_COL: pl.Int64,
    }


def _make_row(
    pair: _Pair, res: PairedRgResult, k: int, *, name_a: str, name_b: str
) -> dict:
    return {
        study_col(name_a, ASSAY_ID_FIELD): pair.a_assay_id,
        study_col(name_b, ASSAY_ID_FIELD): pair.b_assay_id,
        PAIR_UNIPROT_COL: pair.uniprot,
        RG_COL: float(res.rg[k]),
        RG_SE_COL: float(res.rg_se[k]),
        RG_Z_COL: float(res.rg_z[k]),
        RG_P_COL: float(res.rg_p[k]),
        GCOV_COL: float(res.gcov[k]),
        GCOV_SE_COL: float(res.gcov_se[k]),
        GCOV_INTERCEPT_COL: float(res.gcov_intercept[k]),
        GCOV_INTERCEPT_SE_COL: float(res.gcov_intercept_se[k]),
        study_col(name_a, H2_FIELD): float(res.h2_a[k]),
        study_col(name_a, H2_SE_FIELD): float(res.h2_a_se[k]),
        study_col(name_a, H2_INTERCEPT_FIELD): float(res.h2_a_intercept[k]),
        study_col(name_a, N_BAR_FIELD): float(res.n_bar_a[k]),
        study_col(name_a, N_SNPS_FIELD): int(res.n_snps_a[k]),
        study_col(name_b, H2_FIELD): float(res.h2_b[k]),
        study_col(name_b, H2_SE_FIELD): float(res.h2_b_se[k]),
        study_col(name_b, H2_INTERCEPT_FIELD): float(res.h2_b_intercept[k]),
        study_col(name_b, N_BAR_FIELD): float(res.n_bar_b[k]),
        study_col(name_b, N_SNPS_FIELD): int(res.n_snps_b[k]),
        N_SNPS_COV_COL: int(res.n_snps_cov[k]),
    }
