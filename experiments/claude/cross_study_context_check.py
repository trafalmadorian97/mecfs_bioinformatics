"""
Build the PPP -> deCODE cross-study LDSC context from the real HapMap3 indexes and 1000 Genomes
EUR LD scores with permissive guards, and print the alignment fractions that the default
AlignmentGuards check, so the defaults can be confirmed to pass with margin.

Run: pixi r python experiments/claude/cross_study_context_check.py
"""

import numpy as np
import polars as pl

from mecfs_bio.analysis.runner.default_runner import DEFAULT_RUNNER
from mecfs_bio.assets.gwas.decode_somascan.decode_somascan_database.hapmap3.hapmap3_decode_index import (
    HAPMAP_3_DECODE_SMP_INDEX,
)
from mecfs_bio.assets.gwas.ukbb_ppp.ppp_database.hapmap3.hapmap_3_ppp_index import (
    HAPMAP_3_PPP_DATABASE_INDEX,
)
from mecfs_bio.assets.reference_data.linkage_disequilibrium_score_reference_data.extracted.eur_ld_scores_thousand_genomes_phase_3_v1_consolidated import (
    THOUSAND_GENOME_EUR_LD_REFERENCE_DATA_V1_CONSOLIDATE,
)
from mecfs_bio.build_system.task.cross_study_protein_ldsc.cross_study_context import (
    AlignmentGuards,
    build_cross_study_context,
)


def main() -> None:
    meta_to_path = DEFAULT_RUNNER.meta_to_path
    index_a = pl.read_parquet(meta_to_path(HAPMAP_3_PPP_DATABASE_INDEX.meta))
    index_b = pl.read_parquet(meta_to_path(HAPMAP_3_DECODE_SMP_INDEX.meta))
    ld_df = pl.read_parquet(
        meta_to_path(THOUSAND_GENOME_EUR_LD_REFERENCE_DATA_V1_CONSOLIDATE.meta)
    )
    print(f"index_a (ppp) rows: {index_a.height}; index_b (decode) rows: {index_b.height}")
    # Logged by build_cross_study_context: matched_fraction, position_concordance,
    # allele_mismatch_fraction.
    ctx = build_cross_study_context(
        index_a=index_a,
        index_b=index_b,
        ld_df=ld_df,
        build="38",
        guards=AlignmentGuards(
            min_b_matched_fraction=0.0,
            max_b_allele_mismatch_fraction=1.0,
            min_position_concordance=0.0,
        ),
    )
    present = ctx.b_row_pos >= 0
    print(f"reference variants: {ctx.reference.n_snps}")
    print(f"usable in B: {int(present.sum())} ({present.mean():.4f})")
    print(f"swapped: {int((ctx.b_sign == -1).sum())}")
    print(f"same orientation: {int((ctx.b_sign == 1).sum())}")
    defaults = AlignmentGuards()
    build_cross_study_context(
        index_a=index_a, index_b=index_b, ld_df=ld_df, build="38", guards=defaults
    )
    print(f"default guards pass: {defaults}")
    assert np.all(np.diff(ctx.reference.chrom) >= 0)


if __name__ == "__main__":
    main()
