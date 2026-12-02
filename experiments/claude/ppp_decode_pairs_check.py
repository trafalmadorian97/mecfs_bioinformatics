"""
Materialize the PPP-deCODE assay pair table, the h2 comparison and its summary, and print the
counts to check against expectations (1,975 distinct pairs, 8 PPP UniProt disagreements, representatives
equal to distinct UniProt count, comparison rows <= 2 x pairs). Also checks that both rg tasks
build their dependency graphs; the rg tasks themselves are not run here.

Run: pixi r python experiments/claude/ppp_decode_pairs_check.py
"""

import polars as pl

from mecfs_bio.analysis.runner.default_runner import DEFAULT_RUNNER
from mecfs_bio.assets.gwas.proteomics_cross_study.ppp_vs_decode.assay_pairs import (
    DECODE_ASSAY_COL,
    DECODE_UNIPROT_AGREES_COL,
    PPP_ASSAY_COL,
    PPP_DECODE_ASSAY_PAIRS,
    PPP_UNIPROT_AGREES_COL,
)
from mecfs_bio.assets.gwas.proteomics_cross_study.ppp_vs_decode.h2_comparison import (
    PPP_DECODE_H2_COMPARISON,
    PPP_DECODE_H2_SUMMARY,
)
from mecfs_bio.assets.gwas.proteomics_cross_study.ppp_vs_decode.rg import (
    PPP_DECODE_RG_ALL_VARIANTS,
    PPP_DECODE_RG_CIS_EXCLUDED,
)
from mecfs_bio.constants.cross_study_protein_constants import (
    PAIR_IS_REPRESENTATIVE_COL,
    PAIR_UNIPROT_COL,
)


def main() -> None:
    for task in (PPP_DECODE_RG_ALL_VARIANTS, PPP_DECODE_RG_CIS_EXCLUDED):
        print(f"{task.asset_id}: {len(task.deps)} deps")
    DEFAULT_RUNNER.run([PPP_DECODE_H2_SUMMARY])
    meta_to_path = DEFAULT_RUNNER.meta_to_path
    pairs = pl.read_parquet(meta_to_path(PPP_DECODE_ASSAY_PAIRS.meta))
    print(f"pairs: {pairs.height}")
    n_keys = pairs.select(PPP_ASSAY_COL, DECODE_ASSAY_COL).n_unique()
    assert n_keys == pairs.height, f"{pairs.height - n_keys} duplicated pair keys"
    print(f"distinct {PPP_ASSAY_COL}: {pairs[PPP_ASSAY_COL].n_unique()}")
    print(f"distinct {DECODE_ASSAY_COL}: {pairs[DECODE_ASSAY_COL].n_unique()}")
    print(f"distinct {PAIR_UNIPROT_COL}: {pairs[PAIR_UNIPROT_COL].n_unique()}")
    print(f"representatives: {int(pairs[PAIR_IS_REPRESENTATIVE_COL].sum())}")
    print(f"{PPP_UNIPROT_AGREES_COL} false: {int((~pairs[PPP_UNIPROT_AGREES_COL]).sum())}")
    print(
        f"{DECODE_UNIPROT_AGREES_COL} false: {int((~pairs[DECODE_UNIPROT_AGREES_COL]).sum())}"
    )
    comparison = pl.read_parquet(meta_to_path(PPP_DECODE_H2_COMPARISON.meta))
    print("comparison rows by variant set:")
    print(comparison.group_by("variant_set").len().sort("variant_set"))
    summary = pl.read_parquet(meta_to_path(PPP_DECODE_H2_SUMMARY.meta))
    with pl.Config(tbl_cols=-1, tbl_width_chars=250):
        print(summary)


if __name__ == "__main__":
    main()
