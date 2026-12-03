"""
Materialize the cis-excluded PPP vs deCODE per-pair cross-study rg (raw table and the
well-estimated view, h2 z >= 4 in both studies) and print summary statistics: distribution of
rg, rg_se and rg_z; the fraction of pairs with rg significantly different from 0 and from 1;
the gcov intercept; and breakdowns by representative flag, confidence tier and
Olink-SomaScan correlation.

Run: pixi r python experiments/claude/ppp_decode_rg_cis_excluded_run.py
"""

import time

import polars as pl
import scipy.stats

from mecfs_bio.analysis.runner.default_runner import DEFAULT_RUNNER
from mecfs_bio.assets.gwas.proteomics_cross_study.ppp_vs_decode.assay_pairs import (
    CONFIDENCE_TIER_COL,
    OLINK_SMP_CORR_COL,
)
from mecfs_bio.assets.gwas.proteomics_cross_study.ppp_vs_decode.rg import (
    PPP_DECODE_RG_CIS_EXCLUDED,
    PPP_DECODE_RG_CIS_EXCLUDED_WELL_ESTIMATED,
)
from mecfs_bio.constants.cross_study_protein_constants import (
    GCOV_INTERCEPT_COL,
    PAIR_IS_REPRESENTATIVE_COL,
    RG_COL,
    RG_SE_COL,
    RG_Z_COL,
)

_RG_MINUS_ONE_Z = "rg_minus_one_z"


def _summary(df: pl.DataFrame) -> pl.DataFrame:
    z_crit = scipy.stats.norm.ppf(1 - 0.05 / 2)
    finite = df.filter(pl.col(RG_COL).is_finite() & pl.col(RG_SE_COL).is_finite())
    return finite.with_columns(
        ((pl.col(RG_COL) - 1) / pl.col(RG_SE_COL)).alias(_RG_MINUS_ONE_Z)
    ).select(
        pl.len().alias("n_finite"),
        pl.col(RG_COL).median().alias("rg_median"),
        pl.col(RG_COL).mean().alias("rg_mean"),
        pl.col(RG_COL).quantile(0.25).alias("rg_q25"),
        pl.col(RG_COL).quantile(0.75).alias("rg_q75"),
        (pl.col(RG_COL) / pl.col(RG_SE_COL).pow(2)).sum().truediv(
            (1 / pl.col(RG_SE_COL).pow(2)).sum()
        ).alias("rg_ivw"),
        pl.col(RG_SE_COL).median().alias("rg_se_median"),
        (pl.col(RG_Z_COL).abs() > z_crit).mean().alias("frac_rg_ne_0"),
        (pl.col(_RG_MINUS_ONE_Z).abs() > z_crit).mean().alias("frac_rg_ne_1"),
        (pl.col(RG_COL) > 1).mean().alias("frac_rg_gt_1"),
        (pl.col(RG_COL) < 0).mean().alias("frac_rg_lt_0"),
        pl.col(GCOV_INTERCEPT_COL).median().alias("gcov_int_median"),
    )


def _show(title: str, df: pl.DataFrame) -> None:
    print(f"\n== {title} ==")
    with pl.Config(tbl_cols=-1, tbl_width_chars=250, float_precision=3, tbl_rows=-1):
        print(df)


def main() -> None:
    start = time.monotonic()
    DEFAULT_RUNNER.run([PPP_DECODE_RG_CIS_EXCLUDED_WELL_ESTIMATED])
    print(f"build wall time: {(time.monotonic() - start) / 60:.1f} min")
    meta_to_path = DEFAULT_RUNNER.meta_to_path
    raw = pl.read_parquet(meta_to_path(PPP_DECODE_RG_CIS_EXCLUDED.meta))
    well = pl.read_parquet(meta_to_path(PPP_DECODE_RG_CIS_EXCLUDED_WELL_ESTIMATED.meta))
    print(f"raw pairs: {raw.height}, NaN rg: {raw[RG_COL].is_nan().sum()}")
    print(f"well-estimated pairs: {well.height}")
    _show("raw: all pairs", _summary(raw))
    _show("well-estimated: all pairs", _summary(well))
    rep = well.filter(pl.col(PAIR_IS_REPRESENTATIVE_COL))
    _show("well-estimated: representative pairs", _summary(rep))
    _show(
        "well-estimated by confidence tier",
        well.group_by(CONFIDENCE_TIER_COL)
        .map_groups(lambda g: _summary(g).with_columns(pl.lit(g[CONFIDENCE_TIER_COL][0]).alias(CONFIDENCE_TIER_COL)))
        .sort(CONFIDENCE_TIER_COL),
    )
    corr_bin = "olink_smp_corr_bin"
    binned = well.with_columns(
        pl.col(OLINK_SMP_CORR_COL)
        .cut([0.2, 0.5, 0.8], left_closed=True)
        .cast(pl.String)
        .fill_null("missing")
        .alias(corr_bin)
    )
    _show(
        "well-estimated by Olink-SomaScan correlation",
        binned.group_by(corr_bin)
        .map_groups(lambda g: _summary(g).with_columns(pl.lit(g[corr_bin][0]).alias(corr_bin)))
        .sort(corr_bin),
    )
    _show(
        "Spearman(rg, olink_smp_corr), well-estimated",
        well.select(
            pl.corr(RG_COL, OLINK_SMP_CORR_COL, method="spearman").alias("spearman"),
            pl.col(OLINK_SMP_CORR_COL).is_not_null().sum().alias("n"),
        ),
    )


if __name__ == "__main__":
    main()
