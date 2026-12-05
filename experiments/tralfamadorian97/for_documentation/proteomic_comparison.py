from mecfs_bio.analysis.runner.default_runner import DEFAULT_RUNNER
from mecfs_bio.assets.gwas.me_cfs.decode_me.analysis.decode_me_decode_somascan_coloc_exploratory import \
    DECODE_ME_DECODE_SOMASCAN_SMP_COLOC_LEAD_P_1E_5
from mecfs_bio.assets.gwas.proteomics_cross_study.ppp_vs_decode.rg import PPP_DECODE_RG_CIS_EXCLUDED_HISTOGRAM, \
    PPP_DECODE_RG_CIS_EXCLUDED_WELL_ESTIMATED, PPP_DECODE_RG_CIS_EXCLUDED_DISPLAY_TABLE
from mecfs_bio.figures.key_scripts.regenerate_figures import regenerate_figures


def go():
    # DEFAULT_RUNNER.run(
    #     [
    #         # PPP_DECODE_RG_CIS_EXCLUDED_HISTOGRAM,
    #         # PPP_DECODE_RG_CIS_EXCLUDED_WELL_ESTIMATED ,
    #         PPP_DECODE_RG_CIS_EXCLUDED_DISPLAY_TABLE
    #
    #     ]
    # )
    regenerate_figures(
                [
                    # PPP_DECODE_RG_CIS_EXCLUDED_HISTOGRAM
                 DECODE_ME_DECODE_SOMASCAN_SMP_COLOC_LEAD_P_1E_5.display_task
                 ],
    )

if __name__ == "__main__":
    go()