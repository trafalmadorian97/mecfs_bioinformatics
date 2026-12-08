"""
Cross-platform comparison of the exploratory DecodeME colocalizations, UKB-PPP Olink
(DECODE_ME_PPP_COLOC_EXPLORATORY_2) against deCODE SomaScan SMP
(DECODE_ME_DECODE_SOMASCAN_SMP_COLOC_LEAD_P_1E_5). Both runs use lead p 1e-5 with the MHC
included, so they define the same loci.
"""

from mecfs_bio.asset_generator.ppp_decode_cross_platform_coloc_asset_generator import (
    generate_ppp_decode_cross_platform_coloc_tasks,
)
from mecfs_bio.assets.gwas.me_cfs.decode_me.analysis.decode_me_decode_somascan_coloc_exploratory import (
    DECODE_ME_DECODE_SOMASCAN_SMP_COLOC_LEAD_P_1E_5,
)
from mecfs_bio.assets.gwas.me_cfs.decode_me.analysis.decode_me_ppp_coloc import (
    DECODE_ME_PPP_COLOC_EXPLORATORY_2,
)

DECODE_ME_PPP_DECODE_CROSS_PLATFORM_COLOC = (
    generate_ppp_decode_cross_platform_coloc_tasks(
        base_name="decode_me_gwas_1_exploratory",
        ppp_group=DECODE_ME_PPP_COLOC_EXPLORATORY_2,
        decode_group=DECODE_ME_DECODE_SOMASCAN_SMP_COLOC_LEAD_P_1E_5,
        locus_genome_build="38",
    )
)
