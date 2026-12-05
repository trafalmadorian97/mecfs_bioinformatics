"""
Cross-platform comparison of the exploratory DecodeME colocalizations, UKB-PPP Olink
(DECODE_ME_PPP_COLOC_EXPLORATORY_2) against deCODE SomaScan SMP
(DECODE_ME_DECODE_SOMASCAN_SMP_COLOC_LEAD_P_1E_5), at every locus with a pair above PP.H4 0.8 in
either run's display table. Both runs use lead p 1e-5 with the MHC included, so they define the
same loci.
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
from mecfs_bio.constants.protein_coloc_constants import format_locus_id
from mecfs_bio.constants.vocabulary_classes.genomic_interval import GenomicInterval

# Union of the loci in the two runs' display tables; chr12:123424955-124424955 is in both.
_DISPLAY_LOCI = (
    GenomicInterval(chrom=1, start=7_941_726, end=8_941_726),
    GenomicInterval(chrom=3, start=48_778_142, end=49_778_142),
    GenomicInterval(chrom=5, start=92_595_743, end=93_595_743),
    GenomicInterval(chrom=12, start=7_360_921, end=8_360_921),
    GenomicInterval(chrom=12, start=123_424_955, end=124_424_955),
)

DECODE_ME_PPP_DECODE_CROSS_PLATFORM_COLOC = (
    generate_ppp_decode_cross_platform_coloc_tasks(
        base_name="decode_me_gwas_1_exploratory",
        ppp_group=DECODE_ME_PPP_COLOC_EXPLORATORY_2,
        decode_group=DECODE_ME_DECODE_SOMASCAN_SMP_COLOC_LEAD_P_1E_5,
        locus_ids=[format_locus_id(locus) for locus in _DISPLAY_LOCI],
    )
)
