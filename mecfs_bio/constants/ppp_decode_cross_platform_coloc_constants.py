"""
Column names and status values of the UKB-PPP vs deCODE SomaScan cross-platform colocalization
comparison tables.
"""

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
OLINK_SOMASCAN_CORR_COL = "olink_somascan_corr"
ST29_CONFIDENCE_TIER_COL = "st29_confidence_tier"
OLINK_CIS_PQTL_COL = "olink_cis_pqtl"
SOMASCAN_CIS_PQTL_COL = "somascan_cis_pqtl"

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
    OLINK_CIS_PQTL_COL,
    SOMASCAN_CIS_PQTL_COL,
    OLINK_SOMASCAN_CORR_COL,
    ST29_CONFIDENCE_TIER_COL,
]
