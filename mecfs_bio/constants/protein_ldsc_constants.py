"""
Column-name constants for the per-protein LDSC analysis tasks. The heritability table and the
variant sets are shared by the UKB-PPP and deCODE tasks; the PPP_N (sample-size table) and PPP_RG
(genetic-correlation table) constants are UKB-PPP only.

The extended-MHC exclusion region used by these tasks is NOT defined here; it reuses the
shared genomic constant (extended_mhc_interval / EXTENDED_MHC_BUILD_38 in
genomic_coordinate_constants), applied on the index's primary hg38 POS.
"""

from typing import Literal

# --- Sample-size table (one row per protein) ---
PPP_N_OID_COL = "oid"
PPP_N_GENE_COL = "gene"
PPP_N_SYNID_COL = "synapse_id"
PPP_N_SAMPLE_SIZE_COL = "n"

# --- Heritability table (two rows per protein: one per variant set) ---
PROTEIN_H2_OID_COL = "oid"
PROTEIN_H2_GENE_COL = "gene"
PROTEIN_H2_VARIANT_SET_COL = "variant_set"
PROTEIN_H2_H2_COL = "h2"
PROTEIN_H2_H2_SE_COL = "h2_se"
PROTEIN_H2_INTERCEPT_COL = "intercept"
PROTEIN_H2_MEAN_CHI2_COL = "mean_chi2"
PROTEIN_H2_LAMBDA_GC_COL = "lambda_gc"
PROTEIN_H2_N_SNPS_COL = "n_snps"
PROTEIN_H2_N_BAR_COL = "n_bar"

# Values of PROTEIN_H2_VARIANT_SET_COL: the full regression SNP set, versus the set with
# variants within the cis window (+/- CIS_WINDOW_BP of the protein's gene) removed.
ProteinVariantSet = Literal["all_variants", "cis_excluded"]
PROTEIN_VARIANT_SET_ALL: ProteinVariantSet = "all_variants"
PROTEIN_VARIANT_SET_CIS_EXCLUDED: ProteinVariantSet = "cis_excluded"

# --- Cross-trait genetic-correlation table (one row per protein) ---
# The trait-vs-protein genetic correlation (rg) with its jackknife SE and the two
# heritabilities it is built from. gcov is the genetic covariance (rg numerator) and
# gcov_intercept its cross-trait LDSC intercept (a sample-overlap diagnostic).
PPP_RG_OID_COL = "oid"
PPP_RG_GENE_COL = "gene"
PPP_RG_VARIANT_SET_COL = "variant_set"
PPP_RG_RG_COL = "rg"
PPP_RG_RG_SE_COL = "rg_se"
PPP_RG_RG_Z_COL = "rg_z"
PPP_RG_RG_P_COL = "rg_p"
PPP_RG_GCOV_COL = "gcov"
PPP_RG_GCOV_INTERCEPT_COL = "gcov_intercept"
PPP_RG_H2_TRAIT_COL = "h2_trait"
PPP_RG_H2_PROTEIN_COL = "h2_protein"
PPP_RG_N_SNPS_COL = "n_snps"
PPP_RG_N_BAR_TRAIT_COL = "n_bar_trait"
PPP_RG_N_BAR_PROTEIN_COL = "n_bar_protein"

# --- Extra columns added when the per-assay rg table is collapsed to one row per protein ---
# A protein measured on several Olink panels contributes several assay rows (same UniProt,
# different OID); the collapse combines them (see CollapseMultiAssayProteinsPipe). n_assays is
# how many assay rows were combined; rg_spread is their max-min rg (a discordance diagnostic).
PPP_RG_N_ASSAYS_COL = "n_a"
PPP_RG_RG_SPREAD_COL = "spr"

# --- Columns of the docs-facing rg display table ---
# Multiple-testing verdicts on rg_p: True where the null hypothesis rg = 0 is rejected.
PPP_RG_SIGNIFICANT_BH_COL = "s_bh"
PPP_RG_SIGNIFICANT_BONFERRONI_COL = "s_bon"
# Shortened names, so the table fits on screen in the docs.
PPP_RG_DISPLAY_GCOV_INTERCEPT_COL = "inter"
PPP_RG_DISPLAY_H2_PROTEIN_COL = "h2_prot"
