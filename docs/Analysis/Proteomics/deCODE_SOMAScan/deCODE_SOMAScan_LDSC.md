---
tags:
  - LDSC
---
# LDSC


I applied [Linkage Disequilibrium Score Regression](../../../Bioinformatics_Concepts/LDSC.md) (LDSC)[@bulik2015ld] to summary statistics of SOMAScan[@kraemer2024crossing] proteomic GWAS from the [deCODE](../../../Data_Sources/deCODE.md)  proteomics study[@eldjarn2023large].

My aim was to look for evidence of stratification and to estimate [heritability](../../../Bioinformatics_Concepts/Heritability.md). The same caveats mentioned when I [ran LDSC on the PPP proteomic GWAS](../UKBB_PPP/PPP_LDSC.md) apply here.



As is standard for LDSC analysis, I restricted to the UKBB PPP summary statistics to Hapmap3 variants, and excluded the MHC region.  I used the standard thousand genomes linkage disequilibrium scores provided by the authors of LDSC.


The results are below.



{{
data_table(
"docs/_figs/decode_somascan_smp_heritability_hapmap_3_display_table.parquet",
caption="SNP heritability computed by LDSC on the deCODE proteomics GWAS. Columns: assay_id: id of the proteomic assay; protein: name of gene/protein under study;  variant-set: all-variants indicates all hapmap3 variants are included, while cis_excluded indicates that 1-MB region around the gene under study is excluded; h2: LDSC heritability estimate; h2_se: jackknife standard error of heritability; intercept: LDSC intercept; mean_chi2: mean chi squared statistic across included variants; n_snps: number of hapmap3 variants included, which can vary as different variants pass quality control for different proteomic gwas; n_bar: number of participants in cohort with valid proteomic data for the protein under study, averaged across variants; p: p value for test that heritability is not zero; ratio: LDSC attenuation ratio, computed only when intercept and mean_chi2 are sufficiently greater than 1.", id ="decode_ldsc_table"
)
}}


Parallel to our observations for the PPP LDSC analysis, here we observe a high degree of similarity between the cis-excluded and all variants results. Also, in general the intercepts and attenuation ratios indicate a low degree of confounding due to population stratification.