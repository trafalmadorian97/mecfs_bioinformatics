---
tags:
  - CT-LDSC
---
# Proteomic Cross Platform CT-LDSC

Proteins are the fundamental biological effector molecules.  Comparing a trait GWAS to proteomic GWAS can sometimes shed light on the mechanisms driving the trait. For this reason, proteomic GWAS are extremely valuable.  

In this repo we currently have tasks to download and analyze two sets of proteomic GWAS:

- [The UK Biobank](../../../Data_Sources/UKBB.md) [Pharma Proteomics Project](../../../Data_Sources/UKBB_PPP.md), whose measurements are derived from the OLink dual-antibody assay.
- The [deCODE](../../../Data_Sources/deCODE.md) proteomics study, whose measurements are derived from the SomaScan modified aptamer assay.

These two studies measure many of the same proteins, so it is of interest to understand how they relate to one another.  Note that both the OLink and SomaScan assays are affinity-based: they rely on antibodies or aptamers bindings to specific amino acid sequences in their target proteins. If two assays of the same protein have different target amino acid sequences, they may produce different results, due to being differentially sensitive to alternative forms of the target protein (alternative proteoforms).  This phenomenon is known as an epitope effect.

To better understand the consistency or lack thereof between the two sets of proteomic GWAS, for proteins  common to the two studies I used [CT-LDSC](../../../Bioinformatics_Concepts/Cross_Trait_LDSC.md) to estimate genetic correlation between the SomaScan GWAS and the OLink GWAS. I focused on proteins with significant heritability as estimated by [LDSC](../../../Bioinformatics_Concepts/LDSC.md) in both studies (call these 'well-estimated'), as such proteins are more likely to have reliably estimated genetic correlation.


The histogram below shows the distribution of cross-platform genetic correlations for proteins common to the SomaScan and Olink proteomics GWAS.


{{
static_img_embed("docs/_figs/ppp_decode_rg_cis_excluded_histogram.svg",width="100%")
}}


The full list of cross-platform genetic correlations among well-estimated proteins is in the table below:

{{
data_table("docs/_figs/ppp_decode_rg_cis_excluded_display_table.parquet",id="cp-rg")
}}


If the two proteomic studies were measuring exactly the same quantities, we would expect cross-platform genetic correlation of well-measured proteins to tightly cluster around 1. Instead, we observe 