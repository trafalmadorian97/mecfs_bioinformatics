---
tags:
  - CT-LDSC
---
# Proteomic Cross Platform CT-LDSC

Because proteins are the fundamental biological effector molecules, comparing a trait GWAS to proteomic GWAS can shed light on the mechanisms driving the trait. 

This repo contains tasks to analyze trait GWAS via two distinct proteomic GWAS panels:

- [The UK Biobank](../../../Data_Sources/UKBB.md) [Pharma Proteomics Project](../../../Data_Sources/UKBB_PPP.md)[@sun2023plasma], which uses the Olink[@wik2021proximity] dual-antibody assay.
- The [deCODE](../../../Data_Sources/deCODE.md)[@eldjarn2023large] proteomics study, which uses the SomaScan[@kraemer2024crossing] modified aptamer assay.

These two panels measure many of the same proteins, so it is of interest to understand how they relate.  Note that both the Olink and SomaScan assays are affinity-based: they rely on antibodies or aptamers binding to specific amino acid sequences in their target proteins. If two assays of the same protein have different target amino acid sequences, they may produce different results, due to being differentially sensitive to alternative variations of the target protein (called alternative proteoforms).  This phenomenon is known as an epitope effect.

To better understand the consistency or lack thereof between the two panels, I used [CT-LDSC](../../../Bioinformatics_Concepts/Cross_Trait_LDSC.md) to estimate genetic correlation between the SomaScan GWAS and the Olink GWAS. I focused on proteins measured in both panels with significant heritability in both panels as estimated by [LDSC](../../../Bioinformatics_Concepts/LDSC.md) in both studies (call these 'well-estimated'). Such proteins are more likely to have reliably estimated genetic correlation.


The histogram below shows the distribution of cross-platform genetic correlations for proteins common to the SomaScan and Olink proteomics GWAS.


{{
static_img_embed("docs/_figs/ppp_decode_rg_cis_excluded_histogram.svg",width="100%")
}}


The full list of cross-platform genetic correlations among well-estimated proteins is in the table below:

{{
data_table("docs/_figs/ppp_decode_rg_cis_excluded_display_table.parquet",id="cp-rg")
}}


If the two proteomic platforms were measuring exactly the same quantities, we would expect cross-platform genetic correlation of well-measured proteins to tightly cluster around 1. Instead, we observe a median genetic correlation close to 0.7. For a few proteins, the cross-platform genetic correlation is close to zero or even negative.

The likeliest explanation is the kind of epitope effects mentioned above: the SomaScan aptamer and Olink antibodies may be measuring different proteoforms.  It is also possible that some part of the discrepancy is due to population-level differences between the genetics of British and Icelandic individuals.