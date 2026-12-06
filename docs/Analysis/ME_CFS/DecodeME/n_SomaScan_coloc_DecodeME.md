---
tags:
  - ABF colocalization
---
# deCODE SomaScan Proteomic Colocalization


I used [ABF colocalization](../../../Bioinformatics_Concepts/Colocalization.md)[@giambartolomei2014bayesian] to search for loci at which [DecodeME](../../../Data_Sources/DecodeME.md) GWAS-1[@genetics2025initial] colocalized with SomaScan[@kraemer2024crossing] proteomic GWAS from the [deCODE](../../../Data_Sources/deCODE.md) Icelandic proteomics study.

## Results

This was an exploratory analysis, so I included all DecodeME loci at which the lead DecodeME variant had a p value less that $10^{-5}$.  Note that this is a looser threshold than is normally used for genome-wide significance.  The main results follow.  The table below includes all protein/ locus pairs at which the probability of colocalization exceeds 80%.


{{
coloc_results_table("docs/_figs/decode_me_gwas_1_lead_p_1e_5_decode_somascan_smp_coloc_display.parquet",
id="decodeme-somascan-coloc")
}}



Similar caveats to those mentioned in the [PPP colocalization sweep](m_PPP_coloc_DecodeME.md) apply here.

## Discussion

- At the **chr1:7941726-8941726** locus, three proteins from the PPP study had hits.  Notably, these three proteins were also assayed in the deCODE SomaScan study, but none of the three SomaScan proteomic GWAS had hits at this locus. This result is interesting and hard to interpret.