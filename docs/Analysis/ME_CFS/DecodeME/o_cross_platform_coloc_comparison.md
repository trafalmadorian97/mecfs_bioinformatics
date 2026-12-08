# Cross-platform proteomic coloc comparison


We have run colocalization sweeps comparing the DecodeME summary statistics to proteomic GWAS from the [UK Biobank Pharma Proteomics Project](m_PPP_coloc_DecodeME.md) and the [deCODE SomaScan proteomics study](n_SomaScan_coloc_DecodeME.md).  It is of interest to compare these results.  In the table below, I list every locus/protein pair at which decodeME colocalized with a PPP or deCODE proteomic GWAS with a $P(H_4)\ge 0.8$.  



{{
cross_platform_coloc_table("docs/_figs/decode_me_gwas_1_exploratory_ppp_decode_coloc_table_filtered.parquet",id="cross-platform-coloc")
}}

Notable observations:

**Locus chr1:7941726-8941726**: At this locus, DecodeME has three colocalization hits with proteins from the Olink PPP study: **DRAXIN**, **TCL1A**, **FCRL1**.  All three of these proteins were measured in the deCODE SomaScan proteiomics study, but none had a sufficiently strong hit at the locus.  In the case of **TCL1A** and **FCRL1**, I suspect this may merely be a power issue.  deCODE SomaScan has relatively strong sub-threshold signals for these proteins at this locus.  Moreover, in a sample of 1,514 Icelanders whose proteomes were measured by both Olink and Somascan, the correlation between the Olink and SomaScan measurements for these proteins was around 0.75.  Thus, I suspect that if the deCODE SomaScan study had included more participants, we would have seen colocalization for the protein **TCL1A** and **FCRL1**. **DRAXIN** is a different story: the correlation for this protein in the 1,514 Icelanders is -0.0300, and the SomaScan signal for **DRAXIN** at this locus is weak.  This suggests that for this protein, Olink and SomaScan may in fact be measuring different things.  This could be explained by epitope effects, or by off target binding of these affinity assays. I would be more inclined to trust the PPP **DRAXIN** assay than the Olink assay, since the PPP assay has a cis-pqtl.


