# Cross-platform proteomic coloc comparison


We have run colocalization sweeps comparing the DecodeME summary statistics to proteomic GWAS from the [UK Biobank Pharma Proteomics Project](m_PPP_coloc_DecodeME.md) and the [deCODE SomaScan proteomics study](n_SomaScan_coloc_DecodeME.md).  It is of interest to compare these results.  

## Results

In the table below, I list every locus/protein pair at which decodeME colocalized with a PPP or deCODE proteomic GWAS with a $P(H_4)\ge 0.8$.  



{{
cross_platform_coloc_table("docs/_figs/decode_me_gwas_1_exploratory_ppp_decode_coloc_table_filtered.parquet",id="cross-platform-coloc")
}}

## Discussion

**Locus chr1:7941726-8941726**: At this locus, DecodeME has three colocalization hits with proteins from the Olink PPP study: **DRAXIN**, **TCL1A**, **FCRL1**.  All three of these proteins were measured in the deCODE SomaScan proteiomics study, but none had a sufficiently strong hit at the locus.  In the case of **TCL1A** and **FCRL1**, I suspect this may merely be a power issue.  deCODE SomaScan has relatively strong sub-threshold signals for these proteins at this locus.  Moreover, in a sample of 1,514 Icelanders whose proteomes were measured by both Olink and Somascan, the correlation between the Olink and SomaScan measurements for these proteins was around 0.75.  Thus, I suspect that if the deCODE SomaScan study had included more participants, we would have seen colocalization for the protein **TCL1A** and **FCRL1**. **DRAXIN** is a different story: the correlation for this protein in the 1,514 Icelanders is -0.0300, and the SomaScan signal for **DRAXIN** at this locus is weak.  This suggests that for this protein, Olink and SomaScan may in fact be measuring different things.  This could be explained by epitope effects, or by off target binding of these affinity assays. I would be more inclined to trust the PPP **DRAXIN** assay than the Olink assay, since the PPP assay has a cis-pqtl.

The human protein atlas marks both [**TCL1A**](https://www.proteinatlas.org/ENSG00000100721-TCL1A) and [**FCRL1** ](https://www.proteinatlas.org/ENSG00000163534-FCRL1) as enriched in T and B cells. [**DRAXIN**](https://www.proteinatlas.org/ENSG00000162490-DRAXIN), on the other hand, is marked as associated with axon guidance.  


**Locus chr3:48778142-49778142**: [**SELENOW**](https://www.proteinatlas.org/ENSG00000178980-SELENOW) and [**LAMTOR3*](https://www.proteinatlas.org/ENSG00000109270-LAMTOR3)*, the two proteins colocalizing with DecodeME at this locus, are measured only by Somascan and not by Olink.  Both are classified by the human protein atlas as broadly expressed housekeeping proteins.


**chr5:92595743-93595743**:  [**NUDT12**](https://www.proteinatlas.org/ENSG00000112874-NUDT12) is measured by Somascan but not by Olink.  The human protein atlas calls it a "mRNA decapping enzyme".



**chr12:7360921-8360921**:  The only colocalization hit at this locus is [DHFR](https://www.proteinatlas.org/ENSG00000228716-DHFR/tissue), which is measured in SomaScan only.  Note that DHFR lacks a SomaScan cis-pQTL, reducing our confidence that the assay is measuring the correct protein.


**chr12:123424955-124424955**:  This is locus has a large number of colocalizing hits, which suggests it plays a central role in gene-regulatory networks. Notably, this is the only locus at which DecodeME colocalizes both with SomaScan and Olink assays. The diversity of colocalizing proteins at this locus makes interpretation challenging.


