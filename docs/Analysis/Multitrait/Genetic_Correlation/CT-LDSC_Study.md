---
tags:
- CT-LDSC
hide:
- toc
---
# CT-LDSC

I applied [cross-trait linkage disequilibrium score regression](../../../Bioinformatics_Concepts/Cross_Trait_LDSC.md)[@bulik2015atlas] to estimate [genetic correlation](../../../Bioinformatics_Concepts/Genetic_Correlation.md) between diverse phenotypes, including the ME/CFS phenotype defined in [DecodeME](../../../Data_Sources/DecodeME.md)[@genetics2025initial].  The genetic correlations are plotted in the heatmap below. Asterisks denote Bonferroni-corrected statistically significant correlations.





{{ plotly_embed("docs/_figs/initial_genetic_correlation_by_fast_ct_ldsc_plot.html", id="ct-ldsc-plot") }}


The traits are:

- **Asthma** from the GWAS of Han et al.[@han2020genome]  Numerous authors have theorized a relationship between autonomic dysfunction, ME/CFS, and the activation of mast cells[@novak2022mast], but the evidence supporting these theories typically comes from small studies. I added asthma as a prototypical example of a common disease involving the IgE/ mast cell immune axis[^asthma_note].
- **C-reactive protein** from the GWAS of Said et al.[@said2022genetic]. C-reactive protein is a fundamental blood biomarker used to assess the acute inflammatory response. Given the association of ME/CFS with viral infection and the long-populated immune connection, I thought it worth including.
- Diastolic blood pressure (**DBP**) from the Keaton et al.[@keaton2024genome] It has been postulated that ME/CFS is related to dysregulation of blood flow[@van2020cerebral].  I included the Keaton study as a well-powered, well-measured GWAS of a blood-flow related trait.
- **Educational attainment** from Lee et al[@lee2018gene], an example of an extremely complex trait with many determinants, some which lie in the central nervous system.
- **Heart-rate recovery** after exercise from the GWAS of Verweij et al.[@verweij2018genetic]. Heart rate recovery after exercise is believe to measure aspects of the autonomic nervous system[@cole1999heart]. Since various theorizers have linked ME/CFS to the autonomic nervous system, this seemed a worthwhile point of comparison.
- **Inflammatory bowel disease** from Liu et al.[@liu2023genetic] Like asthma, IBD is an immunological disease, but it operates via a different subsystem of the immune system.  I was interested in observing how this contrast is reflected in genetic correlations.
- Levels of **Epstein-Barr Viral DNA**, from the GWAS of Nyeo et al.[@nyeo2026population].  Many ME/CFS patients report that their illness began with a serious infection. "Post-viral fatigue" lasting several months after EBV or another viral illness is well-known, and it has been speculated that ME/CFS is a severe form of this common condition.  Some researchers even theorize that ME/CFS is driven by latent viruses, though the evidence for this is inconclusive.  Given this background, it makes sense to compare the genetic architecture of ME/CFS to that of various infectious phenotypes.
- **Fibromyalgia**, from the GWAS of Kerrebijn at al.[@kerrebijn2026genetic].  This GWAS has the advantage of having a fairly large number of Fibroymalgia cases, but the disadvantage that its phenotyping is ICD-based and thus imprecise.  In their paper, the authors noted some overlap between loci that were significant for Fibroymalgia and those reported by DecodeME.
- **Lupus** from the GWAS of Bentham et al.[@bentham2015genetic] Lupus is immunological disease with a mechanism related to antibodies to nuclear proteins and immune complexes.
- ME/CFS, from **DecodeME**[@genetics2025initial].
- **Migraine**, from the UK biobank GWAS of Migraine[^migraine_note].
- **Multi-site pain**, from Johnston et al.[@johnston2019genome] The DecodeME preprint reported colocalization between the ME/CFS signal and a multi-site chronic pain signal at a locus on chromosome 17.  I added multi-site pain to investigate whether there was evidence of genome-wide matching between pain and ME/CFS, in addition to localized matching.
- **Reaction Time** from the GWAS of Davies et al.[@davies2018study].  Recent ME/CFS evidence points to the nervous system, but many GWAS of neurological traits use inexact, subjective assessment criteria.  Reactive time is an example of a neurological trait that can be objectively measured.  Note that a larger value of this trait corresponds to a slower reaction time in reflex testing.
- **Schizophrenia** from the 2022 PGC study[@trubetskoy2022mapping]. Unlike certain other common complex diseases of the central nervous system, schizophrenia has a severe and relatively distinctive phenotype, which reduces the likelihood of diagnostic error.  In addition to involving genes active in neurons, genetic risk for schizophrenia appears to also be driven by the immunological genes[^sch_note].  It may thus be reasonable to describe schizophrenia as a neuroimmune condition. ME/CFS has also been called a neuroimmune condition, though the phenotypes of the two diseases are vastly different.
- **Seropositive rheumatoid arthritis** from the deCODE meta-GWAS[@saevarsdottir2022multiomics]. This is another autoimmune condition.  Again, given the speculation of an auto-immune connection in ME/CFS, I thought it a worthwhile comparison.  The use of the seropositive subset of patients has the advantage of greater diagnostic certainty, which produces a less noisy GWAS.
- **Sleep Duration** and **Sleep Efficiency** from the study of Portas et al.[@portas2026genetic].  Most case definitions of ME/CFS list unrefreshing sleep as an important symptom.  It therefore makes sense to compare the genetic architecture of ME/CFS with that of sleep traits.
- **Syncope** from the GWAS of Aegisdottir et al.[@aegisdottir2023genetic] ME/CFS is often categorized as a disease of the autonomic nervous system, and grouped with Syncope and POTs.

## Comment on results
- Fibromyalgia is the trait most strongly genetically correlated with ME/CFS. This intriguing finding deserves follow-up.
- The second most strongly genetically correlated trait is multi-site pain. This is consistent with the [observation](https://www.s4me.info/threads/genome-wide-association-study-of-multisite-chronic-pain-in-uk-biobank-2019-johnston.44973/post-674317) that the Manhattan plots for DecodeME and multi-site pain appear to match closely at several loci.  This finding also deserves follow-up.
- ME/CFS also has significant genetic correlations with schizophrenia, syncope, migraine, asthma, and lupus.  As is often the case in genetic correlation studies, these correlations are difficult to interpret. There are numerous possible theories.  For instance, the correlation between asthma and ME/CFS could reflect an IgE-related immune etiology, while the correlation between ME/CFS and Schizophrenia could reflect neurological etiology; or all correlations could reflect some common immune pathway. 
- Interestingly, C-reactive protein is significantly more genetically correlated with multisite pain and fibromyalgia than with DecodeME. It is unclear what this indicates.  One could speculate that some proportion of patients with fibromyalgia are multisite pain actually have an underlying undiagnosed autoimmune condition.

## Next steps

- Techniques like GenomicSEM[@grotzinger2019genomic] (especially [GWAS by Subtraction](../../../Bioinformatics_Concepts/GWAS_By_Subtraction.md)[@demange2021investigating]), LCV[@o2018distinguishing], and MiXeR[@frei2019bivariate] may elucidate the causal structure of correlations discovered so far.
-  The inclusion of additional well-chosen phenotypes in the correlation study may shed light through triangulation.

## Reproducing

To reproduce these results, use {{ api_link("this script", "mecfs_bio.analysis.ct_ldsc_analysis") }}.


[^sch_note]:  See _"Identification of Genes for Schizophrenia Highlights the Interplay of Rare and Common Risk Variants_" in Chapter 1 of Kandel et al.[@kandel2021principles] and also the [S-LDSC analysis of schizophrenia](../../Schizophrenia/PGC_2022/S-LDSC_SCH_Analysis.md) in this repo.

[^asthma_note]: See _Janeway's Immunobiology,_[@murphy2022janeway] _Chapter 14: Allergic Diseases_.


[^migraine_note]: See GWAS catalog the entry [here](https://www.ebi.ac.uk/gwas/studies/GCST90473326).