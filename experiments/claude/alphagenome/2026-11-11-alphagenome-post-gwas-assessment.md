# AlphaGenome for post-GWAS analysis: assessment

Written 2026-11-11, the day AlphaGenome 2 (AG2) was released. It answers one question: can AlphaGenome
help the post-GWAS analyses in this repo produce insight into disease mechanism from GWAS summary
statistics? The claims below come from reading both preprints in full text (sources at the end).
Statements marked *(inference)* are my judgement, not something the papers say.

**Verdict:** yes, but in specific places. The best uses are interpreting individual loci and
cell-type enrichment. Using AlphaGenome scores as a genome-wide prior for fine-mapping is likely to
change little.

## What is available

- **AG2 API:** free for non-commercial research, with commercial access in private preview. Each
  call takes a 1 Mb DNA sequence, one condition and a species. A condition is a tissue, cell line,
  cell type or cell state. It is chosen from a dictionary of ontology-defined reference conditions
  (about 500 primary-cell conditions are used for the precomputed panels), or inferred from a
  user-supplied scRNA-seq profile by a cell encoder, with no fine-tuning. Outputs cover RNA
  coverage, CAGE, splicing, ATAC/DNase, histone marks, TF binding, CpG methylation, scalar gene
  expression and contact maps. Human analyses use GRCh38.
- **AG2 GWAS panel (precomputed, downloadable):** 6,825,839 SNVs scored across 510 primary-cell
  conditions (504 reference plus 6 expression-conditioned). The SNVs are the union of:
  - gnomAD v4.1 variants with genome AF between 0.05 and 0.95 (6.13M);
  - all SNVs in Open Targets Platform 26.03 SuSiE credible sets (1.88M);
  - the TraitGym complex-trait benchmark.

  Indels are excluded. **The released version is filtered by effect size**, so in effect it is a set
  of variant→gene→cell-type calls with a predicted direction, not dense scores. The subsection
  "What “scored” means in the GWAS panel" below explains what a score is.
- **AG2 enhancer–gene (E2G) atlas:** distal enhancer–gene links across 640 primary single-cell
  conditions for 39,323 GENCODE v46 genes. It is on the same downloads page
  (https://deepmind.google.com/science/alphagenome/downloads).
- **AG1 Atlas:** dense precomputed effects for all ~9B possible hg38 SNVs plus >100M biobank indels,
  across 11 modalities. It adds the AVI (AlphaGenome Variant Impact) summary score and genome-wide
  motif maps. It is available through the API and https://alphagenome.google/atlas.

### What "scored" means in the GWAS panel

A panel score is the predicted effect of one SNV on the expression of one gene in one condition.
There is no single number per variant. The AG2 preprint defines it in the Methods sections
"Variant scoring", "GWAS panel" and "Definition of called variants".

- **Unit of scoring.** The unit is a triple of variant, gene and condition. The genes are the
  GENCODE v46 protein-coding genes near the variant; the single-cell expression head predicts every
  annotated gene in the 1 Mb input window.
- **Computation.** AG2 takes the 1 Mb of hg38 sequence centred on the SNV and runs it twice, once
  with the REF allele and once with the ALT allele, conditioned on the chosen condition. Its
  single-cell gene expression head outputs a scalar predicted expression level, in CPM (counts per
  million), for each gene in the window.
- **The score.** The score is the natural-log fold change between alleles:

  Δexpr = ln(ŷ_ALT + 0.001) − ln(ŷ_REF + 0.001),

  where ŷ_ALT and ŷ_REF are the predicted CPM of the gene with each allele. It is signed relative to
  the ALT allele, so a positive score means ALT is predicted to raise expression. A score of 0.1 is
  about a 10% change.
- **Expression level.** For each triple the authors also recorded the gene's predicted expression,
  log(CPM + 1), for whichever allele is expressed more. A large fold change on a gene the condition
  barely expresses is not meaningful, so this level is used as a second filter.
- **Output channels.** The single-cell expression head has 14 output channels. They cover the
  combinations of assay chemistry and processing pipeline (for example 10x 3′ and 10x 5′),
  suspension type (whole cell or nuclei) and strand. A gene is read only from channels on its own
  strand. So one triple has several candidate scores, one per compatible channel. The channels
  differ because, for example, nuclear RNA is enriched for nascent transcripts and 3′ and 5′ kits
  capture opposite ends of the molecule.
- **Calls.** A triple is *called* if at least one channel has |Δexpr| > 0.1 and log(predicted
  CPM + 1) > 1.5. When several channels pass, the authors keep the one with the largest |Δexpr|.
  That channel also fixes the sign. The thresholds were calibrated on TenK10K single-cell eQTLs and
  gave about 280-fold enrichment for fine-mapped eQTLs over background variants.
  - The paper does not say whether "the condition's channels" means all 14 predicted channels or
    only those with training data for that condition.
- **Size and sparsity.** Per SNV the full output is 510 conditions × nearby genes × compatible
  channels, many billions of numbers in total. Only 134,813 of the 6,822,130 analysed SNVs (about
  2%) were called for at least one gene in at least one condition, giving 152,849 variant–gene
  calls.
- **What is released.** The download page has one 3.2 GB zip, alphagenome2_predictions.zip,
  holding both these scores and the E2G atlas. Per Data availability it contains "single-cell
  expression variant effect scores … filtered … on the basis of effect sizes". So for a panel SNV,
  having no row means it fell below the filter, not that its effect is exactly zero. Figure 5c calls
  the panel "multimodal", but only expression scores are analysed or released; for accessibility or
  splicing effects use the API or the AG1 Atlas.
  - Not checked: the exact columns and filter cutoffs of the released files. A ranged request to the
    zip without signing in returned HTTP 500.

## What the papers support

- **Cell-type mapping recovers known biology.** The AG2 paper pooled credible-set SNVs per trait and
  tested each condition with a one-sided Fisher test against background common variants. 17 of 28
  traits had at least one enriched condition (FDR ≤ 1e-7). The hits match known biology: microglia
  for Alzheimer's, cardiomyocytes and sinoatrial-node pacemaker cells for atrial fibrillation,
  prostate luminal epithelium for prostate cancer, immune lineages for autoimmune traits.
- **Calls track causal probability.** The AG2 call rate rises with PIP, and the rise is much
  stronger in each trait's top-enriched condition. It holds equally for credible sets that do *not*
  colocalize with any Open Targets eQTL or sc-eQTL. So AG2 adds information beyond eQTL catalogues.
- **Direction of effect.** Combining the sign of the predicted expression change with the GWAS β
  gives a "gene dosage → trait" direction. This agreed with the rare loss-of-function burden
  direction in 75.4% of 65 trait–gene pairs, and in 84.6% of 13 pairs where the nominated gene was
  not the nearest gene.
- **Locus examples.**
  - IBD at 21q22: rs2836882 → ETS2 in gut macrophages, reproduced.
  - Height: rs2038740 → SCUBE3 in chondrocytes, 67 kb away, rather than the nearby TCP11. The
    effect localized to embryonic limb chondrocytes via expression conditioning.
- **eQTL benchmarks.** On TenK10K sc-eQTL causality, recall at 90% precision rose from 16% (AG1-sc)
  to 30%. Sign recall rose from 23% to 43%.

## Limitations the papers state

- "At high precision, AlphaGenome 2 recovers only a minority of fine-mapped eQTLs and putatively
  causal GWAS variants." Effects are underestimated outside accessible chromatin, at very distal
  elements, and for post-transcriptional mechanisms.
- Gains on complex traits are small. On the TraitGym complex-trait benchmark, AG1-based AVI beat the
  next-best method by AUPRC 0.28 vs 0.27. Collapsed to a cell-type-agnostic score, AG2 *matched*
  GPN-Star (conservation), and the AG2 + GPN-Star combination was best.
- Transient, stimulated and disease cell states are under-represented in training and in the GWAS
  panel. Fine-grained neuronal subtypes are hard to resolve.
- Trans effects are not modelled. Condition embeddings are correlational.

## How this maps onto the repo, by expected payoff

1. **Interpreting individual DecodeME loci (highest value, cheap).** DecodeME has few loci, so depth
   per locus beats genome-wide power. For each SuSiE credible set, score every member variant with
   the AG2 API across a chosen set of conditions: immune subsets, microglia, astrocytes, neurons,
   muscle, endothelium. This gives candidate causal variant → target gene → cell type → sign, plus
   attribution showing which motif is broken. It pairs naturally with the protein coloc and MR work:
   the AG2-predicted sign can be checked against the pQTL or MR direction. Main work: mapping b37
   credible sets to hg38, plus an API-backed Task. Detailed sketch:
   `experiments/claude/design_specs/2026-12-09-alphagenome-locus-interpretation-design.md`.
2. **Cell-type screen via S-LDSC (good value, rigorous).** Turn each condition's AG2 calls into an
   annotation and run it through the vectorized S-LDSC, conditional on baseline-LD. This is stricter
   than the paper's Fisher test, because AG2 calls are enriched in cCREs and conserved bases
   (2–5× more likely at phyloP ≥ 2.27), which baseline-LD already captures. Caveats:
   - *Coverage:* the panel lacks variants with MAF 1–5%, which the LD-score reference SNPs include.
     Either treat them as 0 (a mild bias) or build the annotations from the dense AG1 Atlas.
   - *Prior experience (inference):* earlier deep-learning annotations (Basenji/DeepSEA-derived)
     added only modest information beyond baseline-LD in S-LDSC. I am citing Dey et al. 2020 from
     memory, not from a re-read. Validate on traits the repo already processes before trusting
     ME/CFS results: Alzheimer's→microglia, IBD/RA/lupus→immune, LDL→hepatocytes.
3. **Variant-to-gene mapping for MAGMA/POPs (moderate).** E2G links could replace or add to
   window-based SNP→gene assignment, giving cell-type-specific gene sets.
4. **PolyFun priors (lowest priority).** This needs non-baseline-LF annotation ingestion
   ("Approach 3"). Given the TraitGym margins, expect small changes in PIPs. Revisit after item 2
   shows whether the annotations carry information beyond baseline-LD.

**Recommendation:** start with item 1 on DecodeME plus a positive-control trait, then item 2. AG2
can't replace statistical fine-mapping. Apply it to credible sets, not lead SNPs, because LD still
decides which variants are candidates.

**ME/CFS-specific idea (inference):** expression conditioning lets AG2 score variants in cell
states its reference catalogue lacks, such as activated immune states or public patient-derived
scRNA-seq. This addresses the "disease states under-represented" limitation directly.

## Sources

- AG2 blog: https://deepmind.google/blog/alphagenome-2-deciphering-how-cells-read-dna-to-better-understand-disease/
- AG2 preprint (Gayoso, Mottram, Karollus et al. 2026):
  https://storage.googleapis.com/deepmind-media/DeepMind.com/Blog/alphagenome-2-deciphering-how-cells-read-dna-to-better-understand-disease/alphagenome-2.pdf
  The relevant parts: Fig. 5, the "GWAS panel" and "E2G atlas" Methods sections, and Data
  availability.
- AlphaGenome Atlas preprint:
  https://storage.googleapis.com/deepmind-media/DeepMind.com/Blog/alphagenome-atlas-a-predictive-map-of-every-possible-dna-letter-change-in-the-human-genome/alphagenome-atlas.pdf
  (also medRxiv 10.64898/2026.09.16.26363192)
- API client: https://github.com/google-deepmind/alphagenome; docs at https://www.alphagenomedocs.com/
- Borzoi-informed fine-mapping (related prior work): https://www.biorxiv.org/content/10.1101/2025.07.09.663936
