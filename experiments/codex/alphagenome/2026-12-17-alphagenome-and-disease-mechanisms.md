# Can AlphaGenome help us infer disease mechanisms from GWAS summary statistics?

17 December 2026 · Research assessment

**Yes, for choosing between biological explanations of an association.** I would start with a small
AlphaGenome 2 (AG2) study of DecodeME, the repository’s main example for myalgic
encephalomyelitis/chronic fatigue syndrome (ME/CFS), on chromosomes 15, 1 and 17. Each poses a
different question. Can we find a target where expression studies found none? Can we choose
among eleven candidates? Can we identify a relevant cell type when the gene already looks
convincing?

A genome-wide association study (GWAS) tells us which alleles are more common in cases.
Nearby variants are often inherited together, a correlation called linkage disequilibrium
(LD). The same association can therefore implicate dozens of variants. Statistical
fine-mapping uses the summary statistics and an LD reference to narrow that list. AG2
makes a molecular prediction for each candidate variant. Given roughly a million DNA bases and a cell
context, it predicts how molecular readouts change when we substitute one allele for
another. It can do this without individual patient genotypes.

That division of labour makes **a gene and a cell type potentially easier to identify
than the causal base**. If several plausible variants predict lower expression of the
same gene in monocytes, we can ask whether carriers of the risk allele show that change
in monocytes. Even a positive answer would leave open whether that change mediates
disease or accompanies another causal effect. This assessment proposes tests. I have
not generated AG2 predictions for DecodeME.

## Applications in priority order

I ranked these by the decision they could change in this repository, the evidence for
that use and the amount of new data needed. The order is for ME/CFS with today's
summary statistics. A trait with hundreds of independent associations would move
cell-type enrichment higher.

| Rank | Application | Decision it could change |
| --- | --- | --- |
| 1 | Rank target genes and cell types across whole fine-mapped signals | Which gene and cell should we investigate first, and how dependent is that choice on one variant? |
| 2 | Compare predicted direction with expression and protein genetics | Should we pursue a local RNA effect, a circulating protein mechanism, or separate signals? |
| 3 | Look for altered splicing and trace candidate enhancers to genes | Which molecular event should we measure, especially when total expression is uninformative? |
| 4 | Compare resting and stimulated states within a lineage | In which state would a proposed effect be easiest to detect? |
| 5 | Test cell-type enrichment across loci or across the genome | Can sequence predictions distinguish a particular lineage within the broad brain signal? |
| 6 | Use enhancer links in gene and pathway analyses | Would assigning distal variants to different genes change the pathways we prioritize? |
| 7 | Add AG2 scores to fine-mapping priors | Can we narrow credible sets while retaining the causal variants as often as promised? |

## 1. Find a target even when we cannot resolve the variant

The repository has six regions from DecodeME GWAS-1 fine-mapped with SuSiE, a model
that can separate several association signals in one region. For each signal, a
credible set lists plausible causal variants. SuSiE's component weight, alpha, describes
how support for that signal is distributed among variants. The following figures use
the standard uniform-prior fit with up to ten signals, retaining palindromic variants.
Weights are normalized within each reported set, before any conversion of genome build.
At chr1, following up only the five highest-ranked variants would leave 81% of the
weight unexplored.

| Region (GRCh37) | Variants | Weight of top five | What would change our interpretation? |
| --- | ---: | ---: | --- |
| [chr15, 54.5–55.5 Mb](../../../docs/Analysis/ME_CFS/DecodeME/Fine_Mapping/SUSIE/d_Chr15_54M_55M_Locus.md) | 147 | 25% | The repo labels the lead UNC13C. DecodeME nominated CCPG1 by proximity because no gene passed its expression colocalization threshold. Compare both with every scorable neighbour. Does the answer survive removing 15:55158922, which carries about 21% alone? |
| [chr1, 173.5–174.5 Mb](../../../docs/Analysis/ME_CFS/DecodeME/Fine_Mapping/SUSIE/a_Chr1_173M_174M_Locus.md) | 75 | 19% | The repo labels the lead DARS2. Eleven genes passed DecodeME's expression criterion, including DARS2 and RABGAP1L. Does one cell context separate their predictions? |
| [chr17, 50–51 Mb](../../../docs/Analysis/ME_CFS/DecodeME/Fine_Mapping/SUSIE/e_Chr17_50M_51M_Locus.md) | 63 | 22% | Both analyses point to CA10. Does the association predict a neuronal effect, a broader effect, or a stronger effect on another gene? |

The [repo's lead assignments](../../../docs/Analysis/ME_CFS/DecodeME/a_DecodeME_Lead_Variants.md)
and the [DecodeME preprint](https://doi.org/10.1101/2025.08.06.25333109) answer different
questions. DecodeME tested whether disease and expression associations plausibly share
a causal variant, called colocalization. It assumed one causal variant per trait in the
region and required at least 75% posterior support in one of 50 tissues.

**CA10 illustrates the gap between gene and mechanism.** In DecodeME supplementary
tables A (local workbook `papers/decodeme_supplementary_tables_A.xlsx`, sheets S5 and S6), the sole qualifying CA10 tissue was **prostate** (0.835).
The preprint also reports 92.8% support for a shared association with multisite chronic
pain in a subregion (Fig. 5). Neither result identifies the cell mediating pain.
Include prostate as a comparator where available, alongside neurons, astrocytes,
microglia and non-neural controls. A neuronal prediction would motivate checking
allele-specific expression in relevant neural cells. A prostate-only prediction would
leave the neural hypothesis unresolved. Simply returning CA10 as the top gene adds little.

### How to rank the hypotheses

- Score every member against the same prespecified panel spanning brain, immune cells,
  endothelium and muscle, plus the relevant comparators. Convert the GRCh37 alleles to
  GRCh38, verify the reference sequence and orient the GWAS effect to the alternate
  allele. Join genes by stable identifier. Record which genes the model actually returns
  for each variant. A missing gene near a window boundary is unassessed.
- For each gene and cell context, sum the weights of variants passing an expression
  threshold. Separately report the **largest predicted effect** and its variant weight.
  The first ranking rewards support across plausible alternatives. The second catches
  an unusually strong effect at a poorly resolved variant. Show continuous effects,
  the largest contributor and the result after removing it. Linked variants do not
  supply independent replications.
- For example, suppose variants carrying 30% of the set weight call gene A, while one
  variant carrying 2% gives gene B the largest effect. If 10% is unscored for each gene,
  A still leads on called weight even if every missing prediction favours B. B remains
  worth checking if its effect is unusual among matched local variants. **30% describes
  weight passing a model rule. It gives no calibrated probability that A causes disease.**
- Compare peaks with maxima from equally large local sets matched on allele frequency,
  variant class and distance to a transcription start site. Repeat the full search over
  genes and conditions in each draw. Use this as a descriptive check on how easily a
  striking hit arises. If coverage or the local comparison pool is poor, withhold the
  comparison. Report unresolved loci.

Start with uniform priors. Repeat with the repository's internal and external PolyFun
functional priors and with single-base variants alone. At chr1 the top five carry about
80% under the external prior versus 19% under uniform weights. A switch in target would
be important evidence of prior dependence. At chr20, investigate why stricter filtering
removes a singleton set before interpreting it. At chr6, the 97–99 Mb set disappears
under both functional priors and the 26–27 Mb region has no uniform set. Leave missing
signals explicit. These figures come from the [December tabulation of SuSiE outputs](../../claude/design_specs/2026-12-09-alphagenome-locus-interpretation-design.md#starting-point-and-run-order).

## 2. Test the direction and distinguish competing molecular explanations

**RABGAP1L is the strongest reason to do this analysis now.** The DecodeME preprint
reports that the risk allele tracks lower RABGAP1L expression, with colocalization in
24 tissues. Its supplementary table S5 reports the opposite direction for DARS2.
These genes need to be compared in cells where both can be assessed. Failure to score
one of them would make the apparent choice misleading.
The repo's [Mendelian randomization analysis](../../../docs/Analysis/ME_CFS/DecodeME/e_Cis-PQTL-MR-DecodeME.md)
uses a genetic predictor of plasma RABGAP1L and also points toward a protective effect
of higher levels. But the main protein and disease peaks differ, the samples overlap
through UK Biobank, and the [protein colocalization screen](../../../docs/Analysis/ME_CFS/DecodeME/m_PPP_coloc_DecodeME.md)
found no qualifying match at any genome-wide significant DecodeME locus.

Compare the disease set with the protein signal separately. First establish which variants drive
each association after accounting for other signals in the region. Then score both
sets against the same panel. For each reliably oriented
variant, multiply the sign of the alternate allele's disease effect by the sign of its
predicted RNA change. A negative product means the risk allele predicts lower expression.
Report weight supporting each sign and weight with unknown direction. Withhold an overall
direction when channels or plausible variants disagree.

If disease variants consistently predict lower RABGAP1L in one lineage while the plasma
signal maps elsewhere, prioritize a cell-specific RNA follow-up. Check for shared
secondary signals with multi-signal colocalization before linking plasma protein to
disease. If DARS2 and RABGAP1L both fit, seek a cell or molecular readout where they
diverge. A shared GWAS input, agreement of signs and several correlated tissues cannot
establish independent replication or a therapeutic direction.

## 3. Look beyond total RNA

Check splice junction and splice-site usage predictions even when total RNA barely
changes. An allele could change which transcript is produced. Compare the specific
junction and direction with measured splicing associations and test whether they share
the disease signal. AG2's bulk splicing benchmarks do not establish single-cell
resolution for that event.

For a distal candidate, ask whether the variant lies in an accessible element linked to
the proposed promoter in the same cell. AG2's enhancer-to-gene predictions achieved
area under the precision–recall curve of 0.78 across five held-out cell lines and 0.68
in cultured human astrocytes against experimental enhancer perturbations (Fig. 4).
That supports using these links to choose among promoters. Disrupting a whole element
and changing one DNA base are different interventions. A link alone gives neither the
allele effect nor its sign. Agreement among outputs of one model is internal consistency.

## 4. Identify when an effect might be observable

If a signal points to an immune lineage, use expression profiles from paired resting
and stimulated cells to condition AG2. Compare the alternate-versus-reference log
expression change between states across donors, displaying baseline expression in both.
A threshold crossing driven by higher baseline expression alone is poor evidence for
a state-specific genetic effect. Seek an observed genotype-by-stimulation interaction
before extending the interpretation to patients. Patient profiles can reflect disease,
medication or cell composition. Conditioning on them cannot determine what initiated disease.

## 5–7. When to expand beyond individual signals

**5. Cell-type enrichment.** The repo's [stratified LD score regression results](../../../docs/Analysis/ME_CFS/DecodeME/j_S-LDSC_DecodeME_Analysis.md)
implicate several central nervous system tissues, yet the Cahoy neuron result is weak.
A useful question is whether predicted neuronal effects explain additional heritability
after accounting for general regulatory activity and other brain cells.

Two designs answer different questions. With many independent loci, compare the
weighted fraction called for any gene in each cell type against variants matched on
frequency, gene density and promoter distance. Resample whole loci. Five nonempty
DecodeME regions offer little precision. Genome-wide stratified LD score regression
can use weaker associations too. Fit the standard baseline-LD annotations for features such as conservation and chromatin state, an indicator for any
AG2 call, then broad lineage and specific cell annotations. Check collinearity, correct
for the tested panel and assess power at DecodeME's sample size. First try a better
powered trait such as atrial fibrillation with cardiomyocytes as a positive control.

The AG2 paper’s panel combines common variants with variants selected from previous
GWAS credible sets and a benchmark. The public release is filtered. Coding every absent
row as zero could make previous GWAS selection part of the annotation. Require a
trait-independent variant universe, verified coverage against the LD reference and
known filtering thresholds before investing in this analysis.

**6. Gene and pathway analysis.** Compare enhancer-based variant assignment against the
current genomic windows in MAGMA gene association tests. Examine changes in pathway
rank and in downstream gene prioritization with PoPS, which uses similarities in gene
features across the trait. Match the number of assigned variants and check LD and gene
size. Require better recovery of independently supported distal targets before adopting
a new mapping. More significant pathways alone would be ambiguous.

**7. Fine-mapping priors.** PolyFun can give variants with informative annotations
higher prior odds. AG2 calls already overlap conserved and accessible sequence. Test
whether they discriminate among LD neighbours beyond the existing annotations on
held-out chromosomes. Require smaller sets at preserved empirical coverage in realistic
simulations and check against independently resolved variants. Reusing the same scores
to explain a result they helped select would overstate the evidence.

## How much confidence should we place in the first results?

The [AlphaGenome 2 study](https://deepmind.google/blog/alphagenome-2-deciphering-how-cells-read-dna-to-better-understand-disease/)
by Gayoso, Mottram, Karollus and colleagues provides reasons to try this and reasons
to expect many inconclusive results. Figure and Methods references below refer to the
full preprint in `papers/alphagenome-2.pdf`.

- **Molecular prediction.** On fine-mapped blood single-cell expression associations,
  recall at 90% precision rose from 16% for the single-cell version of AlphaGenome 1 to 30% for
  AG2 (Fig. 2). That precision applies to the benchmark, not to disease-gene nominations.
  For GWAS the authors required an absolute natural-log expression change above 0.1
  and ln(1 + higher predicted counts per million) above 1.5 in the same channel.
  The change itself is ln(ALT + 0.001) minus ln(REF + 0.001), where ALT and REF
  denote predicted counts per million for the alternate and reference alleles.
  Only 134,813 of 6,822,130 single-base variants passed anywhere. Verify scorer units
  and treat these blood-calibrated thresholds as provisional outside blood and for indels.
- **Disease relevance.** Seventeen of 28 traits had a strongly enriched condition
  among 510 tested (Fig. 5). In those selected traits, higher-probability variants
  attracted more calls even without known expression colocalization. The authors chose
  the best condition on the same data. Direction agreed with rare loss-of-function
  evidence for 75.4% of 65 evaluable pairs using the highest-probability called variant.
  This leaves the accuracy of a weighted ranking at diffuse ME/CFS loci unknown.

**The decision to expand should turn on added value.** Freeze the panel and rankings
before viewing DecodeME scores. Reproduce rs2836882 → ETS2 in gut macrophages for
inflammatory bowel disease and rs2038740 → SCUBE3 in chondrocytes for height. Replay
the DecodeME weight distributions around those controls to see when competing variants
overwhelm them. These selected successes check implementation and dilution. Repeated
draws around two loci still provide only two examples.

Then evaluate independent loci chosen in advance for experimental target evidence or
same-trait coding evidence, recording which kind supports each label. Use real
fine-maps as diffuse as DecodeME's. Compare both rankings with the nearest promoter,
weight assigned to each variant's nearest promoter and existing MAGMA and PoPS ranks.
Use identical candidate lists, report out-of-window targets, count abstentions as misses
and compare top-one and top-three recovery with paired uncertainty across loci. Report
non-nearest targets separately. A method that always returns the obvious gene must
earn its place by predicting a testable context or direction.

I would expand to weaker associations only if the gain over weighted proximity holds
across independent diffuse loci, adds to existing prioritization and survives removal
of influential examples. Otherwise keep AG2 as a way to suggest molecular readouts for
well-supported genes. The first useful output is one table per signal showing the
leading explanation, its strongest competitor, missing weight, signed evidence and
the observation that would distinguish them. An unresolved entry is a valid result.
