# Can AlphaGenome 2 recover target genes at diffuse DecodeME loci?

15 December 2026 · Research assessment and proposed pilot

**Recommendation.** Start with the existing DecodeME SuSiE credible sets. Ask whether
plausible causal variants converge on a gene, cell context and direction of effect even
when the GWAS cannot distinguish the variants. Before interpreting the results, measure
how often this approach recovers independently supported genes at similarly difficult
loci and how much it adds to proximity and POPs. Defer genome-wide enrichment and
changes to fine-mapping priors.

This is a proposal. No AlphaGenome 2 (AG2) predictions were generated for this assessment.

## Why DecodeME is a useful test

The [December design sketch](../../claude/design_specs/2026-12-09-alphagenome-locus-interpretation-design.md)
reports the following planning figures for standard-filtered uniform-prior SuSiE with
ten components. The percentages are component weights normalised within each reported
credible set, before mapping to GRCh38.

| GRCh37 interval | Members | Largest weight | Top five combined |
| --- | ---: | ---: | ---: |
| chr15 54–55 Mb | 147 | 21% | 25% |
| chr1 173–174 Mb | 75 | 4% | 19% |
| chr17 50–51 Mb | 63 | 6% | 22% |
| chr20 47–48 Mb, L2 | 1 | 100% | 100% |
| chr20 47–48 Mb, L3 | 86 | 11% | 24% |
| chr6 97–99 Mb | 84 | 5% | 19% |
| chr6 26–27 Mb | No set | — | — |

At chr17, even perfect functional characterisation of the five leading variants would
leave 78% of the reported set's weight unexplored. Several alternatives could implicate
the same gene. They could also all tag one regulatory element in linkage disequilibrium
(LD). The distinction matters. Convergence can make a gene ranking robust to uncertainty
about the causal variant without providing independent replications.

Start with chr15, chr1 and chr17. Compare a relatively prominent top variant with two
diffuse signals. At chr20 the singleton disappears under strict filtering, so review
association quality before attaching biological significance to it. Keep chr6 97–99 Mb
as a test of sensitivity to the prior. The other chr6 interval has no uniform credible
set to interpret.

## What the paper establishes

The findings below come from Gayoso, Mottram, Karollus et al.,
[AlphaGenome 2 predicts regulatory activity and variant effects across cell states](../../../papers/alphagenome-2.pdf).
Section and figure references identify the evidence behind each decision.

| Published result | Implication for this project |
| --- | --- |
| The expression call thresholds gave roughly 280-fold enrichment for fine-mapped single-cell eQTLs over background and 25-fold enrichment for on-target over off-target effects (Fig. 5d–e). | These comparisons use different denominators. Neither estimates the probability that a nominated gene mediates ME/CFS risk. |
| Only 134,813 of 6,822,130 analysed SNVs had a call in any gene and condition (Methods, Definition of called variants). The Discussion reports limited recall even in relevant states. | Allow an inconclusive result. The roughly 2% panel rate cannot predict the yield in a selected credible set. |
| In 17 of 28 traits at least one condition passed FDR ≤ 10⁻⁷. Calls increased with PIP, including in sets lacking known eQTL colocalisation (Fig. 5h–j). | AG2 merits testing where QTL evidence is sparse. The authors selected each trait's best condition on the same data and carried the 17 enriched traits forward. Performance in an unseen trait remains uncertain. |
| Predicted direction agreed with burden evidence for 75.4% of 65 evaluable pairs and 84.6% of just 13 non-nearest pairs (Fig. 5 and burden-test Methods). | The authors used the highest-PIP called SNV per pair and excluded unmatched pairs and ties. Our proposed weighted direction needs its own evaluation. |
| On TraitGym, AG2 matched GPN-Star and their combination performed best (Supplementary Fig. 14c). | Conservation may complement AG2. This comparison does not quantify incremental information within an LD block after accounting for existing priors. |

### What counts as a call

The paper compares ALT with REF on GRCh38. For a nearby GENCODE v46 protein-coding gene
in a condition, a qualifying channel must satisfy both criteria in that same channel.

- Absolute difference between ln(CPM + 0.001) for ALT and REF exceeds 0.1.
- ln(1 + higher of the two predicted CPM values) exceeds 1.5.

The largest absolute qualifying effect supplies the sign. For the six expression-conditioned
panel contexts, the denoised expression output can also qualify. Check the scorer's units
before implementing these cutoffs. In particular, a baseline score on the first log scale
needs conversion before applying the second threshold. Report discordant channel signs.

The TenK10K calibration used blood-cell SNVs. Treat thresholds in brain, endothelium
and muscle as extrapolations. Report indels separately and repeat the ranking without
them. The paper's GWAS panel excludes indels.

## Pilot design

### 1. Establish what a successful result looks like

Freeze conditions, thresholds, ranking and tie handling before looking at DecodeME.
Reproduce the IBD signal at rs2836882 near ETS2 in gut macrophages and the height
signal at rs2038740 implicating SCUBE3 in chondrocytes (Fig. 5). Check allele orientation,
gene rank and condition. Distinguish reproducing the published variant score from
recovering the gene using a full credible set. Time a small batch before estimating cost.

These examples were chosen for their success. The design sketch's synthetic diffusion
experiment can reveal when a known signal gets swamped by alternatives. Neither exercise
estimates typical target recovery.

Build a separate benchmark of independent loci with target evidence from perturbation
or rare coding associations for the same phenotype. Document the strength of each link.
A coding association implicates a gene but can leave the local regulatory mechanism
unresolved. Exclude label-defining variants from predictors where they would give away
the answer. Keep all signals from one locus in the same evaluation split.

| Comparison | What it measures |
| --- | --- |
| Nearest protein-coding transcription start site (TSS) to the leading variant | Simple proximity |
| Assign each variant's weight to its nearest TSS and sum by gene | Proximity with the same fine-mapping uncertainty as AG2 |
| MAGMA and POPs separately | Existing association and trait-wide prioritisation methods |
| AG2 alone and combined with POPs | Incremental value of sequence predictions |

Use the same candidate genes for every method and record targets outside the candidate
window. Predefine how to combine ranks on development loci. Hold out entire loci for
evaluation. Report top-1 and top-5 recovery, reciprocal rank and abstention rate.
Count abstentions as misses in overall recovery and show recovery among predictions
separately. Stratify by top-five weight, distance and whether the target is nearest.
Use paired differences with uncertainty estimated by resampling independent loci.

**Decision rule.** Expand beyond the existing loci if AG2 improves held-out recovery
over posterior-weighted proximity at DecodeME-like resolution and the gain survives
removing individual influential loci. Evaluate the combined ranking against POPs alone.
If the benchmark is too small to resolve a gain, publish the uncertainty and retain
AG2 as exploratory annotation.

### 2. Rank hypotheses within each signal

Use uniform SuSiE as primary. Repeat with internal and external PolyFun priors as a
sensitivity analysis because regulatory information can overlap. Match signals across
runs by their variants and LD, allowing for splits and missing sets.

- Map the union of variants to GRCh38, validate REF against the genome and orient the
  GWAS effect to ALT. Retain failures and their weights. Use stable gene identifiers.
- Score a prespecified panel spanning immune subsets, microglia, astrocytes, neurons,
  muscle and endothelium. Keep gene-by-condition results before summarising across cells.
- For each gene and condition, sum the within-set weights of variants with a call.
  Also show the largest contributor, total scored weight, missing weight and the
  ranking after removing the largest contributor. Never redistribute missing weight.
- For a gene-level summary, count each variant once if it calls that gene in any
  prespecified condition. Report whether support concentrates in one lineage. Broadly
  expressed genes get more opportunities to pass, so compare with matched background
  variants using the identical panel and aggregation.

For example, if 35% of set weight calls a gene and 20% could not be scored, the call
weight could range from 35% to 55% after complete scoring. This interval covers missing
data only. It says nothing about model errors. **Call weight is not a posterior
probability of gene causality.** Report several plausible genes or no clear candidate
when the evidence warrants it.

### 3. Evaluate direction and alternative mechanisms

For each trusted call, multiply the sign of the ALT-oriented GWAS effect by the sign
of the ALT expression change. A positive product suggests higher expression accompanies
higher risk if that gene mediates the association. Report positive, negative and
unresolved weight separately. Withhold a directional conclusion for conflicting signals
or unreliable allele alignment.

Compare with colocalised eQTLs, cis-pQTLs, protein MR and rare loss-of-function evidence.
Record tissue, molecular exposure and shared GWAS inputs. A circulating protein can
behave differently from transcription in a particular cell. Preserve discrepancies
and avoid counting analyses that reuse the association as independent confirmation.

Check splicing even at expression-negative loci, since isoform changes can leave total
expression stable. For leading hypotheses, inspect promoter activity, accessibility,
enhancer–gene links and sequence attribution. Agreement across outputs from one model
supports a coherent explanation. A predicted motif change still needs experimental
support.

## What to do after the pilot

### Cell states

First compare paired resting and experimentally stimulated profiles within a lineage.
Measure the difference in ALT-versus-REF log effects between states. Show both baseline
expression levels and continuous effects so a threshold crossing alone cannot masquerade
as state specificity. Repeat across donors and matched technical settings before trying
patient-derived profiles. The paper's Discussion cautions that condition embeddings are
observational. A difference between patient and control predictions cannot establish a
disease-induced response.

### Cell-type enrichment

The paper's Fisher test asks whether credible-set SNVs carry calls unusually often.
Stratified LD score regression (S-LDSC) asks whether an annotation explains additional
heritability conditional on other annotations. Success on the first question does not
guarantee power for the second.

The Methods describe 6,825,839 unique SNVs across 510 conditions. The panel combines
gnomAD variants with genome AF strictly between 0.05 and 0.95, Open Targets 26.03
SuSiE credible-set SNVs and TraitGym variants. Excluding 3,709 TraitGym-only variants
gives the GWAS analysis denominator. **Some lower-frequency variants enter precisely
because of previous GWAS findings.** Treating every absent row as an uncalled SNV could
therefore introduce trait-related ascertainment.

The [download](https://deepmind.google.com/science/alphagenome/downloads) is filtered
according to Data availability. I have not verified its schema or release cutoffs.
Before building annotations, reconstruct a trait-independent common-SNV universe,
verify coverage against the LD reference and distinguish unscored variants from verified
non-calls. If coverage cannot be established, defer this analysis or score a defined
universe directly. Include coverage as a diagnostic and repeat on uniformly covered SNVs.

Fit baseline-LD plus any AG2 call, then add broad lineage activity and finally the
specific condition. Check collinearity and coefficient uncertainty before claiming
microglial specificity beyond shared immune activity. Correct for the conditions tested.
Validate on well-powered traits such as Alzheimer's disease and atrial fibrillation.
Simulate at DecodeME-like effective sample size and heritability to assess power and
false positives before interpreting negative findings.

### Fine-mapping priors and gene assignment

Test whether AG2 distinguishes independently supported variants from LD neighbours
after conditioning on existing functional annotations. Estimate any reweighting on
separate loci and evaluate held-out credible-set coverage alongside set size. Smaller
sets alone can reflect overconfidence. Invest in PolyFun integration only if calibration
holds and resolution improves. Compare enhancer-based MAGMA assignment with existing
windows as a separate sensitivity analysis once gene recovery has been benchmarked.

## First deliverable

Produce one benchmark table and one evidence table per DecodeME signal, including
unresolved signals. Each table should make it possible to see what AG2 adds to the
existing ranking, how much weight was actually scored, which variants drive the result
and what evidence could overturn it. The immediate decision is whether the results
justify expanding to exploratory loci.

Related repository notes include the [November assessment](../../claude/alphagenome/2026-11-11-alphagenome-post-gwas-assessment.md)
and the [December pilot design](../../claude/design_specs/2026-12-09-alphagenome-locus-interpretation-design.md).
