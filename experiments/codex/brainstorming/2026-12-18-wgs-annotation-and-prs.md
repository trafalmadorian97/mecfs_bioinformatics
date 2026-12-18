# From GWAS summary statistics to individual WGS

Brainstorming · 18 December 2026 · Research use · Proposed Tasks, no implementation

**Build as much as possible without ever opening a personal genome.** Publish the code,
reference recipes, model weights where permitted, synthetic tests and a complete public
demonstration. Run the same analysis on a personal sample through an explicit local entry point.
The first outputs I would aim for are a ranked table of known germline allele–condition
matches and a polygenic score percentile within a named reference sample.

```text
Public builds
  FASTA + ClinVar + gnomAD + GenCC → searchable allele–condition table
  GWAS + LD → VIPRS → GRCh38 weights
  1000G genotypes + weights → reference scores

Private build (offline)
  Selected gVCF → snapshot → checked calls and reference intervals
    ├─ carried alleles + public allele–condition table → review table
    └─ genotypes at weighted sites + public scores → comparison report
```

Start with one diploid sample, GRCh38 autosomes, germline SNVs and short indels for
annotation, and common biallelic SNPs for scoring. This scope leaves sex chromosomes,
mitochondrial calls, repeat expansions, structural variants, copy number, mosaicism and
complex loci for dedicated work. Missing evidence outside the scope is never a negative screen.

## 1. Keep the inbox, change the cache boundary

A root-anchored `/genomes/` ignore rule would be a useful convenience. Also accept an explicit
file outside the checkout so someone needn't make an extra copy. Select one file via a local
argument or ignored manifest. Never scan for genomes on module import, in a standard analysis
or in CI. A Git ignore rule only helps prevent accidental staging. Even a genome with its
sample name removed can be identifying ([NHGRI on re-identification](https://www.genome.gov/about-genomics/policy-issues/Informed-Consent/Required-Elements-of-Consent-Form)).

### The stale genome failure mode

[ExternalFileCopyTask](../../../mecfs_bio/build_system/task/external_file_copy_task.py)
already shows the external read and scratch write pattern for tests. The subtle problem is
what happens **before** execute. [verify_trace](../../../mecfs_bio/build_system/rebuilder/verifying_trace_rebuilder/verifying_trace_rebuilder_core.py)
checks the cached output and previously fetched dependencies. With zero dependencies it can
reuse yesterday's snapshot after someone replaces today's input under the same name.
Changing a constructor argument, code or even the declared dependency list doesn't by itself
update that old trace. [The default runner](../../../mecfs_bio/analysis/runner/default_runner.py)
also uses [sampled hashes for large files](../../../mecfs_bio/build_system/rebuilder/verifying_trace_rebuilder/tracer/imohash.py).

My preferred design keeps one external-file Task and adds a small preflight in the runner.

1. Before graph construction, stream SHA-256 over the selected bytes locally. Fail on missing
   input. Bind the digest to an opaque snapshot ID in a private manifest. A different digest
   gets a new ID. Keep the digest, path and sample mapping out of public metadata and logs.
2. A proposed `ImportGenomeTask` reads just that file, writes only to scratch, recomputes
   SHA-256 while copying and aborts on mismatch. Let the rebuilder move the result. Check the
   snapshot digest on reuse. Build fresh indexes as derived assets. This is the only Task
   with an exceptional read. Preflight is an explicit input to graph construction.
3. Carry the snapshot ID into **all** private IDs and paths, including reports. Give the private
   runner a full-content tracer, e.g. `SimpleHasher(hashlib.sha256)` for files. Version the
   algorithm, source format, policy, tool versions and reference releases in the relevant IDs
   or fetched manifests. Propagate changes to dependent identities when rewiring a graph.
   A new ClinVar release should repeat matching without retraining VIPRS or parsing the gVCF again.

An alternative is an explicit import command outside the scheduler that writes an immutable
snapshot once and registers it as a source asset. That fits a library of many repeated runs
but needs source-asset support.

### Reuse the default runner's public assets from the first pilot

Keep one Task graph. For each run, give each Task exactly one runner responsible for
building it. Only the private outputs and their verifying traces need a separate store.

```text
Public    GWAS + LD → weights
          weights + 1000G genotypes → reference scores

Private   weights + personal genotypes → personal score
          personal score + reference scores → percentile
```

1. Select the public Tasks directly needed by private Tasks, e.g. fitted weights and
   reference scores. For this pilot use an explicit list of trusted public Tasks, require
   their entire ancestry to be public and reject conflicting asset IDs. A missing public
   input should cause a clear error before private execution.
2. Call `DEFAULT_RUNNER.run` once on those public targets.
   [SimpleRunner.run](../../../mecfs_bio/build_system/runner/simple_runner.py) uses its normal
   cache, checks transitive dependencies and builds whatever is stale or absent.
   It returns a mapping from asset IDs to assets, including the resolved paths after remapping.
   Pass only the requested public outputs to the private phase. No copies, symlinks or second GWAS build.
3. Proposed change to `SimpleRunner.run` and
   [topological](../../../mecfs_bio/build_system/scheduler/topological_scheduler.py) —
   accept an optional `provided_assets` mapping. Initialize the scheduler's in-memory
   `store` from that mapping. Remove supplied nodes from the scheduling graph **before**
   finding ancestors of the private targets. Otherwise the public producers' ancestors
   could still be scheduled. Verify that every remaining scheduled Task is private.
   Preserve the original `task.deps` so normal `fetch` restrictions and trace checks work.
4. Use the private runner's own `asset_root`, `info_store` and tracer. A private Task
   fetching weights records their content hash in its own trace. A change in weights
   invalidates its cached result even if the asset ID stays the same. A public rebuild
   producing identical bytes needn't invalidate private work. Include release manifests
   as fetched dependencies when provenance changes matter independently of content.

The proposed interface would look like this, with the handoff inside one command.

```python
public_targets = [weights, reference_scores]
store = DEFAULT_RUNNER.run(targets=public_targets)
private_runner.run(
    targets=[personal_percentile],
    provided_assets={task.asset_id: store[task.asset_id] for task in public_targets},
)
```

The remaining cost is public cache verification and reading shared inputs for hashing.
For repeated offline use, prepare a pinned manifest once and verify the selected outputs
against it instead of walking the whole public graph every time. Keep shared files stable
during the private run, e.g. by excluding concurrent public rebuilds. Enforce read-only
access to public files and prebuild any required indexes. A mapping of paths alone can't
enforce filesystem permissions. A path remap alone also leaves the private rebuilder
with no public traces and can cause it to overwrite public assets.

Test this with a warm public cache and empty private store. Assert zero public Task
executions, no public writes during the private phase, no duplicate public files, normal
cache hits on repeat runs and correct invalidation after changing a shared weight.

### Privacy and implementation details

* Default every descendant of a private input to private. Reject public targets depending on
  private data. Exclude private targets from docs, release archives, shared caches and uploads.
  Build the public demo only from explicitly public fixtures.
* Use a local access-controlled, encrypted, unsynced location for inputs, outputs, traces,
  temporary files, tool caches and logs. [sandboxed_execute](../../../mecfs_bio/build_system/rebuilder/sandboxed_execute.py)
  uses a system temporary directory. Set a private temp root before startup, point subprocesses
  at scratch, restrict permissions and check mount ACLs. Scratch isolation alone provides
  no network isolation. Pre-fetch tools and references, then run offline, including on errors.
* Omit names, headers, paths and variant details from ordinary logs and exceptions. Treat QC,
  scores, ancestry projections, HTML and matched marker lists as sensitive. Avoid remote
  lookups or embedded resources that disclose hits. Make cleanup cover snapshots, derivatives,
  abandoned scratch and traces, leaving the user's original untouched.
* Use domain Meta types and extend the Meta union and path mapper. Keep classes in
  `build_system`, releases and public instances in `assets`, local selection in `analysis`
  or `tasks.py`. Keep the graph fixed before execution. Batch by chromosome inside Tasks
  or generate the 22 known Tasks upfront.

## 2. Known pathogenic variants

### Read the actual format first

I inspected the header and record layouts in the first 100,000 records of one Sequencing.com
file locally. This is a format observation only. The header reports VCF 4.2, GRCh38.p13,
one sample and numeric autosomes. The following patterns matter.

| Observed layout | Proposed handling |
| --- | --- |
| `ALT=.`, `INFO/END`, `INFO/MinDP`, `FORMAT=GT:DP` | Preserve inclusive reference or missing intervals. Use the declared minimum depth for block-wide depth checks. |
| `ALT=.` without END, sometimes `GT:DP:AD` | Treat as a single site. Check genotype and filters. |
| Concrete ALT with `GT:PL:DP:AD:GQ` | Inspect the genotype to decide which ALT alleles are carried. |
| `PASS`, `LowDP`, `LowGQ`, `LowQUAL` and combinations | Preserve filter reasons. Failed blocks can contain either a reference call or a no-call. |

The [vendor description](https://sequencing.com/knowledge-center/faqs/what-types-data-are-provided-your-dna-testing-and-genome-sequencing)
describes nonvariant blocks. The exact spelling here is `INFO/MinDP`. Don't hardcode a
different caller's `FORMAT/MIN_DP` or assume every block has GQ. A full scan must check for
additional layouts, gaps, overlaps, malformed records and unsupported alleles.

**Use the supplied genotype calls for a pilot after validation.** The suffix alone gives no
basis for running [GATK GenotypeGVCFs](https://gatk.broadinstitute.org/hc/en-us/articles/360036348452-GenotypeGVCFs).
That requires compatible likelihoods. For genuine HaplotypeCaller reference-confidence input,
use the appropriate genotyping stage and retain the original evidence separately. Reject
unrecognized dialects until supported. Compare the vendor adapter with a matching final VCF
if available or benchmark equivalent data with known genotypes.

### Proposed Task boundaries

| Task or asset | Product and purpose |
| --- | --- |
| Public `PrepareClinVarTask` | Freeze matching GRCh38 VCF and condition-level RCV XML releases with checksums. Normalize simple alleles and stream the XML into a narrow table. |
| Public `BuildReviewTableTask` | Join those alleles to gnomAD and curated gene–disease evidence once. Optionally add offline transcript consequences for this public set. |
| `InspectGenomeTask` | Validate sample count, file integrity, build, contig aliases and lengths, sort order, field definitions and REF against the pinned FASTA. |
| `PrepareGenomeCallsTask` | Produce a directory containing normalized carried alleles, original genotype evidence, callable and uncertain intervals, exclusion counts and an index. |
| `MatchClinVarTask` | Exact match by assembly, chromosome, normalized POS, REF, ALT. Emit all matched conditions and retain weak calls for audit. |
| `RankFindingsTask` | Apply a versioned review policy to the evidence table. Write Parquet and an offline human-readable summary with reasons and exclusions. |

All sample Tasks become private on personal input. For a public demonstration the same
logic can be tested with synthetic samples and [Genome in a Bottle](https://www.nist.gov/programs-projects/genome-bottle)
truth calls within their matching benchmark regions.

### Tool choice and confidence

Start with **pysam, [bcftools](https://samtools.github.io/bcftools/bcftools-man.html) and
Polars**, already available here. For a known-allele lookup there is no need to predict
consequences for millions of unmatched alleles. This also makes the expensive annotation
work reusable across people.

* Keep a normalized variant-only view for annotation and the interval view for scoring.
  Stream records, preserve original GT, phase, ALT index, FILTER, QUAL, DP, GQ and AD before
  splitting. Strip placeholders only with allele-aware remapping. Never report `.`, `<*>`,
  `<NON_REF>` or spanning-deletion `*` as carried sequence alleles. A `0/2` genotype carries
  only ALT 2. Preserve both alleles of `1/2` and their relationship.
* Map validated contig aliases, check REF with `UCSC_HG38_INDEXED_FASTA`, split multiallelics
  and left-align/minimize with `bcftools norm` on both sides. Fail on unexpected REF mismatch.
  Re-sort and index. Retain the original representation for complex substitutions. A single
  component must never inherit the classification of a whole haplotype.
* Separate site filters from genotype quality. As a **starting experiment** on explicit diploid
  SNVs, compare PASS alone with PASS plus DP ≥ 10 and GQ ≥ 20. Flag heterozygous ALT balance
  outside 0.25–0.75 for review where AD is usable. Examine indels separately. These are
  tunable research heuristics. Validate precision and recall by variant type and difficult
  region, and count how many P/LP matches move between tiers. Missing fields, `FILTER=.`
  and no-calls are distinct from passing evidence. A low-quality P/LP hit belongs in a
  verification queue. Never silently turn a failed call into a homozygous reference.

### Evidence and ranking

Use [ClinVar's VCF](https://www.ncbi.nlm.nih.gov/clinvar/docs/ftp_primer/) as a coordinate
index for precisely placed simple alleles. Use [Variation ID and Allele ID](https://www.ncbi.nlm.nih.gov/clinvar/docs/identifiers/)
to distinguish directly classified alleles from components. Join direct simple variants
to their variant–condition records (RCVs). A variant-wide summary can hide differences
between conditions. Avoid inventing pairs by zipping lists of diseases and classifications.
Keep the accession and version, condition ID, germline classification, conflicts, review
status, last evaluation date, release and supporting submissions where available. Separate
somatic, oncogenic, drug-response, risk-allele and low-penetrance assertions.

Use [GenCC](https://thegencc.org/download) for gene–disease validity and inheritance where
a curated mapping exists. Join by stable gene and disease IDs using versioned crosswalks.
Leave uncertain mappings unresolved. A gene–disease assertion supplies context, never a
second independent vote for a particular allele.

Reuse [the gnomAD v4.1 genomes panel](../../../mecfs_bio/assets/reference_data/gnomad/gnomad_allele_frequency_panels.py)
after checking identical normalization, especially for indels. Its [source Task](../../../mecfs_bio/build_system/task/genome_reference_harmonization/gnomad/gnomad_chromosome_allele_frequency_task.py)
retains PASS sites polymorphic in at least one main group and AF/AN by group. A missing
row means unknown frequency. Show maximum group AF alongside the group, allele number and
a low-coverage flag. Consider disease-specific thresholds where justified. If a generic
rare view is useful, try <1% in sufficiently sampled groups as a display filter, keep an
unknown bucket and audit all P/LP matches before filtering. Common founder alleles and
recessive conditions deserve scrutiny even when they fail the display filter.

I would produce separate lists and sort within them by transparent evidence, avoiding a
single numerical pathogenicity score.

1. **Priority review.** Technically credible, directly matched germline pathogenic or likely
   pathogenic (P/LP) alleles for a specific condition with compatible inheritance. Prefer
   practice guideline or expert panel review, then concordant multiple submitters.
2. **Carrier or unresolved inheritance.** A single heterozygous P/LP allele for a recessive
   disorder goes here. Two hits in one gene need the same disease mechanism and evidence of
   phase before calling them in trans. Missing inheritance stays explicit.
3. **Needs verification.** Show technical failures, single-submitter evidence, conflicting
   assertions, unexpected frequencies and ambiguous mappings with distinct reasons.
   Keep uncertain significance separate from the positive lists.

Within each list show the exact [ClinVar review status](https://www.ncbi.nlm.nih.gov/clinvar/docs/review_status/),
classification, date, genotype, depth, balance, frequency and reason for placement.
Stars describe review history. For example, one star can mean a single submitter or conflict.
Repeat the analysis against newer snapshots and diff by allele and condition. No match
says only that no qualifying match was found in the covered scope. Follow
[ClinVar's use guidance](https://www.ncbi.nlm.nih.gov/clinvar/docs/maintenance_use/) and
seek appropriate confirmation and genetics review before medical decisions.

**Where the earlier annotation conversation fits.** Add [Ensembl VEP offline](https://www.ensembl.org/info/docs/tools/vep/script/vep_options.html)
with a matching versioned cache, FASTA and MANE transcript flags for coding and splice context
or a later novel-variant search. [OpenCRAVAT](https://docs.opencravat.org/en/latest/quickstart.html)
is attractive for local interactive review after vetting modules and storage.
[Exomiser](https://github.com/exomiser/Exomiser) becomes compelling with HPO phenotypes
and family data. I would defer ACVI-Med and other case-management interfaces until there
is a specific need for review software.

## 3. PRS training, scoring and interpretation

**Call the result a reference-panel PRS percentile.** GWAS provides the association
estimates, an LD panel provides correlations for training, and genotyped reference people
provide a distribution for comparison. Evaluating risk needs a fourth resource, independent
people with measured outcomes. These roles have different selection criteria.

### VIPRS is my first training choice

[Zabad, Gravel and Li (2023)](https://gravellab.github.io/files/VIPRS_paper.pdf) evaluated
the speed and accuracy of variational inference, including a common HapMap3 set and a
9.6-million-marker expansion. Results varied by trait. The grid search helped with external
summary statistics. A better training objective did not always imply better prediction.
Their 16 GB allocation was a compute budget.

The stronger memory evidence is [Zabad et al. (2025), Figures 2–4](https://pmc.ncbi.nlm.nih.gov/articles/PMC12256920/).
They report about **800 MB peak RAM** for VIPRS v0.1 on about 1.1 million HapMap3 variants
in a UK Biobank height benchmark. The 18-million-variant analysis used under 15 GB for
inference. These measurements exclude building a genotype panel and running this repo's
entire pipeline. On the repo's 16 GB target I would start with common markers, limit
parallel jobs and measure peak RSS, disk and elapsed time for each Task.

| Proposed public Task | Decision and output |
| --- | --- |
| `PreparePrsSumstatsTask` | Start with one well-powered GWAS of a defined ancestry and phenotype. Use the existing genome-reference harmonizer. Keep signed Z or beta and SE, A1 effect allele, A2 other allele, per-marker N if available and the documented case/control N convention. Check INFO, frequency, duplicates, allele direction and unresolved palindromes. |
| `PrepareViprsLdTask` | Pin ancestry-matched [VIPRS LD matrices](https://shz9.github.io/viprs/download_ld/) and the ordered marker metadata. Use pairwise signed correlations, which cannot be reconstructed from LDSC scores. Check allele-frequency discrepancies, per-chromosome overlap and summary-statistic/LD mismatch, e.g. DENTIST. |
| `FitViprsTask` | Pin VIPRS and magenpy in Pixi. Run [viprs_fit](https://shz9.github.io/viprs/commandline/viprs_fit/) on local assets with explicit options. Start with basic variational EM. Save native weights, convergence diagnostics, exclusions, seed and resource measurements. Compare with clumping and thresholding. Try grid search with independent validation or explicitly labelled pseudo-validation. |
| `PrepareScoreWeightsTask` | Convert fitted coefficients to a versioned GRCh38 table with original marker ID, REF, ALT, effect allele, other allele, units and per-copy weight. Keep the original fits and a mapping audit. This is also the interface for a published score. |
| `PrepareReferenceGenotypesTask` | Freeze individual genotypes, sample metadata, relatedness filters, frequencies and ancestry projection data. Subset and process per chromosome. |
| `ScoreReferenceTask` | Freeze the model–panel intersection, score every eligible reference person, retain individual scores and record the comparison population, empirical distribution and coverage. |

**Build trap.** The [VIPRS fit documentation](https://shz9.github.io/viprs/commandline/viprs_fit/)
describes precomputed LD in GRCh37. Verify the exact download. Fit in the LD build, using
the repo's [liftover machinery](../../../mecfs_bio/build_system/task/liftover/liftover_task.py)
and [genome-reference harmonization](../../../mecfs_bio/build_system/task/genome_reference_harmonization/genome_reference_harmonization_task.py)
on the public GWAS as needed. Lift the public fitted SNPs once to GRCh38. Check unique
mapping, strand, REF, both alleles and effect direction again. Drop ambiguous mappings and
collisions with a count and weight audit. Keep the personal gVCF on its native build.
An rsID match alone is insufficient.

### Reference sample and private scoring

Use [NYGC 30× GRCh38 genotype VCFs](https://www.internationalgenome.org/data-portal/data-collections/1000genomes_30x/)
plus pinned sample and pedigree metadata. The [3,202 include relatives](https://www.internationalgenome.org/announcements/3202-samples-at-high-coverage-from-NYGC/).
Start from the original 2,504 IDs, verify relatedness and QC, then define a suitable subset.
For a European-discovery pilot I would first test an appropriate European reference subset
on public samples. This makes no assumption about a personal sample.

The repo's [30× EUR VCF](../../../mecfs_bio/assets/reference_data/thousand_genomes/eur_hg38_30x_vcf.py)
is documented for allele frequencies. I couldn't verify individual GT columns locally.
Check the header, sample roster and provenance before reuse. Frequencies alone cannot
generate empirical individual scores. The existing MiXeR Phase 3 PLINK panel may help
test scoring after its build and roster are checked.

1. **Project onto reference PCs.** Fit on LD-pruned, high-quality reference markers.
   Project targets using frozen loadings and scaling. Check coverage and distance to the
   comparison sample. Avoid an automatic worldwide percentile or forcing a poor match
   into the nearest group. Withhold the comparison if unsupported. Consider
   [pgsc_calc](https://pgsc-calc.readthedocs.io/en/2.2.0/explanation/interpret.html)
   as a benchmark for ancestry adjustment. Normalization cannot establish transferability.
2. **Extract score loci.** A private `ExtractScoreDosagesTask` sweeps sorted model SNPs
   against the explicit calls and original intervals. Use a matching reliable genotype,
   or an unambiguous passing 0/0 interval covering the site with adequate minimum depth.
   Mark gaps, failed calls, conflicting overlaps, spanning deletions and incompatible alleles
   missing. A variant-only VCF generally cannot establish reference callability on its own.
3. **Compute a sum.** A shared `ScoreDosagesTask` sums weight × effect-allele copies.
   If REF=A, ALT=G, effect=A and weight=0.2, a credible 0/0 contributes **0.4**, a 0/1
   contributes 0.2, a 1/1 contributes zero and an uncovered position is unknown.
   Preserve effect alleles through swaps. Negating a weight while changing the counted allele
   introduces a constant offset for diploids. Check against [viprs_score](https://shz9.github.io/viprs/commandline/viprs_score/)
   and [PLINK 2 score sums](https://www.cog-genomics.org/plink/2.0/score) with aligned coding,
   scaling and missing rules. Avoid PLINK's default mean imputation from a single sample.
4. **Handle missingness symmetrically.** First freeze sites available in the public panel.
   For a small residual set of missing target calls, recompute reference scores on that
   same mask privately, or subtract the missing loci's contributions from cached sums.
   Use complete reference genotypes for those sites or a fixed reference-frequency rule
   for reference gaps. Never publish the personal mask. Record marker coverage, fraction
   of absolute weight retained, largest omitted weights and a variance proxy using
   2p(1−p) × weight², which ignores LD. Anchor QC to the full fitted model as well as the
   panel intersection. Set suppression thresholds by masking public genomes and measuring
   rank drift. Withhold results for poor coverage or sensitivity to missingness.
5. **Compare.** A private `CompareReferenceScoresTask` reports raw sum, model and panel
   versions, trait direction, reference N, optional z-score and empirical percentile
   computed as 100 × (number below + half the ties) / N. At N = 500 the top 1% contains
   only five people. Show counts and avoid precise tail claims.

A score at the 90th percentile ranks above roughly 90% of the comparison group.
The probability of disease remains unknown. A valid risk model needs independent phenotype-linked
validation, a time horizon and baseline incidence for absolute risk, discrimination and
calibration checks by relevant subgroup, and attention to ascertainment and overlap with
discovery cohorts. See the [ClinGen/PGS Catalog reporting standards](https://clinicalgenome.org/site/assets/files/5042/clingen_prs-reporting_standards.pdf).
Without those data, stop at the descriptive comparison.

## First experiments, in order

1. **Public fixtures.** Test the Tasks with synthetic gVCFs including both ends of a block,
   a gap, failed reference, `0/2`, `1/2`, shifted indel, unresolved phase and a conflict
   for only one of two conditions. Include a same-size input replacement under the same
   path, a mid-copy change and a check that public outputs and traces are untouched.
2. **Public annotation.** Check a small truth region against GIAB and manually verify several
   allele–condition joins against the frozen ClinVar records. These test separate questions,
   call correctness and interpretation correctness.
3. **Public scoring before fitting.** Use hand-computable weights, then a simple additive
   [PGS Catalog file](https://www.pgscatalog.org/downloads/). Hold a 1000G person out of
   the comparison sample and compare direct genotype scoring with a synthetic block encoding
   of the same calls. Require agreement on dosage, sum and rank. Mask loci and test refusal.
   Chromosome 22 is a convenient engineering check. Reserve trait interpretation for the
   full score.
4. **Public VIPRS pilot.** Fit one trait, verify the weight conversion against native scoring,
   benchmark the largest chromosome and then run all autosomes. Use an independent outcome
   cohort for claims about prediction. Keep all examples and CI independent of personal files.
5. **Private smoke test.** After the public checks, verify offline execution, private logging,
   invalidation and cleanup with a synthetic sentinel before opting into personal input.
