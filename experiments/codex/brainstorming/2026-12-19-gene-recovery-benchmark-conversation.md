I think these three points fit together quite well. In particular, the gene recovery benchmark gives us a compelling reason to implement MultiLocusSusieFinemapTask earlier than we originally planned.

## 1. Did PoPS publish its evaluation dataset?

I investigated this, and I think your suspicion is probably correct.

The Finucane Lab data page provides both the UK Biobank fine-mapping results and the PoPS gene prioritisation results. I retrieved and inspected the accompanying README files.

The PoPS results README describes three relevant files.

| File | Contents |
|---|---|
| PoPS_FullResults.txt.gz | Genome-wide PoPS scores for 113 traits |
| UKB_AllMethods_GenePrioritization.txt.gz | Gene prioritisation results from multiple methods for 95 UK Biobank traits |
| PASS_AllMethods_GenePrioritization.txt.gz | Gene prioritisation results for 18 additional diseases |

Interestingly, the UK Biobank file includes credible-set identifiers, lead variants, Ensembl IDs, coding PIPs, proximity scores and PoPS rankings.

However, I couldn't find a published file explicitly containing the 589 evaluation genes and their corresponding 1,348 noncoding credible sets used in Figure 4 of the paper. I couldn't verify every file in the full archive.

There is another complication. The UK Biobank fine-mapping README describes a dataset containing variant PIPs and credible-set identifiers, but does not list the individual SuSiE component alpha values that our pipeline requires.

We could potentially reconstruct something close to their evaluation dataset, but I would prefer to construct our own benchmark. That would give us considerably more control over its design.

## 2. Using the AstraZeneca PheWAS

I particularly like this suggestion.

I looked through Wang et al. (2021), the existing ME/CFS download asset, and the associated processing Tasks.

The AstraZeneca study examined 17,361 binary and 1,419 quantitative phenotypes. Its gene-level analyses included ten dominant collapsing models, one recessive model and a synonymous negative control.

This gives us a potentially very useful source of gene-level evidence across many phenotypes.

One thing worth noting is that the AZ PheWAS portal now references several releases beyond the original 281,104-exome publication, including larger exome and whole-genome releases. We should establish which release we are using and inspect its corresponding methodology. I haven't verified the actual height export yet.

### Which collapsing models should we use?

I would initially favour a relatively narrow definition of a supported gene.

| Collapsing model | Proposed use |
|---|---|
| Rare protein-truncating variants (PTVs) | Primary benchmark |
| Rare predicted damaging missense variants | Secondary benchmark |
| Combined damaging missense and PTV models | Sensitivity analysis |
| Recessive models | Separate analysis |
| Synonymous variants | Negative control |

There are two reasons to favour PTVs initially.

First, they generally provide a relatively interpretable connection between a gene and a phenotype.

Second, they give us an opportunity to benchmark direction of effect as well as gene identification.

For example, suppose that carriers of rare PTVs in gene X tend to be shorter. Under the assumption that these variants reduce gene function and that the relevant regulatory effect operates through gene dosage, we would expect increased expression of X to be associated with increased height.

This gives us a prediction that we can compare against our AlphaGenome direction estimates. We would need to acknowledge that reduced protein function and reduced expression are not always equivalent.

I would retain the complete gene-level summary statistics, including effect estimates, uncertainty, carrier counts where available, ancestry and collapsing model. The existing pivoted asset retains only p-values, which would be insufficient for the directional benchmark.

## 3. Height as the first benchmark phenotype

Height seems like a good starting point.

We already have the Yengo et al. summary statistics in the repository, and height offers a large number of common-variant associations. The published cross-ancestry analysis identified 12,111 independent genome-wide significant SNPs. Yengo et al. (2022)

However, this raises an interesting methodological problem.

Height may actually have too many common-variant associations for a naive implementation of this benchmark.

Consider a hypothetical region.

               Common-variant signals

        CS1          CS2         CS3          CS4
         ↓            ↓           ↓            ↓
─────────────────────────────────────────────────────
     Gene A       Gene B       Gene C       Gene D
                                 ↑
                         Rare PTV burden
                           association

Suppose all four credible sets are within 500 kb of Gene C.

Should we evaluate AlphaGenome on all four credible sets, using Gene C as the reference target each time?

It is quite plausible that only one of these associations operates through Gene C. The others could operate through entirely different genes.

This becomes increasingly problematic as the number of detected common-variant associations grows. The PoPS authors themselves discuss this limitation in their paper.

I think we should consider two complementary benchmarks.

### Benchmark A — Credible-set-centric recovery

For each noncoding credible set with an independently implicated nearby gene, ask whether AlphaGenome recovers that gene.

This closely follows the PoPS evaluation methodology and our intended DecodeME application.

### Benchmark B — Gene-centric recovery

For each gene with a significant rare PTV burden association, consider all independent noncoding credible sets in its neighbourhood.

Ask whether at least one of those credible sets identifies the gene.

This relaxes the assumption that every nearby regulatory association must operate through the coding-supported gene.

It introduces a different complication. Genes surrounded by many credible sets enjoy more opportunities to be recovered. We would have to account for that when comparing methods and interpreting recovery rates.

I would be interested in reporting both.

## 4. Should we fine-map the entire height GWAS?

Perhaps surprisingly, I don't think we necessarily need to.

We could use the rare variant evidence to determine which regions are relevant to the benchmark before downloading any LD matrices.

For example:

AstraZeneca height gene-level summary statistics
                    │
                    ▼
       Significant PTV burden genes
                    │
                    ▼
           Gene coordinates
                    │
                    │       Height GWAS summary statistics
                    │                    │
                    │                    ▼
                    │        Detect significant GWAS loci
                    │                    │
                    └─────────┬──────────┘
                              ▼
                 Identify overlapping regions
                              │
                              ▼
                  Fine-map selected regions
                              │
                              ▼
                 Noncoding credible sets
                              │
                              ▼
                    Gene recovery benchmark

This could substantially reduce both the fine-mapping workload and the eventual AlphaGenome API workload.

The region-selection rule would have to be defined independently of the methods being evaluated. For example, we should avoid selecting only loci where the coding-supported gene is nearest to the lead variant, which would obviously favour the nearest-gene baseline.

We could use a reasonably generous candidate window around coding-supported genes to identify potentially relevant GWAS loci, and subsequently apply the benchmark's precise eligibility criteria using the resulting credible sets.

## 5. Implementing MultiLocusSusieFinemapTask

I agree with your clarification about this being a separate SuSiE Task that discards its LD matrices.

I would retain the existing SusieRFinemapTask for applications where detailed per-locus investigation is important, including the DecodeME analyses. The new Task would serve a different use case.

| Property | SusieRFinemapTask | MultiLocusSusieFinemapTask |
|---|---|---|
| Number of loci | One | Many |
| LD acquisition | Upstream download Tasks | Within execution |
| Downloaded LD persisted | Yes | No |
| Filtered LD persisted | Yes | No |
| Detailed diagnostic plots | Yes | Optional |
| Numerical diagnostics | Yes | Yes |
| Intended application | Detailed locus investigation | Large-scale analyses |

The storage savings could be considerable. For a dense LD matrix stored as 64-bit floating point numbers:

| Variants per locus | Matrix size | Across 1,000 loci |
|---:|---:|---:|
| 2,000 | 32 MB | 32 GB |
| 5,000 | 200 MB | 200 GB |
| 10,000 | 800 MB | 800 GB |
| 15,000 | 1.8 GB | 1.8 TB |

These figures cover just the dense matrices, excluding the original downloaded LD files.

I would still extract the numerical SuSiE fitting and diagnostic logic into shared functions so that the two implementations produce consistent fine-mapping results.

### One refinement to the original design

I would consider allowing MultiLocusSusieFinemapTask to consume an optional Task producing genomic intervals of interest.

This would let us use the same implementation for several applications.

| Application | Restriction on loci |
|---|---|
| Genome-wide height fine-mapping | None |
| Height gene recovery benchmark | Regions containing coding-supported genes |
| Exploratory DecodeME fine-mapping | None, with relaxed GWAS threshold |
| Positive-control integration test | Particular genomic regions |

The intervals would be determined at execution time by an upstream Task. This is entirely compatible with our static graph requirement.

### Restartability

There is one further issue with genome-wide fine-mapping of height. A single Task processing thousands of loci could take a very long time. An interruption near completion would be expensive.

I would consider instantiating one MultiLocusSusieFinemapTask per chromosome, followed by a Task that concatenates the results.

             GWAS + optional regions of interest
                            │
         ┌──────────────────┼──────────────────┐
         ▼                  ▼                  ▼
  MultiLocusSusie    MultiLocusSusie    MultiLocusSusie
      chr1               chr2           ... chr22
         │                  │                  │
         └──────────────────┼──────────────────┘
                            ▼
                Combined fine-map table

This preserves all the properties we discussed previously.

- The graph is static.
- The build system is invoked once.
- Each Task writes exclusively inside its scratch directory.
- Completed chromosomes are independently cached.
- LD matrices are discarded after processing each locus.
- The number of loci per chromosome can be determined at execution time.

For smaller applications, we could instantiate the same Task once for all chromosomes.

## 6. What I would investigate next

Before committing to a full benchmark design, I would run a small feasibility study using height.

I would want answers to the following questions.

| Question | Why it matters |
|---|---|
| How many genes have significant rare PTV burden associations with height? | Determines the potential benchmark size |
| How many have nearby genome-wide significant common-variant associations? | Determines how many regions require fine-mapping |
| How many independent GWAS signals typically surround each supported gene? | Quantifies the ambiguity in assigning reference targets |
| How many supported genes occur near each GWAS locus? | Quantifies competing reference targets |
| How many Broad LD blocks are required? | Estimates download volume |
| How long does fine-mapping a representative sample of these blocks take? | Estimates computational feasibility |
| What fraction of resulting credible sets are noncoding and have DecodeME-like posterior concentration? | Determines relevance to our intended application |

Most of the initial questions can be answered without running either SuSiE or AlphaGenome.

I would subsequently investigate a handful of additional phenotypes spanning different biological systems, depending on the availability of suitable common-variant GWAS and AstraZeneca summary statistics.

## My recommendation

I think we now have a good reason to separate the project into three pieces of work.

1. Multi-locus SuSiE fine-mapping. A reusable, storage-efficient capability with applications independently of AlphaGenome.
2. Independent gene recovery benchmark. Construct an evaluation dataset using AstraZeneca rare coding associations and fine-mapped common-variant GWAS loci, with proximity, MAGMA and PoPS baselines.
3. AlphaGenome locus interpretation. Apply the proposed AlphaGenome methodology to the benchmark and eventually DecodeME.

I particularly like this decomposition because the second piece can produce a useful scientific result even before we have made a single AlphaGenome API call. We could establish how well our existing gene prioritisation methods recover coding-supported genes, how that performance depends on fine-mapping resolution, and how much room there is for improvement.