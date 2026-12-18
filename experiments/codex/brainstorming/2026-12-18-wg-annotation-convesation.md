 think both extensions are a good fit for this repository. In particular, the existing build system, genome-reference harmonization machinery, and reference-data assets give you a substantial head start.

I've written up the detailed recommendations, proposed Tasks, references and suggested validation experiments in 2026-12-18-wgs-annotation-and-prs.md.

I was able to access both the original VIPRS paper and its particularly relevant 2025 follow-up, so there's no need to download anything for me.

## 1. Build-system design

I like your genomes/ proposal, with two important revisions.

First, I would introduce a separate private asset store and runner. Your existing SimpleRunner already supports configuring the asset root, trace store and hashing algorithm independently.

I would aim for this division of responsibilities.

| Public assets | Private assets |
|---|---|
| Reference genomes | Imported gVCFs |
| ClinVar and gnomAD databases | Normalized individual variants |
| Precomputed variant annotations | Matched pathogenic variants |
| GWAS summary statistics | Individual genotypes at PRS loci |
| Trained PRS weights | Individual PRS results |
| Population reference scores | Individual percentile reports |

This would allow the overwhelming majority of the computational work to remain public and reproducible. Eventually, the private runner could consume prebuilt public assets through a read-only interface.

I would also keep private traces, scratch directories and logs separate. Gitignore alone offers relatively little privacy protection.

Second, there is a subtle cache invalidation problem with the proposed import Task.

The repository already has an ExternalFileCopyTask, although it is intended for testing. A similar production Task with zero dependencies could silently reuse an old genome if the user replaced the input file under the same filename. The verifying trace rebuilder would have no reason to inspect the external file.

I would calculate a full SHA-256 digest before constructing the build graph, associate it with a private snapshot identifier, and incorporate that identifier into downstream asset identities.

This preserves your proposed exception for one external read while retaining normal scratch-directory and dependency semantics everywhere downstream.

## 2. Pathogenic variant annotation

Having read the earlier annotation conversation, I would actually start with something simpler than any of the clinical annotation platforms discussed there.

My preferred stack would be:

| Tool | Purpose |
|---|---|
| pysam | Parse gVCFs and preserve genotype evidence |
| bcftools | Normalize variants and split multiallelic records |
| Polars | Match, collate, filter and rank variants |
| ClinVar | Clinical variant classifications |
| gnomAD | Population allele frequencies |
| GenCC | Gene–disease relationships and inheritance |
| Ensembl VEP | Optional transcript and functional consequences |

The first three are already dependencies of this repository.

### Your particular gVCF

I inspected the header and record layouts of the first 100,000 records of your example file. I did not perform any medical interpretation or save personal variant data.

There were some interesting findings.

- The declared assembly is GRCh38.p13.
- Reference blocks use ALT=., INFO/END and INFO/MinDP.
- Reference blocks commonly contain GT:DP, without genotype quality.
- Explicit variant records commonly contain GT:PL:DP:AD:GQ.
- The file already contains quality filters including LowDP, LowGQ and LowQUAL.

Consequently, I would not automatically run GATK GenotypeGVCFs on this file. Its format differs from the standard HaplotypeCaller reference-confidence representation expected by GenotypeGVCFs.

I would produce two complementary representations from the input.

Individual gVCF
    |
    +-- Normalized variant-only VCF
    |       |
    |       +-- ClinVar matching
    |       +-- Functional annotation
    |
    +-- Reference confidence and missingness intervals
            |
            +-- PRS genotype extraction
            +-- Coverage assessment

For explicit SNVs, I would initially experiment with PASS, DP ≥ 10, GQ ≥ 20 and heterozygous allele balance checks. These would be research heuristics to validate against benchmark data. Suspicious pathogenic matches should remain available for manual verification.

### Precompute the annotations publicly

This is probably the architectural choice I feel most strongly about.

Since your initial objective is identifying known pathogenic variants, you could precompute annotations for the ClinVar variant universe entirely using public data.

ClinVar ─────┐
gnomAD ──────┼──► Public annotated variant database
GenCC ───────┤                 |
VEP ─────────┘                 |
                               ▼
Individual variants ─────► Exact allele matching
                               |
                               ▼
                       Ranked findings

The private computation then becomes quite inexpensive.

I would use condition-specific ClinVar records and review status to prioritize findings, keeping separate lists for convincing pathogenic matches, possible recessive carrier findings, conflicting classifications and technically questionable calls.

A pathogenic classification alone is insufficient to infer that an individual has the associated disease.

I would reserve Exomiser for a future phenotype-driven workflow and OpenCRAVAT for optional interactive exploration.

## 3. PRS prediction

I agree with your choice of VIPRS as the first training algorithm. The evidence for its computational efficiency is quite compelling.

In addition to the original 2023 paper, I recommend reading the authors' follow-up:

Toward whole-genome inference of polygenic scores with fast and memory-efficient algorithms (2025).

The latter reports particularly encouraging benchmarks.

| Variant set | Reported inference memory |
|---|---:|
| Approximately 1.1 million HapMap3 variants | ~800 MB |
| Approximately 18 million variants | Under 15 GB |

Given this repository's 16 GB memory target, I would start with HapMap3.

One important implementation detail is that the VIPRS documentation describes its precomputed LD panels as GRCh37. I would train in the appropriate LD reference build and lift the resulting public weights to GRCh38 using the repository's existing machinery.

### Proposed workflow

GWAS summary statistics + LD reference
                  |
                  ▼
             Train VIPRS
                  |
                  ▼
          Harmonized weights
             /          \
            ▼            ▼
    1000 Genomes     Personal gVCF
            |            |
            ▼            ▼
    Reference scores   Individual score
            \            /
             ▼          ▼
          Empirical percentile

I would use the 1000 Genomes high-coverage 30× dataset, selecting unrelated individuals and an appropriate ancestry reference group.

There are two particularly important subtleties.

Missing genotypes require careful handling. Suppose a PRS marker has REF=A, ALT=G, effect allele A and weight 0.2. A confident homozygous-reference genotype contributes 0.4 to the score. An uncovered position contributes an unknown amount. Discarding reference blocks makes distinguishing these cases considerably harder.

A population percentile and disease-risk calibration are separate objectives. The 1000 Genomes dataset is useful for estimating the distribution of genetic scores. Establishing absolute disease risk requires independent, phenotype-linked validation data. The PGS Catalog calculator documentation is also worth consulting for ancestry adjustment.

## Where I would start

I would implement the project in this order.

1. Develop the private input mechanism using synthetic gVCFs.
2. Build the public ClinVar annotation database.
3. Validate variant extraction against Genome in a Bottle benchmark data.
4. Implement PRS scoring using existing published weights from the PGS Catalog.
5. Add VIPRS training once the scoring machinery is independently verified.
6. Introduce personal genomic data after validating the complete workflow publicly.

This sequence would let you preserve the repository's existing public-data philosophy throughout development and testing.