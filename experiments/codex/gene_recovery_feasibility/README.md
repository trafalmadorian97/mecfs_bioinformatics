# Standing height as a gene recovery benchmark

19 December 2026 · Feasibility study

**Proceed with a small height benchmark for gene ranking. Keep the test of diffuse variant posteriors separate.** The standing-height export gives us 30 candidate genes after reserving SCUBE3. Distance alone puts 25 of 30 in the top five. The main question is how often a method moves the supported gene into first place, particularly when another gene is closer. This study ran SuSiE and a distance baseline. It did not run AlphaGenome or PoPS.

## How many labels survive?

I used the European `ptv` collapsing model in the supplied [AZ PheWAS](https://azphewas.com/) standing-height export (field 50). This selects gene-level associations for carriers of protein-truncating variants without taking a minimum across models. The stringent screen borrows the study-wide threshold from [Wang et al.](https://doi.org/10.1038/s41586-021-03855-y) ([local paper](../../../papers/az_phewas.pdf)). The export has different sample counts from the paper. The threshold is a conservative choice for this exercise, with a second screen at approximately 0.05 divided by 20,000 genes.

| Filter | p ≤ 2 × 10⁻⁹ | p ≤ 2.5 × 10⁻⁶ |
| --- | ---: | ---: |
| European ptv genes | 33 | 75 |
| Unique autosomal GRCh37 location | 31 | 71 |
| Significant height variant within 500 kb of the transcription start site (TSS) | 31 | 70 |
| At least one nearby lead after 500 kb spacing | 31 | 70 |
| After reserving SCUBE3 | 30 | 69 |

The wider screen includes the stringent genes. None of the European synonymous model rows passed either threshold. The export contains 106,987 rows, including 3,140 European ptv rows, and the largest reported p is just under 0.1. Treat missing rows as unknown. Resolve approved symbols through HGNC to Ensembl IDs, then join to unique MAGMA GRCh37 gene coordinates. Use the strand-specific gene boundary as a TSS approximation. NRK and PHEX are on X. The wider screen also loses EBP on X and ZNF518A without a unique mapping. ICE1 has no nearby significant variant.

These are positive labels for a gene's involvement in height. A rare coding association cannot tell us which nearby common signal regulates that gene, whether another gene is also involved, or whether the two studies share participants. We should allow other genes to be plausible and avoid treating unlabelled genes as verified negatives.

## How hard is the ranking problem?

The [GIANT Yengo European height release](https://giant-consortium.web.broadinstitute.org/File%3AGIANT_HEIGHT_YENGO_2022_GWAS_SUMMARY_STATS_EUR.gz) has 1,373,020 rows. Screening for N ≥ 1,032,694, finite effects and finite positive standard errors leaves 1,235,718. Of those, 115,643 pass the two-sided 5 × 10⁻⁸ threshold using beta divided by SE. Using the published p column yields 115,623. Exclude the extended GRCh37 MHC and TSS windows touching it.

Every stringent target has a significant variant nearby, but so do **16,763 of 19,151 eligible coding genes (87.5%)**. That comparison includes the targets and is descriptive. The overlap alone gives us little assurance of a shared mechanism.

I selected leads genome-wide in descending absolute z order, suppressing variants within 500 kb of an accepted lead. Then I looked for leads within 500 kb of each target TSS. This fixes the window centres before looking at the labels. Spacing estimates workload and ambiguity. Statistical independence requires further evidence.

- Of the 30 candidates, 24 have one eligible lead and six have two. Each of the 36 leads has just one labelled gene. Reducing the spacing to 250 kb while keeping the search radius fixed gives 76 leads for the same genes.
- Ranking all eligible coding TSSs by distance to each lead puts the target first in 14/36 windows and in the top five in 28/36. Ties get the worse rank.
- Counting each gene once at its strongest eligible lead gives **14/30 first, 25/30 top five and median rank 2**. Taking the better rank across leads raises top-five recovery to 27/30. That rule gives genes with more leads extra chances.

For the benchmark, freeze the leads, candidate gene universe and aggregation rule before scoring. Give every method the same windows and genes. Report paired rank changes, first-place recovery, reciprocal rank and missing predictions. Count each target region once and show results for the 16 genes missed by nearest TSS separately. Avoid picking a credible set based on how well it recovers the label. Keep the published SCUBE3 example for a pipeline check. The other genes have already informed this feasibility study, so performance on them would be exploratory.

## What did SuSiE recover?

For timing and set inspection I chose three different LD file sizes plus SCUBE3. These four **TSS-centred** ±500 kb windows deliberately put each target in the middle. They are unsuitable for comparing rankers. The proposed evaluation windows above are centred on GWAS leads.

| Window | Input → retained variants | Download (s) | Fit (s) | Sets | Singleton sets | Largest set | Lowest top-five weight |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| GHRH | 348 → 345 | 82 | 17 | 8 | 5 | 9 | 73.2% |
| COL27A1 | 697 → 685 | 91 | 14 | 8 | 4 | 5 | 100% |
| PLAG1 | 407 → 403 | 171 | 16 | 10 | 5 | 15 | 80.2% |
| SCUBE3 | 446 → 445 | 132 | 13 | 9 | 7 | 3 | 100% |

Across the three non-control fits, **25 of 26** reported sets had no member in a coding sequence. The exception was a COL27A1 singleton. I intersected each member SNP with the coding portion of every overlapping [hg19 RefSeq exon](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/ncbiRefSeq.txt.gz). This screen misses splice effects and coding variants tagged through LD.

None of those 25 sets resembled the [diffuse DecodeME examples](../alphagenome/2026-12-15-alphagenome-post-gwas-assessment.md), which have 63–147 members and 19–25% of their within-set weight in the top five. I divided each SuSiE component's alpha values by their sum over the reported set. Even the least concentrated GHRH set puts 73.2% on five SNPs. With just three selected windows we cannot estimate the frequency of diffuse sets genome-wide. Check the distribution across all eligible windows before spending on predictions. If it stays concentrated, use height to test ranking and seek a denser GWAS for the diffuse-set question.

**The SCUBE3 control illustrates a failure upstream of ranking.** The published variant rs2038740 (GRCh37 chr6 position 35,114,542, C→T) had z = 27.15 before and after harmonization. All 445 harmonized variants matched LD and were retained, yet rs2038740 appeared in none of the nine sets. The strongest marginal variant at position 34,825,662 was a coding singleton. Track whether a known variant reaches the scorer separately from whether the scorer recovers its gene. Run the published variant directly as a control and keep that result separate from the end-to-end benchmark. The probe does not establish why SuSiE omitted it.

The probes used GRCh37 harmonization with the EUR frequency panel, Broad UK Biobank LD and the existing uniform-prior `SusieRFinemapTask` with ten components and fixed N = 1,587,709. All four fits passed the Task's convergence check and retained the strongest harmonized variant. SuSiE reported symmetrizing XtX. The estimated LD adjustments were 0.0095, 0.0137, 0.0706 and 0.0936 in table order. PLAG1 reached the ten-set limit. Review sensitivity to component count, LD consistency, sample-size variation and window boundaries before interpreting individual signals.

## How much LD would we need?

| Selection | Lead windows | Distinct Broad blocks | Compressed matrices |
| --- | ---: | ---: | ---: |
| All height leads, 500 kb spacing | 2,203 | 1,759 | 1,971.22 GB |
| Stringent screen including SCUBE3 | 38 | 35 | 40.66 GB |
| Stringent screen excluding SCUBE3 | 36 | 33 | 38.13 GB |
| Same 30 genes, 250 kb spacing | 76 | 48 | 52.81 GB |
| Wider screen including SCUBE3, 500 kb spacing | 86 | 81 | 87.40 GB |

These are sums of unique matrix file sizes in the Broad inventory, assuming each block is fetched once. All 36 proposed 1 Mb windows fit in their selected 3 Mb blocks. Merging overlapping ±500 kb intervals around significant variants with `find_trait_loci` gives 818 non-MHC regions genome-wide, 169 wider than 3 Mb. The 36 windows map by lead to 30 merged regions, each containing one label. Only **8 of 30** merged regions fit in the block selected around their strongest variant. Silently clipping these regions would change the fine-mapping problem.

At the measured aggregate transfer rate, 38.13 GB would take about **74 minutes** plus **9 minutes** for 36 sequential fits at the mean observed fit time. The download timer includes label preparation, and the fit timer includes temporary output writes. The estimate excludes harmonization, retries, downstream scoring and scheduling. Peak process memory reached 5.85 GiB in this run. The largest proposed block is 2.62 GB compressed, more than twice the largest timed block. Measure it before sizing parallel workers.

I would use the proposed separate `MultiLocusSusieFinemapTask` implementation with fixed chromosome or smaller genomic partitions in **one static graph**. Compute the lead list and overlap with target regions as data. Within each predeclared Task, group windows by block, fetch one block into scratch, fit the windows, retain compact results and diagnostics, and release the matrix. An empty partition should still produce a valid output. Partitioning limits the work lost on interruption. Do not create Tasks from a previous run's output. Flag signals near window boundaries, reconcile duplicate sets across windows and report sensitivity to the window choice.

## Reproduce the exploratory run

Run from the repository root with the existing local Yengo, HGNC, MAGMA GRCh37, UCSC hg19 FASTA and 1000 Genomes EUR frequency assets. Set `AZ_HEIGHT_URL` to the supplied standing-height download link, or place the ZIP at the path below. The scripts check SHA-256 digests for the two external inputs. The UCSC live table may change.

```bash
study=experiments/codex/gene_recovery_feasibility
pixi r curl -fsSL "$AZ_HEIGHT_URL" -o /tmp/gene_recovery_height_az.zip
pixi r python "$study/screen.py" /tmp/gene_recovery_height_az.zip
pixi r curl -fsSL https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/ncbiRefSeq.txt.gz -o /tmp/height-study/ncbiRefSeq.txt.gz
OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 pixi r python "$study/time_fits.py" GHRH COL27A1 PLAG1 SCUBE3
pixi r python "$study/summarize.py" GHRH COL27A1 PLAG1 SCUBE3
```

The screen reads local files and the Broad inventory. `time_fits.py` executes existing Tasks directly in disposable directories for measurement. Use `--prepare-only` to check harmonization without fetching LD. The full timing run transfers about 4.1 GB. These scripts are independent probes outside the build system.

Under `/tmp/height-study`, see `targets.tsv` for the label audit, `near_500000.tsv` for lead pairs and ranks, `heldout_windows.tsv` for the 36 proposed windows, `blocks.tsv` for TSS-centred timing inputs, and `pilot_timings.tsv` and `pilot_sets.tsv` for measurements. The per-gene member tables allow inspection of individual sets. No matrices are kept.
