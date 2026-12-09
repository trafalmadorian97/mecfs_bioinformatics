# AlphaGenome 2 interpretation of DecodeME fine-mapped loci: design sketch

Status: **sketch, not an approved spec.** It expands item 1 of
`experiments/claude/alphagenome/2026-11-11-alphagenome-post-gwas-assessment.md`. Open questions and
the spikes that must run before a real spec are listed at the end.

## Goal

For each DecodeME SuSiE credible set, use AlphaGenome 2 (AG2) to propose a mechanism:

> candidate causal variant(s) → target gene(s) → cell type(s) → direction (does higher expression of
> the gene raise or lower ME/CFS risk?)

The answer should carry the fine-mapping uncertainty and a calibration against non-causal variants
at the same locus. The output is a set of tables (and later figures) a human can turn into a docs
page. No text under `docs/` is written by this work.

Non-goals: genome-wide enrichment (item 2 of the assessment), changing SuSiE priors, and clinical
interpretation of any kind.

## Inputs already in the repo

| What | Where |
|------|-------|
| DecodeME SuSiE runs, 6 loci, palindromes kept (the "with_palindromes" runs used in the docs) | `mecfs_bio/assets/gwas/me_cfs/decode_me/analysis/fine_mapping/with_palindromes/*.py`, built by `generate_assets_broad_ukbb_fine_map` (`mecfs_bio/asset_generator/fine_mapping_asset_generator.py`) |
| Per-run credible-set table: `combined_cs.parquet`. Columns: cs, alpha, mu, PIP, chrom/pos/EA/NEA (b37), rsID | `SusieRFinemapTask` (`mecfs_bio/build_system/task/r_tasks/susie_r_finemap_task.py`, `COMBINED_CS_FILENAME`); exposed as `susie_*_credible_set_parquet_table` in `BroadFineMapTaskGroup` |
| Full per-variant alpha/mu matrices (L × variants) | `alpha.parquet`, `mu.parquet` in the same output directory |
| DecodeME native GRCh38 sumstats, oriented so NEA = hg38 REF | `DECODE_ME_GWAS_1_BUILD_38_HARMONIZED` (`.../processed_gwas_data/decode_me_gwas_1_build_38_harmonized.py`) |
| hg38 FASTA | `UCSC_HG38_INDEXED_FASTA` |
| Gene identifiers (Ensembl ↔ HGNC ↔ UniProt) | `mecfs_bio/assets/reference_data/hgnc/hgnc_complete_set.py`, `ensembl_biomart/gene_thesaurus.py` |
| Positive-control GWAS | IBD: `inflammatory_bowel_disease/liu_et_al_2023` (21q22 ETS2 example from the AG2 paper, Fig. 5a–b). Height: `height/yengo_2022` (SCUBE3 / rs2038740, Fig. 5l) |
| Retry loop | `mecfs_bio/util/retry/call_with_retries.py` |

The fine-mapping runs in **b37** because they use the Broad UKBB LD panel. AG2 needs **hg38**. DecodeME
was published in hg38 and lifted to b37 by gwaslab (`decode_me_gwas_1_sumstats_liftover_to_37.py`).

## Pipeline

```
SusieRFinemapTask (b37, per locus)
   │ combined_cs.parquet  (+ alpha/mu, and low-PIP background variants from pip.parquet)
   ▼
[A] FineMapVariantsToHg38Task ───── DECODE_ME_GWAS_1_BUILD_38_HARMONIZED, hg38 FASTA
   │ hg38 variant table: variant_id, chrom, pos38, ref, alt, cs, alpha, PIP, beta_alt, sign_trusted, role(cs|background)
   ▼
[B] AlphaGenome2ScoreVariantsTask ── condition panel (assets constant), API key (env)
   │ long table: variant_id × condition × output_type × gene → raw_score, quantile_score, predicted ref expression
   ▼
[C] AlphaGenomeCredibleSetSummaryTask
   │ per CS × gene × condition: alpha-weighted effect, P(call), direction vs trait, locus calibration
   ▼
[D] tables / figures (parquet for docs, locus stack plot); optional [E] ISM attribution for top variants
```

One chain per locus, created by a new asset generator next to `fine_mapping_asset_generator.py`.
Per-locus Tasks keep each API job bounded and make failures cheap to resume.

### [A] FineMapVariantsToHg38Task

Produces the hg38, REF/ALT-oriented variant set to score.

- **Variants:** every variant in any credible set, plus a **background** sample: variants in the
  same fine-mapping window with PIP < 0.01, matched roughly on MAF and distance to the lead.
  Background is needed for calibration ([C]). The sample size is a parameter, default about 50 per
  locus.
- **Mapping b37 → hg38.** Two options:
  - (a) Lift the b37 positions over with the same chain gwaslab uses. Then join exactly on
    (chrom, pos38, unordered alleles) against `DECODE_ME_GWAS_1_BUILD_38_HARMONIZED`.
  - (b) Join on rsID against `DECODE_ME_GWAS_1_ASSIGN_RSIDS_BUILD_38`. dbSNP 150 and the build-38
    dbSNP release differ, so merged rsIDs would silently drop.

  **Recommend (a)**, with fail-fast assertions:
  - every credible-set variant maps to exactly one hg38 row;
  - REF matches the hg38 FASTA.

  Background variants that fail to map may be dropped, but log the count.
- **Orientation.** Score ALT vs REF, where REF is the hg38 reference allele. Take `beta_alt` from the
  hg38 harmonized table, not from the b37 `mu`, because the hg38 table is REF-oriented by
  construction.
  - The with-palindromes runs keep strand-ambiguous SNVs. The hg38 harmonizer drops palindromes it
    cannot orient from panel frequency.
  - So add `sign_trusted: bool`. A credible-set variant absent from the harmonized table keeps its
    magnitude scores but gets no direction-of-effect call.

  This follows the repo rule that columns mean what they say: a null `beta_alt`, never a guessed
  one.
- **Indels.** AG2 scores indels through the API; only the precomputed panel is SNV-only. Keep them.

### [B] AlphaGenome2ScoreVariantsTask

Wraps the AG2 API. Facts from the docs as of client `alphagenome` 2.1.0 (2026-12-04); verify in
spike S1.

- Client: `alphagenome.models.v2.dna_client.create(api_key)`. Variants are
  `alphagenome.data.genome.Variant(chromosome, position, reference_bases, alternate_bases)`, scored
  on `variant.reference_interval.resize(dna_client.SEQUENCE_LENGTH_1MB)`.
- `score_variant(s)` runs the recommended scorers per condition. The two to use are
  `SC_GENE_EXPRESSION_DENOISED` (gene-level log fold change) and `ATAC`.
  `variant_scorers.tidy_scores` yields a long pandas frame; convert it to polars at the boundary.
- Conditions are ontology CURIE strings such as `UBERON:0000178_CL:0001054`. `supported_conditions()`
  lists them with their observed / imputed status.
- No published rate limits ("vary with demand"). Terms: non-commercial only, and outputs may not be
  used to train other models.

Design:

- **Interface for injection.** Define an ABC `VariantEffectScorer` in `build_system` with method
  `score(variants, conditions) -> pl.DataFrame`. Implement `AlphaGenome2ApiScorer` for production
  and a deterministic fake for unit tests. No monkeypatching.
- **Credentials.** The API key comes from the `ALPHA_GENOME_API_KEY` environment variable, read
  inside the production scorer's construction at execute time. Assert it is present with a clear
  message. It never enters the asset, meta or logs.
- **Condition panel.** A typed constant in `assets`: a tuple of `(curie, label, lineage)`. Starting
  tiers, tunable after spike S3:
  - *Tier 1, ~30 conditions:* blood immune subsets (CD14/CD16 monocytes, naive/memory CD4, Treg,
    CD8, MAIT, NK, B, pDC, cDC); brain (microglia, astrocytes, oligodendrocytes, excitatory and
    inhibitory neurons, hypothalamic neurons if present); skeletal muscle; vascular endothelium;
    fibroblasts; adipocytes; hepatocytes; gut epithelium and gut macrophages. Scored for every
    credible-set and background variant.
  - *Tier 2, all supported conditions (~500):* scored only for the lead variant per credible set
    and variants with alpha ≥ 0.1, for an unbiased cell-type scan.

  Add a small Task that snapshots `supported_conditions()` to parquet. That gives labels and
  ontology lineage, and an assertion that every panel CURIE is supported.
- **Budget.** Calls ≈ variants × conditions. For example, 6 loci × (~40 credible-set + 50
  background) × 30 conditions ≈ 16k calls for tier 1, plus about 20 × 500 = 10k for tier 2. If this
  is too slow (spike S2), cut background to tier-1 immune+brain, or look up common variants in the
  precomputed GWAS panel first. Note the panel is effect-filtered, so absence ≠ zero effect.
- **Resilience.** Use `call_with_retries` with an explicit `retry_on` tuple of the client's
  transient gRPC errors (UNAVAILABLE, RESOURCE_EXHAUSTED, DEADLINE_EXCEEDED). An API job can run for
  hours and the build system writes the asset only on completion. So checkpoint finished
  (variant, condition) batches to the Task's scratch directory and skip them on restart.
- **Output.** A long parquet of variant_id, condition, output_type, gene_id (Ensembl), gene_name,
  raw_score, quantile_score and predicted reference expression. Add a sidecar JSON with the client
  version, scorer names, date and panel hash. **The model behind the API can change server-side**,
  so outputs are not bit-reproducible. The build cache won't notice (task code and remote state
  aren't in the trace), so the sidecar is the provenance record. Join genes by Ensembl ID, never by
  symbol.

### [C] AlphaGenomeCredibleSetSummaryTask

Turns per-variant scores into per–credible-set mechanism hypotheses.

- **Call definition**, from the AG2 GWAS-panel calibration (Fig. 5d): |LFC| > 0.1 **and** predicted
  reference expression log(CPM+1) > 1.5 in that condition. Keep both thresholds as parameters.
- **Posterior-weighted effect.** For credible set l, gene g and condition c:

  E_l[Δ_gc] = Σ_v α_lv · s_vgc,  P_l(call_gc) = Σ_v α_lv · 1[call_vgc]

  Use SuSiE's per-set α_l, not the PIP: α_l is the posterior over which variant carries single
  effect l, so it sums to 1 within the set.
- **Direction.** For credible-set variants with `sign_trusted`:

  dir_l(g, c) = sign(β_alt) · sign(s_vgc)

  If the ALT allele raises risk and raises expression, higher dosage of g is predicted to raise
  risk. Report the α-weighted agreement across the set; flag sets whose top variants disagree.
- **Locus calibration.** For each (g, c), compare the call rate among credible-set variants
  (α-weighted) with the call rate among background variants. A gene–cell pair called equally often
  for low-PIP neighbours is a property of the region, not evidence of a causal mechanism. Report the
  enrichment ratio with a simple exact-test p-value, framed as descriptive.
- **Outputs:**
  - a ranked table per credible set with columns cs, gene, condition, lineage, E[Δ],
    P(call), direction, enrichment vs background, top variant, alpha of top variant;
  - a compact cross-locus summary.

  Written with `dataframe_output.write_parquet_table` (zstd, byte-stream-split floats).
- **Cross-reference, a later step.** Join on Ensembl/UniProt IDs with protein coloc PP4 results
  (PPP, deCODE, CSF), MAGMA/POPs gene ranks and MR direction, where they exist. Agreement in
  direction between AG2 and pQTL/MR is the most persuasive result this work can produce.

### [D] Figures, and optional [E] attribution

- **[D]** A per-locus heatmap: genes × conditions, colour = E[Δ], marker = called. Plus a variant
  strip aligned with the existing `SusieStackPlotTask` panel.
- **[E]** For the top 1–3 variants per locus, run `score_ism_variants` / `ism_matrix` over ±50 bp in
  the top condition. Render a contribution logo and match it to JASPAR or the Atlas motif maps.
  This is what turns "variant changes expression" into "variant breaks a SOX/ETS/… site". It is
  deferred until [C] produces something worth explaining.

## Positive controls (required before reading DecodeME output)

Run the same chain on loci where the AG2 paper reports an answer:

1. **IBD, 21q22** (Liu et al. 2023, already in the repo): fine-map the locus with the existing
   generator. Expect rs2836882 to be the top-α variant called for ETS2, up-regulated, in
   monocytes/macrophages.
2. **Height, SCUBE3** (Yengo 2022): expect rs2038740 → SCUBE3 up in chondrocytes, not TCP11.

These double as the end-to-end check of the b37 → hg38 mapping and orientation. A sign error in [A]
would show up as a reversed ETS2 direction.

## Testing

- Task-level unit tests with the fake scorer:
  - [A] maps a small synthetic b37 credible set onto a synthetic hg38 table, including a palindrome
    that loses `sign_trusted`;
  - [B] checkpoint/resume (a fake that fails mid-run, then completes);
  - [C] the α-weighting and direction rule on a hand-computable example.
- No network or API key in CI. The production scorer is exercised only by the positive-control run,
  driven by a Python script in `experiments/claude/alphagenome/` with logs teed to
  `experiments/claude/logs/`.

## Dependencies

- Add `alphagenome = ">=2.1.0,<3"` to `[tool.pixi.feature.analysis.pypi-dependencies]`. Python
  `>=3.11` is compatible with our 3.13. Risk: its protobuf/grpcio pins against the rest of the
  environment (spike S1).

## Spikes before writing the spec

- **S1 – install and smoke test:** add the dependency, `pixi lock`, and score one variant in one
  condition. Record:
  - the actual `score_variants` signature (does it take a list of conditions?);
  - the output columns;
  - whether gene IDs are versioned Ensembl IDs;
  - that coordinates are GRCh38.
- **S2 – throughput:** time about 100 calls (sequential and modestly concurrent), note any quota
  errors, and get an API key. This sets the panel tiers and background size.
- **S3 – condition catalogue:** dump `supported_conditions()` and pick tier-1 CURIEs. Check whether
  NK, MAIT, microglia, hypothalamic neurons and skeletal muscle exist as *observed* rather than
  imputed conditions.
- **S4 – credible-set sizes:** count variants per credible set in the six with-palindromes base runs
  (L=10). Settle which run is canonical (base vs strict vs L=1/L=2).
- **S5 – precomputed GWAS panel:** download it from
  https://deepmind.google.com/science/alphagenome/downloads (the page is JS-rendered; fetch it
  manually). Inspect its format and condition IDs, and check whether it matches API scores for a few
  overlapping variants.
- **S6 – terms:** confirm the terms of service allow publishing derived per-locus tables and figures
  on the docs site (with attribution).

## Known caveats to carry into any write-up

- AG2 recovers a minority of causal variants at high precision. A null result at a locus is weak
  evidence of no regulatory mechanism.
- Disease and activated states are under-represented. Expression conditioning on stimulated-immune
  scRNA-seq is a possible follow-up, not part of v1.
- The chr6:26.2 Mb locus sits in the histone/BTN cluster next to the MHC. Its LD is complex, so treat
  its credible sets with extra caution.
- Predictions are cis-only and correlational. They support hypotheses for experiments, not
  conclusions.
