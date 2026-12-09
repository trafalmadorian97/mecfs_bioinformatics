# AlphaGenome 2 interpretation of DecodeME fine-mapped loci: design sketch

Status: **sketch, not an approved spec.** It expands item 1 of
`experiments/claude/alphagenome/2026-11-11-alphagenome-post-gwas-assessment.md`. Open questions and
the spikes that must run before a real spec are listed at the end.

## Goal

For each fine-mapped DecodeME credible set, use AlphaGenome 2 (AG2) to propose a mechanism:

> candidate causal variant(s) → target gene(s) → cell type(s) → direction (does higher expression of
> the gene raise or lower ME/CFS risk?)

The answer should carry the fine-mapping uncertainty and a calibration against non-causal variants
at the same locus. The output is a set of tables (and later figures) a human can turn into a docs
page. No text under `docs/` is written by this work.

There are two tiers of loci:

- **Genome-wide loci:** the six DecodeME loci that already have hand-written per-locus SuSiE Tasks.
  This is the core of the design.
- **Exploratory loci:** every locus passing a user-chosen, possibly sub-genome-wide p threshold. It
  needs no new Task per locus and comes from an optional multi-locus fine-mapping Task
  ([Add-on](#add-on-multi-locus-fine-mapping-task)).

Both tiers reach AG2 through one table interface, so AG2 never depends on how the loci were
fine-mapped.

Non-goals: genome-wide enrichment (item 2 of the assessment), changing SuSiE priors, and clinical
interpretation of any kind.

## Inputs already in the repo

| What | Where |
|------|-------|
| DecodeME SuSiE runs, 6 loci, palindromes kept (the "with_palindromes" runs used in the docs) | `mecfs_bio/assets/gwas/me_cfs/decode_me/analysis/fine_mapping/with_palindromes/*.py`, built by `generate_assets_broad_ukbb_fine_map` (`mecfs_bio/asset_generator/fine_mapping_asset_generator.py`) |
| Per-run credible-set table: `combined_cs.parquet`. Columns: cs, alpha, mu, PIP, chrom/pos/EA/NEA (b37), rsID | `SusieRFinemapTask` (`mecfs_bio/build_system/task/r_tasks/susie_r_finemap_task.py`, `COMBINED_CS_FILENAME`) |
| Full per-variant PIP / alpha / mu, and purity | `pip.parquet`, `alpha.parquet`, `mu.parquet`, `purity.parquet` in the same output directory |
| Threshold-based locus detection: greedy distance clumping, window merging, MHC exclusion | `mecfs_bio/build_system/task/protein_coloc/trait_loci.py` |
| Broad UKBB LD block selection and download | `get_optimal_ukbb_ld_interval`, `get_ld_labels_and_matrix_task_for_genomic_interval_build_37` (`mecfs_bio/asset_generator/ukbb_broad_ld_matrix_generator.py`) |
| DecodeME native GRCh38 sumstats, oriented so NEA = hg38 REF | `DECODE_ME_GWAS_1_BUILD_38_HARMONIZED` (`.../processed_gwas_data/decode_me_gwas_1_build_38_harmonized.py`) |
| DecodeME b37 sumstats used for fine-mapping | `DECODE_ME_GWAS_1_37_ANNOVAR_DBSNP150_RSID_ASSIGNED.join_task` |
| hg38 FASTA | `UCSC_HG38_INDEXED_FASTA` |
| Gene identifiers (Ensembl ↔ HGNC ↔ UniProt) | `mecfs_bio/assets/reference_data/hgnc/hgnc_complete_set.py`, `ensembl_biomart/gene_thesaurus.py` |
| Positive-control GWAS | IBD: `inflammatory_bowel_disease/liu_et_al_2023` (21q22 ETS2 example from the AG2 paper, Fig. 5a–b). Height: `height/yengo_2022` (SCUBE3 / rs2038740, Fig. 5l) |
| Retry loop | `mecfs_bio/util/retry/call_with_retries.py` |

The fine-mapping runs in **b37** because it uses the Broad UKBB LD panel. AG2 needs **hg38**.
DecodeME was published in hg38 and lifted to b37 by gwaslab (`decode_me_gwas_1_sumstats_liftover_to_37.py`).

## Pipeline

```
 per-locus SusieRFinemapTasks (6, existing)      MultiLocusSusieFinemapTask (optional add-on)
            │                                                │
   [A0a] SusieRunsToFineMapTableTask              (writes the same table directly)
            │                                                │
            └──────────────► fine-map variant table ◄────────┘
                               (b37, keyed by locus_id; the contract below)
                                         │
[A] FineMapVariantsToHg38Task ─────────── DECODE_ME_GWAS_1_BUILD_38_HARMONIZED, hg38 FASTA
   │ hg38 variant table: locus_id, variant_id, chrom, pos38, ref, alt, cs, alpha, PIP,
   │                     beta_alt, sign_trusted, role (cs | background), locus_tier
   ▼
[B] AlphaGenome2ScoreVariantsTask ────── condition panel (assets constant), API key (env)
   │ long table: variant_id × condition × output_type × gene → raw_score, quantile_score, predicted ref expression
   ▼
[C] AlphaGenomeCredibleSetSummaryTask
   │ per locus × CS × gene × condition: alpha-weighted effect, P(call), direction vs trait, locus calibration
   ▼
[D] tables / figures (parquet for docs, locus heatmaps); optional [E] ISM attribution for top variants
```

There is one AG2 chain per **fine-map variant table**, not per locus. A new asset generator next to
`fine_mapping_asset_generator.py` takes a table-producing Task and returns the [A]→[D] chain. The
genome-wide and exploratory tiers are two calls to that generator, on two tables. Adding an
exploratory locus therefore never needs a new Task object.

### [A0] The fine-map variant table: the contract

This is the only thing [A] consumes. It is a long parquet in **b37** coordinates, with one row per
(locus, variant, credible-set membership):

| Column | Meaning |
|--------|---------|
| `locus_id` | Stable locus label, e.g. `chr1_174128548` (chrom + lead position). Use `LOCUS_ID_COL` from `constants/protein_coloc_constants.py` |
| `locus_tier` | `Literal["genome_wide", "exploratory"]` |
| chrom, pos, EA, NEA, rsID | gwaslab column constants, b37, as fed to SuSiE |
| `pip` | SuSiE PIP |
| `cs` | Credible-set label (`L1`, …), **null** for variants in no credible set |
| `alpha` | Per-set posterior α_lv for that set, null when `cs` is null |
| `cs_purity` | Min absolute correlation of the set (from `purity.parquet`), null when `cs` is null |

Every variant that entered SuSiE at the locus appears at least once: a single `cs = null` row if
it is in no set. A variant in two overlapping sets gets one row per set. Including the non-member
variants is what lets [A] draw the low-PIP background without reaching back into SuSiE's output
directory.

Producers:

- **[A0a] `SusieRunsToFineMapTableTask`**, the adapter for the existing per-locus runs. It takes a
  mapping `locus_id → SusieRFinemapTask` and reads `pip.parquet`, `alpha.parquet`, `purity.parquet`
  and the filtered GWAS from each run's directory. It concatenates them and tags them
  `locus_tier="genome_wide"`. The mapping is explicit (named `locus_id`s), so the six docs loci keep
  their stable labels.
- **`MultiLocusSusieFinemapTask`** (add-on, below) writes the table directly, tagged
  `locus_tier="exploratory"`. Loci that also exist in the genome-wide set can be tagged
  `genome_wide`, or dropped, by passing the genome-wide `locus_id`s (open question Q1).

Factor the per-run "SuSiE output directory → long table" conversion into one free function that
both producers call.

### [A] FineMapVariantsToHg38Task

Produces the hg38, REF/ALT-oriented variant set to score.

- **Variants:**
  - every row with a non-null `cs`, optionally restricted to credible sets with
    `cs_purity ≥ min_purity` (default 0.5, the SuSiE convention);
  - plus a **background** sample per locus: variants with PIP < 0.01, matched roughly on MAF and
    distance to the lead. Background is needed for calibration ([C]). The sample size is a
    parameter, default about 50 per locus.

  A locus with no qualifying credible set passes through with zero rows and a status entry, not an
  error.
- **Mapping b37 → hg38.** Use the polars liftover from
  `2026-12-09-polars-liftover-design.md`: the `liftover_variants` function with the
  `hg19ToHg38` `ChainSegmentsTask`. Called as a function inside [A], since the input is a few
  thousand rows. Then join exactly on (chrom, pos38, unordered alleles) against the hg38
  harmonized table. That join also checks the lift-back: hg38 → b37 → hg38 is not guaranteed to
  round-trip, and any credible-set variant that doesn't land on a native hg38 row fails loudly
  instead of being scored at the wrong place.

  Fail-fast assertions:
  - every credible-set variant lifts with status `mapped`;
  - it then matches exactly one hg38 row;
  - REF matches the hg38 FASTA.

  A credible-set variant with status `cross_chrom`, `span_broken` or `reverse_strand_indel` is a
  real edge case. Report it by name in the error rather than silently dropping it; if one occurs in
  practice, decide then whether to allow it explicitly. Background variants that fail to lift or
  match may be dropped, but log the count per status. The hg38 sumstats Task is a parameter of
  [A], because a positive-control trait needs its own hg38 table.

  Rejected alternative: joining on rsID against `DECODE_ME_GWAS_1_ASSIGN_RSIDS_BUILD_38`.
  dbSNP 150 and the build-38 dbSNP release differ, so merged rsIDs would silently drop.

  **Later simplification: no lift-back at all.** If the DecodeME hg38 → b37 chain is migrated to
  `LiftoverTask`, the b37 tables carry the native hg38 coordinate as `LIFTOVER_SRC_POS`. If that
  column survives harmonization, the rsID join and SuSiE's filtered GWAS table, the [A0] contract
  can carry it, and [A] reads it directly: no liftover, with the exact join kept as a check. This
  depends on the passthrough and result-change checks in the liftover design's Rollout section, so
  v1 of [A] doesn't wait for it.

  **Traits with no native hg38 table.** Height (Yengo 2022) is published in b37, so there is no
  native hg38 table to join against; IBD (Liu 2023) is native hg38, like DecodeME. The hg38
  sumstats Task is therefore optional in [A]. Without it:
  - the lifted variants are checked only against the hg38 FASTA (REF must match one allele);
  - `beta_alt` comes from the b37 REF-oriented table, flipped where the hg38 REF is the other
    allele (rare: sites where the reference base differs between assemblies);
  - `sign_trusted` follows the b37 harmonizer's palindrome resolution.

  [A] keeps the lift-up path either way.
- **Orientation.** Score ALT vs REF, where REF is the hg38 reference allele. Take `beta_alt` from the
  hg38 harmonized table, because it is REF-oriented by construction.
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
- **Condition panel.** A typed constant in `assets`: a tuple of `(curie, label, lineage)`.
  - *Tier 1, ~30 conditions:* blood immune subsets (CD14/CD16 monocytes, naive/memory CD4, Treg,
    CD8, MAIT, NK, B, pDC, cDC); brain (microglia, astrocytes, oligodendrocytes, excitatory and
    inhibitory neurons, hypothalamic neurons if present); skeletal muscle; vascular endothelium;
    fibroblasts; adipocytes; hepatocytes; gut epithelium and gut macrophages. Scored for every
    credible-set and background variant.
  - *Tier 2, all supported conditions (~500):* scored only for the lead variant per credible set
    and variants with alpha ≥ 0.1, for an unbiased cell-type scan.

  Which tiers run is a parameter of [B]. By default the genome-wide chain runs tiers 1 + 2 and the
  exploratory chain runs tier 1 only.

  Add a small Task that snapshots `supported_conditions()` to parquet. That gives labels and
  ontology lineage, and an assertion that every panel CURIE is supported.
- **Budget.** Calls ≈ variants × conditions. For example, 6 loci × (~40 credible-set + 50
  background) × 30 conditions ≈ 16k calls for tier 1, plus about 20 × 500 = 10k for tier 2.
  Exploratory loci add about 2.7k tier-1 calls each. If this is too slow (spike S2), cut background
  to tier-1 immune+brain, or look up common variants in the precomputed GWAS panel first. Note the
  panel is effect-filtered, so absence ≠ zero effect.
- **Resilience.** Use `call_with_retries` with an explicit `retry_on` tuple of the client's
  transient gRPC errors (UNAVAILABLE, RESOURCE_EXHAUSTED, DEADLINE_EXCEEDED). An API job can run for
  hours and the build system writes the asset only on completion. So checkpoint finished
  (variant, condition) batches to the Task's scratch directory and skip them on restart. This
  matters more for the exploratory chain, which is one Task over many loci.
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
  effect l, so it sums to 1 within the set. If the set was restricted to members, renormalise α
  over them and report the mass that was dropped.
- **Direction.** For credible-set variants with `sign_trusted`:

  dir_l(g, c) = sign(β_alt) · sign(s_vgc)

  If the ALT allele raises risk and raises expression, higher dosage of g is predicted to raise
  risk. Report the α-weighted agreement across the set; flag sets whose top variants disagree.
- **Locus calibration.** For each (g, c), compare the call rate among credible-set variants
  (α-weighted) with the call rate among background variants. A gene–cell pair called equally often
  for low-PIP neighbours is a property of the region, not evidence of a causal mechanism. Report the
  enrichment ratio with a simple exact-test p-value, framed as descriptive. For exploratory loci
  this column is what any write-up must lead with (see caveats).
- **Outputs** (with `locus_id` and `locus_tier` on every row):
  - a ranked table per credible set with columns cs, gene, condition, lineage, E[Δ],
    P(call), direction, enrichment vs background, top variant, alpha of top variant;
  - a compact cross-locus summary;
  - a locus status table: scored, no qualifying credible set, failed mapping.

  Written with `dataframe_output.write_parquet_table` (zstd, byte-stream-split floats).
- **Cross-reference, a later step.** Join on Ensembl/UniProt IDs with protein coloc PP4 results
  (PPP, deCODE, CSF), MAGMA/POPs gene ranks and MR direction, where they exist. Agreement in
  direction between AG2 and pQTL/MR is the most persuasive result this work can produce.

### [D] Figures, and optional [E] attribution

- **[D]** A per-locus heatmap: genes × conditions, colour = E[Δ], marker = called. Plus a variant
  strip aligned with the existing `SusieStackPlotTask` panel (genome-wide tier only; exploratory
  loci get the heatmap from the multi-locus output).
- **[E]** For the top 1–3 variants per locus, run `score_ism_variants` / `ism_matrix` over ±50 bp in
  the top condition. Render a contribution logo and match it to JASPAR or the Atlas motif maps.
  This is what turns "variant changes expression" into "variant breaks a SOX/ETS/… site". It is
  deferred until [C] produces something worth explaining.

## Add-on: multi-locus fine-mapping Task

`MultiLocusSusieFinemapTask`. Optional, and needed only for the exploratory tier. Given summary
statistics and a p threshold, it fine-maps every locus passing the threshold inside one Task and
writes the [A0] table.

### Why a single Task

The build graph is fixed before any Task runs. The number of loci above a threshold is only known
after the GWAS is read, so it cannot become one Task per locus. The alternative was a script that
writes a committed loci manifest, which an asset generator then turns into per-locus Tasks (the PPP
manifest pattern):

| | One `MultiLocusSusieFinemapTask` (chosen) | Committed loci manifest → per-locus Tasks |
|---|---|---|
| Caching | Coarse: changing the threshold or any locus reruns all of them | Per locus |
| LD matrices | Downloaded inside the Task, with no reuse across runs | Existing per-interval download Tasks, cached |
| Workflow | Fully declarative: change the threshold and rebuild | Manual "regenerate manifest" step |
| Fit for exploration | Good | Clunky |

The genome-wide loci keep their per-locus Tasks, which the docs depend on.

### Behaviour

Parameters:

- b37 sumstats Task and pipe;
- `p_threshold`, which also goes into the asset id, e.g. `..._multi_locus_finemap_p1e-6`;
- `half_window_bp`;
- effective sample size;
- palindrome strategy;
- `max_loci`, a safety cap that fails fast if exceeded, so a wrongly set threshold can't start hundreds
  of LD downloads;
- the excluded intervals (default: extended MHC);
- optionally, genome-wide `locus_id`s to skip or tag.

`execute()` reads as:

1. **Detect loci.** Reuse `trait_loci.py`: greedy distance clumping at `p_threshold`, merge
   overlapping windows, and mark MHC-overlapping loci `excluded_mhc`. It needs no LD. That module
   currently serves GRCh38 coloc windows, but this Task runs in b37. So the excluded intervals must
   be passed explicitly as `EXTENDED_MHC_START_BUILD_37` / `EXTENDED_MHC_END_BUILD_37`
   (`constants/genomic_coordinate_constants.py`), never left to a GRCh38 default.
2. **Fit each locus to an LD block.** Use `get_optimal_ukbb_ld_interval`, clipping the window to the
   block (the existing generator asserts the window lies inside the block). A locus that cannot fit
   gets the status `no_ld_block`.
3. **Fine-map each locus in turn.** Fetch the Broad LD labels and matrix with the same download code
   the per-interval Tasks use, called as a function. Run the SuSiE core, then delete the LD files
   before the next locus. Run loci sequentially: rpy2 is single-threaded and LD matrices are large,
   so this keeps peak memory at one locus's worth, well inside the 16 GB budget.
4. **Write outputs.** A per-locus subdirectory with the same files `SusieRFinemapTask` writes; the
   [A0] long table; and a loci table with one row per detected locus: `locus_id`, lead, window,
   lead −log10 p, status, number of credible sets, maximum purity. Status is one of `fine_mapped`,
   `no_credible_set`, `excluded_mhc`, `no_ld_block`, `failed_diagnostics`.

**Required refactor:** move the per-locus core of `SusieRFinemapTask` (diagnostics/kriging filtering,
the rpy2 SuSiE call, credible-set extraction, writing the output files) out into a free function
taking (GWAS frame, LD labels, LD matrix, parameters, output directory). `SusieRFinemapTask.execute`
and the new Task both call it, so the two paths cannot drift.

**Per-locus outcomes are data, not aborts.** A weak locus with no credible set is an expected result
at sub-genome-wide thresholds. Fail-fast still applies to malformed inputs, a missing LD download
after retries, and exceeding `max_loci`.

**Caching cost, accepted:** changing `p_threshold` or any parameter refits every locus and
re-downloads its LD. Keep the threshold in the asset id, so runs at different thresholds coexist in
the store.

### Statistical caveats specific to exploratory loci

- **Many loci will be false signals.** At p ≈ 1e-6, in a GWAS with few genome-wide hits, a real
  fraction of loci are noise. Winner's curse also inflates their effect estimates. AG2 cannot
  validate a locus: almost any 1 Mb window contains some variant with a predicted effect in some
  cell type, so a mechanism story is always available.
- **The background comparison in [C] is what makes these results interpretable.** Report
  exploratory results separately from the genome-wide tier, with the background enrichment column
  first. Do not mix the two tiers in ranked lists.
- **Credible sets will be diffuse or missing.** With |z| around 5, SuSiE often finds no credible set
  or large, low-purity ones. Then the α weighting spreads thin and calls become uninformative. The
  `min_purity` filter in [A] drops such sets, and the status table records why a locus produced
  nothing.
- **Cost grows with the number of loci.** The exploratory chain defaults to tier-1 conditions only.

## Positive controls (required before reading DecodeME output)

Run the same chain on loci where the AG2 paper reports an answer:

1. **IBD, 21q22** (Liu et al. 2023, already in the repo): expect rs2836882 to be the top-α variant
   called for ETS2, up-regulated, in monocytes/macrophages.
2. **Height, SCUBE3** (Yengo 2022): expect rs2038740 → SCUBE3 up in chondrocytes, not TCP11.

These double as the end-to-end check of the b37 → hg38 mapping and orientation. A sign error in [A]
would show up as a reversed ETS2 direction.

These traits are also a natural first use of `MultiLocusSusieFinemapTask`. Run it on IBD at
p ≤ 5e-8 with `max_loci` small, or restrict it to a chromosome, and check that the 21q22 locus
appears with the expected credible set. That exercises the add-on against a known answer before it
is pointed at sub-threshold DecodeME loci. If the add-on is not built, fine-map the two control
loci with the existing per-locus generator and feed them through [A0a].

## Testing

- Task-level unit tests with the fake scorer:
  - [A0a] concatenates two tiny synthetic SuSiE output directories into the contract, including a
    variant in no credible set and a variant in two sets;
  - [A] maps a small synthetic b37 table onto a synthetic hg38 table, including a palindrome that
    loses `sign_trusted`, and a locus with no qualifying credible set that passes through as a
    status row;
  - [B] checkpoint/resume (a fake that fails mid-run, then completes);
  - [C] the α-weighting and direction rule on a hand-computable example.
- Add-on: inject the LD source behind an ABC (production = Broad download; test = in-memory
  matrices). A unit test with two synthetic loci then checks that it writes the same per-locus
  output as the extracted SuSiE core, plus the right statuses (one `fine_mapped`, one
  `excluded_mhc`). Keep it about 1 s, using tiny loci. The rpy2 SuSiE call may need its own module
  if it is slow.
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
- **S7 – exploratory locus counts:** run `trait_loci.py` clumping on DecodeME at 5e-8, 1e-6 and 1e-5.
  Count loci, MHC exclusions and loci whose window cannot fit a Broad LD block. Also time one
  locus's LD download plus SuSiE fit. This sets the `max_loci` default and tells whether the add-on
  runs in minutes or hours.

## Open questions

- **Q1.** Should the multi-locus Task skip loci already fine-mapped in the genome-wide tier (no
  duplicate API calls), or refit and tag them (a useful consistency check between the two paths)?
  Leaning: refit and tag in the add-on, and deduplicate by `locus_id` before [B] so they are scored
  once.
- **Q2.** Should the exploratory chain support a second LD reference? Some sub-threshold loci may
  fall where the Broad blocks are a poor fit. Not in v1.

## Known caveats to carry into any write-up

- AG2 recovers a minority of causal variants at high precision. A null result at a locus is weak
  evidence of no regulatory mechanism.
- Disease and activated states are under-represented. Expression conditioning on stimulated-immune
  scRNA-seq is a possible follow-up, not part of v1.
- The chr6:26.2 Mb locus sits in the histone/BTN cluster next to the MHC. Its LD is complex, so treat
  its credible sets with extra caution. It lies **inside** the extended MHC as the repo defines it
  (b37 25,726,291–33,368,421), so the multi-locus Task's default exclusion would mark it
  `excluded_mhc`. It is covered by its hand-written genome-wide Task, which is one more reason to
  keep those Tasks.
- Exploratory loci carry all of the above plus a meaningful chance of being null signals (see the
  add-on caveats).
- Predictions are cis-only and correlational. They support hypotheses for experiments, not
  conclusions.
