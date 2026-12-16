# AlphaGenome 2 interpretation of DecodeME fine-mapped loci: design sketch

Status: **sketch, not an approved spec.** It expands item 1 of
`experiments/claude/alphagenome/2026-11-11-alphagenome-post-gwas-assessment.md`. Open questions and
the spikes that must run before a real spec are listed at the end.

## Goal

For each fine-mapped DecodeME credible set, use AlphaGenome 2 (AG2) to propose a mechanism:

> candidate causal variant(s) → target gene(s) → cell type(s) → direction (does higher expression of
> the gene raise or lower ME/CFS risk?)

The answer should carry the fine-mapping uncertainty and enough context for a reader to judge how
much weight each candidate mechanism bears. It is a **ranked list of hypotheses, not a test**: see
[Multiple comparisons](#multiple-comparisons-and-why-there-is-no-per-locus-test) for why no
per-locus p-value is reported. The output is a set of tables (and later figures) a human can turn
into a docs page. No text under `docs/` is written by this work.

There are two tiers of loci:

- **Genome-wide loci:** the six DecodeME loci that already have hand-written per-locus SuSiE Tasks.
  This is the core of the design.
- **Exploratory loci:** every locus passing a user-chosen, possibly sub-genome-wide p threshold. It
  needs no new Task per locus and comes from an optional multi-locus fine-mapping Task
  ([Add-on](#add-on-multi-locus-fine-mapping-task)).

Both tiers reach AG2 through one table interface, so AG2 never depends on how the loci were
fine-mapped.

Non-goals: genome-wide enrichment of the kind in item 2 of the assessment (scoring all variants to
partition heritability), changing SuSiE priors, and clinical interpretation of any kind. Defer
pooled enrichment and the multi-locus add-on until the pilot has been reviewed.

## Initial experiment

Can we recover a target gene when the variant posterior is diffuse? Use existing per-locus
Tasks and [A0a] through [C]. The deliverable is a short list of gene, condition and direction
hypotheses with the evidence for each, including loci where no candidate stands out. Five
nonempty loci give little information about trait-wide enrichment.

Use standard-filtered, palindromes-kept **uniform SuSiE, L=10** as the primary analysis.
Repeat the summaries with the existing external and internal PolyFun priors. Functional
annotations used by PolyFun may favour variants that AG2 also predicts to be regulatory.
Treat an increase in support under PolyFun as prior sensitivity, never independent replication.

### Starting point and run order

The entries below give **set size / percentage of mass in the top member / percentage in
the top five**, rounded from the standard L=10 `combined_cs.parquet` files behind the
[DecodeME analyses](../../../docs/Analysis/ME_CFS/DecodeME/Fine_Mapping/). Normalise alpha
within each reported set before mapping. These are planning figures, before any AG2 scoring.

| GRCh37 locus | Uniform | External PolyFun | Internal PolyFun |
|---|---:|---:|---:|
| chr15 54–55 Mb | 147 / 21 / 25 | 147 / 21 / 25 | 148 / 20 / 25 |
| chr1 173–174 Mb | 75 / 4 / 19 | 26 / 34 / 80 | 48 / 13 / 48 |
| chr17 50–51 Mb | 63 / 6 / 22 | 47 / 23 / 68 | 59 / 9 / 34 |
| chr20 47–48 Mb, L2 | 1 / 100 / 100 | 1 / 100 / 100 | 1 / 100 / 100 |
| chr20 47–48 Mb, L3 | 86 / 11 / 24 | 35 / 23 / 73 | 67 / 12 / 47 |
| chr6 97–99 Mb | 84 / 5 / 19 | none | none |
| chr6 26–27 Mb | none | none | none |

1. **Controls first.** Freeze the panel, thresholds, ranking rules and matching procedure.
   Include chondrocytes for the height control. Run the positive controls and resolution
   benchmark below before inspecting DecodeME. Investigate failures before interpreting hits.
2. **First three loci.** Score the union across priors in tier 1. On chr15 ask whether
   15:55158922 stands out functionally despite the long tail. On chr1 check whether the
   leading variants converge on one gene and repeat without indels. On chr17 compare CA10
   against all local genes, especially for 17:50291040, 17:50299079 and 17:50296459.
   Review both rankings below and record the evidence for and against each candidate.
3. **Remaining loci.** Run chr20 under both standard and strict filtering for every prior.
   Strict filtering yields one set of 58, 36 and 55 members respectively. Flag the loss of
   the 20:47743125 singleton and review association QC before interpreting any hit there.
   Include chr6 97–99 Mb as the diffuse uniform-only case. Record missing sets explicitly,
   including chr6 26–27 Mb, and skip scoring when all runs are empty.
4. **Review before expansion.** Compare recovery at DecodeME-like resolution with the
   original controls and inspect cross-prior stability, coverage, independent evidence
   where available and measured cost. Proceed to exploratory loci only if controls retain
   useful gene rankings and the pilot produces interpretable candidates worth following up.
   Otherwise report limitations and revisit coverage or scoring. A null result cannot
   exclude regulatory effects in unrepresented contexts.

## Inputs already in the repo

| What | Where |
|------|-------|
| DecodeME SuSiE runs, 6 loci, palindromes kept (the "with_palindromes" runs used in the docs) | `mecfs_bio/assets/gwas/me_cfs/decode_me/analysis/fine_mapping/with_palindromes/*.py`, built by `generate_assets_broad_ukbb_fine_map` (`mecfs_bio/asset_generator/fine_mapping_asset_generator.py`) |
| Per-run credible-set table: `combined_cs.parquet`. Columns: cs, alpha, mu, PIP, chrom/pos/EA/NEA (b37), rsID | `SusieRFinemapTask` (`mecfs_bio/build_system/task/r_tasks/susie_r_finemap_task.py`, `COMBINED_CS_FILENAME`) |
| Full per-variant PIP / alpha / mu, and purity | `pip.parquet`, `alpha.parquet`, `mu.parquet`, `purity.parquet` in the same output directory |
| Threshold-based locus detection: greedy distance clumping, window merging, MHC exclusion | `mecfs_bio/build_system/task/protein_coloc/trait_loci.py` |
| Broad UKBB LD block selection and download | `get_optimal_ukbb_ld_interval`, `get_ld_labels_and_matrix_task_for_genomic_interval_build_37` (`mecfs_bio/asset_generator/ukbb_broad_ld_matrix_generator.py`) |
| DecodeME b37 sumstats used for fine-mapping | `DECODE_ME_GWAS_1_37_ANNOVAR_DBSNP150_RSID_ASSIGNED.join_task` |
| Genome build and reference orientation of a GWAS table | `genome_build` and `HarmonizationInfo` on the GWAS metas (`build_system/meta/`) |
| Polars liftover | `liftover_variants` and the `hg19ToHg38` `ChainSegmentsTask` |
| hg38 genome-reference harmonization | `UCSC_HG38_INDEXED_FASTA`, an hg38 reference panel and the helpers in `genome_reference_harmonization_task.py` |
| Credential conventions | `gh_token_config.yaml` (gitignored YAML read by `tasks.py`); the AWS shared-credentials profile named in `S3Endpoint`; `synapseclient.login()` reading the Synapse config file. New API keys go through a `WF` credential store ([B]) |
| Injectable Task attributes with a production default | `index_fetcher: IndexFetcher = UrlIndexFetcher()` (`build_system/task/protein_coloc/csf_window_reader.py`) |
| Gene identifiers (Ensembl ↔ HGNC ↔ UniProt) | `mecfs_bio/assets/reference_data/hgnc/hgnc_complete_set.py`, `ensembl_biomart/gene_thesaurus.py` |
| Positive-control GWAS | IBD: `inflammatory_bowel_disease/liu_et_al_2023` (21q22 ETS2 example from the AG2 paper, Fig. 5a–b). Height: `height/yengo_2022` (SCUBE3 / rs2038740, Fig. 5l) |
| Retry loop | `mecfs_bio/util/retry/call_with_retries.py` |

AG2 needs **hg38**. Fine-mapping runs in whatever build its LD panel uses; today that is b37,
because of the Broad UKBB LD panel. The pipeline treats every trait the same way: it reads the
build of the fine-mapped table from its meta and brings the variants to hg38 from there. It never
depends on whether a trait was published in hg37 or hg38, or on a second, native-hg38 copy of the
summary statistics.

## Pipeline

```
 per-locus SusieRFinemapTasks (6, existing)      MultiLocusSusieFinemapTask (optional add-on)
            │                                                │
   [A0a] SusieRunsToFineMapTableTask              (writes the same table directly)
            │                                                │
            └──────────────► fine-map variant table ◄────────┘
                     (fine-mapping build from meta, keyed by locus_id; the contract below)
                                         │
[A] FineMapVariantsToHg38Task ─────────── optional chain, hg38 FASTA and reference panel
   │ hg38 variant table: locus_id, variant_id, chrom, pos38, ref, alt, cs, alpha, PIP,
   │                     beta_alt, sign_trusted, role (cs | background), locus_tier
   ▼
[B] AlphaGenome2ScoreVariantsTask ────── condition panel (assets constant), injected scorer, API key via wf.credential
   │ long table: variant_id × condition × scorer × track × gene → raw_score
   ▼
[C] AlphaGenomeCredibleSetSummaryTask
   │ per locus × CS × gene × condition: alpha-weighted effect, P(call), direction vs trait,
   │ local call-rate ratio; plus one pooled trait × condition enrichment (needs the panel, S5)
   ▼
[D] tables / figures (parquet for docs, locus heatmaps); optional [E] ISM attribution for top variants
```

There is one AG2 chain per **fine-map variant table**, not per locus. A new asset generator next to
`fine_mapping_asset_generator.py` takes a table-producing Task and returns the [A]→[D] chain. The
genome-wide and exploratory tiers are two calls to that generator, on two tables. Adding an
exploratory locus therefore never needs a new Task object.

### [A0] The fine-map variant table: the contract

This is the only thing [A] consumes. It is a long parquet in the **fine-mapping build**, with one
row per (locus, run, variant, credible-set membership). Its meta records that build and the
`HarmonizationInfo` of the GWAS fed to SuSiE, copied by the producer from the input GWAS meta, so
that NEA is known to be the REF of that build. [A] asserts both are present.

| Column | Meaning |
|--------|---------|
| `locus_id` | Stable locus label, e.g. `chr1_174128548` (chrom + lead position). Use `LOCUS_ID_COL` from `constants/protein_coloc_constants.py` |
| `run_id` | Stable key encoding prior, filtering and L. Carry through membership, status and summary tables |
| `locus_tier` | `Literal["genome_wide", "exploratory"]` |
| chrom, pos, EA, NEA, rsID | gwaslab column constants, in the fine-mapping build, as fed to SuSiE |
| `beta` | Marginal effect of EA on the trait, as fed to SuSiE |
| `sign_trusted` | Whether the input harmonization fixed this variant's strand. False for palindromic SNVs the harmonizer kept but could not resolve (spike S8) |
| `pip` | SuSiE PIP |
| `cs` | Credible-set label (`L1`, …), **null** for variants in no credible set |
| `alpha` | Per-set posterior α_lv for that set, null when `cs` is null |
| `cs_purity` | Min absolute correlation of the set (from `purity.parquet`), null when `cs` is null |
| `eaf` | Effect-allele frequency as fed to SuSiE. [A] uses it to match the local background on frequency |

Every variant that entered SuSiE at the locus appears at least once: a single `cs = null` row if
it is in no set. A variant in two overlapping sets gets one row per set. Including the non-member
variants is what lets [A] draw the low-PIP background without reaching back into SuSiE's output
directory.

Producers:

- **[A0a] `SusieRunsToFineMapTableTask`**, the adapter for the existing per-locus runs. It takes a
  mapping `(locus_id, run_id) → SusieRFinemapTask` and reads `pip.parquet`, `alpha.parquet`, `purity.parquet`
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
  - preserve each run's memberships and weights separately. Score each unique hg38
    (chrom, pos, REF, ALT) once per condition and scorer configuration, then join back.
    For shared background use only variants present with null cs and PIP below 0.01 in
    every compared run. Fix the matching anchor to the primary lead across runs.
  - plus a locus **background**: `n_background` variants (default 50) drawn from the rows with a
    null `cs` and PIP < 0.01, matched in coarse bins of `eaf` and of distance to the lead, with a
    seed derived from `locus_id`. It needs only the contract columns, no LD matrix. The background
    gives [C] the local call rate: a descriptive figure for how often AG2 calls any nearby variant
    for the same gene and cell type.

  A locus with no qualifying credible set passes through with zero rows and a status entry, not an
  error.
- **Liftover and genome-reference harmonization.** [A] depends on the fine-map table,
  the hg38 indexed FASTA, an hg38 reference panel and a chain when the source build differs.
  Validate the FASTA and panel builds with `resolve_harmonized_build` and require hg38.
  Select the panel frequency column with `resolve_panel_af_col` for the configured ancestry.
  Include the panel, ancestry and harmonization options in the Task configuration and cache identity.

  1. **Prepare unique variants.** Within each source GWAS, collapse repeated source
     (CHR, POS, EA, NEA) keys across sets and runs after checking that beta and EAF agree.
     Keep a stable source ID with an unchanged flip rule. Store memberships, posterior weights,
     role and input sign trust separately for the join back. Use standard GWAS column names
     for the alleles, beta and EAF so the harmonizer applies its usual flip rules.
  2. **Lift coordinates and alleles.** For other builds call `liftover_variants` from
     `liftover/liftover_variants.py` with the appropriate `ChainSegmentsTask` output and
     `keep_failed=True` in `LiftoverOptions`. It handles reverse-strand chain blocks.
     Pass only mapped rows to harmonization. Native hg38 rows skip this step alone.
  3. **Harmonize against hg38.** Follow the standard `GenomeReferenceHarmonizationTask`
     flow in `genome_reference_harmonization/genome_reference_harmonization_task.py`.
     Use `resolve_column_rules`, `count_trust_evidence_genome_wide` and `decide_trust` on
     the unique input for each GWAS. Pass the resulting trust decision, FASTA, rules and
     options in `ChromosomeContext` to `resolve_chromosome_rows` with the hg38 `PanelTable`.
     Let the usual strand inference and panel rules handle palindromes and ambiguous indels,
     even for previously harmonized inputs. A small subset may have too little evidence for
     trust. Keep the standard thresholds and record the decision and counts.
  4. **Validate and restore memberships.** Inspect `DROP_REASON_COL` and apply the Task's
     collision check to retained, oriented keys before joining back by source ID. Check that
     the full oriented NEA matches the hg38 FASTA using `reference_matches`. An anchored
     indel can match the reference over both allele lengths. Use the harmonizer's resolution
     in that case. Set `ref = NEA`, `alt = EA` and take `beta_alt` directly from the harmonized
     beta. The harmonizer has already flipped beta and EAF on allele swaps. Preserve alpha
     and PIP unchanged. Require trusted direction at both stages. If either stage leaves
     strand unresolved for a retained row, keep magnitude scores and set `sign_trusted=false`
     and `beta_alt=null`.
  5. **Record the output contract.** Set `genome_build` to hg38 and populate `HarmonizationInfo`
     with the hg38 build and the emitted `ref` and `pos38` column names.

  Report failures by source ID, stage and reason, including failed lifts, harmonizer drops,
  destination collisions and FASTA mismatches. Fail if any affected variant belongs to a
  qualifying credible set in any run. Drop background-only failures with counts per reason.
  Return a status entry for an empty locus. The positive controls exercise the complete
  chain, including orientation and direction.

  Rejected alternatives:
  - *Joining against a native hg38 copy of the summary statistics* (the earlier sketch). It gave an
    independent check of the lift, but only for traits published in hg38. It made [A] behave
    differently per trait and needed a second sumstats Task per trait.
  - *Joining on rsID.* dbSNP releases differ between builds, so merged rsIDs would silently drop.
- **Indels.** AG2 scores indels through the API; only the precomputed panel is SNV-only. Keep them,
  but [C] flags them, because the call thresholds were calibrated on SNVs.

### [B] AlphaGenome2ScoreVariantsTask

Wraps the AG2 API. Facts below were checked on 2026-12-13 against the client source on `main`
(`src/alphagenome/models/v2/variant_scorers.py`, `dna_client.py`) and its
`docs/source/variant_scoring.md`; confirm the installed version in spike S1.

- Client: `alphagenome.models.v2.dna_client.create(api_key)`. Variants are
  `alphagenome.data.genome.Variant(chromosome, position, reference_bases, alternate_bases)`, scored
  on `variant.reference_interval.resize(dna_client.SEQUENCE_LENGTH_1MB)`.
- `score_variant(interval, variant, condition, variant_scorers)` takes one condition per call and
  returns one `AnnData` per scorer. `variant_scorers.tidy_scores` flattens them into a long pandas
  frame with a `raw_score` column; convert it to polars at the boundary.
- Conditions are ontology CURIE strings such as `UBERON:0000178_CL:0001054`. `supported_conditions()`
  lists them with their observed / imputed status.
- No published rate limits ("vary with demand"). Terms: non-commercial only, and outputs may not be
  used to train other models.

#### What a scorer is

The model itself does not output a variant effect. For one sequence and one condition it outputs
predicted *tracks*: for example per-base chromatin accessibility along the whole 1 Mb window, or a
predicted expression level for every gene in it, each in several output channels. A **variant
scorer** is the rule that turns the pair of REF and ALT predictions into a few numbers per variant.
Each scorer fixes three things:

1. **Which output** it reads (gene expression, accessibility, splicing, …).
2. **A spatial mask**: which positions count. Either a window centred on the variant (501 bp for
   bulk ATAC, 1201 bp for single-cell ATAC) or a gene annotation (the gene's exons, or the gene as a
   whole for the single-cell expression heads).
3. **An aggregation and comparison**: for example, sum the signal over the mask, take log2(x + 1),
   then subtract REF from ALT (`DIFF_LOG2_SUM`).

The result is one `raw_score` per (variant, scorer, output channel), and per gene for gene-masked
scorers. A scorer is a summary rule, not a model: changing it changes what question is asked of the
same predictions.

The client ships `RECOMMENDED_VARIANT_SCORERS`, 23 preconfigured scorers. `score_variant` runs all
the ones valid for the request if none are passed. We pass an explicit list instead, so the output
is stable if the recommended set changes:

| Scorer key | Class and settings | What `raw_score` means |
|---|---|---|
| `SC_GENE_EXPRESSION` | `GeneMaskLFCScorer`, `DIFF_SUM` | ln fold change of predicted gene expression, ALT vs REF: ln(ŷ_ALT + 0.001) − ln(ŷ_REF + 0.001) |
| `SC_GENE_EXPRESSION_ACTIVE` | `GeneMaskActiveScorer` | Predicted baseline expression of the gene, ln(CPM + 0.001), for the more expressed allele. Used for the expression filter in [C] |
| `SC_ATAC` | `CenterMaskScorer`, 1201 bp, `DIFF_LOG2_SUM` | log2 fold change of predicted single-cell accessibility around the variant |

This corrects the earlier sketch, which named `SC_GENE_EXPRESSION_DENOISED` and bulk `ATAC`:
- The client accepts `SC_GENE_EXPRESSION_DENOISED` only with expression conditioning (a
  user-supplied scRNA-seq profile), not with a reference condition. It belongs to the
  expression-conditioning follow-up, not v1.
- `SC_ATAC` is the single-cell accessibility head, so it matches the cell-type conditions.

The client docs say the v2 raw scores are uncalibrated. The earlier sketch's `quantile_score`
column is dropped; `tidy_scores` adds it only "when applicable".

#### Design

- **Interface for injection.** Define an ABC `VariantEffectScorer`, with method
  `score(variants, conditions, api_key: Secret) -> pl.DataFrame`, in an AlphaGenome module under
  `build_system/task/` (next to the Task, not in `build_system/wf/`). The Task holds it as an
  attribute with the production default:

  ```python
  scorer: VariantEffectScorer = AlphaGenome2ApiScorer()
  ```

  This is the pattern of `index_fetcher: IndexFetcher = UrlIndexFetcher()` in
  `csf_window_reader.py` and `range_source_factory` in `decode_window_reader.py`. The scorer holds
  no state and no secret; the key arrives as an argument to `score()` at execute time (see
  Credentials). Unit tests construct the Task with a deterministic fake that ignores the key. No
  monkeypatching.

  Rejected alternative: adding the scorer to `WF` as a capability. `WF` wraps generic access to
  the outside world (URL downloads, S3, Synapse) that many Tasks share. Variant scoring is specific
  to AlphaGenome Tasks, and putting such things on `WF` would turn it into a god object that every
  domain extends.
- **Credentials.** A Task touches the outside world only through `WF`, and reading a secret is
  outside-world access. So the key comes from a new, generic `WF` capability, and the Task hands it
  to its own scorer:

  ```python
  api_key = wf.credential("ALPHAGENOME_API_KEY")
  scores = self.scorer.score(variants, conditions, api_key=api_key)
  ```

  The pieces, in their layers:
  - **`CredentialName`** (`constants`): a `Literal` alias of the known secret names, starting with
    `"ALPHAGENOME_API_KEY"`. The type checker rejects an unknown name before anything runs.
  - **`Secret`** (`build_system/wf/`): a `@frozen` wrapper around the string whose `repr` and
    `str` are masked, with `reveal()` to get the value. Only the production scorer calls
    `reveal()`, when it builds the client. A stray log line or exception message therefore cannot
    print the key.
  - **`CredentialStore`** (`build_system/wf/`): an ABC with `get(name: CredentialName) -> Secret`.
    - `YamlFileCredentialStore(path)` reads a YAML file of `NAME: value` entries. It reads the file
      lazily, on the first request, so runs that never ask for a credential need no file. A missing
      file or entry fails with a message naming the file and the entry to add.
    - `InMemoryCredentialStore` holds a fixed mapping, for tests.
  - **`WF.credential(name) -> Secret`**: delegates to the store. The store is a `make_wf`
    parameter like `s3_access`; the default is a store that fails on any request with a message
    saying no credentials file is configured.
  - **The file's location** is a runner setting, because the runner builds `WF`. Its default, a
    gitignored `credentials.yaml` at the repo root, is defined in
    `mecfs_bio/analysis/runner/default_runner.py`, overridable by a `credentials_path` key in
    `default_runner_config.yaml`. The runner passes a `YamlFileCredentialStore` for it to
    `make_wf`. Add `credentials.yaml` to `.gitignore`. Neither the Task nor the assets layer knows
    where the file is.

  Why one named secret, not a dict of all credentials: each Task sees only the secret it asks for,
  and a wrong name is a type error rather than a `KeyError` deep inside a run.

  The key never enters a Task field, the asset, the meta, the sidecar or a log line. Credentials are
  not part of the build trace, so rotating a key does not invalidate any asset.

  Scope: the store is for new API keys, starting with this one. Synapse and AWS credentials stay as
  they are, read by their own client libraries inside their own `WF` capabilities, and the GitHub
  token stays in `tasks.py`.

  Rejected alternative: the production scorer reading `~/.alphagenome_config.yaml` itself. It
  works, but it makes a Task read a file outside the build system's view, which breaks the rule
  that external access goes through `WF`.
- **Condition panel.** A typed constant in `assets`: a tuple of attrs objects,
  `AlphaGenomeCondition(curie: str, label: str, lineage: ConditionLineage)`. `ConditionLineage` is
  a `Literal` alias in `constants` (for example `"immune"`, `"brain"`, `"muscle"`, …), so [B] and
  [C] type against the same vocabulary. `__attrs_post_init__` asserts the CURIE has the
  `UBERON:…_CL:…` shape. A tuple, rather than a list, keeps the constant immutable.
  - *Tier 1, ~30 conditions:* blood immune subsets (CD14/CD16 monocytes, naive/memory CD4, Treg,
    CD8, MAIT, NK, B, pDC, cDC); brain (microglia, astrocytes, oligodendrocytes, excitatory and
    inhibitory neurons, hypothalamic neurons if present); skeletal muscle; vascular endothelium;
    fibroblasts; adipocytes; hepatocytes; gut epithelium and gut macrophages. Scored for every
    credible-set and background variant.
  - *Tier 2, all supported conditions (~500):* scored only for the lead variant per credible set
    and variants with alpha ≥ 0.1, for an unbiased cell-type scan.

  Which tiers run is a parameter of [B]. The pilot uses tier 1 only. After the pilot the genome-wide chain runs tiers 1 + 2 and the
  exploratory chain runs tier 1 only.

  Add a small Task that snapshots `supported_conditions()` to parquet. That gives labels and
  ontology lineage, and an assertion that every panel CURIE is supported.
- **Budget.** Calls ≈ variants × conditions; one call returns every gene and scorer for one
  variant in one condition. The primary pilot has 456 membership
  rows before deduplication. With 50 background variants per nonempty locus and 30 conditions
  this gives (456 + 250) × 30 = 21,180 calls before deduplication, other runs, controls and
  larger matched pools. Price the actual union after [A] before submitting requests. Exploratory loci add
  about 2.7k tier-1 calls each. If this is too slow (spike S2), cut background to tier-1
  immune+brain, or take some scores from the precomputed GWAS panel instead of the API.
  The panel is a weak substitute, for these reasons:
  - **It is effect-filtered.** The download holds only (variant, gene, condition) rows whose
    predicted effect passed a size cutoff. When a row is missing, the effect was not zero; it was
    computed and then discarded for being small. Its value and sign are lost.
  - **A missing row has two causes.** Either the variant was scored and filtered out, or it was
    never scored: the panel covers only SNVs with gnomAD AF between 0.05 and 0.95, Open Targets
    SuSiE credible-set SNVs, and TraitGym. Rare variants, indels and most DecodeME-specific
    credible-set members fall in the second group. So before reading "missing" as "small", check
    that the variant is in the panel's variant set.
  - **What it can and cannot supply.** For a variant known to be in the panel, a missing row means
    "below the release cutoff". If that cutoff is at least as loose as [C]'s call thresholds, the
    panel gives the call indicator, which is enough for background call rates. It cannot give the
    expected effect $E_l[\Delta_{gc}]$, which needs every score, small ones included, and it has
    no per-channel values. Spike S5 finds the release cutoff.
  - **It may be a different model.** The panel was made with the paper's distilled model; the API
    model can change server-side. Mixing the two in one comparison needs the agreement check in S5.

  So the panel can stand in only for background variants and only for call rates. Credible-set
  members are always scored through the API. The same limits are what confine [C]'s pooled
  trait-level enrichment to a call-rate comparison: the matched genome-wide rates can only ever be
  rates of calls, never mean effects.
- **Resilience.** Use `call_with_retries` with an explicit `retry_on` tuple of the client's
  transient gRPC errors (UNAVAILABLE, RESOURCE_EXHAUSTED, DEADLINE_EXCEEDED). An API job can run for
  hours and the build system writes the asset only on completion. So checkpoint finished
  (variant, condition) batches to the Task's scratch directory and skip them on restart. This
  matters more for the exploratory chain, which is one Task over many loci.
- **Output.** A long parquet of variant_id, condition, scorer, output channel (track name and
  strand), gene_id (Ensembl), gene_name and raw_score. Keep every channel; [C] chooses among them.
  Add a sidecar JSON with the client
  version, scorer names, date and panel hash. **The model behind the API can change server-side**,
  so outputs are not bit-reproducible. The build cache won't notice (task code and remote state
  aren't in the trace), so the sidecar is the provenance record. Join genes by Ensembl ID, never by
  symbol.

### [C] AlphaGenomeCredibleSetSummaryTask

Turns per-variant scores into per–credible-set mechanism hypotheses. It answers, for each credible
set: if the causal variant is one of these, which gene does AG2 say it changes, in which cell type,
and in which direction? Its output is a **ranked list of candidate mechanisms**, each with the
information a reader needs to judge how much to trust it. It is prioritisation, not discovery, and
it reports no per-locus p-value.

The AG2 paper has no per-locus test to copy. Its GWAS statistics all pool credible sets across many
loci: a one-sided Fisher test per trait and condition against genome-wide common variants, call
rates per PIP bin relative to PIP ≤ 0.01, and block-bootstrap intervals. Its locus examples (ETS2,
SCUBE3) are qualitative. The one inferential statistic here follows the paper and pools across
loci ([Trait-level enrichment](#trait-level-enrichment-pooled-across-loci)); everything reported per
locus is descriptive.

#### Symbols

Indices:

- $l$: a SuSiE credible set (one "single effect") at a locus.
- $v$: a variant.
- $g$: a gene within the 1 Mb window around $v$ (protein-coding, GENCODE, Ensembl ID).
- $c$: a condition (cell type) in the panel.
- $j$: an output channel of the single-cell expression head (assay chemistry, suspension type,
  strand; only channels on $g$'s strand are used).

Sets:

- $S_l$: the scored members of credible set $l$ (after the `min_purity` filter in [A]).
- $B$: the background variants scored at the same locus (PIP < 0.01, in no credible set, drawn by
  [A]).

Quantities from SuSiE and the GWAS:

- $\alpha_{lv}$: SuSiE's posterior probability that $v$ is the causal variant of single effect
  $l$. Over all variants at the locus, $\sum_v \alpha_{lv} = 1$.
- $\tilde\alpha_{lv}$: $\alpha_{lv}$ renormalised over the scored members,
  $\tilde\alpha_{lv} = \alpha_{lv} / \sum_{u \in S_l} \alpha_{lu}$. The dropped mass
  $1 - \sum_{u \in S_l} \alpha_{lu}$ is reported alongside (at most 0.05 for an intact 95%
  credible set, potentially more if members failed to map).
- $\beta^{\mathrm{alt}}_v$: the marginal GWAS effect of the ALT allele of $v$ on the trait (log
  odds ratio for ME/CFS), from [A]; null when `sign_trusted` is false.

Quantities from AG2 ([B]):

- $s_{vgcj}$: the `SC_GENE_EXPRESSION` raw score, the natural-log fold change of $g$'s predicted
  expression in condition $c$ and channel $j$, ALT vs REF. Positive means ALT raises expression.
- $a_{vgcj}$: the `SC_GENE_EXPRESSION_ACTIVE` raw score, the predicted baseline expression of $g$,
  $\ln(\mathrm{CPM} + 0.001)$, for the more expressed allele.
- $\tau_s$, $\tau_a$: the two call thresholds, on effect size and on baseline expression (below).
- $J_{vgc} = \{ j : a_{vgcj} > \tau_a \}$: the strand-compatible channels in which $g$ is
  expressed enough to score.

#### Terms

- **Call.** AG2 *calls* the triple $(v, g, c)$ when at least one channel shows an effect large
  enough on a gene expressed enough to matter:

  $$
  \mathrm{call}_{vgc} = \mathbb{1}\left[\, \exists\, j:\ |s_{vgcj}| > \tau_s \ \text{and}\ a_{vgcj} > \tau_a \,\right]
  $$

- **Selected channel and score**, used for calls and direction. Among channels that pass both
  thresholds, keep the one with the largest $|s_{vgcj}|$, as the AG2 paper does; call its score
  $s_{vgc}$, defined only when $\mathrm{call}_{vgc} = 1$. The chosen channel and its
  `imputation_mode` are kept as columns, so a reader can see which assay the call rests on.
- **Channel-mean score**, used for the expected effect. The mean over expressed channels, 0 when
  none is expressed:

  $$
  \bar s_{vgc} = \frac{1}{|J_{vgc}|} \sum_{j \in J_{vgc}} s_{vgcj}
  $$

  Taking the largest of several channels biases a score away from zero (the channel that wins is
  partly the one whose prediction error pushed it furthest). The mean has no such selection. The
  paper averages over channels the same way in its HK1 analysis. Calls keep the maximum, because
  the thresholds were calibrated with it.
- **Channel sign agreement** of a called triple: the fraction of passing channels whose score has
  the same sign as the selected one,

  $$
  q_{vgc} = \frac{\left|\{ j : |s_{vgcj}| > \tau_s,\ a_{vgcj} > \tau_a,\
  \operatorname{sign}(s_{vgcj}) = \operatorname{sign}(s_{vgc}) \}\right|}
  {\left|\{ j : |s_{vgcj}| > \tau_s,\ a_{vgcj} > \tau_a \}\right|}
  $$

  A value below 1 means the channels disagree on direction and the maximum hid it.
- **Expected effect** of credible set $l$ on $(g, c)$: the predicted effect of the causal variant,
  averaged over SuSiE's uncertainty about which member it is. It uses no thresholds and no
  maximum over channels.

  $$
  E_l[\Delta_{gc}] = \sum_{v \in S_l} \tilde\alpha_{lv}\, \bar s_{vgc}
  $$

- **Call probability**: the posterior probability that the causal variant of $l$ is one AG2 calls
  for $(g, c)$.

  $$
  P_l(\mathrm{call}_{gc}) = \sum_{v \in S_l} \tilde\alpha_{lv}\, \mathrm{call}_{vgc}
  $$

- **Call rate** of a group of variants for $(g, c)$: the fraction of the group that AG2 calls. For
  a credible set the α-weighted fraction is $P_l(\mathrm{call}_{gc})$. For the background it is the
  plain fraction:

  $$
  r_B(g, c) = \frac{k_B(g, c)}{|B|}, \qquad k_B(g, c) = \sum_{v \in B} \mathrm{call}_{vgc}
  $$

- **Local call-rate ratio**: how much more often the credible set is called than its low-PIP
  neighbours. A pseudocount keeps it finite when no background variant is called:

  $$
  \mathrm{enr}_l(g, c) = \frac{P_l(\mathrm{call}_{gc})}{(k_B(g, c) + 0.5) / (|B| + 1)}
  $$

  It is reported as a **descriptive figure, with no p-value attached**. A ratio near 1 says AG2
  calls the whole neighbourhood for $(g, c)$, so the call carries little information specific to
  this credible set. It does *not* say the set acts through some other gene: a gene whose promoter
  sits in the window may well be the true target of the causal variant and of its neighbours alike.
  Read a high ratio as "specific to these variants" and a low one as "not specific", never as
  evidence for or against $g$ being the target. No test is computed from it, both because of that
  ambiguity and because credible-set members are in strong LD and so are not independent draws.
- **Direction of effect.** For a member $v$ with `sign_trusted`:

  $$
  d_{vgc} = \operatorname{sign}(\beta^{\mathrm{alt}}_v) \cdot \operatorname{sign}(s_{vgc})
  $$

  $d = +1$ means that if $v$ is causal, higher expression of $g$ in $c$ goes with higher risk; $-1$
  means lower. Each variant uses its own β and its own score. This matters because members are in
  LD with each other in either phase: the ALT of one member may travel with the REF of another, so
  their β signs can differ even though they tag the same signal. Under the hypothesis "$v$ is
  causal", $v$'s own marginal β estimates the causal effect.
- **Direction agreement** of set $l$: the α-weighted mean direction over called, trusted members,

  $$
  D_l(g, c) = \frac{\sum_{v \in C_l} \tilde\alpha_{lv}\, d_{vgc}}{\sum_{v \in C_l} \tilde\alpha_{lv}},
  \qquad C_l = \{ v \in S_l : \mathrm{call}_{vgc} = 1,\ \texttt{sign\_trusted}_v \}
  $$

  It lies in $[-1, 1]$; null when $C_l$ is empty. Values near ±1 mean the plausible causal
  variants agree; values near 0 flag a set whose top variants disagree.

#### Two complementary rankings

Publish both views side by side for each run and set. Use the same complete tier-1 panel
for comparisons. Keep any selective tier-2 follow-up separate.

- **Distributed evidence.** Rank gene–condition pairs by call probability, breaking ties by
  absolute expected effect. Show the continuous effect even when no variant passes. Report
  the number of distinct called variants, their IDs and weights, the largest contributor's
  fraction of called mass and how many have trusted directions. Agreement from one signed
  variant says nothing about convergence.
- **Single-variant evidence.** Independently rank pairs by the largest absolute selected
  score among called members. Leave the peak null if none qualify. Show the winning allele,
  signed score, direction if trusted, original and normalised alpha, PIP, channel metadata,
  indel flag and matched percentile. This view can surface a large effect carried by one
  member of a diffuse set. Neither rank estimates gene causality.

For the percentile, enlarge [A]'s local pool beyond 50 as needed. Draw 1,000 seeded sets
from scored background, without replacement within each draw, matching the scored set's
size, frequency and distance bins and SNV/indel composition. Reuse scores across draws.
For each pair repeat the same channel and variant selection with comparable gene coverage,
using zero for a fully observed draw with no calls. Report the percentage of draw maxima
strictly below the observed peak. For the overall winner also compare with the maximum
over the full gene and condition search in each draw. Record seed, pool size, distinct draws
and matching failures. If the pool or API budget cannot support varied matched sets, leave
the percentile null and explain why. Effect-filtered panel data cannot supply these maxima.
LD and regulatory context can differ between sets, so these are descriptive comparisons.

Compare runs by locus, stable gene ID and condition. Show set overlap by harmonised allele,
ranks, support, contributing variants and direction side by side. Flag changed drivers,
direction reversals, missing sets and split or merged signals. Never equate component
numbers across fits or assign zero support to an absent fit. Report top-five mass and the
minimum number of members carrying half the mass before and after mapping.

#### Multiple comparisons, and why there is no per-locus test

Each credible set is compared over many (g, c) pairs: about 20 genes × 30 tier-1 conditions, or
several thousand pairs in tier 2. Ranking pairs and reading the top one guarantees an
impressive-looking pair. The honest response is to say so, not to compute a per-locus p-value, for
two reasons.

- **There is no sampling noise for a per-locus test to measure.** AG2 is deterministic: a variant
  always gets the same score. The uncertainty in the question "does this set act through $g$ in
  $c$?" is of two kinds: which member is causal, which the $\tilde\alpha$ weighting already carries;
  and whether AG2's prediction is right, which is model error. A permutation or matched-variant
  null measures neither. It measures whether the prediction is *unusual*, and unusual is not true.
- **An unusual-ness test answers the wrong question.** The two nulls an earlier version of this
  design proposed fail in the same way, from opposite directions:
  - A *local* null (credible set versus other variants at the same locus) cannot be rejected when
    most variants at the locus are called for $g$ — which is exactly what happens when $g$ is a
    strongly regulated gene whose promoter sits in the window, the case where $g$ is most likely to
    be the real target. Failing to reject says nothing about whether the set acts through $g$.
  - A *per-locus genome-wide* null (credible set versus matched variants elsewhere) cannot be
    rejected when variants generally affect the genes near them, which they do. Again it says
    nothing about $g$.

  Each tests a property of the neighbourhood, not of the hypothesis. The machinery they needed, an
  LD-clustered background drawn by the [A0] producers and max-T adjusted pair p-values, is removed
  with them. The descriptive percentiles above reuse [A]'s scored local pool.

So [C] reports, instead of a p-value:

- **the number of (g, c) pairs examined**, on every ranked table, so a reader can discount the top
  one appropriately;
- **how concentrated the credible set is**: $|S_l|$, the top member's $\tilde\alpha$, the dropped
  α mass and `cs_purity`. Distinguish a lone low-weight hit from convergence on one gene;
- **whether the selected channel was observed or imputed** for that condition
  (`imputation_mode`), and the channel sign agreement $q_{vgc}$;
- **the local call-rate ratio** $\mathrm{enr}_l(g, c)$, read as specificity only, with the caveat
  above;
- **AG2's own published accuracy** on fine-mapped eQTLs, in the write-up, as context only. It does not
  estimate the probability of a correct DecodeME gene assignment;
- **agreement with independent evidence**, which is the only thing here that can corroborate a
  specific gene: pQTL/eQTL colocalisation (PP4), MR direction, and POPs or MAGMA gene ranks (see
  Cross-reference).

The maximum over channels inside a call adds a smaller selection effect. The paper's thresholds were
calibrated with that maximum, so it is priced into $\tau_s$ and $\tau_a$, and it applies equally to
background variants; $E_l[\Delta_{gc}]$ avoids it by averaging over channels.

#### Trait-level enrichment, pooled across loci

Skip this analysis in the pilot. In a larger analysis use one prespecified fit per locus,
keeping sensitivity runs separate and resampling whole loci.

One inferential statistic survives, and only because pooling changes what it asks. Across all of a
trait's credible sets: **are this trait's fine-mapped variants called in condition $c$ more often
than matched variants genome-wide?**

This is a question about the trait, not about any gene. A gene that happens to sit beside one locus
cannot produce the answer, because the statistic never fixes a gene: it asks only whether the
causal variant is called for *some* gene. It is the paper's own cell-type test, and it is what
"which biological systems does this trait act through?" translates into.

- Statistic, per (set, condition): the α-weighted probability that the causal variant is called for
  any gene in $c$,

  $$
  P_l(\mathrm{call}_{\cdot c}) = \sum_{v \in S_l} \tilde\alpha_{lv}\, \max_g \mathrm{call}_{vgc}
  $$

  Pool over the trait's credible sets: the observed total is $\sum_l P_l(\mathrm{call}_{\cdot c})$
  out of $L$ sets.
- Matched expectation: for each member $v$, the call rate in $c$ among precomputed-panel variants on
  other chromosomes in the same bins of
  - distance to the nearest protein-coding TSS,
  - gnomAD allele frequency,
  - **number of protein-coding genes in the scored window** (±524 kb). A variant is called for "any
    gene" more readily when more genes are in reach, so without this bin the statistic partly
    measures gene density. The count comes from the same GENCODE annotation for panel and credible-set
    variants alike. Matching on genes *expressed* above $\tau_a$ in $c$ would be better, but needs
    the panel's REF predictions, which the effect-filtered release does not carry.

  The expected total is the α-weighted sum of these rates. Report the ratio, and a Poisson-binomial
  or block-bootstrap interval over loci (the paper block-bootstraps; with few loci the interval will
  be wide).
- A new Task, `AlphaGenomePanelCallRateTask`, turns the panel into a table of call rates per
  condition × distance bin × frequency bin × gene-count bin, so [C] reads a small table rather than
  the panel.
- **Power.** With six genome-wide loci this will have almost none; it is reported with its interval
  and not read as a test. The exploratory tier supplies more sets but noisier ones. Pooling the two
  tiers is a decision for whoever runs it (Q4), not a default.
- Depends on spike S5: the panel's release cutoff must be at least as loose as $\tau_s, \tau_a$,
  and panel and API calls must agree on overlapping variants. If either fails, this statistic is
  dropped rather than computed from API calls, which would cost tens of thousands of calls per
  condition.
- Matching works only because the comparison is per condition and not per gene. AG2 scores a variant
  from 1 Mb of sequence centred on it and returns values only for genes annotated inside that
  window, so no score for a fixed gene exists for variants elsewhere in the genome. A gene-specific
  genome-wide comparison is therefore impossible to construct, whatever null one would want.

#### The two thresholds

Defaults: $\tau_s = 0.1$ and $\tau_a = 1.25$. These are the AG2 paper's call rule, $|\mathrm{LFC}| >
0.1$ and $\log(\mathrm{CPM} + 1) > 1.5$; the client docs give 1.25 as the same expression cutoff
on the API's $\ln(\mathrm{CPM} + 0.001)$ scale. The paper calibrated them on TenK10K fine-mapped
single-cell eQTLs (PIP > 0.9) in 26 blood immune conditions, where they gave about 280-fold
enrichment of calls for fine-mapped eQTLs over background variants.

They decide every thresholded output of [C]:
- which triples are calls, and therefore $P_l(\mathrm{call}_{gc})$, $r_B$, the local call-rate
  ratio and the pooled trait-level enrichment;
- which channel is selected for $s_{vgc}$, and the channels counted in $q_{vgc}$;
- which members enter the direction agreement $D_l$;
- the "called" marker on the [D] heatmaps.

$E_l[\Delta_{gc}]$ uses only $\tau_a$, to decide which channels are expressed; it has no effect
threshold, so it is the near threshold-free view of the same scores.

They are parameters, not constants, for three reasons:
1. **Calibration covers blood only.** The 26 TenK10K conditions are peripheral blood immune cells.
   For brain, muscle or endothelium the cutoffs are borrowed, not calibrated. A second run at a
   looser setting shows whether a result depends on that choice.
2. **The paper and docs use a second level.** The client docs class $|\mathrm{LFC}| > 0.05$ as
   "tentative" and $> 0.10$ as "strong", and the paper uses 0.05 to corroborate a call in related
   conditions. A sensitivity run at $\tau_s = 0.05$ reports which DecodeME results survive only at
   the looser level.
3. **Positive controls check them.** The IBD (ETS2) and height (SCUBE3) loci should be called at
   the defaults. If they are not, the thresholds, not the biology, are the first suspect.

The thresholds were calibrated on SNVs. The client docs warn that indel scores follow a broader
distribution, so SNV cutoffs do not transfer. Indel calls carry an `is_indel` flag, and the
summary reports when a top call rests on an indel.

#### Outputs and cross-reference

- **Outputs** (with `locus_id` and `locus_tier` on every row). No column is a p-value; the ranked
  table is ordered by $P_l(\mathrm{call}_{gc})$, then $|E_l[\Delta_{gc}]|$.
  - a ranked table per credible set: cs, gene, condition, lineage, $E_l[\Delta_{gc}]$,
    $P_l(\mathrm{call}_{gc})$, $D_l(g, c)$, the local call-rate ratio $\mathrm{enr}_l(g, c)$, the
    background count $k_B(g, c)$ it came from, top variant, $\tilde\alpha$ of the top variant, its
    selected channel, that channel's `imputation_mode` (observed in training or imputed for this
    condition), its channel sign agreement $q_{vgc}$, and `is_indel`;
  - a per-set table of the things that qualify every row of the above: $|S_l|$, `cs_purity`, the
    dropped α mass, the number of (g, c) pairs examined, the number of background variants scored,
    and, per condition, $P_l(\mathrm{call}_{\cdot c})$;
  - an optional post-pilot per-trait pooled table: condition, number of sets, observed $\sum_l P_l(\mathrm{call}_{\cdot c})$,
    matched expectation, ratio and interval (the one inferential output; absent if S5 fails);
  - the single-variant ranking, matched maxima diagnostics and cross-run comparison above,
    plus a compact cross-locus summary;
  - a locus status table: scored, no qualifying credible set, failed mapping.

  Written with `dataframe_output.write_parquet_table` (zstd, byte-stream-split floats).
- **Cross-reference, a later step, and the main source of per-gene evidence.** Join on
  Ensembl/UniProt IDs with protein coloc PP4 results (PPP, deCODE, CSF), MAGMA/POPs gene ranks and
  MR direction, where they exist. Since [C] computes no per-locus test, independent agreement is
  what raises a candidate above "AG2 says so": it is evidence about the specific gene, from data
  AG2 never saw. Agreement in direction between AG2 and pQTL/MR is the most persuasive result this
  work can produce.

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
- **Nothing in [C] can tell a false locus from a real one.** There is no per-locus test, and there
  could not be a useful one: AG2 will produce a plausible mechanism for a noise locus as readily as
  for a real one, because the prediction depends only on the sequence. Report exploratory results in
  a separate table from the genome-wide tier, never mixed into one ranked list, and lead with the
  locus's GWAS evidence (lead p, $|S_l|$, purity) rather than its AG2 scores.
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

### Resolution benchmark

Use the existing per-locus generator for the pilot. Supplement the two examples where
possible with established regulatory loci chosen using independent target evidence before
seeing AG2 ranks. Prefer real fine-maps spanning comparable LD, set sizes and posterior
concentration. The two published examples check implementation and are selected successes.

For a controlled stress test keep each original fit as a baseline. Construct synthetic sets
of approximately 25, 50, 100 and 150 members around the known variant using matched local
variants. Also replay the actual DecodeME weight vectors at their original sizes. In 100
seeded repeats per scenario, place the known allele at the top and, separately, sample its
rank according to the weight vector. Randomly assign remaining weights to matched variants.
Use equal weights for the size-only scenarios. Record infeasible draws and reuse scores.
These simulations isolate dilution and competition from other hits. They do not reproduce
LD-based fine-mapping or measure population-level sensitivity.

For both rankings collapse each gene to its best tier-1 condition, rank distinct genes
within the locus and use the worst tied rank. Count a missing target or absence of signal
as a miss. Report target rank, number of eligible genes, top-1, top-3 and top-5 recovery,
expected condition and direction agreement by locus and scenario. Show changes from the
original fit and distinguish mapping loss from ranking failure. Keep repeated draws within
each control separate from the count of independent loci.

### Later integration check

These traits are also a natural first use of `MultiLocusSusieFinemapTask`. Run it on IBD at
p ≤ 5e-8 with `max_loci` small, or restrict it to a chromosome, and check that the 21q22 locus
appears with the expected credible set. That exercises the add-on against a known answer before it
is pointed at sub-threshold DecodeME loci. If the add-on is not built, fine-map the two control
loci with the existing per-locus generator and feed them through [A0a].

## Testing

- Task-level unit tests with the fake scorer:
  - [A0a] concatenates two tiny synthetic SuSiE output directories into the contract, including a
    variant in no credible set and a variant in two sets;
  - [A] use a synthetic chain, hg38 FASTA and panel. Exercise native hg38 and lifted
    inputs, a reverse block, an EA/NEA swap (beta negated once, EAF complemented), a
    panel-resolved ambiguous indel, and a retained unresolved palindrome (null beta_alt).
    Verify hg38 metadata, unchanged alpha and PIP, restored repeated memberships, collisions
    after orientation, failure handling by role and an empty locus status row.
  - [B] checkpoint/resume (a fake that fails mid-run, then completes), with a test `WF` whose
    `InMemoryCredentialStore` holds a dummy key, so the credential plumbing runs too;
  - `YamlFileCredentialStore`: reads an entry from a temporary file, fails clearly on a missing
    file or entry, and `Secret` masks its value in `repr`;
  - [C] the α-weighting, the channel mean, the sign agreement and the direction rule on a
    hand-computable example;
  - [C] a lone strong low-weight call versus several concordant calls, ties, no calls,
    missing directions, reproducible matched maxima and insufficient background.
  - [A0a] through [C] shared alleles scored once with distinct weights across runs, changed
    component labels and absent sets. Check target ranks against hand-built controls.
  - [C] the local call-rate ratio, including the pseudocount path where no background variant is
    called;
  - [C] the pooled trait-level enrichment against a hand-built matched-rate table, including the
    gene-count bin;
  - [A]'s background draw: it takes `n_background` variants, excludes credible-set members and
    variants with PIP ≥ 0.01, spans the frequency and distance bins, and is reproducible for a
    fixed `locus_id`;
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
  - that the installed client matches the source read on 2026-12-13 (`score_variant` takes one
    condition; the three scorers in [B] exist with those settings);
  - the `tidy_scores` columns, in particular how output channel and strand are named;
  - the names of the 14 single-cell gene expression channels and, for each tier-1 condition, which
    are observed and which imputed (`imputation_mode`), to inform Q3;
  - whether gene IDs are versioned Ensembl IDs;
  - that coordinates are GRCh38.
- **S2 – throughput:** time about 100 calls (sequential and modestly concurrent), note any quota
  errors, and get an API key. This sets the panel tiers and background size.
- **S3 – condition catalogue:** dump `supported_conditions()` and pick tier-1 CURIEs. Check whether
  NK, MAIT, microglia, hypothalamic neurons and skeletal muscle exist as *observed* rather than
  imputed conditions.
- **S4 – credible-set sizes:** count variants per credible set in the six with-palindromes base runs
  (L=10). Verify the pilot counts above and price the deduplicated union.
- **S5 – precomputed GWAS panel:** download it from
  https://deepmind.google.com/science/alphagenome/downloads (the page is JS-rendered; fetch it
  manually; it is one 3.2 GB zip, `alphagenome2_predictions.zip`, that refused an unauthenticated
  ranged request). Inspect its format and condition IDs. Find the effect cutoff used to filter it,
  and whether it is at least as loose as [C]'s call thresholds. Check whether it matches API scores
  for a few overlapping variants. Both decide whether [C]'s pooled trait-level enrichment, its one
  inferential statistic, is feasible after the pilot. Also record whether the panel carries gnomAD allele
  frequency and enough variant coordinates to compute the distance and gene-count bins, which the
  matching needs.
- **S6 – terms:** confirm the terms of service allow publishing derived per-locus tables and figures
  on the docs site (with attribution).
- **S7 – exploratory locus counts:** run `trait_loci.py` clumping on DecodeME at 5e-8, 1e-6 and 1e-5.
  Count loci, MHC exclusions and loci whose window cannot fit a Broad LD block. Also time one
  locus's LD download plus SuSiE fit. This sets the `max_loci` default and tells whether the add-on
  runs in minutes or hours.
- **S8 – strand trust in the input:** check how `GenomeReferenceHarmonizationTask` marks
  palindromic SNVs it kept but could not resolve (`keep_unresolved_palindromes`), and whether that
  mark survives to SuSiE's filtered GWAS table. If it does not, add a column so the [A0] producers
  can set `sign_trusted` without guessing. Check the same for [A]'s hg38 pass and expose
  per-row resolution in the shared harmonizer if needed. The overall trust decision alone
  cannot identify which individual rows the panel resolved.

## Open questions

- **Q1.** Should the multi-locus Task skip loci already fine-mapped in the genome-wide tier (no
  duplicate API calls), or refit and tag them (a useful consistency check between the two paths)?
  Leaning: refit and tag in the add-on, and deduplicate by `locus_id` before [B] so they are scored
  once.
- **Q2.** Should the exploratory chain support a second LD reference? Some sub-threshold loci may
  fall where the Broad blocks are a poor fit. Not in v1.

- **Q3.** When several channels pass the call thresholds, should [C] prefer channels observed in
  training for that condition over imputed ones? Undecided until S1 shows how many tier-1
  conditions have only one or two observed channels. Restricting to observed channels would also
  change the number of channels the maximum is taken over, which the paper's threshold calibration
  assumed fixed.
- **Q4.** Should the pooled trait-level enrichment pool the exploratory tier with the genome-wide
  one? Pooling buys the only thing it lacks, sets; it also admits sets from loci that may be noise,
  which dilutes the signal rather than biasing it. Leaning: compute it for each tier separately and
  for the union, and report all three, since it is cheap once the matched-rate table exists.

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
- **No per-locus result carries a p-value**, by design. A write-up must not describe a gene as
  "significant"; the defensible claims are "AG2 calls this variant for this gene in this cell type"
  and "this agrees (or not) with the pQTL/coloc/POPs evidence". The only pooled statistic is per
  trait and per cell type, and it says nothing about any individual gene.
- AG2 scores a variant from 1 Mb of sequence centred on it, so it can only ever name genes within
  about ±524 kb. A target gene outside that window is invisible, and absence of a gene from the
  output is not evidence against it.
