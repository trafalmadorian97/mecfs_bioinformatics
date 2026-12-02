# UKB-PPP Olink vs deCODE SomaScan cross-platform comparison — design

**Date:** 2026-12-01
**Status:** draft, under user review

## Intent

Compare the two plasma proteomics GWAS databases the repo now holds, for proteins measured on
both platforms:

- **UKB-PPP** (Olink Explore 3072, UK, European discovery cohort, n ≈ 34.5k), HapMap3 database
  and per-protein LDSC heritability (`HAPMAP_3_PPP_HERITABILITY`).
- **deCODE** (SomaScan v4, Iceland, SMP-normalized, n ≈ 35.7k), HapMap3 database and per-protein
  LDSC heritability (`HAPMAP_3_DECODE_SMP_HERITABILITY`).

Two analyses:

1. **Heritability concordance.** Pearson and Spearman correlation of h² across matched
   proteins. Distribution of the difference between matched h² values.
2. **Cross-platform genetic correlation.** For each matched pair, the cross-trait LDSC genetic
   correlation (rg) between the PPP Olink and the deCODE SomaScan summary statistics.

Both are reported for both variant sets (all variants, cis-excluded), as the existing h² tables
are.

**Generality requirement (user decision).** A third study is planned: the Generation Scotland
mass-spectrometry proteomic GWAS. When it is added, the same two analyses will be repeated for
GS vs deCODE and GS vs PPP. So all machinery here is **study-agnostic**:

- No code outside the study-specific leaf classes and asset definitions hardcodes a platform.
  Internally, the two sides of a comparison are "a" and "b".
- Output column names still carry the study names for readability (`ppp_h2`, `decode_h2_se`,
  …). The generic code takes them from each study's `study_name` (§3) at run time.
- Adding GS should mean writing one new leaf class (its ProteinStudy, §3), building its pair
  tables, and declaring new assets. No kernel, context or task changes.

PPP vs deCODE is the first instance of the generic machinery.

## Matching proteins

### What the data show

Neither h² table carries a protein identifier beyond the assay id (PPP `oid`, deCODE
`protein_id` = SomaScan SeqId) and a gene symbol. Gene symbols are not a join key (repo rule).
UniProt is the native annotation on both platforms. Every PPP assay has one accession
(`protein.uniprot` on the database tasks), and so does every deCODE assay (Eldjarn et al. ST29).
Ensembl would add a lossy mapping step for no gain.

Eldjarn et al. 2023 ST29 (`ST29_protein_classification`) is itself a curated Olink-to-SomaScan
pairing: one row per (UniProt, OlinkID, SeqId) combination, with per-pair columns. Measured on
the built assets:

| | Pairs | Distinct OIDs | Distinct SeqIds | Distinct UniProt |
|---|---|---|---|---|
| ST29 rows with both OlinkID and SeqId (Targeted Soma = Y) | 1,983 | 1,849 | 1,960 | |
| … of those whose OlinkID is a PPP HapMap3 protein | 1,980 | 1,846 | 1,957 | |
| Independent UniProt join (PPP manifest × ST29 SomaScan assays) | 1,971 | 1,844 | 1,955 | 1,828 |

Of the 1,980 ST29 pairs, 1,972 have a ST29 UniProt equal to the PPP manifest's UniProt for that
OID.

### Decision

Pairs come from **ST29**, the paper's own pairing, not from our own UniProt join. Benefits:

- It is the authors' curation of which Olink and SomaScan assays target the same protein.
- It carries per-pair covariates for stratifying results:
  - `olink smp corr`: correlation between the two platforms' measurements in the Icelanders
    who had both.
  - `cis pQTL olink`, `cis pQTL soma`, and `cis pQTL on both and high correlation (> 0.5)`.
  - `confidence tier`.

The UniProt join is a cross-check only. Each pair row records `uniprot_agrees` (ST29 UniProt ==
PPP manifest UniProt), so the 8 disagreeing pairs stay visible instead of being silently kept or
dropped.

### Multiple assays per protein

- **PPP:** 6 of the shared UniProts have more than one OID (multi-panel repeats of the same
  assay).
- **deCODE:** 115 of the shared UniProts have more than one SeqId (up to 5; C3). Aptamers for the
  same protein often measure different things. For P16860 the three aptamers correlate with the
  Olink assay at 0.65, 0.46 and 0.06.

The aptamers are therefore **not** averaged or meta-analysed. Instead:

- **The primary unit is the assay pair** (OID, SeqId). Both raw output tables are per pair.
- **Protein-level summaries** (the h² correlations, one point per protein) use one
  **representative pair per UniProt**: the pair with the highest `olink smp corr`. Ties and null
  correlations are ranked last, then broken by (OID, SeqId) ascending for determinism. This
  choice is independent of the GWAS results, so it does not bias h² or rg. Selecting by h² or
  rg would.
- **Sensitivity check:** the same summaries over all pairs.

The representative flag is a column on the pair table (`is_representative_pair`), so both views
come from one table by filtering.

## Components

### Generic schemas

Two schemas are shared by every comparison. Their column-name constants live in a new
`mecfs_bio/constants/cross_study_protein_constants.py`.

**Study-prefixed columns.** Each study-specific output column is `{study_name}_{field}`, built by
one helper, `study_col(study_name, field)`. The field names are constants in the same module
(`ASSAY_ID_FIELD = "assay_id"`, `H2_FIELD = "h2"`, …). Generic code never writes a prefixed name
as a literal, and never hardcodes a study name. It gets the name from `ProteinStudy.study_name`,
or from a `study_name` parameter where it has no ProteinStudy, e.g. pipes.

**Assay-pair table**, one row per ({a}_assay_id, {b}_assay_id). For PPP vs deCODE that is
(`ppp_assay_id`, `decode_assay_id`):

- `{a}_assay_id`, `{b}_assay_id`: the assay ids each study's database uses (PPP OID, deCODE
  SeqId in dash form, …).
- `uniprot`.
- `is_representative_pair`: exactly one true row per uniprot.
- Optional pass-through covariate columns. These are pair-source specific, e.g. ST29's
  `olink_smp_corr` and `confidence_tier`. The generic machinery carries them along without
  interpreting them.

**Per-study h² table, normalized**, two rows per assay (one per variant set):

- `assay_id`, `gene`, `variant_set`, `h2`, `h2_se`, `intercept`, `n_bar`, `n_snps`.

The existing PPP and deCODE h² tasks stay as they are. A rename pipe per study (`oid` →
`assay_id`, `protein_id` → `assay_id`) maps each one onto this schema at the join.

### 1. PPP–deCODE pair table (study-specific producer)

- `ELDJARN_ET_AL_2023_ST29_EXTRACTED`: an `ExtractSheetFromExelFileTask` on the existing
  `ELDJARN_ET_AL_2023_SUPPLEMENTARY_RAW`. Sheet `ST29_protein_classification`, title rows
  skipped, all columns read as strings.
- `PPP_DECODE_ASSAY_PAIRS`: a `PipeDataFrameTask` over the ST29 extract. First check
  `build_system/task/pipes/` for pipes that already do these steps. Its pipes:
  - keep rows with OlinkID and SeqId set and Targeted Soma == "Y";
  - convert SeqId from underscore to dash form;
  - rename to the generic schema (OlinkID → `ppp_assay_id`, SeqId → `decode_assay_id`, using
    `study_col` with the two leaves' study names);
  - cast the covariates (`olink_smp_corr` to float, `confidence_tier` to int);
  - restrict to OIDs in the PPP HapMap3 database and add `uniprot_agrees` (ST29 UniProt equals
    the PPP manifest UniProt), a PPP–deCODE covariate;
  - mark representatives with a generic
    `MarkRepresentativePairPipe(group_col, rank_col, tie_break_cols)`.

  `MarkRepresentativePairPipe` ranks by the rank column descending, puts nulls last, and breaks
  ties by the tie-break columns (here `ppp_assay_id`, `decode_assay_id`). Here the rank column is `olink_smp_corr`. With no rank column
  it ranks by the tie-break only. That fallback covers a future GS pair table, which will likely
  come from a plain UniProt join with no cross-platform correlation.

  If the PPP OID→UniProt map cannot be passed to a pipe cleanly, that step becomes a small
  dedicated Task (decide in the plan).

The output follows the generic pair-table schema. Assertions: pair keys are unique, every
`ppp_assay_id` is in the PPP database, and every `decode_assay_id` is in the deCODE database.

Pair-table producers are the only study-pair-specific part of the analysis. A GS pair table
would be built from a generic UniProt join of the two studies' assay→UniProt maps. That producer
is out of scope here, but the schema already accommodates it.

### 2. Heritability comparison table (analysis 1)

A generic construction function, `cross_study_h2_comparison(asset_id, *, pairs_task, study_a,
h2_a_task, h2_a_pipe, study_b, h2_b_task, h2_b_pipe)`. `study_a` and `study_b` are the
ProteinStudy leaves, used only for their `study_name`s. The function lives in `build_system`,
asserts the two names differ, and returns the final task. It builds two `JoinDataFramesTask`s,
both inner joins:

1. Pairs × study A h² on `{a}_assay_id`. This gives two rows per pair, one per variant set.
   `h2_a_pipe` normalizes study A's table to the generic h² schema. A shared
   `PrefixColumnsPipe(prefix=study_name, exclude=[variant_set])` then renames its columns to
   `{a}_*`, so `assay_id` becomes `{a}_assay_id`, which matches the pair table's key.
2. That result × study B h² on (`{b}_assay_id`, `variant_set`), normalized and prefixed the same
   way.

`out_pipe` then adds (shown for PPP vs deCODE):

- `h2_diff = ppp_h2 − decode_h2` and `abs_h2_diff`. h2_diff is always study A minus study B.
  The column name stays generic and the sign convention is in the docstring.
- `h2_diff_z = h2_diff / sqrt(ppp_h2_se² + decode_h2_se²)`. This is a valid standardized
  difference when the two cohorts are independent, which holds for PPP/deCODE and for GS against
  either. Under "same h², only sampling noise" it is approximately N(0, 1). Heavier tails mean
  real disagreement, which |Δh²| alone cannot separate from noise.
- `ppp_h2_z` and `decode_h2_z`, for downstream filtering.

Output: one row per (pair, variant set), unfiltered. For PPP vs deCODE:
`PPP_DECODE_H2_COMPARISON` (A = PPP, B = deCODE).

**Summaries.** A small generic summary Task over the comparison table, or the docs page's figure
tasks; decide in the plan. Computed per variant set, over three subsets:

- all pairs;
- representative pairs;
- representative pairs with both h² z above a threshold (default 4, a named constant).

Contents:

- Pearson and Spearman correlation, with n.
- Quantiles of |Δh²|.
- Quantiles of h2_diff_z, and the fraction with |h2_diff_z| > 1.96.

The summary takes the two study names as parameters and builds its column names with
`study_col`.
- Figures:
  - scatter of study A h² against study B h² (axes labelled with the study names) with error
    bars and the y = x line;
  - histogram of Δh²;
  - histogram of h2_diff_z with the N(0, 1) density overlaid.

Noise in each h² attenuates the Pearson correlation. That is why the well-estimated subset is
reported alongside the full set.

### 3. Paired cross-study rg (analysis 2)

#### Why a new task

- `PppProteinCrossTraitRgTask` and `batched_rg` correlate **one** trait vector (S,) against K
  proteins (S, K).
- `FastCtLdscAllPairsRgTask` does **all** pairs within one study on one index.

Here both sides vary per column. There are K specific (assay in study A, assay in study B)
pairs, from two databases on two different variant indexes.

#### ProteinStudy: an abstract base with one leaf per study

`ProteinStudy` (ABC, frozen attrs leaves) is everything the rg task needs from one study's
database:

- `study_name: str`: an **abstract property** each leaf implements, returning a constant
  ("ppp", "decode", later e.g. "gs"). It is the prefix of every study-specific output column
  (via `study_col`), and it also appears in asset ids and log lines.
  - It must be short lowercase snake_case so the column names stay valid identifiers. A
    module-level `assert_valid_study_name` (regex `^[a-z][a-z0-9_]*$`) checks this, and the
    generic code calls it on each study it receives.
  - The two studies in a comparison must have different names, so the prefixed columns cannot
    collide. `CrossStudyProteinRgTask.create` and `cross_study_h2_comparison` assert this.
  - A property, not a constructor field, so a leaf cannot be built with a wrong or inconsistent
    name. A PPP study is always "ppp".
- `index_task: Task`: the study's variant index (CHR, POS, EA, NEA, rsID, is_strand_ambiguous).
- `genome_build`: the build of the index POS.
- `deps() -> list[Task]`.
- `assay_ids() -> tuple[str, ...]`.
- `read_assay(assay_id, row_pos, fetch) -> AssayStats`: z = beta / se (oriented to the study's
  own index EA) and per-SNP N (S,), gathered at the given index rows. A study with a constant
  per-protein N returns it broadcast to (S,), so the kernel always gets (S, K) N.
- `gene_windows(fetch) -> dict[str, GenomicInterval]`: the hg38 gene interval for each assay
  that has one. Used for the cis mask.

Leaves:

- `PppProteinStudy`: the HapMap3 PPP protein tasks, index, `PPP_SAMPLE_SIZES` (constant N) and
  Sun et al. ST3 gene coordinates.
- `DecodeProteinStudy`: the HapMap3 deCODE protein tasks, index, per-SNP N from the slim files,
  and MAGMA GRCh38 coordinates via `DecodeGeneCoordsReader`.

Each leaf reuses the reading code its h² task already has (`_read_protein`, the gene-coord
readers). That code moves into shared helpers so the h² task and the leaf both call it. A GS leaf
would be the only new code when GS arrives.

The leaves are attrs values, so they are part of the task's identity, as `PppRgConfig` is today.

#### Cross-study context (composition, not inheritance)

Repo rule: non-leaf classes are abstract, so `ProteinLdscContext` is **not** subclassed. A new
frozen attrs class `CrossStudyLdscContext` holds:

- `reference: ProteinLdscContext`: built by `build_protein_ldsc_context` on **study A's** index
  (the reference orientation). Uses the same 1000 Genomes EUR consolidated LD scores, drops
  strand-ambiguous variants, and excludes the extended MHC in study A's build.
- `b_row_pos: np.ndarray`: (S,) int64, each context variant's row in study B's index, −1 where
  B lacks it.
- `b_sign: np.ndarray`: (S,) float.
  - +1 where B's (EA, NEA) equals A's.
  - −1 where B's alleles are swapped relative to A's.
  - NaN where B lacks the variant or its alleles do not match at all.

`__attrs_post_init__` asserts the arrays are 1-D, have length S, have the right dtype kinds, and
that b_sign is NaN exactly where b_row_pos == −1 or the alleles mismatch.

Built by `build_cross_study_context(index_a, index_b, ld_df, ...)`:

- an inner join on rsID;
- a position-concordance check, applied when both studies declare the same build. The plan
  asserts the builds match for the HapMap3 databases (both are hg38 today);
- guards with named config thresholds, failing fast:
  - the fraction of the context matched in B;
  - the allele-mismatch fraction;
  - position concordance.

Variants absent from B stay in the row set with NaN z on B's side. This is the zero-weight
convention `batched_rg` already uses, so every pair keeps the same contiguous jackknife blocks.

The kernel and task only ever see z oriented to A. Each B column is multiplied by b_sign right
after `read_assay`.

#### Kernel: `paired_rg`

A new function next to `batched_rg` in `batched_ldsc_rg.py`. It is fully symmetric:

```
paired_rg(*, z_a (S,K), n_a (S,K), z_b (S,K), n_b (S,K), ld (S,), m, n_blocks,
          exclude (S,K) | None) -> PairedRgResult
```

- Each side's h² is estimated per column on its own kept set: finite, passing the χ² filter at
  that column's max N, and not excluded. The weights (het·oc) and jackknife are the same as for
  `batched_rg`'s protein side. That block is extracted into a shared helper
  (`_batched_side_h2`) that both kernels call.
- The covariance is fit on the per-column intersection, with y = z_a·z_b and weight
  oc·(√het_a + √het_b)².
- n_bar_cov = √(mean N_a · mean N_b) over the intersection.
- rg = gcov / √(h2_a · h2_b), with a delete-block jackknife SE on the ratio (both sides' h² and
  gcov deletes at the same block index). rg is NaN where either h² ≤ 0.
- **The cross-trait intercept is fit freely (unconstrained) and reported** (user decision):
  gcov_intercept and its jackknife SE. With no sample overlap it should be about 0, so it is
  also a diagnostic. Constraining it is a possible later addition and is out of scope.
- `PairedRgResult` (frozen attrs, length-K arrays, invariants checked in post-init) holds:
  - rg, rg_se, rg_z, rg_p;
  - gcov, gcov_se, gcov_intercept, gcov_intercept_se;
  - per side: h2, h2_se, h2_intercept, n_bar, n_snps;
  - n_snps_cov.

Equivalence test: `paired_rg` with K = 1 must match `batched_rg` (trait vector = column a) and
`exact_rg_single` to tight tolerance on synthetic data.

#### cis exclusion

When the variant set is cis_excluded, each pair excludes the **union** of A's and B's gene
windows for its two assays, each ± `cis_window_bp` (1 Mb, the existing default). The windows are
built with `build_cis_mask` on the reference context's positions. A pair with no window on
either side is skipped in a cis_excluded run and recorded in the log with a count, as the h²
tasks do.

#### Task: `CrossStudyProteinRgTask`

A `GeneratingTask` in a new package, `build_system/task/cross_study_protein_ldsc/`, which holds
the ABC, the leaves, the context, the task and the h² comparison builder. The kernel stays in
`batched_protein_ldsc/batched_ldsc_rg.py` with its sibling.

Fields:

- `meta`
- `study_a: ProteinStudy`, `study_b: ProteinStudy`
- `pairs_task: Task` (generic pair-table schema)
- `ld_scores_task: Task`
- **`variant_set: ProteinVariantSet`**: a task attribute (user decision). Both variant sets mean
  two task instances with different values, each run on its own.
- `config: CrossStudyRgConfig`: cis_window_bp, n_blocks, batch_size (default 50), and the
  alignment-guard thresholds.

`create(asset_id, *, study_a, study_b, pairs_task, ld_scores_task, variant_set, config=...)`.
`deps` = both studies' deps + pairs + LD scores.

`execute` reads as a high-level spec:

1. build the cross-study context;
2. read the pairs;
3. if cis_excluded, read the gene windows;
4. batch the pairs;
5. per batch: gather A and B z and N, orient B, build the exclude mask, call `paired_rg`, make
   rows;
6. write parquet.

An assay in several pairs is simply re-read for each pair (about 2k reads, cheap next to the
regressions). Peak memory is roughly S × batch_size × a few float64 arrays per side.

PPP vs deCODE assets:

- `PPP_DECODE_RG_ALL_VARIANTS = CrossStudyProteinRgTask.create(..., variant_set="all_variants")`
- `PPP_DECODE_RG_CIS_EXCLUDED = CrossStudyProteinRgTask.create(..., variant_set="cis_excluded")`

**Output** (raw and unfiltered, user decision): one row per pair. Shown for PPP vs deCODE; the
prefixes come from each study's `study_name`, so the names for GS vs deCODE follow
automatically.

- the pair keys (`ppp_assay_id`, `decode_assay_id`, `uniprot`);
- rg, rg_se, rg_z, rg_p, gcov, gcov_se, gcov_intercept, gcov_intercept_se (these are pair-level
  and unprefixed);
- `ppp_h2`, `ppp_h2_se`, `ppp_h2_intercept`, `ppp_n_bar`, `ppp_n_snps`;
- `decode_h2`, `decode_h2_se`, `decode_h2_intercept`, `decode_n_bar`, `decode_n_snps`;
- `n_snps_cov`.

Inside the kernel and task the sides stay a/b (`PairedRgResult.h2_a`, …). The study names are
applied only in the row-building helper, the one place where results become columns.

The variant set is in the asset id, not in a column, because each task instance has exactly
one.

These h² values are re-estimated on the cross-study context (index intersection, union cis
window). They can differ slightly from the standalone h² tables, and the rg is consistent with
these values, not with the standalone ones.

**Downstream filtered view:** a `PipeDataFrameTask` with a generic
`FilterBothStudiesH2ZPipe(study_names, min_h2_z)`, which keeps pairs whose h² z
(`{name}_h2 / {name}_h2_se`) is above the threshold (default 4, a named constant) for both
studies. It is joined to the pair
table to bring back the covariates, for stratified summaries:

- the rg distribution;
- rg by any pass-through covariate (for PPP–deCODE: confidence tier, olink_smp_corr);
- the fraction of pairs whose rg CI excludes 1.

Expect rg ≈ 1 when both assays measure the same protein. Lower values point to assay
specificity (epitope, aptamer or PAV artefacts), population differences, or noise.

## Asset placement

- **ST29 extract and the PPP–deCODE pair table:**
  `mecfs_bio/assets/reference_data/research_paper_supplementary_material/eldjarn_et_al_2023/processed/`.
- **Comparison and rg assets:**
  `mecfs_bio/assets/gwas/proteomics_cross_study/ppp_vs_decode/`. A future `gs_vs_decode/` and
  `gs_vs_ppp/` sit beside it.
- **Task classes** (ABC, leaves, context, task, builder, pipes) go in `build_system`. Study-pair
  specifics go in `assets` (repo rule).

## Testing

- **Kernel** (unit, synthetic, about 1 s):
  - K = 1 equivalence with `batched_rg` and `exact_rg_single`;
  - identical z columns give rg ≈ 1;
  - symmetry: swapping a and b leaves rg unchanged and swaps the per-side fields.
- **Cross-study context:** swapped, mismatched and absent alleles give the right b_sign and
  b_row_pos; each guard fires on a collapsed overlap.
- **Task-level unit test:** a tiny synthetic `ProteinStudy` leaf, defined in the test, for both
  sides (a few assays, a few thousand SNPs, B's index with some swapped alleles) through
  `CrossStudyProteinRgTask`. Checks:
  - the output keys;
  - rg ≈ 1 for identical underlying signals, which also checks orientation;
  - the cis_excluded instance drops windowed variants.

  This test also demonstrates the extension point the GS leaf will use.
- **Pipes:** `MarkRepresentativePairPipe` (ranking, nulls, ties, no rank column) and the SeqId
  conversion, on small hand-made frames.
- No tests that assert structural constants of the asset definitions.

## Out of scope

- Constraining the cross-trait intercept to 0 (possible later addition).
- The Generation Scotland leaf, its database and its UniProt-join pair producer. The machinery is
  designed for them, but they are built when GS arrives.
- The PPP combined cohort (the h² and database assets are discovery-cohort).
- The deCODE non-SMP (PC0) release.
- Collapsing multi-aptamer SomaScan assays into one protein-level estimate.
- Docs pages: a follow-up once results exist.
