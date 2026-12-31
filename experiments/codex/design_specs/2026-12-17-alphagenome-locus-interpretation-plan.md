# AlphaGenome 2 interpretation of DecodeME loci — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:executing-plans or superpowers:subagent-driven-development to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Determine how well two rankings recover known target genes under diffuse variant posteriors, then produce auditable variant, gene, condition and direction hypotheses for six DecodeME loci.

**Architecture:** Adapt the existing SuSiE runs to one membership table per trait and analysis batch. Select members and matched background in the source build, cache that selection, map unique alleles to hg38, price the deduplicated requests, then split scoring across independently cached Tasks. Rejoin the scores to the original memberships for all summaries, sensitivity analyses and benchmark draws.

**Tech Stack:** Pixi, Python 3.13, attrs, Polars, Parquet, the repository Task graph, existing SuSiE/R assets and the AlphaGenome v2 client.

**Spec:** [AlphaGenome 2 design sketch](../../claude/design_specs/2026-12-09-alphagenome-locus-interpretation-design.md). Read it alongside this plan. The sketch is provisional. The live checks below are work to do, not verified client capabilities or results.

## Global Constraints

- **Task isolation.** Every Task writes only inside its own `scratch_dir`. Only the runner publishes completed assets and saves traces. No external checkpoints, shared writable caches, or recovery from abandoned scratch files.
- Pilot scope is [A0a] through [C], tier 1 only. Use standard-filtered, palindromes-kept uniform SuSiE, L=10. External and internal PolyFun are prior sensitivity analyses. Include strict L=10 for chr20 under all three priors.
- Freeze the analysis before controls. Complete controls and the resolution benchmark before inspecting DecodeME predictions. Input QC and weight extraction may run earlier.
- Report descriptive hypotheses only. No per-locus p-values, gene significance, clinical claims, changed priors, pooled pilot test, publication or edits under `docs/`.
- Keep the 16 GB memory limit. Use Polars, named column constants, typed attrs records and domain metadata. Acquire data via Tasks. Use `scan_dataframe_asset` for tabular assets and `write_parquet_table` from `dataframe_output` for result tables.
- No network, real credentials or paid scoring in CI. Run commands through Pixi. Keep scripts in `experiments/codex/alphagenome/`, tee live logs to `experiments/codex/logs/` and commit neither logs nor generated data.

## Review Focus

1. A run with no sets can lack a purity file. Preserve all its nonmembers and an explicit status (Task 2).
2. A palindrome resolved at only one stage still has unknown trait direction. A reverse block and an allele swap must not reverse beta twice (Tasks 2 and 3b).
3. A shared allele can be a member in one run and background-eligible in another. Keep its separate weights and exclude it from shared background (Tasks 3a and 8).
4. Interrupting a score batch must leave completed sibling assets reusable after a fresh runner starts (Task 5).
5. A missing gene, an unexpressed gene and a failed request mean different things. Preserve coverage, refuse incomplete scores and count missing targets as misses (Tasks 5–6 and 9).

---

## Delivery map

Paths below are relative to the repository root. Use these abbreviations throughout.

| Prefix | Directory | Responsibility |
|---|---|---|
| B | `mecfs_bio/build_system/` | Workflow capabilities, metadata and reusable Tasks |
| A | `mecfs_bio/build_system/task/alphagenome/` | New Task package and numerical kernels |
| G | `mecfs_bio/asset_generator/` | Graph construction |
| D | `mecfs_bio/assets/gwas/me_cfs/decode_me/analysis/` | DecodeME run selection and batch definitions |
| R | `mecfs_bio/assets/reference_data/alphagenome/` | Catalogue and frozen conditions |
| X | `experiments/codex/alphagenome/` | Live checks, run driver and decision notes |
| T | `test_mecfs_bio/unit/build_system/task/alphagenome/` | Offline tests and synthetic fixtures |

Create package initializers with the first module. All Task factories below return their named Task via `.create(...)`. Derive trait/project from input metadata. Include input asset IDs, a schema/algorithm revision and a stable digest of output-affecting configuration in derived IDs. Code edits alone do not invalidate traces. Keep summary options out of score IDs.

**Test cycle for every code task.** Each test block gives the test name and key assertions on fixture outputs. Write it first, run `pixi r python -m pytest <listed-test-path> -q --durations=5` with the expanded path and confirm the intended failure. Implement, repeat for a pass, then run `pixi r invoke green > /tmp/ag2-green.log 2>&1` and check the exit status and pytest verdict. Use `FakeTask`, temporary assets and injected fakes without monkeypatching. Commit each passing increment with explicit paths and the repository co-author trailer.

## Task 1 — Provide lazy credentials without changing unrelated runs

**New build-system Tasks** — None. This section adds credential support to the workflow and runner.

**Files** — Create `mecfs_bio/constants/credential_names.py`, `B/wf/credentials.py` and `test_mecfs_bio/unit/build_system/wf/test_credentials.py`. Modify `B/wf/base_wf.py`, `B/runner/simple_runner.py`, `mecfs_bio/analysis/runner/default_runner.py` and `.gitignore`.

- [ ] Test the public workflow with a temporary YAML file, an absent file, an absent entry, an unconfigured store and an in-memory key. Exercise the runner override with a tiny credential-consuming Task.

```python
# test_credentials_are_lazy_and_masked
assert secret.reveal() == dummy
assert dummy not in repr(secret) + str(secret) + repr(store)
with pytest.raises(FileNotFoundError):
    missing_file_wf.credential("ALPHAGENOME_API_KEY")
```

- [ ] Define `CredentialName = Literal["ALPHAGENOME_API_KEY"]`, frozen `Secret` with masked str/repr and `reveal() -> str`, and ABC `CredentialStore.get(name: CredentialName) -> Secret`. Implement lazy `YamlFileCredentialStore(path: Path)`, `InMemoryCredentialStore` and a failing default. Reject missing or blank values with file/name guidance. Sanitize parsing and client exceptions.
- [ ] Delegate `WF.credential(name: CredentialName) -> Secret` to the store. Thread it from `DEFAULT_RUNNER` through `SimpleRunner.run` into `make_wf`. Default to gitignored root `credentials.yaml`, overridden by `credentials_path` in the runner config. Only the API adapter reveals the key in production. Keep secrets out of logs, Task fields, IDs, traces and sidecars.
- [ ] Verify and commit. Confirm a runner that never requests credentials works without a file.

## Task 2 — Establish source strand evidence and the fine-map contract [A0a]

**New build-system Tasks** — `SusieRunsToFineMapTableTask`

**Files** — Create `A/weight_vectors.py`, `mecfs_bio/constants/alphagenome_constants.py`, `A/fine_map_table.py`, `D/alphagenome_runs.py`, `X/audit_runs.py`, `T/test_fine_map_table.py`. Extend `B/meta/processed_gwas_data_directory_meta.py` with optional build and harmonization fields, validating agreement as in `FilteredGWASDataMeta`. Use this directory meta for [A0], [A1] and [A2].

- [ ] Test two synthetic SuSiE directories including overlapping L2/L3, shuffled PIP index, a nonmember and a no-set directory. Reject duplicate keys within a set, incompatible source metadata, invalid probabilities and inconsistent beta/EAF.

```python
# test_preserves_memberships_and_empty_runs
assert shared.sort("cs")["alpha"].to_list() == [0.2, 0.7]
assert empty_run["cs"].null_count() == empty_run.height > 0
assert empty_status == "no_credible_set"
```

- [ ] **S8.** Trace `SusieRFinemapTask.gwas_data_task.meta` and the actual filtered columns. The DecodeME assets use the ordinary rsID assignment join, which requests dropping ambiguous palindromes. The downstream keep strategy alone proves no strand decision. Verify each source path. Use documented exclusion of unresolved rows where guaranteed.
- [ ] Where unresolved rows can survive, expose an opt-in resolution flag in `B/task/genome_reference_harmonization/{resolve_chromosome,genome_reference_harmonization_task}.py`. Capture the palindrome decision before projection removes it. Test trusted, panel-resolved and kept-unresolved rows. Preserve the flag through filtering or join a versioned evidence asset on the exact source allele key. Rebuild affected assets explicitly. Fail on missing evidence. Keep existing default schemas stable.
- [ ] Implement `read_susie_run(directory: Path, *, locus_id: str, run_id: str, locus_tier: LocusTier) -> pl.DataFrame` and `SusieRunsToFineMapTableTask.create(runs: Mapping[tuple[str, str], SusieRFinemapTask])`. Use filename constants from `B/task/r_tasks/susie_r_finemap_task.py`. Reconstruct the PIP index `ch{chrom}_{pos}_{ea}_{nea}` from filtered GWAS. Take membership from combined CS, cross-check alpha against the indexed matrix, and match minimum absolute purity by component label. A dense alpha matrix does not define membership. Handle `NO_CS_FOUND_FILENAME` before reading purity.
- [ ] Emit `variants.parquet` with the [A0] columns using `LOCUS_ID_COL`, GWASLab CHR/POS/EA/NEA/rsID, beta, EAF, sign_trusted, locus_tier, run_id, pip, cs, alpha and cs_purity. Left join memberships so each nonmember occurs once with null set fields. Emit `status.parquet` for every requested locus/run. Copy source build and `HarmonizationInfo` from the GWAS dependency, since the SuSiE result directory lacks them.
- [ ] Implement the shared free function `extract_weight_vectors(variants: pl.DataFrame) -> pl.DataFrame` in `A/weight_vectors.py`. Read the [A0a] rows before mapping, exclude null `cs` and group by `locus_id`, `run_id` and `cs`. Return one row per group with a `weights` list of alpha values normalized to sum to one and sorted descending. Reject zero total mass. Test that [0.18, 0.72] yields approximately [0.8, 0.2], identical set labels in different runs stay separate and empty runs produce no vectors.
- [ ] **S4.** Map the six explicit chromosome/lead labels under `D/fine_mapping/with_palindromes/` to `susie_finemap_task` and chr20's `susie_finemap_strict_task`. For external and internal use `polyfun_explainability/` and `polyfun_approach_2_l2_sldsc_prior/` via `groups_by_label["l10"].susie_polyfun` and chr20 `"l10_strict"`. Encode prior, filter and L in `run_id`. Have `X/audit_runs.py` call `extract_weight_vectors` on the fine-map table. Run `pixi r python experiments/codex/alphagenome/audit_runs.py`. Reconcile the sketch's set sizes, top-one/top-five mass and 456 primary memberships, including empty fits. Resolve discrepancies before freezing inputs.
- [ ] Verify and commit the adapter and audit.

## Task 3a — Select credible-set members and matched background [A1]

**New build-system Tasks** — `SelectFineMapVariantsAndBackgroundTask`

**Files** — Create `A/background.py` and `T/test_background.py`.

- [ ] Test selection on a synthetic [A0a] directory with overlapping sets, several priors
  and an empty locus. This test needs only the fine-map table and selection options.

```python
# test_shared_background_is_reproducible
assert first_ids == shuffled_ids and len(first_ids) == 50
assert first_ids.isdisjoint(member_or_missing_or_pip_at_least_001)
assert selected.meta.genome_build == table.meta.genome_build
```

- [ ] Implement `SelectFineMapVariantsAndBackgroundTask.create(table: Task, *, options: SelectionOptions)`.
  Put the primary leads, matching bins, minimum purity (0.5 inclusive), base background size
  (50), seed policy and extra pool limits in frozen `SelectionOptions`. Keep the selection
  independent of the destination FASTA, reference panel and chain.

### Select a shared background for each locus

The local call-rate ratio asks how often AlphaGenome calls a particular gene and condition among
credible-set members compared with nearby variants that SuSiE gives little support. We want the
comparison to reflect more than differences in allele rarity or where the variants lie in the
fine-mapping window. Use the same background across priors so changing the prior does not also
change the comparison group. This measures local specificity. It cannot establish causality.

- [ ] **Identify the variants to match.** Within each locus, take the union of all qualifying
  credible-set members across the runs being compared. Count each source (CHR, POS, EA, NEA)
  once, even if it appears in several sets or runs. For example, sets {A, B, C} and {B, C, D}
  contribute four variants. Give each one equal weight when choosing the background. Keep the
  original memberships and alpha values for the posterior summaries. If no set qualifies, emit
  a status row and skip sampling and scoring.
- [ ] **Identify eligible neighbours.** A variant must be present in every compared run at the
  locus, with null `cs` and PIP strictly below 0.01 in each. Even membership in a low-purity
  set disqualifies it. Check eligibility before removing low-purity sets. A missing run record
  gives no evidence that the variant has low PIP.
- [ ] **Compute matching variables in the fine-mapping build.** For members and eligible
  neighbours, derive minor allele frequency as `maf = min(eaf, 1 - eaf)` from the source GWAS
  effect-allele frequency. EAFs of 0.02 and 0.98 both give MAF 0.02, so swapping the effect
  allele leaves the match unchanged. Preserve `eaf` separately for genome-reference
  harmonization. Compute `abs(pos - primary_lead_pos)` in base pairs using the same configured
  primary locus lead for every run, even if another prior gives a different variant the most
  posterior weight.
- [ ] **Group by MAF and distance jointly.** Use the proposed intervals below. Include the
  lower edge and exclude the upper edge, except that the last MAF bin includes 0.50. Use
  consistent decimal precision at the boundaries so complementary EAFs such as 0.20 and 0.80
  land in the same bin. For example, MAF 0.23 and distance 35 kb select the 0.20–0.30 and
  10–50 kb combination. Distance is a coarse proxy for local context. Variants on opposite
  sides of the lead can still lie near different genes.

| Matching variable | Proposed bins |
|---|---|
| Source MAF | 0–0.10, 0.10–0.20, 0.20–0.30, 0.30–0.40, 0.40–0.50 |
| Absolute distance from primary lead | 0–10, 10–50, 50–100, 100–250, 250–500, ≥500 kb |

### Allocate and sample the base background

- [ ] **Allocate the 50 places proportionally.** For each joint bin, multiply the requested
  background size by the fraction of unique members in that bin. Round down, then assign the
  remaining places one at a time in descending order of fractional remainder. Break ties by
  ascending MAF bin and then distance bin.

For example, suppose 120 unique members occupy three joint bins. Rounding down allocates 48
places. The two largest remainders belong to A and C, so each receives one additional place.

| Joint bin | Unique members | Share of 50 | Rounded down | Final allocation |
|---|---:|---:|---:|---:|
| A | 69 | 28.75 | 28 | 29 |
| B | 35 | 14.58 | 14 | 14 |
| C | 16 | 6.67 | 6 | 7 |
| **Total** | **120** | **50** | **48** | **50** |

- [ ] **Sample reproducibly.** Sort eligible source keys within each bin. Seed the random
  generator from a stable digest of `locus_id` and visit bins in a fixed order. Sample without
  replacement so a variant cannot fill two places. Select the base sample before adding any
  extra variants so increasing the budget for simulations leaves the base sample unchanged.
- [ ] **Report shortfalls.** Proposed policy for a sparse bin is to take all available matches
  and leave the remaining places empty. If A has only 20 eligible neighbours and B and C have
  enough, the sample has 41 variants. Record member, eligible, requested and sampled counts
  per locus and bin in `background_counts.parquet`. Distinguish base from extra draws.
  Task 3b adds mapping counts and Task 6 adds scored counts to their own outputs.

### Enlarge the pool for simulations

- [ ] **Plan extra variants before scoring.** Task 7 asks whether the strongest call in a
  particular set is unusual for a search of that size. A 50-variant background cannot supply
  a draw of 147 distinct variants for chr15. Even a pool of 147 would yield only one possible
  set. For each run and set, count required members per MAF bin, distance bin and variant
  class (SNV or indel). Match variant class because a broader score distribution can dominate
  the maximum. Compare those requirements with base availability and plan extra neighbours
  within the scoring budget. Also account for Task 9's synthetic sets at the control loci.
- [ ] **Keep the two uses separate.** Mark base variants with `is_base_background` and retain
  that flag when expanding the pool. Task 6 uses only the base sample for local ratios.
  Tasks 7 and 9 may draw from the full scored pool at their respective loci. Score each
  allele once per condition and reuse scores across draws. Sampling without replacement
  applies within a draw. Variants may recur across draws. If the pool cannot support varied
  matched sets, report the missing percentile or infeasible scenario and its reason.
- [ ] **Test and freeze the choices.** Test complementary EAFs, exact bin edges, overlapping
  memberships, the 29/14/7 allocation, the 41-variant shortfall and stability of the base sample
  under input shuffling and pool expansion. Record the bins, shortfall policy, seed procedure
  and extra pool budget in the protocol before running controls.

### Publish the selection in the source build

- [ ] Write `selected.parquet` containing all qualifying membership rows and the chosen
  background rows. Preserve the [A0a] columns and add a stable `source_id` per GWAS allele
  key, role, source MAF, distance, bin labels, variant class and `is_base_background`.
  Keep run-specific values for shared alleles. Count distinct source IDs when reporting
  background sizes. Copy the source build and `HarmonizationInfo` to the directory metadata.
- [ ] Include `background_counts.parquet` and `status.parquet` in the same directory.
  Test that a locus with no qualifying set retains its status and contributes no selected rows.
  Verify and commit the selection Task.

## Task 3b — Lift and harmonize selected variants against hg38 [A2]

**New build-system Tasks** — `FineMapVariantsToHg38Task`

**Files** — Create `A/to_hg38.py` and `T/test_to_hg38.py`. Reuse the Task 2 harmonizer changes.

- [ ] Test native hg38, a synthetic reverse chain, allele swap, panel-resolved anchored indel, unresolved palindrome at either stage, restored memberships, metadata, empty sets and collisions before and after orientation.

```python
# test_swaps_once_and_preserves_posterior
assert swapped["beta_alt"] == pytest.approx(-0.4)
assert swapped["eaf"] == pytest.approx(0.8)  # input 0.2
assert swapped["maf"] == pytest.approx(0.2)
assert (swapped["alpha"], swapped["pip"]) == (0.3, 0.6)
assert unresolved["beta_alt"] is None and not unresolved["sign_trusted"]
assert mapped_base_ids == selected_base_ids - failed_base_ids
```

- [ ] Implement `FineMapVariantsToHg38Task.create(selected: Task, *, fasta: Task, panel: Task, ancestry: PanelAncestry, chain: Task | None, options: MappingOptions)`.
  Read the [A1] selection through `fetch`. Keep only liftover and genome-reference harmonization
  settings in `MappingOptions`. Preserve the supplied sample and bin assignments even when
  an allele swap changes EAF. Record failed background variants without drawing replacements.
- [ ] Collapse selected rows by `source_id` within each GWAS after checking allele, beta and EAF agreement. Retain the supplied source ID and separate memberships. Require reference-oriented input metadata. Resolve hg38 FASTA/panel via `resolve_harmonized_build` and `resolve_panel_af_col`. Proposed European panel is gnomAD v4.1 genomes `nfe` (`nfe_nwe` is v2 only). Use `UCSC_HG38_INDEXED_FASTA` and the processed hg19-to-hg38 chain for b37. Native hg38 skips only liftover.
- [ ] Call `liftover_variants` with `keep_failed=True`. Separate failures and exact destination duplicates before `resolve_chromosome_rows`, which requires unique inputs. Apply `resolve_column_rules`, `count_trust_evidence_genome_wide`, `decide_trust`, `ChromosomeContext` and `PanelTable` to mapped unique rows per GWAS. Keep standard thresholds and log counts. Inspect `DROP_REASON_COL`, reject every oriented collision and check full NEA with `reference_matches`. Let the harmonizer resolve indels and flip statistics.
- [ ] Join back by source ID. Write `memberships.parquet` with original keys, roles, source `maf`, matching bins, `is_base_background`, unchanged posterior and hg38 `variant_id=chrom:pos38:ref:alt`, ref=NEA, alt=EA. Use harmonized beta only if both stages trust the sign. Store hg38 metadata naming ref and pos38. Write `status.parquet` and `failures.parquet` by source, stage and reason for background losses. For any qualifying member loss log structured `failed_mapping` diagnostics and raise before scoring. Test both roles, including mixed roles. Failed scratch output cannot serve as a report.
- [ ] Carry forward empty-locus statuses. Write a new `background_counts.parquet` in the mapped
  asset with the [A1] counts plus retained and lost counts by source bin. Test with a synthetic
  [A1] directory that a failed base variant reduces the mapped count by one and leaves the
  upstream asset unchanged.
- [ ] Verify and commit.

## Task 4 — Verify the client and freeze the panel [B]

**New build-system Tasks** — `AlphaGenomeConditionsTask`, `AlphaGenomeClientProbeTask`

**Files** — Modify `pyproject.toml`, `pixi.lock` and the AlphaGenome constants. Create `A/client.py`, `A/conditions.py`, `R/conditions.py`, `X/probe_client.py`, `X/protocol.md` and `T/test_conditions.py`.

- [ ] Test a fake catalogue, unsupported and duplicate CURIEs, and a small synthetic client response with two strands, versioned IDs and gene-free ATAC rows.

```python
# test_condition_contract
with pytest.raises(ValueError):
    AlphaGenomeCondition(curie="CL:1", label="invalid", lineage="immune")
assert normalized["gene_id"].drop_nulls().unique().to_list() == ["ENSG000001"]
assert normalized["raw_score"].to_list() == pytest.approx([0.2, -0.1, 0.4])
```

- [ ] **S1.** Pin `alphagenome = ">=2.1.0,<3"` under `[tool.pixi.feature.analysis.pypi-dependencies]`. Refresh the lock with `pixi r pixi lock`, inspect protobuf/grpcio changes and run `pixi r python -m pytest --typeguard-packages=mecfs_bio test_mecfs_bio/unit -q`. Resolve compatibility before proceeding.
- [ ] Implement ABC `VariantEffectScorer.score(variants: pl.DataFrame, conditions: tuple[AlphaGenomeCondition, ...], *, api_key: Secret) -> pl.DataFrame` and stateless default `AlphaGenome2ApiScorer`. Call v2 `score_variant` for one hg38 variant and condition on the 1 Mb reference interval. Explicitly select SC_GENE_EXPRESSION (GeneMaskLFCScorer, DIFF_SUM), SC_GENE_EXPRESSION_ACTIVE (GeneMaskActiveScorer) and SC_ATAC (CenterMaskScorer, 1201 bp, DIFF_LOG2_SUM). Convert `tidy_scores` at the boundary. Retain variant ID, condition, scorer, track, strand, imputation mode, full and stable Ensembl IDs, gene name and raw score. Validate ID normalization and reject ambiguous duplicates.
- [ ] **S1–S3, S6.** Verify permitted use before live calls and record separate publication/attribution restrictions. Use `pixi r python experiments/codex/alphagenome/probe_client.py` to build a catalogue snapshot Task and a bounded `AlphaGenomeClientProbeTask` with one runner call. Check one non-DecodeME example first, then time about 100 calls sequentially and with modest concurrency. Record client version, scorer settings, coordinate conventions, returned columns, expected 14 expression channels, observation/imputation and quota failures. Stop on incompatible semantics. Keep publication disabled if terms are unclear.
- [ ] Define frozen `AlphaGenomeCondition(curie: str, label: str, lineage: ConditionLineage)` with numeric `UBERON:…_CL:…` validation, and `AlphaGenomeConditionsTask` with injected catalogue provider. Validate the immutable tier-1 tuple against its Parquet snapshot. Cover the sketch's roughly 30 conditions, including chondrocytes, monocytes and macrophages. Document availability for NK, MAIT, microglia, hypothalamic neurons and skeletal muscle. For Q3 retain all compatible channels and report imputation unless the probe invalidates this assumption.
- [ ] Freeze the panel hash, matching bins, budget, batch sizing, thresholds, tie rules, benchmark scenarios, control allele orientations and pass criteria in the assets and protocol before inspecting ranks. Verify and commit.

## Task 5 — Bound interrupted work with ordinary Task assets [B]

**New build-system Tasks** — `AlphaGenomeRequestsTask`, `AlphaGenome2ScoreVariantsTask`, `CollectAlphaGenomeScoresTask`

**Files** — Create `A/requests.py`, `A/score_variants.py`, `A/collect_scores.py`, `G/alphagenome_asset_generator.py`, `T/test_scoring.py` and `T/test_scoring_restart.py`.

**One graph, one invocation.** Construct the entire graph from configuration alone. The request list is an intermediate asset built within that invocation. No pre-run, generated manifest in the checkout, outside counting script, nested runner call or dynamic Task creation.

```text
[A0a] fine-map table
        |
        v
[A1] selected source alleles + sampling counts
        |
        v
[A2] hg38 memberships + frozen panel + catalogue
                   |
                   v
           unique request table + budget check
                   |
        +----------+----------+
        v          v          v
     batch 0    batch 1  ... batch N-1
        +----------+----------+
                   v
           validated score asset --> [C]
```

- [ ] Test duplicate alleles across priors and roles, zero requests, more batches than requests, uneven division, missing and duplicate responses, budget overflow and permanent vs transient errors. Exercise real `SimpleRunner` with temporary store and trace, a dummy credential, and a fake that fails in the second nonempty batch. Use fresh runner state on retry.

```python
# test_partitions_cover_exact_request_union
assert sorted(requests_sent) == sorted(unique_expected_pairs)
assert max(batch_sizes) - min(batch_sizes) <= 1
# test_restart_reuses_completed_asset
assert completed_pairs.isdisjoint(retry_requests)
assert final_rows.equals(uninterrupted_rows)
assert not over_budget_requests
```

- [ ] Define frozen `ScoreBudget(max_calls: int, calls_per_task: int)` with positive values set from S2/S4. Compute `N = ceil(max_calls / calls_per_task)` at graph construction. Example only, a 30,000-call allowance and 250 calls per Task give 120 Tasks. The sketch's 21,180 estimate excludes extra fits and pools. Price each planned scope separately. Do not silently shrink the panel or sample members.
- [ ] Implement `AlphaGenomeRequestsTask.create(mapped: Task, catalogue: Task, *, panel: tuple[AlphaGenomeCondition, ...], budget: ScoreBudget, control_review: Task | None = None)`. Cross unique alleles with the frozen panel. Sort distinct (variant_id, condition) pairs, assign zero-based row number modulo N and write `requests.parquet` plus counts, pool breakdown and projected runtime. If the union exceeds the configured logical request limit, log demand and allowance and raise before any dependent score Task runs. Report retry attempts separately. Never truncate.
- [ ] Implement `AlphaGenome2ScoreVariantsTask.create(requests: Task, *, batch_index: int, scorer: VariantEffectScorer = AlphaGenome2ApiScorer())`. The generator constructs all N siblings, each with a distinct ID including request configuration, client/scorer revision and batch index. Read only assigned rows. Emit typed empty files without fetching a key for an empty slice. Otherwise fetch `wf.credential("ALPHAGENOME_API_KEY")`, group by condition and retry only UNAVAILABLE, RESOURCE_EXHAUSTED and DEADLINE_EXCEEDED via a translated transient exception and `call_with_retries`. Propagate other errors.
- [ ] Write scores, per-request completion records and provenance only into that batch's scratch directory. A successful request with no eligible gene still needs a completion record. A failed Task publishes nothing. Keep `SimpleRunner.run(incremental_save=True)` so `topological_scheduler.py` saves the trace after each completed Task. After interruption, rerunning the same target can repeat the unfinished batch, never depending on its old scratch directory. No scheduler or sandbox changes.
- [ ] Implement `CollectAlphaGenomeScoresTask.create(requests: Task, batches: tuple[Task, ...])`. Require exact one-to-one completion coverage and valid scorer/channel keys. Stream the long scores to partitioned Parquet. Record dates per batch, client version, model identifier if exposed, explicit settings, panel hash and refresh revision in JSON. Preserve provenance across restarts. A cache hit cannot detect server changes. Bump the refresh revision to request a new score series.
- [ ] Verify and commit. Confirm that a threshold-only change reuses scores and a changed panel invalidates them.

## Task 6 — Compute calls and posterior summaries [C]

**New build-system Tasks** — `AlphaGenomeCredibleSetSummaryTask`

**Files** — Create `A/channels.py`, `A/summary.py`, `T/test_summary.py`.

### How to read a credible-set summary

Suppose SuSiE has narrowed an association down to two plausible variants, A and B.
AlphaGenome predicts that A changes the expression of gene X in monocytes. How much
support does that give us for a mechanism involving gene X? The answer depends on how
much of the fine-mapping evidence points to A, whether the predictions agree on the
direction of the change, and how often nearby variants produce a similar prediction.

`AlphaGenomeCredibleSetSummaryTask` brings together the credible-set memberships and
allele orientations from Task 3b with the scores from Task 5. Its main output is one row
per **fine-mapping run, locus, credible set, gene and condition** in `pairs.parquet`.
Task 7 uses those rows to rank candidate mechanisms. The example below follows one row
for gene X in monocytes and explains the numbers in the test.

#### What counts as a predicted effect?

AlphaGenome can return several predictions for the same gene in the same cell type.
Each channel represents a particular measurement context, such as an assay chemistry
and strand. For each channel on the gene's strand, pair two scores for the same allele,
condition and Ensembl gene ID.

- `SC_GENE_EXPRESSION_ACTIVE` estimates how strongly the gene is expressed for the
  more highly expressed allele. We use it to screen out channels where the model
  predicts little expression.
- `SC_GENE_EXPRESSION` estimates the change in expression from REF to ALT on a natural
  log scale. A positive value means ALT raises predicted expression.

A **call** means at least one channel passes both thresholds. Its active score must
exceed 1.25 and the absolute expression change must exceed 0.10. Both comparisons are
strict. Assume every channel below has an active score of 2.

| Variant | Expression changes | Mean across expressed channels | Passing changes | Selected change |
|---|---|---:|---|---:|
| A | +0.30, −0.20, +0.05 | +0.05 | +0.30, −0.20 | +0.30 |
| B | +0.10 | +0.10 | None | — |

For A, the largest absolute passing change is +0.30. Only one of the two passing
channels agrees with its sign, so channel agreement is 0.5. Keep that warning alongside
the selected channel and its observed or imputed status in `calls.parquet`. For B, the
change lands exactly on the cutoff, so B receives no call.

Why also keep the mean? Always choosing the largest change would exaggerate the typical
effect across channels. A's three predictions average to +0.05 because the first two
partly cancel. B still contributes +0.10 to the continuous calculation even though it
misses the call threshold. This lets us see effects that a yes-or-no summary would hide.

#### How much support comes from the credible set?

SuSiE assigns each variant a posterior weight, alpha, for the particular signal being
fine-mapped. We use that signal's weights because the same variant can belong to more
than one credible set with different weights. In this example A and B account for
0.90 of the original posterior mass. Record the remaining 0.10 as `dropped_mass`.
Dividing each alpha by 0.90 gives weights conditional on the causal variant being in
this set.

| Variant | Original alpha | Within-set weight | Contribution to expected effect | Contribution to call probability |
|---|---:|---:|---:|---:|
| A | 0.72 | 0.80 | 0.80 × 0.05 = 0.04 | 0.80 |
| B | 0.18 | 0.20 | 0.20 × 0.10 = 0.02 | 0 |
| **Total** | **0.90** | **1.00** | **0.06** | **0.80** |

The **expected effect** averages the channel means over uncertainty about which variant
is causal. The **call probability** tells us that 80% of the within-set weight falls on
variants called for gene X in monocytes. It does not give an 80% probability that gene X
causes disease.

For the condition-wide question in `sets.parquet`, ask whether each variant has a call
for **any** gene in monocytes. If A is also called for gene Y, it still contributes its
weight only once. With no calls for B, the any-gene probability remains 0.80.

#### Does higher expression go with higher or lower risk?

For each called variant, compare the selected expression change with that variant's
GWAS effect for the same ALT allele, `beta_alt`. If both signs agree, higher expression
goes with higher risk under the hypothesis that this variant is causal. Opposite signs
suggest lower risk. Using each variant's own GWAS effect accounts for the possibility
that different ALT alleles tag opposite sides of the same association.

Average these +1 and −1 directions using only the weight of called variants with trusted
signs. A has positive beta and a positive selected change. It is the only contributor,
so the direction is +1. Report the contributor count (one) and trusted called weight
(0.80) alongside it. The +1 tells us nothing about agreement between multiple variants,
and A's channels still disagree. If A's strand were unresolved, its call and channel
mean would remain usable, but the set direction would be unknown.

#### How common is this prediction nearby?

Compare the call probability with the fraction of distinct scored **base background**
variants called for the same gene and condition. Task 3a chose these neighbours to
match the locus. Including extra variants selected for simulations would change that
comparison. Suppose none of nine neighbours receives a call. Adding a half call and
one observation gives a smoothed rate of `(0 + 0.5) / (9 + 1) = 0.05`, so the local
ratio is `0.80 / 0.05 = 16`. Show the counts next to the ratio. With only nine
neighbours the estimate is sensitive to a single call. With no scored neighbours,
leave the ratio unavailable. The ratio describes local specificity and carries no p-value.

#### What could change the interpretation?

- **Coverage.** If the model returned the gene but no channel was expressed enough,
  the mean is zero by definition. If gene X fell outside B's prediction window, its
  effect for B is unknown. Under the proposed coverage rule, report 0.80 covered weight
  and A's partial contribution of 0.04, and withhold the full-set rank. A missing
  response to a scoring request is a Task 5 error.
- **Thresholds.** Reuse the scores with the effect cutoff lowered to 0.05. B now passes.
  Its negative beta and positive expression change give direction −1. Call probability
  rises to 1.00 and direction falls to `0.80 − 0.20 = 0.60`. The expected effect stays
  at 0.06 because the expression filter has not changed.
- **Variant class and concentration.** Repeat with SNVs alone to see whether an indel
  drives the result. Recompute weights for the retained subset and record an empty
  subset in `status.parquet` if necessary. Show set size, purity, top weight, top-five
  weight and the number of members needed to reach half the mass so readers can tell
  how much the result depends on a few variants. Compare these before and after mapping
  to catch unintended changes in membership.

### Implementation checklist

- [ ] Use weights 0.72 and 0.18, beta signs + and −, active scores 2, and strand-compatible expression channels [0.3, −0.2, 0.05] and [0.1]. Add a second called gene on the first variant. Exercise equality at both thresholds, opposite strands, no expressed channels and missing sign.

```python
# test_expected_effect_uses_all_expressed_channels
assert row["expected_effect"] == pytest.approx(0.06)
assert row["call_probability"] == pytest.approx(0.8)
assert row["channel_agreement"] == 0.5
assert row["direction"] == 1
assert row["local_ratio"] == pytest.approx(16.0)  # k=0, B=9
assert set_row["any_gene_probability"] == pytest.approx(0.8)
assert set_row["dropped_mass"] == pytest.approx(0.1)
```

- [ ] Implement `summarize_channels(scores: pl.DataFrame, *, tau_s: float, tau_a: float) -> pl.DataFrame`. Join paired heads on allele, condition, stable gene, track and strand. Require protein-coding genes and matching gene strand using matched GENCODE annotation or verified client metadata. Keep ATAC separate. Fail on unpaired heads. Use strict active > 1.25 and absolute effect > 0.1. Average **all** expressed scores, zero for observed genes with no expressed channels. Select the largest absolute passing effect, breaking ties by track ID, and compute passing-channel sign agreement.
- [ ] Implement `AlphaGenomeCredibleSetSummaryTask.create(mapped: Task, scores: Task, *, tau_s: float = 0.1, tau_a: float = 1.25, snv_only: bool = False)` with annotation dependency if needed. Normalize alpha once per retained set, fail on zero total and report excluded mass. Join memberships many-to-one per gene/condition. Sum weighted channel means and call indicators. For any-gene probability take the per-variant maximum indicator first.
- [ ] Compute direction as the called, signed-mass-weighted average of sign(beta_alt) times sign(selected score). Return null with no signed mass. Report trusted count and mass. Use `P(call) * (B + 1) / (k + 0.5)` for local specificity, where B counts distinct scored base background variants and k counts those called for this gene and condition. Retain both counts. For B=0 report unavailable. Keep missing gene-window coverage distinct from a measured zero. Proposed conservative rule for incomplete member coverage is to report covered mass and partial contributions, withholding full-set ranks for that pair. Test and freeze the rule before controls.
- [ ] Extend the [A2] background counts with distinct scored alleles per bin and condition in the summary’s own `background_counts.parquet`. Flag composition shortfalls. Write `calls.parquet`, `pairs.parquet`, `sets.parquet` and `status.parquet`. Carry locus ID, tier, run ID and applicable set ID, lineage, pair count, purity, size, top weight, top-five mass, members reaching 50%, dropped mass, coverage and background counts. Compare concentration before and after mapping. Make the 0.05 sensitivity and SNV-only reruns consume the same scores. Test all-indel sets as explicit empty subsets.
- [ ] Verify and commit.

## Task 7 — Publish both rankings and matched maxima [C]

**New build-system Tasks** — `AlphaGenomeRankingTask`

**Files** — Create `A/rankings.py`, `A/matched_maxima.py`, `T/test_rankings.py`.

### How to read the two rankings and matched maxima

Suppose the two most plausible variants in a credible set both predict a modest change
in the expression of gene X. A third variant has little fine-mapping support but predicts
a much larger change in gene Y. Which gene should we investigate first?

`AlphaGenomeRankingTask` gives the reader two ways to answer that question. It uses
Task 6's `pairs.parquet` to find gene–condition pairs supported by a large share of the
posterior weight. It also looks back at the individual predictions in `calls.parquet`
to find large effects that averaging over a credible set can obscure. For each run and
credible set, compare the same eligible pairs across the complete tier-1 panel. A gene
can appear more than once if it has a predicted effect in several cell types.

#### Why can the rankings disagree?

Consider a new example with three variants. The column headings give their normalized
SuSiE weights. Each cell shows the predicted expression change from REF to ALT. To keep
the arithmetic simple, assume one expressed channel per variant and gene–condition pair,
with complete coverage. A change must exceed 0.10 in absolute value to count as a call.

| Gene and condition | A (60%) | B (35%) | C (5%) |
|---|---:|---:|---:|
| X in monocytes | +0.20 | +0.20 | 0.00 |
| Y in B cells | 0.00 | 0.00 | −0.90 |
| Z in monocytes | +0.08 | +0.08 | +0.08 |

**Distributed evidence.** How much posterior weight falls on variants called for each
pair? For X, both A and B pass, giving a call probability of `0.60 + 0.35 = 0.95`.
For Y, only C passes, giving 0.05. Rank pairs by decreasing call probability, using
the larger absolute expected effect to break ties. Keep the signed expected effect
visible even for Z, where all three predictions fall below the call threshold.

**Single-variant evidence.** What is the largest absolute change predicted by any
called member? For X the peak is 0.20. For Y it is 0.90, so Y ranks first in this view.
Multiplying by C's weight would shrink its contribution to the expected effect to
`0.05 × −0.90 = −0.045`. Keeping a separate peak ranking lets us see that large
prediction while still showing how little posterior weight C carries.

| Pair | Call probability | Expected effect | Distributed rank | Largest absolute call | Peak rank |
|---|---:|---:|---:|---:|---:|
| X in monocytes | 0.95 | +0.190 | 1 | 0.20 | 2 |
| Y in B cells | 0.05 | −0.045 | 2 | 0.90 | 1 |
| Z in monocytes | 0.00 | +0.080 | 3 | — | — |

Read `distributed.parquet` alongside the contributing alleles. A alone accounts for
`0.60 / 0.95`, about 63% of X's called weight. A single variant carrying 95% could
have produced the same call probability. The contributor count and largest share
distinguish those cases. Also check how many contributors have trusted directions.

In `peaks.parquet`, keep C's signed score of −0.90. It predicts that ALT lowers Y's
expression. If C's GWAS sign is untrusted, the peak remains visible and the direction
relative to disease risk stays unknown. The winning channel, its imputation status,
agreement across channels and the indel flag help readers judge the prediction.
For X, A and B tie at 0.20. A stable allele ID determines which one is displayed,
without giving it extra scientific weight.

#### Why compare maxima from matched sets?

Finding one large prediction gets easier as we examine more variants. For example,
the chr15 set gives us 147 opportunities to find a large effect for a given gene and
condition. Comparing its winner with a single randomly chosen neighbour would give
the credible set a substantial advantage. Task 6's local ratio tells us how often
neighbours pass a threshold. Here we want to know how large the **strongest** call
gets when we give the neighbours the same number of opportunities.

1. **Build a comparable set.** Use the full scored background pool from Task 3a,
   including the extra neighbours reserved for simulations. Match the individual
   credible set being ranked. For example, if A and B are SNVs in one MAF and distance
   bin and C is an indel in another, draw two distinct SNVs from the first bin and
   one indel from the second. Matching the union across priors would change the size
   and composition of the search.
2. **Repeat the selection.** For Y in B cells, apply the same expression filter and
   call threshold to the sampled variants. Use the largest absolute passing channel
   score for each variant, then take the largest across the three variants. A fully
   observed draw with no calls contributes zero. A draw where Y falls outside a
   variant's prediction window has missing coverage. Record the mismatch and exclude
   it from the comparison.
3. **Repeat for 1,000 seeded draws.** A variant may recur across draws but can occur
   only once within a draw. Reuse the scores from Task 5. The simulation makes no new
   AlphaGenome requests.

#### How unusual is the winner across the whole search?

The example above holds Y and B cells fixed. But we found that pair by looking across
many genes and conditions. For the overall peak winner, also let **each background
draw choose its own winning pair** across the same search. A draw might have a peak
of 0.40 for Y in B cells and 1.10 for X in monocytes. That draw falls below the
observed 0.90 in the first comparison and exceeds it in the second.

Suppose all 1,000 draws have comparable coverage. The following illustrative counts
show how to read the percentiles in `maxima.parquet`.

| Maximum taken within each draw | Below 0.90 | Equal to 0.90 | Above 0.90 | Percent strictly below |
|---|---:|---:|---:|---:|
| Y in B cells only | 500 | 300 | 200 | 50% |
| All eligible genes and conditions | 120 | 180 | 700 | 12% |

Only draws **strictly below** the observed peak count toward the percentile. Ties
stay in the denominator. Here half the draws produce a smaller peak for Y in B cells,
but only 12% produce a smaller winner across the whole search. A peak at least as
large as 0.90 is common when we search this many pairs.

Report the search size, seed, pool size, usable and distinct draw counts, and reasons
for failed matches. If the pool contains no suitable indel for C, or every draw must
reuse exactly the same three variants, leave the percentile unavailable and explain
why. Likewise, Z has no observed peak to compare. The raw rankings remain useful
when a matched comparison is unavailable.

These percentiles describe the sampled neighbourhood. Matching on frequency,
distance and variant class leaves differences in linkage disequilibrium and regulatory
context. Neither percentile supplies a p-value or a probability that Y is causal.

### Implementation checklist

- [ ] Construct a low-weight 0.9 peak competing with two 0.2 calls carrying more total mass. Include a tie, a no-call pair, one untrusted peak, a zero-call background draw and a deficient indel stratum.

```python
# test_rankings_disagree_for_lone_peak
assert distributed_winner == "convergent"
assert peak_winner == "singleton"
assert no_call_peak is None
# test_strict_matched_percentile
assert percentile == 50.0  # 500 below, 300 tied, 200 above
assert repeated_draw_ids == original_draw_ids
assert deficient_percentile is None
```

- [ ] Implement `AlphaGenomeRankingTask.create(summary: Task, mapped: Task, *, draws: int = 1000, seed: int)`. Sort distributed evidence by descending call probability then absolute expected effect. Independently sort single-variant evidence by maximum absolute passing effect. Keep null peaks when uncalled. Use stable IDs for display ties. Record contributing alleles, weights, largest share of called mass, trusted count and winning allele's raw and normalized alpha, PIP, signed score, direction, channel, imputation mode, agreement and indel flag.
- [ ] Implement `matched_maxima(members: pl.DataFrame, pool: pl.DataFrame, calls: pl.DataFrame, *, draws: int, seed: int) -> pl.DataFrame`. Reuse scored local background. Sample without replacement within each draw matching the individual credible set’s size and joint source MAF, distance and variant-class counts from Task 3a. Require comparable gene coverage. Repeat the same selection for each pair and the overall search across genes and conditions. Use zero only for fully observed no-call draws. Report percentage strictly below the observed peak, seed, pool size, distinct draws and failures. Leave null with reason for no peak, insufficient coverage, infeasible strata or no variation in matched sets. Never substitute filtered panel scores.
- [ ] Write `distributed.parquet`, `peaks.parquet` and `maxima.parquet` with search size and set context. Verify and commit.

## Task 8 — Compare runs and wire one pilot graph

**New build-system Tasks** — `CompareAlphaGenomeRunsTask`

**Files** — Create `A/compare_runs.py`, `D/alphagenome_pilot.py`, `T/test_compare_runs.py`, `T/test_pipeline.py`. Extend `G/alphagenome_asset_generator.py`.

### How to compare the same locus across fine-mapping runs

Suppose gene X in monocytes tops the distributed ranking under the uniform prior.
Does it still lead when SuSiE uses an external or internal PolyFun prior? If it does,
are the same variants responsible, and do they still suggest the same direction of
effect on risk?

Task 7 gives us rankings **within** a credible set. `CompareAlphaGenomeRunsTask`
puts the evidence from different fits side by side. To understand what changed, we
first need to establish which variants the fits share. We can then follow a particular
gene and condition across those fits, even when it drops out of the top few places.

#### Which credible sets should we compare?

SuSiE assigns labels such as L2 and L5 within a fit. Changing the prior or filtering
can change those labels. Two sets called L2 can cover different parts of a locus,
while L2 in one run and L5 in another can contain many of the same variants.

Consider two hypothetical runs at one locus. Each letter stands for a distinct
hg38 allele identified by chromosome, position, REF and ALT. The numbers are the
within-set weights from Task 6. A dash means the allele is outside that set.

| Run | Set | A | B | C | D |
|---|---|---:|---:|---:|---:|
| Uniform, standard filtering | L2 | 0.60 | 0.20 | 0.20 | — |
| External PolyFun, standard filtering | L5 | 0.15 | 0.45 | — | 0.40 |

The intersection contains A and B. The union contains A, B, C and D. The two shared
alleles carry 80% of the uniform set's weight and 60% of the PolyFun set's weight.
This is why it helps to inspect the weights alongside the membership lists. The
same two alleles are present, but the fit now gives B three times as much weight as A.

Record the intersection and union for every pair of sets across runs at the locus in
`overlap.parquet`. Keeping all overlaps lets us see several situations that choosing
just the closest match would hide.

- **Possible split.** Suppose PolyFun also reports L7 containing C and E. Uniform L2
  now overlaps both L5 and L7. Keep both comparisons so we can see where C went.
- **Possible merge.** Viewed in the reverse direction, two PolyFun sets overlap a
  single uniform set. These flags describe shared membership. Even one shared allele
  can create an overlap, so inspect its weight before interpreting a split or merge.
- **No counterpart.** If no set in the other run shares an allele, keep the unmatched
  set visible. Distinguish this from a run where SuSiE reported no credible set or
  where every set fell below the purity threshold. The input and mapping status tables
  preserve those distinctions even when there are no ranking rows to join.

#### What changed for gene X?

Return to L2 and L5. Assume AlphaGenome calls A and B for gene X in monocytes, with
selected expression changes of +0.30 and −0.20 respectively. Both have trusted,
positive GWAS effects for ALT. Consequently A suggests higher expression goes with
higher risk, while B suggests the opposite. Neither C nor D receives a call for X.

| Evidence for X in monocytes | Uniform L2 | External PolyFun L5 |
|---|---:|---:|
| Call probability | 0.60 + 0.20 = 0.80 | 0.15 + 0.45 = 0.60 |
| Largest contributor to called weight | A (75%) | B (75%) |
| Direction agreement | (0.60 − 0.20) / 0.80 = +0.50 | (0.15 − 0.45) / 0.60 = −0.50 |
| Strongest single prediction | A (+0.30) | A (+0.30) |

The strongest prediction is unchanged. The variant carrying most of the called
weight switches from A to B, and the weighted direction reverses. Looking only at
the peak would miss both changes. If either run lacks trusted direction evidence,
leave that direction unknown and withhold the reversal flag.

Ranks also depend on the competition. Suppose the only other eligible pair is gene Y
in B cells, called for B and D. Its call probability rises from 0.20 to 0.85. X moves
from first to second in the distributed ranking. Compare both ranks and the underlying
scores so readers can tell whether X weakened, a competitor gained support, or both.

Use the stable Ensembl gene ID and condition CURIE to line up rows in
`comparison.parquet`. Keep run and set IDs on both sides. Hold the panel, thresholds
and variant restrictions fixed when comparing priors. For chr20, compare standard
and strict filtering within each prior separately. A change under PolyFun tells us
how sensitive the result is to the prior. The runs reuse GWAS data and AlphaGenome
predictions, so agreement cannot count as independent replication.

Use `loci.parquet` and the consolidated status table to check that every requested
locus and run is accounted for. For example, if a chr6 locus has a uniform set but
no PolyFun set, report PolyFun support as unavailable. A call probability of zero
would instead mean that a set was evaluated with adequate coverage and none of its
posterior weight fell on called variants.

### How the pilot fits into one build graph

The comparison above uses A and B twice, with different weights. AlphaGenome only
needs to score each allele once per condition because the prior affects the weights
we apply afterwards. This separation determines how we connect the Tasks.

`generate_alphagenome_assets` constructs the Tasks and returns them together as an
`AlphaGenomeGroup`. For DecodeME, one group covers all six loci and their requested
fits. The diagram shows the main dependencies within that group.

```text
SuSiE runs across loci, priors and filters
                |
                v
        Fine-map table (2)
                |
                v
    Select members and background (3a)
                |
                v
      Map alleles to hg38 (3b)
                |
                v
    Requests and scoring batches (5) <---- Control review (10)
                |
                v
        Collected scores (5)
                |
                v
    Summaries per analysis (6) <---------- Mapped memberships (3b)
                |
                v
    Rankings per analysis (7) <---------- Mapped memberships (3b)
                |
                v
          Compare runs (8) <------------- Fine-map table (2)
                           <------------- Mapped memberships (3b)
```

Task 5 deduplicates the union of requests. In the four-allele example, one condition
requires four member requests across the two sets, even though there are six membership
rows. Task 6 joins the scores back to the mapped memberships so A contributes 0.60 in
L2 and 0.15 in L5. The default, lower-threshold and SNV-only summaries all read the
same score asset. Task 8 also reads the original table and mapped memberships directly
so it can reconstruct overlap and account for missing sets.

The IBD and height controls each use a separate group in the same graph. Task 9's
benchmark can read DecodeME weights directly from the fine-map table while it tests
recovery using control scores. Task 10's control review then feeds the DecodeME request
Task. This ordering allows the benchmark to finish before any DecodeME scoring starts.

The generator declares every dependency and scoring batch up front. Task 10 invokes
the runner once with the report as its target. Changing a summary threshold reuses
the scores. Changing the hg38 reference panel reuses the source-build selection.
Changing the sampling bins requires a new selection and mapping. The offline test
checks these boundaries with synthetic inputs and a scorer that records the requests
it receives.

### Implementation checklist

- [ ] Exercise [A0a] through [C] offline with two priors, changed labels, split/merged memberships, a direction reversal and an empty fit. Test that changing weights changes support while scoring the same allele once per condition.

```python
# test_compare_by_oriented_allele
assert (left_cs, right_cs) == ("L2", "L5")
assert left_support != right_support
assert absent_support is None
assert len(sent_pairs) == len(set(sent_pairs))
assert {"split", "merged", "changed_driver", "direction_reversal"} <= flags
```

- [ ] Implement `CompareAlphaGenomeRunsTask.create(table: Task, mapped: Task, rankings: tuple[Task, ...])`. Compute all pairwise set intersections and unions by hg38 allele in each locus, retaining unmatched sets and runs. Flag one-to-many and many-to-one overlap. Compare ranks, mass, drivers and direction by stable gene ID and condition. Write `overlap.parquet`, `comparison.parquet`, `loci.parquet` and consolidated status, including absent and filtered sets.
- [ ] Implement `generate_alphagenome_assets(table: Task, *, config: AlphaGenomeConfig, control_review: Task | None = None) -> AlphaGenomeGroup` in G. The frozen config holds reference Tasks, selection and mapping options, catalogue, panel, budget, scorer revision, seed and requested sensitivities. Wire the table to `SelectFineMapVariantsAndBackgroundTask`, then pass its output Task to `FineMapVariantsToHg38Task`. Return named selected, mapped, requests, batches, scores, summaries, rankings and comparison Tasks. Share one scoring union across the six DecodeME loci and all priors. Keep control traits separate. Assemble all terminal dependencies before invoking the runner.
- [ ] Test that changing only the hg38 panel reuses the cached selection while rebuilding the mapped asset. Changing the sampling bins must invalidate both. Verify and commit. Import the new assets through Pixi to catch wiring errors.

## Task 9 — Test target recovery at realistic resolution

**New build-system Tasks** — `ResolutionBenchmarkTask`

**Files** — Create `mecfs_bio/assets/gwas/alphagenome_controls.py`, `A/resolution_benchmark.py`, `T/test_resolution_benchmark.py`. Extend `X/protocol.md`.

### Can we still find a known target when many variants are plausible?

Suppose we recover ETS2 at the inflammatory bowel disease (IBD) control locus when
SuSiE places most of the weight on rs2836882. How much does that tell us about our
chances at a locus like DecodeME chr15, where the primary credible set has 147
members? Two things can go wrong. The known allele may carry so little weight that
its predicted effect contributes very little to the set summary. And with 146 other
variants to examine, a strong prediction for a different gene may win the peak ranking.

`ResolutionBenchmarkTask` lets us study both problems at a locus where we already
know which gene to look for. We keep the known allele in every synthetic set and
ask how often each of Task 7's rankings puts the target near the top. All numbers
in the worked examples below are illustrative.

#### Start with the original control fits

Run each control through the same selection, hg38 mapping, scoring and ranking
Tasks as DecodeME. For IBD, follow rs2836882 and ETS2 in monocytes and macrophages.
For height, follow rs2038740 and SCUBE3 in chondrocytes, including how SCUBE3 fares
against TCP11. Fix the expected alleles, stable gene IDs, conditions and directions
before looking at the rankings. Otherwise we could inadvertently pick the target
or cell type that happened to score best.

Save the target's rank under both methods in the original SuSiE fit. This gives us
a baseline for each locus. If the target already ranks poorly, investigate the
original fit and predictions before attributing the result to dilution. In particular,
check that the known allele entered the fit, survived mapping and was scored in the
expected condition. Adding the known allele to a synthetic set cannot repair a
missing baseline.

#### What changes between simulations?

| Scenario | What we give the synthetic set | What we learn |
|---|---|---|
| Equal weights | 25, 50, 100 or 150 members, all equally likely | How recovery changes as the number of competitors grows and each member's share shrinks |
| DecodeME weights | One actual normalized weight vector at its original length | How recovery changes when a few members carry more weight than the rest |

For example, to replay chr15 at the IBD locus, take the 147 weights from the
DecodeME fine-map table with `extract_weight_vectors`. Keep rs2836882 and draw
146 distinct neighbours from the scored **IBD** pool using Task 3a's MAF and
distance bins. Only the weights travel between loci. The variants, genes and
AlphaGenome predictions all come from the control locus. This is why we can run
the benchmark before requesting any DecodeME predictions.

#### One draw, worked through both rankings

Use a four-member example to see how placement matters. Suppose the normalized
weights are 0.60, 0.25, 0.10 and 0.05. The known allele calls ETS2 with a selected
score of +0.40. Neighbour A calls another gene with a score of −0.30. Assume these
are the only calls and both genes have complete coverage.

| Assignment | Known allele | Neighbour A | Neighbour B | Neighbour C |
|---|---:|---:|---:|---:|
| Known allele placed first | 0.60 | 0.25 | 0.10 | 0.05 |
| Example draw with the known allele placed third | 0.10 | 0.60 | 0.25 | 0.05 |

In the first row ETS2 wins the distributed ranking by 0.60 to 0.25. In the second
it loses by 0.10 to 0.60. ETS2 wins the peak ranking in both rows because 0.40
exceeds 0.30 in absolute value. Reassigning weights alone cannot change the peak
for a fixed set of scored alleles. Drawing a different neighbour with a stronger
call can change it.

Run two placement rules. First, always give the known allele the largest weight.
Second, sample its position with probabilities equal to the weights. In this example
it has a 60% chance of receiving the first weight and a 10% chance of receiving the
third. Randomly distribute the remaining weights among the sampled neighbours.
For equal weights, both rules give the known allele exactly the same share.

Repeat each scenario and placement 100 times with recorded seeds. Recompute Task 6's
summaries and Task 7's rankings from the cached control scores. A draw requires no
new SuSiE fit or API call. If the matched pool cannot supply enough distinct neighbours,
record the draw as infeasible instead of silently shrinking the set.

#### How do we count a recovery?

Task 7 ranks gene–condition pairs. Here we want to know how many **distinct genes**
a reader would have to examine to find the target. For each ranking separately,
keep each gene's best tier-1 condition using that ranking's score and tie rules.
If one competitor occupies the first three rows in three cell types, it counts as
one gene. If two genes are ahead of ETS2 and ETS2 ties another gene for places
three and four, record rank four. This is a top-five recovery and a top-three miss.
An alphabetical display order must never decide a hit.

Record whether the expected condition and direction agree separately. Finding
ETS2 in a different cell type can count as gene recovery while leaving the proposed
mechanism unsupported. A missing target or an absence of signal in an otherwise
feasible draw counts as a miss. Preserve the reason so a coverage problem can be
distinguished from a competitor outranking the target.

Keep individual results in `draws.parquet` and summarize them in `recovery.parquet`.
For example, if 10 of 100 draws are infeasible and 54 of the remaining 90 recover
the target in the top three, report 54/90 (60%) alongside the 10 infeasible draws.
If none are feasible, the recovery rate is unavailable. Compare each scenario with
the original rank and show the number of eligible genes. A top-five hit carries
little information when only five genes were eligible.

These repeats describe how the rankings behave around a particular control allele.
They do not reproduce the linkage disequilibrium that generated a real SuSiE fit.
The two published controls were selected for their known results. Repeating each
one 100 times still leaves us with two independent control loci.

### Implementation checklist

- [ ] Test ties at the third-place boundary, multiple conditions per gene, missing targets, all-zero evidence, insufficient matched variants and reproducibility. Assert repeated simulations never trigger scoring.

```python
# test_recovery_uses_worst_distinct_gene_rank
assert target_rank == 4 and not top_three and top_five
assert missing_target_hit is False and no_signal_hit is False
assert feasible + infeasible == 100
assert repeated_results.equals(results)
```

- [ ] Build Liu 2023 EUR IBD 21q22 and Yengo 2022 EUR height control inputs. Inspect the Liu b37 processed assets and Yengo raw asset plus `analysis/yengo_standard_analysis.py` column mapping. Verify source build, sample size, beta orientation and EAF. Add missing b37 conversion and genome-reference harmonization Tasks before calling `generate_assets_broad_ukbb_fine_map`. Resolve the two known variants to verified allele keys and freeze expected allele, gene ID, condition and direction. Use rsIDs for lookup and QC only. Select additional independently supported controls before ranks if available.
- [ ] Implement `ResolutionBenchmarkTask.create(mapped: Task, summary: Task, ranking: Task, decode_me_table: Task, *, seed: int, repeats: int = 100)` consuming each control’s original mapped members and expanded pool, channel summaries for all scored rows, and baseline rankings. Pass the DecodeME `SusieRunsToFineMapTableTask` directly as `decode_me_table`. In `execute()`, call `extract_weight_vectors` on its `variants.parquet` rows. This keeps the benchmark independent of the audit script and DecodeME scoring. Retain the actual fits as baselines. Plan the expanded local pools in [A1] before scoring. If unavailable, report infeasible draws.
- [ ] Run equal-weight sets of 25, 50, 100 and 150 plus actual normalized DecodeME vectors at original sizes. For each scenario place the known allele first and separately sample its rank by weight, randomly assigning remaining weights to local control variants matched using the source MAF and distance bins from Task 3a. Reuse the Task 6–7 kernels and score assets. For equal weights flag the two placements as equivalent.
- [ ] For each ranking take the best tier-1 condition per distinct gene and use worst tied rank. Write `recovery.parquet` and `draws.parquet` by control, scenario, placement and ranking. Include eligible gene count, rank, top-1/3/5 recovery, condition and direction agreement, changes from baseline and denominators. Separate infeasibility, mapping loss and ranking failure. Never count draws as independent loci or claim LD simulation.
- [ ] Verify and commit.

## Task 10 — Execute once and review in order

**New build-system Tasks** — `ControlReviewTask`, `AlphaGenomePilotReportTask`

**Files** — Create `X/run_pilot.py`, `X/pilot_review.md`, `A/pilot_report.py` and `T/test_pilot_report.py`.

### What happens when we run the pilot?

There are two decisions to make at different points in the pilot. **Can we trust
the implementation enough to score DecodeME?** We can check this against the
positive controls before spending any requests on DecodeME. **Are the resulting
hypotheses worth pursuing?** That requires reading the benchmark and the evidence
at each DecodeME locus. The two Tasks in this section support those decisions.

#### How can the controls run first in a single build?

`X/run_pilot.py` constructs the whole graph from Task 8 and asks the runner to
build the final report. The runner follows the dependencies back to the inputs.
The important ordering comes from which assets each Task needs.

| Step | Inputs needed | What becomes available |
|---|---|---|
| Prepare the controls and DecodeME inputs | Existing fine-mapping runs and reference assets | Control rankings and the DecodeME fine-map table, including its weights |
| Run the resolution benchmark | Scored control variants, their baseline rankings and DecodeME weights | Recovery results for each control and scenario |
| Review the controls | Original control rankings and benchmark results | A saved decision with diagnostics |
| Request DecodeME scores | Passing review, mapped DecodeME alleles, panel and catalogue | A deduplicated request table for the scoring batches |
| Assemble the report | Review, DecodeME rankings and cross-run comparisons | A shortlist with supporting evidence, uncertainties and an account of every locus |

The runner can select and map DecodeME variants while the control results are still
pending. It cannot issue a DecodeME scoring request until `ControlReviewTask` has
produced a passing decision. Control scoring has no such dependency. Task 9 needs
the DecodeME weights alone, so neither control waits for a DecodeME prediction.
The review changes whether work may proceed. All Tasks and dependencies are already
declared when the runner starts.

#### What does the control review check?

Use the expectations recorded in Task 4's protocol. At the IBD locus, check whether
rs2836882 is the leading alpha variant called for increased ETS2 expression in the
specified monocyte or macrophage conditions. At the height locus, check the prediction
for rs2038740 and increased SCUBE3 expression in chondrocytes, including the comparison
with TCP11. Inspect the supporting alleles and channels as well as the gene names.

For example, suppose the control expects the reported allele to increase expression,
but the selected ALT-versus-REF score is negative. First establish which allele the
control describes. If it is REF, a negative ALT-versus-REF score is consistent with
the expectation. If it is ALT, investigate the disagreement. Check the source alleles,
liftover, hg38 orientation and selected expression channel before drawing a conclusion.
The GWAS beta answers a different question about the allele's association with the
trait. Its sign is needed when translating an expression change into trait direction.

The review also checks that the benchmark accounts for each planned draw. Consider
three illustrative outcomes.

| Observation | Consequence |
|---|---|
| Both original controls pass. Of 100 planned draws, 90 are feasible and 10 have a documented matching shortfall. | All draws are accounted for. Show the shortfall alongside recovery. |
| Both original controls pass, but only 90 of 100 draws appear and the other 10 are unexplained. | Return `review_controls` and investigate the missing results. |
| The expected allele fails the frozen expression-direction check, even though its target ranks first. | Return `review_controls`. A high gene rank alone cannot establish correct orientation. |

If an original control fails or benchmark accounting is incomplete,
`ControlReviewTask` writes the decision and diagnostics as its completed asset.
The DecodeME request Task reads that asset, logs its ID and raises before sending
requests. The diagnostics survive the failed build because the runner has already
published the review. This also gives the offline test two observable outcomes to
check, a readable review and zero DecodeME requests.

Poor recovery in a fully accounted simulation is itself a result. Suppose both
controls pass on their original fits but the known genes rarely reach the top five
in 150-member sets. Record that limitation before reading the chr15 results. A
weak showing for a candidate in a 147-member set would then give us little reason
to rule it out. Choosing a recovery cutoff after seeing those results would obscure
the limitation the benchmark was designed to measure.

### How to read the pilot report

`AlphaGenomePilotReportTask` collects the evidence for review. Start with the
control findings and read the benchmark scenarios closest to each locus in both
set size and concentration of posterior weight. Then use the locus order in the
checklist below. For each locus, start with the standard uniform fit and consider
three questions.

1. **What supports the candidate?** Compare the two rankings. Identify the alleles
   responsible, their posterior weights, the predicted expression changes and the
   conditions in which they occur. Check whether the proposed trait direction rests
   on one trusted allele or several. Include the strongest competing explanation.
2. **What changes the interpretation?** Check the alternative priors, the lower
   effect threshold and the SNV-only analysis. For chr20 also inspect strict
   filtering. Look for a changed driver, a reversed direction, an imputed channel
   or missing coverage. Read any matched percentile in light of the size of the
   search and the number of distinct background draws.
3. **What evidence comes from elsewhere?** Check available colocalisation results,
   Mendelian randomization direction and gene rankings using stable identifiers.
   Distinguish a contradictory result from an analysis that was never available.
   Keep agreement between SuSiE priors separate from these external comparisons.

For example, the chr20 standard fit includes a singleton at 20:47743125 in the
planning data. If that allele receives a call, its within-set call probability
for that pair is automatically 1.00 because it carries the entire weight. There
is no second allele supporting the direction. If the singleton disappears under
strict filtering, record the loss of the set and review the association diagnostics.
Reporting a change from 1.00 to zero would falsely imply that the strict fit
evaluated the same set and found no call.

Give loci without a shortlist entry an explicit outcome too. For chr6 26–27 Mb,
an empty set of eligible variants means there was nothing to score. At another
locus we may have scored every member and found no calls at the default thresholds.
At a third, a gene may fall outside the model's window. These outcomes have different
implications for what the pilot examined.

Use `X/pilot_review.md` to explain which hypotheses merit follow-up and why.
Record actual API requests, retries and elapsed time alongside the coverage and
recovery results. The decision to extend the analysis to exploratory loci depends
on what we learned at comparable resolution, the evidence for specific candidates
and the cost of scoring more loci. The pilot ends with that assessment, including
the possibility that no candidate warrants further work.

### Implementation checklist

- [ ] Test a synthetic control failure and an empty locus. A failed control must be visible before any DecodeME interpretation. Include a complete offline run with all terminal outputs and the real temporary runner.

```python
# test_control_failure_blocks_interpretation
assert control_status == "review_controls"
assert not decode_me_requests_sent
# test_successful_pilot_keeps_empty_locus
assert empty_locus_status == "no_credible_set"
```

- [ ] Implement `ControlReviewTask.create(controls: tuple[Task, ...], benchmarks: tuple[Task, ...])` in `A/pilot_report.py`. Consume control rankings and benchmark outputs. Publish diagnostics with a pass or `review_controls` status. Require both frozen positive-control checks and complete benchmark accounting. Do not gate on a post hoc recovery threshold.
- [ ] Pass the review Task as a dependency of the DecodeME request table only. If the status fails, log the review asset ID and raise before issuing DecodeME requests. The completed review remains available for investigation. Control scoring has no review dependency. Benchmark weights come from [A0a] alone, avoiding a cycle.
- [ ] Implement `AlphaGenomePilotReportTask.create(review: Task, comparison: Task, rankings: tuple[Task, ...])`. Write a descriptive shortlist for both rankings with control findings, benchmark diagnostics, comparison evidence and negative loci. Keep interpretation in the review note.
- [ ] Construct the whole pilot and call `DEFAULT_RUNNER.run(targets=[report], incremental_save=True)` **once** in `X/run_pilot.py`. No other build call from this driver or its Tasks. The earlier development probes are separate implementation checks, never required as an external preparation step for a pilot build.
- [ ] Run `pixi r python experiments/codex/alphagenome/run_pilot.py` with logs captured. Inspect the control evidence first. Check rs2836882 as the leading alpha call for increased ETS2 in monocytes/macrophages and rs2038740 for increased SCUBE3 in chondrocytes versus TCP11. Distinguish the reported allele's expression effect from the sign of trait association. Investigate missing membership, mapping, orientation, channels and thresholds on failure. Document recovery degradation before reading DecodeME tables.
- [ ] Review both rankings in this order, recording evidence for and against each hypothesis.

| Locus (b37) | Review question |
|---|---|
| chr15 | Does 15:55158922 stand out despite the 147-member primary set? |
| chr1 | Do leading alleles converge on a gene and does it survive SNV-only reanalysis? |
| chr17 | Compare CA10 with all local genes, particularly at 50291040, 50299079 and 50296459. |
| chr20 | Review both standard sets and strict sizes 58/36/55 across priors. Investigate loss of the 20:47743125 singleton with association QC before interpretation. |
| chr6 97–99 Mb | Document the uniform-only diffuse set and absent PolyFun sets. |
| chr6 26–27 Mb | Preserve the empty locus, flag complex extended-MHC LD and verify zero requests. |

- [ ] Record actual calls, retries, elapsed time, coverage, stability across priors and thresholds, indel dependence, lone drivers, competing genes and independent evidence where available. Link by stable IDs to PPP/deCODE/CSF coloc PP4, MR direction and MAGMA/POPs ranks where present. Flag missing evidence. Discuss selection across many pairs, borrowed non-blood thresholds, imputed channels, limited disease states, cis reach of about ±524 kb and weak negative evidence. Keep the review local pending S6.
- [ ] Run the focused tests and `pixi r invoke green`. Commit scripts and reviewed notes only as permitted. **Stop after the pilot.** Recommend expansion only if recovery at diffuse resolution, candidate interpretability, coverage and measured cost justify it. A negative or inconclusive report is a valid deliverable.

## Separate work after pilot review

These are independent follow-ups. None is a prerequisite for the pilot.

- [ ] **Broader panel and figures [D].** Extend `A/requests.py` for all supported conditions only on each set's lead and members with alpha ≥ 0.1. Deduplicate tier overlap. Test that tier-1 ranks are unchanged. Add `A/plots.py` for gene-by-condition expected-effect heatmaps with call markers and genome-wide strips aligned to `SusieStackPlotTask`. Keep exploratory figures and tables separate.
- [ ] **Optional attribution [E].** For 1–3 justified variants per locus, add `A/attribution.py` for ±50 bp ISM in the top condition, contribution logos and motif comparisons. Verify reference bases and strand on a fixture. Apply the same isolated Task and budget rules.
- [ ] **S5 and Q4.** Inspect the precomputed panel's variant universe, effect filtering, condition IDs, AF and overlap agreement with API calls. Drop pooling if eligibility, thresholds, agreement or matching cannot be established. Otherwise add `A/panel_call_rate.py` and `A/pooled_enrichment.py`. Match other chromosomes on gnomAD AF, nearest coding TSS distance and coding gene count in the same GENCODE window. Test a hand-computed gene-density example. Compare summed any-gene probabilities with alpha-weighted expected calls, bootstrap whole loci and report intervals using one prespecified fit per locus. Keep tiers separate by default. Only pool a deduplicated union by explicit decision. Filtered panel data cannot supply continuous effects or maxima.
- [ ] **S7, Q1 and Q2.** Count b37 DecodeME loci at 5e-8, 1e-6 and 1e-5 with `find_trait_loci`, explicit b37 extended MHC, block feasibility and one timed Broad LD/SuSiE fit. Set `max_loci` before downloads. Extract the shared SuSiE core from `B/task/r_tasks/susie_r_finemap_task.py` and regression-test its files. Implement `B/task/r_tasks/multi_locus_susie_finemap_task.py` with an injected LD source, threshold in the ID, merged windows clipped to Broad blocks, sequential fits and scratch-only temporary LD files. No second LD panel in v1.
- [ ] Test two synthetic loci and the statuses `fine_mapped`, `no_credible_set`, `excluded_mhc`, `no_ld_block`, `failed_diagnostics`. Abort on malformed inputs, exhausted downloads or cap overflow. Emit per-locus outputs, lead/window/association/purity diagnostics and the same [A0] contract. Check IBD chr21 at 5e-8 before exploratory DecodeME. Proposed Q1 policy is to refit and tag known loci for concordance, excluding them from duplicate scoring. Use tier 1 only and lead the separate report with GWAS evidence and false-signal caveats.

