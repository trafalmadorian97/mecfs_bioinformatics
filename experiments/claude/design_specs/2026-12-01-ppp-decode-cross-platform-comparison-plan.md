# Cross-study protein comparison (PPP vs deCODE) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Build two study-agnostic analyses for proteins measured in two proteomic GWAS
databases, and instantiate them for UKB-PPP Olink vs deCODE SomaScan:

1. a per-pair heritability comparison table with a summary;
2. a per-pair cross-study LDSC genetic correlation (rg) table.

**Architecture:**

- **Studies.** Each study is a concrete leaf of a `ProteinStudy` ABC. The leaf reads its own
  database: z-scores and N at given index rows, gene windows, and assay→UniProt.
- **Context.** A composed `CrossStudyLdscContext` aligns study B's variant index to study A's
  reference `ProteinLdscContext`.
- **Kernel.** A symmetric `paired_rg` kernel sits next to `batched_rg` and shares its per-side
  h² code.
- **Heritability comparison.** Built from `JoinDataFramesTask` plus generic pipes.
- **Column names.** Every study-specific output column is `{study_name}_{field}`.

**Tech Stack:** Python 3.13, attrs, numpy, polars and narwhals, scipy.stats, pytest, and the
repo's Task build system. Run everything through `pixi r`.

**Spec:** `experiments/claude/design_specs/2026-12-01-ppp-decode-cross-platform-comparison-design.md`

## Global Constraints

- **Generality.** No code in `build_system` or `constants` may hardcode "ppp", "decode", "olink"
  or "soma". Platform names appear only in the two leaf classes, the PPP–deCODE pair pipes'
  parameters, and `assets/`.
- **Inheritance.** Non-leaf classes are abstract. `ProteinLdscContext` is wrapped, never
  subclassed. The `ProteinStudy` leaves subclass only the ABC.
- **Column names.**
  - Study-specific columns are named `study_col(study_name, field)` → `f"{study_name}_{field}"`.
  - Study names match `^[a-z][a-z0-9_]*$`, and the two studies in a comparison have different
    names.
  - Pair-level columns are unprefixed: rg, rg_se, rg_z, rg_p, gcov, gcov_se, gcov_intercept,
    gcov_intercept_se, n_snps_cov, h2_diff, abs_h2_diff, h2_diff_z, uniprot,
    is_representative_pair.
- **Intercept.** The cross-trait (gcov) intercept is fit unconstrained and reported, with its
  jackknife SE.
- **Unfiltered outputs.** The raw rg table holds every pair, including those with h² ≤ 0, for
  which rg is NaN but h² and h2_se are still reported. Filtering happens only in the downstream
  view, with default min h² z = 4.0 (named constant `DEFAULT_MIN_H2_Z`).
- **Variant set.** `variant_set: ProteinVariantSet` is a field on `CrossStudyProteinRgTask`. Each
  variant set is its own task instance.
- **Defaults.** cis_window_bp = 1_000_000, n_blocks = 200, batch_size = 50. These are the
  existing protein-LDSC defaults; take them from `ProteinHeritabilityConfig`, don't restate the
  literals.
- **deCODE N.** The deCODE leaf uses each assay's **median** per-SNP N at the context variants,
  broadcast to (S,). This matches `DecodeProteinHeritabilityTask`. It corrects the spec's
  "per-SNP N" wording.
- **PPP N.** The PPP leaf uses the constant N from the `PPP_SAMPLE_SIZES` table, keyed by synid
  as in `ppp_protein_rg_task._read_sample_sizes`, broadcast to (S,).
- **N broadcasting.** Broadcast N with `np.broadcast_to` (a zero-copy view). Never materialize
  an (S, K) float64 N matrix.
- **Repo style.**
  - Docstrings have no backticks and no RST.
  - Imports go at the top of the file.
  - Return frozen attrs classes, not tuples.
  - Same-typed parameters are keyword-only.
  - Assert array invariants (ndim, length, dtype.kind) in `__attrs_post_init__`.
  - No monkeypatching.
  - Tests are Task-level where possible and take about 1 s each.
- **Test runs.** Targeted runs take explicit test file paths:
  `pixi r pytest <file> -q`. After each task, run `pixi r invoke green 2>&1 | tee
  experiments/claude/logs/green_<task>.log` and read the log. Exit 0 alone proves nothing. Never
  commit logs.
- **Branch.** Work on a new branch `cross-study-protein-comparison` cut from `main`.

## Review Focus

1. **A pair references an assay that is not in a study's database.** ST29 has 3 OIDs that are
   not PPP HapMap3 proteins. The pair pipe drops such rows, and the rg task fails fast naming the
   assay. Pinned in Task 2 and Task 6.
2. **One side has h² ≤ 0.** The row is still emitted, with rg NaN and both h² and h2_se finite.
   Pinned in Task 3.
3. **The same assay appears in several pairs** (one SeqId paired with two OIDs, or the reverse).
   Each pair row uses the right columns. Pinned in Task 6.
4. **cis_excluded run where only one side of a pair has a gene window.** The exclusion uses that
   side's window. If neither side has one, the pair is skipped. Pinned in Task 6.
5. **Duplicate rsIDs in study B's index, or a collapsed overlap.** The context build fails fast
   with a clear message rather than misaligning silently. Pinned in Task 5.

---

## File Structure

Create:

- **`mecfs_bio/constants/cross_study_protein_constants.py`**
  - Field constants, `study_col` and `assert_valid_study_name`.
  - Pair-level column constants and `DEFAULT_MIN_H2_Z`.
- **`mecfs_bio/build_system/task/cross_study_protein_ldsc/`**
  - `__init__.py`
  - `pipe_factories.py`: free functions returning `CompositePipe`s of existing generic pipes.
    No new pipe classes.
  - `protein_study.py`: the ABC and `AssayBatch`.
  - `ppp_protein_study.py` and `decode_protein_study.py`: the leaves.
  - `cross_study_context.py`
  - `cross_study_rg_task.py`
  - `h2_comparison.py`: the builder and `CrossStudyH2SummaryTask`.
- **`mecfs_bio/assets/reference_data/research_paper_supplementary_material/eldjarn_et_al_2023/processed/`**
  - `__init__.py`
  - `eldjarn_et_al_2023_st29_extracted.py`
  - `ppp_decode_assay_pairs.py`
- **`mecfs_bio/assets/gwas/proteomics_cross_study/__init__.py`**
- **`mecfs_bio/assets/gwas/proteomics_cross_study/ppp_vs_decode/`**
  - `__init__.py`
  - `studies.py`
  - `h2_comparison.py`
  - `rg.py`
- **Tests**, mirroring the source files under
  `test_mecfs_bio/unit/build_system/task/cross_study_protein_ldsc/`.

Modify:

- **`mecfs_bio/build_system/task/batched_protein_ldsc/batched_ldsc_rg.py`**
  - Extract `_batched_side_h2` out of `batched_rg`.
  - Add `PairedRgResult` and `paired_rg`.
- **`mecfs_bio/build_system/task/batched_protein_ldsc/ppp_protein_rg_task.py`**
  - Make `_read_protein_z` and `_read_sample_sizes` public, as `read_ppp_protein_z` and
    `read_ppp_sample_sizes`, so the PPP leaf reuses them. Update callers.
- **`mecfs_bio/build_system/task/batched_protein_ldsc/decode_protein_heritability_task.py`**
  - Make `_read_protein` public as `read_decode_protein_stats`, returning the existing
    `_ProteinStats`, renamed `DecodeProteinStats`. Update callers.
- **`test_mecfs_bio/unit/build_system/task/batched_protein_ldsc/test_batched_ldsc_rg.py`**
  - Add the paired tests.

---

### Task 1: Branch, constants, and pair-table pipe factories

No new `DataProcessingPipe` classes. Each "pipe" in this plan is a **free function that returns
a `CompositePipe` of existing generic pipes**:

- `ExprPipe`, `RenameColPipe`, `SortPipe`, `FilterRowsByValue`, `FilterRowsByMinInCol`.

The function only works out the column names (from `study_col`) and the expressions.

**Files:**
- Create: `mecfs_bio/constants/cross_study_protein_constants.py`
- Create: `mecfs_bio/build_system/task/cross_study_protein_ldsc/__init__.py`
- Create: `mecfs_bio/build_system/task/cross_study_protein_ldsc/pipe_factories.py`
- Test: `test_mecfs_bio/unit/build_system/task/cross_study_protein_ldsc/test_pipe_factories.py`

**Interfaces:**
- Produces, in the constants module:
  - Field constants: `ASSAY_ID_FIELD = "assay_id"`, `GENE_FIELD = "gene"`, `H2_FIELD = "h2"`,
    `H2_SE_FIELD = "h2_se"`, `H2_Z_FIELD = "h2_z"`, `H2_INTERCEPT_FIELD = "h2_intercept"`,
    `N_BAR_FIELD = "n_bar"`, `N_SNPS_FIELD = "n_snps"`, `UNIPROT_AGREES_FIELD =
    "uniprot_agrees"`.
  - `NORMALIZED_H2_FIELDS`: the tuple (assay_id, gene, h2, h2_se, h2_intercept, n_bar, n_snps).
    It is the generic h² schema minus variant_set.
  - Pair-level constants: `PAIR_UNIPROT_COL = "uniprot"`, `PAIR_IS_REPRESENTATIVE_COL =
    "is_representative_pair"`, `H2_DIFF_COL = "h2_diff"`, `ABS_H2_DIFF_COL = "abs_h2_diff"`,
    `H2_DIFF_Z_COL = "h2_diff_z"`, `RG_COL = "rg"`, `RG_SE_COL = "rg_se"`, `RG_Z_COL = "rg_z"`,
    `RG_P_COL = "rg_p"`, `GCOV_COL = "gcov"`, `GCOV_SE_COL = "gcov_se"`, `GCOV_INTERCEPT_COL =
    "gcov_intercept"`, `GCOV_INTERCEPT_SE_COL = "gcov_intercept_se"`, `N_SNPS_COV_COL =
    "n_snps_cov"`, and `DEFAULT_MIN_H2_Z = 4.0`.
  - `study_col(study_name: str, field: str) -> str`.
  - `assert_valid_study_name(name: str) -> None`.
  - `assert_distinct_study_names(*, name_a: str, name_b: str) -> None`.
- Produces, in `pipe_factories.py`. Each factory validates the study names it receives.
  - `mark_representative_pair_pipe(*, group_col: str, rank_col: str | None, tie_break_cols:
    tuple[str, ...]) -> CompositePipe`. It is
    `[SortPipe(by=tie_break_cols), ExprPipe((rank_expr == 1).alias(PAIR_IS_REPRESENTATIVE_COL))]`,
    where `rank_expr = nw.col(rank_col).fill_null(-inf).rank("ordinal",
    descending=True).over(group_col)`, or, when rank_col is None, the same ordinal rank of a
    temporary constant column. That column is added by `SetColToConstantPipe` and removed by
    `DropColPipe`, so there is a real column to rank.
    - Ordinal rank breaks ties by row order, which the preceding sort fixes. That is what makes
      the tie-break deterministic.
    - Checked: narwhals `rank("ordinal").over(group)` works on the polars lazy backend.
    - If the order guarantee turns out not to hold (the test below fails intermittently), fall
      back to a small dedicated pipe class and say so in the commit.
  - `match_pairs_to_study_pipe(*, study_name: str, assay_to_uniprot: Mapping[str, str]) ->
    CompositePipe`. It is
    `[FilterRowsByValue(target_column={s}_assay_id, valid_values=sorted keys), ExprPipe((nw.col({s}_assay_id).replace_strict(old, new) == nw.col("uniprot")).alias({s}_uniprot_agrees))]`.
    The factory freezes the map as sorted tuples, so the pipe's identity is deterministic.

- [ ] **Step 1: Create the branch**

Run: `git switch -c cross-study-protein-comparison`

- [ ] **Step 2: Write the failing tests**

```python
def test_representative_is_highest_rank_nulls_last_ties_by_ids():
    df = pl.DataFrame({
        "uniprot": ["P1", "P1", "P1", "P2", "P2", "P3"],
        "x_assay_id": ["o1", "o1", "o2", "o3", "o3", "o4"],
        "y_assay_id": ["s1", "s2", "s3", "s5", "s4", "s6"],  # P2 deliberately out of order
        "corr": [0.2, 0.6, None, None, None, 0.1],
    })
    out = mark_representative_pair_pipe(
        group_col="uniprot", rank_col="corr", tie_break_cols=("x_assay_id", "y_assay_id")
    ).process_eager_polars(df)
    assert out.filter(pl.col("is_representative_pair"))["y_assay_id"].sort().to_list() == ["s2", "s4", "s6"]
    assert out.group_by("uniprot").agg(pl.col("is_representative_pair").sum())["is_representative_pair"].to_list() == [1, 1, 1]

def test_representative_without_rank_col_uses_tie_break(): ...
    # Same frame, rank_col=None -> representatives s1, s4, s6.

def test_match_pairs_drops_unknown_assays_and_flags_uniprot_agreement():
    df = pl.DataFrame({"uniprot": ["P1", "P2", "P3"], "x_assay_id": ["o1", "o2", "o9"]})
    out = match_pairs_to_study_pipe(
        study_name="x", assay_to_uniprot={"o1": "P1", "o2": "Q2"}
    ).process_eager_polars(df)
    assert out["x_assay_id"].to_list() == ["o1", "o2"]
    assert out["x_uniprot_agrees"].to_list() == [True, False]

def test_study_name_validation():
    assert study_col("ppp", H2_FIELD) == "ppp_h2"
    with pytest.raises(AssertionError):
        assert_valid_study_name("PPP")
    with pytest.raises(AssertionError):
        assert_distinct_study_names(name_a="x", name_b="x")
```

- [ ] **Step 3: Run the tests and confirm they fail with import errors.**
  `pixi r pytest test_mecfs_bio/unit/build_system/task/cross_study_protein_ldsc/test_pipe_factories.py -q`
- [ ] **Step 4: Implement the constants module and the two factories.**
- [ ] **Step 5: Run the tests and confirm they pass.** Run them 3 times, to catch any
  row-order flakiness in the representative test.
- [ ] **Step 6: Run green into a log and read it, then commit.**
  `git commit -m "Add cross-study protein constants and pair-table pipe factories"`

---

### Task 2: h² comparison pipe factories

**Files:**
- Modify: `mecfs_bio/build_system/task/cross_study_protein_ldsc/pipe_factories.py`
- Test: `test_mecfs_bio/unit/build_system/task/cross_study_protein_ldsc/test_pipe_factories.py`

**Interfaces:**
- Consumes: the Task 1 constants and `study_col`.
- Produces:
  - `prefix_columns_pipe(*, study_name: str, fields: tuple[str, ...]) -> CompositePipe`: one
    `RenameColPipe(field, study_col(study_name, field))` per field. Callers pass
    `NORMALIZED_H2_FIELDS`, so variant_set is left alone.
  - `h2_z_pipe(*, study_name: str) -> ExprPipe`: adds `{s}_h2_z = {s}_h2 / {s}_h2_se`.
  - `h2_difference_pipe(*, study_a: str, study_b: str) -> CompositePipe`: `h2_z_pipe` for each
    study, then one `ExprPipe` per column for h2_diff = `{a}_h2 − {b}_h2`, abs_h2_diff and
    h2_diff_z = h2_diff / sqrt(`{a}_h2_se`² + `{b}_h2_se`²). Each column is written from the
    source columns, not from another new column.
  - `filter_both_studies_h2_z_pipe(*, study_a: str, study_b: str, min_h2_z: float =
    DEFAULT_MIN_H2_Z) -> CompositePipe`: `h2_z_pipe` for each study, then
    `FilterRowsByMinInCol(min_value=min_h2_z, col={s}_h2_z)` for each study.
    - This keeps h2_z ≥ min_h2_z. The spec says "above"; the boundary is immaterial.
    - It also leaves the two `{s}_h2_z` columns in the filtered rg view, which is useful
      downstream.

- [ ] **Step 1: Write the failing tests**

```python
def test_prefix_columns_leaves_unlisted_columns():
    out = prefix_columns_pipe(study_name="x", fields=("assay_id", "h2")).process_eager_polars(
        pl.DataFrame({"assay_id": ["a"], "h2": [0.1], "variant_set": ["all_variants"]}))
    assert out.columns == ["x_assay_id", "x_h2", "variant_set"]

def test_h2_difference_columns():
    df = pl.DataFrame({"x_h2": [0.30], "x_h2_se": [0.03], "y_h2": [0.10], "y_h2_se": [0.04]})
    out = h2_difference_pipe(study_a="x", study_b="y").process_eager_polars(df)
    assert out["h2_diff"][0] == pytest.approx(0.20)
    assert out["abs_h2_diff"][0] == pytest.approx(0.20)
    assert out["h2_diff_z"][0] == pytest.approx(0.20 / 0.05)
    assert out["x_h2_z"][0] == pytest.approx(10.0)
    assert out["y_h2_z"][0] == pytest.approx(2.5)

def test_filter_both_studies_h2_z():
    df = pl.DataFrame({"x_h2": [0.5, 0.5, 0.1], "x_h2_se": [0.1, 0.1, 0.1],
                       "y_h2": [0.5, 0.1, 0.5], "y_h2_se": [0.1, 0.1, 0.1]})
    out = filter_both_studies_h2_z_pipe(study_a="x", study_b="y").process_eager_polars(df)
    assert out.height == 1
```

- [ ] **Step 2: Run the tests and confirm they fail.**
- [ ] **Step 3: Implement the four factories.**
- [ ] **Step 4: Run the tests and confirm they pass.**
- [ ] **Step 5: Run green into a log and read it, then commit.**
  `git commit -m "Add h2 comparison pipe factories"`

---

### Task 3: `paired_rg` kernel

**Files:**
- Modify: `mecfs_bio/build_system/task/batched_protein_ldsc/batched_ldsc_rg.py`
- Test: `test_mecfs_bio/unit/build_system/task/batched_protein_ldsc/test_batched_ldsc_rg.py`

**Interfaces:**
- Produces:
  - `paired_rg(*, z_a: np.ndarray, n_a: np.ndarray, z_b: np.ndarray, n_b: np.ndarray, ld:
    np.ndarray, m: float, n_blocks: int = DEFAULT_N_BLOCKS, exclude: np.ndarray | None = None)
    -> PairedRgResult`.
    - z_a, z_b, n_a, n_b are (S, K). The N arrays may be broadcast views.
    - exclude is (S, K) and applies to **both** sides' kept sets.
  - `PairedRgResult` (frozen, every field a length-K array, invariants asserted): rg, rg_se,
    rg_z, rg_p, gcov, gcov_se, gcov_intercept, gcov_intercept_se, h2_a, h2_a_se,
    h2_a_intercept, n_bar_a, n_snps_a, h2_b, h2_b_se, h2_b_intercept, n_bar_b, n_snps_b,
    n_snps_cov. The n_snps fields are int and the rest are float.

- [ ] **Step 1: Write the failing tests.** Reuse `_synthetic`. For the paired case, use z_a =
  the trait column tiled to K and z_b = z_protein.

```python
def test_paired_matches_batched_point_estimates():
    ld, z_trait, n_trait, z_protein = _synthetic(seed=3)
    k = z_protein.shape[1]
    trait_ctx = estimate_trait_context(z_trait=z_trait, n_trait=n_trait, ld=ld, m=_M, n_blocks=_N_BLOCKS)
    ref = batched_rg(trait_ctx, z_protein=z_protein, ld=ld, n_protein=np.full(k, _N), m=_M, n_blocks=_N_BLOCKS)
    res = paired_rg(z_a=np.tile(z_trait[:, None], (1, k)), n_a=np.full((ld.size, k), _N),
                    z_b=z_protein, n_b=np.full((ld.size, k), _N), ld=ld, m=_M, n_blocks=_N_BLOCKS)
    np.testing.assert_allclose(res.rg, ref.rg, rtol=1e-10)
    np.testing.assert_allclose(res.gcov_intercept, ref.gcov_intercept, rtol=1e-10)
    np.testing.assert_allclose(res.h2_b, ref.h2_protein, rtol=1e-10)
    np.testing.assert_allclose(res.h2_a, np.full(k, trait_ctx.h2), rtol=1e-10)
    np.testing.assert_allclose(res.h2_a_se, np.full(k, trait_ctx.h2_se), rtol=1e-10)
    np.testing.assert_allclose(res.rg_se, ref.rg_se, rtol=1e-10)

def test_paired_matches_exact_with_exclusion(): ...
    # K = 1, exclude a 200-SNP block. rg, gcov and gcov_intercept match exact_rg_single to
    # rtol 1e-10. exact_rg_single excludes only on the protein side, so pass the same mask
    # and NaN those rows of z_a before calling the exact function.

def test_paired_is_symmetric():
    # Swapping (z_a, n_a) with (z_b, n_b): rg, rg_se and gcov are unchanged (rtol 1e-12), and
    # h2_a and h2_b swap.

def test_paired_identical_columns_give_rg_one():
    # z_b = z_a -> rg ≈ 1 (abs 1e-12).

def test_paired_nonpositive_h2_reports_nan_rg_but_finite_h2():
    # Column 0 of z_b is pure N(0, 1) noise scaled by 0.9, giving a negative h2 (pick a seed
    # where it is):
    assert np.isnan(res.rg[0])
    assert np.isfinite(res.h2_b[0])
    assert np.isfinite(res.h2_b_se[0])
    assert np.isfinite(res.rg[1])
```

- [ ] **Step 2: Run the tests and confirm they fail.**
  `pixi r pytest test_mecfs_bio/unit/build_system/task/batched_protein_ldsc/test_batched_ldsc_rg.py -q`

- [ ] **Step 3: Extract `_batched_side_h2` from `batched_rg`.**
  - Signature: `_batched_side_h2(*, z: np.ndarray, n: np.ndarray, ld: np.ndarray, m: float,
    n_blocks: int, exclude: np.ndarray | None) -> _BatchedSideH2`.
  - It returns a frozen class holding what the covariance step needs: z zeroed off finite,
    chi, n zeroed off finite, keep, h2, h2_delete, h2_se, intercept, n_bar, n_snps.
  - It accepts (S, K) n. `batched_rg` keeps its (K,) path by broadcasting before the call.
  - `batched_rg` calls it for the protein side. Existing tests must stay green unchanged, so
    `batched_rg` outputs are bit-identical.

- [ ] **Step 4: Implement `paired_rg`.**
  1. Call `_batched_side_h2` for each side, both with the same exclude.
  2. Fit the covariance on keep_a & keep_b, with exactly the `batched_rg` covariance formulas
     but both sides (S, K).
  3. Compute the rg jackknife from h2_a_delete (B, K), h2_b_delete (B, K) and gcov_delete.
  4. Set rg and rg_se to NaN where either h² ≤ 0.

- [ ] **Step 5: Run the tests and confirm they pass**, including all pre-existing tests in the
  file.
- [ ] **Step 6: Run green into a log and read it, then commit.**
  `git commit -m "Add symmetric paired_rg kernel sharing per-side h2 with batched_rg"`

---

### Task 4: `ProteinStudy` ABC and the PPP and deCODE leaves

**Files:**
- Create: `mecfs_bio/build_system/task/cross_study_protein_ldsc/protein_study.py`
- Create: `mecfs_bio/build_system/task/cross_study_protein_ldsc/ppp_protein_study.py`
- Create: `mecfs_bio/build_system/task/cross_study_protein_ldsc/decode_protein_study.py`
- Modify: `ppp_protein_rg_task.py` and `decode_protein_heritability_task.py`, renaming the
  readers to public names. Update their call sites, including `ppp_protein_heritability_task.py`
  if it imports them.
- Test: `test_mecfs_bio/unit/build_system/task/cross_study_protein_ldsc/test_protein_studies.py`

**Interfaces:**
- Produces, in `protein_study.py`:

```python
@frozen(slots=True)
class AssayBatch:
    z: np.ndarray  # (S, K) float, oriented to the study's own index EA, NaN where absent
    n: np.ndarray  # (S, K) float, may be a broadcast view

class ProteinStudy(ABC):
    @property
    @abstractmethod
    def study_name(self) -> str: ...
    @property
    @abstractmethod
    def index_task(self) -> Task: ...
    @property
    @abstractmethod
    def genome_build(self) -> GenomeBuild: ...
    @abstractmethod
    def deps(self) -> list[Task]: ...
    @abstractmethod
    def assay_to_uniprot(self) -> dict[str, str]: ...  # from task identities, no fetch
    @abstractmethod
    def read_assays(self, assay_ids: Sequence[str], row_pos: np.ndarray, fetch: Fetch) -> AssayBatch: ...
    @abstractmethod
    def gene_windows(self, fetch: Fetch) -> dict[str, GenomicInterval]: ...
```

- Leaves:
  - `PppProteinStudy(protein_tasks: tuple[BuildSlimProteinParquetTask, ...], index_task: Task,
    sample_size_task: PppProteinSampleSizeTask, gene_coords_task: Task)`.
    - `study_name` is "ppp" and the build is "38".
    - Assay id = OID. Uses `read_ppp_protein_z`, `read_ppp_sample_sizes` and `read_gene_coords`.
  - `DecodeProteinStudy(protein_tasks: tuple[BuildDecodeSomascanProteinTask, ...], index_task:
    Task, gene_coords_task: Task)`.
    - `study_name` is "decode" and the build is "38".
    - Assay id = seq_id (dash form). Uses `read_decode_protein_stats`, with N = the median
      broadcast to (S,), and `DecodeGeneCoordsReader`.
  - The readers take a `row_pos` array, not a `ProteinLdscContext`. Change the renamed helpers
    to accept `row_pos: np.ndarray`, and pass `context.row_pos` at the old call sites.
- `read_assays` raises `AssertionError` naming the assay when an id is unknown.

- [ ] **Step 1: Write the failing tests.** Build the fixtures the way
  `test_decode_protein_heritability_task.py` does: `FakeTask` index and gene tables written to
  tmp parquet, slim files, and a `fetch` lambda over a dict.

```python
def test_decode_study_reads_z_and_median_n_at_rows(tmp_path):
    # 2 assays, 100-row slim files. Ask for rows [5, 2, 7].
    # z equals BETA/SE at those rows; each n column is constant and equals the median N over
    # the requested rows; n has shape (3, 2).

def test_ppp_study_reads_z_and_constant_n(tmp_path):
    # The sample-size table maps synid -> 34000, so every n entry is 34000.0.

def test_unknown_assay_fails(tmp_path):
    with pytest.raises(AssertionError, match="nope"):
        study.read_assays(["nope"], np.arange(3), fetch)

def test_assay_to_uniprot_and_gene_windows(tmp_path):
    # assay_to_uniprot comes from the task identities. gene_windows is keyed by assay id; an
    # assay without coordinates is absent.
```

- [ ] **Step 2: Run the tests and confirm they fail.**
- [ ] **Step 3: Rename the helpers and update their callers.** Run the existing
  `batched_protein_ldsc` tests and confirm they are unchanged and pass.
- [ ] **Step 4: Implement the ABC and the two leaves.** Both leaves are frozen attrs.
  `assay_to_uniprot` returns `str` keys.
- [ ] **Step 5: Run the new tests and all of `test_mecfs_bio/unit/build_system/task/batched_protein_ldsc/`**,
  listing the files explicitly. Confirm they pass.
- [ ] **Step 6: Run green into a log and read it, then commit.**
  `git commit -m "Add ProteinStudy ABC with PPP and deCODE leaves"`

---

### Task 5: `CrossStudyLdscContext`

**Files:**
- Create: `mecfs_bio/build_system/task/cross_study_protein_ldsc/cross_study_context.py`
- Test: `test_mecfs_bio/unit/build_system/task/cross_study_protein_ldsc/test_cross_study_context.py`

**Interfaces:**
- Consumes: `build_protein_ldsc_context(index_df=, ld_df=, build=)` and the index columns
  `GWASLAB_CHROM_COL`, `GWASLAB_POS_COL`, EA, NEA, `GWASLAB_RSID_COL` and
  `PPP_INDEX_IS_STRAND_AMBIGUOUS_COL`. Both indexes use the same column names; confirm the EA
  and NEA constant names in `ppp_database_constants` or `gwaslab_constants`.
- Produces:
  - `CrossStudyLdscContext(reference: ProteinLdscContext, b_row_pos: np.ndarray, b_sign:
    np.ndarray)`, frozen.
    - Arrays are (S,). b_row_pos is int64 with −1 where absent; b_sign is float in {+1, −1,
      NaN}.
    - Post-init asserts that b_sign is NaN wherever b_row_pos == −1.
  - `AlignmentGuards(min_b_matched_fraction: float = 0.9, max_b_allele_mismatch_fraction: float
    = 0.01, min_position_concordance: float = 0.999)`, frozen.
  - `build_cross_study_context(*, index_a: pl.DataFrame, index_b: pl.DataFrame, ld_df:
    pl.DataFrame, build: GenomeBuild, guards: AlignmentGuards) -> CrossStudyLdscContext`.
- Behaviour:
  - Assert that rsIDs are unique in index_b.
  - Join the reference context's variants to index_b on rsID.
    - Position-concordant variants (same CHR and POS) with (EA, NEA) equal get +1.
    - Swapped alleles get −1.
    - Anything else (allele mismatch, position mismatch, absent) gets b_sign NaN and
      b_row_pos −1.
  - Each guard failure raises `AssertionError` with the measured fraction in the message.
- The orientation is applied by the caller as `z_b * b_sign[:, None]`, with rows gathered at
  `np.where(b_row_pos >= 0, b_row_pos, 0)` and then masked to NaN where b_row_pos < 0.
  Implement it as `orient_b(ctx, batch: AssayBatch) -> AssayBatch` in this module, so the task
  and the tests share it. `orient_b` receives B's batch already read at the gathered rows.

- [ ] **Step 1: Write the failing tests**

```python
def test_signs_and_row_positions():
    # index_a: rs1..rs5. index_b holds rs2 (same alleles), rs3 (swapped), rs4 (alleles C/T vs
    # A/G), rs5 (different POS) and an extra rs9, in a different row order. rs1 is absent.
    ctx = build_cross_study_context(..., guards=AlignmentGuards(0.0, 1.0, 0.0))
    # In reference order:
    assert list(ctx.b_sign) == [nan, 1.0, -1.0, nan, nan]  # compare with np.testing
    # b_row_pos points to B's rows for rs2 and rs3, and is -1 elsewhere.

def test_orient_b_flips_and_masks(): ...

def test_duplicate_rsid_in_b_fails():
    with pytest.raises(AssertionError, match="rs2"): ...

def test_guard_matched_fraction_fires():
    with pytest.raises(AssertionError, match="matched"):
        build_cross_study_context(..., guards=AlignmentGuards(min_b_matched_fraction=0.99))
```

- [ ] **Step 2: Run the tests and confirm they fail.**
- [ ] **Step 3: Implement.** Use a polars join; no loops over variants.
- [ ] **Step 4: Run the tests and confirm they pass.**
- [ ] **Step 5: Check the real-index numbers.** Write
  `experiments/claude/cross_study_context_check.py`. It loads both HapMap3 indexes and the 1000
  Genomes LD scores via their task metas (meta-to-path), builds the context with permissive
  guards, and prints the three fractions. Run it with `| tee
  experiments/claude/logs/cross_study_context_check.log`. Confirm the defaults pass with
  margin. If a default is too tight, adjust it here and say why in the commit message.
- [ ] **Step 6: Run green into a log and read it, then commit.** Commit the script, not the log.
  `git commit -m "Add cross-study LDSC context aligning study B to study A's index"`

---

### Task 6: `CrossStudyProteinRgTask`

**Files:**
- Create: `mecfs_bio/build_system/task/cross_study_protein_ldsc/cross_study_rg_task.py`
- Test: `test_mecfs_bio/unit/build_system/task/cross_study_protein_ldsc/test_cross_study_rg_task.py`

**Interfaces:**
- Consumes: Tasks 1, 3, 4 and 5; `build_cis_mask`; `ProteinVariantSet`,
  `PROTEIN_VARIANT_SET_ALL` and `PROTEIN_VARIANT_SET_CIS_EXCLUDED`.
- Produces:
  - `CrossStudyRgConfig(cis_window_bp, n_blocks, batch_size, guards: AlignmentGuards =
    AlignmentGuards())`, defaults per Global Constraints.
  - `CrossStudyProteinRgTask(GeneratingTask)` with fields: `meta`, `study_a: ProteinStudy`,
    `study_b: ProteinStudy`, `pairs_task: Task`, `ld_scores_task: Task`, `variant_set:
    ProteinVariantSet`, `config: CrossStudyRgConfig`.
  - `create(cls, asset_id: str, *, study_a, study_b, pairs_task, ld_scores_task, variant_set,
    config=CrossStudyRgConfig()) -> Self`.
    - Asserts distinct, valid study names, and that `ld_scores_task` produces a dataframe.
    - meta = `ResultTableMeta(id=asset_id, trait="proteomics_cross_study",
      project=f"{a}_vs_{b}", sub_dir=PurePath("analysis"), extension=".parquet",
      read_spec=DataFrameReadSpec(DataFrameParquetFormat()))`.
  - Output columns, in order:
    - `{a}_assay_id`, `{b}_assay_id`, `uniprot`;
    - rg, rg_se, rg_z, rg_p, gcov, gcov_se, gcov_intercept, gcov_intercept_se;
    - `{a}_h2`, `{a}_h2_se`, `{a}_h2_intercept`, `{a}_n_bar`, `{a}_n_snps`;
    - the same five for `{b}`;
    - n_snps_cov.
- Behaviour:
  1. Read the pairs table. Assert that every `{a}_assay_id` is in
     `study_a.assay_to_uniprot()`, and likewise for b. The failure message lists up to 5 missing
     ids.
  2. In a cis_excluded run, read both studies' gene windows. The exclude column for a pair is
     the OR of `build_cis_mask` over whichever sides have a window. Pairs where neither side has
     a window are skipped, with the count logged.
  3. Batch the pairs (batch_size). For each batch:
     - read A at `ctx.reference.row_pos`;
     - read B at the gathered rows, then `orient_b`;
     - call `paired_rg`;
     - build the rows. `study_col` is used only in the row-building helper.
  4. Write parquet.

- [ ] **Step 1: Write the failing tests.** Use a test-only leaf, `_FakeStudy(ProteinStudy)`,
  frozen attrs, defined in the test module.
  - It is backed by in-memory numpy z per assay.
  - Its `index_task` is a `FakeTask` whose parquet the fixture writes.
  - Its `deps` is `[index_task]`.
  - Constructor takes `name` and `windows`.
  - Study B's index lists the same rsIDs in a different order, with some alleles swapped and B's
    z negated at those rows. The test thereby checks orientation end to end.

```python
def test_identical_signal_gives_rg_near_one(tmp_path):
    # Pairs (a1, b1) and (a2, b1): B's assay is shared by two pairs. a1 and b1 share their
    # signal; a2 is independent.
    out = pl.read_parquet(run(task_all_variants))
    assert out.columns[:3] == ["x_assay_id", "y_assay_id", "uniprot"]
    assert "x_h2_se" in out.columns
    assert "y_n_snps" in out.columns
    r = out.filter(pl.col("x_assay_id") == "a1")
    assert r["rg"][0] == pytest.approx(1.0, abs=0.05)
    assert abs(out.filter(pl.col("x_assay_id") == "a2")["rg"][0]) < 0.3

def test_cis_excluded_uses_union_and_skips_windowless(tmp_path):
    # Pair 1: only A has a window. Pair 2: neither side has one.
    # Output has 1 row, and its {a}_n_snps and {b}_n_snps are both smaller than in the
    # all_variants run by the number of kept SNPs inside A's window: the union mask applies
    # to both sides.

def test_pair_with_unknown_assay_fails(tmp_path):
    with pytest.raises(AssertionError, match="zz9"): ...

def test_create_rejects_same_study_names():
    with pytest.raises(AssertionError): CrossStudyProteinRgTask.create(..., study_a=_FakeStudy(name="x"), study_b=_FakeStudy(name="x"), ...)
```

  Size the synthetic data to about 3,000 SNPs and n_blocks = 20 to keep it near 1 s; pass that
  through the config. Time the file once and record the time in the commit message.

- [ ] **Step 2: Run the tests and confirm they fail.**
- [ ] **Step 3: Implement.** `execute` reads as the five-line spec above. The helpers are free
  functions, and each takes only what it needs.
- [ ] **Step 4: Run the tests and confirm they pass.**
- [ ] **Step 5: Run green into a log and read it, then commit.**
  `git commit -m "Add CrossStudyProteinRgTask for paired cross-study protein rg"`

---

### Task 7: h² comparison builder and summary task

**Files:**
- Create: `mecfs_bio/build_system/task/cross_study_protein_ldsc/h2_comparison.py`
- Test: `test_mecfs_bio/unit/build_system/task/cross_study_protein_ldsc/test_h2_comparison.py`

**Interfaces:**
- Consumes: the Task 1 and 2 pipe factories, `ProteinStudy.study_name`, `JoinDataFramesTask` (built
  directly through its constructor so it gets an explicit meta), and `IdentityPipe`.
- Produces:
  - `cross_study_h2_comparison(asset_id: str, *, pairs_task: Task, study_a: ProteinStudy,
    h2_a_task: Task, h2_a_pipe: DataProcessingPipe, study_b: ProteinStudy, h2_b_task: Task,
    h2_b_pipe: DataProcessingPipe) -> JoinDataFramesTask`.
    - The h2_*_pipe normalizes a study's h² table to the generic schema: assay_id, gene,
      variant_set, h2, h2_se, h2_intercept, n_bar, n_snps. It drops other columns.
    - The builder composes it with `prefix_columns_pipe(study_name=name,
      fields=NORMALIZED_H2_FIELDS)` in a `CompositePipe`.
    - Join 1: pairs (df_1) inner-joined with A (df_2) on `{a}_assay_id`.
    - Join 2: join 1 (df_1) inner-joined with B (df_2) on (`{b}_assay_id`, variant_set), with
      `out_pipe=h2_difference_pipe(study_a=a, study_b=b)`.
    - Both metas are `ResultTableMeta(trait="proteomics_cross_study", project=f"{a}_vs_{b}",
      sub_dir="analysis", parquet)`. The intermediate asset id is `f"{asset_id}_a_joined"`.
  - `CrossStudyH2SummaryTask(meta, comparison_task: Task, study_a_name: str, study_b_name: str,
    min_h2_z: float = DEFAULT_MIN_H2_Z)` with `create(asset_id, *, comparison_task,
    study_a_name, study_b_name, min_h2_z=DEFAULT_MIN_H2_Z)`.
    - Output parquet has one row per (variant_set, subset), where subset is in {"all_pairs",
      "representative", "representative_well_estimated"}.
    - Columns: n, pearson_r, pearson_p, spearman_rho, spearman_p, abs_h2_diff_q25, _q50, _q75,
      _q90, h2_diff_z_q05, _q25, _q50, _q75, _q95, frac_abs_h2_diff_z_gt_1_96.
    - Use `scipy.stats.pearsonr` and `scipy.stats.spearmanr`.
    - "well_estimated" means both `{s}_h2_z > min_h2_z`. Reuse `filter_both_studies_h2_z_pipe`.

- [ ] **Step 1: Write the failing tests**

```python
def test_comparison_joins_pairs_to_both_studies(tmp_path):
    # Pairs: (o1, s1, P1, rep), (o1, s2, P1, not rep), (o9, s3, P9, rep), where o9 is absent
    # from A's h2 table. Each h2 table has two variant sets.
    # Result: 4 rows (2 pairs x 2 sets). Columns include x_h2, y_h2_se, h2_diff_z and
    # is_representative_pair. No row has x_assay_id == "o9".

def test_summary_statistics(tmp_path):
    # A 5-row comparison table with known values for one variant set.
    # pearson_r equals np.corrcoef on the representative rows (approx 1e-12).
    # frac_abs_h2_diff_z_gt_1_96 equals a hand count / n.
    # The all_pairs n is 5.
```

Execute the joins through each task's `execute` with a dict-backed `fetch`, in dependency order:
the join-1 task first, its asset put in the dict, then join 2.

- [ ] **Step 2: Run the tests and confirm they fail.**
- [ ] **Step 3: Implement the builder and the summary task.**
- [ ] **Step 4: Run the tests and confirm they pass.**
- [ ] **Step 5: Run green into a log and read it, then commit.**
  `git commit -m "Add cross-study h2 comparison builder and summary task"`

---

### Task 8: PPP vs deCODE assets and a real-data check

**Files:**
- Create: `.../eldjarn_et_al_2023/processed/__init__.py`
- Create: `.../eldjarn_et_al_2023/processed/eldjarn_et_al_2023_st29_extracted.py`
- Create: `.../eldjarn_et_al_2023/processed/ppp_decode_assay_pairs.py`
- Create: `mecfs_bio/assets/gwas/proteomics_cross_study/__init__.py`
- Create: `mecfs_bio/assets/gwas/proteomics_cross_study/ppp_vs_decode/__init__.py`
- Create: `mecfs_bio/assets/gwas/proteomics_cross_study/ppp_vs_decode/studies.py`
- Create: `mecfs_bio/assets/gwas/proteomics_cross_study/ppp_vs_decode/h2_comparison.py`
- Create: `mecfs_bio/assets/gwas/proteomics_cross_study/ppp_vs_decode/rg.py`
- Create: `experiments/claude/ppp_decode_pairs_check.py`

**Interfaces / content:**
- `ELDJARN_ET_AL_2023_ST29_EXTRACTED = ExtractSheetFromExelFileTask.create(...)` with:
  - `asset_id="eldjarn_et_al_2023_st29_extracted"`;
  - `source_excel_file_task=ELDJARN_ET_AL_2023_SUPPLEMENTARY_RAW`;
  - `sheet_name="ST29_protein_classification"`, `skiprows=2`;
  - `out_format=ParquetOutFormat()`;
  - `col_type_mapping` mapping "UniProt", "OlinkID", "SeqId", "Targeted Soma", "olink smp
    corr" and "confidence tier" to str.
- `studies.py`:
  - `PPP_STUDY = PppProteinStudy(...)` from `HAPMAP_3_PPP_DATABASE.protein_tasks`,
    `HAPMAP_3_PPP_DATABASE_INDEX`, `PPP_SAMPLE_SIZES` and `SUN_ET_AL_2023_ST3_EXTRACTED`.
  - `DECODE_STUDY = DecodeProteinStudy(...)` from `HAPMAP_3_DECODE_SMP_DATABASE.protein_tasks`,
    `HAPMAP_3_DECODE_SMP_INDEX` and
    `MAGMA_ENTREZ_GENE_LOCATION_REFERENCE_DATA_BUILD_38_EXTRACTED`.
  - Pair-table pipes take study names from `PPP_STUDY.study_name`, so the asset module imports
    studies.py. Place studies.py so the reference_data module can import it without a cycle;
    if it can't, put the pair table in `ppp_vs_decode/` instead.
- `PPP_DECODE_ASSAY_PAIRS = PipeDataFrameTask.create(source_task=ELDJARN_ET_AL_2023_ST29_EXTRACTED,
  asset_id="ppp_decode_assay_pairs", out_format=ParquetOutFormat(), backend="polars", pipes=[...])`.
  The pipes, in order:
  1. Drop rows with a null "OlinkID" or "SeqId", and keep "Targeted Soma" == "Y". Use
     `FilterRowsByValue` plus a null filter; reuse an existing pipe if one exists.
  2. `StrReplacePipe` on "SeqId": "_" → "-".
  3. Renames: "OlinkID" → `study_col("ppp", ASSAY_ID_FIELD)`; "SeqId" → `study_col("decode",
     ASSAY_ID_FIELD)`; "UniProt" → `PAIR_UNIPROT_COL`; "olink smp corr" → "olink_smp_corr";
     "confidence tier" → "confidence_tier"; "cis pQTL on both and high correlation (> 0.5)" →
     "cis_pqtl_both_high_corr".
  4. `CastPipe`: olink_smp_corr to Float64 and confidence_tier to Int32. ST29 writes missing
     correlations as None or empty; confirm there are no non-numeric strings and fail if there
     are.
  5. `SelectColPipe` on the renamed columns.
  6. `match_pairs_to_study_pipe(study_name=..., assay_to_uniprot=STUDY.assay_to_uniprot())` for
     PPP and for deCODE.
  7. `mark_representative_pair_pipe(group_col="uniprot", rank_col="olink_smp_corr",
     tie_break_cols=(ppp id col, decode id col))`.
- `h2_comparison.py`:
  - `PPP_DECODE_H2_COMPARISON = cross_study_h2_comparison("ppp_decode_h2_comparison", ...)`,
    with h2_a = `HAPMAP_3_PPP_HERITABILITY` and h2_b = `HAPMAP_3_DECODE_SMP_HERITABILITY`.
  - The normalizing pipes are a `RenameColPipe` (oid or protein_id → assay_id;
    `PROTEIN_H2_INTERCEPT_COL` → h2_intercept) followed by `SelectColPipe`.
  - `PPP_DECODE_H2_SUMMARY = CrossStudyH2SummaryTask.create("ppp_decode_h2_summary", ...)`.
- `rg.py`:
  - `PPP_DECODE_RG_ALL_VARIANTS` and `PPP_DECODE_RG_CIS_EXCLUDED`, built with
    `CrossStudyProteinRgTask.create`. A = `PPP_STUDY`, B = `DECODE_STUDY`, LD scores =
    `THOUSAND_GENOME_EUR_LD_REFERENCE_DATA_V1_CONSOLIDATE`, and the two variant sets.
  - `PPP_DECODE_RG_ALL_VARIANTS_WELL_ESTIMATED` and `PPP_DECODE_RG_CIS_EXCLUDED_WELL_ESTIMATED`:
    a `PipeDataFrameTask` with `filter_both_studies_h2_z_pipe(study_a=PPP_STUDY.study_name, study_b=DECODE_STUDY.study_name)` over each raw task,
    joined back to `PPP_DECODE_ASSAY_PAIRS` for the covariates. Build the join with the
    `JoinDataFramesTask` constructor and an explicit meta, as in Task 7, on the two assay-id
    columns.

- [ ] **Step 1: Write the asset modules.**
- [ ] **Step 2: Materialize the pair table, the h² comparison and the h² summary.** These are
  cheap and depend on assets that are already built. Find the repo's single-asset build command
  in `tasks.py`, then write `experiments/claude/ppp_decode_pairs_check.py`, which prints:
  - the pair count;
  - the distinct `ppp_assay_id`, `decode_assay_id` and `uniprot` counts;
  - the representative count;
  - the `ppp_uniprot_agrees` false count;
  - the comparison row count by variant set;
  - the summary table.

  Run it with `| tee experiments/claude/logs/ppp_decode_pairs_check.log`. Expected:
  - 1,980 pairs, 1,846 OIDs and 1,957 SeqIds;
  - representatives equal to the distinct UniProt count among the pairs;
  - 8 rows with `ppp_uniprot_agrees` false;
  - comparison rows ≤ 2 × 1,980, with the cis_excluded count lower because of proteins without
    coordinates.

  Any other number is a finding: stop and report it.
- [ ] **Step 3: Do not run the rg tasks here.** They read about 4,000 slim files and take a long
  time; the user launches them. Instead, check that both rg tasks build their dependency graph:
  import `rg.py` and call `.deps` on each task.
- [ ] **Step 4: Run green into a log and read it, then commit.** Commit the assets and the
  check script; do not commit logs.
  `git commit -m "Add PPP vs deCODE cross-study h2 comparison and rg assets"`

---

## Deferred to a follow-up (per the spec's out-of-scope list)

- Figures (h² scatter, Δh² and h2_diff_z histograms, rg distribution and stratification) belong
  to the docs-page follow-up, through the existing figure-task machinery.
- This plan delivers the numeric summary table only.
- Constraining the intercept, the Generation Scotland leaf, and the UniProt-join pair producer.
