# Polars Liftover Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** A gwaslab-free liftover: a cached chain-block table, an eager polars `liftover_variants`
function, and a `LiftoverTask` that lifts tables larger than memory one chromosome at a time,
validated against UCSC `liftOver` and the existing gwaslab asset.

**Architecture:** `parse_chain` turns a UCSC chain into a block table, with source-disjointness
asserted. `ChainSegmentsTask` caches that table. `lift_with_status` maps an in-memory frame with
`join_asof` and gives every row a status. `LiftoverTask` filters the source one chromosome at a
time, lifts each, writes per-chromosome parts, and concatenates them. This is the
`GenomeReferenceHarmonizationTask` pattern.

**Tech Stack:** polars 2.2, attrs, pytest; bioconda `ucsc-liftover` (validation only, via
`pixi exec`).

**Spec:** `experiments/claude/design_specs/2026-12-09-polars-liftover-design.md`

## Global Constraints

- Run everything via `pixi r ...`. After each task, run
  `pixi r invoke green 2>&1 | tee experiments/claude/logs/liftover_green.log` and read the log;
  exit code 0 alone proves nothing.
- Docstrings: no backticks, no RST. Define dimensions, coordinate conventions (0-based half-open vs
  1-based) and acronyms in docstrings.
- Docstrings that describe chain-file fields cite the UCSC chain format specification,
  https://genome.ucsc.edu/goldenPath/help/chain.html. These are the module docstring of
  `chain_parsing.py`, the `parse_chain` and `ChainSegments` docstrings (which define each block
  column in terms of the chain fields it comes from), and the `ChainSegmentsTask` docstring.
- Column names come from constants (`GWASLAB_*_COL`, the new `LIFTOVER_*` constants), never
  literals.
- Arguments are `@frozen` attrs classes. Cross-field invariants go in `__attrs_post_init__`. No bare
  tuples returned, no `Any`, no `Callable[...]`, no monkeypatching.
- Chromosome coding: integers 1–22, X = 23, on input and output. Supported for liftover: 1–23
  only; everything else gets status `unsupported_chrom`.
- Statuses, in priority order: `unsupported_chrom`, `unmapped`, `span_broken`, `cross_chrom`,
  `reverse_strand_indel`, `mapped`.
- Failed rows have null target chrom and pos, never −1.
- No FASTA anywhere in the Task or the function. FASTA appears only in the validation script.
- Output of `LiftoverTask` is a single parquet FileAsset. There is no side file.
- Never commit logs. Stage explicit paths only. Commit on branch `alphagenome-notes`, or on a new
  branch from it if the user asks.

**Deviations from the spec, decided here:**

- **Layout.** All modules live in `mecfs_bio/build_system/task/liftover/`, matching
  `genome_reference_harmonization/`, rather than a separate `build_system/liftover/` package.
- **Part files.** `LiftoverTask` writes per-chromosome part files and concatenates them with
  `sink_parquet`, as the harmonizer does, rather than appending through a `ParquetWriter`.
- **Target chromosome columns.** The block table carries both `tgt_contig` (the UCSC name, a
  string) and `tgt_chrom` (an integer, null for non-primary contigs).

## Review Focus

The inputs or conditions most likely to cause trouble that the spec does not spell out:

1. **Reverse-strand MNP position.** A k-base MNP on a reverse block must take the target position
   of its *last* source base, because the target-leftmost base comes from the source-rightmost base.
   Test in Task 2.
2. **Re-lifting an already lifted table.** For example a table lifted hg38 → hg19, then lifted
   back. The existing `LIFTOVER_SRC_*` columns would be overwritten silently and the original
   source lost. Expected: fail with a clear message. Test in Task 2.
3. **Alleles that cannot be complemented on a reverse block.** For example `N`, `-`, `D`/`I` codes,
   or lowercase. `reverse_complement_expr` leaves unknown characters unchanged, which would be
   silently wrong. Expected: uppercase first, then fail naming the offending rows if any
   reverse-block allele is not `[ACGT]+`. Forward-block rows are untouched. Test in Task 2.
4. **Null or non-positive positions, null alleles.** Expected: fail with a clear message, as the
   harmonizer does for null key columns. Test in Task 2.
5. **Source rows only on unsupported chromosomes, or an empty source.** Expected: fail. All rows
   unsupported is caught by the mapped-fraction guard; an empty source has its own assertion. Test
   in Task 3.

---

### Task 1: Constants, chain parsing, `ChainSegmentsTask`, chain assets

**Files:**
- Create: `mecfs_bio/constants/liftover_constants.py`
- Create: `mecfs_bio/build_system/task/liftover/__init__.py`
- Create: `mecfs_bio/build_system/task/liftover/chain_parsing.py`
- Create: `mecfs_bio/build_system/task/liftover/chain_segments_task.py`
- Create: `mecfs_bio/assets/reference_data/liftover_chains/__init__.py`, `raw/__init__.py`,
  `raw/ucsc_hg19_to_hg38_chain.py`, `raw/ucsc_hg38_to_hg19_chain.py`, `processed/__init__.py`,
  `processed/hg19_to_hg38_chain_segments.py`, `processed/hg38_to_hg19_chain_segments.py`
- Test: `test_mecfs_bio/unit/build_system/task/liftover/__init__.py`,
  `test_mecfs_bio/unit/build_system/task/liftover/liftover_fixtures.py`,
  `test_mecfs_bio/unit/build_system/task/liftover/test_chain_parsing.py`

**Interfaces:**
- Produces, in `liftover_constants.py`:
  - `LiftoverStatus = Literal["unsupported_chrom", "unmapped", "span_broken", "cross_chrom", "reverse_strand_indel", "mapped"]`
  - `LIFTOVER_STATUS_COL = "LIFTOVER_STATUS"`, `LIFTOVER_SRC_CHROM_COL = "LIFTOVER_SRC_CHROM"`,
    `LIFTOVER_SRC_POS_COL = "LIFTOVER_SRC_POS"`, `LIFTOVER_REVERSE_COL = "LIFTOVER_REVERSE"`
  - `SUPPORTED_LIFTOVER_CHROMS: frozenset[int] = frozenset(range(1, 24))`
  - Block columns: `CHAIN_SRC_CHROM_COL = "src_chrom"`, `CHAIN_SRC_START_COL = "src_start"`,
    `CHAIN_SRC_END_COL = "src_end"`, `CHAIN_TGT_CONTIG_COL = "tgt_contig"`,
    `CHAIN_TGT_CHROM_COL = "tgt_chrom"`, `CHAIN_TGT_START_COL = "tgt_start"`,
    `CHAIN_REVERSE_COL = "reverse"`, `CHAIN_ID_COL = "chain_id"`,
    `CHAIN_SCORE_COL = "chain_score"`
- Produces, in `chain_parsing.py`:
  - `@frozen class ChainSegments: blocks: pl.DataFrame`
  - `parse_chain(path: Path) -> ChainSegments`, which reads a gzipped or plain UCSC chain
  - `load_chain_segments(path: Path) -> ChainSegments`, which reads the cached parquet; the
    invariants are rechecked by the constructor
  - `ucsc_contig_to_chrom(contig: str) -> int | None`: `"chr1"`…`"chr22"` → 1–22, `"chrX"` → 23,
    anything else → None
- Produces, in `chain_segments_task.py`: `ChainSegmentsTask(Task)` with fields
  `meta: ReferenceFileMeta`, `chain_file_task: Task`, `source_build: GenomeBuild`,
  `target_build: GenomeBuild`; `ChainSegmentsTask.create(asset_id: str, chain_file_task: Task,
  source_build: GenomeBuild, target_build: GenomeBuild) -> ChainSegmentsTask`;
  `CHAIN_BLOCKS_FILENAME = "chain_blocks.parquet"`
- Produces, as assets: `UCSC_HG19_TO_HG38_CHAIN`, `UCSC_HG38_TO_HG19_CHAIN` (DownloadFileTask);
  `HG19_TO_HG38_CHAIN_SEGMENTS`, `HG38_TO_HG19_CHAIN_SEGMENTS` (ChainSegmentsTask)

Chain format, for the parser (specification: https://genome.ucsc.edu/goldenPath/help/chain.html,
cited in the docstrings per Global Constraints). A header line is
`chain score tName tSize tStrand tStart tEnd qName qSize qStrand qStart qEnd id`, followed by data
lines `size dt dq` and a final line `size`. The t side is the source, the q side the target.
Assert `tStrand == "+"`. Source blocks start at `tStart` and advance by `size + dt`; target blocks
start at `qStart` and advance by `size + dq`. When `qStrand == "-"`, q coordinates are on the
reverse strand, so store the forward start `tgt_start = qSize - (q_pos + size)`. Drop blocks whose
source contig has no `ucsc_contig_to_chrom` code. Blocks on primary chromosome Y (code None) are
dropped too. Python line iteration is fine: there are fewer than 200k blocks.

`ChainSegments.__attrs_post_init__` asserts:
- the schema is exactly the nine block columns, with Int64 for coordinates, ids and score;
- every block has `src_end > src_start`;
- blocks are disjoint on the source per `src_chrom`: after sorting by (`src_chrom`, `src_start`),
  each `src_start` ≥ the previous `src_end` in the same chromosome;
- on failure, report the first overlapping pair with its chain ids.

`liftover_fixtures.py` holds `write_chain(path: Path, text: str) -> Path`. Each test writes its own
few-line chain, with sizes small enough to read: for example `tSize` 1000, blocks of 10–100 bp.

- [ ] **Step 1: Write the failing tests in `test_chain_parsing.py`**

```python
def test_forward_chain_blocks_advance_by_gaps(tmp_path):
    # chain 100 chr1 1000 + 100 230 chr1 1000 + 500 640 1 / "50 10 20" / "70"
    segs = parse_chain(write_chain(tmp_path / "c.chain", FORWARD_TWO_BLOCKS))
    rows = segs.blocks.sort(CHAIN_SRC_START_COL).select(
        CHAIN_SRC_START_COL, CHAIN_SRC_END_COL, CHAIN_TGT_START_COL).rows()
    assert rows == [(100, 150, 500), (160, 230, 570)]

def test_reverse_chain_stores_forward_target_start(tmp_path):
    # qSize 1000, qStrand "-", qStart 200, one block of size 50 -> tgt_start = 1000 - 250 = 750
    segs = parse_chain(write_chain(tmp_path / "c.chain", REVERSE_ONE_BLOCK))
    assert segs.blocks[CHAIN_TGT_START_COL].to_list() == [750]
    assert segs.blocks[CHAIN_REVERSE_COL].to_list() == [True]

def test_non_primary_target_has_null_chrom_and_keeps_contig(tmp_path): ...
    # tgt_contig == "chr6_GL000250v2_alt", tgt_chrom is null; chrX source -> src_chrom 23

def test_overlapping_source_blocks_fail(tmp_path):
    # two chains whose source intervals on chr1 overlap by one base
    with pytest.raises(AssertionError):
        parse_chain(write_chain(tmp_path / "c.chain", OVERLAPPING_CHAINS))

def test_abutting_source_blocks_are_accepted(tmp_path): ...
    # block A ends at 150, block B (another chain) starts at 150: parses
```

- [ ] **Step 2: Run them and confirm they fail**

Run: `pixi r pytest test_mecfs_bio/unit/build_system/task/liftover/test_chain_parsing.py -v`
Expected: FAIL (ImportError).

- [ ] **Step 3: Implement `liftover_constants.py` and `chain_parsing.py`** as specified above.

- [ ] **Step 4: Run the tests and confirm they pass** (same command).

- [ ] **Step 5: Implement `ChainSegmentsTask`**

`execute`: `parse_chain(fetch(chain_file_task.asset_id).path)`, then write
`scratch_dir / CHAIN_BLOCKS_FILENAME` with `polars.write_parquet`, then return a FileAsset.
`create` asserts `source_build != target_build` and builds
`ReferenceFileMeta(group="liftover_chains", sub_group=f"hg{source_build}_to_hg{target_build}", sub_folder=PurePath("processed"), id=asset_id, extension=".parquet", read_spec=DataFrameReadSpec(DataFrameParquetFormat()))`.
`deps` is `[chain_file_task]`.

Add one Task-level test, `test_chain_segments_task_round_trips_through_parquet`. It uses
`FakeTask`, a `fetch` closure and `make_wf()`, as in
`genome_reference_harmonization/genome_reference_fixtures.py::run_harmonization`, and asserts that
`load_chain_segments(result.path).blocks` equals `parse_chain(...)`.

- [ ] **Step 6: Add the chain assets**

The DownloadFileTasks follow the `magma_ensembl_gene_location_reference_data_build_37.py` pattern,
with `ReferenceFileMeta(group="liftover_chains", sub_group=..., sub_folder=PurePath("raw"), extension=".gz", filename=...)`.

| Asset | URL | md5 |
|-------|-----|-----|
| `UCSC_HG19_TO_HG38_CHAIN` | `https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz` | `35887f73fe5e2231656504d1f6430900` |
| `UCSC_HG38_TO_HG19_CHAIN` | `https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz` | `ff3031d93792f4cbb86af44055efd903` |

The md5s are those of gwaslab's bundled copies, measured 2026-12-09. Then:
- `HG19_TO_HG38_CHAIN_SEGMENTS = ChainSegmentsTask.create("hg19_to_hg38_chain_segments", UCSC_HG19_TO_HG38_CHAIN, source_build="19", target_build="38")`;
- `HG38_TO_HG19_CHAIN_SEGMENTS`, the same in reverse.

- [ ] **Step 7: Materialize both segment assets once with the default runner**

Use a short throwaway script in the scratchpad. Expected: both build. If a download fails the md5
check, UCSC's current file differs from gwaslab's bundled copy. Stop and report: the spec's
chain-identity premise needs revisiting. Do not substitute the new md5 silently.

Then confirm the parsed block counts:
- 53,950 for hg19→hg38 and 185,795 for hg38→hg19, before dropping non-primary source contigs;
- after dropping, the counts are at most these.

- [ ] **Step 8: Run `invoke green` per Global Constraints, then commit**

```bash
git add mecfs_bio/constants/liftover_constants.py mecfs_bio/build_system/task/liftover/ \
  mecfs_bio/assets/reference_data/liftover_chains/ test_mecfs_bio/unit/build_system/task/liftover/
git commit -m "Add UCSC chain parsing and ChainSegmentsTask for polars liftover"
```

---

### Task 2: `lift_with_status` and `liftover_variants`

**Files:**
- Create: `mecfs_bio/build_system/task/liftover/liftover_variants.py`
- Test: `test_mecfs_bio/unit/build_system/task/liftover/test_liftover_variants.py`

**Interfaces:**
- Consumes: `ChainSegments`, the constants from Task 1, and `reverse_complement_expr(column: str) -> pl.Expr`
  from `genome_reference_harmonization/allele_classes.py`.
- Produces:
  - `@frozen class LiftoverColumns`, with fields `chrom`, `pos`, `ea`, `nea` (str) defaulting to
    `GWASLAB_CHROM_COL`, `GWASLAB_POS_COL`, `GWASLAB_EFFECT_ALLELE_COL` and
    `GWASLAB_NON_EFFECT_ALLELE_COL`.
  - `@frozen class LiftoverOptions`, with fields `keep_failed: bool = False`,
    `allow_cross_chrom: bool = False` and `min_mapped_fraction: float = 0.99`. Post-init asserts
    `0 < min_mapped_fraction <= 1`.
  - `assert_liftover_input_schema(schema: pl.Schema, columns: LiftoverColumns) -> None`: the four
    columns are present, chrom and pos are integer dtypes, and no `LIFTOVER_*` column is already
    present.
  - `lift_with_status(variants: pl.DataFrame, segments: ChainSegments, columns: LiftoverColumns, options: LiftoverOptions) -> pl.DataFrame`:
    every input row, in input order, with all input columns plus `LIFTOVER_SRC_CHROM_COL`,
    `LIFTOVER_SRC_POS_COL`, `LIFTOVER_REVERSE_COL` and `LIFTOVER_STATUS_COL`. Target chrom and pos
    are null unless the status is `mapped`.
  - `drop_failed_unless_kept(lifted: pl.DataFrame, options: LiftoverOptions) -> pl.DataFrame`:
    when `keep_failed` is False, keep only `mapped` rows and drop the status column.
  - `liftover_variants(variants, segments, columns, options) -> pl.DataFrame`, which is
    `drop_failed_unless_kept(lift_with_status(...), options)`.

Algorithm notes the signature does not determine:

- **Preconditions.** Run `assert_liftover_input_schema`; no nulls in the four columns; `pos >= 1`.
- **Coordinates.** `pos0 = pos - 1`; `span = max(len(ea), len(nea))`; `end0 = pos0 + span - 1`.
- **Lookups.** `join_asof` requires both frames to be sorted by the `on` key. `lift_with_status`
  does all sorting itself; callers may pass rows in any order.
  - Add a row index to the variants.
  - Sort the variants by `pos0` and the blocks by `src_start`, then `join_asof` (backward, `by`
    chrom, with a block-index column on the blocks). The hit is valid iff `pos0 < src_end`.
  - For rows with `span > 1`, repeat with the variants re-sorted by `end0`. `span_broken` iff the
    end lookup misses or hits a different block.
  - Restore input order by the row index.

  These are in-memory sorts of one call's frame, at most one chromosome when called from
  `LiftoverTask`, so they don't affect the memory bound.
- **Mapping.** For a forward block, `tgt0(x) = tgt_start + (x - src_start)`. For a reverse block,
  `tgt0(x) = tgt_start + (src_end - 1 - x)`. Output `pos = tgt0(pos0) + 1` on forward blocks.
  On reverse blocks it is `tgt0(end0) + 1`; this is Review Focus item 1.
- **Alleles.**
  - Reverse block with equal-length alleles: uppercase, assert `^[ACGT]+$` (Review Focus item 3),
    then `reverse_complement_expr` on both.
  - Reverse block with unequal lengths: `reverse_strand_indel`.
- **cross_chrom.** Applies when `tgt_chrom` is null, or when `tgt_chrom != src chrom` and not
  `options.allow_cross_chrom`.
- **Status.** Take the first matching status in the Global Constraints priority order.

Test chain for most cases, one string constant in `liftover_fixtures.py` (`TOY_CHAIN`):
- chr1 [100, 150) forward to chr1 start 500;
- gap [150, 160);
- chr1 [160, 230) forward to chr1 start 570;
- chr1 [300, 350) reverse to chr1, forward target start 750;
- chr1 [400, 420) forward to chr2 start 10;
- chr1 [450, 470) forward to `chr6_GL000250v2_alt` start 0.

1-based positions below are `src0 + 1`.

- [ ] **Step 1: Write the failing tests**

```python
def test_forward_block_first_and_last_base():
    out = lift([snv(1, 101), snv(1, 150)])            # src0 100 and 149
    assert out[GWASLAB_POS_COL].to_list() == [501, 550]

def test_reverse_snv_position_and_complement():
    out = lift([snv(1, 301, ea="A", nea="G")])        # src0 300 -> 750 + (349 - 300) = 799
    assert (out[GWASLAB_POS_COL][0], out["EA"][0], out["NEA"][0]) == (800, "T", "C")

def test_reverse_mnp_takes_last_base_position():
    out = lift([mnp(1, 301, ea="AC", nea="GT")])      # end0 301 -> 798 -> pos 799
    assert (out[GWASLAB_POS_COL][0], out["EA"][0], out["NEA"][0]) == (799, "GT", "AC")

def test_statuses(): # keep_failed=True
    rows = [snv(1, 155), indel(1, 148, nea="A", ea="AGGGG"), snv(1, 401), snv(1, 451),
            indel(1, 305, nea="A", ea="AT"), snv(24, 1000), snv(1, 101)]
    assert statuses(lift(rows, keep_failed=True)) == [
        "unmapped", "span_broken", "cross_chrom", "cross_chrom",
        "reverse_strand_indel", "unsupported_chrom", "mapped"]

def test_failed_rows_have_null_target_and_keep_source(): ...
    # keep_failed=True: unmapped row has null CHR/POS, LIFTOVER_SRC_POS == 155

def test_allow_cross_chrom_maps_to_primary_but_not_alt(): ...
    # snv(1,401) -> CHR 2, POS 11, mapped; snv(1,451) stays cross_chrom

def test_default_drops_failed_rows_keeps_columns_and_order(): ...
    # input rows deliberately not sorted by position (e.g. POS 220, 101, 180, 130);
    # extra column "BETA" survives; output order follows input order; no LIFTOVER_STATUS column

def test_relifting_a_lifted_table_fails():
    with pytest.raises(AssertionError):
        liftover_variants(liftover_variants(frame([snv(1, 101)]), ...), ...)

def test_uncomplementable_allele_on_reverse_block_fails():
    with pytest.raises(AssertionError):
        lift([snv(1, 301, ea="N", nea="G")])

def test_lowercase_reverse_alleles_are_uppercased_and_complemented(): ...
    # ea="a", nea="g" -> "T", "C"

def test_null_or_nonpositive_position_fails(): ...       # parametrize: None, 0
def test_string_chrom_column_fails(): ...                # CHR as "1"
```

`lift`, `frame`, `snv`, `mnp`, `indel` and `statuses` are small helpers in `liftover_fixtures.py`,
built from `TOY_CHAIN` via `parse_chain`.

- [ ] **Step 2: Run them and confirm they fail**

Run: `pixi r pytest test_mecfs_bio/unit/build_system/task/liftover/test_liftover_variants.py -v`
Expected: FAIL (ImportError).

- [ ] **Step 3: Implement `liftover_variants.py`** as specified above.

- [ ] **Step 4: Run the tests and confirm they pass**, each well under 1 s.

- [ ] **Step 5: Run `invoke green`, then commit**

```bash
git add mecfs_bio/build_system/task/liftover/liftover_variants.py \
  test_mecfs_bio/unit/build_system/task/liftover/
git commit -m "Add polars liftover_variants with per-row status"
```

---

### Task 3: `LiftoverTask`

**Files:**
- Create: `mecfs_bio/build_system/task/liftover/liftover_task.py`
- Test: `test_mecfs_bio/unit/build_system/task/liftover/test_liftover_task.py`

**Interfaces:**
- Consumes: `ChainSegmentsTask` (its `source_build`, `target_build`, `asset_id`),
  `load_chain_segments`, `lift_with_status`, `drop_failed_unless_kept`,
  `assert_liftover_input_schema`, `LiftoverColumns`, `LiftoverOptions`, and
  `scan_dataframe_asset(asset, meta).to_polars()`.
- Produces:
  - `LiftoverTask(Task)` with fields `meta: FilteredGWASDataMeta`, `source_task: Task`,
    `chain_task: ChainSegmentsTask`, `columns: LiftoverColumns`, `options: LiftoverOptions`.
  - `LiftoverTask.create(asset_id: str, source_task: Task, chain_task: ChainSegmentsTask, columns: LiftoverColumns = LiftoverColumns(), options: LiftoverOptions = LiftoverOptions()) -> LiftoverTask`.
  - `LIFTED_FILENAME = "lifted.parquet"`.

`create`:
- assert the source meta is a `FilteredGWASDataMeta` or `GWASSummaryDataFileMeta`, naming the type
  otherwise;
- assert `genome_build is not None` (the message says to set it in the source asset's meta);
- assert `genome_build == chain_task.source_build`;
- the output meta is `FilteredGWASDataMeta(id=AssetId(asset_id), trait=..., project=..., sub_dir="processed", read_spec=DataFrameReadSpec(DataFrameParquetFormat()), genome_build=chain_task.target_build, harmonization_info=None)`.
  `harmonization_info` is always None: the target build's REF is not checked.

`execute` reads as:
1. scan the source;
2. `assert_liftover_input_schema`;
3. assert the source is non-empty;
4. list the chromosomes present (streaming collect of unique chrom);
5. for each chromosome: filter, then `collect(engine="streaming")`, then `lift_with_status`, then
   add to the status counts, then `drop_failed_unless_kept`, then write `parts/chr{c}.parquet`;
6. log the counts;
7. assert mapped/total ≥ `min_mapped_fraction`, with a message carrying the counts and "wrong chain
   direction or source build?";
8. `pl.concat([pl.scan_parquet(p) ...]).sink_parquet(scratch_dir / LIFTED_FILENAME)`;
9. return the FileAsset.

Use a frozen `LiftoverStatusCounts` to accumulate, with `add(counts: dict[LiftoverStatus, int])`
returning a new instance, and properties `total` and `mapped`. A chromosome whose lifted part is
empty writes no part. If no part is written, the mapped-fraction assertion has already failed.

- [ ] **Step 1: Write the failing tests**

Use a `run_liftover(work_dir, frame, source_meta, options)` helper in `liftover_fixtures.py`. It
follows `run_harmonization`: write `TOY_CHAIN` and the frame, use FakeTasks for the source and
chain-file inputs, and build the real `ChainSegmentsTask.create(...)` as `chain_task`. Executing
the chain task first produces its parquet for `fetch`.

```python
def test_multi_chromosome_source_matches_per_chromosome_function(tmp_path):
    # TOY_CHAIN extended with a chrX (code 23) forward block; rows on chr1 and chr23 interleaved
    out = run_liftover(tmp_path, frame, b19_meta())
    expected = pl.concat([liftover_variants(frame.filter(CHR == c), ...) for c in (1, 23)])
    assert_frame_equal(out, expected, check_row_order=False)

def test_output_meta_carries_target_build_and_no_harmonization(): ...
    # task.meta.genome_build == "38" and task.meta.harmonization_info is None

def test_source_without_build_is_refused():
    with pytest.raises(AssertionError):
        LiftoverTask.create("x", FakeTask(meta=meta_with_build(None)), chain_task)

def test_source_with_wrong_build_is_refused(): ...      # build "38" into an hg19->hg38 chain

def test_mapped_fraction_guard_fails(tmp_path):
    # 1 mapped row, 1 unmapped row, min_mapped_fraction 0.99
    with pytest.raises(AssertionError): run_liftover(...)

def test_only_unsupported_chromosomes_fails(tmp_path): ...  # all rows CHR 25
def test_empty_source_fails(tmp_path): ...
def test_keep_failed_keeps_status_column_in_single_file(tmp_path): ...
```

- [ ] **Step 2: Run them and confirm they fail**

Run: `pixi r pytest test_mecfs_bio/unit/build_system/task/liftover/test_liftover_task.py -v`
Expected: FAIL (ImportError).

- [ ] **Step 3: Implement `liftover_task.py`.** `execute` stays a high-level spec, with helpers
  as free functions.

- [ ] **Step 4: Run the tests and confirm they pass.**

- [ ] **Step 5: Run `invoke green`, then commit**

```bash
git add mecfs_bio/build_system/task/liftover/liftover_task.py \
  test_mecfs_bio/unit/build_system/task/liftover/
git commit -m "Add LiftoverTask: per-chromosome polars liftover with build checks"
```

---

### Task 4: Validation script

**Files:**
- Create: `experiments/claude/liftover/validate_polars_liftover.py`
- Output: `experiments/claude/logs/validate_polars_liftover.log` (never committed)

**Interfaces:**
- Consumes: `HG38_TO_HG19_CHAIN_SEGMENTS`, `HG19_TO_HG38_CHAIN_SEGMENTS`, `UCSC_HG38_TO_HG19_CHAIN`,
  `LiftoverTask`, `liftover_variants`, `DEFAULT_RUNNER`, and these sources:
  - `DECODE_ME_GWAS_1_BUILD_38_HARMONIZED` (hg38, `genome_build="38"`; the input for our liftover);
  - `DECODE_ME_GWAS_1_LIFTOVER_TO_37_PARQUET` (gwaslab's b37 output);
  - `UCSC_HG19_INDEXED_FASTA` (for check 4 only).

The script defines a `LiftoverTask` on `DECODE_ME_GWAS_1_BUILD_38_HARMONIZED` and materializes it
with `DEFAULT_RUNNER`. Each check is a function that logs counts and asserts its conclusion. The
module docstring carries the run command, with `2>&1 | tee` to the log.

- [ ] **Step 1: Chain identity and disjointness.** Assert the downloaded md5s (enforced by
  DownloadFileTask) and that `load_chain_segments` succeeds on both chains.

- [ ] **Step 2: Compare with UCSC liftOver.**
  - Write the hg38 SNVs as a 0-based BED.
  - Run `pixi exec -c conda-forge -c bioconda -s ucsc-liftover liftOver in.bed <chain> out.bed unmapped.bed` and the same with
    `-multiple`, via `execute_command`.
  - Assert our mapped positions equal liftOver's for 100% of SNVs both map.
  - Assert the unmapped sets are equal, treating our `cross_chrom` to a non-primary contig as
    liftOver-mapped to that contig.
  - Assert `-multiple` gives no input with more than one output line.

- [ ] **Step 3: Compare with the gwaslab asset.**
  - Print both schemas and pick the variant identifier column that both carry from the raw
    DecodeME file. If there is none, join on (b37 chrom, b37 pos, unordered alleles) within the
    variants present in both inputs.
  - Assert equal b37 positions for all rows both keep.
  - Assign every one-sided row to one of: `cross_chrom`, `span_broken`, `reverse_strand_indel`,
    input-set difference (gwaslab's input was `DECODE_ME_FILTER_SNPS_GWAS_1_TASK`), or gwaslab
    basic-check removal.
  - Assert the "unexplained" count is 0.

- [ ] **Step 4: Reverse-strand SNVs.** Count rows with `LIFTOVER_REVERSE`. Look up the hg19 base at
  each position and assert that our NEA or EA equals REF on (nearly) all of them, while gwaslab's
  uncomplemented alleles do not. Log both fractions.

- [ ] **Step 5: Round trip.** Lift the b37 output back with `HG19_TO_HG38_CHAIN_SEGMENTS`. Log the
  fraction for which (chrom, pos) equals `LIFTOVER_SRC_CHROM` / `LIFTOVER_SRC_POS`.

- [ ] **Step 6: Performance and memory.**
  - Time the `LiftoverTask` execute in a child process and read its peak RSS
    (`resource.getrusage(RUSAGE_CHILDREN).ru_maxrss`).
  - Assert peak RSS is less than the collected source's `estimated_size()`.
  - Do the same for a `GWASLabCreateSumstatsTask(liftover_to="19")` on the gwaslab input, and log
    both.

- [ ] **Step 7: Run the script.** Read the whole log and write its key numbers into a "Validation
  results" section appended to the spec (counts per category, round-trip fraction, time, peak RSS).
  If any assertion fails, stop and report instead of loosening it.

- [ ] **Step 8: Run `invoke green`, then commit the script and the spec update** (not the log).

```bash
git add experiments/claude/liftover/validate_polars_liftover.py \
  experiments/claude/design_specs/2026-12-09-polars-liftover-design.md
git commit -m "Validate polars liftover against UCSC liftOver and gwaslab on DecodeME"
```

---

## Out of scope

- Wiring the liftover into AlphaGenome step [A]; that is a separate plan.
- Migrating any existing gwaslab liftover asset.
- The normalization pipe, a T2T chain, interval liftover.
