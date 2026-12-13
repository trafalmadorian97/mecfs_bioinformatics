# Polars-based liftover Task: design

Status: **implemented and validated** (see [Validation results](#validation-results)).
Originally It came out of the AlphaGenome locus-interpretation sketch
(`2026-12-09-alphagenome-locus-interpretation-design.md`, step [A]), which needs b37 → hg38
coordinates. It is meant for general use.

## Problem

Every liftover in the repo today goes through gwaslab: `GWASLabCreateSumstatsTask(liftover_to=...)`
or `gwaslab_transform_sumstats.py`. There are about 15 call sites, for example
`decode_me_gwas_1_sumstats_liftover_to_37.py`, `liu_et_al_2023_eur_liftover_to_37_sumstats.py` and
`syncope_sumstats_liftover.py`.

**What gwaslab actually does** (read from the installed gwaslab 4.x; `hm/hm_liftover_v2.py`):

- It delegates to the `sumstats_liftover` package (1.1.0). That package parses a UCSC chain file
  into ungapped blocks, builds a non-overlapping "best disjoint cover" over the source coordinates
  (where blocks overlap, the highest chain score wins), and maps positions by per-chromosome numpy
  binary search. The core is already vectorized.
- The chain files are the UCSC `hg19ToHg38.over.chain.gz` / `hg38ToHg19.over.chain.gz`, bundled
  in `gwaslab/data/chains/`.
- The cost and the awkwardness come from the `Sumstats` wrapper. Input and output have to be a
  gwaslab Sumstats asset: a pandas round trip, chromosome-name normalization, status-code
  bookkeeping, and a `basic_check` that usually comes along with it.

**Overlapping blocks do not occur in these chains.** The best-disjoint-cover step handles source
positions covered by more than one block ("multi-hit"). Measured on gwaslab's bundled copies
(2026-12-09), neither chain has any overlapping blocks on the source side:

| Chain | Ungapped blocks | Overlapping source blocks |
|-------|-----------------|---------------------------|
| `hg19ToHg38` | 53,950 | 0 |
| `hg38ToHg19` | 185,795 | 0 |

UCSC liftOver chains are derived from alignment nets, which place each source base in at most one
block. So with these chains every source base has at most one target, and gwaslab's multi-hit
handling never triggers. This design asserts that invariant instead of handling multi-hits (see
[ChainSegmentsTask](#2-chainsegmentstask-chain--block-table-cached)).

**Behaviours we would rather choose than inherit:**

1. **Alleles are not complemented on reverse-strand mappings.** `liftover_df` computes a strand
   column; gwaslab drops it before returning. SNVs in inverted segments keep source-strand alleles.
   Later reference harmonization repairs non-palindromic SNVs, but palindromic ones can only be
   resolved by panel frequency, or are dropped.
2. **Indels are lifted by their start position only.** An indel whose span crosses a block
   boundary, or a gap in the target, is not detected. On a reverse-strand block the VCF anchor base
   is on the wrong side.
3. **Original coordinates are discarded.** A lifted table no longer knows where its rows came from.
   Recovering native coordinates later then needs a second liftover in the opposite direction,
   which is not guaranteed to round-trip.

## Goals

- A pure-polars liftover **function** and a thin **Task** that works on any dataframe asset with
  chromosome / position / allele columns. No gwaslab, no pandas.
- **Bounded memory.** The Task must work on summary statistics too large to fit in the 16 GB
  budget. Peak memory scales with the largest single chromosome, not with the whole table (see
  [Memory](#memory-one-chromosome-at-a-time)).
- Explicit, per-row **status** for every non-trivial outcome. Default output keeps only cleanly
  mapped rows, and logs counts per status.
- **Keeps all input columns** and adds the source coordinates as columns.
- Reverse-complements alleles on reverse-strand SNV mappings.
- Fast enough that liftover is never the bottleneck of a GWAS processing chain: seconds to tens of
  seconds for ~10M rows, measured in validation.
- Validated against UCSC `liftOver` and the current gwaslab path, before any production asset uses
  it.

Non-goals:

- Reference-allele checking, and any use of a FASTA. `GenomeReferenceHarmonizationTask` is the one
  harmonizer; the pattern is liftover → harmonize.
- Normalizing raw tables (chromosome strings, `chr` prefixes). The input must already use the
  repo's coding; see [Future work](#future-work).
- Non-human assemblies, hg18, and T2T-CHM13 for now.
- Lifting intervals (BED regions). Possible later; v1 lifts point variants.
- Migrating existing gwaslab liftover assets (see [Rollout](#rollout)).

## Design

### Layering

| Piece | Layer |
|-------|-------|
| Chain parsing, liftover function, statuses | `mecfs_bio/build_system/liftover/` (pure functions) |
| `ChainSegmentsTask`, `LiftoverTask` | `mecfs_bio/build_system/task/liftover/` |
| `Literal` vocabularies (statuses) and output column names | `mecfs_bio/constants/liftover_constants.py` |
| Chain URLs + md5s, the instantiated chain Tasks | `mecfs_bio/assets/reference_data/liftover_chains/` |

Build names reuse the existing `GenomeBuild` literal ("19" / "38").

### 1. Chain acquisition

A `DownloadFileTask` per direction, from UCSC with an md5, under a `ReferenceFileMeta`:

- `https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz`
- `https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz`

Downloading rather than resolving gwaslab's bundled copy keeps this independent of gwaslab's
version. Validation (below) checks that the md5 equals gwaslab's bundled file, so the comparison
with gwaslab uses identical chains.

Build naming: the chains are UCSC hg19/hg38, with `chr` prefixes. Our b37 tables are GRCh37 with
numeric chromosomes. hg19 and GRCh37 are identical on chromosomes 1–22, X and Y (they differ in
chrM and contig naming). v1 supports chromosomes 1–22 and X only. MT/Y and other contigs get status
`unsupported_chrom`. Chromosomes use the repo's numeric coding (X = 23) on both input and output.
Chain names are mapped at parse time.

### 2. `ChainSegmentsTask`: chain → block table (cached)

Parses the gzipped chain once, into a parquet FileAsset with one row per ungapped alignment block:

| Column | Meaning |
|--------|---------|
| `src_chrom` | Source chromosome, numeric (non-primary contigs dropped from the source side) |
| `src_start`, `src_end` | 0-based half-open block on the source |
| `tgt_chrom` | Target chromosome; primary or not, kept as a string (e.g. `chr6_GL000250v2_alt`) |
| `tgt_start` | Target 0-based start of the block, in **forward-strand** coordinates (converted from chain reverse-strand coordinates when `q_strand = '-'`) |
| `reverse` | bool, from the chain header's qStrand |
| `chain_id`, `chain_score` | From the header |

The parse is a pure function `parse_chain(path) -> ChainSegments` (an `@frozen` attrs wrapper of
the polars frame). Assert the invariants in `__attrs_post_init__`:

- every block has positive length;
- **blocks are disjoint on the source, per chromosome**, across all chains, not only within one.

The second invariant holds for both UCSC chains (measured above). It is what lets the lookup return
exactly one block per position. A future chain that violates it fails at parse time. Multi-hit
handling would then be designed against real data, rather than carried as untested code now.

Not every source base maps to the same chromosome. Measured on the bundled chains, source bases on
primary chromosomes 1–22, X and Y:

| Chain | To a non-primary contig | To another primary chromosome |
|-------|-------------------------|-------------------------------|
| `hg19ToHg38` | 1.30 Mb | 0.19 Mb |
| `hg38ToHg19` | 4.30 Mb | 3.39 Mb |

These rows get status `cross_chrom` (below).

### 3. The liftover function

```python
def liftover_variants(
    variants: pl.DataFrame,
    segments: ChainSegments,
    columns: LiftoverColumns,       # chrom/pos/ea/nea column names; defaults = GWASLAB_* constants
    options: LiftoverOptions,
) -> pl.DataFrame
```

The function is eager: it lifts an in-memory frame. Small callers (AlphaGenome [A], a few thousand
credible-set variants) call it directly. `LiftoverTask` feeds it one chromosome at a time, which
is how memory stays bounded. Output row order matches input order.

Input positions are 1-based (VCF/GWAS convention). Algorithm, all in polars expressions:

1. `pos0 = pos - 1`. Variant span: `[pos0, pos0 + len(NEA))` for the reference-allele span. This
   is a heuristic when the input is not REF-oriented; see "Indel spans" below.
2. **Start lookup:** `join_asof` (strategy `backward`, `by=src_chrom`) of `pos0` against the blocks'
   `src_start`. The match is valid only if `pos0 < src_end`; otherwise `unmapped`. Disjointness
   guarantees the match is the only covering block.
3. **End lookup** (multi-base spans only): the same for the span's last base. Then require the same
   block, or else `span_broken`.
4. **Map:**
   - forward block: `tgt_pos0 = tgt_start + (pos0 - src_start)`;
   - reverse block: `tgt_pos0 = tgt_start + (src_end - 1 - pos0)`.

   Output `pos = tgt_pos0 + 1`.
5. **Alleles:**
   - forward block: unchanged;
   - reverse block, SNV or MNP of equal length: reverse-complement both alleles, reusing
     `reverse_complement_expr` from `genome_reference_harmonization/allele_classes.py`;
   - reverse block, indel: status `reverse_strand_indel`, because the VCF anchor base cannot be
     reconstructed without the target FASTA.
6. **Status**, in priority order:
   1. `unsupported_chrom`
   2. `unmapped`
   3. `span_broken`
   4. `cross_chrom`: the target chromosome differs from the source chromosome, including primary →
      alt/random contig
   5. `reverse_strand_indel`
   6. `target_collision`: another row lifts to the same target (CHR, POS, EA, NEA). Every row of
      such a group gets this status. Chain blocks are disjoint on the source but not on the
      target, so distinct source variants can land on one target variant (four pairs on DecodeME
      hg38 → hg19). Dropping them keeps the output unique per variant key, which
      `GenomeReferenceHarmonizationTask` requires. The key is the ordered one the harmonizer
      checks, after complementing.
   7. `mapped`

   `cross_chrom` is a separate status rather than folded into `unmapped`, because real
   chromosome-changing mappings exist and are worth counting.
7. **Output columns:** all input columns are kept. Chrom and pos are overwritten with target
   coordinates; EA and NEA are overwritten where complemented. Added columns:

   | Column | Meaning |
   |--------|---------|
   | `LIFTOVER_SRC_CHROM`, `LIFTOVER_SRC_POS` | Source coordinates. The names are build-agnostic. The meta's build field says which build they are |
   | `LIFTOVER_REVERSE` | bool, whether the block was reverse-strand |
   | `LIFTOVER_STATUS` | `Literal` above; only when `options.keep_failed=True` |

   Rows whose status is not `mapped` have null target coordinates, never sentinel values like −1.

`LiftoverOptions`:

- `keep_failed: bool = False`. When False, only `mapped` rows are emitted, and the status column is
  dropped. When True, every row is emitted with its status, in the same single output file.
- `allow_cross_chrom: bool = False`. When True, `cross_chrom` rows to another *primary* chromosome
  are lifted and given status `mapped`; rows to non-primary contigs stay `cross_chrom`, since the
  repo's numeric coding cannot represent them.
- `min_mapped_fraction: float = 0.99`, used by the Task (below).

**Indel spans.** The span uses len(NEA). For a REF-oriented table that is the REF span. For a table
not yet harmonized, EA may be the reference allele, so the span is checked with max(len(EA),
len(NEA)). That is conservative: an indel is called `span_broken` slightly more often than
necessary, never less. The difference is negligible and documented.

### 4. `LiftoverTask`

`LiftoverTask.create(asset_id, source_task, chain_task, columns=..., options=...)`:

- **Input:** read with `scan_dataframe_asset`.
- **Build check, always.** `create()` asserts that the source meta carries a genome build and that
  it equals the chain's source build, so a b37 table can't go through `hg38ToHg19`.
  `FilteredGWASDataMeta` and `GWASSummaryFileMeta` have `genome_build: GenomeBuild | None`, so a
  source with `genome_build=None` is refused, as is any meta type without the field. When an asset
  that needs liftover lacks a build, set it in that asset's meta; if its meta type has no build
  field, add one.
- **Input coding check.** The chrom and pos columns must be integer-typed. The repo has no
  normalization pipe yet (see [Future work](#future-work)), so a raw table with string chromosomes
  fails here with a clear message rather than mapping to nothing.
- **Meta:** derived from the source task's meta (trait, project, sub_dir), with `genome_build` set
  to the chain's target build.
- **Output:** a single parquet FileAsset, with a `read_spec`. When `keep_failed=True`, failed rows
  are in the same file, marked by `LIFTOVER_STATUS`. There is no side file.
- **Execute** reads as: split the input by chromosome → lift each chromosome → append to the output
  → log status counts → assert the mapped fraction ≥ `options.min_mapped_fraction` (a cheap guard
  against a wrong chain direction or build).

#### Memory: one chromosome at a time

Two ways to meet the bounded-memory goal:

- **(a) One lazy plan**, trusting polars not to materialize large intermediates. `join_asof` needs
  both sides sorted, and whether a sort or an as-of join streams depends on the polars version and
  engine. A plan that fits today could silently materialize after an upgrade.
- **(b) One chromosome at a time.** This is the chosen design. Peak memory is bounded by the largest
  chromosome, about 8% of rows (chromosome 1 or 2), whatever polars does internally. A 150M-row
  table still has only ~12M rows on its largest chromosome. The harmonizer already works this way.

Steps:

1. **Select.** For each chromosome, filter the lazy scan to that chromosome and collect it with
   the streaming engine, as `GenomeReferenceHarmonizationTask` does. The source is scanned once
   per chromosome. For parquet sorted by chromosome, row-group statistics let each scan skip
   most of the file. A text source would be parsed once per chromosome, so convert large text
   tables to parquet first.
2. **Lift.** `lift_with_status` on the collected chromosome.
3. **Append.** Write each lifted chunk to one `pyarrow.parquet.ParquetWriter`
   (`dataframe_output.open_parquet_writer`), as one or more row groups per chromosome.
   Concatenating per-chromosome part files with a streaming `sink_parquet` instead was measured
   to hold about the whole table in memory.
4. **Status counts.** Accumulate per chromosome; delete each chunk before the next.

### Typical chains

```
hg38 native table ──LiftoverTask(hg38ToHg19)──► b37 table (+ LIFTOVER_SRC_POS = native hg38 pos)
                                               └─► GenomeReferenceHarmonizationTask (hg19 FASTA)
                                                   └─► rsID join / LDSC / SuSiE …
```

The input must already be in the repo's coding: numeric chromosomes with X = 23, 1-based integer
positions. Today that means it has passed through gwaslab or an existing pipe.

## Validation (first implementation step)

An experiment script, `experiments/claude/liftover/validate_polars_liftover.py`, with output teed to
`experiments/claude/logs/`. It asserts its conclusions:

1. **Chain identity:** the md5 of the downloaded chains equals gwaslab's bundled copies, and
   `parse_chain` accepts both (the disjointness invariant holds).
2. **Against UCSC `liftOver`** (bioconda `ucsc-liftover`, added to the pixi environment or run as a
   one-off `pixi exec`): lift the full DecodeME GWAS-1 hg38 table to hg19 both ways. Assert:
   - positions are identical for 100% of SNVs mapped by both (any difference is a bug);
   - the set of unmapped positions is identical;
   - `liftOver -multiple` produces no position with more than one output, an independent check of
     the disjointness measurement.
3. **Against the existing gwaslab asset** `DECODE_ME_GWAS_1_LIFTOVER_TO_37_PARQUET`: join on the
   variant key. Assert positions agree for all rows both map, and that every row only one side keeps
   is in an explained category:
   - cross-chromosome;
   - `span_broken` / `reverse_strand_indel` indels;
   - gwaslab basic-check removals.

   Report counts per category.
4. **Reverse-strand SNVs:** count them, and check after hg19 FASTA lookup that our complemented
   alleles match the reference where gwaslab's uncomplemented ones do not. This quantifies problem 1.
   (The FASTA is used only here, in validation, never by the Task.)
5. **Round trip:** hg38 → hg19 → hg38 on DecodeME. Report the fraction that returns to the
   original position. This tells whether "lift back" is ever safe, and justifies carrying source
   coordinates instead.
6. **Performance and memory:** wall time and peak RSS for the DecodeME table, for this
   implementation and for the gwaslab path (`GWASLabCreateSumstatsTask` with `liftover_to`), on
   the same machine. Assert that `LiftoverTask`'s peak RSS is well below the in-memory size of the
   full table (`estimated_size()` of the collected frame). That shows the whole table is never
   materialized, which is the property that matters for tables larger than 16 GB.

**Memory inside the function.** The block lookups and the status run on a narrow frame of
integer keys. Alleles are transformed only on reverse-block rows, then scattered back.
Collision candidates are found on packed integer target positions, and the allele strings are
compared only for those. Lifting a 165 MB chunk peaks at about 3.3 times the chunk.

**Collisions across source chromosomes.** `LiftoverTask` lifts one chromosome per call, so it
detects collisions within each chromosome. A collision between rows from different source
chromosomes is possible only with `allow_cross_chrom`. In that case a first pass collects the
rows that change chromosome (989 on DecodeME hg38 → hg19). The second pass writes each of them
with its target chromosome's rows and marks collisions there (`mark_target_collisions`). The
first pass doubles the lifting time and runs only with `allow_cross_chrom`. On DecodeME with
`allow_cross_chrom`, 18 rows are `target_collision` and the output is unique per variant key.

**Allele dtype.** Allele columns may be String or Categorical (gwaslab dumps use Categorical).
They are cast to String, and the output alleles are String.

## Validation results

Run 2026-12-10 with `experiments/claude/liftover/validate_polars_liftover.py`, lifting DecodeME
GWAS-1 (`DECODE_ME_GWAS_1_BUILD_38_HARMONIZED`, 8,902,782 rows) from hg38 to hg19. All checks
passed.

**Status counts (`LiftoverTask`):**

| Status | Rows |
|--------|------|
| `mapped` | 8,871,521 |
| `unmapped` | 27,694 |
| `span_broken` | 1,622 |
| `cross_chrom` | 1,477 |
| `reverse_strand_indel` | 460 |
| `target_collision` | 8 |

**1. Chain identity.** The downloaded chains have the md5s of gwaslab's bundled copies. After
dropping non-primary and Y source contigs, both parse with disjoint source blocks: 51,696 blocks
(hg19 → hg38) and 107,282 (hg38 → hg19).

**2. Against UCSC `liftOver`** (8,044,504 SNVs; this check lifts with `allow_cross_chrom`):
- 8,018,330 SNVs are mapped by both, with 0 position mismatches;
- 25,716 are unmapped by both, and no SNV is mapped by only one side;
- all 442 SNVs we report as `cross_chrom` to a non-primary contig are mapped by UCSC to a
  non-primary contig;
- 16 SNVs are `target_collision`, all mapped by UCSC;
- `liftOver -multiple` gives at most one output per input, confirming the disjointness
  measurement independently.

**3. Against the gwaslab asset** (`DECODE_ME_GWAS_1_LIFTOVER_TO_37_PARQUET`, joined on `SNPID`):
- 8,871,521 rows are kept by both, with 0 position mismatches;
- the 2,073 rows only gwaslab keeps are our `span_broken` (1,611), `reverse_strand_indel` (460)
  and `target_collision` (2);
- no row is kept by us alone, and 0 one-sided rows are unexplained.

gwaslab drops the other six `target_collision` rows as duplicates. It keeps the remaining pair
(`6:57680800:C:T` and `6:118839272:G:A`) because it does not complement reverse-strand alleles,
so the two do not look identical to it.

**4. Reverse-strand SNVs** (7,567 in both outputs). Our alleles contain the hg19 reference base
for 100% of them; NEA is the reference base for 94.4%. gwaslab's uncomplemented alleles contain
it for 17.7%, roughly the palindromic share. This is problem 1 of the Problem section,
quantified.

**4b. All mapped rows against the hg19 FASTA** (added 2026-12-13). For every mapped row, test
whether EA or NEA equals the hg19 reference sequence of the same length at the lifted position.
This checks position and alleles together, independently of UCSC and gwaslab. For an indel the
reference allele is the longer allele of a deletion or the anchor base of an insertion, so the
same test applies.

| Block | Kind | Rows | NEA is REF | EA or NEA is REF |
|-------|------|------|------------|------------------|
| forward | SNV | 8,009,799 | 0.99839 | 0.999998 |
| forward | indel | 854,155 | 0.99995 | 0.999991 |
| reverse | SNV | 7,567 | 0.94410 | 1.0 |

The remaining forward rows match neither allele: 12 to 20 SNVs (the logged fraction is rounded) and 8 indels. DecodeME has no
MNPs, so multi-base reverse complements are covered only by the unit tests.

**5. Round trip** hg38 → hg19 → hg38: 99.974% (8,869,246 of 8,871,521) return to their original
position. Lifting back is nearly but not exactly safe, which is why `LIFTOVER_SRC_POS` is
carried. Every one of the 8,869,246 returns with its original EA and NEA (added 2026-12-13),
including the 6,388 that were first lifted on a reverse block and so were reverse-complemented
twice.

The 2,275 rows that do not return were broken down with
`experiments/claude/liftover/round_trip_failures.py` (2026-12-13):
- 989 get a failure status on the way back (cross_chrom 776, unmapped 174, reverse_strand_indel
  25, span_broken 14). They count against the 99.974%.
- 1,286 map back cleanly but to another position on the same chromosome, mostly far away
  (median 2.9 Mb), concentrated on chromosomes 6 (442) and 1 (384). For 357 of them,
  hg38ToHg19 is not injective at the hg19 position: about 9.6 Mb of hg19 (0.34%) is the image of
  more than one hg38 block, and the return lift can reach only one of them. For the other 929,
  the two chain files are simply not inverses. Each is a net built with its own source as the
  reference, and Kent et al. (2003) note that "the net structure is not symmetric between
  species", so the best hg19 match of an hg38 base need not have that base as its own best
  hg38 match. This happens in duplicated regions.

**6. Performance and memory**, each run in a child process on a 16-thread, 15 GB machine. Peak
RSS is VmHWM; the increment is peak RSS minus the RSS after imports (0.42 GB).

| Run | Wall time | Peak RSS | Increment |
|-----|-----------|----------|-----------|
| `LiftoverTask`, full table (1.02 GB in memory) | 7.6 s | 1.67 GB | 1.25 GB |
| `LiftoverTask`, chromosomes 1–2 only (0.165 GB) | 1.4 s | 1.56 GB | 1.13 GB |
| gwaslab liftover Task, full table | 65.3 s | 10.04 GB | 9.61 GB |

The full table has six times the rows of the chromosome 1–2 subset but needs only 1.10 times
the memory increment. Memory follows the largest chromosome, not the table. The original
assertion, peak RSS below the table's in-memory size, was the wrong test at this table size:
imports alone take 0.42 GB. It was replaced by this scaling comparison (limit 1.5).

Two memory problems were found and fixed during validation:
- concatenating per-chromosome part files held about the whole table, so `LiftoverTask` now
  appends through one writer;
- `lift_with_status` did its lookups on the wide frame; peak memory for a 165 MB chunk fell
  from 770 MB to 537 MB after moving them to narrow keys.

## Testing

Unit tests, ~1 s each, against tiny hand-written chain files. A chain file is plain text, so a
fixture can be a few lines:

- forward block mapping, including the first and last base of a block;
- a reverse block: position arithmetic and SNV allele complement; an indel becomes
  `reverse_strand_indel`;
- a gap between blocks gives `unmapped`; an indel across the gap gives `span_broken`;
- two chains overlapping on the source fail `parse_chain`'s disjointness invariant;
- target on another chromosome gives `cross_chrom`;
- `keep_failed=False` drops failed rows and keeps every input column; output order matches input
  order;
- Task-level: a source on several chromosomes gives the same rows as lifting each chromosome by hand;
  the build assertion refuses both a mismatched build and `genome_build=None`; string chromosomes are
  refused; the `min_mapped_fraction` guard.

The heavy comparisons (UCSC `liftOver`, gwaslab) live only in the validation script, not in CI.

## Rollout

- **New pipelines only, at first.** The first consumer is AlphaGenome step [A] (b37 → hg38 of
  credible-set variants).
- **Existing gwaslab liftover assets stay as they are.** Swapping one changes its output
  (reverse-strand indels and indels across block boundaries dropped, reverse-strand SNV alleles
  complemented). Code changes don't invalidate the build cache, so stored assets would silently
  drift from what the code produces. Migrate one asset at a time, deliberately, forcing a rebuild of
  that asset and its dependents, and diff the results.
- **Candidate first migration:** DecodeME hg38 → b37. That would give the DecodeME b37 tables
  (and the SuSiE `filtered_gwas.parquet`) the native hg38 position as `LIFTOVER_SRC_POS`. It needs
  two checks first:
  - **Passthrough:** do extra columns survive `GenomeReferenceHarmonizationTask` and the annovar
    rsID join (`annovar_37_basic_rsid_assignment`)? `SusieRFinemapTask` writes its full filtered
    GWAS table, but `combined_cs.parquet` keeps only the key columns.
  - **Results:** how much the six DecodeME SuSiE runs change. Expected to be nothing beyond a
    handful of dropped indels, but that must be measured.

## Decisions (formerly open questions)

- **No FASTA in liftover.** The harmonizer runs next anyway; keeping liftover FASTA-free keeps it
  fast and simple.
- **No side file for failed rows.** The Task produces a single parquet FileAsset; `keep_failed=True`
  puts failed rows in it with their status.
- **No T2T-CHM13 chain for now.** It would be a new chain asset, and `parse_chain`'s disjointness
  invariant would check it.

## Future work

Not part of this work:

- **A normalization pipe** for raw tables: chromosome strings and `chr` prefixes to the numeric
  coding (X = 23), Y/MT handling, allele case, integer positions. Together with this liftover and
  `GenomeReferenceHarmonizationTask`, it would cover what gwaslab's `basic_check` and liftover
  provide today, and remove most of the repo's dependence on gwaslab for sumstats processing.
- A T2T-CHM13 chain.
- Interval (BED region) liftover.
