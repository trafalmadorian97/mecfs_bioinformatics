# Polars-based liftover Task: design

Status: **design, not yet implemented.** It came out of the AlphaGenome locus-interpretation sketch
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

**Behaviours we would rather choose than inherit:**

1. **Multi-hit positions are resolved silently.** A source position covered by more than one chain
   block is lifted with the highest-scoring block, with no flag ("Multi-hit is not treated as a
   failure").
2. **Alleles are not complemented on reverse-strand mappings.** `liftover_df` computes a strand
   column; gwaslab drops it before returning. SNVs in inverted segments keep source-strand alleles.
   Later reference harmonization repairs non-palindromic SNVs, but palindromic ones can only be
   resolved by panel frequency, or are dropped.
3. **Indels are lifted by their start position only.** An indel whose span crosses a block
   boundary, or a gap in the target, is not detected. On a reverse-strand block the VCF anchor base
   is on the wrong side.
4. **Original coordinates are discarded.** A lifted table no longer knows where its rows came from.
   Recovering native coordinates later then needs a second liftover in the opposite direction,
   which is not guaranteed to round-trip.

## Goals

- A pure-polars liftover **function** and a thin **Task** that works on any dataframe asset with
  chromosome / position / allele columns. No gwaslab, no pandas.
- Explicit, per-row **status** for every non-trivial outcome. Default output keeps only cleanly
  mapped rows, and logs counts per status.
- **Keeps all input columns** and adds the source coordinates as columns.
- Reverse-complements alleles on reverse-strand SNV mappings.
- Fast enough that liftover is never the bottleneck of a GWAS processing chain: seconds to tens of
  seconds for ~10M rows, measured in validation.
- Validated against UCSC `liftOver` and the current gwaslab path, before any production asset uses
  it.

Non-goals:

- Reference-allele checking. `GenomeReferenceHarmonizationTask` is the one harmonizer; the pattern
  is liftover → harmonize.
- Non-human assemblies, and hg18.
- Lifting intervals (BED regions). Possible later; v1 lifts point variants.
- Migrating existing gwaslab liftover assets (see [Rollout](#rollout)).

## Design

### Layering

| Piece | Layer |
|-------|-------|
| Chain parsing, segment index, liftover function, statuses | `mecfs_bio/build_system/liftover/` (pure functions) |
| `ChainSegmentsTask`, `LiftoverTask` | `mecfs_bio/build_system/task/liftover/` |
| `Literal` vocabularies (build names, statuses) and output column names | `mecfs_bio/constants/liftover_constants.py` |
| Chain URLs + md5s, the instantiated chain Tasks | `mecfs_bio/assets/reference_data/liftover_chains/` |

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

### 2. `ChainSegmentsTask`: chain → segment index (cached)

Parses the gzipped chain once, into a parquet with one row per ungapped alignment block:

| Column | Meaning |
|--------|---------|
| `src_chrom` | Source chromosome, numeric (non-primary contigs dropped from the source side) |
| `src_start`, `src_end` | 0-based half-open block on the source |
| `tgt_chrom` | Target chromosome; primary or not, kept as a string (e.g. `chr6_GL000250v2_alt`) |
| `tgt_start` | Target 0-based start of the block, in **forward-strand** coordinates (converted from chain reverse-strand coordinates when `q_strand = '-'`) |
| `reverse` | bool, from the chain header's qStrand |
| `chain_id`, `chain_score` | From the header |

Plus a second, derived table, the **disjoint cover**: non-overlapping source intervals, each
pointing at the best-scoring block, with `n_covering_blocks`. Building it needs an event sweep with
a heap over ~10^5–10^6 blocks; it runs once, so a Python loop is acceptable. Keeping
`n_covering_blocks` is the difference from `sumstats_liftover`: multi-hit becomes visible instead
of being resolved silently.

Write both with `dataframe_output.write_parquet_table`, as a DirectoryAsset with two files.

The parse is a pure function `parse_chain(path) -> ChainSegments` (an `@frozen` attrs pair of
polars frames). Assert the invariants in `__attrs_post_init__`: blocks have positive length,
blocks in one chain are sorted and non-overlapping on the source, and cover intervals are disjoint.

### 3. The liftover function

```python
def liftover_variants(
    variants: pl.LazyFrame,
    segments: ChainSegments,
    columns: LiftoverColumns,       # chrom/pos/ea/nea column names; defaults = GWASLAB_* constants
    options: LiftoverOptions,
) -> pl.LazyFrame
```

Input positions are 1-based (VCF/GWAS convention). Algorithm, all in polars expressions:

1. `pos0 = pos - 1`. Variant span: `[pos0, pos0 + len(NEA))` for the reference-allele span. This
   is a heuristic when the input is not REF-oriented; see "Indel spans" below.
2. **Start lookup:** `join_asof` (strategy `backward`, `by=src_chrom`) of `pos0` against the cover's
   `src_start`. The match is valid only if `pos0 < src_end`; otherwise `unmapped`.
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
   5. `multi_hit`: `n_covering_blocks > 1` at the start or end
   6. `reverse_strand_indel`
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
  dropped.
- `allow_multi_hit: bool = False`. When True, multi-hit rows are lifted with the best-scoring block
  and given status `mapped`, which reproduces gwaslab and UCSC default behaviour (useful for
  validation).
- `allow_cross_chrom: bool = False`.

**Indel spans.** The span uses len(NEA). For a REF-oriented table that is the REF span. For a table
not yet harmonized, EA may be the reference allele, so the span is checked with max(len(EA),
len(NEA)). That is conservative: an indel is called `span_broken` slightly more often than
necessary, never less. The difference is negligible and documented.

### 4. `LiftoverTask`

`LiftoverTask.create(asset_id, source_task, chain_task, columns=..., options=...)`:

- **Input:** read with `scan_dataframe_asset`.
- **Meta:** derived from the source task's meta (trait, project, sub_dir). The build field is set to
  the chain's target build. Assert that the source meta's build (where the meta type carries one)
  equals the chain's source build, so a b37 table can't go through `hg38ToHg19`.
- **Output:** parquet via `dataframe_output.write_parquet_table`, with a `read_spec`.
- **Execute** reads as: fetch inputs → `liftover_variants` → log status counts → assert the mapped
  fraction ≥ `options.min_mapped_fraction` (default 0.99, a cheap guard against a wrong chain
  direction or build) → write.
- **Memory:** the segment index is small (about tens of MB). The variant table streams through a
  lazy plan. `join_asof` needs sorted input per chromosome, so the plan sorts by (chrom, pos);
  check peak memory on a ~10M-row table during validation. If needed, process one chromosome at a
  time, as the harmonizer does.

### Typical chains

```
hg38 native table ──LiftoverTask(hg38ToHg19)──► b37 table (+ LIFTOVER_SRC_POS = native hg38 pos)
                                               └─► GenomeReferenceHarmonizationTask (hg19 FASTA)
                                                   └─► rsID join / LDSC / SuSiE …
```

A raw table that gwaslab would normally standardize first (chromosome strings, `chr` prefixes) needs
a normalization pipe before `LiftoverTask`. Reuse an existing pipe from `build_system/task/pipes/`
if one fits.

## Validation (first implementation step)

An experiment script, `experiments/claude/liftover/validate_polars_liftover.py`, with output teed to
`experiments/claude/logs/`. It asserts its conclusions:

1. **Chain identity:** the md5 of the downloaded chains equals gwaslab's bundled copies.
2. **Against UCSC `liftOver`** (bioconda `ucsc-liftover`, added to the pixi environment or run as a
   one-off `pixi exec`): lift the full DecodeME GWAS-1 hg38 table to hg19 both ways. Compare with
   `allow_multi_hit=True`, which matches liftOver's default single-best behaviour. Use
   `liftOver -multiple` to confirm that our `multi_hit` set equals liftOver's set of positions with
   more than one output. Assert:
   - positions are identical for 100% of SNVs mapped by both (any difference is a bug);
   - the set of unmapped positions is identical.
3. **Against the existing gwaslab asset** `DECODE_ME_GWAS_1_LIFTOVER_TO_37_PARQUET`: join on the
   variant key. Assert positions agree for all rows both map, and that every row only one side keeps
   is in an explained category:
   - multi-hit;
   - cross-chromosome;
   - `span_broken` / `reverse_strand_indel` indels;
   - gwaslab basic-check removals.

   Report counts per category.
4. **Reverse-strand SNVs:** count them, and check after hg19 FASTA lookup that our complemented
   alleles match the reference where gwaslab's uncomplemented ones do not. This quantifies problem 2.
5. **Round trip:** hg38 → hg19 → hg38 on DecodeME. Report the fraction that returns to the
   original position. This tells whether "lift back" is ever safe, and justifies carrying source
   coordinates instead.
6. **Performance:** wall time and peak RSS for the DecodeME table, for this implementation and for
   the gwaslab path (`GWASLabCreateSumstatsTask` with `liftover_to`), on the same machine.

## Testing

Unit tests, ~1 s each, against tiny hand-written chain files. A chain file is plain text, so a
fixture can be a few lines:

- forward block mapping, including the first and last base of a block;
- a reverse block: position arithmetic and SNV allele complement; an indel becomes
  `reverse_strand_indel`;
- a gap between blocks gives `unmapped`; an indel across the gap gives `span_broken`;
- two chains covering the same source interval give `multi_hit`; with `allow_multi_hit` the higher
  score wins;
- target on another chromosome gives `cross_chrom`;
- `keep_failed=False` drops failed rows and keeps every input column;
- Task-level: the build-mismatch assertion, and the `min_mapped_fraction` guard.

The heavy comparisons (UCSC `liftOver`, gwaslab) live only in the validation script, not in CI.

## Rollout

- **New pipelines only, at first.** The first consumer is AlphaGenome step [A] (b37 → hg38 of
  credible-set variants).
- **Existing gwaslab liftover assets stay as they are.** Swapping one changes its output (multi-hits
  and reverse-strand indels dropped, SNV alleles complemented). Code changes don't invalidate the
  build cache, so stored assets would silently drift from what the code produces. Migrate one
  asset at a time, deliberately, forcing a rebuild of that asset and its dependents, and diff the
  results.
- **Candidate first migration:** DecodeME hg38 → b37. That would give the DecodeME b37 tables
  (and the SuSiE `filtered_gwas.parquet`) the native hg38 position as `LIFTOVER_SRC_POS`. It needs
  two checks first:
  - **Passthrough:** do extra columns survive `GenomeReferenceHarmonizationTask` and the annovar
    rsID join (`annovar_37_basic_rsid_assignment`)? `SusieRFinemapTask` writes its full filtered
    GWAS table, but `combined_cs.parquet` keeps only the key columns.
  - **Results:** how much the six DecodeME SuSiE runs change. Expected to be nothing beyond a
    handful of dropped multi-hit or reverse-strand indel variants, but that must be measured.

## Open questions

- **Q1.** Should `LiftoverTask` optionally take the target FASTA and drop rows whose lifted REF
  mismatches? Leaning no: the harmonizer runs next anyway, and keeping liftover FASTA-free keeps it
  fast and simple.
- **Q2.** Should non-mapped rows be written to a side file (a DirectoryAsset with `lifted.parquet`
  plus `failed.parquet`) instead of the `keep_failed` flag? That would make the failures
  inspectable without a second run.
- **Q3.** A GRCh37 ↔ T2T-CHM13 chain (AG2 mentions T2T in places). Not needed now; the design
  supports it by adding a chain asset.
