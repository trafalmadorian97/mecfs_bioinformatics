"""
Validate the polars liftover (LiftoverTask) on DecodeME GWAS-1, hg38 to hg19.

Checks, each asserting its conclusion:
1. Chain identity: the downloaded UCSC chains equal gwaslab's bundled copies, and both parse
   (source blocks disjoint).
2. Against UCSC liftOver on all SNVs: identical positions, identical unmapped sets, and no
   input with more than one output under -multiple.
3. Against the existing gwaslab asset DECODE_ME_GWAS_1_LIFTOVER_TO_37_PARQUET, joined on the
   raw variant id SNPID: identical positions for rows both keep, and every one-sided row in an
   explained category.
4. Reverse-strand SNVs: after complementing, NEA is the hg19 reference base; gwaslab's
   uncomplemented alleles are not.
   All mapped rows: for each kind (SNV, MNP, indel) on each strand, the fraction of rows whose
   EA or NEA equals the hg19 reference sequence at the lifted position. This checks positions
   and alleles together, independently of UCSC and gwaslab.
5. Round trip hg38 to hg19 to hg38: fraction returning to the original position, and every
   returning row also returns with its original EA and NEA.
6. Performance and memory: wall time and peak RSS (resident set size) of LiftoverTask and of
   the gwaslab liftover Task, each in a child process. LiftoverTask's memory must follow the
   largest chromosome, not the whole table (see check_performance).

Run:
    pixi r python experiments/claude/liftover/validate_polars_liftover.py 2>&1 | tee experiments/claude/logs/validate_polars_liftover.log

Results are recorded in the "Validation results" section of
experiments/claude/design_specs/2026-12-09-polars-liftover-design.md. The status called
target_collision there was later renamed destination_collision; the counts are unchanged.
"""

import hashlib
import sys
import tempfile
import time
from pathlib import Path

import gwaslab
import numpy as np
import polars as pl
from attrs import frozen

from mecfs_bio.analysis.runner.default_runner import DEFAULT_RUNNER
from mecfs_bio.assets.gwas.me_cfs.decode_me.processed_gwas_data.decode_me_gwas_1_37_parquet_file import (
    DECODE_ME_GWAS_1_LIFTOVER_TO_37_PARQUET,
)
from mecfs_bio.assets.gwas.me_cfs.decode_me.processed_gwas_data.decode_me_gwas_1_build_38_harmonized import (
    DECODE_ME_GWAS_1_BUILD_38_HARMONIZED,
)
from mecfs_bio.assets.gwas.me_cfs.decode_me.processed_gwas_data.decode_me_gwas_1_sumstats_liftover_to_37 import (
    DECODE_ME_GWAS_1_SUMSTATS_LIFTOVER_TO_37,
)
from mecfs_bio.assets.gwas.me_cfs.decode_me.processed_gwas_data.filtered_snps_gwas_1 import (
    DECODE_ME_FILTER_SNPS_GWAS_1_TASK,
)
from mecfs_bio.assets.reference_data.genome_sequence.ucsc_hg19_fasta import (
    UCSC_HG19_INDEXED_FASTA,
)
from mecfs_bio.assets.reference_data.liftover_chains.processed.hg19_to_hg38_chain_segments import (
    HG19_TO_HG38_CHAIN_SEGMENTS,
)
from mecfs_bio.assets.reference_data.liftover_chains.processed.hg38_to_hg19_chain_segments import (
    HG38_TO_HG19_CHAIN_SEGMENTS,
)
from mecfs_bio.assets.reference_data.liftover_chains.raw.ucsc_hg19_to_hg38_chain import (
    UCSC_HG19_TO_HG38_CHAIN,
)
from mecfs_bio.assets.reference_data.liftover_chains.raw.ucsc_hg38_to_hg19_chain import (
    UCSC_HG38_TO_HG19_CHAIN,
)
from mecfs_bio.build_system.asset.base_asset import Asset
from mecfs_bio.build_system.asset.directory_asset import DirectoryAsset
from mecfs_bio.build_system.asset.file_asset import FileAsset
from mecfs_bio.build_system.meta.asset_id import AssetId
from mecfs_bio.build_system.task.genome_reference_harmonization.fasta import (
    IndexedFasta,
    reference_matches,
)
from mecfs_bio.build_system.task.liftover.chain_parsing import (
    ChainSegments,
    load_chain_segments,
    ucsc_contig_to_chrom,
)
from mecfs_bio.build_system.task.liftover.liftover_task import LiftoverTask
from mecfs_bio.build_system.task.liftover.liftover_variants import (
    LiftoverColumns,
    LiftoverOptions,
    lift_with_status,
)
from mecfs_bio.build_system.wf.base_wf import make_wf
from mecfs_bio.constants.gwaslab_constants import (
    GWASLAB_CHROM_COL,
    GWASLAB_EFFECT_ALLELE_COL,
    GWASLAB_NON_EFFECT_ALLELE_COL,
    GWASLAB_POS_COL,
    GWASLAB_SNPID_COL,
)
from mecfs_bio.constants.liftover_constants import (
    LIFTOVER_REVERSE_COL,
    LIFTOVER_SRC_CHROM_COL,
    LIFTOVER_SRC_POS_COL,
    LIFTOVER_STATUS_COL,
)
from mecfs_bio.util.subproc.run_command import execute_command

GWASLAB_CHAIN_DIR = Path(gwaslab.__file__).parent / "data" / "chains"
LIFTOVER_CMD = [
    "pixi",
    "exec",
    "-c",
    "conda-forge",
    "-c",
    "bioconda",
    "-s",
    "ucsc-liftover",
]
COLUMNS = LiftoverColumns()
KEEP_ALL = LiftoverOptions(keep_failed=True)

POLARS_LIFTOVER_TO_37 = LiftoverTask.create(
    "decode_me_gwas_1_polars_liftover_to_37_validation",
    DECODE_ME_GWAS_1_BUILD_38_HARMONIZED,
    HG38_TO_HG19_CHAIN_SEGMENTS,
    options=KEEP_ALL,
)

CHILD_LIFTOVER = "child-liftover"
CHILD_GWASLAB = "child-gwaslab"


def md5(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 24), b""):
            digest.update(chunk)
    return digest.hexdigest()


def path_of(assets: dict[AssetId, Asset], task_id: AssetId) -> Path:
    asset = assets[task_id]
    assert isinstance(asset, FileAsset)
    return asset.path


def check_chain_identity(assets: dict[AssetId, Asset]) -> None:
    print("\n== 1. Chain identity ==")
    for task, bundled in (
        (UCSC_HG19_TO_HG38_CHAIN, "hg19ToHg38.over.chain.gz"),
        (UCSC_HG38_TO_HG19_CHAIN, "hg38ToHg19.over.chain.gz"),
    ):
        ours = md5(path_of(assets, task.asset_id))
        theirs = md5(GWASLAB_CHAIN_DIR / bundled)
        print(f"{bundled}: downloaded {ours}, gwaslab {theirs}")
        assert ours == theirs
    for task in (HG19_TO_HG38_CHAIN_SEGMENTS, HG38_TO_HG19_CHAIN_SEGMENTS):
        blocks = load_chain_segments(path_of(assets, task.asset_id)).blocks
        print(f"{task.asset_id}: {blocks.height} blocks, disjointness holds")


def read_bed(path: Path) -> pl.DataFrame:
    """The first four BED columns; liftOver -multiple appends a fifth."""
    names = ["contig", "start", "end", "row"]
    raw = pl.read_csv(
        path, separator="\t", has_header=False, comment_prefix="#", infer_schema=False
    )
    return raw.select(
        pl.nth(index).alias(name) for index, name in enumerate(names)
    ).cast({"start": pl.Int64, "end": pl.Int64, "row": pl.Int64})


def run_ucsc_liftover(
    bed: Path, chain: Path, out: Path, unmapped: Path, multiple: bool
) -> None:
    flags = ["-multiple"] if multiple else []
    execute_command(
        [
            *LIFTOVER_CMD,
            "liftOver",
            *flags,
            str(bed),
            str(chain),
            str(out),
            str(unmapped),
        ]
    )


def check_against_ucsc(
    source: pl.DataFrame, segments: ChainSegments, chain_gz: Path, work: Path
) -> None:
    print("\n== 2. Against UCSC liftOver (SNVs) ==")
    snvs = source.filter(
        (pl.col(GWASLAB_EFFECT_ALLELE_COL).str.len_chars() == 1)
        & (pl.col(GWASLAB_NON_EFFECT_ALLELE_COL).str.len_chars() == 1)
        & pl.col(GWASLAB_CHROM_COL).is_between(1, 23)
    ).with_row_index("row")
    bed = work / "snvs_hg38.bed"
    chrom = pl.col(GWASLAB_CHROM_COL)
    snvs.select(
        pl.when(chrom == 23)
        .then(pl.lit("chrX"))
        .otherwise(pl.lit("chr") + chrom.cast(pl.String))
        .alias("contig"),
        (pl.col(GWASLAB_POS_COL) - 1).alias("start"),
        pl.col(GWASLAB_POS_COL),
        pl.col("row"),
    ).write_csv(bed, separator="\t", include_header=False)
    run_ucsc_liftover(
        bed, chain_gz, work / "out.bed", work / "unmapped.bed", multiple=False
    )
    run_ucsc_liftover(
        bed,
        chain_gz,
        work / "out_multi.bed",
        work / "unmapped_multi.bed",
        multiple=True,
    )
    ucsc = read_bed(work / "out.bed")
    contig_codes = {
        c: ucsc_contig_to_chrom(c) for c in ucsc["contig"].unique().to_list()
    }
    ucsc = ucsc.with_columns(
        pl.col("contig")
        .replace_strict(contig_codes, return_dtype=pl.Int64)
        .alias("ucsc_chrom"),
        (pl.col("start") + 1).alias("ucsc_pos"),
    )
    ours = lift_with_status(
        snvs.drop("row"),
        segments,
        COLUMNS,
        LiftoverOptions(keep_failed=True, allow_cross_chrom=True),
    ).with_row_index("row")
    joined = ours.join(ucsc, on="row", how="left")
    status = pl.col(LIFTOVER_STATUS_COL)
    both = joined.filter((status == "mapped") & pl.col("ucsc_pos").is_not_null())
    mismatched = both.filter(
        (pl.col(GWASLAB_CHROM_COL) != pl.col("ucsc_chrom"))
        | (pl.col(GWASLAB_POS_COL) != pl.col("ucsc_pos"))
    )
    print(
        f"SNVs: {snvs.height}; mapped by both: {both.height}; position mismatches: {mismatched.height}"
    )
    print(
        joined.group_by(status, pl.col("ucsc_pos").is_not_null().alias("ucsc_mapped"))
        .len()
        .sort(status)
    )
    assert mismatched.height == 0, mismatched.head()
    ours_only = joined.filter((status == "mapped") & pl.col("ucsc_pos").is_null())
    ucsc_only = joined.filter((status == "unmapped") & pl.col("ucsc_pos").is_not_null())
    alt = joined.filter(status == "cross_chrom")
    alt_not_ucsc_alt = alt.filter(
        pl.col("ucsc_chrom").is_not_null() | pl.col("ucsc_pos").is_null()
    )
    print(
        f"mapped only by us: {ours_only.height}; mapped only by UCSC: {ucsc_only.height}; "
        f"our non-primary cross_chrom: {alt.height}, of which UCSC did not map to a non-primary "
        f"contig: {alt_not_ucsc_alt.height}"
    )
    assert (
        ours_only.height == 0 and ucsc_only.height == 0 and alt_not_ucsc_alt.height == 0
    )
    multi = read_bed(work / "out_multi.bed")
    max_outputs = multi.group_by("row").len()["len"].max()
    print(f"liftOver -multiple: max outputs per input = {max_outputs}")
    assert max_outputs == 1


def check_against_gwaslab(lifted: pl.DataFrame, gwaslab: pl.DataFrame) -> bool:
    """Log the comparison; return whether every one-sided row is explained."""
    print("\n== 3. Against the gwaslab asset ==")
    for name, frame in (("ours", lifted), ("gwaslab", gwaslab)):
        assert frame[GWASLAB_SNPID_COL].is_unique().all(), f"{name} SNPID not unique"
    joined = lifted.select(
        GWASLAB_SNPID_COL, GWASLAB_CHROM_COL, GWASLAB_POS_COL, LIFTOVER_STATUS_COL
    ).join(
        gwaslab.select(
            GWASLAB_SNPID_COL,
            pl.col(GWASLAB_CHROM_COL).alias("gl_chrom"),
            pl.col(GWASLAB_POS_COL).alias("gl_pos"),
        ),
        on=GWASLAB_SNPID_COL,
        how="full",
        coalesce=True,
    )
    status = pl.col(LIFTOVER_STATUS_COL).cast(pl.String)
    in_gwaslab = pl.col("gl_pos").is_not_null()
    ours_mapped = (status == "mapped").fill_null(False)
    both = joined.filter(ours_mapped & in_gwaslab)
    mismatched = both.filter(
        (pl.col(GWASLAB_CHROM_COL) != pl.col("gl_chrom"))
        | (pl.col(GWASLAB_POS_COL) != pl.col("gl_pos"))
    )
    print(f"kept by both: {both.height}; position mismatches: {mismatched.height}")
    assert mismatched.height == 0, mismatched.head()
    explained_statuses = [
        "cross_chrom",
        "span_broken",
        "reverse_strand_indel",
        "unsupported_chrom",
        "destination_collision",
    ]
    one_sided = joined.filter(ours_mapped != in_gwaslab).with_columns(
        pl.when(status.is_null())
        .then(pl.lit("input-set difference (not in our input)"))
        .when(ours_mapped)
        .then(pl.lit("unexplained: we map, gwaslab drops"))
        .when(status.is_in(explained_statuses))
        .then(pl.lit("gwaslab keeps, ours ") + status)
        .otherwise(pl.lit("unexplained: gwaslab keeps, ours ") + status)
        .alias("category")
    )
    print(f"one-sided rows: {one_sided.height}")
    print(one_sided.group_by("category").len().sort("category"))
    unexplained = one_sided.filter(pl.col("category").str.starts_with("unexplained"))
    print(f"unexplained one-sided rows: {unexplained.height}")
    print(unexplained.head(20))
    return unexplained.height == 0


def check_reverse_snvs(
    lifted: pl.DataFrame, gwaslab: pl.DataFrame, fasta: IndexedFasta
) -> None:
    print("\n== 4. Reverse-strand SNVs ==")
    reverse_snvs = lifted.filter(
        (pl.col(LIFTOVER_STATUS_COL) == "mapped")
        & pl.col(LIFTOVER_REVERSE_COL)
        & (pl.col(GWASLAB_EFFECT_ALLELE_COL).str.len_chars() == 1)
        & (pl.col(GWASLAB_NON_EFFECT_ALLELE_COL).str.len_chars() == 1)
    ).join(
        gwaslab.select(
            GWASLAB_SNPID_COL,
            pl.col(GWASLAB_EFFECT_ALLELE_COL).cast(pl.String).alias("gl_ea"),
            pl.col(GWASLAB_NON_EFFECT_ALLELE_COL).cast(pl.String).alias("gl_nea"),
        ),
        on=GWASLAB_SNPID_COL,
        how="inner",
    )
    ours_nea = np.zeros(reverse_snvs.height, dtype=bool)
    ours_any = np.zeros(reverse_snvs.height, dtype=bool)
    gl_any = np.zeros(reverse_snvs.height, dtype=bool)
    for (chrom,), part in reverse_snvs.with_row_index("i").group_by(GWASLAB_CHROM_COL):
        rows = part["i"].to_numpy()
        positions = part[GWASLAB_POS_COL].to_numpy()

        def matches(column: str) -> np.ndarray:
            return reference_matches(fasta, int(chrom), positions, part[column])

        nea = matches(GWASLAB_NON_EFFECT_ALLELE_COL)
        ours_nea[rows] = nea
        ours_any[rows] = nea | matches(GWASLAB_EFFECT_ALLELE_COL)
        gl_any[rows] = matches("gl_nea") | matches("gl_ea")
    n = reverse_snvs.height
    print(
        f"reverse-strand SNVs (in both outputs): {n}; ours NEA == hg19 REF: {ours_nea.mean():.5f}; "
        f"ours EA or NEA == REF: {ours_any.mean():.5f}; gwaslab EA or NEA == REF: {gl_any.mean():.5f}"
    )
    assert ours_any.mean() > 0.99 and gl_any.mean() < 0.5


def variant_kind() -> pl.Expr:
    """SNV, MNP (equal-length alleles longer than one base) or indel."""
    ea = pl.col(GWASLAB_EFFECT_ALLELE_COL).cast(pl.String).str.len_chars()
    nea = pl.col(GWASLAB_NON_EFFECT_ALLELE_COL).cast(pl.String).str.len_chars()
    return (
        pl.when((ea == 1) & (nea == 1))
        .then(pl.lit("SNV"))
        .when(ea == nea)
        .then(pl.lit("MNP"))
        .otherwise(pl.lit("indel"))
    )


def check_alleles_against_fasta(lifted: pl.DataFrame, fasta: IndexedFasta) -> None:
    """
    For every mapped row, check whether EA or NEA equals the hg19 reference sequence of the
    same length starting at the lifted position. For an indel the reference allele is the one
    that includes the deleted bases, or the anchor base alone for an insertion, so the same
    test applies to every kind. Assert that each kind on each strand matches in more than
    99% of rows.
    """
    print("\n== 4b. All mapped rows against the hg19 FASTA ==")
    mapped = lifted.filter(pl.col(LIFTOVER_STATUS_COL) == "mapped").select(
        GWASLAB_CHROM_COL,
        GWASLAB_POS_COL,
        pl.col(GWASLAB_EFFECT_ALLELE_COL).cast(pl.String),
        pl.col(GWASLAB_NON_EFFECT_ALLELE_COL).cast(pl.String),
        pl.col(LIFTOVER_REVERSE_COL).alias("reverse"),
        variant_kind().alias("kind"),
    )
    nea_matches = np.zeros(mapped.height, dtype=bool)
    any_matches = np.zeros(mapped.height, dtype=bool)
    for (chrom,), part in mapped.with_row_index("i").group_by(GWASLAB_CHROM_COL):
        rows = part["i"].to_numpy()
        positions = part[GWASLAB_POS_COL].to_numpy()
        nea = reference_matches(
            fasta, int(chrom), positions, part[GWASLAB_NON_EFFECT_ALLELE_COL]
        )
        ea = reference_matches(
            fasta, int(chrom), positions, part[GWASLAB_EFFECT_ALLELE_COL]
        )
        nea_matches[rows] = nea
        any_matches[rows] = nea | ea
    summary = (
        mapped.with_columns(
            pl.Series("nea_is_ref", nea_matches),
            pl.Series("ea_or_nea_is_ref", any_matches),
        )
        .group_by("reverse", "kind")
        .agg(
            pl.len().alias("rows"),
            pl.col("nea_is_ref").mean(),
            pl.col("ea_or_nea_is_ref").mean(),
        )
        .sort("reverse", "kind")
    )
    print(summary)
    failing = summary.filter(pl.col("ea_or_nea_is_ref") <= 0.99)
    assert failing.height == 0, failing


def check_round_trip(
    lifted: pl.DataFrame, source_alleles: pl.DataFrame, segments_19_to_38: ChainSegments
) -> None:
    """
    Lift the mapped rows back to hg38. Report the fraction that return to their original
    position, and assert that every row that does also returns with its original EA and NEA.
    Rows whose first lift was on a reverse block are reverse-complemented twice, so this
    checks that the two complements cancel.
    """
    print("\n== 5. Round trip hg38 -> hg19 -> hg38 ==")
    mapped = lifted.filter(pl.col(LIFTOVER_STATUS_COL) == "mapped").select(
        GWASLAB_SNPID_COL,
        GWASLAB_CHROM_COL,
        GWASLAB_POS_COL,
        GWASLAB_EFFECT_ALLELE_COL,
        GWASLAB_NON_EFFECT_ALLELE_COL,
        pl.col(LIFTOVER_SRC_CHROM_COL).alias("orig_chrom"),
        pl.col(LIFTOVER_SRC_POS_COL).alias("orig_pos"),
        pl.col(LIFTOVER_REVERSE_COL).alias("first_reverse"),
    )
    back = lift_with_status(mapped, segments_19_to_38, COLUMNS, KEEP_ALL)
    returned = back.filter(
        (pl.col(LIFTOVER_STATUS_COL) == "mapped")
        & (pl.col(GWASLAB_CHROM_COL) == pl.col("orig_chrom"))
        & (pl.col(GWASLAB_POS_COL) == pl.col("orig_pos"))
    ).join(source_alleles, on=GWASLAB_SNPID_COL, how="left")
    print(back.group_by(LIFTOVER_STATUS_COL).len().sort(LIFTOVER_STATUS_COL))
    print(
        f"returned to original position: {returned.height} of {mapped.height} "
        f"({returned.height / mapped.height:.6f})"
    )
    allele_mismatch = returned.filter(
        (pl.col(GWASLAB_EFFECT_ALLELE_COL).cast(pl.String) != pl.col("orig_ea"))
        | (pl.col(GWASLAB_NON_EFFECT_ALLELE_COL).cast(pl.String) != pl.col("orig_nea"))
        | pl.col("orig_ea").is_null()
    )
    print(
        f"of those, first lifted on a reverse block: {returned['first_reverse'].sum()}; "
        f"returned with different EA or NEA: {allele_mismatch.height}"
    )
    assert allele_mismatch.height == 0, allele_mismatch.head()


def proc_status_kb(field: str) -> int:
    """A memory field of /proc/self/status in kB. VmHWM (peak RSS) resets at exec, unlike
    ru_maxrss, which a child inherits from the process that launched it."""
    line = next(
        line
        for line in Path("/proc/self/status").read_text().splitlines()
        if line.startswith(field)
    )
    return int(line.split()[1])


@frozen(slots=True)
class ChildMeasurement:
    seconds: float
    peak_rss_kb: int
    baseline_rss_kb: int

    @property
    def increment_kb(self) -> int:
        """Peak RSS above the RSS after imports: the memory the Task itself used."""
        return self.peak_rss_kb - self.baseline_rss_kb


def measure_child(mode: str, args: list[str]) -> ChildMeasurement:
    output = execute_command([sys.executable, __file__, mode, *args])
    line = next(line for line in output.splitlines() if "RESULT" in line)
    fields = dict(item.split("=") for item in line.split("RESULT")[1].split())
    return ChildMeasurement(
        seconds=float(fields["seconds"]),
        peak_rss_kb=int(fields["peak_rss_kb"]),
        baseline_rss_kb=int(fields["baseline_rss_kb"]),
    )


SCALING_CHROMOSOMES = (1, 2)
SCALING_MAX_RATIO = 1.5


def check_performance(assets: dict[AssetId, Asset], work: Path) -> bool:
    """Log time and memory of both Tasks, and check that LiftoverTask's memory follows the
    largest chromosome rather than the whole table.

    The check runs LiftoverTask on the full table and on chromosomes 1 and 2 only, which hold
    the largest chromosome but about a sixth of the rows. If memory scaled with the whole
    table, the full run's peak increment over its post-import RSS would be several times the
    subset run's; per-chromosome processing keeps the two about equal. Returns whether the
    ratio is at most SCALING_MAX_RATIO.
    """
    print("\n== 6. Performance and memory ==")
    source_path = path_of(assets, DECODE_ME_GWAS_1_BUILD_38_HARMONIZED.asset_id)
    chain_path = path_of(assets, HG38_TO_HG19_CHAIN_SEGMENTS.asset_id)
    gwaslab_input = path_of(assets, DECODE_ME_FILTER_SNPS_GWAS_1_TASK.asset_id)
    subset_path = work / "source_chr1_chr2.parquet"
    pl.scan_parquet(source_path).filter(
        pl.col(GWASLAB_CHROM_COL).is_in(SCALING_CHROMOSOMES)
    ).sink_parquet(subset_path)
    full = measure_child(
        CHILD_LIFTOVER, [str(source_path), str(chain_path), str(work / "child_full")]
    )
    subset = measure_child(
        CHILD_LIFTOVER, [str(subset_path), str(chain_path), str(work / "child_subset")]
    )
    gwaslab_run = measure_child(
        CHILD_GWASLAB, [str(gwaslab_input), str(work / "child_gwaslab")]
    )
    for name, path in (("full table", source_path), ("chromosomes 1-2", subset_path)):
        frame = pl.read_parquet(path)
        print(
            f"{name}: {frame.height} rows, {frame.estimated_size() / 1e9:.3f} GB in memory"
        )
        del frame
    for name, run in (
        ("LiftoverTask, full table", full),
        ("LiftoverTask, chromosomes 1-2", subset),
        ("gwaslab liftover Task, full table", gwaslab_run),
    ):
        print(
            f"{name}: {run.seconds:.1f} s, peak RSS {run.peak_rss_kb * 1024 / 1e9:.2f} GB, "
            f"RSS after imports {run.baseline_rss_kb * 1024 / 1e9:.2f} GB, increment "
            f"{run.increment_kb * 1024 / 1e9:.2f} GB"
        )
    ratio = full.increment_kb / subset.increment_kb
    print(
        f"peak increment ratio, full / chromosomes 1-2: {ratio:.2f} "
        f"(limit {SCALING_MAX_RATIO})"
    )
    return ratio <= SCALING_MAX_RATIO


def run_child(mode: str, args: list[str]) -> None:
    scratch = Path(args[-1])
    scratch.mkdir(parents=True, exist_ok=True)
    if mode == CHILD_LIFTOVER:
        task = POLARS_LIFTOVER_TO_37
        assets: dict[AssetId, Asset] = {
            DECODE_ME_GWAS_1_BUILD_38_HARMONIZED.asset_id: FileAsset(Path(args[0])),
            HG38_TO_HG19_CHAIN_SEGMENTS.asset_id: FileAsset(Path(args[1])),
        }
    else:
        task = DECODE_ME_GWAS_1_SUMSTATS_LIFTOVER_TO_37
        assets = {DECODE_ME_FILTER_SNPS_GWAS_1_TASK.asset_id: FileAsset(Path(args[0]))}
    baseline = proc_status_kb("VmRSS")
    start = time.perf_counter()
    task.execute(
        scratch_dir=scratch, fetch=lambda asset_id: assets[asset_id], wf=make_wf()
    )
    seconds = time.perf_counter() - start
    peak = proc_status_kb("VmHWM")
    print(f"RESULT seconds={seconds:.3f} peak_rss_kb={peak} baseline_rss_kb={baseline}")


def main() -> None:
    assets = dict(
        DEFAULT_RUNNER.run(
            must_rebuild_transitive=[POLARS_LIFTOVER_TO_37],
            targets=[
                POLARS_LIFTOVER_TO_37,
                HG19_TO_HG38_CHAIN_SEGMENTS,
                UCSC_HG19_TO_HG38_CHAIN,
                DECODE_ME_GWAS_1_LIFTOVER_TO_37_PARQUET,
                DECODE_ME_FILTER_SNPS_GWAS_1_TASK,
                UCSC_HG19_INDEXED_FASTA,
                UCSC_HG38_TO_HG19_CHAIN,
                HG38_TO_HG19_CHAIN_SEGMENTS,
                DECODE_ME_GWAS_1_BUILD_38_HARMONIZED,
            ],
        )
    )
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        check_chain_identity(assets)
        memory_scales_by_chromosome = check_performance(assets, work)
        source = pl.read_parquet(
            path_of(assets, DECODE_ME_GWAS_1_BUILD_38_HARMONIZED.asset_id)
        )
        segments_38_to_19 = load_chain_segments(
            path_of(assets, HG38_TO_HG19_CHAIN_SEGMENTS.asset_id)
        )
        check_against_ucsc(
            source,
            segments_38_to_19,
            path_of(assets, UCSC_HG38_TO_HG19_CHAIN.asset_id),
            work,
        )
        source_alleles = source.select(
            GWASLAB_SNPID_COL,
            pl.col(GWASLAB_EFFECT_ALLELE_COL).cast(pl.String).alias("orig_ea"),
            pl.col(GWASLAB_NON_EFFECT_ALLELE_COL).cast(pl.String).alias("orig_nea"),
        )
        del source
        lifted = pl.read_parquet(path_of(assets, POLARS_LIFTOVER_TO_37.asset_id))
        print("\nLiftoverTask status counts:")
        print(lifted.group_by(LIFTOVER_STATUS_COL).len().sort(LIFTOVER_STATUS_COL))
        gwaslab = pl.read_parquet(
            path_of(assets, DECODE_ME_GWAS_1_LIFTOVER_TO_37_PARQUET.asset_id)
        )
        gwaslab_explained = check_against_gwaslab(lifted, gwaslab)
        fasta_asset = assets[UCSC_HG19_INDEXED_FASTA.asset_id]
        assert isinstance(fasta_asset, DirectoryAsset)
        fasta = IndexedFasta.open(fasta_asset.path)
        check_reverse_snvs(lifted, gwaslab, fasta)
        del gwaslab
        check_alleles_against_fasta(lifted, fasta)
        check_round_trip(
            lifted,
            source_alleles,
            load_chain_segments(path_of(assets, HG19_TO_HG38_CHAIN_SEGMENTS.asset_id)),
        )
    assert gwaslab_explained, "unexplained rows in the gwaslab comparison"
    assert memory_scales_by_chromosome, (
        "LiftoverTask memory grows with the whole table, not the largest chromosome"
    )
    print("\nAll checks passed.")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        run_child(sys.argv[1], sys.argv[2:])
    else:
        main()
