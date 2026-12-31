"""Time a small set of height windows by executing existing Tasks in temporary directories."""

import argparse
import gzip
import hashlib
import resource
import tempfile
from collections.abc import Iterator
from pathlib import Path
from time import perf_counter

import polars as pl
from screen import DEFAULT_RUNNER, RADIUS, height

from mecfs_bio.asset_generator.ukbb_broad_ld_matrix_generator import (
    get_ld_labels_and_matrix_task_for_genomic_interval_build_37,
)
from mecfs_bio.assets.reference_data.genome_sequence.ucsc_hg19_fasta import (
    UCSC_HG19_INDEXED_FASTA as FASTA,
)
from mecfs_bio.assets.reference_data.thousand_genomes.eur_panel_allele_frequencies import (
    THOUSAND_GENOMES_EUR_HG19_PANEL_ALLELE_FREQUENCIES as PANEL,
)
from mecfs_bio.build_system.asset.directory_asset import DirectoryAsset
from mecfs_bio.build_system.asset.file_asset import FileAsset
from mecfs_bio.build_system.meta.asset_id import AssetId
from mecfs_bio.build_system.meta.filtered_gwas_data_meta import FilteredGWASDataMeta
from mecfs_bio.build_system.meta.read_spec.dataframe_read_spec import (
    DataFrameParquetFormat,
    DataFrameReadSpec,
)
from mecfs_bio.build_system.task.base_task import Task
from mecfs_bio.build_system.task.fake_task import FakeTask
from mecfs_bio.build_system.task.genome_reference_harmonization.genome_reference_harmonization_task import (
    GenomeReferenceHarmonizationTask,
)
from mecfs_bio.build_system.task.r_tasks.susie_r_finemap_task import (
    ADJUSTMENT_VALUE_FILENAME,
    COMBINED_CS_FILENAME,
    FILTERED_GWAS_FILENAME,
    KRIGING_TABLE_FILENAME,
    PURITY_FILENAME,
    BroadInstituteFormatLDMatrix,
    SusieRFinemapTask,
)
from mecfs_bio.build_system.task.rename_cols_task import RenameColsTask
from mecfs_bio.build_system.wf.base_wf import make_wf
from mecfs_bio.build_system.wf.wf_downloader import RobustWFDownloader
from mecfs_bio.constants.vocabulary_classes.genomic_interval import GenomicInterval

WF = make_wf(downloader=RobustWFDownloader())
RENAMES = {
    "rsid": "rsID",
    "chromosome": "CHR",
    "position": "POS",
    "allele1": "NEA",
    "allele2": "EA",
}
KEYS = ["CHR", "POS", "EA", "NEA"]


def coding_intervals(path: Path, chrom: int) -> Iterator[tuple[int, int]]:
    assert (
        hashlib.sha256(path.read_bytes()).hexdigest()
        == "25d7be987073d8ecadb042da87837bfc469e432ec044353a5f28c8e9fa893238"
    )
    with gzip.open(path, "rt") as f:
        for line in f:
            fields = line.split("\t")
            if fields[2] != f"chr{chrom}":
                continue
            start, end = map(int, fields[6:8])
            for left, right in zip(
                fields[9].strip(",").split(","),
                fields[10].strip(",").split(","),
                strict=True,
            ):
                a, b = max(start, int(left)), min(end, int(right))
                if a < b:
                    yield a + 1, b


def run_one(
    r: dict, folder: Path, y: pl.DataFrame, tmp: Path, prepare_only: bool
) -> None:
    gene, c, t = r["gene"], r["chrom"], r["tss"]
    gwas = (
        y.filter(pl.col("CHR") == c, pl.col("POS").is_between(t - RADIUS, t + RADIUS))
        .select(*KEYS, "rsID", "BETA", "SE", "N", "EAF")
        .unique(KEYS, keep="none")
    )
    print(gene, "input", gwas.height, flush=True)
    source = FakeTask(
        meta=FilteredGWASDataMeta(
            id=AssetId("yengo_window"),
            trait="height",
            project="yengo",
            sub_dir="raw",
            read_spec=DataFrameReadSpec(DataFrameParquetFormat()),
            genome_build="19",
        )
    )
    gwas.write_parquet(tmp / "input.parquet")
    store = {
        source.asset_id: FileAsset(tmp / "input.parquet"),
        FASTA.asset_id: DirectoryAsset(DEFAULT_RUNNER.meta_to_path(FASTA.meta)),
        PANEL.asset_id: FileAsset(DEFAULT_RUNNER.meta_to_path(PANEL.meta)),
    }

    def run(task: Task) -> Path:
        scratch = tmp / task.asset_id
        scratch.mkdir()
        asset = task.execute(scratch_dir=scratch, fetch=store.__getitem__, wf=WF)
        store[task.asset_id] = asset
        return asset.path

    harmonized = GenomeReferenceHarmonizationTask.create(
        asset_id="hg19",
        sumstats_task=source,
        fasta_task=FASTA,
        panel_task=PANEL,
        panel_ancestry="eur",
    )
    v = pl.read_parquet(run(harmonized))
    print(gene, "harmonized", v.height, flush=True)
    if gene == "SCUBE3":
        for stage, table in [("input", gwas), ("harmonized", v)]:
            control = table.filter(pl.col("POS") == 35114542).select(
                *KEYS, (pl.col("BETA") / pl.col("SE")).alias("z")
            )
            print("rs2038740", stage, control.rows(), flush=True)
    ld, mat = get_ld_labels_and_matrix_task_for_genomic_interval_build_37(
        GenomicInterval(c, r["start"], r["end"])
    )
    renamed = RenameColsTask.create(source_task=ld, asset_id="labels", renames=RENAMES)
    fit = SusieRFinemapTask.create(
        asset_id="fit",
        gwas_data_task=harmonized,
        ld_labels_task=renamed,
        ld_matrix_source=BroadInstituteFormatLDMatrix(mat),
        effective_sample_size=1587709,
    )
    if prepare_only:
        return
    before = perf_counter()
    run(ld)
    labels = pl.read_parquet(run(renamed))
    common = v.join(labels.select(KEYS), on=KEYS, how="semi")
    assert common.height > 0.8 * v.height
    print(gene, "matched", common.height, "of", v.height, flush=True)
    matrix = run(mat)
    assert matrix.stat().st_size == r["bytes"]
    start = perf_counter()
    print(gene, "download_seconds", round(start - before, 2), flush=True)
    result = run(fit)
    elapsed = perf_counter() - start
    cs = pl.read_parquet(result / COMBINED_CS_FILENAME)
    retained = pl.read_parquet(result / FILTERED_GWAS_FILENAME)
    adjustment = pl.read_parquet(result / ADJUSTMENT_VALUE_FILENAME).item()
    diag = pl.read_parquet(result / KRIGING_TABLE_FILENAME)
    cds = list(coding_intervals(folder / "ncbiRefSeq.txt.gz", c))
    summary = []
    for group in cs.partition_by("cs"):
        g = group.sort("alpha", descending=True)
        weights = g["alpha"] / g["alpha"].sum()
        coding = [any(a <= pos <= b for a, b in cds) for pos in g["POS"]]
        summary.append(
            dict(
                gene=gene,
                cs=g["cs"][0],
                size=g.height,
                lead=g["POS"][0],
                mass=g["alpha"].sum(),
                top=weights[0],
                top5=weights.head(5).sum(),
                cds_n=sum(coding),
                cds_mass=sum(w for w, is_cds in zip(weights, coding) if is_cds),
            )
        )
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024**2
    strongest = v.sort((pl.col("BETA") / pl.col("SE")).abs(), descending=True)["POS"][0]
    info = dict(
        gene=gene,
        input=gwas.height,
        oriented=v.height,
        matched=common.height,
        retained=retained.height,
        lead_retained=strongest in retained["POS"],
        adjustment=adjustment,
        download_s=start - before,
        fit_s=elapsed,
        peak_gib=peak,
        sets=len(summary),
    )
    assert diag.height == common.height
    print(info, flush=True)
    print(summary, flush=True)
    pl.DataFrame([info]).write_csv(folder / f"{gene}_fit.tsv", separator="\t")
    if summary:
        assert pl.read_parquet(result / PURITY_FILENAME).height == len(summary)
        pl.DataFrame(summary).write_csv(folder / f"{gene}_cs.tsv", separator="\t")
        cs.write_parquet(folder / f"{gene}_members.parquet")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("genes", nargs="+")
    parser.add_argument("--out", type=Path, default=Path("/tmp/height-study"))
    parser.add_argument("--prepare-only", action="store_true")
    args = parser.parse_args()
    table = pl.read_csv(args.out / "blocks.tsv", separator="\t")
    data = height()
    for gene in args.genes:
        row = table.filter(pl.col("gene") == gene).row(0, named=True)
        with tempfile.TemporaryDirectory(dir=args.out) as scratch:
            run_one(row, args.out, data, Path(scratch), args.prepare_only)
