"""Standing-height benchmark feasibility. Run from the repository root with the AZ ZIP."""

import argparse
import hashlib
import zipfile
from collections import Counter
from pathlib import Path

import polars as pl
import structlog
from scipy.stats import norm

from mecfs_bio.asset_generator.ukbb_broad_ld_matrix_generator import (
    BROAD_UKBB_FILE_LIST,
    get_genomic_interval_ld_matrix_task,
)
from mecfs_bio.assets.gwas.height.yengo_2022.raw.yengo_height_raw import YENGO_ET_AL_RAW
from mecfs_bio.assets.reference_data.hgnc.hgnc_complete_set import HGNC_COMPLETE_SET
from mecfs_bio.assets.reference_data.magma_gene_locations.raw.magma_ensembl_gene_location_reference_data_build_37 import (
    MAGMA_ENSEMBL_GENE_LOCATION_REFERENCE_DATA_BUILD_37_RAW as GENES,
)
from mecfs_bio.build_system.asset.file_asset import FileAsset
from mecfs_bio.build_system.meta.read_spec.read_dataframe import scan_dataframe_asset
from mecfs_bio.build_system.task.base_task import Task
from mecfs_bio.build_system.task.protein_coloc.trait_loci import find_trait_loci
from mecfs_bio.constants.genomic_coordinate_constants import EXTENDED_MHC_BUILD_37
from mecfs_bio.constants.vocabulary_classes.genomic_interval import GenomicInterval

# Suppress the runner's machine-specific configuration dump in experiment logs.
structlog.configure(logger_factory=structlog.ReturnLoggerFactory())
from mecfs_bio.analysis.runner.default_runner import DEFAULT_RUNNER  # noqa: E402

ZIP_SHA256 = "b4759a5946bd38b871217d1f1f8c629fafce981b04cb8ef28dc93232de930f10"
PRIMARY = 2e-9
SECONDARY = 2.5e-6
RADIUS = 500_000
MIN_N = 1_032_694
P = "P value"
MODEL = "Collapsing model"
GENE = "Gene"
EXCLUDE = EXTENDED_MHC_BUILD_37


def read_local(task: Task) -> pl.DataFrame:
    path = DEFAULT_RUNNER.meta_to_path(task.meta)
    return scan_dataframe_asset(FileAsset(path), task.meta).collect().to_polars()


def height() -> pl.DataFrame:
    y = read_local(YENGO_ET_AL_RAW).rename(
        {
            "EFFECT_ALLELE": "EA",
            "OTHER_ALLELE": "NEA",
            "EFFECT_ALLELE_FREQ": "EAF",
            "RSID": "rsID",
        }
    )
    assert (
        y.height == 1373020
        and y.filter(pl.col("rsID") == "rs2038740")["POS"].item() == 35114542
    )
    return y.filter(
        pl.col("N") >= MIN_N,
        pl.col("SE") > 0,
        pl.col("BETA").is_finite(),
        pl.col("SE").is_finite(),
    ).with_columns((pl.col("BETA") / pl.col("SE")).alias("z"))


def labels(path: Path) -> pl.DataFrame:
    assert hashlib.sha256(path.read_bytes()).hexdigest() == ZIP_SHA256
    with zipfile.ZipFile(path) as z:
        (name,) = z.namelist()
        with z.open(name) as src:
            d = pl.read_csv(src, infer_schema_length=None)
    print("AZ rows", d.height, "max p", d[P].max())
    eur = d.filter(pl.col("Ancestry") == "European")
    assert eur.unique([GENE, MODEL]).height == eur.height
    print("European by model: rows, primary, secondary")
    for row in (
        eur.group_by(MODEL)
        .agg(
            pl.len(),
            (pl.col(P) <= PRIMARY).sum().alias("strict"),
            (pl.col(P) <= SECONDARY).sum().alias("loose"),
        )
        .sort(MODEL)
        .rows()
    ):
        print(*row)
    hits = eur.filter(pl.col(MODEL) == "ptv", pl.col(P) <= SECONDARY).sort(P)
    assert hits.height == 75 and hits.filter(pl.col(P) <= PRIMARY).height == 33
    # AZ supplies only symbols. Resolve each once through the HGNC approved vocabulary.
    h = (
        read_local(HGNC_COMPLETE_SET)
        .filter(pl.col("status") == "Approved")
        .select("symbol", "ensembl_gene_id")
        .drop_nulls()
    )
    ids = {s: i for s, i in h.rows()}
    assert len(ids) == h.height
    hits = hits.with_columns(
        pl.Series("id", [ids.get(s) for s in hits[GENE]], dtype=pl.String)
    )
    coord = (
        read_local(GENES)
        .select(
            pl.col("ensembl_name").alias("id"),
            pl.col("chrom").cast(pl.String).alias("chrom"),
            "gene_start",
            "gene_end",
            "strand",
        )
        .unique()
    )
    coord = coord.filter(pl.col("id").is_unique())
    x = hits.join(coord, on="id", how="left", validate="1:1").with_columns(
        pl.col("chrom").cast(pl.Int64, strict=False).alias("CHR"),
        pl.when(pl.col("strand") == "+")
        .then("gene_start")
        .otherwise("gene_end")
        .alias("tss"),
    )
    print(
        "Excluded unresolved or nonautosomal:",
        x.filter(~pl.col("CHR").is_between(1, 22).fill_null(False))
        .select(GENE, "id", "chrom")
        .rows(),
    )
    return x


Block = tuple[int, int, int]
Sizes = dict[Block, int]


def blocks() -> Sizes:
    result = {}
    for line in BROAD_UKBB_FILE_LIST.read_text().splitlines():
        fields = line.split()
        if (
            len(fields) == 4
            and fields[3].startswith("chr")
            and fields[3].endswith(".npz")
        ):
            key = tuple(map(int, fields[3][3:-4].split("_")))
            result[key] = int(fields[2])
    assert len(result) > 1000
    return result


def choose(sizes: Sizes, chrom: int, pos: int) -> Block | None:
    """Same centrality as get_optimal_ukbb_ld_interval, parsing the file list only once."""
    return max(
        (b for b in sizes if b[0] == chrom and b[1] <= pos <= b[2]),
        key=lambda b: min(pos - b[1], b[2] - pos),
        default=None,
    )


def summarize_blocks(keys: list[Block | None], sizes: Sizes) -> tuple[int, float]:
    unique = set(keys) - {None}
    return len(unique), round(sum(sizes[b] for b in unique) / 1e9, 2)


def screen(path: Path, out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    x = labels(path)
    y = height()
    print(
        "GWAS after QC",
        y.height,
        "published p<5e-8",
        y.filter(pl.col("P").cast(pl.Float64, strict=False) < 5e-8).height,
    )
    sig = y.filter(pl.col("z").abs() > norm.isf(5e-8 / 2))
    print("significant z", sig.height)
    mhc = (pl.col("CHR") == 6) & pl.col("POS").is_between(EXCLUDE.start, EXCLUDE.end)
    usable = sig.filter(~mhc).select("CHR", "POS", "z")
    sizes = blocks()
    target = x.filter(pl.col("CHR").is_between(1, 22)).sort("CHR", "tss")
    assert target["strand"].is_in(["+", "-"]).all()
    target = target.with_columns(
        (pl.col(P) <= PRIMARY).alias("primary"),
        (
            (pl.col("CHR") == 6)
            & pl.col("tss").is_between(EXCLUDE.start - RADIUS, EXCLUDE.end + RADIUS)
        ).alias("mhc_overlap"),
    )
    print(
        "TSS window MHC overlap", target.filter(pl.col("mhc_overlap"))[GENE].to_list()
    )
    target = target.filter(~pl.col("mhc_overlap"))
    links = target.join(usable, on="CHR").filter(
        (pl.col("POS") - pl.col("tss")).abs() <= RADIUS
    )
    nearest = links.group_by("id").agg(
        pl.len().alias("hits"),
        (pl.col("POS") - pl.col("tss")).abs().min().alias("distance"),
        pl.col("POS")
        .sort_by(pl.col("z").abs(), descending=True)
        .first()
        .alias("strongest"),
    )
    target = target.join(nearest, on="id", how="left")
    x.join(
        target.select("id", "hits", "distance", "strongest"), on="id", how="left"
    ).sort(P).write_csv(out / "targets.tsv", separator="\t")
    for half in [250_000, RADIUS]:
        merged = find_trait_loci(
            trait=sig, p_threshold=5e-8, half_window_bp=half, exclude=[EXCLUDE]
        )
        merged.write_csv(out / f"merged_{half}.tsv", separator="\t")
        m = merged.filter(pl.col("STATUS") == "candidate")
        print(
            "Merged",
            half,
            "total",
            merged.height,
            "non-MHC",
            m.height,
            "width>3Mb",
            m.filter(pl.col("END") - pl.col("START") > 3_000_000).height,
            "max",
            m.select((pl.col("END") - pl.col("START")).max()).item(),
        )
        fits = []
        for c, start, end, pos in m.select("CHR", "START", "END", "LEAD_POS").rows():
            b = choose(sizes, c, pos)
            if b and b[1] <= start and end <= b[2]:
                fits.append(b)
        print(
            "fit in central block",
            len(fits),
            "blocks,GB",
            summarize_blocks(fits, sizes),
        )
    # Compare to the prevalence of a hit around all autosomal coding TSSs.
    genes = (
        read_local(GENES)
        .select(
            pl.col("ensembl_name").alias("id"),
            pl.col("chrom").cast(pl.Int64, strict=False).alias("CHR"),
            pl.when(pl.col("strand") == "+")
            .then("gene_start")
            .otherwise("gene_end")
            .alias("tss"),
        )
        .unique()
    )
    genes = genes.filter(
        pl.col("id").is_unique(),
        pl.col("CHR").is_between(1, 22),
        ~(
            (pl.col("CHR") == 6)
            & pl.col("tss").is_between(EXCLUDE.start - RADIUS, EXCLUDE.end + RADIUS)
        ),
    )
    by_chr = {
        i[0]: v["tss"].to_numpy()
        for i, v in genes.partition_by("CHR", as_dict=True).items()
    }
    close = genes.sort("tss").join_asof(
        usable.sort("POS"),
        by="CHR",
        left_on="tss",
        right_on="POS",
        strategy="nearest",
        tolerance=RADIUS,
        check_sortedness=False,
    )
    assert close.height == 19151 and close["POS"].count() == 16763
    print(
        "all coding TSS near significant SNP", close["POS"].count(), "of", close.height
    )
    # Unmerged distance leads are workload proxies, not independent signals.
    for half in [RADIUS, 250_000]:
        leads = []
        for c, pos, z in usable.sort(
            [pl.col("z").abs(), "CHR", "POS"], descending=[True, False, False]
        ).rows():
            if not any(c == chrom and abs(pos - p) <= half for chrom, p, _ in leads):
                leads.append((c, pos, z))
        l = pl.DataFrame(leads, schema=["CHR", "POS", "z"], orient="row")
        lead_keys = [choose(sizes, c, p) for c, p, _ in leads]
        print(
            "lead radius",
            half,
            "leads",
            len(leads),
            "blocks,GB",
            summarize_blocks(lead_keys, sizes),
        )
        near = target.join(l, on="CHR").filter(
            (pl.col("POS") - pl.col("tss")).abs() <= RADIUS
        )
        ranks = []
        for c, pos, t in near.select("CHR", "POS", "tss").rows():
            distances = abs(by_chr[c] - pos)
            ranks.append(int((distances <= abs(t - pos)).sum()))
        near = near.with_columns(pl.Series("tss_rank", ranks))
        near.write_csv(out / f"near_{half}.tsv", separator="\t")
        for group, mask in [
            ("primary", pl.col("primary")),
            (
                "held-out candidates",
                pl.col("primary") & (pl.col("id") != "ENSG00000146197"),
            ),
            ("secondary", pl.lit(True)),
        ]:
            targets = target.filter(mask)
            pairs = near.filter(mask)
            # Select already-defined lead windows without letting the target determine their centres.
            windows = pairs.select("CHR", "POS").unique()
            keys = [choose(sizes, c, pos) for c, pos in windows.rows()]
            if half == RADIUS and group == "held-out candidates":
                assert targets.height == 30 and windows.height == 36
                assert all(keys)
                records = []
                for (c, pos), block in zip(windows.rows(), keys, strict=True):
                    assert block is not None
                    records.append(
                        dict(
                            chrom=c,
                            lead=pos,
                            start=block[1],
                            end=block[2],
                            bytes=sizes[block],
                        )
                    )
                pl.DataFrame(records).sort("chrom", "lead").write_csv(
                    out / "heldout_windows.tsv", separator="\t"
                )
            print(
                "lead-centred blocks,GB",
                summarize_blocks(keys, sizes),
                "missing/edge",
                sum(
                    not b or b[1] > pos - RADIUS or b[2] < pos + RADIUS
                    for b, (_, pos) in zip(keys, windows.rows())
                ),
                "nearest pairs",
                pairs.filter(pl.col("tss_rank") == 1).height,
                "nearest unique targets",
                pairs.filter(pl.col("tss_rank") == 1)["id"].n_unique(),
                "top5 pairs",
                pairs.filter(pl.col("tss_rank") <= 5).height,
            )
            print(
                group,
                "targets",
                targets.height,
                "with sig",
                targets["hits"].count(),
                "leads/gene",
                sorted(Counter(pairs.group_by("id").len()["len"]).items()),
                "genes/lead",
                sorted(Counter(pairs.group_by("CHR", "POS").len()["len"]).items()),
                "targets with lead",
                pairs["id"].n_unique(),
            )
    print(
        "no local significant variant",
        target.filter(pl.col("hits").is_null())[GENE].to_list(),
    )
    rows = []
    for r in target.to_dicts():
        c, t = r["CHR"], r["tss"]
        b = choose(sizes, c, t)
        assert b and b[1] <= t - RADIUS and b[2] >= t + RADIUS, r
        task = get_genomic_interval_ld_matrix_task(GenomicInterval(*b))
        local = DEFAULT_RUNNER.meta_to_path(task.meta)
        rows.append(
            dict(
                gene=r[GENE],
                id=r["id"],
                primary=r["primary"],
                chrom=c,
                tss=t,
                start=b[1],
                end=b[2],
                bytes=sizes[b],
                cached=local.exists(),
                hits=r["hits"],
            )
        )
    table = pl.DataFrame(rows)
    table.write_csv(out / "blocks.tsv", separator="\t")
    for strict in [True, False]:
        v = table.filter(pl.col("hits").is_not_null())
        if strict:
            v = v.filter(pl.col("primary"))
        u = v.unique(["chrom", "start", "end"])
        print(
            "TSS windows",
            v.height,
            "blocks",
            u.height,
            "GB",
            u["bytes"].sum() / 1e9,
            "cached",
            v.filter(pl.col("cached"))["gene"].to_list(),
        )
    print(
        "TSS primary excluding SCUBE3 GB",
        table.filter(pl.col("primary"), pl.col("gene") != "SCUBE3")["bytes"].sum()
        / 1e9,
    )
    print("Overlap at SCUBE3", table.filter(pl.col("gene") == "SCUBE3").rows())


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("zip", type=Path)
    a.add_argument("--out", type=Path, default=Path("/tmp/height-study"))
    args = a.parse_args()
    screen(args.zip, args.out)
