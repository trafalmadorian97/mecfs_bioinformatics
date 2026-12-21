"""Aggregate the measured pilot, compare pilot set resolution and cost the candidate windows."""

import argparse
from pathlib import Path

import polars as pl
from screen import RADIUS, blocks, choose


def summarize(folder: Path, names: list[str]) -> None:
    def read(name: str) -> pl.DataFrame:
        return pl.read_csv(folder / f"{name}.tsv", separator="\t")

    windows = read("heldout_windows")
    demand = windows.unique(["chrom", "start", "end"])
    merged = read("merged_500000")
    pairs = read("near_500000").filter(
        pl.col("primary"), pl.col("id") != "ENSG00000146197"
    )
    for label, ordered in [
        (
            "strongest eligible lead",
            pairs.sort([pl.col("z").abs(), "POS"], descending=[True, False]),
        ),
        ("best distance rank across leads", pairs.sort("tss_rank")),
    ]:
        ranks = ordered.unique("id", keep="first")["tss_rank"]
        print(
            label,
            "genes",
            len(ranks),
            "nearest",
            (ranks == 1).sum(),
            "top five",
            (ranks <= 5).sum(),
            "median rank",
            ranks.median(),
        )
    grouped = pairs.join(merged, on="CHR").filter(
        pl.col("POS").is_between("START", "END")
    )
    assert grouped.height == pairs.height and grouped["STATUS"].unique().to_list() == [
        "candidate"
    ]
    workloads = grouped.group_by("LOCUS_ID", "CHR", "START", "END", "LEAD_POS").agg(
        pl.col("id").n_unique().alias("targets")
    )
    sizes = blocks()
    fits = 0
    for r in workloads.to_dicts():
        b = choose(sizes, r["CHR"], r["LEAD_POS"])
        fits += int(b is not None and b[1] <= r["START"] and r["END"] <= b[2])
    print(
        "Non-control region groups",
        workloads.height,
        "groups with >1 target",
        workloads.filter(pl.col("targets") > 1).height,
        "fully covered by central block",
        fits,
    )
    assert len(names) == len(set(names))
    all_blocks = read("blocks")
    measured = pl.concat([read(f"{name}_fit") for name in names]).join(
        all_blocks.select("gene", "bytes"), on="gene", validate="1:1"
    )
    assert measured.height == len(names)
    rows = []
    for row in measured.to_dicts():
        if row["sets"] == 0:
            continue
        gene = row["gene"]
        cs = read(f"{gene}_cs")
        members = pl.read_parquet(folder / f"{gene}_members.parquet")
        assert cs.height == row["sets"] and cs["size"].sum() == members.height
        assert members.select(
            (pl.col("EA").str.len_chars() == 1).all()
            & (pl.col("NEA").str.len_chars() == 1).all()
        ).item()
        assert cs["mass"].min() >= 0.95 - 1e-6 and cs["mass"].max() <= 1 + 1e-6
        assert cs["top5"].is_between(0, 1 + 1e-6).all()
        rows.append(cs)
        print(
            gene,
            "singleton",
            cs.filter(pl.col("size") == 1).height,
            "max size",
            cs["size"].max(),
            "min top5",
            round(cs["top5"].min(), 3),
            "coding overlap",
            cs.filter(pl.col("cds_n") > 0).height,
            "members",
            members.height,
        )
        if gene == "SCUBE3":
            print("rs2038740 (hg19)", members.filter(pl.col("POS") == 35114542).rows())
    summary = pl.concat(rows, how="vertical_relaxed").sort("gene", "cs")
    print(
        "All sets",
        summary.height,
        "distinct member counts",
        summary["size"].value_counts().sort("size").rows(),
    )
    for label, data in [
        ("pilot", summary),
        ("without SCUBE3", summary.filter(pl.col("gene") != "SCUBE3")),
    ]:
        noncoding = data.filter(pl.col("cds_n") == 0)
        print(
            label,
            "no CDS overlap",
            noncoding.height,
            "top-five <=25%",
            noncoding.filter(pl.col("top5") <= 0.25).height,
            "size >=63",
            noncoding.filter(pl.col("size") >= 63).height,
        )
    summary.write_csv(folder / "pilot_sets.tsv", separator="\t")
    measured.write_csv(folder / "pilot_timings.tsv", separator="\t")
    total = demand["bytes"].sum()
    download = total * measured["download_s"].sum() / measured["bytes"].sum()
    fit = windows.height * measured["fit_s"].mean()
    print(
        "Lead windows, blocks, GB, sequential download and fit minutes",
        windows.height,
        demand.height,
        round(total / 1e9, 2),
        round(download / 60, 1),
        round(fit / 60, 1),
    )
    print(
        "Max observed process peak GiB",
        round(measured["peak_gib"].max(), 2),
        "largest planned block GB",
        round(demand["bytes"].max() / 1e9, 2),
    )
    print("Half width bp", RADIUS)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("genes", nargs="+")
    parser.add_argument("--out", type=Path, default=Path("/tmp/height-study"))
    args = parser.parse_args()
    summarize(args.out, args.genes)
