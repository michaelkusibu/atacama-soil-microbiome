"""Compare expected sequence-feature richness across Atacama soil sites."""
from io import BytesIO
from math import comb
from pathlib import Path
from zipfile import ZipFile

import h5py
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"
COLORS = {"Baquedano": "#00776A", "Yungay": "#BD5023"}


def load_counts():
    """Read the sparse sample matrix directly from the QIIME 2 archive."""
    with ZipFile(ROOT / "data/soil.qza") as archive:
        member, = [p for p in archive.namelist() if p.endswith("/data/feature-table.biom")]
        raw = archive.read(member)
    with h5py.File(BytesIO(raw)) as f:
        ids = f["sample/ids"].asstr()[:]
        matrix = f["sample/matrix"]
        values = matrix["data"][:]
        if (values <= 0).any() or not np.equal(values, np.floor(values)).all():
            raise ValueError("Expected positive integer nonzero entries")
        counts = np.split(values.astype(int), matrix["indptr"][1:-1])
    meta = pd.read_csv(ROOT / "data/sample_metadata.tsv", sep="\t", comment="#",
                       index_col="sample-id").rename(columns={
        "site-name": "site", "transect-name": "transect",
        "average-soil-relative-humidity": "rh"})
    if not meta.index.is_unique or len(set(ids)) != len(ids):
        raise ValueError("Duplicate sample identifier")
    return meta.loc[ids, ["site", "transect", "rh"]].copy(), counts


def expected(counts, depth):
    """Sum feature detection probabilities under sampling without replacement."""
    total = int(sum(counts))
    if total < depth:
        return np.nan
    draws = comb(total, depth)
    return sum(1 - comb(total - int(n), depth) / draws for n in counts)


def summarize(samples, counts, depth):
    frame = samples.copy()
    frame["expected_features"] = [expected(c, depth) for c in counts]
    frame["status"] = np.select(
        [frame.reads < depth, frame.rh.isna()], ["low reads", "missing RH"], default="used")
    sites = (frame[frame.status == "used"].groupby(["transect", "site", "rh"])
             .expected_features.agg(["size", "mean"]).reset_index())
    return frame, sites


def rho(sites):
    return sites.rh.rank().corr(sites["mean"].rank())


def plot(sites):
    fig, axes = plt.subplots(1, 2, figsize=(11, 5.2), sharey=True)
    fig.subplots_adjust(left=.09, right=.975, bottom=.23, top=.70, wspace=.10)
    fig.text(.04, .915, "ATACAMA DESERT    /    SOIL MICROBIOME", color="#00776A",
             weight="bold", fontsize=10)
    fig.text(.04, .818, "Feature richness across the soil humidity gradient",
             fontsize=20, weight="bold", color="#162F3A")
    for ax, (name, color) in zip(axes, COLORS.items()):
        group = sites[sites.transect == name]
        ax.set_title(f"{name}    ·    {len(group)} sites", loc="left", color=color, weight="bold")
        ax.scatter(group.rh, group["mean"], color=color, s=86, edgecolor="white", zorder=3)
        ax.set(xlim=(0, 105), xticks=range(0, 101, 20))
        ax.set_ylim(0, sites["mean"].max() + 1.5)
        ax.grid(axis="y", color="#DDE6E5")
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=7, colors="#39565E")
    axes[0].set_ylabel("Expected features per 150 reads", labelpad=10)
    fig.text(.53, .12, "Average soil relative humidity (%)", ha="center", fontsize=11)
    fig.text(.04, .035, "Each point is a site mean. Samples with fewer than 150 reads or missing humidity were excluded.",
             color="#49626B", fontsize=9)
    fig.savefig(OUT / "richness.png", dpi=180)
    plt.close(fig)


def main():
    OUT.mkdir(exist_ok=True)
    samples, counts = load_counts()
    samples["reads"] = list(map(sum, counts))
    samples["observed_features"] = list(map(len, counts))
    rows = []
    for depth in [100, 150, 200, 250]:
        frame, sites = summarize(samples, counts, depth)
        for name in ["Pooled", *COLORS]:
            subset = sites if name == "Pooled" else sites[sites.transect == name]
            rows.append([depth, name, subset["size"].sum(), len(subset), rho(subset)])
        if depth == 150:
            frame.to_csv(OUT / "samples.csv", float_format="%.5f")
            sites.to_csv(OUT / "sites.csv", index=False, float_format="%.5f")
            plot(sites)
            print(frame.status.value_counts())
    report = pd.DataFrame(rows, columns=["depth", "transect", "samples", "sites", "spearman_rho"])
    report.to_csv(OUT / "sensitivity.csv", index=False, float_format="%.5f")
    print(report.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
