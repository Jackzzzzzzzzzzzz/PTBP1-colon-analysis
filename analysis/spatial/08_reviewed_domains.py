"""Replay Figure 5G–I from exported, reviewed Seurat annotations and coordinates."""
import argparse
from pathlib import Path
import subprocess
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import EllipseCollection
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd

from he import draw_he, REGISTRATION

DATA = Path("data/spatial")
OUT = Path("results/spatial/replay")
# Order in panel H, with the colors used in G and I.
COLORS = {"Distal Crypt Base": "#00BFC4", "Middle Crypt Base": "#619CFF",
          "Proximal Crypt Base": "#F564E3", "Distal Crypt Top": "#F8766D",
          "Middle Crypt Top": "#B79F00", "Proximal Crypt Top": "#00BA38"}
GROUPS = {"WT": "#00BFC4", "KO": "#F8766D"}
REPRESENTATIVES = ["WT_698", "KO_709"]
# Panel I shows the central Swiss rolls. These full-resolution y limits only
# affect the illustration. The all-mice atlas and all calculations retain every spot.
PANEL_Y_LIMITS = {"WT_698": (1820, 320), "KO_709": (1930, 570)}


def read_spots(stem):
    df = pd.read_table(DATA / f"{stem}.tsv").set_index("spot_id", verify_integrity=True)
    if not (df.index.str.rsplit("_", n=1).str[0] == df.sample_id).all():
        raise ValueError(f"Spot IDs disagree with sample_id in {stem}.")
    return df


def load_domains():
    samples = pd.read_table("metadata/visium.tsv").set_index("sample_id", verify_integrity=True)
    labels = read_spots("domains_by_spot").rename(columns={"Spatial_Epithelium_Cluster": "domain"})
    umap = read_spots("domain_umap")
    geometry = read_spots("visium_geometry").rename(columns={
        "pxl_col_in_fullres": "original_coord_x", "pxl_row_in_fullres": "original_coord_y"})
    if (len(labels) != 16446 or set(labels.domain) != set(COLORS)
            or set(labels.sample_id) != set(samples.index)
            or set(umap.index) != set(labels.index)
            or len(geometry) != 18505 or not labels.index.isin(geometry.index).all()
            or samples.genotype.value_counts().to_dict() != {"WT": 8, "KO": 7}):
        raise ValueError("Expected 16,446 retained spots in six domains from 18,505 epithelial spots.")
    if (DATA / "epithelial_spots.tsv").is_file():
        if set(read_spots("epithelial_spots").index) != set(geometry.index):
            raise ValueError("The pooled epithelial spot IDs and image geometry differ.")
    scales = ["tissue_hires_scalef", "spot_diameter_fullres"]
    if not np.allclose(geometry[scales], REGISTRATION.loc[geometry.sample_id, scales], rtol=1e-7):
        raise ValueError("Image scale or spot diameter differs from the registration table.")
    z = labels.join(umap[["UMAP1", "UMAP2"]]).join(geometry.drop(columns="sample_id"))
    if not np.isfinite(z[["UMAP1", "UMAP2", "original_coord_x", "original_coord_y"]]).all().all():
        raise ValueError("Missing or invalid coordinates.")
    return samples, z


def save(fig, name):
    fig.savefig(OUT / f"{name}.pdf", bbox_inches="tight", dpi=220)
    plt.close(fig)


def embedding(spots):
    fig, ax = plt.subplots(figsize=(7.8, 6))
    ax.scatter(spots.UMAP1, spots.UMAP2, s=2.6, c=spots.domain.map(COLORS), linewidths=0)
    for name, z in spots.groupby("domain"):
        ax.text(z.UMAP1.median(), z.UMAP2.median(), name.replace(" Crypt ", "\ncrypt "),
                ha="center", va="center", fontweight="bold", fontsize=10,
                bbox=dict(boxstyle="round,pad=0.24", fc="white", alpha=.8, ec="none"))
    ax.set(xlabel="UMAP 1", ylabel="UMAP 2", aspect="equal")
    save(fig, "Fig5G_domains")


def propeller(spots, samples):
    # Run the same R test as step 02, using the archived calls without refitting SCT.
    code = """
    d <- read.csv(commandArgs(trailingOnly=TRUE)[1])
    fit <- speckle::propeller(clusters=d$domain, sample=d$sample_id,
                              group=factor(d$genotype, levels=c("WT", "KO")))
    stopifnot(setequal(rownames(fit), unique(d$domain)))
    write.csv(data.frame(domain=rownames(fit), fit),
              "results/spatial/replay/domains_propeller.csv", row.names=FALSE)
    """
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "calls.csv"
        spots[["domain", "sample_id"]].join(samples.genotype, on="sample_id").to_csv(path, index=False)
        subprocess.run(["Rscript", "-e", code, str(path)], check=True)
    return pd.read_csv(OUT / "domains_propeller.csv", index_col="domain").loc[list(COLORS), "FDR"]


def proportions(spots, samples, test):
    counts = pd.crosstab(spots.sample_id, spots.domain).reindex(
        index=samples.index, columns=list(COLORS), fill_value=0)
    totals = counts.sum(axis=1)
    if (totals <= 0).any() or totals.sum() != len(spots):
        raise ValueError("Invalid retained epithelial denominators.")
    mouse = counts.reset_index().melt(id_vars="sample_id", value_name="spots")
    mouse["genotype"] = mouse.sample_id.map(samples.genotype)
    mouse["retained_spots"] = mouse.sample_id.map(totals)
    mouse["proportion"] = mouse.spots / mouse.retained_spots
    mouse.to_csv(OUT / "domains_by_mouse.csv", index=False)
    stats = mouse.groupby(["domain", "genotype"], sort=False).proportion.agg(["size", "mean", "std"])
    stats.rename(columns={"size": "mice", "std": "sd"}).to_csv(OUT / "domains_summary.csv")
    fig, ax = plt.subplots(figsize=(9.4, 4.7), layout="constrained")
    x = np.arange(len(COLORS))
    top = np.zeros(len(x))
    for offset, (group, color) in zip((-.2, .2), GROUPS.items()):
        data = stats.xs(group, level="genotype").loc[list(COLORS)]
        mean, sd = data["mean"].to_numpy(), data["std"].to_numpy()
        top = np.maximum(top, mean + sd)
        ax.bar(x + offset, mean, width=.375, yerr=[np.minimum(sd, mean), sd],
               capsize=3, color=color, label=f"{group} (n = {int(data['size'].iloc[0])})",
               error_kw={"lw": 1, "ecolor": "#364450"})
    if test:
        significant = propeller(spots, samples) < .05
        for i in x[significant]:
            ax.plot([i-.21, i+.21], [top[i]+.024]*2, color="black", lw=1)
            ax.text(i, top[i]+.025, "*", ha="center", va="bottom", fontsize=14)
        ax.text(1, .75, "* Propeller FDR < 0.05", ha="right", transform=ax.transAxes)
    ax.set_xticks(x, [name.replace(" Crypt ", "\ncrypt ") for name in COLORS])
    ax.set(ylabel="Retained epithelial spots per mouse (mean ± SD)", ylim=(0, top.max()+.075))
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    ax.legend(frameon=False, loc="upper right")
    save(fig, "Fig5H_domains")


def sections(spots, ids, filename, shape, size, panel=False):
    fig, axes = plt.subplots(*shape, figsize=size, layout="constrained")
    for ax, sid in zip(axes.flat, ids):
        z = spots.loc[spots.sample_id == sid]
        xy = z[["original_coord_x", "original_coord_y"]].to_numpy()
        if not draw_he(ax, z, alpha=.5):
            ax.set_xlim(xy[:, 0].min()-85, xy[:, 0].max()+85)
            ax.set_ylim(xy[:, 1].max()+85, xy[:, 1].min()-85)
        if panel:
            ax.set_ylim(PANEL_Y_LIMITS[sid])
        # Show spots at the same relative size as the submitted overlays.
        diameter = 1.5 * z.spot_diameter_fullres.to_numpy()
        ax.add_collection(EllipseCollection(diameter, diameter, 0, units="xy", offsets=xy,
                          offset_transform=ax.transData, facecolors=z.domain.map(COLORS),
                          edgecolors="white", linewidths=.16))
        ax.set(aspect="equal", title=sid.replace("_", " "))
        ax.axis("off")
    handles = [plt.Line2D([], [], marker="o", ls="", color=c, label=k) for k, c in COLORS.items()]
    fig.legend(handles=handles, ncol=3, loc="outside lower center", frameon=False)
    save(fig, filename)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--propeller", action="store_true", help="Run speckle in R and label FDR < 0.05.")
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True, parents=True)
    plt.rcParams.update({"axes.spines.right": False, "axes.spines.top": False, "pdf.fonttype": 42})
    samples, spots = load_domains()
    embedding(spots)
    proportions(spots, samples, args.propeller)
    sections(spots, REPRESENTATIVES, "Fig5I_domains", (1, 2), (9.6, 5.3), panel=True)
    sections(spots, samples.index, "Fig5I_all_mice", (5, 3), (10.5, 17))
    print(f"Plotted {len(spots):,} retained spots from {len(samples)} mice in {OUT}.")
