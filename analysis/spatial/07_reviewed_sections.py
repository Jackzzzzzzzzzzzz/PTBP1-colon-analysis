"""Display reviewed tissue labels, per-mouse fractions and archived pooled summaries."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import pandas as pd
import numpy as np
from he import draw_he

TISSUE = {"Epithelium": "#DB6A65", "Muscularis": "#7CA02E",
          "LP": "#009AA4", "Lymphoid structures": "#9862CE"}
OUT = Path("results/spatial/replay")


def save(fig, stem):
    fig.savefig(OUT / (stem + ".pdf"), bbox_inches="tight", dpi=220)
    plt.close(fig)


def sections():
    samples = pd.read_table("metadata/visium.tsv").set_index("sample_id")
    meta = pd.read_table("data/spatial/tissue_labels.tsv").set_index("spot_id", verify_integrity=True)
    xy = pd.read_table("data/lymphoid/tissue_xy.tsv").set_index("cell", verify_integrity=True)
    if set(xy.index) != set(meta.index) or len(xy) != 27638 or set(samples.index) != set(xy.sample_id):
        raise ValueError("Tissue labels and coordinates must refer to all retained Visium spots")
    labels = meta.ST_Main_Tissue
    if set(labels) != set(TISSUE):
        raise ValueError("Unexpected tissue labels")
    fig, axes = plt.subplots(5, 3, figsize=(10, 16), layout="constrained")
    for ax, sid in zip(axes.flat, samples.index):
        z = xy.loc[xy.sample_id == sid]
        has_he = draw_he(ax, z, alpha=.39)
        if not has_he:
            ax.invert_yaxis()
        ax.scatter(z.original_coord_x, z.original_coord_y, s=5.4 if has_he else 5,
                   c=labels.loc[z.index].map(TISSUE), linewidths=.06 if has_he else 0,
                   edgecolors="white")
        ax.set(aspect="equal", title=sid.replace("_", " "))
        ax.axis("off")
    handles = [plt.Line2D([], [], marker="o", ls="", color=c, label=k) for k, c in TISSUE.items()]
    fig.legend(handles=handles, ncol=4, loc="outside lower center", frameon=False)
    save(fig, "Fig5C_S9C_tissue")
    fractions = pd.crosstab(xy.sample_id, labels, normalize="index").loc[samples.index, list(TISSUE)]
    fractions.join(samples.genotype).to_csv(OUT / "tissue_by_mouse.csv")
    fig, ax = plt.subplots(figsize=(8, 4.5))
    for g, offset, c in [("WT", -.18, "#65C7CD"), ("KO", .18, "#EE9385")]:
        z = fractions.loc[samples.genotype == g] * 100
        x = np.arange(len(TISSUE)) + offset
        ax.bar(x, z.mean(), yerr=z.std(), width=.34, capsize=3, label=g, color=c, alpha=.8)
        for i, col in enumerate(z):
            ax.scatter(x[i] + np.linspace(-.1, .1, len(z)), z[col], c="#27303F", s=12)
    ax.set_xticks(np.arange(len(TISSUE)), TISSUE.keys())
    ax.set_ylabel("Fraction of tissue spots per mouse (%)")
    ax.legend(frameon=False)
    save(fig, "FigS9D_tissue")


def pooled():
    # Recover totals from scRNA_seq_Spatial_DEG_DSJ_Summary.R and check the exported intersection.
    total_up, total_down = 118, 132
    n_sj = len(pd.read_table("metadata/spatial_dsj_reference.tsv"))
    if n_sj != 77:
        raise ValueError("Unexpected number of archived spatial junctions")
    fig, ax = plt.subplots(figsize=(5, 4))
    ax.bar(["DEG", "DSJ"], [total_up, 0], color="#BC5043", label="Higher in KO")
    ax.bar(["DEG", "DSJ"], [total_down, n_sj], bottom=[total_up, 0], color="#237993", label="Lower in KO")
    for x, y, n in [(0, total_up/2, total_up), (0, total_up + total_down/2, total_down), (1, n_sj/2, n_sj)]:
        ax.text(x, y, str(n), ha="center", va="center", color="white")
    ax.set_ylabel("Number of genes or junctions")
    ax.legend(frameon=False)
    save(fig, "Fig5D_counts")
    sc = pd.read_excel("data/Supplement_Tables.xlsx", sheet_name="S2 Pooled IEC DEGs", header=4)
    shared = pd.read_csv("data/spatial/shared_degs.csv").gene
    genes = set(sc["Gene symbol"].dropna())
    if len(genes) != 403 or len(shared) != 44 or not shared.is_unique or not set(shared) <= genes:
        raise ValueError("Exported intersection and Table S2 do not agree")
    fig, ax = plt.subplots(figsize=(6, 3.7))
    for x, color, name in [(-.55, "#00BFC4", "scRNA-seq IEC"), (.55, "#F8766D", "Visium epithelium")]:
        ax.add_patch(Circle((x, 0), 1, color=color, alpha=.45))
        ax.text(x * 1.5, 1.14, name, ha="center")
    for x, n in zip([-1, 0, 1], [len(genes) - len(shared), len(shared), total_up + total_down - len(shared)]):
        ax.text(x, 0, str(n), ha="center", va="center", fontsize=13)
    ax.set(xlim=(-1.7, 1.7), ylim=(-1.1, 1.3), aspect="equal")
    ax.axis("off")
    save(fig, "Fig5E_DEGs")


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True, parents=True)
    plt.rcParams.update({"axes.spines.right": False, "axes.spines.top": False, "pdf.fonttype": 42})
    sections()
    pooled()
