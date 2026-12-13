"""Recalculate S11B–C across the 15-mouse cohort using normalized IEC scores.

These are full-cohort estimates. Values in the historical illustration differ.
The six-section transect selection applies only to the unrolled profiles.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import EllipseCollection
import numpy as np
import pandas as pd
from scipy.stats import ttest_ind

from he import REGISTRATION, draw_he

DATA = Path("data/spatial")
OUT = Path("results/spatial/scores_only")
STATES = ["Stem", "TACs", "TrC", "Mid-MC", "IC-P MC", "IQ-P MC", "IC-D MC",
          "IQ-D MC", "Krt13+Clu+ D-MC", "Goblet", "EECs"]
GROUPS = {"WT": "#00BFC4", "KO": "#F8766D"}


def load_spots():
    samples = pd.read_table("metadata/visium.tsv").set_index("sample_id", verify_integrity=True)
    scores = pd.read_table(DATA / "state_scores.tsv").set_index("spot_id", verify_integrity=True)
    geo = pd.read_table(DATA / "visium_geometry.tsv").set_index("spot_id", verify_integrity=True)
    if len(scores) != 18505 or set(geo.index) != set(scores.index):
        raise ValueError("Expected scores and original image coordinates for 18,505 spots.")
    geo = geo.loc[scores.index].rename(columns={
        "pxl_col_in_fullres": "original_coord_x", "pxl_row_in_fullres": "original_coord_y"})
    if (set(geo.sample_id) != set(samples.index) or not geo.sample_id.equals(scores.sample_id)
            or not (geo.index.str.rsplit("_", n=1).str[0] == geo.sample_id).all()):
        raise ValueError("Verify all 15 mouse IDs and spot prefixes.")
    fields = ["prediction.score." + s for s in STATES]
    values = scores[fields].fillna(0).to_numpy(dtype=float)
    total = values.sum(axis=1)
    if not np.isfinite(values).all() or (values < 0).any() or (total <= 0).any():
        raise ValueError("Each spot needs finite nonnegative scores and a positive sum.")
    geo["score"] = values[:, STATES.index("Goblet")] / total
    geo["genotype"] = geo.sample_id.map(samples.genotype)
    scales = ["tissue_hires_scalef", "spot_diameter_fullres"]
    if not np.allclose(geo[scales], REGISTRATION.loc[geo.sample_id, scales], rtol=1e-7):
        raise ValueError("The exported scale or spot diameter differs from the archived sections.")
    return geo


def sections(spots):
    # The original representative images are slice10 and slice6.
    fig, axes = plt.subplots(1, 2, figsize=(9, 5.3), layout="constrained")
    for ax, sid in zip(axes, ["WT_698", "KO_685"]):
        z = spots.loc[spots.sample_id == sid]
        if not draw_he(ax, z, alpha=.5):
            ax.set_xlim(z.original_coord_x.min()-80, z.original_coord_x.max()+80)
            ax.set_ylim(z.original_coord_y.max()+80, z.original_coord_y.min()-80)
        rgba = plt.get_cmap("Spectral_r")(z.score.to_numpy(copy=True))
        rgba[:, 3] = .3 + .7*z.score
        size = 1.8 * z.spot_diameter_fullres.to_numpy()
        ax.add_collection(EllipseCollection(size, size, np.zeros(len(z)), units="xy",
            offsets=z[["original_coord_x", "original_coord_y"]].to_numpy(),
            offset_transform=ax.transData, facecolors=rgba, edgecolors="none"))
        ax.set(aspect="equal", title=sid.replace("_", " "))
        ax.set_axis_off()
    m = plt.cm.ScalarMappable(norm=plt.Normalize(0, 1), cmap="Spectral_r")
    fig.colorbar(m, ax=axes, location="bottom", shrink=.55, aspect=35, pad=.025,
                 ticks=np.arange(0, 1.01, .25), label="Goblet + SP prediction score")
    fig.savefig(OUT / "FigS11B_Goblet_recomputed.pdf", dpi=240, bbox_inches="tight")
    plt.close(fig)


def compare(spots):
    # First average across all pooled epithelial spots in each mouse.
    # Each independent mouse then receives equal weight in the Welch test.
    mouse = spots.groupby(["genotype", "sample_id"]).score.agg(["size", "mean"]).reset_index()
    mouse.columns = ["genotype", "sample_id", "n_spots", "score"]
    wt, ko = (mouse.loc[mouse.genotype == group, "score"].to_numpy() for group in GROUPS)
    if (len(wt), len(ko)) != (8, 7):
        raise ValueError("The S11C comparison requires 8 WT and 7 KO mice.")
    test = ttest_ind(ko, wt, equal_var=False, alternative="two-sided")
    ci = test.confidence_interval(confidence_level=.95)
    result = dict(n_WT=len(wt), n_KO=len(ko), mean_WT=wt.mean(), sd_WT=wt.std(ddof=1),
                  mean_KO=ko.mean(), sd_KO=ko.std(ddof=1), KO_minus_WT=ko.mean()-wt.mean(),
                  CI95_low=ci.low, CI95_high=ci.high, t=test.statistic, df=test.df, p=test.pvalue)
    mouse.to_csv(OUT / "FigS11C_Goblet_by_mouse.csv", index=False)
    pd.DataFrame([result]).to_csv(OUT / "FigS11C_Welch.csv", index=False)
    print("Full cohort, recomputed goblet scores", result)
    fig, ax = plt.subplots(figsize=(4.5, 4.6), layout="constrained")
    for i, (group, y) in enumerate(zip(GROUPS, [wt, ko])):
        ax.bar(i, y.mean(), color=GROUPS[group], width=.55, alpha=.86)
        ax.errorbar(i, y.mean(), yerr=y.std(ddof=1), fmt="none", color="#24394b", capsize=5)
        ax.scatter(i + np.linspace(-.13,.13,len(y)), y, color="#24394b", s=32,
                   edgecolor="white", linewidth=.6, zorder=4)
    ax.set_xticks([0, 1], ["WT  (n = 8)", "KO  (n = 7)"])
    ax.set(xlim=(-.6, 1.6), ylim=(0, 1.2 * max(wt.max(), ko.max())),
           ylabel="Mean goblet + SP score per mouse")
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_title(f"Recomputed scores  ·  Welch p = {test.pvalue:.3g}", fontsize=11)
    fig.savefig(OUT / "FigS11C_Goblet_recomputed.pdf", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    frame = load_spots()
    OUT.mkdir(parents=True, exist_ok=True)
    sections(frame)
    compare(frame)
