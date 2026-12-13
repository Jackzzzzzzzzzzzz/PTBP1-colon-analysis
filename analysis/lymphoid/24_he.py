"""Optional Figure 7J and S16 overlays after 20_rings.R --archived."""
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "spatial"))
from he import HE, draw_he

OUT = Path("results/lymphoid/replay")
MICE = ["WT_713", "KO_709"]


def main():
    if not all((HE / f"{m}.png").exists() for m in MICE):
        print("Skipping H&E overlays. See the coordinate-only plots from 20_rings.R.")
        return
    xy = pd.read_csv(OUT / "ring_membership.csv")
    # Preserve the full graph distances computed in step 20 before drawing either mouse.
    if not xy.cell.is_unique or len(xy) != 27638 or [
        int((xy.ring == n).sum()) for n in range(4)
    ] != [918, 1152, 1358, 1469]:
        raise ValueError("Ring membership does not agree with step 20.")
    d = xy[xy.sample_id.isin(MICE)].copy()
    values = np.log1p(1e4 * d.S100a9 / d.library_size)
    if not np.allclose(d.expression, values) or not np.isfinite(values).all():
        raise ValueError("S100a9 expression disagrees with the saved library sizes.")
    plt.rcParams.update({"font.size": 10, "pdf.fonttype": 42})
    # Same color sequence and common upper limit as the coordinate-only map.
    palette = LinearSegmentedColormap.from_list(
        "S100a9", ["#CCD2DA", "#599CBA", "#174F92", "#712274", "#BA2544"], N=100)
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 5.3), layout="constrained")
    for ax, sid in zip(axes, MICE):
        frame = d[d.sample_id == sid].sort_values("expression")
        draw_he(ax, frame, alpha=.39)
        points = ax.scatter(frame.original_coord_x, frame.original_coord_y,
                            s=17, c=frame.expression, cmap=palette, linewidths=.15,
                            edgecolors="#424C56", vmin=0, vmax=values.max())
        ax.set_title(sid.replace("_", " "), loc="left", weight="bold")
        ax.set_axis_off()
    cb = fig.colorbar(points, ax=axes, fraction=.035, shrink=.62, aspect=30, pad=.02)
    cb.outline.set_visible(False)
    cb.set_label("$S100a9$  ·  log1p counts per 10,000")
    fig.savefig(OUT / "Fig7J_HE.pdf", dpi=240, bbox_inches="tight")
    plt.close(fig)

    wt = d[d.sample_id == MICE[0]]
    fig, ax = plt.subplots(figsize=(7, 7))
    draw_he(ax, wt, alpha=.53)
    ax.set_title("WT 713", loc="left", weight="bold")
    ax.set_axis_off()
    for n, name, color in [
        (0, "Focus", "#B4293E"), (1, "Ring 1", "#2166AC"),
        (2, "Ring 2", "#67A9CF"), (3, "Ring 3", "#C9E1EE"),
        (np.inf, "Other tissue", "#DBDBDB")
    ]:
        z = wt.loc[wt.ring == n]
        ax.scatter(z.original_coord_x, z.original_coord_y, c=color, label=name, s=23,
                   linewidths=.25, edgecolors="#313842")
    ax.legend(loc="upper center", bbox_to_anchor=(.5, 0), ncol=5, frameon=False,
              handletextpad=.2, columnspacing=.9)
    fig.savefig(OUT / "FigS16_HE.pdf", dpi=240, bbox_inches="tight")
    plt.close(fig)
    print("Saved Fig7J_HE.pdf and FigS16_HE.pdf")


if __name__ == "__main__":
    main()
