"""Replay 7A/B/D/E and S13A/B/D from saved C022 summaries and step 01 labels.

Use this after 01_frequencies.R when the full spatial object is unavailable.
No clustering, group comparisons or expression estimation are performed here.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "spatial"))
from he import draw_he

DATA = Path("data/lymphoid")
OUT = Path("results/lymphoid")
PLOTS = OUT / "replay"
FOCUS = {
    "Immature ILF": "#4DB8E8",
    "Mature lymphoid follicles": "#00A651",
    "Immature ILF (T-signature high)": "#E0B3FF",
    "Mature lymphoid follicles (T-signature high)": "#E69F00",
    "Unassigned": "#777777",
}
ZONE = {
    "DZ-like": "#E6194B", "LZ-like": "#0057D9", "LZ–mantle-like mix": "#009E49",
    "GC–T-cell mix": "#7200A8", "T-cell–epithelial mix": "#FF8C00",
    "Non-GC–epithelial mix": "#00BFC4", "Unresolved": "#757575",
}
FOCUS_PANEL = {
    "B-cell": ["Ms4a1"], "FDC": ["Cr2"], "GC": ["Gcsam", "Aicda"],
    "T-cell": ["Cd3d", "Cd3e", "Cd3g"],
}
ZONE_PANEL = {
    "B-cell": ["Ms4a1", "Cd79a", "Cd79b"], "GC": ["Gcsam", "Aicda", "Bcl6"],
    "DZ": ["Cxcr4", "Ccnd3", "Mybl1"], "Cycling": ["Mki67", "Top2a"],
    "LZ": ["Cd83", "Cd86", "Cd40"], "Non-GC B": ["Fcer2a", "Cd38", "Klf2"],
    "T-cell": ["Cd3d", "Cd3e", "Cd3g"], "FDC": ["Cxcl13", "Cr2", "Mfge8"],
    "Epithelium": ["Epcam", "Krt8", "Krt19"],
}


def save(fig, stem):
    fig.savefig(PLOTS / f"{stem}.pdf", bbox_inches="tight", pad_inches=.14, dpi=230)
    plt.close(fig)


def handles(colors):
    return [Line2D([], [], linestyle="", marker="o", markersize=7, markerfacecolor=c,
                   markeredgecolor="#313842", markeredgewidth=.45, label=label)
            for label, c in colors.items()]


def embedding(meta, key, label, colors, filename, size, stem):
    coords = pd.read_csv(DATA / filename, sep="\t")
    d = coords.merge(meta[[key, label]], on=key, how="outer", validate="1:1")
    if d.isna().any().any() or set(d[label]) != set(colors):
        raise ValueError(f"UMAP IDs or classes disagree with step 01 in {filename}.")
    fig, ax = plt.subplots(figsize=(5.3, 3.9))
    ax.scatter(d.UMAP_1, d.UMAP_2, s=size, c=d[label].map(colors),
               linewidths=.2, edgecolors="#222222")
    ax.spines[["right", "top"]].set_visible(False)
    ax.set(xlabel="UMAP 1", ylabel="UMAP 2")
    ax.legend(handles=handles(colors), frameon=False, loc="center left",
              bbox_to_anchor=(1.01, .5), handletextpad=.4, labelspacing=1.1)
    save(fig, stem)


def marker_plot(filename, panel, classes, scale, stem):
    d = pd.read_csv(DATA / filename, sep="\t")
    genes = [g for block in panel.values() for g in block]
    idx = pd.MultiIndex.from_product([classes, genes], names=["class", "gene"])
    d = d.set_index(["class", "gene"]).reindex(idx)
    if d.isna().any().any() or (d.mean_CP10K < 0).any() or not d.pct_detected.between(0, 100).all():
        raise ValueError(f"Missing or out-of-range marker values in {filename}.")
    values = np.log1p(d.mean_CP10K).to_numpy().reshape(len(classes), len(genes))
    if scale:
        # Sample SD, matching the R scale() convention across compartments.
        sd = values.std(axis=0, ddof=1)
        values = (values - values.mean(axis=0)) / np.where(sd > 0, sd, 1)
        limit = np.abs(values).max()
        settings = dict(cmap="RdBu_r", vmin=-limit, vmax=limit)
        label = "Gene-scaled log1p mean CP10K"
    else:
        settings = dict(cmap="viridis", vmin=0)
        label = "log1p mean CP10K"

    # Use physical units for the axes so spot sizes and spacing match across panels.
    width, height = len(genes) * .45, len(classes) * .52
    left = 2.0 if scale else 3.4
    w, h = width + left + .35, height + 2.1
    fig = plt.figure(figsize=(w, h))
    ax = fig.add_axes([left / w, 1.55 / h, width / w, height / h])
    xx, yy = np.meshgrid(np.arange(len(genes)), np.arange(len(classes)))
    points = ax.scatter(xx.ravel(), yy.ravel(), c=values.ravel(), s=4 * d.pct_detected,
                        linewidths=.35, edgecolors="#414A56", **settings)
    ax.set_xticks(range(len(genes)), genes, rotation=58, ha="right", fontstyle="italic")
    ax.set_yticks(range(len(classes)), classes)
    ax.tick_params(axis="both", length=0, pad=6)
    ax.set(xlim=(-.5, len(genes) - .5), ylim=(len(classes) - .5, -.5))
    for edge in ax.spines.values():
        edge.set_color("#C5CED5")
    for row in range(len(classes)):
        ax.axhline(row, color="#E4E8EB", linewidth=.55, zorder=0)

    x0 = 0
    for name, block in panel.items():
        if x0:
            ax.axvline(x0 - .5, color="#C5CED5", linewidth=.75, zorder=0)
        mid = x0 + (len(block) - 1) / 2
        ax.text(mid, 1.05, name, va="bottom", ha="center", transform=ax.get_xaxis_transform(),
                fontsize=8.5, fontweight="bold", color="#23384C")
        x0 += len(block)
    cbax = fig.add_axes([.065, .63 / h, .33, .10 / h])
    cb = fig.colorbar(points, cax=cbax, orientation="horizontal")
    cb.outline.set_visible(False)
    cb.set_label(label, fontsize=9)
    cb.ax.tick_params(labelsize=8, length=2)
    keys = [ax.scatter([], [], s=4 * pct, c="#53687D", label=str(pct)) for pct in (25, 50, 75, 100)]
    fig.text(.715, .70 / h, "Mean detected spots (%)", ha="center", va="center", fontsize=9)
    fig.legend(handles=keys, frameon=False, loc="center", bbox_to_anchor=(.715, .32 / h),
               fontsize=8, ncol=4, handletextpad=.8, columnspacing=1.25)
    save(fig, stem)


def section(ax, frame, field="display", zoom=False, small=False):
    palette = ZONE if field == "compartment" else FOCUS
    has_he = draw_he(ax, frame, alpha=.65 if zoom else .90)
    if zoom:
        frame = frame.loc[frame.original_coord_x.between(930, 1169) &
                          frame.original_coord_y.between(890, 1046)]
    x, y = frame.original_coord_x, frame.original_coord_y
    labeled = frame[field].notna()
    background, size = (4.2, 17) if small else (7, 31)
    # The submitted close-up is the right side of WT_713 focus slice14__F003.
    if zoom:
        background, size = 180, 405
        ax.set_xlim(921, 1178)
        ax.set_ylim(1056, 880)
    elif not has_he:
        ax.invert_yaxis()
    if not has_he:
        ax.scatter(x[~labeled], y[~labeled], c="#DBE1E6", s=background, linewidths=0)
    elif not zoom:
        size = 9 if small else 18
    ax.scatter(x[labeled], y[labeled], c=frame.loc[labeled, field].map(palette),
               edgecolors="#262D39", linewidths=.28 if small else .46, s=size)
    ax.set_aspect("equal", adjustable="box")
    ax.set_axis_off()
    return has_he


def spatial(spots):
    cols = ["cell", "sample_id", "original_coord_x", "original_coord_y"]
    coords = pd.read_csv(DATA / "tissue_xy.tsv", sep="\t", usecols=cols)
    coords = coords.rename(columns={"cell": "spot_id"})
    annotated = spots[["spot_id", "sample_id", "display", "compartment"]]
    tissue = coords.merge(annotated, how="left", on=["spot_id", "sample_id"], validate="1:1")
    if len(tissue) != 27638 or tissue.display.count() != len(spots) or tissue.sample_id.nunique() != 15:
        raise ValueError("The 15 tissue sections do not match the C022 spots.")
    example = tissue.loc[tissue.sample_id == "WT_713"]
    for stem, key, colors in [("Fig7B", "display", FOCUS), ("Fig7E", "compartment", ZONE)]:
        zoom = stem == "Fig7E"
        if not zoom and Path("data/spatial/he/WT_713.png").exists():
            fig, (plain, ax) = plt.subplots(1, 2, figsize=(9.8, 5.4), gridspec_kw={"wspace": .045})
            draw_he(plain, example)
            plain.set_title("WT 713   /   H&E", loc="left", fontweight="bold", fontsize=11)
            plain.set_axis_off()
            title = "Lymphoid foci"
        else:
            fig, ax = plt.subplots(figsize=(5.4, 4.3 if zoom else 5.3))
            title = "WT 713   /   Focus F003" if zoom else "WT 713"
        has_he = section(ax, example, key, zoom=zoom)
        ax.set_title(title, loc="left", fontweight="bold", fontsize=11)
        legend = {k: v for k, v in colors.items() if k in set(example[key])}
        if not has_he:
            legend["Other tissue"] = "#DBE1E6"
        ax.legend(handles=handles(legend),
                  frameon=False, loc="center left", bbox_to_anchor=(1, .5), labelspacing=1)
        save(fig, stem)

    with PdfPages(PLOTS / "FigS13B.pdf") as pdf:
        for genotype in ("WT", "KO"):
            mice = sorted(m for m in tissue.sample_id.unique() if m.startswith(genotype + "_"))
            for start in range(0, len(mice), 4):
                page = mice[start:start + 4]
                fig, axes = plt.subplots(2, 2, figsize=(8.3, 9.75))
                fig.subplots_adjust(left=.035, right=.965, top=.91, bottom=.145, wspace=.08, hspace=.22)
                fig.text(.055, .96, "Lymphoid foci   /   " + genotype, fontsize=14, weight="bold")
                for i, ax in enumerate(axes.flat):
                    if i >= len(page):
                        ax.set_axis_off()
                        continue
                    m = page[i]
                    section(ax, tissue.loc[tissue.sample_id == m], small=True)
                    ax.set_title(m.replace("_", " "), loc="left", fontsize=10, fontweight="bold")
                fig.legend(handles=handles(FOCUS), frameon=False, loc="lower center", ncol=2,
                           bbox_to_anchor=(.5, .02), labelspacing=1)
                pdf.savefig(fig, dpi=210)
                plt.close(fig)


def main():
    PLOTS.mkdir(exist_ok=True, parents=True)
    plt.rcParams.update({"font.size": 10, "pdf.fonttype": 42, "legend.fontsize": 9})
    foci = pd.read_csv(OUT / "foci.csv")
    spots = pd.read_csv(OUT / "compartments.csv")
    if len(foci) != 93 or len(spots) != 934 or set(spots.focus_id) != set(foci.focus_id):
        raise ValueError("Expected 93 foci and 934 assigned spots from 01_frequencies.R.")
    colors = {**FOCUS, "Immature ILF": "#0072B2", "Mature lymphoid follicles": "#009E73",
              "Immature ILF (T-signature high)": "#CC79A7"}
    embedding(foci, "focus_id", "display", colors, "focus_umap.tsv", 50, "Fig7A")
    embedding(spots, "spot_id", "compartment", ZONE, "spot_umap.tsv", 12, "Fig7D")
    marker_plot("focus_markers.tsv", FOCUS_PANEL, list(FOCUS)[:-1], False, "FigS13A")
    marker_plot("compartment_markers.tsv", ZONE_PANEL, list(ZONE), True, "FigS13D")
    spatial(spots)
    print(f"Wrote Figures 7A/B/D/E and S13A/B/D to {PLOTS}")


if __name__ == "__main__":
    main()
