"""Redraw Figures 2B–D, 3C and S4B from the archived epithelial SCT data and UMAP."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd
from scipy.sparse import load_npz
from scipy.stats import mannwhitneyu

DATA = Path("data/scrna_seq")
OUT = Path("results/scrna_seq/reviewed")
STATES = ["Stem", "TAC", "AP", "Mid-MC", "WT-PMC", "KO-PMC", "WT-DMC", "KO-DMC",
          "Krt13+Clu+ D-MC", "Goblet + SP", "EEC"]
LABELS = [s.replace("Krt13+Clu+", "Krt13⁺Clu⁺") for s in STATES]
COLORS = ["#F8766D", "#DB8E00", "#AEA200", "#64B200", "#00BD5C", "#00C1A7",
          "#00BADE", "#00A6FF", "#B385FF", "#F564E3", "#FF64B0"]
GENOTYPES = {"WT": "#00BFC4", "KO": "#F8766D"}
MARKERS = ["Lgr5", "Mki67", "Car1", "Hmgcs2", "Slc26a3", "Tgm3", "Nos2", "Duox2",
           "Ciita", "Krt13", "Clu", "Atoh1", "Muc2", "Clca1", "Chga", "Chgb"]
PANELS = {"Reg3b": "Fig3C", "Reg3g": "FigS4B"}
REGIONS = {"P-MC": ["WT-PMC", "KO-PMC"], "Mid-MC": ["Mid-MC"], "D-MC": ["WT-DMC", "KO-DMC"]}
plt.rcParams.update({"font.size": 11, "pdf.fonttype": 42, "axes.spines.top": False,
                     "axes.spines.right": False, "legend.frameon": False})


def load():
    meta = pd.read_csv(DATA / "iec_display.tsv", sep="\t", index_col="cell")
    genes = pd.Index((DATA / "iec_sct_genes.txt").read_text().splitlines())
    cells = pd.Index((DATA / "iec_sct_cells.txt").read_text().splitlines())
    x = load_npz(DATA / "iec_sct.npz")
    if not (x.shape == (len(genes), len(cells)) and genes.is_unique and cells.is_unique and
            meta.index.is_unique and set(meta.index) == set(cells)):
        raise ValueError("Check SCT dimensions, names and IEC metadata.")
    meta = meta.loc[cells]
    if (set(meta.state) != set(STATES) or set(meta.genotype) != set(GENOTYPES) or
            not np.isfinite(meta[["UMAP_1", "UMAP_2"]].to_numpy()).all()):
        raise ValueError("Check state, genotype and UMAP columns.")
    keep = MARKERS + list(PANELS)
    if not set(keep).issubset(genes):
        raise ValueError(f"Missing marker genes: {set(keep) - set(genes)}")
    data = pd.DataFrame(x[genes.get_indexer(keep), :].toarray().T, columns=keep, index=meta.index)
    if not np.allclose(np.expm1(data), np.rint(np.expm1(data)), atol=1e-6):
        raise ValueError("Expected log1p-corrected counts from the SCT data slot.")
    return meta, data, len(genes)


def save(fig, name):
    fig.savefig(OUT / f"{name}.pdf", bbox_inches="tight", pad_inches=.15)
    plt.close(fig)


def umap(meta):
    fig, ax = plt.subplots(figsize=(6.6, 5.1))
    for state, label, color in zip(STATES, LABELS, COLORS):
        z = meta.loc[meta.state.eq(state)]
        ax.scatter(z.UMAP_1, z.UMAP_2, s=3.5, linewidths=0, color=color, label=label)
    ax.set(xlabel="UMAP 1", ylabel="UMAP 2")
    ax.legend(loc="center left", bbox_to_anchor=(1.01, .5), markerscale=3.8, handletextpad=.15)
    save(fig, "Fig2B_UMAP")


def markers(meta, data):
    # Seurat DotPlot. Scale log1p of the mean corrected count across states per gene.
    groups = meta.state
    means = np.log1p(np.expm1(data[MARKERS]).groupby(groups).mean().loc[STATES])
    scaled = ((means - means.mean()) / means.std(ddof=1)).clip(-2.5, 2.5).fillna(0)
    pct = data[MARKERS].gt(0).groupby(groups).mean().loc[STATES] * 100
    x, y = np.meshgrid(np.arange(len(MARKERS)), np.arange(len(STATES)))
    table = pd.DataFrame({"state": np.repeat(STATES, len(MARKERS)), "gene": np.tile(MARKERS, len(STATES)),
                          "percent_expressed": pct.to_numpy().ravel(), "log1p_mean": means.to_numpy().ravel(),
                          "scaled_mean": scaled.to_numpy().ravel()})
    table.to_csv(OUT / "Fig2C_markers.csv", index=False)
    fig, ax = plt.subplots(figsize=(10.3, 5.2))
    fig.subplots_adjust(right=.78)
    color = LinearSegmentedColormap.from_list("expression", ["#CECED4", "#8665EC", "#2609DB"])
    dots = ax.scatter(x.ravel(), y.ravel(), s=(table.percent_expressed * .17) ** 2,
                      c=table.scaled_mean, cmap=color, linewidths=0)
    for sep in (1.5, 3.5, 5.5, 8.5, 10.5, 13.5):
        ax.axvline(sep, color="#999999", ls="--", lw=.7)
    for sep in (1.5, 8.5):
        ax.axhline(sep, color="#999999", ls="--", lw=.7)
    ax.set_xticks(np.arange(len(MARKERS)), MARKERS, ha="right", rotation=50, fontstyle="italic")
    ax.set_yticks(np.arange(len(STATES)), LABELS)
    ax.set(xlim=(-.5, len(MARKERS)-.5), ylim=(len(STATES)-.5, -.5))
    handles = [ax.scatter([], [], s=(p*.17)**2, color="#242424", linewidths=0, label=f"{p}%")
               for p in (25, 50, 75, 100)]
    ax.legend(handles=handles, title="Expressing cells", loc="upper left", bbox_to_anchor=(1.02, 1))
    cax = fig.add_axes([.845, .15, .016, .26])
    fig.colorbar(dots, cax=cax)
    cax.set_title("Scaled mean", loc="left", fontsize=11)
    save(fig, "Fig2C_markers")


def proportions(meta):
    samples = meta[["orig.ident", "genotype"]].drop_duplicates().set_index("orig.ident")
    if not samples.index.is_unique or not samples.genotype.value_counts().eq(3).all():
        raise ValueError("Expected three mice per genotype and one genotype per mouse.")
    tab = pd.crosstab(meta["orig.ident"], meta.state).reindex(columns=STATES, fill_value=0)
    prop = tab.div(tab.sum(axis=1), axis=0)
    long = prop.stack().rename("proportion").reset_index().join(samples, on="orig.ident")
    long.to_csv(OUT / "Fig2D_mouse_proportions.csv", index=False)
    fig, ax = plt.subplots(figsize=(9.1, 4.6))
    for offset, (gt, color) in zip((-.19, .19), GENOTYPES.items()):
        z = prop.loc[samples.index[samples.genotype.eq(gt)]]
        x = np.arange(len(STATES)) + offset
        ax.bar(x, z.mean(), yerr=z.std(ddof=1), width=.36, color=color, label=gt,
               error_kw={"capsize": 2, "ecolor": "#404040", "elinewidth": .9})
        for shift, values in zip((-.08, 0, .08), z.to_numpy()):
            ax.scatter(x + shift, values, color="#262626", edgecolors="white", linewidths=.4, s=13, zorder=4)
    ax.set_xticks(np.arange(len(STATES)), LABELS, ha="right", rotation=45)
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    ax.set_ylabel("Fraction of IECs per mouse (mean ± SD)")
    ax.set_ylim(bottom=0)
    ax.legend()
    save(fig, "Fig2D_proportions")


def reg3(meta, data, n_genes):
    rng = np.random.default_rng(2025)
    tests, values = [], []
    for gene, panel in PANELS.items():
        fig, ax = plt.subplots(figsize=(6.1, 4.4))
        for i, (region, states) in enumerate(REGIONS.items()):
            sub = meta.loc[meta.state.isin(states)]
            groups = {}
            for offset, (gt, color) in zip((-.21, .21), GENOTYPES.items()):
                sample = sub.loc[sub.genotype.eq(gt)]
                y = data.loc[sample.index, gene].to_numpy()
                groups[gt] = y
                values.append(sample[["orig.ident", "genotype", "state"]].assign(
                    region=region, gene=gene, expression=y))
                center = i + offset
                body = ax.violinplot(y, positions=[center], widths=.39, showextrema=False)["bodies"][0]
                body.set(facecolor=color, edgecolor="#262626", alpha=1, linewidth=.8)
                ax.scatter(center + rng.uniform(-.085, .085, size=len(y)), y, s=1, color="#222222",
                           alpha=.75, linewidths=0)
            p = mannwhitneyu(groups["KO"], groups["WT"], alternative="two-sided", method="asymptotic",
                             use_continuity=True).pvalue
            adj = min(1, p * n_genes)
            pct = [round(np.mean(groups[gt] > 0), 3) for gt in GENOTYPES]
            eligible = max(pct) >= .25
            tests.append(dict(gene=gene, region=region, n_KO=len(groups["KO"]), n_WT=len(groups["WT"]),
                              pct_WT=pct[0], pct_KO=pct[1], pass_min_pct=eligible, p_val=p, p_val_adj=adj))
            if eligible and adj < .05:
                top = max(max(y) for y in groups.values()) + .35
                ax.plot([i - .21, i + .21], [top, top], lw=1.3, color="black")
                ax.text(i, top, "*", ha="center", va="bottom", fontsize=15)
        ax.set_ylim(-.1, data[gene].max() + 1.25)
        ax.set_xticks(range(len(REGIONS)), list(REGIONS))
        ax.set_ylabel("SCT expression (log1p)")
        ax.set_title(gene, fontstyle="italic", weight="bold")
        ax.legend(handles=[Patch(facecolor=c, label=gt) for gt, c in GENOTYPES.items()],
                  loc="center left", bbox_to_anchor=(1, .5))
        save(fig, f"{panel}_{gene}")
    pd.DataFrame(tests).to_csv(OUT / "Reg3_tests.csv", index=False)
    pd.concat(values).to_csv(OUT / "Reg3_expression.csv")


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    metadata, expression, features = load()
    umap(metadata)
    markers(metadata, expression)
    proportions(metadata)
    reg3(metadata, expression, features)
