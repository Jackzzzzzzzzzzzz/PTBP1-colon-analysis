"""Within-cell S7 scores and plots from the archived Seurat SCT data and UMAP."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd
from scipy.sparse import load_npz
from scipy.special import logsumexp, softmax
from scipy.stats import ttest_ind

DATA = Path("data/scrna_seq")
OUT = Path("results/scrna_seq/scores")
MATURE = ["WT-PMC", "KO-PMC", "Mid-MC", "WT-DMC", "KO-DMC"]
ABSORPTIVE = ["Stem", "TAC", "AP", "Mid-MC", "WT-PMC", "KO-PMC", "WT-DMC", "KO-DMC",
              "Krt13+Clu+ D-MC"]
PROGRAMS = {
    "Stem": ["Lgr5", "Olfm4", "Ascl2", "Smoc2"],
    "TAC": ["Mki67", "Top2a", "Tpx2", "Ube2c"],
    "AP": ["Mki67", "Pcna", "Car1", "Slc26a3"],
    "Mature": ["Car1", "Slc26a3", "Aqp8", "Krt20"],
    "proximal": ["Car1", "Hmgcs2", "Mettl7b", "Fabp2"],
    "distal": ["Slc26a3", "B4galt1", "Ly6g", "Prdx6", "Tgm3", "Eno3", "Car4"],
}


def read_data():
    meta = pd.read_csv(DATA / "iec_display.tsv", sep="\t", index_col="cell")
    genes = pd.Index((DATA / "iec_sct_genes.txt").read_text().splitlines())
    cells = pd.Index((DATA / "iec_sct_cells.txt").read_text().splitlines())
    x = load_npz(DATA / "iec_sct.npz").tocsc()
    if (x.shape != (len(genes), len(cells)) or not genes.is_unique or not cells.is_unique or
            not meta.index.is_unique or set(meta.index) != set(cells) or
            not np.isfinite(x.data).all() or x.data.min() < 0):
        raise ValueError("Check SCT matrix, gene names and cell identifiers.")
    if set(meta.state) != set(ABSORPTIVE + ["Goblet + SP", "EEC"]):
        raise ValueError("Expected the 11 original IEC states.")
    x.eliminate_zeros()
    return meta.loc[cells].copy(), x, genes


def rank_scores(x, genes):
    # Only marker ranks are needed. Every gene contributes to each rank, including
    # implicit zeros in the sparse SCT matrix. Ties take the minimum rank.
    markers = pd.Index(sorted({g for panel in PROGRAMS.values() for g in panel}))
    if not markers.isin(genes).all():
        raise ValueError(f"Missing S7 genes: {markers.difference(genes).tolist()}")
    targets = x[genes.get_indexer(markers), :].toarray().T
    ranks = np.empty_like(targets, dtype=np.float64)
    for i, row in enumerate(targets):
        positive = np.sort(x.data[x.indptr[i]:x.indptr[i + 1]])
        n_zero = x.shape[0] - positive.size
        ranks[i] = np.where(row == 0, 1, n_zero + 1 + positive.searchsorted(row))
    scores = {}
    for name, panel in PROGRAMS.items():
        # Center the mean rank between its smallest and largest attainable means.
        avg = ranks[:, markers.get_indexer(panel)].mean(axis=1)
        scores[name] = (avg - (len(panel) + 1) / 2) / (x.shape[0] - len(panel)) - .5
    return pd.DataFrame(scores)


def regional_midpoint(values):
    """Two Gaussian components, comparing equal and unequal variance by BIC."""
    x = np.asarray(values)[:, None]
    fits = []
    for equal in (True, False):
        below = x[:, 0] <= np.median(x)
        responsibilities = np.column_stack([below, ~below]).astype(float)
        previous = -np.inf
        for _ in range(1000):
            size = responsibilities.sum(axis=0)
            mixture = size / len(x)
            mu = (responsibilities * x).sum(axis=0) / size
            var = (responsibilities * (x - mu) ** 2).sum(axis=0) / size
            if equal:
                var[:] = mixture @ var
            if not np.all(var > 0):
                raise ValueError("Degenerate regional score distribution.")
            lp = np.log(mixture) - .5 * (np.log(2 * np.pi * var) + (x - mu) ** 2 / var)
            total = logsumexp(lp, axis=1, keepdims=True)
            ll = total.sum()
            if abs(ll - previous) < 1e-8:
                break
            previous = ll
            responsibilities = np.exp(lp - total)
        else:
            raise ValueError("Regional mixture fit did not converge.")
        bic = (4 if equal else 5) * np.log(len(x)) - 2 * ll
        fits.append(dict(equal_variance=equal, bic=bic, mean1=mu[0], mean2=mu[1],
                         variance1=var[0], variance2=var[1], midpoint=mu.mean()))
    return pd.DataFrame(fits).sort_values("bic")


def test_progenitors(meta):
    # The original plotting script selects crypt_axis_vis, standardized over
    # the absorptive lineage. Keep the unstandardized S7 alternative alongside it.
    subset = meta.query("state in ['Stem', 'TAC']").copy()
    subset["positive"] = subset.crypt_z > 0
    subset["raw_positive"] = subset.crypt > 0
    frac = subset.groupby(["orig.ident", "genotype"]).agg(
        cells=("state", "size"), positive=("positive", "sum"),
        fraction=("positive", "mean"), raw_fraction=("raw_positive", "mean")).reset_index()
    if not frac.genotype.value_counts().to_dict() == {"WT": 3, "KO": 3}:
        raise ValueError("Expected exactly three mice of each genotype.")
    tests = []
    for field in ["fraction", "raw_fraction"]:
        wt = frac.loc[frac.genotype.eq("WT"), field]
        ko = frac.loc[frac.genotype.eq("KO"), field]
        result = ttest_ind(wt, ko, equal_var=False)
        tests.append(dict(field=field, WT_mean=wt.mean(), KO_mean=ko.mean(),
                          t=result.statistic, df=result.df, p=result.pvalue))
    frac.to_csv(OUT / "progenitor_fractions.csv", index=False)
    pd.DataFrame(tests).to_csv(OUT / "progenitor_Welch.csv", index=False)
    return frac, tests[0]["p"]


def save(fig, filename):
    fig.savefig(OUT / (filename + ".pdf"), bbox_inches="tight", pad_inches=.15)
    plt.close(fig)


def draw_scores(mature, lineage, fractions, p):
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4))
    for ax, data, field, title in zip(axes, [mature, lineage], ["region", "crypt"],
                                      ["Proximal (+) to distal (−)", "Crypt top (+) to base (−)"]):
        df = data.sort_values(field)
        lim = df[field].abs().max()
        im = ax.scatter(df.UMAP_1, df.UMAP_2, c=df[field], s=4.5, lw=0,
                        cmap="RdBu_r", vmin=-lim, vmax=lim)
        ax.set(xlabel="UMAP 1", ylabel="UMAP 2", title=title)
        fig.colorbar(im, ax=ax, fraction=.05, pad=.04)
    fig.tight_layout()
    save(fig, "Fig2G_indices")

    genotypes = ["WT", "KO"]
    colors = ["#00BFC4", "#F8766D"]
    fig, ax = plt.subplots(figsize=(3.8, 4.6))
    for j, (gt, color) in enumerate(zip(genotypes, colors), 1):
        group = fractions.loc[fractions.genotype == gt, "fraction"].to_numpy()
        ax.boxplot([group], positions=[j], widths=.46, patch_artist=True, showfliers=False,
                   boxprops=dict(facecolor=color, alpha=.5), medianprops=dict(color="#243A4C"))
        ax.scatter(j + np.linspace(-.09, .09, len(group)), group, c=color,
                   edgecolors="#243A4C", s=36, lw=.75, zorder=3)
    ax.set_xticks([1, 2], genotypes)
    ax.set(ylabel="Progenitors with standardized crypt depth > 0",
           title=f"Two-sided Welch P = {p:.4g}", ylim=(-.008, fractions.fraction.max() * 1.23))
    ax.yaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
    save(fig, "Fig2J_progenitors")

    rng = np.random.default_rng(2025)
    for data, field, order, label, title, name in [
        (mature, "region", MATURE, "state", "Proximal–distal index", "Fig2F_region"),
        (lineage, "crypt_z", ABSORPTIVE, "state", "Crypt depth (z-score)", "FigS2C_crypt"),
        (mature, "region", genotypes, "genotype", "Proximal–distal index", "FigS2D_region"),
    ]:
        fig, ax = plt.subplots(figsize=(max(4.3, len(order) * 1.1), 4.6))
        ax.axhline(0, lw=.7, color="#8398A3", zorder=0)
        for j, key in enumerate(order, 1):
            values = data.loc[data[label] == key, field]
            body = ax.violinplot([values], positions=[j], widths=.88, showextrema=False)["bodies"][0]
            body.set_facecolor(colors[j-1] if label == "genotype" else plt.cm.Set2((j-1) % 8))
            body.set_alpha(.74)
            ax.scatter(j + rng.uniform(-.16, .16, len(values)), values,
                       s=2.1, c="#1E3549", alpha=.27, linewidths=0)
        ax.set_xticks(np.arange(1, len(order)+1), [s.replace("Krt13+Clu+", "Krt13⁺Clu⁺") for s in order],
                      rotation=30 if label == "state" else 0, ha="right" if label == "state" else "center")
        ax.set_ylabel(title)
        if field == "crypt_z":
            ax.set_ylim(*data[field].quantile([.02, .98]))
        save(fig, name)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    meta, expression, genes = read_data()
    scores = rank_scores(expression, genes)
    programs = scores[["Stem", "TAC", "AP", "Mature"]]
    z = (programs - programs.mean()) / programs.std(ddof=1)
    meta["crypt"] = softmax(1.5 * z.to_numpy(), axis=1) @ np.arange(4) - 1.5
    meta["region_raw"] = (scores.proximal - scores.distal).to_numpy()
    mature = meta.state.isin(MATURE)
    lineage = meta.state.isin(ABSORPTIVE)
    fit = regional_midpoint(meta.loc[mature, "region_raw"])
    fit.to_csv(OUT / "regional_mixture.csv", index=False)
    meta.loc[mature, "region"] = meta.loc[mature, "region_raw"] - fit.iloc[0].midpoint
    crypt = meta.loc[lineage, "crypt"]
    meta.loc[lineage, "crypt_z"] = (crypt - crypt.mean()) / crypt.std(ddof=1)
    scores.index = meta.index
    meta.join(scores.add_prefix("score_")).to_csv(OUT / "cell_indices.csv")
    frac, p = test_progenitors(meta)
    with plt.rc_context({"font.size": 11, "pdf.fonttype": 42, "axes.spines.right": False,
                         "axes.spines.top": False}):
        draw_scores(meta.loc[mature], meta.loc[lineage], frac, p)


if __name__ == "__main__":
    main()
