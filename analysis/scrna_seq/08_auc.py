"""Replay 3F and S5 from the original loom export, preserving unmatched barcodes."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.stats import ttest_ind

DATA = Path("data/scrna_seq")
OUT = Path("results/scrna_seq")
STATES = ["Stem", "TAC", "AP", "Mid-MC", "WT-DMC", "KO-DMC", "Krt13+Clu+ D-MC",
          "WT-PMC", "KO-PMC", "Goblet + SP", "EEC"]


def waterfall(de):
    tails = pd.concat([de.nlargest(10, "ln_ratio"), de.nsmallest(10, "ln_ratio").iloc[::-1]])
    tails.to_csv(OUT / "Fig3F_regulons.csv")
    fig, ax = plt.subplots(figsize=(9.3, 4.3), layout="constrained")
    sm = plt.cm.ScalarMappable(norm=matplotlib.colors.Normalize(-325, 325), cmap="RdBu_r")
    ax.axhline(0, color="#455568", lw=.6)
    ax.bar(tails.index.str.replace("(+)", "", regex=False), tails.ln_ratio,
           color=sm.to_rgba(tails.signed_log10p))
    ax.set_ylabel("ln[(KO mean AUC + 0.01) / (WT mean AUC + 0.01)]", fontsize=9)
    ax.tick_params(axis="x", rotation=58, labelsize=9)
    ax.spines[["right", "top"]].set_visible(False)
    fig.colorbar(sm, ax=ax, shrink=.78, label="Signed −log₁₀(P)")
    fig.savefig(OUT / "Fig3F_AUC.pdf")
    plt.close(fig)


def heatmap(auc, meta, de):
    regs = de.nlargest(50, "avg_log2FC").index.append(de.nsmallest(50, "avg_log2FC").index)
    if not (de.loc[regs[:50], "avg_log2FC"].gt(0).all() and de.loc[regs[50:], "avg_log2FC"].lt(0).all()):
        raise ValueError("Expected 50 regulons in each direction for the original TF assay.")
    means = auc[regs].groupby([meta.state, meta.genotype]).mean().T
    means = means.loc[:, [(s, g) for s in STATES for g in ("WT", "KO") if (s, g) in means]]
    means.to_csv(OUT / "S5_group_means.csv")
    z = means.sub(means.mean(axis=1), axis=0).div(means.std(axis=1), axis=0).fillna(0)
    # Remove minor groups only after standardizing across all observed combinations.
    z = z.drop(columns=[("WT-DMC", "KO"), ("KO-DMC", "WT"), ("Krt13+Clu+ D-MC", "WT"),
                        ("KO-PMC", "WT"), ("WT-PMC", "KO")], errors="ignore")
    z = z.iloc[leaves_list(linkage(z, method="complete"))]
    z.to_csv(OUT / "S5_z.csv")
    fig, ax = plt.subplots(figsize=(8.3, 13.4), layout="constrained")
    bound = np.max(np.abs(z.values))
    im = ax.imshow(z, cmap="RdBu_r", aspect="auto", vmin=-bound, vmax=bound, interpolation="none")
    ax.set_yticks(range(len(z)), z.index.str.replace("(+)", "", regex=False), fontsize=7)
    ax.set_xticks(range(z.shape[1]), [f"{s} · {g}" for s, g in z.columns], ha="right", rotation=65, fontsize=8)
    ax.tick_params(length=0)
    fig.colorbar(im, ax=ax, shrink=.22, aspect=15, label="Mean AUC (row z-score)")
    fig.savefig(OUT / "FigS5_AUC.pdf")
    plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cells = pd.read_table(DATA / "iec_display.tsv", index_col="cell")
    all_auc = pd.read_csv(DATA / "regulon_auc.csv.gz", index_col="cell")
    if not cells.index.is_unique or not all_auc.index.is_unique:
        raise ValueError("Cell identifiers must be unique.")
    cells.loc[~cells.index.isin(all_auc.index), ["orig.ident", "state"]].to_csv(OUT / "unmatched_iec.csv")
    meta = cells.loc[cells.index.isin(all_auc.index)]
    auc = all_auc.loc[meta.index]
    if auc.shape != (5927, 167) or meta.genotype.value_counts().to_dict() != {"WT": 2587, "KO": 3340}:
        raise ValueError("Original loom and IEC annotation overlap changed.")
    if not np.isfinite(auc).all().all() or not ((auc >= 0) & (auc <= 1)).all().all():
        raise ValueError("AUC outside [0, 1].")
    ko, wt = auc.loc[meta.genotype == "KO"], auc.loc[meta.genotype == "WT"]
    de = pd.DataFrame({"KO": ko.mean(), "WT": wt.mean()})
    de["p"] = ttest_ind(ko, wt, equal_var=False).pvalue
    de["ln_ratio"] = np.log((de.KO + .01) / (de.WT + .01))
    with np.errstate(divide="ignore"):
        de["signed_log10p"] = np.sign(de.ln_ratio) * np.minimum(325, -np.log10(de.p))

    def seurat_mean(x):
        return np.log2((np.expm1(x).sum() + 1) / len(x))

    de["avg_log2FC"] = seurat_mean(ko) - seurat_mean(wt)
    de.to_csv(OUT / "AUC_comparisons.csv", index_label="regulon")
    waterfall(de)
    heatmap(auc, meta, de)
    print(f"{len(meta)} IECs matched, {len(cells)-len(meta)} excluded from AUC analysis only.")


if __name__ == "__main__":
    main()
