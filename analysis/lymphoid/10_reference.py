"""S15. Annotate the Scanpy reference and render Supplementary Figure S12."""

import argparse
import subprocess
import tempfile
import textwrap
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread

INPUT = Path("data/lymphoid")
OUT = Path("results/lymphoid/abundance")
SAMPLES = {"Chen_281", "Chen_282", "Chen_283", "Chen_292", "Chen_295", "Chen_296"}
# Manual labels refer to the original 28 Leiden clusters at resolution 0.8.
LABELS = {
    "0": "Fibroblasts",
    "1": "ILCs",
    "2": "NK receptor-high T cells",
    "3": "CD4 T cells",
    "4": "CD8 T cells",
    "5": "IEC",
    "6": "IEC",
    "7": "IEC",
    "8": "IEC",
    "9": "IEC",
    "10": "Mast cells",
    "11": "IEC",
    "12": "Macrophages",
    "13": "Cycling B cells",
    "14": "Erythrocytes",
    "15": "IEC",
    "16": "Plasmacytoid dendritic cells",
    "17": "CD8 T cells",
    "18": "Plasma cells",
    "19": "IEC",
    "20": "IEC",
    "21": "IEC",
    "22": "B cells",
    "23": "Fibroblasts",
    "24": "Endothelial cells",
    "25": "IEC",
    "26": "Myofibroblasts",
    "27": "IEC",
}
TYPES = [
    "IEC",
    "ILCs",
    "CD4 T cells",
    "CD8 T cells",
    "NK receptor-high T cells",
    "Cycling B cells",
    "B cells",
    "Plasma cells",
    "Plasmacytoid dendritic cells",
    "Macrophages",
    "Mast cells",
    "Fibroblasts",
    "Myofibroblasts",
    "Endothelial cells",
    "Erythrocytes",
]
PANELS = {
    "IEC": [
        "Epcam",
        "Krt8",
        "Krt18",
        "Krt19",
        "Cdh17",
        "Lypd8",
        "Lgals4",
        "Muc2",
        "Agr2",
        "Spink4",
        "Chga",
        "Dclk1",
        "Lgr5",
        "Reg3b",
        "Alpi",
        "Apoa1",
    ],
    "ILCs": ["Il7r", "Rora", "Cxcr6", "Gata3", "Tox", "Areg"],
    "CD4 T cells": ["Cd3d", "Cd3e", "Trac", "Cd4", "Il7r", "Icos", "Cd28", "Tcf7"],
    "CD8 T cells": ["Cd3d", "Cd3e", "Trac", "Cd8a", "Cd8b1", "Ccl5", "Nkg7", "Gzma", "Gzmb", "Ctsw"],
    "NK receptor-high T cells": [
        "Cd3d",
        "Cd3e",
        "Trac",
        "Nkg7",
        "Klrd1",
        "Klrk1",
        "Cd160",
        "Ccl5",
        "Gzma",
        "Gzmb",
        "Prf1",
    ],
    "B cells": ["Ms4a1", "Cd79a", "Cd79b", "Bank1", "Cd74"],
    "Cycling B cells": ["Ptprc", "Cd79a", "Cd79b", "Ms4a1", "Bank1", "Mki67", "Top2a", "Stmn1", "Tubb5"],
    "Plasma cells": ["Jchain", "Mzb1", "Xbp1", "Sdc1", "Ighg1", "Igha", "Igkc"],
    "Plasmacytoid dendritic cells": ["Siglech", "Irf8", "Pld4", "Tcf4", "Bst2", "Ccr9"],
    "Macrophages": [
        "Adgre1",
        "C1qa",
        "C1qb",
        "C1qc",
        "Lyz2",
        "Aif1",
        "Mpeg1",
        "Tyrobp",
        "Ctss",
        "H2-Ab1",
    ],
    "Neutrophils": ["S100a8", "S100a9", "Lcn2", "Mpo", "Elane"],
    "Mast cells": ["Kit", "Cpa3", "Tpsb2", "Ms4a2", "Fcer1a", "Mcpt1", "Mcpt2"],
    "Fibroblasts": ["Col1a1", "Col1a2", "Col3a1", "Dcn", "Lum", "Pdgfra", "Postn"],
    "Myofibroblasts": ["Acta2", "Tagln", "Myh11", "Rgs5"],
    "Endothelial cells": ["Pecam1", "Kdr", "Cdh5", "Vwf", "Eng", "Emcn"],
    "Erythrocytes": ["Hbb-bs", "Hbb-bt", "Hba-a1", "Hba-a2", "Alas2"],
}
# The displayed S12 marker subsets differ from the panels used to review clusters.
ORIGINAL_SIZES = [
    196,
    179,
    287,
    356,
    850,
    106,
    435,
    530,
    358,
    547,
    87,
    549,
    338,
    14,
    14,
    119,
    28,
    708,
    197,
    240,
    269,
    337,
    525,
    264,
    25,
    83,
    59,
    11,
]
DISPLAY = {
    "B": (
        "Identity and T-cell programs",
        "Epcam Krt8 Il7r Rora Cd3d Trac Cd4 Foxp3 Ctla4 Ikzf2 Il2ra Cd8a Cd8b1 Nkg7 Klrd1 Ccl5",
    ),
    "C": (
        "B-cell and myeloid programs",
        "Ms4a1 Cd79a Mki67 Top2a Aicda Bcl6 Rgs13 Gcsam Jchain Mzb1 Siglech Bst2 Lyz2 C1qa Kit Cpa3",
    ),
    "D": (
        "Stromal and additional lineage markers",
        "Col1a1 Col1a2 Dcn Pdgfra Acta2 Tagln Myh11 Pecam1 Cdh5 Kdr Hba-a1 Hbb-bs",
    ),
}


def load_h5ad(path):
    """Read the raw matrix from the original SeuratDisk export, including old categories."""
    import anndata as ad
    import h5py

    a = ad.read_h5ad(path)
    if "counts" in a.layers:
        counts, var = a.layers["counts"], a.var
    elif a.raw is not None:
        counts, var = a.raw.X, a.raw.var
    else:
        counts, var = a.X, a.var
    names = var.index.astype(str)
    if names.str.fullmatch(r"\d+").all():
        for col in ("_index", "features"):
            if col in var:
                names = pd.Index(var[col].astype(str))
                break
    batch = a.obs["orig.ident"]
    with h5py.File(path) as f:
        old = f.get("obs/__categories/orig.ident")
        if old is not None and pd.api.types.is_integer_dtype(batch):
            batch = pd.Categorical.from_codes(batch.to_numpy(), categories=old.asstr()[:])
    obs = pd.DataFrame({"sample_id": batch}, index=a.obs_names)
    return ad.AnnData(counts, obs=obs, var=pd.DataFrame(index=pd.Index(names, name="gene")))


def load_geo(path):
    """Read raw RNA counts from the companion Seurat release when the H5AD is unavailable."""
    import anndata as ad

    OUT.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=OUT) as tmp:
        subprocess.run(
            ["Rscript", str(Path(__file__).with_name("10_export_geo.R")), str(path), tmp], check=True
        )
        d = Path(tmp)
        counts = mmread(d / "genes_by_cells.mtx").T.tocsr().astype(np.float64)
        cells = pd.read_csv(d / "cells.csv", index_col="cell_id")
        names = pd.Index((d / "genes.txt").read_text().splitlines(), name="gene")
    return ad.AnnData(counts, obs=cells, var=pd.DataFrame(index=names))


def load_counts():
    h5ad = INPUT / "Chen_ScRNA_mm_Colon.h5ad"
    rdata = INPUT / "GSE245188_Chen_ScRNA_mm_Colon.RData"
    gz = rdata.with_suffix(".RData.gz")
    if h5ad.exists():
        a = load_h5ad(h5ad)
    elif gz.exists() or rdata.exists():
        a = load_geo(gz if gz.exists() else rdata)
    else:
        raise FileNotFoundError(f"Supply {h5ad} or {gz}. See ABUNDANCE.md.")
    a.var_names_make_unique()
    a.obs["sample_id"] = a.obs.sample_id.astype("category")
    x = a.X.data if sparse.issparse(a.X) else a.X
    if not np.isfinite(x).all() or (x < 0).any() or not np.equal(x, np.rint(x)).all():
        raise ValueError("S15 requires raw non-negative integer counts")
    if a.shape != (10795, 23930) or not a.obs_names.is_unique or set(a.obs.sample_id) != SAMPLES:
        raise ValueError("Expected the six-sample, 10,795-cell × 23,930-gene Chen reference")
    return a


def annotate(raw):
    import scanpy as sc

    # Use the full count matrix for QC and model input. Normalize a separate copy only.
    raw.var["mt"] = raw.var_names.str.upper().str.startswith("MT-")
    if not raw.var.mt.any():
        raise ValueError("Expected mouse gene symbols, including mitochondrial genes")
    sc.pp.calculate_qc_metrics(raw, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    keep = raw.obs.n_genes_by_counts.between(500, 10000, inclusive="neither") & (
        raw.obs.pct_counts_mt < 20
    )
    raw = raw[keep].copy()
    if raw.n_obs != 7711:
        raise ValueError(f"Retained {raw.n_obs} cells, expected 7,711. Verify RNA count source.")
    a = raw.copy()
    sc.pp.filter_genes(a, min_cells=3)
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, flavor="seurat", n_top_genes=3000, batch_key="sample_id")
    h = a[:, a.var.highly_variable].copy()
    sc.pp.scale(h, zero_center=False, max_value=10)
    sc.tl.pca(h, svd_solver="arpack", zero_center=True, random_state=0)
    sc.pp.neighbors(h, n_neighbors=15, n_pcs=30, random_state=0)
    sc.tl.umap(h, min_dist=0.4, random_state=0)
    sc.tl.leiden(
        h,
        resolution=0.8,
        key_added="cluster",
        random_state=0,
        flavor="igraph",
        n_iterations=2,
        directed=False,
    )
    a.obs["cluster"] = h.obs.cluster
    a.obsm["X_umap"] = h.obsm["X_umap"].copy()
    sc.tl.rank_genes_groups(a, groupby="cluster", method="wilcoxon", n_genes=100, use_raw=False)
    sc.get.rank_genes_groups_df(a, group=None).to_csv(OUT / "cluster_markers.csv", index=False)
    for name, genes in PANELS.items():
        markers = [g for g in genes if g in a.var_names]
        if markers:
            sc.tl.score_genes(a, gene_list=markers, score_name="score_" + name, use_raw=False)
    scores = a.obs.filter(regex="^score_").groupby(a.obs.cluster, observed=True).mean()
    sizes = a.obs.cluster.value_counts()
    scores.insert(0, "n_cells", sizes)
    scores.to_csv(OUT / "cluster_scores.csv")

    # Numeric Leiden IDs can change across igraph versions. Never silently transfer
    # the historical IDs to a partition with a different cluster-size signature.
    review = INPUT / "cluster_labels.csv"
    if review.exists():
        table = pd.read_csv(review, dtype=str).set_index("cluster", verify_integrity=True)
        labels = table.cell_type.to_dict()
    elif sizes.to_dict() == {str(i): n for i, n in enumerate(ORIGINAL_SIZES)}:
        labels = LABELS
    else:
        raise ValueError(
            "Leiden clusters changed. Review cluster_markers.csv and "
            "cluster_scores.csv, then supply data/lymphoid/cluster_labels.csv."
        )
    if set(labels) != set(sizes.index) or set(labels.values()) != set(TYPES):
        raise ValueError("Each observed cluster needs one reviewed label from the 15 cell types")
    a.obs["cell_type"] = pd.Categorical(
        a.obs.cluster.astype(str).map(labels), categories=TYPES, ordered=True
    )
    raw.obs["cell_type"] = a.obs.cell_type
    raw.obs["cluster"] = a.obs.cluster
    raw.obsm["X_umap"] = a.obsm["X_umap"].copy()
    raw.obs.cell_type.value_counts(sort=False).rename("n_cells").to_csv(OUT / "cell_counts.csv")
    raw.write_h5ad(OUT / "reference_counts.h5ad")
    return a


def draw_s12(xy, labels, expression):
    """Plot only non-IECs in A. Include all 15 cell types in the dot plots."""
    colors = [
        "#d95f02",
        "#009e73",
        "#cc79a7",
        "#e69f00",
        "#56b4e9",
        "#35218a",
        "#912358",
        "#45ab98",
        "#9e9d2d",
        "#b3409a",
        "#721403",
        "#6399d0",
        "#087833",
        "#e6cf6e",
    ]
    fig, ax = plt.subplots(figsize=(8, 5.5))
    for label, color in zip(TYPES[1:], colors):
        mask = labels == label
        ax.scatter(*xy[mask].T, c=color, s=2, linewidths=0, label=f"{label} (n = {mask.sum():,})")
    ax.set(
        xlabel="UMAP 1",
        ylabel="UMAP 2",
        xticks=[],
        yticks=[],
        title=f"Non-IECs in the full reference ({(labels != 'IEC').sum():,} cells)",
    )
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.09),
        ncol=2,
        fontsize=9,
        markerscale=4,
        frameon=False,
        handletextpad=0.2,
    )
    fig.savefig(OUT / "Figure_S12A.pdf", bbox_inches="tight")
    plt.close(fig)

    means = expression.groupby(labels, observed=True).mean().loc[TYPES]
    pct = expression.gt(0).groupby(labels, observed=True).mean().loc[TYPES] * 100
    scaled = ((means - means.min()) / (means.max() - means.min()).replace(0, np.nan)).fillna(0)
    for table, name in [(means, "mean_log_expression"), (pct, "percent_expressing"), (scaled, "scaled")]:
        table.rename_axis("cell_type").to_csv(OUT / f"S12_{name}.csv")
    for letter, (title, markers) in DISPLAY.items():
        genes = markers.split()
        y, x = np.indices((len(TYPES), len(genes)))
        fig, ax = plt.subplots(figsize=(8.6, 7.4))
        for i in range(0, len(TYPES), 2):
            ax.axhspan(i - 0.5, i + 0.5, color="#eff1f3", zorder=0)
        dots = ax.scatter(
            x.ravel(),
            y.ravel(),
            c=scaled[genes].to_numpy().ravel(),
            s=pct[genes].to_numpy().ravel() * 1.45,
            cmap="viridis",
            vmin=0,
            vmax=1,
            linewidths=0,
        )
        ax.set(xlim=(-0.5, len(genes) - 0.5), ylim=(len(TYPES) - 0.5, -0.5), title=title)
        ax.set_xticks(range(len(genes)), genes, rotation=90, fontstyle="italic")
        ax.set_yticks(range(len(TYPES)), [textwrap.fill(t, 20) for t in TYPES])
        ax.tick_params(length=0, pad=6)
        ax.spines[:].set_visible(False)
        fig.subplots_adjust(left=0.28, bottom=0.23)
        bar = fig.colorbar(dots, cax=fig.add_axes([0.28, 0.095, 0.21, 0.014]), orientation="horizontal")
        bar.set_label("Relative mean expression")
        levels = [25, 50, 75, 100]
        handles = [ax.scatter([], [], s=1.45 * k, color=".35", linewidths=0) for k in levels]
        fig.legend(
            handles,
            [str(k) for k in levels],
            title="Cells expressing (%)",
            ncol=4,
            frameon=False,
            columnspacing=0.6,
            handletextpad=0.2,
            loc="lower right",
            bbox_to_anchor=(0.94, 0.038),
        )
        fig.savefig(OUT / f"Figure_S12{letter}.pdf", bbox_inches="tight")
        plt.close(fig)


def from_checkpoint(path):
    """Recover S12 from the original log-normalized Scanpy checkpoint."""
    import anndata as ad

    a = ad.read_h5ad(path)
    a.obs.rename(
        columns={
            "orig.ident": "sample_id",
            "cell_type_reannotated": "cell_type",
            "leiden_0.8": "cluster",
        },
        inplace=True,
    )
    a.obs["cell_type"] = pd.Categorical(a.obs.cell_type, categories=TYPES, ordered=True)
    expected = pd.Series(ORIGINAL_SIZES).groupby([LABELS[str(i)] for i in range(len(LABELS))]).sum()
    if (
        a.shape != (7711, 22495)
        or set(a.obs.sample_id) != SAMPLES
        or a.obs.cell_type.value_counts().to_dict() != expected.to_dict()
        or a.obsm["X_umap"].shape != (7711, 2)
        or "log1p" not in a.uns
    ):
        raise ValueError("Expected the annotated, log-normalized full Scanpy checkpoint from S15")
    return a


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--scanpy-checkpoint", type=Path, help="Render S12 only from a saved Scanpy analysis"
    )
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    a = from_checkpoint(args.scanpy_checkpoint) if args.scanpy_checkpoint else annotate(load_counts())
    genes = [g for _, markers in DISPLAY.values() for g in markers.split()]
    missing = set(genes) - set(a.var_names)
    if missing:
        raise ValueError(f"Missing S12 marker symbols: {sorted(missing)}")
    a.obs[["sample_id", "cluster", "cell_type"]].assign(
        UMAP1=a.obsm["X_umap"][:, 0], UMAP2=a.obsm["X_umap"][:, 1]
    ).to_csv(OUT / "reference_coordinates.csv")
    draw_s12(a.obsm["X_umap"], a.obs.cell_type, a[:, genes].to_df())


if __name__ == "__main__":
    main()
