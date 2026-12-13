"""Estimate 15 cell-type signatures and infer Visium spot abundances (S15)."""

import argparse
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import sparse

OUT = Path("results/lymphoid/abundance")
# Preserve the original sample concatenation order and map directory names to mouse IDs.
LIBRARIES = [
    "KO_711",
    "KO1_709",
    "KO2_692",
    "KO2_697",
    "KO3_679",
    "KO3_685",
    "KO4_684",
    "WT_686",
    "WT1_693",
    "WT1_698",
    "WT2_678",
    "WT2_699",
    "WT3_696",
    "WT3_713",
    "WT4_700",
]
MEANS = "means_cell_abundance_w_sf"


def mouse_id(sample):
    return re.sub(r"^(WT|KO)\d*_", r"\1_", sample)


def spatial_files(root):
    manifest = pd.read_csv("metadata/visium.tsv", sep="\t")
    if sorted(manifest.sample_id) != sorted(map(mouse_id, LIBRARIES)):
        raise ValueError("The spatial roster differs from the S15 cohort")
    files = {}
    for sample in LIBRARIES:
        paths = [
            root / name / sub / "filtered_feature_bc_matrix.h5"
            for name in sorted({sample, mouse_id(sample)})
            for sub in ("outs", "")
        ]
        found = [p for p in paths if p.is_file()]
        if len(found) != 1:
            raise ValueError(f"Expected one H5 count file for {sample}. Checked {paths}")
        files[sample] = found[0]
    return files


def check_counts(a):
    x = a.X.data if sparse.issparse(a.X) else a.X
    if (
        not a.obs_names.is_unique
        or not a.var_names.is_unique
        or not np.isfinite(x).all()
        or (x < 0).any()
        or not np.equal(x, np.rint(x)).all()
    ):
        raise ValueError("Expected unique axes and finite, nonnegative, integer UMI counts")


def fit(model, data, batch_size, epochs, accelerator):
    for n in epochs:
        model.train(
            max_epochs=n, batch_size=batch_size, train_size=1, accelerator=accelerator, device="auto"
        )
    return model.export_posterior(
        data,
        sample_kwargs={
            "num_samples": 1000,
            "batch_size": batch_size,
            "accelerator": accelerator,
            "device": "auto",
        },
    )


def factor_matrix(block, index, names, prefix):
    """Check labeled posterior columns before using any factor. Preserve model order."""
    if isinstance(block, pd.DataFrame):
        block = block.copy()
        block.columns = [re.sub(prefix, "", str(c)) for c in block.columns]
        if (
            not block.index.equals(index)
            or block.columns.has_duplicates
            or set(block.columns) != set(names)
        ):
            raise ValueError("Inconsistent posterior labels or indexing")
        return block[names]
    return pd.DataFrame(block, index=index, columns=names)


def extract_signatures(ref):
    factors = list(ref.uns["mod"]["factor_names"])
    key = "means_per_cluster_mu_fg"
    if key in ref.varm:
        block = ref.varm[key]
    else:
        block = ref.var[[f"{key}_{name}" for name in factors]]
    return factor_matrix(block, ref.var_names, factors, r"^means_?per_cluster_mu_fg_")


def signatures(accelerator):
    import anndata as ad
    from cell2location.models import RegressionModel
    from cell2location.utils.filtering import filter_genes

    ref = ad.read_h5ad(OUT / "reference_counts.h5ad")
    check_counts(ref)
    keep = filter_genes(ref, cell_count_cutoff=5, cell_percentage_cutoff2=0.03, nonz_mean_cutoff=1.12)
    plt.close("all")
    ref = ref[:, keep].copy()
    if ref.shape != (7711, 14632) or ref.obs.cell_type.nunique() != 15:
        raise ValueError(f"Unexpected signature matrix {ref.shape} or cell-type count. Verify S15.")
    RegressionModel.setup_anndata(adata=ref, labels_key="cell_type", batch_key="sample_id")
    reg = RegressionModel(ref)
    ref = fit(reg, ref, 2500, [500], accelerator)
    frame = extract_signatures(ref)
    frame.to_csv(OUT / "reference_signatures.csv")
    return frame


def map_abundance(files, signature, accelerator):
    import anndata as ad
    import scanpy as sc
    from cell2location.models import Cell2location

    counts = pd.read_csv("metadata/lymphoid_tissue_counts.tsv", sep="\t").set_index("sample_id")
    slides = []
    for sample, path in files.items():
        # Raw Space Ranger counts, before the Seurat protein-coding/ribosomal filters.
        a = sc.read_10x_h5(path)
        a.var_names_make_unique()
        if a.n_obs != counts.loc[mouse_id(sample), "n_tissue_spots"]:
            raise ValueError(f"Unexpected tissue spot count for {sample}")
        a.obs["barcode"] = a.obs_names
        a.obs["sample_id"] = sample
        a.obs_names = [f"{sample}_{b}" for b in a.obs_names]
        slides.append(a)
    vis = ad.concat(slides, join="outer", merge="same", fill_value=0)
    vis.obs["sample_id"] = vis.obs.sample_id.astype("category")
    check_counts(vis)
    keep = ~vis.var_names.str.upper().str.startswith("MT-") & vis.var_names.isin(signature.index)
    vis = vis[:, keep].copy()
    if vis.shape != (27638, 13763):
        raise ValueError(f"Observed {vis.shape}, expected 27,638 spots and 13,763 shared genes")
    signature = signature.loc[vis.var_names]
    if (
        signature.shape[1] != 15
        or signature.index.has_duplicates
        or "B cells" not in signature
        or not np.isfinite(signature.to_numpy()).all()
        or (signature < 0).any().any()
    ):
        raise ValueError("Expected 15 nonnegative expression signatures aligned by gene symbol")
    signature.to_csv(OUT / "spatial_signatures.csv")
    Cell2location.setup_anndata(adata=vis, batch_key="sample_id")
    model = Cell2location(vis, cell_state_df=signature, N_cells_per_location=30, detection_alpha=20)
    # The original notebook executed both calls on the same fitted object.
    vis = fit(model, vis, 4096, [30000, 40000], accelerator)
    factors = list(vis.uns["mod"]["factor_names"])
    means = factor_matrix(vis.obsm[MEANS], vis.obs_names, factors, r"^means_?cell_abundance_w_sf_")
    if not np.isfinite(means.to_numpy()).all() or (means < 0).any().any():
        raise ValueError("Invalid posterior mean abundance")
    means.to_csv(OUT / f"{MEANS}.csv", index_label="spot_id")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spatial-root", type=Path, default=Path("data/spatial"))
    parser.add_argument("--accelerator", choices=["auto", "cpu", "gpu"], default="auto")
    parser.add_argument(
        "--signatures", type=Path, help="Resume from a signature CSV or reference model H5AD"
    )
    args = parser.parse_args()
    files = spatial_files(args.spatial_root)
    OUT.mkdir(parents=True, exist_ok=True)
    import scvi

    scvi.settings.seed = 0
    if not args.signatures:
        frame = signatures(args.accelerator)
    elif args.signatures.suffix == ".h5ad":
        import anndata as ad

        frame = extract_signatures(ad.read_h5ad(args.signatures))
    else:
        frame = pd.read_csv(args.signatures, index_col=0)
    map_abundance(files, frame, args.accelerator)


if __name__ == "__main__":
    main()
