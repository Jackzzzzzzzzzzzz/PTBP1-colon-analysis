"""Figure 7G. Compare posterior mean B-cell abundance in DZ-like spots by mouse."""

import argparse
import re
from itertools import combinations
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT = Path("results/lymphoid/abundance")
KEY = "means_cell_abundance_w_sf"
MOUSE_KEYS = ["genotype", "sample_id"]
# Numbers of DZ-bearing foci in the submitted C022 mouse table, for audit only.
EXPECTED = {
    "WT_686": 1,
    "WT_693": 3,
    "WT_698": 2,
    "WT_678": 1,
    "WT_699": 1,
    "WT_696": 1,
    "WT_713": 2,
    "WT_700": 1,
    "KO_709": 5,
    "KO_692": 1,
    "KO_697": 3,
    "KO_679": 2,
    "KO_685": 1,
    "KO_711": 1,
}


def mouse_id(value):
    match = re.fullmatch(r"(WT|KO)\d*_(\d+)", str(value).strip().upper())
    if not match:
        raise ValueError(f"Cannot determine genotype and mouse number in {value!r}")
    return "_".join(match.groups())


def barcode(value):
    matches = re.findall(r"([ACGT]{16}-\d+)", str(value).upper())
    if len(matches) != 1:
        raise ValueError(f"Expected exactly one 10x barcode in {value!r}")
    return matches[0]


def read_posterior(path):
    """Support both the checkpoint CSV and the cell2location AnnData export."""
    if path.suffix == ".h5ad":
        import anndata as ad

        a = ad.read_h5ad(path, backed="r")
        try:
            block = a.obsm[KEY]
            if isinstance(block, pd.DataFrame):
                matrix = block.copy()
            else:
                matrix = pd.DataFrame(block, index=a.obs_names, columns=a.uns["mod"]["factor_names"])
        finally:
            a.file.close()
    else:
        matrix = pd.read_csv(path, index_col=0)
    cols = [c for c in matrix if re.fullmatch(r"(?:means_?cell_abundance_w_sf_)?B cells", c)]
    if len(cols) != 1:
        raise ValueError("Expected the B cells posterior mean, distinct from Cycling B cells")
    out = pd.DataFrame({"value": matrix[cols[0]].to_numpy(float)})
    out["sample_id"] = [mouse_id(x.rsplit("_", 1)[0]) for x in matrix.index]
    out["barcode"] = [barcode(x) for x in matrix.index]
    if not np.isfinite(out.value).all() or (out.value < 0).any():
        raise ValueError("Invalid posterior mean abundance")
    return out


def summarize(compartments, posterior):
    labels = pd.read_csv(compartments, dtype=str)
    if "c022_substructure" in labels and "compartment" not in labels:
        labels = labels.rename(
            columns={"c022_substructure": "compartment", "lymphoid_focus_id": "focus_id"}
        )
        labels["barcode"] = labels.spot
    dz = labels.loc[labels.compartment.eq("DZ-like"), MOUSE_KEYS + ["focus_id", "barcode"]].copy()
    if len(dz) != 121 or dz.isna().any().any():
        raise ValueError("Expected the 121 DZ-like spots in the reviewed C022 partition")
    dz["sample_id"] = dz.sample_id.map(mouse_id)
    dz["barcode"] = dz.barcode.map(barcode)
    spots = dz.merge(
        read_posterior(posterior), on=["sample_id", "barcode"], how="left", validate="one_to_one"
    )
    if spots.value.isna().any():
        raise ValueError(f"{spots.value.isna().sum()} DZ-like spots lack posterior estimates")
    # Foci contribute equally to each mouse, regardless of how many spots they contain.
    foci = spots.groupby(MOUSE_KEYS + ["focus_id"], as_index=False).agg(
        n_spots=("value", "size"), value=("value", "mean")
    )
    mice = foci.groupby(MOUSE_KEYS, as_index=False).agg(
        n_foci=("value", "size"), value=("value", "mean")
    )
    return spots, foci, mice


def exact_test(wt, ko):
    values = np.concatenate([wt, ko]).astype(float)
    diff = np.mean(ko) - np.mean(wt)
    if np.max(np.abs(values)) > 0:
        values /= np.max(np.abs(values))
    values -= values.mean()
    observed = values[len(wt) :].mean() - values[: len(wt)].mean()
    threshold = abs(observed) - 100 * np.finfo(float).eps * max(abs(observed), abs(values).max())
    n_extreme = n_total = 0
    for labels in combinations(range(len(values)), len(ko)):
        subtotal = values[list(labels)].sum()
        delta = subtotal / len(ko) - (values.sum() - subtotal) / len(wt)
        n_extreme += int(abs(delta) >= threshold)
        n_total += 1
    return {
        "wt_n": len(wt),
        "ko_n": len(ko),
        "wt_mean": np.mean(wt),
        "ko_mean": np.mean(ko),
        "ko_minus_wt": diff,
        "extreme": n_extreme,
        "permutations": n_total,
        "p_two_sided": n_extreme / n_total,
    }


def plot(mice, spots, result, out):
    rng = np.random.default_rng(42)
    fig, ax = plt.subplots(figsize=(3.8, 4.2))
    for x, (group, color) in enumerate([("WT", "#1D9D99"), ("KO", "#E4715C")]):
        rows = mice[mice.genotype == group].sort_values("sample_id")
        if spots is not None:
            v = spots.loc[spots.genotype.eq(group), "value"].to_numpy()
            if np.ptp(v) > 0:
                poly = ax.violinplot(v, positions=[x], widths=0.72, showextrema=False)["bodies"][0]
                poly.set_facecolor(color)
                poly.set_edgecolor(color)
                for path in poly.get_paths():
                    path.vertices[:, 0] = np.minimum(path.vertices[:, 0], x)
            ax.scatter(x + rng.uniform(0.02, 0.29, len(v)), v, color=color, alpha=0.36, s=8)
        for j, value in enumerate(rows.value):
            marker = ["o", "s", "^", "v", "D", "P", "X", "<"][j]
            ax.scatter(
                x + 0.035 * (j - (len(rows) - 1) / 2),
                value,
                s=68,
                marker=marker,
                color=color,
                edgecolor="black",
                linewidth=0.75,
                zorder=3,
            )
    ax.set(
        xticks=[0, 1],
        xticklabels=[f"WT (n={result['wt_n']})", f"KO (n={result['ko_n']})"],
        xlim=(-0.52, 1.52),
        ylim=(0, None),
        ylabel="Inferred B cells per spot",
        title=f"DZ-like compartments\nTwo-sided permutation p = {result['p_two_sided']:.4f}",
    )
    ax.spines[["right", "top"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(out / "Figure_7G.pdf")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group()
    inputs.add_argument("--posterior", type=Path, default=OUT / f"{KEY}.csv")
    inputs.add_argument("--mouse-table", type=Path, help="Use archived C022 mouse means only")
    parser.add_argument("--compartments", type=Path, default=Path("results/lymphoid/compartments.csv"))
    args = parser.parse_args()
    if args.mouse_table:
        out = OUT / "mouse_only"
        archive = pd.read_csv(args.mouse_table)
        keep = (
            (archive.category == "DZ-like")
            & (archive.cell_type == "B cells")
            & (archive.basis == "absolute_mean")
        )
        mice = archive.loc[keep, MOUSE_KEYS + ["n_foci", "value"]].copy()
        mice["sample_id"] = mice.sample_id.map(mouse_id)
        spots = None
    else:
        out = OUT
        spots, foci, mice = summarize(args.compartments, args.posterior)
    if mice.sample_id.duplicated().any() or not mice.sample_id.str[:2].eq(mice.genotype).all():
        raise ValueError("Inconsistent genotype or duplicate mouse in DZ-like comparison")
    if dict(zip(mice.sample_id, mice.n_foci)) != EXPECTED:
        raise ValueError(
            "DZ-like focus coverage differs from the submitted mouse table. Check C022 labels."
        )
    if not np.isfinite(mice.value).all() or (mice.value < 0).any():
        raise ValueError("Invalid mouse-level abundance")
    result = exact_test(*(mice.loc[mice.genotype.eq(g), "value"].to_numpy() for g in ["WT", "KO"]))
    out.mkdir(parents=True, exist_ok=True)
    if spots is not None:
        spots.to_csv(out / "dz_spots.csv", index=False)
        foci.to_csv(out / "dz_foci.csv", index=False)
    mice.to_csv(out / "dz_mice.csv", index=False)
    pd.DataFrame([result]).to_csv(out / "dz_permutation.csv", index=False)
    plot(mice, spots, result, out)
    print(pd.DataFrame([result]).to_string(index=False))


if __name__ == "__main__":
    main()
