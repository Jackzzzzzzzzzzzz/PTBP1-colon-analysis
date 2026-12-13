"""Independently recover Figure 3A and audit Tables S1 and S2 from the archived SCT assay.

Run with python analysis/scrna_seq/07_audit.py from the project root.
The SCT input is the sparse genes-by-cells log1p data slot of the IEC object.
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import StrMethodFormatter
import numpy as np
import openpyxl
import pandas as pd
from scipy.sparse import load_npz
from scipy.stats import mannwhitneyu

DATA = Path("data/scrna_seq")
OUT = Path("results/scrna_seq/audit")
PANEL = {
    "Stem": "Stem", "TAC": "TAC", "AP": "AP", "P_MC": "P-MC", "Mid_MC": "Mid-MC",
    "D_MC": "D-MC", "Krt13_Clu_state": "Krt13⁺Clu⁺ D-MC vs. WT-DMC*", "Goblet_SP": "Goblet + SP",
}
INJURY = ("Krt13_Clu_state", "Krt13_Clu", "Krt13_Clu_WT_dominant")


def inputs():
    genes = pd.Index((DATA / "iec_sct_genes.txt").read_text().splitlines(), name="gene")
    cells = pd.Index((DATA / "iec_sct_cells.txt").read_text().splitlines())
    meta = pd.read_csv(DATA / "iec_display.tsv", sep="\t", index_col="cell")
    matrix = load_npz(DATA / "iec_sct.npz").tocsc()
    if not (genes.is_unique and cells.is_unique and meta.index.is_unique and
            matrix.shape == (len(genes), len(cells)) and set(cells) == set(meta.index)):
        raise ValueError("Mismatch between SCT matrix, feature names, barcodes and cell metadata.")
    meta = meta.loc[cells]
    if set(meta.genotype) != {"KO", "WT"} or meta.state.isna().any():
        raise ValueError("Expected WT/KO genotypes and epithelial state annotations.")
    # Recover the integer corrected counts to avoid numerical noise in ties.
    matrix.eliminate_zeros()
    for i in range(0, matrix.nnz, 1_000_000):
        x = matrix.data[i:i + 1_000_000]
        raw = np.expm1(x.astype(float))
        if not (np.all(np.isfinite(raw)) and np.all(raw > 0) and
                np.allclose(raw, np.rint(raw), rtol=1e-6, atol=1e-7)):
            raise ValueError("Expected log1p-transformed corrected SCT counts.")
        x[:] = np.rint(raw)
    matrix.data = matrix.data.astype(np.int32)
    return matrix, genes, meta


def reference():
    wb = openpyxl.load_workbook("data/Supplement_Tables.xlsx", read_only=True, data_only=True)
    rows = wb["S2 Pooled IEC DEGs"].iter_rows(min_row=5, values_only=True)
    columns = next(rows)
    s2 = pd.DataFrame(rows, columns=columns).dropna(subset=["Gene symbol"]).set_index("Gene symbol")
    if not s2.index.is_unique:
        raise ValueError("Repeated S2 gene symbol.")
    expected = {"IEC": (int((s2.avg_log2FC > 0).sum()), int((s2.avg_log2FC < 0).sum()), "S2")}
    labels = {"Stem": "Stem", "TAC": "TAC", "TrC": "AP", "Mid-MC": "Mid_MC",
              "P-MC": "P_MC", "D-MC": "D_MC", "Goblet": "Goblet_SP"}
    for state, total, up, down, *_ in wb["S1 Summary"].iter_rows(min_row=7, values_only=True):
        if state is None:
            continue
        if total != up + down:
            raise ValueError(f"Inconsistent S1 numbers for {state}.")
        if "Krt13" in state:
            # Compare all three definitions against the same reported S1 row.
            for group in INJURY:
                expected[group] = (up, down, "S1 injury row")
        else:
            expected[labels[state]] = (up, down, "S1")
    wb.close()
    # This population is absent from the submitted seven-row Table S1.
    expected.setdefault("Goblet_SP", (34, 156, "scRNA_seq_Spatial_DEG_DSJ_Summary.R"))
    return s2, expected


def contrasts(meta):
    group = meta.state.replace({
        "WT-PMC": "P_MC", "KO-PMC": "P_MC", "WT-DMC": "D_MC", "KO-DMC": "D_MC",
        "Krt13+Clu+ D-MC": "Krt13_Clu", "Mid-MC": "Mid_MC", "Goblet + SP": "Goblet_SP",
    })
    ko, wt = meta.genotype.eq("KO"), meta.genotype.eq("WT")
    yield "IEC", ko, wt, "KO IECs", "WT IECs"
    for label, display in PANEL.items():
        if label == "Krt13_Clu_state":
            # New_SC_Colonocyte_Subtypes.R selects by cell type only.
            injured, dominant = group.eq("Krt13_Clu"), meta.state.eq("WT-DMC")
            yield label, injured, dominant, "Krt13+Clu+ D-MC, all", "WT-DMC state, all"
            # SC_GSEA_Analysis.R also contains this genotype-restricted contrast.
            yield "Krt13_Clu", injured & ko, group.eq("D_MC") & wt, "KO Krt13+Clu+ D-MC", "WT pooled D-MC"
            yield "Krt13_Clu_WT_dominant", injured & ko, dominant & wt, "KO Krt13+Clu+ D-MC", "WT in WT-DMC state"
        else:
            same = group.eq(label)
            yield label, same & ko, same & wt, f"KO {display}", f"WT {display}"


def test(matrix, genes, first, second):
    if (first & second).any() or min(first.sum(), second.sum()) < 3:
        raise ValueError("Each group needs at least three cells and groups must be disjoint.")
    a, b = (matrix[:, np.flatnonzero(mask)].tocsr() for mask in (first, second))
    n, m = a.shape[1], b.shape[1]
    # Seurat rounds detection to three decimals before applying min.pct.
    pct1 = np.round(np.diff(a.indptr) / n, 3)
    pct2 = np.round(np.diff(b.indptr) / m, 3)
    take = np.flatnonzero(np.maximum(pct1, pct2) >= 0.25)
    # Seurat 5 adds a single pseudocount to each group sum.
    fc = np.log2((a.sum(axis=1).A1 + 1) / n) - np.log2((b.sum(axis=1).A1 + 1) / m)
    p = np.ones(len(genes))
    for start in range(0, len(take), 128):
        idx = take[start:start + 128]
        p[idx] = mannwhitneyu(a[idx].toarray(), b[idx].toarray(), axis=1, alternative="two-sided",
                              method="asymptotic", use_continuity=True).pvalue
    # Bonferroni uses every feature in the assay, including undetected genes.
    return pd.DataFrame({"avg_log2FC": fc[take], "pct.1": pct1[take], "pct.2": pct2[take],
                         "p_val": p[take], "p_val_adj": np.minimum(1, p[take] * len(genes))},
                        index=genes[take])


def compare_s2(result, reported):
    check = result.join(reported.add_prefix("S2_"), how="outer")
    check["recovered"] = check.avg_log2FC.notna()
    check["reported"] = check.S2_avg_log2FC.notna()
    check["FC_absolute_error"] = (check.avg_log2FC - check.S2_avg_log2FC).abs()
    check["detection_match"] = ((check["pct.1"] == check["S2_pct.1"]) &
                                (check["pct.2"] == check["S2_pct.2"]))
    # The submitted p-values use three significant digits or nine decimal places.
    for key in ("p_val", "p_val_adj"):
        field = check[key]
        target = check["S2_" + key]
        check[key + "_match"] = ((field.map(lambda x: float(f"{x:.3g}")) == target) |
                                 ((target >= 1e-4) & (field.round(9) == target)))
    check.sort_values("avg_log2FC", key=abs, ascending=False).to_csv(OUT / "S2_gene_audit.csv", index_label="gene")
    return check


def figure(counts):
    d = counts.loc[counts.abs_log2FC_gt.eq(0.5)].set_index("comparison").loc[list(PANEL)]
    with plt.rc_context({"pdf.fonttype": 42, "font.size": 10, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.spines.left": False}):
        fig, ax = plt.subplots(figsize=(9, 5))
        y = np.arange(len(d))
        ax.barh(y, d.up, color="#BE5045", label="Higher in first group")
        ax.barh(y, d.down, left=d.up, color="#28749B", label="Lower in first group")
        ax.set_yticks(y, list(PANEL.values()))
        ax.invert_yaxis()
        ax.tick_params(axis="y", length=0)
        for row, total in enumerate(d.total):
            ax.text(total + d.total.max() * .015, row, f"{total:,}", va="center")
        ax.set_xlim(0, 1.15 * d.total.max())
        ax.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
        ax.set_xlabel("Differentially expressed genes")
        ax.set_title("Epithelial contrasts at |log₂ fold change| > 0.5", loc="left", pad=33, weight="bold")
        ax.legend(loc="lower left", bbox_to_anchor=(0, 1), ncol=2, frameon=False, borderaxespad=0)
        fig.text(.03, .045, "First group is KO and second is WT, except for the starred contrast.")
        fig.text(.03, .005, "* All Krt13⁺Clu⁺ cells versus all cells in the WT-dominant distal state. Both states include both genotypes.")
        fig.tight_layout(rect=(0, .095, 1, 1))
        fig.savefig(OUT / "Fig3A_SCT.pdf", bbox_inches="tight")
        plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    matrix, genes, meta = inputs()
    s2, expected = reference()
    rows = []
    for label, first, second, name1, name2 in contrasts(meta):
        results = test(matrix, genes, first, second)
        ref_up, ref_down, source = expected[label]
        for cutoff in (0.5, 1):
            passed = results.loc[(results.p_val_adj < .05) & (results.avg_log2FC.abs() > cutoff)]
            up = int((passed.avg_log2FC > 0).sum())
            down = len(passed) - up
            rows.append(dict(comparison=label, group1=name1, group2=name2, n1=first.sum(), n2=second.sum(),
                             ko1=(first & meta.genotype.eq("KO")).sum(), ko2=(second & meta.genotype.eq("KO")).sum(),
                             detected=len(results), abs_log2FC_gt=cutoff, up=up, down=down, total=len(passed),
                             source=source, reported_up=ref_up, reported_down=ref_down,
                             matches_counts=(up, down) == (ref_up, ref_down)))
            if cutoff == .5:
                passed.sort_values("avg_log2FC", key=abs, ascending=False).to_csv(OUT / f"DEG_{label}.csv")
                if label == "IEC":
                    audit = compare_s2(passed, s2)
    counts = pd.DataFrame(rows)
    counts.to_csv(OUT / "DEG_threshold_audit.csv", index=False)
    figure(counts)
    common = audit.recovered & audit.reported
    lines = [
        f"Archived IEC SCT assay with {len(genes):,} genes and {len(meta):,} cells.",
        f"S2 at |log2FC| > 0.5 recovered {common.sum()} of {len(s2)} genes, with {(~audit.reported).sum()} extra.",
        f"Maximum absolute log2FC difference among matches was {audit.FC_absolute_error.max():.3g}.",
        f"Matching detection fractions for {audit.detection_match.sum()} genes. "
        f"Raw and adjusted P values agree at workbook precision for {audit.p_val_match.sum()} and "
        f"{audit.p_val_adj_match.sum()} genes respectively.",
    ]
    for cutoff in (.5, 1):
        panel = counts.loc[counts.abs_log2FC_gt.eq(cutoff) & counts.comparison.isin(PANEL)]
        lines.append(f"At |log2FC| > {cutoff}, {panel.matches_counts.sum()} of {len(panel)} "
                     "Figure 3A rows match both directional counts.")
    lines.append("Injury comparison at |log2FC| > 0.5, with direction relative to the first group")
    for row in counts.loc[counts.abs_log2FC_gt.eq(.5) & counts.comparison.isin(INJURY)].itertuples():
        lines.append(f"{row.group1} versus {row.group2} ({row.n1} vs {row.n2} cells) "
                     f"gave {row.up} higher and {row.down} lower, {row.total} total.")
    summary = "\n".join(lines) + "\n"
    (OUT / "summary.txt").write_text(summary, encoding="utf-8")
    print(summary, end="")


if __name__ == "__main__":
    main()
