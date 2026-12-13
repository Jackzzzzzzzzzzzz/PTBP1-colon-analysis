"""Replot reported summaries from the submitted workbook and two archived results.

This path does not rerun differential tests, GO enrichment, or CLIP mapping.
It checks agreement between exported counts and available gene/junction rows.
"""

import argparse
import json
from pathlib import Path
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np
import openpyxl
import pandas as pd

plt.rcParams.update({"font.size": 10, "pdf.fonttype": 42, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.titleweight": "bold",
                     "axes.titlelocation": "left"})
ORDER = ["Stem", "TAC", "AP", "P-MC", "Mid-MC", "D-MC", "Krt13+Clu+ D-MC", "Goblet + SP"]
STATE = {
    "Stem cells": "Stem", "Transit-amplifying cells": "TAC", "Transitional colonocytes": "AP",
    "Proximal mature colonocytes": "P-MC", "Mid-mature colonocytes": "Mid-MC",
    "Distal mature colonocytes": "D-MC", "Krt13⁺Clu⁺ distal mature colonocytes": "Krt13+Clu+ D-MC",
    "Goblet cells": "Goblet + SP", "TrC": "AP", "Goblet": "Goblet + SP",
    "Krt13⁺Clu⁺ D-MC": "Krt13+Clu+ D-MC", "KO Krt13⁺Clu⁺ D-MC\nversus WT D-MC": "Krt13+Clu+ D-MC",
}
GENE, COORD = "Gene symbol", "Junction coordinate (mm10)"
RED, BLUE = "#BC5043", "#237993"


def check(condition, detail):
    if not condition:
        raise ValueError(detail)


def table(book, name):
    rows = book[name].iter_rows(min_row=5, values_only=True)
    columns = next(rows)
    if name == "S1 Summary":
        next(rows)
        columns = ["state", "total", "up", "down", "junctions", "higher", "lower",
                   "genes", "iso", "coord", "opposing", "complex"]
    return pd.DataFrame((r for r in rows if r[0] is not None), columns=columns)


def save(fig, out, name):
    fig.savefig(out / (name + ".pdf"), bbox_inches="tight")
    plt.close(fig)


def bars(data, out, name, title, units):
    fig, ax = plt.subplots(figsize=(7.5, 4.2))
    special = name == "3A_DEGs"
    ax.barh(data.index, data.up, color=RED, label="Higher" if special else "Higher in KO")
    ax.barh(data.index, data.down, left=data.up, color=BLUE, label="Lower" if special else "Lower in KO")
    if special:
        ax.set_xlabel("DEGs")
        fig.text(.02, -.07, "KO vs WT except Krt13+Clu+ D-MC vs WT-DMC state (both genotypes).", fontsize=9)
    for i, total in enumerate(data.up + data.down):
        ax.text(total, i, f"  {total:,}", va="center")
    ax.set_xlim(0, (data.up + data.down).max() * 1.18)
    ax.invert_yaxis()
    ax.set_xlabel(units)
    ax.set_title(title, pad=30)
    ax.legend(frameon=False, loc="lower left", bbox_to_anchor=(0, 1), ncol=2, borderaxespad=0)
    save(fig, out, name)


def expression(book, out, report):
    summary = table(book, "S1 Summary").replace({"state": STATE}).set_index("state")
    check((summary.total == summary.up + summary.down).all(), "Inconsistent S1 DEG totals")
    check((summary.genes == summary[["iso", "coord", "opposing", "complex"]].sum(axis=1)).all(),
          "Inconsistent S1 splicing category totals")
    deg = summary[["up", "down"]].copy()
    deg["source"] = "S1 Summary"
    if "Goblet + SP" not in deg.index:
        # The seventh row ends the submitted S1 table. This eighth pair comes
        # from the archived Fig. 3A plotting table, NOT the S4 DSJ summary.
        deg.loc["Goblet + SP"] = [34, 156, "scRNA_seq_Spatial_DEG_DSJ_Summary.R"]
    check(set(deg.index) == set(ORDER), "Unexpected S1 state labels")
    deg = deg.loc[ORDER]
    deg.to_csv(out / "3A_sources.csv")
    bars(deg, out, "3A_DEGs", "Differential expression in epithelial states", "DEGs")
    report["S1_workbook_rows"] = len(summary)
    report["S1_additional_rows"] = deg.index[deg.source != "S1 Summary"].tolist()
    pooled = table(book, "S2 Pooled IEC DEGs")
    check(pooled[GENE].is_unique, "Duplicate S2 gene")
    union = pooled["Defense response"].eq("Yes") | pooled["Immune response"].eq("Yes")
    check(union.equals(pooled["Either GO term"].eq("Yes")), "Incorrect S2 GO union")
    rows = []
    for threshold in (0.5, 1):
        selected = (pooled.avg_log2FC.abs() > threshold) & (pooled.p_val_adj < 0.05)
        rows.append({"abs_log2FC_gt": threshold, "DEGs": int(selected.sum()),
                     "immune_or_defense": int((selected & union).sum()),
                     "immune_or_defense_lower_in_KO": int((selected & union & (pooled.avg_log2FC < 0)).sum())})
    check(rows[0]["DEGs"] == len(pooled), "S2 rows fail the S2 legend criteria")
    report["S2_thresholds"] = rows
    pd.DataFrame(rows).to_csv(out / "S2_thresholds.csv", index=False)
    top = pooled.nlargest(50, "abs_log2FC").sort_values("avg_log2FC")
    fig, ax = plt.subplots(figsize=(6, 10))
    ax.barh(top[GENE], -top.avg_log2FC, color=np.where(top.avg_log2FC < 0, RED, BLUE))
    ax.invert_yaxis()
    ax.axvline(0, lw=0.7, color="#222222")
    ax.set_title("Top 50 pooled IEC DEGs by absolute fold change")
    ax.set_xlabel("Reversed log₂(KO / WT)     •     Positive bars indicate lower expression in KO")
    save(fig, out, "S4A_top50")
    return summary


def pooled_junctions(book, out, report):
    sj = table(book, "S3 Junctions")
    check(sj[COORD].is_unique, "Duplicate pooled junction in S3")
    go = table(book, "S3 GO enrichment")
    ratio = lambda s: s.str.split("/").map(lambda x: float(x[0]) / float(x[1]))
    fold = ratio(go["Gene ratio"]) / ratio(go["Background ratio"])
    check(np.allclose(fold, go["Fold enrichment"]), "S3 fold enrichment differs from ratios")
    for genes, count in zip(go["Genes in term"], go["Gene count"]):
        items = set(genes.split("/"))
        check(len(items) == count and items <= set(sj[GENE]), "S3 GO member mismatch")
    report["S3"] = {"junctions": len(sj), "genes": sj[GENE].nunique(), "terms": len(go)}
    ids = ["GO:0002181", "GO:0022613", "GO:0038127", "GO:0034614",
           "GO:0032872", "GO:1902808", "GO:0098754"]
    shown = go.set_index("GO ID").loc[ids]
    fig, ax = plt.subplots(figsize=(7.6, 4.5))
    pts = ax.scatter(shown["Fold enrichment"], [textwrap.fill(s, 36) for s in shown["Biological process"]],
                     s=30 * shown["Gene count"], c=-np.log10(shown["Adjusted P value"]), cmap="viridis")
    fig.colorbar(pts, ax=ax, label="−log₁₀(adjusted P)", pad=0.04)
    ax.margins(x=0.1, y=0.09)
    ax.invert_yaxis()
    ax.set_xlabel("Fold enrichment")
    ax.set_title("Pooled IEC junction-associated genes")
    ax.legend(*pts.legend_elements(prop="sizes", num=3, func=lambda x: x / 30),
              title="Genes", frameon=False, loc="lower right")
    save(fig, out, "4D_GO")
    # Archived spatial calls copied from the st_dsj_text block of Venn_Plot_DEG_ST_scRNAseq.R.
    st = pd.read_csv("metadata/spatial_dsj_reference.tsv", sep="\t")
    check(st["coord.intron"].is_unique, "Duplicate archived spatial junction")
    left, right = set(sj[GENE]), set(st.gene_short_name)
    shared = sorted(left & right)
    report["5E_DSJ"] = {"spatial_junctions": len(st), "spatial_genes": len(right), "shared_genes": shared}
    fig, ax = plt.subplots(figsize=(6, 3.8))
    for x, color, name in [(-0.59, BLUE, "scRNA-seq IEC"), (0.59, RED, "Visium epithelium")]:
        ax.add_patch(Circle((x, 0), 1, color=color, alpha=0.35))
        ax.text(x * 1.45, 1.12, name, ha="center")
    for x, n in zip([-0.9, 0, 0.9], [len(left - right), len(shared), len(right - left)]):
        ax.text(x, 0, str(n), fontsize=16, ha="center", va="center")
    ax.set(xlim=(-1.7, 1.7), ylim=(-1.1, 1.4), aspect="equal")
    ax.axis("off")
    ax.set_title("Genes with differential junction usage")
    save(fig, out, "5E_DSJ_genes")


def state_junctions(book, out, report, s1):
    population = "Epithelial population"
    summary = table(book, "S4 Comparison summary").replace({population: STATE}).set_index(population)
    summary = summary.loc[ORDER].rename(columns={"Higher usage in KO": "up", "Lower usage in KO": "down"})
    sj = table(book, "S4 Junctions").replace({population: STATE})
    check(not sj.duplicated([population, COORD]).any(), "Duplicate S4 call within population")
    observed = sj.groupby(population).agg(total=(COORD, "size"), genes=(GENE, "nunique")).loc[ORDER]
    check((observed.total == summary.DSJs).all() and (observed.genes == summary["Distinct DSJ genes"]).all()
          and (summary.DSJs == summary.up + summary.down).all(), "S4 totals differ")
    compare = summary.loc[s1.index]
    check((s1.junctions == compare.DSJs).all() and (s1.higher == compare.up).all()
          and (s1.lower == compare.down).all() and (s1.genes == compare["Distinct DSJ genes"]).all(),
          "S1 vs S4 mismatch")
    bars(summary, out, "4E_junctions", "Differential junction usage in epithelial states", "DSJs")
    report["S4"] = {"calls": len(sj), "unique_junctions": sj[COORD].nunique(), "genes": sj[GENE].nunique()}

    candidates = table(book, "S5 Candidate genes").set_index(GENE)
    calls = table(book, "S5 Junction calls").replace({"Population label": STATE})
    observed = calls.groupby(GENE).agg(n=("Population label", "nunique"), total=(COORD, "size"),
                                       junctions=(COORD, "nunique")).loc[candidates.index]
    check((observed.n == candidates.Comparisons).all() and (observed.total == candidates["Junction calls"]).all()
          and (observed.junctions == candidates["Distinct junctions"]).all(), "S5 candidate totals differ")
    s4 = sj[sj[GENE].isin(candidates.index)]
    check(sorted(zip(s4[population], s4[GENE], s4[COORD])) ==
          sorted(zip(calls["Population label"], calls[GENE], calls[COORD])), "S4 vs S5 mismatch")
    report["S5"] = {"genes": len(candidates), "calls": len(calls), "unique_junctions": calls[COORD].nunique()}
    dots = calls.groupby([GENE, "Population label"]).size().reset_index(name="n").join(candidates, on=GENE)
    groups = {
        "RNA processing": ["Srrm2", "Raly", "Taf15"], "Proteasome": ["Psma3", "Psmb1"],
        "Mitochondria and metabolism": ["Cox4i1", "Fh1", "Eno3", "Glrx3"],
        "Epithelial proliferation": ["Tcf7l2", "Kras", "Rala"],
        "Cytoskeleton and morphology": ["Arpc1b", "Capg", "Tes", "Cd47"], "Other": ["Parm1", "Tmem134"],
    }
    genes = sum(groups.values(), [])
    check(set(genes) == set(candidates.index), "S5 functional grouping requires updated symbols")
    fig, ax = plt.subplots(figsize=(8, 7.5))
    x = dots["Population label"].map(ORDER.index)
    y = dots[GENE].map(genes.index)
    pts = ax.scatter(x, y, s=dots.n * 70, c=dots["CLIP records"], cmap="plasma_r", edgecolors="#31313B")
    ax.set_xticks(range(len(ORDER)), ORDER, rotation=35, ha="right")
    ax.set_yticks(range(len(genes)), genes, fontstyle="italic")
    ax.set_ylim(len(genes) - 0.45, -0.55)
    row = 0
    for group, symbols in groups.items():
        ax.text(-0.19, row + (len(symbols) - 1) / 2, textwrap.fill(group, 18),
                ha="right", va="center", transform=ax.get_yaxis_transform(), fontsize=9)
        row += len(symbols)
        ax.axhline(row - 0.5, lw=0.6, color="#BDBDBD")
    fig.colorbar(pts, ax=ax, label="CLIP records", shrink=0.65, anchor=(0, 1))
    ax.legend(*pts.legend_elements(prop="sizes", func=lambda v: v / 70), title="DSJs",
              frameon=False, bbox_to_anchor=(1.02, 0.27), loc="upper left")
    ax.set_title("Junction-associated genes with PTBP1 CLIP evidence")
    save(fig, out, "4F_CLIP")


def spatial_domains(book, out, report):
    summary = table(book, "S6 Summary").set_index("Epithelial domain")
    rows = []
    for domain, reference in summary.iterrows():
        region, _, zone = domain.split()
        df = table(book, f"S6 {region} {zone.lower()}")
        check(df[GENE].is_unique, f"Duplicate gene in {domain}")
        detected = (df["pct.1 (KO)"] >= 0.25) | (df["pct.2 (WT)"] >= 0.25)
        passed = detected & (df.avg_log2FC.abs() >= 0.5) & (df.p_val_adj <= 0.05)
        up = int((passed & (df.avg_log2FC > 0)).sum())
        down = int((passed & (df.avg_log2FC < 0)).sum())
        check((passed == df.DEG.eq("Yes")).all(), f"S6 DEG flags differ in {domain}")
        check([len(df), up, down, up + down] ==
              reference[["Genes tested", "Higher in KO", "Lower in KO", "Total DEGs"]].tolist(),
              f"S6 summary mismatch in {domain}")
        rows.append(dict(domain=domain, tested=len(df), up=up, down=down, total=up + down))
    report["S6"] = rows
    counts = pd.DataFrame(rows).set_index("domain")
    counts.to_csv(out / "S6_domain_counts.csv")
    bars(counts, out, "S10A_domains", "Differential expression by spatial domain", "DEGs")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook", type=Path, default=Path("data/Supplement_Tables.xlsx"))
    parser.add_argument("--out", type=Path, default=Path("results/validation/tables"))
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    book = openpyxl.load_workbook(args.workbook, read_only=True, data_only=True)
    report = {"source": args.workbook.name, "mode": "submitted summary and row-level checks"}
    try:
        s1 = expression(book, args.out, report)
        pooled_junctions(book, args.out, report)
        state_junctions(book, args.out, report, s1)
        spatial_domains(book, args.out, report)
    finally:
        book.close()
    text = json.dumps(report, indent=2)
    (args.out / "checks.json").write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
