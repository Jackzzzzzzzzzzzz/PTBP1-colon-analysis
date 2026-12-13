"""Replay submitted mouse summaries from specific Prism tables or a tidy export."""

import argparse
import csv
import io
import json
from itertools import combinations
from pathlib import Path
from zipfile import ZipFile

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

# Only the unstratified 5/5 means enter 1I. Both archive variants contain them.
MOUSE = ("Mouse_Measurements.prism",)
CRYPT = ("Crypt Width and Crypt Count Analysis.prism", "Crypt Width + Count Analysis.prism")
REG = ("REG3G_REG3B_IF.prism", "REG3G_REG3B_IF(1).prism")
TRAJECTORY = "Body_Weight_3, 4, 5, 6 weeks"
GROUPS = ("WT", "KO")
COLORS = ("#198A9C", "#CD5848")
# Archive names, exact table label, y axis, mouse counts, test, submitted annotation.
PANELS = {
    "1D": (MOUSE, "Colon_Length", "Colon length (cm)", (23, 26), "Welch", "**"),
    "1E": (MOUSE, "Colon_Weight", "Colon weight (g)", (23, 26), "Welch", "****"),
    "1G_proximal": (
        MOUSE,
        "Crypt_Length_Proximal",
        "Proximal crypt length (µm)",
        (10, 11),
        "Welch",
        "*",
    ),
    "1G_distal": (MOUSE, "Crypt_Length_Distal", "Distal crypt length (µm)", (10, 11), "Welch", "*"),
    "1I_width": (CRYPT, "Crypt Width", "Crypt width (µm)", (5, 5), "Welch", "*"),
    "1I_density": (CRYPT, "Crypt Counting", "Crypts per mm", (5, 5), "Welch", "*"),
    "1J": (
        ("Goblet Cell Count.prism",),
        "Goblet Cell Count",
        "Goblet cells per crypt",
        (10, 10),
        "Welch",
        "****",
    ),
    "3E_proximal": (REG, "REG3B (proximal)", "Proximal REG3B / DAPI area", (6, 5), "MW", "**"),
    "3E_distal": (REG, "REG3B (distal)", "Distal REG3B / DAPI area", (6, 5), "MW", "**"),
    "3I": (
        ("STAT3_Activation.prism",),
        "STAT3_Activation",
        "Normalized pSTAT3 / total STAT3",
        (4, 4),
        "MW",
        "*",
    ),
    "6E": (
        ("Ki-67_Quantification.prism",),
        "Data 1",
        "Ki-67 positive cells (%)",
        (3, 3),
        "Welch",
        "*",
    ),
    "S4D": (REG, "REG3G", "REG3G / DAPI area", (4, 4), "MW", "*"),
}
plt.rcParams.update(
    {
        "pdf.fonttype": 42,
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.titleweight": "bold",
    }
)


def require(condition, context):
    if not condition:
        raise ValueError(context)


def read_book(path):
    """Resolve Prism's data sheet -> table UID -> CSV. Never extract archive paths."""
    tables = {}
    with ZipFile(path) as book:
        for name in book.namelist():
            if not (name.startswith("data/sheets/") and name.endswith("/sheet.json")):
                continue
            sheet = json.loads(book.read(name))
            t = sheet["table"]
            raw = book.read(f"data/tables/{t['uid']}/data.csv").decode("utf-8-sig")
            rows = [[s.strip() for s in row] for row in csv.reader(io.StringIO(raw))]
            sets = [json.loads(book.read(f"data/sets/{uid}.json")) for uid in t.get("dataSets", [])]
            title = sheet["title"]
            require(title not in tables, f"Ambiguous sheet {title} in {path}")
            tables[title] = (t, sets, rows)
    return tables


def measurements(book, title):
    t, sets, rows = book[title]
    require(tuple(s["title"] for s in sets) == GROUPS, f"Expected WT, KO in {title}")
    # The crypt-length archives have a dataset-wide EXCLUDED flag despite
    # the fitted tables retaining all 10/11 values. Confirm the analysis
    # sample sizes and p-values separately. Never infer row exclusions.
    for group in sets:
        for replicate in group.get("replicates", []):
            require(
                "EXCLUD" not in json.dumps(replicate.get("cellAttributes", [])).upper(),
                f"Review cell-level exclusions in {title}",
            )
    matrix = np.array([[float(z) if z else np.nan for z in row] for row in rows])
    if title == TRAJECTORY:
        require(t["format"] == "grouped" and list(matrix[:, 0]) == [3, 4, 5, 6], title)
        m = t["replicatesCount"]
        require(matrix.shape[1] == 2 * m + 1, title)
        return [matrix[:, 1 : 1 + m], matrix[:, 1 + m :]]
    require(t["format"] == "column" and matrix.shape[1] == 2, title)
    return [col[None, :] for col in matrix.T]


def extract(root):
    books = {
        p.name: read_book(p)
        for p in root.glob("*.prism")
        if any(p.name in row[0] for row in PANELS.values())
    }
    records, reference = [], {}
    inputs = {"1B": (MOUSE, TRAJECTORY), **PANELS}
    for panel, (files, title, *_) in inputs.items():
        available = [n for n in files if n in books]
        require(available, "Missing " + " or ".join(files))
        book = books[available[0]]
        groups = measurements(book, title)
        for other in available[1:]:
            for a, b in zip(groups, measurements(books[other], title)):
                require(
                    np.array_equal(a, b, equal_nan=True),
                    f"Conflicting archive versions for {panel}",
                )
        for genotype, mat in zip(GROUPS, groups):
            # Assume one mouse per Prism subcolumn across the four weeks.
            # Empty trailing cells are unused slots. Never align rows across endpoints.
            require(
                np.isfinite(mat).any(axis=0).tolist() == np.isfinite(mat).all(axis=0).tolist(),
                f"Incomplete repeated observations for {panel}",
            )
            for week, row in zip(range(3, 7) if panel == "1B" else [None], mat):
                for slot, value in enumerate(row, 1):
                    if np.isfinite(value):
                        records.append((panel, genotype, slot, week, value))
        if panel == "1B":
            prefix = f"Mixed-effects analysis of {title}:"
            rows = book[prefix + "Multiple comparisons"][2]
            require(any("Šídák" in r[0] for r in rows if r), "Expected Šídák adjustment")
            for row in rows:
                if row and row[0] in {"3", "4", "5", "6"} and row[3] in {"Yes", "No"}:
                    reference["1B_" + row[0]] = row[5]
            for row in book[prefix + "Tabular results"][2]:
                if row and row[0] in {"Age", "Genotype", "Age x Genotype"}:
                    reference[row[0]] = row[1]
        else:
            key = (
                f"Welch's t test of {title}:Tabular results"
                if PANELS[panel][4] == "Welch"
                else f"Mann-Whitney test of {title}"
            )
            # Welch reports a second P value for the variance test. Take the first only.
            results = book[key][2]
            reference[panel] = next(r[1] for r in results if r and r[0] == "P value")
            if PANELS[panel][4] == "Welch":
                counts = tuple(int(r[1]) for r in results if r and r[0].startswith("Sample size, "))
                require(counts == PANELS[panel][3], f"{panel}: check Prism inclusion flags")
    return pd.DataFrame(records, columns=["panel", "genotype", "slot", "week", "value"]), reference


def stars(p):
    return next(
        (
            s
            for threshold, s in [(1e-4, "****"), (1e-3, "***"), (0.01, "**"), (0.05, "*")]
            if p < threshold
        ),
        "ns",
    )


def verify(key, p, expected, reference):
    require(np.isfinite(p), f"Undefined result for {key}")
    if expected is not None:
        require(stars(p) == expected, f"{key} significance differs from submitted panel")
    if reference:
        label = reference[key]
        ok = p < float(label[1:]) if label.startswith("<") else abs(p - float(label)) <= 0.00005
        require(ok, f"{key} calculated p={p} vs Prism {label}")
        return label
    return None


def exact_u(ko, wt):
    """Two-sided conditional rank test for small samples, including tied zeroes."""
    ranks = stats.rankdata(np.r_[ko, wt])
    n = len(ko)
    observed = ranks[:n].sum()
    center = n * (len(ranks) + 1) / 2
    sums = np.fromiter((sum(s) for s in combinations(ranks, n)), float)
    return observed - n * (n + 1) / 2, np.mean(np.abs(sums - center) >= abs(observed - center))


def offsets(values, span):
    """Separate nearby points horizontally while preserving every measured value."""
    candidates = np.array([0.0, -0.065, 0.065, -0.13, 0.13, -0.195, 0.195, -0.26, 0.26])
    placed = np.full(len(values), np.nan)
    for i in np.argsort(values, kind="stable"):
        near = placed[(np.abs(values - values[i]) < span * 0.029) & np.isfinite(placed)]
        clear = np.all(np.abs(candidates[:, None] - near) > 0.06, axis=1)
        placed[i] = candidates[np.argmax(clear)]
    return placed


def endpoint(data, panel, ref, out):
    _, _, label, ns, method, annotation = PANELS[panel]
    wt, ko = [data.loc[data.genotype == g, "value"].to_numpy() for g in GROUPS]
    require((len(wt), len(ko)) == ns, f"{panel} requires n={ns}")
    if method == "Welch":
        result = stats.ttest_ind(ko, wt, equal_var=False)
        stat, p = result.statistic, result.pvalue
    else:
        stat, p = exact_u(ko, wt)
    reported = verify(panel, p, annotation, ref)
    mean, sd = [np.mean(x) for x in (wt, ko)], [np.std(x, ddof=1) for x in (wt, ko)]
    fig, ax = plt.subplots(figsize=(3.3, 3.8), layout="constrained")
    span = np.ptp(np.r_[wt, ko, np.add(mean, sd), np.subtract(mean, sd)])
    for j, x in enumerate((wt, ko)):
        ax.scatter(j + offsets(x, span), x, color=COLORS[j], s=20, zorder=3)
        ax.errorbar(j, mean[j], yerr=sd[j], capsize=7, fmt="none", color="#252525", lw=1.1)
        ax.hlines(mean[j], j - 0.24, j + 0.24, color="#252525", lw=1.2, ls="--")
    ax.set(xticks=[0, 1], xticklabels=GROUPS, xlim=(-0.52, 1.52), ylabel=label)
    ax.set_title(f"{panel.replace('_', ' ')}    {stars(p)}", loc="left")
    ax.set_title(f"p = {p:.3g}", loc="right", fontsize=9, fontweight="normal")
    fig.savefig(out / f"{panel}.pdf")
    plt.close(fig)
    return {
        "panel": panel,
        "n_WT": len(wt),
        "n_KO": len(ko),
        "mean_WT": mean[0],
        "mean_KO": mean[1],
        "sd_WT": sd[0],
        "sd_KO": sd[1],
        "KO_minus_WT": mean[1] - mean[0],
        "method": method,
        "statistic": stat,
        "p_two_sided": p,
        "prism_p": reported,
        "stars": stars(p),
    }


def growth(data, ref, out):
    """Complete repeated measures, categorical week x genotype, random mouse intercept."""
    a, b = [
        data.loc[data.genotype == g]
        .pivot(index="slot", columns="week", values="value")
        .reindex(columns=[3, 4, 5, 6])
        .to_numpy()
        for g in GROUPS
    ]
    require(
        a.shape == (23, 4) and b.shape == (26, 4) and np.isfinite(np.vstack([a, b])).all(),
        "1B requires 49 complete trajectories",
    )
    x, y = a.mean(axis=0), b.mean(axis=0)
    d, grand = x - y, (x + y) / 2
    # Type III tests use equal marginal weights for the two genotypes.
    # The balanced time factor yields analytic REML variance components.
    e = np.vstack([a - x, b - y])
    n, k = e.shape
    n_eff = 1 / (1 / len(a) + 1 / len(b))
    r = e - e.mean(axis=1, keepdims=True)
    within = np.sum(r**2) / ((n - 2) * (k - 1))
    between = k * np.sum(e.mean(axis=1) ** 2) / (n - 2)
    require(between > within > 0, "1B model is on a variance boundary")
    s = r.T @ r
    eps = np.trace(s) ** 2 / ((k - 1) * np.trace(s @ s))
    tests = [
        (
            "Age",
            4 * n_eff * np.sum((grand - grand.mean()) ** 2) / ((k - 1) * within),
            eps * (k - 1),
        ),
        ("Genotype", n_eff * k * d.mean() ** 2 / between, 1),
        ("Age x Genotype", n_eff * np.sum((d - d.mean()) ** 2) / ((k - 1) * within), eps * (k - 1)),
    ]
    model = []
    for term, f, df1 in tests:
        df2 = df1 * (n - 2)
        p = stats.f.sf(f, df1, df2)
        model.append(
            {
                "term": term,
                "F": f,
                "df1": df1,
                "df2": df2,
                "p": p,
                "prism_p": verify(term, p, None, ref),
                "epsilon": eps if term != "Genotype" else 1.0,
                "mouse_variance": (between - within) / k,
                "residual_variance": within,
            }
        )
    pd.DataFrame(model).to_csv(out / "1B_model.csv", index=False)

    # Prism's Multiple comparisons sheet uses separate SEs and degrees of
    # freedom at each week, with one family of four two-sided contrasts.
    test = stats.ttest_ind(a, b, equal_var=False)
    adjusted = -np.expm1(k * np.log1p(-test.pvalue))
    sx, sy = stats.sem(a), stats.sem(b)
    se = np.hypot(sx, sy)
    margin = stats.t.isf((1 - 0.95 ** (1 / k)) / 2, test.df) * se
    weeks = np.arange(3, 7)
    labels = [
        verify(f"1B_{week}", p, mark, ref)
        for week, p, mark in zip(weeks, adjusted, ["ns", "*", "*", "*"])
    ]
    pd.DataFrame(
        {
            "week": weeks,
            "mean_WT": x,
            "mean_KO": y,
            "SEM_WT": sx,
            "SEM_KO": sy,
            "WT_minus_KO": d,
            "SE": se,
            "t": test.statistic,
            "df": test.df,
            "p_raw": test.pvalue,
            "p_sidak": adjusted,
            "prism_p": labels,
            "low95": d - margin,
            "high95": d + margin,
        }
    ).to_csv(out / "1B_contrasts.csv", index=False)
    fig, ax = plt.subplots(figsize=(4.1, 3.7), layout="constrained")
    for g, mu, sem, color in zip(GROUPS, (x, y), (sx, sy), COLORS):
        ax.errorbar(weeks, mu, yerr=sem, capsize=3, color=color, marker="o", ms=4, lw=1.3, label=g)
    for week, high, p in zip(weeks, np.maximum(x + sx, y + sy), adjusted):
        if p < 0.05:
            ax.text(week, high + 0.35, stars(p), ha="center", fontsize=14)
    ax.set(
        xlabel="Age (weeks)", ylabel="Body weight (g)", xticks=weeks, ylim=(0, 1.15 * max(x + sx))
    )
    ax.set_title("1B", loc="left")
    ax.legend(frameon=False)
    fig.savefig(out / "1B.pdf")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group()
    inputs.add_argument("--prism", type=Path, default=Path("data/validation/prism"))
    inputs.add_argument("--tidy", type=Path, help="Previously exported mouse_values.csv")
    parser.add_argument("--out", type=Path, default=Path("results/validation/prism"))
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    values, ref = (pd.read_csv(args.tidy), {}) if args.tidy else extract(args.prism)
    require(set(values.panel) == set(PANELS) | {"1B"}, "Unexpected panel set")
    require(
        values.genotype.isin(GROUPS).all() and np.isfinite(values.value).all(),
        "Invalid observations",
    )
    require(values.loc[values.panel != "1B", "week"].isna().all(), "Unexpected age for endpoint")
    require(values.loc[values.panel == "1B", "week"].isin([3, 4, 5, 6]).all(), "Unexpected week")
    require(
        not values.duplicated(["panel", "genotype", "slot", "week"]).any(), "Duplicate measurement"
    )
    require(values.slot.notna().all(), "Missing mouse position")
    growth(values.loc[values.panel == "1B"], ref, args.out)
    tests = pd.DataFrame(
        [endpoint(values.loc[values.panel == name], name, ref, args.out) for name in PANELS]
    )
    tests.to_csv(args.out / "tests.csv", index=False)
    values["week"] = values.week.astype("Int64")
    values.to_csv(args.out / "mouse_values.csv", index=False)
    print(
        tests[["panel", "n_WT", "n_KO", "mean_WT", "mean_KO", "p_two_sided", "prism_p"]].to_string(
            index=False
        )
    )


if __name__ == "__main__":
    main()
