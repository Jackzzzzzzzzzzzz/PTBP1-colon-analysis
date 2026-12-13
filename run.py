"""Run independent R/Python processes in manuscript dependency order."""
import argparse
import csv
import math
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
SC = Path("data/scrna_seq")
ST = Path("data/spatial")
LS = Path("data/lymphoid")
SUMMARY = LS / "cell2location_C022_substructure_composition_by_mouse.csv"
ASSAYS = "growth colon crypt_length crypt_width density goblet ptbp1 qpcr reg3b reg3g stat3 ki67".split()
V, L, S, T = ("analysis/" + p + "/" for p in ("validation", "lymphoid", "scrna_seq", "spatial"))
FREQ = L + "01_frequencies.R"
FITC = V + "01_permeability.R"
RINGS = [L + name for name in ("21_pattern_tests.R", "22_detection.R", "23_go.R")]
PREP = S + "01_preprocess.R"
TISSUE = T + "01_tissue.R"
DOMAINS = T + "02_domains.R"
TRANSFER = T + "06_transfer.R"
TABLES = V + "03_submitted_tables.py"
SCENIC = S + "04_scenic.py"
UNROLL = T + "11_unroll.R"
PHENO = V + "02_phenotypes.R"
ARCHIVED = PREP + " --archived-iec"
DOMAIN_REPLAY = T + "08_reviewed_domains.py"
SCORES_ONLY = T + "12_state_profiles.R --scores-only"
GOBLET = T + "09_goblet.py"
PRISM = V + "04_prism.py --tidy data/validation/mouse_values.csv"
REVIEWED = [S + name for name in ("06_reviewed_iec.py", "07_audit.py", "08_auc.py", "09_scores.py")]
PROFILES = {
    "smoke": [FITC],
    "frequencies": [FREQ],
    "tables": [TABLES],
    "registration": [UNROLL + " --coordinates-only"],
    "domains": [DOMAIN_REPLAY, UNROLL + " --coordinates-only"],
    "profiles": [UNROLL + " --coordinates-only", SCORES_ONLY],
    "goblet": [GOBLET],
    "core": [FREQ, FITC, TABLES, T + "07_reviewed_sections.py", L + "05_reviewed_plots.py",
               L + "12_dz_b_cells.py --mouse-table " + str(SUMMARY),
               L + "20_rings.R --archived", L + "24_he.py", L + "22_detection.R --archived",
               L + "23_go.R --archived", UNROLL + " --coordinates-only"],
    "validation": [FITC, PHENO],
    "prism": [PRISM],
    "iec": REVIEWED,
    "scrna": [PREP, S + "02_indices.R", S + "03_expression.R"],
    "regulons": [PREP, SCENIC, S + "05_regulons.R"],
    "spatial": [TISSUE, DOMAINS, T + "03_expression.R", T + "04_enrichment.R"],
    "lymphoid": [FREQ, TISSUE, L + "02_reconstruct.R", L + "03_figures.R", L + "04_hallmarks.R"],
    "abundance": [FREQ, L + "10_reference.py", L + "11_cell2location.py", L + "12_dz_b_cells.py"],
    "rings": [FREQ, L + "20_rings.R --counts", *RINGS],
    "unroll": [PREP, TISSUE, DOMAINS, TRANSFER, UNROLL, T + "12_state_profiles.R", T + "13_wgcna.R"],
    "wgcna": [TISSUE, DOMAINS, UNROLL, T + "13_wgcna.R"],
}
PROFILES["replay"] = [*PROFILES["core"], DOMAIN_REPLAY, PRISM, *REVIEWED]
PROFILES["replay-v1"] = [*PROFILES["core"], PRISM, *REVIEWED]
PROFILES["splicing"] = [PREP, S + "21_marvel.R", S + "22_junction_validation.R", S + "23_clip.R",
                        *PROFILES["spatial"], T + "20_marvel.R", T + "21_junction_overlap.R"]
PROFILES["all"] = list(dict.fromkeys([
    FREQ, FITC, PHENO, *PROFILES["scrna"], *PROFILES["regulons"],
    *PROFILES["spatial"], T + "05_overlap.R", *PROFILES["splicing"], *PROFILES["unroll"],
    *PROFILES["lymphoid"], *PROFILES["abundance"], L + "20_rings.R", *RINGS,
]))


def rows(path, sep=","):
    with open(path, encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter=sep))


def missing_inputs(steps):
    """Check data before starting a long run. Optional overrides live in each README."""
    manifest = rows("metadata/visium.tsv", "\t")
    ids = [r["sample_id"] for r in manifest]
    cells = [SC / (group + str(i)) for group in ("WT", "KO") for i in range(1, 4)]
    positions = LS / "tissue_xy.tsv"
    required = set()

    def matrix(folder):
        for names in [("matrix.mtx",), ("barcodes.tsv",), ("features.tsv", "genes.tsv")]:
            if not any((folder / (n + ext)).is_file() for n in names for ext in ("", ".gz")):
                required.add(folder / names[0])

    if FREQ in steps:
        required.update([LS / "lymphoid_reference.tsv", LS / "lymphoid_focus_review.tsv"])
    if any(step.startswith(L + "20_rings.R") for step in steps):
        required.add(LS / "ring_mask_delta.tsv")
    if ARCHIVED in steps:
        required.add(SC / "SC_Chen_IEC_Subset_JZ_Reanalyzed.rds")
    if PRISM in steps:
        required.add(Path("data/validation/mouse_values.csv"))
    if REVIEWED[0] in steps:
        required.update(SC / name for name in ("iec_sct_genes.txt", "iec_sct_cells.txt", "iec_display.tsv",
                                              "iec_sct.npz", "regulon_auc.csv.gz"))
    if TABLES in steps or REVIEWED[1] in steps:
        required.add(Path("data/Supplement_Tables.xlsx"))
    if PHENO in steps:
        assays = [Path("data/validation") / (name + ".csv") for name in ASSAYS]
        if steps == PROFILES["all"] or not any(p.is_file() for p in assays):
            required.update(assays)
    if PREP in steps:
        for mouse in cells:
            matrix(mouse / "Gene/filtered")
    if SCENIC in steps and not (SC / "pyscenic_output.loom").is_file():
        db = SC / "cistarget"
        required.update([db / "tfs.txt", db / "motifs.tbl"])
        if not any(db.glob("*.feather")):
            required.add(db / "*.feather")
    if S + "21_marvel.R" in steps:
        required.update([SC / "gencode.vM25.annotation.gtf", SC / "POSTAR3_CLIPdb_module_RBP_binding_sites_sub_info-2.csv"])
        for mouse in cells:
            matrix(mouse / "SJ/raw")
        for slide in ids:
            for feature in ["Gene", "SJ"]:
                matrix(ST / "starsolo" / slide / feature / "raw")
    folders = [ST / slide / "outs" for slide in ids]
    h5 = [f / "filtered_feature_bc_matrix.h5" for f in folders]
    if TISSUE in steps:
        if not all(p.is_file() for p in h5) and (ST / "counts.rds").is_file():
            required.add(ST / "counts.rds")
        else:
            required.update(h5)
            if not (LS / "genes.txt").is_file():
                required.add(ST / "gene_biotypes.tsv")
        if not positions.is_file():
            for f in folders:
                required.update([f / "spatial/tissue_positions.csv", f / "spatial/scalefactors_json.json"])
    if L + "10_reference.py" in steps:
        if not any((LS / ("GSE245188_Chen_ScRNA_mm_Colon.RData" + ext)).is_file() for ext in ("", ".gz")):
            required.add(LS / "Chen_ScRNA_mm_Colon.h5ad")
        for sid, h in zip(ids, h5):
            group, num = sid.split("_")
            if not list(ST.glob(group + "*_" + num + "/outs/filtered_feature_bc_matrix.h5")):
                required.add(h)
    if L + "20_rings.R --counts" in steps:
        required.update([positions, ST / "counts.rds"])
    if L + "20_rings.R --archived" in steps:
        required.update(LS / (stem + ".tsv") for stem in
                        ("focus_umap", "spot_umap", "focus_markers", "compartment_markers"))
        required.add(ST / "shared_degs.csv")
        required.update([positions, SUMMARY, LS / "ring_tests.rds", LS / "ring_go.csv"])
    if DOMAIN_REPLAY in steps:
        required.update(ST / name for name in ("domains_by_spot.tsv", "domain_umap.tsv",
                                              "visium_geometry.tsv", "original_unrolling.tsv"))
    if SCORES_ONLY in steps or GOBLET in steps:
        required.add(ST / "state_scores.tsv")
    if GOBLET in steps:
        required.add(ST / "visium_geometry.tsv")
    if UNROLL + " --coordinates-only" in steps:
        required.update([ST / "tissue_labels.tsv", positions])
    if any(step.startswith(UNROLL) for step in steps):
        for r in manifest:
            base = ST / "transects" / r["sample_id"]
            if r["unroll"] == "TRUE" and not base.with_suffix(".zip").is_file():
                required.add(base.with_suffix(".csv"))
    return sorted(str(f) for f in required if not f.is_file())


def command(step):
    script, *args = step.split()
    if script.endswith(".R"):
        exe = os.getenv("RSCRIPT", "Rscript")
    elif script == SCENIC:
        exe = os.getenv("PYTHON_SCENIC", sys.executable)
    elif script in (L + "10_reference.py", L + "11_cell2location.py", L + "12_dz_b_cells.py") and not args:
        exe = os.getenv("PYTHON_ABUNDANCE", sys.executable)
    else:
        exe = sys.executable
    return [exe, script, *args]


def verify(profile, steps=()):
    # The first archive predates the original domain and unrolling exports.
    legacy = profile == "replay-v1"
    if legacy:
        profile = "replay"

    def check(ok, name):
        if not ok:
            raise SystemExit("Result differs from study reference for " + name)

    if profile in ("frequencies", "core", "replay", "all"):
        d = Path("results/lymphoid")
        check(len(rows(d / "focus_spots.csv")) == 934 and len(rows(d / "foci.csv")) == 93,
              "reviewed focus membership")
        p = rows(d / "permutation_tests.csv")
        expected = [22/6435, 266/6435, 2295/6435, 120/6435, 210/252, 336/3003]
        check(len(p) == len(expected) and all(math.isclose(float(r["p"]), v) for r, v in zip(p, expected)),
              "7C and S13C mouse permutations")
    if profile in ("smoke", "validation", "core", "replay", "all"):
        t = rows("results/validation/permeability/FITC_4h_Welch_test.csv")[0]
        for key, value in {"difference_ug_ml": 0.298104, "CI95_low_ug_ml": 0.060473,
                           "CI95_high_ug_ml": 0.535734, "p_unadjusted": 0.019503}.items():
            check(abs(float(t[key]) - value) < 1e-6, "7K " + key)
    if profile in ("replay", "iec"):
        a = Path("results/scrna_seq/audit")
        genes = rows(a / "S2_gene_audit.csv")
        check(len(genes) == 403 and all(r[key] == "True" for r in genes for key in
              ("reported", "recovered", "detection_match", "p_val_match", "p_val_adj_match")), "Table S2")
        counts = [r for r in rows(a / "DEG_threshold_audit.csv")
                  if float(r["abs_log2FC_gt"]) == .5 and r["comparison"] not in
                  ("IEC", "Krt13_Clu", "Krt13_Clu_WT_dominant")]
        check(len(counts) == 8 and all(r["matches_counts"] == "True" for r in counts), "Figure 3A")
        check(len(rows("results/scrna_seq/Fig3F_regulons.csv")) == 20, "Figure 3F")
    if profile in ("replay", "prism"):
        check(len(rows("results/validation/prism/mouse_values.csv")) == 420, "Prism measurement count")
    if profile in ("replay", "core"):
        p = rows(d / "abundance/mouse_only/dz_permutation.csv")[0]
        check((int(p["extreme"]), int(p["permutations"])) == (86, 3003), "7G")
        check(sum(int(r["n_methods"]) >= 2 for r in rows(d / "replay/Fig7H_overlap.csv")) == 47, "7H")
        check(len(rows(d / "replay/GO_BP.csv")) == 16221, "7I")
    if not legacy and profile in ("domains", "replay"):
        props = rows("results/spatial/replay/domains_by_mouse.csv")
        check(len(props) == 90 and sum(int(r["spots"]) for r in props) == 16446,
              "5G–I retained domain spots")
        summary = rows("results/spatial/replay/domains_summary.csv")
        for g, m in [("WT", .1892598), ("KO", .4606787)]:
            x = [r for r in summary if r["domain"] == "Distal Crypt Base" and r["genotype"] == g]
            check(len(x) == 1 and abs(float(x[0]["mean"]) - m) < 1e-6, "5H distal crypt base")
    if profile in ("registration", "replay", "domains", "profiles", "core"):
        qc = rows("results/spatial/registration_only/unroll_qc.csv")
        check(len(qc) == 6 and all(int(r["assigned"]) > 0 for r in qc), "six section registrations")
        if not legacy and profile in ("domains", "replay"):
            check(all(r["coordinates"] == "saved" for r in qc)
                  and sum(int(r["assigned"]) for r in qc) == 3250
                  and sum(int(r["with_domain"]) for r in qc) == 2988,
                  "6B saved coordinates and domain labels")
    folder = Path("results/spatial/scores_only")
    if SCORES_ONLY in steps:
        spots = rows(folder / "unrolled_scores.csv")
        check(len(spots) == sum(int(r["assigned"]) for r in qc), "unrolled spot count")
        bins = rows(folder / "score_bins_summary.csv")
        saved = all(r["coordinates"] == "saved" for r in qc)
        check(bins and all(1 <= int(r["n"]) <= 3 and math.isfinite(float(r["score"])) and
              (int(r["n"]) == 1 or math.isfinite(float(r["sem"]))) for r in bins),
              "6C and S11A mouse summaries")
        if saved:
            check(len(bins) == 360 and all(int(r["n"]) == 3 for r in bins),
                  "three mice per bin for saved coordinates")
        for stem in ("Fig6D_TAC", "FigS11D_Goblet"):
            cells = rows(folder / (stem + ".csv"))
            check(len(cells) > 0 and all(0 <= float(r["mean_score"]) <= 1 for r in cells), stem)
            if saved:
                check(len(cells) == 2704 and sum(int(r["n_spots"]) for r in cells) == 3211,
                      stem + " visible bins")
    if GOBLET in steps:
        mice = rows(folder / "FigS11C_Goblet_by_mouse.csv")
        test = rows(folder / "FigS11C_Welch.csv")[0]
        check(len(mice) == 15 and sum(int(r["n_spots"]) for r in mice) == 18505
              and (int(test["n_WT"]), int(test["n_KO"])) == (8, 7)
              and 0 <= float(test["p"]) <= 1, "S11C full-cohort recalculation")


def main():
    os.chdir(ROOT)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("profile", choices=list(PROFILES))
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--plan", action="store_true", help="Print commands without checking or running them")
    mode.add_argument("--check", action="store_true", help="Check input paths and interpreters only")
    parser.add_argument("--archived-iec", action="store_true",
                        help="Use the original IEC Seurat object in place of scRNA gene preprocessing")
    args = parser.parse_args()
    steps = PROFILES[args.profile]
    if args.profile == "replay":
        if (ST / "state_scores.tsv").is_file() or Path("data/PTBP1_replay_v3_SHA256.txt").is_file():
            steps = [*steps, SCORES_ONLY, GOBLET]
        else:
            print("No state_scores.tsv. Running the v2 replay without 6C–D or S11.", file=sys.stderr)
    if args.profile == "unroll" and (ST / "state_scores.tsv").is_file():
        steps = [s for s in steps if s != PREP]
    if args.archived_iec:
        if PREP not in steps or args.profile in ("all", "splicing"):
            parser.error("--archived-iec requires scrna, regulons or unroll with score transfer.")
        steps = [ARCHIVED if s == PREP else s for s in steps]
    cmds = [command(s) for s in steps]
    if args.plan:
        for cmd in cmds:
            print(shlex.join(cmd))
        return
    missing = missing_inputs(steps)
    missing += sorted({c[0] for c in cmds if not shutil.which(c[0])})
    missing += [c[1] for c in cmds if not Path(c[1]).is_file()]
    if missing:
        raise SystemExit("Missing inputs or interpreters (see workflow READMEs)\n  " + "\n  ".join(missing))
    if args.check:
        print("Input paths and interpreters located. Package versions and contents are unchecked.")
        return
    for i, cmd in enumerate(cmds, 1):
        print(f"[{i}/{len(cmds)}] {shlex.join(cmd)}", flush=True)
        env = os.environ.copy()
        env["PATH"] = str(Path(shutil.which(cmd[0])).absolute().parent) + os.pathsep + env.get("PATH", "")
        result = subprocess.run(cmd, env=env)
        if result.returncode:
            raise SystemExit(f"Stopped at {cmd[1]} (exit {result.returncode})")
    verify(args.profile, steps)
    print(f"{args.profile} finished. See results/ for plots and tables.")


if __name__ == "__main__":
    main()
