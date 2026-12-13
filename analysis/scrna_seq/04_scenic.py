"""Extract the original pySCENIC loom, or perform a fresh inference from IEC counts."""

import argparse
import csv
from pathlib import Path
import shutil
import subprocess

import h5py
import numpy as np

DATA = Path("data/scrna_seq")
RESULTS = Path("results/scrna_seq")


def infer(workers):
    """Reconstructed upstream path for cases where the original loom is unavailable."""
    refs = DATA / "cistarget"
    tfs = refs / "tfs.txt"
    motifs = refs / "motifs.tbl"
    rankings = sorted(refs.glob("*.feather"))
    if not (tfs.is_file() and motifs.is_file() and rankings):
        raise FileNotFoundError(
            f"Supply {DATA / 'pyscenic_output.loom'} or mouse tfs.txt, motifs.tbl "
            f"and cisTarget *.feather rankings in {refs}."
        )
    exe = shutil.which("pyscenic")
    if not exe:
        raise RuntimeError("Activate the pySCENIC environment before inference.")
    import loompy
    from scipy.io import mmread

    x = mmread(RESULTS / "iec_counts.mtx").tocsc()
    cells = (RESULTS / "iec_cells.txt").read_text().splitlines()
    genes = (RESULTS / "iec_genes.txt").read_text().splitlines()
    if x.shape != (len(genes), len(cells)):
        raise ValueError("The IEC matrix and labels do not agree. Rerun 01_preprocess.R.")
    raw = RESULTS / "iec.loom"
    graph = RESULTS / "adjacencies.tsv"
    modules = RESULTS / "regulons.csv"
    result = RESULTS / "pyscenic_output.loom"
    loompy.create(str(raw), x, {"Gene": np.asarray(genes)}, {"CellID": np.asarray(cells)})
    for args in [
        ["grn", raw, tfs, "--seed", "2025", "--output", graph],
        ["ctx", graph, *rankings, "--annotations_fname", motifs,
         "--expression_mtx_fname", raw, "--output", modules],
        ["aucell", raw, modules, "--seed", "2025", "--output", result],
    ]:
        subprocess.run([exe, *map(str, args), "--num_workers", str(workers)], check=True)
    return result


def extract(path, output):
    """Orient both output tables by the same regulon names, preserving cell IDs."""
    with h5py.File(path, "r") as h:
        cells = h["col_attrs/CellID"].asstr()[:].ravel()
        genes = h["row_attrs/Gene"].asstr()[:].ravel()
        auc = h["col_attrs/RegulonsAUC"][:].ravel()
        targets = h["row_attrs/Regulons"][:].ravel()
    regulons = auc.dtype.names
    if not regulons or set(regulons) != set(targets.dtype.names or ()):
        raise ValueError("Expected matching regulon fields for AUC and membership.")
    if len(cells) != len(auc) or len(set(cells)) != len(cells) or len(genes) != len(targets):
        raise ValueError("Invalid or duplicate identifiers in the loom file.")
    if any(not np.isfinite(auc[r]).all() for r in regulons):
        raise ValueError("Non-finite AUC detected.")
    with (output / "regulon_auc.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["cell", *regulons])
        writer.writerows(zip(cells, *(auc[r] for r in regulons)))
    with (output / "regulon_targets.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["regulon", "gene"])
        for name in regulons:
            writer.writerows((name, gene) for gene in genes[targets[name] != 0])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    RESULTS.mkdir(parents=True, exist_ok=True)
    source = DATA / "pyscenic_output.loom"
    if not source.is_file():
        source = infer(args.workers)
    extract(source, RESULTS)
    (RESULTS / "scenic_source.txt").write_text(str(source) + "\n")


if __name__ == "__main__":
    main()
