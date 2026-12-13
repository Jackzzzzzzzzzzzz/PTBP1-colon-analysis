"""Space Ranger count and separate STARsolo junction analysis for retained Visium libraries."""
import argparse
import csv
import gzip
from pathlib import Path
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scrna_seq"))
from starsolo import ROOT, align, check_pair, options, require, run

DATA = ROOT / "data/spatial"


def inputs(raw, sample, library, plan):
    """Resolve one FASTQ set. Never assign genotype from a raw filename."""
    folders = [raw / (prefix + name) for name in (library, sample) for prefix in ("Sample_", "")]
    found = [folder for folder in folders if folder.is_dir()]
    if not found and plan:
        found = [folders[0]]
    if len(found) != 1:
        raise SystemExit(f"Expected one folder for {sample}. Checked {folders}")
    folder = found[0]
    names = [name for name in (library, sample) if any(folder.glob(name + "_*_R[12]_*.fastq.gz"))]
    if not names and plan:
        # Only for printing a plan before staging the data.
        return folder, library, [(folder / f"{library}_*_R2_*.fastq.gz", folder / f"{library}_*_R1_*.fastq.gz")]
    if len(names) != 1:
        raise SystemExit(f"Check FASTQ prefixes in {folder}. Expected {library} or {sample}.")
    name = names[0]
    reads = [sorted(folder.glob(f"{name}_*_R{i}_*.fastq.gz")) for i in (2, 1)]
    expected = [f.with_name(f.name.replace("_R2_", "_R1_")) for f in reads[0]]
    if not expected or expected != reads[1]:
        raise SystemExit(f"R1 and R2 FASTQs do not match in {folder}. Check all lane and chunk names.")
    return folder, name, list(zip(*reads))


def whitelist(outs, dest, plan):
    """Read the original filtered barcodes from MEX or the corresponding GEO H5."""
    barcodes = outs / "filtered_feature_bc_matrix/barcodes.tsv.gz"
    h5 = outs / "filtered_feature_bc_matrix.h5"
    if plan:
        print(f"Write {dest} from {barcodes} or {h5} (strip terminal -1).")
        return
    if barcodes.is_file():
        with gzip.open(barcodes, "rt") as f:
            ids = [line.strip() for line in f]
    else:
        require(h5)
        import h5py
        with h5py.File(h5) as f:
            ids = list(f["matrix/barcodes"].asstr()[:])
    ids = [s.removesuffix("-1") for s in ids]
    if not ids or len(set(ids)) != len(ids) or not all(re.fullmatch("[ACGT]{16}", s) for s in ids):
        raise SystemExit(f"Expected unique 16-base tissue barcodes from {outs}")
    text = "\n".join(ids) + "\n"
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists():
        if dest.read_text() != text:
            raise SystemExit(f"Existing whitelist differs from {outs}. Check the input library.")
        return
    with dest.open("x") as f:
        f.write(text)


def main():
    with (ROOT / "metadata/visium.tsv").open() as f:
        libs = {row["sample_id"]: row["raw_library"] for row in csv.DictReader(f, delimiter="\t")}
    if len(libs) != 15 or len(set(libs.values())) != 15 or "KO_691" in libs:
        raise SystemExit("Expected the 15 retained Visium libraries.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["count", "junctions", "both"])
    parser.add_argument("--raw", type=Path, default=DATA / "fastq")
    parser.add_argument("--transcriptome", type=Path, default=DATA / "refdata-gex-mm10-2020-A")
    parser.add_argument("--memory", type=int, default=64, help="Space Ranger local memory in GB.")
    args = options(parser, libs)
    if args.memory < 1:
        parser.error("Specify positive memory.")
    for sample, original in libs.items():
        if args.sample and args.sample != sample:
            continue
        folder, name, pairs = inputs(args.raw.resolve(), sample, original, args.plan)
        outs = DATA / sample / "outs"
        print(f"{original} -> {sample}", flush=True)
        if args.stage in ("count", "both"):
            ref = args.transcriptome.resolve()
            images = [folder / f"Sample_{n}.{ext}" for n in (original, sample) for ext in ("tif", "tiff")]
            found = [f for f in images if f.is_file()]
            if not found and args.plan:
                found = [images[0]]
            if len(found) != 1:
                raise SystemExit(f"Expected one original tissue TIFF. Checked {images}")
            if not args.plan:
                if outs.parent.exists() or outs.parent.is_symlink():
                    raise SystemExit(f"Refusing to replace {outs.parent}. Use junctions for existing counts.")
                require(found[0], ref / "reference.json")
                for pair in pairs:
                    check_pair(*pair)
            run(["spaceranger", "count", f"--id={sample}", f"--transcriptome={ref}",
                 f"--fastqs={folder}", f"--sample={name}", f"--image={found[0]}",
                 "--unknown-slide=visium-1", "--create-bam=true", f"--localcores={args.threads}",
                 f"--localmem={args.memory}"], args.plan, DATA)
            if not args.plan:
                require(outs / "filtered_feature_bc_matrix.h5", outs / "spatial/tissue_positions.csv",
                        outs / "spatial/scalefactors_json.json")
        if args.stage in ("junctions", "both"):
            dest = DATA / "starsolo" / sample
            white = dest.parent / "whitelists" / f"{sample}.txt"
            whitelist(outs, white, args.plan)
            align(sample, pairs, white, dest, args, spatial=True)


if __name__ == "__main__":
    main()
