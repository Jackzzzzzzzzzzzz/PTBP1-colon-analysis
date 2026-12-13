"""Align the six SRA libraries or build the shared GENCODE vM25 STAR index."""
import argparse
import csv
import gzip
from pathlib import Path
import shlex
import subprocess

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/scrna_seq"
INDEX = DATA / "star_index"
GTF = DATA / "gencode.vM25.annotation.gtf"
FASTA = DATA / "GRCm38.p6.genome.fa"
WHITELIST = DATA / "3M-february-2018.txt"


def run(argv, plan, cwd=ROOT):
    print(f"[{cwd}] {shlex.join(list(map(str, argv)))}", flush=True)
    if not plan:
        cwd.mkdir(parents=True, exist_ok=True)
        subprocess.run(argv, cwd=cwd, check=True)


def require(*paths):
    for path in paths:
        if not path.is_file() or not path.stat().st_size:
            raise SystemExit(f"Missing or empty input: {path}")


def empty_output(folder):
    if folder.is_symlink() or (folder.exists() and (not folder.is_dir() or any(folder.iterdir()))):
        raise SystemExit(f"Refusing to overwrite {folder}. Check prior results or select another sample.")


def check_pair(cdna, barcode):
    """Catch transposed reads and mismatched lanes before a long alignment."""
    def first_reads(path):
        opener = gzip.open if path.suffix == ".gz" else open
        with opener(path, "rt", encoding="ascii") as fh:
            reads = []
            for _ in range(32):
                name = fh.readline()
                if not name:
                    break
                seq, plus, qual = [fh.readline().rstrip() for _ in range(3)]
                if not (name.startswith("@") and seq and plus.startswith("+") and len(seq) == len(qual)):
                    raise SystemExit(f"Invalid FASTQ record in {path}")
                reads.append((name.split()[0].split("/")[0], len(seq)))
            return reads
    a, b = first_reads(cdna), first_reads(barcode)
    if not a or [r[0] for r in a] != [r[0] for r in b]:
        raise SystemExit(f"Check FASTQ pairing: {cdna}, {barcode}")
    if any(n != 28 for _, n in b) or any(n <= 28 for _, n in a):
        raise SystemExit(f"Expected cDNA then a 28-base barcode/UMI read. Inspect {cdna} and {barcode}.")


def align(name, pairs, whitelist, dest, args, *, spatial=False):
    """Keep Solo.out and its sibling SJ.out.tab together so feature links stay valid."""
    folder = dest.parent / "alignments" / name
    prefix = str(folder) + ("/" if spatial else "/" + name)
    solo = Path(prefix + "Solo.out")
    if not args.plan:
        empty_output(folder)
        if dest.exists() or dest.is_symlink():
            raise SystemExit(f"Refusing to replace {dest}")
        require(args.index / "Genome", args.index / "SA", args.index / "SAindex", whitelist)
        for pair in pairs:
            require(*pair)
            check_pair(*pair)
        folder.mkdir(parents=True, exist_ok=True)
    if any("," in str(f) for pair in pairs for f in pair):
        raise SystemExit("STAR uses commas between lanes. Remove commas from FASTQ paths.")
    reads = [",".join(str(p) for p in lane) for lane in zip(*pairs)]
    cmd = ["STAR", "--runThreadN", str(args.threads), "--genomeDir", args.index,
           "--readFilesIn", *reads, "--outFileNamePrefix", prefix,
           "--soloType", "CB_UMI_Simple", "--soloCBstart", "1", "--soloCBlen", "16",
           "--soloUMIstart", "17", "--soloUMIlen", "12", "--soloCBwhitelist", whitelist,
           "--soloFeatures", "Gene", "SJ"]
    if spatial:
        cmd += ["--readFilesCommand", "zcat", "--soloBarcodeMate", "0", "--soloCellFilter", "None"]
    else:
        cmd += ["--outSAMtype", "BAM", "SortedByCoordinate"]
    run(cmd, args.plan)
    print(f"Link {dest} -> {solo}", flush=True)
    if not args.plan:
        for matrix in ("Gene/raw" if spatial else "Gene/filtered", "SJ/raw"):
            require(*(solo / matrix / f for f in ("features.tsv", "barcodes.tsv", "matrix.mtx")))
        dest.symlink_to(solo.relative_to(dest.parent), target_is_directory=True)


def options(parser, samples):
    parser.add_argument("--sample", choices=samples, help="Process one final sample ID (default all).")
    parser.add_argument("--threads", type=int, default=8, help="CPUs allocated for this job.")
    parser.add_argument("--index", type=lambda x: Path(x).expanduser().resolve(), default=INDEX)
    parser.add_argument("--plan", action="store_true", help="Print commands without writing or running.")
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("Specify a positive number of threads.")
    return args


def main():
    with (ROOT / "metadata/scrna.tsv").open() as f:
        runs = {row["sample_id"]: row["sra_run"] for row in csv.DictReader(f, delimiter="\t")}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["index", "fastq", "align", "both"],
                        help="both = fastq and align using an existing STAR index")
    parser.add_argument("--overhang", type=int, help="Optional sjdbOverhang for a new index.")
    args = options(parser, runs)
    if args.stage == "index":
        if args.sample:
            parser.error("The index is shared. Omit --sample.")
        if not args.plan:
            empty_output(args.index)
            require(FASTA, GTF)
            args.index.mkdir(parents=True, exist_ok=True)
        cmd = ["STAR", "--runMode", "genomeGenerate", "--genomeDir", args.index,
               "--genomeFastaFiles", FASTA, "--sjdbGTFfile", GTF, "--runThreadN", str(args.threads)]
        if args.overhang is not None:
            if args.overhang < 1:
                parser.error("Specify a positive overhang.")
            cmd += ["--sjdbOverhang", str(args.overhang)]
        run(cmd, args.plan, args.index)
        return
    if args.overhang is not None:
        parser.error("--overhang only applies to index construction.")
    for sample, accession in runs.items():
        if args.sample and sample != args.sample:
            continue
        folder = DATA / "fastq" / accession
        if args.stage in ("fastq", "both"):
            if not args.plan:
                empty_output(folder)
                if args.stage == "both":
                    require(args.index / "Genome", WHITELIST)
                    empty_output(DATA / sample)
                (folder / "tmp").mkdir(parents=True, exist_ok=True)
            run(["fasterq-dump", accession, "--include-technical", "--split-files", "--threads",
                 str(args.threads), "--progress", "--temp", "./tmp"], args.plan, folder)
        if args.stage in ("align", "both"):
            # Retaining technical reads gives the study's _3 (cDNA), _2 (CB + UMI) layout.
            pair = (folder / f"{accession}_3.fastq", folder / f"{accession}_2.fastq")
            align(accession, [pair], WHITELIST, DATA / sample, args)


if __name__ == "__main__":
    main()
