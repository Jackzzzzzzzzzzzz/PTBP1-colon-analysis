# From sequencing reads to count matrices

Use these steps to rebuild the inputs for the [single-cell](README.md), [Visium](../spatial/README.md) and [splice-junction](SPLICING.md) analyses. Skip any stage for which you already have the matching outputs. The [figure replay](../../README.md#reproduce-figures-from-saved-inputs) uses archived tables and matrices and requires no aligner.

## Choose a starting point

| Available inputs | Next step |
| --- | --- |
| Six scRNA-seq SRA accessions | Build or supply the STAR index, then run `starsolo.py both` |
| Original scRNA-seq FASTQs with technical reads retained | Run `starsolo.py align` with the same index and 10x whitelist |
| Visium FASTQs and original tissue TIFFs | Run `00_visium.py count` for expression and coordinates, or `both` to include junctions |
| Visium filtered H5 matrices and matching spatial directories | Proceed directly to [tissue analysis](../spatial/README.md). Add FASTQs and run `00_visium.py junctions` only for splice analysis |

Use a Linux host with Python 3.12 and symbolic link support. Put the required executables on PATH. The scripts call STAR 2.7.11b, the SRA Toolkit's `fasterq-dump` and Space Ranger 3.0.1 for the relevant stages. Spatial junctions also use `zcat` and, when reading H5 barcodes, [h5py](../../environments/replay.txt). Allow space for FASTQs, temporary files, alignments and both matrix types. Set `--threads` to the available CPU allocation and `--memory` for Space Ranger in GB. Defaults are 8 threads and 64 GB for Space Ranger.

Start at the repository root. These examples print the planned commands without downloading or changing files. The example wildcards stand for lane files when FASTQs are absent.

```sh
python analysis/scrna_seq/starsolo.py both --sample KO3 --plan
python analysis/spatial/00_visium.py count --sample WT_678 --plan
python analysis/spatial/00_visium.py junctions --sample KO_685 --plan
```

Omit `--plan` to execute. Omit `--sample` to process the full manifest in order. The scripts refuse to replace existing run directories. After a partial run, select just the remaining samples. Keep failed directories for diagnosis and move them aside before retrying.

## 1. STAR reference for the two junction workflows

An existing mm10 STAR index with GENCODE vM25 can be supplied with `--index /path/to/star_index`. Otherwise, place the uncompressed [GENCODE mouse M25](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/) files `GRCm38.p6.genome.fa` and `gencode.vM25.annotation.gtf` in `data/scrna_seq/` and run once.

```sh
python analysis/scrna_seq/starsolo.py index
```

The new index goes in `data/scrna_seq/star_index/`. The original index build log was unavailable. This recipe uses STAR defaults unless you supply a known `--overhang` value for `sjdbOverhang`. Keep the GTF for MARVEL. Space Ranger count uses its own reference.

## 2. Single-cell reads from SRA

The [six-run manifest](../../metadata/scrna.tsv) links the mouse names to [PRJNA1027348](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1027348). Place the decompressed 10x v3 whitelist `3M-february-2018.txt` in `data/scrna_seq/`. With SRA access and an existing index, run

```sh
python analysis/scrna_seq/starsolo.py both
```

The separate stages are `fastq` and `align`. The export uses `fasterq-dump --include-technical --split-files`. In this study's layout, `data/scrna_seq/fastq/<SRR>/<SRR>_3.fastq` is cDNA and `<SRR>_2.fastq` is the barcode and UMI read. STAR receives them in that order. Check the read layout before using files exported any other way.

Both the Seurat import and junction matrix combine script read folders named like `SRR26373169Solo.out`. The STAR command with `--soloFeatures Gene SJ` and an accession prefix without a trailing underscore produces this layout and both required feature types. The run uses `CB_UMI_Simple`, bases 1–16 for the barcode and 17–28 for the UMI, and coordinate-sorted BAM output.

Each `data/scrna_seq/<sample_id>` links to `alignments/<SRR>/<SRR>Solo.out` under that folder's parent. Seurat uses `Gene/filtered/` and junction analysis uses `SJ/raw/`. The separate [cell2location reference](../lymphoid/ABUNDANCE.md) has different inputs.

## 3. Visium expression, registration and junctions

Use the [15 retained libraries](../../metadata/visium.tsv). KO_691 was excluded during QC. Match original FASTQ prefixes to final analysis IDs using the manifest. Two names changed genotype prefixes, `KO4_686` maps to `WT_686` and `WT4_711` maps to `KO_711`. Always use the final ID with `--sample`. The wrapper passes the actual FASTQ prefix to Space Ranger.

Stage each library in its own folder. For example, the files for the first lane of WT_678 are

```text
data/spatial/fastq/Sample_WT2_678/WT2_678_S1_L001_R1_001.fastq.gz
data/spatial/fastq/Sample_WT2_678/WT2_678_S1_L001_R2_001.fastq.gz
data/spatial/fastq/Sample_WT2_678/Sample_WT2_678.tif
```

Include all matching R1 and R2 lane pairs. Original or final sample names are accepted, with an optional `Sample_` prefix on directories. Use `--raw` to set the parent directory. If an archive uses accession-only names, restore the lane and read names from its sample metadata first.

**Expression and coordinates.** Put the 10x reference at `data/spatial/refdata-gex-mm10-2020-A/` or pass `--transcriptome`. The original tissue TIFF is required for a new count. The H&E display PNG in the figure replay is downsampled. The individual count template used `--unknown-slide=visium-1` and `--create-bam=true`.

```sh
python analysis/spatial/00_visium.py count
```

To use existing processed data instead, place each filtered matrix at `data/spatial/<sample_id>/outs/filtered_feature_bc_matrix.h5` and extract the matching spatial files directly under `outs/spatial/`. See the [additional gene and tissue inputs](../spatial/README.md#inputs-for-the-first-step) before continuing.

**Splice junctions.** With the STAR index, FASTQs and filtered barcodes for the same library, run

```sh
python analysis/spatial/00_visium.py junctions
```

The script reads `outs/filtered_feature_bc_matrix/barcodes.tsv.gz` or the equivalent barcodes from the H5 file, removes the terminal `-1` and checks for unique 16-base sequences. STAR receives paired lane lists in R2, R1 order, the section-specific whitelist, `--soloBarcodeMate 0 --soloCellFilter None --soloFeatures Gene SJ` and the same barcode and UMI positions as above. The link `data/spatial/starsolo/<sample_id>/` exposes `Gene/raw/` and `SJ/raw/`. Keep the full STAR output when moving files so that linked SJ features remain readable.

## 4. Check inputs and continue

```sh
python run.py scrna --check
python run.py spatial --check
python run.py splicing --check
```

Run the relevant command without `--check` after staging the other inputs in its analysis guide. The wrappers check paired FASTQ names and the first 32 records per pair, then verify expected output paths. They do not assess alignment quality. Inspect the STAR logs and Space Ranger web summaries before using a new alignment.

The settings above reconstruct the recorded workflow from supplementary methods S6, S9 and S10, the downstream input paths, a per-library Space Ranger job and the STARsolo commands for a nine-library batch and an intact section. The same spatial settings are applied across the retained libraries. Individual run logs were unavailable for confirming every flag. Simulated command-line tests covered all sample mappings, lane pairing, both barcode sources and output links. The sequencing reads have not been realigned as part of this code release.
