# PTBP1 colon analysis

Analysis and figure code for Zhang et al., **Loss of the RNA-binding protein PTBP1 in intestinal epithelial cells disrupts spatial organization of the mouse colonic mucosa**. [Read the preprint](https://doi.org/10.64898/2026.12.07.771985).

The study compares mice with intestinal epithelial *Ptbp1* deletion (KO) and controls (WT). The scripts cover the single-cell, Visium, lymphoid and experimental analyses. Each step reads named inputs and saves its outputs to disk. Run commands from the repository root.

## Start with an example

With Python 3 and R on your PATH, run

```sh
python run.py smoke
```

This reproduces Figure 7K from the original self-contained FITC–dextran script. It exports the calibration, mouse-level concentrations and Welch test and checks the plasma difference of 0.298 µg/mL (95% CI 0.060–0.536). No study download or add-on package is required.

## Find an analysis

| Directory | Main figures | Contents |
| --- | --- | --- |
| [Single-cell RNA sequencing](analysis/scrna_seq/README.md) | 2–4 | IEC annotation, cell-state frequencies, regional and crypt-depth scores, trajectory, differential expression, regulons, [junctions and CLIP](analysis/scrna_seq/SPLICING.md) |
| [Spatial transcriptomics](analysis/spatial/README.md) | 5–6 | Tissue and epithelial domains, expression, enrichment, splice junctions, label transfer, [unrolling and co-expression](analysis/spatial/UNROLLING.md) |
| [Lymphoid structures](analysis/lymphoid/README.md) | 7A–J | Foci, compartments, pseudobulk analysis, [cell2location](analysis/lymphoid/ABUNDANCE.md) and [surrounding tissue](analysis/lymphoid/RINGS.md) |
| [Experimental validation](analysis/validation/README.md) | 1, 3, 6E, 7K | Mouse phenotypes, histology, qPCR, immunofluorescence, Western blotting, permeability and supplementary-table checks |

## Start from SRA or Visium reads

The [alignment guide](analysis/scrna_seq/ALIGNMENT.md) connects six single-cell SRA runs and 15 retained Visium libraries to the analysis scripts. STARsolo generates single-cell gene and splice-junction counts. Space Ranger generates Visium expression matrices and coordinates. A second STARsolo workflow counts spatial junctions with the filtered barcodes from each section. Existing matrices can be used directly.

## Reproduce figures from saved inputs

The [input guide](metadata/README.md) describes the archived tables, sparse matrix, coordinates and images. These are distributed separately from the scripts. Place the extracted `data/` folder beside `run.py`. Follow [software setup](environments/README.md) for Python 3.12, R and the optional R image reader.

```sh
python -m pip install -r environments/replay.txt
python run.py replay --check
python run.py replay
```

With the v3 inputs, the replay runs 19 steps and writes 73 PDFs, estimates and audit tables under `results/`. The PDFs include separate panels, section checks and alternate views of the same data. The original figure layouts, manual schematics, microscopy crops and slide annotations are outside the workflow. With the older v2 inputs, the same command runs 17 steps and generates 65 PDFs.

- The [IEC replay](analysis/scrna_seq/SCRNA_REPLAY.md) recomputes gene tests from the saved SCT assay. It recovers all 403 pooled genes in Table S2 and both directional counts for all eight Figure 3A rows. The Krt13⁺Clu⁺ row compares two states across genotypes. The genotype-restricted analysis is retained separately.
- The measurement replay uses 420 observations from six Prism projects. PTBP1 nuclear intensity (1K) and qPCR (3D, S4C) require the additional measurements in the [assay guide](analysis/validation/README.md#optional-reconstruction-from-assay-measurements).
- The [spatial replay](analysis/spatial/DOMAINS.md) uses the recorded H&E scales and domain labels for 5G–I. The default 5H shows mouse means and SD. Its optional propeller test requires R and speckle. The [unrolling replay](analysis/spatial/UNROLLING.md) checks the six transect files against the saved map and reproduces 2,988 domain markers in 6B.
- The [unrolled cell-state profiles and maps](analysis/spatial/UNROLLING.md#standalone-state-profiles) reproduce the displayed curves and hexagon colors in 6C–D and S11A,D. The [S11B–C recalculation](analysis/spatial/README.md#goblet-scores-across-15-mice) uses the full cohort. The historical scores for these two panels remain unconfirmed.
- The lymphoid frequency analysis checks 93 foci across 15 sections and six exact permutation comparisons.
- The Table S1–S6 checks redraw summaries from the workbook. Recomputing junction usage requires STARsolo junction matrices. The B-cell comparison starts from mouse-level posterior summaries. Spatial detection and enrichment use saved per-mouse tests and GO margins. See the corresponding guides for fresh fits.

## Run selected workflows

`python run.py PROFILE --plan` prints the commands. `--check` tests input paths and interpreters. It does not load large data or check package versions. Omit the flag to run. Each step starts a new R or Python process. The runner stops on failure. Reruns can replace results with the same names, so keep separate output copies for different inputs.

| Profile | Starting point |
| --- | --- |
| `smoke`, `tables`, `prism`, `iec` | Included example, submitted workbook, tidy mouse measurements or archived IEC inputs, respectively |
| `frequencies` | Two local C022 tables for 7C and S13C |
| `registration`, `core`, `replay` | Six transects alone with spot coordinates and tissue labels, the workbook and spatial summaries, or the complete replay inputs |
| `replay-v1` | Original replay archive without the five spatial exports added in v2 |
| `domains` | Reviewed 5G–I and 6B with saved domain labels, geometry and unrolled coordinates |
| `profiles` | Registration inputs plus `data/spatial/state_scores.tsv` for 6C–D and S11A,D |
| `goblet` | State scores and Visium geometry for the two section maps and the 15-mouse S11B–C recalculation |
| `scrna`, `regulons` | Six STARsolo filtered gene matrices. Add `--archived-iec` to start from the annotated IEC Seurat object. Regulons also require the original loom or cisTarget references. |
| `spatial`, `lymphoid` | Space Ranger outputs or archived filtered counts and coordinates |
| `unroll`, `wgcna` | Spatial inputs and six transect files. State transfer in `unroll` also needs the single-cell reference unless saved scores are provided. |
| `splicing` | Single-cell and spatial gene and junction matrices, GENCODE vM25 and the PTBP1 CLIP export |
| `abundance` | Chen reference and 15 Visium H5 matrices for a fresh model fit |
| `rings` | Filtered count matrix and archived coordinates for new spatial tests |
| `validation` | Per-assay measurement CSVs and the included FITC assay |
| `all` | Full analysis from processed matrices and all assay CSVs. Includes cross-platform overlaps and computationally intensive model fitting. |

Use `python run.py all --plan` to inspect the full run order. The `all` profile starts after [alignment](analysis/scrna_seq/ALIGNMENT.md) and image quantification. The complete raw-input workflow has not been executed end to end with every original file. Refit cluster labels, stochastic results, database releases and manual selections require review against the provided checkpoints.

## Data access

- Single-cell RNA sequencing, three mice per genotype — [BioProject PRJNA1027348](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1027348).
- Visium, eight WT and seven KO sections retained — [GEO GSE352550](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE352550) and [BioProject PRJNA1552152](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1552152). Access follows the deposit release schedule.

The [single-cell manifest](metadata/scrna.tsv) maps the six SRA runs to mice. The [Visium manifest](metadata/visium.tsv) maps raw library names to final analysis IDs and identifies the three WT and three KO mice used for unrolling. Public sequencing deposits and derived figure inputs have different file formats. See each analysis guide for the expected files.

