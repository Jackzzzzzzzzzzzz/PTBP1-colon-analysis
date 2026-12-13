# PTBP1 and spatial organization of the mouse colon

This repository contains the R and Python code for a study of intestinal epithelial *Ptbp1* deletion in mice. The analyses combine single-cell RNA sequencing and Visium spatial transcriptomics to map epithelial cell states along the length of the colon and from crypt base to surface. They also characterize lymphoid structures and gene expression in the surrounding mucosa.

**Preprint** · Zhang R, et al. [Loss of the RNA-binding protein PTBP1 in intestinal epithelial cells disrupts spatial organization of the mouse colonic mucosa](https://doi.org/10.64898/2026.12.07.771985). *bioRxiv* (2026).

## Figure guide

| Analysis | Main figures | Methods and outputs |
| --- | --- | --- |
| [Single-cell RNA sequencing](analysis/scrna_seq/README.md) | 2–4 | Epithelial cell states, trajectories, differential expression, regulon activity, [splice junctions and CLIP overlap](analysis/scrna_seq/SPLICING.md) |
| [Spatial transcriptomics](analysis/spatial/README.md) | 5–6 | [Epithelial domains](analysis/spatial/DOMAINS.md), gene set enrichment, [spatial unrolling and co-expression](analysis/spatial/UNROLLING.md), goblet cell scores |
| [Lymphoid structures](analysis/lymphoid/README.md) | 7A–J | Lymphoid foci, tissue compartments, [cell abundance](analysis/lymphoid/ABUNDANCE.md) and [spatial gene expression around lymphoid structures](analysis/lymphoid/RINGS.md) |
| [Experimental validation](analysis/validation/README.md) | 1, 3, 6E, 7K | Mouse phenotypes, histology, qPCR, immunofluorescence, western blotting and intestinal permeability |

Each guide describes the inputs, analysis steps and outputs for the main and supplementary figures.

## Quick start

Run the commands from the repository root with `python` (Python 3) and `Rscript` on your `PATH`. The Figure 7K example includes the fluorescence measurements and calibration standards. It requires no extra packages or data downloads.

```sh
python run.py smoke
```

The script writes the plot, calibration parameters, mouse-level concentrations and Welch test to `results/validation/permeability/`. At four hours, the expected mean difference in plasma FITC–dextran concentration between knockout (KO) and wild-type (WT) mice is **0.298 µg/mL** (KO minus WT, 95% CI 0.060–0.536).

## Reproduce figures from saved inputs

The `replay` workflow generates selected figure panels and statistical tables from archived matrices, annotations, coordinates and assay measurements. These inputs are separate from the GitHub repository and the sequencing deposits.

1. Follow the [software setup guide](environments/README.md#short-runs-and-figure-replay) for Python 3.12 and R.
2. Arrange the files under `data/` beside [run.py](run.py) as described in the [input guide](metadata/README.md#inputs-for-replay).
3. Check the inputs and run the workflow.

```sh
python run.py replay --check
python run.py replay
```

With the v3 inputs, the 19-step workflow writes individual panels, section maps and statistical tables under `results/`. The final figure layouts and slide annotations were prepared separately.

### Run a single analysis

Choose a profile to generate just the outputs you need. For example, `profiles` produces the unrolled cell-state plots for Figures 6C–D and S11A,D.

```sh
python run.py profiles --plan
python run.py profiles --check
python run.py profiles
```

Use `--plan` to preview commands and `--check` to verify input paths and interpreters. Check package versions separately. Run `python run.py --help` for the complete list of profiles. Rerunning a profile can overwrite its previous outputs.

| Profile | Starting material |
| --- | --- |
| `iec` | Archived single-cell expression matrix, cell annotations, regulon scores and supplementary workbook |
| `domains`, `registration`, `profiles`, `goblet` | Spatial coordinates and the labels, transects or prediction scores specified in the [spatial guide](analysis/spatial/README.md) |
| `frequencies` | [Reviewed lymphoid focus assignments and classifications](analysis/lymphoid/README.md#reviewed-inputs) |
| `prism` | [Mouse measurements exported from Prism](analysis/validation/README.md#figures-1-3-6e-and-s4--replay-from-prism) |
| `tables` | [Supplementary workbook](analysis/validation/README.md#submitted-tables) |
| `validation` | [Individual assay measurements](analysis/validation/README.md#optional-reconstruction-from-assay-measurements) and the included FITC–dextran example |

## Reanalyze sequencing data

The [alignment guide](analysis/scrna_seq/ALIGNMENT.md) covers SRA retrieval, STARsolo gene and splice-junction counts, and Space Ranger processing. If you already have count matrices, start with the relevant analysis guide above.

| Dataset | Study design | Accession and sample identifiers |
| --- | --- | --- |
| Single-cell RNA sequencing | 3 WT and 3 KO mice | [PRJNA1027348](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1027348) · [SRA runs](metadata/scrna.tsv) |
| Visium spatial transcriptomics | 8 WT and 7 KO mice, including 3 per genotype for unrolling | [GSE352550](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE352550) · [PRJNA1552152](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1552152) · [Section identifiers](metadata/visium.tsv) |

Access to sequencing files follows each repository’s release schedule.
For analysis from processed matrices, set up the [R and Python environments](environments/README.md#reanalysis-in-r). Run `python run.py all --plan` to inspect the analysis order after alignment and image quantification. The full workflow also requires assay measurements, reference files and annotations described in the individual guides.
