# Lymphoid structures and spatial compartments

Figures 7A–F and S13–S15 correspond to Supplementary Methods S13–S14. For the single-cell reference and B-cell abundance (Figure 7G and S12), see [ABUNDANCE.md](ABUNDANCE.md). For the tissue surrounding lymphoid structures (Figure 7H–J and S16), see [RINGS.md](RINGS.md).

## Run from the repository root

```sh
Rscript analysis/lymphoid/01_frequencies.R
Rscript analysis/lymphoid/02_reconstruct.R
Rscript analysis/lymphoid/03_figures.R
Rscript analysis/lymphoid/04_hallmarks.R
```

Step 01 runs in base R with the two reviewed tables under `data/lymphoid/` and the included reference settings. Steps 02 and 03 also require `results/spatial/tissue.rds` from [the whole-tissue workflow](../spatial/01_tissue.R). Use Seurat 5, SeuratObject, Matrix, RANN, igraph, uwot and ggplot2. Seurat 5.4.0 supports the optional native igraph Leiden refit.

- Step 03 uses the png package for overlays when Space Ranger positions and `data/spatial/<sample_id>/outs/spatial/tissue_lowres_image.png` are available. With archived coordinates alone, it draws the same annotations on a spot map. All 15 sections are saved individually. Presentation crops and hand-drawn zone boundaries are omitted.
- Step 04 requires fgsea and either msigdbr with the `collection` argument and internet access, or `data/lymphoid/hallmark.rds`. The latter is a named list of 50 `HALLMARK_*` sets containing mouse gene symbols. The script saves the exact collection used as `Hallmark_mouse_gene_sets_used.rds`. A different database release can change enrichment results.

## What the scripts reproduce

Outputs are under `results/lymphoid/`. Compare the CSV files before interpreting any differences in the plots.

| Step | Figures | Outputs and study checks |
| --- | --- | --- |
| 01 | 7C, S13C | Frequencies, sizes and exact mouse-label tests in `focus_by_mouse.csv` and `permutation_tests.csv`. All 15 mice contribute to frequency. Size uses mice with at least one focus of that class. `compartments.csv` also supplies the DZ-like spot IDs for Figure 7G. |
| 02 | Inputs for 7A–F and S13–S15 | Fits the marker signature and score threshold. Checks spot membership, marker support and prototype assignments. Recomputes four smoothed scores and 17 focus features. Saves `focus_profiles.rds`. |
| 03 | 7A, B, D, E and S13A, B, D | Focus and spot UMAPs, mouse-balanced dot plots and spatial maps in `sections/`. UMAP only visualizes annotations. |
| 04 | 7F, S14, S15 | `mouse_pseudobulk_QC.csv`, `mouse_DE.csv`, `S14_exclusions.csv`, `Hallmark.csv` and three heatmaps. The selected panel uses the same multiple-testing correction as the full collection. |

## Replot from saved summaries

With the accompanying replay data, run the two commands below from the repository root. The second command needs Python, NumPy, pandas and Matplotlib. It can run independently of steps 02–04.

```sh
Rscript analysis/lymphoid/01_frequencies.R
python analysis/lymphoid/05_reviewed_plots.py
```

The Python script reads the labels in `results/lymphoid/foci.csv` and `compartments.csv` plus these tab-separated files under `data/lymphoid/`.

| Input | Fields used | Panel |
| --- | --- | --- |
| `focus_umap.tsv` | `focus_id`, `UMAP_1`, `UMAP_2` | 7A |
| `spot_umap.tsv` | `spot_id`, `UMAP_1`, `UMAP_2` | 7D |
| `focus_markers.tsv` and `compartment_markers.tsv` | `class`, `gene`, `mean_CP10K`, `pct_detected` after equal mouse weighting | S13A, S13D |
| `tissue_xy.tsv` | `cell`, `sample_id`, `original_coord_x`, `original_coord_y` | 7B, 7E, S13B |

This route reuses saved embeddings and marker summaries. It writes seven PDFs under `results/lymphoid/replay/`. With the optional H&E images, spatial maps use [estimated per-section registration](../spatial/README.md#he-registration-for-the-replay-plots). Without these images, the script draws spot maps alone. The example section is WT 713, with a close-up of `slice14__F003` selected by matching the spot pattern to Figure 7E. The four pages of S13B cover all 15 mice.

## Reviewed inputs

The manuscript used the C022 Leiden partition. The two local inputs in `data/lymphoid/` retain the original per-spot IDs and review decisions so a new numerical cluster order cannot silently reassign a biological label.

- `lymphoid_reference.tsv` contains 981 LS and 1,593 LP training spots. The 934 retained spots have a focus ID and one of ten Leiden IDs. The remaining rows have blank assignments. `lymphoid_tissue_counts.tsv` gives the 27,638-spot denominator by mouse.
- The [metadata directory](../../metadata/README.md) contains the tissue denominators, marker programs and weights. `lymphoid_weights.tsv` contains the 60 fitted signature weights, including 14 prioritized genes. Step 02 saves the refit separately and uses these original weights for the membership check. `lymphoid_programs.tsv` defines the marker programs, weights and anchors. Compare `refit_signature.csv`, `mask_comparison.csv`, `focus_evidence.csv` and, when available, `leiden_comparison.csv` against the reviewed inputs.
- `lymphoid_focus_review.tsv` records pre-review class, GC support and manual modifiers. Three initially immature foci moved to Unassigned. Of the final 93 foci, 33 were immature, 38 mature and 22 unassigned. Seven immature and four mature foci carried the descriptive T-signature-high modifier. It was assigned by review.
- The archived primary focus analysis excluded unassigned foci and five immature foci with DZ-like spots or GC support. This leaves 66 eligible foci for S13A and S14. The full 93 contribute to the all-structure frequency and size. Compartment analyses use all 934 retained spots.

Step 04 sums counts per mouse and class. It requires at least two spots and 1,000 raw counts per profile and three mice per genotype. The study retained 5 WT/7 KO for LZ-like and 8 WT/6 KO for DZ-like. Qualifying genes have at least ten total counts and at least one CPM in two or more mice covering at least 30% of either genotype. The Wilcoxon test uses normalized mouse profiles. The ranking uses the signed two-sided normal score with a small log-fold-change tie breaker. The 116 measured classifier and annotation genes are removed before Hallmark enrichment. Positive NES favors KO. Black dots denote BH FDR at or below 0.05 within a contrast.
