# Visium epithelial analyses

Run from the repository root. The Visium cohort includes 15 retained mice in [visium.tsv](../../metadata/visium.tsv). KO_691 was excluded before fitting. Each sample is one mouse. Figures 6C–D and S11A,D use the six unrolled sections. S11B shows two representative sections and the S11C comparison uses all 15 mice.

For raw reads, follow the [Space Ranger and STARsolo steps](../scrna_seq/ALIGNMENT.md). With saved annotations, use `python run.py domains` for [Figures 5G–I](DOMAINS.md) and [6B](UNROLLING.md#standalone-registration-and-figure-6b).

## Inputs for the first step

Use one of the following paths. If all 15 filtered H5 files are present they take precedence.

* **Space Ranger** — supply `data/spatial/<sample_id>/outs/filtered_feature_bc_matrix.h5` and the matching `outs/spatial/tissue_positions.csv` and `outs/spatial/scalefactors_json.json` for each sample. Include `outs/spatial/tissue_lowres_image.png` for H&E overlays. Use mouse mm10-2020-A and Space Ranger count 3.0.1 as in S10. Supply tab-separated Ensembl gene symbols and biotypes in `data/spatial/gene_biotypes.tsv` (columns `gene` and `gene_biotype`). The import retains protein-coding genes and excludes symbols matching `^Rp[sl]`. If the biotype table is absent, the code uses the archived filtered feature list `data/lymphoid/genes.txt`.
* **Archived counts** — `data/spatial/counts.rds` contains a filtered sparse gene-by-spot matrix. Its columns match `cell` in `data/lymphoid/tissue_xy.tsv`, which contains `original_coord_x` and `original_coord_y`. The recovered spatial-pattern analysis checkpoint has 19,116 genes and 27,638 spots. It provides an alternative starting point for expression analyses. Confirm feature selection against the original Space Ranger inputs when available. Without matched images and scale factors, section plots show spot positions alone.

Spot names use `<sample_id>_<10x barcode>`. An optional `data/spatial/tissue_labels.tsv` supplies reviewed spot-level assignments with columns `spot_id`, `ST_Main_Tissue` and `ST_Cluster_Annotation`. These must match all spots by name. The workflow refits the whole-tissue clustering in either case and reports concordance if reviewed labels are available.

## Export small tables from local Seurat files

[00_export_annotations.R](00_export_annotations.R) runs independently with R and Seurat 5. On macOS, open it in RStudio and click **Source**. By default it looks for `ST_Crypts.rds` and `ST_Epithelium_annotated.rds` under `~/rds._file`. To use another folder from Terminal, pass its path as the first argument.

```sh
Rscript analysis/spatial/00_export_annotations.R "/path/to/rds_folder"
```

The exporter processes the two files independently, creating a new folder on the Desktop or in the input directory. It prints the output path and creates a ZIP if the system zip utility is available. It reads the originals without modifying them and leaves expression matrices and images out of the export. A missing file, unavailable scores or absent image data are reported in the console.

Copy the exported tables into `data/spatial/`. Step 02 uses `domains_by_spot.tsv`. Step 06 uses `state_scores.tsv` when available, checking all 18,505 epithelial IDs and 11 state columns before normalization. Move that file aside to refit from the single-cell reference. Step 11 uses `visium_geometry.tsv` when the Space Ranger position and scale files are absent. For a domain-only geometry export, the archived coordinates must match all shared spot positions. When available, step 11 checks `original_unrolling.tsv` against the pooled spot IDs and uses the saved s,t coordinates. It also writes a comparison with the recomputed values. The optional `epithelial_spots.tsv` and `domain_umap.tsv` preserve original identifiers and coordinates for comparison.

## Recover cell-state scores

The v3 replay includes `data/spatial/state_scores.tsv`. If the file is present, go straight to step 4. Otherwise check for it in the spot export first. The original crypt object may predate the label transfer. To get scores from saved objects, open [00_recover_scores.R](00_recover_scores.R) in RStudio with Seurat 5 installed and click **Source**.

1. The script opens `ST_Crypts.rds` in `~/rds._file` or asks you to select it. It checks the 18,505 original epithelial IDs and looks for saved scores.
2. If needed, supply `SC_Chen_IEC_Subset_JZ_Reanalyzed.rds` with the full set of 5,955 IECs. The smaller TF subset cannot supply this reference. The script checks the original labels and recomputes the scores using the same functions as step 06.
3. The console prints the destination of `PTBP1_scores_saved_*.zip` or `PTBP1_scores_recomputed_*.zip`, normally on the Desktop. The original files remain unchanged. If ZIP creation is unavailable, the verified TSV remains in the output folder.
4. Place `state_scores.tsv` under `data/spatial/` beside the registration inputs. Run `python run.py profiles`. See [profile outputs](UNROLLING.md#standalone-state-profiles).

The v3 table contains scores recomputed from the original Seurat objects. All 18,505 epithelial spot IDs and their sample assignments matched the saved image geometry. See the [unrolled figure checks](UNROLLING.md#standalone-state-profiles) for comparisons with Figures 6C–D and S11A,D.

### Goblet scores across 15 mice

Run `python run.py goblet` with `state_scores.tsv` and `visium_geometry.tsv` in `data/spatial/`. The [standalone calculation](09_goblet.py) uses the same cohort and normalization as step 06. It writes two recalculated panels, `FigS11C_Goblet_by_mouse.csv` and `FigS11C_Welch.csv` to `results/spatial/scores_only/`. It uses the original H&E images when present.

S11B shows WT_698 and KO_685. All 3,049 plotted spot positions agree with the submitted sections, although individual score colors differ. For S11C the script normalizes the 11 prediction scores within each spot, averages the goblet score across all epithelial spots per mouse and compares eight WT with seven KO mice. Bars show mean ± SD. The two-sided Welch test reports KO minus WT with a 95% confidence interval. Scores describe similarity to a reference state.

The recalculated scores give a lower mean in KO. The bar heights differ from the submitted S11C. An earlier script performed a separate transfer on six sections. Whether that mapping supplied the original S11B–C values remains unresolved. These two panels are labeled as recalculations.

## Optional reviewed epithelial labels

Step 02 refits the epithelial model and uses the first available annotation source below. A malformed file stops the run.

1. `data/spatial/domains_by_spot.tsv` is preferred. Use a header with `spot_id` and `Spatial_Epithelium_Cluster` (or `domain`). Provide the complete retained set for all 15 mice. Omit mixed spots or enter NA for them.
2. `data/spatial/ST_Epithelium_annotated.rds` is the original Seurat object saved after excluding clusters 8 and 10. Only the spot IDs and metadata are read for annotation. The pooled `ST_Crypts.rds` and pre-annotation `ST_Epithelium.rds` represent earlier stages.
3. Without either file, the code applies the epithelial cluster map described below.

Labels must be exactly `Proximal Crypt Top`, `Proximal Crypt Base`, `Middle Crypt Top`, `Middle Crypt Base`, `Distal Crypt Top` or `Distal Crypt Base`. The script verifies unique full spot IDs against the epithelial subset and checks all six domains and all 15 mice. It leaves unmatched spots unassigned. Check the source and number of excluded spots in `results/spatial/domain_assignments.csv`, since a partial export could omit retained spots.

## Run order

```sh
Rscript analysis/spatial/01_tissue.R
Rscript analysis/spatial/02_domains.R
Rscript analysis/spatial/03_expression.R
Rscript analysis/spatial/04_enrichment.R
Rscript analysis/spatial/05_overlap.R
Rscript analysis/spatial/06_transfer.R
```

All analysis outputs go to `results/spatial/`. Step 05 and a new transfer in step 06 require [single-cell outputs](../scrna_seq/README.md).

| Step | Panels and files |
|---|---|
| 01 | Tissue SCT model, Leiden resolution 0.8, 25 PCs and UMAP. `tissue.rds`, `tissue.csv`, marker table, per-mouse composition, Figures 5B–C and S9A–D. |
| 02 | Epithelial SCT refit, Leiden resolution 0.6, 25 PCs. `epithelium_all.rds` includes all originally annotated epithelial spots. `epithelium.rds` excludes mixed boundary clusters 8 and 10. Figures 5G–I use the six retained domains. |
| 03 | Spot-level Wilcoxon contrasts in pooled epithelium and each domain. S9E reverses the display sign only. `DEG_IEC.csv`, `TableS6_domain_tests.csv` (all tested genes), `TableS6_domain_DEGs.csv` (significant hits), positive markers and unthresholded rankings. |
| 04 | Figure 5J and S10. GO biological processes and domain Hallmarks. For offline use, supply a mouse-symbol Hallmark GMT at `data/spatial/hallmark_mouse.gmt`. Otherwise msigdbr retrieves collection H for mouse. |
| 05 | Figure 5E DEG overlap and 5F functional network. Requires `results/scrna_seq/DEG_IEC.csv`. `DEG_membership.csv` retains all shared and unique genes. Network labels use the authors’ selected groups and representatives. |
| 06 | SCT-based reference mapping using 30 PCs and `results/scrna_seq/iec.rds`. Saves `projected.rds` and `state_scores.csv`. S11B–C use the mean normalized goblet/SP score per mouse and a Welch test. |

See [unrolling and WGCNA](UNROLLING.md) for steps 10–13 and [junction analyses](../scrna_seq/SPLICING.md) for steps 20–21 and Figures 5D, 5E (junction-associated genes) and S9F.

## Interpretation and checks

* **Annotation.** The original 15-cluster map is in step 01. The ten-cluster epithelial map in step 02 merges clusters 5, 7 and 9 as distal crypt base. Numeric labels depend on data ordering, Leiden implementation and software versions. Check `tissue_markers.csv`, `domains_markers.csv`, `domain_diagnostics.csv` and the section maps before interpreting a refit. If clusters differ, supply `data/spatial/tissue_map.tsv` or `data/spatial/domains_map.tsv` with columns `cluster` (actual refit ID) and `label` (original fine tissue annotation or six-domain name, with NA for excluded epithelial clusters). Include one row per refit cluster. Reviewed spot labels take precedence over a tissue map. An unexpected cluster count stops automatic labeling.
* **Units.** Propeller compares per-mouse proportions, including absent categories as zeros. DE tests use spots as observations, with detection in at least 25% of either group, absolute average log2 fold change ≥0.5 and Seurat Bonferroni-adjusted p ≤0.05. Positive effects denote higher expression in KO. Expect 250 pooled DEGs, 889 distal crypt-top DEGs and 44 shared with pooled scRNA-seq. Deviations trigger warnings, never changes to the thresholds.
* **Enrichment.** GSEA uses all detection-eligible genes ordered by signed fold change. Duplicate Entrez IDs retain the strongest absolute effect. BH adjustment is separate for each comparison and collection. Selected plots include nonsignificant terms. The leading-edge count divided by gene-set size defines GeneRatio. Annotation and gene-set releases can affect results.
* **Projection.** Mixed epithelial boundary spots are retained for pooled expression, mapping and junction analyses, following the pooled epithelial object used in the original scripts. Each prediction vector sums to one after missing values are replaced with zero. Scores represent similarity to single-cell reference states and should not be interpreted as cell counts.

## Replot from tissue labels and exported totals

`python analysis/spatial/07_reviewed_sections.py` uses the tissue labels, archived coordinates, `data/Supplement_Tables.xlsx` and `data/spatial/shared_degs.csv` with column `gene`. It draws the 15 section maps (5C and S9C) and calculates per-mouse proportions (S9D). Step 01 runs the Speckle test. It also redraws 5D from the source plot counts (118 higher and 132 lower DEGs, 77 lower junctions) and the DEG part of 5E from the 44-gene intersection. It checks the intersection against S2. Recomputing the complete lists requires steps 03 and 05 and the MARVEL workflows.


### H&E registration for the replay plots

Place the original 2,000-pixel-long-edge images in `data/spatial/he/<sample_id>.png` using IDs from [visium.tsv](../../metadata/visium.tsv). For example, rename the image from WT3_713 to `WT_713.png`. Omit KO 691. Steps 07 and [05](../lymphoid/05_reviewed_plots.py) draw spot maps alone if images are absent. With images, they overlay spots on the matching H&E. The source files stay unchanged.

[he_registration.tsv](../../metadata/he_registration.tsv) records the original tissue image scale and spot diameter for each section. Multiply the full-resolution x and y coordinates by `tissue_hires_scalef` to place spots on the matching PNG. The origin is at the upper left. Registration affects the display only.

Run `python analysis/spatial/he.py` to compare the exported epithelial geometry with the archived tissue coordinates and audit image orientation. All 18,505 shared positions match exactly. All 27,638 tissue spot centers fall within the 15 image frames. As an independent display check, 27,557 centers have more than 15% stained area within a 12 × 12 pixel neighborhood (green channel below 192). The table also records mean stained fraction with the original and swapped axes. These checks do not change any coordinates or spot assignments.
