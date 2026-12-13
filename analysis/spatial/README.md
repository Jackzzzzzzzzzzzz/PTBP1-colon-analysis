# Visium epithelial analyses

Run from the repository root. Figure 5 and Supplementary Figures S9–S11 use the 15 retained mice in [visium.tsv](../../metadata/visium.tsv). KO_691 was excluded before fitting. Each sample is one mouse. The scripts process slices in their original image order.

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

**Registration is approximate.** The replay uses archived spot coordinates with x increasing to the right and y downward. The original Space Ranger scale files were unavailable. [he_registration.tsv](../../metadata/he_registration.tsv) records the estimated long edge of the original frame. Multiply each spot coordinate by 2,000 divided by that edge to obtain the image position. Six estimates came from [transect projections](UNROLLING.md). The other nine maximize mean tissue stain around the spots over integer long edges of 2,000–2,450 pixels. Label assignment, ring distances and expression statistics are independent of the image registration.

Run `python analysis/spatial/he.py` with SciPy installed to repeat the image checks. This measures the fraction of pixels with green-channel intensity below 192 on an 8-bit scale in a 12 × 12 pixel neighborhood of each spot. The table reports the mean of that fraction (`stain`), the corresponding value with x and y exchanged (`swapped`), and the proportion of spots exceeding 15% stained area (`coverage`). Coverage ranged from 98.4% to 100% across the 15 slides. The stain-based long edges for the six transect sections differed from their projection estimates by at most three pixels. These are consistency checks. Exact registration requires the original Space Ranger metadata.
