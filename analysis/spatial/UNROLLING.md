# Spatial unrolling and co-expression

For the full Seurat workflow, run these commands from the repository root after the tissue and domain scripts. The state profile step also needs the output from [06_transfer.R](06_transfer.R). WGCNA can run without state transfer. Standalone options for [registration](#standalone-registration-and-figure-6b) and [state profiles](#standalone-state-profiles) are below.

```sh
Rscript analysis/spatial/11_unroll.R
Rscript analysis/spatial/12_state_profiles.R
Rscript analysis/spatial/13_wgcna.R
```

| Step | Inputs under `results/spatial/` | Outputs under the same directory |
| --- | --- | --- |
| 11 | `epithelium_all.rds` | Registration and mask views for 6A, domain map for 6B, `unroll_qc.csv`, `unrolled_spots.csv`, `unrolled.rds` |
| 12 | `unrolled_spots.csv`, `projected.rds` | Figures 6C–D and S11A,D, scores per spot, bin means per mouse, summaries and smoothed profiles |
| 13 | `unrolled.rds` | Figures 6F–H, network diagnostics, assignments, module eigengenes, interaction tests, gene profiles, GO results and `network.rds` |

The six-section subset is recorded in [visium.tsv](../../metadata/visium.tsv). For S11B–C, use step 06 or the [standalone goblet analysis](README.md#goblet-scores-across-15-mice). Ki-67 in 6E is a separate imaging experiment.

## Transects

Supply one `data/spatial/transects/<sample_id>.csv` per section. Required columns are `crypt_id,x_base,y_base,x_lumen,y_lumen`. The optional `image_name` must identify one section. Use pixels in the original `tissue_hires_image.png`, with x increasing to the right and y increasing downwards. Each line starts on the serosal side and ends on the luminal side. Numeric IDs order the transects from proximal to distal.

The original analysis scripts read exported endpoints. For a fresh annotation, add straight lines in anatomical order to Fiji ROI Manager and run [10_export_transects.ijm](10_export_transects.ijm). Save the ROI set separately. For an already tagged set, a same-named ZIP is accepted when no CSV is present. `RImageJROI::read.ijzip` reads straight lines named `AXIS_<order>_B1.roi` or `AXIS_<order>_B2.roi` at the archive root. B1 and B2 identify the serosal endpoint. Preserve the existing numeric IDs when using revised exports.

The archived transect CSVs contain later edits. By default, the script selects consecutive IDs from 1 through the last ID in the table below. These ranges most closely reproduce the submitted coordinates. Additional lines in WT_698 shift the proximal origin, and a terminal line in WT_713 changes the total serosal path length. To analyze every row of a revised export, run `TRANSECT_SET=all Rscript analysis/spatial/11_unroll.R`. This setting ignores saved coordinates. Save results separately before changing modes.

| Section | Last ID retained | Assigned spots in saved map | With domain for 6B | Shared with fresh projection | Shared spots displaced by >0.001 |
| --- | ---: | ---: | ---: | ---: | ---: |
| WT_713 | 681 | 499 | 499 | 499 | 2 |
| WT_699 | 435 | 654 | 654 | 654 | 0 |
| WT_698 | 1259 | 791 | 790 | 791 | 0 |
| KO_685 | 296 | 591 | 336 | 590 | 1 |
| KO_709 | 424 | 529 | 523 | 529 | 5 |
| KO_697 | 383 | 186 | 186 | 186 | 3 |
| **Total** | **3,478** | **3,250** | **2,988** | **3,249** | **11** |

## Geometry and checks

Step 11 reads the positions, image scale and spot diameter from `tissue_positions.csv` and `scalefactors_json.json` under `data/spatial/<sample_id>/outs/spatial/`. If these files are absent it uses `data/spatial/visium_geometry.tsv` exported from the original Seurat image slots by [step 00](00_export_annotations.R). The script checks shared positions against archived full-resolution coordinates when available. If the export contains only the six named domains, this check must pass before the section scale can be applied to remaining epithelial spots.

The archived full-resolution coordinates also work with the original per-section scales and diameters in [he_registration.tsv](../../metadata/he_registration.tsv) when neither source is available. All 18,505 epithelial spot positions matched the original Seurat export exactly by spot ID. The 15 sample IDs agreed with the checkpoint's image assignments. These parameters apply only to the archived sections.

The registration panels look for `tissue_hires_image.png` in the Space Ranger directory, then `data/spatial/he/<sample_id>.png`. All six H&E images have a 2,000-pixel long edge. The names in the paired-point files match the original image names and all endpoints fall inside the corresponding images. Without images or the R package `png`, the script still draws the transects and assignments. To avoid drawing through large unannotated gaps, the display breaks the boundary where either endpoint jumps more than both 12 spot radii and four median endpoint steps. These display breaks do not change the longitudinal distance calculation.

For each in-tissue epithelial spot the code projects onto each line, retains projections in [0,1] with perpendicular distance at most 1.2 spot radii, then selects the nearest eligible line. Exact ties retain the first line. Cumulative serosal path length divided by total path length defines s. The fractional projection along the line defines t.

### Submitted coordinates

If `data/spatial/original_unrolling.tsv` from step 00 exists, the default `manuscript` setting uses its coordinates after verifying all pooled epithelial IDs, sample assignments, paired missing values, six-section membership and the [0,1] ranges. Step 11 still projects spots independently and records the differences under `registration/*_comparison.csv`. Missing historical transect IDs and distances stay missing. To use fresh projections with the same transect selection, move this table aside.

Both saved and freshly projected maps assign 3,250 spots. One barcode in KO_685 differs between the sets. Of 3,249 shared spots, 11 have Euclidean displacement greater than 0.001 in (s,t). The saved map paired with the original domain labels reproduces all 2,988 markers in the submitted Figure 6B. Each marker had a unique match in the same mouse with the same domain color and displacement below 0.000086 in (s,t) when measured from the PDF.

### Standalone registration and Figure 6B

For registration without Seurat, use the six transect CSVs, `data/lymphoid/tissue_xy.tsv` and `data/spatial/tissue_labels.tsv`. Include `data/spatial/original_unrolling.tsv` for the submitted coordinates and `data/spatial/domains_by_spot.tsv` for the Figure 6B domain plot. The archived table workflow runs in base R. Install `png` to include the H&E underlays.

```sh
Rscript analysis/spatial/11_unroll.R --coordinates-only
```

This command writes `registration/`, `unroll_qc.csv`, `unrolled_spots.csv` and, when domain labels are available, `Fig6B_domains.pdf` under `results/spatial/registration_only/`. It leaves the main results unchanged.

### Standalone state profiles

With `data/spatial/state_scores.tsv` and `results/spatial/registration_only/unrolled_spots.csv` from step 11, run the following from the repository root. This route uses only base R and its standard packages. For the submitted coordinates, check that step 11 reports `saved` in the `coordinates` column of `unroll_qc.csv`. Fresh projections also work and may change the profiles.

```sh
Rscript analysis/spatial/12_state_profiles.R --scores-only
```

Use the complete score table exported by [00_recover_scores.R](00_recover_scores.R) or [00_export_annotations.R](00_export_annotations.R). It must contain `spot_id`, `sample_id` and the eleven `prediction.score.*` columns with their original names. Step 12 verifies the set of 18,505 epithelial spot IDs from all 15 mice before matching the six unrolled sections by spot ID. It checks sample and genotype labels and both coordinate ranges. The submitted map contributes 3,250 spots, including those without a domain assignment.

The standalone run writes six PDFs for Figures 6C–D and S11A,D, `unrolled_scores.csv`, three `score_bins_*.csv` tables and two hexagon tables to `results/spatial/scores_only/`. The full workflow and the standalone run use the same normalization, smoothing and graphics. Run `python run.py profiles` to include standalone registration.

**Profiles in 6C and S11A.** The longitudinal plots show WT above KO. The depth plots mirror WT to the left and KO to the right, with positive tick labels on both sides. With the v3 scores and saved coordinates, each of ten bins on either axis includes three mice per genotype. Across 32 curves, all 6,150 visible mean vertices agreed with the submitted PDFs within 0.00004 score units. The 12,800 ribbon boundaries agreed within 0.000045. Negative smoothed values are clipped at zero for display.

**Maps in 6D and S11D.** [score_hex.R](score_hex.R) implements the original 100 × 40 hexagonal binning in base R. A hexagon shows the mean across spots within a genotype. The display omits 39 spots in bins centered outside the plot limits. All 3,250 spots remain in the profiles and exported scores. Each map shows 3,211 spots grouped into 2,704 hexagons. The fill colors of all 5,408 hexagons matched the corresponding 8-bit RGB values in the submitted PDFs. Color matching checks the rendering at the available precision. For the underlying means, spot counts and colors, see `Fig6D_TAC.csv` and `FigS11D_Goblet.csv`.

## Analysis details

Only 6B filters to named epithelial domains. The score profiles and network use assigned epithelial spots, including boundary spots. Proximal and distal scores each sum the two corresponding colonocyte states. The mature group combines both sums with Mid-MC. The Krt13+Clu+ state remains separate. The original TrC annotation corresponds to AP in the manuscript. The code averages within mouse and then across mice, recording the number of mice per bin. LOESS fits the mean and each SEM bound independently. These scores express transcriptomic similarity.

WGCNA uses all retained genes in a single block. Memory requirements grow quadratically with gene count. The code sums raw counts over mouse-specific bins, applies edgeR filtering and TMM normalization and fits a signed network. It reports genotype-by-position likelihood-ratio tests with separate BH correction for each axis. The script displays the original brown and yellow modules when available and includes any other significant longitudinal modules. Module colors can change with preprocessing. Check gene membership, the interaction table and GO enrichment before identifying a rerun module with a published one.

The implementations consolidate the paired-point, mask and coordinate visualization scripts, `ST_Paired_Points_Cell_Scores_Unrolling.R` and `ST_WGCNA_Unrolling.R`. They omit exploratory heatmaps, hub rankings and alternate smoothing displays.
