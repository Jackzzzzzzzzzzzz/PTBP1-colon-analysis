# Spatial unrolling and co-expression

Run these commands from the repository root after the tissue and domain scripts. The state profile step also needs the output from [06_transfer.R](06_transfer.R). WGCNA can run without state transfer.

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

The six-section subset is recorded in [visium.tsv](../../metadata/visium.tsv). The 15-mouse goblet comparison and section maps in S11B–C belong to step 06. Ki-67 in 6E is a separate imaging experiment.

## Transects

Supply one `data/spatial/transects/<sample_id>.csv` per section. Required columns are `crypt_id,x_base,y_base,x_lumen,y_lumen`. The optional `image_name` must identify one section. Use pixels in the original `tissue_hires_image.png`, with x increasing to the right and y increasing downwards. Each line starts on the serosal side and ends on the luminal side. Numeric IDs order the transects from proximal to distal.

The original analysis scripts read exported endpoints. For a fresh annotation, add straight lines in anatomical order to Fiji ROI Manager and run [10_export_transects.ijm](10_export_transects.ijm). Save the ROI set separately. For an already tagged set, a same-named ZIP is accepted when no CSV is present. `RImageJROI::read.ijzip` reads straight lines named `AXIS_<order>_B1.roi` or `AXIS_<order>_B2.roi` at the archive root. B1 and B2 identify the serosal endpoint. Preserve the existing numeric IDs when using revised exports.

The archived annotation sets include later insertions. The manuscript setting selects the contiguous IDs from 1 through the last ID in the table. This reconstruction follows the order supported by Figure 6B. For example, the 1,259-line WT_698 set reproduces the longitudinal positions of all 790 WT_698 markers, while a revision with 22 additional lines shifts the coordinate origin. In WT_713, the additional terminal line changes the length of the serosal path. Use `TRANSECT_SET=all Rscript analysis/spatial/11_unroll.R` to use every row of a new or revised export. Save results separately before changing modes.

| Section | Last ID retained | Estimated original long edge (px) |
| --- | ---: | ---: |
| WT_713 | 681 | 2193 |
| WT_699 | 435 | 2175 |
| WT_698 | 1259 | 2213 |
| KO_685 | 296 | 2270 |
| KO_709 | 424 | 2249 |
| KO_697 | 383 | 2197 |

## Geometry and checks

Provide `tissue_positions.csv` and `scalefactors_json.json` in each `data/spatial/<sample_id>/outs/spatial/` directory. Space Ranger provides the image scale and spot diameter. Alternatively, [step 00](00_export_annotations.R) exports `data/spatial/visium_geometry.tsv` from the original Seurat image slots. If this file contains only the six named domains, the script checks every shared position against the archived full-resolution coordinates before extending the image scale to the remaining epithelial spots.

The registration panels look for `tissue_hires_image.png` in the Space Ranger directory, then `data/spatial/he/<sample_id>.png`. All six recovered H&E images have a 2,000-pixel long edge. The names in the paired-point files match the original image names, and all endpoints fall within their respective images. The PNGs establish the annotation frame. Spot diameters and the transformation from full-resolution coordinates still require separate metadata. Without images or the R package `png`, the script still draws the transects and assignments. To avoid drawing through large unannotated gaps, the display breaks the boundary where either endpoint jumps more than both 12 spot radii and four median endpoint steps. These display breaks do not change the longitudinal distance calculation.

For each in-tissue epithelial spot the code projects onto each line, retains projections in [0,1] with perpendicular distance at most 1.2 spot radii, then selects the nearest eligible line. Exact ties retain the first line. Cumulative serosal path length divided by total path length defines s. The fractional projection along the line defines t.

**Saved coordinates.** If `data/spatial/original_unrolling.tsv` from step 00 exists, the manuscript setting uses its coordinates after verifying all pooled epithelial IDs, sample assignments, paired missing values, six-section membership and the [0,1] ranges. Step 11 still recomputes the geometry and saves per-spot comparisons under `registration/`. Missing historical transect IDs and distances stay missing. Move this table aside to use the recomputed coordinates with the original transect selection. The `all` setting always recomputes from every supplied line.

**Approximate checkpoint mode.** If both Space Ranger and Seurat geometry files are absent, the script warns and uses the original checkpoint coordinates. The estimated scale is 2,000 divided by the section's long edge above. The estimated radius is 0.325 times the median nearest-neighbor distance, following the original script's 65 µm diameter convention and a 100 µm pitch. The estimates apply only to these archived sections. Review `unroll_qc.csv` and the registration views before interpreting downstream profiles or module identities.

For a registration check without Seurat, combine the six CSVs with `data/lymphoid/tissue_xy.tsv` and `data/spatial/tissue_labels.tsv`. This workflow uses base R with those archived inputs. It writes to `results/spatial/registration_only/` and leaves the main results unchanged.

```sh
Rscript analysis/spatial/11_unroll.R --coordinates-only
```

The image dimensions were estimated by aligning projected Figure 6B marker positions to the nearest archived epithelial spots within each mouse. Median scale ratios implied integer image dimensions within 0.003 px. Using the archived inputs without saved coordinates or image scale factors, the reconstructed geometry assigned 3,250 spots before domain filtering. Of 2,988 plotted markers, 2,977 had distinct same-mouse candidates within 0.001 Euclidean distance in (s,t). This checks internal consistency because the plotted positions also informed registration. Use the original Space Ranger files to verify registration independently.

## Analysis details

Only 6B filters to named epithelial domains. The score profiles and network use assigned epithelial spots, including boundary spots. Proximal and distal scores each sum the two corresponding colonocyte states. The mature group combines both sums with Mid-MC. The Krt13+Clu+ state remains separate. The original TrC annotation corresponds to AP in the manuscript. The code averages within mouse and then across mice, recording the number of mice per bin. LOESS fits the mean and each SEM bound independently. These scores express transcriptomic similarity.

WGCNA uses all retained genes in a single block. Memory requirements grow quadratically with gene count. The code sums raw counts over mouse-specific bins, applies edgeR filtering and TMM normalization and fits a signed network. It reports genotype-by-position likelihood-ratio tests with separate BH correction for each axis. The script displays the original brown and yellow modules when available and includes any other significant longitudinal modules. Module colors can change with preprocessing. Check gene membership, the interaction table and GO enrichment before identifying a rerun module with a published one.

The implementations consolidate the paired-point, mask and coordinate visualization scripts, `ST_Paired_Points_Cell_Scores_Unrolling.R` and `ST_WGCNA_Unrolling.R`. They omit exploratory heatmaps, hub rankings and alternate smoothing displays.
