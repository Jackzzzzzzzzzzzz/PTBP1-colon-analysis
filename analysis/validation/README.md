# Mouse phenotypes and published table checks

Run the relevant commands from the repository root. Both R scripts use base R. The workbook script uses Python with NumPy, pandas, openpyxl and Matplotlib. The Prism replay requires NumPy, pandas, SciPy ≥ 1.11 and Matplotlib ≥ 3.6.

```sh
Rscript analysis/validation/01_permeability.R
python analysis/validation/04_prism.py
python analysis/validation/03_submitted_tables.py
# Optional route from individual assay exports
Rscript analysis/validation/02_phenotypes.R
```

## Figure 7K · Plasma FITC–dextran

`01_permeability.R` includes the original fluorescence readings for seven mice per genotype and duplicate calibration standards. It fits a linear calibration over 0–0.15 µg/mL, inverts the fitted line for the four-hour sample and applies the tenfold dilution factor. There is no animal baseline subtraction. The two-sided Welch test treats the fitted calibration as fixed. The script checks the reported KO minus WT difference of 0.298 µg/mL (95% CI 0.060–0.536, p = 0.0195). See `results/validation/permeability/` for standards, residuals, both calibration ranges, mouse values, group summaries, test and panel.

## Figures 1, 3, 6E and S4 · Replay from Prism

`04_prism.py` reads the following six archives in `data/validation/prism/`. It uses the numeric source tables inside the projects. It compares its independently calculated p-values with the archived results and the panel annotations. No Prism installation is needed.

| Archive | Panels | Selected data |
|---|---|---|
| `Mouse_Measurements.prism` | 1B, D, E, G | Four-week grouped body-weight table, colon length and weight, proximal and distal crypt lengths |
| `Crypt Width and Crypt Count Analysis.prism` | 1I | Crypt Width and Crypt Counting, five mice per genotype |
| `Goblet Cell Count.prism` | 1J | Mean goblet cells per crypt |
| `REG3G_REG3B_IF.prism` | 3E, S4D | Regional REG3B and unstratified REG3G, already normalized |
| `STAT3_Activation.prism` | 3I | β-actin-normalized phosphorylation ratios |
| `Ki-67_Quantification.prism` | 6E | Mouse-level percentages in Data 1 |

`Crypt Width + Count Analysis.prism` and `REG3G_REG3B_IF(1).prism` can substitute for the second and fourth archives, respectively. If both versions are present, the selected values must match. The regional sheets of `Colon_Width.prism` and `Crypt_number_Count.prism` do not represent the submitted mouse-level 1I endpoints. The crypt-length data sets have a common exclusion flag. Both fitted tables explicitly report 10 WT and 11 KO mice, exactly the number of filled cells. Using those cells reproduces both p-values. The script checks these counts and rejects individual exclusion flags.

The script writes 13 PDFs and four CSVs in `results/validation/prism/`. See `tests.csv` for the 12 cross-sectional comparisons and `1B_model.csv` and `1B_contrasts.csv` for longitudinal results. Positive cross-sectional differences mean higher values in KO. The 1B contrasts follow Prism's WT minus KO convention. For the complete trajectories the script computes the random-intercept REML fit, type III tests and Greenhouse–Geisser correction for age and its interaction with genotype. Within-week comparisons use week-specific unequal-variance standard errors and degrees of freedom with Šídák adjustment over four ages. The adjusted p-values from weeks 3 through 6 are 0.5474, 0.0480, 0.0157 and 0.0181.

The fourth file, `mouse_values.csv`, contains 420 observations across endpoints. `slot` identifies the source position within genotype and panel. It tracks one mouse across weeks for 1B only. No cross-assay mouse identity can be inferred from row order. If you have this export in place of the archives, copy it into `data/validation/` and run

```sh
python analysis/validation/04_prism.py --tidy data/validation/mouse_values.csv
```

This route checks group sizes and significance annotations. Archived p-value columns remain blank since the original results sheets are absent. Neither route needs the optional raw-measurement script.

## Optional reconstruction from assay measurements

`02_phenotypes.R` starts from measured quantities and does not process images. Use this route for additional endpoints such as PTBP1 nuclei and qPCR or to inspect aggregation from individual crypts. Its mouse-level tests and longitudinal estimates were checked against the Prism replay. Lower-level aggregation used synthetic inputs for testing where the archives contained only mouse means.

Place any available CSVs in `data/validation/`. Every file needs a header and the columns `mouse_id,genotype` plus the columns in the table. Each mouse ID must uniquely identify one mouse in the file. Use `WT` and `KO` for genotype and `proximal` and `distal` for region. Identify each crypt or field uniquely within mouse and region. Include the image ID in the crypt ID if numbering restarts across images. Use unrounded values, no subtotals or missing measurements and a positive denominator for each ratio. The script reports absent assays and requires at least one file. Invalid IDs, sample sizes or measurements stop the run.

| Panel | File | Additional columns | Row unit | WT / KO mice |
|---|---|---|---|---|
| 1B | `growth.csv` | `week,weight_g` | Mouse at each of weeks 3, 4, 5, 6 | 23 / 26 |
| 1D, E | `colon.csv` | `length_cm,weight_g` | Mouse, six-week colon | 23 / 26 |
| 1G | `crypt_length.csv` | `region,crypt_id,length_um` | Crypt | 10 / 11 |
| 1I | `crypt_width.csv` | `crypt_id,width_um` | Crypt | 5 / 5 |
| 1I | `density.csv` | `field_id,crypts_per_mm` | Measured field | 5 / 5 |
| 1J | `goblet.csv` | `crypt_id,goblet_cells` | AB–PAS crypt | 10 / 10 |
| 1K | `ptbp1.csv` | `field_id,nucleus_id,intensity` | DAPI-positive nucleus | 1 / 1 |
| 3D, S4C | `qpcr.csv` | `Reg3b,Reg3g,Rpl7a,Actb,Tbp` | Mouse, whole colon | 26 / 30 |
| 3E | `reg3b.csv` | `region,crypt_id,signal,dapi_area` | Epithelial crypt ROI | 6 / 5 |
| 3I | `stat3.csv` | `pstat3,actin_p,stat3,actin_total` | Mouse, four matched band intensities | 4 / 4 |
| 6E | `ki67.csv` | `crypt_id,positive,total` | Crypt, epithelial nuclei | 3 / 3 |
| S4D | `reg3g.csv` | `crypt_id,signal,dapi_area` | Epithelial crypt ROI | 4 / 4 |

### Preparing measurements

- **Morphometry.** Use the original randomly selected crypts (10 per mouse in supplementary method S2). Length is analyzed by region. Width, field density and goblet-cell counts are averaged without regional stratification.
- **PTBP1.** Use mean nuclear fluorescence from the nonoverlapping fields after segmentation. Exclude border-touching nuclei and objects outside 150–4,000 pixels. The plot shows nuclei, median, interquartile range, 1.5 IQR whiskers and white diamonds for means. There is no inferential test.
- **qPCR.** Use the per-mouse abundance from gene-specific standard curves with technical duplicates already combined. Raw Ct values are unsuitable. The script divides each target by the geometric mean of Rpl7a, Actb and Tbp.
- **REG3.** Supply epithelial ROI fluorescence and corresponding DAPI-positive nuclear area for each of five crypts per region for REG3B or five crypts per mouse for REG3G. Each crypt is normalized before averaging. **The S4D legend reports four mice per genotype** within a broader OCT cohort of six WT and five KO. Use only the verified S4D measurement set. The script cannot infer exclusions and rejects a 6 / 5 REG3G file.
- **Western blot.** Enter the intensities for pSTAT3 (Tyr705) and total STAT3 with their respective β-actin controls. The activation index is `(pstat3 / actin_p) / (stat3 / actin_total)`. Figure S6 identifies WT 901, 911, 929, 980 and KO 932, 933, 941, 953. Omit the control lane.
- **Ki-67.** Use all analyzable crypts and the original fixed positivity threshold within each batch. The script averages `100 * positive / total` across crypts within each mouse, giving each crypt equal weight. Total counts are DAPI-positive epithelial nuclei.

### Statistical analysis and output

Each comparison uses independent mice, with separate tests for proximal and distal measurements in 1G and 3E. The script uses two-sided Mann–Whitney U tests for qPCR, REG3 fluorescence and STAT3 activation. It uses exact tests for untied values and enumerates tied ranks for up to 18 mice, including the tied zeros in 3I. Larger samples with ties use a normal approximation with continuity correction. Other cross-sectional comparisons use two-sided Welch tests. Panels show mouse values and mean ± SD.

For 1B the script uses the same model and adjustment as the Prism replay above. The R contrast is KO minus WT. The plot shows observed means ± SEM. One through four asterisks indicate adjusted p-values below 0.05, 0.01, 0.001 and 0.0001, respectively. Incomplete trajectories trigger an error.

See `results/validation/phenotypes/` for panel PDFs, `*_mice.csv` with contributing measurement counts, `*_test.csv` with group statistics and p-values, `1B_growth.csv` with fitted contrasts, and `1K_descriptive.csv` with nuclear summaries. Only supplied assays are updated on each run.

## Submitted tables

Place the submitted workbook at `data/Supplement_Tables.xlsx` or pass `--workbook PATH`. The table checks use the original worksheet names and layout, plus the archived spatial calls in `metadata/spatial_dsj_reference.tsv`. The submitted S1 summary has seven rows. Figure 3A uses the archived Goblet + SP counts (34 higher and 156 lower in KO) for the eighth row, recorded in `3A_sources.csv`.

`03_submitted_tables.py` checks consistency of submitted summaries, row counts, thresholds, GO term membership and candidate-gene calls across S1–S6. It redraws 3A, 4D–F, 5E, S4A and S10A from exported results. The underlying differential tests, GO enrichment and CLIP mapping are outside this check. Outputs include panel PDFs, summary CSVs and `checks.json` in `results/validation/tables/`. Use `--out PATH` to redirect them.
