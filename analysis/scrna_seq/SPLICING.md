# Epithelial splice-junction analysis

These scripts cover supplemental methods S9 and the junction analyses in S10. Each command runs in a fresh R session from the repository root. The single-cell and spatial workflows share `20_junction_functions.R`.

## Input files

| Input | Location |
| --- | --- |
| mm10 GENCODE vM25 gene annotation, uncompressed | `data/scrna_seq/gencode.vM25.annotation.gtf` |
| STARsolo output per mouse, single-cell | `data/scrna_seq/<sample>/Gene/filtered/` and `data/scrna_seq/<sample>/SJ/raw/` |
| STARsolo output per slide, spatial | `data/spatial/starsolo/<sample_id>/Gene/raw/` and `data/spatial/starsolo/<sample_id>/SJ/raw/` |
| POSTAR3 mouse PTBP1 target export | `data/scrna_seq/POSTAR3_CLIPdb_module_RBP_binding_sites_sub_info-2.csv` |
| Submitted supplement, optional for reruns | `data/Supplement_Tables.xlsx` |

Use WT1–WT3 and KO1–KO3 as single-cell folder names and the 15 IDs in [the Visium manifest](../../metadata/visium.tsv) for spatial folders. Each STARsolo matrix directory needs `matrix.mtx`, `barcodes.tsv` and `features.tsv`. Gzip files and a gene feature file named `genes.tsv` are also supported. Preserve the target if the SJ feature file is a symbolic link to `SJ.out.tab`. The first three SJ fields are chromosome, intron start and intron end. The second gene field is the mouse gene symbol. Use the same assembly and gene annotation for both assays.

The starting point is the STARsolo matrix output. The authors used STARsolo 2.7.11b with `--soloFeatures Gene SJ` for scRNA-seq. For Visium, the spatial count and coordinate analysis uses Space Ranger. A separate STARsolo alignment with slide-matched barcodes is necessary for splice junctions. The [alignment scripts](ALIGNMENT.md) rebuild each local barcode whitelist from its filtered Space Ranger matrix and link the resulting STARsolo folders into the layout above.

## Run order

After [single-cell preprocessing](README.md), run the following commands.

```sh
Rscript analysis/scrna_seq/21_marvel.R
Rscript analysis/scrna_seq/22_junction_validation.R
Rscript analysis/scrna_seq/23_clip.R
```

After [spatial preprocessing and expression analysis](../spatial/README.md), run these commands. The overlap script also needs the single-cell MARVEL results.

```sh
Rscript analysis/spatial/20_marvel.R
Rscript analysis/spatial/21_junction_overlap.R
```

For an independent check of Figure 4F using only the POSTAR3 export and submitted workbook, run the command below. It intersects S4 calls with CLIP targets and checks per-gene results against S5. The output goes to a separate `submitted/` directory.

```sh
Rscript analysis/scrna_seq/23_clip.R --submitted
```

Use R 4.4.2 with [MARVEL 2.0.5](https://github.com/wenweixiong/MARVEL/tree/1c6a64bbf97682a236ba9340edfaf9eade98780e), Matrix, SeuratObject, data.table, R.utils for compressed tables, dplyr, ggplot2, ggrepel, clusterProfiler, AnnotationDbi and org.Mm.eg.db. Workbook comparisons use readxl.

## Outputs and interpretation

Results appear in `results/scrna_seq/splicing/` and `results/spatial/splicing/`.

| Panels | Analysis and output |
| --- | --- |
| 4B, S7A | Mean floxed-region junction counts per mouse, one-sided Welch tests for WT > KO, transcript tracks and individual junctions. The aggregate uses SD. The individual junction display uses SEM. |
| 4C–E, S8, Tables S3–S4 | Pooled and subtype-level junction tests, KO-minus-WT usage, GO biological-process enrichment and direction counts. |
| 4F, Table S5 | CLIP candidate genes, matching junction calls and functional groups. |
| S7B–C | Hnrnpa1 transcript tracks, normalized mouse-level NMD junction counts for nine absorptive-lineage states and one-sided Wilcoxon tests for KO > WT. |
| 5D–E, S9F | Spatial DEG and DSJ counts, cross-platform DSJ gene overlap and selected spatial GO terms from junction enrichment and expression GSEA. The DEG portion of 5E comes from the spatial expression workflow. |

The reader aligns matrices by sample and barcode, combines duplicate gene symbols or junction intervals by summing counts and scales each gene library to 10,000 before protein-coding filtering. This reconstructs the normalized single-cell matrix directly from STARsolo. It uses the Seurat QC-passing cell set and its order. MARVEL retains uniquely assigned annotated junctions with both boundaries mapped to the same gene. WT is group 1 and KO is group 2.

| Setting | Single-cell | Spatial |
| --- | --- | --- |
| Gene detection in both groups | >10% | >5% |
| Junction detection in either group | >5% | >5% |
| Mean log2(CP10K + 1) | >1 | >1 |
| Label permutations and seed | 100, seed 1 | 100, seed 1 |
| Equal-size group downsampling | Enabled | Disabled |
| Nominal p-value | <0.05 | <0.05 |
| Absolute usage difference, percentage points | ≥5 | >5 |

MARVEL reports usage as pooled junction counts divided by pooled gene counts times 100. The scripts apply the submitted thresholds to the difference of the two reported usage percentages. Gene–junction classes are assigned to the resulting set by `IsoSwitch.10x`. The KO Krt13+Clu+ distal mature colonocytes are compared with pooled WT distal mature colonocytes in Figure 4E. S7C instead compares each annotated state between genotypes. The two S7C junctions are `chr15:103244029:103246345` and `chr15:103246422:103246544`. The mouse-level quantity is 10,000 × (summed junction counts + 1) / (summed Hnrnpa1 counts + 1), with a one-sided Wilcoxon normal approximation and continuity correction.

The Ptbp1 analysis retains junctions with at least one boundary inside chr10:79,858,752–79,860,194, matching the per-mouse script. Transcript tracks use GENCODE vM25 throughout. This keeps the reference and counts on mm10. The submitted drawing used a separate Ensembl transcript list, so model labels, spacing and the number of transcripts may differ. Workflow cartoons and the proposed NMD mechanism were drawn separately.

The mouse PTBP1 CLIP table was exported from POSTAR3 in June 2026. The matching records derive from C2C12 HITS-CLIP (E-MTAB-414, ERR039255 and ERR039256, Piranha_0.01). Use the complete target summary with columns `Target gene symbol`, `Target gene ID`, `Binding site records` and a protocol column beginning with `Protocol`. The analysis sums database records by trimmed, case-normalized symbol. Repeated transcript annotations at a position contribute separately. An overlap supports a candidate target at the gene level and cannot establish binding to a specific junction in colon.

## Validation checkpoints

- Compare `tested_junctions.csv`, `DSJ.csv` and `DSJ_counts.csv` with the submitted totals. Pooled single-cell analysis reported 41 of 6,758 junctions in 31 genes. The eight subtype comparisons reported 1,172 calls in 483 genes.
- The submitted POSTAR3 comparison contains 18 genes in 46 calls at 27 distinct junctions. The spatial analysis reported 77 lower-usage junctions and nine shared DSJ-associated genes.
- The optional workbook audit compares individual S3/S4 coordinates and classes. The spatial audit uses [the original spatial junction list](../../metadata/spatial_dsj_reference.tsv). Review `junction_audit.csv` for disagreements. The reference tables never determine the raw-data significance calls.
- Original normalized MARVEL matrices and barcode order are unavailable in the source scripts. Reordering cells can affect seeded downsampling and permutation p-values. Check `cell_order.csv` and `spot_order.csv` when results differ. Selected GO terms are plotted only if returned by the enrichment analysis. The tables keep the full simplified results at the original 0.10 reporting cutoff.
