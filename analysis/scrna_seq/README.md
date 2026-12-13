# Single-cell RNA sequencing

These scripts cover Supplementary Methods S6–S8 and S17. See [splice-junction analysis](SPLICING.md) for S9. The independent Scanpy reference for spatial cell abundance is described in [lymphoid analysis](../lymphoid/README.md).

For the lightweight Python replay of archived IEC plots and the differential-expression audit, see [IEC replay](SCRNA_REPLAY.md).

## Inputs

The six colonic libraries are from [PRJNA1027348](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1027348). The workflow starts with STARsolo 2.7.11b outputs for mm10, GENCODE vM25, with `--soloFeatures Gene SJ`. Use the sample mapping in the original import script.

| Mouse | SRA run | Gene counts |
|---|---|---|
| WT1 | SRR26373164 | `data/scrna_seq/WT1/Gene/filtered/` |
| WT2 | SRR26373165 | `data/scrna_seq/WT2/Gene/filtered/` |
| WT3 | SRR26373166 | `data/scrna_seq/WT3/Gene/filtered/` |
| KO1 | SRR26373167 | `data/scrna_seq/KO1/Gene/filtered/` |
| KO2 | SRR26373168 | `data/scrna_seq/KO2/Gene/filtered/` |
| KO3 | SRR26373169 | `data/scrna_seq/KO3/Gene/filtered/` |

Each directory requires `matrix.mtx`, `barcodes.tsv`, and either `features.tsv` or `genes.tsv`, with gene symbols in column two. Gzip compression is supported. Use one copy of each file. See S9 for junction inputs. Read alignment settings beyond those specified in S6 are outside these scripts.

## Restart from the original IEC Seurat object

Place `SC_Chen_IEC_Subset_JZ_Reanalyzed.rds` in `data/scrna_seq/`. Either 5,955-cell version works under that filename. The two versions have identical SCT expression data, cell order and UMAP. They differ in label vocabulary. The TF subset has 5,927 cells and cannot replace this reference.

Run the following command **in place of step 01** to reuse the archived RNA counts, SCT model, PCA and UMAP without STARsolo gene matrices. Continue with steps 02–05. This restart produces panels 2B–D and the shared reference `results/scrna_seq/iec.rds`. Whole-tissue panels 2A and S2A–B, all-cell clustering and `all_cells.rds` still require the six gene matrices. Junction analyses also require their STARsolo inputs.

```sh
Rscript analysis/scrna_seq/01_preprocess.R --archived-iec
```

To export just the reviewed annotations and original UMAP for a separate full rerun or lightweight replay, use the following command.

```sh
Rscript analysis/scrna_seq/00_import_iec_annotations.R
```

This writes `data/scrna_seq/iec_annotations.csv` (cell and state) and `data/scrna_seq/iec_display.tsv` (metadata, UMAP and post-QC measures). The adapter protects existing files and checks the 11 unmerged labels, subtype counts, 2,609 WT and 3,346 KO cells and barcode suffixes against the six mouse IDs. It strips an optional `-1` before the mouse suffix and rejects duplicates. Full preprocessing checks exported barcodes against filtered matrices and recomputes the embeddings. Neither command changes the source RDS.

## Execution

Run from the repository root. Each process starts independently. Output files are under `results/scrna_seq/`.

| Command | Panels and outputs |
|---|---|
| `Rscript analysis/scrna_seq/01_preprocess.R` | 2A–D, S2A–B. QC, markers, Seurat objects, per-mouse proportions, propeller FDR, IEC counts for pySCENIC. |
| `Rscript analysis/scrna_seq/02_indices.R` | 2F–J, S2C–D. Scores, mouse medians, Tukey contrasts, Welch test, Monocle3 trajectory and Spearman association. |
| `Rscript analysis/scrna_seq/03_expression.R` | 3A–C, S3, S4A–B, S1–S2 expression results. DE tests, threshold audit, GO assignments, ranked GSEA and leading-edge plots. |
| `python analysis/scrna_seq/04_scenic.py` | Export AUC and membership from an existing loom or infer regulons with pySCENIC. |
| `Rscript analysis/scrna_seq/05_regulons.R` | 3F–G, S5. Matched AUC, differential activity, Hallmark target enrichment and row-scaled heatmap. |

Steps 02 and 03 each require 01. Step 05 requires 01 and 04. The manually assembled schematics in 2B and 2E are omitted. Panel lettering and typography may differ.

## Annotation and checks

- The original per-mouse object construction used at least three cells per feature and 200 detected features per cell. S2A–B precede the subsequent filters of more than 500 and fewer than 10,000 genes and less than 20% mitochondrial reads.
- The two Seurat analyses use 3,000 SCT features, mitochondrial regression, 30 PCs and Leiden resolution 0.8. The RNA layer is joined before the IEC SCT refit. The original whole-tissue IEC clusters were 1–5, 7–9, 12 and 14. Cluster IDs can change with alignment, library versions and graph construction.
- The numbered IEC lookup reconstructs the source script's 13 clusters and 11 states. Clusters 3 and 9 are grouped as Mid-MC, and 10 and 11 as WT-DMC. The state-count check guards against applying this mapping to an incompatible run. Inspect the two marker files and the state-count check before interpreting a rerun. Matching counts alone do not establish barcode identity.
- To use reviewed assignments, place `iec_annotations.csv` in `data/scrna_seq/` with one row per IEC and columns `cell` and `state`. Cell names use the STARsolo barcode without a terminal `-1`, followed by an underscore and mouse ID. This file overrides both cluster lookups. State names must match the second column below.
- `all_cells.rds` retains the quality-controlled cells. `iec.rds` is the shared SCT-normalized reference for junction analysis and spatial transfer. Metadata include `orig.ident` (mouse), `genotype`, and both label systems. WT and KO prefixes in state names denote transcriptomic subtypes. The genotype comparison uses actual mouse genotype.

| Original celltype | State |
|---|---|
| Stem | Stem |
| TACs | TAC |
| TrC | AP |
| Mid-MC | Mid-MC |
| IC-P MC | WT-PMC |
| IQ-P MC | KO-PMC |
| IC-D MC | WT-DMC |
| IQ-D MC | KO-DMC |
| Krt13+Clu+ D-MC | Krt13+Clu+ D-MC |
| Goblet | Goblet + SP |
| EECs | EEC |

## Analysis choices

The regional plots use the centered, bidirectional singscore from S7, shifted by the midpoint of two Gaussian components fitted to mature colonocytes with `mclust`. The four crypt-depth programs are standardized over all IECs before softmax weighting. Figure 2G and the trajectory use the centered crypt-depth index. Figure 2J and S2C use its z-score across the nine absorptive states, as in the archived plotting script. Both versions are exported. Monocle3 fits one trajectory to WT and KO. Concordance uses finite pseudotimes from the nine absorptive states. Disconnected counts are recorded in `trajectory_Spearman.csv`.

For a lightweight replay from the same archived SCT files as steps 06–07, run `python analysis/scrna_seq/09_scores.py`. This writes 2F, 2G, 2J, S2C and S2D to `results/scrna_seq/scores/`. It computes marker ranks within each cell using minimum ranks for ties. The two-component fit compares equal and unequal variances by BIC. The standardized 2J fractions average 2.04% in WT and 12.75% in KO (two-sided Welch P = 0.0124). The alternative unstandardized fractions are included for comparison. Step 02 supplies the mixed-model comparisons, Tukey letters and trajectory.

DE compares cells with detection in at least 25% of either group and Seurat Bonferroni-adjusted P < 0.05. Proximal and distal states are combined within region. GSEA ranks all tested genes before fold-change and significance filters. Display terms are listed in `gsea_panels.R`.

**Cutoff check.** Absolute log2 fold change > 0.5 reproduced the pooled and subtype counts in the archived SCT data. Step 03 uses this cutoff for `DEG_*.csv` and records the > 1 cutoff stated in S8 and Table S1 in `alternate_DEG_*.csv`. See `DEG_threshold_audit.csv` for both counts. The two cutoffs yield 403 and 94 pooled genes, respectively.

**Krt13+Clu+ comparison.** Figure 3A follows the original subtype script, comparing all 136 Krt13+Clu+ cells with all 480 WT-DMC cells across both genotypes (`Krt13_Clu_state`, 1,586 higher and 405 lower). GSEA uses the genotype-restricted comparison from the original GSEA script, 129 KO Krt13+Clu+ cells versus 478 WT distal mature colonocytes (`Krt13_Clu`, 1,517 higher and 403 lower).

With the submitted workbook alone, run `python analysis/validation/03_submitted_tables.py` for a separate replay of the exported results. This checks the S2 thresholds and redraws 3A and S4A without inferring new differential expression. The eighth 3A row comes from the original plot summary because S1 contains seven rows.

## Regulon inputs

The original downstream scripts imported `pyscenic_output.loom`. For the closest replay, put that file in `data/scrna_seq/`. Step 04 reads the original `CellID`, `Gene`, `RegulonsAUC` and `Regulons` fields with h5py and NumPy. Check the number of matched barcodes in `scenic_barcode_audit.csv`.

Without the original loom, step 04 reconstructs a fresh pySCENIC 0.12.1 run from the IEC RNA counts. Provide mouse TF symbols, one per line in `data/scrna_seq/cistarget/tfs.txt`, compatible motif annotations in `motifs.tbl`, and mm10 gene-ranking databases as `*.feather` in the same directory. The commands run GRNBoost2, ctx and AUCell, with the seed fixed to 2025 where supported. The original command line, random seed, database versions and exact input matrix were unavailable. A fresh run may therefore return different regulons.

Step 05 matches 5,927 of 5,955 IECs to the original 7,197 loom barcodes, consistent with the saved TF subset (2,587 WT, 3,340 KO). All 5,955 IECs remain eligible for gene expression. The 28 unmatched cells have no imputed AUC. For Figure 3F, the original SeuratExtend waterfall uses the natural logarithm of the ratio of mean AUCs after adding 0.01 to each mean. The axis here names that scale explicitly. Color shows the signed negative log10 of the unadjusted, two-sided Welch P value on raw AUC. The top 50 per direction for 3G and S5 instead follow Seurat v5 TF data-layer fold changes. Standardization in S5 precedes removal of five minor genotype–state groups from display.

Target sets are tested separately by direction against the union of regulon targets with BH adjustment. For offline use, provide `data/scrna_seq/hallmark_mouse.csv` with `gs_name` and `gene_symbol` columns. Otherwise msigdbr retrieves the mouse orthologs of Hallmark genes and the script saves that mapping. Database version affects enrichment.

See [replaying the archived SCT analysis](SCRNA_REPLAY.md) for the portable matrix and figure checks.
