# Replaying the archived IEC analysis

These Python scripts start from the original 5,955 epithelial cells. They reuse the reviewed states, UMAP and SCT assay. For raw counts, clustering, Propeller and enrichment, see the [R workflow](README.md).

## Inputs and commands

Place the following files in `data/scrna_seq/`. Use the same IEC object for the matrix and names.

| File | Contents |
|---|---|
| `iec_sct.npz` | SciPy sparse matrix of the original SCT data slot. Each entry is log1p of an SCT-corrected count. Rows are 21,690 genes and columns are 5,955 cells. |
| `iec_sct_genes.txt` | One gene symbol per matrix row, in order, without a header. |
| `iec_sct_cells.txt` | One unique barcode with mouse suffix per matrix column, in order, without a header. |
| `iec_display.tsv` | Tab-separated cell metadata. The key `cell` matches the barcode file. `orig.ident` is the mouse ID, `genotype` is WT or KO, `state` is one of the 11 unmerged IEC labels, and `UMAP_1` and `UMAP_2` give the archived coordinates. |

Step 07 also needs `data/Supplement_Tables.xlsx`. Run from the repository root with NumPy, SciPy, pandas, Matplotlib and openpyxl.

```sh
python analysis/scrna_seq/06_reviewed_iec.py
python analysis/scrna_seq/07_audit.py
```

## Figure outputs

Step 06 writes PDFs and plotting tables to `results/scrna_seq/reviewed/`. Figure 2B shows the original UMAP. In 2C, dot diameter represents percent expressed. Color scales log1p of the mean corrected count across states for each marker. Figure 2D shows each mouse and the genotype mean ± SD, including zero counts. Run R step 01 for Propeller FDR annotations. Figures 3C and S4B pool the two regional states within P-MC and D-MC and retain Mid-MC separately. Asterisks indicate two-sided cell-level Wilcoxon tests with Bonferroni-adjusted P < 0.05.

Step 07 writes `Fig3A_SCT.pdf`, counts for both cutoffs, per-contrast DEG lists at |log₂FC| > 0.5, `S2_gene_audit.csv` and `summary.txt` to `results/scrna_seq/audit/`. The tests use Seurat 5 conventions. Detection fractions are rounded to three decimals before requiring at least 0.25 in either group. The fold change uses a pseudocount of one added to each group sum before division by group size. P values use a two-sided asymptotic Mann–Whitney test with tie and continuity corrections, followed by Bonferroni adjustment across all assay genes.

## What the audit established

At |log₂FC| > 0.5 the archived assay recovers all 403 Table S2 genes and the directional counts for all eight Figure 3A rows. At > 1 it recovers 94 pooled genes and none of the eight directional count pairs match. The Goblet + SP row comes from the original plotting script because the submitted Table S1 has seven rows.

The 1,991-gene injury row uses all 136 Krt13⁺Clu⁺ D-MCs versus all 480 cells in the WT-dominant distal state. Both groups contain both genotypes. Restricting to KO injury cells versus WT cells from the two distal states gives 1,920 genes. Restricting that WT reference to the WT-dominant state gives 2,064. The figure labels the state comparison explicitly. The audit table keeps all three definitions.

## Recreating the exports

The replay accepts a compressed loom export as `data/scrna_seq/regulon_auc.csv.gz`. Its first column is `cell` and each subsequent column holds one regulon's activity. It preserves every original loom barcode. With the [original IEC and loom files](README.md#regulon-inputs), the following commands create the inputs for steps 06–09. Skip the export if using prepared inputs. The matrix conversion needs space for an intermediate Matrix Market file.

```sh
Rscript analysis/scrna_seq/00_export_sct.R
python -c "from scipy.io import mmread; from scipy.sparse import save_npz; stem='data/scrna_seq/iec_sct'; save_npz(stem+'.npz', mmread(stem+'.mtx').tocsc())"
python analysis/scrna_seq/04_scenic.py
gzip -c results/scrna_seq/regulon_auc.csv > data/scrna_seq/regulon_auc.csv.gz
python run.py iec
```

Step 08 outputs the waterfall and heatmap for 3F and S5, AUC tables and the 28 unmatched barcodes. Step 09 computes within-cell ranks, regional and maturation scores, mouse summaries and the Figure 2J Welch test. It draws 2F, 2G, 2J and S2C–D. The R workflow supplies the mixed models, trajectory and target enrichment.

