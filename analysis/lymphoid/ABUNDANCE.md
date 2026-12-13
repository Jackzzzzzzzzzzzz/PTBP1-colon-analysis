# Single-cell reference and spatial abundance

Supplementary Methods S15 covers a separate analysis of the published single-cell cohort. The reference starts from the six-sample Chen count export, with 10,795 cells and 23,930 genes. The epithelial-only Seurat object used for Figure 2 cannot supply the 14 non-epithelial populations needed here.

## Choose a starting point

Run the commands from the repository root. Results go under `results/lymphoid/abundance/`.

| Available input | What you can recover |
| --- | --- |
| Chen count export | Reference annotations and Figure S12A–D |
| Reference plus all 15 Space Ranger H5 files | Above plus new cell2location posterior means |
| Archived posterior means plus the reviewed compartment labels | Full Figure 7G including spot distributions, without model fitting |
| Archived C022 mouse summary | Mouse points and the exact test in Figure 7G, without spot distributions |

### Reference and model fitting

Use a separate Python 3.10 environment. Install the [PyTorch build for your system](https://pytorch.org/get-started/locally/) and then the analysis dependencies. The source notebook reports Python 3.10.20, torch 2.12.1 and Lightning 2.6.5. The requirements file pins the analysis packages and leaves the hardware-specific stack configurable.

```sh
python -m pip install -r environments/abundance.txt
python analysis/lymphoid/10_reference.py
python analysis/lymphoid/11_cell2location.py
```

1. Place `Chen_ScRNA_mm_Colon.h5ad` in `data/lymphoid/`. The original export stores raw UMI counts in `.raw` and the six sample labels in `obs["orig.ident"]`. A counts layer takes priority if available. As a fallback, place `GSE245188_Chen_ScRNA_mm_Colon.RData.gz` from [GEO GSE245188](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE245188) in that folder. The script calls `10_export_geo.R` with Rscript, Seurat 5 and Matrix to export the RNA counts. This is a reconstructed path from the companion dataset. Its equivalence to the original H5AD has not been verified. Allow several GB of temporary disk space.
2. The Scanpy step retains cells with more than 500 and fewer than 10,000 detected genes and less than 20% mitochondrial counts. It clusters a log-normalized copy and transfers annotations to raw counts. The study used 7,711 cells, 3,584 IECs and 4,127 non-IECs. S12A uses full-reference UMAP coordinates. S12B–D show all 15 cell types. Color scales each gene's mean log expression from zero to one across cell types. Dot area represents the proportion expressing the gene. Individual PDFs and plotting tables accompany `reference_counts.h5ad`.
3. The original manual annotations apply to the 28 clusters in the source notebook. If their sizes change, review the exported Wilcoxon markers and panel scores in `cluster_markers.csv` and `cluster_scores.csv`. For reviewed labels use `data/lymphoid/cluster_labels.csv` with a header `cluster,cell_type`, one row per observed cluster and the 15 category names in `10_reference.py`. This optional file overrides the original mapping. Equal cluster sizes alone cannot guarantee identical assignments.
4. Supply `data/spatial/<sample_id>/outs/filtered_feature_bc_matrix.h5` for each retained sample in [visium.tsv](../../metadata/visium.tsv). The reader also accepts original directory names such as `KO1_709` for `KO_709`. Use a single directory per sample. The model uses untransformed counts, excludes mitochondrial genes before alignment and checks for 27,638 spots and 13,763 shared genes.
5. The reference regression uses 14,632 genes and 500 epochs. The executed spatial notebook trained the same model for 30,000 then 40,000 epochs, with 30 expected cells per location and detection alpha 20. Both models use 1,000 posterior samples. A CUDA GPU is strongly recommended. If the reference regression is already complete, add `--signatures results/lymphoid/abundance/reference_signatures.csv` to step 11. New fits can differ from the original posterior. This implementation sets the scvi seed to zero.

### Optional restart from saved models

The two original H5AD checkpoints support independent restarts. The first command regenerates the S12 plots and tables from the saved log-normalized matrix and UMAP coordinates. It skips raw-count annotation. The second command reads saved reference signatures and fits only the spatial model. It still needs the 15 Space Ranger files.

```sh
python analysis/lymphoid/10_reference.py --scanpy-checkpoint data/lymphoid/scrna_reference_scanpy_analysis.h5ad
python analysis/lymphoid/11_cell2location.py --signatures data/lymphoid/scrna_reference_raw_counts_with_signatures.h5ad
```

### Figure 7G from spot estimates

```sh
Rscript analysis/lymphoid/01_frequencies.R
python analysis/lymphoid/12_dz_b_cells.py
```

The first command produces `results/lymphoid/compartments.csv`. Step 12 joins the reviewed DZ-like spots to the model's `means_cell_abundance_w_sf.csv` using the mouse ID and 10x barcode. To reuse the original posterior instead, supply one of the two optional paths below.

```sh
python analysis/lymphoid/12_dz_b_cells.py --posterior data/lymphoid/means_cell_abundance_w_sf.csv
python analysis/lymphoid/12_dz_b_cells.py --posterior data/lymphoid/spatial_cell2location_post_qc.h5ad
```

The endpoint uses the `B cells` posterior mean in cells per spot. `Cycling B cells` is a separate factor. The analysis averages DZ-like spots within each focus, then weights all such foci equally within each mouse. Mice without a DZ-like spot do not enter the test. In the reviewed partition, 121 spots map to 25 foci in 8 WT and 6 KO mice. The PDF displays individual spots, half-violins and mouse means. Separate CSVs give spot, focus and mouse estimates and the exhaustive two-sided permutation test.

### Figure 7G from the original mouse table

This route needs only NumPy, pandas and Matplotlib. Supply the original table from the C022 notebook.

```sh
python analysis/lymphoid/12_dz_b_cells.py --mouse-table data/lymphoid/cell2location_C022_substructure_composition_by_mouse.csv
```

Outputs go to `mouse_only/`. The archived `absolute_mean` values yield WT 10.670 and KO 5.753 inferred B cells per spot. Of 3,003 mouse-label assignments, 86 have an absolute difference at least as large as the observed one, giving p = 0.028638. The mouse summary cannot recover spot distributions.

## Source decisions

The reference annotation, marker panels and model settings follow `Old_Cell2location_reviewed.ipynb`. S12 uses the marker subsets displayed in the submitted panels. The final C022 compartment selection, absolute posterior means and equal focus weighting follow `Final_colonic_lymphoid_cell_composition_C022_Figure7.ipynb`. Earlier focus classifiers, q05 sensitivity analyses, relative compositions and non-IEC subclustering are outside this endpoint.
