# Study identifiers and local inputs

## Reference tables in this directory

Use the sample ID as the mouse identifier within Visium. Single-cell mouse IDs use a different naming system. No cross-cohort pairing is implied.

| File | Role |
| --- | --- |
| [scrna.tsv](scrna.tsv) | SRA run and mouse ID for each of the six single-cell libraries. |
| [visium.tsv](visium.tsv) | 15 retained sections, final genotype, raw library prefix, original image slot and six-section unrolling subset. See [sample name corrections](../analysis/scrna_seq/ALIGNMENT.md#3-visium-expression-registration-and-junctions). KO_691 was excluded during QC. |
| [he_registration.tsv](he_registration.tsv) | Dimensions, original image scale, spot diameter and H&E orientation checks. See [registration checks](../analysis/spatial/README.md#he-registration-for-the-replay-plots). |
| [lymphoid_tissue_counts.tsv](lymphoid_tissue_counts.tsv) | Per-mouse denominators for focus frequencies. |
| [lymphoid_programs.tsv](lymphoid_programs.tsv) and [lymphoid_weights.tsv](lymphoid_weights.tsv) | Marker programs and reference weights used to check the lymphoid signature. |
| [ring_counts.tsv](ring_counts.tsv), [ring_exclusions.txt](ring_exclusions.txt) | Section-level checks and classifier exclusions for S16. |
| [spatial_dsj_reference.tsv](spatial_dsj_reference.tsv) | Submitted spatial junction coordinates, genes and classes for overlap and regression checks. Fresh significance calls are made from the junction counts. |

## Inputs for replay

The archived exports are separate from Git. Put the extracted `data/` folder beside `run.py`. For v3, verify all 51 inputs from the repository root, then start the replay.

```sh
shasum -a 256 -c data/PTBP1_replay_v3_SHA256.txt
python run.py replay --check
python run.py replay
```

For v2, verify the 50 inputs with `data/PTBP1_replay_v2_SHA256.txt` and run the same replay command. For the original archive use `data/PTBP1_replay_SHA256.txt` and `python run.py replay-v1`. Use only trusted R objects. The analysis writes into `results/`.

| Location under `data/` | Files and role |
| --- | --- |
| Root | `Supplement_Tables.xlsx`, original combined S1–S7 workbook for the [submitted tables](../analysis/validation/README.md#submitted-tables) and SCT comparisons. |
| `validation/` | `mouse_values.csv`, 420 observations extracted from six [Prism archives](../analysis/validation/README.md). |
| `scrna_seq/` | `iec_display.tsv`, `iec_sct.npz`, `iec_sct_genes.txt`, `iec_sct_cells.txt`, `regulon_auc.csv.gz`. See [formats and export](../analysis/scrna_seq/SCRNA_REPLAY.md). |
| `spatial/` | `tissue_labels.tsv` with 27,638 keyed annotations, `shared_degs.csv` with the column `gene` and six paired-endpoint CSVs in `transects/`. The 15 PNGs under `he/` are optional for plots. |
| `spatial/` from v2 onward | `domains_by_spot.tsv`, `domain_umap.tsv`, `epithelial_spots.tsv`, `visium_geometry.tsv` and `original_unrolling.tsv` from the [local export](../analysis/spatial/README.md#export-small-tables-from-local-seurat-files). See [5G–I](../analysis/spatial/DOMAINS.md) and [6B](../analysis/spatial/UNROLLING.md). |
| `spatial/` in v3 | `state_scores.tsv` from [00_recover_scores.R](../analysis/spatial/00_recover_scores.R). Recomputed transfer scores for 11 states, normalized within each of 18,505 epithelial spots across 15 mice. See [6C–D and S11A,D](../analysis/spatial/UNROLLING.md#standalone-state-profiles) and [S11B–C](../analysis/spatial/README.md#goblet-scores-across-15-mice). |
| `lymphoid/` | `lymphoid_reference.tsv` and `lymphoid_focus_review.tsv` for the reviewed C022 labels. `ring_mask_delta.tsv` for the historical surrounding-tissue mask. See [reviewed inputs](../analysis/lymphoid/README.md#reviewed-inputs). |
| `lymphoid/` | `focus_umap.tsv`, `spot_umap.tsv`, `focus_markers.tsv` and `compartment_markers.tsv`. See [plotting fields](../analysis/lymphoid/README.md#replot-from-saved-summaries). |
| `lymphoid/` | `cell2location_C022_substructure_composition_by_mouse.csv` for the [DZ-like B-cell comparison](../analysis/lymphoid/ABUNDANCE.md). |
| `lymphoid/` | `tissue_xy.tsv`, `ring_tests.rds` and `ring_go.csv` for [surrounding-tissue analysis](../analysis/lymphoid/RINGS.md). |

`lymphoid_reference.tsv` pairs `sample_id` and `barcode` with `tissue`, `focus_id` and `cluster`. Blank assignments denote training spots outside the reviewed foci. `lymphoid_focus_review.tsv` uses `sample_id`, `focus_id`, `base_class`, `review_unassigned`, `t_region` and `gc_support`. The mask changes use `spot_id` and `action` (include or exclude). These spot and focus tables are local analysis inputs.

`tissue_xy.tsv` has one row per spot. The fields are `cell`, `sample_id`, `image`, `original_coord_x`, `original_coord_y`, `S100a9` and `library_size`. Cell names include the sample prefix and barcode suffix. The coordinate pair is in full-resolution Visium pixels. The last two columns are raw counts and total retained UMIs.

`ring_tests.rds` is a data frame with `method`, `gene`, `sample_id`, `genotype` and `p_spatial`. Methods are `SPARK_X`, `Moran_I` and `Ripley_Kmark`. Missing probabilities indicate untestable mouse–gene combinations. `ring_go.csv` holds the original GO term, description, overlap genes, overlap count, pathway background count, selected gene count, universe count, selection method and archived probabilities. Replay recalculates enrichment from these margins.

## Additional files for reanalysis

See [raw reads and references](../analysis/scrna_seq/ALIGNMENT.md) for the optional preprocessing steps. The [score export](../analysis/spatial/README.md#recover-cell-state-scores) supplies `spatial/state_scores.tsv` for the standalone state profiles.

`scrna_seq/iec_annotations.csv` supplies reviewed IEC labels. `scrna_seq/regulon_targets.csv` records regulon membership. The POSTAR3 export in the same folder is for [CLIP overlap](../analysis/scrna_seq/SPLICING.md). The separate filtered `spatial/counts.rds` file works with `lymphoid/tissue_xy.tsv` for whole-tissue reanalysis. `lymphoid/genes.txt` lists filtered gene symbols. The count file is optional for replay. Fresh reference fitting, splice-junction testing and unrolling use additional inputs detailed in the workflow guides.

