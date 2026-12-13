# Spatial expression around lymphoid structures

Figures 7H–J and S16 use Supplementary Methods S16. Run from the repository root.

## Choice of mask

The archived spatial comparison used **918 interior spots**. The reviewed C022 assignments used in 7A–G contain **934 spots**. Comparing barcodes showed that the comparison dropped 17 C022 spots and included one other spot. `data/lymphoid/ring_mask_delta.tsv` records only those differences. This restores the historical analysis population without changing the classification used for frequencies, cell abundance or Hallmark analysis. The reason for the difference is unresolved.

Step 20 constructs one adjacency graph per section. Spots within 1.25 times the median nearest-neighbor distance are linked. A multi-source search starts at the interior mask, counts each exterior spot once and stops at three edges. The [per-mouse checks](../../metadata/ring_counts.tsv) cover all 15 mice, 3,979 exterior spots and 8,985 edges between them. The three rings contain 1,152, 1,358 and 1,469 spots. The 88 classifier genes in [ring_exclusions.txt](../../metadata/ring_exclusions.txt) belong to this analysis. The exclusion set for S14 is different.

## Recompute the spatial tests

With the filtered spatial count matrix and coordinates, run `python run.py rings`. Alternatively, after generating `results/spatial/tissue.rds` with the whole-tissue workflow, run the commands below. The full workflow uses this second route.

```sh
Rscript analysis/lymphoid/01_frequencies.R
Rscript analysis/lymphoid/20_rings.R
Rscript analysis/lymphoid/21_pattern_tests.R
Rscript analysis/lymphoid/22_detection.R
Rscript analysis/lymphoid/23_go.R
```

Outputs go to `results/lymphoid/rings/`. Step 20 saves the count subset and spot membership, a map of WT 713 and an S100a9 comparison with KO 709. Step 21 is compute-intensive. It needs a C++ toolchain for Rcpp. Keep `PTBP1_CORES=1` on Windows. On systems supporting forked processes, a larger value enables parallel gene testing. Each Ripley chunk has an input and configuration signature so interrupted runs can reuse matching results.

- Library sizes include all retained count rows. The expression transform is log1p of counts per 10,000. Remove mitochondrial genes from testing. Require at least three expressing spots and ten total counts.
- SPARK-X uses counts and adjusts for library size. The one-sided Moran test uses binary adjacency. The two-sided mark-weighted K test uses translation correction, radii 0–3.1 in 0.1-pitch increments and 9,999 random relabelings. The implementation checks its K estimator against spatstat before the global envelope test.
- Apply BH correction within mouse and method before removing classifier genes. Treat an untestable mouse as missing. Require at least three testable mice per genotype. Compare the number detected at q < 0.05 by two-sided Fisher tests. The published method lists use nominal p < 0.05. This endpoint measures spatial detection frequency.
- GO biological process enrichment uses the eligible background per method, annotation including GO ancestors, terms with 10–500 mapped genes and a one-sided hypergeometric test. Apply BH correction separately within each method. The study used org.Mm.eg.db and GO.db 3.20.0.

## Recalculate from saved mouse tests

```sh
Rscript analysis/lymphoid/01_frequencies.R
Rscript analysis/lymphoid/20_rings.R --archived
Rscript analysis/lymphoid/22_detection.R --archived
Rscript analysis/lymphoid/23_go.R --archived
```

This path writes to `results/lymphoid/replay/`. In addition to the focus inputs and mask changes, it needs the three files under `data/lymphoid/` described in [metadata](../../metadata/README.md). It rebuilds the graph and recalculates Fisher tests, overlap counts and GO statistics from archived p-values and term margins. Use step 21 and the default step 23 for a new spatial fit and fresh ontology mapping.

The archived input yields 10,789 eligible genes per method. SPARK-X identifies 94, Moran’s I identifies 153 and Ripley’s K identifies 94. In total 47 meet the criterion in at least two methods and ten in all three. In `S100a9.csv`, five of five eligible KO mice show spatial signal by each method. Among four eligible WT mice, one meets the Moran criterion and none meet the other two. The maps use a shared color range. Without registered H&E images they show spots alone.


### Optional H&E overlays

After `20_rings.R --archived`, run `python analysis/lymphoid/24_he.py`. With `WT_713.png` and `KO_709.png` in `data/spatial/he/`, this adds `Fig7J_HE.pdf` and `FigS16_HE.pdf` to `results/lymphoid/replay/`. These use [approximate registration](../spatial/README.md#he-registration-for-the-replay-plots). The display reads the graph-derived ring labels from `ring_membership.csv` and checks the expression transform and all four spot counts against step 20. If either section image is missing, the original coordinate plots remain available.
