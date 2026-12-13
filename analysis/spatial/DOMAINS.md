# Replay of Figure 5G–I

From the repository root, run the following command with Python, NumPy, pandas, Matplotlib and Pillow installed.

```sh
python analysis/spatial/08_reviewed_domains.py
```

Place the exported Seurat tables `domains_by_spot.tsv`, `domain_umap.tsv` and `visium_geometry.tsv` in `data/spatial/`. The optional `epithelial_spots.tsv` provides a second check on the pooled spot IDs. The script matches spots by sample and barcode and checks the image scale and spot diameter against [the registration table](../../metadata/he_registration.tsv). Matched H&E images at `data/spatial/he/<sample_id>.png` provide backgrounds when available.

All outputs go to `results/spatial/replay/`.

* **5G** uses the original UMAP coordinates and six reviewed domain labels in `Fig5G_domains.pdf`. The 16,446 retained spots are a subset of 18,505 pooled epithelial spots. The 2,059 excluded spots do not enter domain proportions.
* **5H** uses one observation per mouse. `domains_by_mouse.csv` contains each domain count, the total retained spots from that mouse and their ratio. `domains_summary.csv` and `Fig5H_domains.pdf` summarize those ratios by genotype as mean ± sample SD across eight WT or seven KO mice. Missing domains count as zero. Each mouse contributes equally.
* **5I** uses the submitted representative mice WT_698 and KO_709. `Fig5I_domains.pdf` shows the main Swiss rolls with the same visible spots as the submitted panel. The display crop leaves one WT spot and 37 KO spots outside the frame. `Fig5I_all_mice.pdf` includes the full set across all 15 mice. Cropping never changes the counts.

To reproduce the differential abundance test in supplementary methods S10 and the statistical analysis section, run the command below with Rscript, speckle and its dependencies including statmod installed.

```sh
python analysis/spatial/08_reviewed_domains.py --propeller
```

This option calls `speckle::propeller` on the spot labels, with mouse as replicate and genotype as group. It writes `domains_propeller.csv` and marks FDR < 0.05 in 5H. The default replay displays descriptive statistics only. For a fresh clustering and marker analysis use [steps 01 and 02](README.md). For unrolled epithelial domains see [step 11](UNROLLING.md).
