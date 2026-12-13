# Software setup

## Short runs and figure replay

The `smoke` profile uses only the Python standard library and base R. The `replay` profile was checked with Python 3.12 and base R 4.6 through WebR. Use a local `Rscript` executable for the commands below. The Python requirements capture the versions used for replay and loom extraction. The R package `png` adds H&E underlays to the six transect checks. Python generates the section and lymphoid overlays independently.

```sh
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r environments/replay.txt
Rscript -e 'install.packages("png", repos="https://cloud.r-project.org")'
python run.py smoke
python run.py replay --check
python run.py replay
```

Use the repository root as the working directory. The last two commands require the [archived inputs](../metadata/README.md). Output goes into `results/`. The version of R used for replay differs from the study environment below.

## Reanalysis in R

The study used R 4.4.2, Seurat 5.3.0 and Bioconductor 3.20 packages, including org.Mm.eg.db and GO.db 3.20.0, AnnotationDbi 1.68.0, clusterProfiler 4.14.6 and singscore 1.26.0. Other reported versions include monocle3 1.4.26, emmeans 2.0.2 and MARVEL 2.0.5. The optional native igraph Leiden refit in the lymphoid analysis uses Seurat 5.4.0. The scripts use Seurat v5 assays. Use a separate R 4.4 library for the full analysis.

```sh
Rscript environments/packages.R list
Rscript environments/packages.R install
Rscript environments/packages.R check
```

`install` requests missing packages from CRAN, Bioconductor and GitHub. It is a setup aid. The original complete library lockfile was unavailable, and newly resolved package versions can differ. The MARVEL source is fixed to the study 2.0.5 release commit. For exact comparisons, preserve the versions above and the gene-set and annotation files used by each workflow. Some packages require a C++ toolchain and system libraries for HDF5, GDAL, GEOS, PROJ and units. The spatial tests compile Rcpp code at runtime. For a smaller installation, consult the workflow-specific package lists.

## Separate Python environments for model fitting

Only fresh inference requires these environments. The existing loom export works with `replay.txt`. The pySCENIC requirements are a suggested compatible stack for 0.12.1. The [abundance workflow](../analysis/lymphoid/ABUNDANCE.md) documents the Scanpy and cell2location inputs. Choose the matching PyTorch build before installing its dependencies.

```sh
python3.10 -m venv .venv-scenic
.venv-scenic/bin/python -m pip install -r environments/scenic.txt
export PYTHON_SCENIC="$PWD/.venv-scenic/bin/python"

python3.10 -m venv .venv-abundance
# Install the appropriate PyTorch build into .venv-abundance first.
.venv-abundance/bin/python -m pip install -r environments/abundance.txt
export PYTHON_ABUNDANCE="$PWD/.venv-abundance/bin/python"
```

The runner uses the current Python for other scripts. Set `RSCRIPT` to the executable path if R is outside your PATH. The [raw-read scripts](../analysis/scrna_seq/ALIGNMENT.md) use STAR 2.7.11b, the SRA Toolkit and Space Ranger 3.0.1. The scripts require separate installations of those tools. Fiji 1.54p can export the transect endpoints. The Prism archive reader uses the internal tables from Prism 11.0.2 projects without launching Prism.

