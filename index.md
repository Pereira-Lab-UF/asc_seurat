# Asc-Seurat v3

**Asc-Seurat** is a web application for single-cell RNA-seq analysis,
built around [Seurat v6](https://satijalab.org/seurat/). It walks you
through the full scRNA-seq data analysis workflow: quality control,
normalization, clustering, differential expression, trajectory
inference, cell-type annotation, and publication-ready visualization.

**The new release (v3) is a full modernization of the app.** It includes
improvements on the interface, removal of outdated tools, easier
installation (either as an R package or a Docker image), while
maintaining the easy-to-use, end-to-end workflow that made it accessible
to users without programming experience.  

![Asc-Seurat v3 home screen](docs/images/v3/v3_home.png)  
*Asc-Seurat v3 home screen.*

------------------------------------------------------------------------

## Table of contents

- [What you can do with Asc-Seurat](#what-you-can-do-with-asc-seurat)
- [What’s new in v3](#whats-new-in-v3)
- [Quick start](#quick-start)
  - [Option 1 — Docker (recommended)](#option-1--docker-recommended)
  - [Option 2 — R package from GitHub](#option-2--r-package-from-github)
    - [Python dependencies for PAGA (only needed if you are installing
      the package and dependencies
      manually).](#python-dependencies-for-paga-only-needed-if-you-are-installing-the-package-and-dependencies-manually)
- [First run: the Demo tab](#first-run-the-demo-tab)
- [Resource and configuration notes](#resource-and-configuration-notes)
- [Documentation](#documentation)
- [Citation](#citation)
- [License](#license)

------------------------------------------------------------------------

## What you can do with Asc-Seurat

- **Load data from many formats** — 10X Genomics directories, 10X HDF5,
  CSV/TSV count matrices, AnnData, and existing Seurat objects.
- **Quality control and filtering** — interactive violin plots, per-cell
  metric thresholds, and optional doublet removal.
- **Normalization and clustering** — `LogNormalize` or `SCTransform`,
  UMAP and t-SNE embeddings, and a built-in control to rename clusters
  with biological labels before moving on.
- **Differential expression** — cluster markers, between-cluster DE, and
  between-sample DE for integrated datasets.
- **Multi-sample integration** — declare your samples inline (no
  separate config file), set per-sample QC, and integrate with RPCA
  (Seurat) or Harmony.
- **Trajectory inference** — three supported methods: Slingshot, PAGA,
  Monocle 3. User can also identify trajectory-associated genes.
- **Cell-type annotation** — automated labelling with against reference
  atlases.
- **Advanced plots** — stacked violin and multi-gene dot plots, with
  control over gene and cluster ordering.
- **Per-gene plot bundles** — download a zipped collection of every plot
  for a selected gene in one click.
- **Bookmarking and session reports** — capture the state of an analysis
  and reproduce or share it later.

## What’s new in v3

- **Powered by Seurat v6.** Uses Seurat v6’s C++ optimizations and
  native multithreading
  ([`Seurat::setThreads()`](https://satijalab.org/seurat/reference/setThreads.html))
  for substantially faster normalization, PCA, clustering, marker
  discovery, and integration. Older Seurat v3/v4/v5 `.rds` objects
  continue to load automatically via `UpdateSeuratObject()`.
- **Available as an R package.** Install directly from GitHub with the
  latest CRAN, Bioconductor, and GitHub dependencies and launch with
  [`ascseurat::run_app()`](https://pereira-lab-uf.github.io/asc_seurat/reference/run_app.md).
- **Improved Docker image.** Built on the latest R release
  (`rocker/r-ver:4.6.2`) with Seurat v6 and the newest versions of all
  CRAN, Bioconductor, and Python dependencies bundled (`glmGamPoi`,
  `presto`, `monocle3`, `PseudotimeDE`, `scMaSigPro`, `tradeSeq`,
  `scanpy`).
- **Refreshed UI & direct Trajectory handoff.** Includes a built-in Demo
  tab and lets you run Trajectory Inference directly on clustered or
  subsetted objects from the Single Sample, Integration, or Demo tab
  without downloading and re-uploading an `.rds` file.
- **Quality-of-life additions.** Bookmarking, session reports, optional
  doublet removal, cluster renaming, and cross-platform per-gene ZIP
  plot bundles.

------------------------------------------------------------------------

## Quick start

There are two supported ways to install Asc-Seurat. **Docker is the
recommended option** if you do not want to manage R and Bioconductor
dependencies yourself.

### Option 1 — Docker (recommended)

Requirements: [Docker](https://docs.docker.com/get-docker/) must be
installed and running on your machine. Then, in a terminal, run:

``` bash
docker pull pereiralabbio/asc-seurat:3 && docker run --rm -p 3838:3838 pereiralabbio/asc-seurat:3
```

Then open <http://localhost:3838> in your browser. That’s it.

Docker containers cannot see arbitrary host paths unless those paths are
mounted when the container starts. The easiest pattern is to launch the
container from the folder that contains your data and mount that current
folder into Asc-Seurat’s `data/` directory:

``` bash
cd "/path/to/folder/that/contains/your/data"
docker run --rm -p 3838:3838 \
  -v "$PWD:/home/ascseurat/data:ro" \
  pereiralabbio/asc-seurat:3
```

Then enter paths relative to the app workdir, for example
`data/sample/filtered_feature_bc_matrix`. If the mounted folder itself
is the 10X matrix directory, enter `data/`.

If you prefer to paste normal absolute paths from anywhere under your
home directory on macOS or Linux, mount your home directory at the same
path inside the container:

``` bash
docker run --rm -p 3838:3838 \
  -v "$HOME:$HOME:ro" \
  pereiralabbio/asc-seurat:3
```

Then enter the normal absolute path in Asc-Seurat, for example
`/Users/you/project/sample/filtered_feature_bc_matrix`, without wrapping
the path in quotes. To expose external drives on macOS, also mount
`/Volumes:/Volumes:ro`. On Windows, mount a folder to a Linux container
path such as `/home/ascseurat/data` and enter `data/...` in the app.

### Option 2 — R package from GitHub

Recommended for users who already work in R and want a lighter install
than the Docker image. Requires **R ≥ 4.3.0** (**R 4.6** and the latest
Bioconductor release are recommended) and **Seurat ≥ 6.0.0**.

From a terminal, install the system dependencies first. Asc-Seurat
installs the R packages automatically, but native packages still need
compilers and HDF5 available on the machine.

``` bash
# Ubuntu/Debian
sudo apt-get install -y build-essential gfortran libhdf5-dev pkg-config

# macOS
xcode-select --install
brew install hdf5 pkg-config
curl -LO https://mac.r-project.org/tools/gfortran-14.2-universal.pkg
sudo installer -pkg gfortran-14.2-universal.pkg -target /
```

Follow the upstream [BPCells R installation
instructions](https://github.com/bnprks/BPCells#r-installation) if you
need more detail on the HDF5 requirement.

Then, from inside an R or RStudio session, install the latest versions
of all required packages (including **Seurat v6**, **SeuratObject**,
**scCustomize**, **monocle3**, **scMaSigPro**, and **PseudotimeDE**):

``` r
install.packages(c("pak", "remotes"))

# Pre-install the latest BPCells via remotes (avoids a pak issue with GitHub subdirectories)
remotes::install_github("bnprks/BPCells/r", upgrade = "always")

# Install Asc-Seurat and upgrade all CRAN, Bioconductor, and GitHub runtime dependencies
# (including Seurat >= 6.0.0) to their latest versions
pak::pkg_install(
  "Pereira-Lab-UF/asc_seurat",
  dependencies = c("Depends", "Imports", "LinkingTo"),
  upgrade = TRUE
)

# Recommended optional speedups & SVG export (already bundled in the Docker image):
# - glmGamPoi accelerates SCTransform v2
# - presto accelerates Wilcoxon differential expression
# - svglite enables fast publication-quality SVG plot downloads
pak::pkg_install(
  c("bioc::glmGamPoi", "immunogenomics/presto", "svglite", "parallelly"),
  upgrade = TRUE
)
```

Using `upgrade = TRUE` ensures that `Seurat` (v6+), `SeuratObject`,
Bioconductor packages (`SingleCellExperiment`, `slingshot`, `tradeSeq`,
`scDblFinder`, `SingleR`, `celldex`, `anndataR`), and GitHub packages
(`monocle3`, `scMaSigPro`, `PseudotimeDE`) are all updated to their
newest releases rather than keeping stale versions from an older R
library. On macOS, `PseudotimeDE` requires the official R GNU Fortran
toolchain above (the error `library 'emutls_w' not found` means that
toolchain is missing or mismatched).

If `BPCells` fails through GitHub due to rate limits, install the latest
build from [R-universe](https://bnprks.r-universe.dev/BPCells) before
running
[`pak::pkg_install()`](https://pak.r-lib.org/reference/pkg_install.html):

``` r
install.packages("BPCells", repos = c("https://bnprks.r-universe.dev", "https://cloud.r-project.org"))
```

Then, in the R session, launch the app:

``` r
ascseurat::run_app()

# Optional: set an explicit thread count for Seurat v6 native multithreading
# (by default Asc-Seurat uses half of available CPU cores, capped at 8)
ascseurat::run_app(threads = 4)
```

In Docker, you can also control Seurat v6 multithreading with
`-e ASCSEURAT_THREADS=4`.

#### Python dependencies for PAGA (only needed if you are installing the package and dependencies manually).

PAGA uses Python’s [Scanpy](https://scanpy.readthedocs.io/) stack via
[`reticulate`](https://rstudio.github.io/reticulate/). A one-liner
prepares and verifies a managed Python environment:

``` r
ascseurat::setup_paga()
```

------------------------------------------------------------------------

## First run: the Demo tab

You don’t need your own data to try Asc-Seurat. After launching:

1.  The **Home** page opens. Click **Try it with Demo Data**, or use the
    **Demo** tab in the top navigation.
2.  A 2,000-cell subset of the PBMC 3k reference dataset is loaded
    automatically.
3.  Step through **QC → Normalize & Cluster → DE / Visualization** with
    the defaults. The full walkthrough finishes in a few minutes on a
    laptop.

![v3 Demo tab auto-loading an example
dataset](docs/images/v3/v3_demo.png)  
*The Demo tab auto-loads a PBMC dataset so first-time users can complete
the full workflow without supplying data.*

------------------------------------------------------------------------

## Resource and configuration notes

> **Resource requirements:** Single-cell analysis is memory-intensive.
> Larger datasets need more RAM whether you use Docker or the R package.
> We recommend at least 8GB for datasets up to ~20,000 cells, and 16GB
> or more for larger datasets.

------------------------------------------------------------------------

## Documentation

- **User documentation**: <https://asc-seurat.readthedocs.io/en/latest/>
- **Source code**: <https://github.com/Pereira-Lab-UF/asc_seurat>
- **Issue tracker**:
  <https://github.com/Pereira-Lab-UF/asc_seurat/issues>

------------------------------------------------------------------------

## Citation

If you use Asc-Seurat in your research, please cite the original paper:

> Pereira WJ, Almeida FM, Balmant KM, Rodriguez DC, Triozzi PM, Schmidt
> HW, Dervinis C, Pappas Jr. GJ, Kirst M. [Asc-Seurat: analytical
> single-cell Seurat-based web
> application](https://doi.org/10.1186/s12859-021-04472-2). *BMC
> Bioinformatics* 22, 556 (2021). \*\*\*

## License

Distributed under the **GNU General Public License v3.0**. See
[LICENSE](https://pereira-lab-uf.github.io/asc_seurat/LICENSE) for the
full text.
