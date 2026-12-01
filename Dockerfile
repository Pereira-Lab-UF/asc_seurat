FROM rocker/r-ver:4.6.2 AS builder

ARG TARGETARCH

LABEL maintainer="Felipe Marques de Almeida <almeidafmarques@outlook.com>"
LABEL description="Asc-Seurat v3: Interactive scRNA-seq analysis (Seurat v6)"
LABEL version="3.1.0"

ENV DEBIAN_FRONTEND=noninteractive
ENV RETICULATE_PYTHON=/opt/venv/bin/python

RUN set -eux; \
    if [ "$(dpkg --print-architecture)" = "arm64" ]; then \
        find /etc/apt -type f \( -name '*.list' -o -name '*.sources' \) -exec sed -i 's|http://ports.ubuntu.com/ubuntu-ports|https://mirrors.mit.edu/ubuntu-ports/ubuntu-ports|g; s|https://ports.ubuntu.com/ubuntu-ports|https://mirrors.mit.edu/ubuntu-ports/ubuntu-ports|g' {} +; \
    fi; \
    for attempt in 1 2 3 4 5; do \
        apt-get -o Acquire::Retries=5 -o Acquire::http::Timeout=30 -o Acquire::https::Timeout=30 update \
        && apt-get -o Acquire::Retries=5 -o Acquire::http::Timeout=30 -o Acquire::https::Timeout=30 install -y --no-install-recommends \
            build-essential \
            ca-certificates \
            cmake \
            curl \
            gfortran \
            git \
            libabsl-dev \
            libcairo2-dev \
            libcurl4-openssl-dev \
            libfftw3-dev \
            libfontconfig1-dev \
            libfreetype6-dev \
            libfribidi-dev \
            libgit2-dev \
            libgdal-dev \
            libgeos-dev \
            libglpk-dev \
            libharfbuzz-dev \
            libhdf5-dev \
            libnode-dev \
            libpng-dev \
            libproj-dev \
            libssl-dev \
            libtiff-dev \
            libudunits2-dev \
            libx11-dev \
            libxml2-dev \
            pandoc \
            pkg-config \
            python3 \
            python3-dev \
            python3-pip \
            python3-venv \
        && break; \
        if [ "$attempt" = "5" ]; then exit 1; fi; \
        rm -rf /var/lib/apt/lists/*; \
        sleep $((attempt * 15)); \
    done; \
    rm -rf /var/lib/apt/lists/*

# Point CRAN at the matching Ubuntu codename on Posit Package Manager (latest
# binary builds) so R packages track current releases automatically.
RUN set -eux; \
    CODENAME="$(. /etc/os-release && echo "${VERSION_CODENAME}")"; \
    echo "options(repos = c(CRAN = 'https://packagemanager.posit.co/cran/__linux__/${CODENAME}/latest'), timeout = 600)" >> /usr/local/lib/R/etc/Rprofile.site

RUN python3 -m venv /opt/venv \
    && /opt/venv/bin/pip install --no-cache-dir --upgrade pip uv \
    && /opt/venv/bin/uv pip install --python /opt/venv/bin/python --upgrade \
        scanpy anndata numpy scipy pandas leidenalg igraph \
    && /opt/venv/bin/python -c "import scanpy, anndata, numpy, scipy, pandas, leidenalg, igraph"

RUN R -q -e 'pkgs <- c("pak", "cli", "fs", "httpuv"); for (attempt in seq_len(5)) { try(install.packages(pkgs, repos = getOption("repos")), silent = TRUE); missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]; if (!length(missing)) break; if (attempt == 5) stop("Failed to install packages: ", paste(missing, collapse = ", ")); Sys.sleep(15 * attempt) }'

RUN R -q -e 'options(Ncpus = 1, pkg.sysreqs = FALSE); pak::pkg_install(c( \
    "shiny", "bslib", "Seurat", "SeuratObject", "scCustomize", "harmony", \
    "ggplot2", "dplyr", "patchwork", "reactable", "DT", \
    "shinyWidgets", "shinyFeedback", "shinycssloaders", "reticulate", "sass", "metap", \
    "hdf5r", "zip", "svglite", "parallelly", "ragg", \
    "bioc::SingleCellExperiment", "bioc::SummarizedExperiment", "bioc::DelayedMatrixStats", \
    "bioc::slingshot", "bioc::glmGamPoi", "bioc::scDblFinder", "bioc::SingleR", \
    "bioc::celldex", "bioc::tradeSeq", "bioc::anndataR"), ask = FALSE, upgrade = TRUE)'

RUN R -q -e 'options(Ncpus = 1, pkg.sysreqs = FALSE); pak::pkg_install("BioBam/scMaSigPro", ask = FALSE, upgrade = TRUE)'
# presto gives Seurat's FindMarkers/FindAllMarkers a fast Wilcoxon test.
RUN R -q -e 'options(Ncpus = 1, pkg.sysreqs = FALSE); pak::pkg_install("immunogenomics/presto", ask = FALSE, upgrade = FALSE)'
ARG BPCELLS_REF=main
RUN R -q -e 'options(Ncpus = 1, pkg.sysreqs = FALSE); pak::pkg_install(c("hexbin", "RcppEigen", "readr", "scattermore", "ggrepel", "RColorBrewer", "tidyr", "tibble", "vctrs", "lifecycle", "stringr", "magrittr", "scales"), ask = FALSE, upgrade = TRUE)'
RUN git init /tmp/BPCells \
    && cd /tmp/BPCells \
    && git remote add origin https://github.com/bnprks/BPCells.git \
    && git fetch --depth 1 origin "${BPCELLS_REF}" \
    && git checkout --detach FETCH_HEAD \
    && CI=true R CMD INSTALL r \
    && cd / \
    && rm -rf /tmp/BPCells
ARG MONOCLE3_REF=master
RUN R -q -e 'options(Ncpus = 1, pkg.sysreqs = FALSE); pak::pkg_install(c("bioc::batchelor", "bioc::ResidualMatrix", "classInt", "distributional", "furrr", "ggdist", "ggforce", "leidenbase", "lme4", "minqa", "nloptr", "pbmcapply", "pscl", "quadprog", "reformulas", "rsample", "s2", "sf", "slam", "slider", "spData", "spdep", "cole-trapnell-lab/speedglm", "tweenr", "units", "warp", "wk"), ask = FALSE, upgrade = TRUE)'
# monocle3 is built with R CMD INSTALL, which does not resolve dependencies, so
# install every package its DESCRIPTION imports at MONOCLE3_REF (BPCells and
# speedglm are installed above).
RUN R -q -e 'options(Ncpus = 1, pkg.sysreqs = FALSE); pak::pkg_install(c("assertthat", "bioc::Biobase", "bioc::BiocGenerics", "bioc::BiocParallel", "bioc::DelayedArray", "bioc::DelayedMatrixStats", "digest", "dplyr", "future", "ggplot2", "ggrastr", "ggrepel", "bioc::HDF5Array", "igraph", "irlba", "bioc::limma", "lmtest", "MASS", "Matrix", "openssl", "pbapply", "pheatmap", "plotly", "plyr", "proxy", "purrr", "RANN", "RColorBrewer", "Rcpp", "reshape2", "RhpcBLASctl", "RcppAnnoy", "RcppHNSW", "Rtsne", "bioc::S4Vectors", "bioc::SingleCellExperiment", "shiny", "stringr", "bioc::SummarizedExperiment", "uwot", "tibble", "tidyr", "viridis"), ask = FALSE, upgrade = FALSE)'
RUN git init /tmp/monocle3 \
    && cd /tmp/monocle3 \
    && git remote add origin https://github.com/cole-trapnell-lab/monocle3.git \
    && git fetch --depth 1 origin "${MONOCLE3_REF}" \
    && git checkout --detach FETCH_HEAD \
    && CI=true R CMD INSTALL . \
    && cd / \
    && rm -rf /tmp/monocle3
RUN R -q -e 'options(Ncpus = 1, pkg.sysreqs = FALSE); pak::pkg_install("dsong-lab/PseudotimeDE", ask = FALSE, upgrade = FALSE)'

RUN R -q -e 'library(reticulate); use_python(Sys.getenv("RETICULATE_PYTHON"), required = TRUE); py_run_string("import scanpy, anndata"); print(py_config())'
RUN R -q -e 'stopifnot(utils::packageVersion("Seurat") >= "6.0.0"); stopifnot(utils::packageVersion("SeuratObject") >= "5.0.2"); stopifnot(requireNamespace("PseudotimeDE", quietly = TRUE)); stopifnot(requireNamespace("monocle3", quietly = TRUE)); stopifnot(requireNamespace("tradeSeq", quietly = TRUE))'
RUN R -q -e 'pkgs <- c("shiny", "bslib", "Seurat", "SeuratObject", "scCustomize", "slingshot", "harmony", "SingleCellExperiment", "SummarizedExperiment", "DelayedMatrixStats", "ggplot2", "dplyr", "patchwork", "reactable", "DT", "shinyWidgets", "shinyFeedback", "shinycssloaders", "reticulate", "sass", "hdf5r", "metap", "monocle3", "PseudotimeDE", "scMaSigPro", "tradeSeq", "anndataR", "scDblFinder", "SingleR", "celldex", "BPCells", "presto", "glmGamPoi", "zip", "svglite", "parallelly", "ragg"); missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]; if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", ")); cat("Seurat:", as.character(utils::packageVersion("Seurat")), "SeuratObject:", as.character(utils::packageVersion("SeuratObject")), "\n")'

COPY . /tmp/ascseurat
RUN R -q -e 'pak::local_install("/tmp/ascseurat", dependencies = FALSE)' \
    && rm -rf /tmp/ascseurat

# Record the exact Ubuntu runtime shared-library packages linked by every
# installed R .so and Python interpreter (including dlopen'd libpython3.X for
# reticulate) so the slim runtime stage never drifts across Ubuntu LTS upgrades.
RUN set -eux; \
    export LD_LIBRARY_PATH="/usr/local/lib/R/lib:${LD_LIBRARY_PATH:-}"; \
    { \
        find /usr/local/lib/R/site-library -name '*.so' -print0 | xargs -0 -r ldd 2>/dev/null; \
        ldd "$(readlink -f /opt/venv/bin/python)" 2>/dev/null || true; \
        /opt/venv/bin/python -c 'import glob, os, sys; v = f"{sys.version_info.major}.{sys.version_info.minor}"; [print(f"libpython => {p} (0x0)") for p in sorted(glob.glob(f"/usr/lib/**/libpython{v}*.so.*", recursive=True)) if os.path.isfile(p)]'; \
    } \
    | awk '/=> \// {print $3}' \
    | sort -u \
    | while read -r lib; do \
        real="$(readlink -f "$lib")"; \
        { dpkg-query -S "$real" "/usr${real#/usr}" "${real#/usr}" "$lib" 2>/dev/null || true; } | head -n 1; \
      done \
    | awk -F'[:, ]' '{print $1}' \
    | sort -u \
    | grep -vE '^(libc6|libgcc-s1|libstdc\+\+6|r-base|.*-dev)$' \
    > /tmp/runtime-apt-pkgs.txt; \
    cat /tmp/runtime-apt-pkgs.txt


FROM rocker/r-ver:4.6.2 AS runtime

ARG TARGETARCH

ENV DEBIAN_FRONTEND=noninteractive
ENV PATH="/opt/venv/bin:${PATH}"
ENV RETICULATE_PYTHON=/opt/venv/bin/python

COPY --from=builder /tmp/runtime-apt-pkgs.txt /tmp/runtime-apt-pkgs.txt

# Install only the runtime shared libraries linked by the built R/Python stack.
RUN set -eux; \
    if [ "$(dpkg --print-architecture)" = "arm64" ]; then \
        find /etc/apt -type f \( -name '*.list' -o -name '*.sources' \) -exec sed -i 's|http://ports.ubuntu.com/ubuntu-ports|https://mirrors.mit.edu/ubuntu-ports/ubuntu-ports|g; s|https://ports.ubuntu.com/ubuntu-ports|https://mirrors.mit.edu/ubuntu-ports/ubuntu-ports|g' {} +; \
    fi; \
    RUNTIME_PKGS="$(tr '\n' ' ' < /tmp/runtime-apt-pkgs.txt)"; \
    for attempt in 1 2 3 4 5; do \
        apt-get -o Acquire::Retries=5 -o Acquire::http::Timeout=30 -o Acquire::https::Timeout=30 update \
        && apt-get -o Acquire::Retries=5 -o Acquire::http::Timeout=30 -o Acquire::https::Timeout=30 install -y --no-install-recommends \
            ca-certificates \
            curl \
            pandoc \
            python3 \
            ${RUNTIME_PKGS} \
        && break; \
        if [ "$attempt" = "5" ]; then exit 1; fi; \
        rm -rf /var/lib/apt/lists/*; \
        sleep $((attempt * 15)); \
    done; \
    rm -rf /var/lib/apt/lists/* /tmp/runtime-apt-pkgs.txt

COPY --from=builder /usr/local/lib/R/site-library /usr/local/lib/R/site-library
COPY --from=builder /opt/venv /opt/venv

RUN useradd -m -u 1001 ascseurat \
    && mkdir -p /home/ascseurat/data /home/ascseurat/RDS_files \
    && chown -R ascseurat:ascseurat /home/ascseurat

USER ascseurat
WORKDIR /home/ascseurat

EXPOSE 3838

HEALTHCHECK --interval=30s --timeout=10s --start-period=60s \
    CMD curl -f http://localhost:3838/ || exit 1

CMD ["R", "-q", "-e", "ascseurat::run_app(host = '0.0.0.0', port = 3838, launch.browser = FALSE)"]
