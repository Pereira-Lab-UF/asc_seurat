#' Detect Doublets with scDblFinder
#'
#' @param obj A Seurat object.
#' @param sample_col Optional metadata column identifying separate samples.
#' @param seed Integer random seed for reproducible doublet simulation.
#' @return The Seurat object with scDblFinder metadata columns.
#' @keywords internal
detect_doublets <- function(obj, sample_col = NULL, seed = 1L) {
    if (!requireNamespace("scDblFinder", quietly = TRUE)) {
        stop(
            "Package 'scDblFinder' is not installed. Install with: BiocManager::install('scDblFinder')",
            call. = FALSE
        )
    }
    if (!requireNamespace("SingleCellExperiment", quietly = TRUE) ||
        !requireNamespace("SummarizedExperiment", quietly = TRUE)) {
        stop(
            "Doublet detection requires SingleCellExperiment and SummarizedExperiment.",
            call. = FALSE
        )
    }

    counts <- get_counts_matrix(obj)
    counts <- counts[, colnames(obj), drop = FALSE]
    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = counts),
        colData = obj@meta.data[colnames(obj), , drop = FALSE]
    )
    sample_values <- NULL
    if (!is.null(sample_col) && sample_col %in% colnames(obj@meta.data)) {
        sample_values <- obj[[sample_col]][, 1]
    }

    # monocle3 overrides counts<- for SingleCellExperiment with a method that
    # calls assay<- unqualified, so scDblFinder fails once monocle3 is loaded
    # unless SummarizedExperiment is on the search path.
    if (!"package:SummarizedExperiment" %in% search()) {
        suppressPackageStartupMessages(attachNamespace("SummarizedExperiment"))
        on.exit(detach("package:SummarizedExperiment", character.only = TRUE), add = TRUE)
    }

    has_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    old_seed <- if (has_seed) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
    on.exit({
        if (has_seed) {
            assign(".Random.seed", old_seed, envir = .GlobalEnv)
        } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
            rm(".Random.seed", envir = .GlobalEnv)
        }
    }, add = TRUE)
    set.seed(as.integer(seed))

    sce <- scDblFinder::scDblFinder(
        sce,
        samples = sample_values
    )

    obj$scDblFinder_class <- sce$scDblFinder.class
    obj$scDblFinder_score <- sce$scDblFinder.score
    obj
}
