# Run Normalization Pipeline

Normalizes data using either LogNormalize or SCTransform v2.

## Usage

``` r
run_normalization(
  obj,
  method = "lognorm",
  nfeatures = 3000,
  scale_factor = 10000,
  vars_to_regress = NULL,
  score_cell_cycle = FALSE,
  cc_organism = "human",
  regress_cc = FALSE,
  npcs = 50L
)
```

## Arguments

- obj:

  A Seurat object.

- method:

  Character. "lognorm" or "sctransform".

- nfeatures:

  Integer. Number of variable features.

- scale_factor:

  Numeric. Scale factor for LogNormalize.

- vars_to_regress:

  Optional character vector of metadata columns to regress.

- score_cell_cycle:

  Logical. Whether to score cell-cycle phase.

- cc_organism:

  Character. "human" or "mouse" for cell-cycle genes.

- regress_cc:

  Logical. Whether to regress out cell-cycle scores.

- npcs:

  Integer. Target number of principal components to compute (default 50;
  capped to available cells and variable features).

## Value

A normalized Seurat object with PCA computed. The regressed variables
are recorded in `obj@misc$ascseurat_scale_regress`, the number of cells
scaled in `obj@misc$ascseurat_scale_cells` and the arguments in
`obj@misc$ascseurat_normalization`. Batch-corrected reductions and the
integration record are dropped, since they no longer match the new PCA.
