# Load a Seurat RDS File with Backward Compatibility

Loads an RDS file and automatically updates older Seurat objects
(v2/v3/v4/v5) to the current SeuratObject format.

## Usage

``` r
load_seurat_rds(path)
```

## Arguments

- path:

  Character. Path to the RDS file.

## Value

A Seurat object updated to the current SeuratObject format.
