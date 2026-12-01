# Detect Doublets with scDblFinder

Detect Doublets with scDblFinder

## Usage

``` r
detect_doublets(obj, sample_col = NULL, seed = 1L)
```

## Arguments

- obj:

  A Seurat object.

- sample_col:

  Optional metadata column identifying separate samples.

- seed:

  Integer random seed for reproducible doublet simulation.

## Value

The Seurat object with scDblFinder metadata columns.
