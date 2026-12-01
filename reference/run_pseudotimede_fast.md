# Run PseudotimeDE-fast on Slingshot Output

Each Slingshot lineage is tested separately on its own cells using
full-transcriptome library-size-normalized log-expression values so
sequencing depth does not confound the tau\* test.

## Usage

``` r
run_pseudotimede_fast(sce, gene_subset = NULL, cores = 2)
```

## Arguments

- sce:

  A SingleCellExperiment with Slingshot results.

- gene_subset:

  Optional character vector of genes to test.

- cores:

  Number of workers to use.

## Value

A list containing the engine name and result table.
