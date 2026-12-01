# Configure Seurat v6 Native Multithreading

Enables Seurat v6's native C++ multithreading via
[`Seurat::setThreads()`](https://satijalab.org/seurat/reference/setThreads.html)
when available. Respects an explicit `threads` argument, the
`ASCSEURAT_THREADS` environment variable, or a container-aware default
(half of available cores, capped at 8). On Seurat versions without
`setThreads()`, returns `1L` silently.

## Usage

``` r
configure_seurat_threads(threads = NULL)
```

## Arguments

- threads:

  Optional positive integer thread count, or `NULL` to auto-configure.

## Value

Invisibly, the active thread count.
