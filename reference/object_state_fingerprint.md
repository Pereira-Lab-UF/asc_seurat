# Compact Fingerprint for a Seurat Object or Analysis Result

Computes a lightweight string token identifying the current state of an
object or module result without retaining strong references to large
expression matrices in memory.

## Usage

``` r
object_state_fingerprint(x)
```

## Arguments

- x:

  Object to summarize.

## Value

A length-1 character fingerprint.
