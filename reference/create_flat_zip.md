# Create a Flat ZIP Archive Without External `zip` Binary

Uses [`zip::zipr()`](https://r-lib.github.io/zip/reference/zip.html)
(pure C/libzip) so ZIP bundles work reliably in minimal Docker images
and on Windows without requiring a system `zip` executable.

## Usage

``` r
create_flat_zip(zipfile, files)
```

## Arguments

- zipfile:

  Character. Destination `.zip` path.

- files:

  Character vector of file paths to include.

## Value

Invisibly, `zipfile`.
