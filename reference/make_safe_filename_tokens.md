# Sanitize Gene or Label Names for Portable Filenames

Replaces path separators and special characters so filenames cannot
traverse directories or fail across Linux, macOS, and Windows
filesystems, while keeping names unique within the bundle.

## Usage

``` r
make_safe_filename_tokens(values)
```

## Arguments

- values:

  Character vector of labels (e.g. gene symbols).

## Value

Character vector of unique, filesystem-safe filename tokens.
