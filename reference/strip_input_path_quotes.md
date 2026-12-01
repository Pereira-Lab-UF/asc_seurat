# Strip Shell-Style Quotes from a Path

Paths pasted from terminals are often wrapped in quotes because they
contain spaces. In Shiny text inputs those quote characters are literal
and would otherwise make absolute paths look relative.

## Usage

``` r
strip_input_path_quotes(path)
```

## Arguments

- path:

  Character. User-supplied file or directory path.

## Value

Character path without wrapping quote characters.
