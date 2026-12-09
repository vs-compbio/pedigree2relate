
<!-- README.md is generated from README.Rmd. Edit README.Rmd and run devtools::build_readme(). -->

# pedigree2relate

`pedigree2relate` converts wheat pedigree strings into an `ID`, `P1`,
`P2` table for downstream pedigree analysis. It also provides a CSV
workflow that reports ambiguous slash tokens for review and can treat
selected tokens as single IDs during parsing.

## Install from a local copy

Open the package project and run:

``` r
devtools::install()
```

## Quick example

Use one row per line. By default the ID column is named `Line` and the
pedigree column is named `Pedigree`.

``` r
library(pedigree2relate)

lines <- data.frame(
  Line = c("Line1", "Line2"),
  Pedigree = c("Stephens/Madsen", "Line1/Tubbs")
)

parents <- build_id_p1_p2(lines)
parents[parents$ID %in% lines$Line, ]
```

    ##      ID       P1     P2
    ## 1 Line1 Stephens Madsen
    ## 2 Line2    Line1  Tubbs

The result lists each line ID with its first and second parents. The
subset above shows only the two input lines. The full table also
contains founders and, by default, intermediate crosses.

## Start with a CSV

Use `write_id_p1_p2_csv()` for a parent table alone or
`run_pedigree_pipeline()` for both a parent table and a slash-token
report. The [getting-started tutorial](vignettes/getting-started.Rmd)
shows both workflows and explains how to choose a backcross count
convention.
