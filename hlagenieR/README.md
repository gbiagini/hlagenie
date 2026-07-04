# hlagenieR

R interface to the [hlagenie](https://github.com/gbiagini/hlagenie) Python
library for HLA amino-acid and nucleotide sequence handling. It is a thin
wrapper that calls the Python package through
[reticulate](https://rstudio.github.io/reticulate/) — there is no separate
implementation to keep in sync, so R users get the same results as Python users.

## Installation

Install the R package (from the `hlagenieR/` subdirectory of the hlagenie repo):

```r
# install.packages("remotes")
remotes::install_github("gbiagini/hlagenie", subdir = "hlagenieR")
```

Then install the Python `hlagenie` package into the Python environment that
reticulate uses. This is a one-time step:

```r
library(hlagenieR)
install_hlagenie()
```

If you already manage your own Python environment (virtualenv/conda) with
`hlagenie` installed, point reticulate at it with `reticulate::use_python()` /
`reticulate::use_condaenv()` before calling `genie()` and skip
`install_hlagenie()`.

## Usage

```r
library(hlagenieR)

g <- genie("3640")          # IMGT/HLA database version (downloaded & cached once)

get_aa(g, "A*01:01", 44)     # amino acid at a mature-protein position
get_peptide(g, "A*01:01", 1, 10)
get_epitope(g, "A*01:01", c(44, 45, 62))
get_ard(g, "A*01:01")        # antigen-recognition domain
kir_ligand(g, "B*07:02")     # KIR-ligand / Bw group

# HATS serological specificity (vectorised; returns a data frame)
serotype(g, c("A*01:01", "A*02:01", "DPB1*250:01"))
#>        allele antigen qualifier broad split associated mismatch
#> 1     A*01:01      A1         F    A1  <NA>       <NA>     <NA>
#> 2     A*02:01   A0201         F    A2  <NA>      A0201     <NA>
#> 3 DPB1*250:01   DPB01         I DPB01  <NA>       <NA> DPB01_96
```

Any Python method not wrapped here is reachable through the engine's `$py`
handle, e.g. `g$py$countAAMismatchesAllele("A*01:01", "A*02:01", "A*03:01", "A*11:01", 44)`.

## Requirements

- R (>= 3.6)
- Python (>= 3.9) with the `hlagenie` package (installed via `install_hlagenie()`)
- The `reticulate` R package

## License

LGPL-3, matching the Python `hlagenie` package.
