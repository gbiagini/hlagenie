#' hlagenieR: R interface to the 'hlagenie' Python library
#'
#' A thin wrapper around the Python \code{hlagenie} package (accessed through
#' \pkg{reticulate}) for HLA amino-acid and nucleotide sequence handling:
#' amino-acid lookup, peptide and epitope extraction, mismatch counting,
#' KIR-ligand groups, and HATS serological assignment.
#'
#' Install the Python package once with [install_hlagenie()], then create an
#' engine with [genie()] and call the wrapper functions on it. Any Python
#' method not wrapped here is reachable through the engine's \code{$py} handle.
#'
#' @keywords internal
"_PACKAGE"

#' @importFrom reticulate import
NULL
