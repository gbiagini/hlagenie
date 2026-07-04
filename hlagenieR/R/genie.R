#' Create a GENIE engine
#'
#' Initialise the hlagenie \code{GENIE} engine for an IMGT/HLA database version.
#' The database is downloaded and cached on first use for a given version.
#'
#' @param imgt_version IMGT/HLA database version, e.g. \code{"3640"}, or
#'   \code{"Latest"} (the default) to use the most recent release.
#' @param data_dir Directory for the cached database, or \code{NULL} for the
#'   default cache location.
#' @param ungap Whether to number sequences without alignment gaps
#'   (default \code{TRUE}).
#' @param ... Further arguments forwarded to \code{hlagenie.init()}, such as
#'   \code{load_mac}, \code{cache_size}, or \code{imputed}.
#' @return An object of class \code{"genie"}. The underlying Python engine is
#'   available as the \code{$py} element for advanced use.
#' @examples
#' \dontrun{
#' g <- genie("3640")
#' get_aa(g, "A*01:01", 44)
#' serotype(g, "A*01:01")
#' }
#' @export
genie <- function(imgt_version = "Latest", data_dir = NULL, ungap = TRUE, ...) {
  py <- hlagenie_module()$init(
    imgt_version = imgt_version, data_dir = data_dir, ungap = ungap, ...
  )
  structure(list(py = py, imgt_version = py$imgt_version), class = "genie")
}

#' @export
format.genie <- function(x, ...) {
  sprintf("<genie: IMGT/HLA %s>", x$imgt_version)
}

#' @export
print.genie <- function(x, ...) {
  cat(format(x), "\n", sep = "")
  invisible(x)
}

# Fail early with a clear message if a wrapper is handed something that is not a
# genie engine (a common mistake is to pass the allele first).
.check_genie <- function(g) {
  if (!inherits(g, "genie")) {
    stop("`g` must be a genie engine created with genie().", call. = FALSE)
  }
}
