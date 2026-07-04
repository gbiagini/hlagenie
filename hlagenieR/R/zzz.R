# Package-internal handle to the Python 'hlagenie' module, resolved lazily so
# that loading the R package never requires Python to be configured yet.
.hlagenie <- NULL

.onLoad <- function(libname, pkgname) {
  .hlagenie <<- reticulate::import("hlagenie", delay_load = TRUE)
}

#' Access the imported Python 'hlagenie' module
#'
#' Returns the \pkg{reticulate} handle to the Python \code{hlagenie} module,
#' importing it on first use. Advanced users can reach any Python function or
#' class through this object.
#'
#' @return The Python module as a \pkg{reticulate} object.
#' @examples
#' \dontrun{
#' mod <- hlagenie_module()
#' mod$get_imgt_db_versions()
#' }
#' @export
hlagenie_module <- function() {
  if (is.null(.hlagenie)) {
    .hlagenie <<- reticulate::import("hlagenie", delay_load = TRUE)
  }
  .hlagenie
}

#' Install the 'hlagenie' Python package
#'
#' Installs the Python \code{hlagenie} package (and its dependencies) into the
#' Python environment used by \pkg{reticulate}. Run this once before using the
#' package, unless \code{hlagenie} is already importable from your Python.
#'
#' @param method Installation method passed to [reticulate::py_install()].
#' @param conda Conda binary passed to [reticulate::py_install()].
#' @param ... Additional arguments for [reticulate::py_install()].
#' @return Invisibly \code{NULL}; called for its side effect.
#' @examples
#' \dontrun{
#' install_hlagenie()
#' }
#' @export
install_hlagenie <- function(method = "auto", conda = "auto", ...) {
  reticulate::py_install("hlagenie", method = method, conda = conda, ...)
  invisible(NULL)
}
