# Wrapper functions over the Python GENIE methods. Each takes the engine as its
# first argument (R-idiomatic) and converts numeric positions to integers so
# they reach Python as ints, not floats.

#' Reduce an allele to two-field resolution
#'
#' @param g A [genie()] engine.
#' @param allele HLA allele name.
#' @return The two-field allele name.
#' @export
reduce_allele <- function(g, allele) {
  .check_genie(g)
  g$py$reduce_allele(allele)
}

#' Amino acid at a mature-protein position
#'
#' @param g A [genie()] engine.
#' @param allele HLA allele name.
#' @param position Mature-protein position (1-based).
#' @return The one-letter amino acid code.
#' @export
get_aa <- function(g, allele, position) {
  .check_genie(g)
  g$py$getAA(allele, as.integer(position))
}

#' Peptide over a range of mature-protein positions
#'
#' @param g A [genie()] engine.
#' @param allele HLA allele name.
#' @param start,stop Inclusive start and stop positions (1-based).
#' @return The amino-acid substring.
#' @export
get_peptide <- function(g, allele, start, stop) {
  .check_genie(g)
  g$py$getPeptide(allele, as.integer(start), as.integer(stop))
}

#' Amino acids at a set of positions (an epitope)
#'
#' @param g A [genie()] engine.
#' @param allele HLA allele name.
#' @param positions Integer vector of mature-protein positions.
#' @return The concatenated amino acids at those positions.
#' @export
get_epitope <- function(g, allele, positions) {
  .check_genie(g)
  g$py$getEpitope(allele, as.integer(positions))
}

#' Antigen-recognition domain sequence
#'
#' @param g A [genie()] engine.
#' @param allele HLA allele name.
#' @return The ARD amino-acid sequence.
#' @export
get_ard <- function(g, allele) {
  .check_genie(g)
  g$py$getARD(allele)
}

#' Extended-recognition domain sequence
#'
#' @param g A [genie()] engine.
#' @param allele HLA allele name.
#' @return The XRD amino-acid sequence.
#' @export
get_xrd <- function(g, allele) {
  .check_genie(g)
  g$py$getXRD(allele)
}

#' Count amino-acid mismatches between a donor and recipient pair
#'
#' @param g A [genie()] engine.
#' @param aa1_donor,aa2_donor The donor's two amino acids at a position.
#' @param aa1_recip,aa2_recip The recipient's two amino acids at a position.
#' @return The number of mismatches (0, 1, or 2).
#' @export
count_aa_mismatches <- function(g, aa1_donor, aa2_donor, aa1_recip, aa2_recip) {
  .check_genie(g)
  g$py$countAAMismatches(aa1_donor, aa2_donor, aa1_recip, aa2_recip)
}

#' KIR-ligand / serological group for an HLA-A, -B or -C allele
#'
#' @param g A [genie()] engine.
#' @param allele HLA-A, -B or -C allele name.
#' @return The KIR-ligand group (e.g. \code{"Bw4"}, \code{"C1"}).
#' @export
kir_ligand <- function(g, allele) {
  .check_genie(g)
  g$py$kirLigand(allele)
}

#' HATS serological specificity
#'
#' Assigns the serological specificity of one or more alleles following the HATS
#' strategy (Osoegawa et al.).
#'
#' @param g A [genie()] engine.
#' @param allele One or more HLA allele names.
#' @return A data frame with one row per allele and columns \code{allele},
#'   \code{antigen}, \code{qualifier} (\code{"F"}, \code{"S"}, \code{"I"},
#'   \code{"U"} or \code{"InSilico"}), \code{broad}, \code{split},
#'   \code{associated} and \code{mismatch}. Absent fields are \code{NA}.
#' @export
serotype <- function(g, allele) {
  .check_genie(g)
  fields <- c("antigen", "qualifier", "broad", "split", "associated", "mismatch")
  na_blank <- function(v) {
    if (is.null(v) || identical(v, "")) NA_character_ else as.character(v)
  }
  rows <- lapply(allele, function(a) {
    s <- g$py$serotype(a)
    if (inherits(s, "python.builtin.object")) {
      # reticulate returns the Serotype namedtuple as a Python object; read
      # each field by attribute.
      vals <- lapply(fields, function(f) na_blank(reticulate::py_get_attr(s, f)))
    } else {
      # already converted to an R list (named or positional)
      s <- as.list(s)
      if (is.null(names(s)) && length(s) == length(fields)) names(s) <- fields
      vals <- lapply(fields, function(f) na_blank(s[[f]]))
    }
    names(vals) <- fields
    data.frame(allele = a, vals, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

#' Per-position amino-acid table for a locus
#'
#' @param g A [genie()] engine.
#' @param locus HLA locus (e.g. \code{"A"}).
#' @param positions Optional integer vector of positions; \code{NULL} for all.
#' @param gap Character used for gap positions (default \code{"-"}).
#' @return A data frame indexed by allele with one column per position. Requires
#'   the Python \code{pandas} package.
#' @export
position_table <- function(g, locus, positions = NULL, gap = "-") {
  .check_genie(g)
  if (!is.null(positions)) positions <- as.integer(positions)
  g$py$positionTable(locus, positions = positions, gap = gap)
}

#' Per-position amino-acid table numbered by a chosen reference allele
#'
#' @param g A [genie()] engine.
#' @param locus HLA locus (e.g. \code{"A"}).
#' @param reference Allele whose residues define the position numbering.
#' @param positions Optional integer vector of positions; \code{NULL} for all.
#' @param deletion Marker for a position the allele lacks (default \code{"."}).
#' @param unsequenced Marker for an unsequenced position (default \code{"*"}).
#' @return A data frame indexed by allele. Requires the Python \code{pandas}
#'   package.
#' @export
reference_table <- function(g, locus, reference, positions = NULL,
                            deletion = ".", unsequenced = "*") {
  .check_genie(g)
  if (!is.null(positions)) positions <- as.integer(positions)
  g$py$referenceTable(
    locus, reference, positions = positions,
    deletion = deletion, unsequenced = unsequenced
  )
}
