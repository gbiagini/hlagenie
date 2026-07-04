skip_if_no_hlagenie <- function() {
  testthat::skip_if_not_installed("reticulate")
  testthat::skip_if_not(
    reticulate::py_module_available("hlagenie"),
    "Python 'hlagenie' module not available"
  )
}

test_that("input validation rejects a mis-ordered call (no Python needed)", {
  # A common mistake is passing the allele first; this must fail clearly and
  # does not require Python.
  expect_error(reduce_allele("A*01:01", NULL), "genie engine")
})

test_that("genie engine initialises", {
  skip_if_no_hlagenie()
  g <- genie("3640")
  expect_s3_class(g, "genie")
  expect_true(is.character(format(g)))
})

test_that("amino-acid lookup returns a single residue", {
  skip_if_no_hlagenie()
  g <- genie("3640")
  aa <- get_aa(g, "A*01:01", 44)
  expect_true(is.character(aa) && nchar(aa) == 1L)
})

test_that("serotype returns the HATS record as a data frame", {
  skip_if_no_hlagenie()
  g <- genie("3640")
  st <- serotype(g, "A*01:01")
  expect_s3_class(st, "data.frame")
  expect_equal(st$qualifier, "F")
  expect_equal(st$broad, "A1")
  expect_true(all(
    c("antigen", "qualifier", "broad", "split", "associated", "mismatch")
    %in% names(st)
  ))
})

test_that("serotype is vectorised over alleles", {
  skip_if_no_hlagenie()
  g <- genie("3640")
  st <- serotype(g, c("A*01:01", "A*02:01"))
  expect_equal(nrow(st), 2L)
})
