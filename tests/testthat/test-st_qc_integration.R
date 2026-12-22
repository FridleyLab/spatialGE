# tests/testthat/test-st_qc_integration.R
# Tests for pure helpers (no STlist needed). NOT yet run: no R in the authoring environment.

test_that(".sg_pca_embed returns spots x PCs with names", {
  set.seed(1)
  m <- matrix(rnorm(200 * 50), nrow = 200, dimnames = list(paste0("s", 1:200), paste0("g", 1:50)))
  e <- spatialGE:::.sg_pca_embed(m, 10)
  expect_equal(dim(e), c(200, 10))
  expect_identical(rownames(e), rownames(m))
})

test_that(".sg_row_vars matches stats::var for dense and sparse input", {
  set.seed(2)
  m <- matrix(rpois(100 * 20, 2), nrow = 100)
  expect_equal(spatialGE:::.sg_row_vars(m), apply(m, 1, stats::var))
  sp <- Matrix::Matrix(m, sparse = TRUE)
  expect_equal(unname(spatialGE:::.sg_row_vars(sp)), unname(apply(m, 1, stats::var)), tolerance = 1e-8)
})
