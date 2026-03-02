test_that("Chol returns upper triangular R such that R'R = A", {
  A <- matrix(c(4, 2, 2, 3), 2, 2)
  R <- Chol(A)
  expect_equal(t(R) %*% R, A, ignore_attr = TRUE)
  expect_true(all(R[lower.tri(R)] == 0))
})

test_that("Chol errors on non-PD matrix", {
  A <- matrix(c(1, 2, 2, 1), 2, 2)
  expect_error(Chol(A), "positive definite")
})

test_that("InvSym returns inverse of symmetric PD matrix", {
  A <- matrix(c(4, 2, 2, 3), 2, 2)
  Ainv <- InvSym(A)
  expect_equal(A %*% Ainv, diag(2), tolerance = 1e-10)
  expect_equal(Ainv %*% A, diag(2), tolerance = 1e-10)
})

test_that("InvSym errors on non-PD matrix", {
  A <- matrix(c(-1, 0, 0, -1), 2, 2)
  expect_error(InvSym(A), "symmetric positive definite")
})

test_that("Rank matches base::qr for full-rank matrix", {
  A <- matrix(rnorm(12), 4, 3)
  expect_equal(Rank(A), 3L)
})

test_that("Rank is at most min(n, p)", {
  A <- matrix(c(1, 1, 1, 1, 2, 2), 3, 2)
  expect_lte(Rank(A), 2L)
  expect_gte(Rank(A), 1L)
})
