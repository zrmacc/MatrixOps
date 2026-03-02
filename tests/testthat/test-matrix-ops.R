test_that("MatDet returns determinant and log-determinant", {
  A <- matrix(c(2, 1, 1, 2), 2, 2)
  expect_equal(MatDet(A), det(A))
  expect_equal(
    as.numeric(MatDet(A, logDet = TRUE)),
    as.numeric(determinant(A, logarithm = TRUE)$modulus),
    ignore_attr = TRUE
  )
})

test_that("MatInv returns matrix inverse", {
  A <- matrix(c(2, 1, 1, 2), 2, 2)
  expect_equal(MatInv(A), solve(A))
})

test_that("MatIP computes inner product A'B", {
  A <- matrix(rnorm(6), 3, 2)
  B <- matrix(rnorm(6), 3, 2)
  expect_equal(MatIP(A, B), t(A) %*% B)
})

test_that("MatProd computes matrix product AB", {
  A <- matrix(rnorm(6), 2, 3)
  B <- matrix(rnorm(6), 3, 2)
  expect_equal(MatProd(A, B), A %*% B)
})

test_that("MatOP computes outer product AB'", {
  A <- matrix(rnorm(6), 3, 2)
  B <- matrix(rnorm(6), 3, 2)
  expect_equal(MatOP(A, B), A %*% t(B))
})

test_that("MatQF computes quadratic form X'AX", {
  X <- matrix(rnorm(6), 3, 2)
  A <- matrix(c(2, 1, 1, 1, 2, 1, 1, 1, 2), 3, 3)
  expect_equal(MatQF(X, A), t(X) %*% A %*% X)
})

test_that("Tr returns trace", {
  A <- matrix(rnorm(9), 3, 3)
  expect_equal(Tr(A), sum(diag(A)))
})

test_that("SchurC computes Schur complement", {
  Ibb <- matrix(2, 1, 1)
  Iaa <- matrix(2, 1, 1)
  Iba <- matrix(1, 1, 1)
  expected <- Ibb - Iba %*% solve(Iaa) %*% t(Iba)
  expect_equal(as.numeric(SchurC(Ibb, Iaa, Iba)), as.numeric(expected))
})

test_that("Norm returns Lp norm", {
  x <- c(3, 4)
  expect_equal(Norm(x, 2), 5)
  expect_equal(Norm(x, 1), 7)
})

test_that("Norm errors when p < 1", {
  expect_error(Norm(c(1, 2), 0), "p must be >= 1")
})

test_that("EigSym returns eigenvalues of symmetric matrix", {
  A <- matrix(c(2, 1, 1, 2), 2, 2)
  e <- EigSym(A)
  expect_equal(sort(eigen(A, symmetric = TRUE)$values), sort(as.numeric(e)))
})
