test_that("MatCov matches cov() for covariance", {
  set.seed(1)
  A <- matrix(rnorm(20), 10, 2)
  B <- matrix(rnorm(30), 10, 3)
  expect_equal(MatCov(A, B), cov(A, B))
})

test_that("MatCov matches cor() for correlation when corMat=TRUE", {
  set.seed(2)
  A <- matrix(rnorm(20), 10, 2)
  B <- matrix(rnorm(30), 10, 3)
  expect_equal(MatCov(A, B, corMat = TRUE), cor(A, B))
})
