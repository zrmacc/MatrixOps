test_that("Mahal squared distances match stats::mahalanobis", {
  X <- matrix(rnorm(20), 10, 2)
  mu <- colMeans(X)
  Sigma <- cov(X)
  pkg_d2 <- as.numeric(Mahal(X, mu, Sigma))
  base_d2 <- stats::mahalanobis(X, mu, Sigma)
  expect_equal(pkg_d2, base_d2, tolerance = 1e-9)
})

test_that("Mahal errors on non-PD Sigma", {
  X <- matrix(rnorm(6), 3, 2)
  mu <- c(0, 0)
  Sigma <- matrix(c(1, 2, 2, 1), 2, 2)
  expect_error(Mahal(X, mu, Sigma), "symmetric positive definite")
})

test_that("Softmax sums to 1", {
  x <- c(0, 1, 2)
  expect_equal(sum(Softmax(x)), 1, tolerance = 1e-10)
})

test_that("Softmax is non-negative", {
  x <- rnorm(5)
  expect_true(all(Softmax(x) >= 0))
})

test_that("Softmax matches exp(x)/sum(exp(x)) for moderate values", {
  x <- c(0, 1, 2)
  expected <- exp(x) / sum(exp(x))
  expect_equal(as.numeric(Softmax(x)), expected, tolerance = 1e-10)
})

test_that("Softmax is stable for large values", {
  x <- c(1000, 1001, 1002)
  s <- Softmax(x)
  expect_true(all(is.finite(s)))
  expect_equal(sum(s), 1, tolerance = 1e-10)
})
