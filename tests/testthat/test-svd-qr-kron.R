test_that("SVD reconstructs A as U %*% diag(d) %*% t(V)", {
  A <- matrix(rnorm(15), 5, 3)
  svd_out <- SVD(A)
  U <- svd_out$U
  d <- as.numeric(svd_out$d)
  V <- svd_out$V
  r <- length(d)
  A_recon <- U[, seq_len(r)] %*% diag(d) %*% t(V[, seq_len(r)])
  expect_equal(A_recon, A, tolerance = 1e-10)
})

test_that("SVD singular values match base::svd", {
  A <- matrix(rnorm(12), 4, 3)
  pkg_d <- sort(as.numeric(SVD(A)$d), decreasing = TRUE)
  base_d <- sort(svd(A)$d, decreasing = TRUE)
  expect_equal(pkg_d, base_d, tolerance = 1e-9)
})

test_that("QR reconstructs A as Q %*% R", {
  A <- matrix(rnorm(12), 4, 3)
  qr_out <- QR(A)
  expect_equal(qr_out$Q %*% qr_out$R, A, tolerance = 1e-10)
})

test_that("QR Q is orthogonal (Q'Q = I)", {
  A <- matrix(rnorm(16), 4, 4)
  qr_out <- QR(A)
  Q <- qr_out$Q
  expect_equal(t(Q) %*% Q, diag(4), tolerance = 1e-10)
})

test_that("Kron matches base::kronecker", {
  A <- matrix(1:4, 2, 2)
  B <- matrix(c(0, 1, 1, 0), 2, 2)
  expect_equal(Kron(A, B), base::kronecker(A, B))
})
