test_that("log sums cover empty and infinite inputs", {
  expect_equal(LogSumExp(c(-Inf, -Inf)), -Inf)
  expect_equal(LogSumExp(c(Inf, Inf, 0)), Inf)
  expect_equal(LogSumExp(numeric()), -Inf)
  expect_equal(as.numeric(LogSumExp(c(Inf, Inf), TRUE)), c(Inf, Inf))
  expect_error(FitWLS(1:5, matrix(1, 5), 1), "weight")
})
