test_that("LogSumExp matches log(sum(exp(x))) for moderate values", {
  x <- c(0, 1, 2)
  expect_equal(
    as.numeric(LogSumExp(x)),
    log(sum(exp(x)))
  )
})

test_that("LogSumExp is stable for large values", {
  x <- c(1000, 1001, 1002)
  result <- as.numeric(LogSumExp(x))
  expect_true(is.finite(result))
  expect_equal(result, 1002 + log(sum(exp(x - 1002))), tolerance = 1e-10)
})

test_that("LogSumExp with cum=TRUE returns cumulative log-sum-exp", {
  x <- c(0, 1, 2)
  cum_result <- as.numeric(LogSumExp(x, cum = TRUE))
  expect_length(cum_result, length(x))
  expect_equal(cum_result[length(x)], as.numeric(LogSumExp(x)))
})
