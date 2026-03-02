
# MatrixOps: Fast Matrix Operations via RcppArmadillo

[![R-CMD-check](https://github.com/zrmacc/MatrixOps/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/zrmacc/MatrixOps/actions/workflows/R-CMD-check.yaml)

Zachary R. McCaw <br> Updated: 2026-03-02

Efficient matrix operations implemented in C++ using Rcpp and Armadillo.
Useful for linear algebra, regression, and numerically stable
computations.

## Installation

``` r
install.packages("MatrixOps")  # from CRAN when available
# Or from source:
# devtools::install_github("zrmccaw/MatrixOps")
```

## Linear regression

`FitOLS` and `FitWLS` match R’s `lm()` with (weighted) least squares:

``` r
set.seed(1010)
n <- 1e4
x <- data.matrix(stats::rnorm(n))
y <- stats::rnorm(n)

# Compare with base R
fit_lm <- stats::lm(y ~ x)
fit_pkg <- MatrixOps::FitOLS(y, cbind(1, x))

# Coefficients and standard errors agree
all.equal(as.numeric(fit_pkg$beta), unname(coef(fit_lm)))
```

    ## [1] TRUE

``` r
all.equal(as.numeric(fit_pkg$se), summary(fit_lm)$coefficients[, "Std. Error"])
```

    ## [1] "names for current but not for target"

For timing comparisons (optional, requires the **microbenchmark**
package):

``` r
microbenchmark::microbenchmark(
  stats::lm(y ~ x),
  MatrixOps::FitOLS(y, cbind(1, x))
)
```

## Other examples

``` r
# Determinant and log-determinant
A <- matrix(c(2, 1, 1, 2), 2, 2)
MatrixOps::MatDet(A)
```

    ## [1] 3

``` r
MatrixOps::MatDet(A, logDet = TRUE)
```

    ## [1] 1.098612

``` r
# Trace and eigenvalues
MatrixOps::Tr(A)
```

    ## [1] 4

``` r
MatrixOps::EigSym(A)
```

    ##      [,1]
    ## [1,]    1
    ## [2,]    3

``` r
# Log-sum-exp (numerically stable)
x <- c(1000, 1001, 1002)
MatrixOps::LogSumExp(x)
```

    ## [1] 1002.408

``` r
log(sum(exp(x)))  # prone to overflow without stabilization
```

    ## [1] Inf
