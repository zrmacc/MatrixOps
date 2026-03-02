#' @useDynLib MatrixOps, .registration = TRUE
#' @importFrom Rcpp sourceCpp
NULL

#' MatrixOps: Fast Matrix Operations via RcppArmadillo
#'
#' Efficient matrix operations implemented in C++ using Rcpp and Armadillo.
#' Provides determinant, inverse, inner/outer products, quadratic form, trace,
#' Schur complement, covariance/correlation, eigenvalues for symmetric matrices,
#' Lp norms, numerically stable log-sum-exp, and OLS/WLS linear regression.
#'
#' @author Zachary R. McCaw
#' @keywords internal
"_PACKAGE"