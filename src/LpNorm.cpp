// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

//' Lp norm of a vector
//'
//' Computes the Lp norm \eqn{(\sum_i |x_i|^p)^{1/p}} for \eqn{p \ge 1}.
//'
//' @param x Numeric vector.
//' @param p Order of the norm (default 2, Euclidean).
//' @return Scalar (non-negative).
//' @export
// [[Rcpp::export]]
SEXP Norm(const arma::vec x, const int p = 2) {
  if (p < 1) {
    Rcpp::stop("Norm order p must be >= 1 (p = %d).", p);
  }
  const double L = arma::norm(x, p);
  return Rcpp::wrap(L);
}
