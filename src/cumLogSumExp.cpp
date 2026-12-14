// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

//' Log-sum-exp and cumulative log-sum-exp
//'
//' Computes \eqn{\log(\sum_j \exp(x_j))} in a numerically stable way.
//' If \code{cum} is \code{TRUE}, returns the cumulative log-sum-exp over
//' the sorted (descending) values.
//'
//' @param x Numeric vector.
//' @param cum If \code{TRUE}, return the cumulative log-sum-exp vector;
//'   otherwise return the scalar log-sum-exp.
//' @return If \code{cum} is \code{FALSE}, a length-one numeric; otherwise
//'   a vector of the same length as \code{x} (after sorting).
//' @export
// [[Rcpp::export]]
SEXP LogSumExp(const arma::vec x, const bool cum = false) {
  const int J = x.n_elem;
  if (!J) {
    if (cum) return Rcpp::wrap(x);
    return Rcpp::wrap(R_NegInf);
  }
  if (!cum && !x.has_nan()) {
    const double m = x.max();
    if (!std::isfinite(m)) return Rcpp::wrap(m);
    return Rcpp::wrap(m + std::log(arma::accu(arma::exp(x - m))));
  }
  const arma::vec y = arma::sort(x, "descend");
  arma::vec S = y(0) * arma::ones(J);
  for (int j = 0; j < (J - 1); j++) {
    if (!std::isfinite(S(j))) {
      S(j + 1) = S(j);
      continue;
    }
    S(j + 1) =
      fmax(y(j + 1), S(j)) + log1p(exp(-fabs(y(j + 1) - S(j))));
  }
  if (cum) {
    return Rcpp::wrap(S);
  } else {
    return Rcpp::wrap(S(J - 1));
  }
}

//' Softmax (numerically stable)
//'
//' Computes \eqn{\mathrm{softmax}(x)_i = \exp(x_i) / \sum_j \exp(x_j)} in a
//' numerically stable way via \eqn{\exp(x - \max(x)) / \sum_j \exp(x_j - \max(x))}.
//'
//' @param x Numeric vector.
//' @return Numeric vector of the same length as \code{x} (non-negative, sums to 1).
//' @export
// [[Rcpp::export]]
SEXP Softmax(const arma::vec x) {
  const double x_max = x.max();
  const arma::vec ex = arma::exp(x - x_max);
  return Rcpp::wrap(ex / arma::accu(ex));
}
