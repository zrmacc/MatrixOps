// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

//' Ordinary Least Squares
//'
//' Fits the standard OLS model.
//'
//' @param y Nx1 Numeric vector.
//' @param X NxP Numeric matrix.
//'
//' @return List with elements \code{beta}, \code{info}, \code{resid}, \code{se},
//'   \code{sigma2}, \code{yhat}.
//' @export
// [[Rcpp::export]]
SEXP FitOLS(const arma::colvec y, const arma::mat X) {
  const int n = y.size();
  const int p = X.n_cols;
  const int df = n - p;
  if (df <= 0) {
    Rcpp::stop("Need n > p for OLS (n = %d, p = %d).", n, p);
  }
  const arma::mat A = X.t() * X;
  const arma::vec b =
    arma::solve(A, X.t() * y, arma::solve_opts::likely_sympd);
  const arma::vec yhat = X * b;
  const arma::vec eps = (y - yhat);
  const double v = arma::as_scalar((eps.t() * eps) / df);
  const arma::mat Ibb = A / v;
  const arma::mat invIbb = arma::pinv(Ibb);
  const arma::vec se = arma::sqrt(invIbb.diag());

  return Rcpp::List::create(
    Rcpp::Named("beta") = b,
    Rcpp::Named("info") = Ibb,
    Rcpp::Named("resid") = eps,
    Rcpp::Named("se") = se,
    Rcpp::Named("sigma2") = v,
    Rcpp::Named("yhat") = yhat
  );
}

//' Weighted Least Squares
//'
//' Fits the weighted least squares model \eqn{y_{i}=x_{i}'\beta+\epsilon_{i}},
//' where the residual is normally distributed with mean zero and variance
//' \eqn{\sigma^{2}/w_{i}}. \eqn{w_{i}} is a known weight and \eqn{\sigma} is
//' a common scale parameter.
//'
//' @param y Nx1 Response vector.
//' @param X NxP Design matrix.
//' @param w Nx1 Weight vector (positive).
//'
//' @return List with elements \code{beta}, \code{info}, \code{resid}, \code{se},
//'   \code{sigma2}, \code{yhat}.
//' @export
// [[Rcpp::export]]
SEXP FitWLS(const arma::vec y, const arma::mat X, const arma::vec w) {
  if (X.n_rows != y.n_elem || w.n_elem != y.n_elem ||
      !w.is_finite() || arma::any(w < 0)) {
    Rcpp::stop("Expected one response and one finite nonnegative weight per row.");
  }
  const int n = X.n_rows;
  const int p = X.n_cols;
  const int df = n - p;
  if (df <= 0) {
    Rcpp::stop("Need n > p for WLS (n = %d, p = %d).", n, p);
  }
  arma::mat A = arma::zeros(p, p);
  arma::vec u = arma::zeros(p);

  for (int i = 0; i < n; i++) {
    const double wi = w(i);
    A += wi * X.row(i).t() * X.row(i);
    u += X.row(i).t() * (wi * y(i));
  }

  const arma::vec b = arma::solve(A, u, arma::solve_opts::likely_sympd);
  const arma::vec yhat = X * b;
  const arma::vec eps = (y - yhat);
  const double v = arma::as_scalar(eps.t() * (w % eps)) / df;
  const arma::mat Ibb = A / v;
  const arma::mat invIbb = arma::pinv(Ibb);
  const arma::vec se = arma::sqrt(invIbb.diag());

  return Rcpp::List::create(
    Rcpp::Named("beta") = b,
    Rcpp::Named("info") = Ibb,
    Rcpp::Named("resid") = eps,
    Rcpp::Named("se") = se,
    Rcpp::Named("sigma2") = v,
    Rcpp::Named("yhat") = yhat
  );
}
