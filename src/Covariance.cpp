// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

//' Covariance and correlation between matrix columns
//'
//' Computes the cross-covariance (or cross-correlation) between columns of
//' \code{A} and columns of \code{B}. Rows are observations; columns are
//' variables.
//'
//' @param A NxP numeric matrix.
//' @param B NxQ numeric matrix (same number of rows as \code{A}).
//' @param corMat If \code{TRUE}, return the cross-correlation matrix;
//'   otherwise return the cross-covariance matrix.
//' @return PxQ numeric matrix of covariances or correlations.
//' @export
// [[Rcpp::export]]
SEXP MatCov(const arma::mat A, const arma::mat B, const bool corMat = false) {
  const int n = A.n_rows;
  arma::mat Za = A - arma::repmat(arma::mean(A, 0), n, 1);
  arma::mat Zb = B - arma::repmat(arma::mean(B, 0), n, 1);
  if (corMat) {
    Za = arma::normalise(Za);
    Zb = arma::normalise(Zb);
  }
  arma::mat R = Za.t() * Zb;
  if (!corMat) {
    R /= (n - 1);
  }
  return Rcpp::wrap(R);
}

//' Eigenvalues of symmetric matrix
//'
//' Computes all eigenvalues of a symmetric matrix (in ascending order).
//'
//' @param A Symmetric numeric matrix.
//' @return Numeric vector of eigenvalues.
//' @export
// [[Rcpp::export]]
SEXP EigSym(const arma::mat A) {
  arma::vec e = arma::eig_sym(A);
  return Rcpp::wrap(e);
}
