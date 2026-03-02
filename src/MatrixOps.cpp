// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

//' Matrix Determinant
//'
//' Calculates the determinant of \eqn{A}.
//'
//' @param A Numeric matrix.
//' @param logDet Return the logarithm of the determinant?
//' @return Scalar.
//' @export
// [[Rcpp::export]]
SEXP MatDet(const arma::mat A, const bool logDet = false) {
  double d;
  double s;
  if (logDet) {
    arma::log_det(d, s, A);
  } else {
    d = arma::det(A);
  }
  return Rcpp::wrap(d);
}

//' Matrix Inverse
//'
//' Calculates \eqn{A^{-1}}.
//'
//' @param A Numeric matrix.
//' @return Numeric matrix.
//' @export
// [[Rcpp::export]]
SEXP MatInv(const arma::mat A) {
  const arma::mat Ai = arma::pinv(A);
  return Rcpp::wrap(Ai);
}

//' Matrix Inner Product
//'
//' Calculates the product \eqn{A'B}.
//'
//' @param A Numeric matrix.
//' @param B Numeric matrix.
//' @return Numeric matrix.
//' @export
// [[Rcpp::export]]
SEXP MatIP(const arma::mat A, const arma::mat B) {
  const arma::mat AtB = A.t() * B;
  return Rcpp::wrap(AtB);
}

//' Matrix Matrix Product
//'
//' Calculates the product \eqn{AB}.
//'
//' @param A Numeric matrix.
//' @param B Numeric matrix.
//' @return Numeric matrix.
//' @export
// [[Rcpp::export]]
SEXP MatProd(const arma::mat A, const arma::mat B) {
  const arma::mat C = A * B;
  return Rcpp::wrap(C);
}

//' Matrix Outer Product
//'
//' Calculates the outer product \eqn{AB'}.
//'
//' @param A Numeric matrix.
//' @param B Numeric matrix.
//' @return Numeric matrix.
//' @export
// [[Rcpp::export]]
SEXP MatOP(const arma::mat A, const arma::mat B) {
  const arma::mat ABt = A * B.t();
  return Rcpp::wrap(ABt);
}

//' Quadratic Form
//'
//' Calculates the quadratic form \eqn{X'AX}.
//'
//' @param X Numeric matrix.
//' @param A Numeric matrix.
//' @return Numeric matrix.
//' @export
// [[Rcpp::export]]
SEXP MatQF(const arma::mat X, const arma::mat A) {
  const arma::mat xAx = X.t() * A * X;
  return Rcpp::wrap(xAx);
}

//' Schur complement
//'
//' Calculates the efficient information \eqn{I_{bb}-I_{ba}I_{aa}^{-1}I_{ab}}.
//'
//' @param Ibb Information of target parameter
//' @param Iaa Information of nuisance parameter
//' @param Iba Cross information between target and nuisance parameters
//' @return Numeric matrix.
//' @export
// [[Rcpp::export]]
SEXP SchurC(const arma::mat Ibb, const arma::mat Iaa, const arma::mat Iba) {
  const arma::mat Ibba =
    Ibb - Iba * arma::solve(Iaa, Iba.t(), arma::solve_opts::likely_sympd);
  return Rcpp::wrap(Ibba);
}

//' Matrix Trace
//'
//' Calculates the trace of a matrix \eqn{A}.
//'
//' @param A Numeric matrix.
//' @return Scalar.
//' @export
// [[Rcpp::export]]
SEXP Tr(const arma::mat A) {
  const double t = arma::trace(A);
  return Rcpp::wrap(t);
}

//' Cholesky decomposition
//'
//' Computes the upper triangular Cholesky factor \eqn{R} such that \eqn{R'R = A}.
//' \eqn{A} must be symmetric positive definite.
//'
//' @param A Symmetric positive definite matrix.
//' @return Upper triangular matrix \eqn{R}.
//' @export
// [[Rcpp::export]]
SEXP Chol(const arma::mat A) {
  arma::mat R;
  if (!arma::chol(R, A)) {
    Rcpp::stop("Cholesky decomposition failed; matrix may not be positive definite.");
  }
  return Rcpp::wrap(R);
}

//' Inverse of symmetric positive definite matrix
//'
//' Computes \eqn{A^{-1}} for symmetric positive definite \eqn{A}.
//' Faster than a general inverse when the matrix is known to be symmetric PD.
//'
//' @param A Symmetric positive definite matrix.
//' @return Numeric matrix \eqn{A^{-1}}.
//' @export
// [[Rcpp::export]]
SEXP InvSym(const arma::mat A) {
  arma::mat Ainv;
  if (!arma::inv_sympd(Ainv, A)) {
    Rcpp::stop("Inverse failed; matrix may not be symmetric positive definite.");
  }
  return Rcpp::wrap(Ainv);
}

//' Matrix rank
//'
//' Estimates the rank of a matrix (number of non-zero singular values).
//'
//' @param A Numeric matrix.
//' @param tol Optional tolerance for singular values (default: computed from matrix).
//' @return Integer rank.
//' @export
// [[Rcpp::export]]
int Rank(const arma::mat A, Rcpp::Nullable<double> tol = R_NilValue) {
  if (tol.isNotNull()) {
    return arma::rank(A, Rcpp::as<double>(tol));
  }
  return arma::rank(A);
}

//' Singular value decomposition
//'
//' Computes the SVD \eqn{A = U D V'} where \eqn{D} is diagonal (singular values).
//'
//' @param A Numeric matrix.
//' @return List with components \code{U}, \code{d} (singular values), \code{V}.
//' @export
// [[Rcpp::export]]
SEXP SVD(const arma::mat A) {
  arma::mat U, V;
  arma::vec d;
  arma::svd(U, d, V, A);
  return Rcpp::List::create(
    Rcpp::Named("U") = U,
    Rcpp::Named("d") = d,
    Rcpp::Named("V") = V
  );
}

//' QR decomposition
//'
//' Computes the QR decomposition \eqn{A = QR} where \eqn{Q} is orthogonal
//' and \eqn{R} is upper triangular.
//'
//' @param A Numeric matrix.
//' @return List with components \code{Q}, \code{R}.
//' @export
// [[Rcpp::export]]
SEXP QR(const arma::mat A) {
  arma::mat Q, R;
  arma::qr(Q, R, A);
  return Rcpp::List::create(
    Rcpp::Named("Q") = Q,
    Rcpp::Named("R") = R
  );
}

//' Kronecker product
//'
//' Computes the Kronecker product \eqn{A \otimes B}.
//'
//' @param A Numeric matrix.
//' @param B Numeric matrix.
//' @return Numeric matrix.
//' @export
// [[Rcpp::export]]
SEXP Kron(const arma::mat A, const arma::mat B) {
  return Rcpp::wrap(arma::kron(A, B));
}

//' Mahalanobis distance (squared)
//'
//' For each row \eqn{x_i} of \eqn{X}, computes the squared Mahalanobis distance
//' \eqn{(x_i - \mu)' \Sigma^{-1} (x_i - \mu)}.
//'
//' @param X Numeric matrix (n x p), each row is an observation.
//' @param mu Numeric vector (p) or row vector, the center.
//' @param Sigma Symmetric positive definite matrix (p x p), the covariance.
//' @return Numeric vector of length n of squared distances.
//' @export
// [[Rcpp::export]]
SEXP Mahal(const arma::mat X, const arma::vec mu, const arma::mat Sigma) {
  arma::mat Sinv;
  if (!arma::inv_sympd(Sinv, Sigma)) {
    Rcpp::stop("Sigma must be symmetric positive definite.");
  }
  const int n = X.n_rows;
  const arma::mat cent = X - arma::repmat(mu.t(), n, 1);
  const arma::mat M = cent * Sinv * cent.t();
  const arma::vec d2 = M.diag();
  return Rcpp::wrap(d2);
}
