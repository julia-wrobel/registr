// Gaussian loss for inverse-warping registration.
// Kept separate to leave the existing Bernoulli C++ implementation unchanged.
#include <RcppArmadillo.h>
#include <cmath>
#include <algorithm>

// [[Rcpp::depends(RcppArmadillo)]]

namespace {
int gaussian_find_span(double u, const arma::vec& U, int degree) {
  const int n = static_cast<int>(U.n_elem) - degree - 2;
  if (u <= U[degree]) return degree;
  if (u >= U[n + 1]) return n;
  int low = degree, high = n + 1;
  int mid = (low + high) / 2;
  while (u < U[mid] || u >= U[mid + 1]) {
    if (u < U[mid]) high = mid;
    else low = mid;
    mid = (low + high) / 2;
  }
  return mid;
}

arma::vec gaussian_basis_funs(int span, double u, int degree,
                              const arma::vec& U) {
  arma::vec N(degree + 1, arma::fill::zeros);
  arma::vec left(degree + 1, arma::fill::zeros);
  arma::vec right(degree + 1, arma::fill::zeros);
  N[0] = 1.0;
  for (int j = 1; j <= degree; ++j) {
    left[j] = u - U[span + 1 - j];
    right[j] = U[span + j] - u;
    double saved = 0.0;
    for (int r = 0; r < j; ++r) {
      const double denom = right[r + 1] + left[j - r];
      const double temp = (denom == 0.0) ? 0.0 : N[r] / denom;
      N[r] = saved + right[r + 1] * temp;
      saved = left[j - r] * temp;
    }
    N[j] = saved;
  }
  return N;
}
} // namespace

//' Compute Gaussian negative log-likelihood for one inverse warping function.
//'
//' Returns half the squared-error sum, omitting a constant Gaussian variance
//' multiplier. The optional endpoint penalty mirrors the Bernoulli loss.
//'
//' @param Y Numeric observations for one subject.
//' @param Theta_h Warping B-spline design matrix.
//' @param mean_coefs Subject-specific mean spline coefficients.
//' @param template_knots_full Complete template B-spline knot vector.
//' @param beta_inner Free warping coefficients.
//' @param t_min_curve,t_max_curve Observed domain endpoints.
//' @param inc_mode Endpoint mode: 0 both fixed, 1 leading free,
//'   2 trailing free, 3 both free.
//' @param lambda_inc Optional endpoint penalty weight.
//' @return Gaussian half-sum-of-squares and optional penalty.
// [[Rcpp::export]]
double loss_h_gaussian_nonparametric_cpp(
    const arma::vec& Y,
    const arma::mat& Theta_h,
    const arma::vec& mean_coefs,
    const arma::vec& template_knots_full,
    const arma::vec& beta_inner,
    const double t_min_curve,
    const double t_max_curve,
    const int inc_mode = 0,
    const double lambda_inc = 0.0) {
  const int n = static_cast<int>(Y.n_elem);
  if (static_cast<int>(Theta_h.n_rows) != n) {
    Rcpp::stop("nrow(Theta_h) must equal length(Y).");
  }
  const int Kh = static_cast<int>(Theta_h.n_cols);
  if (Kh < 4) Rcpp::stop("Kh must be at least 4.");
  arma::vec beta(Kh, arma::fill::zeros);
  if (inc_mode == 0) {
    if (static_cast<int>(beta_inner.n_elem) != Kh - 2)
      Rcpp::stop("For inc_mode = 0, length(beta_inner) must be Kh - 2.");
    beta[0] = t_min_curve;
    beta.subvec(1, Kh - 2) = beta_inner;
    beta[Kh - 1] = t_max_curve;
  } else if (inc_mode == 1) {
    if (static_cast<int>(beta_inner.n_elem) != Kh - 1)
      Rcpp::stop("For inc_mode = 1, length(beta_inner) must be Kh - 1.");
    beta.subvec(0, Kh - 2) = beta_inner;
    beta[Kh - 1] = t_max_curve;
  } else if (inc_mode == 2) {
    if (static_cast<int>(beta_inner.n_elem) != Kh - 1)
      Rcpp::stop("For inc_mode = 2, length(beta_inner) must be Kh - 1.");
    beta[0] = t_min_curve;
    beta.subvec(1, Kh - 1) = beta_inner;
  } else if (inc_mode == 3) {
    if (static_cast<int>(beta_inner.n_elem) != Kh)
      Rcpp::stop("For inc_mode = 3, length(beta_inner) must be Kh.");
    beta = beta_inner;
  } else {
    Rcpp::stop("inc_mode must be one of 0,1,2,3.");
  }

  const int order = static_cast<int>(template_knots_full.n_elem) -
                    static_cast<int>(mean_coefs.n_elem);
  if (order <= 0) Rcpp::stop("Incompatible knot/coefficient dimensions.");
  const int degree = order - 1;
  const double left_bound = template_knots_full[degree];
  const double right_bound =
      template_knots_full[template_knots_full.n_elem - degree - 1];

  double loss = 0.0;
  double first_hinv = NA_REAL, last_hinv = NA_REAL;
  for (int i = 0; i < n; ++i) {
    double u = arma::as_scalar(Theta_h.row(i) * beta);
    if (i == 0) first_hinv = u;
    if (i == n - 1) last_hinv = u;
    u = std::min(std::max(u, left_bound), right_bound);
    const int span = gaussian_find_span(u, template_knots_full, degree);
    const arma::vec N = gaussian_basis_funs(span, u, degree, template_knots_full);
    const int first_basis = span - degree;
    double eta = 0.0;
    for (int j = 0; j <= degree; ++j)
      eta += N[j] * mean_coefs[first_basis + j];
    const double residual = Y[i] - eta;
    loss += 0.5 * residual * residual;
  }
  if (inc_mode != 0 && lambda_inc != 0.0) {
    double penalty = 0.0;
    if (inc_mode == 1) {
      penalty = std::pow(first_hinv - t_min_curve, 2.0);
    } else if (inc_mode == 2) {
      penalty = std::pow(last_hinv - t_max_curve, 2.0);
    } else if (inc_mode == 3) {
      penalty = std::pow((last_hinv - first_hinv) -
                         (t_max_curve - t_min_curve), 2.0);
    }
    loss += static_cast<double>(n) * lambda_inc * penalty;
  }
  return loss;
}
