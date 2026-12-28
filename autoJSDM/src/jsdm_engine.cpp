// [[Rcpp::plugins(cpp17)]]
#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <algorithm>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

inline double sigmoid(double x) {
  if (x >= 0.) {
    double e = std::exp(-x);
    return 1. / (1. + e);
  }
  double e = std::exp(x);
  return e / (1. + e);
}

inline double softplus_fn(double x) {
  if (x > 35.) return x;
  if (x < -35.) return std::exp(x);
  return std::log1p(std::exp(x));
}

inline double log_sum_exp2(double a, double b) {
  double m = std::max(a, b);
  if (!std::isfinite(m)) return m;
  return m + std::log(std::exp(a - m) + std::exp(b - m));
}

// Cholesky solver for small dense SPD matrix A (p x p, column-major) * x = rhs.
// Adds tiny jitter if needed for numerical safety; returns true on success.
inline bool chol_solve_inplace(std::vector<double>& A, std::vector<double>& x, int p) {
  // Factor A = L L^T in lower triangle of A
  double jitter = 0.;
  std::vector<double> L(p * p);
  for (int attempt = 0; attempt < 6; ++attempt) {
    bool ok = true;
    for (int j = 0; j < p; ++j) {
      for (int i = j; i < p; ++i) {
        double s = A[j * p + i] + (i == j ? jitter : 0.);
        for (int k = 0; k < j; ++k) s -= L[k * p + i] * L[k * p + j];
        if (i == j) {
          if (!(s > 1e-14)) { ok = false; break; }
          L[j * p + j] = std::sqrt(s);
        } else {
          L[j * p + i] = s / L[j * p + j];
        }
      }
      if (!ok) break;
    }
    if (ok) {
      // Forward solve L y = x
      for (int i = 0; i < p; ++i) {
        double s = x[i];
        for (int k = 0; k < i; ++k) s -= L[k * p + i] * x[k];
        x[i] = s / L[i * p + i];
      }
      // Backward solve L^T sol = y
      for (int i = p - 1; i >= 0; --i) {
        double s = x[i];
        for (int k = i + 1; k < p; ++k) s -= L[i * p + k] * x[k];
        x[i] = s / L[i * p + i];
      }
      return true;
    }
    jitter = (jitter == 0.) ? 1e-8 : jitter * 100.;
  }
  return false;
}

// Invert small dense SPD matrix A (p x p, col-major) into invA (p x p, col-major).
inline bool chol_invert(const std::vector<double>& A, std::vector<double>& invA, int p) {
  std::vector<double> L(p * p, 0.);
  double jitter = 0.;
  for (int attempt = 0; attempt < 6; ++attempt) {
    bool ok = true;
    for (int j = 0; j < p; ++j) {
      for (int i = j; i < p; ++i) {
        double s = A[j * p + i] + (i == j ? jitter : 0.);
        for (int k = 0; k < j; ++k) s -= L[k * p + i] * L[k * p + j];
        if (i == j) {
          if (!(s > 1e-14)) { ok = false; break; }
          L[j * p + j] = std::sqrt(s);
        } else {
          L[j * p + i] = s / L[j * p + j];
        }
      }
      if (!ok) break;
    }
    if (ok) {
      invA.assign(p * p, 0.);
      std::vector<double> col(p);
      for (int rhs = 0; rhs < p; ++rhs) {
        col.assign(p, 0.);
        col[rhs] = 1.;
        for (int i = rhs; i < p; ++i) {
          double s = col[i];
          for (int k = rhs; k < i; ++k) s -= L[k * p + i] * col[k];
          col[i] = s / L[i * p + i];
        }
        for (int i = p - 1; i >= 0; --i) {
          double s = col[i];
          for (int k = i + 1; k < p; ++k) s -= L[i * p + k] * col[k];
          col[i] = s / L[i * p + i];
        }
        for (int i = 0; i < p; ++i) invA[rhs * p + i] = col[i];
      }
      return true;
    }
    jitter = (jitter == 0.) ? 1e-8 : jitter * 100.;
  }
  return false;
}

// Unified EDF negative log-likelihood (up to data-only constants), score, and curvature
// fam_id: 0 = Gaussian (identity), 1 = Binomial/Bernoulli (logit), 2 = Poisson (log),
//         3 = NB2 (log, size = theta), 4 = Gamma (log)
struct EdfCell {
  double nll, grad, hess; // grad = d(loglik)/d(eta), hess = -d^2(loglik)/d(eta)^2
};

inline EdfCell edf_eval(double y, double eta, int fam_id, double theta) {
  if (fam_id == 1) {
    // Bernoulli / soft-binomial logit: ll = y * eta - log(1 + exp(eta))
    double e = std::max(-20., std::min(20., eta));
    double p = sigmoid(e);
    double nll = softplus_fn(e) - y * e;
    return {nll, y - p, std::max(1e-8, p * (1. - p))};
  }
  if (fam_id == 0) {
    double r = y - eta;
    return {0.5 * r * r, r, 1.};
  }
  if (fam_id == 2) {
    double e = std::max(-20., std::min(20., eta));
    double mu = std::exp(e);
    return {mu - y * e, y - mu, std::max(1e-8, mu)};
  }
  if (fam_id == 3) {
    double e = std::max(-20., std::min(20., eta));
    double mu = std::exp(e);
    double denom = theta + mu;
    double nll = (y + theta) * std::log(denom) - y * e;
    double g = theta * (y - mu) / denom;
    // Observed curvature for log-NB2: theta * mu * (y + theta) / (theta + mu)^2
    double h = std::max(1e-8, theta * mu * (y + theta) / (denom * denom));
    return {nll, g, h};
  }
  // fam_id == 4: Gamma log link (unit dispersion): nll = y * exp(-eta) + eta
  double e = std::max(-20., std::min(20., eta));
  double r = y * std::exp(-e);
  return {r + e, r - 1., std::max(1e-8, r)};
}

}  // namespace

// ---------------------------------------------------------------------------
// 1. Exact Site-Occupancy E-step & Marginalized Log-Likelihood (OpenMP)
// ---------------------------------------------------------------------------
// [[Rcpp::export]]
Rcpp::List occ_estep_cpp(
    Rcpp::IntegerMatrix any_seen,
    Rcpp::NumericMatrix Y,
    Rcpp::IntegerVector start_v,
    Rcpp::IntegerVector end_v,
    Rcpp::NumericMatrix eta_occ,
    Rcpp::NumericMatrix eta_det,
    int ncores = 1) {
  const int U = any_seen.nrow();
  const int S = any_seen.ncol();
  const int V = Y.nrow();
  Rcpp::NumericMatrix tau(U, S);
  Rcpp::NumericMatrix ll_mat(U, S);
  Rcpp::NumericVector ll_sp(S, 0.);

  const int* p_seen = any_seen.begin();
  const double* p_Y = Y.begin();
  const int* p_st = start_v.begin();
  const int* p_en = end_v.begin();
  const double* p_eo = eta_occ.begin();
  const double* p_ed = eta_det.begin();
  double* p_tau = tau.begin();
  double* p_ll = ll_mat.begin();
  double* p_llsp = ll_sp.begin();
  const int n_thr = std::max(1, ncores);

#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(n_thr) if (n_thr > 1 && S >= 2)
#endif
  for (int j = 0; j < S; ++j) {
    const int* seen_j = p_seen + static_cast<size_t>(j) * U;
    const double* eo_j = p_eo + static_cast<size_t>(j) * U;
    const double* Y_j = p_Y + static_cast<size_t>(j) * V;
    const double* ed_j = p_ed + static_cast<size_t>(j) * V;
    double* tau_j = p_tau + static_cast<size_t>(j) * U;
    double* ll_j = p_ll + static_cast<size_t>(j) * U;

    double sum_ll = 0.;
    for (int u = 0; u < U; ++u) {
      const int v0 = p_st[u] - 1;
      const int v1 = p_en[u] - 1;
      const double a = std::max(-20., std::min(20., eo_j[u]));
      const double log_psi = -softplus_fn(-a);
      const double log_1m_psi = -softplus_fn(a);

      double l_det = 0.;
      int seen = seen_j[u];
      for (int v = v0; v <= v1; ++v) {
        const double yv = Y_j[v];
        if (!std::isfinite(yv)) continue;
        const double d = std::max(-20., std::min(20., ed_j[v]));
        l_det += yv * d - softplus_fn(d);
      }

      if (seen > 0) {
        tau_j[u] = 1.0;
        const double llu = log_psi + l_det;
        ll_j[u] = llu;
        sum_ll += llu;
      } else {
        // Exact E-step: logit(tau) = eta_occ + l_det (since y_v = 0 -> l_det = sum log(1 - p_v))
        tau_j[u] = sigmoid(a + l_det);
        const double llu = log_sum_exp2(log_psi + l_det, log_1m_psi);
        ll_j[u] = llu;
        sum_ll += llu;
      }
    }
    p_llsp[j] = sum_ll;
  }

  double total_ll = 0.;
  for (int j = 0; j < S; ++j) total_ll += p_llsp[j];

  return Rcpp::List::create(
    Rcpp::_["tau"] = tau,
    Rcpp::_["loglik_mat"] = ll_mat,
    Rcpp::_["loglik_species"] = ll_sp,
    Rcpp::_["total_loglik"] = total_ll
  );
}

// ---------------------------------------------------------------------------
// 2. Exact Joint 2x2 Marginalized-Likelihood Intercept Newton Accelerator
//    Eliminates slow EM ridge between occupancy & detection intercepts when p is low!
// ---------------------------------------------------------------------------
// [[Rcpp::export]]
Rcpp::List occ_intercept_newton_cpp(
    Rcpp::IntegerMatrix any_seen,
    Rcpp::NumericMatrix Y,
    Rcpp::IntegerVector start_v,
    Rcpp::IntegerVector end_v,
    Rcpp::NumericMatrix eta_occ0,
    Rcpp::NumericMatrix eta_det0,
    Rcpp::NumericVector b0_occ,
    Rcpp::NumericVector b0_det,
    Rcpp::NumericVector prior_mean_occ,
    Rcpp::NumericVector prior_prec_occ,
    Rcpp::NumericVector prior_mean_det,
    Rcpp::NumericVector prior_prec_det,
    int max_iter = 6,
    int ncores = 1) {
  const int U = any_seen.nrow();
  const int S = any_seen.ncol();
  const int V = Y.nrow();
  Rcpp::NumericVector d_occ(S, 0.), d_det(S, 0.);
  const int* p_seen = any_seen.begin();
  const double* p_Y = Y.begin();
  const int* p_st = start_v.begin();
  const int* p_en = end_v.begin();
  const double* p_eo = eta_occ0.begin();
  const double* p_ed = eta_det0.begin();
  const int n_thr = std::max(1, ncores);

#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(n_thr) if (n_thr > 1 && S >= 2)
#endif
  for (int j = 0; j < S; ++j) {
    const int* seen_j = p_seen + static_cast<size_t>(j) * U;
    const double* eo_j = p_eo + static_cast<size_t>(j) * U;
    const double* Y_j = p_Y + static_cast<size_t>(j) * V;
    const double* ed_j = p_ed + static_cast<size_t>(j) * V;
    const double bo0 = b0_occ[j], bd0 = b0_det[j];
    const double mo = prior_mean_occ[j], po = prior_prec_occ[j];
    const double md = prior_mean_det[j], pd = prior_prec_det[j];

    auto eval_obj = [&](double sh_o, double sh_d, double& go, double& gd,
                        double& hoo, double& hdd, double& hod, bool need_gh) -> double {
      double obj = -0.5 * po * (bo0 + sh_o - mo) * (bo0 + sh_o - mo)
                   -0.5 * pd * (bd0 + sh_d - md) * (bd0 + sh_d - md);
      go = -po * (bo0 + sh_o - mo);
      gd = -pd * (bd0 + sh_d - md);
      hoo = po; hdd = pd; hod = 0.;
      for (int u = 0; u < U; ++u) {
        const int v0 = p_st[u] - 1, v1 = p_en[u] - 1;
        const double a = std::max(-20., std::min(20., eo_j[u] + sh_o));
        const double psi = sigmoid(a);
        const double log_psi = -softplus_fn(-a);
        const double log_1m_psi = -softplus_fn(a);
        double l_det = 0., s1 = 0., s2 = 0., ysum = 0.;
        for (int v = v0; v <= v1; ++v) {
          const double yv = Y_j[v];
          if (!std::isfinite(yv)) continue;
          const double d = std::max(-20., std::min(20., ed_j[v] + sh_d));
          const double pv = sigmoid(d);
          l_det += yv * d - softplus_fn(d);
          if (need_gh) {
            ysum += yv;
            s1 += pv;
            s2 += pv * (1. - pv);
          }
        }
        if (seen_j[u] > 0) {
          obj += log_psi + l_det;
          if (need_gh) {
            go += (1. - psi);
            gd += (ysum - s1);
            hoo += psi * (1. - psi);
            hdd += s2;
          }
        } else {
          obj += log_sum_exp2(log_psi + l_det, log_1m_psi);
          if (need_gh) {
            const double t = sigmoid(a + l_det);
            const double t1t = t * (1. - t);
            go += (t - psi);
            gd -= t * s1;
            hoo += psi * (1. - psi) - t1t;
            hdd += t * s2 - t1t * s1 * s1;
            hod += t1t * s1;
          }
        }
      }
      return obj;
    };

    double sh_o = 0., sh_d = 0.;
    for (int it = 0; it < max_iter; ++it) {
      double go, gd, hoo, hdd, hod;
      double f0 = eval_obj(sh_o, sh_d, go, gd, hoo, hdd, hod, true);
      // Ensure 2x2 negative Hessian is strictly positive definite via Levenberg damping
      double damp = 1e-4;
      double h11 = std::max(hoo, 1e-6) + damp;
      double h22 = std::max(hdd, 1e-6) + damp;
      double det = h11 * h22 - hod * hod;
      while (det <= 1e-10 * h11 * h22 && damp < 1e4) {
        damp *= 10.;
        h11 = std::max(hoo, 1e-6) + damp;
        h22 = std::max(hdd, 1e-6) + damp;
        det = h11 * h22 - hod * hod;
      }
      double step_o = (h22 * go - hod * gd) / det;
      double step_d = (-hod * go + h11 * gd) / det;
      // Trust region cap per step
      double mx = std::max(std::abs(step_o), std::abs(step_d));
      if (mx > 2.0) { step_o *= 2.0 / mx; step_d *= 2.0 / mx; }
      if (mx < 1e-6) break;

      double gam = 1.0;
      bool accepted = false;
      for (int bt = 0; bt < 12; ++bt) {
        double g1, g2, hh1, hh2, hh12;
        double f1 = eval_obj(sh_o + gam * step_o, sh_d + gam * step_d, g1, g2, hh1, hh2, hh12, false);
        if (std::isfinite(f1) && f1 >= f0 - 1e-10) {
          sh_o += gam * step_o;
          sh_d += gam * step_d;
          accepted = true;
          break;
        }
        gam *= 0.5;
      }
      if (!accepted) break;
    }
    d_occ[j] = sh_o;
    d_det[j] = sh_d;
  }

  return Rcpp::List::create(Rcpp::_["delta_occ"] = d_occ, Rcpp::_["delta_det"] = d_det);
}

// ---------------------------------------------------------------------------
// 3. OpenMP Parallel Penalised Column-Wise GLM / Spline Update (P x S)
//    Solves max_{b_j} sum_i W_{ij} ll(Y_{ij}, off_{ij} + X_i b_j)
//                     - 0.5 * (b_j - m_j)^T P_j (b_j - m_j)
//    where P_j = scale_j * S_base + diag(prec_diag_j).
// ---------------------------------------------------------------------------
// [[Rcpp::export]]
Rcpp::List penalised_glm_cols_cpp(
    Rcpp::NumericMatrix Y,
    Rcpp::NumericMatrix W,
    Rcpp::NumericMatrix offset,
    Rcpp::NumericMatrix X,
    Rcpp::NumericMatrix B0,
    Rcpp::NumericMatrix prior_mean,
    Rcpp::NumericMatrix prior_prec_diag,
    Rcpp::NumericMatrix S_base,
    Rcpp::NumericVector S_scale,
    int fam_id = 1,
    double theta = 1.0,
    int steps = 3,
    int ncores = 1) {
  const int N = Y.nrow();
  const int S = Y.ncol();
  const int P = X.ncol();
  Rcpp::NumericMatrix B = Rcpp::clone(B0);
  Rcpp::NumericMatrix diag_var(P, S);

  const double* pY = Y.begin();
  const double* pW = W.begin();
  const double* pOff = offset.begin();
  const double* pX = X.begin();
  const double* pM = prior_mean.begin();
  const double* pD = prior_prec_diag.begin();
  const double* pSb = S_base.begin();
  const double* pSc = S_scale.begin();
  double* pB = B.begin();
  double* pVar = diag_var.begin();
  const bool has_S = (S_base.nrow() == P && S_base.ncol() == P);
  const bool single_W = (W.nrow() == 1 && W.ncol() == 1);
  const double W_scalar = single_W ? pW[0] : 1.0;
  const int n_thr = std::max(1, ncores);

  // Transpose X once to row-major for L1-cache-contiguous inner loops across all S species
  std::vector<double> X_row(static_cast<size_t>(N) * P);
  for (int k = 0; k < P; ++k) {
    const double* xk = pX + static_cast<size_t>(k) * N;
    for (int i = 0; i < N; ++i) X_row[static_cast<size_t>(i) * P + k] = xk[i];
  }
  const double* pXr = X_row.data();

#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(n_thr) if (n_thr > 1 && S >= 2)
#endif
  for (int j = 0; j < S; ++j) {
    const double* yj = pY + static_cast<size_t>(j) * N;
    const double* wj = single_W ? nullptr : (pW + static_cast<size_t>(j) * N);
    const double* oj = pOff + static_cast<size_t>(j) * N;
    const double* mj = pM + static_cast<size_t>(j) * P;
    const double* dj = pD + static_cast<size_t>(j) * P;
    double* bj = pB + static_cast<size_t>(j) * P;
    double* vj = pVar + static_cast<size_t>(j) * P;
    const double scj = (S_scale.size() == S) ? pSc[j] : pSc[0];

    std::vector<double> b_cur(bj, bj + P), b_try(P);
    std::vector<double> g(P), H(P * P), Hinv(P * P), step(P);

    auto eval_pen = [&](const std::vector<double>& bvec) -> double {
      double pen = 0.;
      for (int k = 0; k < P; ++k) {
        const double dk = bvec[k] - mj[k];
        pen += 0.5 * dj[k] * dk * dk;
        if (has_S && scj > 0.) {
          double s_row = 0.;
          for (int l = 0; l < P; ++l) s_row += pSb[l * P + k] * (bvec[l] - mj[l]);
          pen += 0.5 * scj * dk * s_row;
        }
      }
      return pen;
    };

    auto eval_nll = [&](const std::vector<double>& bvec) -> double {
      double obj = eval_pen(bvec);
      for (int i = 0; i < N; ++i) {
        const double wi = single_W ? W_scalar : wj[i];
        if (wi <= 0. || !std::isfinite(yj[i])) continue;
        const double* xi = pXr + static_cast<size_t>(i) * P;
        double e = oj[i];
        for (int k = 0; k < P; ++k) e += xi[k] * bvec[k];
        obj += wi * edf_eval(yj[i], e, fam_id, theta).nll;
      }
      return obj;
    };

    double f_cur = 0.;
    bool have_f = false;
    bool have_H = false;
    double last_step = 0.;
    for (int it = 0; it < steps; ++it) {
      g.assign(P, 0.);
      H.assign(P * P, 0.);
      double obj_data = 0.;
      // Add quadratic penalty gradient & Hessian
      for (int k = 0; k < P; ++k) {
        const double dk = b_cur[k] - mj[k];
        g[k] -= dj[k] * dk;
        H[k * P + k] += dj[k];
        if (has_S && scj > 0.) {
          for (int l = 0; l < P; ++l) {
            const double skl = scj * pSb[l * P + k];
            H[l * P + k] += skl;
            g[k] -= skl * (b_cur[l] - mj[l]);
          }
        }
      }
      // Single L1-contiguous pass for data NLL, score, and Fisher info
      for (int i = 0; i < N; ++i) {
        const double wi = single_W ? W_scalar : wj[i];
        if (wi <= 0. || !std::isfinite(yj[i])) continue;
        const double* xi = pXr + static_cast<size_t>(i) * P;
        double e = oj[i];
        for (int k = 0; k < P; ++k) e += xi[k] * b_cur[k];
        EdfCell c = edf_eval(yj[i], e, fam_id, theta);
        if (!have_f) obj_data += wi * c.nll;
        const double wg = wi * c.grad;
        const double wh = wi * c.hess;
        for (int k = 0; k < P; ++k) {
          const double xik = xi[k];
          if (xik == 0.) continue;
          g[k] += wg * xik;
          const double whx = wh * xik;
          for (int l = k; l < P; ++l) {
            H[k * P + l] += whx * xi[l];
          }
        }
      }
      for (int k = 0; k < P; ++k)
        for (int l = k + 1; l < P; ++l) H[l * P + k] = H[k * P + l];
      have_H = true;
      if (!have_f) { f_cur = obj_data + eval_pen(b_cur); have_f = true; }

      step = g;
      std::vector<double> H_copy = H;
      if (!chol_solve_inplace(H_copy, step, P)) break;
      double maxs = 0.;
      for (int k = 0; k < P; ++k) maxs = std::max(maxs, std::abs(step[k]));
      if (maxs > 4.0) {
        const double sc = 4.0 / maxs;
        for (int k = 0; k < P; ++k) step[k] *= sc;
      }
      last_step = maxs;
      if (maxs < 1e-7) break;

      double gam = 1.0;
      bool ok = false;
      for (int bt = 0; bt < 10; ++bt) {
        for (int k = 0; k < P; ++k) b_try[k] = b_cur[k] + gam * step[k];
        double f_try = eval_nll(b_try);
        if (std::isfinite(f_try) && f_try <= f_cur + 1e-9 * std::max(1., std::abs(f_cur))) {
          b_cur = b_try;
          f_cur = f_try;
          last_step = gam * maxs;
          ok = true;
          break;
        }
        gam *= 0.5;
      }
      if (!ok) break;
    }

    // Reuse H from last Newton step when already converged; only recompute if step was large
    if (!have_H || last_step > 0.3) {
      H.assign(P * P, 0.);
      for (int k = 0; k < P; ++k) {
        H[k * P + k] += dj[k];
        if (has_S && scj > 0.)
          for (int l = 0; l < P; ++l) H[l * P + k] += scj * pSb[l * P + k];
      }
      for (int i = 0; i < N; ++i) {
        const double wi = single_W ? W_scalar : wj[i];
        if (wi <= 0. || !std::isfinite(yj[i])) continue;
        const double* xi = pXr + static_cast<size_t>(i) * P;
        double e = oj[i];
        for (int k = 0; k < P; ++k) e += xi[k] * b_cur[k];
        const double wh = wi * edf_eval(yj[i], e, fam_id, theta).hess;
        for (int k = 0; k < P; ++k) {
          const double xik = xi[k];
          if (xik == 0.) continue;
          const double whx = wh * xik;
          for (int l = k; l < P; ++l) H[k * P + l] += whx * xi[l];
        }
      }
      for (int k = 0; k < P; ++k)
        for (int l = k + 1; l < P; ++l) H[l * P + k] = H[k * P + l];
    }
    if (chol_invert(H, Hinv, P)) {
      for (int k = 0; k < P; ++k) vj[k] = std::max(0., Hinv[k * P + k]);
    } else {
      for (int k = 0; k < P; ++k) vj[k] = 1.0 / std::max(1e-6, H[k * P + k]);
    }
    for (int k = 0; k < P; ++k) bj[k] = b_cur[k];
  }

  return Rcpp::List::create(Rcpp::_["B"] = B, Rcpp::_["diag_var"] = diag_var);
}

// ---------------------------------------------------------------------------
// 4. OpenMP Grouped Low-Rank Latent Factor Sweep: U[group[i], .] %*% t(V)
//    Works identically for site-level factors, observer-level factors (over
//    100k+ visits without expanding U!), and ordinary row-level factors!
// ---------------------------------------------------------------------------
// [[Rcpp::export]]
Rcpp::List grouped_factor_sweep_cpp(
    Rcpp::NumericMatrix Y,
    Rcpp::NumericMatrix W,
    Rcpp::NumericMatrix eta0,
    Rcpp::NumericMatrix U0,
    Rcpp::NumericMatrix V0,
    Rcpp::IntegerVector group_idx,
    int fam_id = 1,
    double theta = 1.0,
    double pen_U = 1e-2,
    double pen_V = 1e-2,
    int cycles = 2,
    int ncores = 1) {
  const int N = Y.nrow();
  const int S = Y.ncol();
  const int G = U0.nrow();
  const int K = U0.ncol();
  if (K == 0) {
    return Rcpp::List::create(Rcpp::_["U"] = U0, Rcpp::_["V"] = V0, Rcpp::_["eta"] = eta0);
  }
  Rcpp::NumericMatrix U = Rcpp::clone(U0);
  Rcpp::NumericMatrix V = Rcpp::clone(V0);
  Rcpp::NumericMatrix eta = Rcpp::clone(eta0);

  const double* pY = Y.begin();
  const double* pW = W.begin();
  const int* pGrp = group_idx.begin();
  double* pU = U.begin();
  double* pV = V.begin();
  double* pEta = eta.begin();
  const bool single_W = (W.nrow() == 1 && W.ncol() == 1);
  const double W_scalar = single_W ? pW[0] : 1.0;
  const int n_thr = std::max(1, ncores);

  // Build CSR group -> row index buckets once in O(N) so U updates are 100% cache-local & parallel!
  std::vector<int> g_cnt(G, 0), g_ptr(G + 1, 0), g_rows(N);
  for (int i = 0; i < N; ++i) {
    int g = pGrp[i] - 1;
    if (g >= 0 && g < G) ++g_cnt[g];
  }
  for (int g = 0; g < G; ++g) g_ptr[g + 1] = g_ptr[g] + g_cnt[g];
  std::vector<int> cur_pos = g_ptr;
  for (int i = 0; i < N; ++i) {
    int g = pGrp[i] - 1;
    if (g >= 0 && g < G) g_rows[cur_pos[g]++] = i;
  }

  for (int cy = 0; cy < cycles; ++cy) {
    for (int d = 0; d < K; ++d) {
      double* ud = pU + static_cast<size_t>(d) * G;
      double* vd = pV + static_cast<size_t>(d) * S;

      // (A) Update U[, d] in parallel across groups g = 0..G-1
#ifdef _OPENMP
      #pragma omp parallel for schedule(dynamic, 16) num_threads(n_thr) if (n_thr > 1 && G >= 16)
#endif
      for (int g = 0; g < G; ++g) {
        const int r0 = g_ptr[g], r1 = g_ptr[g + 1];
        if (r0 == r1) { ud[g] = 0.; continue; }
        const double old_u = ud[g];
        double grad = -pen_U * old_u, hess = pen_U, max_v = 0.;
        for (int j = 0; j < S; ++j) {
          const double vj = vd[j];
          if (vj == 0.) continue;
          max_v = std::max(max_v, std::abs(vj));
          const double* yj = pY + static_cast<size_t>(j) * N;
          const double* wj = single_W ? nullptr : (pW + static_cast<size_t>(j) * N);
          const double* ej = pEta + static_cast<size_t>(j) * N;
          for (int p = r0; p < r1; ++p) {
            const int i = g_rows[p];
            const double wi = single_W ? W_scalar : wj[i];
            if (wi <= 0. || !std::isfinite(yj[i])) continue;
            EdfCell c = edf_eval(yj[i], ej[i], fam_id, theta);
            grad += wi * vj * c.grad;
            hess += wi * vj * vj * c.hess;
          }
        }
        if (!(hess > 1e-12) || !std::isfinite(grad)) continue;
        double delta = grad / hess;
        if (std::abs(delta) > 3.0) delta = (delta > 0. ? 3.0 : -3.0);
        // Self-bounded 1-step certified descent for logit/log-Poisson/NB2/Gamma when r <= 1.75
        const bool fast_cert = (fam_id >= 0 && fam_id <= 4 && (max_v * std::abs(delta) <= 1.75));
        if (!fast_cert) {
          auto obj_u = [&](double del) -> double {
            double o = 0.5 * pen_U * (old_u + del) * (old_u + del);
            for (int j = 0; j < S; ++j) {
              const double vj = vd[j];
              if (vj == 0.) continue;
              const double* yj = pY + static_cast<size_t>(j) * N;
              const double* wj = single_W ? nullptr : (pW + static_cast<size_t>(j) * N);
              const double* ej = pEta + static_cast<size_t>(j) * N;
              for (int p = r0; p < r1; ++p) {
                const int i = g_rows[p];
                const double wi = single_W ? W_scalar : wj[i];
                if (wi <= 0. || !std::isfinite(yj[i])) continue;
                o += wi * edf_eval(yj[i], ej[i] + del * vj, fam_id, theta).nll;
              }
            }
            return o;
          };
          double f0 = obj_u(0.);
          for (int bt = 0; bt < 10; ++bt) {
            double f1 = obj_u(delta);
            if (std::isfinite(f1) && f1 <= f0 + 1e-10) break;
            delta *= 0.5;
          }
        }
        if (delta != 0.) {
          ud[g] = old_u + delta;
          for (int j = 0; j < S; ++j) {
            const double shift = delta * vd[j];
            if (shift == 0.) continue;
            double* ej = pEta + static_cast<size_t>(j) * N;
            for (int p = r0; p < r1; ++p) ej[g_rows[p]] += shift;
          }
        }
      }

      // (B) Update V[, d] in parallel across species j = 0..S-1
      double max_u = 0.;
      for (int g = 0; g < G; ++g) max_u = std::max(max_u, std::abs(ud[g]));
      if (max_u < 1e-12) continue;

#ifdef _OPENMP
      #pragma omp parallel for schedule(static) num_threads(n_thr) if (n_thr > 1 && S >= 2)
#endif
      for (int j = 0; j < S; ++j) {
        const double* yj = pY + static_cast<size_t>(j) * N;
        const double* wj = single_W ? nullptr : (pW + static_cast<size_t>(j) * N);
        double* ej = pEta + static_cast<size_t>(j) * N;
        const double old_v = vd[j];
        double grad = -pen_V * old_v, hess = pen_V;
        for (int i = 0; i < N; ++i) {
          const double wi = single_W ? W_scalar : wj[i];
          if (wi <= 0. || !std::isfinite(yj[i])) continue;
          const double ui = ud[pGrp[i] - 1];
          if (ui == 0.) continue;
          EdfCell c = edf_eval(yj[i], ej[i], fam_id, theta);
          grad += wi * ui * c.grad;
          hess += wi * ui * ui * c.hess;
        }
        if (!(hess > 1e-12) || !std::isfinite(grad)) continue;
        double delta = grad / hess;
        if (std::abs(delta) > 3.0) delta = (delta > 0. ? 3.0 : -3.0);
        const bool fast_cert = (fam_id >= 0 && fam_id <= 4 && (max_u * std::abs(delta) <= 1.75));
        if (!fast_cert) {
          auto obj_v = [&](double del) -> double {
            double o = 0.5 * pen_V * (old_v + del) * (old_v + del);
            for (int i = 0; i < N; ++i) {
              const double wi = single_W ? W_scalar : wj[i];
              if (wi <= 0. || !std::isfinite(yj[i])) continue;
              const double ui = ud[pGrp[i] - 1];
              o += wi * edf_eval(yj[i], ej[i] + del * ui, fam_id, theta).nll;
            }
            return o;
          };
          double f0 = obj_v(0.);
          for (int bt = 0; bt < 10; ++bt) {
            double f1 = obj_v(delta);
            if (std::isfinite(f1) && f1 <= f0 + 1e-10) break;
            delta *= 0.5;
          }
        }
        if (delta != 0.) {
          vd[j] = old_v + delta;
          for (int i = 0; i < N; ++i) ej[i] += delta * ud[pGrp[i] - 1];
        }
      }
    }
  }

  return Rcpp::List::create(Rcpp::_["U"] = U, Rcpp::_["V"] = V, Rcpp::_["eta"] = eta);
}

// ---------------------------------------------------------------------------
// 5. OpenMP Smooth Basis-Projected Latent Factor Sweep: (B %*% A) %*% t(V)
//    Used for B-spline projected spatial & spatiotemporal GP latent factors!
// ---------------------------------------------------------------------------
// [[Rcpp::export]]
Rcpp::List basis_factor_sweep_cpp(
    Rcpp::NumericMatrix Y,
    Rcpp::NumericMatrix W,
    Rcpp::NumericMatrix eta0,
    Rcpp::NumericMatrix B_basis,
    Rcpp::NumericMatrix A0,
    Rcpp::NumericMatrix V0,
    Rcpp::NumericMatrix S_pen,
    Rcpp::NumericVector lam_A,
    double pen_V = 1e-2,
    int fam_id = 1,
    double theta = 1.0,
    int cycles = 2,
    int ncores = 1) {
  const int N = Y.nrow();
  const int S = Y.ncol();
  const int M = B_basis.ncol();
  const int K = A0.ncol();
  if (K == 0) {
    return Rcpp::List::create(Rcpp::_["A"] = A0, Rcpp::_["V"] = V0, Rcpp::_["eta"] = eta0);
  }
  Rcpp::NumericMatrix A = Rcpp::clone(A0);
  Rcpp::NumericMatrix V = Rcpp::clone(V0);
  Rcpp::NumericMatrix eta = Rcpp::clone(eta0);
  const double* pY = Y.begin();
  const double* pW = W.begin();
  const double* pB = B_basis.begin();
  const double* pSp = S_pen.begin();
  double* pA = A.begin();
  double* pV = V.begin();
  double* pEta = eta.begin();
  const bool single_W = (W.nrow() == 1 && W.ncol() == 1);
  const double W_scalar = single_W ? pW[0] : 1.0;
  const int n_thr = std::max(1, ncores);

  // Precompute sparse nonzero basis entries per row i for O(N * nnz_row) updates
  std::vector<int> b_ptr(N + 1, 0);
  std::vector<int> b_col;
  std::vector<double> b_val;
  b_col.reserve(static_cast<size_t>(N) * std::min(M, 16));
  b_val.reserve(static_cast<size_t>(N) * std::min(M, 16));
  for (int i = 0; i < N; ++i) {
    for (int m = 0; m < M; ++m) {
      double bv = pB[m * N + i];
      if (std::abs(bv) > 1e-12) {
        b_col.push_back(m);
        b_val.push_back(bv);
      }
    }
    b_ptr[i + 1] = static_cast<int>(b_col.size());
  }

  std::vector<double> u_cur(N), u_del(N), g_row(N), h_row(N);
  std::vector<double> gA(M), HA(M * M), stepA(M), a_try(M);

  for (int cy = 0; cy < cycles; ++cy) {
    for (int d = 0; d < K; ++d) {
      double* ad = pA + static_cast<size_t>(d) * M;
      double* vd = pV + static_cast<size_t>(d) * S;
      const double lam = (lam_A.size() == K) ? lam_A[d] : lam_A[0];

      // Current spatial/spatiotemporal score u_cur = B %*% ad
      for (int i = 0; i < N; ++i) {
        double s = 0.;
        for (int p = b_ptr[i]; p < b_ptr[i + 1]; ++p) s += b_val[p] * ad[b_col[p]];
        u_cur[i] = s;
      }

      // (A) Update basis coefficients ad (length M) via OpenMP-parallel penalised Newton step
      g_row.assign(N, 0.);
      h_row.assign(N, 0.);
      if (n_thr > 1 && S >= 2) {
        std::vector<double> g_buf(static_cast<size_t>(n_thr) * N, 0.);
        std::vector<double> h_buf(static_cast<size_t>(n_thr) * N, 0.);
#ifdef _OPENMP
        #pragma omp parallel num_threads(n_thr)
#endif
        {
          int tid = 0;
#ifdef _OPENMP
          tid = omp_get_thread_num();
#endif
          double* gl = g_buf.data() + static_cast<size_t>(tid) * N;
          double* hl = h_buf.data() + static_cast<size_t>(tid) * N;
#ifdef _OPENMP
          #pragma omp for schedule(static)
#endif
          for (int j = 0; j < S; ++j) {
            const double vj = vd[j];
            if (vj == 0.) continue;
            const double* yj = pY + static_cast<size_t>(j) * N;
            const double* wj = single_W ? nullptr : (pW + static_cast<size_t>(j) * N);
            const double* ej = pEta + static_cast<size_t>(j) * N;
            for (int i = 0; i < N; ++i) {
              const double wi = single_W ? W_scalar : wj[i];
              if (wi <= 0. || !std::isfinite(yj[i])) continue;
              EdfCell c = edf_eval(yj[i], ej[i], fam_id, theta);
              gl[i] += wi * vj * c.grad;
              hl[i] += wi * vj * vj * c.hess;
            }
          }
        }
        // Deterministic thread-order reduction
        for (int t = 0; t < n_thr; ++t) {
          const double* gl = g_buf.data() + static_cast<size_t>(t) * N;
          const double* hl = h_buf.data() + static_cast<size_t>(t) * N;
          for (int i = 0; i < N; ++i) { g_row[i] += gl[i]; h_row[i] += hl[i]; }
        }
      } else {
        for (int j = 0; j < S; ++j) {
          const double vj = vd[j];
          if (vj == 0.) continue;
          const double* yj = pY + static_cast<size_t>(j) * N;
          const double* wj = single_W ? nullptr : (pW + static_cast<size_t>(j) * N);
          const double* ej = pEta + static_cast<size_t>(j) * N;
          for (int i = 0; i < N; ++i) {
            const double wi = single_W ? W_scalar : wj[i];
            if (wi <= 0. || !std::isfinite(yj[i])) continue;
            EdfCell c = edf_eval(yj[i], ej[i], fam_id, theta);
            g_row[i] += wi * vj * c.grad;
            h_row[i] += wi * vj * vj * c.hess;
          }
        }
      }
      gA.assign(M, 0.);
      HA.assign(M * M, 0.);
      for (int m = 0; m < M; ++m) {
        for (int l = 0; l < M; ++l) {
          const double sml = lam * pSp[l * M + m];
          HA[l * M + m] += sml;
          gA[m] -= sml * ad[l];
        }
        HA[m * M + m] += 1e-5;
      }
      for (int i = 0; i < N; ++i) {
        const double gi = g_row[i], hi = h_row[i];
        const int p0 = b_ptr[i], p1 = b_ptr[i + 1];
        for (int p = p0; p < p1; ++p) {
          const int m1 = b_col[p];
          const double v1 = b_val[p];
          gA[m1] += gi * v1;
          const double hv1 = hi * v1;
          for (int q = p; q < p1; ++q) {
            HA[m1 * M + b_col[q]] += hv1 * b_val[q];
          }
        }
      }
      for (int m = 0; m < M; ++m)
        for (int l = m + 1; l < M; ++l) HA[l * M + m] = HA[m * M + l];

      stepA = gA;
      std::vector<double> HA_cp = HA;
      if (chol_solve_inplace(HA_cp, stepA, M)) {
        double maxs = 0.;
        for (int m = 0; m < M; ++m) maxs = std::max(maxs, std::abs(stepA[m]));
        if (maxs > 3.0) {
          const double sc = 3.0 / maxs;
          for (int m = 0; m < M; ++m) stepA[m] *= sc;
        }
        for (int i = 0; i < N; ++i) {
          double s = 0.;
          for (int p = b_ptr[i]; p < b_ptr[i + 1]; ++p) s += b_val[p] * stepA[b_col[p]];
          u_del[i] = s;
        }
        auto obj_a = [&](double gam) -> double {
          double o = 0.;
          for (int m = 0; m < M; ++m) a_try[m] = ad[m] + gam * stepA[m];
          for (int m = 0; m < M; ++m) {
            double sr = 0.;
            for (int l = 0; l < M; ++l) sr += pSp[l * M + m] * a_try[l];
            o += 0.5 * lam * a_try[m] * sr;
          }
          std::vector<double> o_sp(S, 0.);
#ifdef _OPENMP
          #pragma omp parallel for schedule(static) num_threads(n_thr) if (n_thr > 1 && S >= 2)
#endif
          for (int j = 0; j < S; ++j) {
            const double vj = vd[j];
            if (vj == 0.) continue;
            const double* yj = pY + static_cast<size_t>(j) * N;
            const double* wj = single_W ? nullptr : (pW + static_cast<size_t>(j) * N);
            const double* ej = pEta + static_cast<size_t>(j) * N;
            double oj = 0.;
            for (int i = 0; i < N; ++i) {
              const double wi = single_W ? W_scalar : wj[i];
              if (wi <= 0. || !std::isfinite(yj[i])) continue;
              oj += wi * edf_eval(yj[i], ej[i] + gam * u_del[i] * vj, fam_id, theta).nll;
            }
            o_sp[j] = oj;
          }
          for (int j = 0; j < S; ++j) o += o_sp[j];
          return o;
        };
        double f0 = obj_a(0.), gam = 1.0;
        bool ok = false;
        for (int bt = 0; bt < 8; ++bt) {
          double f1 = obj_a(gam);
          if (std::isfinite(f1) && f1 <= f0 + 1e-9 * std::max(1., std::abs(f0))) { ok = true; break; }
          gam *= 0.5;
        }
        if (ok && gam > 0.) {
          for (int m = 0; m < M; ++m) ad[m] += gam * stepA[m];
          for (int i = 0; i < N; ++i) u_cur[i] += gam * u_del[i];
#ifdef _OPENMP
          #pragma omp parallel for schedule(static) num_threads(n_thr) if (n_thr > 1 && S >= 2)
#endif
          for (int j = 0; j < S; ++j) {
            const double vj = vd[j];
            if (vj == 0.) continue;
            double* ej = pEta + static_cast<size_t>(j) * N;
            for (int i = 0; i < N; ++i) ej[i] += gam * u_del[i] * vj;
          }
        }
      }

      // (B) Update species loadings vd in parallel across j = 0..S-1
      double max_u = 0.;
      for (int i = 0; i < N; ++i) max_u = std::max(max_u, std::abs(u_cur[i]));
      if (max_u < 1e-12) continue;

#ifdef _OPENMP
      #pragma omp parallel for schedule(static) num_threads(n_thr) if (n_thr > 1 && S >= 2)
#endif
      for (int j = 0; j < S; ++j) {
        const double* yj = pY + static_cast<size_t>(j) * N;
        const double* wj = single_W ? nullptr : (pW + static_cast<size_t>(j) * N);
        double* ej = pEta + static_cast<size_t>(j) * N;
        const double old_v = vd[j];
        double grad = -pen_V * old_v, hess = pen_V;
        for (int i = 0; i < N; ++i) {
          const double wi = single_W ? W_scalar : wj[i];
          if (wi <= 0. || !std::isfinite(yj[i])) continue;
          const double ui = u_cur[i];
          if (ui == 0.) continue;
          EdfCell c = edf_eval(yj[i], ej[i], fam_id, theta);
          grad += wi * ui * c.grad;
          hess += wi * ui * ui * c.hess;
        }
        if (!(hess > 1e-12) || !std::isfinite(grad)) continue;
        double delta = grad / hess;
        if (std::abs(delta) > 3.0) delta = (delta > 0. ? 3.0 : -3.0);
        const bool fast_cert = (fam_id >= 0 && fam_id <= 4 && (max_u * std::abs(delta) <= 1.75));
        if (!fast_cert) {
          auto obj_v = [&](double del) -> double {
            double o = 0.5 * pen_V * (old_v + del) * (old_v + del);
            for (int i = 0; i < N; ++i) {
              const double wi = single_W ? W_scalar : wj[i];
              if (wi <= 0. || !std::isfinite(yj[i])) continue;
              o += wi * edf_eval(yj[i], ej[i] + del * u_cur[i], fam_id, theta).nll;
            }
            return o;
          };
          double f0 = obj_v(0.);
          for (int bt = 0; bt < 10; ++bt) {
            double f1 = obj_v(delta);
            if (std::isfinite(f1) && f1 <= f0 + 1e-10) break;
            delta *= 0.5;
          }
        }
        if (delta != 0.) {
          vd[j] = old_v + delta;
          for (int i = 0; i < N; ++i) ej[i] += delta * u_cur[i];
        }
      }
    }
  }

  return Rcpp::List::create(Rcpp::_["A"] = A, Rcpp::_["V"] = V, Rcpp::_["eta"] = eta);
}

// ---------------------------------------------------------------------------
// 6. Exact Marginalized-Likelihood Observed Information (Louis Missing-Info)
//    + Site-Clustered Huber-White Sandwich Covariance for Frequentist 95% CIs!
//    Jointly profiles (beta_occ[1..P_o], beta_det[1..P_d]) per species on the
//    EXACT marginalized occupancy log-likelihood!
// ---------------------------------------------------------------------------
// [[Rcpp::export]]
Rcpp::List occ_sandwich_cov_cpp(
    Rcpp::IntegerMatrix any_seen,
    Rcpp::NumericMatrix Y,
    Rcpp::IntegerVector start_v,
    Rcpp::IntegerVector end_v,
    Rcpp::IntegerVector site_idx,
    int N_sites,
    Rcpp::NumericMatrix X_occ,
    Rcpp::NumericMatrix X_det,
    Rcpp::NumericMatrix eta_occ,
    Rcpp::NumericMatrix eta_det,
    Rcpp::NumericMatrix prec_occ,
    Rcpp::NumericMatrix prec_det,
    int ncores = 1) {
  const int U = any_seen.nrow();
  const int S = any_seen.ncol();
  const int V = Y.nrow();
  const int Po = X_occ.ncol();
  const int Pd = X_det.ncol();
  const int Pt = Po + Pd;

  Rcpp::NumericMatrix se_obs_occ(Po, S), se_sand_occ(Po, S);
  Rcpp::NumericMatrix se_obs_det(Pd, S), se_sand_det(Pd, S);
  Rcpp::NumericVector cov_occ_all(Po * Po * S, 0.);
  Rcpp::NumericVector cov_sand_occ_all(Po * Po * S, 0.);
  double* p_seoo = se_obs_occ.begin();
  double* p_seso = se_sand_occ.begin();
  double* p_seod = se_obs_det.begin();
  double* p_sesd = se_sand_det.begin();
  double* p_covo = cov_occ_all.begin();
  double* p_covso = cov_sand_occ_all.begin();

  const int* p_seen = any_seen.begin();
  const double* p_Y = Y.begin();
  const int* p_st = start_v.begin();
  const int* p_en = end_v.begin();
  const int* p_site = site_idx.begin();
  const double* pXo = X_occ.begin();
  const double* pXd = X_det.begin();
  const double* pEo = eta_occ.begin();
  const double* pEd = eta_det.begin();
  const double* pPo = prec_occ.begin();
  const double* pPd = prec_det.begin();
  const int n_thr = std::max(1, ncores);

#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(n_thr) if (n_thr > 1 && S >= 2)
#endif
  for (int j = 0; j < S; ++j) {
    const int* seen_j = p_seen + static_cast<size_t>(j) * U;
    const double* eo_j = pEo + static_cast<size_t>(j) * U;
    const double* Y_j = p_Y + static_cast<size_t>(j) * V;
    const double* ed_j = pEd + static_cast<size_t>(j) * V;
    const double* poj = pPo + static_cast<size_t>(j) * Po;
    const double* pdj = pPd + static_cast<size_t>(j) * Pd;

    std::vector<double> H(Pt * Pt, 0.), Hinv(Pt * Pt, 0.);
    std::vector<double> g_site(static_cast<size_t>(N_sites) * Pt, 0.);
    std::vector<double> s1_vec(Pd), g_u(Pt);

    for (int k = 0; k < Po; ++k) H[k * Pt + k] += poj[k];
    for (int k = 0; k < Pd; ++k) H[(Po + k) * Pt + (Po + k)] += pdj[k];

    for (int u = 0; u < U; ++u) {
      const int s_id = p_site[u] - 1;
      const int v0 = p_st[u] - 1, v1 = p_en[u] - 1;
      const double a = std::max(-20., std::min(20., eo_j[u]));
      const double psi = sigmoid(a);
      const double w_psi = psi * (1. - psi);

      double l_det = 0.;
      s1_vec.assign(Pd, 0.);
      std::vector<double> sd_grad(Pd, 0.);
      for (int v = v0; v <= v1; ++v) {
        const double yv = Y_j[v];
        if (!std::isfinite(yv)) continue;
        const double d = std::max(-20., std::min(20., ed_j[v]));
        const double pv = sigmoid(d);
        l_det += yv * d - softplus_fn(d);
        for (int k = 0; k < Pd; ++k) {
          const double xdk = pXd[k * V + v];
          s1_vec[k] += pv * xdk;
          sd_grad[k] += (yv - pv) * xdk;
        }
      }

      if (seen_j[u] > 0) {
        // Confirmed present (z = 1): exact complete-data score & Fisher info
        const double go_s = 1. - psi;
        for (int k = 0; k < Po; ++k) {
          const double xk = pXo[k * U + u];
          g_site[static_cast<size_t>(s_id) * Pt + k] += go_s * xk;
          for (int l = k; l < Po; ++l) H[k * Pt + l] += w_psi * xk * pXo[l * U + u];
        }
        for (int k = 0; k < Pd; ++k) g_site[static_cast<size_t>(s_id) * Pt + Po + k] += sd_grad[k];
        for (int v = v0; v <= v1; ++v) {
          const double yv = Y_j[v];
          if (!std::isfinite(yv)) continue;
          const double pv = sigmoid(std::max(-20., std::min(20., ed_j[v])));
          const double wv = pv * (1. - pv);
          for (int k = 0; k < Pd; ++k) {
            const double xk = pXd[k * V + v];
            for (int l = k; l < Pd; ++l) H[(Po + k) * Pt + (Po + l)] += wv * xk * pXd[l * V + v];
          }
        }
      } else {
        // Unseen (A_{u,j} = 0): exact marginalized score & Louis missing-information Hessian!
        const double t = sigmoid(a + l_det);
        const double t1t = t * (1. - t);
        const double go_s = t - psi;
        const double hoo_w = w_psi - t1t;
        for (int k = 0; k < Po; ++k) {
          const double xk = pXo[k * U + u];
          g_site[static_cast<size_t>(s_id) * Pt + k] += go_s * xk;
          for (int l = k; l < Po; ++l) H[k * Pt + l] += hoo_w * xk * pXo[l * U + u];
          for (int l = 0; l < Pd; ++l) H[k * Pt + (Po + l)] += t1t * xk * s1_vec[l];
        }
        for (int k = 0; k < Pd; ++k) {
          g_site[static_cast<size_t>(s_id) * Pt + Po + k] -= t * s1_vec[k];
          for (int l = k; l < Pd; ++l) H[(Po + k) * Pt + (Po + l)] -= t1t * s1_vec[k] * s1_vec[l];
        }
        for (int v = v0; v <= v1; ++v) {
          const double yv = Y_j[v];
          if (!std::isfinite(yv)) continue;
          const double pv = sigmoid(std::max(-20., std::min(20., ed_j[v])));
          const double wv = t * pv * (1. - pv);
          for (int k = 0; k < Pd; ++k) {
            const double xk = pXd[k * V + v];
            for (int l = k; l < Pd; ++l) H[(Po + k) * Pt + (Po + l)] += wv * xk * pXd[l * V + v];
          }
        }
      }
    }
    // Symmetrise H
    for (int k = 0; k < Pt; ++k)
      for (int l = k + 1; l < Pt; ++l) H[l * Pt + k] = H[k * Pt + l];

    // Site-clustered Huber-White meat matrix M = sum_s g_s g_s^T
    std::vector<double> M(Pt * Pt, 0.);
    int n_active_sites = 0;
    for (int s = 0; s < N_sites; ++s) {
      const double* gs = &g_site[static_cast<size_t>(s) * Pt];
      double norm2 = 0.;
      for (int k = 0; k < Pt; ++k) norm2 += gs[k] * gs[k];
      if (norm2 == 0.) continue;
      ++n_active_sites;
      for (int k = 0; k < Pt; ++k)
        for (int l = k; l < Pt; ++l) M[k * Pt + l] += gs[k] * gs[l];
    }
    const double df_corr = (n_active_sites > 1) ? (static_cast<double>(n_active_sites) / (n_active_sites - 1.)) : 1.0;
    for (int k = 0; k < Pt; ++k)
      for (int l = k; l < Pt; ++l) {
        M[k * Pt + l] *= df_corr;
        M[l * Pt + k] = M[k * Pt + l];
      }

    // Invert H (observed info + prior prec); fallback to diagonal if singular
    bool ok_inv = chol_invert(H, Hinv, Pt);
    if (!ok_inv) {
      Hinv.assign(Pt * Pt, 0.);
      for (int k = 0; k < Pt; ++k) Hinv[k * Pt + k] = 1.0 / std::max(1e-4, H[k * Pt + k]);
    }
    // Sandwich V_sand = Hinv * M * Hinv
    std::vector<double> HM(Pt * Pt, 0.), Vsand(Pt * Pt, 0.);
    for (int i = 0; i < Pt; ++i)
      for (int k = 0; k < Pt; ++k) {
        double hik = Hinv[k * Pt + i];
        if (hik == 0.) continue;
        for (int l = 0; l < Pt; ++l) HM[l * Pt + i] += hik * M[l * Pt + k];
      }
    for (int i = 0; i < Pt; ++i)
      for (int k = 0; k < Pt; ++k) {
        double hmik = HM[k * Pt + i];
        if (hmik == 0.) continue;
        for (int l = 0; l < Pt; ++l) Vsand[l * Pt + i] += hmik * Hinv[l * Pt + k];
      }

    for (int k = 0; k < Po; ++k) {
      p_seoo[static_cast<size_t>(j) * Po + k] = std::sqrt(std::max(0., Hinv[k * Pt + k]));
      p_seso[static_cast<size_t>(j) * Po + k] = std::sqrt(std::max(0., Vsand[k * Pt + k]));
      for (int l = 0; l < Po; ++l) {
        p_covo[static_cast<size_t>(j) * Po * Po + l * Po + k] = Hinv[l * Pt + k];
        p_covso[static_cast<size_t>(j) * Po * Po + l * Po + k] = Vsand[l * Pt + k];
      }
    }
    for (int k = 0; k < Pd; ++k) {
      p_seod[static_cast<size_t>(j) * Pd + k] = std::sqrt(std::max(0., Hinv[(Po + k) * Pt + (Po + k)]));
      p_sesd[static_cast<size_t>(j) * Pd + k] = std::sqrt(std::max(0., Vsand[(Po + k) * Pt + (Po + k)]));
    }
  }

  return Rcpp::List::create(
    Rcpp::_["se_obs_occ"] = se_obs_occ,
    Rcpp::_["se_sand_occ"] = se_sand_occ,
    Rcpp::_["se_obs_det"] = se_obs_det,
    Rcpp::_["se_sand_det"] = se_sand_det,
    Rcpp::_["cov_occ"] = cov_occ_all,
    Rcpp::_["cov_sand_occ"] = cov_sand_occ_all
  );
}

// ---------------------------------------------------------------------------
// 7. Standard JSDM Observed-Information + Cluster-Robust Huber-White Sandwich
// ---------------------------------------------------------------------------
// [[Rcpp::export]]
Rcpp::List glm_sandwich_cov_cpp(
    Rcpp::NumericMatrix Y,
    Rcpp::NumericMatrix W,
    Rcpp::NumericMatrix X,
    Rcpp::NumericMatrix eta,
    Rcpp::IntegerVector cluster_idx,
    int N_clusters,
    Rcpp::NumericMatrix prec_diag,
    int fam_id = 1,
    double theta = 1.0,
    int ncores = 1) {
  const int N = Y.nrow();
  const int S = Y.ncol();
  const int P = X.ncol();
  Rcpp::NumericMatrix se_obs(P, S), se_sand(P, S);
  Rcpp::NumericVector cov_obs(P * P * S, 0.), cov_sand(P * P * S, 0.);
  const double* pY = Y.begin();
  const double* pW = W.begin();
  const double* pX = X.begin();
  const double* pEta = eta.begin();
  const int* pCl = cluster_idx.begin();
  const double* pPr = prec_diag.begin();
  double* p_seo = se_obs.begin();
  double* p_ses = se_sand.begin();
  double* p_co = cov_obs.begin();
  double* p_cs = cov_sand.begin();
  const bool single_W = (W.nrow() == 1 && W.ncol() == 1);
  const double W_scalar = single_W ? pW[0] : 1.0;
  const int n_thr = std::max(1, ncores);

#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(n_thr) if (n_thr > 1 && S >= 2)
#endif
  for (int j = 0; j < S; ++j) {
    const double* yj = pY + static_cast<size_t>(j) * N;
    const double* wj = single_W ? nullptr : (pW + static_cast<size_t>(j) * N);
    const double* ej = pEta + static_cast<size_t>(j) * N;
    const double* pj = pPr + static_cast<size_t>(j) * P;

    std::vector<double> H(P * P, 0.), Hinv(P * P, 0.);
    std::vector<double> g_cl(static_cast<size_t>(N_clusters) * P, 0.);
    for (int k = 0; k < P; ++k) H[k * P + k] += pj[k];

    for (int i = 0; i < N; ++i) {
      const double wi = single_W ? W_scalar : wj[i];
      if (wi <= 0. || !std::isfinite(yj[i])) continue;
      EdfCell c = edf_eval(yj[i], ej[i], fam_id, theta);
      const double wg = wi * c.grad, wh = wi * c.hess;
      const int cid = pCl[i] - 1;
      for (int k = 0; k < P; ++k) {
        const double xk = pX[k * N + i];
        if (xk == 0.) continue;
        g_cl[static_cast<size_t>(cid) * P + k] += wg * xk;
        for (int l = k; l < P; ++l) H[k * P + l] += wh * xk * pX[l * N + i];
      }
    }
    for (int k = 0; k < P; ++k)
      for (int l = k + 1; l < P; ++l) H[l * P + k] = H[k * P + l];

    std::vector<double> M(P * P, 0.);
    int n_act = 0;
    for (int c = 0; c < N_clusters; ++c) {
      const double* gc = &g_cl[static_cast<size_t>(c) * P];
      double n2 = 0.;
      for (int k = 0; k < P; ++k) n2 += gc[k] * gc[k];
      if (n2 == 0.) continue;
      ++n_act;
      for (int k = 0; k < P; ++k)
        for (int l = k; l < P; ++l) M[k * P + l] += gc[k] * gc[l];
    }
    const double dfc = (n_act > 1) ? (static_cast<double>(n_act) / (n_act - 1.)) : 1.0;
    for (int k = 0; k < P; ++k)
      for (int l = k; l < P; ++l) { M[k * P + l] *= dfc; M[l * P + k] = M[k * P + l]; }

    if (!chol_invert(H, Hinv, P)) {
      Hinv.assign(P * P, 0.);
      for (int k = 0; k < P; ++k) Hinv[k * P + k] = 1.0 / std::max(1e-4, H[k * P + k]);
    }
    std::vector<double> HM(P * P, 0.), Vsand(P * P, 0.);
    for (int i = 0; i < P; ++i)
      for (int k = 0; k < P; ++k) {
        double hik = Hinv[k * P + i];
        if (hik == 0.) continue;
        for (int l = 0; l < P; ++l) HM[l * P + i] += hik * M[l * P + k];
      }
    for (int i = 0; i < P; ++i)
      for (int k = 0; k < P; ++k) {
        double hmik = HM[k * P + i];
        if (hmik == 0.) continue;
        for (int l = 0; l < P; ++l) Vsand[l * P + i] += hmik * Hinv[l * P + k];
      }

    for (int k = 0; k < P; ++k) {
      p_seo[static_cast<size_t>(j) * P + k] = std::sqrt(std::max(0., Hinv[k * P + k]));
      p_ses[static_cast<size_t>(j) * P + k] = std::sqrt(std::max(0., Vsand[k * P + k]));
      for (int l = 0; l < P; ++l) {
        p_co[static_cast<size_t>(j) * P * P + l * P + k] = Hinv[l * P + k];
        p_cs[static_cast<size_t>(j) * P * P + l * P + k] = Vsand[l * P + k];
      }
    }
  }

  return Rcpp::List::create(
    Rcpp::_["se_obs"] = se_obs,
    Rcpp::_["se_sand"] = se_sand,
    Rcpp::_["cov_obs"] = cov_obs,
    Rcpp::_["cov_sand"] = cov_sand
  );
}
