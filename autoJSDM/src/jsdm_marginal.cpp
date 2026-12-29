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

inline double sigm(double x) {
  if (x >= 0.) {
    double e = std::exp(-x);
    return 1. / (1. + e);
  }
  double e = std::exp(x);
  return e / (1. + e);
}

inline double softplus_m(double x) {
  if (x > 35.) return x;
  if (x < -35.) return std::exp(x);
  return std::log1p(std::exp(x));
}

inline double lse2(double a, double b) {
  double m = std::max(a, b);
  if (!std::isfinite(m)) return m;
  return m + std::log(std::exp(a - m) + std::exp(b - m));
}

// Exact 9-point standard-normal Gauss-Hermite quadrature nodes & log-weights
static constexpr int GH_N = 9;
static constexpr double GH_X[GH_N] = {
  -4.5127458633997804, -3.2054290028564667, -2.0768479786778289,
  -1.0232556637891333,  0.0,                 1.0232556637891333,
   2.0768479786778289,  3.2054290028564667,  4.5127458633997804
};
static constexpr double GH_LOGW[GH_N] = {
  -10.708870204632025, -5.882021500687645, -2.997405537375062,
  -1.410187531480125,  -0.90054237490601385, -1.410187531480125,
  -2.997405537375062,  -5.882021500687645, -10.708870204632025
};

inline void sigm_sp(double x, double& p, double& sp) {
  if (x >= 0.0) {
    const double e = std::exp(-x);
    p = 1.0 / (1.0 + e);
    sp = x + std::log1p(e);
  } else {
    const double e = std::exp(x);
    p = e / (1.0 + e);
    sp = std::log1p(e);
  }
}

struct SparseRows {
  int nrow = 0, ncol = 0;
  std::vector<int> ptr, col;
  std::vector<double> val;

  void build(const Rcpp::NumericMatrix& B) {
    nrow = B.nrow();
    ncol = B.ncol();
    ptr.assign(nrow + 1, 0);
    col.clear();
    val.clear();
    if (nrow == 0 || ncol == 0) return;
    const double* pB = B.begin();
    col.reserve(static_cast<size_t>(nrow) * std::min(ncol, 16));
    val.reserve(static_cast<size_t>(nrow) * std::min(ncol, 16));
    for (int i = 0; i < nrow; ++i) {
      for (int m = 0; m < ncol; ++m) {
        double v = pB[static_cast<size_t>(m) * nrow + i];
        if (std::abs(v) > 1e-12) {
          col.push_back(m);
          val.push_back(v);
        }
      }
      ptr[i + 1] = static_cast<int>(col.size());
    }
  }
};

struct SiteUnits {
  int N_sites = 0;
  std::vector<int> ptr, uid;

  void build(const int* unit_site, int U, int n_sites) {
    N_sites = n_sites;
    ptr.assign(n_sites + 1, 0);
    for (int u = 0; u < U; ++u) {
      int s = unit_site[u] - 1;
      if (s >= 0 && s < n_sites) ptr[s + 1]++;
    }
    for (int s = 0; s < n_sites; ++s) ptr[s + 1] += ptr[s];
    uid.assign(ptr[n_sites], 0);
    std::vector<int> cur(ptr.begin(), ptr.begin() + n_sites);
    for (int u = 0; u < U; ++u) {
      int s = unit_site[u] - 1;
      if (s >= 0 && s < n_sites) uid[cur[s]++] = u;
    }
  }
};

// Cholesky inversion for small dense SPD matrix A (p x p, col-major)
inline bool chol_inv_m(const std::vector<double>& A, std::vector<double>& invA, int p) {
  std::vector<double> L(static_cast<size_t>(p) * p, 0.);
  double jitter = 0.;
  for (int attempt = 0; attempt < 7; ++attempt) {
    bool ok = true;
    for (int j = 0; j < p; ++j) {
      for (int i = j; i < p; ++i) {
        double s = A[j * p + i] + (i == j ? jitter : 0.);
        for (int k = 0; k < j; ++k) s -= L[k * p + i] * L[k * p + j];
        if (i == j) {
          if (!(s > 1e-13)) { ok = false; break; }
          L[j * p + j] = std::sqrt(s);
        } else {
          L[j * p + i] = s / L[j * p + j];
        }
      }
      if (!ok) break;
    }
    if (ok) {
      invA.assign(static_cast<size_t>(p) * p, 0.);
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

// Cholesky solve A * X = B where A is p x p SPD (col-major), B is p x nrhs (col-major)
inline bool chol_solve_multi(const std::vector<double>& A, std::vector<double>& B, int p, int nrhs) {
  std::vector<double> L(static_cast<size_t>(p) * p, 0.);
  double jitter = 0.;
  for (int attempt = 0; attempt < 7; ++attempt) {
    bool ok = true;
    for (int j = 0; j < p; ++j) {
      for (int i = j; i < p; ++i) {
        double s = A[j * p + i] + (i == j ? jitter : 0.);
        for (int k = 0; k < j; ++k) s -= L[k * p + i] * L[k * p + j];
        if (i == j) {
          if (!(s > 1e-13)) { ok = false; break; }
          L[j * p + j] = std::sqrt(s);
        } else {
          L[j * p + i] = s / L[j * p + j];
        }
      }
      if (!ok) break;
    }
    if (ok) {
      for (int r = 0; r < nrhs; ++r) {
        double* br = B.data() + static_cast<size_t>(r) * p;
        for (int i = 0; i < p; ++i) {
          double s = br[i];
          for (int k = 0; k < i; ++k) s -= L[k * p + i] * br[k];
          br[i] = s / L[i * p + i];
        }
        for (int i = p - 1; i >= 0; --i) {
          double s = br[i];
          for (int k = i + 1; k < p; ++k) s -= L[i * p + k] * br[k];
          br[i] = s / L[i * p + i];
        }
      }
      return true;
    }
    jitter = (jitter == 0.) ? 1e-8 : jitter * 100.;
  }
  return false;
}

} // namespace

// ---------------------------------------------------------------------------
// 1. Exact 9-Point Gauss-Hermite Waterbody-Marginalized Occupancy Evaluation
//    Integrates out BOTH latent presence z_{u,j} AND persistent waterbody RE
//    r_{s,j} ~ N(0, sigma_w[j]^2) shared across all years at waterbody s.
// ---------------------------------------------------------------------------
// [[Rcpp::export]]
Rcpp::List occ_gh_eval_cpp(
    Rcpp::IntegerMatrix any_seen,
    Rcpp::NumericMatrix Y,
    Rcpp::IntegerVector start_v,
    Rcpp::IntegerVector end_v,
    Rcpp::IntegerVector unit_site,
    int N_sites,
    Rcpp::NumericMatrix eta_occ,
    Rcpp::NumericMatrix eta_det,
    Rcpp::NumericVector sigma_w,
    int ncores = 1) {
  const int U = any_seen.nrow();
  const int S = any_seen.ncol();
  const int V = Y.nrow();
  Rcpp::NumericMatrix tau(U, S);
  Rcpp::NumericMatrix r_post(N_sites, S);
  Rcpp::NumericVector ll_sp(S);
  Rcpp::NumericMatrix ll_site_sp(N_sites, S);

  const int* pSeen = any_seen.begin();
  const double* pY = Y.begin();
  const int* pSt = start_v.begin();
  const int* pEn = end_v.begin();
  const double* pEo = eta_occ.begin();
  const double* pEd = eta_det.begin();
  const double* pSw = sigma_w.begin();
  double* pTau = tau.begin();
  double* pRpost = r_post.begin();
  double* pLL = ll_sp.begin();
  double* pLLsite = ll_site_sp.begin();

  SiteUnits su;
  su.build(unit_site.begin(), U, N_sites);
  const int n_thr = std::max(1, ncores);

#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(n_thr) if (n_thr > 1 && S >= 2)
#endif
  for (int j = 0; j < S; ++j) {
    const int* sj = pSeen + static_cast<size_t>(j) * U;
    const double* yj = pY + static_cast<size_t>(j) * V;
    const double* eoj = pEo + static_cast<size_t>(j) * U;
    const double* edj = pEd + static_cast<size_t>(j) * V;
    double* tj = pTau + static_cast<size_t>(j) * U;
    double* rj = pRpost + static_cast<size_t>(j) * N_sites;
    double* lsj = pLLsite + static_cast<size_t>(j) * N_sites;
    const double sw = (sigma_w.size() == S) ? std::max(0., pSw[j]) : 0.;
    const int Q = (sw > 1e-8) ? GH_N : 1;

    // Precompute visit detection log-likelihood per unit once (independent of r_{s,j}!)
    std::vector<double> Ldet(U, 0.);
    for (int u = 0; u < U; ++u) {
      const int v0 = pSt[u] - 1, v1 = pEn[u] - 1;
      double ld = 0.;
      for (int v = v0; v <= v1; ++v) {
        const double yv = yj[v];
        if (!std::isfinite(yv)) continue;
        const double d = edj[v];
        ld += yv * d - softplus_m(d);
      }
      Ldet[u] = ld;
    }

    double ll_j = 0.;
    double log_q[GH_N], pi_q[GH_N];
    for (int s = 0; s < N_sites; ++s) {
      const int p0 = su.ptr[s], p1 = su.ptr[s + 1];
      if (p0 == p1) { rj[s] = 0.; lsj[s] = 0.; continue; }
      double max_lq = -std::numeric_limits<double>::infinity();
      for (int q = 0; q < Q; ++q) {
        const double shift = (Q == 1) ? 0. : (sw * GH_X[q]);
        double lq = (Q == 1) ? 0. : GH_LOGW[q];
        for (int p = p0; p < p1; ++p) {
          const int u = su.uid[p];
          const double a = eoj[u] + shift;
          if (sj[u] > 0) {
            lq += -softplus_m(-a) + Ldet[u];
          } else {
            lq += lse2(-softplus_m(a), -softplus_m(-a) + Ldet[u]);
          }
        }
        log_q[q] = lq;
        if (lq > max_lq) max_lq = lq;
      }
      double sum_w = 0.;
      for (int q = 0; q < Q; ++q) {
        pi_q[q] = std::exp(log_q[q] - max_lq);
        sum_w += pi_q[q];
      }
      const double ll_s = max_lq + std::log(sum_w);
      lsj[s] = ll_s;
      ll_j += ll_s;
      double r_mean = 0.;
      for (int q = 0; q < Q; ++q) {
        pi_q[q] /= sum_w;
        if (Q > 1) r_mean += pi_q[q] * sw * GH_X[q];
      }
      rj[s] = r_mean;

      for (int p = p0; p < p1; ++p) {
        const int u = su.uid[p];
        if (sj[u] > 0) {
          tj[u] = 1.0;
        } else {
          double tbar = 0.;
          for (int q = 0; q < Q; ++q) {
            const double shift = (Q == 1) ? 0. : (sw * GH_X[q]);
            tbar += pi_q[q] * sigm(eoj[u] + shift + Ldet[u]);
          }
          tj[u] = tbar;
        }
      }
    }
    pLL[j] = ll_j;
  }

  double total = 0.;
  for (int j = 0; j < S; ++j) total += pLL[j];
  Rcpp::NumericVector site_ll(N_sites, 0.);
  for (int j = 0; j < S; ++j) {
    const double* lsj = pLLsite + static_cast<size_t>(j) * N_sites;
    for (int s = 0; s < N_sites; ++s) site_ll[s] += lsj[s];
  }
  return Rcpp::List::create(
    Rcpp::_["tau"] = tau,
    Rcpp::_["r_post"] = r_post,
    Rcpp::_["loglik_species"] = ll_sp,
    Rcpp::_["site_loglik"] = site_ll,
    Rcpp::_["total_loglik"] = total
  );
}

// ---------------------------------------------------------------------------
// 2. Compiled C++17 OpenMP L-BFGS on Exact 9-Point GH Waterbody-Marginalized
//    Penalized Occupancy Log-Likelihood (Jointly Optimizes ALL Active Blocks!)
// ---------------------------------------------------------------------------
// [[Rcpp::export]]
Rcpp::List occ_lbfgs_cpp(
    Rcpp::IntegerMatrix any_seen,
    Rcpp::NumericMatrix Y,
    Rcpp::IntegerVector start_v,
    Rcpp::IntegerVector end_v,
    Rcpp::IntegerVector unit_site,
    Rcpp::IntegerVector unit_year,
    Rcpp::IntegerVector visit_week,
    Rcpp::IntegerVector visit_obs,
    int N_sites,
    int N_years,
    int N_weeks,
    int N_obs,
    Rcpp::NumericMatrix X_occ_site,
    Rcpp::NumericMatrix B_time_yr,
    Rcpp::NumericMatrix X_det,
    Rcpp::NumericMatrix B_phen_wk,
    Rcpp::NumericMatrix B_sp_site,
    Rcpp::NumericMatrix B_st_u,
    Rcpp::NumericMatrix B_occ0,
    Rcpp::NumericMatrix B_time0,
    Rcpp::NumericMatrix B_det0,
    Rcpp::NumericMatrix B_phen0,
    Rcpp::NumericVector log_sigma_w0,
    Rcpp::NumericMatrix A_sp0,
    Rcpp::NumericMatrix V_sp0,
    Rcpp::NumericMatrix A_st0,
    Rcpp::NumericMatrix V_st0,
    Rcpp::NumericMatrix U_obs0,
    Rcpp::NumericMatrix V_obs0,
    Rcpp::NumericMatrix pm_occ,
    Rcpp::NumericMatrix pp_occ,
    Rcpp::NumericMatrix pm_det,
    Rcpp::NumericMatrix pp_det,
    Rcpp::NumericMatrix S_time,
    Rcpp::NumericVector lam_time,
    Rcpp::NumericMatrix S_phen,
    Rcpp::NumericVector lam_phen,
    Rcpp::NumericVector phen_overall,
    Rcpp::NumericMatrix S_sp,
    Rcpp::NumericVector lam_sp,
    Rcpp::NumericVector pen_v_sp,
    Rcpp::NumericMatrix S_st,
    Rcpp::NumericVector lam_st,
    Rcpp::NumericVector pen_v_st,
    Rcpp::NumericVector pen_u_obs,
    Rcpp::NumericVector pen_v_obs,
    bool use_site_re = true,
    double sw_prior_prec = 0.08,
    bool fix_env_slopes = false,
    int max_iter = 200,
    int m_hist = 15,
    double rel_tol = 1e-7,
    double grad_tol = 1e-4,
    int ncores = 1,
    bool fix_det = false) {
  const int U = any_seen.nrow();
  const int S = any_seen.ncol();
  const int V = Y.nrow();
  const int Po = X_occ_site.ncol();
  const int Kt = B_time_yr.ncol();
  const int Pd = X_det.ncol();
  const int Kp = B_phen_wk.ncol();
  const int Msp = B_sp_site.ncol();
  const int Ksp = V_sp0.ncol();
  const int Mst = B_st_u.ncol();
  const int Kst = V_st0.ncol();
  const int Kobs = V_obs0.ncol();
  const bool has_wk = (Kp > 0 && visit_week.size() == V);
  const bool has_obs = (Kobs > 0 && visit_obs.size() == V && N_obs > 0);
  const bool has_sp = (Ksp > 0 && Msp > 0);
  const bool has_st = (Kst > 0 && Mst > 0);
  const int n_thr = std::max(1, ncores);

  // Pre-build site -> units CSR and sparse row views of spline bases + row-major X_occ / X_det
  SiteUnits su;
  su.build(unit_site.begin(), U, N_sites);
  SparseRows sp_rows, st_rows, ph_rows;
  if (has_sp) sp_rows.build(B_sp_site);
  if (has_st) st_rows.build(B_st_u);
  if (has_wk) ph_rows.build(B_phen_wk);

  std::vector<double> Xo_row(static_cast<size_t>(N_sites) * Po);
  for (int k = 0; k < Po; ++k)
    for (int s = 0; s < N_sites; ++s)
      Xo_row[static_cast<size_t>(s) * Po + k] = X_occ_site[static_cast<size_t>(k) * N_sites + s];
  std::vector<double> Xd_row(static_cast<size_t>(V) * Pd);
  for (int k = 0; k < Pd; ++k)
    for (int v = 0; v < V; ++v)
      Xd_row[static_cast<size_t>(v) * Pd + k] = X_det[static_cast<size_t>(k) * V + v];
  std::vector<double> Bt_row(static_cast<size_t>(N_years) * Kt);
  for (int k = 0; k < Kt; ++k)
    for (int t = 0; t < N_years; ++t)
      Bt_row[static_cast<size_t>(t) * Kt + k] = B_time_yr[static_cast<size_t>(k) * N_years + t];

  const int* pSeen = any_seen.begin();
  const double* pY = Y.begin();
  const int* pSt = start_v.begin();
  const int* pEn = end_v.begin();
  const int* pUy = unit_year.begin();
  const int* pVw = has_wk ? visit_week.begin() : nullptr;
  const int* pVo = has_obs ? visit_obs.begin() : nullptr;

  // Parameter layout offsets inside flat vector x (length n_par)
  const size_t n_Bocc = static_cast<size_t>(Po) * S;
  const size_t n_Btim = static_cast<size_t>(Kt) * S;
  const size_t n_Bdet = static_cast<size_t>(Pd) * S;
  const size_t n_Bph  = static_cast<size_t>(Kp) * S;
  const size_t n_lsw  = use_site_re ? static_cast<size_t>(S) : 0;
  const size_t n_Asp  = has_sp ? static_cast<size_t>(Msp) * Ksp : 0;
  const size_t n_Vsp  = has_sp ? static_cast<size_t>(S) * Ksp : 0;
  const size_t n_Ast  = has_st ? static_cast<size_t>(Mst) * Kst : 0;
  const size_t n_Vst  = has_st ? static_cast<size_t>(S) * Kst : 0;
  const size_t n_Uobs = has_obs ? static_cast<size_t>(N_obs) * Kobs : 0;
  const size_t n_Vobs = has_obs ? static_cast<size_t>(S) * Kobs : 0;

  const size_t o_Bocc = 0;
  const size_t o_Btim = o_Bocc + n_Bocc;
  const size_t o_Bdet = o_Btim + n_Btim;
  const size_t o_Bph  = o_Bdet + n_Bdet;
  const size_t o_lsw  = o_Bph  + n_Bph;
  const size_t o_Asp  = o_lsw  + n_lsw;
  const size_t o_Vsp  = o_Asp  + n_Asp;
  const size_t o_Ast  = o_Vsp  + n_Vsp;
  const size_t o_Vst  = o_Ast  + n_Ast;
  const size_t o_Uobs = o_Vst  + n_Vst;
  const size_t o_Vobs = o_Uobs + n_Uobs;
  const size_t n_par  = o_Vobs + n_Vobs;

  std::vector<double> x(n_par, 0.);
  if (n_Bocc) std::copy(B_occ0.begin(), B_occ0.end(), x.begin() + o_Bocc);
  if (n_Btim) std::copy(B_time0.begin(), B_time0.end(), x.begin() + o_Btim);
  if (n_Bdet) std::copy(B_det0.begin(), B_det0.end(), x.begin() + o_Bdet);
  if (n_Bph)  std::copy(B_phen0.begin(), B_phen0.end(), x.begin() + o_Bph);
  if (n_lsw) {
    for (int j = 0; j < S; ++j) {
      double lv = (log_sigma_w0.size() == S) ? log_sigma_w0[j] : -0.7;
      x[o_lsw + j] = std::max(-4.5, std::min(2.0, lv));
    }
  }
  if (n_Asp)  std::copy(A_sp0.begin(), A_sp0.end(), x.begin() + o_Asp);
  if (n_Vsp)  std::copy(V_sp0.begin(), V_sp0.end(), x.begin() + o_Vsp);
  if (n_Ast)  std::copy(A_st0.begin(), A_st0.end(), x.begin() + o_Ast);
  if (n_Vst)  std::copy(V_st0.begin(), V_st0.end(), x.begin() + o_Vst);
  if (n_Uobs) std::copy(U_obs0.begin(), U_obs0.end(), x.begin() + o_Uobs);
  if (n_Vobs) std::copy(V_obs0.begin(), V_obs0.end(), x.begin() + o_Vobs);
  if (fix_env_slopes && Po > 1) {
    for (int j = 0; j < S; ++j)
      for (int p = 1; p < Po; ++p) x[o_Bocc + static_cast<size_t>(j) * Po + p] = 0.;
  }

  // Shared work arrays for deterministic OpenMP reductions
  std::vector<double> U_sp_cur(has_sp ? static_cast<size_t>(N_sites) * Ksp : 1, 0.);
  std::vector<double> U_st_cur(has_st ? static_cast<size_t>(U) * Kst : 1, 0.);
  std::vector<double> g_Usp_buf(has_sp ? static_cast<size_t>(n_thr) * N_sites * Ksp : 1, 0.);
  std::vector<double> g_Ust_buf(has_st ? static_cast<size_t>(n_thr) * U * Kst : 1, 0.);
  std::vector<double> g_Uobs_buf(has_obs ? static_cast<size_t>(n_thr) * N_obs * Kobs : 1, 0.);
  std::vector<double> ll_per_sp(S, 0.), pen_per_sp(S, 0.);

  const double* pPmo = pm_occ.begin();
  const double* pPpo = pp_occ.begin();
  const double* pPmd = pm_det.begin();
  const double* pPpd = pp_det.begin();
  const double* pStm = S_time.begin();
  const double* pLtm = lam_time.begin();
  const double* pSph = S_phen.begin();
  const double* pLph = lam_phen.begin();
  const double* pPho = phen_overall.begin();
  const double* pSsp = S_sp.begin();
  const double* pLsp = lam_sp.begin();
  const double* pVspP = pen_v_sp.begin();
  const double* pSst = S_st.begin();
  const double* pLst = lam_st.begin();
  const double* pVstP = pen_v_st.begin();
  const double* pUobP = pen_u_obs.begin();
  const double* pVobP = pen_v_obs.begin();

  // If fix_det == true, precompute Ldet and P0 = exp(Ldet) ONCE for all (u, j)
  // so every L-BFGS iteration skips Pass A and Pass C over all V visits completely!
  std::vector<double> Ldet_fix(fix_det ? static_cast<size_t>(U) * S : 1, 0.);
  std::vector<double> P0_fix(fix_det ? static_cast<size_t>(U) * S : 1, 0.);
  if (fix_det) {
    const double* xBdet0 = x.data() + o_Bdet;
    const double* xBph0  = x.data() + o_Bph;
    const double* xUob0  = x.data() + o_Uobs;
    const double* xVob0  = x.data() + o_Vobs;
#ifdef _OPENMP
    #pragma omp parallel num_threads(n_thr) if (n_thr > 1 && S >= 2)
#endif
    {
      std::vector<double> ph_wk(std::max(1, N_weeks), 0.), ob_sc(std::max(1, N_obs), 0.);
#ifdef _OPENMP
      #pragma omp for schedule(static)
#endif
      for (int j = 0; j < S; ++j) {
        const int* sj = pSeen + static_cast<size_t>(j) * U;
        const double* yj = pY + static_cast<size_t>(j) * V;
        const double* bdj = xBdet0 + static_cast<size_t>(j) * Pd;
        const double* bpj = Kp ? (xBph0 + static_cast<size_t>(j) * Kp) : nullptr;
        if (has_wk) {
          for (int w = 0; w < N_weeks; ++w) {
            double acc = 0.;
            for (int p = ph_rows.ptr[w]; p < ph_rows.ptr[w + 1]; ++p)
              acc += ph_rows.val[p] * bpj[ph_rows.col[p]];
            ph_wk[w] = acc;
          }
        }
        if (has_obs) {
          for (int o = 0; o < N_obs; ++o) {
            double acc = 0.;
            for (int d = 0; d < Kobs; ++d)
              acc += xUob0[static_cast<size_t>(d) * N_obs + o] * xVob0[static_cast<size_t>(d) * S + j];
            ob_sc[o] = acc;
          }
        }
        double* ld_j = Ldet_fix.data() + static_cast<size_t>(j) * U;
        double* p0_j = P0_fix.data() + static_cast<size_t>(j) * U;
        for (int u = 0; u < U; ++u) {
          const int v0 = pSt[u] - 1, v1 = pEn[u] - 1;
          double ld = 0.;
          for (int v = v0; v <= v1; ++v) {
            const double yv = yj[v];
            if (!std::isfinite(yv)) continue;
            const double* xd = Xd_row.data() + static_cast<size_t>(v) * Pd;
            double dval = 0.;
            for (int k = 0; k < Pd; ++k) dval += xd[k] * bdj[k];
            if (has_wk) dval += ph_wk[pVw[v] - 1];
            if (has_obs) dval += ob_sc[pVo[v] - 1];
            double pv, sp_d;
            sigm_sp(dval, pv, sp_d);
            ld += yv * dval - sp_d;
          }
          ld_j[u] = ld;
          p0_j[u] = (sj[u] > 0) ? 0.0 : (ld > -700.0 ? std::exp(ld) : 0.0);
        }
      }
    }
  }

  double last_data_ll = 0.;

  auto eval_obj_grad = [&](const std::vector<double>& xv, std::vector<double>& g) -> double {
    g.assign(n_par, 0.);
    const double* xBocc = xv.data() + o_Bocc;
    const double* xBtim = xv.data() + o_Btim;
    const double* xBdet = xv.data() + o_Bdet;
    const double* xBph  = xv.data() + o_Bph;
    const double* xLsw  = xv.data() + o_lsw;
    const double* xAsp  = xv.data() + o_Asp;
    const double* xVsp  = xv.data() + o_Vsp;
    const double* xAst  = xv.data() + o_Ast;
    const double* xVst  = xv.data() + o_Vst;
    const double* xUobs = xv.data() + o_Uobs;
    const double* xVobs = xv.data() + o_Vobs;

    // 1. Precompute U_sp = B_sp * A_sp (N_sites x Ksp) and U_st = B_st * A_st (U x Kst)
    if (has_sp) {
      for (int d = 0; d < Ksp; ++d) {
        const double* ad = xAsp + static_cast<size_t>(d) * Msp;
        double* ud = U_sp_cur.data() + static_cast<size_t>(d) * N_sites;
        for (int s = 0; s < N_sites; ++s) {
          double acc = 0.;
          for (int p = sp_rows.ptr[s]; p < sp_rows.ptr[s + 1]; ++p)
            acc += sp_rows.val[p] * ad[sp_rows.col[p]];
          ud[s] = acc;
        }
      }
      g_Usp_buf.assign(static_cast<size_t>(n_thr) * N_sites * Ksp, 0.);
    }
    if (has_st) {
      for (int d = 0; d < Kst; ++d) {
        const double* ad = xAst + static_cast<size_t>(d) * Mst;
        double* ud = U_st_cur.data() + static_cast<size_t>(d) * U;
        for (int u = 0; u < U; ++u) {
          double acc = 0.;
          for (int p = st_rows.ptr[u]; p < st_rows.ptr[u + 1]; ++p)
            acc += st_rows.val[p] * ad[st_rows.col[p]];
          ud[u] = acc;
        }
      }
      g_Ust_buf.assign(static_cast<size_t>(n_thr) * U * Kst, 0.);
    }
    if (has_obs) {
      g_Uobs_buf.assign(static_cast<size_t>(n_thr) * N_obs * Kobs, 0.);
    }

    // 2. OpenMP parallel sweep over species j = 0..S-1
#ifdef _OPENMP
    #pragma omp parallel num_threads(n_thr) if (n_thr > 1 && S >= 2)
#endif
    {
      int tid = 0;
#ifdef _OPENMP
      tid = omp_get_thread_num();
#endif
      double* gUsp_t = has_sp ? (g_Usp_buf.data() + static_cast<size_t>(tid) * N_sites * Ksp) : nullptr;
      double* gUst_t = has_st ? (g_Ust_buf.data() + static_cast<size_t>(tid) * U * Kst) : nullptr;
      double* gUob_t = has_obs ? (g_Uobs_buf.data() + static_cast<size_t>(tid) * N_obs * Kobs) : nullptr;

      std::vector<double> eo_site(N_sites), eo_yr(std::max(1, N_years), 0.);
      std::vector<double> ph_wk(std::max(1, N_weeks), 0.), ob_sc(std::max(1, N_obs), 0.);
      std::vector<double> Ldet(fix_det ? 1 : U), P0_u(fix_det ? 1 : U), p_d_buf(fix_det ? 1 : V);
      std::vector<double> g_site(N_sites), g_yr(std::max(1, N_years));
      std::vector<double> g_wk(std::max(1, N_weeks)), g_ob(std::max(1, N_obs));
      std::vector<double> g_tau_u(fix_det ? 1 : U);
      std::vector<double> a0_buf(32), pq_buf(32 * GH_N), tq_buf(32 * GH_N);

#ifdef _OPENMP
      #pragma omp for schedule(static)
#endif
      for (int j = 0; j < S; ++j) {
        const int* sj = pSeen + static_cast<size_t>(j) * U;
        const double* yj = pY + static_cast<size_t>(j) * V;
        const double* boj = xBocc + static_cast<size_t>(j) * Po;
        const double* btj = Kt ? (xBtim + static_cast<size_t>(j) * Kt) : nullptr;
        const double* bdj = xBdet + static_cast<size_t>(j) * Pd;
        const double* bpj = Kp ? (xBph + static_cast<size_t>(j) * Kp) : nullptr;

        // Precompute site-level occupancy predictor: Xo_site * boj + sum_d U_sp[,d] * V_sp[j,d]
        for (int s = 0; s < N_sites; ++s) {
          const double* xs = Xo_row.data() + static_cast<size_t>(s) * Po;
          double acc = xs[0] * boj[0];
          if (!fix_env_slopes) {
            for (int k = 1; k < Po; ++k) acc += xs[k] * boj[k];
          }
          if (has_sp) {
            for (int d = 0; d < Ksp; ++d)
              acc += U_sp_cur[static_cast<size_t>(d) * N_sites + s] * xVsp[static_cast<size_t>(d) * S + j];
          }
          eo_site[s] = acc;
        }
        // Precompute year-level temporal spline: B_time_yr * btj
        if (Kt > 0) {
          for (int t = 0; t < N_years; ++t) {
            const double* bt = Bt_row.data() + static_cast<size_t>(t) * Kt;
            double acc = 0.;
            for (int k = 0; k < Kt; ++k) acc += bt[k] * btj[k];
            eo_yr[t] = acc;
          }
        }

        const double* Ldet_j = nullptr;
        const double* P0_j = nullptr;
        if (!fix_det) {
          if (has_wk) {
            for (int w = 0; w < N_weeks; ++w) {
              double acc = 0.;
              for (int p = ph_rows.ptr[w]; p < ph_rows.ptr[w + 1]; ++p)
                acc += ph_rows.val[p] * bpj[ph_rows.col[p]];
              ph_wk[w] = acc;
            }
          }
          if (has_obs) {
            for (int o = 0; o < N_obs; ++o) {
              double acc = 0.;
              for (int d = 0; d < Kobs; ++d)
                acc += xUobs[static_cast<size_t>(d) * N_obs + o] * xVobs[static_cast<size_t>(d) * S + j];
              ob_sc[o] = acc;
            }
          }
          // Pass A (fused single-exp sigmoid + softplus!)
          for (int u = 0; u < U; ++u) {
            const int v0 = pSt[u] - 1, v1 = pEn[u] - 1;
            double ld = 0.;
            for (int v = v0; v <= v1; ++v) {
              const double* xd = Xd_row.data() + static_cast<size_t>(v) * Pd;
              double dval = 0.;
              for (int k = 0; k < Pd; ++k) dval += xd[k] * bdj[k];
              if (has_wk) dval += ph_wk[pVw[v] - 1];
              if (has_obs) dval += ob_sc[pVo[v] - 1];
              double pv, sp_d;
              sigm_sp(dval, pv, sp_d);
              p_d_buf[v] = pv;
              const double yv = yj[v];
              if (std::isfinite(yv)) ld += yv * dval - sp_d;
            }
            Ldet[u] = ld;
            P0_u[u] = (sj[u] > 0) ? 0.0 : (ld > -700.0 ? std::exp(ld) : 0.0);
          }
          Ldet_j = Ldet.data();
          P0_j = P0_u.data();
        } else {
          Ldet_j = Ldet_fix.data() + static_cast<size_t>(j) * U;
          P0_j = P0_fix.data() + static_cast<size_t>(j) * U;
        }

        // Pass B: Fused exact 9-pt GH waterbody marginalization (1 exp + 1 log per (u, q), L1-cached pq/tq!)
        const double lsw_j = use_site_re ? std::max(-4.5, std::min(2.0, xLsw[j])) : -100.;
        const double sw = use_site_re ? std::exp(lsw_j) : 0.;
        const int Q = (use_site_re && sw > 1e-8) ? GH_N : 1;

        double ll_j = 0.;
        double g_lsw_j = 0.;
        g_site.assign(N_sites, 0.);
        if (Kt > 0) g_yr.assign(N_years, 0.);
        double log_q[GH_N], pi_q[GH_N];

        for (int s = 0; s < N_sites; ++s) {
          const int p0 = su.ptr[s], p1 = su.ptr[s + 1];
          const int n_us = p1 - p0;
          if (n_us == 0) continue;
          if (n_us > static_cast<int>(a0_buf.size())) {
            a0_buf.resize(n_us);
            pq_buf.resize(static_cast<size_t>(n_us) * GH_N);
            tq_buf.resize(static_cast<size_t>(n_us) * GH_N);
          }
          for (int ii = 0; ii < n_us; ++ii) {
            const int u = su.uid[p0 + ii];
            double a0 = eo_site[s];
            if (Kt > 0) a0 += eo_yr[pUy[u] - 1];
            if (has_st) {
              for (int d = 0; d < Kst; ++d)
                a0 += U_st_cur[static_cast<size_t>(d) * U + u] * xVst[static_cast<size_t>(d) * S + j];
            }
            a0_buf[ii] = a0;
          }

          double max_lq = -std::numeric_limits<double>::infinity();
          for (int q = 0; q < Q; ++q) {
            const double shift = (Q == 1) ? 0. : (sw * GH_X[q]);
            double lq = (Q == 1) ? 0. : GH_LOGW[q];
            for (int ii = 0; ii < n_us; ++ii) {
              const int u = su.uid[p0 + ii];
              const double aq = a0_buf[ii] + shift;
              const size_t idx_pq = static_cast<size_t>(ii) * Q + q;
              double pq, tq;
              if (sj[u] > 0) {
                double one_m_p, sp_neg;
                sigm_sp(-aq, one_m_p, sp_neg);
                pq = 1.0 - one_m_p;
                tq = 1.0;
                lq += -sp_neg + Ldet_j[u];
              } else {
                const double P0 = P0_j[u];
                if (aq <= 0.0) {
                  const double ea = std::exp(aq);
                  const double inv1 = 1.0 / (1.0 + ea);
                  pq = ea * inv1;
                  const double eaP0 = ea * P0;
                  tq = eaP0 / (1.0 + eaP0);
                  lq += std::log((1.0 + eaP0) * inv1);
                } else if (P0 > 1e-300) {
                  const double em = std::exp(-aq);
                  const double inv1 = 1.0 / (1.0 + em);
                  pq = inv1;
                  const double num = em + P0;
                  tq = P0 / num;
                  lq += std::log(num * inv1);
                } else {
                  pq = sigm(aq);
                  tq = sigm(aq + Ldet_j[u]);
                  lq += lse2(-softplus_m(aq), -softplus_m(-aq) + Ldet_j[u]);
                }
              }
              pq_buf[idx_pq] = pq;
              tq_buf[idx_pq] = tq;
            }
            log_q[q] = lq;
            if (lq > max_lq) max_lq = lq;
          }
          double sum_w = 0.;
          for (int q = 0; q < Q; ++q) {
            pi_q[q] = std::exp(log_q[q] - max_lq);
            sum_w += pi_q[q];
          }
          ll_j += max_lq + std::log(sum_w);
          for (int q = 0; q < Q; ++q) pi_q[q] /= sum_w;

          double g_site_s = 0.;
          for (int ii = 0; ii < n_us; ++ii) {
            const int u = su.uid[p0 + ii];
            const double* p_row = pq_buf.data() + static_cast<size_t>(ii) * Q;
            const double* t_row = tq_buf.data() + static_cast<size_t>(ii) * Q;
            double tbar = 0., pbar = 0., dlsw_u = 0.;
            for (int q = 0; q < Q; ++q) {
              const double wq = pi_q[q];
              const double pq = p_row[q];
              const double tq = t_row[q];
              tbar += wq * tq;
              pbar += wq * pq;
              if (Q > 1) dlsw_u += wq * GH_X[q] * (tq - pq);
            }
            if (!fix_det) g_tau_u[u] = tbar;
            const double go_u = tbar - pbar; // d(ll)/d(eta_occ[u])
            g_site_s += go_u;
            if (Kt > 0) g_yr[pUy[u] - 1] += go_u;
            if (Q > 1) g_lsw_j += sw * dlsw_u;
            if (has_st) {
              for (int d = 0; d < Kst; ++d) {
                const double vst_jd = xVst[static_cast<size_t>(d) * S + j];
                g[o_Vst + static_cast<size_t>(d) * S + j] -= go_u * U_st_cur[static_cast<size_t>(d) * U + u];
                gUst_t[static_cast<size_t>(d) * U + u] -= go_u * vst_jd;
              }
            }
          }
          g_site[s] = g_site_s;
        }

        // Accumulate B_occ, V_sp, U_sp gradients from g_site (N_sites only!)
        double* gBoj = g.data() + o_Bocc + static_cast<size_t>(j) * Po;
        for (int s = 0; s < N_sites; ++s) {
          const double gs = g_site[s];
          if (gs == 0.) continue;
          const double* xs = Xo_row.data() + static_cast<size_t>(s) * Po;
          gBoj[0] -= gs * xs[0];
          if (!fix_env_slopes) {
            for (int k = 1; k < Po; ++k) gBoj[k] -= gs * xs[k];
          }
          if (has_sp) {
            for (int d = 0; d < Ksp; ++d) {
              const double vsp_jd = xVsp[static_cast<size_t>(d) * S + j];
              g[o_Vsp + static_cast<size_t>(d) * S + j] -= gs * U_sp_cur[static_cast<size_t>(d) * N_sites + s];
              gUsp_t[static_cast<size_t>(d) * N_sites + s] -= gs * vsp_jd;
            }
          }
        }
        // Accumulate B_time gradients from g_yr (N_years only!)
        if (Kt > 0) {
          double* gBtj = g.data() + o_Btim + static_cast<size_t>(j) * Kt;
          for (int t = 0; t < N_years; ++t) {
            const double gt = g_yr[t];
            if (gt == 0.) continue;
            const double* bt = Bt_row.data() + static_cast<size_t>(t) * Kt;
            for (int k = 0; k < Kt; ++k) gBtj[k] -= gt * bt[k];
          }
        }

        // Pass C: Detection gradients over visits (skipped completely when fix_det == true!)
        double* gBdj = g.data() + o_Bdet + static_cast<size_t>(j) * Pd;
        if (!fix_det) {
          if (has_wk) g_wk.assign(N_weeks, 0.);
          if (has_obs) g_ob.assign(N_obs, 0.);
          for (int u = 0; u < U; ++u) {
            const double tbar = g_tau_u[u];
            if (tbar <= 0.) continue;
            const int v0 = pSt[u] - 1, v1 = pEn[u] - 1;
            for (int v = v0; v <= v1; ++v) {
              const double yv = yj[v];
              if (!std::isfinite(yv)) continue;
              const double gd = tbar * (yv - p_d_buf[v]);
              const double* xd = Xd_row.data() + static_cast<size_t>(v) * Pd;
              for (int k = 0; k < Pd; ++k) gBdj[k] -= gd * xd[k];
              if (has_wk) g_wk[pVw[v] - 1] += gd;
              if (has_obs) g_ob[pVo[v] - 1] += gd;
            }
          }
          if (has_wk) {
            double* gBpj = g.data() + o_Bph + static_cast<size_t>(j) * Kp;
            for (int w = 0; w < N_weeks; ++w) {
              const double gw = g_wk[w];
              if (gw == 0.) continue;
              for (int p = ph_rows.ptr[w]; p < ph_rows.ptr[w + 1]; ++p)
                gBpj[ph_rows.col[p]] -= gw * ph_rows.val[p];
            }
          }
          if (has_obs) {
            for (int o = 0; o < N_obs; ++o) {
              const double go = g_ob[o];
              if (go == 0.) continue;
              for (int d = 0; d < Kobs; ++d) {
                const double vob_jd = xVobs[static_cast<size_t>(d) * S + j];
                g[o_Vobs + static_cast<size_t>(d) * S + j] -= go * xUobs[static_cast<size_t>(d) * N_obs + o];
                gUob_t[static_cast<size_t>(d) * N_obs + o] -= go * vob_jd;
              }
            }
          }
        }

        // Species-specific quadratic penalties
        double pen_j = 0.;
        const double* pmoj = pPmo + static_cast<size_t>(j) * Po;
        const double* ppoj = pPpo + static_cast<size_t>(j) * Po;
        const int p_end = fix_env_slopes ? 1 : Po;
        for (int k = 0; k < p_end; ++k) {
          const double dk = boj[k] - pmoj[k];
          pen_j += 0.5 * ppoj[k] * dk * dk;
          gBoj[k] += ppoj[k] * dk;
        }
        if (!fix_det) {
          const double* pmdj = pPmd + static_cast<size_t>(j) * Pd;
          const double* ppdj = pPpd + static_cast<size_t>(j) * Pd;
          for (int k = 0; k < Pd; ++k) {
            const double dk = bdj[k] - pmdj[k];
            pen_j += 0.5 * ppdj[k] * dk * dk;
            gBdj[k] += ppdj[k] * dk;
          }
        }
        if (Kt > 0) {
          const double lt = (lam_time.size() == S) ? pLtm[j] : pLtm[0];
          double* gBtj = g.data() + o_Btim + static_cast<size_t>(j) * Kt;
          for (int k = 0; k < Kt; ++k) {
            double sb = 0.;
            for (int l = 0; l < Kt; ++l) sb += pStm[l * Kt + k] * btj[l];
            pen_j += 0.5 * lt * btj[k] * sb + 0.5 * 1e-4 * btj[k] * btj[k];
            gBtj[k] += lt * sb + 1e-4 * btj[k];
          }
        }
        if (has_wk && !fix_det) {
          const double lp = (lam_phen.size() == S) ? pLph[j] : pLph[0];
          double* gBpj = g.data() + o_Bph + static_cast<size_t>(j) * Kp;
          for (int k = 0; k < Kp; ++k) {
            const double dk = bpj[k] - pPho[k];
            double sd = 0.;
            for (int l = 0; l < Kp; ++l) sd += pSph[l * Kp + k] * (bpj[l] - pPho[l]);
            pen_j += 0.5 * lp * dk * sd + 0.5 * 1e-4 * dk * dk;
            gBpj[k] += lp * sd + 1e-4 * dk;
          }
        }
        if (use_site_re) {
          // Weak regularisation on log_sigma_w (prevents drift to -Inf or +Inf)
          // Half-normal prior on sigma_w (0.5 * sw_prior_prec * sw^2) + tiny boundary on log_sw
          const double lsw_raw = xLsw[j];
          const double pen_sw = 0.5 * sw_prior_prec * sw * sw + 0.5 * 0.02 * (lsw_raw + 0.7) * (lsw_raw + 0.7);
          pen_j += pen_sw;
          g[o_lsw + j] = -g_lsw_j + sw_prior_prec * sw * sw + 0.02 * (lsw_raw + 0.7);
        }
        if (has_sp) {
          for (int d = 0; d < Ksp; ++d) {
            const double pv = (pen_v_sp.size() == Ksp) ? pVspP[d] : pVspP[0];
            const double vj = xVsp[static_cast<size_t>(d) * S + j];
            pen_j += 0.5 * pv * vj * vj;
            g[o_Vsp + static_cast<size_t>(d) * S + j] += pv * vj;
          }
        }
        if (has_st) {
          for (int d = 0; d < Kst; ++d) {
            const double pv = (pen_v_st.size() == Kst) ? pVstP[d] : pVstP[0];
            const double vj = xVst[static_cast<size_t>(d) * S + j];
            pen_j += 0.5 * pv * vj * vj;
            g[o_Vst + static_cast<size_t>(d) * S + j] += pv * vj;
          }
        }
        if (has_obs && !fix_det) {
          for (int d = 0; d < Kobs; ++d) {
            const double pv = (pen_v_obs.size() == Kobs) ? pVobP[d] : pVobP[0];
            const double vj = xVobs[static_cast<size_t>(d) * S + j];
            pen_j += 0.5 * pv * vj * vj;
            g[o_Vobs + static_cast<size_t>(d) * S + j] += pv * vj;
          }
        }

        ll_per_sp[j] = ll_j;
        pen_per_sp[j] = pen_j;
      }
    }

    // 3. Deterministic cross-thread reduction for shared A_sp, A_st, U_obs + their smoothness penalties
    double total_ll = 0., total_pen = 0.;
    for (int j = 0; j < S; ++j) {
      total_ll += ll_per_sp[j];
      total_pen += pen_per_sp[j];
    }

    if (has_sp) {
      std::vector<double> gUsp_sum(static_cast<size_t>(N_sites) * Ksp, 0.);
      for (int t = 0; t < n_thr; ++t) {
        const double* bt = g_Usp_buf.data() + static_cast<size_t>(t) * N_sites * Ksp;
        for (size_t i = 0; i < gUsp_sum.size(); ++i) gUsp_sum[i] += bt[i];
      }
      for (int d = 0; d < Ksp; ++d) {
        double* gAd = g.data() + o_Asp + static_cast<size_t>(d) * Msp;
        const double* ad = xAsp + static_cast<size_t>(d) * Msp;
        const double* gud = gUsp_sum.data() + static_cast<size_t>(d) * N_sites;
        for (int s = 0; s < N_sites; ++s) {
          const double gs = gud[s];
          if (gs == 0.) continue;
          for (int p = sp_rows.ptr[s]; p < sp_rows.ptr[s + 1]; ++p)
            gAd[sp_rows.col[p]] += gs * sp_rows.val[p];
        }
        const double ls = (lam_sp.size() == Ksp) ? pLsp[d] : pLsp[0];
        for (int m = 0; m < Msp; ++m) {
          double sa = 0.;
          for (int l = 0; l < Msp; ++l) sa += pSsp[l * Msp + m] * ad[l];
          total_pen += 0.5 * ls * ad[m] * sa + 0.5 * 1e-5 * ad[m] * ad[m];
          gAd[m] += ls * sa + 1e-5 * ad[m];
        }
      }
    }
    if (has_st) {
      std::vector<double> gUst_sum(static_cast<size_t>(U) * Kst, 0.);
      for (int t = 0; t < n_thr; ++t) {
        const double* bt = g_Ust_buf.data() + static_cast<size_t>(t) * U * Kst;
        for (size_t i = 0; i < gUst_sum.size(); ++i) gUst_sum[i] += bt[i];
      }
      for (int d = 0; d < Kst; ++d) {
        double* gAd = g.data() + o_Ast + static_cast<size_t>(d) * Mst;
        const double* ad = xAst + static_cast<size_t>(d) * Mst;
        const double* gud = gUst_sum.data() + static_cast<size_t>(d) * U;
        for (int u = 0; u < U; ++u) {
          const double gu = gud[u];
          if (gu == 0.) continue;
          for (int p = st_rows.ptr[u]; p < st_rows.ptr[u + 1]; ++p)
            gAd[st_rows.col[p]] += gu * st_rows.val[p];
        }
        const double ls = (lam_st.size() == Kst) ? pLst[d] : pLst[0];
        for (int m = 0; m < Mst; ++m) {
          double sa = 0.;
          for (int l = 0; l < Mst; ++l) sa += pSst[l * Mst + m] * ad[l];
          total_pen += 0.5 * ls * ad[m] * sa + 0.5 * 1e-5 * ad[m] * ad[m];
          gAd[m] += ls * sa + 1e-5 * ad[m];
        }
      }
    }
    if (has_obs && !fix_det) {
      for (int t = 0; t < n_thr; ++t) {
        const double* bt = g_Uobs_buf.data() + static_cast<size_t>(t) * N_obs * Kobs;
        for (size_t i = 0; i < n_Uobs; ++i) g[o_Uobs + i] += bt[i];
      }
      for (int d = 0; d < Kobs; ++d) {
        const double pu = (pen_u_obs.size() == Kobs) ? pUobP[d] : pUobP[0];
        for (int o = 0; o < N_obs; ++o) {
          const size_t idx = static_cast<size_t>(d) * N_obs + o;
          const double uo = xUobs[idx];
          total_pen += 0.5 * pu * uo * uo;
          g[o_Uobs + idx] += pu * uo;
        }
      }
    }

    last_data_ll = total_ll;
    return -total_ll + total_pen;
  };

  // 4. L-BFGS Main Loop (two-loop recursion with Armijo backtracking + curvature reset)
  std::vector<double> g(n_par), x_try(n_par), g_try(n_par), q_vec(n_par), dir(n_par);
  std::vector<std::vector<double>> s_hist(m_hist), y_hist(m_hist);
  std::vector<double> rho_hist(m_hist, 0.), alpha_hist(m_hist, 0.);
  int hist_len = 0, hist_head = 0;

  double f_cur = eval_obj_grad(x, g);
  double ll_cur = last_data_ll;
  double g_inf = 0.;
  for (size_t i = 0; i < n_par; ++i) g_inf = std::max(g_inf, std::abs(g[i]));

  std::vector<double> obj_trace;
  obj_trace.reserve(max_iter + 1);
  obj_trace.push_back(ll_cur);
  bool converged = (g_inf < grad_tol);
  int it_done = 0;
  int small_streak = 0;

  for (int it = 0; it < max_iter && !converged; ++it) {
    it_done = it + 1;
    // Two-loop L-BFGS direction
    q_vec = g;
    for (int k = hist_len - 1; k >= 0; --k) {
      int idx = (hist_head - hist_len + k + m_hist) % m_hist;
      double dot_sq = 0.;
      for (size_t i = 0; i < n_par; ++i) dot_sq += s_hist[idx][i] * q_vec[i];
      double al = rho_hist[idx] * dot_sq;
      alpha_hist[k] = al;
      for (size_t i = 0; i < n_par; ++i) q_vec[i] -= al * y_hist[idx][i];
    }
    double gamma_h = 1.0;
    if (hist_len > 0) {
      int last = (hist_head - 1 + m_hist) % m_hist;
      double sy = 0., yy = 0.;
      for (size_t i = 0; i < n_par; ++i) {
        sy += s_hist[last][i] * y_hist[last][i];
        yy += y_hist[last][i] * y_hist[last][i];
      }
      if (yy > 1e-20 && sy > 0.) gamma_h = std::max(1e-6, std::min(1e4, sy / yy));
    } else {
      double gnorm = 0.;
      for (size_t i = 0; i < n_par; ++i) gnorm += g[i] * g[i];
      gnorm = std::sqrt(gnorm);
      if (gnorm > 1.0) gamma_h = 1.0 / gnorm;
    }
    for (size_t i = 0; i < n_par; ++i) dir[i] = gamma_h * q_vec[i];
    for (int k = 0; k < hist_len; ++k) {
      int idx = (hist_head - hist_len + k + m_hist) % m_hist;
      double dot_yr = 0.;
      for (size_t i = 0; i < n_par; ++i) dot_yr += y_hist[idx][i] * dir[i];
      double beta = rho_hist[idx] * dot_yr;
      double diff = alpha_hist[k] - beta;
      for (size_t i = 0; i < n_par; ++i) dir[i] += s_hist[idx][i] * diff;
    }
    for (size_t i = 0; i < n_par; ++i) dir[i] = -dir[i];

    double dg = 0.;
    for (size_t i = 0; i < n_par; ++i) dg += dir[i] * g[i];
    if (!(dg < 0.)) {
      // Reset L-BFGS history and take scaled steepest descent
      hist_len = 0;
      double gnorm = 0.;
      for (size_t i = 0; i < n_par; ++i) gnorm += g[i] * g[i];
      double sc = (gnorm > 1.) ? (1. / std::sqrt(gnorm)) : 1.;
      dg = 0.;
      for (size_t i = 0; i < n_par; ++i) {
        dir[i] = -sc * g[i];
        dg += dir[i] * g[i];
      }
      if (!(dg < 0.)) break;
    }

    // Backtracking Armijo line search (with box clamp on log_sigma_w)
    double step = 1.0;
    double max_dir = 0.;
    for (size_t i = 0; i < n_par; ++i) max_dir = std::max(max_dir, std::abs(dir[i]));
    if (max_dir > 5.0) step = 5.0 / max_dir;

    bool accepted = false;
    double f_new = f_cur, ll_new = ll_cur;
    for (int bt = 0; bt < 16; ++bt) {
      for (size_t i = 0; i < n_par; ++i) x_try[i] = x[i] + step * dir[i];
      if (use_site_re) {
        for (int j = 0; j < S; ++j)
          x_try[o_lsw + j] = std::max(-4.5, std::min(2.0, x_try[o_lsw + j]));
      }
      f_new = eval_obj_grad(x_try, g_try);
      ll_new = last_data_ll;
      if (std::isfinite(f_new) && f_new <= f_cur + 1e-4 * step * dg) {
        accepted = true;
        break;
      }
      step *= 0.5;
    }
    if (!accepted) {
      if (hist_len > 0) { hist_len = 0; continue; }
      break;
    }

    // Update L-BFGS curvature pair (s, y)
    std::vector<double> s_new(n_par), y_new(n_par);
    double sy = 0., ss = 0., yy = 0.;
    for (size_t i = 0; i < n_par; ++i) {
      s_new[i] = x_try[i] - x[i];
      y_new[i] = g_try[i] - g[i];
      sy += s_new[i] * y_new[i];
      ss += s_new[i] * s_new[i];
      yy += y_new[i] * y_new[i];
    }
    if (sy > 1e-12 * std::sqrt(ss * yy)) {
      s_hist[hist_head] = std::move(s_new);
      y_hist[hist_head] = std::move(y_new);
      rho_hist[hist_head] = 1.0 / sy;
      hist_head = (hist_head + 1) % m_hist;
      if (hist_len < m_hist) hist_len++;
    }

    const double df = std::abs(f_cur - f_new);
    const double rel_df = df / std::max(1.0, std::abs(f_cur));
    x.swap(x_try);
    g.swap(g_try);
    f_cur = f_new;
    ll_cur = ll_new;
    obj_trace.push_back(ll_cur);

    g_inf = 0.;
    for (size_t i = 0; i < n_par; ++i) {
      double gi = g[i];
      if (use_site_re && i >= o_lsw && i < o_lsw + n_lsw) {
        if ((x[i] <= -4.5 + 1e-9 && gi > 0.) || (x[i] >= 2.0 - 1e-9 && gi < 0.)) gi = 0.;
      }
      g_inf = std::max(g_inf, std::abs(gi));
    }
    if (it >= 4 && rel_df < rel_tol) ++small_streak; else small_streak = 0;
    if (g_inf < grad_tol || small_streak >= 2) {
      converged = true;
    }
  }

  // Unpack updated matrices cleanly
  Rcpp::NumericMatrix B_occ(Po, S), B_time(Kt, S), B_det(Pd, S), B_phen(Kp, S);
  Rcpp::NumericVector log_sigma_w(use_site_re ? S : 0);
  Rcpp::NumericMatrix A_sp(Msp, Ksp), V_sp(S, Ksp);
  Rcpp::NumericMatrix A_st(Mst, Kst), V_st(S, Kst);
  Rcpp::NumericMatrix U_obs(N_obs, Kobs), V_obs(S, Kobs);

  if (n_Bocc) std::copy(x.begin() + o_Bocc, x.begin() + o_Bocc + n_Bocc, B_occ.begin());
  if (n_Btim) std::copy(x.begin() + o_Btim, x.begin() + o_Btim + n_Btim, B_time.begin());
  if (n_Bdet) std::copy(x.begin() + o_Bdet, x.begin() + o_Bdet + n_Bdet, B_det.begin());
  if (n_Bph)  std::copy(x.begin() + o_Bph,  x.begin() + o_Bph  + n_Bph,  B_phen.begin());
  if (n_lsw)  std::copy(x.begin() + o_lsw,  x.begin() + o_lsw  + n_lsw,  log_sigma_w.begin());
  if (n_Asp)  std::copy(x.begin() + o_Asp,  x.begin() + o_Asp  + n_Asp,  A_sp.begin());
  if (n_Vsp)  std::copy(x.begin() + o_Vsp,  x.begin() + o_Vsp  + n_Vsp,  V_sp.begin());
  if (n_Ast)  std::copy(x.begin() + o_Ast,  x.begin() + o_Ast  + n_Ast,  A_st.begin());
  if (n_Vst)  std::copy(x.begin() + o_Vst,  x.begin() + o_Vst  + n_Vst,  V_st.begin());
  if (n_Uobs) std::copy(x.begin() + o_Uobs, x.begin() + o_Uobs + n_Uobs, U_obs.begin());
  if (n_Vobs) std::copy(x.begin() + o_Vobs, x.begin() + o_Vobs + n_Vobs, V_obs.begin());

  return Rcpp::List::create(
    Rcpp::_["B_occ"] = B_occ,
    Rcpp::_["B_time"] = B_time,
    Rcpp::_["B_det"] = B_det,
    Rcpp::_["B_phen"] = B_phen,
    Rcpp::_["log_sigma_w"] = log_sigma_w,
    Rcpp::_["A_sp"] = A_sp,
    Rcpp::_["V_sp"] = V_sp,
    Rcpp::_["A_st"] = A_st,
    Rcpp::_["V_st"] = V_st,
    Rcpp::_["U_obs"] = U_obs,
    Rcpp::_["V_obs"] = V_obs,
    Rcpp::_["loglik"] = ll_cur,
    Rcpp::_["pen_obj"] = f_cur,
    Rcpp::_["grad_inf"] = g_inf,
    Rcpp::_["iters"] = it_done,
    Rcpp::_["converged"] = converged,
    Rcpp::_["trace"] = obj_trace
  );
}

// ---------------------------------------------------------------------------
// 3. Exact Joint GH-Marginalized Observed Information + Spatial-Confounding
//    Schur Complement + Site-Clustered Huber-White Sandwich Covariance
//    Covers (B_occ, B_time, B_det, B_phen) simultaneously!
// ---------------------------------------------------------------------------
// [[Rcpp::export]]
Rcpp::List occ_joint_info_cpp(
    Rcpp::IntegerMatrix any_seen,
    Rcpp::NumericMatrix Y,
    Rcpp::IntegerVector start_v,
    Rcpp::IntegerVector end_v,
    Rcpp::IntegerVector unit_site,
    Rcpp::IntegerVector unit_year,
    Rcpp::IntegerVector visit_week,
    int N_sites,
    Rcpp::NumericMatrix X_occ_site,
    Rcpp::NumericMatrix B_time_yr,
    Rcpp::NumericMatrix X_det,
    Rcpp::NumericMatrix B_phen_wk,
    Rcpp::NumericMatrix eta_occ,
    Rcpp::NumericMatrix eta_det,
    Rcpp::NumericVector sigma_w,
    Rcpp::NumericMatrix prec_occ,
    Rcpp::NumericMatrix prec_det,
    Rcpp::NumericMatrix S_time,
    Rcpp::NumericVector lam_time,
    Rcpp::NumericMatrix S_phen,
    Rcpp::NumericVector lam_phen,
    Rcpp::NumericMatrix B_sp_site,
    Rcpp::NumericMatrix S_sp,
    Rcpp::NumericVector var_sp_species,
    int ncores = 1) {
  const int U = any_seen.nrow();
  const int S = any_seen.ncol();
  const int V = Y.nrow();
  const int Po = X_occ_site.ncol();
  const int Kt = B_time_yr.ncol();
  const int Pd = X_det.ncol();
  const int Kp = B_phen_wk.ncol();
  const int Msp = B_sp_site.ncol();
  const int D = Po + Kt + Pd + Kp;
  const bool has_wk = (Kp > 0 && visit_week.size() == V);
  const bool has_sp = (Msp > 0 && S_sp.nrow() == Msp && var_sp_species.size() == S);
  const int n_thr = std::max(1, ncores);

  SiteUnits su;
  su.build(unit_site.begin(), U, N_sites);
  SparseRows sp_rows, ph_rows;
  if (has_sp) sp_rows.build(B_sp_site);
  if (has_wk) ph_rows.build(B_phen_wk);

  // Row-major copies of X_occ_site, B_time_yr, X_det
  std::vector<double> Xo_row(static_cast<size_t>(N_sites) * Po);
  for (int k = 0; k < Po; ++k)
    for (int s = 0; s < N_sites; ++s)
      Xo_row[static_cast<size_t>(s) * Po + k] = X_occ_site[static_cast<size_t>(k) * N_sites + s];
  std::vector<double> Bt_row(static_cast<size_t>(B_time_yr.nrow()) * Kt);
  for (int k = 0; k < Kt; ++k)
    for (int t = 0; t < B_time_yr.nrow(); ++t)
      Bt_row[static_cast<size_t>(t) * Kt + k] = B_time_yr[static_cast<size_t>(k) * B_time_yr.nrow() + t];
  std::vector<double> Xd_row(static_cast<size_t>(V) * Pd);
  for (int k = 0; k < Pd; ++k)
    for (int v = 0; v < V; ++v)
      Xd_row[static_cast<size_t>(v) * Pd + k] = X_det[static_cast<size_t>(k) * V + v];

  Rcpp::NumericMatrix se_obs_occ(Po, S), se_sand_occ(Po, S);
  Rcpp::NumericMatrix var_data_occ(Po, S), var_data_det(Pd, S);
  Rcpp::NumericMatrix se_obs_det(Pd, S), se_sand_det(Pd, S);
  Rcpp::NumericVector cov_occ(static_cast<size_t>(Po) * Po * S, 0.);
  Rcpp::NumericVector cov_sand_occ(static_cast<size_t>(Po) * Po * S, 0.);
  Rcpp::NumericVector cov_time_obs(static_cast<size_t>(std::max(1, Kt)) * std::max(1, Kt) * S, 0.);
  Rcpp::NumericVector cov_time_sand(static_cast<size_t>(std::max(1, Kt)) * std::max(1, Kt) * S, 0.);
  Rcpp::NumericVector cov_it_obs(static_cast<size_t>(1 + Kt) * (1 + Kt) * S, 0.);
  Rcpp::NumericVector cov_it_sand(static_cast<size_t>(1 + Kt) * (1 + Kt) * S, 0.);
  Rcpp::NumericMatrix var_time_diag(std::max(1, Kt), S), var_phen_diag(std::max(1, Kp), S);
  Rcpp::NumericMatrix h_site_marg(N_sites, S);

  const int* pSeen = any_seen.begin();
  const double* pY = Y.begin();
  const int* pSt = start_v.begin();
  const int* pEn = end_v.begin();
  const int* pUy = unit_year.begin();
  const int* pVw = has_wk ? visit_week.begin() : nullptr;
  const double* pEo = eta_occ.begin();
  const double* pEd = eta_det.begin();
  const double* pSw = sigma_w.begin();
  const double* pPro = prec_occ.begin();
  const double* pPrd = prec_det.begin();
  const double* pStm = S_time.begin();
  const double* pLtm = lam_time.begin();
  const double* pSph = S_phen.begin();
  const double* pLph = lam_phen.begin();
  const double* pSsp = S_sp.begin();
  const double* pVspS = has_sp ? var_sp_species.begin() : nullptr;

  double* p_seoo = se_obs_occ.begin();
  double* p_seso = se_sand_occ.begin();
  double* p_vdo  = var_data_occ.begin();
  double* p_vdd  = var_data_det.begin();
  double* p_seod = se_obs_det.begin();
  double* p_sesd = se_sand_det.begin();
  double* p_covo = cov_occ.begin();
  double* p_covso = cov_sand_occ.begin();
  double* p_covto = cov_time_obs.begin();
  double* p_covts = cov_time_sand.begin();
  double* p_covito = cov_it_obs.begin();
  double* p_covits = cov_it_sand.begin();
  double* p_vtd = var_time_diag.begin();
  double* p_vpd = var_phen_diag.begin();
  double* p_hsm = h_site_marg.begin();

  const int off_t = Po;
  const int off_d = Po + Kt;
  const int off_p = Po + Kt + Pd;
  const int Ddet = Pd + Kp;

#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(n_thr) if (n_thr > 1 && S >= 2)
#endif
  for (int j = 0; j < S; ++j) {
    const int* sj = pSeen + static_cast<size_t>(j) * U;
    const double* yj = pY + static_cast<size_t>(j) * V;
    const double* eoj = pEo + static_cast<size_t>(j) * U;
    const double* edj = pEd + static_cast<size_t>(j) * V;
    const double sw = (sigma_w.size() == S) ? std::max(0., pSw[j]) : 0.;
    const int Q = (sw > 1e-8) ? GH_N : 1;
    const double vsp_j = has_sp ? std::max(0., pVspS[j]) : 0.;
    const bool use_sp_j = has_sp && (vsp_j > 1e-8);

    // Precompute per-unit detection sufficient stats (independent of quadrature node q!)
    std::vector<double> Ldet(U, 0.);
    std::vector<double> gdet_u(static_cast<size_t>(U) * Ddet, 0.); // sum_v (y - p) z_v
    std::vector<double> wdet_u(static_cast<size_t>(U) * Ddet, 0.); // sum_v p z_v
    // Per-unit detection Hessian sum_v p(1-p) z_v z_v^T stored compactly
    std::vector<double> hdet_u(static_cast<size_t>(U) * Ddet * Ddet, 0.);

    std::vector<double> zv(Ddet);
    for (int u = 0; u < U; ++u) {
      const int v0 = pSt[u] - 1, v1 = pEn[u] - 1;
      double ld = 0.;
      double* gu = gdet_u.data() + static_cast<size_t>(u) * Ddet;
      double* wu = wdet_u.data() + static_cast<size_t>(u) * Ddet;
      double* hu = hdet_u.data() + static_cast<size_t>(u) * Ddet * Ddet;
      for (int v = v0; v <= v1; ++v) {
        const double yv = yj[v];
        if (!std::isfinite(yv)) continue;
        const double d = edj[v];
        const double pv = sigm(d);
        const double vp = pv * (1. - pv);
        ld += yv * d - softplus_m(d);
        zv.assign(Ddet, 0.);
        const double* xd = Xd_row.data() + static_cast<size_t>(v) * Pd;
        for (int k = 0; k < Pd; ++k) zv[k] = xd[k];
        if (has_wk) {
          const int wk = pVw[v] - 1;
          for (int p = ph_rows.ptr[wk]; p < ph_rows.ptr[wk + 1]; ++p)
            zv[Pd + ph_rows.col[p]] = ph_rows.val[p];
        }
        const double r = yv - pv;
        for (int k = 0; k < Ddet; ++k) {
          const double zk = zv[k];
          if (zk == 0.) continue;
          gu[k] += r * zk;
          wu[k] += pv * zk;
          const double vpz = vp * zk;
          for (int l = k; l < Ddet; ++l) hu[k * Ddet + l] += vpz * zv[l];
        }
      }
      Ldet[u] = ld;
    }

    std::vector<double> H_data(static_cast<size_t>(D) * D, 0.);
    std::vector<double> M_sand(static_cast<size_t>(D) * D, 0.);
    std::vector<double> H_aa(use_sp_j ? static_cast<size_t>(Msp) * Msp : 1, 0.);
    std::vector<double> H_ta(use_sp_j ? static_cast<size_t>(D) * Msp : 1, 0.);
    std::vector<double> g_site_store(use_sp_j ? static_cast<size_t>(N_sites) * D : 1, 0.);
    std::vector<double> go_site_store(use_sp_j ? static_cast<size_t>(N_sites) : 1, 0.);

    // Temporary per-site quadrature buffers
    std::vector<double> g_sq(static_cast<size_t>(Q) * D);
    std::vector<double> g_s(D), c_sq(static_cast<size_t>(Q) * D), c_s(D);
    std::vector<double> H_s(static_cast<size_t>(D) * D);
    double log_q[GH_N], pi_q[GH_N], go_sq[GH_N];
    int n_act_sites = 0;

    for (int s = 0; s < N_sites; ++s) {
      const int p0 = su.ptr[s], p1 = su.ptr[s + 1];
      if (p0 == p1) {
        p_hsm[static_cast<size_t>(j) * N_sites + s] = 0.;
        continue;
      }
      ++n_act_sites;
      const double* xs = Xo_row.data() + static_cast<size_t>(s) * Po;

      double max_lq = -std::numeric_limits<double>::infinity();
      for (int q = 0; q < Q; ++q) {
        const double shift = (Q == 1) ? 0. : (sw * GH_X[q]);
        double lq = (Q == 1) ? 0. : GH_LOGW[q];
        for (int p = p0; p < p1; ++p) {
          const int u = su.uid[p];
          const double a = eoj[u] + shift;
          if (sj[u] > 0) lq += -softplus_m(-a) + Ldet[u];
          else lq += lse2(-softplus_m(a), -softplus_m(-a) + Ldet[u]);
        }
        log_q[q] = lq;
        if (lq > max_lq) max_lq = lq;
      }
      double sum_w = 0.;
      for (int q = 0; q < Q; ++q) {
        pi_q[q] = std::exp(log_q[q] - max_lq);
        sum_w += pi_q[q];
      }
      for (int q = 0; q < Q; ++q) pi_q[q] /= sum_w;

      g_s.assign(D, 0.);
      H_s.assign(static_cast<size_t>(D) * D, 0.);
      c_s.assign(D, 0.);
      double go_bar = 0., ho_bar = 0.;

      for (int q = 0; q < Q; ++q) {
        const double shift = (Q == 1) ? 0. : (sw * GH_X[q]);
        const double wq = pi_q[q];
        double* gq = g_sq.data() + static_cast<size_t>(q) * D;
        double* cq = c_sq.data() + static_cast<size_t>(q) * D;
        std::fill(gq, gq + D, 0.);
        std::fill(cq, cq + D, 0.);
        double go_q = 0., ho_q = 0.;

        for (int p = p0; p < p1; ++p) {
          const int u = su.uid[p];
          const double aq = eoj[u] + shift;
          const double ps = sigm(aq);
          const double tq = (sj[u] > 0) ? 1.0 : sigm(aq + Ldet[u]);
          const double t1t = (sj[u] > 0) ? 0.0 : (tq * (1. - tq));
          const double hoo = ps * (1. - ps) - t1t;
          const double go_u = tq - ps;
          go_q += go_u;
          ho_q += hoo;

          const double* bt = Kt ? (Bt_row.data() + static_cast<size_t>(pUy[u] - 1) * Kt) : nullptr;
          const double* gu = gdet_u.data() + static_cast<size_t>(u) * Ddet;
          const double* wu = wdet_u.data() + static_cast<size_t>(u) * Ddet;
          const double* hu = hdet_u.data() + static_cast<size_t>(u) * Ddet * Ddet;

          // Score gq
          for (int k = 0; k < Po; ++k) gq[k] += go_u * xs[k];
          for (int k = 0; k < Kt; ++k) gq[off_t + k] += go_u * bt[k];
          for (int k = 0; k < Ddet; ++k) gq[off_d + k] += tq * gu[k];

          // Cross-curvature between site scalar spatial field w_{s,j} and theta_j
          for (int k = 0; k < Po; ++k) cq[k] += hoo * xs[k];
          for (int k = 0; k < Kt; ++k) cq[off_t + k] += hoo * bt[k];
          if (t1t > 0.) {
            for (int k = 0; k < Ddet; ++k) cq[off_d + k] += t1t * wu[k];
          }

          // Accumulate weighted conditional observed Hessian wq * H_{u,q} into upper triangle of H_s
          const double whoo = wq * hoo;
          for (int k = 0; k < Po; ++k) {
            const double xk = xs[k];
            if (xk == 0.) continue;
            const double whx = whoo * xk;
            for (int l = k; l < Po; ++l) H_s[k * D + l] += whx * xs[l];
            for (int l = 0; l < Kt; ++l) H_s[k * D + (off_t + l)] += whx * bt[l];
          }
          for (int k = 0; k < Kt; ++k) {
            const double bk = bt[k];
            if (bk == 0.) continue;
            const double whb = whoo * bk;
            for (int l = k; l < Kt; ++l) H_s[(off_t + k) * D + (off_t + l)] += whb * bt[l];
          }
          const double wtq = wq * tq;
          const double wt1t = wq * t1t;
          for (int k = 0; k < Ddet; ++k) {
            const int rk = off_d + k;
            const double wk = wu[k];
            for (int l = k; l < Ddet; ++l) {
              H_s[rk * D + (off_d + l)] += wtq * hu[k * Ddet + l] - wt1t * wk * wu[l];
            }
          }
          if (wt1t > 0.) {
            for (int k = 0; k < Po; ++k) {
              const double xk = xs[k];
              if (xk == 0.) continue;
              const double wtx = wt1t * xk;
              for (int l = 0; l < Ddet; ++l) H_s[k * D + (off_d + l)] += wtx * wu[l];
            }
            for (int k = 0; k < Kt; ++k) {
              const double bk = bt[k];
              if (bk == 0.) continue;
              const double wtb = wt1t * bk;
              for (int l = 0; l < Ddet; ++l) H_s[(off_t + k) * D + (off_d + l)] += wtb * wu[l];
            }
          }
        }
        go_sq[q] = go_q;
        go_bar += wq * go_q;
        ho_bar += wq * ho_q;
        for (int k = 0; k < D; ++k) {
          g_s[k] += wq * gq[k];
          c_s[k] += wq * cq[k];
        }
      }

      // Subtract exact between-node GH missing information for waterbody random effect r_{s,j}
      double h_site_s = ho_bar;
      if (Q > 1) {
        for (int q = 0; q < Q; ++q) {
          const double wq = pi_q[q];
          const double dgo = go_sq[q] - go_bar;
          h_site_s -= wq * dgo * dgo;
          const double* gq = g_sq.data() + static_cast<size_t>(q) * D;
          for (int k = 0; k < D; ++k) {
            const double dgk = gq[k] - g_s[k];
            c_s[k] -= wq * dgo * dgk;
            const double wdgk = wq * dgk;
            for (int l = k; l < D; ++l) H_s[k * D + l] -= wdgk * (gq[l] - g_s[l]);
          }
        }
      }
      h_site_s = std::max(0., h_site_s);
      p_hsm[static_cast<size_t>(j) * N_sites + s] = h_site_s;

      // Accumulate into species totals H_data, M_sand, H_aa, H_ta
      for (int k = 0; k < D; ++k) {
        const double gsk = g_s[k];
        for (int l = k; l < D; ++l) {
          H_data[k * D + l] += H_s[k * D + l];
          if (!use_sp_j) M_sand[k * D + l] += gsk * g_s[l];
        }
      }
      if (use_sp_j) {
        double* gs_ptr = g_site_store.data() + static_cast<size_t>(s) * D;
        for (int k = 0; k < D; ++k) gs_ptr[k] = g_s[k];
        go_site_store[s] = go_bar;
        const int bp0 = sp_rows.ptr[s], bp1 = sp_rows.ptr[s + 1];
        for (int bp = bp0; bp < bp1; ++bp) {
          const int m1 = sp_rows.col[bp];
          const double v1 = sp_rows.val[bp];
          const double hv1 = h_site_s * v1;
          for (int bq = bp; bq < bp1; ++bq)
            H_aa[m1 * Msp + sp_rows.col[bq]] += hv1 * sp_rows.val[bq];
          // H_ta is D x Msp (col-major: col m1, row k -> m1 * D + k)
          double* hta_col = H_ta.data() + static_cast<size_t>(m1) * D;
          for (int k = 0; k < D; ++k) hta_col[k] += c_s[k] * v1;
        }
      }
    }

    // Exact spatial-confounding Schur complement: H_schur = H_ta * (H_aa + (1/vsp_j) S_sp)^{-1} * H_ta^T
    // and spatial-projected site scores g_tilde_s = g_s - go_bar_s * (B_sp[s,] * Z) for unbiased sandwich
    const double df_corr = (n_act_sites > 1) ? (static_cast<double>(n_act_sites) / (n_act_sites - 1.)) : 1.0;
    std::vector<double> H_schur(static_cast<size_t>(D) * D, 0.);
    if (use_sp_j) {
      const double inv_vsp = 1.0 / vsp_j;
      for (int m = 0; m < Msp; ++m) {
        for (int l = m; l < Msp; ++l) {
          H_aa[m * Msp + l] += inv_vsp * pSsp[l * Msp + m];
          H_aa[l * Msp + m] = H_aa[m * Msp + l];
        }
        H_aa[m * Msp + m] += 1e-6;
      }
      std::vector<double> Z(static_cast<size_t>(Msp) * D, 0.);
      for (int k = 0; k < D; ++k)
        for (int m = 0; m < Msp; ++m)
          Z[static_cast<size_t>(k) * Msp + m] = H_ta[static_cast<size_t>(m) * D + k];
      bool ok_schur = chol_solve_multi(H_aa, Z, Msp, D);
      if (ok_schur) {
        for (int k = 0; k < D; ++k) {
          for (int l = k; l < D; ++l) {
            double acc = 0.;
            for (int m = 0; m < Msp; ++m)
              acc += H_ta[static_cast<size_t>(m) * D + k] * Z[static_cast<size_t>(l) * Msp + m];
            H_schur[k * D + l] = acc;
            H_schur[l * D + k] = acc;
          }
        }
      }
      // Accumulate projected site-clustered sandwich M_sand
      std::vector<double> gt(D);
      for (int s = 0; s < N_sites; ++s) {
        if (su.ptr[s] == su.ptr[s + 1]) continue;
        const double* gs_ptr = g_site_store.data() + static_cast<size_t>(s) * D;
        const double gob = go_site_store[s];
        for (int k = 0; k < D; ++k) gt[k] = gs_ptr[k];
        if (ok_schur && gob != 0.) {
          const int bp0 = sp_rows.ptr[s], bp1 = sp_rows.ptr[s + 1];
          for (int bp = bp0; bp < bp1; ++bp) {
            const int m1 = sp_rows.col[bp];
            const double bv = gob * sp_rows.val[bp];
            for (int k = 0; k < D; ++k) gt[k] -= bv * Z[static_cast<size_t>(k) * Msp + m1];
          }
        }
        for (int k = 0; k < D; ++k) {
          const double gtk = gt[k];
          for (int l = k; l < D; ++l) M_sand[k * D + l] += gtk * gt[l];
        }
      }
    }

    // Symmetrise H_data & M_sand
    for (int k = 0; k < D; ++k) {
      for (int l = k; l < D; ++l) {
        H_data[l * D + k] = H_data[k * D + l];
        M_sand[k * D + l] *= df_corr;
        M_sand[l * D + k] = M_sand[k * D + l];
      }
    }

    // Build H_unpen (data + spline smoothness - spatial Schur, WITHOUT trait/phylo prior prec_occ/det)
    // and H_pen (same + prec_occ/det)
    std::vector<double> H_unpen = H_data;
    for (size_t i = 0; i < H_unpen.size(); ++i) H_unpen[i] -= H_schur[i];
    if (Kt > 0) {
      const double lt = (lam_time.size() == S) ? pLtm[j] : pLtm[0];
      for (int k = 0; k < Kt; ++k) {
        for (int l = 0; l < Kt; ++l)
          H_unpen[(off_t + l) * D + (off_t + k)] += lt * pStm[l * Kt + k];
        H_unpen[(off_t + k) * D + (off_t + k)] += 1e-4;
      }
    }
    if (has_wk) {
      const double lp = (lam_phen.size() == S) ? pLph[j] : pLph[0];
      for (int k = 0; k < Kp; ++k) {
        for (int l = 0; l < Kp; ++l)
          H_unpen[(off_p + l) * D + (off_p + k)] += lp * pSph[l * Kp + k];
        H_unpen[(off_p + k) * D + (off_p + k)] += 1e-4;
      }
    }

    std::vector<double> H_pen = H_unpen;
    const double* pro_j = pPro + static_cast<size_t>(j) * Po;
    const double* prd_j = pPrd + static_cast<size_t>(j) * Pd;
    for (int k = 0; k < Po; ++k) {
      H_unpen[k * D + k] += 1e-3;
      H_pen[k * D + k] += pro_j[k];
    }
    for (int k = 0; k < Pd; ++k) {
      H_unpen[(off_d + k) * D + (off_d + k)] += 1e-3;
      H_pen[(off_d + k) * D + (off_d + k)] += prd_j[k];
    }

    // Invert H_unpen for unbiased data-only REML variances var_data_occ / var_data_det
    std::vector<double> Hinv_unpen, Hinv;
    if (!chol_inv_m(H_unpen, Hinv_unpen, D)) {
      // Fallback: drop Schur subtraction if non-SPD
      H_unpen = H_data;
      for (int k = 0; k < D; ++k) H_unpen[k * D + k] += 1e-2;
      if (!chol_inv_m(H_unpen, Hinv_unpen, D)) {
        Hinv_unpen.assign(static_cast<size_t>(D) * D, 0.);
        for (int k = 0; k < D; ++k) Hinv_unpen[k * D + k] = 1.0 / std::max(1e-3, H_unpen[k * D + k]);
      }
    }
    for (int k = 0; k < Po; ++k)
      p_vdo[static_cast<size_t>(j) * Po + k] = std::max(1e-6, Hinv_unpen[k * D + k]);
    for (int k = 0; k < Pd; ++k)
      p_vdd[static_cast<size_t>(j) * Pd + k] = std::max(1e-6, Hinv_unpen[(off_d + k) * D + (off_d + k)]);

    // Invert H_pen for calibrated observed-info & sandwich covariances
    if (!chol_inv_m(H_pen, Hinv, D)) {
      H_pen = H_data;
      for (int k = 0; k < Po; ++k) H_pen[k * D + k] += std::max(1e-3, pro_j[k]);
      for (int k = 0; k < Pd; ++k) H_pen[(off_d + k) * D + (off_d + k)] += std::max(1e-3, prd_j[k]);
      if (Kt > 0) {
        const double lt = (lam_time.size() == S) ? pLtm[j] : pLtm[0];
        for (int k = 0; k < Kt; ++k)
          for (int l = 0; l < Kt; ++l) H_pen[(off_t + l) * D + (off_t + k)] += lt * pStm[l * Kt + k];
      }
      if (has_wk) {
        const double lp = (lam_phen.size() == S) ? pLph[j] : pLph[0];
        for (int k = 0; k < Kp; ++k)
          for (int l = 0; l < Kp; ++l) H_pen[(off_p + l) * D + (off_p + k)] += lp * pSph[l * Kp + k];
      }
      if (!chol_inv_m(H_pen, Hinv, D)) {
        Hinv.assign(static_cast<size_t>(D) * D, 0.);
        for (int k = 0; k < D; ++k) Hinv[k * D + k] = 1.0 / std::max(1e-3, H_pen[k * D + k]);
      }
    }

    // Sandwich Vsand = Hinv * M_sand * Hinv
    std::vector<double> HM(static_cast<size_t>(D) * D, 0.), Vsand(static_cast<size_t>(D) * D, 0.);
    for (int i = 0; i < D; ++i)
      for (int k = 0; k < D; ++k) {
        double hik = Hinv[k * D + i];
        if (hik == 0.) continue;
        for (int l = 0; l < D; ++l) HM[l * D + i] += hik * M_sand[l * D + k];
      }
    for (int i = 0; i < D; ++i)
      for (int k = 0; k < D; ++k) {
        double hmik = HM[k * D + i];
        if (hmik == 0.) continue;
        for (int l = 0; l < D; ++l) Vsand[l * D + i] += hmik * Hinv[l * D + k];
      }

    // Store occupancy, detection, temporal, and (intercept + temporal) blocks
    for (int k = 0; k < Po; ++k) {
      p_seoo[static_cast<size_t>(j) * Po + k] = std::sqrt(std::max(0., Hinv[k * D + k]));
      p_seso[static_cast<size_t>(j) * Po + k] = std::sqrt(std::max(0., Vsand[k * D + k]));
      for (int l = 0; l < Po; ++l) {
        p_covo[static_cast<size_t>(j) * Po * Po + l * Po + k] = Hinv[l * D + k];
        p_covso[static_cast<size_t>(j) * Po * Po + l * Po + k] = Vsand[l * D + k];
      }
    }
    for (int k = 0; k < Pd; ++k) {
      p_seod[static_cast<size_t>(j) * Pd + k] = std::sqrt(std::max(0., Hinv[(off_d + k) * D + (off_d + k)]));
      p_sesd[static_cast<size_t>(j) * Pd + k] = std::sqrt(std::max(0., Vsand[(off_d + k) * D + (off_d + k)]));
    }
    if (Kt > 0) {
      for (int k = 0; k < Kt; ++k) {
        p_vtd[static_cast<size_t>(j) * Kt + k] = std::max(0., Hinv[(off_t + k) * D + (off_t + k)]);
        for (int l = 0; l < Kt; ++l) {
          p_covto[static_cast<size_t>(j) * Kt * Kt + l * Kt + k] = Hinv[(off_t + l) * D + (off_t + k)];
          p_covts[static_cast<size_t>(j) * Kt * Kt + l * Kt + k] = Vsand[(off_t + l) * D + (off_t + k)];
        }
      }
      // (Intercept, B_time) joint (1 + Kt) x (1 + Kt) block for exact predict_trends() bands!
      const int K1 = 1 + Kt;
      std::vector<int> idx_it(K1);
      idx_it[0] = 0;
      for (int k = 0; k < Kt; ++k) idx_it[1 + k] = off_t + k;
      for (int a = 0; a < K1; ++a)
        for (int b = 0; b < K1; ++b) {
          p_covito[static_cast<size_t>(j) * K1 * K1 + b * K1 + a] = Hinv[idx_it[b] * D + idx_it[a]];
          p_covits[static_cast<size_t>(j) * K1 * K1 + b * K1 + a] = Vsand[idx_it[b] * D + idx_it[a]];
        }
    }
    if (Kp > 0) {
      for (int k = 0; k < Kp; ++k)
        p_vpd[static_cast<size_t>(j) * Kp + k] = std::max(0., Hinv[(off_p + k) * D + (off_p + k)]);
    }
  }

  return Rcpp::List::create(
    Rcpp::_["se_obs_occ"] = se_obs_occ,
    Rcpp::_["se_sand_occ"] = se_sand_occ,
    Rcpp::_["var_data_occ"] = var_data_occ,
    Rcpp::_["var_data_det"] = var_data_det,
    Rcpp::_["se_obs_det"] = se_obs_det,
    Rcpp::_["se_sand_det"] = se_sand_det,
    Rcpp::_["cov_occ"] = cov_occ,
    Rcpp::_["cov_sand_occ"] = cov_sand_occ,
    Rcpp::_["cov_time_obs"] = cov_time_obs,
    Rcpp::_["cov_time_sand"] = cov_time_sand,
    Rcpp::_["cov_it_obs"] = cov_it_obs,
    Rcpp::_["cov_it_sand"] = cov_it_sand,
    Rcpp::_["var_time_diag"] = var_time_diag,
    Rcpp::_["var_phen_diag"] = var_phen_diag,
    Rcpp::_["h_site_marg"] = h_site_marg
  );
}

// ---------------------------------------------------------------------------
// 4. Exact Fellner-Schall / Wood REML Smoothness Update for Spatial Basis Factors
//    Estimates per-factor smoothness lambda_sp[d] (controlling spatial length-scale!)
// ---------------------------------------------------------------------------
// [[Rcpp::export]]
Rcpp::List spatial_reml_update_cpp(
    Rcpp::NumericMatrix h_site_marg,
    Rcpp::NumericMatrix B_sp_site,
    Rcpp::NumericMatrix S_sp,
    Rcpp::NumericMatrix A_sp,
    Rcpp::NumericMatrix V_sp,
    Rcpp::NumericVector lam_sp) {
  const int N_sites = B_sp_site.nrow();
  const int M = B_sp_site.ncol();
  const int S = V_sp.nrow();
  const int K = V_sp.ncol();
  Rcpp::NumericVector lam_new(K), edf_out(K);
  if (K == 0 || M == 0) {
    return Rcpp::List::create(Rcpp::_["lam_sp"] = lam_new, Rcpp::_["edf"] = edf_out);
  }
  SparseRows sp_rows;
  sp_rows.build(B_sp_site);
  const double* pHsm = h_site_marg.begin();
  const double* pSsp = S_sp.begin();
  const double* pA = A_sp.begin();
  const double* pV = V_sp.begin();

  for (int d = 0; d < K; ++d) {
    const double lam = (lam_sp.size() == K) ? lam_sp[d] : lam_sp[0];
    const double* ad = pA + static_cast<size_t>(d) * M;
    const double* vd = pV + static_cast<size_t>(d) * S;

    std::vector<double> ws(N_sites, 0.);
    for (int j = 0; j < S; ++j) {
      const double v2 = vd[j] * vd[j];
      if (v2 <= 0.) continue;
      const double* hj = pHsm + static_cast<size_t>(j) * N_sites;
      for (int s = 0; s < N_sites; ++s) ws[s] += hj[s] * v2;
    }

    std::vector<double> H(static_cast<size_t>(M) * M, 0.), Hinv;
    for (int s = 0; s < N_sites; ++s) {
      const double w = ws[s];
      if (w <= 0.) continue;
      const int p0 = sp_rows.ptr[s], p1 = sp_rows.ptr[s + 1];
      for (int p = p0; p < p1; ++p) {
        const int m1 = sp_rows.col[p];
        const double wv1 = w * sp_rows.val[p];
        for (int q = p; q < p1; ++q) H[m1 * M + sp_rows.col[q]] += wv1 * sp_rows.val[q];
      }
    }
    for (int m = 0; m < M; ++m) {
      for (int l = m; l < M; ++l) {
        H[m * M + l] += lam * pSsp[l * M + m];
        H[l * M + m] = H[m * M + l];
      }
      H[m * M + m] += 1e-6;
    }

    double qf = 0.;
    for (int m = 0; m < M; ++m) {
      double sa = 0.;
      for (int l = 0; l < M; ++l) sa += pSsp[l * M + m] * ad[l];
      qf += ad[m] * sa;
    }

    double tr_SHinv = 0.;
    if (chol_inv_m(H, Hinv, M)) {
      for (int m = 0; m < M; ++m)
        for (int l = 0; l < M; ++l)
          tr_SHinv += pSsp[l * M + m] * Hinv[m * M + l];
    }
    // Fellner-Schall REML update: edf = M - lam * tr(S * H^{-1}), lam_new = edf / qf
    const double edf = std::max(1.0, static_cast<double>(M) - lam * tr_SHinv);
    edf_out[d] = edf;
    lam_new[d] = std::max(0.01, std::min(500.0, edf / std::max(1e-4, qf)));
  }

  return Rcpp::List::create(Rcpp::_["lam_sp"] = lam_new, Rcpp::_["edf"] = edf_out);
}

// ---------------------------------------------------------------------------
// 5. Standard JSDM Covariance with Spatial-Confounding Schur Complement &
//    Laplace Marginalization of Unstructured Latent Variance
// ---------------------------------------------------------------------------
// [[Rcpp::export]]
Rcpp::List glm_schur_cov_cpp(
    Rcpp::NumericMatrix Y,
    Rcpp::NumericMatrix W,
    Rcpp::NumericMatrix X,
    Rcpp::NumericMatrix eta,
    Rcpp::NumericMatrix prec_diag,
    Rcpp::NumericMatrix B_sp,
    Rcpp::NumericMatrix S_sp,
    Rcpp::NumericVector var_sp_species,
    Rcpp::NumericVector var_unstr_species,
    int fam_id = 1,
    double theta = 1.0,
    int ncores = 1) {
  const int N = Y.nrow();
  const int S = Y.ncol();
  const int P = X.ncol();
  const int Msp = B_sp.ncol();
  const bool has_sp = (Msp > 0 && B_sp.nrow() == N && S_sp.nrow() == Msp && var_sp_species.size() == S);
  const bool single_W = (W.nrow() == 1 && W.ncol() == 1);
  const double W_scalar = single_W ? W[0] : 1.0;
  const int n_thr = std::max(1, ncores);

  SparseRows sp_rows;
  if (has_sp) sp_rows.build(B_sp);

  Rcpp::NumericMatrix se_obs(P, S), se_sand(P, S), var_data(P, S);
  Rcpp::NumericVector cov_obs(static_cast<size_t>(P) * P * S, 0.);
  Rcpp::NumericVector cov_sand(static_cast<size_t>(P) * P * S, 0.);

  const double* pY = Y.begin();
  const double* pW = W.begin();
  const double* pX = X.begin();
  const double* pEta = eta.begin();
  const double* pPr = prec_diag.begin();
  const double* pSsp = S_sp.begin();
  const double* pVsp = has_sp ? var_sp_species.begin() : nullptr;
  const double* pVun = var_unstr_species.begin();

  double* p_seo = se_obs.begin();
  double* p_ses = se_sand.begin();
  double* p_vd  = var_data.begin();
  double* p_co  = cov_obs.begin();
  double* p_cs  = cov_sand.begin();

#ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(n_thr) if (n_thr > 1 && S >= 2)
#endif
  for (int j = 0; j < S; ++j) {
    const double* yj = pY + static_cast<size_t>(j) * N;
    const double* wj = single_W ? nullptr : (pW + static_cast<size_t>(j) * N);
    const double* ej = pEta + static_cast<size_t>(j) * N;
    const double* pj = pPr + static_cast<size_t>(j) * P;
    const double vsp_j = has_sp ? std::max(0., pVsp[j]) : 0.;
    const double vun_j = (var_unstr_species.size() == S) ? std::max(0., pVun[j]) : 0.;
    const bool use_sp_j = has_sp && (vsp_j > 1e-8);

    std::vector<double> H(static_cast<size_t>(P) * P, 0.), M(static_cast<size_t>(P) * P, 0.);
    std::vector<double> H_aa(use_sp_j ? static_cast<size_t>(Msp) * Msp : 1, 0.);
    std::vector<double> H_xa(use_sp_j ? static_cast<size_t>(P) * Msp : 1, 0.);
    std::vector<double> gi(P);
    int n_act = 0;

    for (int i = 0; i < N; ++i) {
      const double wi = single_W ? W_scalar : wj[i];
      if (wi <= 0. || !std::isfinite(yj[i])) continue;
      ++n_act;
      const double e = std::max(-20., std::min(20., ej[i]));
      double grad = 0., hess = 0.;
      if (fam_id == 0) {
        grad = yj[i] - e; hess = 1.;
      } else if (fam_id == 1) {
        double p = sigm(e); grad = yj[i] - p; hess = std::max(1e-7, p * (1. - p));
      } else if (fam_id == 2) {
        double mu = std::exp(e); grad = yj[i] - mu; hess = std::max(1e-7, mu);
      } else if (fam_id == 3) {
        double mu = std::exp(e);
        double d = theta + mu;
        grad = theta * (yj[i] - mu) / d;
        hess = std::max(1e-7, theta * mu / d);
      } else {
        double invm = std::exp(-e);
        grad = yj[i] * invm - 1.; hess = 1.;
      }
      // Marginalise unstructured latent variance r_i ~ N(0, vun_j): h_marg = h / (1 + h * vun_j)
      const double wh_raw = wi * hess;
      const double wh = wh_raw / (1.0 + wh_raw * vun_j);
      const double wg = wi * grad / (1.0 + wh_raw * vun_j);

      for (int k = 0; k < P; ++k) {
        const double xk = pX[static_cast<size_t>(k) * N + i];
        gi[k] = wg * xk;
        for (int l = k; l < P; ++l) H[k * P + l] += wh * xk * pX[static_cast<size_t>(l) * N + i];
      }
      for (int k = 0; k < P; ++k)
        for (int l = k; l < P; ++l) M[k * P + l] += gi[k] * gi[l];

      if (use_sp_j) {
        const int p0 = sp_rows.ptr[i], p1 = sp_rows.ptr[i + 1];
        for (int p = p0; p < p1; ++p) {
          const int m1 = sp_rows.col[p];
          const double v1 = sp_rows.val[p];
          const double whv1 = wh * v1;
          for (int q = p; q < p1; ++q) H_aa[m1 * Msp + sp_rows.col[q]] += whv1 * sp_rows.val[q];
          double* hxa_col = H_xa.data() + static_cast<size_t>(m1) * P;
          for (int k = 0; k < P; ++k) hxa_col[k] += whv1 * pX[static_cast<size_t>(k) * N + i];
        }
      }
    }

    const double dfc = (n_act > 1) ? (static_cast<double>(n_act) / (n_act - 1.)) : 1.0;
    for (int k = 0; k < P; ++k) {
      for (int l = k; l < P; ++l) {
        H[l * P + k] = H[k * P + l];
        M[k * P + l] *= dfc;
        M[l * P + k] = M[k * P + l];
      }
    }

    if (use_sp_j) {
      const double inv_vsp = 1.0 / vsp_j;
      for (int m = 0; m < Msp; ++m) {
        for (int l = m; l < Msp; ++l) {
          H_aa[m * Msp + l] += inv_vsp * pSsp[l * Msp + m];
          H_aa[l * Msp + m] = H_aa[m * Msp + l];
        }
        H_aa[m * Msp + m] += 1e-6;
      }
      std::vector<double> Z(static_cast<size_t>(Msp) * P, 0.);
      for (int k = 0; k < P; ++k)
        for (int m = 0; m < Msp; ++m)
          Z[static_cast<size_t>(k) * Msp + m] = H_xa[static_cast<size_t>(m) * P + k];
      if (chol_solve_multi(H_aa, Z, Msp, P)) {
        for (int k = 0; k < P; ++k)
          for (int l = k; l < P; ++l) {
            double acc = 0.;
            for (int m = 0; m < Msp; ++m) acc += H_xa[static_cast<size_t>(m) * P + k] * Z[static_cast<size_t>(l) * Msp + m];
            H[k * P + l] -= acc;
            if (l != k) H[l * P + k] -= acc;
          }
      }
    }

    std::vector<double> H_unpen = H, H_pen = H;
    for (int k = 0; k < P; ++k) {
      H_unpen[k * P + k] += 1e-3;
      H_pen[k * P + k] += pj[k];
    }
    std::vector<double> Hinv_u, Hinv;
    if (!chol_inv_m(H_unpen, Hinv_u, P)) {
      Hinv_u.assign(static_cast<size_t>(P) * P, 0.);
      for (int k = 0; k < P; ++k) Hinv_u[k * P + k] = 1.0 / std::max(1e-3, H_unpen[k * P + k]);
    }
    for (int k = 0; k < P; ++k) p_vd[static_cast<size_t>(j) * P + k] = std::max(1e-6, Hinv_u[k * P + k]);

    if (!chol_inv_m(H_pen, Hinv, P)) {
      Hinv.assign(static_cast<size_t>(P) * P, 0.);
      for (int k = 0; k < P; ++k) Hinv[k * P + k] = 1.0 / std::max(1e-3, H_pen[k * P + k]);
    }
    std::vector<double> HM(static_cast<size_t>(P) * P, 0.), Vsand(static_cast<size_t>(P) * P, 0.);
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
    Rcpp::_["var_data"] = var_data,
    Rcpp::_["cov_obs"] = cov_obs,
    Rcpp::_["cov_sand"] = cov_sand
  );
}
