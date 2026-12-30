// [[Rcpp::plugins(cpp17)]]
// [[Rcpp::plugins(openmp)]]
#include <Rcpp.h>
#include <cmath>
#include <algorithm>
#include <vector>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace {

constexpr double PI_VAL = 3.14159265358979323846;

inline double clamp_val(double x, double lo, double hi) {
  return x < lo ? lo : (x > hi ? hi : x);
}

// 7-point standard normal Gauss-Hermite nodes & weights (exact up to deg 13).
// Centered on exact conjugate longitudinal posterior N(b_hat_i, V_hat_i),
// giving 49 exact 2-D adaptive GH nodes invariant to visit count or tiny sigma!
static const double GH7_X[7] = {
  -3.750439717725742, -2.366759410734541, -1.154405394739968,
   0.0,
   1.154405394739968,  2.366759410734541,  3.750439717725742
};
static const double GH7_W[7] = {
  5.48268855972222e-4, 3.07571239675859e-2, 2.40123178605013e-1,
  4.57142857142857e-1,
  2.40123178605013e-1, 3.07571239675859e-2, 5.48268855972222e-4
};

// Overflow-safe exact integral I = int_{a}^{b} exp(c0 + c1 * t) dt
// and its exact partial derivatives dI/dc0 and dI/dc1
inline void exact_exp_integral(double a, double b, double c0, double c1,
                               double& I_val, double& dI_dc0, double& dI_dc1) {
  double dt = b - a;
  if (dt <= 0.0) { I_val = 0.0; dI_dc0 = 0.0; dI_dc1 = 0.0; return; }
  double ea = clamp_val(c0 + c1 * a, -30.0, 20.0);
  double eb = clamp_val(c0 + c1 * b, -30.0, 20.0);
  double u = eb - ea;
  if (std::fabs(u) < 1e-4) {
    double exp_ea = std::exp(ea);
    double f0 = 1.0 + 0.5 * u + u * u / 6.0 + u * u * u / 24.0;
    double df0_du = 0.5 + u / 3.0 + u * u / 8.0;
    I_val = exp_ea * dt * f0;
    dI_dc0 = I_val;
    dI_dc1 = exp_ea * dt * (a * f0 + dt * df0_du);
  } else {
    double exp_ea = std::exp(ea);
    double exp_eb = std::exp(eb);
    double c1_safe = u / dt;
    I_val = (exp_eb - exp_ea) / c1_safe;
    dI_dc0 = I_val;
    dI_dc1 = ((b * exp_eb - a * exp_ea) - I_val) / c1_safe;
  }
}

struct JointLayout {
  int M, P_long, K_risk, J_int, P_surv;
  bool use_slope_assoc;
  int assoc_type; // 0 = current_value (m_i1(t) = mu_i1(t) + b0 + b1*t), 1 = shared_re (b0 + b1*t)
  std::vector<int> off_beta, off_lsig, off_gam0, off_gam1;
  int off_L;
  std::vector<int> off_lh0, off_phi, off_aval, off_aslp;
  int dim;

  void build(int M_, int Pl_, int Kr_, int Ji_, int Ps_, bool use_slp_, int atype_) {
    M = M_; P_long = Pl_; K_risk = Kr_; J_int = Ji_; P_surv = Ps_;
    use_slope_assoc = use_slp_;
    assoc_type = atype_;
    off_beta.resize(M); off_lsig.resize(M); off_gam0.assign(M, -1); off_gam1.assign(M, -1);
    int d = 0;
    for (int m = 0; m < M; ++m) {
      off_beta[m] = d; d += P_long;
      off_lsig[m] = d; d += 1;
      if (m >= 1) {
        off_gam0[m] = d; d += 1;
        off_gam1[m] = d; d += 1;
      }
    }
    off_L = d; d += 3; // log_L00, L10, log_L11
    off_lh0.resize(K_risk); off_phi.resize(K_risk);
    off_aval.resize(K_risk); off_aslp.assign(K_risk, -1);
    for (int k = 0; k < K_risk; ++k) {
      off_lh0[k] = d; d += J_int;
      off_phi[k] = d; d += P_surv;
      off_aval[k] = d; d += 1;
      if (use_slope_assoc) { off_aslp[k] = d; d += 1; }
    }
    dim = d;
  }
};

// Exact Gaussian-conjugate adaptive 2-D Gauss-Hermite marginal log-likelihood &
// exact Fisher-identity analytical gradient across all N patients
void eval_joint_fg(
    const std::vector<double>& theta,
    const JointLayout& lay,
    int N,
    const int* row_start, const int* row_end,
    const double* t_long, const double* X_long, const double* Y_long, int N_obs,
    const double* X_long_base, // N x P_long (patient baseline values of X_long; col 0=1, col 1=0)
    const double* T_surv, const int* status, const double* W_surv,
    const double* knots,
    double lam_h0_smooth, double lam_ridge,
    bool fix_alpha,
    double& pen_f_out, std::vector<double>& g_out,
    double& raw_ll_out, std::vector<double>& subj_ll_out,
    std::vector<double>* cond_surv_ll_out, // optional N-vector log p(T_i, d_i | y_i)
    std::vector<double>* score_mat_out, // optional N x dim per-subject score matrix
    std::vector<double>* ranef_out,     // optional N x 2 posterior mean E[b_i | Y_i, T_i, d_i]
    int ncores) {

  const int D = lay.dim;
  const int M = lay.M, Pl = lay.P_long, Kr = lay.K_risk, Ji = lay.J_int, Ps = lay.P_surv;
  g_out.assign(D, 0.0);
  subj_ll_out.assign(N, 0.0);
  if (cond_surv_ll_out) cond_surv_ll_out->assign(N, 0.0);
  if (score_mat_out) score_mat_out->assign(static_cast<size_t>(N) * D, 0.0);
  if (ranef_out) ranef_out->assign(static_cast<size_t>(N) * 2, 0.0);

  double l00 = clamp_val(theta[lay.off_L], -5.0, 3.0);
  double L00 = std::exp(l00);
  double L10 = clamp_val(theta[lay.off_L + 1], -5.0, 5.0);
  double l11 = clamp_val(theta[lay.off_L + 2], -5.0, 3.0);
  double L11 = std::exp(l11);

  // Prior precision D^{-1} = L^{-T} L^{-1}
  double invL00 = 1.0 / L00;
  double invL11 = 1.0 / L11;
  double r10 = L10 * invL11;
  double Dinv00 = invL00 * invL00 * (1.0 + r10 * r10);
  double Dinv01 = -L10 * invL00 * invL11 * invL11;
  double Dinv11 = invL11 * invL11;
  double half_logdetD = l00 + l11;

  double qx0[49], qx1[49], qlogw[49];
  for (int a = 0; a < 7; ++a) {
    for (int b = 0; b < 7; ++b) {
      int q = a * 7 + b;
      qx0[q] = GH7_X[a];
      qx1[q] = GH7_X[b];
      qlogw[q] = std::log(GH7_W[a] * GH7_W[b]);
    }
  }

  std::vector<double> gam0(M, 1.0), gam1(M, 1.0), inv_sig2(M), log_sig(M);
  for (int m = 0; m < M; ++m) {
    log_sig[m] = clamp_val(theta[lay.off_lsig[m]], -4.0, 4.0);
    inv_sig2[m] = std::exp(-2.0 * log_sig[m]);
    if (m >= 1) {
      gam0[m] = theta[lay.off_gam0[m]];
      gam1[m] = theta[lay.off_gam1[m]];
    }
  }

  int n_thr = 1;
  #ifdef _OPENMP
  n_thr = std::max(1, ncores);
  #endif
  std::vector<std::vector<double>> g_thr(n_thr, std::vector<double>(D, 0.0));

  #ifdef _OPENMP
  #pragma omp parallel num_threads(n_thr)
  #endif
  {
    int tid = 0;
    #ifdef _OPENMP
    tid = omp_get_thread_num();
    #endif
    auto& gloc = g_thr[tid];

    double ll_q[49], b0_q[49], b1_q[49];
    std::vector<double> g_q(49 * D);
    std::vector<double> base_lin_k(Kr);

    #ifdef _OPENMP
    #pragma omp for schedule(static)
    #endif
    for (int i = 0; i < N; ++i) {
      int rs = row_start[i], re = row_end[i];
      int n_i = re - rs;
      double Ti = T_surv[i];
      int ev = status[i];

      for (int k = 0; k < Kr; ++k) {
        double wp = 0.0;
        for (int p = 0; p < Ps; ++p) wp += W_surv[i + p * N] * theta[lay.off_phi[k] + p];
        base_lin_k[k] = wp;
      }

      // Current-value baseline fixed part for primary biomarker m = 0
      double mu0_base = 0.0, mu1_base = 0.0;
      if (lay.assoc_type == 0) {
        const int ob0 = lay.off_beta[0];
        mu0_base = theta[ob0]; // intercept
        if (Pl >= 2) mu1_base = theta[ob0 + 1]; // time slope
        for (int p = 2; p < Pl; ++p) {
          mu0_base += X_long_base[i + static_cast<size_t>(p) * N] * theta[ob0 + p];
        }
      }

      // Exact conjugate longitudinal posterior p(b_i | y_i) = N(b_hat, V_hat)
      std::vector<double> r0(static_cast<size_t>(n_i) * M, 0.0);
      std::vector<uint8_t> obs_y(static_cast<size_t>(n_i) * M, 0);
      double Lam00 = Dinv00, Lam01 = Dinv01, Lam11 = Dinv11;
      double h0 = 0.0, h1 = 0.0;
      double sum_ll_r0 = 0.0;

      for (int o = 0; o < n_i; ++o) {
        int idx = rs + o;
        double t_o = t_long[idx];
        for (int m = 0; m < M; ++m) {
          double y = Y_long[idx + static_cast<size_t>(m) * N_obs];
          if (std::isnan(y)) continue;
          obs_y[o * M + m] = 1;
          double xb = 0.0;
          const int ob = lay.off_beta[m];
          for (int p = 0; p < Pl; ++p) xb += X_long[idx + static_cast<size_t>(p) * N_obs] * theta[ob + p];
          double r = y - xb;
          r0[o * M + m] = r;
          double is2 = inv_sig2[m];
          double g0m = gam0[m], g1m = gam1[m] * t_o;
          Lam00 += is2 * g0m * g0m;
          Lam01 += is2 * g0m * g1m;
          Lam11 += is2 * g1m * g1m;
          h0 += is2 * r * g0m;
          h1 += is2 * r * g1m;
          sum_ll_r0 += -0.5 * (std::log(2.0 * PI_VAL) + 2.0 * log_sig[m] + r * r * is2);
        }
      }

      double detLam = std::max(1e-30, Lam00 * Lam11 - Lam01 * Lam01);
      double inv_det = 1.0 / detLam;
      double V00 = Lam11 * inv_det;
      double V01 = -Lam01 * inv_det;
      double V11 = Lam00 * inv_det;
      double bh0 = V00 * h0 + V01 * h1;
      double bh1 = V01 * h0 + V11 * h1;

      double C00 = std::sqrt(std::max(1e-18, V00));
      double C10 = V01 / C00;
      double C11 = std::sqrt(std::max(1e-18, V11 - C10 * C10));

      // Exact marginal longitudinal log-likelihood log p(y_i)
      double log_py = sum_ll_r0 - half_logdetD - 0.5 * std::log(detLam) + 0.5 * (h0 * bh0 + h1 * bh1);

      double max_lw = -1e300;
      for (int q = 0; q < 49; ++q) {
        double* gq = g_q.data() + q * D;
        std::fill(gq, gq + D, 0.0);

        double b0 = bh0 + C00 * qx0[q];
        double b1 = bh1 + C10 * qx0[q] + C11 * qx1[q];
        b0_q[q] = b0;
        b1_q[q] = b1;

        // 1. Complete-data longitudinal gradient d log p(y_i | b_q) / d theta
        for (int o = 0; o < n_i; ++o) {
          int idx = rs + o;
          double t_o = t_long[idx];
          for (int m = 0; m < M; ++m) {
            if (!obs_y[o * M + m]) continue;
            double diff = r0[o * M + m] - (gam0[m] * b0 + gam1[m] * b1 * t_o);
            double is2 = inv_sig2[m];
            double g_eta = diff * is2;
            const int ob = lay.off_beta[m];
            for (int p = 0; p < Pl; ++p) {
              gq[ob + p] += g_eta * X_long[idx + static_cast<size_t>(p) * N_obs];
            }
            gq[lay.off_lsig[m]] += diff * diff * is2 - 1.0;
            if (m >= 1) {
              gq[lay.off_gam0[m]] += g_eta * b0;
              gq[lay.off_gam1[m]] += g_eta * b1 * t_o;
            }
          }
        }

        // 2. Complete-data prior gradient d log p(b_q | L) / d (l00, L10, l11)
        double z0 = b0 * invL00;
        double z1 = (b1 - L10 * z0) * invL11;
        gq[lay.off_L]     += -1.0 + z0 * z0 - z1 * r10 * z0;
        gq[lay.off_L + 1] +=  z1 * z0 * invL11;
        gq[lay.off_L + 2] += -1.0 + z1 * z1;

        // 3. Survival / competing-risks log-likelihood & exact gradient
        double m0_i = (lay.assoc_type == 0) ? (mu0_base + b0) : b0;
        double m1_i = (lay.assoc_type == 0) ? (mu1_base + b1) : b1;
        double ll_surv = 0.0;

        for (int k = 0; k < Kr; ++k) {
          double av = fix_alpha ? 0.0 : theta[lay.off_aval[k]];
          double as = (lay.use_slope_assoc && !fix_alpha) ? theta[lay.off_aslp[k]] : 0.0;
          double wp = base_lin_k[k];
          double c_const = wp + av * m0_i + as * m1_i;
          double c_slope = av * m1_i;

          if (ev == k + 1) {
            int j_ev = Ji - 1;
            for (int j = 0; j < Ji; ++j) {
              if (Ti <= knots[j + 1] || j == Ji - 1) { j_ev = j; break; }
            }
            double lh_ev = clamp_val(theta[lay.off_lh0[k] + j_ev], -15.0, 10.0);
            ll_surv += lh_ev + c_const + c_slope * Ti;
            gq[lay.off_lh0[k] + j_ev] += 1.0;
            for (int p = 0; p < Ps; ++p) gq[lay.off_phi[k] + p] += W_surv[i + p * N];
            if (!fix_alpha) {
              gq[lay.off_aval[k]] += m0_i + m1_i * Ti;
              if (lay.use_slope_assoc) gq[lay.off_aslp[k]] += m1_i;
              if (lay.assoc_type == 0) {
                const int ob0 = lay.off_beta[0];
                gq[ob0] += av;
                if (Pl >= 2) gq[ob0 + 1] += av * Ti + as;
                for (int p = 2; p < Pl; ++p) gq[ob0 + p] += av * X_long_base[i + static_cast<size_t>(p) * N];
              }
            }
          }

          double dH_dc0_tot = 0.0, dH_dc1_tot = 0.0;
          for (int j = 0; j < Ji; ++j) {
            double a_t = knots[j];
            if (a_t >= Ti) break;
            double b_t = (j == Ji - 1) ? Ti : std::min(Ti, knots[j + 1]);
            double lhj = clamp_val(theta[lay.off_lh0[k] + j], -15.0, 10.0);
            double I_j, dI_c0, dI_c1;
            exact_exp_integral(a_t, b_t, lhj + c_const, c_slope, I_j, dI_c0, dI_c1);
            ll_surv -= I_j;
            gq[lay.off_lh0[k] + j] -= dI_c0;
            dH_dc0_tot += dI_c0;
            dH_dc1_tot += dI_c1;
          }
          for (int p = 0; p < Ps; ++p) gq[lay.off_phi[k] + p] -= dH_dc0_tot * W_surv[i + p * N];
          if (!fix_alpha) {
            gq[lay.off_aval[k]] -= dH_dc0_tot * m0_i + dH_dc1_tot * m1_i;
            if (lay.use_slope_assoc) gq[lay.off_aslp[k]] -= dH_dc0_tot * m1_i;
            if (lay.assoc_type == 0) {
              const int ob0 = lay.off_beta[0];
              gq[ob0] -= dH_dc0_tot * av;
              if (Pl >= 2) gq[ob0 + 1] -= dH_dc0_tot * as + dH_dc1_tot * av;
              for (int p = 2; p < Pl; ++p) gq[ob0 + p] -= dH_dc0_tot * av * X_long_base[i + static_cast<size_t>(p) * N];
            }
          }
        }

        ll_q[q] = qlogw[q] + ll_surv;
        if (ll_q[q] > max_lw) max_lw = ll_q[q];
      }

      double sum_w = 0.0;
      double pi_q[49];
      for (int q = 0; q < 49; ++q) {
        double wv = std::exp(std::max(-700.0, ll_q[q] - max_lw));
        pi_q[q] = wv;
        sum_w += wv;
      }
      double cond_s_ll = max_lw + std::log(std::max(1e-300, sum_w));
      subj_ll_out[i] = log_py + cond_s_ll;
      if (cond_surv_ll_out) (*cond_surv_ll_out)[i] = cond_s_ll;
      double inv_sw = 1.0 / std::max(1e-300, sum_w);

      double* sm_i = score_mat_out ? (score_mat_out->data() + static_cast<size_t>(i) * D) : nullptr;
      for (int d = 0; d < D; ++d) {
        double acc = 0.0;
        for (int q = 0; q < 49; ++q) acc += pi_q[q] * g_q[q * D + d];
        double gd = acc * inv_sw;
        gloc[d] -= gd;
        if (sm_i) sm_i[d] = gd;
      }
      if (ranef_out) {
        double eb0 = 0.0, eb1 = 0.0;
        for (int q = 0; q < 49; ++q) {
          eb0 += pi_q[q] * b0_q[q];
          eb1 += pi_q[q] * b1_q[q];
        }
        (*ranef_out)[static_cast<size_t>(i) * 2]     = eb0 * inv_sw;
        (*ranef_out)[static_cast<size_t>(i) * 2 + 1] = eb1 * inv_sw;
      }
    }
  }

  double tot_ll = 0.0;
  for (int i = 0; i < N; ++i) tot_ll += subj_ll_out[i];
  for (int t = 0; t < n_thr; ++t)
    for (int d = 0; d < D; ++d) g_out[d] += g_thr[t][d];

  double pen = 0.0;
  for (int k = 0; k < Kr; ++k) {
    int oh = lay.off_lh0[k];
    for (int j = 0; j < Ji - 1; ++j) {
      double diff = theta[oh + j + 1] - theta[oh + j];
      pen += 0.5 * lam_h0_smooth * diff * diff;
      g_out[oh + j + 1] += lam_h0_smooth * diff;
      g_out[oh + j]     -= lam_h0_smooth * diff;
    }
  }
  for (int d = 0; d < D; ++d) {
    pen += 0.5 * lam_ridge * theta[d] * theta[d];
    g_out[d] += lam_ridge * theta[d];
  }
  if (fix_alpha) {
    for (int k = 0; k < Kr; ++k) {
      g_out[lay.off_aval[k]] = 0.0;
      if (lay.use_slope_assoc) g_out[lay.off_aslp[k]] = 0.0;
    }
  }

  raw_ll_out = tot_ll;
  pen_f_out = -tot_ll + pen;
}

} // anonymous namespace

// =============================================================================
// 1. Compiled C++17 OpenMP L-BFGS for Exact Adaptive-GH Joint Models
// =============================================================================
// [[Rcpp::export]]
List surv_joint_lbfgs_cpp(
    NumericVector theta_init,
    int N, int M, int P_long, int K_risk, int J_int, int P_surv,
    bool use_slope_assoc, int assoc_type,
    IntegerVector row_start, IntegerVector row_end,
    NumericVector t_long, NumericMatrix X_long, NumericMatrix Y_long,
    NumericMatrix X_long_base,
    NumericVector T_surv, IntegerVector status, NumericMatrix W_surv,
    NumericVector knots,
    double lam_h0_smooth = 0.2,
    double lam_ridge = 1e-4,
    bool fix_alpha = false,
    bool compute_hessian = true,
    int max_iter = 200,
    double tol = 1e-6,
    int ncores = 1) {

  JointLayout lay;
  lay.build(M, P_long, K_risk, J_int, P_surv, use_slope_assoc, assoc_type);
  const int D = lay.dim;
  std::vector<double> x(D);
  for (int d = 0; d < D; ++d) x[d] = theta_init[d];

  double f_cur = 0.0, raw_ll = 0.0;
  std::vector<double> g_cur(D), subj_ll(N);
  eval_joint_fg(x, lay, N, INTEGER(row_start), INTEGER(row_end),
                REAL(t_long), REAL(X_long), REAL(Y_long), X_long.nrow(),
                REAL(X_long_base),
                REAL(T_surv), INTEGER(status), REAL(W_surv), REAL(knots),
                lam_h0_smooth, lam_ridge, fix_alpha,
                f_cur, g_cur, raw_ll, subj_ll, nullptr, nullptr, nullptr, ncores);

  std::vector<std::vector<double>> s_hist, y_hist;
  std::vector<double> rho_hist;
  const int m_hist = 16;
  bool converged = false;
  int n_it = 0;
  double max_g = 0.0;
  const double g_scale = std::max(1.0, std::sqrt(static_cast<double>(N)));
  std::vector<double> q_vec(D), dir(D), x_try(D), g_try(D), sll_try(N);

  for (int it = 0; it < max_iter; ++it) {
    max_g = 0.0;
    for (int d = 0; d < D; ++d) max_g = std::max(max_g, std::fabs(g_cur[d]));
    if (max_g / g_scale < tol) { converged = true; break; }

    q_vec = g_cur;
    int kh = static_cast<int>(s_hist.size());
    std::vector<double> a_lb(kh, 0.0);
    for (int h = kh - 1; h >= 0; --h) {
      double dot = 0.0;
      for (int d = 0; d < D; ++d) dot += s_hist[h][d] * q_vec[d];
      a_lb[h] = rho_hist[h] * dot;
      for (int d = 0; d < D; ++d) q_vec[d] -= a_lb[h] * y_hist[h][d];
    }
    double gam = 1.0;
    if (kh > 0) {
      double sy = 0.0, yy = 0.0;
      for (int d = 0; d < D; ++d) { sy += s_hist.back()[d] * y_hist.back()[d]; yy += y_hist.back()[d] * y_hist.back()[d]; }
      if (yy > 1e-18 && sy > 0.0) gam = sy / yy;
    } else {
      double gn = 0.0; for (int d = 0; d < D; ++d) gn += q_vec[d] * q_vec[d];
      if (gn > 1.0) gam = 1.0 / std::sqrt(gn);
    }
    for (int d = 0; d < D; ++d) dir[d] = gam * q_vec[d];
    for (int h = 0; h < kh; ++h) {
      double dot = 0.0; for (int d = 0; d < D; ++d) dot += y_hist[h][d] * dir[d];
      double b_lb = rho_hist[h] * dot;
      for (int d = 0; d < D; ++d) dir[d] += s_hist[h][d] * (a_lb[h] - b_lb);
    }
    double gd = 0.0;
    for (int d = 0; d < D; ++d) { dir[d] = -dir[d]; gd += g_cur[d] * dir[d]; }
    if (gd >= 0.0) {
      s_hist.clear(); y_hist.clear(); rho_hist.clear();
      gd = 0.0; for (int d = 0; d < D; ++d) { dir[d] = -g_cur[d]; gd += g_cur[d] * dir[d]; }
      if (gd >= 0.0) { converged = true; break; }
    }

    double step = 1.0, f_try = f_cur, ll_try = raw_ll;
    bool acc = false;
    for (int ls = 0; ls < 24; ++ls) {
      for (int d = 0; d < D; ++d) x_try[d] = x[d] + step * dir[d];
      eval_joint_fg(x_try, lay, N, INTEGER(row_start), INTEGER(row_end),
                    REAL(t_long), REAL(X_long), REAL(Y_long), X_long.nrow(),
                    REAL(X_long_base),
                    REAL(T_surv), INTEGER(status), REAL(W_surv), REAL(knots),
                    lam_h0_smooth, lam_ridge, fix_alpha,
                    f_try, g_try, ll_try, sll_try, nullptr, nullptr, nullptr, ncores);
      if (std::isfinite(f_try) && f_try <= f_cur + 1e-4 * step * gd) { acc = true; break; }
      step *= 0.5;
    }
    if (!acc) {
      if (s_hist.empty()) break;
      s_hist.clear(); y_hist.clear(); rho_hist.clear();
      continue;
    }
    double rel = std::fabs(f_cur - f_try) / std::max(1.0, std::fabs(f_cur));
    std::vector<double> sv(D), yv(D);
    double sy = 0.0;
    for (int d = 0; d < D; ++d) { sv[d] = x_try[d] - x[d]; yv[d] = g_try[d] - g_cur[d]; sy += sv[d] * yv[d]; }
    if (sy > 1e-14) {
      if (static_cast<int>(s_hist.size()) >= m_hist) {
        s_hist.erase(s_hist.begin()); y_hist.erase(y_hist.begin()); rho_hist.erase(rho_hist.begin());
      }
      s_hist.push_back(std::move(sv)); y_hist.push_back(std::move(yv)); rho_hist.push_back(1.0 / sy);
    }
    x.swap(x_try); g_cur.swap(g_try); subj_ll.swap(sll_try);
    f_cur = f_try; raw_ll = ll_try; n_it = it + 1;
    if (rel < 1e-8 && (max_g / g_scale) < 2e-2) { converged = true; break; }
  }

  std::vector<double> score_mat, ranef_vec, cond_surv_ll;
  eval_joint_fg(x, lay, N, INTEGER(row_start), INTEGER(row_end),
                REAL(t_long), REAL(X_long), REAL(Y_long), X_long.nrow(),
                REAL(X_long_base),
                REAL(T_surv), INTEGER(status), REAL(W_surv), REAL(knots),
                lam_h0_smooth, lam_ridge, fix_alpha,
                f_cur, g_cur, raw_ll, subj_ll, &cond_surv_ll, &score_mat, &ranef_vec, ncores);

  NumericMatrix H_obs(D, D), Meat(D, D);
  if (compute_hessian) {
    double eps = 1e-4;
    std::vector<double> xp = x, xm = x, gp(D), gm(D), sll_d(N);
    double fp, fm, llp, llm;
    for (int d = 0; d < D; ++d) {
      xp[d] = x[d] + eps; xm[d] = x[d] - eps;
      eval_joint_fg(xp, lay, N, INTEGER(row_start), INTEGER(row_end),
                    REAL(t_long), REAL(X_long), REAL(Y_long), X_long.nrow(),
                    REAL(X_long_base),
                    REAL(T_surv), INTEGER(status), REAL(W_surv), REAL(knots),
                    lam_h0_smooth, lam_ridge, fix_alpha, fp, gp, llp, sll_d, nullptr, nullptr, nullptr, ncores);
      eval_joint_fg(xm, lay, N, INTEGER(row_start), INTEGER(row_end),
                    REAL(t_long), REAL(X_long), REAL(Y_long), X_long.nrow(),
                    REAL(X_long_base),
                    REAL(T_surv), INTEGER(status), REAL(W_surv), REAL(knots),
                    lam_h0_smooth, lam_ridge, fix_alpha, fm, gm, llm, sll_d, nullptr, nullptr, nullptr, ncores);
      xp[d] = x[d]; xm[d] = x[d];
      for (int j = 0; j < D; ++j) H_obs(j, d) = (gp[j] - gm[j]) / (2.0 * eps);
    }
    for (int a = 0; a < D; ++a)
      for (int b = 0; b <= a; ++b) {
        double sym = 0.5 * (H_obs(a, b) + H_obs(b, a));
        H_obs(a, b) = sym; H_obs(b, a) = sym;
      }
  }

  double df_s = (N > 1) ? (static_cast<double>(N) / static_cast<double>(N - 1)) : 1.0;
  for (int i = 0; i < N; ++i) {
    const double* si = score_mat.data() + static_cast<size_t>(i) * D;
    for (int a = 0; a < D; ++a)
      for (int b = 0; b <= a; ++b) Meat(a, b) += si[a] * si[b];
  }
  for (int a = 0; a < D; ++a)
    for (int b = 0; b <= a; ++b) {
      double v = df_s * Meat(a, b);
      Meat(a, b) = v; Meat(b, a) = v;
    }

  NumericVector theta_out(D), grad_out(D), sll_out(N), csll_out(N);
  NumericMatrix ranef_mat(N, 2);
  std::copy(x.begin(), x.end(), REAL(theta_out));
  std::copy(g_cur.begin(), g_cur.end(), REAL(grad_out));
  std::copy(subj_ll.begin(), subj_ll.end(), REAL(sll_out));
  std::copy(cond_surv_ll.begin(), cond_surv_ll.end(), REAL(csll_out));
  for (int i = 0; i < N; ++i) {
    ranef_mat(i, 0) = ranef_vec[static_cast<size_t>(i) * 2];
    ranef_mat(i, 1) = ranef_vec[static_cast<size_t>(i) * 2 + 1];
  }

  return List::create(
    _["theta"] = theta_out,
    _["grad"] = grad_out,
    _["loglik"] = raw_ll,
    _["pen_obj"] = -f_cur,
    _["subject_loglik"] = sll_out,
    _["cond_surv_loglik"] = csll_out,
    _["ranef"] = ranef_mat,
    _["H_obs"] = H_obs,
    _["Meat"] = Meat,
    _["n_iter"] = n_it,
    _["converged"] = converged,
    _["max_grad"] = max_g
  );
}

// =============================================================================
// 2. Exact Adaptive-GH Landmark Dynamic Survival Predictions (P(T > t_hor | T > t_land, Y))
// =============================================================================
// [[Rcpp::export]]
NumericVector surv_dynamic_predict_cpp(
    NumericVector theta,
    int N, int M, int P_long, int K_risk, int J_int, int P_surv,
    bool use_slope_assoc, int assoc_type,
    IntegerVector row_start, IntegerVector row_end,
    NumericVector t_long, NumericMatrix X_long, NumericMatrix Y_long,
    NumericMatrix X_long_base, NumericMatrix W_surv, NumericVector knots,
    NumericVector t_land, NumericVector t_hor,
    int ncores = 1) {

  JointLayout lay;
  lay.build(M, P_long, K_risk, J_int, P_surv, use_slope_assoc, assoc_type);
  const int N_obs = X_long.nrow();
  double l00 = clamp_val(theta[lay.off_L], -5.0, 3.0);
  double L00 = std::exp(l00);
  double L10 = clamp_val(theta[lay.off_L + 1], -5.0, 5.0);
  double l11 = clamp_val(theta[lay.off_L + 2], -5.0, 3.0);
  double L11 = std::exp(l11);

  double invL00 = 1.0 / L00, invL11 = 1.0 / L11, r10 = L10 * invL11;
  double Dinv00 = invL00 * invL00 * (1.0 + r10 * r10);
  double Dinv01 = -L10 * invL00 * invL11 * invL11;
  double Dinv11 = invL11 * invL11;

  std::vector<double> gam0(M, 1.0), gam1(M, 1.0), inv_sig2(M);
  for (int m = 0; m < M; ++m) {
    double ls = clamp_val(theta[lay.off_lsig[m]], -4.0, 4.0);
    inv_sig2[m] = std::exp(-2.0 * ls);
    if (m >= 1) { gam0[m] = theta[lay.off_gam0[m]]; gam1[m] = theta[lay.off_gam1[m]]; }
  }

  NumericVector surv_prob(N);

  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(ncores)
  #endif
  for (int i = 0; i < N; ++i) {
    int rs = row_start[i], re = row_end[i];
    double tl = t_land[i], th = t_hor[i];

    // Exact conjugate posterior given visits t_o <= tl
    double Lam00 = Dinv00, Lam01 = Dinv01, Lam11 = Dinv11;
    double h0 = 0.0, h1 = 0.0;
    for (int idx = rs; idx < re; ++idx) {
      double t_o = t_long[idx];
      if (t_o > tl) continue;
      for (int m = 0; m < M; ++m) {
        double y = Y_long[idx + static_cast<size_t>(m) * N_obs];
        if (std::isnan(y)) continue;
        double xb = 0.0;
        for (int p = 0; p < P_long; ++p) xb += X_long[idx + static_cast<size_t>(p) * N_obs] * theta[lay.off_beta[m] + p];
        double r = y - xb, is2 = inv_sig2[m];
        double g0m = gam0[m], g1m = gam1[m] * t_o;
        Lam00 += is2 * g0m * g0m;
        Lam01 += is2 * g0m * g1m;
        Lam11 += is2 * g1m * g1m;
        h0 += is2 * r * g0m;
        h1 += is2 * r * g1m;
      }
    }
    double detLam = std::max(1e-30, Lam00 * Lam11 - Lam01 * Lam01);
    double V00 = Lam11 / detLam, V01 = -Lam01 / detLam, V11 = Lam00 / detLam;
    double bh0 = V00 * h0 + V01 * h1, bh1 = V01 * h0 + V11 * h1;
    double C00 = std::sqrt(std::max(1e-18, V00));
    double C10 = V01 / C00;
    double C11 = std::sqrt(std::max(1e-18, V11 - C10 * C10));

    double mu0_base = 0.0, mu1_base = 0.0;
    if (assoc_type == 0) {
      const int ob0 = lay.off_beta[0];
      mu0_base = theta[ob0];
      if (P_long >= 2) mu1_base = theta[ob0 + 1];
      for (int p = 2; p < P_long; ++p) mu0_base += X_long_base[i + static_cast<size_t>(p) * N] * theta[ob0 + p];
    }

    double lw_num[49], lw_den[49];
    double max_num = -1e300, max_den = -1e300;
    for (int a = 0; a < 7; ++a) {
      for (int b = 0; b < 7; ++b) {
        int q = a * 7 + b;
        double b0 = bh0 + C00 * GH7_X[a];
        double b1 = bh1 + C10 * GH7_X[a] + C11 * GH7_X[b];
        double m0_i = (assoc_type == 0) ? (mu0_base + b0) : b0;
        double m1_i = (assoc_type == 0) ? (mu1_base + b1) : b1;
        double H_land = 0.0, H_hor = 0.0;
        for (int k = 0; k < K_risk; ++k) {
          double wp = 0.0;
          for (int p = 0; p < P_surv; ++p) wp += W_surv[i + p * N] * theta[lay.off_phi[k] + p];
          double av = theta[lay.off_aval[k]];
          double as = use_slope_assoc ? theta[lay.off_aslp[k]] : 0.0;
          double cc = wp + av * m0_i + as * m1_i, cs = av * m1_i;
          for (int j = 0; j < J_int; ++j) {
            double a_t = knots[j];
            double lhj = clamp_val(theta[lay.off_lh0[k] + j], -15.0, 10.0);
            if (a_t < tl) {
              double b_t = (j == J_int - 1) ? tl : std::min(tl, knots[j + 1]);
              double Ij, d0, d1; exact_exp_integral(a_t, b_t, lhj + cc, cs, Ij, d0, d1);
              H_land += Ij;
            }
            if (a_t < th) {
              double b_t = (j == J_int - 1) ? th : std::min(th, knots[j + 1]);
              double Ij, d0, d1; exact_exp_integral(a_t, b_t, lhj + cc, cs, Ij, d0, d1);
              H_hor += Ij;
            }
          }
        }
        double lw = std::log(GH7_W[a] * GH7_W[b]);
        lw_den[q] = lw - H_land;
        lw_num[q] = lw - H_hor;
        if (lw_den[q] > max_den) max_den = lw_den[q];
        if (lw_num[q] > max_num) max_num = lw_num[q];
      }
    }
    double sd = 0.0, sn = 0.0;
    for (int q = 0; q < 49; ++q) {
      sd += std::exp(std::max(-700.0, lw_den[q] - max_den));
      sn += std::exp(std::max(-700.0, lw_num[q] - max_num));
    }
    double log_p = (max_num + std::log(std::max(1e-300, sn))) - (max_den + std::log(std::max(1e-300, sd)));
    surv_prob[i] = clamp_val(std::exp(std::min(0.0, log_p)), 0.0, 1.0);
  }
  return surv_prob;
}

// =============================================================================
// 3. Exact Marginal Log-Likelihood & Gradient Evaluation (Validation & FD Tests)
// =============================================================================
// [[Rcpp::export]]
List surv_joint_eval_cpp(
    NumericVector theta,
    int N, int M, int P_long, int K_risk, int J_int, int P_surv,
    bool use_slope_assoc, int assoc_type,
    IntegerVector row_start, IntegerVector row_end,
    NumericVector t_long, NumericMatrix X_long, NumericMatrix Y_long,
    NumericMatrix X_long_base,
    NumericVector T_surv, IntegerVector status, NumericMatrix W_surv,
    NumericVector knots,
    double lam_h0_smooth = 0.0, double lam_ridge = 0.0,
    bool fix_alpha = false, int ncores = 1) {

  JointLayout lay;
  lay.build(M, P_long, K_risk, J_int, P_surv, use_slope_assoc, assoc_type);
  std::vector<double> x(lay.dim);
  for (int d = 0; d < lay.dim; ++d) x[d] = theta[d];
  double f_out = 0.0, raw_ll = 0.0;
  std::vector<double> g_out(lay.dim), sll(N), csll(N);
  eval_joint_fg(x, lay, N, INTEGER(row_start), INTEGER(row_end),
                REAL(t_long), REAL(X_long), REAL(Y_long), X_long.nrow(),
                REAL(X_long_base),
                REAL(T_surv), INTEGER(status), REAL(W_surv), REAL(knots),
                lam_h0_smooth, lam_ridge, fix_alpha, f_out, g_out, raw_ll, sll,
                &csll, nullptr, nullptr, ncores);
  NumericVector sll_r(N), csll_r(N), g_r(lay.dim);
  std::copy(sll.begin(), sll.end(), REAL(sll_r));
  std::copy(csll.begin(), csll.end(), REAL(csll_r));
  std::copy(g_out.begin(), g_out.end(), REAL(g_r));
  return List::create(
    _["subject_loglik"] = sll_r,
    _["cond_surv_loglik"] = csll_r,
    _["loglik"] = raw_ll,
    _["pen_neg_loglik"] = f_out,
    _["grad"] = g_r
  );
}
