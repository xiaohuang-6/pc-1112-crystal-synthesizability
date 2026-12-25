#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <omp.h>
#include <random>
#include <sstream>
#include <string>
#include <vector>

namespace {

inline double logaddexp(double a, double b) {
  if (!std::isfinite(a)) return b;
  if (!std::isfinite(b)) return a;
  if (a < b) std::swap(a, b);
  double d = b - a;
  if (d < -745.0) return a;
  return a + std::log1p(std::exp(d));
}

inline double v_pot(double cost, double bend, double dg, int i) {
  double x = std::cbrt(static_cast<double>(i));
  return cost * x * x + bend * x - dg * static_cast<double>(i);
}

inline double v_pot_x(double cost, double bend, double dg, double x) {
  return cost * x * x + bend * x - dg * x * x * x;
}

enum class Kernel { BD, BD_I, SYM, MET };

inline const char* kernel_name(Kernel k) {
  switch (k) {
    case Kernel::BD: return "bd";
    case Kernel::BD_I: return "bd_i";
    case Kernel::SYM: return "sym";
    case Kernel::MET: return "met";
  }
  return "bd";
}

struct BarrierInfo {
  int regime;          // 0=barrier_interior, 1=barrier_truncated, 2=spinodal_sub1, 3=spinodal_neg_disc, 4=nonpositive_dg
  double x_star;
  double i_star;
  double v_star;
  double x_minus;
  double i_minus;
  double v_minus;
  double w_z;          // sqrt(2 / |v''(i*)|)
  double zeldovich;    // sqrt(|v''(i*)| / (2*pi))
  double log_A_cnt;    // ln(D * x*^2 * Z)
  double log_J_cnt;    // log_A_cnt - v_star (steady-state continuum approximation)
  double I_cnt;        // v_star - log_A_cnt
  double I_to;         // cost^(3/2) / dg
  int n_adapt;
  bool n_capped;
  bool v1_neg;
  bool discrete_barrier;
  double discrete_vmax;
  int discrete_imax;
};

BarrierInfo analyze_barrier(double cost, double bend, double dg, double D, int n0, int n_max) {
  BarrierInfo b{};
  b.I_to = (dg > 0.0 && cost > 0.0) ? std::pow(cost, 1.5) / dg : std::numeric_limits<double>::infinity();
  double v1 = v_pot(cost, bend, dg, 1);
  b.v1_neg = (v1 < 0.0);
  b.n_adapt = n0;
  b.n_capped = false;

  if (dg <= 0.0) {
    b.regime = 4;
    b.log_J_cnt = -std::numeric_limits<double>::infinity();
    b.I_cnt = std::numeric_limits<double>::infinity();
    return b;
  }

  double disc = cost * cost + 3.0 * dg * bend;
  if (disc < 0.0) {
    b.regime = 3; // strictly decreasing for all x > 0
    b.log_A_cnt = std::log(D);
    b.log_J_cnt = b.log_A_cnt;
    b.I_cnt = -b.log_A_cnt;
    return b;
  }

  double sqd = std::sqrt(disc);
  double x_plus = (cost + sqd) / (3.0 * dg);
  double x_minus = (cost - sqd) / (3.0 * dg);
  b.x_star = x_plus;
  b.i_star = x_plus * x_plus * x_plus;
  b.v_star = v_pot_x(cost, bend, dg, x_plus);
  b.x_minus = (x_minus > 0.0) ? x_minus : 0.0;
  b.i_minus = b.x_minus * b.x_minus * b.x_minus;
  b.v_minus = (x_minus > 0.0) ? v_pot_x(cost, bend, dg, x_minus) : 0.0;

  double fourth_root_d = std::pow(std::max(disc, 1e-300), 0.25);
  b.w_z = (3.0 * x_plus * x_plus) / fourth_root_d;
  b.zeldovich = fourth_root_d / (3.0 * std::sqrt(M_PI) * x_plus * x_plus);
  double pref = D * fourth_root_d / (3.0 * std::sqrt(M_PI));
  b.log_A_cnt = std::log(std::max(pref, 1e-300));
  b.log_J_cnt = b.log_A_cnt - b.v_star;
  b.I_cnt = b.v_star - b.log_A_cnt;

  if (b.i_star < 1.0) {
    b.regime = 2; // spinodal_sub1
  } else if (b.i_star > static_cast<double>(n0)) {
    b.regime = 1; // barrier_truncated wrt original n0
  } else {
    b.regime = 0; // barrier_interior
  }

  if (b.i_star >= 1.0) {
    double target = std::ceil(b.i_star + 8.0 * b.w_z + 16.0);
    if (target > static_cast<double>(n_max)) {
      b.n_adapt = n_max;
      b.n_capped = true;
    } else {
      b.n_adapt = std::max(n0, static_cast<int>(target));
    }
  }

  return b;
}

struct ChainResult {
  double log_mfpt;
  double log_jss;
  double log_z0;
  double v_min;
  double v_max;
  int i_max;
  double v_end;
};

ChainResult eval_chain_lse(double cost, double bend, double dg, double D, int n, Kernel kern) {
  double logD = std::log(D);
  double logS = -std::numeric_limits<double>::infinity();
  double logtau = -std::numeric_limits<double>::infinity();
  double loginvJ = -std::numeric_limits<double>::infinity();
  double v_min = 0.0, v_max = -std::numeric_limits<double>::infinity();
  int i_max = 0;

  double v = 0.0;
  for (int i = 0; i < n; ++i) {
    if (v < v_min) v_min = v;
    if (v > v_max) { v_max = v; i_max = i; }

    double v_next = v_pot(cost, bend, dg, i + 1);
    double dv = v_next - v;
    double area = (kern == Kernel::BD_I)
                    ? std::pow(static_cast<double>(std::max(1, i)), 2.0 / 3.0)
                    : std::pow(static_cast<double>(i + 1), 2.0 / 3.0);
    double logk = logD + std::log(area);
    if (kern == Kernel::SYM) {
      logk -= 0.5 * dv;
    } else if (kern == Kernel::MET) {
      logk -= std::max(0.0, dv);
    }

    logS = logaddexp(logS, -v);
    double j_term = v - logk;
    loginvJ = logaddexp(loginvJ, j_term);
    logtau = logaddexp(logtau, logS + j_term);
    v = v_next;
  }

  // Approximate subcritical partition sum up to discrete barrier peak (for comparison)
  double logZ0 = -std::numeric_limits<double>::infinity();
  int z_end = std::max(1, std::min(n, i_max + 1));
  for (int i = 0; i < z_end; ++i) {
    logZ0 = logaddexp(logZ0, -v_pot(cost, bend, dg, i));
  }

  return ChainResult{logtau, -loginvJ, logZ0, v_min, v_max, i_max, v};
}

// Original linear-space formula (strictly for forensic overflow comparison)
double eval_orig_linear(double cost, double bend, double dg, double D, int n) {
  double sum = 0.0, tau = 0.0;
  for (int i = 0; i < n; ++i) {
    double v = cost * std::pow(static_cast<double>(i), 2.0 / 3.0)
             + bend * std::cbrt(static_cast<double>(i))
             - dg * static_cast<double>(i);
    sum += std::exp(-v);
    tau += sum * std::exp(v) / (D * std::pow(static_cast<double>(i + 1), 2.0 / 3.0));
  }
  return std::log(tau);
}

struct Metrics {
  double top1_ehull = 0.0;
  double top1_dist = 0.0;
  double top1_Ito = 0.0;
  double top1_Icnt = 0.0;
  double top1_mfpt = 0.0;
  double spearman_ehull = 0.0;
  double spearman_dist = 0.0;
  double spearman_Ito = 0.0;
  double spearman_Icnt = 0.0;
  double auroc_win_ehull = 0.0;
  double auroc_win_dist = 0.0;
  double auroc_win_Ito = 0.0;
  double auroc_win_Icnt = 0.0;
  double auroc_tophalf_ehull = 0.0;
  double auroc_tophalf_dist = 0.0;
  double auroc_tophalf_Ito = 0.0;
  double auroc_tophalf_Icnt = 0.0;
  double inversion_rate = 0.0;
  double dom_frac_mean = 0.0;
  double frac_barrier_interior = 0.0;
  double frac_truncated_800 = 0.0;
  double frac_spinodal_sub1 = 0.0;
  double frac_spinodal_negdisc = 0.0;
  double winner_barrierless_frac = 0.0;
  int n_replicas = 0;
  int n_barrier_reps = 0;
  double top1_b_ehull = 0.0;
  double top1_b_dist = 0.0;
  double top1_b_Ito = 0.0;
  double top1_b_Icnt = 0.0;
  double inversion_b_rate = 0.0;
};

std::vector<double> ranks_avg(const std::vector<double>& x) {
  int m = static_cast<int>(x.size());
  std::vector<int> idx(m);
  for (int i = 0; i < m; ++i) idx[i] = i;
  std::sort(idx.begin(), idx.end(), [&](int a, int b) { return x[a] < x[b]; });
  std::vector<double> r(m);
  int i = 0;
  while (i < m) {
    int j = i;
    while (j + 1 < m && x[idx[j + 1]] == x[idx[i]]) ++j;
    double avg = 0.5 * (i + j) + 1.0;
    for (int k = i; k <= j; ++k) r[idx[k]] = avg;
    i = j + 1;
  }
  return r;
}

double spearman(const std::vector<double>& a, const std::vector<double>& b) {
  auto ra = ranks_avg(a);
  auto rb = ranks_avg(b);
  int m = static_cast<int>(a.size());
  double ma = 0.0, mb = 0.0;
  for (int i = 0; i < m; ++i) { ma += ra[i]; mb += rb[i]; }
  ma /= m; mb /= m;
  double num = 0.0, da = 0.0, db = 0.0;
  for (int i = 0; i < m; ++i) {
    double xa = ra[i] - ma, xb = rb[i] - mb;
    num += xa * xb; da += xa * xa; db += xb * xb;
  }
  if (da <= 0.0 || db <= 0.0) return 0.0;
  return num / std::sqrt(da * db);
}

// AUROC for score predicting binary label (higher score => higher label)
double auroc_score(const std::vector<double>& score, const std::vector<int>& label) {
  int m = static_cast<int>(score.size());
  double wins = 0.0, pairs = 0.0;
  for (int i = 0; i < m; ++i) {
    if (label[i] != 1) continue;
    for (int j = 0; j < m; ++j) {
      if (label[j] != 0) continue;
      pairs += 1.0;
      if (score[i] > score[j]) wins += 1.0;
      else if (score[i] == score[j]) wins += 0.5;
    }
  }
  return (pairs > 0.0) ? (wins / pairs) : 0.5;
}

double safe_un(std::mt19937_64& rng) {
  return std::generate_canonical<double, 53>(rng);
}

double gauss(std::mt19937_64& rng) {
  return std::normal_distribution<double>()(rng);
}

Metrics evaluate_regime(const std::string& name, int n_reps, double g0, double c0, double beta,
                        double alpha, double corr_rho, uint64_t seed_base, int n0, int n_max,
                        bool archive_mode) {
  const int M = 40;
  Metrics met{};
  met.n_replicas = n_reps;

  int sum_t_eh = 0, sum_t_d = 0, sum_t_to = 0, sum_t_cnt = 0, sum_t_mf = 0, sum_inv = 0;
  int sum_wb = 0;
  int sum_tb_eh = 0, sum_tb_d = 0, sum_tb_to = 0, sum_tb_cnt = 0, sum_inv_b = 0;
  int n_b_reps = 0;
  double sum_sp_eh = 0, sum_sp_d = 0, sum_sp_to = 0, sum_sp_cnt = 0;
  double sum_aw_eh = 0, sum_aw_d = 0, sum_aw_to = 0, sum_aw_cnt = 0;
  double sum_ah_eh = 0, sum_ah_d = 0, sum_ah_to = 0, sum_ah_cnt = 0;
  double sum_dom = 0.0;
  int cnt_reg[4] = {0, 0, 0, 0};

  #pragma omp parallel for reduction(+:sum_t_eh,sum_t_d,sum_t_to,sum_t_cnt,sum_t_mf,sum_inv,sum_wb,sum_tb_eh,sum_tb_d,sum_tb_to,sum_tb_cnt,sum_inv_b,n_b_reps,sum_sp_eh,sum_sp_d,sum_sp_to,sum_sp_cnt,sum_aw_eh,sum_aw_d,sum_aw_to,sum_aw_cnt,sum_ah_eh,sum_ah_d,sum_ah_to,sum_ah_cnt,sum_dom)
  for (int r = 0; r < n_reps; ++r) {
    std::mt19937_64 rng;
    double g = g0, delta = 0.0, bend = 0.0;
    if (archive_mode) {
      int sh = r / 256;
      int i = r % 256;
      uint64_t seed = 1112000000000ULL + static_cast<uint64_t>(sh) * 1000000ULL + static_cast<uint64_t>(i);
      rng.seed(seed);
      g = 0.7 + 0.25 * sh;
      delta = 0.15 + safe_un(rng) * 0.3;
      bend = -0.3 + 0.6 * safe_un(rng);
    } else {
      rng.seed(seed_base + static_cast<uint64_t>(r));
      delta = 0.15 + safe_un(rng) * 0.3;
      bend = (name == "barrier_dominated" || name == "deep_cnt") ? 0.0 : (-0.3 + 0.6 * safe_un(rng));
    }

    std::vector<double> dg(M), dist(M), s_eh(M), s_d(M), s_to(M), s_cnt(M), logJ(M), logM(M);
    std::vector<int> reg(M);
    int local_cnt[4] = {0, 0, 0, 0};

    for (int j = 0; j < M; ++j) {
      if (archive_mode || corr_rho == 0.0) {
        dg[j] = delta * (0.5 + safe_un(rng));
        dist[j] = safe_un(rng);
      } else {
        // Gaussian copula mapped to exact same marginals: dg in [0.5*delta, 1.5*delta], dist in [0,1]
        double z1 = gauss(rng);
        double z2 = corr_rho * z1 + std::sqrt(1.0 - corr_rho * corr_rho) * gauss(rng);
        double u1 = 0.5 * (1.0 + std::erf(z1 / std::sqrt(2.0)));
        double u2 = 0.5 * (1.0 + std::erf(z2 / std::sqrt(2.0)));
        dg[j] = delta * (0.5 + u1);
        dist[j] = u2;
      }
      double cost = g * (c0 + beta * dist[j]);
      double D = std::exp(-alpha * dist[j]);
      BarrierInfo bi = analyze_barrier(cost, bend, dg[j], D, n0, n_max);
      reg[j] = bi.regime;
      if (bi.regime >= 0 && bi.regime < 4) local_cnt[bi.regime]++;
      ChainResult cr = eval_chain_lse(cost, bend, dg[j], D, bi.n_adapt, Kernel::BD);
      logJ[j] = cr.log_jss;
      logM[j] = -cr.log_mfpt;
      s_eh[j] = dg[j];        // higher dg = lower E_hull
      s_d[j] = -dist[j];      // lower dist = closer to parent
      s_to[j] = -bi.I_to;     // lower gamma^(3/2)/dg = faster barrier
      s_cnt[j] = -bi.I_cnt;   // lower W* - ln A = faster Kramers/Zeldovich
    }

    #pragma omp critical
    {
      for (int k = 0; k < 4; ++k) cnt_reg[k] += local_cnt[k];
    }

    int w_true = static_cast<int>(std::max_element(logJ.begin(), logJ.end()) - logJ.begin());
    int w_eh = static_cast<int>(std::max_element(s_eh.begin(), s_eh.end()) - s_eh.begin());
    int w_d = static_cast<int>(std::max_element(s_d.begin(), s_d.end()) - s_d.begin());
    int w_to = static_cast<int>(std::max_element(s_to.begin(), s_to.end()) - s_to.begin());
    int w_cnt = static_cast<int>(std::max_element(s_cnt.begin(), s_cnt.end()) - s_cnt.begin());
    int w_mf = static_cast<int>(std::max_element(logM.begin(), logM.end()) - logM.begin());

    if (w_eh == w_true) sum_t_eh++;
    if (w_d == w_true) sum_t_d++;
    if (w_to == w_true) sum_t_to++;
    if (w_cnt == w_true) sum_t_cnt++;
    if (w_mf == w_true) sum_t_mf++;
    if (w_eh != w_true) sum_inv++;
    if (reg[w_true] == 2 || reg[w_true] == 3) sum_wb++;

    // Barrier-only subset (candidates with i* >= 1)
    std::vector<int> bidx;
    for (int j = 0; j < M; ++j) if (reg[j] == 0 || reg[j] == 1) bidx.push_back(j);
    if (static_cast<int>(bidx.size()) >= 10) {
      n_b_reps++;
      auto argmax_sub = [&](const std::vector<double>& sc) {
        int best = bidx[0];
        for (int j : bidx) if (sc[j] > sc[best]) best = j;
        return best;
      };
      int bw = argmax_sub(logJ);
      if (argmax_sub(s_eh) == bw) sum_tb_eh++;
      if (argmax_sub(s_d) == bw) sum_tb_d++;
      if (argmax_sub(s_to) == bw) sum_tb_to++;
      if (argmax_sub(s_cnt) == bw) sum_tb_cnt++;
      if (argmax_sub(s_eh) != bw) sum_inv_b++;
    }

    // Dominant fraction via log-sum-exp
    double logtot = -std::numeric_limits<double>::infinity();
    for (int j = 0; j < M; ++j) logtot = logaddexp(logtot, logJ[j]);
    sum_dom += std::exp(logJ[w_true] - logtot);

    // Spearman vs true logJ
    sum_sp_eh += spearman(s_eh, logJ);
    sum_sp_d += spearman(s_d, logJ);
    sum_sp_to += spearman(s_to, logJ);
    sum_sp_cnt += spearman(s_cnt, logJ);

    // Binary winner AUROC
    std::vector<int> y_win(M, 0);
    y_win[w_true] = 1;
    sum_aw_eh += auroc_score(s_eh, y_win);
    sum_aw_d += auroc_score(s_d, y_win);
    sum_aw_to += auroc_score(s_to, y_win);
    sum_aw_cnt += auroc_score(s_cnt, y_win);

    // Binary above-median rate AUROC
    std::vector<double> sortedJ = logJ;
    std::sort(sortedJ.begin(), sortedJ.end());
    double med = 0.5 * (sortedJ[M / 2 - 1] + sortedJ[M / 2]);
    std::vector<int> y_half(M, 0);
    for (int j = 0; j < M; ++j) y_half[j] = (logJ[j] > med) ? 1 : 0;
    sum_ah_eh += auroc_score(s_eh, y_half);
    sum_ah_d += auroc_score(s_d, y_half);
    sum_ah_to += auroc_score(s_to, y_half);
    sum_ah_cnt += auroc_score(s_cnt, y_half);
  }

  double invN = 1.0 / n_reps;
  double invC = 1.0 / (static_cast<double>(n_reps) * M);
  met.top1_ehull = sum_t_eh * invN;
  met.top1_dist = sum_t_d * invN;
  met.top1_Ito = sum_t_to * invN;
  met.top1_Icnt = sum_t_cnt * invN;
  met.top1_mfpt = sum_t_mf * invN;
  met.inversion_rate = sum_inv * invN;
  met.winner_barrierless_frac = sum_wb * invN;
  met.dom_frac_mean = sum_dom * invN;
  met.spearman_ehull = sum_sp_eh * invN;
  met.spearman_dist = sum_sp_d * invN;
  met.spearman_Ito = sum_sp_to * invN;
  met.spearman_Icnt = sum_sp_cnt * invN;
  met.auroc_win_ehull = sum_aw_eh * invN;
  met.auroc_win_dist = sum_aw_d * invN;
  met.auroc_win_Ito = sum_aw_to * invN;
  met.auroc_win_Icnt = sum_aw_cnt * invN;
  met.auroc_tophalf_ehull = sum_ah_eh * invN;
  met.auroc_tophalf_dist = sum_ah_d * invN;
  met.auroc_tophalf_Ito = sum_ah_to * invN;
  met.auroc_tophalf_Icnt = sum_ah_cnt * invN;
  met.frac_barrier_interior = cnt_reg[0] * invC;
  met.frac_truncated_800 = cnt_reg[1] * invC;
  met.frac_spinodal_sub1 = cnt_reg[2] * invC;
  met.frac_spinodal_negdisc = cnt_reg[3] * invC;
  met.n_barrier_reps = n_b_reps;
  if (n_b_reps > 0) {
    double invB = 1.0 / n_b_reps;
    met.top1_b_ehull = sum_tb_eh * invB;
    met.top1_b_dist = sum_tb_d * invB;
    met.top1_b_Ito = sum_tb_to * invB;
    met.top1_b_Icnt = sum_tb_cnt * invB;
    met.inversion_b_rate = sum_inv_b * invB;
  }
  return met;
}

void write_metrics_json(std::ostream& o, const std::string& label, const Metrics& m) {
  o << std::setprecision(12)
    << "{\"label\":\"" << label << "\""
    << ",\"n_replicas\":" << m.n_replicas
    << ",\"top1_ehull\":" << m.top1_ehull
    << ",\"top1_dist\":" << m.top1_dist
    << ",\"top1_Ito\":" << m.top1_Ito
    << ",\"top1_Icnt\":" << m.top1_Icnt
    << ",\"top1_mfpt\":" << m.top1_mfpt
    << ",\"spearman_ehull\":" << m.spearman_ehull
    << ",\"spearman_dist\":" << m.spearman_dist
    << ",\"spearman_Ito\":" << m.spearman_Ito
    << ",\"spearman_Icnt\":" << m.spearman_Icnt
    << ",\"auroc_win_ehull\":" << m.auroc_win_ehull
    << ",\"auroc_win_dist\":" << m.auroc_win_dist
    << ",\"auroc_win_Ito\":" << m.auroc_win_Ito
    << ",\"auroc_win_Icnt\":" << m.auroc_win_Icnt
    << ",\"auroc_tophalf_ehull\":" << m.auroc_tophalf_ehull
    << ",\"auroc_tophalf_dist\":" << m.auroc_tophalf_dist
    << ",\"auroc_tophalf_Ito\":" << m.auroc_tophalf_Ito
    << ",\"auroc_tophalf_Icnt\":" << m.auroc_tophalf_Icnt
    << ",\"inversion_rate\":" << m.inversion_rate
    << ",\"dom_frac_mean\":" << m.dom_frac_mean
    << ",\"frac_barrier_interior\":" << m.frac_barrier_interior
    << ",\"frac_truncated_800\":" << m.frac_truncated_800
    << ",\"frac_spinodal_sub1\":" << m.frac_spinodal_sub1
    << ",\"frac_spinodal_negdisc\":" << m.frac_spinodal_negdisc
    << ",\"winner_barrierless_frac\":" << m.winner_barrierless_frac
    << ",\"n_barrier_reps\":" << m.n_barrier_reps
    << ",\"top1_b_ehull\":" << m.top1_b_ehull
    << ",\"top1_b_dist\":" << m.top1_b_dist
    << ",\"top1_b_Ito\":" << m.top1_b_Ito
    << ",\"top1_b_Icnt\":" << m.top1_b_Icnt
    << ",\"inversion_b_rate\":" << m.inversion_b_rate
    << "}";
}

int run_suite(const std::string& out_dir) {
  const int n0 = 800;
  const int n_max = 100000;
  const int n_sh = 4, reps_per_sh = 256, n_reps = n_sh * reps_per_sh, M = 40;

  // --- A+B: Full replay of all 1024 PC-1112 replicas with cutoff & kernel sensitivity ---
  struct CandRow {
    int sh, rep, j;
    double g, delta, bend, dg, dist;
    double log_mfpt_800, log_mfpt_1600, log_mfpt_3200, log_mfpt_adapt;
    double log_jss_800, log_jss_adapt, log_jss_bdi, log_jss_sym, log_jss_met;
    double log_j_cnt, I_cnt, I_to, i_star, w_star, i_minus, v_minus, v800;
    int regime, n_adapt;
    bool n_capped, v1_neg;
  };
  std::vector<CandRow> rows(n_reps * M);
  int fast_orig[n_reps], fast_1600[n_reps], fast_3200[n_reps], fast_adapt[n_reps];
  int fast_jss800[n_reps], fast_jss[n_reps], fast_bdi[n_reps], fast_sym[n_reps], fast_met[n_reps];
  int fast_cnt[n_reps], fast_to[n_reps], low_idx[n_reps];
  double max_lin_vs_lse = 0.0;
  double max_v800 = -1e300, min_v800 = 1e300;
  double max_istar = 0.0;
  double max_iminus = 0.0;
  int cnt_iminus_ge1 = 0;
  int cnt_capped = 0;
  int cnt_v1_neg = 0;
  int reg_cnt[5] = {0, 0, 0, 0, 0};

  #pragma omp parallel for schedule(dynamic)
  for (int r = 0; r < n_reps; ++r) {
    int sh = r / reps_per_sh;
    int i = r % reps_per_sh;
    uint64_t seed = 1112000000000ULL + static_cast<uint64_t>(sh) * 1000000ULL + static_cast<uint64_t>(i);
    std::mt19937_64 rng(seed);
    double g = 0.7 + 0.25 * sh;
    double delta = 0.15 + safe_un(rng) * 0.3;
    double bend = -0.3 + 0.6 * safe_un(rng);

    double best_dg = -std::numeric_limits<double>::infinity();
    int li = -1;
    double best_o = -1e300, best_16 = -1e300, best_32 = -1e300, best_ad = -1e300;
    double best_j8 = -1e300, best_ja = -1e300, best_bi = -1e300, best_sy = -1e300, best_me = -1e300;
    double best_cn = -1e300, best_to = -1e300;
    int fo = 0, f16 = 0, f32 = 0, fad = 0, fj8 = 0, fja = 0, fbi = 0, fsy = 0, fme = 0, fcn = 0, fto = 0;

    double local_max_diff = 0.0, local_max_v = -1e300, local_min_v = 1e300;
    double local_max_is = 0.0, local_max_im = 0.0;
    int local_im1 = 0, local_cap = 0, local_v1n = 0;
    int local_rc[5] = {0, 0, 0, 0, 0};

    for (int j = 0; j < M; ++j) {
      double dg = delta * (0.5 + safe_un(rng));
      double dist = safe_un(rng);
      double cost = g * (0.5 + dist);
      double D = std::exp(-3.0 * dist);

      BarrierInfo bi = analyze_barrier(cost, bend, dg, D, n0, n_max);
      ChainResult c8 = eval_chain_lse(cost, bend, dg, D, 800, Kernel::BD);
      ChainResult c16 = eval_chain_lse(cost, bend, dg, D, 1600, Kernel::BD);
      ChainResult c32 = eval_chain_lse(cost, bend, dg, D, 3200, Kernel::BD);
      ChainResult cad = eval_chain_lse(cost, bend, dg, D, bi.n_adapt, Kernel::BD);
      ChainResult cbi = eval_chain_lse(cost, bend, dg, D, bi.n_adapt, Kernel::BD_I);
      ChainResult csy = eval_chain_lse(cost, bend, dg, D, bi.n_adapt, Kernel::SYM);
      ChainResult cme = eval_chain_lse(cost, bend, dg, D, bi.n_adapt, Kernel::MET);

      double lin800 = eval_orig_linear(cost, bend, dg, D, 800);
      if (std::isfinite(lin800)) {
        local_max_diff = std::max(local_max_diff, std::abs(lin800 - c8.log_mfpt));
      }
      double v800 = v_pot(cost, bend, dg, 800);
      local_max_v = std::max(local_max_v, v800);
      local_min_v = std::min(local_min_v, v800);
      local_max_is = std::max(local_max_is, bi.i_star);
      local_max_im = std::max(local_max_im, bi.i_minus);
      if (bi.i_minus >= 1.0) local_im1++;
      if (bi.n_capped) local_cap++;
      if (bi.v1_neg) local_v1n++;
      if (bi.regime >= 0 && bi.regime < 5) local_rc[bi.regime]++;

      rows[r * M + j] = CandRow{
        sh, i, j, g, delta, bend, dg, dist,
        c8.log_mfpt, c16.log_mfpt, c32.log_mfpt, cad.log_mfpt,
        c8.log_jss, cad.log_jss, cbi.log_jss, csy.log_jss, cme.log_jss,
        bi.log_J_cnt, bi.I_cnt, bi.I_to, bi.i_star, bi.v_star, bi.i_minus, bi.v_minus, v800,
        bi.regime, bi.n_adapt, bi.n_capped, bi.v1_neg
      };

      if (dg > best_dg) { best_dg = dg; li = j; }
      if (-c8.log_mfpt > best_o) { best_o = -c8.log_mfpt; fo = j; }
      if (-c16.log_mfpt > best_16) { best_16 = -c16.log_mfpt; f16 = j; }
      if (-c32.log_mfpt > best_32) { best_32 = -c32.log_mfpt; f32 = j; }
      if (-cad.log_mfpt > best_ad) { best_ad = -cad.log_mfpt; fad = j; }
      if (c8.log_jss > best_j8) { best_j8 = c8.log_jss; fj8 = j; }
      if (cad.log_jss > best_ja) { best_ja = cad.log_jss; fja = j; }
      if (cbi.log_jss > best_bi) { best_bi = cbi.log_jss; fbi = j; }
      if (csy.log_jss > best_sy) { best_sy = csy.log_jss; fsy = j; }
      if (cme.log_jss > best_me) { best_me = cme.log_jss; fme = j; }
      if (-bi.I_cnt > best_cn) { best_cn = -bi.I_cnt; fcn = j; }
      if (-bi.I_to > best_to) { best_to = -bi.I_to; fto = j; }
    }
    low_idx[r] = li;
    fast_orig[r] = fo; fast_1600[r] = f16; fast_3200[r] = f32; fast_adapt[r] = fad;
    fast_jss800[r] = fj8; fast_jss[r] = fja; fast_bdi[r] = fbi; fast_sym[r] = fsy; fast_met[r] = fme;
    fast_cnt[r] = fcn; fast_to[r] = fto;

    #pragma omp critical
    {
      max_lin_vs_lse = std::max(max_lin_vs_lse, local_max_diff);
      max_v800 = std::max(max_v800, local_max_v);
      min_v800 = std::min(min_v800, local_min_v);
      max_istar = std::max(max_istar, local_max_is);
      max_iminus = std::max(max_iminus, local_max_im);
      cnt_iminus_ge1 += local_im1;
      cnt_capped += local_cap;
      cnt_v1_neg += local_v1n;
      for (int k = 0; k < 5; ++k) reg_cnt[k] += local_rc[k];
    }
  }

  auto count_diff = [&](const int* a, const int* b) {
    int c = 0;
    for (int r = 0; r < n_reps; ++r) if (a[r] != b[r]) c++;
    return c;
  };
  auto count_eq = [&](const int* a, const int* b) {
    int c = 0;
    for (int r = 0; r < n_reps; ++r) if (a[r] == b[r]) c++;
    return c;
  };
  int fast_reg_orig[5] = {0, 0, 0, 0, 0};
  int fast_reg_jss[5] = {0, 0, 0, 0, 0};
  int low_reg[5] = {0, 0, 0, 0, 0};
  double max_j_orig_sh[4] = {0, 0, 0, 0};
  double max_j_jss_sh[4] = {0, 0, 0, 0};
  double max_abs_dlogJ_800_ad = 0.0, max_abs_dlogJ_800_ad_trunc = 0.0;
  double max_abs_dlogM_800_ad = 0.0;
  int trunc_cnt_sh[4] = {0, 0, 0, 0};

  for (int r = 0; r < n_reps; ++r) {
    int sh = r / reps_per_sh;
    fast_reg_orig[rows[r * M + fast_orig[r]].regime]++;
    fast_reg_jss[rows[r * M + fast_jss[r]].regime]++;
    low_reg[rows[r * M + low_idx[r]].regime]++;
    for (int j = 0; j < M; ++j) {
      const auto& cw = rows[r * M + j];
      max_j_orig_sh[sh] = std::max(max_j_orig_sh[sh], std::exp(-cw.log_mfpt_800));
      max_j_jss_sh[sh] = std::max(max_j_jss_sh[sh], std::exp(cw.log_jss_adapt));
      double dj = std::abs(cw.log_jss_adapt - cw.log_jss_800);
      double dm = std::abs(cw.log_mfpt_adapt - cw.log_mfpt_800);
      max_abs_dlogJ_800_ad = std::max(max_abs_dlogJ_800_ad, dj);
      max_abs_dlogM_800_ad = std::max(max_abs_dlogM_800_ad, dm);
      if (cw.regime == 1) {
        trunc_cnt_sh[sh]++;
        max_abs_dlogJ_800_ad_trunc = std::max(max_abs_dlogJ_800_ad_trunc, dj);
      }
    }
  }

  // --- C: Deep-CNT & gamma_0 sweep (fixed n_adapt) ---
  std::vector<double> g_sweep = {0.70, 0.95, 1.20, 1.45, 2.00, 3.00};
  std::vector<std::pair<std::string, Metrics>> sweep_res;
  for (double g0 : g_sweep) {
    std::ostringstream lb;
    lb << "gamma0_" << std::fixed << std::setprecision(2) << g0;
    sweep_res.push_back({lb.str(), evaluate_regime(lb.str(), 256, g0, 0.5, 1.0, 3.0, 0.0,
                                                     2000000ULL + static_cast<uint64_t>(g0 * 1000), n0, n_max, false)});
  }

  // --- D: Structural-thermodynamic coupling controls (512 reps each) ---
  std::vector<std::pair<std::string, Metrics>> regime_res;
  regime_res.push_back({"archive_uncorrelated", evaluate_regime("archive_uncorrelated", n_reps, 0.0, 0.5, 1.0, 3.0, 0.0, 0, n0, n_max, true)});
  regime_res.push_back({"uncorrelated_g1.2", evaluate_regime("uncorrelated_g1.2", 512, 1.20, 0.5, 1.0, 3.0, 0.0, 3000000ULL, n0, n_max, false)});
  regime_res.push_back({"ostwald_anti_g1.2", evaluate_regime("ostwald_anti_g1.2", 512, 1.20, 0.5, 1.0, 3.0, 0.8, 4000000ULL, n0, n_max, false)});
  regime_res.push_back({"thermo_aligned_g1.2", evaluate_regime("thermo_aligned_g1.2", 512, 1.20, 0.5, 1.0, 3.0, -0.8, 5000000ULL, n0, n_max, false)});
  regime_res.push_back({"mobility_dom_g1.2", evaluate_regime("mobility_dom_g1.2", 512, 1.20, 0.5, 0.25, 6.0, 0.0, 6000000ULL, n0, n_max, false)});
  regime_res.push_back({"barrier_dom_g2.0", evaluate_regime("barrier_dom_g2.0", 512, 2.00, 0.5, 1.5, 0.5, 0.0, 7000000ULL, n0, n_max, false)});
  regime_res.push_back({"barrier_dom_ostwald_g2.0", evaluate_regime("barrier_dom_ostwald_g2.0", 512, 2.00, 0.5, 1.5, 0.5, 0.8, 8000000ULL, n0, n_max, false)});

  // --- E: Double-barrier kinetic persistence window (Theorem 2) ---
  // For each candidate k in archive replicas (n_reps=1024), define E_hull = dg_max - dg_k.
  // Nucleation: log_jss_k >= log_J_min. Persistence against solid-state decay k->0:
  // using gamma_ss = 0.9, kappa_ss = 0, D_ss = exp(-5), driving force dE_k = dg_max - dg_k.
  // Count phases in the window: accessible, persistent, both (isolated metastable), and compare vs E_hull < 0.05.
  int p_total = 0, p_acc = 0, p_pers = 0, p_both = 0, p_hull_low = 0, p_hull_low_acc = 0, p_hull_low_pers = 0;
  int p_meta_both = 0, p_meta_both_high_ehull = 0;
  double log_J_min = -10.0, log_J_decay_max = -20.0;
  double gamma_ss = 0.9, D_ss = std::exp(-5.0);
  double max_ehull_isolated = 0.0;
  for (int r = 0; r < n_reps; ++r) {
    double dg_max = -1e300;
    for (int j = 0; j < M; ++j) dg_max = std::max(dg_max, rows[r * M + j].dg);
    for (int j = 0; j < M; ++j) {
      const auto& cw = rows[r * M + j];
      double ehull = dg_max - cw.dg;
      bool acc = (cw.log_jss_adapt >= log_J_min);
      bool pers = false;
      if (ehull <= 1e-12) {
        pers = true; // ground state itself
      } else {
        double W_dec = (4.0 * std::pow(gamma_ss, 3)) / (27.0 * ehull * ehull);
        double logA_dec = std::log(D_ss * std::sqrt(gamma_ss) / (3.0 * std::sqrt(M_PI)));
        double logJ_dec = logA_dec - W_dec;
        pers = (logJ_dec <= log_J_decay_max);
      }
      p_total++;
      if (acc) p_acc++;
      if (pers) p_pers++;
      if (acc && pers) p_both++;
      if (ehull <= 0.05) {
        p_hull_low++;
        if (acc) p_hull_low_acc++;
        if (pers) p_hull_low_pers++;
      }
      if (ehull > 1e-12 && acc && pers) {
        p_meta_both++;
        if (ehull > 0.05) p_meta_both_high_ehull++;
        max_ehull_isolated = std::max(max_ehull_isolated, ehull);
      }
    }
  }

  // --- F: Exact analytic checks & overflow stress test ---
  double ov_cost = 0.7, ov_bend = 0.0, ov_dg = 0.6;
  int ov_n = 2000;
  double ov_v_end = v_pot(ov_cost, ov_bend, ov_dg, ov_n);
  double ov_orig = eval_orig_linear(ov_cost, ov_bend, ov_dg, 1.0, ov_n);
  ChainResult ov_fix = eval_chain_lse(ov_cost, ov_bend, ov_dg, 1.0, ov_n, Kernel::BD);

  // 3:2 elasticity & envelope theorem check at (cost=1.5, bend=0.2, dg=0.15)
  double ec = 1.5, eb = 0.2, ed = 0.15, eps = 1e-6;
  auto W_of = [](double c, double b, double d) {
    return analyze_barrier(c, b, d, 1.0, 800, 100000).v_star;
  };
  double W0 = W_of(ec, 0.0, ed);
  double el_g = (std::log(W_of(ec * (1.0 + eps), 0.0, ed)) - std::log(W_of(ec * (1.0 - eps), 0.0, ed))) / (2.0 * eps);
  double el_d = (std::log(W_of(ec, 0.0, ed * (1.0 + eps))) - std::log(W_of(ec, 0.0, ed * (1.0 - eps)))) / (2.0 * eps);
  double Wb = W_of(ec, eb, ed);
  double xs = analyze_barrier(ec, eb, ed, 1.0, 800, 100000).x_star;
  double dW_db_fd = (W_of(ec, eb + eps, ed) - W_of(ec, eb - eps, ed)) / (2.0 * eps);
  double dW_dc_fd = (W_of(ec + eps, eb, ed) - W_of(ec - eps, eb, ed)) / (2.0 * eps);
  double dW_dd_fd = (W_of(ec, eb, ed + eps) - W_of(ec, eb, ed - eps)) / (2.0 * eps);

  // Discrete-to-continuum Kramers/Zeldovich convergence (bend=0, dg=0.15)
  std::vector<std::array<double, 5>> kramers_conv;
  for (double gc : {1.0, 1.5, 2.0, 2.5, 3.0, 4.0}) {
    BarrierInfo bi = analyze_barrier(gc, 0.0, 0.15, 1.0, 800, 100000);
    ChainResult cr = eval_chain_lse(gc, 0.0, 0.15, 1.0, bi.n_adapt, Kernel::BD);
    kramers_conv.push_back({gc, bi.i_star, bi.v_star, cr.log_jss, bi.log_J_cnt});
  }

  // Write summary.json
  {
    std::ofstream f(out_dir + "/summary.json");
    f << std::setprecision(15) << "{\n";
    f << "  \"archive_audit\": {\n";
    f << "    \"n_shards\": 4,\n";
    f << "    \"n_replicas\": " << n_reps << ",\n";
    f << "    \"candidates_per_replica\": " << M << ",\n";
    f << "    \"total_candidates\": " << (n_reps * M) << ",\n";
    f << "    \"max_abs_dlogmfpt_linear_vs_lse_800\": " << max_lin_vs_lse << ",\n";
    f << "    \"v800_min\": " << min_v800 << ",\n";
    f << "    \"v800_max\": " << max_v800 << ",\n";
    f << "    \"max_i_star\": " << max_istar << ",\n";
    f << "    \"max_i_minus\": " << max_iminus << ",\n";
    f << "    \"count_i_minus_ge_1\": " << cnt_iminus_ge1 << ",\n";
    f << "    \"count_n_adapt_capped\": " << cnt_capped << ",\n";
    f << "    \"count_v1_neg\": " << cnt_v1_neg << ",\n";
    f << "    \"regime_counts_all\": {\"interior\":" << reg_cnt[0] << ",\"gt800\":" << reg_cnt[1] << ",\"sub1\":" << reg_cnt[2] << ",\"neg_disc\":" << reg_cnt[3] << "},\n";
    f << "    \"truncated_by_shard\": [" << trunc_cnt_sh[0] << "," << trunc_cnt_sh[1] << "," << trunc_cnt_sh[2] << "," << trunc_cnt_sh[3] << "],\n";
    f << "    \"regime_counts_fastest_orig\": {\"interior\":" << fast_reg_orig[0] << ",\"gt800\":" << fast_reg_orig[1] << ",\"sub1\":" << fast_reg_orig[2] << ",\"neg_disc\":" << fast_reg_orig[3] << "},\n";
    f << "    \"regime_counts_fastest_jss\": {\"interior\":" << fast_reg_jss[0] << ",\"gt800\":" << fast_reg_jss[1] << ",\"sub1\":" << fast_reg_jss[2] << ",\"neg_disc\":" << fast_reg_jss[3] << "},\n";
    f << "    \"regime_counts_lowest\": {\"interior\":" << low_reg[0] << ",\"gt800\":" << low_reg[1] << ",\"sub1\":" << low_reg[2] << ",\"neg_disc\":" << low_reg[3] << "},\n";
    f << "    \"max_J_orig_by_shard\": [" << max_j_orig_sh[0] << "," << max_j_orig_sh[1] << "," << max_j_orig_sh[2] << "," << max_j_orig_sh[3] << "],\n";
    f << "    \"max_J_jss_by_shard\": [" << max_j_jss_sh[0] << "," << max_j_jss_sh[1] << "," << max_j_jss_sh[2] << "," << max_j_jss_sh[3] << "],\n";
    f << "    \"lowest_eq_fastest_orig\": " << count_eq(low_idx, fast_orig) << ",\n";
    f << "    \"lowest_eq_fastest_jss\": " << count_eq(low_idx, fast_jss) << ",\n";
    f << "    \"lowest_eq_fastest_cnt\": " << count_eq(low_idx, fast_cnt) << ",\n";
    f << "    \"lowest_eq_fastest_to\": " << count_eq(low_idx, fast_to) << ",\n";
    f << "    \"fastest_changes\": {\n";
    f << "      \"mfpt800_to_1600\": " << count_diff(fast_orig, fast_1600) << ",\n";
    f << "      \"mfpt800_to_3200\": " << count_diff(fast_orig, fast_3200) << ",\n";
    f << "      \"mfpt800_to_adapt\": " << count_diff(fast_orig, fast_adapt) << ",\n";
    f << "      \"mfpt800_to_jss800\": " << count_diff(fast_orig, fast_jss800) << ",\n";
    f << "      \"mfpt800_to_jss_adapt\": " << count_diff(fast_orig, fast_jss) << ",\n";
    f << "      \"jss_bd_to_bdi\": " << count_diff(fast_jss, fast_bdi) << ",\n";
    f << "      \"jss_bd_to_sym\": " << count_diff(fast_jss, fast_sym) << ",\n";
    f << "      \"jss_bd_to_met\": " << count_diff(fast_jss, fast_met) << ",\n";
    f << "      \"jss_adapt_to_Icnt\": " << count_diff(fast_jss, fast_cnt) << ",\n";
    f << "      \"jss_adapt_to_Ito\": " << count_diff(fast_jss, fast_to) << "\n";
    f << "    },\n";
    f << "    \"max_abs_dlogJ_800_vs_adapt_all\": " << max_abs_dlogJ_800_ad << ",\n";
    f << "    \"max_abs_dlogJ_800_vs_adapt_gt800\": " << max_abs_dlogJ_800_ad_trunc << ",\n";
    f << "    \"max_abs_dlogMFPT_800_vs_adapt_all\": " << max_abs_dlogM_800_ad << "\n";
    f << "  },\n";

    f << "  \"gamma0_sweep\": [\n";
    for (size_t i = 0; i < sweep_res.size(); ++i) {
      f << "    "; write_metrics_json(f, sweep_res[i].first, sweep_res[i].second);
      f << (i + 1 < sweep_res.size() ? ",\n" : "\n");
    }
    f << "  ],\n";

    f << "  \"coupling_regimes\": [\n";
    for (size_t i = 0; i < regime_res.size(); ++i) {
      f << "    "; write_metrics_json(f, regime_res[i].first, regime_res[i].second);
      f << (i + 1 < regime_res.size() ? ",\n" : "\n");
    }
    f << "  ],\n";

    f << "  \"persistence_window\": {\n";
    f << "    \"log_J_min\": " << log_J_min << ",\n";
    f << "    \"log_J_decay_max\": " << log_J_decay_max << ",\n";
    f << "    \"gamma_ss\": " << gamma_ss << ",\n";
    f << "    \"D_ss\": " << D_ss << ",\n";
    f << "    \"ehull_cut\": 0.05,\n";
    f << "    \"total\": " << p_total << ",\n";
    f << "    \"accessible\": " << p_acc << ",\n";
    f << "    \"persistent\": " << p_pers << ",\n";
    f << "    \"both_synthesizable\": " << p_both << ",\n";
    f << "    \"hull_low_count\": " << p_hull_low << ",\n";
    f << "    \"hull_low_accessible\": " << p_hull_low_acc << ",\n";
    f << "    \"hull_low_persistent\": " << p_hull_low_pers << ",\n";
    f << "    \"metastable_isolated\": " << p_meta_both << ",\n";
    f << "    \"metastable_isolated_above_0p05\": " << p_meta_both_high_ehull << ",\n";
    f << "    \"max_ehull_isolated\": " << max_ehull_isolated << "\n";
    f << "  },\n";

    f << "  \"analytic_checks\": {\n";
    f << "    \"overflow_test\": {\n";
    f << "      \"n\": " << ov_n << ",\"cost\": " << ov_cost << ",\"bend\": " << ov_bend << ",\"dg\": " << ov_dg << ",\n";
    f << "      \"v_end\": " << ov_v_end << ",\n";
    f << "      \"orig_is_finite\": " << (std::isfinite(ov_orig) ? "true" : "false") << ",\n";
    f << "      \"orig_status\": \"" << (std::isnan(ov_orig) ? "nan" : (std::isinf(ov_orig) ? (ov_orig > 0 ? "+inf" : "-inf") : "finite")) << "\",\n";
    f << "      \"fixed_log_mfpt\": " << ov_fix.log_mfpt << ",\n";
    f << "      \"fixed_log_jss\": " << ov_fix.log_jss << "\n";
    f << "    },\n";
    f << "    \"elasticity_and_envelope\": {\n";
    f << "      \"cost\": " << ec << ",\"bend\": " << eb << ",\"dg\": " << ed << ",\n";
    f << "      \"W_kappa0\": " << W0 << ",\"W_kappa0p2\": " << Wb << ",\n";
    f << "      \"dlnW_dlnGamma_fd\": " << el_g << ",\"dlnW_dlnGamma_exact\": 3.0,\n";
    f << "      \"dlnW_dlnDmu_fd\": " << el_d << ",\"dlnW_dlnDmu_exact\": -2.0,\n";
    f << "      \"x_star\": " << xs << ",\n";
    f << "      \"dW_dbend_fd\": " << dW_db_fd << ",\"dW_dbend_exact\": " << xs << ",\n";
    f << "      \"dW_dcost_fd\": " << dW_dc_fd << ",\"dW_dcost_exact\": " << (xs * xs) << ",\n";
    f << "      \"dW_ddg_fd\": " << dW_dd_fd << ",\"dW_ddg_exact\": " << (-xs * xs * xs) << "\n";
    f << "    },\n";
    f << "    \"kramers_convergence\": [\n";
    for (size_t i = 0; i < kramers_conv.size(); ++i) {
      auto& a = kramers_conv[i];
      f << "      {\"cost\":" << a[0] << ",\"i_star\":" << a[1] << ",\"W_star\":" << a[2]
        << ",\"log_jss\":" << a[3] << ",\"log_j_cnt\":" << a[4]
        << ",\"diff\":" << (a[3] - a[4]) << "}" << (i + 1 < kramers_conv.size() ? ",\n" : "\n");
    }
    f << "    ]\n";
    f << "  }\n";
    f << "}\n";
  }

  // Write full compact TSV of all 40,960 candidates for raw_metrics.json.gz packaging
  {
    std::ofstream f(out_dir + "/candidates.tsv");
    f << std::setprecision(17);
    f << "sh\trep\tj\tg\tdelta\tbend\tdg\tdist\tlog_mfpt_800\tlog_mfpt_adapt\tlog_jss_800\tlog_jss_adapt\tlog_jss_sym\tlog_jss_met\tlog_j_cnt\tI_cnt\tI_to\ti_star\tw_star\tregime\tn_adapt\n";
    for (const auto& c : rows) {
      f << c.sh << '\t' << c.rep << '\t' << c.j << '\t' << c.g << '\t' << c.delta << '\t' << c.bend << '\t'
        << c.dg << '\t' << c.dist << '\t' << c.log_mfpt_800 << '\t' << c.log_mfpt_adapt << '\t'
        << c.log_jss_800 << '\t' << c.log_jss_adapt << '\t' << c.log_jss_sym << '\t' << c.log_jss_met << '\t'
        << c.log_j_cnt << '\t' << c.I_cnt << '\t' << c.I_to << '\t' << c.i_star << '\t' << c.w_star << '\t'
        << c.regime << '\t' << c.n_adapt << '\n';
    }
  }
  return 0;
}

} // namespace

int main(int argc, char** argv) {
  if (argc >= 3 && std::string(argv[1]) == "--suite") {
    return run_suite(argv[2]);
  }
  if (argc < 4) {
    std::cerr << "Usage: solve_fixed 1112 <shard> <out.json> [small]\n"
              << "   or: solve_fixed --suite <out_dir>\n";
    return 1;
  }
  int pc = std::atoi(argv[1]);
  int sh = std::atoi(argv[2]);
  std::string out = argv[3];
  bool small = (argc > 4);
  if (pc != 1112) {
    std::cerr << "This fixed solver addresses PC-1112 (cluster else branch) only.\n";
    return 2;
  }
  int nr = small ? 2 : 256;
  int n0 = small ? 100 : 800;
  int n_max = small ? 5000 : 100000;
  std::vector<std::string> rows(nr);
  int finished = 0;

  #pragma omp parallel for schedule(dynamic)
  for (int i = 0; i < nr; ++i) {
    uint64_t seed = static_cast<uint64_t>(pc) * 1000000000ULL
                  + static_cast<uint64_t>(sh) * 1000000ULL
                  + static_cast<uint64_t>(i);
    std::mt19937_64 rng(seed);
    double g = 0.7 + 0.25 * sh;
    double delta = 0.15 + safe_un(rng) * 0.3;
    double bend = -0.3 + 0.6 * safe_un(rng);

    double emin = -std::numeric_limits<double>::infinity();
    double peak = -std::numeric_limits<double>::infinity();
    int rank = -1, fast = -1;
    double log_total = -std::numeric_limits<double>::infinity();

    std::ostringstream o;
    o << std::setprecision(17) << "\"seed\":" << seed
      << ",\"surface\":" << g << ",\"driving\":" << delta << ",\"curvature\":" << bend
      << ",\"candidates\":[";
    for (int j = 0; j < 40; ++j) {
      double dg = delta * (0.5 + safe_un(rng));
      double dist = safe_un(rng);
      double cost = g * (0.5 + dist);
      double D = std::exp(-3.0 * dist);
      BarrierInfo bi = analyze_barrier(cost, bend, dg, D, n0, n_max);
      ChainResult cr = eval_chain_lse(cost, bend, dg, D, bi.n_adapt, Kernel::BD);
      if (dg > emin) { emin = dg; rank = j; }
      if (cr.log_jss > peak) { peak = cr.log_jss; fast = j; }
      log_total = logaddexp(log_total, cr.log_jss);
      o << (j ? "," : "") << "[" << dg << "," << dist << "," << cr.log_jss << ","
        << cr.log_mfpt << "," << bi.i_star << "," << bi.regime << "," << bi.n_adapt << "]";
    }
    o << "],\"lowest\":" << rank << ",\"fastest\":" << fast
      << ",\"dominant_fraction\":" << std::exp(peak - log_total);

    std::string s = o.str();
    // Fixed: also catch :-inf (missing in original solve.cpp line 28)
    if (s.find(":nan") != std::string::npos || s.find(":inf") != std::string::npos || s.find(":-inf") != std::string::npos) {
      std::cerr << "Non-finite output detected at replica " << i << "\n";
      std::abort();
    }
    #pragma omp critical
    {
      rows[i] = "{" + s + "}";
      if (++finished == nr || finished % 16 == 0) {
        std::ofstream f(out + ".tmp");
        f << "{\"pc\":" << pc << ",\"shard\":" << sh << ",\"target\":" << nr << ",\"replicas\":[";
        int k = 0;
        for (const auto& v : rows) if (!v.empty()) f << (k++ ? "," : "") << v;
        f << "]}\n";
        f.close();
        if (!f || std::rename((out + ".tmp").c_str(), out.c_str())) std::abort();
      }
    }
  }
  return 0;
}
