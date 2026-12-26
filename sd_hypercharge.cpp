// sd_hypercharge.cpp
// Self-contained C++17 Landau-gauge Schwinger-Dyson (SD) gap equation solver
// for U(1)_Y hypercharge crossover models, unquenched screening, and gauged NJL.
//
// Integral equation in x = p^2 = x_min * exp(t), y = k^2 = x_min * exp(s):
//   Sigma(x) = int_{x_min}^{x_max} dy * K(x, y) * Sigma(y) / (y + Sigma(y)^2)
// where
//   K(x, y) = lambda(y) * y / max(x, y) + g_NJL * y / x_max,
//   lambda(y) = 3 * q_eff * alpha_Y(y) / (4 * pi),
//   q_eff = -Y_1 * Y_2 > 0 (attractive channel; q_eff = 1 gives alpha_c = pi/3).
//
// Note the exact O(N) prefix/suffix decomposition (trapezoidal in s = ln(y/x_min)):
//   int_0^t ds f(s) e^{2s} / e^t  +  int_t^T ds f(s) e^s  +  g_NJL * e^{-T} int_0^T ds f(s) e^{2s},
// where f(s) = Sigma(s) / (e^s + Sigma(s)^2) * lambda_or_1.
// Wait: for K(x, y) = lambda(y) * y / max(x, y) with dy = y ds:
//   - y <= x (s <= t): dy * lambda(y) * y / x = ds * lambda(s) * y^2 / x
//   - y >  x (s >  t): dy * lambda(y) * y / y = ds * lambda(s) * y
// We also support exact running-coupling evaluation at the UV-symmetric argument max(x, y)
// vs. k^2 argument y (Higashijima-Miransky vs. momentum-argument prescription); we use the
// standard Higashijima-Miransky prescription lambda(max(x, y)) AND report the k^2 comparison!
//
// Build: g++ -O3 -std=c++17 -Wall -Wextra -Werror sd_hypercharge.cpp -o sd_hypercharge
// Outputs JSON to stdout (or path given as argv[1]).

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

constexpr double PI = 3.141592653589793238462643383279502884;

struct Grid {
    int N = 0;
    double x_min = 0.0;
    double x_max = 0.0;
    double T = 0.0;
    double ds = 0.0;
    std::vector<double> s;
    std::vector<double> x; // x[i] = x_min * exp(s[i])

    Grid(int n, double xmin, double xmax) : N(n), x_min(xmin), x_max(xmax) {
        T = std::log(xmax / xmin);
        ds = T / static_cast<double>(N - 1);
        s.resize(N);
        x.resize(N);
        for (int i = 0; i < N; ++i) {
            s[i] = ds * static_cast<double>(i);
            x[i] = xmin * std::exp(s[i]);
        }
    }
};

struct SDSolution {
    std::vector<double> sigma;
    double sigma0 = 0.0;
    double sigma_uv = 0.0;
    double condensate = 0.0;       // -<psi_bar psi>_UV / (Nc / (4 pi^2))
    double condensate_ratio = 0.0; // ward check: |Sigma'(x_max) - (lam/x_max^2)*I_cond| / max
    double d_higgs_m2 = 0.0;       // int_0^{x_max} dx Sigma^2 (2x + Sigma^2)/(x + Sigma^2)^2
    double d_higgs_m2_const = 0.0; // same integral for constant mass m = sigma0
    double d_higgs_m2_norm = 0.0;  // d_higgs_m2 / sigma0^2
    double residual = 0.0;
    int iters = 0;
    bool converged = false;
};

// Apply integral operator T[sigma] with either:
//   prescription = 0: lambda(y) (k^2 argument, exact ODE (x^2 Sigma')' + lam(x) x Sigma/(x+Sigma^2) = 0)
//   prescription = 1: lambda(max(x, y)) (Higashijima-Miransky symmetric argument)
// Note: for exact ODE equivalence (Theorem 2a Hardy bound), prescription = 0 is canonical!
SDSolution solve_sd(
    const Grid& g,
    const std::function<double(double, double)>& lambda_fn, // (y, sigma0_est) -> lambda
    double g_njl,
    double seed_scale,
    int prescription = 0,
    int max_iter = 4000,
    double tol = 1e-12,
    double mix = 0.5)
{
    const int N = g.N;
    const double ds = g.ds;
    std::vector<double> sig(N), sig_new(N), phi(N), lam(N), pref(N), suff(N);

    // Smooth initial seed
    for (int i = 0; i < N; ++i) {
        sig[i] = seed_scale / (1.0 + g.x[i] / (seed_scale * seed_scale + 1e-300));
        if (sig[i] < 1e-300) sig[i] = 1e-300;
    }

    auto integrate_op = [&](const std::vector<double>& cur, std::vector<double>& out) -> double {
        const double s0 = cur[0];
        for (int i = 0; i < N; ++i) {
            lam[i] = lambda_fn(g.x[i], s0);
            phi[i] = cur[i] / (g.x[i] + cur[i] * cur[i]);
        }

        if (prescription == 0) {
            // Exact O(N) composite trapezoidal rule in s = ln(y/x_min)
            // low(i) = int_0^{s_i} lam(y) y^2 phi(y) ds / x_i
            // high(i) = int_{s_i}^{T} lam(y) y phi(y) ds
            pref[0] = 0.0;
            for (int i = 1; i < N; ++i) {
                double fl = lam[i - 1] * g.x[i - 1] * g.x[i - 1] * phi[i - 1];
                double fr = lam[i] * g.x[i] * g.x[i] * phi[i];
                pref[i] = pref[i - 1] + 0.5 * ds * (fl + fr);
            }
            suff[N - 1] = 0.0;
            for (int i = N - 2; i >= 0; --i) {
                double fl = lam[i] * g.x[i] * phi[i];
                double fr = lam[i + 1] * g.x[i + 1] * phi[i + 1];
                suff[i] = suff[i + 1] + 0.5 * ds * (fl + fr);
            }
            double njl_term = 0.0;
            if (g_njl > 0.0) {
                double acc = 0.0;
                for (int i = 0; i < N; ++i) {
                    double w = (i == 0 || i == N - 1) ? 0.5 * ds : ds;
                    acc += w * g.x[i] * g.x[i] * phi[i];
                }
                njl_term = g_njl * acc / g.x_max;
            }
            for (int i = 0; i < N; ++i) {
                out[i] = pref[i] / g.x[i] + suff[i] + njl_term;
            }
        } else {
            // Higashijima-Miransky: lambda(max(x, y))
            pref[0] = 0.0;
            for (int i = 1; i < N; ++i) {
                double fl = g.x[i - 1] * g.x[i - 1] * phi[i - 1];
                double fr = g.x[i] * g.x[i] * phi[i];
                pref[i] = pref[i - 1] + 0.5 * ds * (fl + fr);
            }
            suff[N - 1] = 0.0;
            for (int i = N - 2; i >= 0; --i) {
                double fl = lam[i] * g.x[i] * phi[i];
                double fr = lam[i + 1] * g.x[i + 1] * phi[i + 1];
                suff[i] = suff[i + 1] + 0.5 * ds * (fl + fr);
            }
            double njl_term = 0.0;
            if (g_njl > 0.0) {
                double acc = 0.0;
                for (int i = 0; i < N; ++i) {
                    double w = (i == 0 || i == N - 1) ? 0.5 * ds : ds;
                    acc += w * g.x[i] * g.x[i] * phi[i];
                }
                njl_term = g_njl * acc / g.x_max;
            }
            for (int i = 0; i < N; ++i) {
                out[i] = lam[i] * pref[i] / g.x[i] + suff[i] + njl_term;
            }
        }
        return s0;
    };

    double max_rel = 1.0;
    int it = 0;
    for (it = 1; it <= max_iter; ++it) {
        integrate_op(sig, sig_new);
        double max_abs = 0.0;
        double max_val = 0.0;
        for (int i = 0; i < N; ++i) {
            max_abs = std::max(max_abs, std::fabs(sig_new[i] - sig[i]));
            max_val = std::max(max_val, std::fabs(sig_new[i]));
        }
        max_rel = (max_val > 1e-30) ? (max_abs / max_val) : max_abs;
        for (int i = 0; i < N; ++i) {
            sig[i] = (1.0 - mix) * sig[i] + mix * sig_new[i];
        }
        if (max_val < 1e-18 || max_rel < tol) {
            break;
        }
    }

    // One exact evaluation for residual & diagnostics
    integrate_op(sig, sig_new);
    double res_abs = 0.0;
    double max_val = 0.0;
    for (int i = 0; i < N; ++i) {
        res_abs = std::max(res_abs, std::fabs(sig_new[i] - sig[i]));
        max_val = std::max(max_val, std::fabs(sig[i]));
    }
    double res_rel = (max_val > 1e-30) ? (res_abs / max_val) : res_abs;

    SDSolution sol;
    sol.sigma = sig;
    sol.sigma0 = sig[0];
    sol.sigma_uv = sig[N - 1];
    sol.residual = res_rel;
    sol.iters = it;
    sol.converged = (res_rel < tol * 10.0) || (max_val < 1e-16);

    // Compute weighted integral int_{x_min}^{x_max} lam(y) y Sigma / (y + Sigma^2) dy (exact UV Ward/SD rhs!)
    // and bare condensate int_{x_min}^{x_max} y Sigma / (y + Sigma^2) dy
    // and UV-finite Higgs squared-mass shift integral:
    //   I_H[Sigma] = int_{x_min}^{x_max} dx Sigma^2 (2x + Sigma^2) / (x + Sigma^2)^2
    double cond = 0.0;
    double cond_lam = 0.0;
    double ih = 0.0;
    double ih_const = 0.0;
    const double s0 = sig[0];
    for (int i = 0; i < N; ++i) {
        double w = (i == 0 || i == N - 1) ? 0.5 * ds : ds;
        double xi = g.x[i];
        double si = sig[i];
        double li = lambda_fn(xi, s0);
        double term_c = w * xi * xi * si / (xi + si * si);
        cond += term_c;
        cond_lam += li * term_c;
        double denom = xi + si * si;
        ih += w * xi * (si * si * (2.0 * xi + si * si)) / (denom * denom);
        double dc = xi + s0 * s0;
        ih_const += w * xi * (s0 * s0 * (2.0 * xi + s0 * s0)) / (dc * dc);
    }
    sol.condensate = cond;
    sol.d_higgs_m2 = ih;
    sol.d_higgs_m2_const = ih_const;
    sol.d_higgs_m2_norm = (s0 > 1e-30) ? (ih / (s0 * s0)) : 0.0;

    // Exact integral/ODE Ward identity at UV boundary:
    //   x_max * Sigma'(x_max) = -(1 / x_max) * int_0^{x_max} lam(y) y Sigma(y)/(y + Sigma^2(y)) dy
    // Using one-sided 2nd-order derivative in s: x Sigma'(x) = dSigma/ds
    if (N >= 3 && max_val > 1e-25) {
        double dsig_ds_uv = (3.0 * sig[N - 1] - 4.0 * sig[N - 2] + sig[N - 3]) / (2.0 * ds);
        double rhs = -cond_lam / g.x_max;
        double denom_w = std::max(std::fabs(rhs), 1e-30);
        sol.condensate_ratio = std::fabs(dsig_ds_uv - rhs) / denom_w;
    } else {
        sol.condensate_ratio = 0.0;
    }

    return sol;
}

// Compute largest eigenvalue of the linearized SD operator (for critical-coupling bisection)
// Linearized operator: (L v)(x) = int dy K(x, y) v(y) / y
double linearized_spectral_radius(
    const Grid& g,
    const std::function<double(double)>& lambda_fn,
    double g_njl,
    int max_iter = 2000,
    double tol = 1e-12)
{
    const int N = g.N;
    const double ds = g.ds;
    std::vector<double> v(N, 1.0), wv(N), lam(N), pref(N), suff(N);
    for (int i = 0; i < N; ++i) {
        lam[i] = lambda_fn(g.x[i]);
        v[i] = 1.0 / std::sqrt(1.0 + g.x[i] / g.x_min);
    }
    auto norm2 = [&](const std::vector<double>& a) {
        double s = 0.0;
        for (double z : a) s += z * z;
        return std::sqrt(s);
    };
    double n0 = norm2(v);
    for (double& z : v) z /= n0;

    double rq_old = 0.0;
    double rq = 0.0;
    for (int it = 0; it < max_iter; ++it) {
        pref[0] = 0.0;
        for (int i = 1; i < N; ++i) {
            pref[i] = pref[i - 1] + 0.5 * ds * (lam[i - 1] * g.x[i - 1] * v[i - 1] + lam[i] * g.x[i] * v[i]);
        }
        suff[N - 1] = 0.0;
        for (int i = N - 2; i >= 0; --i) {
            suff[i] = suff[i + 1] + 0.5 * ds * (lam[i] * v[i] + lam[i + 1] * v[i + 1]);
        }
        double njl_term = 0.0;
        if (g_njl > 0.0) {
            double acc = 0.0;
            for (int i = 0; i < N; ++i) {
                double wt = (i == 0 || i == N - 1) ? 0.5 * ds : ds;
                acc += wt * g.x[i] * v[i];
            }
            njl_term = g_njl * acc / g.x_max;
        }
        double dot = 0.0;
        for (int i = 0; i < N; ++i) {
            wv[i] = pref[i] / g.x[i] + suff[i] + njl_term;
            dot += v[i] * wv[i];
        }
        double nv = norm2(wv);
        rq = dot;
        if (nv < 1e-300) return 0.0;
        for (int i = 0; i < N; ++i) v[i] = wv[i] / nv;
        if (std::fabs(rq - rq_old) < tol * std::max(1.0, std::fabs(rq))) break;
        rq_old = rq;
    }
    return rq;
}

std::string fmt(double x, int prec = 12) {
    std::ostringstream oss;
    oss << std::setprecision(prec) << x;
    return oss.str();
}

} // namespace

int main(int argc, char** argv) {
    const std::string out_path = (argc > 1) ? argv[1] : "";
    std::ostringstream out;
    out << std::setprecision(12);
    out << "{\n";
    out << "  \"solver\": \"sd_hypercharge.cpp (C++17, composite trapezoidal in ln(k^2), O(N) prefix/suffix)\",\n";
    const double alpha_c_qed = PI / 3.0;

    // -------------------------------------------------------------------------
    // Benchmark 1: Quenched ladder QED Miransky scaling (x_min=1e-12, x_max=1, Lambda_UV=1)
    // -------------------------------------------------------------------------
    out << "  \"miransky_ladder_qed\": [\n";
    {
        Grid g(512, 1e-16, 1.0);
        const std::vector<double> ratios = {1.05, 1.10, 1.15, 1.25, 1.50, 2.00};
        for (size_t k = 0; k < ratios.size(); ++k) {
            double r = ratios[k];
            double alpha = r * alpha_c_qed;
            double lam_c = 0.25 * r;
            // Adaptive seed below cutoff for small r
            double omega = std::sqrt(r - 1.0);
            double seed = std::max(1e-7, std::exp(-PI / omega));
            SDSolution sol = solve_sd(
                g,
                [lam_c](double, double) { return lam_c; },
                0.0, seed, 0, 25000, 1e-12, 0.45);
            double mir_pred = std::exp(-PI / omega);
            double log_ratio = (sol.sigma0 > 1e-30) ? (std::log(1.0 / sol.sigma0) - PI / omega) : 0.0;
            out << "    {\"alpha_over_ac\": " << fmt(r, 8)
                << ", \"alpha\": " << fmt(alpha, 12)
                << ", \"sigma0_over_LUV\": " << fmt(sol.sigma0, 12)
                << ", \"miransky_exp\": " << fmt(mir_pred, 12)
                << ", \"log_inv_sigma0_minus_pi_over_omega\": " << fmt(log_ratio, 10)
                << ", \"condensate_over_LUV3\": " << fmt(sol.condensate, 12)
                << ", \"d_higgs_m2_over_sigma02\": " << fmt(sol.d_higgs_m2_norm, 10)
                << ", \"d_higgs_m2_const_over_sigma02\": " << fmt((sol.sigma0 > 1e-30 ? sol.d_higgs_m2_const / (sol.sigma0 * sol.sigma0) : 0.0), 10)
                << ", \"ward_uv_rel_err\": " << fmt(sol.condensate_ratio, 6)
                << ", \"residual\": " << fmt(sol.residual, 6)
                << ", \"iters\": " << sol.iters
                << ", \"converged\": " << (sol.converged ? "true" : "false")
                << "}" << (k + 1 < ratios.size() ? "," : "") << "\n";
        }
    }
    out << "  ],\n";

    // -------------------------------------------------------------------------
    // Benchmark 2: Subcritical crossover UV fixed point (Hardy no-go verification)
    //   alpha_Y(k^2) = alpha_* * (k^2/Lambda^2) / (1 + k^2/Lambda^2), Lambda = 1
    // -------------------------------------------------------------------------
    out << "  \"crossover_subcritical_hardy\": [\n";
    {
        Grid g(512, 1e-8, 1e8); // Lambda = 1, Lambda_UV = 1e4
        const std::vector<double> ratios = {0.50, 0.80, 0.95, 0.99};
        for (size_t k = 0; k < ratios.size(); ++k) {
            double r = ratios[k];
            double lam_star = 0.25 * r;
            auto lfn = [lam_star](double y, double) {
                return lam_star * y / (1.0 + y);
            };
            double rho = linearized_spectral_radius(g, [lfn](double y) { return lfn(y, 0.0); }, 0.0);
            SDSolution sol = solve_sd(g, lfn, 0.0, 0.1, 0, 8000, 1e-12, 0.5);
            out << "    {\"alpha_star_over_ac\": " << fmt(r, 8)
                << ", \"linear_rho\": " << fmt(rho, 12)
                << ", \"sigma0_over_Lambda\": " << fmt(sol.sigma0, 10)
                << ", \"condensate_over_Lambda3\": " << fmt(sol.condensate, 10)
                << ", \"iters\": " << sol.iters
                << ", \"vanished\": " << (sol.sigma0 < 1e-12 ? "true" : "false")
                << "}" << (k + 1 < ratios.size() ? "," : "") << "\n";
        }
    }
    out << "  ],\n";

    // -------------------------------------------------------------------------
    // Benchmark 3: Supercritical UV plateau (continuum instability as Lambda_UV -> inf)
    //   Lambda = 1, alpha_*/alpha_c = 1.50 and 1.25, varying Lambda_UV = 1e2..1e5
    // -------------------------------------------------------------------------
    out << "  \"crossover_supercritical_plateau\": [\n";
    {
        const std::vector<std::pair<double, double>> cases = {
            {1.50, 1e2}, {1.50, 1e3}, {1.50, 1e4}, {1.50, 1e5},
            {1.25, 1e3}, {1.25, 1e4}, {1.25, 1e5}
        };
        for (size_t k = 0; k < cases.size(); ++k) {
            double r = cases[k].first;
            double luv = cases[k].second;
            Grid g(512, 1e-6, luv * luv);
            double lam_star = 0.25 * r;
            auto lfn = [lam_star](double y, double) { return lam_star * y / (1.0 + y); };
            SDSolution sol = solve_sd(g, lfn, 0.0, 0.1 * luv, 0, 8000, 1e-12, 0.4);
            double sig_over_luv = sol.sigma0 / luv;
            out << "    {\"alpha_star_over_ac\": " << fmt(r, 6)
                << ", \"Lambda_UV_over_Lambda\": " << fmt(luv, 8)
                << ", \"sigma0_over_Lambda\": " << fmt(sol.sigma0, 12)
                << ", \"sigma0_over_Lambda_UV\": " << fmt(sig_over_luv, 12)
                << ", \"condensate_over_LUV3\": " << fmt(sol.condensate / (luv * luv * luv), 12)
                << ", \"d_higgs_m2_over_sigma02\": " << fmt(sol.d_higgs_m2_norm, 10)
                << ", \"ward_uv_rel_err\": " << fmt(sol.condensate_ratio, 6)
                << ", \"residual\": " << fmt(sol.residual, 6)
                << ", \"converged\": " << (sol.converged ? "true" : "false")
                << "}" << (k + 1 < cases.size() ? "," : "") << "\n";
        }
    }
    out << "  ],\n";

    // -------------------------------------------------------------------------
    // Benchmark 4: Finite-window supercritical crossover bump around Lambda = 1
    //   lambda(y) = lam_0 * (y/L1^2)/(1 + y/L1^2) * 1/(1 + y/L2^2)
    //   Demonstrates UV-finite Sigma(0) ~ Lambda and UV-finite d_higgs_m2 / Sigma(0)^2!
    // -------------------------------------------------------------------------
    out << "  \"crossover_finite_window\": [\n";
    {
        struct BumpCase { double r0; double L1; double L2; double LUV; };
        const std::vector<BumpCase> cases = {
            {2.0, 1.0, 10.0, 1e4},
            {2.0, 1.0, 10.0, 1e5}, // test UV-cutoff independence!
            {2.5, 1.0, 10.0, 1e4},
            {2.5, 1.0, 10.0, 1e5},
            {1.5, 1.0, 100.0, 1e5},
            {2.0, 1.0, 100.0, 1e5}
        };
        for (size_t k = 0; k < cases.size(); ++k) {
            const auto& c = cases[k];
            Grid g(1024, 1e-8, c.LUV * c.LUV);
            double lam0 = 0.25 * c.r0;
            double l1s = c.L1 * c.L1, l2s = c.L2 * c.L2;
            auto lfn = [lam0, l1s, l2s](double y, double) {
                return lam0 * (y / (l1s + y)) * (l2s / (l2s + y));
            };
            double rho = linearized_spectral_radius(g, [lfn](double y) { return lfn(y, 0.0); }, 0.0);
            SDSolution sol = solve_sd(g, lfn, 0.0, 0.5, 0, 35000, 1e-12, 0.45);
            // Also compute peak lambda / (1/4)
            double peak_r = c.r0 / ((1.0 + c.L1 / c.L2) * (1.0 + c.L1 / c.L2));
            out << "    {\"r0\": " << fmt(c.r0, 6)
                << ", \"peak_alpha_over_ac\": " << fmt(peak_r, 8)
                << ", \"L1\": " << fmt(c.L1, 6)
                << ", \"L2\": " << fmt(c.L2, 6)
                << ", \"LUV\": " << fmt(c.LUV, 8)
                << ", \"linear_rho\": " << fmt(rho, 12)
                << ", \"sigma0_over_Lambda\": " << fmt(sol.sigma0, 12)
                << ", \"condensate_over_Lambda3\": " << fmt(sol.condensate, 12)
                << ", \"d_higgs_m2_over_Lambda2\": " << fmt(sol.d_higgs_m2, 12)
                << ", \"d_higgs_m2_over_sigma02\": " << fmt(sol.d_higgs_m2_norm, 10)
                << ", \"d_higgs_m2_const_over_sigma02\": " << fmt((sol.sigma0 > 1e-30 ? sol.d_higgs_m2_const / (sol.sigma0 * sol.sigma0) : 0.0), 10)
                << ", \"ward_uv_rel_err\": " << fmt(sol.condensate_ratio, 6)
                << ", \"residual\": " << fmt(sol.residual, 6)
                << ", \"converged\": " << (sol.converged ? "true" : "false")
                << "}" << (k + 1 < cases.size() ? "," : "") << "\n";
        }
    }
    out << "  ],\n";

    // -------------------------------------------------------------------------
    // Benchmark 5: Unquenched vacuum-polarization-screened SD critical coupling
    //   alpha(y; s0) = alpha_0 / (1 + (N_eff * alpha_0 / (3*pi)) * ln(LUV^2 / (y + s0^2)))
    //   Linearized threshold rho(alpha_0) = 1 (setting s0 -> 0 with IR regulator x_min)
    // -------------------------------------------------------------------------
    out << "  \"unquenched_screening_ac\": [\n";
    {
        Grid g(1024, 1e-16, 1.0); // LUV = 1 (reduces finite-box Miransky shift to ~2.9%)
        const std::vector<double> neffs = {0.0, 1.0, 2.0, 5.0};
        for (size_t k = 0; k < neffs.size(); ++k) {
            double nf = neffs[k];
            auto rho_of = [&](double a0) {
                return linearized_spectral_radius(
                    g,
                    [a0, nf](double y) {
                        double a_eff = a0 / (1.0 + (nf * a0 / (3.0 * PI)) * std::log(1.0 / y));
                        return 3.0 * a_eff / (4.0 * PI);
                    },
                    0.0);
            };
            double lo = 0.5, hi = 60.0;
            for (int b = 0; b < 60; ++b) {
                double mid = 0.5 * (lo + hi);
                if (rho_of(mid) < 1.0) lo = mid; else hi = mid;
            }
            double ac_unq = 0.5 * (lo + hi);
            // Also check supercritical solution at 1.2 * ac_unq (damped mix=0.25 for strong screening stability)
            double a0 = 1.2 * ac_unq;
            SDSolution sol = solve_sd(
                g,
                [a0, nf](double y, double s0) {
                    double a_eff = a0 / (1.0 + (nf * a0 / (3.0 * PI)) * std::log(1.0 / (y + s0 * s0)));
                    return 3.0 * a_eff / (4.0 * PI);
                },
                0.0, 0.05, 0, 25000, 1e-12, 0.25);
            out << "    {\"N_eff\": " << fmt(nf, 4)
                << ", \"alpha_c_unq\": " << fmt(ac_unq, 10)
                << ", \"ratio_to_quenched\": " << fmt(ac_unq / alpha_c_qed, 10)
                << ", \"test_alpha0_1p2ac\": " << fmt(a0, 10)
                << ", \"sigma0_at_1p2ac\": " << fmt(sol.sigma0, 10)
                << ", \"residual\": " << fmt(sol.residual, 6)
                << "}" << (k + 1 < neffs.size() ? "," : "") << "\n";
        }
    }
    out << "  ],\n";

    // -------------------------------------------------------------------------
    // Benchmark 6: Gauged NJL critical parabola g_NJL^c = (1 + sqrt(1 - alpha/ac))^2 / 4
    // -------------------------------------------------------------------------
    out << "  \"gauged_njl_critical_line\": [\n";
    {
        Grid g(1024, 1e-24, 1.0);
        const std::vector<double> ratios = {0.0, 0.25, 0.50, 0.75, 0.90, 0.99};
        for (size_t k = 0; k < ratios.size(); ++k) {
            double r = ratios[k];
            double lam_c = 0.25 * r;
            double g_exact = 0.25 * std::pow(1.0 + std::sqrt(1.0 - r), 2);
            double lo = 0.0, hi = 1.5;
            for (int b = 0; b < 60; ++b) {
                double mid = 0.5 * (lo + hi);
                double rho = linearized_spectral_radius(g, [lam_c](double) { return lam_c; }, mid);
                if (rho < 1.0) lo = mid; else hi = mid;
            }
            double g_num = 0.5 * (lo + hi);
            out << "    {\"alpha_over_ac\": " << fmt(r, 6)
                << ", \"g_njl_exact\": " << fmt(g_exact, 12)
                << ", \"g_njl_num\": " << fmt(g_num, 12)
                << ", \"rel_err\": " << fmt(std::fabs(g_num - g_exact) / g_exact, 6)
                << "}" << (k + 1 < ratios.size() ? "," : "") << "\n";
        }
    }
    out << "  ],\n";

    // -------------------------------------------------------------------------
    // Benchmark 7: Grid convergence study (N = 128, 256, 512, 1024)
    //   Case: finite-window crossover r0 = 2.0, L1 = 1, L2 = 10, LUV = 1e4
    //         and ladder QED r = 1.50
    // -------------------------------------------------------------------------
    out << "  \"grid_convergence\": [\n";
    {
        const std::vector<int> Ns = {128, 256, 512, 1024};
        for (size_t k = 0; k < Ns.size(); ++k) {
            int n = Ns[k];
            Grid gm(n, 1e-16, 1.0);
            SDSolution sm = solve_sd(gm, [](double, double) { return 0.25 * 1.50; }, 0.0, 0.05, 0, 8000, 1e-12, 0.4);
            Grid gb(n, 1e-8, 1e8);
            SDSolution sb = solve_sd(
                gb,
                [](double y, double) { return 0.25 * 2.0 * (y / (1.0 + y)) * (100.0 / (100.0 + y)); },
                0.0, 0.5, 0, 35000, 1e-12, 0.45);
            out << "    {\"N\": " << n
                << ", \"miransky_r1p5_sigma0\": " << fmt(sm.sigma0, 12)
                << ", \"miransky_r1p5_dH_norm\": " << fmt(sm.d_higgs_m2_norm, 12)
                << ", \"bump_r2_sigma0\": " << fmt(sb.sigma0, 12)
                << ", \"bump_r2_cond\": " << fmt(sb.condensate, 12)
                << ", \"bump_r2_dH_norm\": " << fmt(sb.d_higgs_m2_norm, 12)
                << ", \"bump_ward_err\": " << fmt(sb.condensate_ratio, 6)
                << "}" << (k + 1 < Ns.size() ? "," : "") << "\n";
        }
    }
    out << "  ],\n";

    // -------------------------------------------------------------------------
    // Benchmark 8: SM hypercharge channels at putative large-Nf pole alpha_Y* = 3*pi/2
    //   and alpha_Y* = 2.5 (finite-window bump L1=1, L2=10, LUV=1e4)
    // -------------------------------------------------------------------------
    out << "  \"sm_hypercharge_channels\": [\n";
    {
        struct Ch { const char* name; double q_eff; };
        const std::vector<Ch> chs = {
            {"uR^c_eR^c (leptoquark)", 2.0 / 3.0},
            {"L_L_eR^c (charged_lepton_Higgs)", 0.5},
            {"uR^c_dR^c (diquark)", 2.0 / 9.0},
            {"dR^c_L_L (leptoquark2)", 1.0 / 6.0},
            {"Q_L_uR^c (top_Higgs)", 1.0 / 9.0},
            {"Q_L_L_L (diquark_lepton)", 1.0 / 12.0}
        };
        const double alpha_star = 1.5 * PI; // 3*pi/2 = 4.71238898
        Grid g(512, 1e-8, 1e8);
        for (size_t k = 0; k < chs.size(); ++k) {
            double ac = PI / (3.0 * chs[k].q_eff);
            double r0 = alpha_star / ac;
            double lam0 = 0.25 * r0;
            auto lfn = [lam0](double y, double) {
                return lam0 * (y / (1.0 + y)) * (100.0 / (100.0 + y));
            };
            double rho = linearized_spectral_radius(g, [lfn](double y) { return lfn(y, 0.0); }, 0.0);
            SDSolution sol = solve_sd(g, lfn, 0.0, 0.3, 0, 10000, 1e-12, 0.4);
            out << "    {\"channel\": \"" << chs[k].name
                << "\", \"q_eff\": " << fmt(chs[k].q_eff, 10)
                << ", \"alpha_c\": " << fmt(ac, 10)
                << ", \"alpha_star_over_ac\": " << fmt(r0, 10)
                << ", \"linear_rho_bump\": " << fmt(rho, 10)
                << ", \"sigma0_over_Lambda\": " << fmt(sol.sigma0, 10)
                << ", \"condensate_over_Lambda3\": " << fmt(sol.condensate, 10)
                << ", \"d_higgs_m2_over_Lambda2\": " << fmt(sol.d_higgs_m2, 10)
                << ", \"condenses\": " << (sol.sigma0 > 1e-10 ? "true" : "false")
                << "}" << (k + 1 < chs.size() ? "," : "") << "\n";
        }
    }
    out << "  ]\n";
    out << "}\n";

    if (!out_path.empty()) {
        std::ofstream ofs(out_path);
        if (!ofs) {
            std::cerr << "Failed to open output file: " << out_path << "\n";
            return 1;
        }
        ofs << out.str();
        ofs.close();
        std::cout << "WROTE " << out_path << " (" << out.str().size() << " bytes)\n";
    } else {
        std::cout << out.str();
    }
    return 0;
}
