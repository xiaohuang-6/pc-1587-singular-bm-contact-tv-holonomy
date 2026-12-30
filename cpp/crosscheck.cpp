// Independent zero-dependency ISO C++17 cross-check for PC-1587.
// Compiles cleanly under: g++ -std=c++17 -O2 -Wall -Wextra -Werror
// Reads no external libraries; parses key numeric values from data/results_t*.json
// and data/audit_report.json and cross-checks Theorems 1b, 1c, 2, 3, 4, and AUD-02.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr double kPi = 3.141592653589793238462643383279502884;

// Minimal JSON scalar extractor for numeric/string-numeric keys in our generated files.
std::string read_file(const std::string& path) {
    std::ifstream ifs(path);
    if (!ifs) {
        throw std::runtime_error("Cannot open file: " + path);
    }
    std::ostringstream oss;
    oss << ifs.rdbuf();
    return oss.str();
}

double extract_number_after(const std::string& text, const std::string& key, size_t start_pos = 0) {
    const std::string pat = "\"" + key + "\"";
    size_t pos = text.find(pat, start_pos);
    if (pos == std::string::npos) {
        throw std::runtime_error("Key not found: " + key);
    }
    pos = text.find(':', pos + pat.size());
    if (pos == std::string::npos) {
        throw std::runtime_error("Colon not found after key: " + key);
    }
    ++pos;
    while (pos < text.size() && (text[pos] == ' ' || text[pos] == '\t' || text[pos] == '\n' || text[pos] == '\r' || text[pos] == '"')) {
        ++pos;
    }
    size_t end = pos;
    while (end < text.size() && (std::isdigit(static_cast<unsigned char>(text[end])) ||
                                 text[end] == '.' || text[end] == '-' || text[end] == '+' ||
                                 text[end] == 'e' || text[end] == 'E')) {
        ++end;
    }
    return std::stod(text.substr(pos, end - pos));
}

size_t find_key_pos(const std::string& text, const std::string& needle, size_t start_pos = 0) {
    size_t pos = text.find(needle, start_pos);
    if (pos == std::string::npos) {
        throw std::runtime_error("Needle not found: " + needle);
    }
    return pos;
}

// Gauss-Legendre nodes/weights on [-1, 1] computed from scratch via Newton iteration.
void gauss_legendre(int n, std::vector<double>& xs, std::vector<double>& ws) {
    xs.assign(static_cast<size_t>(n), 0.0);
    ws.assign(static_cast<size_t>(n), 0.0);
    const int half = n / 2;
    for (int k = 1; k <= half; ++k) {
        double x = std::cos(kPi * (static_cast<double>(k) - 0.25) / (static_cast<double>(n) + 0.5));
        double dp = 0.0;
        for (int it = 0; it < 40; ++it) {
            double p0 = 1.0;
            double p1 = x;
            for (int j = 2; j <= n; ++j) {
                const double p2 = ((2.0 * j - 1.0) * x * p1 - (j - 1.0) * p0) / static_cast<double>(j);
                p0 = p1;
                p1 = p2;
            }
            dp = static_cast<double>(n) * (x * p1 - p0) / (x * x - 1.0);
            const double dx = p1 / dp;
            x -= dx;
            if (std::abs(dx) < 1e-15) break;
        }
        const double w = 2.0 / ((1.0 - x * x) * dp * dp);
        xs[static_cast<size_t>(k - 1)] = -x;
        ws[static_cast<size_t>(k - 1)] = w;
        xs[static_cast<size_t>(n - k)] = x;
        ws[static_cast<size_t>(n - k)] = w;
    }
    if (n % 2 == 1) {
        double p0 = 1.0;
        double p1 = 0.0;
        for (int j = 2; j <= n; ++j) {
            const double p2 = -(static_cast<double>(j - 1)) * p0 / static_cast<double>(j);
            p0 = p1;
            p1 = p2;
        }
        const double dp = static_cast<double>(n) * p0;
        xs[static_cast<size_t>(half)] = 0.0;
        ws[static_cast<size_t>(half)] = 2.0 / (dp * dp);
    }
}

template <typename Fn>
double comp_gl(Fn fn, double a, double b, int panels, const std::vector<double>& gx, const std::vector<double>& gw) {
    const double h = (b - a) / static_cast<double>(panels);
    double sum = 0.0;
    for (int k = 0; k < panels; ++k) {
        const double c = a + (static_cast<double>(k) + 0.5) * h;
        const double hh = 0.5 * h;
        double sub = 0.0;
        for (size_t i = 0; i < gx.size(); ++i) {
            sub += gw[i] * fn(c + hh * gx[i]);
        }
        sum += hh * sub;
    }
    return sum;
}

template <typename Fn>
double integrate_split(Fn fn, const std::vector<double>& pts, int panels_each,
                       const std::vector<double>& gx, const std::vector<double>& gw) {
    double tot = 0.0;
    for (size_t i = 0; i + 1 < pts.size(); ++i) {
        if (pts[i + 1] - pts[i] > 1e-14) {
            tot += comp_gl(fn, pts[i], pts[i + 1], panels_each, gx, gw);
        }
    }
    return tot;
}

double g_rise_eval(double w, double eps) {
    if (w <= 0.0 || w >= kPi) return 0.0;
    const double sw = std::sin(w);
    const double sw2 = sw * sw;
    if (sw2 < 1e-30) return 0.0;
    const double e2 = eps * eps;
    const double arg = -e2 / sw2 - sw2 / e2;
    if (arg < -700.0) return 0.0;
    return std::exp(arg);
}

double drop_eval(double w, double delta) {
    if (w <= kPi || w >= 2.0 * kPi) return 0.0;
    const double sw = std::sin(w);
    const double sw2 = sw * sw;
    if (sw2 < 1e-30) return 0.0;
    const double d2 = delta * delta;
    const double arg = -d2 / sw2;
    if (arg < -700.0) return 0.0;
    return -0.5 * std::exp(arg) / (sw2 + d2);
}

// 5D Theorem 1c: exact Jacobian/sin(phi) and Om_norm for b1 = p1 + k*p0*p2*exp(-p0^2/sig^2), b2 = p2
void eval_5d(double p0, double th, double k, double sig, double& jb_over_sin, double& om_norm) {
    const double s2 = std::max(0.0, 1.0 - p0 * p0);
    const double sp = std::sqrt(s2);
    const double ct = std::cos(th);
    const double st = std::sin(th);
    const double inv_sig2 = 1.0 / (sig * sig);
    const double f = std::exp(-p0 * p0 * inv_sig2);
    const double df_dphi = f * (2.0 * p0 * sp * inv_sig2); // d(exp(-cos^2 phi/sig^2))/dphi
    const double dp0_dphi = -sp;
    const double dsp_dphi = p0;
    const double b1 = sp * ct + k * p0 * sp * st * f;
    const double b2 = sp * st;
    const double db1_dphi = p0 * ct + k * st * (dp0_dphi * sp * f + p0 * dsp_dphi * f + p0 * sp * df_dphi);
    const double db1_dth = -sp * st + k * p0 * sp * ct * f;
    const double db2_dphi = p0 * st;
    const double db2_dth = sp * ct;
    const double jb = db1_dphi * db2_dth - db1_dth * db2_dphi;
    const double term2 = -2.0 * sp * (b1 * db2_dth - b2 * db1_dth);
    const double om = 2.0 * p0 * jb - term2;
    jb_over_sin = jb / sp;
    om_norm = om / (2.0 * sp);
}

}  // namespace

int main(int argc, char** argv) {
    const std::string data_dir = (argc >= 2) ? std::string(argv[1]) : "data";
    std::vector<double> gx, gw;
    gauss_legendre(64, gx, gw);

    // 1. Cross-check Theorem 1b (all 4 deltas)
    const std::string j_t1 = read_file(data_dir + "/results_t1.json");
    double max_rel_t1b = 0.0;
    const std::vector<std::string> deltas = {"0.2", "0.05", "0.01", "0.002"};
    size_t scan = 0;
    for (const auto& ds : deltas) {
        const double delta = std::stod(ds);
        const double eps = std::sqrt(delta);
        const std::vector<double> pts_rise = {0.0, 0.5 * eps, 2.0 * eps, 0.5 * kPi, kPi - 2.0 * eps, kPi - 0.5 * eps, kPi};
        const std::vector<double> pts_drop = {kPi, kPi + 0.5 * delta, kPi + 5.0 * delta, 1.5 * kPi, 2.0 * kPi - 5.0 * delta, 2.0 * kPi - 0.5 * delta, 2.0 * kPi};
        const double I_rise = integrate_split([eps](double w) { return g_rise_eval(w, eps); }, pts_rise, 12, gx, gw);
        const double I_drop = integrate_split([delta](double w) { return drop_eval(w, delta); }, pts_drop, 12, gx, gw);
        const double C_rise = -I_drop / I_rise;
        const double V_E = 2.0 * kPi * (
            integrate_split([C_rise, eps](double w) { const double s = std::sin(w); return 1.0 + s * s * C_rise * g_rise_eval(w, eps); }, pts_rise, 12, gx, gw) +
            integrate_split([delta](double w) { const double s = std::sin(w); return 1.0 + s * s * drop_eval(w, delta); }, pts_drop, 12, gx, gw)
        );
        auto h_rise = [C_rise, eps, &pts_rise, &gx, &gw](double wt) {
            std::vector<double> p;
            p.push_back(wt);
            for (double v : {0.5 * eps, 2.0 * eps, 0.5 * kPi}) {
                if (v > wt + 1e-13) p.push_back(v);
            }
            return -C_rise * integrate_split([eps](double w) { return g_rise_eval(w, eps); }, p, 8, gx, gw);
        };
        auto fp_rise = [&h_rise, C_rise, eps](double w) {
            return std::sin(w) + std::cos(w) * h_rise(w) + std::sin(w) * C_rise * g_rise_eval(w, eps);
        };
        double lo = 0.01 * eps, hi = 3.0 * eps;
        while (fp_rise(lo) > 0.0) lo *= 0.5;
        while (fp_rise(hi) < 0.0) hi = 0.5 * (hi + 0.5 * kPi);
        for (int it = 0; it < 60; ++it) {
            const double mid = 0.5 * (lo + hi);
            if (fp_rise(mid) < 0.0) lo = mid; else hi = mid;
        }
        const double w1 = 0.5 * (lo + hi);
        const double f_w1 = -std::cos(w1) + std::sin(w1) * h_rise(w1);
        const double int_abs_rise = 2.0 * (-1.0 - 2.0 * f_w1);

        auto h_drop = [delta, &pts_drop, &gx, &gw](double wt) {
            std::vector<double> p;
            p.push_back(wt);
            for (double v : {kPi + 0.5 * delta, kPi + 5.0 * delta, 1.5 * kPi}) {
                if (v > wt + 1e-13) p.push_back(v);
            }
            return -integrate_split([delta](double w) { return drop_eval(w, delta); }, p, 8, gx, gw);
        };
        auto fp_drop = [&h_drop, delta](double w) {
            return std::sin(w) + std::cos(w) * h_drop(w) + std::sin(w) * drop_eval(w, delta);
        };
        std::vector<double> ts = {0.0, 0.2, 0.5, 0.8, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 20.0, 50.0, 100.0};
        std::vector<double> ws;
        for (double t : ts) {
            if (delta * t < 1.4) ws.push_back(kPi + delta * t);
        }
        ws.push_back(1.5 * kPi);
        std::vector<double> ext_pts = {kPi};
        for (size_t i = 0; i + 1 < ws.size(); ++i) {
            const double fa = fp_drop(ws[i]);
            const double fb = fp_drop(ws[i + 1]);
            if (fa * fb < 0.0) {
                double a0 = ws[i], b0 = ws[i + 1], va = fa;
                for (int it = 0; it < 60; ++it) {
                    const double m0 = 0.5 * (a0 + b0);
                    const double vm = fp_drop(m0);
                    if (va * vm <= 0.0) b0 = m0; else { a0 = m0; va = vm; }
                }
                ext_pts.push_back(0.5 * (a0 + b0));
            }
        }
        ext_pts.push_back(1.5 * kPi);
        double int_abs_drop = 0.0;
        for (size_t i = 0; i + 1 < ext_pts.size(); ++i) {
            const double f0 = -std::cos(ext_pts[i]) + std::sin(ext_pts[i]) * h_drop(ext_pts[i]);
            const double f1 = -std::cos(ext_pts[i + 1]) + std::sin(ext_pts[i + 1]) * h_drop(ext_pts[i + 1]);
            int_abs_drop += std::abs(f1 - f0);
        }
        int_abs_drop *= 2.0;
        const double q_E = kPi * (int_abs_rise + int_abs_drop);

        const size_t pos = find_key_pos(j_t1, "\"delta\": \"" + ds + "\"", scan);
        const double py_VE = extract_number_after(j_t1, "V_E", pos);
        const double py_qE = extract_number_after(j_t1, "q_E", pos);
        const double rel_v = std::abs(V_E - py_VE) / py_VE;
        const double rel_q = std::abs(q_E - py_qE) / py_qE;
        max_rel_t1b = std::max({max_rel_t1b, rel_v, rel_q});
        scan = pos + 10;
    }

    // 2. Cross-check Theorem 1c (5D, k=4,8,20)
    double max_rel_t1c = 0.0;
    const std::vector<std::pair<double, double>> cfg_5d = {{4.0, 0.1}, {8.0, 0.05}, {20.0, 0.02}};
    const std::vector<std::string> k_strs = {"4", "8", "20"};
    size_t scan5 = find_key_pos(j_t1, "\"theorem_1c_5d_strict_gap\"");
    for (size_t idx = 0; idx < cfg_5d.size(); ++idx) {
        const double k = cfg_5d[idx].first;
        const double sig = cfg_5d[idx].second;
        // Align quadrature splits at exact kink roots where R(p0) == |a0(p0)|!
        auto g_kink = [k, sig](double p0) {
            double u0, o0, u2, o2, u4, o4;
            eval_5d(p0, 0.0, k, sig, u0, o0);
            eval_5d(p0, 0.5 * kPi, k, sig, u2, o2);
            eval_5d(p0, 0.25 * kPi, k, sig, u4, o4);
            const double a0 = 0.5 * (u0 + u2);
            const double a1 = 0.5 * (u0 - u2);
            const double b1 = u4 - a0;
            return std::hypot(a1, b1) - std::abs(a0);
        };
        std::vector<double> raw_pts = {0.0, sig, 3.0 * sig, 6.0 * sig, 1.0};
        const double p_hi = std::min(1.0, 6.0 * sig);
        const double p0_z = sig / std::sqrt(2.0);
        std::vector<double> sgrid;
        for (int j = 1; j < 200; ++j) sgrid.push_back(p0_z * j / 200.0);
        for (int j = 1; j < 100; ++j) sgrid.push_back(p0_z - 0.1 * sig * j / 100.0);
        sgrid.push_back(p0_z);
        for (int j = 1; j < 100; ++j) sgrid.push_back(p0_z + 0.1 * sig * j / 100.0);
        for (int j = 1; j <= 200; ++j) sgrid.push_back(p0_z + (p_hi - p0_z) * j / 200.0);
        std::sort(sgrid.begin(), sgrid.end());
        std::vector<double> sclean;
        for (double v : sgrid) {
            if (v > 0.0 && v < 1.0 && (sclean.empty() || v - sclean.back() > 1e-12)) sclean.push_back(v);
        }
        for (size_t j = 0; j + 1 < sclean.size(); ++j) {
            const double xa = sclean[j], xb = sclean[j + 1];
            const double ga = g_kink(xa), gb = g_kink(xb);
            if (ga * gb <= 0.0) {
                double lo = xa, hi = xb, gl = ga;
                for (int it = 0; it < 60; ++it) {
                    const double mid = 0.5 * (lo + hi);
                    const double gm = g_kink(mid);
                    if (gl * gm <= 0.0) hi = mid; else { lo = mid; gl = gm; }
                }
                raw_pts.push_back(0.5 * (lo + hi));
            }
        }
        std::sort(raw_pts.begin(), raw_pts.end());
        std::vector<double> pts = {raw_pts[0]};
        for (size_t j = 1; j < raw_pts.size(); ++j) {
            if (raw_pts[j] <= 1.0 && raw_pts[j] - pts.back() > 1e-13) pts.push_back(raw_pts[j]);
        }
        auto avg_abs = [k, sig](double p0) {
            double u0, o0, u2, o2, u4, o4;
            eval_5d(p0, 0.0, k, sig, u0, o0);
            eval_5d(p0, 0.5 * kPi, k, sig, u2, o2);
            eval_5d(p0, 0.25 * kPi, k, sig, u4, o4);
            const double a0 = 0.5 * (u0 + u2);
            const double a1 = 0.5 * (u0 - u2);
            const double b1 = u4 - a0;
            const double R = std::hypot(a1, b1);
            if (R == 0.0 || std::abs(a0) >= R) return std::abs(a0);
            const double psi0 = std::acos(-a0 / R);
            return (2.0 / kPi) * (a0 * (psi0 - 0.5 * kPi) + R * std::sin(psi0));
        };
        auto avg_om = [k, sig](double p0) {
            double u0, o0, u2, o2;
            eval_5d(p0, 0.0, k, sig, u0, o0);
            eval_5d(p0, 0.5 * kPi, k, sig, u2, o2);
            return 0.5 * (o0 + o2);
        };
        // Integrate with t^2 endpoint clustering at every kink split (analytic u^4 integrand).
        auto integrate_clustered = [&gx, &gw](auto fn, const std::vector<double>& p_list, int n_sub) {
            double tot = 0.0;
            for (size_t i = 0; i + 1 < p_list.size(); ++i) {
                const double a = p_list[i], b = p_list[i + 1];
                if (b - a <= 1e-14) continue;
                const double mid = 0.5 * (a + b);
                const double h = 1.0 / static_cast<double>(n_sub);
                for (int j = 0; j < n_sub; ++j) {
                    const double c = (static_cast<double>(j) + 0.5) * h;
                    const double hh = 0.5 * h;
                    for (size_t q = 0; q < gx.size(); ++q) {
                        const double t = c + hh * gx[q];
                        const double t2 = t * t;
                        const double wt = hh * gw[q] * 2.0 * t;
                        tot += wt * (mid - a) * fn(a + (mid - a) * t2);
                        tot += wt * (b - mid) * fn(b - (b - mid) * t2);
                    }
                }
            }
            return tot;
        };
        const double q_E = 16.0 * kPi * kPi * kPi * integrate_clustered(avg_abs, pts, 4);
        const double V_E = 32.0 * kPi * kPi * kPi * integrate_clustered(avg_om, pts, 4);
        const size_t pos = find_key_pos(j_t1, "\"k\": \"" + k_strs[idx] + "\"", scan5);
        const double py_qE = extract_number_after(j_t1, "q_E", pos);
        const double py_VE = extract_number_after(j_t1, "V_E", pos);
        max_rel_t1c = std::max({max_rel_t1c, std::abs(q_E - py_qE) / py_qE, std::abs(V_E - py_VE) / py_VE});
        scan5 = pos + 5;
    }

    // 3. Cross-check Theorem 2 (connected Z m=4: alpha = xi + 2 dy, vol = -1, z_dot = 0)
    const std::string j_t2 = read_file(data_dir + "/results_t2.json");
    double max_err_t2 = 0.0;
    for (int i = 1; i <= 50; ++i) {
        const double z = 2.0 * kPi * static_cast<double>(i) / 51.0;
        const double s = std::sin(0.5 * z), c = std::cos(0.5 * z);
        const double g = s * s * s * s;
        const double a = s * s;
        const double b = s * s * std::sin(z);
        const double r0 = std::cos(z);
        const double r1 = 0.5 * (1.0 - std::cos(z));
        const double r2 = -0.5 * std::sin(z);
        const double z_dot = g * r0 + a * r1 + b * r2;
        const double alpha_R = r0 + r1; // alpha(e0)=1, alpha(e1)=2, alpha(e2)=0 -> wait: alpha(e1)=2!
        const double alpha_R_true = r0 + 2.0 * r1;
        // vol check via exact numerical derivatives of (g, a, b)
        const double dg = 2.0 * s * s * s * c;
        const double da = s * c;
        const double db = s * c * std::sin(z) + s * s * std::cos(z);
        // vol = -(ab' - a'b)/g - 2*(b*g'/g - b')
        const double vol = -(a * db - da * b) / g - 2.0 * (b * dg / g - db);
        max_err_t2 = std::max({max_err_t2, std::abs(z_dot), std::abs(alpha_R_true - 1.0), std::abs(vol + 1.0)});
        (void)alpha_R;
    }
    const double py_t2_vol = extract_number_after(j_t2, "vol_in_singular_frame", find_key_pos(j_t2, "m4_sharpness_connected_Z"));
    max_err_t2 = std::max(max_err_t2, std::abs(py_t2_vol + 1.0));

    // 4. Cross-check Theorem 3 (Center-trapping ODE in (s, y1, y2) with T=200, dt=0.025)
    const std::string j_t3 = read_file(data_dir + "/results_t3.json");
    // Analytical Reeb field for alpha = e^{-F}(-dw/w^2) + (-y2/2 + w e^F y1^2) dy1 + (y1/2) dy2, F = (y1^2+y2^2)/2:
    // Compute directly from 3x3 linear system at any (w, y1, y2)!
    auto eval_t3_rhs = [](double s, double y1, double y2, double& ds, double& dy1, double& dy2) {
        const double w = 1.0 / s;
        const double F = 0.5 * (y1 * y1 + y2 * y2);
        const double eF = std::exp(F);
        const double emF = std::exp(-F);
        // In frame (e0 = -w^2 d_w, d_y1, d_y2):
        // alpha = (emF, -0.5*y2 + w*eF*y1^2, 0.5*y1)
        // dalpha(e0, d_y1) = -w^2 d_w(b1) - d_y1(emF) = -w^2*eF*y1^2 + y1*emF
        // dalpha(e0, d_y2) = -w^2 d_w(b2) - d_y2(emF) = y2*emF
        // dalpha(d_y1, d_y2) = d_y1(b2) - d_y2(b1) = 0.5 - (-0.5 + w*eF*y2*y1^2) = 1 - w*eF*y1^2*y2
        const double a0 = emF;
        const double a1 = -0.5 * y2 + w * eF * y1 * y1;
        const double a2 = 0.5 * y1;
        const double d01 = -w * w * eF * y1 * y1 + y1 * emF;
        const double d02 = y2 * emF;
        const double d12 = 1.0 - w * eF * y1 * y1 * y2;
        const double vol = a0 * d12 - a1 * d02 + a2 * d01;
        // R = (d12, -d02, d01) / vol  (since dalpha^T * (d12, -d02, d01) = 0!)
        ds = d12 / vol;
        dy1 = -d02 / vol;
        dy2 = d01 / vol;
    };
    double s = 50.0, y1 = 0.2, y2 = 0.0;
    const double dt = 0.025;
    for (int step = 0; step < 8000; ++step) {
        double k1s, k11, k12, k2s, k21, k22, k3s, k31, k32, k4s, k41, k42;
        eval_t3_rhs(s, y1, y2, k1s, k11, k12);
        eval_t3_rhs(s + 0.5 * dt * k1s, y1 + 0.5 * dt * k11, y2 + 0.5 * dt * k12, k2s, k21, k22);
        eval_t3_rhs(s + 0.5 * dt * k2s, y1 + 0.5 * dt * k21, y2 + 0.5 * dt * k22, k3s, k31, k32);
        eval_t3_rhs(s + dt * k3s, y1 + dt * k31, y2 + dt * k32, k4s, k41, k42);
        s += (dt / 6.0) * (k1s + 2.0 * k2s + 2.0 * k3s + k4s);
        y1 += (dt / 6.0) * (k11 + 2.0 * k21 + 2.0 * k31 + k41);
        y2 += (dt / 6.0) * (k12 + 2.0 * k22 + 2.0 * k32 + k42);
    }
    const size_t pos_t3 = find_key_pos(j_t3, "rk4_T200_dt0025");
    const double py_s_end = extract_number_after(j_t3, "s_end", pos_t3);
    const double err_t3 = std::abs(s - py_s_end) / py_s_end;

    // 5. Cross-check Theorem 4 (connected Z={z=0} on T^3, even m=2,4,6,8,10)
    const std::string j_t4 = read_file(data_dir + "/results_t4.json");
    double max_err_t4 = 0.0;
    const double lam = std::sqrt(2.0);
    for (int m : {2, 4, 6, 8, 10}) {
        for (int i = 1; i <= 40; ++i) {
            const double z = 2.0 * kPi * static_cast<double>(i) / 41.0;
            const double g = std::pow(std::sin(0.5 * z), m);
            const double dg = 0.5 * m * std::pow(std::sin(0.5 * z), m - 1) * std::cos(0.5 * z);
            const double h = std::sin(z);
            const double dh = std::cos(z);
            const double vol = h * dg / g - dh;
            const double expected = (m - 2) * std::cos(0.5 * z) * std::cos(0.5 * z) + 1.0;
            max_err_t4 = std::max(max_err_t4, std::abs(vol - expected));
        }
    }
    const double hol_phi = std::exp(2.0 * kPi);
    const double hol_y = std::exp(2.0 * kPi * lam);
    const double py_hp = extract_number_after(j_t4, "holonomy_phi");
    const double py_hy = extract_number_after(j_t4, "holonomy_y");
    max_err_t4 = std::max({max_err_t4, std::abs(hol_phi - py_hp) / py_hp, std::abs(hol_y - py_hy) / py_hy});

    // 6. Cross-check AUD-02 (#11262 elliptic integral 2 * int_0^{2pi} sqrt(1 + cos^2 y) dy)
    const std::string j_aud = read_file(data_dir + "/audit_report.json");
    const double k1_int = 2.0 * comp_gl([](double y) { const double c = std::cos(y); return std::sqrt(1.0 + c * c); }, 0.0, 2.0 * kPi, 16, gx, gw);
    const double py_aud02 = extract_number_after(j_aud, "computed", find_key_pos(j_aud, "AUD-02"));
    const double err_aud02 = std::abs(k1_int - py_aud02) / py_aud02;

    std::cout << std::scientific << std::setprecision(3);
    std::cout << "CPP17_CROSSCHECK"
              << " T1b_rel=" << max_rel_t1b
              << " T1c_rel=" << max_rel_t1c
              << " T2_abs=" << max_err_t2
              << " T3_rel=" << err_t3
              << " T4_err=" << max_err_t4
              << " AUD02_rel=" << err_aud02
              << "\n";

    if (max_rel_t1b > 1e-12 || max_rel_t1c > 1e-12 || max_err_t2 > 1e-13 ||
        err_t3 > 1e-12 || max_err_t4 > 1e-13 || err_aud02 > 1e-13) {
        std::cerr << "CROSS-CHECK FAILED!\n";
        return 1;
    }
    return 0;
}
