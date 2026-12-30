// Zero-dependency ISO C++17 independent cross-check for PC-2349 (Theorems 1-5).
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror scripts/crosscheck.cpp -o crosscheck
#include <algorithm>
#include <cmath>
#include <complex>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

namespace {

constexpr double kPi = 3.141592653589793238462643383279502884;

// Standard 16-point Gauss-Legendre nodes/weights on [-1, 1] used compositely (high accuracy).
void gl16(std::vector<double>& x, std::vector<double>& w) {
    x = {
        -0.989400934991649932596, -0.944575023073232576078,
        -0.865631202387831743880, -0.755404408355003033895,
        -0.617876244402643748447, -0.458016777657227386342,
        -0.281603550779258913230, -0.095012509837637440185,
         0.095012509837637440185,  0.281603550779258913230,
         0.458016777657227386342,  0.617876244402643748447,
         0.755404408355003033895,  0.865631202387831743880,
         0.944575023073232576078,  0.989400934991649932596
    };
    w = {
        0.027152459411754094852, 0.062253523938647892863,
        0.095158511682492784810, 0.124628971255533872052,
        0.149595988816576732081, 0.169156519395002538189,
        0.182603415044923588867, 0.189450610455068496285,
        0.189450610455068496285, 0.182603415044923588867,
        0.169156519395002538189, 0.149595988816576732081,
        0.124628971255533872052, 0.095158511682492784810,
        0.062253523938647892863, 0.027152459411754094852
    };
}

template <typename F>
double quad_composite(F&& f, double a, double b, int panels) {
    std::vector<double> gx, gw;
    gl16(gx, gw);
    double h = (b - a) / panels;
    double sum = 0.0;
    for (int p = 0; p < panels; ++p) {
        double lo = a + p * h;
        double mid = lo + 0.5 * h;
        double half = 0.5 * h;
        for (size_t k = 0; k < gx.size(); ++k) {
            sum += gw[k] * f(mid + half * gx[k]);
        }
    }
    return sum * 0.5 * h;
}

double bessel_k_int(double nu, double x) {
    // K_nu(x) = int_0^inf exp(-x cosh t) cosh(nu t) dt
    double tmax = std::acosh(std::max(1.5, 48.0 / x));
    return quad_composite([&](double t) {
        return std::exp(-x * std::cosh(t)) * std::cosh(nu * t);
    }, 0.0, tmax, 64);
}

// Bisection root finder on [lo, hi] where fn(lo) and fn(hi) have opposite signs.
template <typename F>
double bisect(F&& fn, double lo, double hi) {
    double flo = fn(lo);
    for (int i = 0; i < 100; ++i) {
        double mid = 0.5 * (lo + hi);
        double fm = fn(mid);
        if (flo * fm <= 0.0) {
            hi = mid;
        } else {
            lo = mid;
            flo = fm;
        }
    }
    return 0.5 * (lo + hi);
}

struct ShenkerTerm { double c; double q; };

double shenker_f(double l, double B, const std::vector<ShenkerTerm>& terms) {
    double e = std::exp(-B / std::sqrt(l));
    double s = 0.0;
    for (const auto& t : terms) s += t.c * std::pow(l, t.q) * e;
    return s;
}

double shenker_fp(double l, double B, const std::vector<ShenkerTerm>& terms) {
    double e = std::exp(-B / std::sqrt(l));
    double s = 0.0;
    for (const auto& t : terms) {
        s += t.c * e * (t.q * std::pow(l, t.q - 1.0) + std::pow(l, t.q) * B / (2.0 * std::pow(l, 1.5)));
    }
    return s;
}

double shenker_fpp(double l, double B, const std::vector<ShenkerTerm>& terms) {
    double e = std::exp(-B / std::sqrt(l));
    double x = B / std::sqrt(l);
    double s = 0.0;
    for (const auto& t : terms) {
        s += t.c * std::pow(l, t.q - 2.0) * e * ((t.q + 0.5 * x) * (t.q + 0.5 * x) - (t.q + 0.75 * x));
    }
    return s;
}

double shenker_dlnV_e8(double l, double B, const std::vector<ShenkerTerm>& terms) {
    double ba = 30.0 / (8.0 * kPi * kPi);
    double fv = shenker_f(l, B, terms);
    double fpv = shenker_fp(l, B, terms);
    double fppv = shenker_fpp(l, B, terms);
    double lgp = fv - l * fpv;
    double one_p_lgp = 1.0 + lgp;
    double fac = (1.0 + ba * l) / (ba * l);
    double Aeff = fac * fac * one_p_lgp;
    double dAeff = (-2.0 * (1.0 + ba * l) / (ba * ba * l * l * l)) * one_p_lgp + fac * fac * (-l * fppv);
    double gp = lgp / l;
    double d_exp = gp + (fv + 1.0 - l * fpv) / (ba * l * l);
    return dAeff / (Aeff - 3.0) + 1.0 / l + d_exp;
}

double abs_eta(std::complex<double> T) {
    std::complex<double> q = std::exp(std::complex<double>(0.0, 2.0 * kPi) * T);
    std::complex<double> prod(1.0, 0.0);
    std::complex<double> qk = q;
    for (int k = 1; k <= 40; ++k) {
        prod *= (std::complex<double>(1.0, 0.0) - qk);
        qk *= q;
    }
    std::complex<double> pref = std::exp(std::complex<double>(0.0, kPi / 12.0) * T);
    return std::abs(pref * prod);
}

double I1_n0(double n) {
    // -int_1^inf t^{-3} exp(-2 pi n t) dt via substitution u = 1/t in [0, 1]
    double c = 2.0 * kPi * n;
    return -quad_composite([&](double u) {
        return u * std::exp(-c / u);
    }, 0.0, 1.0, 64);
}

double I2_nm(double n, int m) {
    double c = 2.0 * kPi * n;
    return -2.0 * quad_composite([&](double x) {
        double a = std::sqrt(1.0 - x * x);
        double fn = quad_composite([&](double t) {
            return std::exp(-c * t) / (t * t * t);
        }, a, 1.0, 4);
        return std::cos(2.0 * kPi * m * x) * fn;
    }, 0.0, 0.5, 16);
}

double json_num(const std::string& content, const std::string& key) {
    std::string pat = "\"" + key + "\":";
    size_t pos = content.find(pat);
    if (pos == std::string::npos) {
        throw std::runtime_error("Missing JSON key: " + key);
    }
    pos += pat.size();
    while (pos < content.size() && (content[pos] == ' ' || content[pos] == '\t' || content[pos] == '"')) {
        ++pos;
    }
    size_t end = pos;
    while (end < content.size() && content[end] != '"' && content[end] != ',' && content[end] != '\n' && content[end] != '}') {
        ++end;
    }
    return std::stod(content.substr(pos, end - pos));
}

std::string slurp(const std::string& path) {
    std::ifstream ifs(path);
    if (!ifs) throw std::runtime_error("Cannot open " + path);
    std::string s((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    // Narrow to crosscheck_scalars block
    size_t blk = s.find("\"crosscheck_scalars\"");
    if (blk != std::string::npos) return s.substr(blk);
    return s;
}

double rel(double a, double b) {
    return std::abs(a - b) / std::max(std::abs(b), 1e-30);
}

}  // namespace

int main(int argc, char** argv) {
    std::string out_path = (argc > 1) ? argv[1] : "data/crosscheck_results.json";

    const std::string s1 = slurp("data/results_t1.json");
    const std::string s2 = slurp("data/results_t2.json");
    const std::string s3 = slurp("data/results_t3.json");
    const std::string s4 = slurp("data/results_t4.json");
    const std::string s5 = slurp("data/results_t5.json");

    // Theorem 1
    double p4 = 2.0;
    double xi_fold = p4 * (p4 + 2.0) / ((p4 + 1.0) * (p4 + 1.0));
    double xi_mid = 0.5 * (xi_fold + 1.0);
    double c1 = 1.0, c3 = 1e4, c2 = -2.0 * std::sqrt(xi_mid * c1 * c3);
    double disc = (p4 + 1.0) * (p4 + 1.0) * c2 * c2 - 4.0 * p4 * (p4 + 2.0) * c1 * c3;
    double y_plus = (-(p4 + 1.0) * c2 + std::sqrt(disc)) / (2.0 * (p4 + 2.0) * c3);
    double V_plus = std::pow(y_plus, p4) * (c1 + c2 * y_plus + c3 * y_plus * y_plus);
    double err_t1 = std::max({
        rel(xi_fold, json_num(s1, "D4_xi_fold")),
        rel(1.0 - xi_fold, json_num(s1, "D4_xi_width")),
        rel(-12.0, json_num(s1, "D4_eta_V_12_max")),
        rel(-22.5, json_num(s1, "D10_eta_V_12_max")),
        rel(4.0 / std::sqrt(2.0), json_num(s1, "D4_1loop_slope")),
        rel(10.0 / std::sqrt(8.0), json_num(s1, "D10_1loop_slope")),
        rel(y_plus, json_num(s1, "D4_sample_y_plus")),
        rel(V_plus, json_num(s1, "D4_sample_V_plus")),
    });

    // Theorem 2: 2506.04059v2 audit + escape witness
    double A = 2.40e-5, B = 1.10e-4, C2 = 36.0, D = 6.30e-6;
    double a = 2.0 * kPi / 9.0, b = 1.0 / 3.0, gs = 0.137;
    double Phi = std::log(gs), sig = 0.5 * std::log(2.0 * B / A);
    double e2p = std::exp(2.0 * Phi), em2s = std::exp(-2.0 * sig), em4s = em2s * em2s, em6s = em4s * em2s;
    double emp = 1.0 / gs;
    double vnp = D * std::exp(b * Phi) * std::exp(-2.0 * a * emp);
    double hstar = b + 2.0 * a * emp;
    double vA = e2p * (-A * em2s + B * em4s) + vnp;
    double vAp = 2.0 * e2p * (-A * em2s + B * em4s) + vnp * hstar;
    double vB = A * e2p * em2s - B * e2p * em4s + C2 * em6s + vnp;
    double vBs = e2p * (-2.0 * A * em2s + 4.0 * B * em4s) - 6.0 * C2 * em6s;
    double Phi_sc = std::log(A * A / (2.0 * a * D * B)) / (a - 2.0);
    double C0 = A * A / (4.0 * B);
    double v_sc = C0 * std::exp(2.0 * Phi_sc) * (2.0 / a - 1.0);
    double vpp_sc = 2.0 * C0 * std::exp(2.0 * Phi_sc) * (a - 2.0);
    double u_esc = (2.0 + std::sqrt(4.0 - 12.0 * 0.26)) / (6.0 * 0.26);
    double v_esc = u_esc * (1.0 - u_esc + 0.26 * u_esc * u_esc);
    double err_t2 = std::max({
        rel(hstar, json_num(s2, "h_star_2506")),
        rel(vA, json_num(s2, "V_appA_2506")),
        rel(vAp, json_num(s2, "dV_dPhi_appA_2506")),
        rel(vB, json_num(s2, "V_appB_2506")),
        rel(vBs, json_num(s2, "dV_dsigma_appB_2506")),
        rel(v_sc, json_num(s2, "V_single_crit_2506")),
        rel(vpp_sc, json_num(s2, "Vpp_single_crit_2506")),
        rel(u_esc, json_num(s2, "u_esc")),
        rel(v_esc, json_num(s2, "V_esc")),
    });

    // Theorem 3: Chowla-Selberg & 2212.03876 closed forms
    double g14 = std::tgamma(0.25);
    double g13 = std::tgamma(1.0 / 3.0);
    double B0 = std::pow(g14, 8) / (192.0 * std::pow(kPi, 4));
    double V_i_n0 = (std::pow(2.0, 9) * std::pow(kPi, 9) / std::pow(g14, 12)) * (3.3 - 3.0);
    double V_r_n0 = (std::pow(4.0, 6) * std::pow(kPi, 12) / (27.0 * std::pow(g13, 18))) * (4.0 - 3.0);
    double V_i_m1 = (std::pow(2.0, 13) * std::pow(kPi, 17)) / (49.0 * 27.0 * 25.0 * std::pow(g14, 4));
    double A_bnd_m1 = 2.0 / 3.0 + 55.0 * std::pow(g14, 8) / (576.0 * std::pow(kPi, 4));
    double ei = abs_eta(std::complex<double>(0.0, 1.0));
    double er = abs_eta(std::complex<double>(-0.5, std::sqrt(3.0) / 2.0));
    // Shenker linear-multiplet Examples 1-3: truncated-g4 inversion & pure-E8 Eq. (4.19) minima
    std::vector<ShenkerTerm> ex1_t = {{26.0, 0.0}};
    std::vector<ShenkerTerm> ex2_t = {{-7372.0, 0.0}, {7254.0, -0.5}};
    std::vector<ShenkerTerm> ex3_t = {{10.0, 0.0}, {9.0, 0.5}};
    double ex1_l_tr = bisect([&](double l) { return l / (1.0 + shenker_f(l, kPi, ex1_t)) - 0.5 * 0.99 * 0.99; }, 0.8, 2.0);
    double ex1_f_tr = shenker_f(ex1_l_tr, kPi, ex1_t);
    double ex1_l_e8 = bisect([&](double l) { return shenker_dlnV_e8(l, kPi, ex1_t); }, 1.1, 1.9);
    double ex1_f_e8 = shenker_f(ex1_l_e8, kPi, ex1_t);
    double ex1_g4_e8 = std::sqrt(2.0 * ex1_l_e8 / (1.0 + ex1_f_e8));
    double ex2_l_e8 = bisect([&](double l) { return shenker_dlnV_e8(l, 2.0 * kPi, ex2_t); }, 0.45, 0.58);
    double ex2_f_e8 = shenker_f(ex2_l_e8, 2.0 * kPi, ex2_t);
    double ex3_l_tr = bisect([&](double l) { return l / (1.0 + shenker_f(l, 0.6 * kPi, ex3_t)) - 0.5 * 0.70 * 0.70; }, 0.4, 1.2);
    double ex3_f_tr = shenker_f(ex3_l_tr, 0.6 * kPi, ex3_t);
    double ex3_l_e8 = bisect([&](double l) { return shenker_dlnV_e8(l, 0.6 * kPi, ex3_t); }, 0.60, 1.0);
    double ex3_f_e8 = shenker_f(ex3_l_e8, 0.6 * kPi, ex3_t);
    double ex3_g4_e8 = std::sqrt(2.0 * ex3_l_e8 / (1.0 + ex3_f_e8));
    double err_t3 = std::max({
        rel(B0, json_num(s3, "B0_T_i")),
        rel(2.0 + B0, json_num(s3, "A_max_T_i_n0")),
        rel(2.0 - B0, json_num(s3, "A_min_T_i_n0")),
        rel(V_i_n0, json_num(s3, "V_T_i_n0_A3p3")),
        rel(V_r_n0, json_num(s3, "V_T_rho_n0_A4p0")),
        rel(V_i_m1, json_num(s3, "V_T_i_m1_n0")),
        rel(A_bnd_m1, json_num(s3, "A_bound_T_i_m1")),
        rel(ei, json_num(s3, "eta_i_abs")),
        rel(er, json_num(s3, "eta_rho_abs")),
        rel(ex1_f_tr, json_num(s3, "Ex1_f_trunc_g4")),
        rel(ex1_l_e8, json_num(s3, "Ex1_ell_E8_min")),
        rel(ex1_g4_e8, json_num(s3, "Ex1_g4_E8_min")),
        rel(ex1_f_e8, json_num(s3, "Ex1_f_E8_min")),
        rel(ex2_l_e8, json_num(s3, "Ex2_ell_E8_min")),
        rel(ex2_f_e8, json_num(s3, "Ex2_f_E8_min")),
        rel(ex3_f_tr, json_num(s3, "Ex3_f_trunc_g4")),
        rel(ex3_l_e8, json_num(s3, "Ex3_ell_E8_min")),
        rel(ex3_g4_e8, json_num(s3, "Ex3_g4_E8_min")),
        rel(ex3_f_e8, json_num(s3, "Ex3_f_E8_min")),
    });

    // Theorem 4: Modular integrals & Scherk-Schwarz Bessel K_{5/2} (D=4 noncompact + 1 circle, Eq. 2.18)
    double I002 = I2_nm(0.0, 0);
    double I012 = I2_nm(0.0, 1);
    double I022 = I2_nm(0.0, 2);
    double I0501 = I1_n0(0.5);
    double Im112 = I2_nm(-1.0, 1);
    double x4 = 4.0 * kPi;
    double bes_d4_nu1_r2 = (1.0 / std::pow(2.0 * kPi * 2.0, 4.0)) * std::pow(2.0, -1.5) * std::pow(kPi, -2.5)
                         * std::pow(x4, 2.5) * bessel_k_int(2.5, x4);
    double z5_val = 0.0;
    for (int k = 10000; k >= 1; --k) z5_val += 1.0 / std::pow(static_cast<double>(k), 5.0);
    double massless_d4_nu1_r2 = 93.0 * z5_val / (1024.0 * std::pow(kPi, 6.0) * 16.0);
    double err_t4 = std::max({
        rel(I002, json_num(s4, "I_0_0_2")),
        rel(I012, json_num(s4, "I_0_1_2")),
        rel(I022, json_num(s4, "I_0_2_2")),
        rel(I0501, json_num(s4, "I_0p5_0_1")),
        rel(Im112, json_num(s4, "I_m1_1_2")),
        rel(bes_d4_nu1_r2, json_num(s4, "bessel_D4_nu1_R2")),
        rel(massless_d4_nu1_r2, json_num(s4, "massless_D4_nu1_R2")),
    });

    // Theorem 5: Banks-Zaks 2-loop & exact Bessel s=5/2 (D=4 noncompact + 1 circle) 3-loop dS no-go
    double Rmix = 1.0 / (9.0 * kPi);
    double xmix = 2.0 / 9.0;
    double L1m = -std::pow(1.0 / Rmix, 2.0) * std::exp(-2.0 * kPi * Rmix);
    double L2m = std::pow(1.0 / Rmix, 4.0);
    double gs_mix = std::sqrt(-5.0 * L1m / (9.0 * L2m));
    double lam_mix = (4.0 / 9.0) * L1m * std::pow(gs_mix, 2.5);
    double T1m = L1m * std::pow(gs_mix, 2.5);
    double T2m = L2m * std::pow(gs_mix, 4.5);
    double p1m = -2.0 / Rmix - 2.0 * kPi, p2m = -4.0 / Rmix;
    double p1pm = 2.0 / (Rmix * Rmix), p2pm = 4.0 / (Rmix * Rmix);
    double Hpp = 6.25 * T1m + 20.25 * T2m;
    double HpR = 2.5 * p1m * T1m + 4.5 * p2m * T2m;
    double HRR = (p1pm + p1m * p1m) * T1m + (p2pm + p2m * p2m) * T2m;
    double detH = Hpp * HRR - HpR * HpR;
    double R4d = 1.0 / (3.0 * kPi);
    double R9d = 1.0 / (4.0 * kPi);
    double s52_ratio_mix = 1.0 + xmix * xmix * (xmix + 1.0) / (4.0 * (xmix * xmix + 3.0 * xmix + 3.0));
    double s52_over_asymp_mix = (xmix * xmix + 3.0 * xmix + 3.0) / (xmix * xmix);
    double x52K52_0p5 = std::pow(0.5, 2.5) * bessel_k_int(2.5, 0.5);
    double x52K52_1p5 = std::pow(1.5, 2.5) * bessel_k_int(2.5, 1.5);
    double x52K52_2p0 = std::pow(2.0, 2.5) * bessel_k_int(2.5, 2.0);
    double dx52K52_1p5 = -std::pow(1.5, 2.5) * bessel_k_int(1.5, 1.5);
    double dx52K52_2p0 = -std::pow(2.0, 2.5) * bessel_k_int(1.5, 2.0);
    double xi3 = 0.94, xs = 1.5, Rs = xs / (2.0 * kPi), C3 = 1e4;
    double At3 = std::sqrt(2.0 / kPi) / (4.0 * kPi * kPi);
    double L1s = At3 * std::pow(Rs, -4.0) * x52K52_1p5;
    double u3 = (3.0 * std::sqrt(xi3) + std::sqrt(9.0 * xi3 - 8.0)) / 4.0;
    double eps3 = 1.0 - 2.0 * std::sqrt(xi3) * u3 + u3 * u3;
    double ys = u3 * std::sqrt(L1s / (C3 / std::pow(Rs, 4.0)));
    double Vs = eps3 * L1s * ys * ys;
    double dVs_dR = -(4.0 / Rs) * Vs - (2.0 * kPi / std::pow(Rs, 4.0)) * At3 * ys * ys * std::pow(xs, 2.5) * bessel_k_int(1.5, xs);
    double err_t5 = std::max({
        rel(Rmix, json_num(s5, "mixed_R_star")),
        rel(gs_mix, json_num(s5, "mixed_gs_coeff")),
        rel(lam_mix, json_num(s5, "mixed_Lambda_coeff")),
        rel(detH, json_num(s5, "mixed_det_H")),
        rel(s52_ratio_mix, json_num(s5, "mixed_bessel_s52_ratio_at_x_star")),
        rel(s52_over_asymp_mix, json_num(s5, "mixed_bessel_s52_over_asymp_at_x_star")),
        rel(R4d, json_num(s5, "frame4d_R_star")),
        rel(R9d, json_num(s5, "frame9d_R_star")),
        rel(x52K52_0p5, json_num(s5, "x52K52_at_0p5")),
        rel(x52K52_1p5, json_num(s5, "x52K52_at_1p5")),
        rel(x52K52_2p0, json_num(s5, "x52K52_at_2p0")),
        rel(dx52K52_1p5, json_num(s5, "d_x52K52_at_1p5")),
        rel(dx52K52_2p0, json_num(s5, "d_x52K52_at_2p0")),
        rel(Vs, json_num(s5, "bessel_3L_s52_V_at_1p5_xi0p94")),
        rel(dVs_dR, json_num(s5, "bessel_3L_s52_dVdR_at_1p5_xi0p94")),
    });

    double max_err = std::max({err_t1, err_t2, err_t3, err_t4, err_t5});
    bool passed = (max_err < 1e-11);

    std::filesystem::create_directories(std::filesystem::path(out_path).parent_path());
    std::ofstream ofs(out_path);
    ofs << std::setprecision(16)
        << "{\n"
        << "  \"schema\": \"pc2349-crosscheck/1\",\n"
        << "  \"compiler\": \"g++ -std=c++17 -O2 -Wall -Wextra -Werror\",\n"
        << "  \"max_rel_err_T1\": " << err_t1 << ",\n"
        << "  \"max_rel_err_T2\": " << err_t2 << ",\n"
        << "  \"max_rel_err_T3\": " << err_t3 << ",\n"
        << "  \"max_rel_err_T4\": " << err_t4 << ",\n"
        << "  \"max_rel_err_T5\": " << err_t5 << ",\n"
        << "  \"max_rel_err_all\": " << max_err << ",\n"
        << "  \"passed\": " << (passed ? "true" : "false") << "\n"
        << "}\n";

    std::cout << std::scientific << std::setprecision(3)
              << "CPP17_OK: T1=" << err_t1 << " T2=" << err_t2
              << " T3=" << err_t3 << " T4=" << err_t4 << " T5=" << err_t5 << "\n";
    return passed ? 0 : 1;
}
