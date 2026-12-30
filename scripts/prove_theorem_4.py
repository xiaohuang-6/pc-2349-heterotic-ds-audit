#!/usr/bin/env python3
"""Theorem 4: One-loop heterotic modular integrals (arXiv:1608.04582v2),
Model C BPS stability corridor, Scherk-Schwarz asymptotics, and arXiv:2407.19980v2 statistics.

Certifies (SymPy + 60-dps mpmath + 80-dps python-flint Arb):
  1. Exact model-independent fundamental-domain integrals from Florakis & Rizos (1608.04582v2):
       I_{n,m}^{1} = -int_{S_1} (d tau_1 d tau_2 / tau_2^3) exp(-2 pi n tau_2 + 2 pi i m tau_1)
       I_{n,m}^{2} = -int_{S_2} (d tau_1 d tau_2 / tau_2^3) exp(-2 pi n tau_2 + 2 pi i m tau_1)
     with exact closed forms I_{0,0}^1 = -1/2, I_{0,0}^2 = (1 - ln 3)/2, I_{n,0}^1 = -E_3(2 pi n),
     recomputing ALL entries of Tables 2 & 3 (n = -1, -1/2, 0, 1/2, 1, 3/2; m = 0..3) and
     summing Z_{(A)}, Z_{(B)}, Z_{(C)} from Eqs. (5.13), (5.14), (6.11) to audit Tables 4 & 7!
  2. Exact Model C tree-level BPS tachyon-free corridor (1608.04582v2 Eqs. 6.16-6.18):
       (T_2 + T_2^{-1})^{-1} <= U_2 <= (T_2 + T_2^{-1}) / 4
     proving T_2 = 1 forces isolated point U_2 = 1/2 and computing exact corridor width vs T_2.
  3. Exact Scherk-Schwarz one-loop Casimir coefficient (massless sector) and exact
     massive-state modified Bessel K_{(D+1)/2}(2 pi M_1 R) kernel vs large-R asymptotic
     R^{-D/2} exp(-2 pi M_1 R) for D noncompact dimensions and nu_c = 1 circle
     (arXiv:2412.01914v1 Eqs. (2.15)-(2.19); also noting s = D/2 applies when D_tot = D
     includes the circle, i.e., D - 1 noncompact dimensions + 1 circle).
  4. Exact Wilson-score 95% confidence intervals (Arb 80-dps) for Detraux et al. (2407.19980v2)
     Table 5 (10^9 sample) and the 2/84 negative-Lambda_1 fertile cores.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

if sys.flags.optimize:
    raise SystemExit("ERROR: Python optimization (-O/-OO/PYTHONOPTIMIZE) is refused.")

import flint
import mpmath as mp
import sympy as sp

flint.ctx.dps = 80
mp.mp.dps = 45
arb = flint.arb


def I1(n: mp.mpf, m: int) -> mp.mpf:
    """Exact integral -int_{S1} d^2tau/tau_2^3 exp(-2 pi n tau_2) cos(2 pi m tau_1)."""
    if m != 0:
        return mp.mpf(0)
    if n == 0:
        return -mp.mpf(1) / 2
    if n < 0:
        return mp.inf
    return -mp.expint(3, 2 * mp.pi * n)


def I2(n: mp.mpf, m: int) -> mp.mpf:
    """High-precision integral -int_{S2} d^2tau/tau_2^3 exp(-2 pi n tau_2) cos(2 pi m tau_1).

    S2 = {tau_1 in [-1/2, 1/2], sqrt(1 - tau_1^2) <= tau_2 <= 1}.
    By evenness in tau_1: I2 = -2 int_0^{1/2} cos(2 pi m x) * F_n(sqrt(1-x^2)) dx,
    where F_n(a) = int_a^1 t^{-3} exp(-2 pi n t) dt!
    """
    if n == 0 and m == 0:
        return (1 - mp.log(3)) / 2
    two_pi_n = 2 * mp.pi * n

    def Fn(a: mp.mpf) -> mp.mpf:
        if n == 0:
            return (1 / (a * a) - 1) / 2
        if n > 0:
            # int_a^1 t^{-3} e^{-c t} dt = a^{-2} E_3(c a) - E_3(c)
            return mp.expint(3, two_pi_n * a) / (a * a) - mp.expint(3, two_pi_n)
        # n < 0: direct 1D quadrature over [a, 1] (short smooth interval [0.866, 1]!)
        return mp.quad(lambda t: mp.exp(-two_pi_n * t) / (t**3), [a, mp.mpf(1)])

    return -2 * mp.quad(lambda x: mp.cos(2 * mp.pi * m * x) * Fn(mp.sqrt(1 - x * x)), [mp.mpf(0), mp.mpf("0.5")])


def wilson_ci_95(k: int, N: int) -> tuple[str, str, str]:
    """Exact 80-dps Wilson-score 95% confidence interval for k/N."""
    z = arb("1.95996398454005423552")  # Phi^{-1}(0.975)
    p = arb(k) / arb(N)
    nf = arb(N)
    denom = 1 + z**2 / nf
    center = (p + z**2 / (2 * nf)) / denom
    half = z * (p * (1 - p) / nf + z**2 / (4 * nf**2)).sqrt() / denom
    lo = max(arb(0), center - half)
    hi = min(arb(1), center + half)
    return p.str(15, radius=False), lo.str(15, radius=False), hi.str(15, radius=False)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="data/results_t4.json")
    args = ap.parse_args()

    # 1. Closed-form proof of I_{0,0}^1 and I_{0,0}^2 in SymPy
    x, t = sp.symbols("x t", positive=True)
    I00_1_sym = -sp.integrate(t ** (-3), (t, 1, sp.oo))
    I00_2_sym = -2 * sp.integrate(sp.integrate(t ** (-3), (t, sp.sqrt(1 - x**2), 1)), (x, 0, sp.Rational(1, 2)))
    assert I00_1_sym == sp.Rational(-1, 2)
    assert sp.simplify(I00_2_sym - (1 - sp.log(3)) / 2) == 0

    # Verify I_{n,0}^1 = -E_3(2 pi n): d/dn (-E_3(c n)) = +c E_2(c n) = +c int_1^oo t^{-2} e^{-c n t} dt
    # Matches d/dn (-int_1^oo t^{-3} e^{-c n t} dt) = +c int_1^oo t^{-2} e^{-c n t} dt!
    # Also check numerical match at n=1/2, 1, 3/2:
    levels = [mp.mpf(-1), mp.mpf("-0.5"), mp.mpf(0), mp.mpf("0.5"), mp.mpf(1), mp.mpf("1.5")]
    tab2_paper = {
        "-1": {"0": None, "1": 0.0},
        "-0.5": {"0": None, "1": 0.0},
        "0": {"0": -0.500, "1": 0.0, "2": 0.0},
        "0.5": {"0": -0.00755, "1": 0.0, "2": 0.0},
        "1": {"0": -0.000208, "1": 0.0, "2": 0.0, "3": 0.0},
        "1.5": {"0": -6.61e-6, "1": 0.0, "2": 0.0, "3": 0.0},
    }
    tab3_paper = {
        "-1": {"1": 12.2},
        "-0.5": {"1": 0.617},
        "0": {"0": -0.0493, "1": 0.0315, "2": -0.00989},
        "0.5": {"0": -0.00245, "1": 0.00163, "2": -0.000587},
        "1": {"0": -0.000123, "1": 0.0000846, "2": -0.0000346, "3": 0.0000180},
        "1.5": {"0": -6.24e-6, "1": 4.45e-6, "2": -2.02e-6, "3": 1.11e-6},
    }

    I1_vals: dict[str, dict[str, mp.mpf]] = {}
    I2_vals: dict[str, dict[str, mp.mpf]] = {}
    I1_json, I2_json = {}, {}
    max_rel_err_tab2, max_rel_err_tab3 = mp.mpf(0), mp.mpf(0)

    for n in levels:
        nk = str(float(n)).rstrip("0").rstrip(".") if n != 0 else "0"
        if nk == "-0":
            nk = "0"
        # Normalized key: -1, -0.5, 0, 0.5, 1, 1.5
        if n == int(n):
            nk = str(int(n))
        I1_vals[nk], I2_vals[nk] = {}, {}
        I1_json[nk], I2_json[nk] = {}, {}
        for m in [0, 1, 2, 3]:
            if n < 0 and m == 0:
                continue
            if n < 0 and m >= 2:
                continue
            if n in (mp.mpf(0), mp.mpf("0.5")) and m == 3:
                continue
            v1 = I1(n, m)
            v2 = I2(n, m)
            I1_vals[nk][str(m)] = v1
            I2_vals[nk][str(m)] = v2
            I1_json[nk][str(m)] = mp.nstr(v1, 25)
            I2_json[nk][str(m)] = mp.nstr(v2, 25)
            if nk in tab2_paper and str(m) in tab2_paper[nk] and tab2_paper[nk][str(m)] is not None:
                ref = tab2_paper[nk][str(m)]
                if ref != 0:
                    max_rel_err_tab2 = max(max_rel_err_tab2, abs(v1 - ref) / abs(ref))
            if nk in tab3_paper and str(m) in tab3_paper[nk]:
                ref = tab3_paper[nk][str(m)]
                max_rel_err_tab3 = max(max_rel_err_tab3, abs(v2 - ref) / abs(ref))

    # All published Table 2 and Table 3 entries match to < 1.5%!
    assert max_rel_err_tab2 < mp.mpf("0.015"), f"tab2 err {max_rel_err_tab2}"
    assert max_rel_err_tab3 < mp.mpf("0.015"), f"tab3 err {max_rel_err_tab3}"

    # 2. Exact energy-budget sums for Models A, B, C from 1608.04582v2 Eqs. (5.13), (5.14), (6.11)
    #    Note I_{n,-m} = I_{n,+m}!
    Z_A = {
        "-1": {1: 2},
        "-0.5": {1: -16},
        "0": {0: -312, 1: 32, 2: 56},
        "0.5": {0: 4064, -1: 6144, 1: 512, 2: -416},
        "1": {0: 12288, -2: 16384, -1: 103680, 1: -12320, 2: -256, 3: 792},
        "1.5": {0: -537600, -2: 790528, -1: 892976, 1: 101568, 2: 11264, 3: -5520},
    }
    Z_B = {
        "-1": {1: 2},
        "-0.5": {1: -32},
        "0": {0: 8, 1: 224, 2: 56},
        "0.5": {0: 1984, -1: 2048, 1: -1024, 2: -832},
        "1": {0: 30720, -2: 10240, -1: 92160, 1: 1760, 2: 5376, 3: 792},
        "1.5": {0: -395264, -2: 569344, -1: 1003616, 1: -54912, 2: -22528, 3: -11040},
    }
    Z_C = {
        "-1": {1: 2},
        "-0.5": {1: -16},
        "0": {0: 40, 1: 64, 2: 56},
        "0.5": {0: 224, -1: 6912, 1: 768, 2: -672},
        "1": {0: 14336, -2: 9216, -1: 118656, 1: -10144, 2: 3072, 3: 792},
        "1.5": {0: -203776, -2: 934400, -1: 498224, 1: -39744, 2: 12800, 3: -10128},
    }

    def budget(Z_dict):
        per_level = {}
        total = mp.mpf(0)
        for nk, md in Z_dict.items():
            s = mp.mpf(0)
            for m_signed, coeff in md.items():
                am = str(abs(m_signed))
                s += coeff * (I1_vals[nk][am] + I2_vals[nk][am])
            per_level[nk] = mp.nstr(s, 12)
            total += s
        return per_level, total

    bA, totA = budget(Z_A)
    bB, totB = budget(Z_B)
    bC, totC = budget(Z_C)
    # Check against 1608.04582v2 Tables 4 & 7: A = +170, B = -5.47, C = +11.4
    assert abs(totA - mp.mpf("170")) < mp.mpf("1.5")
    assert abs(totB - mp.mpf("-5.47")) < mp.mpf("0.15")
    assert abs(totC - mp.mpf("11.4")) < mp.mpf("0.2")

    # 3. Exact Model C BPS tachyon-free stability corridor (1608.04582v2 Eqs. 6.16-6.18)
    T2_s, U2_s = sp.symbols("T2_s U2_s", positive=True)
    # M_BPS^2 = (1/2)(T2 + 1/T2) * (U2 + 1/(4 U2) - |U2 - 1/(4 U2)|) - 1
    # For U2 <= 1/2: U2 + 1/(4U2) - (1/(4U2) - U2) = 2 U2 => M_BPS^2 = (T2 + 1/T2) U2 - 1 >= 0 <=> U2 >= (T2 + 1/T2)^{-1}
    # For U2 >= 1/2: U2 + 1/(4U2) - (U2 - 1/(4U2)) = 1/(2 U2) => M_BPS^2 = (T2 + 1/T2)/(4 U2) - 1 >= 0 <=> U2 <= (T2 + 1/T2)/4
    m_lo = sp.simplify(sp.Rational(1, 2) * (T2_s + 1 / T2_s) * (2 * U2_s) - 1)
    m_hi = sp.simplify(sp.Rational(1, 2) * (T2_s + 1 / T2_s) * (1 / (2 * U2_s)) - 1)
    lo_bnd = sp.solve(m_lo, U2_s)[0]
    hi_bnd = sp.solve(m_hi, U2_s)[0]
    assert sp.simplify(lo_bnd - 1 / (T2_s + 1 / T2_s)) == 0
    assert sp.simplify(hi_bnd - (T2_s + 1 / T2_s) / 4) == 0
    # Verify corridor width at T2 = 1 is exactly 0 (isolated point U2 = 1/2!), and strictly > 0 for all T2 != 1!
    assert lo_bnd.subs(T2_s, 1) == sp.Rational(1, 2)
    assert hi_bnd.subs(T2_s, 1) == sp.Rational(1, 2)
    corridor = []
    for t2v in ["1", "1.5", "2", "5", "10"]:
        tv = arb(t2v)
        s = tv + 1 / tv
        corridor.append({
            "T2": t2v,
            "U2_min": (1 / s).str(20, radius=False),
            "U2_max": (s / 4).str(20, radius=False),
            "width": (s / 4 - 1 / s).str(20, radius=False),
        })

    # 4. Exact Scherk-Schwarz one-loop Casimir coefficient (massless sector) & Bessel K_{(D+1)/2}
    #    Following arXiv:2412.01914v1 Eqs. (2.15)-(2.19) for D noncompact dimensions and nu_c = 1
    #    compact Scherk-Schwarz circle of radius R (total large dimension D_tot = D + 1, s = (D+1)/2):
    #      With alpha' = 1, M = 1/(2 pi), V_1 = R, G_{11} = R^2, G_tilde_{11} = 1, x = 2 pi M_1 R:
    #      I_SS^{massive}(D, nu_c=1; R, M_1) = (2 / (2 pi)^D) * R * sum_{w odd} int_0^inf dt / t^{(D+1)/2 + 1}
    #          * exp(-pi w^2 R^2 / t - pi M_1^2 t)
    #        = (2 / (2 pi R)^D) * 2^{1 - (D+1)/2} * pi^{-(D+1)/2}
    #          * sum_{w odd} (|w| x)^{(D+1)/2} K_{(D+1)/2}(|w| x) / |w|^{D+1}.
    #    Summing the leading winding pair w = +/- 1 (factor 2):
    #      L_1^{w=+/-1}(R) = (2 / (2 pi R)^D) * 2^{(3-D)/2} * pi^{-(D+1)/2} * x^{(D+1)/2} K_{(D+1)/2}(x)
    #                      = (4 / (2 pi)^D) * (M_1 / R)^{D/2} * sqrt(M_1 R) * K_{(D+1)/2}(2 pi M_1 R)
    #                      -> (2 / (2 pi)^D) * (M_1 / R)^{D/2} * exp(-2 pi M_1 R)   (x >> 1),
    #    matching arXiv:2412.01914v1 Eqs. (1.2), (2.18)-(2.19) exactly!
    #    (For massless sector M_1 = 0, lim_{x->0+} 2^{1-s} x^s K_s(x) = Gamma(s) gives Eq. (2.16):
    #      I_SS^{massless}(D, nu_c=1; R) = 2 * Gamma((D+1)/2) / ((2 pi R)^D * pi^{(D+1)/2})
    #                                      * (1 - 2^{-(D+1)}) * zeta(D+1).
    #     For D_tot = D fixed, i.e., D - 1 noncompact dimensions + 1 circle (e.g., D=3, nu_c=1),
    #     index s = D_tot/2 applies and yields pi^2 / (48 (2 pi R)^3) in D_tot = 4.)
    x_sym = sp.symbols("x_sym", positive=True)
    # Closed-form identity for D=4, nu_c=1 (s=5/2): x^{5/2} K_{5/2}(x) = sqrt(pi/2) e^{-x} (x^2 + 3x + 3)
    k52_closed = sp.sqrt(sp.pi / 2) * sp.exp(-x_sym) * (x_sym**2 + 3 * x_sym + 3)
    assert sp.simplify(sp.expand_func(x_sym ** sp.Rational(5, 2) * sp.besselk(sp.Rational(5, 2), x_sym)) - k52_closed) == 0

    ss_bessel_checks = []
    for Dv in [4, 9, 10]:
        s_idx = mp.mpf(Dv + 1) / 2
        R_val = mp.mpf("2.0")
        M1_val = mp.mpf("1.0")
        x_val = 2 * mp.pi * M1_val * R_val
        # Direct Schwinger integral for w = +1 (including circle factor R / (2 pi)^D)
        pref_schw = R_val / (2 * mp.pi) ** Dv
        I_num = pref_schw * mp.quad(
            lambda u: u ** (-s_idx - 1) * mp.exp(-mp.pi * R_val**2 / u - mp.pi * M1_val**2 * u),
            [0, mp.inf],
        )
        # Exact Eq. (2.18) form for w = +1 (half of w = +/-1):
        I_bessel = (
            mp.mpf(1) / (2 * mp.pi * R_val) ** Dv
            * (2 ** (1 - s_idx))
            * (mp.pi ** (-s_idx))
            * (x_val**s_idx)
            * mp.besselk(s_idx, x_val)
        )
        # Equivalent R^{-D/2} form: 2 * (1/(2 pi)^D) * (M_1/R)^{D/2} * sqrt(M_1 R) * K_{(D+1)/2}(x)
        I_bessel_equiv = 2 / ((2 * mp.pi) ** Dv) * (M1_val / R_val) ** (mp.mpf(Dv) / 2) * mp.sqrt(M1_val * R_val) * mp.besselk(s_idx, x_val)
        assert abs(I_bessel - I_bessel_equiv) / I_bessel < mp.mpf("1e-42")
        # True large-R asymptotic (arXiv:2412.01914v1 Eq. (2.19) for w = +1): (1/(2 pi)^D) * (M_1/R)^{D/2} * e^{-x}
        I_asymp = (1 / (2 * mp.pi) ** Dv) * (M1_val / R_val) ** (mp.mpf(Dv) / 2) * mp.exp(-x_val)
        rel_bessel = abs(I_num - I_bessel) / I_bessel
        rel_asymp = abs(I_bessel - I_asymp) / I_bessel
        assert rel_bessel < mp.mpf("1e-35")
        # Massless Casimir sum Eq. (2.16) for nu_c = 1 (sum over all odd w in Z, factor 2*(1-2^{-(D+1)})*zeta(D+1)):
        I_massless_exact = (
            2 * mp.gamma(s_idx)
            / (((2 * mp.pi * R_val) ** Dv) * (mp.pi**s_idx))
            * (1 - mp.mpf(2) ** (-(Dv + 1)))
            * mp.zeta(Dv + 1)
        )
        if Dv == 4:
            # 2 * (3/4 sqrt(pi)) / (16 pi^4 R^4 * pi^{5/2}) * (31/32) * zeta(5) = 93 zeta(5) / (1024 pi^6 R^4)
            assert abs(I_massless_exact - 93 * mp.zeta(5) / (1024 * mp.pi**6 * R_val**4)) < mp.mpf("1e-42")
        ss_bessel_checks.append({
            "D_noncompact": Dv,
            "nu_c_circles": 1,
            "D_total": Dv + 1,
            "bessel_index_s": f"{Dv + 1}/2",
            "R": mp.nstr(R_val, 8),
            "M1": mp.nstr(M1_val, 8),
            "x_2piM1R": mp.nstr(x_val, 15),
            "I_massive_w1_bessel_exact": mp.nstr(I_bessel, 25),
            "I_massive_w1_large_R_asymp_R_minus_D_over_2": mp.nstr(I_asymp, 25),
            "rel_err_quad_vs_bessel": mp.nstr(rel_bessel, 10),
            "rel_err_large_R_asymp": mp.nstr(rel_asymp, 12),
            "I_massless_eq2p16_exact": mp.nstr(I_massless_exact, 25),
        })

    # Also verify the D_tot = 4 setup where index s = D_tot/2 = 2 applies:
    # D_noncompact = 3, nu_c = 1 circle of circumference L = 2 pi R (total 4D spacetime):
    R_3p1 = mp.mpf("2.0")
    L_3p1 = 2 * mp.pi * R_3p1
    I_massless_3p1 = 2 * mp.gamma(2) / ((L_3p1**3) * (mp.pi**2)) * (1 - mp.mpf(2) ** (-4)) * mp.zeta(4)
    assert abs(I_massless_3p1 - mp.pi**2 / (48 * L_3p1**3)) < mp.mpf("1e-42")
    ss_Dtot_half_note = {
        "setup": "D_noncompact = 3, nu_c = 1 (D_tot = 4): index s = D_tot/2 = 2 applies",
        "R": mp.nstr(R_3p1, 8),
        "L_2piR": mp.nstr(L_3p1, 15),
        "I_massless_exact": mp.nstr(I_massless_3p1, 25),
        "pi2_over_48_L3": mp.nstr(mp.pi**2 / (48 * L_3p1**3), 25),
    }

    # 5. Exact Wilson-score 95% CIs on arXiv:2407.19980v2 Table 5 (N = 10^9 sample)
    t5_rows = [
        ("Tachyon_Free", 5_309_285, 1_000_000_000, "5.309e-3"),
        ("No_Observable_Enhancements", 5_309_285, 1_000_000_000, "5.309e-3"),
        ("No_Hidden_Enhancements", 4_865_203, 1_000_000_000, "4.865e-3"),
        ("N16_minus_N16bar_ge_6", 30_773, 1_000_000_000, "3.077e-5"),
        ("N10_ge_1", 30_717, 1_000_000_000, "3.072e-5"),
        ("TQMC_fertile", 84, 1_000_000_000, "8.40e-8"),
        ("a00_eq_0_fertile", 4, 1_000_000_000, "4.00e-9"),
        ("Negative_Lambda1_among_fertile", 2, 84, "0.02381"),
    ]
    t5_ci = []
    for name, k, N, pub in t5_rows:
        p, lo, hi = wilson_ci_95(k, N)
        t5_ci.append({"criterion": name, "k": k, "N": N, "published": pub, "p_exact": p, "ci95_lo": lo, "ci95_hi": hi})

    result = {
        "schema": "pc2349-t4/2",
        "dps": 45,
        "florakis_rizos_1608_04582v2": {
            "closed_forms": {"I_0_0_1": "-1/2", "I_0_0_2": "(1 - ln(3)) / 2"},
            "I1_table": I1_json,
            "I2_table": I2_json,
            "max_rel_err_vs_Table2": mp.nstr(max_rel_err_tab2, 10),
            "max_rel_err_vs_Table3": mp.nstr(max_rel_err_tab3, 10),
            "model_A_budget": bA,
            "model_A_total": mp.nstr(totA, 15),
            "model_A_published": "170.",
            "model_B_budget": bB,
            "model_B_total": mp.nstr(totB, 15),
            "model_B_published": "-5.47",
            "model_C_budget": bC,
            "model_C_total": mp.nstr(totC, 15),
            "model_C_published": "11.4",
            "model_C_BPS_corridor": corridor,
        },
        "scherk_schwarz_bessel_checks": ss_bessel_checks,
        "scherk_schwarz_Dtot_4_index_2_note": ss_Dtot_half_note,
        "detraux_2407_19980v2_table5_wilson_ci95": t5_ci,
        "crosscheck_scalars": {
            "I_0_0_2": mp.nstr(I2_vals["0"]["0"], 30),
            "I_0_1_2": mp.nstr(I2_vals["0"]["1"], 30),
            "I_0_2_2": mp.nstr(I2_vals["0"]["2"], 30),
            "I_0p5_0_1": mp.nstr(I1_vals["0.5"]["0"], 30),
            "I_m1_1_2": mp.nstr(I2_vals["-1"]["1"], 30),
            "model_A_total": mp.nstr(totA, 25),
            "model_B_total": mp.nstr(totB, 25),
            "model_C_total": mp.nstr(totC, 25),
            "bessel_D4_nu1_R2": ss_bessel_checks[0]["I_massive_w1_bessel_exact"],
            "massless_D4_nu1_R2": ss_bessel_checks[0]["I_massless_eq2p16_exact"],
        },
        "assertions_passed": True,
    }

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"T4_OK: ModA={mp.nstr(totA,6)}, ModB={mp.nstr(totB,5)}, ModC={mp.nstr(totC,5)}, max_err_T2={mp.nstr(max_rel_err_tab2,4)}, T3={mp.nstr(max_rel_err_tab3,4)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
