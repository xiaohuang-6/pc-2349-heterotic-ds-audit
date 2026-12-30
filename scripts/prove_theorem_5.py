#!/usr/bin/env python3
"""Theorem 5: Banks-Zaks two-loop stabilization (arXiv:2412.01914v1),
full 2x2 (phi, R) Hessian audit, frame-consistency check, exact Scherk-Schwarz
Bessel K_{(D+1)/2} kernel two-loop obstruction, and exact Bessel three-loop
de Sitter no-go theorem.

Revision 2 correction (per arXiv:2412.01914v1 Eqs. (2.15)-(2.19)):
  For D noncompact dimensions and nu_c = 1 compact Scherk-Schwarz circle of radius R
  (total large spacetime dimension D_tot = D + 1, Bessel index s = (D + 1)/2,
  x = 2 pi M_1 R), the exact massive one-loop term scales as
      L_1^{Bessel}(R) = -A_tilde * R^{-D} * x^{(D+1)/2} * K_{(D+1)/2}(x),
      A_tilde = A * sqrt(2/pi) * (2 pi)^{-D/2},
  which in the large-x limit K_s(x) ~ sqrt(pi/(2x)) e^{-x} reduces to
      L_1^{asymp}(R) = -A * (M_1 / R)^{D/2} * e^{-2 pi M_1 R}  (Eq. (1.2)).
  Prior Revision 0/1 claims that the true asymptotic power is R^{-(D+1)/2} e^{-x}
  and that the mixed-frame root shifts to 2 pi M_1 R_* = -5/18 are WITHDRAWN.
  (Index s = D/2 applies only when D_tot = D includes the circle, i.e.,
  D - 1 noncompact dimensions + 1 circle, giving R^{-(D-1)} x^{D/2} K_{D/2}(x).)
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
mp.mp.dps = 80
arb = flint.arb


def analyze_bz_2loop(
    label: str,
    a1: mp.mpf,
    a2: mp.mpf,
    D_nc: int,
    nu_c: int = 1,
    A: mp.mpf = mp.mpf(1),
    B: mp.mpf = mp.mpf(1),
    M1: mp.mpf = mp.mpf(1),
) -> dict:
    """Exact analytical & 2x2 Hessian audit for V(phi, R) = -A (M1/R)^{D_nc/2} e^{-2pi M1 R} e^{a1 phi} + B/R^{D_nc} e^{a2 phi},
    plus exact Scherk-Schwarz Bessel index s = (D_nc + nu_c)/2 obstruction check."""
    ratio = a1 / a2
    assert ratio > mp.mpf("0.5"), f"{label}: no positive R_*!"
    x_star = mp.mpf(D_nc) * (ratio - mp.mpf("0.5"))  # x = 2 pi M1 R_*
    R_star = x_star / (2 * mp.pi * M1)

    L1_hat = -((M1 / R_star) ** (mp.mpf(D_nc) / 2)) * mp.exp(-2 * mp.pi * M1 * R_star)
    L2_hat = mp.mpf(1) / (R_star**D_nc)
    L1 = A * L1_hat
    L2 = B * L2_hat
    e_da = -a1 * L1 / (a2 * L2)
    phi_star = mp.log(e_da) / (a2 - a1)
    gs_star = mp.exp(phi_star)
    V_star = (1 - ratio) * L1 * mp.exp(a1 * phi_star)

    T1 = L1 * mp.exp(a1 * phi_star)
    T2 = L2 * mp.exp(a2 * phi_star)
    p1 = -mp.mpf(D_nc) / (2 * R_star) - 2 * mp.pi * M1
    p2 = -mp.mpf(D_nc) / R_star
    p1p = mp.mpf(D_nc) / (2 * R_star**2)
    p2p = mp.mpf(D_nc) / (R_star**2)

    H_pp = a1**2 * T1 + a2**2 * T2
    H_pR = a1 * p1 * T1 + a2 * p2 * T2
    H_RR = (p1p + p1**2) * T1 + (p2p + p2**2) * T2
    det_H = H_pp * H_RR - H_pR**2
    tr_H = H_pp + H_RR
    S_RR = det_H / H_pp
    disc = mp.sqrt((H_pp - H_RR) ** 2 + 4 * H_pR**2)
    lam_lo = (tr_H - disc) / 2
    lam_hi = (tr_H + disc) / 2

    # Exact Scherk-Schwarz Bessel kernel (arXiv:2412.01914v1 Eq. (2.18)):
    #   L_1^{Bessel}(R) = -A_tilde * R^{-D_nc} * x^s * K_s(x),  s = (D_nc + nu_c)/2, x = 2 pi M1 R.
    # Since d/dx [x^s K_s(x)] = -x^s K_{s-1}(x) (for any s > 0, x > 0):
    #   d_R ln|L_1^{Bessel}(R)| = -D_nc/R - 2 pi M1 * K_{s-1}(x) / K_s(x)
    #   d_R ln|L_1^{Bessel}(R)| / d_R ln|L_2(R)| = 1 + (x / D_nc) * K_{s-1}(x) / K_s(x) > 1 > a1/a2!
    s_idx = mp.mpf(D_nc + nu_c) / 2
    bessel_ratio_fn = lambda xv: 1 + (xv / D_nc) * mp.besselk(s_idx - 1, xv) / mp.besselk(s_idx, xv)
    bessel_at_xstar = bessel_ratio_fn(x_star)
    # Also compute exact/asymp magnitude ratio at x_star:
    #   L_1^{Bessel}(R) / L_1^{asymp}(R) = sqrt(2 x / pi) * K_s(x) * e^x
    exact_over_asymp = mp.sqrt(2 * x_star / mp.pi) * mp.besselk(s_idx, x_star) * mp.exp(x_star)
    min_bessel_ratio = min(bessel_ratio_fn(xv) for xv in [mp.mpf("0.01"), mp.mpf("0.1"), x_star, mp.mpf("1.0"), mp.mpf("5.0")])
    assert min_bessel_ratio > 1

    return {
        "label": label,
        "alpha1": mp.nstr(a1, 15),
        "alpha2": mp.nstr(a2, 15),
        "D_noncompact": D_nc,
        "nu_c_circles": nu_c,
        "bessel_index_s": f"{D_nc + nu_c}/2" if (D_nc + nu_c) % 2 else str((D_nc + nu_c) // 2),
        "alpha1_over_alpha2": mp.nstr(ratio, 20),
        "x_star_2pi_M1_R": mp.nstr(x_star, 25),
        "R_star_times_M1": mp.nstr(R_star, 25),
        "gs_coeff_A1_B1": mp.nstr(gs_star, 25),
        "Lambda_coeff_A1_B1": mp.nstr(V_star, 25),
        "H_phiphi": mp.nstr(H_pp, 20),
        "H_phiR": mp.nstr(H_pR, 20),
        "H_RR": mp.nstr(H_RR, 20),
        "det_H": mp.nstr(det_H, 20),
        "Schur_S_RR": mp.nstr(S_RR, 20),
        "eig_lo": mp.nstr(lam_lo, 20),
        "eig_hi": mp.nstr(lam_hi, 20),
        "is_local_minimum": bool(lam_lo > 0),
        "is_saddle": bool(lam_lo < 0 and lam_hi > 0),
        "exact_bessel_over_asymp_at_x_star": mp.nstr(exact_over_asymp, 20),
        "exact_bessel_ratio_at_x_star": mp.nstr(bessel_at_xstar, 20),
        "exact_bessel_has_any_root": False,
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="data/results_t5.json")
    args = ap.parse_args()

    # 1. Exact SymPy proof of Banks-Zaks 2-loop asymptotic equations & Schur complement S_RR
    #    (Here R^{-D/2} e^{-2 pi M1 R} IS the true large-R asymptotic of Eq. (2.18) for D noncompact + 1 circle!)
    phi, R, M1, D_s, a1, a2, A, B = sp.symbols("phi R M1 D_s a1 a2 A B", positive=True)
    ln_abs_L1 = -D_s / 2 * sp.log(R) - 2 * sp.pi * M1 * R
    ln_abs_L2 = -D_s * sp.log(R)
    g = a2 / (a2 - a1)
    F_eff = g * ln_abs_L1 - (g - 1) * ln_abs_L2
    dF = sp.simplify(sp.diff(F_eff, R))
    d2F = sp.simplify(sp.diff(F_eff, R, 2))
    R_sol = sp.solve(dF, R)[0]
    assert sp.simplify(R_sol - D_s * (2 * a1 - a2) / (4 * sp.pi * M1 * a2)) == 0
    assert sp.simplify(d2F - (-D_s * (2 * a1 - a2) / (2 * (a2 - a1) * R**2))) == 0

    bz_mixed = analyze_bz_2loop("2412_Eq1p5_10Dframe_D4_nu1", mp.mpf("2.5"), mp.mpf("4.5"), 4, 1)
    bz_4d = analyze_bz_2loop("consistent_4D_frame_D4_nu1", mp.mpf("4"), mp.mpf("6"), 4, 1)
    bz_9d = analyze_bz_2loop("consistent_10D_heterotic_S1_D9_nu1", mp.mpf("2.5"), mp.mpf("4.5"), 9, 1)
    bz_10d = analyze_bz_2loop("formal_10D_frame_D10_nu1", mp.mpf("2.5"), mp.mpf("4.5"), 10, 1)
    assert bz_mixed["is_local_minimum"] and bz_4d["is_local_minimum"] and bz_9d["is_local_minimum"] and bz_10d["is_local_minimum"]
    assert abs(mp.mpf(bz_mixed["R_star_times_M1"]) - 1 / (9 * mp.pi)) < mp.mpf("1e-22")
    assert abs(mp.mpf(bz_4d["R_star_times_M1"]) - 1 / (3 * mp.pi)) < mp.mpf("1e-22")
    assert abs(mp.mpf(bz_9d["R_star_times_M1"]) - 1 / (4 * mp.pi)) < mp.mpf("1e-22")
    assert abs(mp.mpf(bz_10d["R_star_times_M1"]) - 5 / (18 * mp.pi)) < mp.mpf("1e-22")

    # 2. Exact Scherk-Schwarz Bessel kernel (s = (D+1)/2 for D noncompact + 1 circle):
    #    Verify symbolically that:
    #      (a) d/dx [x^s K_s(x)] = -x^s K_{s-1}(x) for general s > 0, x > 0
    #      (b) D=4, nu_c=1 (s=5/2): x^{5/2} K_{5/2}(x) = sqrt(pi/2) e^{-x} (x^2 + 3x + 3)
    #          and d/dx [x^{5/2} K_{5/2}(x)] = -x^{5/2} K_{3/2}(x) = -sqrt(pi/2) e^{-x} (x^2 + x)
    #      (c) Asymptotic matching: R^{-D} * (A sqrt(2/pi) (2 pi)^{-D/2}) * x^{(D+1)/2} K_{(D+1)/2}(x)
    #          -> A (M_1 / R)^{D/2} e^{-2 pi M_1 R} (exact match to Eq. (1.2) & (2.19)!)
    #      (d) Exact 2-loop Bessel ratio: d_R ln|L_1^{Bessel}| / d_R ln|L_2|
    #          = 1 + (x / D) * K_{(D-1)/2}(x) / K_{(D+1)/2}(x) > 1 > a1/a2 for all x > 0;
    #          in D=4, nu_c=1 (s=5/2), equals 1 + x^2 (x + 1) / (4 (x^2 + 3x + 3)) > 1!
    #      (e) Exact 3-loop (and higher-loop R^{-D} massless-Casimir) dS no-go:
    #          V(phi, R) = R^{-D} [ A_tilde * x^s K_s(x) e^{a1 phi} - B e^{a2 phi} + C e^{a3 phi} ]
    #          d_R V = -(D/R) V - (2 pi M_1 / R^D) * A_tilde * e^{a1 phi} * x^s K_{s-1}(x) < 0
    #          strictly for all x > 0 whenever V >= 0 and A > 0 (necessary by Theorem 1 for dS phi-min).
    x_s, s_sym, At_s, B_s, C_s = sp.symbols("x_s s_sym At_s B_s C_s", positive=True)

    # 2a. General s > 0 recurrence identity
    dks_raw = sp.diff(x_s**s_sym * sp.besselk(s_sym, x_s), x_s)
    dks_sub = dks_raw.subs(
        sp.besselk(s_sym + 1, x_s),
        sp.besselk(s_sym - 1, x_s) + (2 * s_sym / x_s) * sp.besselk(s_sym, x_s),
    )
    assert sp.simplify(dks_sub + x_s**s_sym * sp.besselk(s_sym - 1, x_s)) == 0

    # 2b. D=4, nu_c=1 (s=5/2) elementary forms
    s52 = sp.Rational(5, 2)
    s32 = sp.Rational(3, 2)
    x52K52_sym = sp.expand_func(x_s**s52 * sp.besselk(s52, x_s))
    x52K32_sym = sp.expand_func(x_s**s52 * sp.besselk(s32, x_s))
    k52_closed = sp.sqrt(sp.pi / 2) * sp.exp(-x_s) * (x_s**2 + 3 * x_s + 3)
    k32_closed = sp.sqrt(sp.pi / 2) * sp.exp(-x_s) * (x_s**2 + x_s)
    assert sp.simplify(x52K52_sym - k52_closed) == 0
    assert sp.simplify(x52K32_sym - k32_closed) == 0
    assert sp.simplify(sp.diff(k52_closed, x_s) + k32_closed) == 0
    assert sp.simplify(
        (sp.diff(x_s**s52 * sp.besselk(s52, x_s), x_s) + x_s**s52 * sp.besselk(s32, x_s))
        .subs(sp.besselk(sp.Rational(7, 2), x_s), sp.besselk(s32, x_s) + (5 / x_s) * sp.besselk(s52, x_s))
    ) == 0

    # 2c. Exact normalization for D=4, nu_c=1:
    #     L_1^{Bessel}(R) = A * sqrt(2/pi) / (4 pi^2 R^4) * x^{5/2} K_{5/2}(x)
    #                     = 2 A (M1/R)^2 sqrt(M1 R) K_{5/2}(2 pi M1 R)
    #                     = (A / (4 pi^2 R^4)) e^{-x} (x^2 + 3x + 3) -> A (M1/R)^2 e^{-x} (x >> 1)
    x_of_R = 2 * sp.pi * M1 * R
    L1_bes_4d = A * sp.sqrt(2 / sp.pi) / (4 * sp.pi**2 * R**4) * (x_of_R**s52) * sp.besselk(s52, x_of_R)
    L1_bes_4d_equiv = 2 * A * (M1 / R) ** 2 * sp.sqrt(M1 * R) * sp.besselk(s52, x_of_R)
    L1_bes_4d_elem = A / (4 * sp.pi**2 * R**4) * sp.exp(-x_of_R) * (x_of_R**2 + 3 * x_of_R + 3)
    assert sp.simplify(sp.expand_func(L1_bes_4d) - L1_bes_4d_elem) == 0
    assert sp.simplify(sp.expand_func(L1_bes_4d_equiv) - L1_bes_4d_elem) == 0
    # Verify exact large-x leading term matches A (M1/R)^2 e^{-2 pi M1 R}:
    lead_ratio = sp.limit(L1_bes_4d_elem / (A * (M1 / R) ** 2 * sp.exp(-x_of_R)), R, sp.oo)
    assert lead_ratio == 1
    # Verify exact massless limit x -> 0^+: R^4 L_1^{Bessel}(R) -> 3 A / (4 pi^2)
    assert sp.limit(R**4 * L1_bes_4d_elem, R, 0, "+") == 3 * A / (4 * sp.pi**2)

    # 2d. Exact D=4, nu_c=1 two-loop Bessel ratio = 1 + x^2 (x + 1) / (4 (x^2 + 3x + 3))
    ratio_4d_sym = 1 + (x_s / 4) * (k32_closed / k52_closed)
    assert sp.simplify(ratio_4d_sym - (1 + x_s**2 * (x_s + 1) / (4 * (x_s**2 + 3 * x_s + 3)))) == 0
    # Large-x expansion is 1/2 + x/4 + O(1/x):
    assert sp.simplify(sp.series(ratio_4d_sym, x_s, sp.oo, 1).removeO() - (x_s / 4 + sp.Rational(1, 2))) == 0

    # 2e. Exact derivative identity for 3-loop (and any n-loop with R^{-4} higher-loop Casimir terms) at s=5/2:
    V3_bes_sym = R ** (-4) * (At_s * x_of_R**s52 * sp.besselk(s52, x_of_R) * sp.exp(4 * phi) - B_s * sp.exp(6 * phi) + C_s * sp.exp(8 * phi))
    dR_V3_expected = -(4 / R) * V3_bes_sym - (2 * sp.pi * M1 / R**4) * At_s * sp.exp(4 * phi) * x_of_R**s52 * sp.besselk(s32, x_of_R)
    assert sp.simplify(
        (sp.diff(V3_bes_sym, R) - dR_V3_expected)
        .subs(sp.besselk(sp.Rational(7, 2), x_of_R), sp.besselk(s32, x_of_R) + (5 / x_of_R) * sp.besselk(s52, x_of_R))
    ) == 0

    # Contrast with withdrawn Rev 0 asymptotic ansatz: d/dx [x^2 e^{-x}] = x (2 - x) e^{-x} > 0 on (0, 2)
    assert sp.simplify(sp.diff(x_s**2 * sp.exp(-x_s), x_s) - x_s * (2 - x_s) * sp.exp(-x_s)) == 0

    # 3. 80-dps monotonicity grid for s = 5/2 (D=4, nu_c=1), s = 5 (D=9, nu_c=1), s = 11/2 (D=10, nu_c=1)
    x_grid = [
        mp.mpf("0.001"), mp.mpf("0.01"), mp.mpf("0.05"), mp.mpf("0.1"),
        mp.mpf(2) / 9, mp.mpf("0.5"), mp.mpf("1.0"), mp.mpf(4) / 3,
        mp.mpf("1.5"), mp.mpf("1.75"), mp.mpf("2.0"), mp.mpf("2.5"),
        mp.mpf("3.0"), mp.mpf("5.0"), mp.mpf("10.0"), mp.mpf("20.0"),
    ]
    def g_bessel(s_val, xv):
        return (xv**s_val) * mp.besselk(s_val, xv)
    def dg_bessel_exact(s_val, xv):
        return -(xv**s_val) * mp.besselk(s_val - 1, xv)

    lim_52_exact = 3 * mp.sqrt(mp.pi / 2)
    lim_52_0 = g_bessel(mp.mpf("2.5"), mp.mpf("1e-6"))
    assert abs(lim_52_0 - lim_52_exact) / lim_52_exact < mp.mpf("1e-10") and lim_52_0 < lim_52_exact

    h_fd = mp.mpf("1e-22")
    mono_rows = []
    prev_52 = prev_5 = prev_112 = None
    max_d52_fd_err = mp.mpf(0)
    max_d52_elem_err = mp.mpf(0)
    for xv in x_grid:
        v52 = g_bessel(mp.mpf("2.5"), xv)
        dv52_ex = dg_bessel_exact(mp.mpf("2.5"), xv)
        dv52_fd = (g_bessel(mp.mpf("2.5"), xv + h_fd) - g_bessel(mp.mpf("2.5"), xv - h_fd)) / (2 * h_fd)
        v52_elem = mp.sqrt(mp.pi / 2) * mp.exp(-xv) * (xv**2 + 3 * xv + 3)
        fd_err = abs(dv52_fd - dv52_ex) / abs(dv52_ex)
        elem_err = abs(v52 - v52_elem) / v52_elem
        max_d52_fd_err = max(max_d52_fd_err, fd_err)
        max_d52_elem_err = max(max_d52_elem_err, elem_err)

        v5 = g_bessel(mp.mpf("5"), xv)
        dv5_ex = dg_bessel_exact(mp.mpf("5"), xv)
        v112 = g_bessel(mp.mpf("5.5"), xv)
        dv112_ex = dg_bessel_exact(mp.mpf("5.5"), xv)

        assert 0 < v52 < lim_52_exact and dv52_ex < 0
        assert dv5_ex < 0 and dv112_ex < 0
        if prev_52 is not None:
            assert v52 < prev_52 and v5 < prev_5 and v112 < prev_112
        prev_52, prev_5, prev_112 = v52, v5, v112

        mono_rows.append({
            "x": mp.nstr(xv, 12),
            "x52_K52": mp.nstr(v52, 22),
            "d_dx_x52_K52": mp.nstr(dv52_ex, 22),
            "x5_K5": mp.nstr(v5, 22),
            "x2_exp_minus_x_withdrawn": mp.nstr(xv**2 * mp.exp(-xv), 18),
            "d_dx_x2_exp_minus_x_withdrawn": mp.nstr(xv * (2 - xv) * mp.exp(-xv), 18),
        })
    assert max_d52_fd_err < mp.mpf("1e-35")
    assert max_d52_elem_err < mp.mpf("1e-70")

    # 4. Sampled xi = 0.94 dS phi-minima with exact D=4, nu_c=1 (s=5/2) kernel (A=1, C=1e4, M1=1)
    A3, C3, M1_3 = mp.mpf(1), mp.mpf("1e4"), mp.mpf(1)
    At_3 = A3 * mp.sqrt(2 / mp.pi) / (4 * mp.pi**2)
    xi_3 = mp.mpf("0.94")
    u_3 = (3 * mp.sqrt(xi_3) + mp.sqrt(9 * xi_3 - 8)) / 4

    def V3_bessel_s52(ph, Rv):
        xv = 2 * mp.pi * M1_3 * Rv
        L1v = At_3 * (Rv ** (-4)) * (xv ** mp.mpf("2.5")) * mp.besselk(mp.mpf("2.5"), xv)
        L2v = -B3_loc * Rv ** (-4)
        L3v = C3 * Rv ** (-4)
        return L1v * mp.exp(4 * ph) + L2v * mp.exp(6 * ph) + L3v * mp.exp(8 * ph)

    dR_samples = []
    for x_samp in [mp.mpf("0.5"), mp.mpf("1.0"), mp.mpf("1.5"), mp.mpf("1.75"), mp.mpf("2.0"), mp.mpf("3.0")]:
        R_s = x_samp / (2 * mp.pi * M1_3)
        L1_s = At_3 * (R_s ** (-4)) * (x_samp ** mp.mpf("2.5")) * mp.besselk(mp.mpf("2.5"), x_samp)
        B3_loc = 2 * (R_s**4) * mp.sqrt(xi_3 * L1_s * C3 / (R_s**4))
        y_s = u_3 * mp.sqrt(L1_s / (C3 / R_s**4))
        ph_s = mp.log(y_s) / 2
        V_s = V3_bessel_s52(ph_s, R_s)
        dVp = (V3_bessel_s52(ph_s + h_fd, R_s) - V3_bessel_s52(ph_s - h_fd, R_s)) / (2 * h_fd)
        Hpp = (V3_bessel_s52(ph_s + h_fd, R_s) - 2 * V_s + V3_bessel_s52(ph_s - h_fd, R_s)) / (h_fd**2)
        dVR_fd = (V3_bessel_s52(ph_s, R_s + h_fd) - V3_bessel_s52(ph_s, R_s - h_fd)) / (2 * h_fd)
        dVR_ex = -(4 / R_s) * V_s - (2 * mp.pi * M1_3 / R_s**4) * At_3 * mp.exp(4 * ph_s) * (x_samp ** mp.mpf("2.5")) * mp.besselk(mp.mpf("1.5"), x_samp)
        assert V_s > 0 and Hpp > 0 and abs(dVp) < mp.mpf("1e-40")
        assert dVR_ex < 0 and abs(dVR_fd - dVR_ex) / abs(dVR_ex) < mp.mpf("1e-35")
        dR_samples.append({
            "x_2piM1R": mp.nstr(x_samp, 10),
            "gs_phi_min": mp.nstr(mp.exp(ph_s), 20),
            "V_at_phi_min": mp.nstr(V_s, 20),
            "dV_dphi_residual": mp.nstr(abs(dVp), 10),
            "H_phiphi": mp.nstr(Hpp, 20),
            "dV_dR_exact": mp.nstr(dVR_ex, 20),
            "dV_dR_rel_fd_err": mp.nstr(abs(dVR_fd - dVR_ex) / abs(dVR_ex), 10),
            "dV_dR_strictly_negative": bool(dVR_ex < 0),
        })

    x52K52_0p5 = g_bessel(mp.mpf("2.5"), mp.mpf("0.5"))
    x52K52_1p5 = g_bessel(mp.mpf("2.5"), mp.mpf("1.5"))
    x52K52_2p0 = g_bessel(mp.mpf("2.5"), mp.mpf("2.0"))
    dx52K52_1p5 = dg_bessel_exact(mp.mpf("2.5"), mp.mpf("1.5"))
    dx52K52_2p0 = dg_bessel_exact(mp.mpf("2.5"), mp.mpf("2.0"))
    samp_1p5 = next(r for r in dR_samples if r["x_2piM1R"] == "1.5")

    result = {
        "schema": "pc2349-t5/3",
        "dps": 80,
        "setup": "D noncompact dimensions + nu_c = 1 Scherk-Schwarz circle (s = (D+1)/2; arXiv:2412.01914v1 Eqs. (2.15)-(2.19)). Index s = D/2 applies instead when D_tot = D includes the circle (D - 1 noncompact + 1 circle).",
        "sympy_checks": {
            "R_star_formula": "D * (2 * alpha_1 - alpha_2) / (4 * pi * M_1 * alpha_2)",
            "d2_ln_abs_Veff_negative_always": True,
            "hence_2loop_AdS_is_true_local_min_in_phi_R": True,
            "exact_bessel_no_root_identity": "1 + (x / D) * K_{(D-1)/2}(x) / K_{(D+1)/2}(x) > 1 > alpha_1 / alpha_2",
            "exact_bessel_D4_nu1_ratio_formula": "1 + x^2*(x + 1) / (4*(x^2 + 3*x + 3))",
            "exact_bessel_x52K52_elementary_formula": "sqrt(pi/2) * exp(-x) * (x^2 + 3*x + 3)",
            "exact_bessel_x52K52_derivative_formula": "d/dx [x^(5/2) K_(5/2)(x)] = -x^(5/2) K_(3/2)(x) = -sqrt(pi/2) * exp(-x) * (x^2 + x)",
            "exact_bessel_x52K52_strictly_decreasing": True,
            "exact_bessel_xsKs_derivative_formula": "d/dx [x^s K_s(x)] = -x^s K_{s-1}(x) (s = (D+nu_c)/2 > 0)",
            "exact_bessel_three_loop_dVdR_identity": "d_R V = -(D/R) V - (2*pi*M_1 / R^D) * A_tilde * exp(alpha_1*phi) * x^s K_{s-1}(x)",
            "exact_bessel_three_loop_dS_no_stationary_point": True,
            "three_loop_asymptotic_ansatz_withdrawn": True,
            "asymptotic_power_Dplus1_over_2_withdrawn": True,
        },
        "withdrawn_revision1_claims": {
            "withdrawn_asymptotic_power": "R^{-(D+1)/2} exp(-2 pi M_1 R)",
            "withdrawn_mixed_root": "2 pi M_1 R_* = -5/18",
            "reason": (
                "Revision 2 withdraws the erroneous Rev 0/1 claims that the true large-R asymptotic power for "
                "D noncompact dimensions plus one circle is R^{-(D+1)/2} e^{-x} and that the mixed-frame root "
                "shifts to -5/18. Per arXiv:2412.01914v1 Eqs. (2.15)-(2.19), the circle volume factor yields "
                "Schwinger index s = (D+1)/2, so L_1^{Bessel}(R) proportional to R^{-D} x^{(D+1)/2} K_{(D+1)/2}(x) "
                "has large-R asymptotic R^{-D/2} e^{-x} (matching Eq. (1.2) and keeping 2 pi M_1 R_* = 2/9 > 0). "
                "The two-loop root disappears because the exact ratio 1 + (x/D) K_{(D-1)/2}(x)/K_{(D+1)/2}(x) > 1 "
                "for all x > 0."
            ),
        },
        "two_loop_frame_comparison": {
            "mixed_10D_frame_DR4_2412": bz_mixed,
            "consistent_4D_frame_DR4": bz_4d,
            "consistent_10D_heterotic_S1_DR9": bz_9d,
            "formal_10D_frame_DR10": bz_10d,
        },
        "exact_bessel_three_loop_dS_nogo": {
            "note": (
                "For D noncompact dimensions + 1 Scherk-Schwarz circle (s = (D+1)/2, x = 2 pi M_1 R), "
                "R^4 L_1^{Bessel} = (A/(4 pi^2)) sqrt(2/pi) x^{5/2} K_{5/2}(x) = (A/(4 pi^2)) e^{-x}(x^2 + 3x + 3) "
                "in D = 4, with d/dx[x^{5/2} K_{5/2}(x)] = -x^{5/2} K_{3/2}(x) < 0 strictly for all x > 0. "
                "More generally, d/dx[x^s K_s(x)] = -x^s K_{s-1}(x) < 0 for every s > 0 (covering both s = (D+nu_c)/2 "
                "and s = D_tot/2). Since Theorem 1 requires A > 0 for any 3-term dS phi-minimum, d_R V < 0 strictly "
                "whenever V >= 0 and R > 0: no three-loop (or higher-loop R^{-D} massless Casimir) dS or Minkowski "
                "stationary point exists. (Rev 1's withdrawal of the Rev 0 asymptotic ansatz L_1 = A R^{-2} e^{-x} "
                "at x < 2 stands.)"
            ),
            "bessel_index_s_D4_nu1": "5/2",
            "lim_x_to_0_x52K52": mp.nstr(lim_52_exact, 25),
            "x52K52_at_1e_minus_6": mp.nstr(lim_52_0, 22),
            "max_d52_rel_fd_err": mp.nstr(max_d52_fd_err, 12),
            "max_d52_elem_rel_err": mp.nstr(max_d52_elem_err, 12),
            "withdrawn_asymptotic_kernel_peak_x": "2",
            "monotonicity_grid": mono_rows,
            "dVdR_at_phi_min_xi_0p94_samples": dR_samples,
            "all_sampled_dVdR_strictly_negative": all(r["dV_dR_strictly_negative"] for r in dR_samples),
        },
        "crosscheck_scalars": {
            "mixed_R_star": bz_mixed["R_star_times_M1"],
            "mixed_gs_coeff": bz_mixed["gs_coeff_A1_B1"],
            "mixed_Lambda_coeff": bz_mixed["Lambda_coeff_A1_B1"],
            "mixed_det_H": bz_mixed["det_H"],
            "mixed_bessel_s52_ratio_at_x_star": bz_mixed["exact_bessel_ratio_at_x_star"],
            "mixed_bessel_s52_over_asymp_at_x_star": bz_mixed["exact_bessel_over_asymp_at_x_star"],
            "frame4d_R_star": bz_4d["R_star_times_M1"],
            "frame9d_R_star": bz_9d["R_star_times_M1"],
            "x52K52_at_0p5": mp.nstr(x52K52_0p5, 25),
            "x52K52_at_1p5": mp.nstr(x52K52_1p5, 25),
            "x52K52_at_2p0": mp.nstr(x52K52_2p0, 25),
            "d_x52K52_at_1p5": mp.nstr(dx52K52_1p5, 25),
            "d_x52K52_at_2p0": mp.nstr(dx52K52_2p0, 25),
            "bessel_3L_s52_V_at_1p5_xi0p94": samp_1p5["V_at_phi_min"],
            "bessel_3L_s52_dVdR_at_1p5_xi0p94": samp_1p5["dV_dR_exact"],
        },
        "assertions_passed": True,
    }

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(
        f"T5_OK: mixed gs={bz_mixed['gs_coeff_A1_B1'][:8]} Lam={bz_mixed['Lambda_coeff_A1_B1'][:9]} "
        f"s52_ratio={bz_mixed['exact_bessel_ratio_at_x_star'][:9]} "
        f"exact_Bessel_s52_3L_dS_nogo=True d_x52K52(1.5)={mp.nstr(dx52K52_1p5,7)} "
        f"dVdR(1.5)={samp_1p5['dV_dR_exact'][:10]}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
