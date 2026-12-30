# PC-2349 · Positive Vacuum Energy at a Stabilized Nonsupersymmetric Heterotic Vacuum

**Status:** Partial result (rigorous analytical obstructions, high-precision audits, and constructive control boundaries; full controlled top-down construction of a metastable heterotic de Sitter vacuum remains **open**).

Problem page: https://openrsi.foundation/openrsi-physics/#commons/p/PC-2349

## Summary of Certified Results

This repository provides five certified mathematical and numerical analyses (verified with `SymPy 1.14.0`, `python-flint 0.9.0` 80-dps Arb intervals, 45–80-dps `mpmath 1.4.1`, and an independent zero-dependency ISO C++17 `-Wall -Wextra -Werror` cross-check) plus a dynamic primary-source audit of 25+ physics papers (12 `checked_by_calculation` entries with zero hardcoded booleans and 13 `manual_reading_only` entries):

1. **Theorem 1 (`scripts/prove_theorem_1.py`, `data/results_t1.json`):** Universal $D$-dimensional Einstein-frame perturbative dilaton obstruction. Proves the exact two-term AdS/saddle dichotomy for any $0 < \alpha_1 < \alpha_2$, canonical runaway slopes $\alpha_n / (2/\sqrt{D-2})$ (e.g., $2\sqrt{2}$ in $D=4$, $5/\sqrt{2}$ in $D=10$, always above the TCC bound), universal tachyonic curvature $\eta_V = -(D-2)\alpha_1\alpha_2/4$ ($-12$ in $D=4$ for 1+2 loop, $-45/2$ in $D=10$), and the exact three-term loop window $\xi = c_2^2/(4c_1c_3) \in \bigl(\frac{p(p+2)}{(p+1)^2}, 1\bigr)$ (width $1/9$ in $D=4$) where a perturbative metastable dS minimum first becomes algebraically possible—with its quantitative loop-balancing cost $c_3/c_1 \sim g_s^{-4}$.
2. **Theorem 2 (`scripts/prove_theorem_2.py`, `data/results_t2.json`):** Universal log-concave uplift no-go theorem for $V(\Phi,\sigma) = -C_0(\sigma)e^{\alpha\Phi} + e^{f(\Phi)}$ ($f'' \le 0$): $V_* > 0$ strictly forces $\partial_\Phi^2 V|_* < 0$. Applies directly to refute the single- and double-exponential metastable de Sitter claims in `arXiv:2506.04059v2` (Faizal & Shabir, 15 Apr 2026), documents the Appendix B sign/prefactor discrepancies at $(e^{2\sigma_*}=9.17, g_s^*=0.137)$, verifies the 10D-to-4D Einstein-frame breathing-mode scalings, and exhibits an explicit log-convex ($f'' > 0$) escape witness.
3. **Theorem 3 (`scripts/prove_theorem_3.py`, `data/results_t3.json`):** Exact modular-invariant heterotic supergravity factorization, Class A de Sitter No-Go (`arXiv:2212.03876v2` Theorem 1, proved symbolically), 80-dps Chowla–Selberg and $q$-series certification of the Class B-1 ($T=i$) and Class B-2 ($T=\rho$) stability windows (`0.40357735 < A < 3.59642265` for $T=i, H=1$, narrowing to $3 < A < 3.59642265$ for dS; $A > 3$ for $T=\rho, H=1$; $m=1$ at $T=i$ and $n=1$ at $T=\rho$ excluded by $\partial_S V \propto F_S$), and control audit of the bottom-up Shenker-like linear-multiplet examples (`arXiv:2212.03876v2` Eqs. (4.24)–(4.29): comparing printed $\langle f\rangle = 1.92, 0.39, 2.1$ against truncated-$g_4$ inversions $1.656, 0.346, 1.746$ and exact pure-$E_8$ Eq. (4.19) minima $1.921, 0.400, 2.109$).
4. **Theorem 4 (`scripts/prove_theorem_4.py`, `data/results_t4.json`):** High-precision recomputation of the model-independent fundamental-domain integrals $I_{n,m}^{1,2}$ in Florakis & Rizos (`arXiv:1608.04582v2`, Tables 2–3), including exact closed forms $I_{0,0}^1 = -1/2$ and $I_{0,0}^2 = (1 - \ln 3)/2$, level-by-level verification of Models A, B, and C (Tables 4 and 7), exact Model C BPS tachyon-free stability corridor $(T_2 + T_2^{-1})^{-1} \le U_2 \le (T_2 + T_2^{-1})/4$, exact Scherk–Schwarz Schwinger/Bessel $K_{(D+1)/2}$ and massless Casimir sum verification (`arXiv:2412.01914v1` Eqs. (2.15)–(2.19), with $D$ noncompact + 1 circle; noting $s=D/2$ applies when $D_{\mathrm{tot}}=D$ includes the circle), and exact Wilson-score 95% confidence intervals on `arXiv:2407.19980v2` Table 5 ($10^9$ sample).
5. **Theorem 5 (`scripts/prove_theorem_5.py`, `data/results_t5.json`):** Full $2\times 2$ $(\phi, R)$ Hessian certification of Banks–Zaks two-loop stabilization (`arXiv:2412.01914v1`), frame-consistency comparison ($D=4$ mixed $1/(9\pi M_1)$, consistent $D=4$ $1/(3\pi M_1)$, 10D heterotic on $S^1$ at $D=9$ $1/(4\pi M_1)$, and formal $D=10$ $5/(18\pi M_1)$), proof that replacing the large-$R$ asymptotic $R^{-D/2} e^{-x}$ ($2\pi M_1 R_* = 2/9 \ll 1$; prior Rev 0/1 claims of $R^{-(D+1)/2}$ and $-5/18$ withdrawn) with the exact Scherk–Schwarz Bessel kernel $R^{-D} x^{(D+1)/2} K_{(D+1)/2}(x)$ removes the two-loop root entirely ($1 + \frac{x}{D}\frac{K_{(D-1)/2}(x)}{K_{(D+1)/2}(x)} > 1$), and exact Bessel three-loop de Sitter no-go ($R^4 L_1 = \frac{A}{4\pi^2} e^{-x}(x^2 + 3x + 3)$ for $D=4, s=5/2$, $\frac{d}{dx}[x^{5/2} K_{5/2}(x)] = -x^{5/2} K_{3/2}(x) < 0$, forcing $\partial_R V < 0$ whenever $V \ge 0$ and $A > 0$; Rev 0 asymptotic-ansatz `L_1 = A R^{-2} e^{-x}` claim at $x < 2$ withdrawn).

## Verification

```bash
./verify.sh
```

`verify.sh` refuses Python `-O`/`-OO`/`PYTHONOPTIMIZE`, executes all five theorem scripts, runs `scripts/audit_literature.py`, compiles and executes `scripts/crosscheck.cpp` with `g++ -std=c++17 -O2 -Wall -Wextra -Werror`, runs `scripts/check_all.py` (including 39 adversarial tamper/refusal tests and SHA-256 manifest verification), and verifies `PYC_COUNT=0` and `LEAK_HITS=0`.

## Relation to Prior OpenRSI Submissions

- Distinct from accepted `#11421` (`PC-1505`, rigid three-generation SLM vacua and full-domain re-integration of `arXiv:2408.03928` S-Model 1 and $\tilde{S}$-model); we cite `#11421` without duplicating its modular integrations.
- Distinct from accepted `#7081` (`PC-3013`, $D=3$ rigid tachyon-free orbifold), accepted `#6207` (`PC-3014`, charged-scalar masses in the 4D quasicrystalline orbifold), and open `#12685` (`PC-987`, SDP bounds on the refined dS conjecture).

## Hygiene & Licensing

No copyrighted PDFs, LaTeX source bundles, or private data are stored or redistributed. Code is licensed under Apache-2.0; text and data are licensed under CC BY 4.0.
