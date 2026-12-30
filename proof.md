# Proofs and Certified Audits for PC-2349

Problem: *Positive vacuum energy at a stabilized nonsupersymmetric heterotic vacuum* (`PC-002349`).
Scope: **Partial result.** No top-down controlled heterotic string vacuum with simultaneously broken supersymmetry, zero tachyons, all moduli including the dilaton stabilized, and positive vacuum energy is established or ruled out unconditionally. Below are five complete, machine-verified analytical and numerical theorems plus the dynamic literature audit.

---

## Theorem 1 — Universal $D$-Dimensional Perturbative Dilaton Obstruction

**Setup.** In $D > 2$ spacetime dimensions, starting from the string-frame heterotic effective action $S_S = \frac{1}{2\kappa_D^2}\int d^D x\sqrt{-g_S}\bigl[e^{-2\phi}\bigl(R_S + 4(\partial\phi)_S^2\bigr) - \sum_{n\ge 0} c_n e^{2(n-1)\phi}\bigr]$, perform the Weyl rescaling $g_{S,\mu\nu} = e^{\frac{4}{D-2}\phi} g_{E,\mu\nu}$.

**Proof.** Setting $\omega = \frac{2\phi}{D-2}$, $\sqrt{-g_S} e^{-2\phi} = \sqrt{-g_E} e^{\frac{4\phi}{D-2}}$ cancels the conformal prefactor of $R_S$, and the coefficient of $(\partial\phi)^2$ becomes

$$4 - (D-1)(D-2)\left(\frac{2}{D-2}\right)^2 = -\frac{4}{D-2}.$$

Thus in reduced Planck units ($M_{P,D}^{D-2} = \kappa_D^{-2} = 1$), $\mathcal{L}_E = \frac{1}{2}R_E - \frac{1}{2}(\partial\hat\phi)^2 - V_E(\phi)$ with $\hat\phi = \frac{2}{\sqrt{D-2}}\phi$. Each genus-$n$ vacuum energy term acquires exponent

$$\alpha_n(D) = 2(n-1) + \frac{2D}{D-2},$$

giving $\alpha_n(4) \in \{2, 4, 6, 8\}$ and $\alpha_n(10) \in \{1/2, 5/2, 9/2, 13/2\}$ for $n=0,1,2,3$. The canonical runaway slope at genus $n=1$ is

$$c_{1\text{-loop}}(D) = \frac{\alpha_1(D)}{2/\sqrt{D-2}} = \frac{D}{\sqrt{D-2}},$$

which strictly exceeds the Trans-Planckian Censorship slope $c_{\mathrm{TCC}}(D) = \frac{2}{\sqrt{(D-1)(D-2)}}$ for all $D \ge 3$ ($2\sqrt{2} \approx 2.8284$ vs $2/\sqrt{6} \approx 0.8165$ in $D=4$; $5/\sqrt{2} \approx 3.5355$ vs $1/(3\sqrt{2}) \approx 0.2357$ in $D=10$).

**Two-Term Dichotomy.** For any $0 < \alpha_1 < \alpha_2$, let $V_E(\phi) = c_1 e^{\alpha_1\phi} + c_2 e^{\alpha_2\phi}$. Stationarity $V_E'(\phi_*) = 0$ holds iff $c_1 c_2 < 0$, with $e^{(\alpha_2-\alpha_1)\phi_*} = -\frac{\alpha_1 c_1}{\alpha_2 c_2}$, and yields

$$V_* = c_1 \frac{\alpha_2 - \alpha_1}{\alpha_2} e^{\alpha_1\phi_*}, \qquad V''_* = -\alpha_1(\alpha_2 - \alpha_1) c_1 e^{\alpha_1\phi_*}.$$

Their product is identically negative:

$$V_* V''_* = -\frac{\alpha_1(\alpha_2 - \alpha_1)^2}{\alpha_2} c_1^2 e^{2\alpha_1\phi_*} < 0.$$

Therefore, a local minimum ($V''_* > 0$) requires $c_1 < 0, c_2 > 0$ and is **strictly AdS** ($V_* < 0$, with $m^2 L_{\mathrm{AdS}}^2 = 36$ in $D=4$ and $810$ in $D=10$, well above the BF bound). Conversely, any positive-energy critical point ($V_* > 0$) has $c_1 > 0, c_2 < 0$ and is a **strictly tachyonic maximum** with universal canonical curvature

$$\eta_V \equiv \frac{V''_*}{(d\hat\phi/d\phi)^2 V_*} = -\frac{(D-2)\alpha_1\alpha_2}{4},$$

equal to $-12$ ($D=4$, 1+2 loop), $-4$ ($D=4$, 0+1 loop), and $-45/2$ ($D=10$, 1+2 loop). Hence a rigid positive-$\Lambda_1$ heterotic vacuum cannot be stabilized by two-loop effects alone.

**Three-Term Perturbative dS Band.** Setting $y = g_s^2 = e^{2\phi}$ and $p = \alpha_1/2$, let $V_E(y) = y^p(c_1 + c_2 y + c_3 y^2)$. A local minimum $y_+ > 0$ with $V_E(y_+) > 0$ exists if and only if $c_1 > 0$, $c_2 < 0$, $c_3 > 0$, and the dimensionless ratio $\xi \equiv \frac{c_2^2}{4 c_1 c_3}$ lies in

$$\xi_{\mathrm{fold}}(p) = \frac{p(p+2)}{(p+1)^2} < \xi < 1 = \xi_{\mathrm{Mink}},$$

of exact width $(p+1)^{-2}$. In $D=4$ for $(n=1,2,3)$ loops ($p=2$), $\xi \in (8/9, 1)$ (width $1/9$). Weak coupling $g_s \ll 1$ forces $c_3 / c_1 \sim g_s^{-4}$ ($10^4$ at $g_s = 0.1$) and $|c_2|/c_1 \sim 2\sqrt{\xi}\, g_s^{-2}$, requiring an exceptional suppression of both one-loop and two-loop coefficients relative to three-loop. All identities are verified symbolically in `scripts/prove_theorem_1.py` and numerically to 80 dps in `data/results_t1.json`.

---

## Theorem 2 — Log-Concave Uplift No-Go & Audit of `arXiv:2506.04059v2`

**Theorem.** Let $V(\Phi,\sigma) = -C_0(\sigma) e^{\alpha\Phi} + e^{f(\Phi)}$ with $\alpha > 0$, $C_0(\sigma_*) > 0$, and $f \in C^2$ independent of $\sigma$. At every simultaneous critical point $(\Phi_*,\sigma_*)$, stationarity gives $e^{f(\Phi_*)} f'(\Phi_*) = \alpha C_0(\sigma_*) e^{\alpha\Phi_*}$, so

$$V_* = C_0(\sigma_*) e^{\alpha\Phi_*}\left(\frac{\alpha}{f'_*} - 1\right), \qquad \partial_\Phi^2 V\big|_* = \alpha C_0(\sigma_*) e^{\alpha\Phi_*}\left(f'_* - \alpha + \frac{f''_*}{f'_*}\right).$$

If $f$ is concave ($f''(\Phi) \le 0$), then $V_* > 0 \iff 0 < f'_* < \alpha$ strictly implies $\partial_\Phi^2 V|_* < 0$ (tachyonic dilaton). Conversely, $\partial_\Phi^2 V|_* \ge 0$ implies $V_* \le 0$.

**Applications to `arXiv:2506.04059v2` (Faizal & Shabir, 15 Apr 2026).**
1. *Single-exponential uplift* $V_{\mathrm{np}} = D e^{a\Phi}$ (`Eqs. (23),(25),(45),(55),(56)`, $\alpha = 2$, $f'' = 0$): $0 < a < 2$ gives $V_* > 0$ and $\partial_\Phi^2 V|_* = \frac{A^2}{2B} e^{2\Phi_*}(a - 2) < 0$ with exact canonical curvature $\eta_V = -a < 0$. It is a saddle, not a metastable minimum.
2. *Double-exponential uplift* $V_{\mathrm{np}} = D e^{b\Phi - 2a e^{-\Phi}}$ (`Eqs. (59)–(63)`, $a > 0$): $f'(\Phi) = b + 2a e^{-\Phi}$ and $f''(\Phi) = -2a e^{-\Phi} < 0$ strictly everywhere. Thus no metastable dS minimum exists for any $A, B, D, a > 0$ and $b \in \mathbb{R}$. At the paper's Appendix B point ($a = 2\pi/9$, $b = 1/3$, $g_s^* = 0.137$), $h_* = f'_* = 10.5250 > 2$, yielding negative $V_{\mathrm{AppA}} = -2.4449 \times 10^{-8}$; scanning $g_s \in [0.05, 1.0]$ finds a unique root at $g_s = 0.32741$, which is strictly AdS ($V = -7.9290 \times 10^{-8}$).
3. *Appendix B formula mismatch* (`Eqs. (64)–(71)`): $V_{\mathrm{AppB}} = A e^{2\Phi-2\sigma} - B e^{2\Phi-4\sigma} + C_2 e^{-6\sigma} + V_{\mathrm{np}}$ flips the signs of $A, B$ and drops $e^{2\Phi}$ from the $C_2$ term. Evaluated at $(e^{2\sigma_*}=9.17, g_s^*=0.137)$ with $A=2.40\times 10^{-5}$, $B=1.10\times 10^{-4}$, $C_2=36$, $D=6.30\times 10^{-6}$, we obtain $V_{\mathrm{AppB}} = +0.046738$ ($30{,}153\times$ the claimed $1.55\times 10^{-6}\,M_P^4$) and $\partial_\sigma V_{\mathrm{AppB}} = -0.28043 \neq 0$.
4. *Dimensional reduction scaling:* In 4D Einstein frame ($\Phi = \phi_{10} - 3\sigma$, $g_4^S = e^{2\Phi} g_4^E$), $H_{abc}^2$ scales as $e^{2\Phi-6\sigma}$, internal curvature $R_{(6)}$ and geometric $f$-flux as $e^{2\Phi-2\sigma}$, non-geometric $Q$-flux as $e^{2\Phi+2\sigma}$, and non-geometric $R$-flux as $e^{2\Phi+6\sigma}$.
5. *Log-convex escape witness:* Positive-sum potentials $V_{\mathrm{np}} = e^{p_1\Phi} + R e^{p_2\Phi}$ ($R > 0$) satisfy $f'' = \frac{R(p_1-p_2)^2 e^{(p_1+p_2)\Phi}}{(e^{p_1\Phi}+Re^{p_2\Phi})^2} > 0$, exemplified by $V(\Phi) = -e^{2\Phi} + e^\Phi + 0.26\, e^{3\Phi}$ (verified in `scripts/prove_theorem_2.py`, `data/results_t2.json`).

---

## Theorem 3 — Heterotic Modular-Invariant No-Go & Kähler Loophole

Following `arXiv:2212.03876v2` (Leedom, Righi & Westphal) and `arXiv:2501.19015v1` (Righi), consider $\mathcal{K} = k(S,\bar{S}) - 3\ln(-i(T-\bar{T}))$ and $W(S,T) = \Omega(S)H(T)/\eta(T)^6$.

1. **Exact factorization & Class A No-Go (`Theorem 1` of `2212.03876v2`).** SymPy verifies $V(S,T) = e^k Z(T,\bar{T})|\Omega(S)|^2\bigl[(A(S,\bar{S})-3)|H|^2 + \widehat{V}(T,\bar{T})\bigr]$, where $A = k^{S\bar{S}}|\Omega_S + k_S\Omega|^2/|\Omega|^2$ and $Z = [i(T-\bar{T})^3|\eta(T)|^{12}]^{-1}$. For $k_0 = -\ln(S+\bar{S})$ and $\Omega = c e^{-aS}$, $A = (1 + 2as)^2$ ($s = \mathrm{Re}\,S$). At any Class A critical point ($F_S = 0 \implies A = 0$) with $V_0 = e^{k_0}|\Omega_0|^2 Z_0 \Lambda^4 > 0$, SymPy proves the exact identity

$$\partial_T\partial_{\bar{T}} V\big|_* = \frac{e^{k_0}|\Omega_0|^2 Z_0}{(T_0 - \bar{T}_0)^2}\bigl(\Lambda^4(2 - 3A) - 2A|H_0|^2\bigr) \xrightarrow{A=0} \frac{2 e^{k_0}|\Omega_0|^2 Z_0}{(T_0 - \bar{T}_0)^2}\Lambda^4 < 0,$$

forcing at least one strictly negative eigenvalue in the Kähler Hessian block (this reproduces Eq. (2.44) of `2212.03876v2` exactly at $A = 0$ while noting a factor-of-2 typo in the intermediate Eq. (2.43) coefficient of $\Lambda^4$ and $A|H_0|^2$ for $D_T H \neq 0$).

2. **Exact Chowla–Selberg & 80-dps $q$-series checks at fixed points.** Summing 45 terms of the $q$-series reproduces $\eta(i), E_4(i), E_6(i)=0, \hat{G}_2(i)=0$ and $\eta(\rho), E_4(\rho)=0, E_6(\rho), \hat{G}_2(\rho)=0$ to $< 10^{-66}$. Direct central finite differences at 80 dps confirm:
   - $T = i, (n,m) = (0,0)$: $V \propto (A - 3)$ and Kähler minimum holds iff $2 - B_0 < A < 2 + B_0$, where $B_0 = \frac{\Gamma(1/4)^8}{192\pi^4} \approx 1.59642265$, giving $0.40357735 < A < 3.59642265$ (dS minimum window $3 < A < 3.59642265$).
   - $T = i, (n,m) = (1,0)$: upper edge expands to $2 + 9B_0 \approx 16.3678$.
   - $T = \rho, (n,m) = (0,0)$: $V \propto (A - 3)$ and $\partial_t^2 V = \partial_a^2 V \propto (A - 2)$, giving a Kähler dS minimum for all $A > 3$.
   - $T = i, m=1$ and $T = \rho, n=1$: $V > 0$ independently of $A$, but $\partial_S V \propto F_S$ forces $A = 0$ and destroys positivity/stability.

3. **Linear-multiplet Shenker-like audit.** SymPy confirms $L f'(L) = -L g'(L) + f(L)$ identically for `Eq. (4.22)`. In `arXiv:2212.03876v2` Examples 1–3 (`Eqs. (4.24)–(4.29)` at $T=\rho$), the printed values are:
   - *Example 1* ($q=0, B=\pi, A_0=26$, `Eq. (4.26)`): $g_4 \simeq 0.99$, $\langle f(\ell)\rangle \simeq 1.92$, $\langle e^{-B/\sqrt{\ell}}\rangle \simeq 7.4\times 10^{-2}$.
   - *Example 2* ($q=-1/2, B=2\pi, A_0=-7372, A_1=7254$, `Eq. (4.28)`): $g_4 \simeq 0.84$, $\langle f(\ell)\rangle \simeq 0.39$, $\langle e^{-B/\sqrt{\ell}}\rangle \simeq 1.3\times 10^{-4}$.
   - *Example 3* ($q=1/2, B=0.6\pi, A_0=10, A_1=9$, `Eq. (4.29)`): $g_4 \simeq 0.70$, $\langle f(\ell)\rangle \simeq 2.1$, $\langle e^{-B/\sqrt{\ell}}\rangle \simeq 0.11$.

   *(Revision 1 correction: an earlier draft misstated the Example 1 value instead of the printed `1.92` and `2.1`.)* In `data/results_t3.json`, inverting `Eq. (4.18)` $\ell/(1+f(\ell)) = g_4^2/2$ using the **printed 2-digit values of $g_4$** gives $\ell_{\mathrm{inf}} = (1.3016, 0.4749, 0.6728)$ and $f(\ell_{\mathrm{inf}}) = (\mathbf{1.656}, \mathbf{0.346}, \mathbf{1.746})$, which **differ** by $11\%\text{–}17\%$ from the printed values `1.92`, `0.39`, and `2.1` in `Eqs. (4.26)`, `(4.28)`, and `(4.29)`. **Cause diagnosed:** `2212.03876v2` Sec. 4 does not print the numeric value of $b_a$, but directly minimizing `Eq. (4.19)` at pure $E_8$ ($b_{E_8} = 30/(8\pi^2) \approx 0.379954$) yields $\ell_* = (1.4540, 0.5001, 0.7757)$, $g_4 = (0.9978, 0.8454, 0.7064)$, $f(\ell_*) = (1.9208, 0.3995, 2.1086)$, and $e^{-B/\sqrt{\ell_*}} = (7.388\times 10^{-2}, 1.385\times 10^{-4}, 0.1176)$ — matching Figure 8 and reproducing all nine printed entries under 2-digit floor-truncation (with $7.388\times 10^{-2} \to 7.4\times 10^{-2}$ rounded). Because $e^{-B/\sqrt{\ell}}$ is exponentially sensitive to $\ell$, dropping the third digit of $g_4$ ($0.9978 \to 0.99$, $0.8454 \to 0.84$, $0.7064 \to 0.70$) shifts $f(\ell)$ down to `1.656`, `0.346`, and `1.746`. In all three cases the no-ghost condition $1 + \ell g'(\ell) > 0$ holds ($0.4186, 0.3347, 0.3860$ at the $b_{E_8}$ minima; $0.3759, 0.3458, 0.3690$ at $\ell_{\mathrm{inf}}$), yet Examples 1 and 3 sit at $\langle f(\ell)\rangle > 1$ with $g_4 = 0.99, 0.70$, while Example 2 relies on a $1.6\%$ cancellation between $A_0 = -7372$ and $A_1 = +7254$ (with first-principles heterotic $\mathcal{O}(e^{-1/g_s})$ coefficients still unknown). See `scripts/prove_theorem_3.py` and `data/results_t3.json`.

---

## Theorem 4 — One-Loop Modular Integrals (`arXiv:1608.04582v2`), BPS Corridor & `arXiv:2407.19980v2` Statistics

1. **Exact fundamental-domain integrals.** On $\mathcal{F} = S_1 \cup S_2$ with $S_1 = \{\tau_2 > 1, |\tau_1| \le 1/2\}$ and $S_2 = \{\sqrt{1-\tau_1^2} \le \tau_2 \le 1, |\tau_1| \le 1/2\}$, define

$$I_{n,m}^{1,2} = -\int_{S_{1,2}} \frac{d\tau_1\, d\tau_2}{\tau_2^3}\, e^{-2\pi n \tau_2} \cos(2\pi m \tau_1).$$

SymPy proves exact closed forms $I_{0,0}^1 = -1/2$, $I_{0,0}^2 = \frac{1}{2}(1 - \ln 3) \approx -0.0493061443$, and $I_{n,0}^1 = -E_3(2\pi n)$ for $n > 0$. 45-dps quadrature matches every entry of `1608.04582v2` Tables 2 and 3 within rounding, and summing `Eqs. (5.13), (5.14), (6.11)` reproduces Tables 4 and 7 (`Model A = +170`, `Model B = -5.47`, `Model C = +11.4`).

2. **Model C BPS tachyon-free corridor.** From `Eq. (6.16)`, $M_{\mathrm{BPS}}^2 = \frac{1}{2}(T_2 + T_2^{-1})\bigl(U_2 + \frac{1}{4U_2} - |U_2 - \frac{1}{4U_2}|\bigr) - 1 \ge 0$ is equivalent to $(T_2 + T_2^{-1})^{-1} \le U_2 \le \frac{1}{4}(T_2 + T_2^{-1})$. At $T_2 = 1$, this collapses to the isolated point $U_2 = 1/2$.

3. **Scherk–Schwarz Schwinger/Bessel identity (`arXiv:2412.01914v1` Eqs. (2.15)–(2.19)).** With $D$ noncompact dimensions and $\nu_c = 1$ compact Scherk–Schwarz circle of radius $R$ (total large dimension $D_{\mathrm{tot}} = D + 1$, Bessel index $s = (D+1)/2$, $x = 2\pi M_1 R$, and $\alpha'=1$ in Eq. (2.15)), the circle volume factor $R$ yields the exact $w = +1$ massive contribution

   $$I_{\mathrm{SS}}^{\mathrm{massive}}(D, \nu_c=1; R, M_1) = \frac{R}{(2\pi)^D}\int_0^\infty \frac{dt}{t^{(D+1)/2+1}}\,e^{-\pi R^2/t - \pi M_1^2 t} = \frac{2^{1-\frac{D+1}{2}}}{(2\pi R)^D\,\pi^{\frac{D+1}{2}}}\,x^{\frac{D+1}{2}} K_{\frac{D+1}{2}}(x) = \frac{2}{(2\pi)^D}\left(\frac{M_1}{R}\right)^{\frac{D}{2}}\sqrt{M_1 R}\,K_{\frac{D+1}{2}}(x),$$

   which approaches $(2\pi)^{-D}(M_1/R)^{D/2} e^{-2\pi M_1 R} \propto R^{-D/2} e^{-x}$ as $x \to \infty$ (matching `2412.01914v1` Eqs. (1.2), (2.18)–(2.19); summing $w = \pm 1$ doubles this). Direct 45-dps quadrature confirms this identity to $1.16\times 10^{-46}$ ($D=4, s=5/2$), $9.64\times 10^{-47}$ ($D=9, s=5$, 10D heterotic on $S^1$), and $8.80\times 10^{-47}$ ($D=10, s=11/2$). In $D=4, \nu_c=1$ ($s=5/2$), SymPy verifies the elementary form $x^{5/2} K_{5/2}(x) = \sqrt{\pi/2}\,e^{-x}(x^2 + 3x + 3)$ (large-$R$ asymptotic error `20.49%` at $R=2, M_1=1$, $x = 4\pi$). Taking $M_1 \to 0$ ($\lim_{x\to 0^+} 2^{1-s} x^s K_s(x) = \Gamma(s)$) and summing over all odd $w \in \mathbb{Z}$ gives the massless Casimir sum (`Eq. (2.16)`):

   $$I_{\mathrm{SS}}^{\mathrm{massless}}(D, \nu_c=1; R) = \frac{2\,\Gamma\!\left(\frac{D+1}{2}\right)}{(2\pi R)^D\,\pi^{\frac{D+1}{2}}}\bigl(1 - 2^{-(D+1)}\bigr)\zeta(D+1),$$

   equal to $\frac{93\,\zeta(5)}{1024\pi^6 R^4}$ for $D=4, \nu_c=1$ (`6.12227e-6` at $R=2$). *(Index $s = D/2$ applies instead only when $D_{\mathrm{tot}} = D$ includes the circle, i.e., $D - 1$ noncompact dimensions plus 1 circle of circumference $L = 2\pi R$; for example, $D=3, \nu_c=1$ has $s = 2$ and gives $\frac{\pi^2}{48 L^3}$, `1.03616e-4` at $R=2$.)*

4. **Wilson-score 95% CIs on `2407.19980v2` Table 5.** Recomputing all frequencies from $N = 10^9$ matches the published figures; positive $\Lambda_1$ at unfixed dilaton remains a runaway ($c = 2\sqrt{2}$ per Theorem 1), not a stabilized dS vacuum. See `scripts/prove_theorem_4.py` and `data/results_t4.json`.

---

## Theorem 5 — Banks–Zaks Two-Loop Stabilization (`arXiv:2412.01914v1`) & Exact Bessel Three-Loop No-Go

Consider $V(\phi, R) = -A(M_1/R)^{D_R/2} e^{-2\pi M_1 R} e^{\alpha_1\phi} + (B/R^{D_R}) e^{\alpha_2\phi}$ ($A, B > 0$, $\alpha_2 > \alpha_1 > \alpha_2/2$).

1. **Exact solution and full $2\times 2$ Hessian.** Along $\phi_*(R)$, $\ln|V_{\mathrm{eff}}(R)| = \mathrm{const} + D_R\bigl(\frac{\alpha_2}{2(\alpha_2-\alpha_1)} - 1\bigr)\ln R - \frac{2\pi M_1 \alpha_2}{\alpha_2-\alpha_1} R$, giving unique root

$$R_* = \frac{D_R(2\alpha_1 - \alpha_2)}{4\pi M_1 \alpha_2}, \qquad \frac{d^2}{dR^2}\ln|V_{\mathrm{eff}}(R)| = -\frac{D_R(2\alpha_1-\alpha_2)}{2(\alpha_2-\alpha_1)R^2} < 0.$$

Since $V_{\mathrm{eff}}(R) < 0$, the Schur complement $S_{RR} = \det H / H_{\phi\phi} = -|V_{\mathrm{eff}}| \frac{d^2}{dR^2}\ln|V_{\mathrm{eff}}| > 0$ and $H_{\phi\phi} > 0$, confirming a **true local AdS minimum** in the asymptotic model.

2. **Frame-consistency audit.**
   - Mixed 10D-frame / $D=4, \nu_c=1$ (`2412.01914v1` Eqs. (1.5),(1.11),(1.12), $s=5/2$): $\alpha = (5/2, 9/2), D = 4 \implies R_* = \frac{1}{9\pi M_1}$, $g_s \approx 0.023589\sqrt{A/B}$ (pub `0.023`), $\Lambda_* \approx -0.024316\, A(A/B)^{5/4} M_1^4$ (pub `-0.024`), and $2\pi M_1 R_* = 2/9 \approx 0.2222 \ll 1$.
   - Consistent 4D frame ($\alpha = (4, 6), D = 4, \nu_c = 1, s = 5/2$): $R_* = \frac{1}{3\pi M_1}$ ($3\times$ larger, still $2\pi M_1 R_* = 2/3 < 1$).
   - Consistent 10D heterotic on $S^1$ ($\alpha = (5/2, 9/2), D = 9$ noncompact $+ \nu_c = 1$ circle, $s = 5$): $R_* = \frac{1}{4\pi M_1}$ ($2\pi M_1 R_* = 1/2 < 1$).
   - Formal 10D exponents with $D = 10$ noncompact $+ \nu_c = 1$ circle ($s = 11/2$): $R_* = \frac{5}{18\pi M_1}$ ($2\pi M_1 R_* = 5/9 < 1$).

3. **Exact Scherk–Schwarz Bessel $K_{(D+1)/2}$ obstruction (*Revision 2 correction*).** *Withdrawal:* earlier Revision 0/1 drafts omitted the circle volume factor $R$ in the Schwinger exponent (using index $D/2$ instead of $(D+1)/2$) and consequently claimed that the true large-$R$ asymptotic power for $D$ noncompact dimensions plus one circle is $R^{-(D+1)/2} e^{-2\pi M_1 R}$ and that the mixed-frame root shifts to $2\pi M_1 R_* = -5/18$. Both claims are **withdrawn**. Per `arXiv:2412.01914v1` Eqs. (2.15)–(2.19), with $D$ noncompact dimensions and $\nu_c = 1$ circle, $s = (D+1)/2$ and $x = 2\pi M_1 R$, so

   $$L_1^{\mathrm{Bessel}}(R) = -\frac{\tilde{A}}{R^D}\,x^s K_s(x) \xrightarrow{x \gg 1} -A\left(\frac{M_1}{R}\right)^{D/2} e^{-2\pi M_1 R}, \qquad \tilde{A} = A\sqrt{\frac{2}{\pi}}\,(2\pi)^{-D/2},$$

   confirming `Eq. (1.2)` asymptotically and keeping the asymptotic mixed-frame root at $2\pi M_1 R_* = 2/9 > 0$ (though the exact $s=5/2$ kernel is $75.25\times$ larger than the asymptotic there, and $12.25\times$ larger at $x_* = 2/3$). Using $\frac{d}{dx}[x^s K_s(x)] = -x^s K_{s-1}(x)$ (for all $s > 0, x > 0$), SymPy proves the exact two-loop ratio

   $$\frac{\partial_R \ln|L_1^{\mathrm{Bessel}}(R)|}{\partial_R \ln|L_2(R)|} = 1 + \frac{x}{D}\,\frac{K_{(D-1)/2}(x)}{K_{(D+1)/2}(x)} > 1 > \frac{\alpha_1}{\alpha_2} \qquad \forall\, x > 0.$$

   For $D=4, \nu_c=1$ ($s=5/2$), this simplifies to the exact rational function $1 + \frac{x^2(x+1)}{4(x^2+3x+3)}$ (approaching $\frac{1}{2} + \frac{x}{4} + \mathcal{O}(x^{-1})$ at large $x$, equal to `1.004061` at $x_* = 2/9$ and `1.034014` at $x_* = 2/3$, strictly $> 1$ everywhere). Hence the exact Bessel kernel admits **no** two-loop Banks–Zaks stationary point at any $R > 0$. *(Index $s = D/2$ applies only when $D_{\mathrm{tot}} = D$ includes the circle, i.e., $D - 1$ noncompact dimensions plus 1 circle, giving $R^{-(D-1)} x^{D/2} K_{D/2}(x)$ and ratio $1 + \frac{x}{D-1}\frac{K_{D/2-1}(x)}{K_{D/2}(x)} > 1$.)*

4. **Exact Bessel three-loop (and all-loop massless-Casimir) dS no-go (*Revision 1 withdrawal, restated with $s=(D+1)/2$ in Revision 2*).** *Withdrawal:* the Revision 0 asymptotic-ansatz calculation ($L_1 = A R^{-2} e^{-2\pi M_1 R}$ at $x = 2\pi M_1 R < 2$, which spuriously found $x_* \in (4/3, 2)$ and a $\xi = 0.94$ saddle because $x^2 e^{-x}$ increases on $(0, 2)$ and peaks at $x = 2$) remains **withdrawn**. With the exact Scherk–Schwarz Bessel kernel for $D$ noncompact dimensions and $\nu_c = 1$ circle ($s = (D+1)/2$, $x = 2\pi M_1 R > 0$, $\tilde{A} = A\sqrt{2/\pi}\,(2\pi)^{-D/2}$),

   $$L_1^{\mathrm{Bessel}}(R) = \frac{\tilde{A}}{R^D}\,x^s K_s(x) \xrightarrow{D=4,\,s=5/2} \frac{A}{4\pi^2 R^4}\sqrt{\frac{2}{\pi}}\,x^{5/2} K_{5/2}(x) = \frac{A}{4\pi^2 R^4}\,e^{-x}(x^2 + 3x + 3),$$

   and purely massless higher-loop Casimir terms $L_{k \ge 2}(R) = c_k / R^D$, SymPy proves the exact identities

   $$\frac{d}{dx}\bigl[x^{5/2} K_{5/2}(x)\bigr] = -x^{5/2} K_{3/2}(x) = -\sqrt{\frac{\pi}{2}}\,e^{-x}(x^2 + x) < 0, \qquad \frac{d}{dx}\bigl[x^s K_s(x)\bigr] = -x^s K_{s-1}(x) < 0 \qquad (\forall\, x > 0,\, s > 0).$$

   Thus $x^{5/2} K_{5/2}(x)$ strictly decreases monotonically from $3\sqrt{\pi/2} \approx 3.759942$ (as $x \to 0^+$, so $R^4 L_1^{\mathrm{Bessel}} \to \frac{3A}{4\pi^2}$) to $0$ (as $x \to \infty$), and the general $s > 0$ identity covers both $s = (D+\nu_c)/2$ ($D$ noncompact + $\nu_c$ circles) and $s = D_{\mathrm{tot}}/2$ ($D_{\mathrm{tot}} - 1$ noncompact + 1 circle). Differentiating $V(\phi, R)$ directly gives

   $$\partial_R V(\phi, R) = -\frac{D}{R}\,V(\phi, R) - \frac{2\pi M_1}{R^D}\,\tilde{A}\,e^{\alpha_1\phi}\,x^s K_{s-1}(x).$$

   By Theorem 1, any three-term dS local minimum in $\phi$ requires $c_1 > 0$ (hence $A > 0$, $\tilde{A} > 0$). Therefore, at every point with $V(\phi, R) \ge 0$ and $R > 0$, both terms are non-positive and the second is strictly negative, forcing $\partial_R V(\phi, R) < 0$ strictly. Consequently, **no three-loop (or higher-loop with purely $R^{-D}$ massless Casimir terms) de Sitter or Minkowski stationary point exists at any $R > 0$**. Verified symbolically and across an 80-dps monotonicity grid ($x \in [10^{-3}, 20]$, $s = 5/2, 5, 11/2$; elementary error $\le 2.24\times 10^{-81}$, FD rel err $\le 4.99\times 10^{-45}$) and sampled $\xi = 0.94$ dS $\phi$-minima (e.g., at $x = 1.5$, $\frac{d}{dx}[x^{5/2} K_{5/2}(x)] = -1.048696$, $V = 4.90910\times 10^{-6}$, $\partial_R V = -2.63918\times 10^{-4} < 0$) in `scripts/prove_theorem_5.py` and `data/results_t5.json`.
