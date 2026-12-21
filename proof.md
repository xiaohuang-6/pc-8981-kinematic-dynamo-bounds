# PC-008981: Certified Solver Audit, Dissipation Bounds, and Kraichnan–Kazantsev Eigenvalues at Vanishing Viscosity (Partial Result)

## 0. Problem Statement and Honest Classification

**PC-008981** (*Kinematic dynamo growth at fixed high magnetic Reynolds number as viscosity vanishes*, type `numerical_bound`) considers three-dimensional incompressible MHD on a periodic cube with homogeneous, nonhelical, white-in-time outer-scale forcing at fixed mean power input $\varepsilon_f$ and zero imposed mean magnetic field. In the kinematic stage (negligible Lorentz force), magnetic energy grows or decays as $E_B(t) \propto \exp(\gamma_E t)$. With $\mathrm{Rm} = UL/\eta$ and $\mathrm{Pm} = \nu/\eta$, the problem asks to determine the limit of $\gamma_E L / U$ as $\mathrm{Pm} \to 0$ at a fixed $\mathrm{Rm}$ well above dynamo onset, including whether it is finite and positive.

**Classification: `partial_result`.** Neither direct numerical simulations nor rigorous analysis currently establishes the exact value of $\lim_{\mathrm{Pm}\to 0} \gamma_E L / U$ for full 3D Navier–Stokes turbulence at fixed supercritical $\mathrm{Rm}$. In particular, the archived $128^3$–$256^3$ pseudospectral DNS dataset (16 production runs across $\eta \in \{0.012, 0.020, 0.035\}$ and $\mathrm{Pm} \in [0.0625, 1.0]$) operates strictly below the low-$\mathrm{Pm}$ dynamo threshold ($\mathrm{Rm}_{\mathrm{Sch}} \in [18.39, 88.56]$ versus $\mathrm{Rm}_c^{\mathrm{Sch}} \approx 195$–$350$ in Schekochihin et al. 2007 [1], Warnecke et al. 2023 [3], and Kopyev et al. 2025 [5]), suffers a verified initialization bug on the $k_z=0$ plane (**Defect D1**), and leaves 6 of 16 runs under-resolved at the Kolmogorov scale ($k_{\max}\eta_K < 1.5$).

What **is** established rigorously here, with every numerical enclosure strictly outward-rounded in 120-digit FLINT `arb` interval arithmetic via exact `arf.man_exp()` rational endpoints:

1. **Theorem 1** — Complete line-by-line audit of both `solve.cpp` snapshots, exact proof and FFTW3 dynamic verification of the uncoupled anti-Hermitian $k_z = 0$ ghost mode (**Defect D1**), exact forcing-shell identity, universal Reynolds-number conversions for all 16 production runs, resolution deficit audit, and matched $N=128^3 \to 192^3$ convergence checks.
2. **Theorem 2** — Rigorous periodic 3D energy-budget bounds: certified 3D Epstein zeta constant $Z_3(4)$, periodic $H^1$ anti-dynamo threshold, Childress–Backus $L^\infty$ velocity bound, and a completely self-contained Gagliardo–Nirenberg dissipation bound exhibiting explicit $\mathrm{Pm}^{-2}$ divergence as $\mathrm{Pm}\to 0$ at fixed $\varepsilon, \eta, L$.
3. **Theorem 3** — Rigorous certified solution of the Kraichnan–Kazantsev kinematic dynamo equation in the $\mathrm{Pm}\to 0$ limit: exact Kneser roughness threshold $s > 0$, exact ${}_2F_1$ `Sharp`-model critical thresholds $X_c(s)$ with zero-node ground-state proofs, Boldyrev–Cattaneo Dirichlet zeros $R_D(\beta)$, validated Moore–Lohner–Taylor ODE + Riccati-tail `Smooth`-model thresholds $X_c(1/3)$ and $X_c(0.39)$, strictly positive finite growth rates $\gamma_E(\mathrm{Pm}=0, X)\Lambda^2/b_\infty > 0$, near-threshold secant slope, universal high-$\mathrm{Rm}$ resistive-scale eigenvalue $g_*(4/3)$, and two-scale Batchelor–Kolmogorov convergence $X_c(\mathrm{Pm})\to X_c(0)$.

All references are cited from primary arXiv `.tex` sources and/or Crossref-verified metadata (Section 5), including several minor verified typos discovered in the primary literature.

---

## 1. Theorem 1 — Spectral Solver Audit and Anti-Hermitian Ghost-Mode Decoupling

### 1.1 Code Integrity and Algorithm Verification

Two solver source snapshots were audited byte-by-byte:
- Initial $N=128^3$ batch solver: SHA-256 `962a85c5e4b0d44ddcacb51ac18f04837413ff3905305683cf50b03c66099f95`.
- Extended $N=192^3, 256^3$ batch solver: SHA-256 `30ae9277413e1ff0dc1cab5f28b799c4bdc57592db84935a08d2dc69566a6d0c`; differs from the initial snapshot **solely** by adding the `--single` CLI parser (lines 808–840); all physics, initialization, forcing, dealiasing, time stepping, rescaling, and diagnostics are byte-identical.

Every core algorithmic component of `solve.cpp` was checked:
- **Governing equations and signs:** Rotational Navier–Stokes $\partial_t \hat{\mathbf{u}} = \mathbf{P}(\mathbf{k})\widehat{\mathbf{u}\times\boldsymbol{\omega}} - \nu k^2 \hat{\mathbf{u}} + \hat{\mathbf{f}}$ (using $-(\mathbf{u}\cdot\nabla)\mathbf{u} = \mathbf{u}\times\boldsymbol{\omega} - \nabla(\frac{1}{2}|\mathbf{u}|^2)$) with $\hat{\boldsymbol{\omega}} = i\mathbf{k}\times\hat{\mathbf{u}}$, and kinematic induction $\partial_t \hat{\mathbf{B}} = i\mathbf{k}\times\widehat{\mathbf{u}\times\mathbf{B}} - \eta k^2 \hat{\mathbf{B}}$. Signs in `compute_rhs()` (lines 368–373, 393–395, 430–432, 452–457) are exact.
- **FFT normalization and dealiasing:** Unnormalized FFTW3 `c2r`/`r2c` pairs satisfy `r2c(c2r(f)) = N^3 f`; `compute_rhs()` multiplies by `inv_N3 = 1/N^3` (lines 413–415, 449–451). Spherical $2/3$ dealiasing enforces $0 < |\mathbf{k}|^2 < (N/3)^2$ and $k_z < N/2$ (line 169).
- **Integrating-factor RK2 (Heun):** Setting $\mathbf{z}(t) = e^{\alpha k^2 t}\mathbf{y}(t)$ gives predictor $\mathbf{y}^* = e^{-\alpha k^2 \Delta t}(\mathbf{y}_n + \Delta t\,\mathbf{N}_1)$ and corrector $\mathbf{y}_{n+1} = e^{-\alpha k^2 \Delta t}(\mathbf{y}_n + \frac{1}{2}\Delta t\,\mathbf{N}_1) + \frac{1}{2}\Delta t\,\mathbf{N}_2$, matching lines 480–504 identically.
- **White-in-time nonhelical forcing:** Modes satisfy $1.0^2 \le |\mathbf{k}|^2 \le 2.1^2$, i.e., integer $|\mathbf{k}|^2 \in \{1, 2, 3, 4\}$. With the half-space independence rule `is_indep` (lines 173–175), there are strictly **16** independent conjugate pairs: 3 with $k^2=1$, 6 with $k^2=2$, 4 with $k^2=3$, and 3 with $k^2=4$. The exact effective forcing wavenumber and forcing scale are
  $$k_{f,\mathrm{eff}} = \frac{3\cdot 1 + 6\sqrt{2} + 4\sqrt{3} + 3\cdot 2}{16} = \frac{9 + 6\sqrt{2} + 4\sqrt{3}}{16} \in [1.525842787782,\, 1.525842787783],$$
  $$L_{\mathrm{force}} = \frac{2\pi}{k_{f,\mathrm{eff}}} \in [4.117845794790,\, 4.117845794791],$$
  matching all 16 JSON outputs (`1.5258428`, `4.1178458`) to relative error $< 6.8 \times 10^{-8}$. Four i.i.d. real Gaussian increments per mode pair along orthonormal vectors $\mathbf{e}_1, \mathbf{e}_2 \perp \mathbf{k}$ with $\sigma = \sqrt{\varepsilon_f \Delta t / (4 \cdot 16)}$ give exact Itô power injection $\mathbb{E}[\delta E_u] = \varepsilon_f \Delta t$ and zero mean helicity injection $\mathbb{E}[\mathbf{u}\cdot\boldsymbol{\omega}]_{\mathrm{inj}} = 0$.
- **Parseval diagnostics and rescaling:** `compute_energy()` weights $k_z \in \{0, N/2\}$ by $1/2$ and $k_z > 0$ by $1$, matching the full-Parseval `hydro_diagnostics()` weight $w \in \{1, 2\}$ with factor $1/2$ for $E_u$ and factor $1$ for enstrophy $\langle|\boldsymbol{\omega}|^2\rangle = \sum k^2 |\hat{\mathbf{u}}|^2$, yielding $\varepsilon_{\mathrm{visc}} = \nu \langle|\boldsymbol{\omega}|^2\rangle$. Periodic rescaling every 25 steps preserves `log_eb_offset + ln(E_B)` continuously.
- **OpenMP and destructive-transform safety:** All spectral writes use disjoint indices or proper `reduction` clauses. FFTW3 `c2r` transforms destroy their inputs, which are exclusively dedicated scratch buffers (`nl_k`, `rhs_u2`, `rhs_b2`) overwritten before every transform.

### 1.2 Defect D1 — Exact Anti-Hermitian Ghost-Mode Decoupling on $k_z = 0$

**Theorem 1 (Ghost-Mode Decoupling).** *In `init_fields()` (lines 263–267), $\hat{\mathbf{B}}(\mathbf{k}, 0)$ on the $k_z=0$ plane is populated with independent real Gaussian entries for $\mathbf{k}$ and $-\mathbf{k}$ without enforcing Hermitian symmetry $\hat{\mathbf{B}}(-\mathbf{k}) = \hat{\mathbf{B}}^*(\mathbf{k})$ (whereas $\hat{\mathbf{u}}$ is properly symmetrized at lines 282–290 and 328–336). Decompose $\hat{\mathbf{B}} = \hat{\mathbf{B}}_H + \hat{\mathbf{B}}_A$, where on $k_z=0$,*
$$\hat{\mathbf{B}}_H(\mathbf{k}) = \tfrac{1}{2}\!\left[\hat{\mathbf{B}}(\mathbf{k}) + \hat{\mathbf{B}}^*(-\mathbf{k})\right], \qquad \hat{\mathbf{B}}_A(\mathbf{k}) = \tfrac{1}{2}\!\left[\hat{\mathbf{B}}(\mathbf{k}) - \hat{\mathbf{B}}^*(-\mathbf{k})\right],$$
*and $\hat{\mathbf{B}}_A = 0$ for $k_z > 0$. Then:*
1. *(Real-space invisibility)* *$\operatorname{Re}\sum_{\mathbf{k}: k_z=0} \hat{\mathbf{B}}_A(\mathbf{k}) e^{i\mathbf{k}\cdot\mathbf{x}} \equiv 0$ identically, so FFTW3 `c2r` annihilates $\hat{\mathbf{B}}_A$.*
2. *(Uncoupled pure resistive decay)* *Because every `r2c` output is strictly Hermitian on $k_z=0$ and both $i\mathbf{k}\times(\cdot)$ and `project_solenoidal()` preserve the anti-Hermitian subspace, IF-RK2 propagates every mode of $\hat{\mathbf{B}}_A$ independently as $\hat{\mathbf{B}}_A(\mathbf{k}, t) = e^{-\eta|\mathbf{k}|^2 t}\hat{\mathbf{B}}_A(\mathbf{k}, 0)$.*
3. *(Exact Parseval contamination)* *Cross terms cancel between $\mathbf{k}$ and $-\mathbf{k}$, so `compute_energy(b_k)` reports $E_B(t) = E_H(t) + E_A(t)$ with*
   $$E_A(t) = \sum_{\mathbf{k}: k_z=0,\, 1\le |\mathbf{k}|^2\le 16} \tfrac{1}{2}|\hat{\mathbf{B}}_A(\mathbf{k}, 0)|^2 e^{-2\eta|\mathbf{k}|^2 t}.$$
4. *(Two-regime growth-rate bias)* *Writing $r(t) = E_A(t)/E_H(t) \ge 0$, $\gamma_H(t) = \frac{d}{dt}\ln E_H(t)$, and $\gamma_A(t) = \frac{d}{dt}\ln E_A(t) \in [-32\eta, -2\eta]$, the measured instantaneous logarithmic derivative satisfies*
   $$\gamma_{\mathrm{tot}}(t) - \gamma_H(t) = \frac{r(t)}{1+r(t)}\!\left[\gamma_A(t) - \gamma_H(t)\right].$$
   *Hence the bias is strictly **negative** when $\gamma_H > \gamma_A$ and strictly **positive** (flattening decay upward toward $-2\eta$ as $r(t)$ grows exponentially) when $\gamma_H < \gamma_A$.*

*Proof.* (1) Since $\hat{\mathbf{B}}_A(-\mathbf{k}) = -\hat{\mathbf{B}}_A^*(\mathbf{k})$, each pair satisfies $\hat{\mathbf{B}}_A(\mathbf{k}) e^{i\mathbf{k}\cdot\mathbf{x}} + \hat{\mathbf{B}}_A(-\mathbf{k}) e^{-i\mathbf{k}\cdot\mathbf{x}} = 2i\,\operatorname{Im}\!\left[\hat{\mathbf{B}}_A(\mathbf{k}) e^{i\mathbf{k}\cdot\mathbf{x}}\right]$, which is purely imaginary and discarded by the real-valued `c2r` inverse DFT. (2) For any real field $\mathbf{E}$, its `r2c` DFT satisfies $\hat{\mathbf{E}}(-\mathbf{k}) = \hat{\mathbf{E}}^*(\mathbf{k})$, and $i(-\mathbf{k})\times \hat{\mathbf{E}}(-\mathbf{k}) = (i\mathbf{k}\times\hat{\mathbf{E}}(\mathbf{k}))^*$, so $\mathbf{rhs}_B$ has zero projection onto $\hat{\mathbf{B}}_A$. Likewise, for anti-Hermitian $\hat{\mathbf{B}}_A$, $(-\mathbf{k})\cdot \hat{\mathbf{B}}_A(-\mathbf{k}) = \mathbf{k}\cdot\hat{\mathbf{B}}_A^*(\mathbf{k}) = -(-\mathbf{k}\cdot\hat{\mathbf{B}}_A^*(\mathbf{k}))$, preserving anti-Hermiticity under `project_solenoidal()`. Note that in IF-RK2, the exact exponential factor $e^{-\eta k^2 \Delta t}$ integrates $\partial_t \hat{\mathbf{B}}_A = -\eta k^2 \hat{\mathbf{B}}_A$ with zero truncation error. (3) $|\hat{\mathbf{B}}_H + \hat{\mathbf{B}}_A|^2 + |\hat{\mathbf{B}}_H^* - \hat{\mathbf{B}}_A^*|^2 = 2|\hat{\mathbf{B}}_H|^2 + 2|\hat{\mathbf{B}}_A|^2$. (4) Differentiate $\ln(E_H + E_A)$ directly. $\square$

**Dynamic FFTW3 verification** (`data/runs_smoke.json.gz`, 6 rows at $N=32^3$):
- Without fix (`fix_herm=False`): `max|c2r(b_A)|` $\le 2.78 \times 10^{-17}$ and relative error $|E_A(t) - E_A^{\mathrm{exact}}(t)|/E_A^{\mathrm{exact}}(t) \le 2.04 \times 10^{-13}$ over up to $\Delta t = 40$.
- In the dynamic FFTW3 test run `smoke_Pm1_s1001` ($\eta=0.05$, $t\in[1,5]$, `sample_every=20`; distinct from `results_smoke.json`'s `smoke_Pm1.0` which uses `sample_every=5` and reports $\gamma_E = -0.02997$): $E_A/E_B$ reaches $9.5\%$, shifting the OLS slope from true $g_H = -0.01338$ to $g_{\mathrm{tot}} = -0.02613$ (bias $-0.01275$, so $g_{\mathrm{tot}}$ is **$95.3\%$ more negative**, i.e., $g_{\mathrm{tot}} \approx 1.95\,g_H$, nearly doubling the decay rate).
- In `N32_e0.035_s3003` ($t\in[12,52]$): $\max E_A/E_B = 0.055$, bias $-0.00107$ ($4.4\%$).
- In `N32_e0.020_s2004` ($t\in[12,52]$): growing mode ($g_H = +0.02553$), $\max E_A/E_B = 0.007$, bias $-0.00009$.
- With Hermitian symmetrization (`fix_herm=True`): `max|c2r(b_A)| = 0`, $E_A \equiv 0$, and $g_{\mathrm{tot}} = g_H$ identically to all reported digits.

**Production-seed reconstruction** (`data/ghost_and_solver_audit.json.gz`, verified in `verify.py` with `flint.arb`): across the 16 production seeds (`2001–2004`, `3001–3004`, `4001–4008`), $E_A(0)/E_B(0) \in [0.03779, 0.14243]$ and the effective ghost decay rate over $[t_{\mathrm{fit},0}, t_{\mathrm{fit},1}]$ lies in $g_A \in [-0.08665, -0.02711]$. Because `solve.cpp` did not archive $E_B(t)$ time series or $E_H(t_{\mathrm{fit},0})$, the exact ratio $r(t_0) = E_A(t_0)/E_H(t_0)$ in the 16 production runs cannot be reconstructed post-hoc without re-running the $128^3$–$256^3$ simulations. In particular, in strongly decaying $\eta=0.020$ runs ($\gamma_E \approx -0.107$ to $-0.136$ while $g_A \approx -0.045$), $r(t)$ grows by $e^{(g_A - \gamma_E)\Delta t} \sim 7$–$37\times$ over the fit window (`7.03x` for `N192_eta0.020_Pm0.125`, `8.78x` for `N256_eta0.020_Pm0.0625`, `37.23x` for `N128_eta0.020_Pm0.125`), so positive bias toward $-2\eta$ cannot be ruled out unless $E_H(t_0) \gg E_A(t_0)$.

### 1.3 Additional Defects D2–D5 and Complete 16-Run Audit

- **D2 (Kolmogorov resolution deficit):** Six of 16 production runs fall below the standard DNS resolution threshold $k_{\max}\eta_K \ge 1.5$: `N128_eta0.020_Pm0.125` ($0.680$), `N256_eta0.020_Pm0.0625` ($0.777$), `N192_eta0.035_Pm0.0625` ($0.908$), `N128_eta0.035_Pm0.125` ($1.018$), `N192_eta0.020_Pm0.125` ($1.028$), and `N128_eta0.020_Pm0.250` ($1.133$). Note that for $\mathrm{Pm} \le 1$, $\eta_\eta = \eta_K \mathrm{Pm}^{-3/4} \ge \eta_K$, so resolving $\eta_K$ guarantees resolving the resistive scale.
- **D3 (Subcritical $\mathrm{Rm}$ under universal conventions):** Using the box wavenumber $k_0 = 1$ (Iskakov et al. 2007 [2]; Schekochihin et al. 2007 [1]), forcing wavenumber $k_{f,\mathrm{eff}}$ (Warnecke et al. 2023 [3]), and universal Taylor-scale definitions from Kopyev et al. 2025 [5] Eqs. (11)–(12) ($u' = U_{\mathrm{rms}}/\sqrt{3}$, $\mathrm{Re}_\lambda = \sqrt{15}\,u'^2/\sqrt{\varepsilon_{\mathrm{visc}}\nu}$, $\mathrm{Re}_{\mathrm{Sch}} = \mathrm{Re}_\lambda^2/30$, $\mathrm{Rm}_{\mathrm{Sch}} = \mathrm{Pm}\,\mathrm{Re}_{\mathrm{Sch}}$):
  $$\mathrm{Rm}_{\mathrm{Isk}} = \frac{U_{\mathrm{rms}}}{\eta} \in [37.97,\, 124.48], \quad \mathrm{Rm}_W = \frac{U_{\mathrm{rms}}}{\eta k_{f,\mathrm{eff}}} \in [24.88,\, 81.58], \quad \mathrm{Rm}_{\mathrm{Sch}} \in [18.39,\, 88.56], \quad \mathrm{Re}_\lambda \in [23.49,\, 173.70].$$
  In [1, 2], $\mathrm{Rm}_c^{\mathrm{Isk}} \approx 60$ at $\mathrm{Pm} \ge 1$, rising to $\mathrm{Rm}_c^{(\max)} \sim 350$ near $\mathrm{Re} \sim 3000$ and $\mathrm{Rm}_c^{(\infty)} \lesssim 200$ at $\mathrm{Pm} \ll 1$. Thus the $\eta=0.035$ sequence ($\mathrm{Rm}_{\mathrm{Isk}} \approx 38$–$43$) is subcritical at all $\mathrm{Pm}$; $\eta=0.020$ ($\mathrm{Rm}_{\mathrm{Isk}} \approx 70$–$80$) is marginal at $\mathrm{Pm}=1$ and subcritical for $\mathrm{Pm} \le 0.5$; and $\eta=0.012$ ($\mathrm{Rm}_{\mathrm{Isk}} \approx 124$) is supercritical at $\mathrm{Pm}=1$ ($+0.2036 \pm 0.0851$) but still decaying at $\mathrm{Pm}=0.25$ ($-0.0796 \pm 0.0235$), consistent with Table 4 of [5] (Schekochihin et al. 2007 run A3: $\mathrm{Re}_\lambda=111, \mathrm{Pm}=0.25, \mathrm{Rm}_{\mathrm{Sch}}=110$, decaying; run B2: $\mathrm{Re}_\lambda=110, \mathrm{Pm}=0.5, \mathrm{Rm}_{\mathrm{Sch}}=220$, growing).
- **D4 (Short integration and block-SE autocorrelation):** Spin-up spans $n_{\mathrm{spin}} \in [3.57, 4.41]$ eddy turnover times $L_f/U_{\mathrm{rms}}$, and fit windows span only $n_{\mathrm{turn}} \in [11.36, 14.67]$, so each of the 5 blocks is only $2.2$–$2.9$ eddy turnovers — comparable to the large-eddy correlation time, causing potential underestimation of `gamma_E_stderr`.
- **D5 (Splitting, Heun imaginary-axis stability, and documentation):** Additive white forcing uses first-order Lie–Trotter splitting after IF-RK2 (exact Itô quadratic variation, weak order 1). For pure advection ($y = k u \Delta t$, $a = \nu k^2 \Delta t$), IF-RK2 has $|R(iy, a)| = e^{-a}\sqrt{1 + y^4/4}$, relying on $a$ and nonlinear transfer for stability; measured energy balance $\varepsilon_{\mathrm{visc}}/\varepsilon_{\mathrm{inj}} \in [0.978, 1.041]$ and $\varepsilon_{\mathrm{inj}}/\varepsilon_f \in [0.929, 1.124]$ confirm no numerical blowup or systematic energy drift. The initial batch README listed stale estimates (`Rm ~ 205, 118` vs actual `290–304, 156–178`) and an unfinished 9th `N=192` run superseded by the extended batch.

**Algebraic replay and resolution pairs:** Every stored field in all 16 production runs replays from exact rational definitions to relative error $\le 6.79 \times 10^{-8}$. Four matched $(N=128^3, N=192^3)$ pairs at $\eta=0.020$ (distinct seeds) give shifts $\Delta(\gamma_E L_f / U)$: $\mathrm{Pm}=1.0$: $-0.0237$ ($z=-0.22$), $\mathrm{Pm}=0.5$: $-0.0278$ ($z=-0.25$), $\mathrm{Pm}=0.25$: $+0.0132$ ($z=+0.12$), and $\mathrm{Pm}=0.125$: $+0.0836$ ($z=+1.30$, where $k_{\max}\eta_K$ increases from $0.680$ to $1.028$).

---

## 2. Theorem 2 — Exact Periodic Energy-Budget, Anti-Dynamo, and $\mathrm{Pm}^{-2}$ Dissipation Bounds

Let $\mathbf{u}, \mathbf{B}$ be smooth, divergence-free, zero-mean vector fields on $\mathbb{T}_L^3 = [0, L)^3$ with probability measure $d\mu = d\mathbf{x}/L^3$, fundamental wavenumber $k_1 = 2\pi/L$ (here $L = 2\pi, k_1 = 1$), magnetic energy $E_B = \frac{1}{2}\langle|\mathbf{B}|^2\rangle$, current $\mathbf{J} = \nabla\times\mathbf{B}$, and instantaneous growth rate $\gamma_E = E_B^{-1} dE_B/dt$. Note $\langle|\mathbf{J}|^2\rangle = \langle|\nabla\mathbf{B}|^2\rangle \ge k_1^2\langle|\mathbf{B}|^2\rangle$ and $\varepsilon_{\mathrm{visc}} = \nu\langle|\boldsymbol{\omega}|^2\rangle = \nu\langle|\nabla\mathbf{u}|^2\rangle$.

**Theorem 2 (Exact Periodic Energy-Budget Bounds).**
1. *(Childress–Backus $L^\infty$ velocity bound [14, 15])*
   $$\gamma_E \le \begin{cases} 0, & \|\mathbf{u}\|_\infty \le \eta k_1, \\ 2k_1(\|\mathbf{u}\|_\infty - \eta k_1), & \eta k_1 < \|\mathbf{u}\|_\infty < 2\eta k_1, \\ \dfrac{\|\mathbf{u}\|_\infty^2}{2\eta}, & \|\mathbf{u}\|_\infty \ge 2\eta k_1. \end{cases}$$
   In particular, $\|\mathbf{u}\|_\infty / (\eta k_1) > 1$ is strictly necessary for kinematic dynamo action. (Similarly, the strain-rate form gives $\gamma_E \le 2\|S\|_\infty - 2\eta k_1^2$, where $\|S\|_\infty$ denotes the supremum over $\mathbb{T}_L^3$ of the operator/spectral norm — maximum magnitude eigenvalue — of the symmetric strain-rate tensor $S_{ij} = \frac{1}{2}(\partial_i u_j + \partial_j u_i)$.)
2. *(Exact periodic $H^1$ anti-dynamo threshold via Epstein zeta $Z_3(4)$)* On $\mathbb{T}_{2\pi}^3$ ($k_1=1$), let $Z_3(4) = \sum_{\mathbf{k}\in\mathbb{Z}^3\setminus\{0\}} |\mathbf{k}|^{-4}$. Then
   $$\|\nabla\mathbf{u}\|_{L^2(\mu)} \le \frac{\eta k_1^2}{Z_3(4)^{1/2}} \implies \gamma_E \le 0.$$
   Certified by direct octahedral lattice summation over $1 \le |\mathbf{k}|^2 \le 100^2$ plus rigorous cube-inclusion integral tails:
   $$Z_3(4) \in [16.5269,\, 16.5379], \qquad Z_3(4)^{-1/2} \in [0.24590,\, 0.24599].$$
3. *(Self-contained periodic 3D Gagliardo–Nirenberg dissipation bound)* For every zero-mean $f \in H^1(\mathbb{T}_{2\pi}^3)$ and any $c_0 > \sqrt{3}$,
   $$\|f\|_{L^4(\mu)}^2 \le C_L(c_0)\,\|f\|_{L^2(\mu)}^{1/2}\,\|\nabla f\|_{L^2(\mu)}^{3/2},$$
   with
   $$C_L(c_0) = \left[\left(\frac{4\pi}{3}\!\left(1+\frac{\sqrt{3}}{2c_0}\right)^3 c_0^3\right)^{1/3} + \left(\left(1+\frac{\sqrt{3}}{2c_0}\right)^4 \frac{4\pi}{c_0 - \sqrt{3}/2}\right)^{1/3}\right]^{3/2}.$$
   Evaluating on a $0.01$ grid in $c_0 > \sqrt{3}$ attains its minimum at $c_0 = 2.08$, giving $C_L \in [23.547923,\, 23.547924]$ ($C_L \le 23.547924$) and prefactor $\frac{27}{128} C_L^4 \in [64858.1109,\, 64858.1110]$. For any $\mathbf{u}$ satisfying $\frac{3}{4} C_L \|\nabla\mathbf{u}\|_{L^2(\mu)} \ge \eta$ (equivalently $\frac{3}{4} C_L \sqrt{\varepsilon_{\mathrm{visc}}/\nu} \ge \eta$),
   $$\gamma_E \le \frac{27}{128} C_L^4 \frac{\varepsilon_{\mathrm{visc}}^2}{\nu^2 \eta^3} = \frac{27}{128} C_L^4 \frac{\varepsilon_{\mathrm{visc}}^2}{\mathrm{Pm}^2 \eta^5}.$$

*Proof.*
(1) Faraday's law $\partial_t\mathbf{B} = \nabla\times(\mathbf{u}\times\mathbf{B}) - \eta\nabla\times\mathbf{J}$ integrated against $\mathbf{B}$ gives $\frac{dE_B}{dt} = \langle (\mathbf{u}\times\mathbf{B})\cdot\mathbf{J}\rangle - \eta\langle|\mathbf{J}|^2\rangle \le \|\mathbf{u}\|_\infty \|\mathbf{B}\|_2 \|\mathbf{J}\|_2 - \eta\|\mathbf{J}\|_2^2$. Dividing by $E_B = \frac{1}{2}\|\mathbf{B}\|_2^2$ and setting $x = \|\mathbf{J}\|_2 / \|\mathbf{B}\|_2 \ge k_1$ yields $\gamma_E \le 2(\|\mathbf{u}\|_\infty x - \eta x^2)$. Maximizing this concave quadratic on $[k_1, \infty)$ gives the piecewise formula.

(2) By Frobenius Cauchy–Schwarz, $\frac{dE_B}{dt} = \langle B_i B_j \partial_j u_i\rangle - \eta\|\nabla\mathbf{B}\|_2^2 \le \|\nabla\mathbf{u}\|_2 \|\mathbf{B}\|_4^2 - \eta\|\nabla\mathbf{B}\|_2^2$. By Minkowski's inequality, $\|\mathbf{B}\|_4^2 = \||\mathbf{B}|^2\|_2 \le \sum_{i=1}^3 \|B_i\|_4^2$. With probability measure $\mu = d\mathbf{x}/(2\pi)^3$, Riesz–Thorin interpolation between $\|f\|_\infty \le \|\hat{f}\|_{\ell^1}$ and $\|f\|_2 = \|\hat{f}\|_{\ell^2}$ yields the Hausdorff–Young inequality $\|f\|_4 \le \|\hat{f}\|_{\ell^{4/3}}$ with constant $1$. By Hölder's inequality with exponents $(3/2, 3)$,
$$\|\hat{f}\|_{\ell^{4/3}}^{4/3} = \sum_{\mathbf{k}\neq 0} (|\mathbf{k}||\hat{f}_{\mathbf{k}}|)^{4/3}|\mathbf{k}|^{-4/3} \le \|\nabla f\|_2^{4/3} Z_3(4)^{1/3},$$
so $\|B_i\|_4^2 \le Z_3(4)^{1/2}\|\nabla B_i\|_2^2$, summing to $\|\mathbf{B}\|_4^2 \le Z_3(4)^{1/2}\|\nabla\mathbf{B}\|_2^2$. For the certified tail of $Z_3(4)$ over $|\mathbf{k}| > R$, every $\mathbf{x}$ in the unit cube $Q_{\mathbf{k}} = \mathbf{k} + [-1/2, 1/2]^3$ satisfies $|\mathbf{k}| - \frac{\sqrt{3}}{2} \le |\mathbf{x}| \le |\mathbf{k}| + \frac{\sqrt{3}}{2}$, hence $(1 - \frac{\sqrt{3}}{2R})|\mathbf{k}| \le |\mathbf{x}| \le (1 + \frac{\sqrt{3}}{2R})|\mathbf{k}|$ and the disjoint cubes satisfy $\{|\mathbf{x}| > R + \frac{\sqrt{3}}{2}\} \subset \bigcup_{|\mathbf{k}|>R} Q_{\mathbf{k}} \subset \{|\mathbf{x}| > R - \frac{\sqrt{3}}{2}\}$. Integrating $|\mathbf{x}|^{-4}$ in spherical coordinates gives
$$\left(1 - \frac{\sqrt{3}}{2R}\right)^4 \frac{4\pi}{R + \sqrt{3}/2} \le \sum_{|\mathbf{k}|>R} |\mathbf{k}|^{-4} \le \left(1 + \frac{\sqrt{3}}{2R}\right)^4 \frac{4\pi}{R - \sqrt{3}/2}.$$

(3) Set $K = c_0 \|\nabla f\|_2 / \|f\|_2$. Because $\|\nabla f\|_2 \ge \|f\|_2$ on $\mathbb{T}_{2\pi}^3$, $K \ge c_0 > \sqrt{3}$. Split $\|\hat{f}\|_{\ell^{4/3}}^{4/3}$ at $|\mathbf{k}| \le K$ and $|\mathbf{k}| > K$, applying Hölder with $(3/2, 3)$ on each piece:
$$\|\hat{f}\|_{\ell^{4/3}}^{4/3} \le \|f\|_2^{4/3} N(K)^{1/3} + \|\nabla f\|_2^{4/3}\!\left(\sum_{|\mathbf{k}|>K}|\mathbf{k}|^{-4}\right)^{1/3}.$$
Disjoint cube inclusion gives $N(K) = \#\{1 \le |\mathbf{k}| \le K\} \le \frac{4\pi}{3}(K + \frac{\sqrt{3}}{2})^3$, and part (2) bounds the tail by $(1 + \frac{\sqrt{3}}{2K})^4 \frac{4\pi}{K - \sqrt{3}/2}$. Using $K \ge c_0$ gives $C_L(c_0)$. Discrete Hölder with $(4, 4/3)$ gives $\sum_{i=1}^3 \|B_i\|_2^{1/2}\|\nabla B_i\|_2^{3/2} \le \|\mathbf{B}\|_2^{1/2}\|\nabla\mathbf{B}\|_2^{3/2}$ with zero dimension loss. Setting $a = C_L \|\nabla\mathbf{u}\|_2 = C_L\sqrt{\varepsilon_{\mathrm{visc}}/\nu}$ and $x = \|\nabla\mathbf{B}\|_2/\|\mathbf{B}\|_2 \ge 1$, $\gamma_E \le 2(a x^{3/2} - \eta x^2)$, which attains its global maximum at $x_* = (3a/(4\eta))^2$ equal to $\frac{27}{128} a^4/\eta^3$. $\square$

**Physical significance:** Across the 6 representative audited runs (e.g., `N192_eta0.012_Pm1.000` to `N256_eta0.020_Pm0.0625`), $\|\nabla\mathbf{u}\|_2/\eta \in [183.8, 769.3] \gg 0.2459$, Childress–Backus floors ($\|\mathbf{u}\|_\infty \ge U_{\mathrm{rms}}$) lie in $[31.6, 93.0]$, and the rigorous $L^2$-dissipation ceiling spans $[1.483 \times 10^{12},\, 4.195 \times 10^{14}]$ (`N192_eta0.020_Pm1.000` to `N256_eta0.020_Pm0.0625`) — diverging explicitly as $\mathrm{Pm}^{-2}$ as $\mathrm{Pm}\to 0$ at fixed $\varepsilon, \eta$. Deterministic single-time energy inequalities therefore **cannot** establish finiteness of $\gamma_E L/U$ as $\mathrm{Pm}\to 0$; control requires the statistical cancellation of the white-in-time velocity correlator (Theorem 3) or genuine regularity/turbulence cancellation beyond $H^1$.

---

## 3. Theorem 3 — Certified Kraichnan–Kazantsev Dynamo Analysis at $\mathrm{Pm} = 0$ and $\mathrm{Pm} \to 0$

In the Gaussian, homogeneous, isotropic, nonhelical, incompressible, $\delta$-correlated-in-time Kazantsev–Kraichnan model [4, 5, 8, 9, 10], the longitudinal magnetic two-point correlator $G(\rho, t) = \langle B_\parallel(\mathbf{r}+\boldsymbol{\rho}, t) B_\parallel(\mathbf{r}, t)\rangle$ satisfies (Eq. (7) of Kopyev et al. 2025 [5]; Eq. (6) of Boldyrev & Cattaneo 2004 [9]):
$$\partial_t G = 2S(\rho)\!\left(G'' + \frac{4}{\rho}G'\right) + 2S'G' + 2\!\left(S'' + \frac{4}{\rho}S'\right)G, \qquad S(\rho) = \eta + \tfrac{1}{2}b(\rho).$$
Seeking $G(\rho,t) = e^{\gamma_E t} \psi(\rho) / (\rho^2 \sqrt{S(\rho)})$ transforms this identically (verified algebraically) to the Schrödinger eigenvalue problem (Eqs. (8)–(10) of [5]; Eq. (7) of [9]):
$$\psi'' = \left[\frac{\gamma_E}{2S(\rho)} + U(\rho)\right]\psi, \qquad U(\rho) = -\frac{1}{\rho^2}\!\left(\frac{3\sigma(\sigma+4)+1}{4} + \frac{\rho\sigma'}{2}\right), \qquad \sigma(\rho) = \frac{d\ln S}{d\ln\rho} - 1.$$
Note that $E_B(t) \propto G(0,t) \propto e^{\gamma_E t}$, so $\gamma_E$ matches the PC-008981 magnetic-energy convention. Across any radius $\rho_*$ where $S$ is continuous and $S'$ has a finite jump, integrating $\psi''$ across $\rho_*$ yields the exact distributional jump condition $[\psi'/\psi]_{\rho_*} = -[\sigma]_{\rho_*}/(2\rho_*)$, equivalently continuity of $(SG)' = S G' + S' G$ (i.e., $[\rho G'/G + \rho S'/S]_{\rho_*} = 0$).

Write $b(\infty) = b_\infty$, diffusion scale $r_d$ via $b(r_d) = 2\eta$, dimensionless radius $x = \rho/r_d$, roughness exponent $\beta = 1 + s$ (Kolmogorov $s = 1/3$, high-$\mathrm{Re}$ intermittent $s = 0.39$ [5], smooth Batchelor $s = 1$), and scale-separation parameter $X = \Lambda/r_d = (b_\infty/(2\eta))^{1/(1+s)}$. Following [5] Eqs. (11)–(12), (21)–(25), $\mathrm{Rm}^{\mathrm{Sch}} = \frac{C_0}{4} X^{1+s}$ with Sawford–Yeung Kolmogorov constant $C_0 = 6.9 \pm 0.2$.

**Theorem 3 (Certified Kazantsev Eigenvalues).** *All enclosures below are strictly outward-rounded from 120-digit FLINT `arb` arithmetic; ODE integrations use an adaptive validated Lohner fundamental-matrix Taylor integrator (order 18, exact `arb_mat` accumulation) with exact Picard–Volterra origin bounds.*

1. *(Exact Kneser roughness criticality)* In the inertial range $r_d \ll \rho \ll \Lambda$, $\sigma \equiv s$ and $U(\rho) = -c(s)/\rho^2$ with $c(s) = \frac{3s(s+4)+1}{4}$. The Kneser/Hardy threshold $c(s) > 1/4$ holds iff $s > 0$ ($\beta > 1$), with exact values $c(0) = 1/4$, $c(1/3) = 4/3$ ($c(1/3)-1/4 = 13/12$), $c(0.39) \in [1.534074, 1.534076]$, and $c(1) = 4$.

2. *(Exact closed-form ${}_2F_1$ solution for the `Sharp` model)* For $b_{\mathrm{Sharp}}(\rho) = b_\infty \min(1, (\rho/\Lambda)^\beta)$ at $\gamma_E = 0$, the exact origin-regular inner solution on $0 \le x \le X$ is
   $$G(x) = {}_2F_1\!\left(a, b;\, c;\, -x^\beta\right), \qquad c = 1 + \frac{3}{\beta}, \qquad a, b = \frac{c \pm \sqrt{c^2 - 4c}}{2},$$
   matched at $x = X$ to the decaying outer mode $G(\rho) \propto \rho^{-3}$ via $XG'/G|_{X^-} + 3 + \beta X^\beta/(1+X^\beta) = 0$ (exact $\delta$-jump condition). Strict positivity $G(x) > 0$ on all of $[0, X_c]$ is certified (zero interior nodes, proving $X_c$ is the ground state):

   | $s$ | $X_c$ (exact $\delta$-jump) | $X_c$ (no $\delta$-jump) | $\mathrm{Rm}_c^{\mathrm{Sch}}$ ($C_0=6.9\pm 0.2$) | [5] Table 3 / text |
   |---|---|---|---|---|
   | $1/3$ | $[20.471674151950,\, 20.471674151951]$ | $[17.5641280969,\, 17.5641280970]$ | $[93.80,\, 99.41]$ | $20.5$; $95\pm 5$ |
   | $0.39$ | $[14.636255192109,\, 14.636255192110]$ | $[12.5818467907,\, 12.5818467908]$ | $[69.81,\, 73.99]$ | $14.5$ (Tab. 3) / $14.6$ (text); $70\pm 5$ |
   | $0.5$ | $[9.006103842455,\, 9.006103842456]$ | $[7.7694192473,\, 7.7694192474]$ | $[45.27,\, 47.98]$ | — |
   | $1.0$ | $[3.123264386078,\, 3.123264386079]$ | $[2.7306240249,\, 2.7306240250]$ | $[16.33,\, 17.32]$ | — |

   Omitting the $\delta$-function shifts $\mathrm{Rm}_c$ by $(X_{\mathrm{jump}}/X_{\mathrm{nojump}})^{4/3} \in [1.2265, 1.2266]$ ($+22.7\%$) at $s=1/3$, confirming the $\sim 20\%$ estimate in [5].

3. *(Boldyrev–Cattaneo Dirichlet zeros)* The first positive zero $R_D(\beta)$ of $G(x) = {}_2F_1(a,b;c;-x^\beta) = 0$ (boundary condition $H_L(\ell) = 0$ in [9]) is certified as:
   $$R_D(2.0) \in [4.4643843700,\, 4.4643843701], \quad R_D(4/3) \in [31.5899112737,\, 31.5899112738], \quad R_D(1.3) \in [40.2766130613,\, 40.2766130614].$$
   (Note: these exact zeros of the stated Eq. (6) ODE in [9] exceed the approximate numerical values $3.8$ at $\beta=2.0$ and $29$ at $\beta=1.3$ quoted in [9].)

4. *(Certified `Smooth`-model thresholds)* For $b_{\mathrm{Smooth}}(\rho) = b_\infty (\rho/\Lambda)^\beta (1 + (\rho/\Lambda)^2)^{-\beta/2}$ ([5] Eq. (28)), integrating from $x_0 = 10^{-4}$ to $x_{\mathrm{end}} = 30 X$ and imposing the exact Riccati backward-invariance tail barrier $|xG'/G + 3| \le 10^{-2}$ for $x \ge 30 X$ (since $w = (x/X)^2 \ge 900$ implies $0 < \varepsilon_A \le \beta/w$ and $|\varepsilon_B| \le (\beta(\beta+3)+2\beta)/w$), with strict positivity $G(x) > 0$ certified on $[0, 30 X_{\mathrm{lo}}]$ at the lower bracket $X_{\mathrm{lo}} < X_c$ (zero interior nodes, proving ground state), certifies:
   - $s = 1/3$: $X_c \in [43.203,\, 43.215]$, $\mathrm{Rm}_c^{\mathrm{Sch}} \in [253.92,\, 269.18]$ (matches [5] Table 3: $43.2$, $260\pm 10$).
   - $s = 0.39$: $X_c \in [30.192,\, 30.201]$, $\mathrm{Rm}_c^{\mathrm{Sch}} \in [191.01,\, 202.50]$ (matches [5] Table 3: $30.2$, $200\pm 10$).

5. *(Strictly positive finite $\mathrm{Pm}=0$ growth rates and scaling)* For the `Sharp` model at $s=1/3$ and $\mathrm{Pm}=0$, matching to the exact decaying outer solution $\psi_{\mathrm{out}}(\rho) = (1 + (q\rho)^{-1})e^{-q\rho}$ with $q\Lambda = \sqrt{\hat{g}/(1+X^{-\beta})}$ where $\hat{g} = \gamma_E \Lambda^2 / b_\infty$ certifies strictly positive, finite growth rates:
   - $X = 1.5\,X_c$: $\hat{g} \in [0.45756,\, 0.45760] > 0$,
   - $X = 2.0\,X_c$: $\hat{g} \in [0.79453,\, 0.79460] > 0$,
   - $X = 3.0\,X_c$: $\hat{g} \in [1.29714,\, 1.29727] > 0$.
   The near-threshold secant slope at $X = 1.005\,X_c$ is $\hat{g} / \ln(\mathrm{Rm}/\mathrm{Rm}_c) \in [0.7949,\, 0.7956]$ (in $b_\infty/\Lambda^2$ units), matching the logarithmic onset law $\gamma_E \propto \ln(\mathrm{Rm}/\mathrm{Rm}_c)$ of [3, 5, 8]. At asymptotically high $\mathrm{Rm}$ ($X \to \infty$), solving $S(x) = 1 + x^{4/3}$ on $(0,\infty)$ via certified sign-change (lower bound) and Riccati positive-turning-point divergence (upper bound, with $y_0 > 0$ verified on every step) gives the universal resistive-scale eigenvalue
   $$g_*(4/3) = \frac{\gamma_E r_d^2}{\eta} \in [0.19262,\, 0.19272], \qquad \frac{\gamma_E r_d^2}{2\eta} \in [0.09631,\, 0.09636],$$
   confirming $\gamma_E \propto (b_\infty/\Lambda^2)\mathrm{Rm}^{1/2}$ at asymptotically high $\mathrm{Rm}$ in the white-in-time Kazantsev model (cf. [1, 2, 8, 9]).

6. *(Two-scale Batchelor–Kolmogorov $\mathrm{Pm}\to 0$ convergence)* Replacing $b(\rho)$ by the smooth scaling $b_\infty (r_\nu/\Lambda)^{4/3}(\rho/r_\nu)^2$ for $\rho < r_\nu$ with $r_\nu/r_d = \mathrm{Pm}^{3/4}$ (exact jump at $x_\nu = \mathrm{Pm}^{3/4}$) yields certified thresholds at $s=1/3$:
   - $\mathrm{Pm}=1.0$: $X_c \in [20.151283,\, 20.151289]$ ($X_c/X_c(0) \in [0.984349,\, 0.984350]$),
   - $\mathrm{Pm}=0.25$: $X_c \in [20.469047,\, 20.469052]$ ($X_c/X_c(0) \in [0.999871,\, 0.999872]$),
   - $\mathrm{Pm}=0.0625$: $X_c \in [20.471660,\, 20.471665]$ ($X_c/X_c(0) \in [0.999999,\, 1.000000]$),
   - $\mathrm{Pm}=0.01$: $X_c \in [20.471672,\, 20.471676]$ ($|X_c - X_c(0)| < 10^{-5}$),
   - $\mathrm{Pm}=10^{-4}$: $X_c \in [20.471672,\, 20.471676]$ ($|X_c - X_c(0)| < 10^{-5}$).
   Without the hydrodynamic bottleneck prefactor ($a_{\mathrm{bot}} \approx 13.1$ in [5] Eq. (19), which extends viscous smoothing out to $\sim 13\,r_\nu$), $X_c(\mathrm{Pm})$ shifts by only $1.57\%$ between $\mathrm{Pm}=1$ and $\mathrm{Pm}=0$; real Navier–Stokes turbulence exhibits the much larger factor-of-$3$–$6$ rise and bottleneck bump in $\mathrm{Rm}_c(\mathrm{Pm})$ documented in [1, 2, 3, 5].

---

## 4. Verification Summary and Honest Limitations

`sh verify.sh` (running `verify.py` in pure Python + FLINT `arb`, 120 dps) verifies:
- `DATA_INTEGRITY`: exact `gz` and `raw` SHA-256 digests, `mtime=0`, privacy scan, schema, and exact algebraic replay of all 16 production runs ($\max\text{rel err} \le 6.79 \times 10^{-8}$).
- `THM1_SOLVER_AND_GHOST_AUDIT`: exact $k_{f,\mathrm{eff}}$, $L_{\mathrm{force}}$, 18-seed Defect D1 decomposition, 6 dynamic FFTW3 verification rows, universal conversions, resolution checks, and 4 matched pairs.
- `THM2_ENERGY_AND_DISSIPATION_BOUNDS`: certified $Z_3(4)$, $H^1$ anti-dynamo threshold, explicit periodic 3D Gagliardo–Nirenberg constant $C_L$, Childress–Backus floors, and $\mathrm{Pm}^{-2}$ dissipation ceilings.
- `THM3_KAZANTSEV_PM0_CERTIFIED`: exact Kneser constants, 4 `Sharp` thresholds with zero-node proofs, 3 Boldyrev–Cattaneo zeros, 2 `Smooth` validated-ODE + Riccati-tail thresholds, 3 strictly positive $\mathrm{Pm}=0$ growth rates, near-threshold slope, universal $g_*(4/3)$, and 5 finite-$\mathrm{Pm}$ two-scale thresholds.
- `TAMPER_TESTS`: **8/8** adversarial perturbations rejected (bad SHA-256, perturbed `gamma_E_norm`, corrupted `e_A_0`, corrupted `kf_eff`, shifted `Sharp X_c`, shifted `Smooth X_c`, shifted `Z_3(4)`, privacy string leak).

**Honest limitations (why PC-008981 remains open / `partial_result`):**
1. No archived DNS run satisfies $\mathrm{Rm}_{\mathrm{Sch}} \gg \mathrm{Rm}_c$ at $\mathrm{Pm} \ll 10^{-2}$; 13/16 runs decay and only 1/16 exceeds $+2\sigma$.
2. Defect D1 contaminates `compute_energy(b_k)` on $k_z=0$, and because $E_B(t)$ time series were not archived, the exact bias on the 16 production runs cannot be removed post-hoc.
3. Six of 16 production runs fail $k_{\max}\eta_K \ge 1.5$, and fit windows span only $11.36$–$14.67$ eddy turnovers (short 5-block SEs).
4. Theorem 3 assumes the $\delta$-correlated-in-time, Gaussian Kazantsev closure (quasi-Lagrangian velocity statistics, no non-Gaussianity or finite correlation time $\tau_c$), and Theorem 2's deterministic energy bounds diverge as $\mathrm{Pm}^{-2}$.
5. The EDQNM closure plateau at $\mathrm{Rm} \sim 10^6$ reported in Irshad, Subramanian & Bhat (2026) [6] is a closure prediction, not a Navier–Stokes DNS or theorem.

---

## 5. Verified Primary Literature (with Audited Minor Typos)

1. A. A. Schekochihin, A. B. Iskakov, S. C. Cowley, J. C. McWilliams, M. R. E. Proctor, and T. A. Yousef, *New J. Phys.* **9**, 300 (2007), DOI: `10.1088/1367-2630/9/8/300`, `arXiv:0704.2002` (Tables 1–2, Sec. 2.1–2.2, Eqs. (3)–(4)).
2. A. B. Iskakov, A. A. Schekochihin, S. C. Cowley, J. C. McWilliams, and M. R. E. Proctor, *Phys. Rev. Lett.* **98**, 208501 (2007), DOI: `10.1103/PhysRevLett.98.208501`, `arXiv:astro-ph/0702291` (Eqs. (1)–(2), Figs. 1–2).
3. J. Warnecke, M. J. Korpi-Lagg, F. A. Gent, and M. Rheinhardt, *Nat. Astron.* **7**, 662–668 (2023), DOI: `10.1038/s41550-023-01975-1`, `arXiv:2306.03991` (Results, Figs. 2–5, Online Methods). *(Minor note: abstract gives `0.0031`, Results intro mentions tested `0.0025`, and growth-rate section reports nearly marginal positive growth at `Pm = 0.003125`.)*
4. M. Rempel, T. Bhatia, L. Bellot Rubio, and M. J. Korpi-Lagg, *Space Sci. Rev.* **219**, 36 (2023), DOI: `10.1007/s11214-023-00981-z`, `arXiv:2305.02787` (Sec. 4.1.1).
5. A. V. Kopyev, A. S. Il'yn, V. A. Sirota, and K. P. Zybin, *arXiv:2512.22061* (2025; Eqs. (7)–(28), Tables 1–5). *(Verified minor typos: Eq. `v2-sharp` writes `2u'` instead of `2u'^2`; Table 3 reports `X_c = 14.5` for `Sharp s=0.39` while text gives `14.6`, and exact value is `14.6363`; Discussion line 619 writes `decreases` where Sec. 4.2 states `increases` for $\zeta_1(\mathrm{Re})$.)*
6. M. Irshad, K. Subramanian, and P. Bhat, *arXiv:2607.02743* (2026; Sec. V.1–V.2, Figs. 12–13; reports closure-model asymptotic plateau at $\mathrm{Rm} \sim 10^6$ with intermediate $\gamma \propto \mathrm{Rm}^{0.4}$ scaling).
7. W.-J. Jiang, L. Ni, C.-L. Jin, Z. Xu, and M. Zhang, *Res. Astron. Astrophys.* **27**, 012001 (2027), DOI: `10.1088/1674-4527/ae8426`, `arXiv:2607.02009` (Sec. 3.1–3.3). *(Minor note: Sec. 3.3 quotes `Pm = 0.0025` as minimum achieved SSD, whereas [3] reports nearly marginal positive growth at `0.003125`.)*
8. N. Kleeorin and I. Rogachevskii, *Phys. Scr.* **86**, 018404 (2012), DOI: `10.1088/0031-8949/86/01/018404`, `arXiv:1112.3926` (Eqs. `B1`, `B37`, `B38`, `B3`, `C2`, `B40`, `C4`). *(Verified minor typos: Ref. [ISC07] prints PRL page `208510` instead of `208501`; Eq. `B40` writes `(\sqrt{\lambda}+r^{-1})e^{-\lambda r}` instead of `(q+r^{-1})e^{-qr}` with $q = \sqrt{3\lambda/2}$.)*
9. S. Boldyrev and F. Cattaneo, *Phys. Rev. Lett.* **92**, 144501 (2004), DOI: `10.1103/PhysRevLett.92.144501`, `arXiv:astro-ph/0310780` (Eqs. (1)–(9), Fig. 2). *(Note: exact Dirichlet zeros of Eq. (6) give $4.4644$ at $\beta=2.0$ and $40.2766$ at $\beta=1.3$, vs. approximate $3.8$ and $29$ stated in text.)*
10. D. Vincenzi, *J. Stat. Phys.* **106**, 1073–1091 (2002), DOI: `10.1023/A:1014089820881`.
11. I. Rogachevskii and N. Kleeorin, *Phys. Rev. E* **56**, 417–426 (1997), DOI: `10.1103/PhysRevE.56.417`.
12. A. A. Schekochihin, S. C. Cowley, S. F. Taylor, J. L. Maron, and J. C. McWilliams, *Astrophys. J.* **612**, 276–307 (2004), DOI: `10.1086/422547`.
13. A. Brandenburg and K. Subramanian, *Phys. Rep.* **417**, 1–209 (2005), DOI: `10.1016/j.physrep.2005.06.005`.
14. G. Backus, *Ann. Phys.* **4**, 372–447 (1958), DOI: `10.1016/0003-4916(58)90054-X`.
15. S. Childress, *J. Math. Phys.* **11**, 3063–3076 (1970), DOI: `10.1063/1.1665095`.
16. R. M. Kulsrud and S. W. Anderson, *Astrophys. J.* **396**, 606 (1992), DOI: `10.1086/171743`.
17. A. P. Kazantsev, *Sov. Phys. JETP* **26**, 1031 (1968) (Russian original: *Zh. Eksp. Teor. Fiz.* **53**, 1806, 1967).
