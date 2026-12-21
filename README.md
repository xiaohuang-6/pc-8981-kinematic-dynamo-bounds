# PC-008981: Kinematic Dynamo Growth at Fixed High Rm as Pm → 0 (Partial Result)

## Status and Honest Scope

This package presents a **partial result** for **PC-008981** (*Kinematic dynamo growth at fixed high magnetic Reynolds number as viscosity vanishes*, `numerical_bound`). It does **not** determine the asymptotic limit of the dimensionless kinematic magnetic-energy growth rate $\gamma_E L / U$ (with $E_B(t) \propto e^{\gamma_E t}$) as $\mathrm{Pm} = \nu/\eta \to 0$ at fixed supercritical $\mathrm{Rm}$ for full 3D incompressible Navier–Stokes turbulence.

Instead, it provides three rigorously certified results and a complete primary-literature audit:

1. **Theorem 1 (Spectral Solver Audit & Anti-Hermitian Ghost-Mode Decoupling):** Line-by-line audit of both `solve.cpp` snapshots (initial $N=128^3$ sweep and extended $N=192^3, 256^3$ sweep, differing only in a CLI flag parser), exact forcing-mode verification ($k_{f,\mathrm{eff}} = (9+6\sqrt{2}+4\sqrt{3})/16$), proof and FFTW3 dynamic verification of **Defect D1** (missing Hermitian symmetrization of the initial magnetic seed on $k_z=0$, creating a decoupled ghost energy $E_A(0)/E_B(0) \in [0.03779, 0.14243]$ that decays purely resistively and biases $g_{\mathrm{tot}}$ in decaying/marginal runs — e.g., in the dynamic FFTW3 test run `smoke_Pm1_s1001` with `sample_every=20`, $g_{\mathrm{tot}} = -0.02613$ is $95.3\%$ more negative than $g_H = -0.01338$, nearly doubling the decay rate; distinct from `results_smoke.json`'s `smoke_Pm1.0` with `sample_every=5`), universal Reynolds-number conversion of all 16 production runs, resolution audit (6/16 fail $k_{\max}\eta_K \ge 1.5$), and matched $N=128^3 \to 192^3$ comparisons.
2. **Theorem 2 (Exact Energy-Budget, Anti-Dynamo, and $\mathrm{Pm}^{-2}$ Dissipation Bounds):** Certified 3D Epstein zeta constant $Z_3(4) \in [16.5269, 16.5379]$, periodic $H^1$ anti-dynamo threshold $\|\nabla\mathbf{u}\|_{L^2(\mu)}/(\eta k_1^2) \le Z_3(4)^{-1/2} \in [0.24590, 0.24599]$, Childress–Backus $L^\infty$ velocity bound, and a completely self-contained periodic 3D Gagliardo–Nirenberg dissipation bound $\gamma_E \le \frac{27}{128} C_L^4 \frac{\varepsilon_{\mathrm{visc}}^2}{\mathrm{Pm}^2 \eta^5}$ ($c_0 = 2.08$, $C_L \le 23.547924$, prefactor $\in [64858.1109, 64858.1110]$), proving explicitly why single-time energy-dissipation inequalities diverge as $\mathrm{Pm}\to 0$.
3. **Theorem 3 (Certified Kraichnan–Kazantsev Eigenvalues at $\mathrm{Pm}=0$ and Finite-$\mathrm{Pm}$ Convergence):** 120-digit FLINT `arb` certification of exact ${}_2F_1$ `Sharp`-model thresholds $X_c(s)$ with zero-node ground-state proofs ($X_c(1/3) \in [20.471674151950, 20.471674151951]$, $X_c(0.39) \in [14.636255192109, 14.636255192110]$), Boldyrev–Cattaneo Dirichlet zeros $R_D(\beta)$, validated Moore–Lohner–Taylor ODE + Riccati-tail certification of `Smooth`-model thresholds ($X_c(1/3) \in [43.203, 43.215]$, $X_c(0.39) \in [30.192, 30.201]$), strictly positive finite growth rates $\gamma_E(\mathrm{Pm}=0, X)\Lambda^2/b_\infty > 0$ at $X/X_c \in \{1.5, 2.0, 3.0\}$, near-threshold secant slope, universal high-$\mathrm{Rm}$ resistive-scale eigenvalue $g_*(4/3) \in [0.19262, 0.19272]$, and two-scale Batchelor–Kolmogorov convergence $X_c(\mathrm{Pm}) \to X_c(0)$ for $\mathrm{Pm} \in [10^{-4}, 1]$.

## Key Verification Finding

Converting the solver's `Rm_force = U_rms * L_force / eta` ($L_{\mathrm{force}} = 2\pi/k_{f,\mathrm{eff}} \approx 4.1178$) to standard literature conventions shows all 16 production DNS runs lie in:
- $\mathrm{Rm}_{\mathrm{Isk}} = U_{\mathrm{rms}}/(\eta k_0) \in [37.97, 124.48]$ (Iskakov et al. 2007; Schekochihin et al. 2007),
- $\mathrm{Rm}_W = U_{\mathrm{rms}}/(\eta k_{f,\mathrm{eff}}) \in [24.88, 81.58]$ (Warnecke et al. 2023),
- $\mathrm{Rm}_{\mathrm{Sch}} = \mathrm{Pm}\,\mathrm{Re}_\lambda^2/30 \in [18.39, 88.56]$ (Kopyev et al. 2025).

Consequently, **13 of 16 runs decay ($\gamma_E < 0$)**, only 3 are positive, and only 1 (`N192_eta0.012_Pm1.000`, $+0.2036 \pm 0.0851$) exceeds $+2\sigma$ — none lie in the supercritical low-$\mathrm{Pm}$ regime ($\mathrm{Rm}_{\mathrm{Sch}} \gtrsim 200$–$350$, $\mathrm{Pm} \ll 10^{-2}$) requested by PC-008981.

## Files

- `proof.md` — Complete mathematical proofs, solver audit, primary-literature verification (including verified minor typos), and honest limitations.
- `verify.py` — Self-contained pure-Python + FLINT `arb` (120 dps, exact `arf.man_exp()` outward rounding) certified verifier, including 8/8 built-in adversarial tamper tests.
- `verify.sh` — Reproducible verification entry point (`python3 verify.py`).
- `check_output.txt` — Exact captured output of `sh verify.sh`.
- `candidate.json` — Structured summary, certified bounds, SHA-256 digests, and verified references.
- `log.md` — Chronological research, audit, and verification log.
- `data/runs_production.json.gz` — All 16 production DNS records (`mtime=0`, SHA-256 pinned).
- `data/runs_smoke.json.gz` — All 3 smoke runs and 6 dynamic FFTW3 anti-Hermitian ghost-mode test rows (`mtime=0`, SHA-256 pinned).
- `data/ghost_and_solver_audit.json.gz` — Solver snapshot SHA-256 hashes, 16 canonical forcing wavevectors, and exact initial $E_A(0)$ decomposition across 18 seeds (`mtime=0`, SHA-256 pinned).

## Reproduction

```sh
sh verify.sh
```

Requires Python 3 with `python-flint` (`flint` 0.9.0 used here). No external solver, network access, or SciPy dependency is needed.

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
