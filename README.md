# PC-1971: Nonperturbative condensate contributions to the Higgs mass at a strongly coupled hypercharge ultraviolet fixed point

**Problem:** [PC-1971 (`PC-001971`)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1971) — *"If the hypercharge coupling stops growing at a strongly coupled fixed point, does the crossover induce a Higgs mass near its scale?"*

**Claim type:** `partial result`

This repository proves five self-contained, model-specific theoretical, numerical, and primary-source results addressing mechanisms by which a crossover toward a strongly coupled $U(1)_Y$ ultraviolet regime can affect the Higgs squared mass. It does **not** solve the full nonperturbative four-dimensional chiral Standard Model hypercharge dynamics from the lattice, does **not** prove whether the literal SM $U(1)_Y$ gauge coupling admits a strongly coupled continuum UV fixed point, and **leaves the induced Higgs-mass coefficient at a UV fixed point undetermined** (there is no universal symmetric-phase no-go theorem: smooth TSS and abrupt Källén–Lehmann crossovers produce nonzero $\mathcal{O}(M^2)$ shifts without condensation, a divergent TSS integral indicates UV-data dependence rather than vanishing, and the finite-condensate SD benchmark uses a temporary supercritical window rather than a UV fixed point).

## Key Results

1. **Theorem 1 — Massless-phase RG protection vs. crossover threshold functional (`arXiv:1701.01453`, `arXiv:1308.0025`).** Exact verification of the Litim–Sannino + Higgs (`LS+H`) coupled RG equations, Lambert-$W$ separatrix, exact invariance of $(m_H^2, m_S^2) = (0,0)$ across $\Lambda$ in mass-independent RG-improved perturbation theory, exact TSS Mellin UV-finiteness criterion $\theta > 2(1 - \gamma_m^*)$ (showing that perturbative UV-safe fixed points with $\theta = \frac{104}{171}\epsilon^2 \ll 2$ fail CFT-subtracted convergence — meaning UV-data dependence, not vanishing — and sharpening `arXiv:1308.0025` smooth-model finiteness to $n > 1/|\gamma_{\mathrm{UV}}| - 1$, where nonzero $\mathcal{O}(M^2)$ shifts arise with no condensate), and the exact Källén–Lehmann spectral sum rule for $\Delta\Sigma_H(0)$ (also yielding nonzero $\mathcal{O}(M^2)$ shifts for an abrupt spectral crossover with no condensate).
2. **Theorem 2 — Hypercharge-driven chiral condensation, quenched ladder Hardy bound, SM bilinear spectrum & UV-finite $\delta m_H^2[\Sigma]$.** Exact Landau-gauge $S^3$ angular average and 1D weighted Hardy-inequality bound: $\Sigma(p^2) \equiv 0$ uniquely in the zero-bare-mass quenched ladder truncation for *any* running profile with $\sup \alpha_Y(k^2) \le \alpha_c = \pi / (3 q_{\mathrm{eff}})$, **assuming either finite energy ($x\Sigma' \in L^2((0,\infty), dx)$ with $\Sigma(\infty)=0$) or a finite UV cutoff $\Lambda$ with the zero-bare-mass boundary condition $(x\Sigma)'(\Lambda^2) = 0$** (without this hypothesis, constant $\alpha = 0.8\,\alpha_c$ with $\Sigma(0) = 1$, $m_0 = 0$, and no cutoff admits a positive infinite-energy solution falling as $x^{-0.276393}$; the finite-cutoff Hardy inequality carries $-\frac{1}{2}\Lambda^2\Sigma(\Lambda^2)^2$ and is completed by $(x\Sigma)'(\Lambda^2) = 0$). Exhaustive classification of all 15 SM Weyl fermion bilinear channels (strongest: color-triplet leptoquark $u_R^c e_R^c$ at $\alpha_c = \pi/2$, color-singlet Higgs-like $\bar L_L e_R$ at $\alpha_c = 2\pi/3$, top $\bar Q_L u_R$ at $\alpha_c = 3\pi$, down $\bar Q_L d_R$ repulsive). Exact crossover Miransky instability for supercritical UV plateaus persisting to $\Lambda_{\mathrm{UV}} \to \infty$, exact UV-finite dressed-fermion Higgs mass shift $\delta m_H^2[\Sigma] \propto \Sigma_0^2$ in a *temporary* finite supercritical window $[\Lambda_1, \Lambda_2]$ (vs. constant-mass log divergence), and exact gauged-NJL critical parabola $g_{\mathrm{NJL}}^c(\alpha_*) = \frac{1}{4}(1 + \sqrt{1 - \alpha_*/\alpha_c})^2$.
3. **Theorem 3 — Gauge-condensate OPE ($\langle B_{\mu\nu} B^{\mu\nu}\rangle$), Savvidy effective potential & large-$N_f$ Abelian fixed-point status.** Exact Fock–Schwinger proper-time cancellation $\langle D^{(2)}(k; B)\rangle|_{m_H=0} = 0$ at leading order $O(g_Y^2 Y_H^2\langle B^2\rangle)$ (nonzero term starts at $+g_Y^2 Y_H^2 m_H^2 \langle B^2\rangle / [2(k^2+m_H^2)^2]$; higher-loop/higher-order $\langle B^2\rangle$ terms are not excluded), exact **negative** constant-$B$ Higgs-doublet mass shift $-\frac{3\lambda_H \ln 2}{8\pi^2} Y_H g_Y B$ for $V = \lambda_H (H^\dagger H)^2$ ($\lambda_H > 0, Y_H g_Y B > 0$), exact Savvidy stationarity condition $\beta(g_Y)/g_Y = 2$ with no negative-energy magnetic vacuum for $g_Y^2(\mu) > 0$, 80-dps Arb verification of large-$N_f$ QED through 24th order (unitarity violation $\gamma_m^*(A^*) \gg 2$ for all $N_f \ge 1$), and Alanne–Blasi–Dondi (`arXiv:1905.08709`) self-consistency smoothing of the $A = 15/2$ singularity.
4. **Theorem 4 — Slurm-verified C++17 + Python/SciPy/Arb numerical suite.** Self-contained C++17 $O(N)$ prefix/suffix Schwinger–Dyson solver (`sd_hypercharge.cpp`, grid convergence $N = 128$–$1024$) verifying Miransky scaling, Hardy subcritical collapse, supercritical continuum instability, temporary finite-window condensation and UV-finite $\delta m_H^2[\Sigma]$, unquenched screening shifts, gauged-NJL parabola, and SM channel condensation, cross-checked against independent Python/SciPy, plus 1/2/3-loop SM hypercharge RG running (`arXiv:1307.3536`), LS+Higgs RG integration, and Alanne–Blasi–Dondi ODE integration.
5. **Theorem 5 — Verbatim primary-source errata audit.** Exhaustive verification confirming `arXiv:1701.01453` line 660's count of 3 inequivalent real Yukawa fixed points (9 real solutions forming 3 equivalence classes under exchange and sign flips, with Table 2 restricting to $y'=\tilde y'=0$ and omitting the 3rd class $(0.2344, 0.3991, -0.3991)$ which has no real $\lambda_H$ FP; prior "4th FP" claim withdrawn). Both prior `arXiv:1701.01453` typo entries — lines 907–908 (`r^2 = x^2+y^2+z^2-t^2`, which solves the real-time field equation via analytic continuation, with $E$ in $h_E$ denoting the free mass scale) and line 984 (`epsilon^(2/epsilon)`, a perturbative power-counting order matching `(1000^{-1000} Lambda)^2` at `epsilon = 1/1000`) — are **withdrawn**; only the harmless LaTeX typo `\lambda\_{\tilde{S}}` at line 1148 remains for `1701.01453`. Machine-verified errata/sharpenings across `arXiv:1708.00437` ($\pi^4$ exponent error from misplaced $\pi^2$ at line 614), `arXiv:1406.2337` (sign and truncation-order typos at line 508; false positivity claim for $\gamma_F^{(2)}$ at lines 889–891), `arXiv:1308.0025` (exact smooth-model threshold $n > 1/|\gamma_{\mathrm{UV}}| - 1$ at line 253), and `arXiv:1903.02568` (omitted `0.011718` prefactor at line 189), while confirming `arXiv:1709.02354` (`b = 18.489356 - 5.264780 C_R/C_G`, `0.0117180900`).

## Contents

- `proof.md` — Complete proofs of Theorems 1–5, derivations, tables, and verbatim primary-source audit.
- `sd_hypercharge.cpp` — Self-contained C++17 Landau-gauge Schwinger–Dyson solver.
- `verify.py` / `verify.sh` — Deterministic single-core verification suite (SymPy, 80-dps `python-flint` Arb, `mpmath`, saved Slurm benchmark checks, and 25/25 tamper mutation tests).
- `data/slurm_sd_benchmarks.json` — C++17 Slurm-computed Schwinger–Dyson benchmark outputs.
- `data/slurm_rg_and_large_nf.json` — Python/SciPy/Arb Slurm-computed RG, large-$N_f$, and cross-check outputs.
- `summary.json` / `check_output.txt` — Canonical verification summary and byte-identical expected output.
- `log.md` — Research and verification log.
- `trace/events.jsonl` — Redacted `pc-trace/1` research tool trajectory.
- `manifest.json` — SHA-256 checksums of every repository file (excluding `manifest.json`).

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

To rebuild and re-run the C++17 Schwinger–Dyson solver directly:

```bash
g++ -O3 -std=c++17 -Wall -Wextra -Werror sd_hypercharge.cpp -o /tmp/sd_hypercharge
/tmp/sd_hypercharge /tmp/slurm_sd_benchmarks.json
```

Dependencies: Python 3 (`sympy`, `mpmath`, `python-flint`), `g++` (C++17) for optional solver rebuild.

## Contributor & License

- **Xiao Huang** | Duke University | https://orcid.org/0000-0002-8680-7029 | `xiaohuang-6` | solver
- Code: Apache-2.0; text and data: CC BY 4.0.
