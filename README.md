# PC-1971: Nonperturbative condensate contributions to the Higgs mass at a strongly coupled hypercharge ultraviolet fixed point

**Problem:** [PC-1971 (`PC-001971`)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1971) — *"If the hypercharge coupling stops growing at a strongly coupled fixed point, does the crossover induce a Higgs mass near its scale?"*

**Claim type:** `partial result`

This repository proves five self-contained theoretical, numerical, and primary-source results directly addressing the crossover Higgs-mass mechanism at a strongly coupled $U(1)_Y$ ultraviolet fixed point. It does **not** solve the full nonperturbative four-dimensional chiral Standard Model hypercharge dynamics from the lattice or prove whether the literal SM $U(1)_Y$ gauge coupling admits a strongly coupled continuum UV fixed point; that core question remains open.

## Key Results

1. **Theorem 1 — Massless-phase RG protection vs. crossover threshold functional (`arXiv:1701.01453`, `arXiv:1308.0025`).** Exact verification of the Litim–Sannino + Higgs (`LS+H`) coupled RG equations, Lambert-$W$ separatrix, exact invariance of $(m_H^2, m_S^2) = (0,0)$ across $\Lambda$, exact TSS Mellin UV-finiteness criterion $\theta > 2(1 - \gamma_m^*)$ (showing that perturbative UV-safe fixed points with $\theta = \frac{104}{171}\epsilon^2 \ll 2$ fail TSS convergence even after CFT subtraction, and sharpening `arXiv:1308.0025` smooth-model finiteness to $n > 1/|\gamma_{\mathrm{UV}}| - 1$), and the exact Källén–Lehmann spectral sum rule for $\Delta\Sigma_H(0)$.
2. **Theorem 2 — Hypercharge-driven chiral condensation, Hardy no-go theorem, SM bilinear spectrum & UV-finite $\delta m_H^2[\Sigma]$.** Exact Landau-gauge $S^3$ angular average and 1D weighted Hardy-inequality no-go proof: $\Sigma(p^2) \equiv 0$ uniquely for *any* running profile with $\sup \alpha_Y(k^2) \le \alpha_c = \pi / (3 q_{\mathrm{eff}})$. Exhaustive classification of all 15 SM Weyl fermion bilinear channels (strongest: color-triplet leptoquark $u_R^c e_R^c$ at $\alpha_c = \pi/2$, color-singlet Higgs-like $\bar L_L e_R$ at $\alpha_c = 2\pi/3$, top $\bar Q_L u_R$ at $\alpha_c = 3\pi$, down $\bar Q_L d_R$ repulsive). Exact crossover Miransky instability for supercritical UV plateaus, exact UV-finite dressed-fermion Higgs mass shift $\delta m_H^2[\Sigma] \propto \Sigma_0^2$ (vs. constant-mass log divergence), and exact gauged-NJL critical parabola $g_{\mathrm{NJL}}^c(\alpha_*) = \frac{1}{4}(1 + \sqrt{1 - \alpha_*/\alpha_c})^2$.
3. **Theorem 3 — Gauge-condensate OPE ($\langle B_{\mu\nu} B^{\mu\nu}\rangle$), Savvidy effective potential & large-$N_f$ Abelian fixed-point status.** Exact Fock–Schwinger proper-time cancellation $\langle D^{(2)}(k; B)\rangle|_{m_H=0} = 0$ (non-zero term starts at $+g_Y^2 Y_H^2 m_H^2 \langle B^2\rangle / [2(k^2+m_H^2)^2]$), exact constant-$B$ charged-scalar Landau-level mass shift $+\frac{\lambda_H \ln 2}{4\pi^2} Y_H g_Y B$, exact Savvidy stationarity condition $\beta(g_Y)/g_Y = 2$ with global-minimum no-go for $g_Y^2(\mu) > 0$, 80-dps Arb verification of large-$N_f$ QED through 24th order (unitarity violation $\gamma_m^*(A^*) \gg 2$ for all $N_f \ge 1$), and Alanne–Blasi–Dondi (`arXiv:1905.08709`) self-consistency smoothing of the $A = 15/2$ singularity.
4. **Theorem 4 — Slurm-verified C++17 + Python/SciPy/Arb numerical suite.** Self-contained C++17 $O(N)$ prefix/suffix Schwinger–Dyson solver (`sd_hypercharge.cpp`, grid convergence $N = 128$–$1024$) verifying Miransky scaling, Hardy subcritical collapse, supercritical continuum instability, finite-window $\Lambda$-scale condensation and UV-finite $\delta m_H^2[\Sigma]$, unquenched screening shifts, gauged-NJL parabola, and SM channel condensation, cross-checked against independent Python/SciPy, plus 1/2/3-loop SM hypercharge RG running (`arXiv:1307.3536`), LS+Higgs RG integration, and Alanne–Blasi–Dondi ODE integration.
5. **Theorem 5 — Verbatim primary-source errata audit.** Machine-verified errata/omissions across `arXiv:1701.01453` (omitted 4th fully IR-attractive real Yukawa fixed point at line 660; Minkowski signature typo at line 908), `arXiv:1708.00437` ($\pi^4$ exponent error from misplaced $\pi^2$ at line 614), `arXiv:1406.2337` (sign and truncation-order typos at line 508; false positivity claim for $\gamma_F^{(2)}$ at lines 889–891), `arXiv:1308.0025` (exact smooth-model threshold $n > 1/|\gamma_{\mathrm{UV}}| - 1$ at line 253), and `arXiv:1903.02568` (omitted `0.011718` prefactor at line 189), while confirming `arXiv:1709.02354` (`b = 18.489356 - 5.264780 C_R/C_G`, `0.0117180900`).

## Contents

- `proof.md` — Complete proofs of Theorems 1–5, derivations, tables, and verbatim primary-source audit.
- `sd_hypercharge.cpp` — Self-contained C++17 Landau-gauge Schwinger–Dyson solver.
- `verify.py` / `verify.sh` — Deterministic single-core verification suite (SymPy, 80-dps `python-flint` Arb, `mpmath`, saved Slurm benchmark checks, and 18/18 tamper mutation tests).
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
