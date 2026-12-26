# Research and Verification Log — PC-1971

**Problem:** `PC-1971` (`PC-001971`) — *Nonperturbative condensate contributions to the Higgs mass at a strongly coupled hypercharge ultraviolet fixed point*
**Claim type:** `partial result`

## Chronological Summary

1. **Duplicate & Scope Check:**
   - Read `PC-1971` from `gradeC_200/queue_200.json` and `problems_index_live.json` (`has_checker: false`, source `https://arxiv.org/abs/1701.01453`).
   - Searched `OpenRSI-Foundation/physics-commons` (`--state all`) for `"PC-1971"`, `"PC-001971"`, `"1701.01453"`, and `hypercharge "fixed point"`: zero prior submissions for `PC-1971` (matches for `1971` were unrelated `#830` and `#4891`). Inspected open sibling submission `#9714` (`PC-175`, by `xiaohuang-6`) for clean zero-overlap scoping: `#9714` addresses UV fixed-point *existence*, whereas `PC-1971` addresses the *Higgs-mass and nonperturbative condensate crossover mechanism* conditional on a UV fixed point.

2. **Primary Open-Access arXiv Source Gathering (scratch only, excluded from repo):**
   - Downloaded and inspected LaTeX sources of 10 primary papers: `1701.01453` (`art-FoF.tex`), `1308.0025` (`archivev2.tex`), `1406.2337` (`finalv7.tex`), `1501.03061` (`finalweb.tex`), `1708.00437` (`artASSMv3.tex`), `1709.02354` (`SafeLargeNf.tex`), `1903.02568` (`LargeNf-Asymptotic.tex`), `1905.08709` (`draftv2.tex`), `1307.3536` (`artv2.tex`), `hep-ph/0405183` (`Sourcefinal.tex`), plus `hep-th/9712244` and `hep-lat/0112009`.

3. **Exact Analytic Proofs & Errata Discovery (SymPy 1.14.0, python-flint 0.9.0 Arb 80 dps, mpmath 1.4.1):**
   - Verified all 8/8 rows of `arXiv:1701.01453` Table 2 (`tab:FP`), `sys:FPlamb`, `eq:gW`, `m2running`, `mH2running`, `beta_lH` $g^4$ term, Euclidean Fubini bounce, and Appendix A chiral model.
   - Discovered and exhaustively proved the omitted **4th fully IR-attractive real Yukawa fixed point** in `arXiv:1701.01453` line 660: $(y'/g, \tilde y/g, \tilde y'/g) = (0.2344327014, 0.3990810172, -0.3990810172)$ with $\lambda_H$ quadratic discriminant $\Delta = -2.05588938 < 0$ (no real quartic FP).
   - Verified verbatim errata in `arXiv:1708.00437` line 614 ($\pi^4$ exponent error), `arXiv:1406.2337` lines 508 and 889–891 (sign/truncation-order and false positivity claim), `arXiv:1308.0025` line 253 (exact threshold $n > 1/|\gamma_{\mathrm{UV}}| - 1$), and `arXiv:1903.02568` line 189 (omitted `0.011718` prefactor).
   - Self-corrected two initial checks before finalizing: (i) confirmed `arXiv:1701.01453` line 854 exponent $-171/(104\epsilon^2)$ is exact; (ii) used the reflection formula free of $x=1$ cancellation poles to confirm `arXiv:1709.02354` line 205 gives $b = 18.489356 - 5.264780\, C_R/C_G$ (confirming printed `18.49 - 5.26 C_R/C_G`, retracting an initial `18.474853` quadrature artifact).
   - Proved: exact TSS Mellin convergence criterion $\theta > 2(1-\gamma_m^*)$ and LS perturbative failure; Källén–Lehmann sum rule; Landau-gauge $S^3$ average and Hardy no-go theorem; exhaustive 15-pair SM Weyl bilinear classification; supercritical Miransky continuum instability and UV-finite $\delta m_H^2[\Sigma]$; gauged-NJL critical parabola; Fock–Schwinger $O(g_Y^2 B^2)$ cancellation at $m_H = 0$ vs. exact constant-$B$ $\ln 2$ Landau-level shift; Savvidy stationarity $\beta(g_Y)/g_Y = 2$ and global-minimum no-go.

4. **Slurm CPU Numerical Runs (shared CPU partition):**
   - **Initial run (`63965816`, `00:00:22`, `FAILED 1:0`):** C++17 `sd_hypercharge.cpp` compiled cleanly (`-Wall -Wextra -Werror`) and wrote `slurm_sd_benchmarks.json`; Python suite hit a removable pole at `d = 0` (`a = 4.0`) in `brentq`. Diagnosis of the first C++17 output also revealed that the UV Ward test pulled $\lambda(x_{\max})$ outside the integral (valid only for constant $\lambda$), producing a spurious large error on finite-window bumps, and identified minor finite-box/iteration-cap limits on `r=1.05` and `gauged_njl` `0.99`.
   - **Repaired run (`63966605`, `00:00:26`, `COMPLETED 0:0`, 0 bytes stderr):** Fixed exact integral Ward identity $\int \lambda(y) y\phi\, dy$, raised iteration caps, widened finite-box grids for `unquenched_screening_ac` and `gauged_njl_critical_line`, used exact `scale = 2.0` and `brentq` lower bound `4.1` in `slurm_physics_suite.py`, and achieved C++17-vs-Python cross-check relative differences `7.84e-13` (Miransky), `2.62e-13` (finite-window $\Sigma_0$), and `4.67e-10` ($I_H/\Sigma_0^2$). Disclosed honestly that the single auxiliary nonlinear Picard test at $N_{\mathrm{eff}}=5, \alpha_0 = 1.2\alpha_c^{\mathrm{unq}}$ oscillated (`residual = 0.0789`), while all other nonlinear runs converged to $\le 9.99\times 10^{-13}$.

5. **Verification, Packaging, & Remote Read-Back:**
   - Executed `PYTHONDONTWRITEBYTECODE=1 bash verify.sh --write-artifacts` and double-run determinism check (`18/18` tamper mutations rejected).
   - Generated redacted `pc-trace/1` `trace/events.jsonl` strictly from the session transcript, built `manifest.json` SHA-256 index, verified `PYC_COUNT=0` and `LEAK_HITS=0`, pushed public repo under noreply identity, verified byte-identical fresh remote `clean-clone`, verified 4/4 HTTP 200 links, and read back the posted Solution Issue verifying `BODY_EXACT_MATCH=True`.
