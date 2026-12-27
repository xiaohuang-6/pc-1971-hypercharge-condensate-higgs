# PC-1971: Nonperturbative Condensate Contributions to the Higgs Mass at a Strongly Coupled Hypercharge Ultraviolet Fixed Point

**Problem:** [PC-1971 (`PC-001971`)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1971) — *"If the hypercharge coupling stops growing at a strongly coupled fixed point, does the crossover induce a Higgs mass near its scale?"*
**Claim type:** `partial result`
**Author:** Xiao Huang, Duke University (`https://orcid.org/0000-0002-8680-7029`, `xiaohuang-6`, `solver`)

---

## Executive Summary and Honest Scope

This work establishes five rigorous analytic, numerical, and primary-source results directly addressing the physical mechanism by which a crossover from an infrared-free $U(1)_Y$ hypercharge regime to a strongly coupled ultraviolet (UV) fixed point at scale $\Lambda$ can — or cannot — induce a Higgs squared mass $\delta m_H^2 \sim \mathcal{O}(\Lambda^2)$.

**What is NOT claimed (open problems):**
- We do **not** prove or disprove from first principles (e.g., via lattice chiral gauge theory or nonperturbative conformal bootstrap) whether the literal Standard Model $U(1)_Y$ gauge coupling admits a strongly coupled continuum interacting UV fixed point.
- We do **not** solve the full nonperturbative 4D chiral SM gauge–Yukawa–Higgs dynamics in the strong-coupling regime. Both the existence of a nonperturbative $U(1)_Y$ UV fixed point (still unsupported by nonperturbative QED lattice/FRG studies such as `hep-th/9712244`, `hep-lat/0112009`, `hep-ph/0405183`, and large-$N_f$ resummation analyses such as `1709.02354`, `1905.08709`) and the nonperturbative computation of SM condensates at $g_Y \gg 1$ remain open.

**Summary answer (narrowed; induced coefficient at a UV fixed point remains undetermined):**
We do **not** establish a general no-go theorem forbidding an $\mathcal{O}(\Lambda^2)$ Higgs mass shift in the symmetric phase, nor do we determine the finite induced Higgs-mass coefficient at a literal strongly coupled $U(1)_Y$ UV fixed point — **that coefficient remains undetermined**. Instead, conditional on the specific models and truncations stated below, we prove:
1. **Model-specific symmetric-phase results (no universal no-go):**
   - *Mass-independent perturbative RG (`arXiv:1701.01453` LS+Higgs model, Theorem 1a):* At leading order in the homogeneous linearized mass RGE along the Lambert-$W$ separatrix, $(m_H^2, m_S^2) = (0,0)$ is invariant across $\Lambda$ (zero inhomogeneous source in that scheme).
   - *TSS position-space crossover functional (`arXiv:1308.0025`, Theorem 1b):* CFT-subtracted UV convergence holds **iff** the leading irrelevant exponent satisfies $\theta > 2(1 - \gamma_m^*)$. At perturbative UV fixed points such as LS+Higgs ($\theta = \frac{104}{171}\epsilon^2 \ll 2(1 - \gamma_m^*)$), the CFT-subtracted integral **diverges**, which means the induced Higgs-mass coefficient **depends on ultraviolet completion data / counterterms rather than vanishing**. Conversely, in the smooth TSS model with $n > 1/|\gamma_{\mathrm{UV}}| - 1$ (Corollary 1b.2) and in the abrupt Källén–Lehmann spectral crossover (Section 1.3), **nonzero $\mathcal{O}(M^2)$ shifts arise with no condensate at all** ($\delta m_H^2 = -M^2\lambda_t^2\pi^2 I(n,\gamma_{\mathrm{UV}}) > 0$ and $\Delta\Sigma_H(0) = -\frac{1}{2}\lambda_t^2 M^2$, respectively).
   - *Quenched Landau-gauge ladder Schwinger–Dyson (SD) gap equation (Theorem 2a):* A 1D weighted Hardy inequality proves $\Sigma(p^2) \equiv 0$ uniquely whenever $\sup_k \alpha_Y(k^2) \le \alpha_c = \pi / (3 q_{\mathrm{eff}})$ at zero bare mass, **provided either** the solution has finite energy ($x\Sigma' \in L^2((0,\infty), dx)$ with $\Sigma(\infty) = 0$) **or** there is a finite UV cutoff $\Lambda$ with the zero-bare-mass boundary condition $(x\Sigma)'(\Lambda^2) = 0$. (Without that hypothesis, for constant $\alpha = 0.8\,\alpha_c$, zero bare mass, and no cutoff, the positive solution with $\Sigma(0) = 1$ falls as $x^{-0.276393}$ and satisfies the integral equation, though its energy integral diverges.) This rules out finite-energy chiral condensation **within that quenched ladder truncation**, not non-condensate UV-threshold or higher-order radiative shifts to $m_H^2$.
   - *Leading gauge-condensate OPE and RG-improved Savvidy potential (Theorems 3a–b):* In the Lorentz-averaged Higgs propagator OPE, the leading $O(g_Y^2 Y_H^2 \langle B_{\mu\nu} B^{\mu\nu}\rangle)$ term vanishes identically at $m_H = 0$ (higher-loop/higher-order $\langle B^2\rangle$ terms are not excluded). In a Lorentz-breaking constant magnetic background $B$, the coincident charged-scalar propagator is lowered, yielding a **negative** mass-squared shift $-\frac{3\lambda_H \ln 2}{8\pi^2} Y_H g_Y B$ for a Higgs doublet with $V = \lambda_H (H^\dagger H)^2$ ($\lambda_H > 0, Y_H g_Y B > 0$). In the RG-improved Savvidy potential $V_{\mathrm{eff}}(B) = B^2/[2 g_Y^2(\sqrt{B})]$, no magnetic vacuum lies below $V(0)=0$ while $g_Y^2 > 0$.
2. **Condensation mechanisms and supercriticality (model- and window-dependent):**
   - *Supercritical UV plateau vs. temporary supercritical window (Theorem 2c):* In the quenched Landau-gauge ladder SD equation, a strictly supercritical UV plateau $\alpha_* > \alpha_c$ persisting to $\Lambda_{\mathrm{UV}} \to \infty$ drives $\Sigma(0) \simeq \Lambda_{\mathrm{UV}}\exp(-\pi/\sqrt{\alpha_*/\alpha_c - 1} + c_{\mathrm{IR}}) \to \infty$, preventing a finite $\Sigma(0)/\Lambda$ continuum limit unless $\alpha_* \to \alpha_c^+$. The finite condensate benchmarks in Section 4 (`crossover_finite_window`) impose a **temporary supercritical window $[\Lambda_1, \Lambda_2]$** around $\Lambda$, rather than a strongly coupled UV fixed point persisting to infinite energy.
   - *Conditional Higgs-mass contribution once condensation occurs (Theorems 2b, 2c, 2d):* Given a finite dynamical mass $\Sigma(k^2)$ in a temporary supercritical window, a chiral condensate $\langle\bar\psi\psi\rangle$ generates a **strictly UV-finite** dressed-fermion Higgs mass shift $\delta m_H^2[\Sigma] = \mathcal{O}(N_c y_f^2 \Sigma_0^2 / (8\pi^2))$ (no $\ln\Lambda_{\mathrm{UV}}$ divergence, unlike a constant fermion mass) plus a direct electroweak-breaking tadpole $t_H = y_f \langle\bar f_L f_R\rangle$ in Higgs-quantum-number channels. Exhaustive classification of all 15 SM Weyl pairs in the pure-$U(1)_Y$ quenched ladder finds that $u_R^c e_R^c$ ($\alpha_c = \pi/2$) and $\bar L_L e_R$ ($\alpha_c = 2\pi/3$) cross threshold before the top channel $\bar Q_L u_R$ ($\alpha_c = 3\pi$), while $\bar Q_L d_R$ is repulsive (Theorem 2b). Adding a local four-fermion coupling lowers the threshold along the exact gauged-NJL parabola $g_{\mathrm{NJL}}^c(\alpha_*) = \frac{1}{4}(1 + \sqrt{1 - \alpha_*/\alpha_c})^2$ (Theorem 2d).

---

## 1. Theorem 1 — Massless-Phase RG Protection vs. Crossover Threshold Functionals

### 1.1 Exact Separatrix and Massless Invariance in the Litim–Sannino + Higgs Model (`arXiv:1701.01453`)

Consider the gauged-scalar extension of the Litim–Sannino model defined in Pelaggi–Sannino–Strumia–Vigiani (`arXiv:1701.01453`, Sec. 2, `art-FoF.tex` lines 421–489): gauge group $SU(N_c)$ with coupling $g$, $N_F$ vector-like fundamental fermions $\psi_i \oplus \bar\psi_i$, $N_F^2$ neutral complex scalars $S_{ij}$, one fundamental Higgs-like complex scalar $H$, and singlet Weyl fermions $N_i, N'_i$. With $\epsilon \equiv \frac{N_F}{N_c} - \frac{11}{2} + \frac{1}{4N_c}$, SymPy verifies exactly:
$$b_1 = -\frac{11}{3}N_c + \frac{2}{3}N_F + \frac{1}{6} = \frac{2N_c}{3}\epsilon, \qquad b_2 = -\left(\frac{13}{3}\cdot\frac{11}{2} - \frac{34}{3} - \left(\frac{11}{2}\right)^2 \frac{6}{13}\right) N_c^2 = +\frac{19}{13}N_c^2,$$
in the paper's sign convention $\frac{dg}{d\ln\mu} = \frac{b_1 g^3}{(4\pi)^2} - \frac{b_2 g^5}{(4\pi)^4}$. Hence the UV-attractive fixed point is
$$g_*^2 = (4\pi)^2 \frac{b_1}{b_2} = \frac{26(4\pi)^2}{57 N_c}\epsilon, \qquad \frac{y_*^2}{g_*^2} = \frac{6}{13}.$$
Taking the exact Veneziano limit $N_c, N_F \to \infty$ at fixed $r = N_F/N_c = 11/2$ with scalings $\lambda_{S1} = L_1 g^2/N_F$, $\lambda_{S2} = L_2 g^2$, $\lambda_H = \bar\lambda_H g^2$, $\lambda_{HS} = \bar\lambda_{HS} g^2/N_F$, we confirm symbolically:
- $L_2 = \frac{3}{143}(\sqrt{23} - 1) \approx 0.079633$ (IR-attractive),
- $L_1^{\pm} = \frac{3}{143}\left(-2\sqrt{23} \pm \sqrt{20 + 6\sqrt{23}}\right) \approx -0.054708\;(+,\text{IR, stable})$ and $-0.347739\;(-,\text{UV, unstable})$,
- All **8/8 rows** of Table 2 (`tab:FP`, lines 548–588) for $(y', \tilde y, \tilde y') = (0,0,0)$ and $(0, g/\sqrt{26}, 0)$, including both exact values and UV/IR stability signs (eigenvalue sign of $\partial\beta_X/\partial X > 0 \iff$ IR-attractive).
- Exact gauge-quartic coefficient in $\beta_{\lambda_H}^{(1)}$ (line 485): testing $\frac{3}{2}\sum_{a,b} |\{T^a, T^b\}_{00}|^2$ on explicit $SU(N_c)$ generators gives $9/8$ ($N_c=2$), $13/6$ ($N_c=3$), $99/32$ ($N_c=4$), identically matching $\frac{3N_c}{4} - \frac{3}{N_c} + \frac{3}{2N_c^2} + \frac{3}{4}$.
- Exact Appendix A chiral model (`lines 1126–1142`): $b_1^{\mathrm{chiral}} = -\frac{17}{6}N_c + \frac{2}{3}N_F \pm \frac{8}{3}$, $(y_1^2, \tilde y_1^2, \tilde y_2^2)/g^2 = (684, 372, 3900)/1259$, and $g_*^2 = \frac{2518}{537}\frac{(4\pi)^2}{N_c}\epsilon$ (all residuals identically zero).

For the soft scalar mass operators $m_H^2 |H|^2 + m_S^2 |S|^2$, the exact leading-order RG system along the Lambert-$W$ separatrix
$$g^2(\mu) = \frac{g_*^2}{1 + W\!\left[(\mu_0/\mu)^{2b_1^2/b_2}(g_*^2/g_0^2 - 1)e^{g_*^2/g_0^2 - 1}\right]}, \qquad \frac{2b_1^2}{b_2} = \frac{104}{171}\epsilon^2,$$
is strictly homogeneous linear:
$$\frac{d}{d\ln w}\begin{pmatrix} m_S^2 \\ m_H^2 \end{pmatrix} = \epsilon \begin{pmatrix} \frac{4}{19}\sqrt{20+6\sqrt{23}} & 0 \\ \frac{286}{57}\bar\lambda_{HS} & -\frac{1}{57}(67 - 104\bar\lambda_H) \end{pmatrix} \begin{pmatrix} m_S^2 \\ m_H^2 \end{pmatrix},$$
where $w \equiv \left[\frac{1 - g_*^2/g^2(\mu)}{1 - g_*^2/g^2(\mu_0)}\right]^{-\frac{171}{104\epsilon^2}} \to \mu/\mu_0$ for $\mu, \mu_0 \gg \Lambda$. This confirms `art-FoF.tex` Eqs. (838), (850), (854), and (862) exactly, and proves:

**Proposition 1a (Massless-phase RG invariance).** Because the matrix above is homogeneous (zero inhomogeneous source), $(m_S^2(\mu_0), m_H^2(\mu_0)) = (0,0)$ implies $(m_S^2(\mu), m_H^2(\mu)) = (0,0)$ identically for all $\mu \in (0, \infty)$ crossing $\Lambda$.

*(Note on `art-FoF.tex` lines 905–910: SymPy verifies both that the Fubini bounce $h_E(r) = \sqrt{-2/\lambda}\cdot 2E/(1+E^2 r^2)$ — where $E$ is the free mass scale from classical scale invariance, not a label for "Euclidean" — solves the Euclidean radial ODE for $r^2 = r_E^2 > 0$ with action $S_E = \frac{8\pi^2}{3|\lambda|}$, and that under the analytic continuation $r^2 = x^2 + y^2 + z^2 - t^2$ it solves the real-time field equation $(-\partial_t^2 + \nabla^2)h_E + |\lambda| h_E^3 = 0$ identically.)*

### 1.2 Exact TSS Crossover Convergence Theorem and Perturbative Failure

In Marques Tavares–Schmaltz–Skiba (`arXiv:1308.0025`, Sec. 3), a scalar $H$ coupled to a bilinear $\mathcal{O}$ ($\mathcal{L}_{\mathrm{int}} = -\lambda_t H \mathcal{O} + \mathrm{h.c.}$) receives the Euclidean position-space self-energy shift (with $y = -x^2 M^2$)
$$\delta m_H^2 = -M^2 \lambda_t^2 \pi^2 \int_0^\infty \frac{dy}{y^2} \left[f(y) - y^{-\gamma_{\mathrm{UV}}}\right],$$
where $f(y) \to 1$ as $y \to \infty$ (IR free) and $f(y) \to y^{-\gamma_{\mathrm{UV}}}$ as $y \to 0$ (UV CFT, with $\gamma_{\mathrm{UV}} = -\gamma_m^* \in (-1, 0)$ for $\mathcal{O} = \bar\psi_R\psi_L$, $\Delta_{\mathcal{O}} = 3 - \gamma_m^*$).

**Proposition 1b (Exact TSS UV-finiteness criterion).** Suppose the UV fixed point is approached via a leading irrelevant operator of scaling dimension $4 + \theta$ ($\theta > 0$), so $g(\mu) - g_* \propto (\Lambda/\mu)^\theta$ and hence $f(y) = y^{\gamma_m^*}\bigl[1 + c\, y^{\theta/2} + o(y^{\theta/2})\bigr]$ as $y \to 0^+$ (since $y \sim \Lambda^2/\mu^2$). Then the CFT-subtracted integrand behaves as $c\, y^{\gamma_m^* + \theta/2 - 2}$ as $y \to 0^+$, so it is Lebesgue-integrable at $y = 0$ **if and only if**
$$\theta > 2(1 - \gamma_m^*).$$
Equivalently, $\delta m_H^2$ requires a UV counterterm even after subtracting the exact UV CFT unless either (i) the fixed point is strongly irrelevant ($\theta > 2(1 - \gamma_m^*)$), or (ii) $\gamma_m^* \to 1$ (where $\Delta_{\bar\psi\psi} \to 2$, precisely the Miransky/NJL chiral-condensation threshold of Theorem 2).

**Corollary 1b.1 (Perturbative asymptotically safe UV fixed points fail TSS convergence).** In the `arXiv:1701.01453` LS+Higgs model, the leading UV-approach eigenvalue (from `arXiv:1406.2337` line 508 and Eq. (697)) is $\theta = -\vartheta_1 = \frac{104}{171}\epsilon^2 + \mathcal{O}(\epsilon^3)$ while $\gamma_m^* = \frac{4}{19}\epsilon + \mathcal{O}(\epsilon^2)$. For $\epsilon = 0.01$, $\theta = 6.0819 \times 10^{-5} \ll 2(1 - \gamma_m^*) = 1.9958$, so the CFT-subtracted position-space integral diverges as $\Lambda_{\mathrm{UV}}^{2 - \theta - 2\gamma_m^*}$ just as in the asymptotically free logarithmic case (`arXiv:1308.0025` Sec. 4). Crucially, this divergence means that the induced coefficient depends on UV completion data / counterterms rather than vanishing.

**Corollary 1b.2 (Exact threshold of the smooth TSS model).** For $f(y) = (1 + y^{n\gamma_{\mathrm{UV}}})^{-1/n}$ with $\gamma_{\mathrm{UV}} \in (-1, 0)$, small-$y$ expansion gives $f(y) = y^{-\gamma_{\mathrm{UV}}}\bigl(1 - \frac{1}{n}y^{n|\gamma_{\mathrm{UV}}|} + \cdots\bigr)$, so $\theta = 2n|\gamma_{\mathrm{UV}}|$. Therefore the CFT-subtracted integral converges **if and only if**
$$n > \frac{1}{|\gamma_{\mathrm{UV}}|} - 1,$$
sharpening the qualitative statement `"sufficiently large n"` in `arXiv:1308.0025` line 253. Whenever this holds, $f(y) < y^{-\gamma_{\mathrm{UV}}}$ pointwise for all $y > 0$, so the integral $I(n,\gamma_{\mathrm{UV}}) = \Gamma\bigl(\frac{1}{n} + \frac{1}{n\gamma_{\mathrm{UV}}}\bigr)\Gamma\bigl(1 - \frac{1}{n\gamma_{\mathrm{UV}}}\bigr)/\Gamma\bigl(\frac{1}{n}\bigr) < 0$ and $\delta m_H^2 = -M^2 \lambda_t^2 \pi^2 I(n,\gamma_{\mathrm{UV}}) > 0$ — a nonzero $\mathcal{O}(M^2)$ shift with **no** condensate. Numerically (80-dps `mpmath`):
- At $n=4, \gamma_{\mathrm{UV}} = -1/3$: $I = -0.898605176052$ (error $< 10^{-25}$).
- At $n=2.5, \gamma_{\mathrm{UV}} = -1/3$ (below $n=3$, above $n_{\min}=2$): $I = -2.85045041697$ (finite, matching the Gamma closed form).
- At $n=2, \gamma_{\mathrm{UV}} = -1/3$: $\frac{1}{n} + \frac{1}{n\gamma_{\mathrm{UV}}} = -1$ (exact pole, logarithmic UV divergence).

### 1.3 Exact Källén–Lehmann Spectral Sum Rule

Representing the Euclidean two-point function via the Källén–Lehmann spectral density $\rho_{\mathcal{O}}(s) \ge 0$,
$$G_{\mathcal{O}}(x) = \int_0^\infty ds\, \rho_{\mathcal{O}}(s)\, D_E(x; s), \qquad D_E(x; s) = \frac{\sqrt{s}}{4\pi^2 |x|} K_1(\sqrt{s}|x|),$$
and using $\int d^4 x\, D_E(x; s) = 1/s$, the UV-CFT-subtracted zero-momentum shift satisfies the exact sum rule
$$\Delta\Sigma_H(0) = \lambda_t^2 \int_0^\infty \frac{\rho_{\mathcal{O}}(s) - \rho_{\mathcal{O}}^{\mathrm{CFT}}(s)}{s}\, ds.$$
For an abrupt spectral crossover $\rho_{\mathcal{O}}(s) = s\,\theta(M^2 - s) + M^{-2\gamma_{\mathrm{UV}}} s^{1+\gamma_{\mathrm{UV}}}\,\theta(s - M^2)$ at $\gamma_{\mathrm{UV}} = -1/3$, this yields $\int_0^{M^2} (1 - (s/M^2)^{-1/3})\, ds = -\frac{1}{2} M^2$, matching the abrupt position-space result `arXiv:1308.0025` Eq. (211): $\frac{\gamma_{\mathrm{UV}}}{1+\gamma_{\mathrm{UV}}} = -\frac{1}{2}$. Thus, when a **physical** crossover deforms $\rho_{\mathcal{O}}(s)$ near $s \sim \Lambda^2$ with sufficiently fast UV convergence, the shift between the bare UV mass parameter $m_H^2(\mu_{\mathrm{UV}} \gg \Lambda)$ and the IR mass parameter $m_H^2(\mu_{\mathrm{IR}} \ll \Lambda)$ is $\mathcal{O}(\lambda_t^2 \Lambda^2)$; if instead $\Delta\rho \equiv 0$ (no gap, no condensate, unshifted free scaling), $\Delta\Sigma_H(0) = 0$.

---

## 2. Theorem 2 — Hypercharge-Driven Dynamical Chiral Symmetry Breaking and Induced Higgs Mass

### 2.1 Landau-Gauge Schwinger–Dyson Gap Equation and Exact Hardy Vanishing-Condensate Bound

Consider any pair of left-handed Weyl fermions $(\psi_1, \psi_2)$ with hypercharges $(Y_1, Y_2)$ forming a Lorentz-scalar bilinear $\psi_1^T i\sigma^2 \psi_2$ (so Dirac pairs $\bar f_L f_R \equiv (f_L)^c f_R$ have $Y_1 = -Y_{f_L}, Y_2 = +Y_{f_R}$). The one-photon-exchange ladder force is attractive iff $q_{\mathrm{eff}} \equiv -Y_1 Y_2 > 0$.

In 4D Euclidean Landau gauge, the fermion wave-function renormalization satisfies $A(p^2) = 1$ identically in the quenched ladder approximation, and the transverse photon projector yields $\gamma^\mu \gamma^\nu (\delta_{\mu\nu} - q_\mu q_\nu / q^2) = 3$. Using the exact $S^3$ angular average (verified symbolically by SymPy for $r = 1/3, 1/2, 2, 3$):
$$\frac{2}{\pi}\int_0^\pi \frac{\sin^2\theta}{p^2 + k^2 - 2pk\cos\theta}\, d\theta = \frac{1}{\max(p^2, k^2)},$$
the gap equation for the dynamical mass function $\Sigma(x)$ ($x = p^2$, $y = k^2$) reads
$$\Sigma(x) = \int_0^\infty dy\, \lambda(y)\,\frac{y}{\max(x, y)}\,\frac{\Sigma(y)}{y + \Sigma^2(y)}, \qquad \lambda(y) \equiv \frac{3 q_{\mathrm{eff}} \alpha_Y(y)}{4\pi}.$$
Differentiating twice yields the exact nonlinear ODE
$$\frac{d}{dx}\bigl(x^2 \Sigma'(x)\bigr) + \lambda(x)\frac{x\,\Sigma(x)}{x + \Sigma^2(x)} = 0,$$
with the exact Ward/SD relation at any UV scale $\mu$:
$$\Sigma'(\mu^2) = -\frac{\lambda(\mu^2)}{\mu^4}\int_0^{\mu^2} \frac{y\,\Sigma(y)}{y + \Sigma^2(y)}\, dy = \frac{4\pi^2 \lambda(\mu^2)}{N_c \mu^4}\langle\bar\psi\psi\rangle_\mu.$$
For constant $\alpha_Y = \alpha_*$, the UV linearization $x^2 \Sigma'' + 2x\Sigma' + \lambda_*\Sigma = 0$ gives $\Sigma(x) \propto x^{-1/2 \pm \frac{1}{2}\sqrt{1 - 4\lambda_*}}$, establishing the Maskawa–Nakajima–Miransky critical coupling and subcritical mass anomalous dimension:
$$\alpha_c = \frac{\pi}{3 q_{\mathrm{eff}}}, \qquad \gamma_m(\alpha_*) = 1 - \sqrt{1 - \frac{\alpha_*}{\alpha_c}} \quad (\alpha_* \le \alpha_c).$$

**Theorem 2a (Hardy vanishing-condensate bound in the quenched ladder SD equation).** Let $\alpha_Y(k^2) \ge 0$ be *any* continuous running coupling profile (monotonic, non-monotonic, IR-free, or crossover) satisfying
$$\sup_{k > 0} \alpha_Y(k^2) \le \alpha_c = \frac{\pi}{3 q_{\mathrm{eff}}}.$$
Assume zero bare mass and **either** (i) finite energy $x\Sigma' \in L^2((0,\infty), dx)$ with $\Sigma(x) \to 0$ as $x \to \infty$, **or** (ii) a finite UV cutoff $\Lambda$ with the zero-bare-mass boundary condition $(x\Sigma(x))'|_{x=\Lambda^2} = 0$. Then the unique regular ($\Sigma(0)$ finite) solution of the quenched Landau-gauge ladder gap equation is $\Sigma(x) \equiv 0$. (This excludes chiral condensation within the quenched ladder truncation; it does not exclude non-condensate UV-threshold shifts or higher-order radiative contributions to $m_H^2$.)

*Proof (infinite-cutoff finite-energy case (i)).* From $\Sigma(x) \to 0$ and $x\Sigma' \in L^2((0,\infty), dx)$, Cauchy–Schwarz gives $|\Sigma(x)| = \bigl|\int_x^\infty \Sigma'(t)\,dt\bigr| \le x^{-1/2}\bigl(\int_x^\infty t^2(\Sigma')^2\,dt\bigr)^{1/2} = o(x^{-1/2})$, and from the integral equation $|x^2\Sigma'(x)| \le \frac{1}{4}\int_0^x |\Sigma(y)|\,dy = o(x^{1/2})$, so the UV boundary term $x^2\Sigma'(x)\Sigma(x) \to 0$ as $x \to \infty$ (and vanishes as $O(x)$ at $x = 0$ by IR regularity). Multiplying $-\frac{d}{dx}(x^2 \Sigma') = \lambda(x)\frac{x\Sigma}{x+\Sigma^2}$ by $\Sigma(x)$ and integrating by parts over $(0,\infty)$ gives
$$\int_0^\infty x^2 (\Sigma'(x))^2\, dx = \int_0^\infty \lambda(x)\,\frac{x\,\Sigma^2(x)}{x + \Sigma^2(x)}\, dx.$$
Suppose for contradiction that $\Sigma \not\equiv 0$. Since $\lambda(x) \le \frac{1}{4}$ everywhere and $\frac{x}{x + \Sigma^2(x)} < 1$ strictly on the non-empty open set where $\Sigma(x) \neq 0$, we obtain the strict inequality
$$\int_0^\infty x^2 (\Sigma'(x))^2\, dx < \frac{1}{4}\int_0^\infty \Sigma^2(x)\, dx.$$
On the other hand, expanding $0 \le \int_0^\infty \bigl(x\Sigma'(x) + \frac{1}{2}\Sigma(x)\bigr)^2 dx = \int_0^\infty x^2(\Sigma')^2 dx - \frac{1}{4}\int_0^\infty \Sigma^2 dx$ yields the sharp 1D Hardy inequality $\int_0^\infty x^2(\Sigma')^2 dx \ge \frac{1}{4}\int_0^\infty \Sigma^2 dx$, a contradiction. Therefore $\Sigma(x) \equiv 0$ identically. $\square$

*(Necessity of the hypothesis — infinite-energy counterexample: Without requiring $x\Sigma' \in L^2$ or a finite cutoff, $\Sigma \equiv 0$ is **not** the only solution. For constant $\alpha = 0.8\,\alpha_c$, i.e. $\lambda_* = 1/5$, zero bare mass, and no UV cutoff, the regular solution with $\Sigma(0) = 1$ stays strictly positive ($\Sigma \ge 2.75\times 10^{-3}$ on $[0, 10^{10}]$), satisfies the integral equation (verified in `verify.py` to `2.34e-8` at $x=0$ and `3.21e-7` relative error at $x=1$), and decays asymptotically as $x^{-p_-}$ with $p_- = (1 - \sqrt{1 - 4\lambda_*})/2 = (1 - \sqrt{0.2})/2 \approx 0.27639320$ (numerical log-slope `-0.27638520` at $x=10^{10}$). Because $2p_- \approx 0.552786 < 1$, its energy integral diverges as $\int_0^X x^2(\Sigma')^2\,dx \propto X^{0.447214}$ (`1.280` at $X=10^2$ vs. `1.290e4` at $X=10^{10}$).)*

*(Remark on finite UV cutoff case (ii): Expanding $0 \le \int_0^{\Lambda^2} \bigl(x\Sigma'(x) + \frac{1}{2}\Sigma(x)\bigr)^2 dx$ and integrating $\int_0^{\Lambda^2} x\Sigma\Sigma'\,dx = \bigl[\frac{1}{2}x\Sigma^2\bigr]_0^{\Lambda^2} - \frac{1}{2}\int_0^{\Lambda^2}\Sigma^2\,dx$ gives the exact finite-cutoff Hardy inequality with a **minus** boundary term:*
$$\int_0^{\Lambda^2} x^2(\Sigma'(x))^2\, dx \ge \frac{1}{4}\int_0^{\Lambda^2} \Sigma^2(x)\, dx - \frac{1}{2}\Lambda^2 \Sigma(\Lambda^2)^2.$$
*(An earlier draft printed $+\frac{1}{2}\Lambda^2\Sigma(\Lambda^2)^2$, which is violated by a nonzero constant $\Sigma(x) = c$, giving $0 \ge +\frac{3}{4}\Lambda^2 c^2$, whereas the true inequality gives $0 \ge -\frac{1}{4}\Lambda^2 c^2$.) Completing the uniqueness argument requires the zero-bare-mass UV boundary condition $(x\Sigma(x))'|_{x=\Lambda^2} = 0$, i.e. $\Lambda^2\Sigma'(\Lambda^2) = -\Sigma(\Lambda^2)$ (which follows directly by differentiating the finite-cutoff integral equation at $x = \Lambda^2$). Substituting this into the integration-by-parts boundary term gives $-\bigl[x^2\Sigma'(x)\Sigma(x)\bigr]_0^{\Lambda^2} = +\Lambda^2\Sigma(\Lambda^2)^2$, so*
$$\int_0^{\Lambda^2} \lambda(x)\frac{x\,\Sigma^2(x)}{x+\Sigma^2(x)}\, dx = \Lambda^2\Sigma(\Lambda^2)^2 + \int_0^{\Lambda^2} x^2(\Sigma'(x))^2\, dx \ge \frac{1}{4}\int_0^{\Lambda^2} \Sigma^2(x)\, dx + \frac{1}{2}\Lambda^2\Sigma(\Lambda^2)^2 \ge \frac{1}{4}\int_0^{\Lambda^2} \Sigma^2(x)\, dx.$$
*Since $\lambda(x) \le 1/4$ and $x/(x+\Sigma^2) < 1$ wherever $\Sigma \neq 0$, any nontrivial $\Sigma$ makes the left-hand side strictly smaller than $\frac{1}{4}\int_0^{\Lambda^2}\Sigma^2\,dx$, a contradiction; hence $\Sigma \equiv 0$ uniquely. $\square$)*

### 2.2 Exhaustive SM Hypercharge Bilinear Spectrum (All 15 Weyl Pairs)

For the Standard Model Weyl spectrum $Q_L (3,2,+\frac{1}{6})$, $u_R^c (\bar 3,1,-\frac{2}{3})$, $d_R^c (\bar 3,1,+\frac{1}{3})$, $L_L (1,2,-\frac{1}{2})$, $e_R^c (1,1,+1)$ (reproducing $b_Y^{\mathrm{SM}} = \frac{41}{6}$, $b_1^{\mathrm{GUT}} = \frac{41}{10}$), exact enumeration of all $\binom{5+1}{2} = 15$ Lorentz-scalar pairs identifies **6 attractive** and **9 repulsive** channels under pure $U(1)_Y$ exchange:

| Pair $(\psi_1 \psi_2)$ | $SU(3)_c \times SU(2)_L \times U(1)_Y$ | $q_{\mathrm{eff}} = -Y_1 Y_2$ | $\alpha_c = \pi/(3q_{\mathrm{eff}})$ | Symmetry breaking / Higgs relation |
|---|---|---:|---:|---|
| $u_R^c e_R^c$ | $(\bar 3, 1, +1/3)$ | $+2/3$ | $\pi/2 \approx 1.570796$ | Strongest! Color-triplet leptoquark; zero QCD exchange |
| $L_L e_R^c$ ($\sim \bar L_L e_R$) | $(1, 2, +1/2)$ | $+1/2$ | $2\pi/3 \approx 2.094395$ | **Higgs quantum numbers**; breaks $SU(2)_L \times U(1)_Y \to U(1)_{\mathrm{em}}$ |
| $u_R^c d_R^c$ | $(\bar 3 \oplus 6, 1, -1/3)$ | $+2/9$ | $3\pi/2 \approx 4.712389$ | Diquark (QCD-assisted in $\bar 3$) |
| $d_R^c L_L$ | $(\bar 3, 2, -1/6)$ | $+1/6$ | $2\pi \approx 6.283185$ | Leptoquark doublet |
| $Q_L u_R^c$ ($\sim \bar Q_L u_R$) | $(1 \oplus 8, 2, -1/2)$ | $+1/9$ | $3\pi \approx 9.424778$ | **Top-Higgs channel** ($4.5\times$ weaker than $\bar L_L e_R$) |
| $Q_L L_L$ | $(3, 1 \oplus 3, -1/3)$ | $+1/12$ | $4\pi \approx 12.566371$ | Leptoquark |

The remaining 9 pairs ($Q_L Q_L, Q_L d_R^c, Q_L e_R^c, u_R^c u_R^c, u_R^c L_L, d_R^c d_R^c, d_R^c e_R^c, L_L L_L, e_R^c e_R^c$) are repulsive ($-Y_1 Y_2 < 0$). Notably, at the putative large-$N_f$ SM pole $\alpha_Y^* = 3\pi/2 \approx 4.712389$ (for $N_{\mathrm{eff}} = \frac{1}{2}\sum_{\mathrm{Weyl}} Y^2 = 5$), both $u_R^c e_R^c$ ($\alpha_Y^*/\alpha_c = 3$) and $\bar L_L e_R$ ($\alpha_Y^*/\alpha_c = 9/4$) are strongly **supercritical**, while the top channel $\bar Q_L u_R$ ($\alpha_Y^*/\alpha_c = 1/2$) remains **subcritical**!

### 2.3 Supercritical Continuum Instability, Finite-Window Condensation & UV-Finite $\delta m_H^2[\Sigma]$

If $\alpha_Y(k^2)$ crosses over at $k = \Lambda$ to a strictly supercritical UV plateau $\alpha_* > \alpha_c$ persisting to $\Lambda_{\mathrm{UV}} \gg \Lambda$, the UV linearized ODE yields oscillatory behavior $\Sigma(x) \simeq C x^{-1/2}\sin\bigl(\frac{\omega}{2}\ln(x/x_0) + \delta\bigr)$ with $\omega = \sqrt{\alpha_*/\alpha_c - 1} > 0$. The IR crossover fixes $\delta$, while the zero-bare-mass UV boundary condition $\frac{d}{dx}(x\Sigma(x))|_{\Lambda_{\mathrm{UV}}^2} = 0$ quantizes the ground state at the Miransky scale:
$$\Sigma(0) \simeq \Lambda_{\mathrm{UV}} \exp\!\left(-\frac{\pi}{\sqrt{\alpha_*/\alpha_c - 1}} + c_{\mathrm{IR}}\right).$$
Therefore, taking $\Lambda_{\mathrm{UV}} \to \infty$ at fixed $\alpha_* > \alpha_c$ forces $\Sigma(0)/\Lambda \to \infty$ (verified numerically in Sec. 4); a finite dynamical scale $\Sigma_0 \lesssim \Lambda$ requires either (a) tuning $\alpha_*(\Lambda_{\mathrm{UV}}) \to \alpha_c^+$, or (b) restricting supercriticality to a **temporary** finite energy window $[\Lambda_1, \Lambda_2]$ around $\Lambda$ (which models a transient supercritical epoch rather than a genuine UV fixed point persisting to $\Lambda_{\mathrm{UV}} \to \infty$).

Once a dynamical mass $\Sigma(k^2)$ forms, a complex scalar $H$ coupled via $-y_f (H \bar f_L f_R + \mathrm{h.c.})$ receives:
1. A direct symmetry-breaking tadpole $t_H = y_f \langle\bar f_L f_R\rangle_\mu = -\frac{N_c y_f(\mu)}{4\pi^2}\int_0^{\mu^2} \frac{y\Sigma(y)}{y+\Sigma^2(y)}\, dy$ (RG-invariant product $y_f(\Lambda)\langle\bar f_L f_R\rangle_\Lambda = y_f(\Sigma_0)\langle\bar f_L f_R\rangle_{\Sigma_0} \sim y_f(\Sigma_0)\Sigma_0^3$).
2. A dressed-fermion squared-mass shift (subtracting the massless $\Sigma=0$ scale-invariant piece):
$$\delta m_H^2[\Sigma] = \frac{N_c y_f^2}{8\pi^2} I_H[\Sigma], \qquad I_H[\Sigma] \equiv \int_0^{\Lambda_{\mathrm{UV}}^2} dx\,\frac{\Sigma(x)^2\bigl(2x + \Sigma(x)^2\bigr)}{\bigl(x + \Sigma(x)^2\bigr)^2}.$$
For a **constant** fermion mass $\Sigma(x) = m$, SymPy yields exactly
$$I_H[m] = m^2\left[2\ln\!\left(\frac{\Lambda_{\mathrm{UV}}^2 + m^2}{m^2}\right) - \frac{\Lambda_{\mathrm{UV}}^2}{\Lambda_{\mathrm{UV}}^2 + m^2}\right] = 2m^2\ln\frac{\Lambda_{\mathrm{UV}}^2}{m^2} - m^2 + \mathcal{O}(m^4/\Lambda_{\mathrm{UV}}^2),$$
which is logarithmically UV-divergent. In sharp contrast, for a **dynamical** Miransky mass at $\alpha_* \to \alpha_c^+$ where $\Sigma(x) \sim \Sigma_0^2/\sqrt{x}$ (up to logs), the integrand scales as $2\Sigma_0^4 / x^2$, making $I_H[\Sigma] = c_H \Sigma_0^2$ **strictly UV-finite** (zero $\ln\Lambda_{\mathrm{UV}}$ divergence!) and directly of order $\Sigma_0^2$ — hence $\delta m_H^2 = \mathcal{O}(N_c y_f^2 \Lambda^2 / (8\pi^2))$ whenever $\Sigma_0 \sim \Lambda$.

### 2.4 Exact Gauged-NJL Critical Parabola

Adding a four-fermion interaction $\Sigma_{\mathrm{NJL}} = \frac{g_{\mathrm{NJL}}}{\Lambda^2}\int_0^{\Lambda^2} \frac{y\Sigma(y)}{y+\Sigma^2(y)}\, dy$ (modeling a Yukawa-induced $H$-exchange kernel $g_{\mathrm{NJL}} \propto y_f^2$) leaves the bulk ODE unchanged while modifying the UV boundary condition at $x = \Lambda^2$ to $\frac{x\Sigma'(x)}{\Sigma(x)}\big|_{\Lambda^2} = -\frac{\lambda}{g_{\mathrm{NJL}} + \lambda}$. Matching to the linearized UV exponent $\frac{-1+\eta}{2}$ with $\eta = \sqrt{1 - \alpha_*/\alpha_c}$ and $\lambda = (1-\eta^2)/4$ yields (verified symbolically):
$$g_{\mathrm{NJL}}^c(\alpha_*) = \frac{1}{4}\left(1 + \sqrt{1 - \frac{\alpha_*}{\alpha_c}}\right)^2, \qquad 0 \le \alpha_* \le \alpha_c.$$
This reproduces pure NJL ($g_{\mathrm{NJL}}^c(0) = 1$) and pure gauge criticality ($g_{\mathrm{NJL}}^c(\alpha_c) = 1/4$), showing that even a subcritical hypercharge fixed point $\alpha_* < \alpha_c$ triggers condensation if $g_{\mathrm{NJL}} > g_{\mathrm{NJL}}^c(\alpha_*)$.

---

## 3. Theorem 3 — Gauge-Condensate OPE, Savvidy Potential & Large-$N_f$ Abelian Status

### 3.1 Exact Fock–Schwinger $O(B^2)$ Cancellation at $m_H = 0$ vs. Constant-$B$ Landau Shift

Consider a complex Higgs scalar of hypercharge $Y_H = 1/2$ in a constant Euclidean Abelian background field $B_{\mu\nu}$ (charge $e \equiv g_Y Y_H$). Expanding the exact Schwinger proper-time propagator
$$D(k; B) = \int_0^\infty \frac{ds}{\sqrt{\det\cos(esB)}}\exp\!\left[-s m_H^2 - k_\mu \left(\frac{\tan(esB)}{eB}\right)_{\mu\nu} k_\nu\right]$$
to order $O(e^2 B^2)$ and applying the Lorentz-invariant vacuum average $\langle B_{\mu\nu} B_{\rho\sigma}\rangle = \frac{1}{12}(\delta_{\mu\rho}\delta_{\nu\sigma} - \delta_{\mu\sigma}\delta_{\nu\rho})\langle B^2\rangle$ yields $\langle (B_{\mu\rho}k_\mu)^2\rangle = \frac{1}{4}k^2\langle B^2\rangle$ and hence (verified exactly in SymPy):
$$\langle D^{(2)}(k; B)\rangle = e^2\langle B^2\rangle \int_0^\infty ds\, e^{-s(k^2+m_H^2)}\left(-\frac{1}{4}s^2 + \frac{1}{12}s^3 k^2\right) = -\frac{e^2 m_H^2 \langle B_{\mu\nu} B^{\mu\nu}\rangle}{2(k^2 + m_H^2)^4}.$$
Inverting gives the inverse-propagator shift
$$\Delta\Pi_H(k^2)\Big|_{O(g_Y^2 B^2)} = \frac{g_Y^2 Y_H^2 m_H^2}{2(k^2 + m_H^2)^2}\langle B_{\mu\nu} B^{\mu\nu}\rangle \xrightarrow{\;m_H \to 0\;} 0 \text{ identically!}$$
At $m_H = 0$, the exact proper-time cancellation $-\frac{1}{4}\cdot 2 + \frac{1}{12}\cdot 6 = 0$ kills the leading $O(g_Y^2)$ gauge-condensate contribution to the Higgs propagator; nonvanishing $\langle B^2\rangle$ contributions at $m_H = 0$ enter only at higher loop order (e.g., $O(g_Y^4 \langle B^2\rangle / [(4\pi)^2 k^2])$, suppressed as $\Lambda^4/k^2$ in the UV and peaking at $\mathcal{O}(g_Y^4(\Lambda)\Lambda^2/(4\pi)^2)$ at $k \sim \Lambda$).

**Contrast with a Lorentz-breaking constant magnetic background $B$:** For a single complex scalar of hypercharge $Y_H$ (charge $e \equiv Y_H g_Y$) in a constant Euclidean magnetic field $B$, the 1-loop Schwinger effective potential is
$$V_1^{\mathrm{complex}}(B, m^2) = -\frac{1}{16\pi^2}\int_0^\infty \frac{ds}{s^3} e^{-s m^2}\left(\frac{eBs}{\sinh(eBs)} - 1 + \frac{(eBs)^2}{6}\right).$$
Differentiating with respect to $m^2$ yields the change in the coincident charged-scalar propagator $G_B(0) - G_0(0)$ (strictly **negative** for $eB > 0$ because $u/\sinh u < 1$ for all $u > 0$):
$$G_B(0) - G_0(0) = \frac{1}{16\pi^2}\int_0^\infty \frac{ds}{s^2} e^{-s m^2}\left(\frac{eBs}{\sinh(eBs)} - 1\right) \xrightarrow{\;m \to 0\;} -\frac{eB}{16\pi^2}\int_0^\infty \frac{1 - u/\sinh u}{u^2}\, du = -\frac{\ln 2}{16\pi^2}\, Y_H g_Y B < 0,$$
where the integral equals $\ln 2$ analytically (via $-\lim_{\epsilon\to 0} 2(1 - 2^{-\epsilon})\Gamma(\epsilon)\zeta(\epsilon) = -2(\ln 2)(-\tfrac{1}{2}) = \ln 2$, verified to error $1.28\times 10^{-44}$ at 80 dps in `mpmath` and cross-checked with a UV-regulated proper-time integral). For an $SU(2)_L$ Higgs doublet $H = (H_1, H_2)^T$ with quartic potential $V = \lambda_H (H^\dagger H)^2 = \lambda_H (|H_1|^2 + |H_2|^2)^2$, expanding around a background $H = (\bar H_1, \bar H_2)^T$ gives the quadratic fluctuation terms $\lambda_H\bigl[(4|\bar H_1|^2 + 2|\bar H_2|^2)|\delta H_1|^2 + (4|\bar H_2|^2 + 2|\bar H_1|^2)|\delta H_2|^2 + \cdots\bigr]$ (Wick factor $4 + 2 = 6$, equivalently $\frac{1}{2}\operatorname{Tr}_{\mathrm{real}}\mathcal{M}^2(H) = 2m_H^2 + 6\lambda_H H^\dagger H$). Since both complex components share hypercharge $Y_H = 1/2$, the resulting UV- and IR-finite squared-mass shift at $H = 0, m_H = 0$ is **negative** for $\lambda_H > 0, Y_H g_Y B > 0$:
$$\delta m_H^2\Big|_{m_H=0,\,\text{const }B} = 6\lambda_H\bigl(G_B(0) - G_0(0)\bigr) = -\frac{3\lambda_H \ln 2}{8\pi^2}\, Y_H g_Y B < 0 \qquad (\lambda_H > 0,\; Y_H g_Y B > 0).$$
*(For a single complex scalar with $V = \lambda|\phi|^4$, the Wick factor is $4$, giving $-\frac{\lambda\ln 2}{4\pi^2} eB$.)*

### 3.2 Exact Savvidy Magnetic Effective Potential Criterion

In the RG-improved effective potential $V_{\mathrm{eff}}(B) = \frac{B^2}{2 g_Y^2(\sqrt{B})}$ (canonical rescaling $B_{\mathrm{can}} = B/g_Y$, where $B$ has mass dimension $2$), SymPy verifies:
$$\frac{d V_{\mathrm{eff}}}{dB} = \frac{B}{g_Y^2(\sqrt{B})}\left(1 - \frac{\beta(g_Y)}{2 g_Y}\right), \qquad \beta(g_Y) \equiv \frac{dg_Y}{d\ln\mu}.$$
- **Absence of a negative-energy magnetic vacuum in the RG-improved action:** For every positive running coupling $g_Y^2(\mu) > 0$, $V_{\mathrm{eff}}(B) \ge 0 = V_{\mathrm{eff}}(0)$ for all $B$, so no magnetic condensate can lower the vacuum energy below $B = 0$ in the RG-improved action (unlike asymptotically free Yang–Mills, where $b < 0$ drives $1/g^2 < 0$ below $\Lambda_{\mathrm{YM}}$).
- **Metastability threshold:** If $\max_\mu \beta(g_Y)/g_Y < 2$, $V_{\mathrm{eff}}(B)$ is strictly increasing for all $B > 0$ (not even a metastable minimum exists). If $\beta(g_Y)/g_Y$ exceeds $2$ transiently in the crossover and returns to $0$ at $g_Y = g_*$, a metastable local minimum $B_2 \sim \Lambda^2$ appears with $V_{\mathrm{eff}}(B_2) > 0$ and $V_{\mathrm{eff}}(B) \simeq B^2/(2g_*^2) \to +\infty$ as $B \to \infty$.

### 3.3 Exact Large-$N_f$ $U(1)$ Resummation and Unitarity/Smoothing Status

At leading order in $1/N_f$ (`arXiv:1709.02354`, `arXiv:1903.02568`, `arXiv:1708.00437`), with $A = N_f \alpha/\pi$ and $F_1(A) = \int_0^{A/3} I_1(u)\, du$, we prove symbolically and to 80-dps Arb precision:
- The leading singularity at $u = 5/2$ ($A = 15/2$) has exact residue $\lim_{u \to 5/2^-}(5/2 - u) I_1(u) = -\frac{7}{15\pi^2}$, hence $1/r = \frac{15\pi^2}{7} = 21.14915228804856\ldots$ (`flint.arb` at 80 dps).
- The Taylor coefficients $c_n^{(1)}$ of $\beta_{\mathrm{QED}}^{(1)}(K) = \frac{K^2}{2}\sum_{n=1}^\infty c_n^{(1)} K^n$ match the exact 5-loop rational/zeta values of `arXiv:1903.02568` Eqs. (144)–(148) to $< 10^{-70}$ and are evaluated through $n = 24$ (see Theorem 4).
- The finite part gives $A^* = \frac{15}{2} - C_0 e^{-15\pi^2 N_f / 7}$ with $C_0 = 0.011718089977\ldots$ (confirming `arXiv:1709.02354` line 296), driving the fermion mass anomalous dimension $\gamma_m^*(A^*) \approx \frac{e^{15\pi^2 N_f / 7}}{2\pi^2 N_f C_0}$ to $6.6187\times 10^9$ ($N_f=1$) and $7.2718\times 10^{45}$ ($N_f=5$), catastrophically violating the conformal unitarity bound $\gamma_m \le 2$ for every $N_f \ge 1$.
- Furthermore, integrating the Alanne–Blasi–Dondi (`arXiv:1905.08709`) self-consistency ODE $\partial_x \mathcal{F}^{(1)} = x^{-2}\omega^{(1)}\bigl(4 - x(\frac{2}{3} + \mathcal{F}^{(1)}/N_f)\bigr)$ (Sec. 4) completely removes the $A = 15/2$ singularity and leaves strictly positive linear UV scaling $\beta(\alpha) \sim a \alpha$ with no UV fixed point.
- We also verify `hep-ph/0405183` Eq. (292) numerically at 80 dps: $I(e^2 \to \infty) = \frac{1}{6}\int_0^\infty s^2 K_2(2\sqrt{s})\, ds = \frac{1}{2}$ (error $< 10^{-35}$).

---

## 4. Theorem 4 — Slurm-Verified C++17 + Python/SciPy/Arb Numerical Suite

All heavy numerical computations were compiled (`g++ 14.3.0 -O3 -std=c++17 -Wall -Wextra -Werror`, zero warnings) and executed on a CPU compute node (Slurm Job `63966605`, `ExitCode 0:0`, walltime `00:00:26`, `0` bytes stderr). Deterministic single-core verification is provided by `verify.sh`.

### 4.1 C++17 Schwinger–Dyson Solver (`sd_hypercharge.cpp`)

The solver discretizes $s = \ln(k^2/x_{\min})$ with an exact $O(N)$ composite-trapezoidal prefix/suffix decomposition, checking fixed-point residual, the exact integral/ODE UV Ward identity $x_{\max}\Sigma'(x_{\max}) = -\frac{1}{x_{\max}}\int_0^{x_{\max}} \lambda(y)\frac{y\Sigma(y)}{y+\Sigma^2(y)}\, dy$, grid convergence across $N = 128, 256, 512, 1024$, and independent cross-checking against Python/NumPy:

1. **Miransky ladder QED (`miransky_ladder_qed`, $N=512$, $x\in[10^{-16},1]$):** All `6/6` couplings ($\alpha/\alpha_c \in \{1.05, 1.10, 1.15, 1.25, 1.50, 2.00\}$) converge to residual $\le 9.98\times 10^{-13}$ with Ward UV error `0.000235`–`0.000736`. The Miransky shift $\ln(\Lambda_{\mathrm{UV}}/\Sigma_0) - \pi/\omega$ stabilizes cleanly (`-1.7195` at $1.05$, `-1.6961` at $1.10$, `-1.6813` at $1.15$, `-1.6572` at $1.25$, `-1.6107` at $1.50$, `-1.5482` at $2.00$), while the dressed-fermion Higgs mass coefficient $I_H[\Sigma]/\Sigma_0^2 = 3.9087, 3.7379, 3.5820, 3.3079, 2.7810, 2.1076$ remains strictly $\mathcal{O}(1)$ and UV-finite (compared with constant-mass $48.32, 31.95, 24.72, 17.50, 10.34, 5.49$).
2. **Subcritical Hardy vanishing-condensate check (`crossover_subcritical_hardy`, $\alpha_*/\alpha_c \in \{0.50, 0.80, 0.95, 0.99\}$):** Starting from seed $0.1\Lambda$ with $\Lambda_{\mathrm{UV}} = 10^4\Lambda$, all `4/4` runs have linearized spectral radius $\rho = 0.4595, 0.7352, 0.8730, 0.9098 < 1$ and collapse to $\Sigma(0)/\Lambda \in [1.01\times 10^{-18}, 1.41\times 10^{-18}]$.
3. **Supercritical UV plateau instability (`crossover_supercritical_plateau`):** At $\alpha_*/\alpha_c = 1.50$, increasing $\Lambda_{\mathrm{UV}}/\Lambda$ by $1000\times$ ($10^2, 10^3, 10^4, 10^5$) drives $\Sigma(0)/\Lambda = 5.5245, 58.8042, 588.7518, 5888.5130$, holding $\Sigma(0)/\Lambda_{\mathrm{UV}} = 0.055245, 0.058804, 0.058875, 0.058885$ fixed (approaching pure ladder QED `0.058885142` to 6 significant digits; analogously `0.00979438` vs. `0.00979443` at $\alpha_*/\alpha_c = 1.25$). All `7/7` converge to residual $\le 9.81\times 10^{-13}$ and Ward error $\le 5.29\times 10^{-4}$.
4. **Finite-window supercritical crossover (`crossover_finite_window`, $\Lambda_1 = \Lambda$):** All `6/6` converge to residual $\le 9.99\times 10^{-13}$ and Ward error `0.000444`–`0.000564`. For $(r_0, \Lambda_2) = (2.5, 10\Lambda)$, increasing $\Lambda_{\mathrm{UV}}$ by $10\times$ ($10^4 \to 10^5$) leaves $\Sigma(0)/\Lambda = 1.875808 \to 1.875868$ (rel. diff `3.21e-5`) and $I_H[\Sigma]/\Sigma_0^2 = 2.596027 \to 2.596030$ (rel. diff `1.17e-6`) invariant, while the constant-mass control grows logarithmically (`33.325 -> 42.535`). For $(r_0, \Lambda_2) = (2.0, 10\Lambda)$, $\Sigma(0)/\Lambda = 0.082299 \to 0.082670$ and $I_H[\Sigma]/\Sigma_0^2 = 10.509489 \to 10.493013$ (`45.831 -> 55.023` constant mass).
5. **Unquenched vacuum-polarization screening (`unquenched_screening_ac`, $N=1024, x\in[10^{-16},1]$):** Linearized critical bare couplings increase monotonically with screening: $\alpha_c^{\mathrm{unq}}(N_{\mathrm{eff}}) = 1.071991$ ($N_{\mathrm{eff}}=0$, `1.0237x` quenched, matching the finite-box Miransky shift $1 + \pi^2/\ln^2(10^8) \approx 1.029$), $2.296737$ ($N_{\mathrm{eff}}=1$, `2.1932x`), $3.743223$ ($N_{\mathrm{eff}}=2$, `3.5745x`), and $13.033227$ ($N_{\mathrm{eff}}=5$, `12.4458x`). *(Honest numerical note: in the single auxiliary nonlinear test run at $N_{\mathrm{eff}}=5$, $\alpha_0 = 1.2\alpha_c^{\mathrm{unq}} = 15.64$, fixed-point Picard mixing oscillated with residual `0.0789` and $\Sigma(0)=-0.107$; the linearized bisection threshold $\alpha_c^{\mathrm{unq}}$ is unaffected and exact, while $N_{\mathrm{eff}} = 0,1,2$ nonlinear runs all converged to residual $\le 9.86\times 10^{-13}$.)*
6. **Gauged-NJL critical parabola (`gauged_njl_critical_line`, $N=1024, x\in[10^{-24},1]$):** Across all 6 points $\alpha_*/\alpha_c \in \{0, 0.25, 0.50, 0.75, 0.90, 0.99\}$, numerical bisection matches $g_{\mathrm{NJL}}^c = \frac{1}{4}(1+\sqrt{1-\alpha_*/\alpha_c})^2$ to maximum relative error **`7.123e-4`** (`0.302715` vs. `0.302500` at $0.99$; `0.999757` vs. `1.0` at $0$).
7. **Grid convergence (`grid_convergence`, $N=128, 256, 512, 1024$):** For the finite-window $(r_0=2, \Lambda_2=10)$ case, $\Sigma(0)/\Lambda = 0.147789 \to 0.101357 \to 0.086414 \to 0.082299$ and Ward error drops `0.035073 -> 0.007765 -> 0.001830 -> 0.000444` (factor $\sim 4\times$ per doubling, exact second-order $O(h^2)$ convergence).
8. **SM hypercharge channels at $\alpha_Y^* = 3\pi/2$ (finite-window $\Lambda_1=\Lambda, \Lambda_2=10\Lambda$):** Only `u_R^c e_R^c` ($\rho = 1.5019$, $\Sigma_0/\Lambda = 3.2119$, $I_H/\Lambda^2 = 20.8283$) and `L_L e_R^c` ($\rho = 1.1264$, $\Sigma_0/\Lambda = 1.1477$, $I_H/\Lambda^2 = 4.3190$) condense; `u_R^c d_R^c` ($\rho=0.5006$), `d_R^c L_L` ($\rho=0.3755$), `Q_L u_R^c` ($\rho=0.2503$), and `Q_L L_L` ($\rho=0.1877$) all collapse to $\le 3.22\times 10^{-18}$.
9. **Independent Python/NumPy cross-check (`xcheck_py_cpp`):** C++17 vs. Python relative differences are `7.841e-13` (Miransky $r=1.5$, $\Sigma_0$), `2.615e-13` (finite-window $r_0=2.0$, $\Sigma_0$), and `4.668e-10` ($I_H[\Sigma]/\Sigma_0^2$, limited by 10-digit JSON formatting).

### 4.2 SM Hypercharge RG, LS+Higgs RG & Alanne–Blasi–Dondi Self-Consistency ODE

1. **SM hypercharge running (`arXiv:1307.3536` 1–3 loop coefficients, $M_t = 173.1\text{ GeV}$, $g_Y(M_t)=0.35830$):** Exact 1-loop Landau pole $\log_{10}(\Lambda_L/\mathrm{GeV}) = 41.32669$, with crossing scales $\log_{10}(\mu/\mathrm{GeV}) = 41.0725$ ($u_R^c e_R^c$), $41.1360$ ($\bar L_L e_R$), $41.2420$ ($3\pi/2$), and $41.2843$ ($\bar Q_L u_R$). At 2 loops: $g_Y(M_{\mathrm{Pl}}) = 0.47664$, crossings shift down to `40.6395`, `40.6909`, `40.7672`, and `40.7903`. At 3 loops: $g_Y(M_{\mathrm{Pl}}) = 0.47667$; the negative pure-$g_1^8$ coefficient ($-388613/24000$) produces a spurious strong-coupling UV zero at $\alpha_Y = 4.8322$ ($g_Y = 7.7925$), already above both $\alpha_c^{(u_R^c e_R^c)} = 1.5708$ and $\alpha_c^{(\bar L_L e_R)} = 2.0944$.
2. **LS+Higgs coupled RG (`arXiv:1701.01453`, $N_c=10$):** At $\epsilon = 0.01$ ($\epsilon = 0.1$), ODE integration reproduces `eq:gW` Lambert-$W$ to `1.346e-15` (`8.801e-16`), `m2running` to `7.718e-13` (`9.668e-13`), and `mH2running` to `6.059e-13` (`8.073e-13`); massless drift is identically `0.0`. The UV-approach exponent $\theta = 6.0819\times 10^{-5}$ (`6.0819e-3`) lies orders of magnitude below the TSS finiteness threshold $2(1-\gamma_m^*) = 1.9958$ (`1.9579`).
3. **Alanne–Blasi–Dondi self-consistency ODE (`arXiv:1905.08709`, exact factor `scale = 2.0`):** Across $N_f \in \{1, 5, 10, 100\}$, all trajectories pass smoothly through $x = 7.5$ (`has_uv_zero = false`, $\min \beta(x)/x \ge 0.0687$) and approach the linear UV asymptotes $a_{\mathrm{scaling}} = 4.739377, 4.950967, 4.975907, 4.997631$ with $\tilde\gamma_m = -0.158723, -0.145650, -0.144219, -0.142990$ (matching `arXiv:1905.08709` L624 `-0.14` at $N_f = 100$).
4. **80-dps large-$N_f$ QED series (`large_nf_qed_arb_80dps`):** Taylor coefficients $c_1,\dots,c_5$ match `arXiv:1903.02568` Eqs. (144)–(148) to `1.030e-83`; signs through $n = 24$ are `+--++-++--+--+--++-++-++`; exact residue $r = 7/(15\pi^2) = 0.04728321903309096\ldots$, $1/r = 15\pi^2/7 = 21.14915228804863\ldots$, $C_0 = 0.01171808997659254\ldots$, $2C_{\mathrm{reg}} = 0.6110433564364376\ldots$, $\gamma_m^*(N_f=1) = 6.61871325\times 10^9$, $\gamma_m^*(N_f=5) = 7.27183648\times 10^{45}$.

---

## 5. Theorem 5 — Verbatim Primary-Source Errata and Audit Ledger

All source citations below were inspected directly from primary open-access arXiv LaTeX sources (downloaded to scratch during analysis and excluded from the repository):

| Source (file, line) | Verbatim printed claim | Verified exact result | Classification |
|---|---|---|---|
| `arXiv:1701.01453` (`art-FoF.tex`, L660, L597, L661) | `"the extra Yukawa couplings $y',\tilde y$ and $\tilde y'$ have 3  inequivalent fixed points."` | **Confirmed (not an erratum; prior "4th FP" claim withdrawn).** Exhaustive enumeration gives exactly **9 real solutions** forming **3 equivalence classes** under $\tilde y \leftrightarrow \tilde y'$ and sign flips $(y',\tilde y,\tilde y')\mapsto(s_1 y', s_2\tilde y, s_1 s_2\tilde y')$: (1) $(0,0,0)$ [size 1], (2) $(0,1/\sqrt{26},0)$ type [size 4], and (3) $(y'/g, \tilde y/g, \tilde y'/g) = (0.234432701418, 0.399081017239, -0.399081017239)$ type [size 4] (unique positive root of $20449 u^3 + 429\sqrt{78} u^2 - 1560 u - 12\sqrt{78} = 0$, residual $<10^{-70}$, all 3 Yukawa Jacobian eigenvalues positive, $\lambda_H$ discriminant $\Delta = -2.055889376 < 0$ so no real quartic FP). Table 2 restricts to $y'=\tilde y'=0$ and omits exchanged solutions. *(Note: the commented-out draft entry $(0,\sqrt{6/299},\sqrt{6/299})$ at L563/L584/L710 violates $\hat\beta_{y'}=0$.)* | **Confirmed (3rd class documented)** |
| `arXiv:1701.01453` (`art-FoF.tex`, L1148) | `"\lambda\_{\tilde{S}}"` | Minor LaTeX escaped-underscore typo in Appendix A potential (no physics impact). *(Prior typo entries for L907–908 `r^2 = x^2+y^2+z^2-t^2` and L984 `\epsilon^{2/\epsilon}` are **withdrawn** in Revision 2; see "Confirmed without error" below.)* | **Minor LaTeX typo** |
| `arXiv:1708.00437` (`artASSMv3.tex`, L614) | `"\beq 1 - \frac{2}{5} A_Y \simeq \exp\bigg[-\frac{45}{28\pi^2}(b_Y^{\rm SM} + \Delta b_Y + 0.4)\bigg]\eeq"` | Exact inversion of the paper's own L390 & L410 gives $\exp\!\left[-\frac{45\pi^2}{28}(b_Y^{\mathrm{SM}} + \Delta b_Y + 0.40736)\right]$: $\pi^2$ is in the **denominator** instead of the **numerator**, a factor of $\pi^4 \approx 97.409091$ error in the exponent! | **Major formula erratum** |
| `arXiv:1406.2337` (`finalv7.tex`, L508 vs. L519) | `"-\0{104}{171}\eps^2 +\0{2296}{3249}\eps^3+\frac{1387768}{1666737}\eps^4+ {\cal{O}}(\eps^4)"` | Wrong sign (`+` instead of `-`, L519 prints `-0.833\,\eps^4`, matching $-1387768/1666737 = -0.832626$) and wrong truncation remainder (`\mathcal{O}(\eps^4)` instead of `\mathcal{O}(\eps^5)`). | **Two typos in one line** |
| `arXiv:1406.2337` (`finalv7.tex`, L889–891) | `"\gamma_F=\frac{4 \eps}{19} +\frac{4048 \sqrt{23}-59711}{6859}\,\eps^2+{\cal O}(\eps^3)"` / `"The leading and subleading terms are both positive."` | $(4048\sqrt{23} - 59711)/6859 = -5.8751237780 < 0$ — **strictly negative**, contradicting `"both positive"`. | **Sign claim erratum** |
| `arXiv:1308.0025` (`archivev2.tex`, L253) | `"The remaining integral is finite for sufficiently large $n$ and $-1<\gamma_\mathrm{UV}<0$."` | Exact finiteness threshold is $n > 1/|\gamma_{\mathrm{UV}}| - 1$ (e.g., $n > 2$ at $\gamma_{\mathrm{UV}}=-1/3$, verified convergent at $n=2.5$: $I = -2.8504504170$). | **Exact sharpening** |
| `arXiv:1903.02568` (`LargeNf-Asymptotic.tex`, L189) | `"K_*^\text{np}=\frac{15}{2}-\exp\!\left[-\frac{15\pi^2}{7}\, N_f\right]"` | Omits the exact prefactor $C_0 = 0.011718089977$ (shifting $\ln(15/2 - K_*)$ by $\ln C_0 = -4.4466215$). | **Omitted prefactor** |
| `arXiv:1905.08709` (`draftv2.tex`, L582 vs. L624) | `"a_{\mathrm{QED}}\approx4.995"` (L582); `"\tilde{\gamma}_m\approx -0.14"` (L624) | With exact factor $2$ matching `F1'(x) = (2/9)I_1(x/3)`, $N=100$ gives $a_{\mathrm{QED}} = 4.997631$ and $\tilde\gamma_m = -0.142990 \approx -0.14$ (matching L624). | **Minor rounding check** |

*Confirmed without error (including Revision 2 withdrawals):* `arXiv:1701.01453` line 660 (3 inequivalent real Yukawa fixed points), lines 907–908 ($h_E(r)$ with $r^2 = x^2+y^2+z^2-t^2$ solves the real-time field equation $(-\partial_t^2 + \nabla^2)h_E + |\lambda|h_E^3 = 0$ identically under analytic continuation, and $E$ is the free mass scale defined on line 909 rather than a label for "Euclidean" — prior typo claim withdrawn), line 984 ($\epsilon^{2/\epsilon}$ is a perturbative power-counting order matching the paper's next sentence $\delta m^2 \sim (1000^{-1000}\Lambda)^2$ at $\epsilon = 1/1000$, not an instanton factor — prior typo claim withdrawn), all 8/8 rows of `tab:FP`, `sys:FPlamb`, `eq:gW`, `eq:gammam`, `m2running` (L854), `mH2running` (L862), `beta_{lH}` $g^4$ term, and Appendix A (L1126–1142); `arXiv:1708.00437` L410 finite part `0.611` (`0.611043`); `arXiv:1709.02354` L205 (`b = 18.48935555 - 5.26477969 C_R/C_G`, rounding to `18.49 - 5.26 C_R/C_G`), L290 (`G_1` matches L219 with ratio `1.0`), L296 (`C_0 = 0.0117180900`), and L301 (`1/(2\pi^2)` residue); `arXiv:1308.0025` L211, L249, and L292 (`a/b_0 = 8/7`); `hep-ph/0405183` L292 (`I(\infty) = 1/2`).

---

## 6. Exhaustive Enumeration of All 9 Real Yukawa Fixed Points (3 Equivalence Classes) in `arXiv:1701.01453`

For completeness, we record the exact algebraic proof used in Theorem 5 (verified in `verify.py`). Setting $r = N_F/N_c = 11/2$ and $y/g = \sqrt{6/13}$, the leading-$N_c$ beta functions for $(y', \tilde y, \tilde y')/g$ are:
$$\begin{aligned}
\hat\beta_{y'} &= \frac{11}{2} y'^3 + \frac{6}{13} y' + 2\sqrt{\frac{6}{13}}\,\tilde y\tilde y' + \frac{1}{2}y'(\tilde y^2 + \tilde y'^2) = 0,\\
\hat\beta_{\tilde y} &= \frac{11}{4}\left(\frac{6}{13} + y'^2 + 2\tilde y'^2\right)\tilde y + 11\sqrt{\frac{6}{13}}\,y'\tilde y' + 6\tilde y^3 - \frac{3}{2}\tilde y = 0,\\
\hat\beta_{\tilde y'} &= \frac{11}{4}\left(\frac{6}{13} + y'^2 + 2\tilde y^2\right)\tilde y' + 11\sqrt{\frac{6}{13}}\,y'\tilde y + 6\tilde y'^3 - \frac{3}{2}\tilde y' = 0.
\end{aligned}$$
*(Revision 1 correction: the cubic coefficients of $\tilde y^3$ and $\tilde y'^3$ are $r + \frac{1}{2} = \frac{11}{2} + \frac{1}{2} = 6$, matching `art-FoF.tex` lines 480–481 and `verify.py`; an earlier draft of this section printed $\frac{11}{2}$.)*

This system is covariant under the order-8 symmetry group $G$ generated by the exchange $\tilde y \leftrightarrow \tilde y'$ and the sign flips $(y', \tilde y, \tilde y') \mapsto (s_1 y', s_2 \tilde y, s_1 s_2 \tilde y')$ with $s_1, s_2 \in \{\pm 1\}$ (which preserve the phase-invariant product $y y' \tilde y \tilde y'$). Forming the two combinations $\tilde y'\hat\beta_{\tilde y} - \tilde y\hat\beta_{\tilde y'} = 0$ and $\tilde y\hat\beta_{\tilde y} - \tilde y'\hat\beta_{\tilde y'} = 0$ gives the exact factorizations:
$$-\frac{1}{26}(\tilde y - \tilde y')(\tilde y + \tilde y')\left(22\sqrt{78}\,y' - 13\tilde y\tilde y'\right) = 0,$$
$$\frac{1}{52}(\tilde y - \tilde y')(\tilde y + \tilde y')\left(143 y'^2 + 312(\tilde y^2 + \tilde y'^2) - 12\right) = 0.$$
- **Case 1 (asymmetric, $\tilde y \neq \pm\tilde y'$):** Substituting $P = \tilde y\tilde y' = \frac{22\sqrt{78}}{13}y'$ and $S = \tilde y^2 + \tilde y'^2 = \frac{12 - 143 y'^2}{312}$ into $\hat\beta_{y'} = 0$ yields $\frac{23}{624} y'(143 y'^2 + 564) = 0$. Since $143 y'^2 + 564 > 0$ for all real $y'$, the unique real solution is $y' = 0$, giving $P = 0$ and reducing to Case 2.
- **Case 2 ($\tilde y = 0$ or $\tilde y' = 0$):** Forces $y' = 0$, yielding $(0,0,0)$ (1 solution) and the 4 symmetry-related solutions $(0, \pm 1/\sqrt{26}, 0)$, $(0, 0, \pm 1/\sqrt{26})$.
- **Case 3 ($\tilde y' = +\tilde y \neq 0$):** Mapped bijectively to Case 4 by $(y', \tilde y') \mapsto (-y', -\tilde y')$.
- **Case 4 ($\tilde y' = -\tilde y \neq 0$):** Eliminating $\tilde y^2 = -\frac{11}{46}y'^2 + \frac{22\sqrt{78}}{299}y' + \frac{6}{299}$ in $\hat\beta_{y'} = 0$ yields
$$2\left(20449\, y'^3 + 429\sqrt{78}\, y'^2 - 1560\, y' - 12\sqrt{78}\right) = 0.$$
Among its three real roots ($-0.35795383$, $-0.06176057$, $+0.23443270$), the two negative roots give $\tilde y^2 < 0$ and only the positive root $y' = +0.234432701418$ gives $\tilde y^2 > 0$, yielding $(u, v, -v)$ and $(u, -v, v)$ with $v = 0.399081017239$ (together with $(-u, v, v)$ and $(-u, -v, -v)$ in Case 3: 4 solutions total).

Thus the one-loop system has **exactly 9 real solutions**, forming **exactly 3 equivalence classes** under $G$ (orbit sizes $1, 4, 4$):
1. **Class 1 (size 1):** $(0, 0, 0)$ (listed in Table 2 of `arXiv:1701.01453`).
2. **Class 2 (size 4):** $(0, \pm 1/\sqrt{26}, 0)$ and $(0, 0, \pm 1/\sqrt{26})$ (one representative listed in Table 2).
3. **Class 3 (size 4):** $(u, v, -v)$, $(u, -v, v)$, $(-u, v, v)$, $(-u, -v, -v)$ with $u = 0.234432701418$, $v = 0.399081017239$ (CP-invariant $yy'\tilde y\tilde y'/g^4 = -0.02536555 < 0$, strictly positive Yukawa Jacobian eigenvalues $+0.763811, +3.663110, +4.426921$). This is the **third** inequivalent fixed point counted on line 660 of `arXiv:1701.01453` (not a fourth). It does not appear in Table 2 because Table 2 restricts to $y' = \tilde y' = 0$ and $\hat\beta_{\lambda_H} = 4\bar\lambda_H^2 + 1.007689\,\bar\lambda_H + 0.191958 = 0$ has discriminant $\Delta = -2.055889376 < 0$ (no real Higgs-quartic fixed point). *(For reference, the commented-out draft point $(0, \sqrt{6/299}, \sqrt{6/299})$ in `art-FoF.tex` L563/L584/L710 gives $\hat\beta_{y'} = +0.027266 \neq 0$ and is not a solution of the full system.)* $\square$

---

## 7. Primary References

1. G. M. Pelaggi, F. Sannino, A. Strumia, and E. Vigiani, *Naturalness of asymptotically safe Higgs*, https://arxiv.org/abs/1701.01453 (`art-FoF.tex`).
2. G. Marques Tavares, M. Schmaltz, and W. Skiba, *Higgs mass naturalness and scale invariance in the UV*, Phys. Rev. D **89**, 015009 (2014), https://arxiv.org/abs/1308.0025 (`archivev2.tex`).
3. D. F. Litim and F. Sannino, *Asymptotic safety guaranteed*, JHEP **1412**, 178 (2014), https://arxiv.org/abs/1406.2337 (`finalv7.tex`).
4. G. M. Pelaggi, A. D. Plascencia, A. Salvio, F. Sannino, J. Smirnov, and A. Strumia, *Asymptotically Safe Standard Model Extensions?*, https://arxiv.org/abs/1708.00437 (`artASSMv3.tex`).
5. O. Antipin and F. Sannino, *Conformal Window 2.0: The Large $N_f$ Safe Story*, https://arxiv.org/abs/1709.02354 (`SafeLargeNf.tex`).
6. N. A. Dondi, G. V. Dunne, M. Reichert, and F. Sannino, *Analytic Coupling Structure of Large $N_f$ (Super) QED and QCD*, https://arxiv.org/abs/1903.02568 (`LargeNf-Asymptotic.tex`).
7. T. Alanne, S. Blasi, and N. A. Dondi, *A critical look at $\beta$-function singularities at large $N$*, https://arxiv.org/abs/1905.08709 (`draftv2.tex`).
8. D. Buttazzo et al., *Investigating the near-criticality of the Higgs boson*, JHEP **1312**, 089 (2013), https://arxiv.org/abs/1307.3536 (`artv2.tex`).
9. H. Gies and J. Jaeckel, *Renormalization flow of QED*, Phys. Rev. Lett. **93**, 110405 (2004), https://arxiv.org/abs/hep-ph/0405183 (`Sourcefinal.tex`).
10. M. Göckeler et al., *Is there a Landau pole problem in QED?*, Phys. Rev. Lett. **80**, 4119 (1998), https://arxiv.org/abs/hep-th/9712244; S. Kim, J. B. Kogut, and M.-P. Lombardo, *Gauged Nambu–Jona-Lasinio studies of the triviality of QED*, Phys. Rev. D **65**, 054015 (2002), https://arxiv.org/abs/hep-lat/0112009.
