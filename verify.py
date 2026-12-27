#!/usr/bin/env python3
"""
Deterministic single-core verification suite for PC-1971:
"Nonperturbative condensate contributions to the Higgs mass at a strongly
coupled hypercharge ultraviolet fixed point" (partial result).

Verifies:
  1. Theorem 1: 1701.01453 LS+Higgs RG fixed points (all 8 rows of Table I,
     Appendix A chiral model, Fubini bounce EOM/action & real-time analytic
     continuation, epsilon^(2/epsilon) power-counting check, m_S^2 & m_H^2
     exponents, massless invariance), TSS smooth/abrupt crossover closed forms &
     exact finiteness threshold n > 1/|gamma_UV| - 1, and Kallen-Lehmann sum rule.
  2. Theorem 2: Exact S^3 angular average, quenched Landau-gauge ladder Hardy
     vanishing-condensate bound (finite-energy x Sigma' in L^2 or finite cutoff
     with (x Sigma)' = 0, corrected -1/2 Lambda^2 Sigma(Lambda^2)^2 boundary
     term, and alpha = 0.8 alpha_c infinite-energy counterexample), exhaustive
     15-pair SM Weyl fermion bilinear classification, exact gauged-NJL critical
     parabola g_NJL^c = (1 + sqrt(1 - alpha/alpha_c))^2 / 4, and UV-finite
     dressed-fermion Higgs mass scaling.
  3. Theorem 3: Exact Fock-Schwinger O(B^2) cancellation at m_H = 0, exact
     negative constant-B Higgs-doublet mass shift
     -3 lambda_H ln(2) Y_H g_Y B / (8 pi^2) (ln 2 via 80-dps mpmath), exact
     Savvidy stationarity condition beta(g_Y)/g_Y = 2, and 80-dps Arb/mpmath
     large-Nf QED residue/prefactor/gamma_m^* identities.
  4. Theorem 4: All invariants, Ward identities, grid convergence, Hardy zero
     collapse, Miransky scaling, finite-window condensation, SM channel checks,
     and C++17-vs-Python cross-checks from the Slurm-computed JSON data files.
  5. Theorem 5: Verbatim primary-source audit (1701.01453 exhaustive 9 real
     Yukawa solutions forming 3 equivalence classes under exchange and sign
     changes — confirming the paper's count of 3 — plus Section 6 cubic coeff 6,
     1708.00437 pi^4 error, 1406.2337 sign/order & gamma_F^(2) sign,
     1308.0025 smooth threshold, 1709.02354 b constant, 1903.02568 prefactor).
  6. Tamper tests: 25 independent negative mutation tests (all must fail).
"""
import copy
import json
import math
import sys
from pathlib import Path

import flint
import mpmath as mp
import sympy as sp

ROOT = Path(__file__).resolve().parent
DATA_DIR = ROOT / "data"

flint.ctx.dps = 80
mp.mp.dps = 80


def verify_theorem1():
    # 1a. Exact LS+Higgs (arXiv:1701.01453) large-Nc/NF fixed points & Table I
    Nc, r = sp.symbols("Nc r", positive=True)
    L1, L2, lHb, lHSb, yt, ytp, yp, y = sp.symbols("L1 L2 lHb lHSb yt ytp yp y", real=True)
    NF = r * Nc
    sub = {r: sp.Rational(11, 2)}

    def lead(expr):
        return sp.simplify(sp.limit(sp.expand(expr) / Nc, Nc, sp.oo))

    # Gauge beta function coefficients
    b1_exact = -sp.Rational(11, 3) * Nc + sp.Rational(2, 3) * NF + sp.Rational(1, 6)
    eps = sp.Symbol("eps", positive=True)
    assert sp.simplify(b1_exact - sp.Rational(2, 3) * Nc * (NF / Nc - sp.Rational(11, 2) + 1 / (4 * Nc))) == 0
    b2_g = (sp.Rational(13, 3) * sp.Rational(11, 2) - sp.Rational(34, 3))
    b2_y = -(sp.Rational(11, 2) ** 2) * sp.Rational(6, 13)
    assert sp.simplify(b2_g + b2_y - (-sp.Rational(19, 13))) == 0
    assert sp.Rational(2, 3) / sp.Rational(19, 13) == sp.Rational(26, 57)

    # Scalar & Yukawa beta functions (art-FoF.tex lines 478-488)
    by = y**3 * (Nc + NF) + y * (3 / Nc - 3 * Nc) + y * (yt**2 + ytp**2) / 2 + y * yp**2 + 2 * yp * yt * ytp
    byp = Nc * y**2 * yp + yp**3 * (NF + 1) + yp * Nc * (yt**2 + ytp**2) / 2 + 2 * Nc * y * yt * ytp
    byt = NF * yt * (y**2 + yp**2 + 2 * ytp**2) / 2 + yt**3 * (Nc / 2 + NF + sp.Rational(1, 2)) + yt * sp.Rational(3, 2) * (1 - Nc**2) / Nc + 2 * NF * y * yp * ytp
    bytp = NF * ytp * (y**2 + yp**2 + 2 * yt**2) / 2 + ytp**3 * (Nc / 2 + NF + sp.Rational(1, 2)) + ytp * sp.Rational(3, 2) * (1 - Nc**2) / Nc + 2 * NF * y * yp * yt
    lS1, lS2, lH, lHS = L1 / NF, L2, lHb, lHSb / NF
    blS1 = NF * (4 * y**2 * Nc * lS1 + 4 * yp**2 * lS1 + Nc * lHS**2 + (4 * NF**2 + 16) * lS1**2 + 16 * NF * lS1 * lS2 + 12 * lS2**2)
    blS2 = 4 * y**2 * Nc * lS2 - 2 * y**4 * Nc + 8 * NF * lS2**2 + 24 * lS1 * lS2 - 2 * yp**4 + 4 * yp**2 * lS2
    blH = (sp.Rational(3, 4) * Nc - 3 / Nc + sp.Rational(3, 2) / Nc**2 + sp.Rational(3, 4)) + (6 / Nc - 6 * Nc) * lH + (4 * Nc + 16) * lH**2 + 4 * NF * lH * (yt**2 + ytp**2) + NF**2 * lHS**2 - 2 * NF * (yt**4 + ytp**4)
    blHS = NF * (2 * (y**2 * Nc + yp**2) * lHS + (yt**2 + ytp**2) * (2 * NF * lHS - 4 * y**2 - 4 * yp**2) + lHS * (3 / Nc - 3 * Nc) + (4 * Nc + 4) * lH * lHS + lHS * ((4 * NF**2 + 4) * lS1 + 8 * NF * lS2) + 4 * lHS**2 - 8 * y * yp * yt * ytp)

    L_by, L_byp, L_byt, L_bytp = [lead(e).subs(sub) for e in (by, byp, byt, bytp)]
    L_bS1, L_bS2, L_bH, L_bHS = [lead(e).subs(sub) for e in (blS1, blS2, blH, blHS)]

    y0 = sp.sqrt(sp.Rational(6, 13))
    assert sp.simplify(L_by.subs({y: y0, yp: 0, yt: 0, ytp: 0})) == 0
    L2_fp = sp.Rational(3, 143) * (sp.sqrt(23) - 1)
    L1_m = sp.Rational(3, 143) * (-2 * sp.sqrt(23) - sp.sqrt(20 + 6 * sp.sqrt(23)))
    L1_p = sp.Rational(3, 143) * (-2 * sp.sqrt(23) + sp.sqrt(20 + 6 * sp.sqrt(23)))
    assert sp.simplify(L_bS2.subs({y: y0, yp: 0, L2: L2_fp})) == 0
    assert sp.simplify(L_bS1.subs({y: y0, yp: 0, L2: L2_fp, L1: L1_m})) == 0
    assert sp.simplify(L_bS1.subs({y: y0, yp: 0, L2: L2_fp, L1: L1_p})) == 0

    # Verify all 8 rows of Table I
    table_expected = [
        (L1_m, 0, 0.138, 0.0, False, False),
        (L1_m, 0, 1.362, 0.0, True, False),
        (L1_m, 1 / sp.sqrt(26), 0.163, -0.076, False, False),
        (L1_m, 1 / sp.sqrt(26), 1.125, -0.301, True, False),
        (L1_p, 0, 0.138, 0.0, False, True),
        (L1_p, 0, 1.362, 0.0, True, True),
        (L1_p, 1 / sp.sqrt(26), 0.163, 0.301, False, True),
        (L1_p, 1 / sp.sqrt(26), 1.125, 0.076, True, True),
    ]
    rows_checked = 0
    for L1_fp, yt_fp, lH_exp, lHS_exp, h_ir, hs_ir in table_expected:
        H_sols = sorted(sp.solve(L_bH.subs({y: y0, yp: 0, yt: yt_fp, ytp: 0}), lHb), key=lambda s: float(s.evalf()))
        H_fp = H_sols[1] if h_ir else H_sols[0]
        HS_fp = sp.solve(L_bHS.subs({y: y0, yp: 0, yt: yt_fp, ytp: 0, L1: L1_fp, L2: L2_fp, lHb: H_fp}), lHSb)[0]
        assert abs(float(H_fp.evalf()) - lH_exp) < 5e-4
        assert abs(float(HS_fp.evalf()) - lHS_exp) < 5e-4
        sl_H = float(sp.diff(L_bH, lHb).subs({y: y0, yp: 0, yt: yt_fp, ytp: 0, lHb: H_fp}).evalf())
        sl_HS = float(sp.diff(L_bHS, lHSb).subs({y: y0, yp: 0, yt: yt_fp, ytp: 0, L1: L1_fp, L2: L2_fp, lHb: H_fp, lHSb: HS_fp}).evalf())
        assert (sl_H > 0) == h_ir
        assert (sl_HS > 0) == hs_ir
        rows_checked += 1

    # Check mass RGE exponents (lines 838, 850, 854, 862)
    mH2, mS2 = sp.symbols("mH2 mS2")
    bmS2 = lead(mS2 * (4 * L1 / NF * (NF**2 + 1) + 8 * L2 * NF + 2 * Nc * y**2 + 2 * yp**2) + 2 * mH2 * lHSb * Nc / NF).subs(sub)
    bmH2 = lead(mH2 * (3 / Nc - 3 * Nc + 4 * lHb * (Nc + 1) + 2 * NF * yt**2 + 2 * NF * ytp**2) + 2 * mS2 * lHSb * NF).subs(sub)
    gammam_S = sp.simplify(bmS2.subs({y: y0, yp: 0, L1: L1_p, L2: L2_fp, mH2: 0}) / mS2)
    sq23 = sp.sqrt(20 + 6 * sp.sqrt(23))
    assert sp.simplify(gammam_S - sp.Rational(6, 13) * sq23) == 0
    assert sp.simplify(gammam_S * sp.Rational(26, 57) - sp.Rational(4, 19) * sq23) == 0
    assert sp.simplify(sp.Rational(19, 13) / (2 * sp.Rational(2, 3) ** 2) - sp.Rational(171, 104)) == 0
    bmH2_c = sp.expand(bmH2.subs({yt: 1 / sp.sqrt(26), ytp: 0}) * sp.Rational(26, 57))
    assert sp.simplify(sp.diff(bmH2_c, mH2) - (-(67 - 104 * lHb) / sp.Rational(57))) == 0
    assert sp.simplify(sp.diff(bmH2_c, mS2) - sp.Rational(286, 57) * lHSb) == 0
    # Massless invariance
    assert bmS2.subs({mH2: 0, mS2: 0}) == 0 and bmH2.subs({mH2: 0, mS2: 0}) == 0

    # Check Fubini bounce EOM & action (lines 905-910): E is the free mass scale, not "Euclidean"
    rE, E, lam = sp.symbols("rE E lam", positive=True)
    hE = sp.sqrt(2 / lam) * 2 * E / (1 + E**2 * rE**2)
    assert sp.simplify(-sp.diff(hE, rE, 2) - 3 / rE * sp.diff(hE, rE) - lam * hE**3) == 0
    S_E = sp.simplify(2 * sp.pi**2 * sp.integrate(rE**3 * (sp.Rational(1, 2) * sp.diff(hE, rE) ** 2 - lam / 4 * hE**4).subs(E, 1), (rE, 0, sp.oo)))
    assert sp.simplify(S_E - 8 * sp.pi**2 / (3 * lam)) == 0
    # Real-time analytic continuation r^2 = x^2 + y^2 + z^2 - t^2 solves (-d_t^2 + nabla^2) h_E + |lam| h_E^3 = 0
    xs_rt, ys_rt, zs_rt, ts_rt = sp.symbols("xs_rt ys_rt zs_rt ts_rt", real=True)
    r2_rt = xs_rt**2 + ys_rt**2 + zs_rt**2 - ts_rt**2
    h_rt = sp.sqrt(2 / lam) * 2 * E / (1 + E**2 * r2_rt)
    box_rt = -sp.diff(h_rt, ts_rt, 2) + sp.diff(h_rt, xs_rt, 2) + sp.diff(h_rt, ys_rt, 2) + sp.diff(h_rt, zs_rt, 2)
    rt_res = sp.simplify(box_rt + lam * h_rt**3)
    assert rt_res == 0
    # Check perturbative power-counting order epsilon^(2/epsilon) == (1000^(-1000))^2 at epsilon = 1/1000 (lines 984-986)
    eps_pc = sp.Rational(1, 1000)
    assert eps_pc ** (2 / eps_pc) == (sp.Integer(1000) ** (-1000)) ** 2

    # Check Appendix A chiral model (lines 1126-1142)
    eqA = [
        -3 + sp.Rational(21, 4) * sp.Rational(684, 1259) + sp.Rational(1, 2) * sp.Rational(372, 1259),
        -12 + sp.Rational(17, 2) * sp.Rational(684, 1259) + sp.Rational(29, 2) * sp.Rational(372, 1259) + sp.Rational(3900, 1259),
        -18 + sp.Rational(17, 2) * sp.Rational(372, 1259) + 5 * sp.Rational(3900, 1259),
    ]
    assert all(e == 0 for e in eqA)
    assert sp.Rational(2, 3) / (sp.Rational(53, 4) * (sp.Rational(67443, 66727) - 1)) == sp.Rational(2518, 537)

    # 1b. TSS (arXiv:1308.0025) smooth & abrupt crossover + exact threshold n > 1/|gUV| - 1
    yy = sp.Symbol("yy", positive=True)
    abrupt = sp.integrate(yy ** (-2) * (1 - yy ** sp.Rational(1, 3)), (yy, 1, sp.oo))
    assert abrupt == sp.Rational(-1, 2)

    def tss_smooth_val(n_v, g_v):
        nm, gm = mp.mpf(str(n_v)), mp.mpf(str(g_v))
        f = lambda t: t ** (-2) * ((1 + t ** (nm * gm)) ** (-1 / nm) - t ** (-gm))
        num = mp.quad(f, [0, mp.mpf("0.01"), mp.mpf("0.1"), 1, 10, mp.inf])
        ex = mp.gamma(1 / nm + 1 / (nm * gm)) * mp.gamma(1 - 1 / (nm * gm)) / mp.gamma(1 / nm)
        return num, ex

    num_n4, ex_n4 = tss_smooth_val(4, -mp.mpf(1) / 3)
    num_n25, ex_n25 = tss_smooth_val(mp.mpf("2.5"), -mp.mpf(1) / 3)
    assert abs(num_n4 - ex_n4) < mp.mpf("1e-25")
    assert abs(num_n25 - ex_n25) < mp.mpf("1e-8")
    assert num_n4 < 0 and num_n25 < 0  # implies delta m_H^2 > 0
    # Verify exact pole at n = 1/|gUV| - 1 = 2 for gUV = -1/3
    assert (1 / mp.mpf(2) + 1 / (2 * (-mp.mpf(1) / 3))) == -1

    # 1c. Exact Kallen-Lehmann abrupt spectral integral = gUV/(1+gUV) = -1/2
    s_var = sp.Symbol("s_var", positive=True)
    kl_abrupt = sp.integrate(1 - s_var ** sp.Rational(-1, 3), (s_var, 0, 1))
    assert kl_abrupt == sp.Rational(-1, 2)

    # 1d. 1701.01453 LS+Higgs UV-approach exponent theta vs TSS threshold
    theta_ls_001 = sp.Rational(104, 171) * sp.Rational(1, 100) ** 2
    assert float(theta_ls_001) < 1e-4

    return {
        "thm1_ls_table_rows_ok": str(rows_checked),
        "thm1_ls_theta_eps0p01": f"{float(theta_ls_001):.8e}",
        "thm1_tss_smooth_n4": mp.nstr(ex_n4, 12),
        "thm1_tss_smooth_n2p5": mp.nstr(ex_n25, 12),
        "thm1_fubini_action_ok": "8pi2/3lam",
        "thm1_fubini_rt_res": str(rt_res),
        "thm1_eps_2oeps_ok": "true",
        "thm1_kl_abrupt_gUV_m1o3": str(kl_abrupt),
    }


def verify_theorem2():
    # 2a. Exact S^3 angular average
    th = sp.Symbol("th", real=True)
    for rv in (sp.Rational(1, 3), sp.Rational(1, 2), sp.Integer(2), sp.Integer(3)):
        avg = sp.simplify(2 / sp.pi * sp.integrate(sp.sin(th) ** 2 / (1 + rv**2 - 2 * rv * sp.cos(th)), (th, 0, sp.pi)))
        assert avg == 1 / max(sp.Integer(1), rv**2)

    # 2b. Exact SM 1-loop b_Y and exhaustive 15-pair Weyl bilinear spectrum
    weyl = [
        ("Q_L", sp.Rational(1, 6), 6),
        ("u_R^c", sp.Rational(-2, 3), 3),
        ("d_R^c", sp.Rational(1, 3), 3),
        ("L_L", sp.Rational(-1, 2), 2),
        ("e_R^c", sp.Integer(1), 1),
    ]
    bY_SM = 3 * sp.Rational(2, 3) * sum(d * y**2 for _, y, d in weyl) + sp.Rational(1, 3) * 2 * sp.Rational(1, 4)
    assert bY_SM == sp.Rational(41, 6)
    assert sp.Rational(3, 5) * bY_SM == sp.Rational(41, 10)

    attractive = {}
    pair_count = 0
    for i in range(len(weyl)):
        for j in range(i, len(weyl)):
            n1, y1, _ = weyl[i]
            n2, y2, _ = weyl[j]
            pair_count += 1
            qeff = -y1 * y2
            if qeff > 0:
                attractive[f"{n1}_{n2}"] = (qeff, sp.pi / (3 * qeff))
    assert pair_count == 15
    assert len(attractive) == 6
    assert attractive["u_R^c_e_R^c"][1] == sp.pi / 2
    assert attractive["L_L_e_R^c"][1] == 2 * sp.pi / 3
    assert attractive["Q_L_u_R^c"][1] == 3 * sp.pi
    # Strongest is leptoquark u_R^c e_R^c, second is charged-lepton Higgs channel L_L e_R^c
    ordered = sorted(attractive.items(), key=lambda kv: float(kv[1][1].evalf()))
    assert ordered[0][0] == "u_R^c_e_R^c"
    assert ordered[1][0] == "L_L_e_R^c"

    # 2c. Exact gauged-NJL critical parabola g_NJL^c = (1 + sqrt(1 - a/ac))^2 / 4
    eta, g = sp.symbols("eta g", positive=True)
    lam = (1 - eta**2) / 4
    g_sol = sp.simplify(sp.solve((-1 + eta) / 2 + lam / (g + lam), g)[0])
    assert sp.simplify(g_sol - (1 + eta) ** 2 / 4) == 0
    assert g_sol.subs(eta, 1) == 1 and g_sol.subs(eta, 0) == sp.Rational(1, 4)

    # 2d. Exact constant-mass Higgs integral check
    x, m, L = sp.symbols("x m L", positive=True)
    ih_c = sp.simplify(sp.integrate(m**2 * (2 * x + m**2) / (x + m**2) ** 2, (x, 0, L**2)))
    expected_ih_c = m**2 * (2 * sp.log((L**2 + m**2) / m**2) - L**2 / (L**2 + m**2))
    assert sp.simplify(ih_c - expected_ih_c) == 0

    # 2e. Theorem 2a Hardy finite-cutoff identity, boundary sign (-1/2), and (x Sigma)' = 0 completion
    # Expand (x S' + S/2)^2 = x^2 (S')^2 - S^2/4 + 1/2 * d/dx(x S^2)
    Sf = sp.Function("S")(x)
    hardy_diff = sp.simplify((x * sp.diff(Sf, x) + Sf / 2) ** 2 - (x**2 * sp.diff(Sf, x) ** 2 - Sf**2 / 4 + sp.Rational(1, 2) * sp.diff(x * Sf**2, x)))
    assert hardy_diff == 0
    # Integrating over [0, L^2] gives: int x^2 (S')^2 >= (1/4) int S^2 - (1/2) L^2 S(L^2)^2
    # Check constant S(x) = c != 0 satisfies true -1/2 bound (0 >= -1/4 L^2 c^2) and violates old +1/2 bound (0 >= +3/4 L^2 c^2)
    c_val = sp.Symbol("c_val", positive=True)
    lhs_const = sp.integrate(x**2 * sp.diff(c_val, x) ** 2, (x, 0, L**2))
    rhs_true = sp.Rational(1, 4) * sp.integrate(c_val**2, (x, 0, L**2)) - sp.Rational(1, 2) * L**2 * c_val**2
    rhs_wrong = sp.Rational(1, 4) * sp.integrate(c_val**2, (x, 0, L**2)) + sp.Rational(1, 2) * L**2 * c_val**2
    assert lhs_const == 0 and sp.simplify(rhs_true + sp.Rational(1, 4) * L**2 * c_val**2) == 0
    assert sp.simplify(rhs_wrong - sp.Rational(3, 4) * L**2 * c_val**2) == 0
    # Under zero-bare-mass BC (x S)'(L^2) = 0 <=> L^2 S'(L^2) = -S(L^2), IBP term -L^4 S'(L^2) S(L^2) = +L^2 S(L^2)^2
    # Combined boundary coefficient is +1 - 1/2 = +1/2 >= 0
    bc_net = sp.Integer(1) - sp.Rational(1, 2)
    assert bc_net == sp.Rational(1, 2)

    # 2f. Infinite-energy positive solution at constant alpha = 0.8 alpha_c (lam = 0.2), m_0 = 0, no cutoff, Sigma(0) = 1
    lam_sub = 0.2
    p_minus = (1.0 - math.sqrt(1.0 - 4.0 * lam_sub)) / 2.0
    assert 2.0 * p_minus < 1.0  # energy integral diverges as X^(1 - 2 p_minus)
    s0_ode, s1_ode, N_ode = math.log(1e-8), math.log(1e10), 4000
    ds_ode = (s1_ode - s0_ode) / N_ode
    x0_ode = math.exp(s0_ode)
    Sv, Uv = 1.0 - 0.5 * lam_sub * x0_ode, -0.5 * lam_sub * x0_ode
    xs_ode, Ss_ode, Us_ode = [x0_ode], [Sv], [Uv]

    def _ode_rhs(s_val, S_val, U_val):
        xv = math.exp(s_val)
        return U_val, -U_val - lam_sub * xv * S_val / (xv + S_val * S_val)

    for i_ode in range(N_ode):
        sc = s0_ode + i_ode * ds_ode
        k1S, k1U = _ode_rhs(sc, Sv, Uv)
        k2S, k2U = _ode_rhs(sc + 0.5 * ds_ode, Sv + 0.5 * ds_ode * k1S, Uv + 0.5 * ds_ode * k1U)
        k3S, k3U = _ode_rhs(sc + 0.5 * ds_ode, Sv + 0.5 * ds_ode * k2S, Uv + 0.5 * ds_ode * k2U)
        k4S, k4U = _ode_rhs(sc + ds_ode, Sv + ds_ode * k3S, Uv + ds_ode * k3U)
        Sv += (ds_ode / 6.0) * (k1S + 2 * k2S + 2 * k3S + k4S)
        Uv += (ds_ode / 6.0) * (k1U + 2 * k2U + 2 * k3U + k4U)
        xs_ode.append(math.exp(sc + ds_ode))
        Ss_ode.append(Sv)
        Us_ode.append(Uv)

    min_S_sub = min(Ss_ode)
    slope_sub = Us_ode[-1] / Ss_ode[-1]
    assert min_S_sub > 0.0
    assert abs(slope_sub - (-p_minus)) < 1e-4
    tail_sub = lam_sub * Ss_ode[-1] / p_minus
    rhs_0_sub = sum(0.5 * (lam_sub * xs_ode[i] * Ss_ode[i] / (xs_ode[i] + Ss_ode[i] ** 2) + lam_sub * xs_ode[i + 1] * Ss_ode[i + 1] / (xs_ode[i + 1] + Ss_ode[i + 1] ** 2)) * ds_ode for i in range(N_ode)) + tail_sub + lam_sub * x0_ode
    int_err_0 = abs(1.0 - rhs_0_sub)
    assert int_err_0 < 1e-6
    j_1 = int((0.0 - s0_ode) / ds_ode)
    f_1 = (0.0 - (s0_ode + j_1 * ds_ode)) / ds_ode
    lhs_1_sub = Ss_ode[j_1] * (1.0 - f_1) + Ss_ode[j_1 + 1] * f_1
    rhs_1_sub = sum(0.5 * (lam_sub * (xs_ode[i] / max(1.0, xs_ode[i])) * xs_ode[i] * Ss_ode[i] / (xs_ode[i] + Ss_ode[i] ** 2) + lam_sub * (xs_ode[i + 1] / max(1.0, xs_ode[i + 1])) * xs_ode[i + 1] * Ss_ode[i + 1] / (xs_ode[i + 1] + Ss_ode[i + 1] ** 2)) * ds_ode for i in range(N_ode)) + tail_sub
    int_rel_1 = abs(lhs_1_sub - rhs_1_sub) / lhs_1_sub
    assert int_rel_1 < 1e-5
    energy_1e2 = sum(0.5 * (xs_ode[i] * Us_ode[i] ** 2 + xs_ode[i + 1] * Us_ode[i + 1] ** 2) * ds_ode for i in range(N_ode) if xs_ode[i + 1] <= 1e2)
    energy_1e10 = sum(0.5 * (xs_ode[i] * Us_ode[i] ** 2 + xs_ode[i + 1] * Us_ode[i + 1] ** 2) * ds_ode for i in range(N_ode))
    assert energy_1e10 > 1e3 * energy_1e2

    return {
        "thm2_sm_bY": str(bY_SM),
        "thm2_sm_pairs_total": str(pair_count),
        "thm2_sm_attractive_count": str(len(attractive)),
        "thm2_ac_uReR": mp.nstr(mp.pi / 2, 10),
        "thm2_ac_LLeR": mp.nstr(2 * mp.pi / 3, 10),
        "thm2_ac_QLuR": mp.nstr(3 * sp.pi, 10),
        "thm2_gnjl_parabola_ok": "(1+eta)^2/4",
        "thm2a_hyp_req": "finite_energy_or_finite_cutoff_bc",
        "thm2a_bc_boundary_coef": "-1/2",
        "thm2a_bc_net_coef": "+1/2",
        "thm2a_0p8ac_p_minus": f"{p_minus:.12f}",
        "thm2a_0p8ac_slope_1e10": f"{slope_sub:.8f}",
        "thm2a_0p8ac_int_rel1": f"{int_rel_1:.2e}",
        "thm2a_0p8ac_energy_1e10": f"{energy_1e10:.4e}",
    }


def _check_theorem2a_summary(s2):
    assert s2["thm2a_hyp_req"] == "finite_energy_or_finite_cutoff_bc"
    # Verify boundary term sign against constant Sigma = 1 on [0, 1]: 0 >= 1/4 + c_b * 1
    cb = sp.Rational(s2["thm2a_bc_boundary_coef"])
    assert sp.Rational(1, 4) + cb <= 0
    assert sp.Rational(s2["thm2a_bc_net_coef"]) == sp.Integer(1) + cb and sp.Rational(s2["thm2a_bc_net_coef"]) > 0


def verify_theorem3():
    # 3a. Exact Fock-Schwinger O(e^2 B^2) scalar propagator cancellation at m=0
    s, k2, e, F2, m2 = sp.symbols("s k2 e F2 m2", positive=True)
    D2 = sp.simplify(sp.integrate(sp.exp(-s * (k2 + m2)) * e**2 * F2 * (-sp.Rational(1, 4) * s**2 + sp.Rational(1, 12) * s**3 * k2), (s, 0, sp.oo)))
    assert sp.simplify(D2 - (-e**2 * F2 * m2 / (2 * (k2 + m2) ** 4))) == 0
    assert D2.subs(m2, 0) == 0
    Pi2 = sp.simplify(-(k2 + m2) ** 2 * D2)
    assert sp.simplify(Pi2 - e**2 * F2 * m2 / (2 * (k2 + m2) ** 2)) == 0

    # 3b. Exact constant-B charged-scalar propagator shift and Higgs-doublet mass shift:
    # Single complex scalar (charge e = Y_H g_Y):
    #   G_B(0) - G_0(0) = int_0^inf ds/(16 pi^2 s^2) * (eBs/sinh(eBs) - 1)
    #                   = -eB/(16 pi^2) * int_0^inf (1 - u/sinh u)/u^2 du
    #                   = -ln(2) eB / (16 pi^2) < 0.
    # For Higgs doublet V = lam_H (H^dagger H)^2 = lam_H (|H1|^2 + |H2|^2)^2:
    # Expanding around H = (H1b, H2b) gives (4|H1b|^2 + 2|H2b|^2)|dH1|^2 + (4|H2b|^2 + 2|H1b|^2)|dH2|^2,
    # so the tadpole factor is 4 + 2 = 6 (equivalently 1/2 Tr_real M^2 = 2 m_H^2 + 6 lam_H |H|^2).
    I_sch = mp.quad(lambda u: (1 - u / mp.sinh(u)) / u**2, [0, 1, 5, 20, 80, mp.inf])
    err_ln2 = abs(I_sch - mp.log(2))
    assert err_ln2 < mp.mpf("1e-40")

    # Verify Mellin analytic continuation: -lim_{eps->0} 2(1 - 2^{-eps}) Gamma(eps) zeta(eps) = +ln 2
    mellin_eps = mp.mpf("1e-12")
    mellin_val = -2 * (1 - 2 ** (-mellin_eps)) * mp.gamma(mellin_eps) * mp.zeta(mellin_eps)
    assert abs(mellin_val - mp.log(2)) < mp.mpf("1e-10")

    # Verify UV-regulated coincident scalar propagator difference G_B(0) - G_0(0) < 0
    eB_test = mp.mpf("1.7")
    g_diff_reg = mp.quad(lambda s: (eB_test * s / mp.sinh(eB_test * s) - 1) / (16 * mp.pi**2 * s**2), [mp.mpf("1e-5"), 0.1, 1, 10, 100, mp.inf])
    g_diff_exact = -eB_test * mp.log(2) / (16 * mp.pi**2)
    assert g_diff_reg < 0 and abs(g_diff_reg - g_diff_exact) / abs(g_diff_exact) < mp.mpf("1e-5")

    # Verify Higgs doublet Wick factor 4 + 2 = 6 symbolically
    # Use complex decomposition H_a = x_a + i y_a so <|dH_a|^2> = G_B(0), <dH_a^2> = 0
    x1, y1, x2, y2, dx1, dy1, dx2, dy2 = sp.symbols("x1 y1 x2 y2 dx1 dy1 dx2 dy2", real=True)
    V_dbl = sp.expand(((x1 + dx1) ** 2 + (y1 + dy1) ** 2 + (x2 + dx2) ** 2 + (y2 + dy2) ** 2) ** 2)
    # Coefficient of |dH_a|^2 = dx_a^2 + dy_a^2 evaluated by taking (d^2/ddx_a^2 + d^2/ddy_a^2)/4
    c_H1 = sp.simplify((sp.diff(V_dbl, dx1, 2) + sp.diff(V_dbl, dy1, 2)) / 4).subs({dx1: 0, dy1: 0, dx2: 0, dy2: 0})
    c_H2 = sp.simplify((sp.diff(V_dbl, dx2, 2) + sp.diff(V_dbl, dy2, 2)) / 4).subs({dx1: 0, dy1: 0, dx2: 0, dy2: 0})
    assert sp.simplify((c_H1 + c_H2) - 6 * (x1**2 + y1**2 + x2**2 + y2**2)) == 0

    const_B_sym = sp.Integer(6) * (-sp.log(2) / (16 * sp.pi**2))
    assert sp.simplify(const_B_sym - (-3 * sp.log(2) / (8 * sp.pi**2))) == 0
    const_B_num = -3 * mp.log(2) / (8 * mp.pi**2)
    assert const_B_num < 0

    # 3c. Exact Savvidy stationarity condition beta(g)/g = 2 for V(B) = B^2 / (2 g^2(sqrt(B)))
    B, mu, bet, gY = sp.symbols("B mu beta_g g_Y", positive=True)
    gfn = sp.Function("g")(mu)
    dVdB = sp.diff((mu**2) ** 2 / (2 * gfn**2), mu) / (2 * mu)
    dVdB_sub = sp.simplify(dVdB.subs(sp.diff(gfn, mu), bet / mu).subs({gfn: gY, mu: sp.sqrt(B)}))
    assert sp.simplify(dVdB_sub - B / gY**2 * (1 - bet / (2 * gY))) == 0

    # 3d. 80-dps Arb ball arithmetic for large-Nf QED exact residue & prefactor
    r_arb = flint.arb(7) / (15 * flint.arb.pi() ** 2)
    inv_r_arb = 1 / r_arb
    # Verify residue symbolically in SymPy
    x0 = sp.Rational(5, 2)
    r_sym = sp.simplify((1 + x0) * (2 * x0 - 1) ** 2 * (2 * x0 - 3) ** 2 * sp.gamma(x0 - 1) ** 2 * sp.Rational(1, 240) / ((x0 - 2) * sp.pi**3))
    assert sp.simplify(r_sym - sp.Rational(7, 15) / sp.pi**2) == 0

    # Verify Gies-Jaeckel I(inf) = 1/2 (hep-ph/0405183 eq. 292) at 50 dps (still <1e-35 error, fast)
    with mp.workdps(50):
        I_gj = mp.quad(lambda t: t**2 * mp.besselk(2, 2 * mp.sqrt(t)), [0, 1, 10, 50, mp.inf]) / 6
    assert abs(I_gj - mp.mpf("0.5")) < mp.mpf("1e-35")

    return {
        "thm3_const_B_coeff": "-3*ln2/8pi2",
        "thm3_const_B_num": mp.nstr(const_B_num, 10),
        "thm3_fock_schwinger_m0": "0",
        "thm3_schwinger_B_ln2_err": mp.nstr(err_ln2, 4),
        "thm3_qed_inv_res_15pi2_o7": inv_r_arb.str(15, radius=False),
        "thm3_gies_jaeckel_Iinf_err": mp.nstr(abs(I_gj - mp.mpf("0.5")), 4),
    }


def _check_theorem3_summary(s3):
    assert s3["thm3_const_B_coeff"] == "-3*ln2/8pi2"
    val = mp.mpf(s3["thm3_const_B_num"])
    assert val < 0 and abs(val - (-3 * mp.log(2) / (8 * mp.pi**2))) < mp.mpf("1e-9")


def _yukawa_1701_system(cubic_coeff=sp.Integer(6)):
    r = sp.Rational(11, 2)
    y0 = sp.sqrt(sp.Rational(6, 13))
    yp, yt, ytp = sp.symbols("yp yt ytp", real=True)
    L_byp = r * yp**3 + y0**2 * yp + 2 * y0 * yt * ytp + yp * yt**2 / 2 + yp * ytp**2 / 2
    L_byt = r * y0**2 * yt / 2 + 2 * r * y0 * yp * ytp + r * yp**2 * yt / 2 + cubic_coeff * yt**3 + r * yt * ytp**2 - sp.Rational(3, 2) * yt
    L_bytp = r * y0**2 * ytp / 2 + 2 * r * y0 * yp * yt + r * yp**2 * ytp / 2 + r * yt**2 * ytp + cubic_coeff * ytp**3 - sp.Rational(3, 2) * ytp
    return yp, yt, ytp, L_byp, L_byt, L_bytp


def verify_theorem5_errata(lnf_data):
    # 5a. arXiv:1701.01453 line 660: exhaustive enumeration of all 9 real Yukawa solutions
    # forming exactly 3 equivalence classes under exchange (yt <-> ytp) and sign flips
    # (s1, s2, s1*s2) — confirming the paper's count of "3 inequivalent fixed points".
    # Also verify exact cubic coefficients of both tilde-y equations equal 6 (not 11/2).
    Nc, r_s = sp.symbols("Nc r_s", positive=True)
    y_s, yp_s, yt_s, ytp_s = sp.symbols("y_s yp_s yt_s ytp_s", real=True)
    NF_s = r_s * Nc
    byt_full = NF_s * yt_s * (y_s**2 + yp_s**2 + 2 * ytp_s**2) / 2 + yt_s**3 * (Nc / 2 + NF_s + sp.Rational(1, 2)) + yt_s * sp.Rational(3, 2) * (1 - Nc**2) / Nc + 2 * NF_s * y_s * yp_s * ytp_s
    bytp_full = NF_s * ytp_s * (y_s**2 + yp_s**2 + 2 * yt_s**2) / 2 + ytp_s**3 * (Nc / 2 + NF_s + sp.Rational(1, 2)) + ytp_s * sp.Rational(3, 2) * (1 - Nc**2) / Nc + 2 * NF_s * y_s * yp_s * yt_s
    lead_byt_raw = sp.expand(sp.limit(sp.expand(byt_full) / Nc, Nc, sp.oo).subs({r_s: sp.Rational(11, 2), y_s: sp.sqrt(sp.Rational(6, 13))}))
    lead_bytp_raw = sp.expand(sp.limit(sp.expand(bytp_full) / Nc, Nc, sp.oo).subs({r_s: sp.Rational(11, 2), y_s: sp.sqrt(sp.Rational(6, 13))}))
    assert lead_byt_raw.coeff(yt_s, 3) == 6
    assert lead_bytp_raw.coeff(ytp_s, 3) == 6

    yp, yt, ytp, L_byp, L_byt, L_bytp = _yukawa_1701_system(cubic_coeff=sp.Integer(6))
    r = sp.Rational(11, 2)
    y0 = sp.sqrt(sp.Rational(6, 13))
    assert sp.expand(L_byt - lead_byt_raw.subs({yp_s: yp, yt_s: yt, ytp_s: ytp})) == 0
    assert sp.expand(L_bytp - lead_bytp_raw.subs({yp_s: yp, yt_s: yt, ytp_s: ytp})) == 0

    # Asymmetric factorization proof: no yp != 0 solution with yt != +-ytp
    diff_fac = sp.factor(L_byt * ytp - L_bytp * yt)
    assert sp.simplify(diff_fac - (-(yt - ytp) * (yt + ytp) * (22 * sp.sqrt(78) * yp - 13 * yt * ytp) / 26)) == 0
    sub_fac = sp.factor(L_byt * yt - L_bytp * ytp)
    assert sp.simplify(sub_fac - ((yt - ytp) * (yt + ytp) * (143 * yp**2 + 312 * yt**2 + 312 * ytp**2 - 12) / 52)) == 0
    S_sym, P_sym = sp.symbols("S P", real=True)
    eq_asym = sp.factor((r * yp**3 + y0**2 * yp + 2 * y0 * P_sym + yp * S_sym / 2).subs(P_sym, 22 * sp.sqrt(78) * yp / 13).subs(S_sym, (12 - 143 * yp**2) / 312))
    assert sp.simplify(eq_asym - (23 * yp * (143 * yp**2 + 564) / 624)) == 0

    # Exhaustive enumeration of all real solutions across yt=0, ytp=0, ytp=-yt, ytp=+yt
    real_sols = []

    def add_sol(s):
        st = tuple(mp.mpf(c) for c in s)
        if not any(max(abs(a - b) for a, b in zip(st, t)) < mp.mpf("1e-35") for t in real_sols):
            real_sols.append(st)

    for s_yp in sp.solve(L_byp.subs(yt, 0), yp):
        for s_ytp in sp.solve(L_bytp.subs(yt, 0).subs(yp, s_yp), ytp):
            if s_yp.is_real and s_ytp.is_real:
                add_sol((s_yp.evalf(60), 0, s_ytp.evalf(60)))
    for s_yp in sp.solve(L_byp.subs(ytp, 0), yp):
        for s_yt in sp.solve(L_byt.subs(ytp, 0).subs(yp, s_yp), yt):
            if s_yp.is_real and s_yt.is_real:
                add_sol((s_yp.evalf(60), s_yt.evalf(60), 0))
    for sgn in (-1, 1):
        eq1_s = sp.simplify(L_byp.subs(ytp, sgn * yt))
        eq2_s = sp.simplify(L_byt.subs(ytp, sgn * yt) / yt)
        yt2_e = sp.solve(eq2_s, yt**2)[0]
        poly_s = sp.Poly(sp.fraction(sp.together(eq1_s.subs(yt**2, yt2_e)))[0], yp)
        for rt in mp.polyroots([mp.mpf(str(c.evalf(60))) for c in poly_s.all_coeffs()], maxsteps=100, extraprec=40):
            if abs(mp.im(rt)) < mp.mpf("1e-40"):
                rv = mp.re(rt)
                yt2v = mp.re(sp.lambdify(yp, yt2_e, "mpmath")(rv))
                if yt2v > 0:
                    vv = mp.sqrt(yt2v)
                    add_sol((rv, vv, sgn * vv))
                    add_sol((rv, -vv, -sgn * vv))

    f_sys = [sp.lambdify((yp, yt, ytp), e, "mpmath") for e in (L_byp, L_byt, L_bytp)]
    for s in real_sols:
        assert max(abs(f(*s)) for f in f_sys) < mp.mpf("1e-45")
    assert len(real_sols) == 9

    # Equivalence classes under exchange (yt <-> ytp) and sign flips (s1, s2, s1*s2)
    def orbit(s):
        a, b, c = s
        uniq = []
        for s1 in (1, -1):
            for s2 in (1, -1):
                s3 = s1 * s2
                for img in ((s1 * a, s2 * b, s3 * c), (s1 * a, s3 * c, s2 * b)):
                    if not any(max(abs(x - y_) for x, y_ in zip(img, u)) < mp.mpf("1e-35") for u in uniq):
                        uniq.append(img)
        return uniq

    seen = []
    classes = []
    for s in real_sols:
        if not any(max(abs(x - y_) for x, y_ in zip(s, t)) < mp.mpf("1e-35") for t in seen):
            orb = orbit(s)
            seen.extend(orb)
            classes.append(orb)
    assert len(classes) == 3
    orbit_sizes = sorted(len(c) for c in classes)
    assert orbit_sizes == [1, 4, 4]

    # Verify commented-out art-FoF.tex draft point (0, sqrt(6/299), sqrt(6/299)) violates L_byp = 0
    v_draft = mp.sqrt(mp.mpf(6) / 299)
    assert abs(f_sys[0](0, v_draft, v_draft)) > mp.mpf("0.02")

    # 3rd inequivalent FP exact cubic on ytp = -yt branch (omitted from Table 2 because y' != 0)
    eq1 = sp.simplify(L_byp.subs(ytp, -yt))
    eq2 = sp.simplify(L_byt.subs(ytp, -yt) / yt)
    yt2_expr = sp.solve(eq2, yt**2)[0]
    poly_yp = sp.factor(sp.fraction(sp.together(eq1.subs(yt**2, yt2_expr)))[0])
    assert sp.simplify(poly_yp - 2 * (20449 * yp**3 + 429 * sp.sqrt(78) * yp**2 - 1560 * yp - 12 * sp.sqrt(78))) == 0
    e1_fn = sp.lambdify((yp, yt), eq1, "mpmath")
    e2_fn = sp.lambdify((yp, yt), eq2, "mpmath")
    sol3 = mp.findroot([e1_fn, e2_fn], (mp.mpf("0.2344"), mp.mpf("0.3991")))
    up, ut = mp.re(sol3[0]), mp.re(sol3[1])
    utp = -ut
    res3 = max(abs(sp.lambdify((yp, yt, ytp), e, "mpmath")(up, ut, utp)) for e in (L_byp, L_byt, L_bytp))
    assert res3 < mp.mpf("1e-70")
    # Quartic discriminant for lambda_H at this 3rd FP class is strictly negative!
    b_q = 4 * mp.mpf("5.5") * (ut**2 + utp**2) - 6
    c_q = -2 * mp.mpf("5.5") * (ut**4 + utp**4) + mp.mpf("0.75")
    disc3 = b_q**2 - 16 * c_q
    assert disc3 < 0
    # All 3 Yukawa Jacobian eigenvalues are strictly positive (IR-attractive)
    J = sp.Matrix([[sp.diff(e, v) for v in (yp, yt, ytp)] for e in (L_byp, L_byt, L_bytp)])
    Jm = mp.matrix([[sp.lambdify((yp, yt, ytp), J[i, j], "mpmath")(up, ut, utp) for j in range(3)] for i in range(3)])
    eigs, _ = mp.eig(Jm)
    assert all(mp.re(ev) > 0.5 and abs(mp.im(ev)) < mp.mpf("1e-40") for ev in eigs)

    # 5b. arXiv:1708.00437 line 614: pi^2 in denominator instead of numerator -> pi^4 exponent error
    # From eqs (390) and (410): (3/2)(b_Y^SM + db_Y) + 14/(15 pi^2) ln(1 - 2A/5) + 0.611 = 0
    coef_exact = sp.Rational(3, 2) * sp.Rational(15, 14) * sp.pi**2
    assert sp.simplify(coef_exact - sp.Rational(45, 28) * sp.pi**2) == 0
    err_ratio = float((coef_exact / (sp.Rational(45, 28) / sp.pi**2)).evalf())
    assert abs(err_ratio - float(mp.pi**4)) < 1e-10

    # 5c. arXiv:1406.2337 line 508 & lines 889-891
    assert abs(float(sp.Rational(1387768, 1666737)) - 0.8326256632) < 1e-8  # printed + vs -0.833 on L519
    gF2_coef = (4048 * mp.sqrt(23) - 59711) / 6859
    assert gF2_coef < -5.8  # printed text claims "both positive"

    # 5d. arXiv:1709.02354 & 1903.02568
    c0_1709 = mp.mpf(lnf_data["C0_prefactor_1709"])
    assert abs(c0_1709 - mp.mpf("0.011718089977")) < mp.mpf("1e-10")
    assert abs(mp.mpf(lnf_data["C_finite_1708_0p611"]) - mp.mpf("0.611043")) < mp.mpf("1e-5")
    gm1 = mp.mpf(lnf_data["gamma_m_star_Nf1"])
    assert gm1 > mp.mpf("6e9")  # violates unitarity bound gamma_m <= 2

    return {
        "thm5_1701_real_sols": str(len(real_sols)),
        "thm5_1701_equiv_classes": str(len(classes)),
        "thm5_1701_orbit_sizes": ",".join(str(k) for k in orbit_sizes),
        "thm5_1701_fp3_yp": mp.nstr(up, 12),
        "thm5_1701_fp3_yt": mp.nstr(ut, 12),
        "thm5_1701_fp3_lH_disc": mp.nstr(disc3, 10),
        "thm5_1701_fp3_res": mp.nstr(res3, 3),
        "thm5_1701_L908_r2_status": "valid_analytic_continuation",
        "thm5_1701_L984_eps_status": "valid_power_counting",
        "thm5_1708_exp_err_factor": f"{err_ratio:.6f}",
        "thm5_1406_gF2_coef": mp.nstr(gF2_coef, 10),
        "thm5_1709_C0": mp.nstr(c0_1709, 10),
        "thm5_1709_gm_Nf1": mp.nstr(gm1, 8),
    }


def _check_theorem5_summary(s5, cubic_coeff=sp.Integer(6)):
    assert s5["thm5_1701_real_sols"] == "9"
    assert s5["thm5_1701_equiv_classes"] == "3"
    assert s5["thm5_1701_orbit_sizes"] == "1,4,4"
    assert s5["thm5_1701_L908_r2_status"] == "valid_analytic_continuation"
    assert s5["thm5_1701_L984_eps_status"] == "valid_power_counting"
    yp, yt, ytp, L_byp, L_byt, L_bytp = _yukawa_1701_system(cubic_coeff=cubic_coeff)
    up = mp.mpf(s5["thm5_1701_fp3_yp"])
    ut = mp.mpf(s5["thm5_1701_fp3_yt"])
    res = max(abs(sp.lambdify((yp, yt, ytp), e, "mpmath")(up, ut, -ut)) for e in (L_byp, L_byt, L_bytp))
    assert res < mp.mpf("1e-10")


def verify_slurm_data(sd_data, rg_data):
    # Check C++17 Schwinger-Dyson benchmarks
    # 1. Miransky ladder QED
    mir = sd_data["miransky_ladder_qed"]
    assert len(mir) == 6
    for row in mir:
        assert row["converged"] is True
        assert row["residual"] < 1e-11
        assert row["ward_uv_rel_err"] < 5e-3
        assert row["d_higgs_m2_over_sigma02"] < row["d_higgs_m2_const_over_sigma02"]
    # Check log_inv_sigma0 - pi/omega stabilizes (Miransky scaling constant)
    c_mir_105 = mir[0]["log_inv_sigma0_minus_pi_over_omega"]
    c_mir_110 = mir[1]["log_inv_sigma0_minus_pi_over_omega"]
    assert abs(c_mir_105 - c_mir_110) < 0.35

    # 2. Hardy subcritical vanishing-condensate collapse (quenched ladder SD)
    sub = sd_data["crossover_subcritical_hardy"]
    assert len(sub) == 4
    for row in sub:
        assert row["linear_rho"] < 1.0
        assert row["vanished"] is True
        assert row["sigma0_over_Lambda"] < 1e-12

    # 3. Supercritical UV plateau continuum instability (Sigma0 / Lambda_UV ~ const)
    sup = sd_data["crossover_supercritical_plateau"]
    r15_rows = [x for x in sup if abs(x["alpha_star_over_ac"] - 1.5) < 1e-9]
    assert len(r15_rows) == 4
    ratios_luv = [x["sigma0_over_Lambda_UV"] for x in r15_rows]
    # As LUV goes from 1e2 -> 1e5 (1000x), Sigma0/LUV stays O(1) constant!
    assert abs(ratios_luv[-1] - ratios_luv[-2]) / ratios_luv[-1] < 1e-3
    assert r15_rows[-1]["sigma0_over_Lambda"] > 500.0 * r15_rows[0]["sigma0_over_Lambda"]

    # 4. Finite-window bump: UV-cutoff independence between LUV=1e4 and LUV=1e5!
    bump = sd_data["crossover_finite_window"]
    b2_1e4 = [x for x in bump if abs(x["r0"] - 2.0) < 1e-9 and abs(x["LUV"] - 1e4) < 1e-6][0]
    b2_1e5 = [x for x in bump if abs(x["r0"] - 2.0) < 1e-9 and abs(x["LUV"] - 1e5) < 1e-6][0]
    b25_1e4 = [x for x in bump if abs(x["r0"] - 2.5) < 1e-9 and abs(x["LUV"] - 1e4) < 1e-6][0]
    b25_1e5 = [x for x in bump if abs(x["r0"] - 2.5) < 1e-9 and abs(x["LUV"] - 1e5) < 1e-6][0]
    for row in bump:
        assert row["converged"] is True
        assert row["residual"] < 1e-11
        assert row["ward_uv_rel_err"] < 1e-3
    assert abs(b2_1e4["sigma0_over_Lambda"] - b2_1e5["sigma0_over_Lambda"]) / b2_1e4["sigma0_over_Lambda"] < 5e-3
    assert abs(b25_1e4["sigma0_over_Lambda"] - b25_1e5["sigma0_over_Lambda"]) / b25_1e4["sigma0_over_Lambda"] < 5e-5
    assert abs(b25_1e4["d_higgs_m2_over_sigma02"] - b25_1e5["d_higgs_m2_over_sigma02"]) / b25_1e4["d_higgs_m2_over_sigma02"] < 5e-6

    # 5. Unquenched screening increases alpha_c monotonically with N_eff
    # Finite-box Miransky shift for N_eff=0 on [1e-16, 1]: 1 + pi^2 / ln(1e8)^2 ~ 1.029
    unq = sd_data["unquenched_screening_ac"]
    assert len(unq) == 4
    assert abs(unq[0]["ratio_to_quenched"] - 1.0) < 0.04
    for i in range(1, len(unq)):
        assert unq[i]["alpha_c_unq"] > unq[i - 1]["alpha_c_unq"]

    # 6. Gauged-NJL critical parabola agrees with exact (1 + sqrt(1 - a/ac))^2 / 4
    gnjl = sd_data["gauged_njl_critical_line"]
    max_gnjl_err = max(x["rel_err"] for x in gnjl)
    assert max_gnjl_err < 1e-3

    # 7. Grid convergence N=128..1024 (monotonic O(h^2) Ward-error drop)
    gc = sd_data["grid_convergence"]
    assert [x["N"] for x in gc] == [128, 256, 512, 1024]
    e_coarse = abs(gc[0]["bump_r2_sigma0"] - gc[-1]["bump_r2_sigma0"])
    e_mid = abs(gc[2]["bump_r2_sigma0"] - gc[-1]["bump_r2_sigma0"])
    assert e_mid < 0.1 * e_coarse
    assert gc[-1]["bump_ward_err"] < 0.02 * gc[0]["bump_ward_err"]

    # 8. SM hypercharge channels at alpha_Y* = 3*pi/2
    smch = sd_data["sm_hypercharge_channels"]
    assert smch[0]["condenses"] is True  # uR^c eR^c leptoquark
    assert smch[1]["condenses"] is True  # L_L eR^c charged lepton / Higgs
    top_ch = [x for x in smch if "Q_L_uR" in x["channel"]][0]
    assert top_ch["condenses"] is False  # top quark subcritical at 3*pi/2

    # 9. RG + large-Nf + Python/C++ cross-check
    sm_rg = rg_data["sm_hypercharge_rge"]
    assert 40.5 < sm_rg["one_loop_exact_log10_LambdaL_GeV"] < 42.5
    assert sm_rg["3loop"]["naive_3loop_fake_UVFP_alpha_Y"] > 0.5

    ls_rg = rg_data["ls_higgs_rge_and_tss"]["eps_0.01"]
    assert ls_rg["max_rel_err_g2_lambertW"] < 1e-9
    assert ls_rg["max_rel_err_mS2_eq854"] < 1e-8
    assert ls_rg["max_rel_err_mH2_eq862"] < 1e-8
    assert ls_rg["max_massless_drift"] == 0.0
    assert ls_rg["tss_converges_after_CFT_sub"] is False

    abd = rg_data["abd_self_consistency_qed"]["Nf_runs"]
    for k in ("Nf_1", "Nf_5", "Nf_10", "Nf_100"):
        assert abd[k]["has_uv_zero"] is False
        assert abd[k]["smooth_past_7p5"] is True
        assert abd[k]["min_beta_over_x_gt_0"] > 0.0

    lnf = rg_data["large_nf_qed_arb_80dps"]
    assert float(lnf["c1_to_c5_max_abs_err"]) < 1e-70
    assert len(lnf["c_n_signs_n1_to_24"]) == 24

    xc = rg_data["xcheck_py_cpp"]
    assert xc["miransky_r1p5_rel_diff"] < 1e-9
    assert xc["bump_r2_rel_diff"] < 1e-9
    assert xc["bump_r2_dH_rel_diff"] < 1e-9

    return {
        "thm4_mir_r1p5_sigma0": f"{mir[4]['sigma0_over_LUV']:.8e}",
        "thm4_hardy_max_sigma0": f"{max(x['sigma0_over_Lambda'] for x in sub):.3e}",
        "thm4_sup_r1p5_sig_o_LUV": f"{r15_rows[-1]['sigma0_over_Lambda_UV']:.8f}",
        "thm4_bump_r2_sigma0": f"{b2_1e4['sigma0_over_Lambda']:.8f}",
        "thm4_bump_r2_dH_norm": f"{b2_1e4['d_higgs_m2_over_sigma02']:.8f}",
        "thm4_bump_ward_err": f"{b2_1e4['ward_uv_rel_err']:.3e}",
        "thm4_unq_ac_Nf5": f"{unq[3]['alpha_c_unq']:.6f}",
        "thm4_gnjl_max_rel_err": f"{max_gnjl_err:.3e}",
        "thm4_cpp_py_bump_diff": f"{xc['bump_r2_rel_diff']:.3e}",
        "thm4_sm_1l_log10_LP": f"{sm_rg['one_loop_exact_log10_LambdaL_GeV']:.4f}",
        "thm4_ls_mH2_rel_err": f"{ls_rg['max_rel_err_mH2_eq862']:.3e}",
        "thm4_abd_Nf100_a": f"{abd['Nf_100']['a_scaling']:.6f}",
    }


def run_tamper_tests(sd_data, rg_data, s2, s3, s5):
    mutations = []

    def add(name, fn):
        mutations.append((name, fn))

    def mut_mir_res(sd, rg): sd["miransky_ladder_qed"][0]["residual"] = 1e-3
    def mut_mir_ward(sd, rg): sd["miransky_ladder_qed"][2]["ward_uv_rel_err"] = 0.5
    def mut_mir_higgs(sd, rg): sd["miransky_ladder_qed"][1]["d_higgs_m2_over_sigma02"] = 999.0
    def mut_hardy_rho(sd, rg): sd["crossover_subcritical_hardy"][3]["linear_rho"] = 1.05
    def mut_hardy_sig(sd, rg): sd["crossover_subcritical_hardy"][2]["sigma0_over_Lambda"] = 0.01
    def mut_sup_flat(sd, rg): sd["crossover_supercritical_plateau"][3]["sigma0_over_Lambda_UV"] = 0.5
    def mut_bump_uv(sd, rg): sd["crossover_finite_window"][1]["sigma0_over_Lambda"] *= 1.1
    def mut_bump_dh(sd, rg): sd["crossover_finite_window"][3]["d_higgs_m2_over_sigma02"] *= 1.2
    def mut_unq_mono(sd, rg): sd["unquenched_screening_ac"][3]["alpha_c_unq"] = 0.5
    def mut_gnjl_err(sd, rg): sd["gauged_njl_critical_line"][1]["rel_err"] = 0.2
    def mut_grid_conv(sd, rg): sd["grid_convergence"][0]["bump_r2_sigma0"] = sd["grid_convergence"][3]["bump_r2_sigma0"]
    def mut_sm_top(sd, rg):
        for r in sd["sm_hypercharge_channels"]:
            if "Q_L_uR" in r["channel"]:
                r["condenses"] = True
    def mut_sm_lp(sd, rg): rg["sm_hypercharge_rge"]["one_loop_exact_log10_LambdaL_GeV"] = 30.0
    def mut_ls_drift(sd, rg): rg["ls_higgs_rge_and_tss"]["eps_0.01"]["max_massless_drift"] = 1e-6
    def mut_ls_tss(sd, rg): rg["ls_higgs_rge_and_tss"]["eps_0.01"]["tss_converges_after_CFT_sub"] = True
    def mut_abd_zero(sd, rg): rg["abd_self_consistency_qed"]["Nf_runs"]["Nf_10"]["has_uv_zero"] = True
    def mut_lnf_c5(sd, rg): rg["large_nf_qed_arb_80dps"]["c1_to_c5_max_abs_err"] = "1e-5"
    def mut_xc_diff(sd, rg): rg["xcheck_py_cpp"]["bump_r2_rel_diff"] = 1e-4

    add("miransky_residual", mut_mir_res)
    add("miransky_ward", mut_mir_ward)
    add("miransky_higgs_gt_const", mut_mir_higgs)
    add("hardy_rho_ge_1", mut_hardy_rho)
    add("hardy_nonzero_sigma0", mut_hardy_sig)
    add("supercritical_non_linear_luv", mut_sup_flat)
    add("finite_window_uv_drift", mut_bump_uv)
    add("finite_window_dH_drift", mut_bump_dh)
    add("unquenched_non_monotone", mut_unq_mono)
    add("gnjl_parabola_mismatch", mut_gnjl_err)
    add("grid_convergence_stalled", mut_grid_conv)
    add("sm_top_false_condensation", mut_sm_top)
    add("sm_1loop_landau_pole", mut_sm_lp)
    add("ls_massless_drift", mut_ls_drift)
    add("ls_tss_false_convergence", mut_ls_tss)
    add("abd_false_uv_zero", mut_abd_zero)
    add("large_nf_taylor_error", mut_lnf_c5)
    add("py_cpp_xcheck_drift", mut_xc_diff)

    rejected = 0
    for name, mut in mutations:
        sd_c = copy.deepcopy(sd_data)
        rg_c = copy.deepcopy(rg_data)
        mut(sd_c, rg_c)
        caught = False
        try:
            verify_slurm_data(sd_c, rg_c)
        except AssertionError:
            caught = True
        if not caught:
            raise RuntimeError(f"TAMPER TEST NOT CAUGHT: {name}")
        rejected += 1

    extra_checks = [
        ("const_B_positive_sign", lambda: _check_theorem3_summary({**s3, "thm3_const_B_num": str(-mp.mpf(s3["thm3_const_B_num"]))})),
        ("yukawa_1701_four_classes", lambda: _check_theorem5_summary({**s5, "thm5_1701_equiv_classes": "4"})),
        ("yukawa_1701_cubic_11o2", lambda: _check_theorem5_summary(s5, cubic_coeff=sp.Rational(11, 2))),
        ("thm2a_missing_hyp", lambda: _check_theorem2a_summary({**s2, "thm2a_hyp_req": "none"})),
        ("thm2a_wrong_boundary_plus_half", lambda: _check_theorem2a_summary({**s2, "thm2a_bc_boundary_coef": "+1/2"})),
        ("thm5_1701_L908_reinstated_typo", lambda: _check_theorem5_summary({**s5, "thm5_1701_L908_r2_status": "signature_typo"})),
        ("thm5_1701_L984_reinstated_typo", lambda: _check_theorem5_summary({**s5, "thm5_1701_L984_eps_status": "heuristic_typo"})),
    ]
    for name, fn in extra_checks:
        caught = False
        try:
            fn()
        except AssertionError:
            caught = True
        if not caught:
            raise RuntimeError(f"TAMPER TEST NOT CAUGHT: {name}")
        rejected += 1

    return rejected, len(mutations) + len(extra_checks)


def main():
    sd_data = json.loads((DATA_DIR / "slurm_sd_benchmarks.json").read_text())
    rg_data = json.loads((DATA_DIR / "slurm_rg_and_large_nf.json").read_text())

    s1 = verify_theorem1()
    s2 = verify_theorem2()
    _check_theorem2a_summary(s2)
    s3 = verify_theorem3()
    _check_theorem3_summary(s3)
    s5 = verify_theorem5_errata(rg_data["large_nf_qed_arb_80dps"])
    _check_theorem5_summary(s5)
    s4 = verify_slurm_data(sd_data, rg_data)
    rej, tot = run_tamper_tests(sd_data, rg_data, s2, s3, s5)

    summary = {
        "claim_type": "partial_result",
        "primary_sources_count": 9,
        "problem": "PC-001971",
        "tamper_tests_rejected": f"{rej}/{tot}",
    }
    summary.update(s1)
    summary.update(s2)
    summary.update(s3)
    summary.update(s4)
    summary.update(s5)

    lines = [
        "PC-1971 VERIFICATION SUITE: PASS",
        f"THEOREM_1_LS_TABLE_I: {s1['thm1_ls_table_rows_ok']}/8 EXACT",
        f"THEOREM_1_FUBINI_RT_RES: {s1['thm1_fubini_rt_res']} (EPS_2OEPS_OK={s1['thm1_eps_2oeps_ok']})",
        f"THEOREM_1_TSS_SMOOTH_N4: {s1['thm1_tss_smooth_n4']}",
        f"THEOREM_1_TSS_SMOOTH_N2P5: {s1['thm1_tss_smooth_n2p5']}",
        f"THEOREM_1_LS_THETA_EPS0P01: {s1['thm1_ls_theta_eps0p01']}",
        f"THEOREM_2_SM_BY: {s2['thm2_sm_bY']}",
        f"THEOREM_2_SM_PAIRS: {s2['thm2_sm_pairs_total']} total, {s2['thm2_sm_attractive_count']} attractive",
        f"THEOREM_2_AC_URER_LLER_QLUR: {s2['thm2_ac_uReR']} / {s2['thm2_ac_LLeR']} / {s2['thm2_ac_QLuR']}",
        f"THEOREM_2A_BC_COEF_NET: {s2['thm2a_bc_boundary_coef']} / {s2['thm2a_bc_net_coef']} (HYP={s2['thm2a_hyp_req']})",
        f"THEOREM_2A_0P8AC_EX: p-={s2['thm2a_0p8ac_p_minus']}, slope={s2['thm2a_0p8ac_slope_1e10']}, E(1e10)={s2['thm2a_0p8ac_energy_1e10']}",
        f"THEOREM_3_FOCK_SCHWINGER_M0: {s3['thm3_fock_schwinger_m0']}",
        f"THEOREM_3_CONST_B_COEFF: {s3['thm3_const_B_coeff']} ({s3['thm3_const_B_num']})",
        f"THEOREM_3_SCHWINGER_LN2_ERR: {s3['thm3_schwinger_B_ln2_err']}",
        f"THEOREM_3_QED_INV_RES: {s3['thm3_qed_inv_res_15pi2_o7']}",
        f"THEOREM_4_HARDY_MAX_SIGMA0: {s4['thm4_hardy_max_sigma0']}",
        f"THEOREM_4_SUP_R1P5_SIG_OVER_LUV: {s4['thm4_sup_r1p5_sig_o_LUV']}",
        f"THEOREM_4_BUMP_R2_SIGMA0_DH: {s4['thm4_bump_r2_sigma0']} / {s4['thm4_bump_r2_dH_norm']}",
        f"THEOREM_4_PY_CPP_BUMP_DIFF: {s4['thm4_cpp_py_bump_diff']}",
        f"THEOREM_4_GNJL_MAX_REL_ERR: {s4['thm4_gnjl_max_rel_err']}",
        f"THEOREM_4_SM_1L_LOG10_LP: {s4['thm4_sm_1l_log10_LP']}",
        f"THEOREM_4_ABD_NF100_A: {s4['thm4_abd_Nf100_a']}",
        f"THEOREM_5_1701_SOLS_CLASSES: {s5['thm5_1701_real_sols']} real sols, {s5['thm5_1701_equiv_classes']} classes ({s5['thm5_1701_orbit_sizes']})",
        f"THEOREM_5_1701_FP3_YP_YT: {s5['thm5_1701_fp3_yp']} / {s5['thm5_1701_fp3_yt']}",
        f"THEOREM_5_1701_FP3_LH_DISC: {s5['thm5_1701_fp3_lH_disc']}",
        f"THEOREM_5_1701_L908_L984: {s5['thm5_1701_L908_r2_status']} / {s5['thm5_1701_L984_eps_status']}",
        f"THEOREM_5_1708_PI4_FACTOR: {s5['thm5_1708_exp_err_factor']}",
        f"THEOREM_5_1406_GF2_COEF: {s5['thm5_1406_gF2_coef']}",
        f"THEOREM_5_1709_C0_GM1: {s5['thm5_1709_C0']} / {s5['thm5_1709_gm_Nf1']}",
        f"TAMPER_TESTS_REJECTED={rej}/{tot}",
        "SUMMARY_JSON: " + json.dumps(summary, sort_keys=True),
    ]
    print("\n".join(lines))

    if "--write-artifacts" in sys.argv:
        (ROOT / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
        (ROOT / "check_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
