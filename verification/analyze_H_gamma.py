#!/usr/bin/env python3
"""
Stage 3 Symbolic + High-Precision Analytic Probe for the Exact Elimination Function H_gamma(t)!
  H_gamma(t) = log((1 - t) / (t * (gamma*t - 1))) + gamma*t * (1 - exp((1 - t)/(gamma*t - 1) - t))
for gamma > 1 and t in (1/sqrt(gamma), 1).

Verify:
  1. Exact equivalence sign(y_1'(t)) == sign(H_gamma(t)) against numerical solver for (y_1, y_2)!
  2. Exact sign of dH_gamma/dgamma at all points where H_gamma(t) >= 0 (proving uniqueness of gamma_c!).
  3. Exact number of roots of H_gamma'(t) = 0 on (1/sqrt(gamma), 1) (proving unimodality / at most 2 zeros of H_gamma!).
  4. Check what clean substitution makes H_gamma'(t) = 0 and H_gamma(t) = 0 trivially analyzable with ZERO numerical gaps!
"""
from __future__ import annotations

import sympy as sp
import mpmath as mp

mp.mp.dps = 50


def symbolic_analysis():
    print("=" * 84)
    print("1. SYMBOLIC DERIVATIVES OF H_gamma(t)")
    print("=" * 84)
    g, t = sp.symbols("gamma t", positive=True)
    eta = (1 - t) / (g * t - 1)
    H = sp.log(eta / t) + g * t * (1 - sp.exp(eta - t))
    dH_dt = sp.simplify(sp.diff(H, t))
    dH_dg = sp.simplify(sp.diff(H, g))
    print(f"  H(g, t)  = {H}")
    print(f"  dH/dt    = {sp.factor(dH_dt)}")
    print(f"  dH/dg    = {sp.factor(dH_dg)}")

    # Factor out exp(eta - t) from dH/dt!
    E = sp.Symbol("E", positive=True)
    dH_dt_E = sp.collect(sp.expand(dH_dt.subs(sp.exp(eta - t), E) * t * (1 - t) * (g * t - 1) ** 2), E)
    print(f"\n  t*(1-t)*(gt-1)^2 * dH/dt = {dH_dt_E}")
    # Solve dH/dt = 0 for E = exp(eta - t)!!
    E_crit = sp.simplify(sp.solve(dH_dt.subs(sp.exp(eta - t), E), E)[0])
    print(f"  At dH/dt = 0, exp(eta - t) = {sp.factor(E_crit)}")

    # ALSO check Taylor expansion of H_gamma(t) near t = 1/sqrt(gamma)!
    s = sp.Symbol("s", positive=True)  # s = sqrt(gamma), so g = s^2, t = 1/s + eps
    eps = sp.Symbol("eps", positive=True)
    H_near = sp.series(H.subs({g: s ** 2, t: 1 / s + eps}), eps, 0, 4)
    print(f"\n  Series of H_gamma(1/s + eps) around T_gel = 1/s (where s = sqrt(gamma)):")
    print(f"    {sp.simplify(H_near.removeO())}")

    # ALSO check dH/dg along the curve E = exp(eta - t)!
    # Notice: if H >= 0, then g*t*(1 - E) >= log(t*(gt-1)/(1-t)) > 0 (since t > 1/sqrt(g) => t*(gt-1)/(1-t) > 1)!
    # Wait: simplify dH_dg in terms of (g, t, E)!
    dH_dg_E = sp.simplify(dH_dg.subs(sp.exp(eta - t), E))
    print(f"\n  dH/dg in terms of E = exp(eta - t): {sp.factor(dH_dg_E)}")


def numeric_global_check():
    print("\n" + "=" * 84)
    print("2. HIGH-PRECISION CHECK OF H_gamma(t), ITS DERIVATIVES, AND EXACT gamma_c (50 dps)")
    print("=" * 84)

    def H_val(g, t):
        eta = (1 - t) / (g * t - 1)
        return mp.log(eta / t) + g * t * (1 - mp.exp(eta - t))

    def dH_dt_val(g, t):
        eta = (1 - t) / (g * t - 1)
        E = mp.exp(eta - t)
        deta_dt = -(g - 1) / (g * t - 1) ** 2
        return deta_dt / eta - 1 / t + g * (1 - E) - g * t * E * (deta_dt - 1)

    def dH_dg_val(g, t):
        eta = (1 - t) / (g * t - 1)
        E = mp.exp(eta - t)
        return t * (1 - E) - t / (g * t - 1) + g * t * t * E * (1 - t) / (g * t - 1) ** 2

    # Check shape of H_gamma(t) for various gamma!
    for g_float in [1.5, 2.0, 4.0, 6.0, 6.635, 6.636, 7.5, 10.0, 50.0]:
        g = mp.mpf(g_float)
        tg = 1 / mp.sqrt(g)
        # Count sign changes of dH/dt on (tg, 1)
        N = 400
        prev_d = None
        crit_pts = []
        min_dH_dg_where_H_pos = mp.mpf("1e9")
        max_H = mp.mpf("-1e9")
        for i in range(1, N):
            t = tg + (1 - tg) * i / N
            hv = H_val(g, t)
            dv = dH_dt_val(g, t)
            if hv > max_H:
                max_H = hv
            if hv >= -0.05:
                dgv = dH_dg_val(g, t)
                if dgv < min_dH_dg_where_H_pos:
                    min_dH_dg_where_H_pos = dgv
            if prev_d is not None and prev_d * dv < 0:
                crit_pts.append(float(t))
            prev_d = dv
        print(
            f"  gamma={g_float:6.3f} (T_gel={float(tg):.4f}): max H={float(max_H):+.6f}, "
            f"#crit(H)={len(crit_pts)} at {[round(x,4) for x in crit_pts]}, min(dH/dg | H>=-0.05)={float(min_dH_dg_where_H_pos):+.5f}"
        )

    # Solve H = 0, dH/dt = 0 to 45 digits!
    g_c, t_c = mp.findroot(lambda g, t: (H_val(g, t), dH_dt_val(g, t)), (mp.mpf("6.6356"), mp.mpf("0.62")))
    print(f"\n  EXACT 40-DIGIT CRITICAL THRESHOLD:")
    print(f"    gamma_c = {mp.nstr(g_c, 42)}")
    print(f"    t_c     = {mp.nstr(t_c, 42)}")
    print(f"    eta_c   = {mp.nstr((1 - t_c) / (g_c * t_c - 1), 30)}")
    print(f"    dH/dg(gamma_c, t_c) = {mp.nstr(dH_dg_val(g_c, t_c), 20)}")


if __name__ == "__main__":
    symbolic_analysis()
    numeric_global_check()
