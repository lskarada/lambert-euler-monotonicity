#!/usr/bin/env python3
"""
Complete symbolic + 50-digit verification of the Stage 3 Exact Cubic Factorization Proof!

Key discovery:
  For V = [[0,1],[1,0]], alpha = (gamma, 1), gamma > 1, t in (T_gel, 1) where T_gel = 1/sqrt(gamma):
    sign(y_1'(t)) == sign(H_gamma(t)),
  where:
    eta = (1 - t)/(gamma*t - 1),
    x   = t - eta = (gamma*t^2 - 1)/(gamma*t - 1) > 0,
    H_gamma(t) = log(eta / t) + gamma*t * (1 - exp(-x)).

  EXACT FACTORIZATION OF dH_gamma/dt:
    dH_gamma/dt = [ (gamma*t - 1) * (1 - (1 - x)*exp(-x)) ] * P_gamma(t) / (t * (1 - t) * (gamma*t - 1)^2)
  where:
    P_gamma(t) = -(gamma^2 * t^3 - gamma^2 * t^2 - 2*gamma*t^2 + 3*gamma*t - 1) !

Verify EVERY algebraic and calculus claim of the complete analytic proof:
  1. Exact factorization identity (SymPy == 0)!
  2. Exact cubic root structure of P_gamma(t) on [1/sqrt(gamma), 1] for ALL gamma > 1!
     - Wait: check P_gamma(1/sqrt(gamma)) = (sqrt(gamma) - 1)*(sqrt(gamma) - 3)!!
       Wait: for 1 < gamma < 9: P_gamma(T_gel) < 0, P_gamma(1) = -(gamma - 1) < 0!
       For gamma = 9: P_gamma(1/3) = 0!
       For gamma > 9: P_gamma(T_gel) > 0? WAIT A SECOND!! CHECK THE SIGN AT T_gel FOR gamma > 9!!
       WAIT: if P_gamma(T_gel) > 0 for gamma > 9, wouldn't H_gamma(t) start INCREASING at T_gel for gamma > 9?!
       NO! Remember at t -> T_gel+, y_1'(T_gel+) = -infinity or finite? CHECK THE SIGN OF P_gamma(t) RIGHT NOW!!
"""
from __future__ import annotations

import sympy as sp
import mpmath as mp

mp.mp.dps = 50


def verify_all():
    g, t = sp.symbols("gamma t", positive=True)
    eta = (1 - t) / (g * t - 1)
    x = sp.simplify(t - eta)
    H = sp.log(eta / t) + g * t * (1 - sp.exp(-x))
    dH_dt = sp.diff(H, t)

    # Check 1 - x == g*t*eta!
    assert sp.simplify((1 - x) - g * t * eta) == 0
    print("[PASS] 1 - x == gamma * t * eta identically!")

    # Check exact factorization of dH/dt!
    P = -(g ** 2 * t ** 3 - g ** 2 * t ** 2 - 2 * g * t ** 2 + 3 * g * t - 1)
    factor_form = (g * t - 1) * (1 - (1 - x) * sp.exp(-x)) * P / (t * (1 - t) * (g * t - 1) ** 2)
    assert sp.simplify(dH_dt - factor_form) == 0
    print("[PASS] Exact factorization of dH_gamma/dt verified identically!")
    print(f"       P_gamma(t) = {P}")

    # Check P_gamma at endpoints t = 1/sqrt(gamma) and t = 1!
    s = sp.Symbol("s", positive=True)
    P_at_tg = sp.factor(P.subs({g: s ** 2, t: 1 / s}))
    P_at_1 = sp.factor(P.subs(t, 1))
    print(f"       P_gamma(1/s) = {P_at_tg}   (where s = sqrt(gamma))")
    print(f"       P_gamma(1)   = {P_at_1}")

    # WAIT A SECOND!! CHECK P_gamma'(t) AND ITS DISCRIMINANT!!
    dP = sp.diff(P, t)
    disc_P = sp.factor(sp.discriminant(P, t))
    print(f"       P_gamma'(t)  = {sp.factor(dP)}")
    print(f"       Disc(P_gamma, t) = {disc_P}")
    # Check roots of P_gamma(t) for various gamma!
    # Also check: what is the sign of H_gamma(t) right near t = 1/s + eps?
    eps = sp.Symbol("eps", positive=True)
    H_ser = sp.series(H.subs({g: s ** 2, t: 1 / s + eps}), eps, 0, 4).removeO()
    print(f"       Series H_gamma(1/s + eps) = {sp.factor(sp.simplify(H_ser.coeff(eps, 1)))}*eps + {sp.factor(sp.simplify(H_ser.coeff(eps, 2)))}*eps^2 + {sp.factor(sp.simplify(H_ser.coeff(eps, 3)))}*eps^3")

    # WAIT A SECOND!! LOOK AT THE COEFF OF eps^2 IN H_gamma(1/s + eps)!!
    # Why did s = 3 (gamma = 9) show up?!
    # Because at gamma = 9: y_1'(T_gel+) = 0? Let's check ACTUAL y_1'(t) near T_gel+ for gamma = 5, 7, 9, 15!!
    print("\n--- Checking ACTUAL y_1(t) and y_1'(t) near T_gel+ for gamma = 5, 6.6356, 7.5, 9, 15 ---")

    def solve_y(gv, tv):
        s1, s2 = mp.mpf("0"), mp.mpf("0")
        for _ in range(3000):
            ns1 = mp.exp(tv * (s2 - 1))
            ns2 = mp.exp(gv * tv * (s1 - 1))
            if abs(ns1 - s1) < mp.mpf("1e-40") and abs(ns2 - s2) < mp.mpf("1e-40"):
                return gv * tv * ns1, tv * ns2
            s1, s2 = ns1, ns2
        return gv * tv * s1, tv * ns2

    def H_num(gv, tv):
        et = (1 - tv) / (gv * tv - 1)
        return mp.log(et / tv) + gv * tv * (1 - mp.exp(et - tv))

    def P_num(gv, tv):
        return -(gv ** 2 * tv ** 3 - gv ** 2 * tv ** 2 - 2 * gv * tv ** 2 + 3 * gv * tv - 1)

    for g_fl in [2.0, 5.0, 6.6356, 7.5, 8.9, 9.0, 9.1, 15.0]:
        gv = mp.mpf(g_fl)
        tg = 1 / mp.sqrt(gv)
        # Check roots of P_gamma in (tg, 1)
        # P is cubic: -g^2 t^3 + (g^2 + 2g) t^2 - 3g t + 1 = 0
        # Solve numerically via polyroots
        roots = mp.polyroots([-gv ** 2, gv ** 2 + 2 * gv, -3 * gv, mp.mpf(1)])
        real_roots = sorted([float(r.real) for r in roots if abs(r.imag) < 1e-20])
        in_int = [r for r in real_roots if float(tg) < r < 1.0]
        # Check sign of y_1'(tg + 1e-6) and H(tg + 1e-6)
        t_near = tg + mp.mpf("1e-6")
        y1, y2 = solve_y(gv, t_near)
        dy1_sign = (1 - t_near) + y2 * (1 - gv * t_near)
        hv_near = H_num(gv, t_near)
        # Evaluate H at critical points in (tg, 1)
        crit_H = [(round(r, 5), float(H_num(gv, mp.mpf(r)))) for r in in_int]
        print(
            f"  gamma={g_fl:6.3f} (T_gel={float(tg):.4f}): P-roots={[round(r,4) for r in real_roots]} | "
            f"in (Tg,1): {crit_H} | near Tg+: y1'~{float(dy1_sign):+.2e}, H={float(hv_near):+.2e}"
        )

    # ALSO CHECK dH/dg ALONG THE CRITICAL CURVE P_gamma(t) = 0!!
    # Solve P_gamma(t) = 0 for gamma in terms of t?!
    # WAIT A SECOND!! P_gamma(t) IS ONLY QUADRATIC IN gamma!!
    #   (t^3 - t^2) * gamma^2 + (-2t^2 + 3t) * gamma - 1 = 0 !!
    #   WAIT: t^2 (1 - t) * gamma^2 - t (3 - 2t) * gamma + 1 = 0 !!
    #   OH!! MY!! GOD!! SOLVE FOR gamma(t) IN CLOSED FORM!!
    #   WAIT: LET u = gamma * t !!
    #   CHECK P_gamma(t) IN TERMS OF u = gamma * t AND t!!
    u = sp.Symbol("u", positive=True)
    P_ut = sp.expand(P.subs(g, u / t))
    print(f"\n  OH MY GOD!! P_gamma(t) in terms of u = gamma*t and t:")
    print(f"    P = {P_ut} = {sp.collect(P_ut, t)}")
    # Solve P_ut = 0 for t as a RATIONAL FUNCTION OF u = gamma * t!!
    t_of_u = sp.factor(sp.solve(P_ut, t)[0])
    print(f"    SOLVING P = 0 FOR t(u):  t(u) = {t_of_u} !!")
    # SUBSTITUTE t(u) AND gamma(u) = u / t(u) INTO H_gamma(t)!!
    g_of_u = sp.factor(u / t_of_u)
    eta_of_u = sp.factor(((1 - t) / (u - 1)).subs(t, t_of_u))
    x_of_u = sp.factor((t_of_u - eta_of_u))
    H_of_u = sp.simplify(H.subs({g: g_of_u, t: t_of_u}))
    print(f"    gamma(u) = {g_of_u}")
    print(f"    eta(u)   = {eta_of_u}")
    print(f"    x(u)     = {x_of_u}")
    print(f"    H(u)     = {H_of_u}")
    dH_du = sp.factor(sp.diff(H_of_u, u))
    print(f"    dH/du    = {dH_du}")


if __name__ == "__main__":
    verify_all()
