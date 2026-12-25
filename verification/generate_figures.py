#!/usr/bin/env python3
"""
Generate exact 50-digit mpmath data tables (.dat), native arXiv LaTeX/PGFPlots
figures (.tex), and standalone publication-grade SVG previews (.svg) for
Stage 3: Exact Post-Gelation Monotonicity Phase Diagram for Multidimensional
Lambert-Euler Inversion.
"""
from __future__ import annotations

import math
from pathlib import Path
import mpmath as mp

mp.mp.dps = 50

OUT_DIR = Path(__file__).resolve().parent.parent / "paper" / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def solve_y(gamma: mp.mpf, t: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
    """Solve y2 = t * exp(gamma * t * (exp(y2 - t) - 1)) on (0, t) to ~45 digits."""
    t_gel = 1 / mp.sqrt(gamma)
    if t <= t_gel:
        return gamma * t, t

    def f(y: mp.mpf) -> mp.mpf:
        return t * mp.exp(gamma * t * (mp.exp(y - t) - 1)) - y

    lo = mp.mpf(0)
    step = (t - lo) / 2
    hi = t - step
    while f(hi) >= 0:
        step /= 2
        hi = t - step
    for _ in range(160):
        mid = (lo + hi) / 2
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    y2 = (lo + hi) / 2
    y1 = gamma * t * mp.exp(y2 - t)
    return y1, y2


def H_u(u: mp.mpf) -> mp.mpf:
    return u * (1 - mp.exp(-(u - 3) / (u - 2))) - mp.log(u * u - 3 * u + 1)


def gamma_of_u(u: mp.mpf) -> mp.mpf:
    return (u * u * (u - 2)) / (u * u - 3 * u + 1)


def t_of_u(u: mp.mpf) -> mp.mpf:
    return (u * u - 3 * u + 1) / (u * (u - 2))


def find_uc() -> mp.mpf:
    lo, hi = mp.mpf(4), mp.mpf(5)
    for _ in range(180):
        mid = (lo + hi) / 2
        if H_u(mid) < 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def H_gamma_t(gamma: mp.mpf, t: mp.mpf) -> mp.mpf:
    """Exact closed-form sign-equivalent function H_gamma(t) for y_1'(t) on (T_gel, 1)."""
    x = (gamma * t * t - 1) / (gamma * t - 1)
    return mp.log((1 - t) / (t * (gamma * t - 1))) + gamma * t * (1 - mp.exp(-x))


def find_critical_points(gamma: mp.mpf) -> tuple[float | None, float | None]:
    """Find t_min (if gamma_c < gamma < 9) and t_max (if gamma > gamma_c) using closed-form H_gamma(t)."""
    t_gel = 1 / mp.sqrt(gamma)
    # Solve P_gamma(t) = 0 for u_+ > 4 (and u_- in (3,4) if gamma < 9) to bracket roots directly!
    # First find t_+ = peak of H_gamma on (t_gel, 1)
    lo_u, hi_u = mp.mpf(4), mp.mpf(4)
    while gamma_of_u(hi_u) < gamma:
        hi_u *= 2
    for _ in range(100):
        m = (lo_u + hi_u) / 2
        if gamma_of_u(m) < gamma:
            lo_u = m
        else:
            hi_u = m
    u_plus = (lo_u + hi_u) / 2
    t_plus = t_of_u(u_plus)

    # Bracket t_max in (t_plus, 1)
    if H_gamma_t(gamma, t_plus) <= 0:
        return None, None
    a, b = t_plus, mp.mpf("1") - mp.mpf("1e-18")
    for _ in range(100):
        m = (a + b) / 2
        if H_gamma_t(gamma, m) > 0:
            a = m
        else:
            b = m
    t_max = float((a + b) / 2)

    if gamma >= 9:
        return None, t_max

    # Bracket t_min in (t_minus, t_plus) where u_minus in (3, 4) solves gamma(u) = gamma
    lo_m, hi_m = mp.mpf(3), mp.mpf(4)
    for _ in range(100):
        m = (lo_m + hi_m) / 2
        if gamma_of_u(m) > gamma:
            lo_m = m
        else:
            hi_m = m
    u_minus = (lo_m + hi_m) / 2
    t_minus = t_of_u(u_minus)
    a, b = t_minus, t_plus
    for _ in range(100):
        m = (a + b) / 2
        if H_gamma_t(gamma, m) < 0:
            a = m
        else:
            b = m
    t_min = float((a + b) / 2)
    return t_min, t_max


def write_dat(path: Path, header: str, rows: list[tuple[float, ...]]) -> None:
    lines = [header]
    for r in rows:
        lines.append(" ".join(f"{x:.10f}" for x in r))
    path.write_text("\n".join(lines) + "\n")


# Okabe-Ito colorblind-safe palette
C_BLUE = "#0072B2"
C_ORANGE = "#D55E00"
C_GREEN = "#009E73"
C_PURPLE = "#CC79A7"
C_SKY = "#56B4E9"
C_GOLD = "#E69F00"
C_DARK = "#222222"
C_GREY = "#666666"
C_GRID = "#E5E7EB"


def svg_polyline(pts: list[tuple[float, float]]) -> str:
    return " ".join(f"{x:.2f},{y:.2f}" for x, y in pts)


def main() -> None:
    u_c = find_uc()
    g_c = gamma_of_u(u_c)
    t_c = t_of_u(u_c)
    print(f"u_c = {mp.nstr(u_c, 22)}")
    print(f"gamma_c = {mp.nstr(g_c, 22)}")
    print(f"t_c = {mp.nstr(t_c, 22)}")

    # 1. Trajectories y1(t)/sqrt(gamma) for Fig 1(a)
    gammas_a = [
        ("g4", mp.mpf(4), "gamma=4 (Regime I)"),
        ("gc", g_c, "gamma=gamma_c"),
        ("g75", mp.mpf("7.5"), "gamma=7.5 (AKOS Fig. 1)"),
        ("g9", mp.mpf(9), "gamma=9"),
        ("g12", mp.mpf(12), "gamma=12 (Regime III)"),
    ]
    traj_data: dict[str, list[tuple[float, float]]] = {}
    crit_marks: dict[str, list[tuple[float, float]]] = {}
    t_end = mp.mpf("1.25")
    for tag, g, _label in gammas_a:
        t0 = 1 / mp.sqrt(g)
        rows = []
        pts = []
        npts = 220
        for i in range(npts + 1):
            # Denser sampling near t0
            s = mp.mpf(i) / npts
            t = t0 + (t_end - t0) * (s ** mp.mpf("1.35"))
            y1, y2 = solve_y(g, t)
            ynorm = float(y1 / mp.sqrt(g))
            rows.append((float(t), float(y1), ynorm, float(y2)))
            pts.append((float(t), ynorm))
        write_dat(OUT_DIR / f"traj_{tag}.dat", "t y1 y1norm y2", rows)
        traj_data[tag] = pts
        if tag == "gc":
            y1c, _ = solve_y(g_c, t_c)
            crit_marks[tag] = [(float(t_c), float(y1c / mp.sqrt(g_c)))]
        elif tag in ("g75", "g12"):
            tmin, tmax = find_critical_points(g)
            marks = []
            if tmin is not None:
                y1m, _ = solve_y(g, mp.mpf(tmin))
                marks.append((tmin, float(y1m / mp.sqrt(g))))
            if tmax is not None:
                y1M, _ = solve_y(g, mp.mpf(tmax))
                marks.append((tmax, float(y1M / mp.sqrt(g))))
            crit_marks[tag] = marks
            print(f"{tag}: critical points = {marks}")
        elif tag == "g9":
            crit_marks[tag] = [(1.0 / 3.0, 1.0)]

    # 2. Phase boundary curves for Fig 1(b): t_gel(g), t_min(g), t_max(g)
    g_gel_rows = []
    for i in range(261):
        g = 1.0 + 13.0 * i / 260.0
        g_gel_rows.append((g, 1.0 / math.sqrt(g)))
    write_dat(OUT_DIR / "phase_tgel.dat", "gamma tgel", g_gel_rows)

    tmin_rows = [(float(g_c), float(t_c))]
    tmax_rows = [(float(g_c), float(t_c))]
    # Dense near gamma_c, then up to 9, then up to 14
    g_grid_2 = (
        [float(g_c) + 0.002 * (1.35 ** k) for k in range(22) if float(g_c) + 0.002 * (1.35 ** k) < 8.95]
        + [float(g_c) + (9.0 - float(g_c)) * (k / 60.0) for k in range(1, 60)]
        + [8.96, 8.98, 8.995]
    )
    g_grid_2 = sorted(set(g for g in g_grid_2 if float(g_c) < g < 9.0))
    for g in g_grid_2:
        tmn, tmx = find_critical_points(mp.mpf(g))
        if tmn is not None:
            tmin_rows.append((g, tmn))
        if tmx is not None:
            tmax_rows.append((g, tmx))
    tmin_rows.append((9.0, 1.0 / 3.0))
    _, tmax_9 = find_critical_points(mp.mpf(9))
    assert tmax_9 is not None
    tmax_rows.append((9.0, tmax_9))

    for k in range(1, 51):
        g = 9.0 + 5.0 * k / 50.0
        _, tmx = find_critical_points(mp.mpf(g))
        assert tmx is not None
        tmax_rows.append((g, tmx))

    write_dat(OUT_DIR / "phase_tmin.dat", "gamma tmin", tmin_rows)
    write_dat(OUT_DIR / "phase_tmax.dat", "gamma tmax", tmax_rows)

    # 3. Fig 2(a): H(u) on [4, 7.5]
    hu_rows = []
    for i in range(181):
        u = mp.mpf(4) + mp.mpf("3.5") * i / 180
        hu_rows.append((float(u), float(H_u(u))))
    write_dat(OUT_DIR / "H_of_u.dat", "u Hu", hu_rows)

    # 4. Fig 2(b): Monotone s1, s2, M_tot/(gamma+1) vs non-monotone y1/sqrt(gamma) at gamma = 7.5 and 12
    mass_data: dict[str, list[tuple[float, float, float, float, float]]] = {}
    for tag, g in [("g75", mp.mpf("7.5")), ("g12", mp.mpf(12))]:
        t0 = 1 / mp.sqrt(g)
        rows = []
        for i in range(181):
            s = mp.mpf(i) / 180
            t = t0 + (mp.mpf("1.25") - t0) * (s ** mp.mpf("1.3"))
            y1, y2 = solve_y(g, t)
            s1 = float(y1 / (g * t))
            s2 = float(y2 / t)
            mtot_norm = float((y1 + y2) / ((g + 1) * t))
            y1_norm = float(y1 / mp.sqrt(g))
            rows.append((float(t), s1, s2, mtot_norm, y1_norm))
        write_dat(OUT_DIR / f"masses_{tag}.dat", "t s1 s2 mtot_norm y1_norm", rows)
        mass_data[tag] = rows

    # Print exact AKOS gamma=7.5 extrema for caption verification
    tmin75, tmax75 = find_critical_points(mp.mpf("7.5"))
    y1_min75, _ = solve_y(mp.mpf("7.5"), mp.mpf(tmin75))
    y1_max75, _ = solve_y(mp.mpf("7.5"), mp.mpf(tmax75))
    print(f"gamma=7.5: T_gel={1/math.sqrt(7.5):.6f}, t_min={tmin75:.6f} (y1={float(y1_min75):.6f}, norm={float(y1_min75/mp.sqrt('7.5')):.6f}), "
          f"t_max={tmax75:.6f} (y1={float(y1_max75):.6f}, norm={float(y1_max75/mp.sqrt('7.5')):.6f})")
    _, tmax12 = find_critical_points(mp.mpf(12))
    y1_max12, _ = solve_y(mp.mpf(12), mp.mpf(tmax12))
    print(f"gamma=12: T_gel={1/math.sqrt(12):.6f}, t_max={tmax12:.6f} (y1={float(y1_max12):.6f}, norm={float(y1_max12/mp.sqrt(12)):.6f})")

    # Build Figure 1 SVG
    build_fig1_svg(
        OUT_DIR / "fig1_phase_diagram.svg",
        traj_data,
        crit_marks,
        g_gel_rows,
        tmin_rows,
        tmax_rows,
        float(g_c),
        float(t_c),
        tmin75,
        tmax75,
    )
    # Build Figure 2 SVG
    build_fig2_svg(
        OUT_DIR / "fig2_H_and_masses.svg",
        hu_rows,
        float(u_c),
        mass_data,
    )
    # Build LaTeX PGFPlots Figure 1 & Figure 2 (.tex)
    build_fig1_tex(OUT_DIR / "fig1_phase_diagram.tex", float(g_c), float(t_c), tmin75, tmax75, crit_marks)
    build_fig2_tex(OUT_DIR / "fig2_H_and_masses.tex", float(u_c))
    print("Generated Stage 3 figures successfully in", OUT_DIR)


def build_fig1_svg(
    out_path: Path,
    traj_data: dict[str, list[tuple[float, float]]],
    crit_marks: dict[str, list[tuple[float, float]]],
    g_gel_rows: list[tuple[float, float]],
    tmin_rows: list[tuple[float, float]],
    tmax_rows: list[tuple[float, float]],
    g_c: float,
    t_c: float,
    tmin75: float,
    tmax75: float,
) -> None:
    W, H = 1040, 440
    # Panel (a): x in [68, 490], y in [42, 372]
    ax1, ay1, aw1, ah1 = 68.0, 42.0, 422.0, 330.0
    # Panel (b): x in [580, 1008], y in [42, 372]
    ax2, ay2, aw2, ah2 = 580.0, 42.0, 428.0, 330.0

    def map1(t: float, y: float) -> tuple[float, float]:
        # t in [0.25, 1.25], y in [0.40, 1.36]
        x = ax1 + (t - 0.25) / 1.00 * aw1
        py = ay1 + (1.36 - y) / 0.96 * ah1
        return x, py

    def map2(g: float, t: float) -> tuple[float, float]:
        # g in [1.0, 14.0], t in [0.20, 1.05]
        x = ax2 + (g - 1.0) / 13.0 * aw2
        py = ay2 + (1.05 - t) / 0.85 * ah2
        return x, py

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<rect width="100%" height="100%" fill="#FFFFFF"/>',
        '<style>',
        'text { font-family: "Helvetica Neue", Helvetica, Arial, sans-serif; fill: #1F2937; }',
        '.panel-lbl { font-size: 15px; font-weight: 700; }',
        '.axis-lbl { font-size: 13px; font-weight: 600; }',
        '.tick-lbl { font-size: 11px; fill: #4B5563; }',
        '.curve-lbl { font-size: 11.5px; font-weight: 600; }',
        '.annot { font-size: 10.5px; fill: #374151; }',
        '</style>',
        '<defs>',
        f'<clipPath id="clip1"><rect x="{ax1}" y="{ay1}" width="{aw1}" height="{ah1}"/></clipPath>',
        f'<clipPath id="clip2"><rect x="{ax2}" y="{ay2}" width="{aw2}" height="{ah2}"/></clipPath>',
        '</defs>',
    ]

    # --- Panel (a) ---
    parts.append(f'<text x="{ax1 - 4}" y="24" class="panel-lbl">(a) Normalized trajectory y₁(t) / √γ on (T_gel, 1.25]</text>')
    # Grid & ticks Panel (a)
    for tv in [0.4, 0.6, 0.8, 1.0, 1.2]:
        x, _ = map1(tv, 0.4)
        parts.append(f'<line x1="{x:.1f}" y1="{ay1}" x2="{x:.1f}" y2="{ay1+ah1}" stroke="{C_GRID}" stroke-width="1"/>')
        parts.append(f'<text x="{x:.1f}" y="{ay1+ah1+18}" text-anchor="middle" class="tick-lbl">{tv:.1f}</text>')
    for yv in [0.4, 0.6, 0.8, 1.0, 1.2]:
        _, py = map1(0.25, yv)
        parts.append(f'<line x1="{ax1}" y1="{py:.1f}" x2="{ax1+aw1}" y2="{py:.1f}" stroke="{C_GRID}" stroke-width="1"/>')
        parts.append(f'<text x="{ax1-8}" y="{py+4:.1f}" text-anchor="end" class="tick-lbl">{yv:.1f}</text>')
    # Reference y=1 dashed line
    _, y1ref = map1(0.25, 1.0)
    parts.append(f'<line x1="{ax1}" y1="{y1ref:.1f}" x2="{ax1+aw1}" y2="{y1ref:.1f}" stroke="#9CA3AF" stroke-width="1" stroke-dasharray="4,3"/>')

    # Plot curves Panel (a)
    styles = [
        ("g4", C_GREY, "1.8", "6,3"),
        ("gc", C_SKY, "2.2", ""),
        ("g75", C_ORANGE, "2.8", ""),
        ("g9", C_GREEN, "2.2", ""),
        ("g12", C_BLUE, "2.4", ""),
    ]
    parts.append('<g clip-path="url(#clip1)">')
    for tag, col, sw, dash in styles:
        pts = [map1(t, y) for t, y in traj_data[tag]]
        dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
        parts.append(f'<polyline fill="none" stroke="{col}" stroke-width="{sw}"{dash_attr} points="{svg_polyline(pts)}"/>')
        # Mark T_gel starting point (hollow circle)
        x0, y0 = pts[0]
        parts.append(f'<circle cx="{x0:.1f}" cy="{y0:.1f}" r="3.2" fill="#FFFFFF" stroke="{col}" stroke-width="1.6"/>')
    # Mark critical points
    for tag, col in [("gc", C_SKY), ("g75", C_ORANGE), ("g12", C_BLUE)]:
        for tc_m, yc_m in crit_marks[tag]:
            xm, ym = map1(tc_m, yc_m)
            parts.append(f'<circle cx="{xm:.1f}" cy="{ym:.1f}" r="4.0" fill="{col}" stroke="#FFFFFF" stroke-width="1.2"/>')
    parts.append('</g>')

    # Direct curve labels Panel (a) — carefully positioned with zero overlap
    label_specs = [
        (0.76, 0.56, "γ = 4 (I)", C_GREY, "start"),
        (0.95, 0.80, "γ = γ_c ≈ 6.636", C_SKY, "start"),
        (0.95, 0.99, "γ = 7.5 (II, AKOS)", C_ORANGE, "start"),
        (0.94, 1.13, "γ = 9", C_GREEN, "start"),
        (0.68, 1.30, "γ = 12 (III)", C_BLUE, "start"),
    ]
    for tl, yl, txt, col, anch in label_specs:
        xl, pyl = map1(tl, yl)
        parts.append(f'<text x="{xl:.1f}" y="{pyl:.1f}" text-anchor="{anch}" class="curve-lbl" fill="{col}">{txt}</text>')

    # Subtle inset zoom box inside Panel (a) showing the Regime II non-monotonicity of gamma=7.5!
    ix, iy, iw, ih = 82.0, 246.0, 166.0, 114.0
    parts.append(f'<rect x="{ix}" y="{iy}" width="{iw}" height="{ih}" fill="#FFFBF7" stroke="{C_ORANGE}" stroke-width="1.1" rx="3"/>')
    parts.append(f'<text x="{ix+7}" y="{iy+14}" font-size="9.5" font-weight="700" fill="{C_ORANGE}">Zoom: γ = 7.5 (Regime II)</text>')
    # Map t in [0.35, 0.98], ynorm in [0.980, 1.032]
    def map_in(t: float, y: float) -> tuple[float, float]:
        return ix + 10 + (t - 0.35) / 0.63 * (iw - 20), iy + 22 + (1.032 - y) / 0.052 * (ih - 34)
    in_pts = [map_in(t, y) for t, y in traj_data["g75"] if 0.35 <= t <= 0.98]
    parts.append(f'<polyline fill="none" stroke="{C_ORANGE}" stroke-width="2.0" points="{svg_polyline(in_pts)}"/>')
    m_min, m_max = crit_marks["g75"][0], crit_marks["g75"][1]
    xmn_i, ymn_i = map_in(*m_min)
    xmx_i, ymx_i = map_in(*m_max)
    parts.append(f'<circle cx="{xmn_i:.1f}" cy="{ymn_i:.1f}" r="3.2" fill="{C_ORANGE}" stroke="#FFFFFF" stroke-width="1"/>')
    parts.append(f'<circle cx="{xmx_i:.1f}" cy="{ymx_i:.1f}" r="3.2" fill="{C_ORANGE}" stroke="#FFFFFF" stroke-width="1"/>')
    parts.append(f'<text x="{xmn_i+10:.1f}" y="{ymn_i+13:.1f}" text-anchor="middle" font-size="8.8" fill="#7C2D12">t_min≈0.464</text>')
    parts.append(f'<text x="{xmx_i-16:.1f}" y="{ymx_i-6:.1f}" text-anchor="middle" font-size="8.8" fill="#7C2D12">t_max≈0.902</text>')

    # Panel (a) border & axis labels
    parts.append(f'<rect x="{ax1}" y="{ay1}" width="{aw1}" height="{ah1}" fill="none" stroke="{C_DARK}" stroke-width="1.2"/>')
    parts.append(f'<text x="{ax1 + aw1/2:.1f}" y="{H - 16}" text-anchor="middle" class="axis-lbl">Time t</text>')
    parts.append(f'<text x="20" y="{ay1 + ah1/2:.1f}" text-anchor="middle" transform="rotate(-90 20 {ay1 + ah1/2:.1f})" class="axis-lbl">y₁(t) / √γ</text>')

    # --- Panel (b): Three-Regime Phase Diagram ---
    parts.append(f'<text x="{ax2 - 4}" y="24" class="panel-lbl">(b) Exact three-regime phase diagram in (γ, t)</text>')
    # Shaded vertical regime bands inside clip2
    x_g1, _ = map2(1.0, 0.2)
    x_gc, _ = map2(g_c, 0.2)
    x_g9, _ = map2(9.0, 0.2)
    x_g14, _ = map2(14.0, 0.2)
    parts.append('<g clip-path="url(#clip2)">')
    parts.append(f'<rect x="{x_g1:.1f}" y="{ay2}" width="{x_gc - x_g1:.1f}" height="{ah2}" fill="#F3F4F6" opacity="0.65"/>')
    parts.append(f'<rect x="{x_gc:.1f}" y="{ay2}" width="{x_g9 - x_gc:.1f}" height="{ah2}" fill="#FFF7ED" opacity="0.85"/>')
    parts.append(f'<rect x="{x_g9:.1f}" y="{ay2}" width="{x_g14 - x_g9:.1f}" height="{ah2}" fill="#EFF6FF" opacity="0.75"/>')

    # Shaded pre-gelation region below t_gel(gamma)
    gel_poly = [map2(g, t) for g, t in g_gel_rows] + [map2(14.0, 0.20), map2(1.0, 0.20)]
    parts.append(f'<polygon points="{svg_polyline(gel_poly)}" fill="#E5E7EB" opacity="0.75"/>')

    # Grid lines Panel (b)
    for gv in [2, 4, 6, 8, 10, 12, 14]:
        xg, _ = map2(gv, 0.2)
        parts.append(f'<line x1="{xg:.1f}" y1="{ay2}" x2="{xg:.1f}" y2="{ay2+ah2}" stroke="#FFFFFF" stroke-width="1"/>')
    for tv in [0.2, 0.4, 0.6, 0.8, 1.0]:
        _, yt = map2(1.0, tv)
        parts.append(f'<line x1="{ax2}" y1="{yt:.1f}" x2="{ax2+aw2}" y2="{yt:.1f}" stroke="#FFFFFF" stroke-width="1"/>')

    # Regime boundary vertical lines at gamma_c and gamma = 9
    parts.append(f'<line x1="{x_gc:.1f}" y1="{ay2}" x2="{x_gc:.1f}" y2="{ay2+ah2}" stroke="{C_ORANGE}" stroke-width="1.3" stroke-dasharray="4,3"/>')
    parts.append(f'<line x1="{x_g9:.1f}" y1="{ay2}" x2="{x_g9:.1f}" y2="{ay2+ah2}" stroke="{C_GREEN}" stroke-width="1.3" stroke-dasharray="4,3"/>')

    # AKOS Fig. 1 slice at gamma = 7.5
    x75, y75_min = map2(7.5, tmin75)
    _, y75_max = map2(7.5, tmax75)
    parts.append(f'<line x1="{x75:.1f}" y1="{y75_min:.1f}" x2="{x75:.1f}" y2="{y75_max:.1f}" stroke="{C_ORANGE}" stroke-width="2.0" stroke-dasharray="2,2"/>')

    # Curves: t_gel, t_min, t_max
    pts_gel = [map2(g, t) for g, t in g_gel_rows]
    pts_min = [map2(g, t) for g, t in tmin_rows]
    pts_max = [map2(g, t) for g, t in tmax_rows]
    parts.append(f'<polyline fill="none" stroke="{C_DARK}" stroke-width="1.8" stroke-dasharray="5,3" points="{svg_polyline(pts_gel)}"/>')
    parts.append(f'<polyline fill="none" stroke="{C_ORANGE}" stroke-width="2.6" points="{svg_polyline(pts_min)}"/>')
    parts.append(f'<polyline fill="none" stroke="{C_BLUE}" stroke-width="2.6" points="{svg_polyline(pts_max)}"/>')

    # Special points: (gamma_c, t_c), (9, 1/3), and AKOS (7.5, tmin/tmax)
    xgc_p, ytc_p = map2(g_c, t_c)
    xg9_p, yt9_p = map2(9.0, 1.0 / 3.0)
    parts.append(f'<circle cx="{xgc_p:.1f}" cy="{ytc_p:.1f}" r="4.8" fill="{C_DARK}" stroke="#FFFFFF" stroke-width="1.4"/>')
    parts.append(f'<circle cx="{xg9_p:.1f}" cy="{yt9_p:.1f}" r="4.8" fill="{C_GREEN}" stroke="#FFFFFF" stroke-width="1.4"/>')
    parts.append(f'<circle cx="{x75:.1f}" cy="{y75_min:.1f}" r="3.6" fill="{C_ORANGE}" stroke="#FFFFFF" stroke-width="1.1"/>')
    parts.append(f'<circle cx="{x75:.1f}" cy="{y75_max:.1f}" r="3.6" fill="{C_BLUE}" stroke="#FFFFFF" stroke-width="1.1"/>')
    parts.append('</g>')

    # Ticks Panel (b)
    for gv in [2, 4, 6, 8, 10, 12, 14]:
        xg, _ = map2(gv, 0.2)
        parts.append(f'<text x="{xg:.1f}" y="{ay2+ah2+18}" text-anchor="middle" class="tick-lbl">{gv}</text>')
    for tv in [0.2, 0.4, 0.6, 0.8, 1.0]:
        _, yt = map2(1.0, tv)
        parts.append(f'<text x="{ax2-8}" y="{yt+4:.1f}" text-anchor="end" class="tick-lbl">{tv:.1f}</text>')

    # Regime headers & direct annotations in Panel (b)
    xm1, _ = map2(3.8, 1.0)
    xm2, _ = map2(7.82, 1.0)
    xm3, _ = map2(11.5, 1.0)
    parts.append(f'<text x="{xm1:.1f}" y="{ay2+20}" text-anchor="middle" class="curve-lbl" fill="#374151">Regime I</text>')
    parts.append(f'<text x="{xm1:.1f}" y="{ay2+34}" text-anchor="middle" class="annot">y₁′ &lt; 0</text>')
    parts.append(f'<text x="{xm2:.1f}" y="{ay2+20}" text-anchor="middle" class="curve-lbl" fill="{C_ORANGE}">Regime II</text>')
    parts.append(f'<text x="{xm2:.1f}" y="{ay2+34}" text-anchor="middle" class="annot">dec–inc–dec</text>')
    parts.append(f'<text x="{xm3:.1f}" y="{ay2+20}" text-anchor="middle" class="curve-lbl" fill="{C_BLUE}">Regime III</text>')
    parts.append(f'<text x="{xm3:.1f}" y="{ay2+34}" text-anchor="middle" class="annot">inc–dec</text>')

    # Curve and bifurcation labels Panel (b)
    x_lmax, y_lmax = map2(11.6, 0.89)
    parts.append(f'<text x="{x_lmax:.1f}" y="{y_lmax:.1f}" text-anchor="middle" class="curve-lbl" fill="{C_BLUE}">t_max(γ)</text>')
    x_lmin, y_lmin = map2(8.15, 0.50)
    parts.append(f'<text x="{x_lmin:.1f}" y="{y_lmin:.1f}" text-anchor="start" class="curve-lbl" fill="{C_ORANGE}">t_min(γ)</text>')
    x_lgel, y_lgel = map2(4.2, 0.36)
    parts.append(f'<text x="{x_lgel:.1f}" y="{y_lgel:.1f}" text-anchor="middle" class="annot">Pre-gelation (t ≤ 1/√γ)</text>')
    parts.append(f'<text x="{xgc_p-8:.1f}" y="{ytc_p-8:.1f}" text-anchor="end" class="annot" font-weight="600">(γ_c, t_c) ≈ (6.64, 0.71)</text>')
    parts.append(f'<text x="{xg9_p+8:.1f}" y="{yt9_p+14:.1f}" text-anchor="start" class="annot" font-weight="600">(9, 1/3)</text>')
    parts.append(f'<text x="{x75:.1f}" y="{ay2+ah2-10}" text-anchor="middle" font-size="9.5" font-weight="600" fill="{C_ORANGE}">AKOS γ=7.5</text>')

    parts.append(f'<rect x="{ax2}" y="{ay2}" width="{aw2}" height="{ah2}" fill="none" stroke="{C_DARK}" stroke-width="1.2"/>')
    parts.append(f'<text x="{ax2 + aw2/2:.1f}" y="{H - 16}" text-anchor="middle" class="axis-lbl">Asymmetry ratio γ = α₁ / α₂</text>')
    parts.append(f'<text x="{ax2 - 44:.1f}" y="{ay2 + ah2/2:.1f}" text-anchor="middle" transform="rotate(-90 {ax2 - 44:.1f} {ay2 + ah2/2:.1f})" class="axis-lbl">Time t</text>')

    parts.append('</svg>')
    out_path.write_text("\n".join(parts))


def build_fig2_svg(
    out_path: Path,
    hu_rows: list[tuple[float, float]],
    u_c: float,
    mass_data: dict[str, list[tuple[float, float, float, float, float]]],
) -> None:
    W, H = 1040, 420
    ax1, ay1, aw1, ah1 = 68.0, 42.0, 422.0, 312.0
    ax2, ay2, aw2, ah2 = 580.0, 42.0, 428.0, 312.0

    def map1(u: float, hu: float) -> tuple[float, float]:
        # u in [4.0, 7.5], hu in [-0.25, 0.90]
        x = ax1 + (u - 4.0) / 3.5 * aw1
        y = ay1 + (0.90 - hu) / 1.15 * ah1
        return x, y

    def map2(t: float, val: float) -> tuple[float, float]:
        # t in [0.25, 1.25], val in [0.0, 1.36]
        x = ax2 + (t - 0.25) / 1.00 * aw2
        y = ay2 + (1.36 - val) / 1.36 * ah2
        return x, y

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<rect width="100%" height="100%" fill="#FFFFFF"/>',
        '<style>',
        'text { font-family: "Helvetica Neue", Helvetica, Arial, sans-serif; fill: #1F2937; }',
        '.panel-lbl { font-size: 15px; font-weight: 700; }',
        '.axis-lbl { font-size: 13px; font-weight: 600; }',
        '.tick-lbl { font-size: 11px; fill: #4B5563; }',
        '.curve-lbl { font-size: 11.5px; font-weight: 600; }',
        '.annot { font-size: 10.5px; fill: #374151; }',
        '</style>',
        '<defs>',
        f'<clipPath id="c1"><rect x="{ax1}" y="{ay1}" width="{aw1}" height="{ah1}"/></clipPath>',
        f'<clipPath id="c2"><rect x="{ax2}" y="{ay2}" width="{aw2}" height="{ah2}"/></clipPath>',
        '</defs>',
    ]

    # Panel (a): H(u)
    parts.append(f'<text x="{ax1 - 4}" y="24" class="panel-lbl">(a) One-variable reduction H(u) and unique root u_c ∈ (4, 5)</text>')
    for uv in [4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 7.5]:
        x, _ = map1(uv, 0.0)
        parts.append(f'<line x1="{x:.1f}" y1="{ay1}" x2="{x:.1f}" y2="{ay1+ah1}" stroke="{C_GRID}" stroke-width="1"/>')
        parts.append(f'<text x="{x:.1f}" y="{ay1+ah1+18}" text-anchor="middle" class="tick-lbl">{uv:.1f}</text>')
    for hv in [-0.2, 0.0, 0.2, 0.4, 0.6, 0.8]:
        _, y = map1(4.0, hv)
        parts.append(f'<line x1="{ax1}" y1="{y:.1f}" x2="{ax1+aw1}" y2="{y:.1f}" stroke="{C_GRID}" stroke-width="1"/>')
        parts.append(f'<text x="{ax1-8}" y="{y+4:.1f}" text-anchor="end" class="tick-lbl">{hv:.1f}</text>')
    _, yzero = map1(4.0, 0.0)
    parts.append(f'<line x1="{ax1}" y1="{yzero:.1f}" x2="{ax1+aw1}" y2="{yzero:.1f}" stroke="{C_DARK}" stroke-width="1.1" stroke-dasharray="4,3"/>')

    pts_h = [map1(u, hu) for u, hu in hu_rows]
    parts.append('<g clip-path="url(#c1)">')
    parts.append(f'<polyline fill="none" stroke="{C_BLUE}" stroke-width="2.8" points="{svg_polyline(pts_h)}"/>')
    x4, y4 = map1(4.0, float(H_u(mp.mpf(4))))
    x5, y5 = map1(5.0, float(H_u(mp.mpf(5))))
    xuc, yuc = map1(u_c, 0.0)
    parts.append(f'<circle cx="{x4:.1f}" cy="{y4:.1f}" r="4.0" fill="{C_GREY}" stroke="#FFFFFF" stroke-width="1.2"/>')
    parts.append(f'<circle cx="{x5:.1f}" cy="{y5:.1f}" r="4.0" fill="{C_GREEN}" stroke="#FFFFFF" stroke-width="1.2"/>')
    parts.append(f'<circle cx="{xuc:.1f}" cy="{yuc:.1f}" r="5.2" fill="{C_ORANGE}" stroke="#FFFFFF" stroke-width="1.4"/>')
    parts.append('</g>')

    parts.append(f'<text x="{x4+8:.1f}" y="{y4+30:.1f}" class="annot">H(4) ≈ −0.036 &lt; 0</text>')
    parts.append(f'<text x="{xuc+10:.1f}" y="{yuc+16:.1f}" class="curve-lbl" fill="{C_ORANGE}">u_c ≈ 4.70224</text>')
    parts.append(f'<text x="{x5-6:.1f}" y="{y5-14:.1f}" text-anchor="end" class="annot" fill="{C_GREEN}">H(5) ≈ +0.035 &gt; 0</text>')
    parts.append(f'<rect x="{ax1}" y="{ay1}" width="{aw1}" height="{ah1}" fill="none" stroke="{C_DARK}" stroke-width="1.2"/>')
    parts.append(f'<text x="{ax1 + aw1/2:.1f}" y="{H - 16}" text-anchor="middle" class="axis-lbl">Auxiliary parameter u = γ t_c + 2</text>')
    parts.append(f'<text x="20" y="{ay1 + ah1/2:.1f}" text-anchor="middle" transform="rotate(-90 20 {ay1 + ah1/2:.1f})" class="axis-lbl">H(u)</text>')

    # Panel (b): Monotone s1, s2, M_tot/(gamma+1) vs non-monotone y1/sqrt(gamma) at gamma = 12
    parts.append(f'<text x="{ax2 - 4}" y="24" class="panel-lbl">(b) Monotone s_i(t), M_tot(t) vs. non-monotone y₁(t) (γ = 12)</text>')
    for tv in [0.4, 0.6, 0.8, 1.0, 1.2]:
        x, _ = map2(tv, 0.0)
        parts.append(f'<line x1="{x:.1f}" y1="{ay2}" x2="{x:.1f}" y2="{ay2+ah2}" stroke="{C_GRID}" stroke-width="1"/>')
        parts.append(f'<text x="{x:.1f}" y="{ay2+ah2+18}" text-anchor="middle" class="tick-lbl">{tv:.1f}</text>')
    for vv in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2]:
        _, y = map2(0.25, vv)
        parts.append(f'<line x1="{ax2}" y1="{y:.1f}" x2="{ax2+aw2}" y2="{y:.1f}" stroke="{C_GRID}" stroke-width="1"/>')
        parts.append(f'<text x="{ax2-8}" y="{y+4:.1f}" text-anchor="end" class="tick-lbl">{vv:.1f}</text>')

    rows12 = mass_data["g12"]
    pts_y1 = [map2(r[0], r[4]) for r in rows12]
    pts_s1 = [map2(r[0], r[1]) for r in rows12]
    pts_mt = [map2(r[0], r[3]) for r in rows12]
    pts_s2 = [map2(r[0], r[2]) for r in rows12]
    parts.append('<g clip-path="url(#c2)">')
    parts.append(f'<polyline fill="none" stroke="{C_ORANGE}" stroke-width="2.4" stroke-dasharray="6,3" points="{svg_polyline(pts_y1)}"/>')
    parts.append(f'<polyline fill="none" stroke="{C_BLUE}" stroke-width="2.5" points="{svg_polyline(pts_s1)}"/>')
    parts.append(f'<polyline fill="none" stroke="{C_DARK}" stroke-width="2.2" stroke-dasharray="2,2" points="{svg_polyline(pts_mt)}"/>')
    parts.append(f'<polyline fill="none" stroke="{C_GREEN}" stroke-width="2.5" points="{svg_polyline(pts_s2)}"/>')
    parts.append('</g>')

    # Direct curve labels Panel (b)
    xl1, yl1 = map2(0.64, 1.31)
    parts.append(f'<text x="{xl1:.1f}" y="{yl1:.1f}" class="curve-lbl" fill="{C_ORANGE}">y₁(t)/√12 (non-monotone)</text>')
    xl2, yl2 = map2(0.75, 0.60)
    parts.append(f'<text x="{xl2:.1f}" y="{yl2:.1f}" class="curve-lbl" fill="{C_BLUE}">s₁(t) = y₁/(12t) (strictly ↓)</text>')
    xl3, yl3 = map2(0.75, 0.43)
    parts.append(f'<text x="{xl3:.1f}" y="{yl3:.1f}" class="curve-lbl" fill="{C_DARK}">M_tot(t)/13 (strictly ↓)</text>')
    xl4, yl4 = map2(0.45, 0.14)
    parts.append(f'<text x="{xl4:.1f}" y="{yl4:.1f}" class="curve-lbl" fill="{C_GREEN}">s₂(t) = y₂/t (strictly ↓)</text>')

    parts.append(f'<rect x="{ax2}" y="{ay2}" width="{aw2}" height="{ah2}" fill="none" stroke="{C_DARK}" stroke-width="1.2"/>')
    parts.append(f'<text x="{ax2 + aw2/2:.1f}" y="{H - 16}" text-anchor="middle" class="axis-lbl">Time t</text>')
    parts.append(f'<text x="{ax2 - 44:.1f}" y="{ay2 + ah2/2:.1f}" text-anchor="middle" transform="rotate(-90 {ax2 - 44:.1f} {ay2 + ah2/2:.1f})" class="axis-lbl">Normalized value</text>')

    parts.append('</svg>')
    out_path.write_text("\n".join(parts))


def build_fig1_tex(
    out_path: Path,
    g_c: float,
    t_c: float,
    tmin75: float,
    tmax75: float,
    crit_marks: dict[str, list[tuple[float, float]]],
) -> None:
    gc_pt = crit_marks["gc"][0]
    g75_min, g75_max = crit_marks["g75"][0], crit_marks["g75"][1]
    g12_max = crit_marks["g12"][0]
    tex = rf"""% Native PGFPlots figure for arXiv/LaTeX compilation (data from figures/*.dat)
\begin{{tikzpicture}}
\begin{{groupplot}}[
  group style={{group size=2 by 1, horizontal sep=1.55cm}},
  width=0.47\linewidth,
  height=6.2cm,
  grid=major,
  grid style={{line width=0.3pt, draw=gray!22}},
  tick label style={{font=\footnotesize}},
  label style={{font=\small}},
  title style={{font=\small\bfseries, yshift=-2pt}},
]

% Panel (a): Normalized trajectories y_1(t) / sqrt(gamma)
\nextgroupplot[
  title={{(a) Normalized trajectories $y_1(t)/\sqrt{{\gamma}}$}},
  xlabel={{Time $t$}},
  ylabel={{$y_1(t)/\sqrt{{\gamma}}$}},
  xmin=0.25, xmax=1.25,
  ymin=0.40, ymax=1.36,
]
\addplot[dashed, gray!65, line width=0.7pt] coordinates {{(0.25,1) (1.25,1)}};
\addplot[color=gray!80, dashed, line width=1.1pt] table[x=t, y=y1norm] {{figures/traj_g4.dat}};
\addplot[color=cyan!75!black, line width=1.3pt] table[x=t, y=y1norm] {{figures/traj_gc.dat}};
\addplot[color=orange!85!black, line width=1.7pt] table[x=t, y=y1norm] {{figures/traj_g75.dat}};
\addplot[color=teal!80!black, line width=1.3pt] table[x=t, y=y1norm] {{figures/traj_g9.dat}};
\addplot[color=blue!75!black, line width=1.4pt] table[x=t, y=y1norm] {{figures/traj_g12.dat}};

\addplot[only marks, mark=*, mark size=2.0pt, color=cyan!75!black] coordinates {{({gc_pt[0]:.6f},{gc_pt[1]:.6f})}};
\addplot[only marks, mark=*, mark size=2.1pt, color=orange!85!black] coordinates {{({g75_min[0]:.6f},{g75_min[1]:.6f}) ({g75_max[0]:.6f},{g75_max[1]:.6f})}};
\addplot[only marks, mark=*, mark size=2.1pt, color=blue!75!black] coordinates {{({g12_max[0]:.6f},{g12_max[1]:.6f})}};

\node[font=\scriptsize, text=gray!75!black, anchor=east] at (axis cs:0.56,0.72) {{$\gamma=4$ (I)}};
\node[font=\scriptsize, text=cyan!75!black, anchor=west] at (axis cs:0.93,0.79) {{$\gamma=\gamma_c$}};
\node[font=\scriptsize, text=orange!85!black, anchor=west] at (axis cs:0.93,0.99) {{$\gamma=7.5$ (II)}};
\node[font=\scriptsize, text=teal!80!black, anchor=west] at (axis cs:0.93,1.13) {{$\gamma=9$}};
\node[font=\scriptsize, text=blue!75!black, anchor=west] at (axis cs:0.68,1.30) {{$\gamma=12$ (III)}};

% Panel (b): Three-regime phase diagram in (gamma, t)
\nextgroupplot[
  title={{(b) Three-regime phase diagram in $(\gamma, t)$}},
  xlabel={{Asymmetry ratio $\gamma = \alpha_1/\alpha_2$}},
  ylabel={{Time $t$}},
  xmin=1, xmax=14,
  ymin=0.20, ymax=1.05,
]
\addplot[draw=none, fill=orange!10] coordinates {{({g_c:.6f},0.20) (9,0.20) (9,1.05) ({g_c:.6f},1.05)}} \closedcycle;
\addplot[draw=none, fill=blue!7] coordinates {{(9,0.20) (14,0.20) (14,1.05) (9,1.05)}} \closedcycle;
\addplot[draw=none, fill=gray!18] table[x=gamma, y=tgel] {{figures/phase_tgel.dat}} |- (axis cs:14,0.20) -- (axis cs:1,0.20) -- cycle;

\addplot[dashed, orange!80!black, line width=0.9pt] coordinates {{({g_c:.6f},0.20) ({g_c:.6f},1.05)}};
\addplot[dashed, teal!80!black, line width=0.9pt] coordinates {{(9,0.20) (9,1.05)}};
\addplot[dotted, orange!85!black, line width=1.1pt] coordinates {{(7.5,{tmin75:.6f}) (7.5,{tmax75:.6f})}};

\addplot[dashed, black!80, line width=1.1pt] table[x=gamma, y=tgel] {{figures/phase_tgel.dat}};
\addplot[color=orange!85!black, line width=1.6pt] table[x=gamma, y=tmin] {{figures/phase_tmin.dat}};
\addplot[color=blue!75!black, line width=1.6pt] table[x=gamma, y=tmax] {{figures/phase_tmax.dat}};

\addplot[only marks, mark=*, mark size=2.3pt, color=black] coordinates {{({g_c:.6f},{t_c:.6f})}};
\addplot[only marks, mark=*, mark size=2.3pt, color=teal!80!black] coordinates {{(9,0.333333)}};
\addplot[only marks, mark=*, mark size=1.9pt, color=orange!85!black] coordinates {{(7.5,{tmin75:.6f})}};
\addplot[only marks, mark=*, mark size=1.9pt, color=blue!75!black] coordinates {{(7.5,{tmax75:.6f})}};

\node[font=\scriptsize\bfseries, text=black!75] at (axis cs:3.8,0.97) {{Regime I}};
\node[font=\scriptsize\bfseries, text=orange!85!black] at (axis cs:7.82,0.97) {{II}};
\node[font=\scriptsize\bfseries, text=blue!75!black] at (axis cs:11.5,0.97) {{Regime III}};
\node[font=\scriptsize, text=blue!75!black] at (axis cs:11.6,0.89) {{$t_{{\max}}(\gamma)$}};
\node[font=\scriptsize, text=orange!85!black, anchor=west] at (axis cs:8.05,0.50) {{$t_{{\min}}(\gamma)$}};
\node[font=\scriptsize, text=black!80, anchor=east] at (axis cs:{g_c - 0.15:.4f},{t_c + 0.03:.4f}) {{$(\gamma_c,t_c)$}};
\node[font=\scriptsize, text=teal!80!black, anchor=west] at (axis cs:9.2,0.30) {{$(9,\frac{{1}}{{3}})$}};
\node[font=\scriptsize, text=gray!70!black] at (axis cs:4.1,0.34) {{$t \le T_{{\mathrm{{gel}}}}$}};
\end{{groupplot}}
\end{{tikzpicture}}
"""
    out_path.write_text(tex)


def build_fig2_tex(out_path: Path, u_c: float) -> None:
    tex = rf"""% Native PGFPlots figure for arXiv/LaTeX compilation (data from figures/*.dat)
\begin{{tikzpicture}}
\begin{{groupplot}}[
  group style={{group size=2 by 1, horizontal sep=1.55cm}},
  width=0.47\linewidth,
  height=5.8cm,
  grid=major,
  grid style={{line width=0.3pt, draw=gray!22}},
  tick label style={{font=\footnotesize}},
  label style={{font=\small}},
  title style={{font=\small\bfseries, yshift=-2pt}},
]

% Panel (a): H(u)
\nextgroupplot[
  title={{(a) One-variable reduction $\mathcal{{H}}(u)$}},
  xlabel={{Auxiliary parameter $u$}},
  ylabel={{$\mathcal{{H}}(u)$}},
  xmin=4.0, xmax=7.5,
  ymin=-0.25, ymax=0.90,
]
\addplot[dashed, black!70, line width=0.8pt] coordinates {{(4.0,0) (7.5,0)}};
\addplot[color=blue!75!black, line width=1.6pt] table[x=u, y=Hu] {{figures/H_of_u.dat}};
\addplot[only marks, mark=*, mark size=2.3pt, color=orange!85!black] coordinates {{({u_c:.6f},0)}};
\node[font=\scriptsize, text=orange!85!black, anchor=west] at (axis cs:{u_c + 0.12:.4f},-0.08) {{$u_c \approx 4.70224$}};

% Panel (b): Universal strict monotonicity of s_1, s_2, M_tot at gamma = 12
\nextgroupplot[
  title={{(b) Monotone $s_i(t), M_{{\mathrm{{tot}}}}(t)$ vs.\ $y_1(t)$ ($\gamma=12$)}},
  xlabel={{Time $t$}},
  ylabel={{Normalized value}},
  xmin=0.25, xmax=1.25,
  ymin=0.0, ymax=1.36,
]
\addplot[color=orange!85!black, dashed, line width=1.5pt] table[x=t, y=y1_norm] {{figures/masses_g12.dat}};
\addplot[color=blue!75!black, line width=1.5pt] table[x=t, y=s1] {{figures/masses_g12.dat}};
\addplot[color=black!85, dotted, line width=1.4pt] table[x=t, y=mtot_norm] {{figures/masses_g12.dat}};
\addplot[color=teal!80!black, line width=1.5pt] table[x=t, y=s2] {{figures/masses_g12.dat}};

\node[font=\scriptsize, text=orange!85!black, anchor=west] at (axis cs:0.64,1.31) {{$y_1(t)/\sqrt{{12}}$}};
\node[font=\scriptsize, text=blue!75!black, anchor=west] at (axis cs:0.74,0.61) {{$s_1(t)$}};
\node[font=\scriptsize, text=black!85, anchor=west] at (axis cs:0.74,0.44) {{$M_{{\mathrm{{tot}}}}(t)/13$}};
\node[font=\scriptsize, text=teal!80!black, anchor=west] at (axis cs:0.44,0.14) {{$s_2(t)$}};
\end{{groupplot}}
\end{{tikzpicture}}
"""
    out_path.write_text(tex)


if __name__ == "__main__":
    main()
