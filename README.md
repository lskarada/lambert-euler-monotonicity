# Exact Post-Gelation Monotonicity Phase Diagram for Multidimensional Lambert--Euler Inversion

Standalone arXiv preprint source, Lean~4.36.0 formalization, and 50-digit `mpmath`/SymPy verification suite resolving the Section~3 post-gelation monotonicity remark of Aravinda, Kovchegov, Otto, and Sarkar (`arXiv:2409.06910v4`).

## Mathematical Summary & Prior Context

- **Prior work:** Kovchegov, Otto, and Yambartsev (`arXiv:1702.07764`, ALEA 2021) and Kovchegov and Otto (JSP 2023) developed multidimensional Lambert--Euler inversion $y_i e^{-(V\mathbf{y})_i} = \alpha_i t e^{-t(V\boldsymbol{\alpha})_i}$ for vector-multiplicative coalescence. Aravinda, Kovchegov, Otto, and Sarkar (`arXiv:2409.06910v4`, Oct 2025) proved equivalence with multi-type Poisson branching extinction probabilities $s_i(t) = y_i(t)/(\alpha_i t)$ and observed numerically in Section~3 (Figure~1, $\boldsymbol{\alpha} = (15, 2)$) that $y_1(t)$ can fail to be decreasing after gelation, leaving the exact monotonicity characterization open.
- **What this repository establishes:**
  1. **Theorem 1 (General nonnegative irreducible nonzero $V$):** For any $k \ge 1$, any nonnegative irreducible nonzero $V \in \mathbb{R}_{\ge 0}^{k \times k}$ (not necessarily symmetric), and $\boldsymbol{\alpha} \in (0, \infty)^k$, every extinction probability $s_i(t) = y_i(t)/(\alpha_i t)$, every component non-gel mass $m_i(t) = y_i(t)/t$, and the total non-gel mass $M_{\mathrm{tot}}(t) = \sum_{i=1}^k y_i(t)/t$ decrease strictly to $0$ on $(T_{\mathrm{gel}}, \infty)$.
  2. **Theorem 2 (Complete bipartite three-regime phase diagram):** For $V = \bigl(\begin{smallmatrix} 0 & 1 \\ 1 & 0 \end{smallmatrix}\bigr)$ and $\boldsymbol{\alpha} = (\gamma, 1)$ ($\gamma \ge 1$, $T_{\mathrm{gel}} = 1/\sqrt{\gamma}$):
     - $y_2(t)$ is strictly decreasing on $(T_{\mathrm{gel}}, \infty)$ for all $\gamma \ge 1$, and $y_1(t) y_2(t) < 1$ strictly.
     - Exact gelation right-derivatives: $\lim_{t \downarrow T_{\mathrm{gel}}} y_1'(t) = \frac{\gamma(\sqrt{\gamma}-3)}{\sqrt{\gamma}+1}$ and $\lim_{t \downarrow T_{\mathrm{gel}}} y_2'(t) = -\frac{3\sqrt{\gamma}-1}{\sqrt{\gamma}+1} < 0$.
     - Exact one-variable characterization: $\mathcal{H}(u) := u(1 - e^{-(u-3)/(u-2)}) - \ln(u^2 - 3u + 1)$ increases strictly on $[4, \infty)$ with unique zero $u_c = 4.70223935407940980406\dots \in (4, 5)$, defining $\gamma_c = \frac{u_c^2(u_c - 2)}{u_c^2 - 3u_c + 1} = 6.63562054798673866944\dots$ and $t_c = 0.70863596254099839764\dots$.
     - **Three-regime dichotomy on $(1/\sqrt{\gamma}, \infty)$:**
       - **Regime I ($1 \le \gamma \le \gamma_c$):** $y_1(t)$ strictly decreasing ($y_1' < 0$ for $\gamma < \gamma_c$; unique horizontal inflection point $t_c$ at $\gamma = \gamma_c$).
       - **Regime II ($\gamma_c < \gamma < 9$):** $y_1(t)$ strictly decreasing--increasing--decreasing with exactly two critical points $T_{\mathrm{gel}} < t_{\min}(\gamma) < t_{\max}(\gamma) < 1$ (explaining AKOS Fig.~1 at $\gamma = 7.5$).
       - **Regime III ($\gamma \ge 9$):** $y_1(t)$ strictly increasing--decreasing with a unique global maximum $t_{\max}(\gamma) \in (T_{\mathrm{gel}}, 1)$.

## Repository Layout

```text
lambert_euler_monotonicity/
├── paper/
│   ├── main.tex                       # Complete arXiv LaTeX manuscript (math.PR / math.CA)
│   ├── refs.bib                       # Verified BibTeX bibliography
│   └── figures/
│       ├── fig1_phase_diagram.tex     # Native PGFPlots 2-panel flagship phase diagram
│       ├── fig1_phase_diagram.svg     # Standalone SVG preview (with Regime II zoom inset)
│       ├── fig2_H_and_masses.tex      # Native PGFPlots 2-panel H(u) & monotone masses figure
│       ├── fig2_H_and_masses.svg      # Standalone SVG preview
│       └── *.dat                      # Exact 50-digit mpmath curve tables
├── lean/
│   ├── Challenge.lean                 # 2,820 lines, 109 audited theorems (namespace LambertEuler)
│   └── Sanity.lean                    # 251 lines, 10 concrete checks (incl. gamma = 15/2, 9, 10)
├── verification/
│   ├── verify_stage3_complete.py      # 50-digit mpmath + SymPy full three-regime verifier
│   ├── verify_stage3_cubic_proof.py   # Exact cubic factorization & H'(u) symbolic verifier
│   ├── analyze_H_gamma.py             # Numerical phase boundary explorer
│   └── generate_figures.py            # Regenerates all .dat, .tex, and .svg figures
├── post.md                            # Public release announcement draft
└── README.md
```

## Exact Verified Scope (Lean 4.36.0 vs. Paper)

- **Verified inside Lean 4.36.0 + Mathlib (`Challenge.lean`, `Sanity.lean`):**
  - Passes `-DwarningAsError=true`, `Lean.collectAxioms` (strictly `{Classical.choice, Quot.sound, propext}`), and `leanchecker`, with zero `sorry`, `admit`, `axiom`, or `native_decide`.
  - Formalizes `theorem1_irreducible` (strict monotonicity of $s_i(t), m_i(t), M_{\mathrm{tot}}(t)$ and exponential decay to $0$), `bipartite_LE_unique`, `bipartite_y_is_minimalFixedPoint`, `hasDerivAt_y1`, `hasDerivAt_y2`, `y2_strictAntiOn`, `tendsto_y1Deriv_y2Deriv_tGel`, `uCrit`, `γCrit`, `tCrit`, and all four individual regime theorems (`theorem2_regime1_strict_lt`, `theorem2_regime1_critical`, `theorem2_regime2`, `theorem2_regime3`, bundled in `theorem2_complete_phase_diagram`).
- **Scope notes (stated transparently in Section~5 of `paper/main.tex`):**
  - `theorem1_irreducible` takes a supercritical fixed point $s_1 \in (0, 1)^k$ at $t_1$ as input rather than invoking Perron--Frobenius $\rho(M)$ (proved analytically in Lemma~2.1 of the paper; constructed directly for bipartite $V$ by `bipartite_y_is_minimalFixedPoint`).
  - `theorem2_regime1_critical` formalizes $y_1'(\gamma_c, t_c) = 0$, $y_1'(\gamma_c, t) < 0$ for $t \ne t_c$, and `StrictAntiOn`; the higher-derivative inflection calculation $y_1''(t_c) = 0 > y_1'''(t_c)$ is proved analytically in Step~4 of Section~4.

## Reproducibility Commands

```sh
# 1. Exact 50-digit mpmath + SymPy verification of all three regimes and identities
uv run python verification/verify_stage3_complete.py
uv run python verification/verify_stage3_cubic_proof.py

# 2. Regenerate exact 50-digit .dat tables, PGFPlots .tex, and standalone .svg previews
uv run python verification/generate_figures.py

# 3. Lean 4.36.0 + leanchecker verification (from studio root with lean_studio/)
uv run python lib_tools/lean_fast.py <path-to-repo>/lean/Challenge.lean

# 4. Build arXiv LaTeX PDF (requires TeX Live with pgfplots)
cd paper && pdflatex main.tex && bibtex main && pdflatex main.tex && pdflatex main.tex
```
