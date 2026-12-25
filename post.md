# Exact Post-Gelation Monotonicity Phase Diagram for Multidimensional Lambert--Euler Inversion

We present a proof and Lean 4.36.0 formalization resolving the Section 3 post-gelation monotonicity remark of Aravinda, Kovchegov, Otto, and Sarkar (`arXiv:2409.06910v4`) and establishing universal strict monotonicity of branching extinction probabilities and non-gel masses for general nonnegative irreducible interaction matrices.

## Context and Prior Attribution

- **Kovchegov, Otto, and Yambartsev (`arXiv:1702.07764`, ALEA 2021)** and **Kovchegov and Otto (JSP 2023)** developed multidimensional Lambert--Euler inversion for vector-multiplicative coalescent processes.
- **Aravinda, Kovchegov, Otto, and Sarkar (`arXiv:2409.06910v4`, Oct 2025)** proved the exact correspondence between multidimensional Lambert--Euler inversion and multi-type Poisson branching extinction probabilities, and exhibited numerically (Section 3, Figure 1, $\boldsymbol{\alpha} = (15, 2)$) that the bipartite coordinate $y_1(t)$ can fail to decrease monotonically after gelation.

## Contributions and Exact Verified Scope

1. **Universal strict monotonicity for general $V$ (Theorem 1):** For every $k \ge 1$, every nonnegative irreducible nonzero matrix $V \in \mathbb{R}_{\ge 0}^{k \times k}$ (not necessarily symmetric), and every $\boldsymbol{\alpha} \in (0, \infty)^k$, all coordinate extinction probabilities $s_i(t) = y_i(t)/(\alpha_i t)$, component non-gel masses $m_i(t) = y_i(t)/t$, and the total non-gel mass $M_{\mathrm{tot}}(t) = \sum_{i=1}^k y_i(t)/t$ decrease strictly to $0$ on $(T_{\mathrm{gel}}, \infty)$.
2. **Complete three-regime phase diagram for bipartite $V = \bigl(\begin{smallmatrix} 0 & 1 \\ 1 & 0 \end{smallmatrix}\bigr)$, $\boldsymbol{\alpha} = (\gamma, 1)$, $\gamma \ge 1$ (Theorem 2):**
   - $y_2(t)$ is strictly decreasing on $(T_{\mathrm{gel}}, \infty)$ for every $\gamma \ge 1$, and $y_1(t) y_2(t) < 1$ strictly.
   - Exact gelation right-derivatives: $\lim_{t \downarrow T_{\mathrm{gel}}} y_1'(t) = \frac{\gamma(\sqrt{\gamma}-3)}{\sqrt{\gamma}+1}$ and $\lim_{t \downarrow T_{\mathrm{gel}}} y_2'(t) = -\frac{3\sqrt{\gamma}-1}{\sqrt{\gamma}+1} < 0$.
   - The critical ratio $\gamma_c = 6.63562054798673866944\dots$ is given explicitly by $\gamma_c = \frac{u_c^2(u_c - 2)}{u_c^2 - 3u_c + 1}$, where $u_c = 4.70223935407940980406\dots$ is the unique root in $(4, 5)$ of the strictly increasing function $\mathcal{H}(u) := u(1 - e^{-(u-3)/(u-2)}) - \ln(u^2 - 3u + 1)$.
   - Across $(1/\sqrt{\gamma}, \infty)$, $y_1(t)$ is strictly decreasing for $1 \le \gamma \le \gamma_c$ (with a unique horizontal inflection point at $t_c \approx 0.708636$ when $\gamma = \gamma_c$), strictly decreasing--increasing--decreasing with exactly two critical points for $\gamma_c < \gamma < 9$ (recovering AKOS Figure 1 at $\gamma = 7.5$), and strictly increasing--decreasing with a unique global maximum for $\gamma \ge 9$.

## Verification Transparency

- **Lean 4.36.0 (`Challenge.lean`, 109 theorems; `Sanity.lean`, 10 theorems):** Verified with `-DwarningAsError=true`, `leanchecker`, and standard axioms `{Classical.choice, Quot.sound, propext}` only.
- **Exact scope notes:** In Lean, `theorem1_irreducible` takes a post-gelation fixed point $s_1 \in (0, 1)^k$ as input (Perron--Frobenius existence is proved analytically in Lemma 2.1 of the paper, and constructed directly in Lean for the bipartite model via `bipartite_y_is_minimalFixedPoint`); `theorem2_regime1_critical` formalizes $y_1'(\gamma_c, t_c) = 0$, $y_1' < 0$ elsewhere, and global `StrictAntiOn`, while the higher-derivative check $y_1''(t_c) = 0 > y_1'''(t_c)$ is proved analytically in the paper.
