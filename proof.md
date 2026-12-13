# PC-90026 · A five-stage IMEX–SSP enclosure

李文韬 · Independent researcher

## 1. Scope

For the unrestricted five-stage order-four problem at $K=1/10$ of [Physics Commons #627](https://github.com/OpenRSI-Foundation/physics-commons/issues/627), the bounds established here are

$$
400177295341/2000000000000 \le C^*_{1/10}(5,4) \le 4749/11000 .
$$

The lower bound comes from a root in an interval box. The decimal tableau is a separate numerical benchmark witness. The upper bound refines [Zongzheng Zhang's visit argument](https://github.com/ZZongzheng0918/pc-90026-imex-ssp-bounds/blob/v1.0.0/proof.md) reported in [#732](https://github.com/OpenRSI-Foundation/physics-commons/issues/732). This text adapts sections 1 and 3 of that argument with attribution.

Use the augmented matrices $S,\tilde S$ and order equations of #627. An admissible $r>0$ has $G=I+rS+(r/K)\tilde S$ invertible and $v=G^{-1}\mathbf1$, $P=rG^{-1}S$, $Q=(r/K)G^{-1}\tilde S$ nonnegative. The sums of rows of $P+Q$ equal $1-v$. For the lower bound alone we choose equal weights and abscissae. The upper bound assumes neither.

## 2. Proof of Theorem 1 (Lemma 1 Algebraic Closure & Zero-Float Krawczyk Certification)

### Lemma 1 (Rank-4 Orthogonality Closure on the $b = \tilde{b},\; c = \tilde{c}$ Manifold)

Let $(A, b; \tilde{A}, \tilde{b})$ be a 5-stage IMEX-DIRK pair ($A$ strictly lower triangular, $\tilde{A}$ lower triangular with $\tilde{a}_{11} = 0$) satisfying $b = \tilde{b}$, $c = \tilde{c}$ ($c_1 = \tilde{c}_1 = 0$), and the normalization and 12 reduced classical order equations:
$$b^T \mathbf{1} = 1,\;\; b^T c = \tfrac{1}{2},\;\; b^T c^2 = \tfrac{1}{3},\;\; b^T A c = b^T \tilde{A} c = \tfrac{1}{6},\;\; b^T c^3 = \tfrac{1}{4},\;\; b^T (c \circ A c) = b^T (c \circ \tilde{A} c) = \tfrac{1}{8},$$
$$b^T A c^2 = b^T \tilde{A} c^2 = \tfrac{1}{12},\;\; b^T A^2 c = b^T A \tilde{A} c = b^T \tilde{A} A c = \tfrac{1}{24}.$$
Form the $5 \times 4$ matrix $W := [\mathbf{1},\; c,\; c^2,\; A c]$ and define $d_1, d_2 \in \mathbb{R}^5$ by
$$d_1 := b \circ (\mathbf{1} - c) - A^T b, \qquad d_2 := b \circ (\mathbf{1} - c) - \tilde{A}^T b.$$
If $\operatorname{rank}(W) = 4$ and $b_5(1 - c_5) \ne 0$, then the remaining reduced order equation holds identically:
$$b^T \tilde{A}^2 c = \frac{1}{24},$$
and hence all 72 coupled bicolored rooted-tree order-4 equations vanish identically.

**Proof.** Direct substitution of the equations above yields:
- $d_1^T \mathbf{1} = 1 - \tfrac{1}{2} - b^T c = 0$, $d_1^T c = \tfrac{1}{2} - \tfrac{1}{3} - b^T A c = 0$, $d_1^T c^2 = \tfrac{1}{3} - \tfrac{1}{4} - b^T A c^2 = 0$, $d_1^T (Ac) = \tfrac{1}{6} - \tfrac{1}{8} - b^T A^2 c = 0$.
- $d_2^T \mathbf{1} = 1 - \tfrac{1}{2} - b^T \tilde{c} = 0$, $d_2^T c = \tfrac{1}{2} - \tfrac{1}{3} - b^T \tilde{A} c = 0$, $d_2^T c^2 = \tfrac{1}{3} - \tfrac{1}{4} - b^T \tilde{A} c^2 = 0$, $d_2^T (Ac) = \tfrac{1}{6} - \tfrac{1}{8} - b^T \tilde{A} A c = 0$.

Thus $d_1, d_2 \in \ker(W^T) \subset \mathbb{R}^5$. Because $\operatorname{rank}(W) = 4$, $\dim\ker(W^T) = 1$. Since $A$ is strictly lower triangular, column 5 of $A$ is identically zero, so $(A^T b)_5 = 0$ and $(d_1)_5 = b_5(1 - c_5) \ne 0$. Hence $d_1 \ne \mathbf{0}$ spans $\ker(W^T)$, so $d_2 = \lambda d_1$ for a scalar $\lambda \in \mathbb{R}$. Computing
$$d_1^T (\tilde{A} c) = b^T (\tilde{A} c) - b^T(c \circ \tilde{A} c) - b^T A \tilde{A} c = \frac{1}{6} - \frac{1}{8} - \frac{1}{24} = 0$$
immediately implies $0 = \lambda d_1^T(\tilde{A} c) = d_2^T(\tilde{A} c) = \frac{1}{6} - \frac{1}{8} - b^T \tilde{A}^2 c$, proving $b^T \tilde{A}^2 c = \frac{1}{24}$. When $b = \tilde{b}$ and $c = \tilde{c}$, every one of the 72 bicolored rooted-tree equations collapses to one of the normalization and these 13 reduced equations. $\square$

> **Remark on Jacobian rank:** At the 60-digit rounded upstream tableau `record_5_4_K01.json`, rank of the rounded data is distinct from rank on the solution set; Lemma 1 establishes that on the *exact* zero-residual solution manifold, the omitted equation is algebraically dependent on the other 21 equations (`12` reduced order-4 + `5` $b = \tilde{b}$ + `4` $c_i = \tilde{c}_i$ for $i = 2, \dots, 5$, with $c_1 = \tilde{c}_1 = 0$ and $b^T \mathbf{1} = 1$ enforced identically by construction).

### Krawczyk Contraction Proof in Zero-Float Integer Interval Arithmetic (`certify_5_4_krawczyk.py`)

We parameterize the active support of the Kraaijevanger–Higueras Shu–Osher matrices $(P, Q)$ ($8$ active entries in strictly lower triangular $P$, $14$ active entries in lower triangular $Q$ with $Q_{11} = 0$, fixing entry $P_{6,2}=0.021670345006465$ in one-based indexing (array index [5,1]) to obtain a square $21 \times 21$ system $F(x) = \mathbf{0}$). Recovering $r S = (I - P - Q)^{-1} P$, $10 r \tilde{S} = (I - P - Q)^{-1} Q$, and $r = \sum_{j=1}^5 (rS)_{6,j}$ enforces $b^T \mathbf{1} = 1$, $c_1 = \tilde{c}_1 = 0$, and $G(r)^{-1} = I - P - Q$ identically.

In pure Python integer arithmetic at scale $S = 10^{85}$ (zero floats, AST-verified), forward-mode automatic differentiation over outward-rounded integer intervals encloses $F(x_0)$ and $DF(X)$ on the closed ball $X = x_0 + [-\rho, \rho]^{21}$ ($\rho = 10^{-50}$). With compact exact rational approximate inverse $R$ (computed by integer elimination and rounded to 35 decimal places):
- No division interval straddles zero anywhere on $X$, proving $F$ is rational and $C^\infty$ on $X$.
- $\delta := \|R F(x_0)\|_\infty \le 4.936\times 10^{-71}$ and $\kappa := \|I - R DF(X)\|_\infty \le 9.338\times 10^{-34} < 1$.
- Exact `Fraction` check: $\delta + \kappa\rho \le 4.936\times 10^{-21}\,\rho < \rho$. By Banach's fixed-point theorem applied to the Krawczyk operator $K(x) = x - R F(x)$, there exists a unique exact real root $x^{\ast} \in X$ with $F(x^{\ast}) = \mathbf{0}$ ($R$ is invertible since $\|I - R DF(x^{\ast})\|_\infty < 1$).
- Over the entire box $X$: the $4\times 4$ minor of $W$ on rows $\{1, 2, 4, 5\}$ is bounded away from $0$, $b_5(1 - c_5) > 0$ (activating Lemma 1), every active entry of $P, Q$ is strictly positive ($\ge 1.585\times 10^{-3}$), every row slack $v_i = 1 - \sum_j (P_{ij} + Q_{ij}) > 0$ ($\ge 1.098\times 10^{-1}$), and $r(x^{\ast}) \ge \frac{400177295341}{2\times 10^{12}} > 0.200088$. $\square$

---

## 3. Proof of Theorem 2: $C_K^{\ast}(5, 4) < \frac{4749}{1000}\frac{K}{1+K}$ ($C_{1/10}^{\ast}(5, 4) < \frac{4749}{11000}$)

*Attribution:* Step 1 below reproduces the explicit-transition visit bound introduced in Zongzheng Zhang, [OpenRSI-Foundation/physics-commons#732](https://github.com/OpenRSI-Foundation/physics-commons/issues/732) (`v1.0.0/proof.md`, Sections 1 & 3); Steps 2–3 establish our new $\ell = b^T A$ quadrature-plus-consecutive-visit contradiction (jointly derived with OpenAI Codex and verified in exact zero-float `Fraction` arithmetic in `certify_upper_bounds.py`).

### Step 1: Induced Explicit-Transition Visit Bound (following Issue `#732`, Sections 1 & 3)

Let $(A, b; \tilde{A}, \tilde{b})$ be any 5-stage classical coupled order-4 IMEX-DIRK pair admissible at radius $r > 0$ and stiffness ratio $K > 0$. Set $\alpha := \frac{K}{1+K}$, $R := r/\alpha = r(1 + 1/K)$, $M := \alpha A + (1-\alpha)\tilde{A}$, $w := \alpha b + (1-\alpha)\tilde{b}$, $U := \alpha S + (1-\alpha)\tilde{S}$, $G := I + R U$, $B := P + Q = I - G^{-1} \ge 0$, and $D := P/\alpha = R(I - B)S \ge 0$. Since $I - B$ is invertible lower triangular with $B \ge 0$ and $B\mathbf{1} \le \mathbf{1}$, $G = \sum_{n\ge 0} B^n \ge 0$ and $A, b, \tilde{A}, \tilde{b} \ge 0$.

Restrict to the output node $*$ and the $m \le 5$ internal stages reachable from $*$ along positive $B$-edges (equivalently $w_i > 0$, preserving all order and SSP conditions). By Higueras's bushy-tree identity $\sum_i b_i(c_i - \tilde{c}_i)^2 = \sum_i \tilde{b}_i(c_i - \tilde{c}_i)^2 = 0$, every retained stage satisfies $c_i = \tilde{c}_i$; in particular $c_1 = \tilde{c}_1 = 0$, so $\tilde{A}_{11} = B_{11} = 0$. Since $S\mathbf{1} = U\mathbf{1} = (c^T, 1)^T$, we have $D\mathbf{1} = R(I-B)U\mathbf{1} = B\mathbf{1} \le \mathbf{1}$, so $D$ is strictly lower triangular and substochastic. Partitioning $D = \begin{pmatrix} D_0 & \mathbf{0} \\ d_*^T & 0 \end{pmatrix}$ and reading off $R S = G D = (I + R U) D$ gives
$$R A = (I + R M) D_0, \qquad R b^T = d_*^T + R w^T D_0. \tag{1}$$

Let $V := \operatorname{span}\{\mathbf{1}, c, c^2, Ac\} \subset \mathbb{R}^m$. Under $b$, the moments $b^T c^k = \frac{1}{k+1}$ ($k = 0, 1, 2, 3$) force at least three distinct nodes including the zero stage (with only one nonzero value the two successive positive moment ratios would be equal), so $\mathbf{1}, c, c^2$ are linearly independent. If $Ac = \gamma_0 \mathbf{1} + \gamma_1 c + \gamma_2 c^2$, then $c_1 = (Ac)_1 = 0 \implies \gamma_0 = 0$, while $b^T Ac = \frac{1}{2}\gamma_1 + \frac{1}{3}\gamma_2 = \frac{1}{6}$ and $b^T(c \circ Ac) = \frac{1}{3}\gamma_1 + \frac{1}{4}\gamma_2 = \frac{1}{8}$ (determinant $\frac{1}{2}\cdot\frac{1}{4} - (\frac{1}{3})^2 = \frac{1}{8} - \frac{1}{9} = \frac{1}{72} \ne 0$) uniquely force $Ac = \frac{1}{2} c^2$, contradicting $(Ac)_j = 0 < \frac{1}{2} c_j^2$ at the first positive node $j$. Thus $\dim V = 4$ (so $m \in \{4, 5\}$).

Put $u := b - \tilde{b}$. By the coupled order-4 equations, $u^T, u^T A, u^T M$ all annihilate $V$. Because $m \le 5$, $\dim\ker(V^T) \le 1$; if $u \ne \mathbf{0}$, both $u^T A$ and $u^T M$ are scalar multiples of $u^T$. Nilpotence of strictly lower triangular $A$ forces $u^T A = \mathbf{0}$, and $(I + RM)^{-1}$ preserves the eigenline $\operatorname{span}(u^T)$, so by (1),
$$u^T D_0 = R u^T (I + R M)^{-1} A = \mathbf{0}$$
(trivially also when $u = \mathbf{0}$). Since $w - b = -(1 - \alpha) u$, (1) collapses to
$$R b^T = d_*^T (I - D_0)^{-1}. \tag{2}$$
Because $D$ is strictly lower triangular and substochastic, $(d_*^T (I - D_0)^{-1})_i$ is the probability that the terminating walk started at $*$ visits internal stage $i$, which is at most $1$. Therefore
$$R b_i \le 1 \quad (i = 1, \dots, m), \qquad R = \sum_{i=1}^m R b_i \le m \le 5. \tag{3}$$

### Step 2: Node Concentration Under $R \ge R_0 := \frac{4749}{1000}$

Suppose for contradiction that $R \ge R_0 = \frac{4749}{1000}$. By (3), $m = 5$ stages are retained, $R \in [R_0, 5]$, and every weight satisfies
$$0 < b_{\min} := 1 - \frac{4}{R_0} \le 1 - \frac{4}{R} \le b_i \le \frac{1}{R} \le \frac{1}{R_0} \qquad (i = 1, \dots, 5).$$
Let $H := \max_{i=2..5} c_i$ be achieved at an index $i_{\max} \in \{2, 3, 4, 5\}$, and let $\mathcal{R} := \{2, 3, 4, 5\} \setminus \{i_{\max}\}$ be the remaining three indices.
1. **Lower bound on $H$:** Set $a := \frac{474}{1000}$. Since $c_1 = 0$ and $1 - b_1 = \sum_{i=2}^5 b_i \le \frac{4}{R} \le \frac{4}{R_0}$,
   $$0 < \frac{1}{4} - \frac{2a}{3} + \frac{a^2}{2} = \sum_{i=2}^5 b_i c_i (c_i - a)^2 \le H \sum_{i=2}^5 b_i (c_i - a)^2 = H\left(\frac{1}{3} - a + (1 - b_1)a^2\right) \le H\left(\frac{1}{3} - a + \frac{4 a^2}{R_0}\right).$$
   Exact rational evaluation (`certify_upper_bounds.py`) gives $H \ge H_{\mathrm{lo}} := \frac{1/4 - 2a/3 + a^2/2}{1/3 - a + 4a^2/R_0} > \frac{95396}{100000}$.
2. **Tight localization of $\mathcal{R}$:** Set $t := \frac{47698}{100000}$, so $2t = 0.95396 < H_{\mathrm{lo}} \le H$. Expanding $\sum_{i=1}^5 b_i(c_i - t)^2 = \frac{1}{3} - t + t^2$ and removing $i = 1$ ($c_1 = 0$) and $i = i_{\max}$ ($c_{i_{\max}} = H$) yields
   $$\sum_{i \in \mathcal{R}} b_i (c_i - t)^2 = \frac{1}{3} - t + \left(\sum_{i \in \mathcal{R}} b_i\right) t^2 + b_{i_{\max}} H (2t - H) \le \frac{1}{3} - t + \frac{3 t^2}{R} \le \frac{1}{3} - t + \frac{3 t^2}{R_0}.$$
   Exact `Fraction` checks confirm strictly
   $$\frac{1}{3} - t + \frac{3 t^2}{R_0} < b_{\min}\left(\frac{1}{2} - t\right)^2 \qquad \text{and} \qquad \frac{1}{3} - t + \frac{3 t^2}{R_0} < b_{\min}\left(t - \frac{9}{20}\right)^2.$$
   Since $b_i \ge b_{\min}$ for every $i \in \mathcal{R}$, every remaining node satisfies strictly
   $$\frac{9}{20} = 0.45 < c_i < 0.50 = \frac{1}{2} \qquad (\forall\,i \in \mathcal{R}). \tag{4}$$

### Step 3: Quadrature-Plus-Consecutive-Visit Contradiction on $\ell := b^T A$

Put $\ell := A^T b \ge \mathbf{0}$ ($\ell^T = b^T A$). By order 4, $\ell^T c = b^T A c = \frac{1}{6}$ and $\ell^T c^2 = b^T A c^2 = \frac{1}{12}$, while strict lower triangularity of $A$ forces $\ell_5 = 0$.
- **Case 1 ($i_{\max} = 5$):** Because $\ell_5 = 0$ and $c_1 = 0$, (4) gives
  $$\frac{1}{12} = \sum_{i \in \mathcal{R}} \ell_i c_i^2 < \frac{1}{2} \sum_{i \in \mathcal{R}} \ell_i c_i = \frac{1}{2}\cdot\frac{1}{6} = \frac{1}{12},$$
  a strict contradiction (since $\sum_{i \in \mathcal{R}} \ell_i c_i = \frac{1}{6} > 0$).
- **Case 2 ($i_{\max} = k \in \{2, 3, 4\}$):** From (1) and nonnegativity of $M$ and $D_0$, $R A = (I + RM)D_0 \ge D_0$. Left-multiplying by $R b^T$ and substituting (2) gives
  $$R^2 \ell^T = R^2 b^T A \ge R b^T D_0 = d_*^T (I - D_0)^{-1} D_0 = d_*^T (I - D_0)^{-1} - d_*^T = R b^T - d_*^T.$$
  Because column 5 of strictly lower triangular $D_0$ is zero, (2) gives $d_{*,5} = R b_5$. Since $d_* \ge \mathbf{0}$ and $d_*^T \mathbf{1} \le 1$, for $k < 5$ we have $d_{*,k} \le 1 - d_{*,5} = 1 - R b_5$, and hence
  $$R^2 \ell_k \ge R b_k - (1 - R b_5) = R(b_k + b_5) - 1 = R\left(1 - \sum_{j \notin \{k, 5\}} b_j\right) - 1 \ge R\left(1 - \frac{3}{R}\right) - 1 = R - 4.$$
  Since $\frac{d}{dR}\!\left(\frac{R - 4}{R^2}\right) = \frac{8 - R}{R^3} > 0$ on $[R_0, 5]$, we obtain $\ell_k \ge \frac{R_0 - 4}{R_0^2} > 0.03321$. Evaluating the quadratic moment against $L = \frac{9}{20}$ (noting $c_1 = 0$ and $c_i > \frac{9}{20}$ for all $i \in \mathcal{R} \setminus \{5\}$ by (4)) gives
  $$\frac{1}{120} = \frac{1}{12} - \frac{9}{20}\cdot\frac{1}{6} = \sum_{i=1}^4 \ell_i c_i\left(c_i - \frac{9}{20}\right) \ge \ell_k H_{\mathrm{lo}}\left(H_{\mathrm{lo}} - \frac{9}{20}\right) \ge \frac{R_0 - 4}{R_0^2} H_{\mathrm{lo}}\left(H_{\mathrm{lo}} - \frac{9}{20}\right) > 0.01596 > \frac{1}{120},$$
  a strict contradiction (verified in exact `Fraction` arithmetic in `certify_upper_bounds.py`).

Hence $R < \frac{4749}{1000}$, i.e., $C_K^{\ast}(5, 4) < \frac{4749}{1000}\frac{K}{1+K}$ and $C_{1/10}^{\ast}(5, 4) < \frac{4749}{11000} < 0.431728$. $\square$

**Supremum step.** All numerical comparisons used to exclude $R\ge R_0$ in steps 2 and 3 are strict at $R_0$. Their denominators are positive there. By continuity in the threshold, the same finite comparisons hold at $R_0-\epsilon$ for some $\epsilon>0$ small enough that $R_0-\epsilon>4$. The same argument excludes all $R\ge R_0-\epsilon$. Thus the strict conclusion also holds for the supremum.

**Verification scope.** The code checks the interval inclusion and the rational comparisons. The reduction to these computations is submitted for mathematical review. The auxiliary Stieltjes bounds in the script are supplementary. No optimality claim is made.
