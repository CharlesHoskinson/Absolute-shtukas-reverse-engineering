# Line-by-Line Audit of IR72 Marked Surface, Simultaneous Height Transfer, and Restricted Comparisons without Vojta

---

## 1. Setup, Definitions, and Counting-Function Convention

Let $X = \mathbf{P}(2,3,1)$ over $\mathbf{Q}$ with weighted homogeneous coordinates $[C:D:T]$ of weights $(2,3,1)$ (`74-marked-surface.md:9-15`):
$$\Delta = C^3 - D^2,\qquad D_0 = \{\Delta = 0\},\qquad P = [1:1:1],\qquad V = [0:0:1],$$
$$f_1 = C - T^2\ (a_1 = 2),\qquad f_2 = D - TC\ (a_2 = 3),\qquad f_3 = 2D - 3TC + T^3\ (a_3 = 3),$$
with $g = f_1 f_2 f_3$ of total weight $a = 8$ and $A = \pi^*\mathcal{O}_X(6)$ (`74-marked-surface.md:17`).

For a number field $F$ of degree $d = [F:\mathbf{Q}]$, weighted coordinates $C,D,T \in F$ with $\Delta \ne 0$, and a fractional ideal $\mathfrak{a}$ with $C \in \mathfrak{a}^2, D \in \mathfrak{a}^3, T \in \mathfrak{a}$, write $n_v = v(\mathfrak{a})$ at each finite place $v$. Condition (2) (`74-marked-surface.md:50-59`) requires:
$$d_v = v(\Delta) - 6n_v - v(1728) \ge 0,\qquad b_v = v(D - TC) - 3n_v,$$
$$d_v > 0 \implies v(C) = 2n_v,\quad v(D) = 3n_v,\quad b_v \ge 1.$$
Define $I_f = (f(C,D,T))\mathfrak{a}^{-a_f}$, $\mathcal{R}_F(f) = d^{-1}\log N\operatorname{rad}(I_f)$, $W = d^{-1}\sum_{d_v > 0} \log Nv$, $R_\sigma = \max(|\sigma C|^{1/2}, |\sigma D|^{1/3})$, $H = d^{-1}(\sum_\sigma \log R_\sigma - \log N\mathfrak{a})$, $M = d^{-1}\sum_\sigma \log^+(|\sigma T|/R_\sigma)$, $\delta_F = d^{-1}\log|\operatorname{disc} F|$, and for $i \ge 1$ (`74-marked-surface.md:63-91`):
$$Q_i = \frac{1}{d}\!\left(\sum_v \min(d_v, i b_v)\log Nv + \sum_\sigma \min\!\left(\log^+\frac{R_\sigma^6}{|\sigma\Delta|},\; i\log^+\frac{R_\sigma^3}{|\sigma(D-TC)|}\right)\right).$$
Because $d_v > 0 \implies d_v \ge 1$ and $b_v \ge 1$, while archimedean terms are nonnegative, $Q_1 \ge W$ holds unconditionally (`74-marked-surface.md:91`).

**Shifted Weierstrass interpretation (`74-marked-surface.md:61`; `01-integral-weierstrass-lift-and-certified-size.md:13-35`).** Choosing a generic differential $w = a_v w_v$ in local minimal frames sets $n_v = -2 v(a_v)$ and scales $(C, D, T, \Delta)$ by $(a_v^{-4}, a_v^{-6}, a_v^{-2}, a_v^{-12})$. Translating $x_{\mathrm{new}} = x + m_0$ puts $b_2^{\mathrm{new}} = -T$ and moves the nodal abscissa to $0$ by AHE1; substituting $C = b_2^2 - 24 b_4$, $D = -b_2^3 + 36 b_2 b_4 - 216 b_6$, $T = -b_2$ yields the exact identities over $\mathbf{Z}[b_2, b_4, b_6]$ (verified symbolically in `Surface.py`):
$$f_1 = -24 b_4,\qquad f_2 = 12 b_2 b_4 - 216 b_6,\qquad f_3 = -432 b_6.$$
Thus at multiplicative fibers $v(c_4) = v(c_6) = 0$ in minimal frames, $b_v \ge 1$ holds in residue characteristic $p \ge 5$ because $4x^3 + b_2 x^2 + 2b_4 x + b_6$ has a double root at $0$ ($b_4 \equiv b_6 \equiv 0 \bmod \mathfrak{p}_v$), and automatically at $p \in \{2, 3\}$ from the factors $12, 216$. The contact order $r_3 = 2$ reflects that a double root at $x = \varepsilon$ produces $b_6 = O(\varepsilon^2)$.

**Critical convention check on $N^{(1)}(B, y; F)$.** In `[V] Theorem A` (`supplement/vojta-2026.pdf`, p. 2, §1.1), the truncated counting function is strictly the **support-truncated** count:
$$N^{(1)}_{\mathrm{supp}}(B, y; F) = \frac{1}{[F:\mathbf{Q}]}\sum_{w \notin S_0,\, y \bmod w \in \mathcal{B}} \log \#\kappa(w),$$
explicitly noting: *"Each $w$ counts at most once, even at a crossing."* This differs from the **component-sum** truncated count $N^{(1)}_{\mathrm{comp}}(B, y; F) = \sum_j N^{(1)}(B_j, y; F)$ which counts crossings twice. As audited in §3 below, IR72 eq. (8) and Theorems 1–2 hold **strictly under $N^{(1)}_{\mathrm{supp}}$** and **fail under $N^{(1)}_{\mathrm{comp}}$**.

---

## 2. Line-by-Line Geometric Audit of $(Y, B)$ and $K_Y + B$

Every geometric claim of `74-marked-surface.md:95-134` is verified independently below (`local conditional deduction`, certified symbolically in `Surface.py`).

### 2.1 Explicit Resolution $\pi: Y \to X$ and Picard Lattice

1. **Quotient singularities (`74-marked-surface.md:121`).** The only singular points of $X = \mathbf{P}(2,3,1)$ are $[1:0:0]$ ($C = 1$, $\mu_2$-action $(D,T) \mapsto (-D,-T)$, invariants $u=D^2, v=T^2, w=DT$ with $A_1$ equation $uv = w^2$) and $[0:1:0]$ ($D = 1$, $\mu_3$-action $(C,T) \mapsto (\zeta_3^{-1} C, \zeta_3 T) \in \mathrm{SL}_2$, invariants $u=C^3, v=T^3, w=CT$ with $A_2$ equation $uv = w^3$). Blowing up the origin of $\mathbf{A}^3$ resolves both singularities in one step: on the $u$- and $v$-charts the linear variable is eliminated; on the $w$-chart the strict transform is $u'v' = 1$ ($b=2$, giving one $(-2)$-curve $E_{A_1}$) and $u'v' = w$ ($b=3$, smooth, with exceptional divisor $\{w=0\} = \{u'=0\} \cup \{v'=0\} = F_1 \cup F_2$, two $(-2)$-curves meeting transversely at $(0,0)$). Since $K_{\mathrm{Bl}_0\mathbf{A}^3} = \sigma^* K_{\mathbf{A}^3} + 2E_{\mathbf{A}^3}$ and $uv - w^b$ has multiplicity $2$ at $0$, adjunction gives canonical discrepancy $2 - 2 = 0$ (crepant). Thus $\rho(\widetilde{X}) = 4$ and $K_{\widetilde{X}}^2 = K_X^2 = 36/6 = 6$.
2. **Horizontal invariant 2-form $\Omega$ (`74-marked-surface.md:123-127`).** Contracting the Euler vector field $E = 2C\partial_C + 3D\partial_D + T\partial_T$ into $dC \wedge dD \wedge dT$ gives $\iota_E(dC\wedge dD\wedge dT) = 2C\,dD\wedge dT - 3D\,dC\wedge dT + T\,dC\wedge dD$ of homogeneous weight $6 = \operatorname{wt}(\Delta)$. Hence $\Omega = \iota_E(dC\wedge dD\wedge dT)/\Delta$ is horizontal and $\mathbf{G}_m$-invariant, restricts to $dC\wedge dD/(C^3-D^2)$ on $T=1$, and extends holomorphically and nowhere-vanishingly across $E_{A_1}, F_1, F_2$, giving $K_{\widetilde{X}} + D_0^{\mathrm{strict}} = \operatorname{div}_{\widetilde{X}}(\Omega) + D_0^{\mathrm{strict}} \sim 0$ away from $V$.
3. **Blowup chain over $P = [1:1:1]$ (`74-marked-surface.md:98,127-131`).** On $\{T=1\}$ with $(c, d) = (C/T^2, D/T^3)$, the coordinates $u = 1 - c^3/d^2 = -\Delta/D^2$ and $v = 1 - c/d = (D - TC)/D$ have Jacobian determinant $(-3)(1) - (2)(-1) = -1 \ne 0$ at $P = (1,1)$ and exact rational inverse $c = (1-u)/(1-v)^2$, $d = (1-u)/(1-v)^3$. Blowing up $P$, then $P_1 = D_0^{\mathrm{strict}} \cap E_1$, ..., up to step $L$ produces a chain $E_1, \dots, E_L$ with $E_1^2 = \dots = E_{L-1}^2 = -2$, $E_L^2 = -1$, $E_t \cdot E_{t+1} = 1$. Its intersection matrix $M_L$ has exact inverse $(M_L^{-1})_{ij} = -\min(i,j)$ (verified for $L = 1, \dots, 8$ in `Surface.py`), so $\mathcal{E}_i = \sum_{j=1}^L \min(i,j) E_j$ satisfies $\mathcal{E}_i \cdot E_t = -\delta_{i,t}$. Because each blowup center is a smooth point of $D_0^{\mathrm{strict}}$, $K_{Y} = \pi^* K_X + \sum_{t=1}^L t E_t$ and $\pi^* D_0 = D_0^{\mathrm{strict}} + \sum_{t=1}^L t E_t$ cancel identically over $P$.
4. **Explicit 3-step cusp resolution over $V = [0:0:1]$ (`74-marked-surface.md:100`).** On $\{T=1\}$, $D_0 = \{C^3 - D^2 = 0\}$ has an ordinary cusp at $V = (0,0)$, and $f_2 = \{D - C = 0\}$ passes transversely through $V$ while $f_1, f_3$ avoid $V$. Three blowups at $(0,0) \to (C, d_1) = (0,0) \to (c_2, d_1) = (0,0)$ yield $G_1, G_2, G_3$ with $G_1^2 = -3, G_2^2 = -2, G_3^2 = -1$, $G_1 \cdot G_3 = G_2 \cdot G_3 = 1$, $G_1 \cdot G_2 = 0$, and simple normal crossings for $D_0^{\mathrm{strict}} \cup f_2^{\mathrm{strict}} \cup G_1 \cup G_2 \cup G_3$. Exact pullbacks over $V$:
   $$K_Y = \pi^* K_X + G_1 + 2 G_2 + 4 G_3,\qquad \pi^* D_0 = D_0^{\mathrm{strict}} + 2 G_1 + 3 G_2 + 6 G_3,$$
   $$\pi^* f_2 = f_2^{\mathrm{strict}} + G_1 + G_2 + 2 G_3,\qquad \operatorname{ord}_{(G_1, G_2, G_3)}(C^3, D^2) = (2, 3, 6).$$
   Thus $K_Y + D_0^{\mathrm{strict}} = \pi^*(K_X + D_0) - G_1 - G_2 - 2 G_3$ is supported strictly over $V$ (`74-marked-surface.md:127`).

With $L = 2$ over $P$ and $3$ blowups over $V$, $Y$ is a smooth projective rational surface with $\rho(Y) = 9$, $K_Y^2 = 1$ (Noether: $9 + 1 = 10$), and $B$ has $12$ smooth rational components ($D_0^{\mathrm{strict}}, f_1^{\mathrm{strict}}, f_2^{\mathrm{strict}}, f_3^{\mathrm{strict}}, E_{A_1}, F_1, F_2, E_1, E_2, G_1, G_2, G_3$), each satisfying $2 p_a(C) - 2 = (K_Y + C) \cdot C = -2$.

### 2.2 Contact Orders, Rational Pullback Multiplicities, and Eligibility of $\{f_1, f_2, f_3\}$

Substituting $c = (1-u)/(1-v)^2, d = (1-u)/(1-v)^3$ near $P$ (`74-marked-surface.md:129-131`):
- $f_1 = \frac{-u + 2v - v^2}{(1-v)^2}$: contact order $r_1 = 1$; on step-1 continuing chart ($u = v w_1$), $f_1^{\mathrm{strict}} = \{-w_1 + 2 - v = 0\}$ meets $E_1$ transversely at $w_1 = 2$.
- $f_2 = \frac{(1-u)v}{(1-v)^3}$: contact order $r_2 = 1$; on step-1 side chart ($v = u z_1$), $f_2^{\mathrm{strict}} = \{z_1 = 0\}$ meets $E_1$ transversely at $z_1 = 0$ ($w_1 = \infty$).
- $f_3 = \frac{u(1-3v) + v^2(3-v)}{(1-v)^3}$: contact order $r_3 = 2$; passes through $P_1 = (w_1, v) = (0,0)$ at step 1, and on step-2 continuing chart ($u = v^2 w_2$), $f_3^{\mathrm{strict}} = \{w_2(1-3v) + 3 - v = 0\}$ meets $E_2$ transversely at $w_2 = -3$.

All three strict transforms separate from each other, from $D_0^{\mathrm{strict}}$ ($w_1 = w_2 = 0$), and from $E_1 \cap E_2$ after $L = 2$ blowups, with pullbacks $\mathcal{E}_1 = E_1 + E_2$ ($f_1, f_2$) and $\mathcal{E}_2 = E_1 + 2 E_2$ ($f_3$). Away from quotient points, pairwise intersections among $f_1, f_2, f_3$ occur solely at $P$; intersections with $D_0$ on $T = 1$ are $f_1|_{D_0} = (t-1)(t+1)$ (transverse at $[1:-1:1]$), $f_2|_{D_0} = t^2(t-1)$ ($V$ and $P$), $f_3|_{D_0} = (t-1)^2(2t+1)$ (transverse at $[1:-1:2]$), and none on $T = 0$ (`74-marked-surface.md:131`).

At the quotient points (`74-marked-surface.md:133`):
- **At $A_1 = [1:0:0]$ ($u$-chart $v = u(w')^2, w = u w'$, $E_{A_1} = \{u = 0\}$):** $f_1(1,D,T) = 1 - v$ is a unit; $f_2^2 = u(1 - w')^2$ gives multiplicity $1/2$ on $E_{A_1}$ and transverse strict transform at $w' = 1$; $f_3^2 = u(2 - 3w' + u(w')^3)^2$ gives multiplicity $1/2$ on $E_{A_1}$ and transverse strict transform at $w' = 2/3 \ne 1$. Total multiplicity on $E_{A_1}$ is $1/2 + 1/2 = 1 \le 1$.
- **At $A_2 = [0:1:0]$ ($\widetilde{C} = C - T^2, \widetilde{T} = T$, $\tilde{u} = \widetilde{C}^3 = f_1^3$):** $f_2, f_3$ are units; on the $\tilde{w}$-chart $\tilde{u} = (u')^2 v'$ and on the $\tilde{v}$-chart $\tilde{u} = \tilde{v}^2 (w'')^3$. Dividing by $3$ gives $\pi^*\mathrm{div}(f_1) = f_1^{\mathrm{strict}} + \frac{2}{3} F_1 + \frac{1}{3} F_2$, with both multiplicities $\le 1$ and $f_1^{\mathrm{strict}}$ meeting $F_1$ transversely away from $F_1 \cap F_2$.

### 2.3 Exact $K_Y + B$ Class and Zariski Decompositions Across All 7 Sublists

In the $\mathrm{Pic}(Y)$-basis $(H, E_{A_1}, F_1, F_2, E_1, E_2, G_1, G_2, G_3)$ with $H = A = \pi^*\mathcal{O}_X(6)$ ($H^2 = 6$), summing $K_Y$ and all $12$ components of $B$ yields:
$$K_Y + B = \frac{4}{3} H + 0\cdot E_{A_1} + \frac{1}{3} F_1 + \frac{2}{3} F_2 - 2 E_1 - 3 E_2 - G_1 - G_2 - 3 G_3,\qquad (K_Y + B)^2 = 3.$$
Notice the exact match with `74-marked-surface.md:194-199`: $\pi^*\mathrm{div}(g) = \frac{8}{6} H = \frac{4}{3} H$; the excess along $(E_1, E_2)$ is $(3-1, 4-1) = (2, 3)$, giving $-\sum_i \mathcal{E}_{r_i} + \mathcal{E}_1 = -2 E_1 - 3 E_2$; the remainder $\frac{1}{3} F_1 + \frac{2}{3} F_2$ over $A_2$ is effective; and the negative discrepancy $-G_1 - G_2 - 3 G_3$ over $V$ satisfies $2(G_1 + G_2 + 3 G_3) \le 2 G_1 + 3 G_2 + 6 G_3 = \operatorname{ord}_V(C^3, D^2)$.

Checking all $7$ nonempty sublists of $\{f_1, f_2, f_3\}$ on $Y$ (`Surface.py` verifies exact Zariski decompositions $K_Y + B_S = P_S + N_S$ with global nefness certificates):

| Sublist $S$ | $(K_Y + B_S)^2$ | Negative part $N_S$ | $P_S^2$ | Log Kodaira dim $\bar{\kappa}(Y \setminus B_S)$ |
|---|---:|---|---:|---|
| $\{f_1\}$ | $-1$ | $\frac{1}{3}F_1 + \frac{2}{3}F_2 + \frac{1}{3}G_1 + \frac{1}{2}G_2$ | $1/2$ | $2$ ($P = \frac{1}{6}F_{\mathrm{cusp}} + \frac{1}{6}H$) |
| $\{f_2\}$ | $-1$ | $\frac{1}{2}E_{A_1} + \frac{1}{2}G_2$ | $0$ | **$1$** ($P = \frac{1}{2}F_{\mathrm{cusp}}$, $\mathbf{G}_m$-fibration by $j$) |
| $\{f_3\}$ | $-1$ | $\frac{1}{2}E_{A_1} + \frac{1}{2}E_1 + \frac{1}{3}G_1 + \frac{1}{2}G_2$ | $5/6$ | $2$ ($P = \frac{1}{6}D_0^{\mathrm{strict}} + \frac{1}{3}(f_3^{\mathrm{strict}}+\frac{1}{2}E_{A_1}) + \frac{1}{6}H$) |
| $\{f_1, f_2\}$ | $0$ | $\frac{1}{2}E_{A_1} + \frac{1}{3}F_1 + \frac{2}{3}F_2 + \frac{1}{2}G_2$ | $5/3$ | $2$ |
| $\{f_1, f_3\}$ | $0$ | $\frac{1}{2}E_{A_1} + \frac{1}{3}F_1 + \frac{2}{3}F_2 + \frac{1}{3}G_1 + \frac{1}{2}G_2$ | $2$ | $2$ |
| $\{f_2, f_3\}$ | $2$ | $\frac{1}{2}G_2$ | $5/2$ | $2$ |
| $\{f_1, f_2, f_3\}$ | $3$ | $\frac{1}{3}F_1 + \frac{2}{3}F_2 + \frac{1}{2}G_2$ | $25/6$ | $2$ ($P = \frac{1}{2}D_0^{\mathrm{strict}} + \frac{1}{2}(f_3^{\mathrm{strict}}+\frac{1}{2}E_{A_1}) + (f_1^{\mathrm{strict}}+\frac{2}{3}F_1+\frac{1}{3}F_2) + \frac{1}{4}H$) |

Thus the full pair $(Y, B)$ is strictly of log general type ($P^2 = 25/6 > 0$), while the single-form pair $(Y, B_{f_2})$ is a $\mathbf{G}_m$-fibration over the $j$-line ($\bar{\kappa} = 1$, $P^2 = 0$; this does not invalidate IR72 Theorem 2 because `[V] Theorem A` does not require $K_Y + B$ to be big).

---

## 3. Simultaneous Height Transfer and Crossing-Convention Audit

Every step of `74-marked-surface.md:135-216` is verified below (`local conditional deduction`), with explicit error constants and one essential convention boundary isolated.

1. **Degree-6 height and $V$-proximity (`74-marked-surface.md:137-151`).** By weighted AM-GM, the maximum of all seven degree-6 monomials equals $\max(|C|^3, |D|^2, |T|^6)$ at every place. For $e_v = \min((v(C)-2n_v)/2, (v(D)-3n_v)/3, v(T)-n_v)$, Condition (2) gives $e_v = 0$ if $d_v > 0$, and $6 e_v \le \min(3v(C)-6n_v, 2v(D)-6n_v) \le v(C^3-D^2) - 6n_v = v(1728)$ if $d_v = 0$. Summing over $v \mid 6$ gives $d^{-1}\sum_v v(1728)\log Nv = \log 1728$ uniformly in $F$ and $d$, yielding the explicit uniform bounds:
   $$6(H + M) - \log 1728 \le h_A(y) \le 6(H + M),\qquad 6M \le h_{I_V}(x) \le 6M + \log 1728.$$
   Since $h_D(y) \in [-O(1), O(1+M)]$ for any effective divisor $D$ supported over $V$, $|h_{-G_1 - G_2 - 3G_3}(y)| \le 3M + O(1)$.
2. **Exceptional contact height eq. (6) (`74-marked-surface.md:153-173`).** The Cartier ideal sheaf $I_i = (\Delta^2, (D-TC)^{2i})$ of weights $(12, 6i)$ is supported on $\{P, V\}$, generates $(u^2, v^{2i})$ near $P$, and principalizes under the $L$-step blowup over $P$ to $\mathcal{O}_Y(-2\mathcal{E}_i)$ times a residual ideal over $V$ (verified on continuing and side charts for $1 \le i \le L \le 3$ in `Surface.py`). Half its local height at $v$ is $\min(d_v + v(1728) - 6e_v, i(b_v - 3e_v))$ (with $b_v - 3e_v \ge 0$), differing from $\min(d_v, i b_v)$ by at most $\max(1, i/2) v(1728)$, hence total finite error $\le \max(1, i/2)\log 1728$. At $\sigma$, $|\sigma\Delta| \le 2 R_\sigma^6$ and $|\sigma(D-TC)| \le 2\max(R_\sigma, |\sigma T|) R_\sigma^2$ give archimedean error in $[-\max(1, i)\log 2, \max(6, 3i)M]$. This proves (6) uniformly in $F$.
3. **Exact finite-place lower bounds for $Z_1, Z_2, Z_3$ and $Z_*$ (`74-marked-surface.md:175-184,210`).** In $\mathbf{Z}[C, D, T]$ we establish the exact identities (verified symbolically in `Surface.py`):
   $$C^2 f_1 = \Delta + (D + TC) f_2,\qquad C^3 f_3 = (2D - 3TC)\Delta + (2D + TC) f_2^2.$$
   At every finite place $v$ with $d_v > 0$, Condition (2) gives $v(\tilde{C}) = v(\tilde{D}) = 0$, $v(\tilde{\Delta}) = d_v + v(1728) \ge d_v$, $v(\tilde{f}_2) = b_v \ge 1$, so these identities force $v(I_1) \ge \min(d_v, b_v)$, $v(I_2) = b_v \ge \min(d_v, b_v)$, and $v(I_3) \ge \min(d_v, 2b_v)$ **even at $v \mid 6$**, giving $Z_1^{\mathrm{fin}}, Z_2^{\mathrm{fin}}, Z_3^{\mathrm{fin}} \ge 0$ with zero finite error (and explicit archimedean lower bounds $Z_2 \ge -\log 2 - M$, $Z_3 \ge -\log 16 - 3M$, $Z_1 \ge -O(1) - 2M$). Likewise, at every $v$ with $d_v > 0$, scaling by $\lambda = \tilde{C}/\tilde{D} \in \mathcal{O}_{F,v}^\times$ gives $[\tilde{C}:\tilde{D}:\tilde{T}] \equiv [1:1:1] = P \pmod{\mathfrak{p}_v}$, so $v \mid I_{g_i}$ for all $i$, yielding $Z_* \ge 0$ with zero error for any integral forms $g_i$ vanishing at $P$. At good places $v \nmid 6$, $f_1$ never shares a zero with $f_2, f_3$, while $f_2 \equiv f_3 \equiv 0 \bmod \mathfrak{p}_v$ iff $\tilde{D} \equiv \tilde{T} \equiv 0$ (reduction $[1:0:0]$), confirming `74-marked-surface.md:210`.
4. **Simultaneous transfer identity (9) (`74-marked-surface.md:194-208`).** For any $k \ge 1$ eligible forms, exact cancellation of $W$ and $\sum_i \mathcal{R}_F(g_i)$ gives
   $$\Big(aH - \sum_{i=1}^k Q_{r_i} + Q_1\Big) - \mathcal{R}_F(g) = (Q_1 - W) + \sum_{i=1}^k Z_i + Z_*.$$
   Combining $h_{K_Y+B}(y) \ge aH - \sum_i Q_{r_i} + Q_1 - O(1+M)$ with eq. (8) $N^{(1)}_{\mathrm{supp}}(B, y; F) = \mathcal{R}_F(g) + O(1)$ yields (9), (4), and the unconditional lower half of (5).
5. **Audit finding — crossing sensitivity of eq. (8) (`74-marked-surface.md:186-192`; `supplement/vojta-2026.pdf`, p. 2).** At any good model prime $v \nmid 6$ with $d_v > 0$, $e_v = 0$ prevents reduction to $V$, and $(\tilde{C}, \tilde{D}, \tilde{T})$ reduces to $P$, giving $N^{(1)}_{\mathrm{supp}}(B, y; F) = \mathcal{R}_F(g) + O(1)$ rigorously under `[V]`'s support-truncated count. On the blown-up surface $Y$ ($L = 2$), however, $\bar{y} \bmod \mathfrak{p}_v$ lands on **two** crossing components of $B$ in three of the five valuation regimes:
   - $d_v < b_v \implies E_1 \cap f_2^{\mathrm{strict}}$ ($2$ components);
   - $b_v < d_v < 2 b_v \implies E_1^{\mathrm{strict}} \cap E_2$ ($2$ components);
   - $d_v > 2 b_v \implies D_0^{\mathrm{strict}} \cap E_2$ ($2$ components).
   Crucially, both sharpness families hit crossings systematically: in IR72a (`74a-hodge-all-sharp.md:163`), every $v \mid N$ has $d_v = 2 b_0 k_v \ge 10 k_v > 2 b_v$ (crossing $D_0^{\mathrm{strict}} \cap E_2$); in IR72b (`74b-hodge-quadratic.md:148-153`), every $v \mid G$ with $b_v = e_v$ has $e_v < d_v = \frac{3}{2} e_v < 2 e_v$ (crossing $E_1^{\mathrm{strict}} \cap E_2$, observed on $98$ prime hits across $48$ models in `Surface.py`). Under the component-sum convention $N^{(1)}_{\mathrm{comp}}$, eq. (8) fails by $+W$ at every crossing place, wiping out $Q_1 - W$ completely at $d = 2$ on squarefree $G$ (negative control NC1) and reducing IR72a from $c \ge 1$ to $c \ge (d-2)/(d-1)$.

---

## 4. Unconditional vs Conditional Partition (and Sharpness Audit)

Both sharpness constructions (`74a-hodge-all-sharp.md:44-270`, `74b-hodge-quadratic.md:29-221`) verify cleanly line-by-line (including $v(\zeta) = (c_0\zeta)^d = \gamma$ for all $\zeta^d = 1$, exact polynomiality of $P$, the sign cancellation $P(\eta) = +\rho/e + \dots$ making $S_\sigma \to 0$ uniformly at all $d$ embeddings, exact dyadic minimal frames, $v_v(f_3) = \frac{3}{2} e_v$ at $v \mid G$, and the prime-by-prime identity $\frac{1}{2}\sum_{v\mid G}(e_v-1)\log Nv = \delta_F + \log(G/\operatorname{rad} G) \ge \frac{1}{2}\log G \ge \delta_F$). Note that in IR72b, $M = O(1)$ (not $M \to 0$) suffices for eq. (1) because $h_A(y)/6 = H + M + O(1) \ge H - O(1)$ and $O(1+M) = O(1)$.

| IR72 Claim | Citation | Status | Exact Dependencies |
|---|---|---|---|
| Geometry of $(Y, B)$, eligibility, $K_Y + B$ | `74-marked-surface.md:95-133` | **Unconditional** | Explicit blowups, weighted projective geometry |
| Local heights $h_A, h_{I_V}, h_{\mathcal{E}_i} = Q_i + O(1+M)$ | `74-marked-surface.md:137-173` | **Unconditional** | Condition (2), Noetherianity, Weil height functoriality |
| Eq. (8) $N^{(1)}_{\mathrm{supp}}(B, y; F) = \mathcal{R}_F(g) + O(1)$ | `74-marked-surface.md:186-192` | **Unconditional** (support-truncated only) | Condition (2) + `[V]` support-truncated convention |
| Eq. (4), eq. (5) LHS, eq. (9) lower bounds | `74-marked-surface.md:102-117,196-206` | **Unconditional** | Above + product formula |
| Theorem 1 eq. (1) & $c \ge 1$ obstruction ($d \ge 2$) | `74-marked-surface.md:19-44,217-226` | **Unconditional** (on AHE1–2 + classical theorems) | `74a`, `74b`, AHE1–2 (CP-HM1), IR30 §2, $S$-unit theorem, Kronecker |
| Eq. (5) RHS upper bound (bounded degree, $G_F = \delta_F + O(1)$) | `74-marked-surface.md:5,110-117,214` | **Strictly conditional** | Uncertified `[V] Theorem A` (`supplement/vojta-2026.pdf`, p. 2; `53-december-audit.md:3,15`) |
| Eq. (5) RHS (unbounded degree, solvable $G_F = O_\epsilon(W_d^6(W_d^2+\delta_F))$) | `74-marked-surface.md:215` | **Strictly conditional** | `[V]` + `[ABC]` + IR54/IR60/IR61/IR67 (`53-december-audit.md:29-38`) |
| Simultaneous $Z_i = Z_* = o(H)$ & discriminant pinning on sharp sequences | `74-marked-surface.md:46,228` | **Strictly conditional** | Uncertified `[V] Theorem A` |

---

## 5. Independent Restricted Comparisons WITHOUT Vojta — and Exact Obstructions

We analyze whether an independent upper/lower comparison for $(Y, B)$ holds **without** assuming `[V] Theorem A` (or `abc` / `P0`), isolating what is achievable classically and the exact three-part obstruction.

### 5.1 Proposition (No Pure-$P$ Curve on $X$)

**Proposition (`local conditional deduction`).** *Every irreducible algebraic curve $Z \subset X = \mathbf{P}(2,3,1)$ with $Z \ne D_0$ meets $D_0 \setminus \{P\}$; that is, on its normalization $\nu: \widetilde{Z} \to Y$, the set $\Sigma_Z = \nu^{-1}(\pi^{-1}(D_0 \setminus \{P\}))$ is nonempty.*

*Proof.* Write $Z = \{F(C, D, T) = 0\}$ for an irreducible weighted homogeneous polynomial $F$ of degree $m \ge 1$ not proportional to $\Delta$. Parametrize $D_0 \cong \mathbf{P}^1_t$ by $[t^2 : t^3 : 1]$, where $P$ is $t = 1$ and $[1:1:0]$ is $t = \infty$. If $Z \cap D_0 \subseteq \{P\}$, then $\deg_t F(t^2, t^3, 1) = m$ (otherwise $t = \infty \in Z \cap D_0$) and $F(t^2, t^3, 1) = c(t - 1)^m$ for some $c \ne 0$. Its $t^1$-coefficient is $(-1)^{m-1} c m \ne 0$. Yet every weighted monomial $C^a D^b T^c$ ($2a + 3b + c = m$) restricts to $t^{2a + 3b}$, and $2a + 3b = 1$ has no solution in $\mathbf{Z}_{\ge 0}^2$, so the $t^1$-coefficient of $F(t^2, t^3, 1)$ is identically $0$. Contradiction. $\square$

### 5.2 Classification of Restricted Regimes Without Vojta

1. **Fixed curve $Z \subset Y$ ($Z \not\subset B$) over bounded $(d, \delta_F)$:** By Hermite–Minkowski, bounded degree $d \le d_0$ and bounded $\delta_F \le \Delta_0$ reduce to finitely many fixed number fields $F$.
   - If $g(\widetilde{Z}) \ge 2$: $Z(F)$ is **finite** by Faltings' theorem (unconditional), so any upper inequality holds trivially with $O_{Z, d_0, \Delta_0}(1)$.
   - Under Condition (2), at every finite place $v \nmid 6$, $x \bmod \mathfrak{p}_v \notin D_0 \setminus \{P\}$, so points of $(Z \setminus B)(F)$ obeying (2) are **$S$-integral with respect to $\Sigma_Z$** (for a fixed finite set $S$ depending on $Z, F, 6$; cf. `34-sharp-algebraic-approach.md:69-79`). Since $|\Sigma_Z| \ge 1$ by §5.1, **Siegel's theorem** yields **finiteness** whenever $g(\widetilde{Z}) = 1$ or ($g(\widetilde{Z}) = 0$ and $|\Sigma_Z| \ge 3$).
   - If $g(\widetilde{Z}) = 0$ and $1 \le |\Sigma_Z| \le 2$: for the **archimedean + fixed-$S$** part of $Q_r$, **Schmidt's Subspace Theorem** / **Ridout's theorem** gives an unconditional upper bound ($Q_r^{(\infty, S)} \le \epsilon H + O_{Z, S, \epsilon}(1)$ for $|\Sigma_Z| = 2$ $S$-units; bounded slope $(1+\epsilon)$ in the parameter height for $|\Sigma_Z| = 1$ $S$-integers, matching IR32 `34-sharp-algebraic-approach.md:85-103`).
2. **Fixed $j$-fiber $C_\lambda = \{C^3 = \lambda D^2\}$ ($\lambda \in F \setminus \{0,1\}$) over bounded $(d, \delta_F)$:** Condition (2) fixes $(C/\mathfrak{a}^2, D/\mathfrak{a}^3)$ up to a finite set, so $H = O_{\lambda, d_0, \Delta_0}(1)$ is **unconditionally bounded** (hence $Q_1, Q_2, a_f H - \mathcal{R}_F(f) = O_{\lambda, d_0, \Delta_0}(1 + M)$, and Northcott gives finiteness when $M = O(1)$).
3. **Bounded bad-prime support ($d_v = 0$ off fixed $S$) or $S$-integral points on $Y \setminus B$ over fixed $F$:** By **Shafarevich's theorem** (only finitely many elliptic curves over $F$ have good reduction outside $S$), $H = O_{F, S}(1)$ is unconditionally bounded, and $S$-integral points on $(Y \setminus B)(F)$ are finite when $M = O(1)$.
4. **Bounded splitting depth ($b_v \le B_0$ at all bad places and $Q_1^\infty = O(1)$):** Elementary unconditional upper bound $Q_1 - W \le (B_0 - 1) W + O(1)$ (specifically $Q_1 - W = O(1)$ for minimal $b_v = 1$), though the good-place radical losses $Z_i^{\mathrm{fin}}$ remain uncontrolled.
5. **Unrestricted semistable points without Vojta:** Classical Baker/Stewart–Yu/Pasten bounds (and Brox's unreviewed `46-number-fields.md:18-28`) give only exponential/subpower bounds $\log^+ H \ll_{d, \delta_F} W \log\log W / \log W$, exponentially weaker than the linear Vojta bound.

### 5.3 Exact Three-Part Obstruction (With Explicit Witness $Z_{\mathrm{IR30}}$ over $\mathbf{Q}$)

1. **Obstruction 1 — Mandatory nonempty exceptional locus even over $\mathbf{Q}$ ($\delta_{\mathbf{Q}} = 0$).** Consider the rational Frey curve locus $Z_{\mathrm{IR30}} \subset Y$ given by $L = u^3, R = v^3, C = 16(L^2+LR+R^2), D = -32(L-R)(2L+R)(L+2R), m_0 = uv(u-v), T = 12 m_0 - 4(L-R) = -4(u-v)^3$ (cf. `34-sharp-algebraic-approach.md:35,140`). Because $(u, v) \mapsto (v, u)$ sends $(C, D, T) \mapsto (C, -D, -T) = [C:D:T]$ in $\mathbf{P}(2,3,1)$, the map $\mathbf{P}^1_{[u:v]} \to Z_{\mathrm{IR30}}$ has **degree 2** and factors through $[x_0 : y_0] = [uv : (u-v)^2] \in \mathbf{P}^1$, with degree-1 parametrization (scaling by $\lambda = u - v$):
   $$C_* = 16 y_0\big(y_0(y_0 + 3x_0)^2 + 3 x_0^3\big),\quad D_* = -32 y_0^2(y_0 + 3x_0)\big(2 y_0(y_0 + 3x_0)^2 + 9 x_0^3\big),\quad T_* = -4 y_0^2,$$
   $$\Delta_* = 27648\, y_0^3 x_0^6 (y_0 + 4x_0)(y_0 + x_0)^2,\qquad f_{1,*} = 48\, y_0 x_0 (y_0 + x_0)(2y_0 + x_0),$$
   $$f_{2,*} = -96\, y_0^2 x_0 (y_0 + x_0)(2y_0^2 + 10 x_0 y_0 + 9 x_0^2),\qquad f_{3,*} = -1728\, y_0^2 x_0^2 (y_0 + x_0)^2.$$
   Its exact Picard class is $Z_{\mathrm{IR30}}^{\mathrm{strict}} = \frac{3}{2} H - \frac{1}{2} E_{A_1} - 2 E_1 - 4 E_2$, with $(Z_{\mathrm{IR30}}^{\mathrm{strict}})^2 = 5$, $K_Y \cdot Z_{\mathrm{IR30}}^{\mathrm{strict}} = -5$ (arithmetic genus $p_a = 1$, arising from a single ordinary node at $t = x_0/y_0 = -2 \pm i\sqrt{2}$, mapping to $[19 : -215 : 1] \in Y \setminus B$), and
   $$(K_Y + B) \cdot Z_{\mathrm{IR30}}^{\mathrm{strict}} = 6\ >\ 5 = \deg\big(K_{\mathbf{P}^1} + (\nu^* B)_{\mathrm{red}}\big) = 7 - 2.$$
   Setting $u = 2^m$ ($m \ge 6$), $v = 3^n - 2^m > 0$ ($2^m < 3^n < 3 \cdot 2^m$), and $\mathfrak{a} = (4)$ ($n_2 = 2$, $n_p = 0$ for odd $p$) produces an infinite sequence $y_m \in (Z_{\mathrm{IR30}} \setminus B)(\mathbf{Q})$ satisfying Condition (2) at **every prime of $\mathbf{Q}$** ($d_2 = 6m - 8, b_2 = m$; $d_3 = 2n + 2, b_3 = 2$; $d_p, b_p \ge 1$ for $p \mid v$ and $p \mid (u^2-uv+v^2)/3$), with $T^2 \le 16 C$ ($M \le \log 4$), $\delta_{\mathbf{Q}} = 0$, $H = 3m\log 2 + O(1) = \frac{3}{2} h(x_0:y_0) + O(1)$,
   $$Q_1 - W \ge (m - 1)\log 2 = \frac{1}{3} H - O(1),\qquad h_{K_Y+B}(y_m) - N^{(1)}_{\mathrm{supp}}(B, y_m; \mathbf{Q}) \ge h(x_0:y_0) - O(1) = \frac{2}{3} H - O(1) = \frac{1}{9} h_A(y_m) - O(1).$$
   Hence $Z_{\mathrm{IR30}}$ **must** be excised from any Vojta inequality on $(Y, B)$ even over $\mathbf{Q}$ (negative control NC6).
2. **Obstruction 2 — Varying-prime finite-place radical obstruction (even on non-special fixed rational curves over $\mathbf{Q}$).** On the smooth rational curve $Z_0 = \{D = T^3\} \subset Y$ ($Z_0^{\mathrm{strict}} = \frac{1}{2}H - \frac{1}{2}E_{A_1} - E_1 - E_2$, $Z_0^2 = 0$, $(K_Y+B)\cdot Z_0^{\mathrm{strict}} = 2 = \deg(K_{\mathbf{P}^1} + 4\text{ pts})$), we have $f_2 = -T f_1$, $f_3 = -3T f_1$, $\Delta = (C - T^2)(C^2 + CT^2 + T^4)$. In coordinate $s = C/T^2 = p/q \in \mathbf{Q}$, the upper inequality $h_{K_Y+B} \le N^{(1)}_{\mathrm{supp}} + \epsilon h_A + O_\epsilon(1)$ is literally $2 h(p:q) \le \log\operatorname{rad}(q(p^3 - q^3)) + \epsilon h(p:q) + O_\epsilon(1)$, a degree-4 binary-form $abc$ inequality. Even restricting to Condition (2) on 2-cusp curves ($S$-units, e.g. $2^m - 1$), Schmidt's Subspace Theorem only controls a **fixed** finite set of places $S$ and cannot rule out large prime-power multiplicities at **varying** finite primes $v \notin S$ in $Q_1^{\mathrm{fin}} - W$ or $Z_i^{\mathrm{fin}}$.
3. **Obstruction 3 — Unavoidable discriminant coefficient $c \ge 1$ off every proper algebraic locus (`74-marked-surface.md:19-44,217-226`).** For every $d \ge 2$, IR72a/IR72b construct Zariski-escaping semistable sequences with $Q_1 - W \ge (\kappa_d - o(1)) H$ and $\delta_F \le \kappa_d H + O_d(1)$, proving that any unconditional upper bound valid off a proper locus in degree $d \ge 2$ must price $\delta_F$ with coefficient $c \ge 1$ (negative control NC5).

---
