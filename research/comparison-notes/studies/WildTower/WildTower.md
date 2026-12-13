# Relative Wild Towers Over Ramified Dyadic Bases at Depth Two

**Scope and provenance status.** All new deductions below are `local conditional deduction` results, conditional on the truncated $q$-Witt order definitions, ghost sequences, and index/degree formulas of HQ1 (`brox/main/manuscript/47-higher-ramified-qwitt.md:9-36`), IR70 (`brox/2ab6dc6e/research/independent/72-qwitt-filtered-planes.md:7-29, 107-115`), and IR71 (`brox/6259b957/research/independent/73-absolute-planes.md:9-21, 77-88, 244-274`), together with standard DVR and local-field ramification identities (Eisenstein polynomials and the different tower law). Nothing here proves P0 (`brox/main/MASTER_PLAN.md:7-24, 97`), abc, or Vojta, nor constitutes an independent P0 review.

---

## 1. Setup, Notation, and Relative Wild Tower Invariants

Fix $p = 2$. Let $K/\mathbb{Q}_2$ be a finite dyadic base field with ring of integers $C_0 = \mathcal{O}_K$, maximal unramified subring $U_0$, uniformizer $\pi_0$, residue field $\kappa_0 = C_0/(\pi_0)$ of degree $f_0 = [\kappa_0:\mathbb{F}_2]$, and absolute ramification index $e_0 = v_K(2) \ge 1$ (our primary focus is the ramified dyadic regime $e_0 \ge 2$). Write $P_0(\pi_0) = \pi_0^{e_0} - 2 u_0(\pi_0) = 0$ with $u_0 \in U_0[\pi_0]^\times$ for the base Eisenstein relation (`brox/6259b957/research/independent/73a-qwitt-different.md:9-14`).

Let $W \subset K^n$ be a fixed subspace of rank $r$ ($0 \le r \le n$, $m = n - r$) and $L_W = W \cap C_0^n$. Over any finite extension $F/K$ with integer ring $C_F$, absolute ramification index $e_F$, and residue degree $f_F$, set $O_i = \mathbb{Z}_2[q]/\Phi_{2^i}(q)$ ($\varphi_0 = \varphi_1 = 1$, $\varphi_2 = 2$), $L_{W,F} = W_F \cap C_F^n = L_W \otimes_{C_0} C_F$, $P_j(F) = \prod_{i=0}^j (L_{W,F} \otimes_{\mathbb{Z}_2} O_i)$, and $T_j(F) = M_j(C_F)^n \cap P_j(F)$ (`brox/6259b957/research/independent/73-absolute-planes.md:9-19`; `brox/2ab6dc6e/research/independent/72-qwitt-filtered-planes.md:10-29`). By IR70 (7) / IR71 (6) (`brox/2ab6dc6e/research/independent/72-qwitt-filtered-planes.md:107-113`; `brox/6259b957/research/independent/73-absolute-planes.md:77-83`), denoting the stage-$i$ top projection by $A_i(F) = \operatorname{top} T_i(F) \subseteq L_{W,F} \otimes O_i$,
$$
E_j(F) = \sum_{i=1}^j \ell_{\mathbb{Z}_2}\!\big((L_{W,F} \otimes O_i)/A_i(F)\big), \qquad \widetilde{E}_j(F) := \frac{E_j(F)}{e_F f_F 2^j}.
$$
For any finite extension $M/K$, define the stage-$i$ normalized top ghost gain and the total depth-two normalized gain by
$$
G_i(M/K) := \frac{E_i(K) - E_{i-1}(K)}{e_0 f_0} - \frac{E_i(M) - E_{i-1}(M)}{e_M f_M} = \frac{1}{e_M}\,\ell_{C_M}\!\big(A_i(M)/A_i(K) C_M\big) \ge 0 \quad (E_0 := 0),
$$
$$
\Delta_2(M/K; W) := \widetilde{E}_2(K) - \widetilde{E}_2(M) = \frac{G_1(M/K) + G_2(M/K)}{4}.
$$
Both $G_i$ and $\Delta_2$ are additive in towers $K \subset L \subset M$. Let $v_2(\mathfrak{D}_{M/K}) = d_{M/K}/e_M$ be the normalized relative different valuation ($v_2(2) = 1$, $d_{M/K} = v_{\pi_M}(\mathfrak{D}_{M/K})$). In the Parseval degree formula $-h_2(W) - \frac{r}{2}\delta_F - \mathcal{E}_N(W/F)$ (`brox/6259b957/research/independent/73-absolute-planes.md:21, 252, 273`), nonincrease of the full degree at a dyadic place with $2^2 \parallel N$ requires $\Delta_2(M/K; W) \le \frac{r}{2} v_2(\mathfrak{D}_{M/K})$.

**Existing baseline bounds at depth $j = 2$:**
- **IR71 (18)** (`brox/6259b957/research/independent/73-absolute-planes.md:244-273`): $G_1 \le r v_2(\mathfrak{D})$ and $G_2 \le 2 r v_2(\mathfrak{D})$, giving $\Delta_2 \le \frac{3}{4} r v_2(\mathfrak{D})$ (exceeds $\frac{1}{2} r v_2(\mathfrak{D})$ by $\frac{1}{4} r v_2(\mathfrak{D})$).
- **`rounds/104/Degree.md:5-10, 66-70`** (unreviewed local proof, **unramified base $e_0 = 1$ only**): $\Delta_2 \le \frac{3}{8} r v_2(\mathfrak{D})$, leaving ramified dyadic bases ($e_0 \ge 2$) open.
- **`rounds/105/Descent.md:5-13, 45-47`** (unreviewed local proof, arbitrary ramified base): $z^{\lfloor d/2 \rfloor} A_1(M) \subseteq A_1(K) C_M$, hence $G_1 \le r \frac{\lfloor d/2 \rfloor}{e_M} \le \frac{1}{2} r v_2(\mathfrak{D})$; combining with IR71's $G_2 \le 2 r v_2(\mathfrak{D})$ yields $\Delta_2 \le \frac{5}{8} r v_2(\mathfrak{D})$, still above the Parseval threshold $\frac{1}{2} r v_2(\mathfrak{D})$.

**Relative wild depth-two tower $K \subset L \subset M$.** Consider two successive totally ramified quadratic steps:
- **Step 1 ($L/K$, $e_L = 2 e_0$, $f_L = f_0$):** $C_L = C_0[z_1]$ with relative Eisenstein polynomial
  $$
  P_1(z_1) = z_1^2 + a_1 z_1 + a_0 = 0, \qquad a_0, a_1 \in C_0, \quad v_K(a_0) = 1, \quad v_K(a_1) = v_1 \in \mathbb{Z}_{\ge 1} \cup \{\infty\}.
  $$
  Since $P_1'(z_1) = 2 z_1 + a_1$ has $v_L(2 z_1) = 2 e_0 + 1$ (odd) and $v_L(a_1) = 2 v_1$ (even or $\infty$), no valuation cancellation occurs, so
  $$
  d_1 := d_{L/K} = \min(2 v_1,\; 2 e_0 + 1), \qquad t_1 := d_1 - 1 \in \{1, 3, \dots, 2 e_0 - 1, 2 e_0\}, \qquad v_2(\mathfrak{D}_{L/K}) = \frac{d_1}{2 e_0}.
  $$
  Here $t_1$ is the unique wild ramification break ($G_{t_1} = \operatorname{Gal}(L/K) = \{1, \sigma_1\}$, $G_{t_1 + 1} = 1$).
- **Step 2 ($M/L$, $e_M = 4 e_0$, $f_M = f_0$):** $C_M = C_L[z_2]$ with relative Eisenstein polynomial
  $$
  P_2(z_2) = z_2^2 + b_1 z_2 + b_0 = 0, \qquad b_0, b_1 \in C_L, \quad v_L(b_0) = 1, \quad v_L(b_1) = v_2 \in \mathbb{Z}_{\ge 1} \cup \{\infty\},
  $$
  giving $d_2 := d_{M/L} = \min(2 v_2, 4 e_0 + 1)$, second break $t_2 = d_2 - 1$, and $v_2(\mathfrak{D}_{M/L}) = \frac{d_2}{4 e_0}$.
- **Composite tower $M/K$:** By the different tower law,
  $$
  d_{M/K} = 2 d_1 + d_2, \qquad v_2(\mathfrak{D}_{M/K}) = v_2(\mathfrak{D}_{L/K}) + v_2(\mathfrak{D}_{M/L}) = \frac{2 d_1 + d_2}{4 e_0}.
  $$
  Over an unramified base ($e_0 = 1$), any totally ramified quadratic step forces $d_1 \in \{2, 3\}$ and $v_2(\mathfrak{D}_{L/K}) \ge 1$. Over a ramified dyadic base ($e_0 \ge 2$), minimal breaks $t_1 = t_2 = 1$ ($v_1 = v_2 = 1$, $d_1 = d_2 = 2$) yield $d_{M/K} = 6$ and $v_2(\mathfrak{D}_{M/K}) = \frac{3}{2 e_0} \to 0$ as $e_0 \to \infty$.

---

## 2. Exact Depth-Two Top-Lattice Equations and the Coordinate-Free $(1+q)$-Lemma

Let $C$ be the integer ring of any finite extension of $\mathbb{Q}_2$. Permuting ambient coordinates (which preserves $M_j(C)^n$ and $E_j$), write $L_W = \operatorname{im}\binom{I_r}{B}$ with $B \in M_{m \times r}(C)$ and $\Pi = [-B\;\; I_m]$ (`brox/6259b957/research/independent/73-absolute-planes.md:171`; `brox/2ab6dc6e/research/independent/72-qwitt-filtered-planes.md:105`). Write $x^{[u]}$ for entrywise $u$-th powers and $u \odot v$ for entrywise products.

**Lemma 2.1 (Exact depth-two congruences; `local conditional deduction`).**
*Under HQ1 (`brox/main/manuscript/47-higher-ramified-qwitt.md:11-27`):*
1. *A triple $(x_0, x_1, a + b q) \in C \times C \times (C \otimes O_2)$ lies in $M_2(C)$ if and only if there exists $y_1 \in C$ such that*
   $$
   x_1 = a^2 - b^2 + 2 y_1, \qquad x_0 \equiv a^4 + b^4 + 2 y_1^2 \pmod{4 C}.
   $$
2. *Define $D_1(u) := (B u)^{[2]} - B u^{[2]}$ and $D_2(u) := (B u)^{[4]} - B u^{[4]}$ for $u \in C^r$, and $T_C(u) := (B^{[2]} - B) u^{[2]} \bmod 2 C^m$. Then $A_1(C) = \{c \in C^r : D_1(c) \equiv 0 \pmod{2 C^m}\} = \{c \in C^r : T_C(c) = 0\}$, and a top vector $a + b q \in L_W \otimes O_2 \cong C^r \oplus C^r q$ belongs to $A_2(C)$ if and only if all three conditions hold:*
   - *(C1): $D_1(a) - D_1(b) \equiv 0 \pmod{2 C^m}$ (equivalently $a - b \in A_1(C)$),*
   - *(C1b): $D_2(a) + D_2(b) \equiv 0 \pmod{2 C^m}$ (equivalently, given (C1), $(a - b)^{[2]} \in A_1(C)$, automatic for $r = 1$ but independent for $r \ge 2$),*
   - *(C2): setting $w(a,b) := \frac{D_1(a) - D_1(b)}{2} \in C^m$, there exists $y_1 \in C^r$ such that*
     $$
     v(a + b q) := \frac{D_2(a) + D_2(b)}{2} + w(a, b)^{[2]} \equiv (B^{[2]} - B) y_1^{[2]} \pmod{2 C^m}.
     $$

*Proof.*
(1) By HQ1 (`brox/main/manuscript/47-higher-ramified-qwitt.md:11-27`), $M_1(C) = \{(y_0, y_1) \in C^2 : y_0 \equiv y_1^2 \pmod{2C}\}$, $\ker(\operatorname{top}: M_2(C) \to C \otimes O_2) = V M_1(C) = 2 M_1(C) \times \{0\}$, and $\tau_2(a) + q \tau_2(b) = (a^4 + b^4, a^2 - b^2, a + b q) \in M_2(C)$ lifts $a + b q$ (as $q$ evaluates to $1$ at ghost $0$ and $-1$ at ghost $1$). Subtracting this lift shows $(x_0, x_1, a + b q) \in M_2(C)$ iff $(x_0 - a^4 - b^4, x_1 - a^2 + b^2) \in 2 M_1(C)$, which is the stated pair of equations.

(2) In chart $\binom{I_r}{B}$, $(x_0, x_1, a + b q)$ lifts in $T_2(C)$ iff there exist $x_0, x_1 \in C^r$ such that both $(x_0, x_1, a+bq)$ and $(B x_0, B x_1, Ba + Bbq)$ satisfy (1) coordinatewise. From the first $r$ coordinates, $x_1 = a^{[2]} - b^{[2]} + 2 y_1$ and $x_0 \equiv a^{[4]} + b^{[4]} + 2 y_1^{[2]} \pmod{4 C^r}$ with $y_1 \in C^r$ arbitrary. Substituting into the bottom $m$ coordinates:
- Ghost 1 requires $B x_1 - ((Ba)^{[2]} - (Bb)^{[2]}) = 2 B y_1 - (D_1(a) - D_1(b)) \in 2 C^m$, which is (C1), yielding $y_1' = B y_1 - w(a, b) \in C^m$.
- Since $D_1(u) \equiv (B^{[2]} - B) u^{[2]} \pmod{2 C^m}$ (cross terms carry factor $2$), (C1) reads $(B^{[2]} - B)(a - b)^{[2]} \equiv 0 \pmod{2 C^m}$, i.e., $c := a - b \in A_1(C)$.
- Ghost 0 requires $B x_0 - ((Ba)^{[4]} + (Bb)^{[4]}) \equiv 2 (y_1')^{[2]} \pmod{4 C^m}$. Using $(y_1')^{[2]} \equiv (B y_1)^{[2]} + w(a, b)^{[2]} \pmod{2 C^m}$ and $(B y_1)^{[2]} - B y_1^{[2]} \equiv (B^{[2]} - B) y_1^{[2]} \pmod{2 C^m}$, this becomes
  $$
  -(D_2(a) + D_2(b)) \equiv 2(B^{[2]} - B) y_1^{[2]} + 2 w(a,b)^{[2]} \pmod{4 C^m}.
  $$
  Reducing mod $2$ gives (C1b). Given (C1), $(Bc)^{[2]} \equiv B c^{[2]} \pmod 2$, so squaring gives $(Bc)^{[4]} \equiv (B c^{[2]})^{[2]} \equiv B^{[2]} c^{[4]} \pmod 2$, hence $D_2(a) + D_2(b) \equiv D_2(c) \equiv (B^{[2]} - B) c^{[4]} \pmod 2$, i.e. $c^{[2]} \in A_1(C)$. Dividing the mod-$4$ congruence by $2$ (with $-2u \equiv +2u \pmod 4$) gives (C2). $\square$

**Lemma 2.2 (Additivity of the obstruction $v$; `local conditional deduction`).**
*On the $C$-submodule $S_0 := \{x = a + b q \in (C \otimes O_2)^r : \text{(C1) and (C1b) hold}\}$, the map $x \mapsto v(x) \bmod \operatorname{im}(T_C)$ into $(C/2C)^m/\operatorname{im}(T_C)$ is $\mathbb{F}_2$-linear with kernel $A_2(C)$.*

*Proof.* For $u, u' \in C^r$, $D_1(u+u') - D_1(u) - D_1(u') = 2 P(u, u')$ exactly in $C^m$, where $P(u, u') := (B u) \odot (B u') - B(u \odot u')$. Thus for $x = a + bq, x' = a' + b'q \in S_0$, dividing by $2$ incurs no carry:
$$
w(x+x') = w(x) + w(x') + P(a, a') - P(b, b') \quad \text{in } C^m,
$$
so $w(x+x')^{[2]} \equiv w(x)^{[2]} + w(x')^{[2]} + P(a, a')^{[2]} + P(b, b')^{[2]} \pmod{2 C^m}$. Meanwhile, $(U+U')^{[4]} - U^{[4]} - (U')^{[4]} \equiv 6 U^{[2]} \odot (U')^{[2]} \pmod{4 C^m}$, so dividing $(D_2(a+a') + D_2(b+b')) - (D_2(a) + D_2(b)) - (D_2(a') + D_2(b'))$ by $2$ and reducing mod $2$ yields
$$
\big((Ba)^{[2]} \odot (Ba')^{[2]} - B(a^{[2]} \odot (a')^{[2]})\big) + \big((Bb)^{[2]} \odot (Bb')^{[2]} - B(b^{[2]} \odot (b')^{[2]})\big) \pmod{2 C^m}.
$$
Adding $P(a,a')^{[2]} + P(b,b')^{[2]} \equiv \big((Ba)^{[2]} \odot (Ba')^{[2]} + (B(a \odot a'))^{[2]}\big) + \big((Bb)^{[2]} \odot (Bb')^{[2]} + (B(b \odot b'))^{[2]}\big) \pmod{2 C^m}$ cancels the $(Ba)^{[2]}\odot(Ba')^{[2]}$ and $(Bb)^{[2]}\odot(Bb')^{[2]}$ terms, leaving
$$
v(x + x') - v(x) - v(x') \equiv T_C(a \odot a') + T_C(b \odot b') \in \operatorname{im}(T_C).
$$
By Lemma 2.1(2), $v(x) \in \operatorname{im}(T_C) \iff x \in A_2(C)$. $\square$

**Lemma 2.3 (Coordinate-free $(1+q)$-inclusion and $(1+q)$-filtration; `local conditional deduction`).**
*For every dyadic integer ring $C$ and every plane $W$:*
1. *If $(x_0, x) \in T_1(C)$, then $(0, 2 x_0, (1+q) x) \in T_2(C)$. Consequently $(1+q) A_1(C) \subseteq A_2(C)$.*
2. *For any finite extension $M/K$ with relative different exponent $d = d_{M/K}$ and uniformizer $z$ of $C_M$, combining (1) with `rounds/105/Descent.md:7` ($z^{\lfloor d/2 \rfloor} A_1(M) \subseteq A_1(K) C_M$) gives*
   $$
   z^{\lfloor d/2 \rfloor} (1 + q) A_2(M) \subseteq A_2(K) C_M.
   $$
3. *Setting $A_2^{\mathrm{sub}}(C) := A_2(C) \cap (1+q)(L_W \otimes O_2)$ and $A_2^{\mathrm{quot}}(C) := \operatorname{im}(A_2(C) \to L_W / 2 L_W,\; a + b q \mapsto a - b \bmod 2)$ yields an exact decomposition*
   $$
   E_2(C) - E_1(C) = E_2^{\mathrm{sub}}(C) + E_2^{\mathrm{quot}}(C), \qquad G_2(M/K) = G_2^{\mathrm{sub}}(M/K) + G_2^{\mathrm{quot}}(M/K),
   $$
   *with $A_2^{\mathrm{sub}}(C)/(1+q) = \{a \in C^r : (T_C(a))^{[2]} \in \operatorname{im}(T_C)\}$.*

*Proof.*
(1) For each coordinate $u$ with $u_0 \equiv u^2 \pmod{2C}$, we have $(1+q)\tau_2(u) = (2 u^4, 0, (1+q)u) \in M_2(C)$ and $V\tau_1(u_0) = (2 u_0^2, 2 u_0, 0) \in M_2(C)$, whose sum is $(2(u^4 + u_0^2), 2 u_0, (1+q) u) \in M_2(C)$. Since $u_0 \equiv u^2 \pmod{2C}$ implies $u_0^2 \equiv u^4 \pmod{4C}$, we have $(u^4 + u_0^2)/2 \in C$, so subtracting $V^2((u^4+u_0^2)/2) = (2(u^4+u_0^2), 0, 0) \in M_2(C)$ gives $(0, 2 u_0, (1+q) u) \in M_2(C)$. Since $0, 2 x_0 \in L_W$ and $(1+q) x \in L_W \otimes O_2$, $(0, 2 x_0, (1+q) x) \in T_2(C)$.
(2) For $a + b q \in A_2(M)$, $(1+q)(a+bq) = (a-b)(1+q) + 2 b q$ with $a - b \in A_1(M)$ (by Lemma 2.1(2)) and $2 b q = -(q^2-1) b q \in A_2(K) C_M$. Multiplying by $z^{\lfloor d/2 \rfloor}$ lands in $A_1(K) C_M (1+q) + A_2(K) C_M \subseteq A_2(K) C_M$ by (1).
(3) In $O_2 = \mathbb{Z}_2[q]/(q^2+1)$, $(1+q)^2 = 2q$ and $\ker(a+bq \mapsto a-b \bmod 2) = (1+q) O_2$; intersecting with $A_2(C)$ gives the exact length split. For $x = a(1+q)$, (C1) and (C1b) hold trivially with $w = 0$, and $(B^{[4]}-B) a^{[4]} = (B^{[4]}-B^{[2]}) a^{[4]} + (B^{[2]}-B)(a^{[2]})^{[2]}$; replacing $y_1$ by $y_1 + a^{[2]}$ in (C2) turns $(B^{[4]}-B) a^{[4]} \equiv T_C(y_1)$ into $(T_C(a))^{[2]} \in \operatorname{im}(T_C)$. $\square$

---

## 3. Main Theorems: Sharp Depth-Two Bounds for Quadratic Steps and Wild $2$-Towers

**Theorem 3.1 (Sharp Depth-Two Quadratic-Step Bound over Arbitrary Ramified Dyadic Bases; `local conditional deduction`).**
*Let $K/\mathbb{Q}_2$ be any finite extension ($e_0 \ge 1$, $f_0 \ge 1$), $W \subset K^n$ any rank-$r$ plane, and $L/K$ any quadratic extension with relative different exponent $d = d_{L/K}$. Under HQ1, IR70, and IR71:*
1. *If $L/K$ is unramified ($d = 0$), then $G_1(L/K) = G_2(L/K) = \Delta_2(L/K; W) = 0$.*
2. *If $L/K$ is totally ramified ($e_L = 2 e_0$, $f_L = f_0$, $z^2 + a_1 z + a_0 = 0$ Eisenstein over $C_0$ with $v_K(a_0) = 1$, $v_K(a_1) = v \in \mathbb{Z}_{\ge 1} \cup \{\infty\}$, $d = \min(2 v, 2 e_0 + 1)$), let $Q_i := A_i(L)/A_i(K) C_L$ ($i = 1, 2$) and let $\bar{\alpha}_i : Q_i \to (C_0 \otimes O_i)^r / A_i(K)$ be the $C_0$-linear map sending $x_0 + z x_1 \mapsto x_1 \bmod A_i(K)$. Then:*
   - *(a) **Stage-1 sharp quadratic bound:** $\ker(\bar{\alpha}_1) = 0$ and $\pi_0^{\lfloor (d+2)/4 \rfloor} \operatorname{im}(\bar{\alpha}_1) = 0$, hence*
     $$
     e_L G_1(L/K) = \ell_{C_L}(Q_1) \le r \left\lfloor \frac{d + 2}{4} \right\rfloor.
     $$
   - *(b) **Stage-2 kernel/image bounds:** $\ell_{C_0}(\ker \bar{\alpha}_2) \le r \lfloor d/4 \rfloor$ and $\pi_0^{\lfloor d/2 \rfloor} \operatorname{im}(\bar{\alpha}_2) = 0$, hence $\ell_{C_0}(\operatorname{im} \bar{\alpha}_2) \le 2 r \lfloor d/2 \rfloor$ and*
     $$
     e_L G_2(L/K) = \ell_{C_0}(\ker \bar{\alpha}_2) + \ell_{C_0}(\operatorname{im} \bar{\alpha}_2) \le r \left\lfloor \frac{d}{4} \right\rfloor + 2 r \left\lfloor \frac{d}{2} \right\rfloor.
     $$
     *In particular, for minimal ramification break $t = 1$ ($v = 1$, $d = 2$), $\ker(\bar{\alpha}_2) = 0$ and $G_2(L/K) \le r v_2(\mathfrak{D}_{L/K})$.*
   - *(c) **Combined sharp depth-two bound:** Using the exact integer identity $\lfloor (d+2)/4 \rfloor + \lfloor d/4 \rfloor = \lfloor d/2 \rfloor$,*
     $$
     4 e_L \Delta_2(L/K; W) = e_L \big(G_1(L/K) + G_2(L/K)\big) \le 3 r \left\lfloor \frac{d}{2} \right\rfloor \le \frac{3}{2} r d,
     $$
     *and therefore*
     $$
     0 \le \Delta_2(L/K; W) \le \frac{3 \lfloor d/2 \rfloor}{4 e_L}\, r \le \frac{3}{8}\, r\, v_2(\mathfrak{D}_{L/K}).
     $$

*Proof.*
(1) Unramified invariance follows directly from IR71 (18) with $v_2(\mathfrak{D}_{L/K}) = 0$ (`brox/6259b957/research/independent/73-absolute-planes.md:247-250`).

(2) Assume $L/K$ is totally ramified. Since $\kappa_L = \kappa_0$, every finite-length $C_L$-module $N$ satisfies $\ell_{C_L}(N) = \ell_{C_0}(N) = f_0^{-1} \dim_{\mathbb{F}_2}(N)$ whenever $2 N = 0$. Write $m_0 := \min(v, e_0) = \lfloor d / 2 \rfloor$. (Check: for $v \le e_0$, $d = 2v$ gives $\lfloor d/2 \rfloor = v$; for $v > e_0$, $d = 2 e_0 + 1$ gives $\lfloor d/2 \rfloor = e_0$.) Also note $\lfloor m_0 / 2 \rfloor = \lfloor d / 4 \rfloor$ and $\lceil m_0 / 2 \rceil = \lfloor (d + 2) / 4 \rfloor$ for every integer $d \ge 0$.

*Proof of (a).* Since $C_L = C_0 \oplus z C_0$, $A_1(K) C_L = A_1(K) \oplus z A_1(K)$, so $\bar{\alpha}_1$ is well-defined and $C_0$-linear. If $x = x_0 + z x_1 \in A_1(L)$ has $x_1 \in A_1(K)$, then $x_0 = x - z x_1 \in A_1(L) \cap C_0^r$; since $(B^{[2]} - B) x_0^{[2]} \in C_0^m \cap 2 C_L^m = 2 C_0^m$, we get $x_0 \in A_1(K)$, so $\ker(\bar{\alpha}_1) = 0$. For any $x = x_0 + z x_1 \in A_1(L)$, using $z^2 = -a_0 - a_1 z$ gives
$$
0 \equiv (B^{[2]} - B)(x_0 + z x_1)^{[2]} \equiv (B^{[2]} - B)(x_0^{[2]} - a_0 x_1^{[2]}) - z\, a_1 (B^{[2]} - B) x_1^{[2]} \pmod{2 C_L^m}.
$$
Reading the $z$-component in $C_L/2 C_L = (C_0/2 C_0) \oplus z(C_0/2 C_0)$ gives $a_1 (B^{[2]} - B) x_1^{[2]} \equiv 0 \pmod{2 C_0^m}$. Hence $v_K((B^{[2]} - B) x_1^{[2]}) \ge e_0 - m_0$ (trivially $\ge 0$ if $v > e_0$, and $\ge e_0 - v$ if $v \le e_0$). Put $s_1 := \lceil m_0 / 2 \rceil = \lfloor (d+2)/4 \rfloor$. Then $2 s_1 \ge m_0$, so
$$
v_K\!\big((B^{[2]} - B)(\pi_0^{s_1} x_1)^{[2]}\big) = 2 s_1 + v_K\!\big((B^{[2]} - B) x_1^{[2]}\big) \ge e_0,
$$
whence $\pi_0^{s_1} x_1 \in A_1(K)$. Because $C_0$ is a DVR, the $\pi_0^{s_1}$-torsion of the $r$-generated module $C_0^r / A_1(K)$ has $C_0$-length at most $r s_1$. Thus $\ell_{C_L}(Q_1) = \ell_{C_0}(\operatorname{im} \bar{\alpha}_1) \le r \lfloor (d+2)/4 \rfloor$.

*Proof of (b).* From the exact sequence $0 \to \ker(\bar{\alpha}_2) \to Q_2 \to \operatorname{im}(\bar{\alpha}_2) \to 0$, we have $\ell_{C_L}(Q_2) = \ell_{C_0}(\ker \bar{\alpha}_2) + \ell_{C_0}(\operatorname{im} \bar{\alpha}_2)$.

First bound $\operatorname{im}(\bar{\alpha}_2)$. Let $x = x_0 + z x_1 \in A_2(L)$ and let $\sigma \in \operatorname{Gal}(L/K)$ be the nontrivial automorphism ($\sigma(z) = -z - a_1$). Because $W$ is defined over $K$, $\sigma$ preserves $T_2(L)$, and any lift $\tilde{x} \in T_2(L)$ of $x$ satisfies $\tilde{x} + \sigma(\tilde{x}) \in T_2(L) \cap (C_0 \times C_0 \times (C_0 \otimes O_2))^n = T_2(K)$ (by Lemma 2.1(1): $2 y_1 = x_1 - a^2 + b^2 \in C_0 \cap 2 C_L = 2 C_0$ forces $y_1 \in C_0$, and then $x_0 - a^4 - b^4 - 2 y_1^2 \in C_0 \cap 4 C_L = 4 C_0$; cf. `brox/6259b957/research/independent/73-absolute-planes.md:262`). Passing to top ghosts yields
$$
\operatorname{Tr}_{L/K}(x) = 2 x_0 - a_1 x_1 \in A_2(K).
$$
Since $2(C_0 \otimes O_2)^r = -(q^2 - 1)(C_0 \otimes O_2)^r \subseteq A_2(K)$ (`brox/2ab6dc6e/research/independent/72-qwitt-filtered-planes.md:115`), we have $2 x_0 \in A_2(K)$ and $2 x_1 \in A_2(K)$, so both $a_1 x_1 \in A_2(K)$ and $2 x_1 \in A_2(K)$. As $(a_1, 2) = (\pi_0^{m_0})$ in $C_0$, we obtain $\pi_0^{\lfloor d/2 \rfloor} x_1 \in A_2(K)$. Since $(C_0 \otimes O_2)^r \cong C_0^{2r}$ has rank $2 r$ over the DVR $C_0$, $\ell_{C_0}(\operatorname{im} \bar{\alpha}_2) \le 2 r \lfloor d / 2 \rfloor$.

Next bound $\ker(\bar{\alpha}_2) = K_0^* / A_2(K)$, where $K_0^* := A_2(L) \cap (C_0 \otimes O_2)^r$. Let $x = a + b q \in K_0^*$ ($a, b \in C_0^r$). By Lemma 2.1(2) over $C_L$ and $2 C_L \cap C_0 = 2 C_0$, both (C1) and (C1b) hold over $C_0$, so $w(a,b) \in C_0^m$ and $v(x) \in C_0^m$. Condition (C2) over $C_L$ provides $y_1 = u_0 + z u_1 \in C_L^r$ ($u_0, u_1 \in C_0^r$) such that
$$
v(x) \equiv (B^{[2]} - B)(u_0^{[2]} - a_0 u_1^{[2]}) - z\, a_1 (B^{[2]} - B) u_1^{[2]} \pmod{2 C_L^m}.
$$
Separating the $1$- and $z$-components modulo $2 C_0^m$ gives
$$
v(x) \equiv T_{C_0}(u_0) - a_0 T_{C_0}(u_1) \pmod{2 C_0^m}, \qquad a_1 T_{C_0}(u_1) \equiv 0 \pmod{2 C_0^m}.
$$
Define the $C_0$-submodules $U_0 \subseteq U_1 \subseteq (C_0/2C_0)^r$ by
$$
U_1 := \{u_1 \in (C_0/2C_0)^r : a_1 T_{C_0}(u_1) = 0\}, \qquad U_0 := \{u_1 \in (C_0/2C_0)^r : a_0 T_{C_0}(u_1) = 0\}
$$
(both are $C_0$-submodules since $T_{C_0}(\lambda u) = \lambda^2 T_{C_0}(u)$, and $U_0 \subseteq U_1$ since $v_K(a_0) = 1 \le v = v_K(a_1)$). Let $\Phi : U_1 \to (C_0/2C_0)^m/\operatorname{im}(T_{C_0})$ be the $\mathbb{F}_2$-linear map $u_1 \mapsto a_0 T_{C_0}(u_1) \bmod \operatorname{im}(T_{C_0})$. Clearly $U_0 \subseteq \ker(\Phi)$. By Lemma 2.2, $v$ induces an injective $\mathbb{F}_2$-linear map $K_0^*/A_2(K) \hookrightarrow \operatorname{im}(\Phi)$, whence
$$
\ell_{C_0}(\ker \bar{\alpha}_2) = \frac{1}{f_0} \dim_{\mathbb{F}_2}(K_0^*/A_2(K)) \le \frac{1}{f_0} \dim_{\mathbb{F}_2}(U_1/U_0) = \ell_{C_0}(U_1/U_0).
$$
Set $k := \lfloor d/4 \rfloor = \lfloor m_0 / 2 \rfloor$. For any $u_1 \in U_1$, $v_K(T_{C_0}(u_1)) \ge e_0 - m_0$, so
$$
v_K\!\big(a_0 T_{C_0}(\pi_0^k u_1)\big) = 1 + 2 k + v_K(T_{C_0}(u_1)) \ge 1 + (m_0 - 1) + (e_0 - m_0) = e_0,
$$
hence $\pi_0^k U_1 \subseteq U_0$. Because $U_1/U_0$ is a subquotient of $(C_0/2C_0)^r$ over the DVR $C_0$, it is generated by at most $r$ elements and annihilated by $\pi_0^{\lfloor d/4 \rfloor}$, giving $\ell_{C_0}(U_1/U_0) \le r \lfloor d/4 \rfloor$.

*Proof of (c).* Adding (a) and (b) and applying $\lfloor (d+2)/4 \rfloor + \lfloor d/4 \rfloor = \lfloor d/2 \rfloor$ (verified identically on $d \bmod 4 \in \{0, 1, 2, 3\}$) gives $e_L(G_1 + G_2) \le 3 r \lfloor d/2 \rfloor \le \frac{3}{2} r d$. Dividing by $4 e_L$ gives $\Delta_2(L/K; W) \le \frac{3 \lfloor d/2 \rfloor}{4 e_L} r \le \frac{3}{8} r v_2(\mathfrak{D}_{L/K})$. $\square$

**Theorem 3.2 (Depth-Two Relative Wild Tower Bound and Parseval Nonincrease; `local conditional deduction`).**
*Let $K = K_0 \subset K_1 \subset \dots \subset K_h = M$ be any tower of dyadic local fields over an arbitrary ramified base $K$ ($e_0 \ge 1$) in which every step $K_s/K_{s-1}$ is quadratic or unramified. In particular, for any depth-two relative wild tower $M/L/K$ ($[L:K] = [M:L] = 2$, $d_1 = d_{L/K}$, $d_2 = d_{M/L}$, $d_{M/K} = 2 d_1 + d_2$, $e_M = 4 e_0$) and any fixed rank-$r$ plane $W \subset K^n$:*
$$
0 \le \Delta_2(M/K; W) \le \frac{3\big(2\lfloor d_1/2 \rfloor + \lfloor d_2/2 \rfloor\big)}{4 e_M}\, r \le \frac{3}{8}\, r\, v_2(\mathfrak{D}_{M/K}).
$$
*Consequently:*
1. *This strictly halves IR71 (18)'s depth-two coefficient $\frac{3}{4}$ (`brox/6259b957/research/independent/73-absolute-planes.md:247-250`) and strictly beats the $\frac{5}{8}$ bound of `rounds/105/Descent.md:11-13`.*
2. *In the Parseval degree formula (`brox/6259b957/research/independent/73-absolute-planes.md:21, 273`), the full degree cannot increase at depth $j = 2$ across any such $2$-tower over any ramified dyadic base, with strict local discriminant surplus at least $\frac{1}{8} r\, v_2(\mathfrak{D}_{M/K}) \log 2$.*
3. *For minimal-break towers ($d_1 = d_2 = 2$, $d_{M/K} = 6$, $v_2(\mathfrak{D}_{M/K}) = \frac{3}{2 e_0}$), the stage-two gain itself satisfies $G_2(M/K) \le r v_2(\mathfrak{D}_{M/K})$.*
4. *For rank $r = 1$, after any totally ramified quadratic step $L/K$, the second step satisfies $G_1(M/L) = 0$ identically.*

*Proof.* Items (1)–(3) follow immediately from Theorem 3.1 by additivity $\Delta_2(M/K) = \sum_s \Delta_2(K_s/K_{s-1})$, $G_2(M/K) = \sum_s G_2(K_s/K_{s-1})$, and $v_2(\mathfrak{D}_{M/K}) = \sum_s v_2(\mathfrak{D}_{K_s/K_{s-1}})$. For (4), when $r = 1$ the condition $D_1(c) \equiv 0 \pmod{2 C}$ is simply $\mu_B + 2 v(c) \ge e$ where $\mu_B = \min_j v(B_j^2 - B_j) \in \mathbb{Z}_{\ge 0} \cup \{\infty\}$. If $\mu_B(K) \ge e_0$, then $A_1(K) = C_0$, $A_1(L) = C_L$, $A_1(M) = C_M$, so $G_1(M/L) = 0$. Otherwise $0 \le \mu_B(K) < e_0$, and because $B_j \in C_0$, both $\mu_B(L) = 2 \mu_B(K)$ and $e_L = 2 e_0$ are even; hence the threshold $\lceil (e_L - \mu_B(L))/2 \rceil = e_0 - \mu_B(K)$ scales without rounding to $\lceil (e_M - \mu_B(M))/2 \rceil = 2(e_0 - \mu_B(K))$ in a totally ramified step $M/L$ (while unramified steps have $G_1 = 0$ by Theorem 3.1(1)), giving $A_1(M) = A_1(L) C_M$ and $G_1(M/L) = 0$. $\square$

---

## 4. Sharpness Witnesses and Exact Refutation of Naive Extrapolations

Every statement in this section is verified by exact zero-float arithmetic in `heavy/WildTower/WildTower.py` (`experiment` / `local conditional deduction`).

### 4.1 Exact Attaining Families

| Target bound | Witness family ($K$, $L/K$ or $M/L/K$, $W$) | Exact invariants |
|---|---|---|
| $\Delta_2 = \frac{3}{8} r v_2(\mathfrak{D})$ (ramified base, non-unramified plane) | $K = \mathbb{Q}_2(w, \pi_0)$ ($f_0 = 2$, $\pi_0^{e_0} = 2$, $e_0 \in \{3, 5\}$), $z_1^2 + \pi_0 z_1 + \pi_0 = 0$ ($d_1 = 2$), $B = \binom{\pi_0^{e_0-1}}{w}$ ($r=1$) and $B^{\oplus 2}$ ($r=2$) | $e_0 = 3$: $E_K=(4,10) \to E_L=(6,14)$, $G_1 = \frac{1}{2} v_2(\mathfrak{D})$, $G_2 = v_2(\mathfrak{D})$, $\Delta_2 = \frac{3}{8} v_2(\mathfrak{D})$; $e_0 = 5$: $E_K=(6,14) \to E_L=(10,22)$ |
| $\Delta_2 = \frac{3}{8} r v_2(\mathfrak{D})$ (ramified base, orbit line) | $K = \mathbb{Q}_2(w, \pi_0)$ ($f_0 = 3$, $\pi_0^3 = 2$), $z_1^2 + \pi_0 z_1 + \pi_0 = 0$ ($d_1 = 2$), $B = \binom{w}{w^2}$ | $E_K=(6,18) \to E_L=(9,27)$, $G_1 = \frac{1}{6} = \frac{1}{2} v_2(\mathfrak{D})$, $G_2 = \frac{1}{3} = v_2(\mathfrak{D})$, $\Delta_2 = \frac{1}{8} = \frac{3}{8} v_2(\mathfrak{D})$ |
| Simultaneous $G_2 = r v_2(\mathfrak{D})$ across $L/K$, $M/L$, and $M/K$ | $K = \mathbb{Q}_2(\pi_0)$ ($\pi_0^{e_0} = 2$), $z_1^2 + \pi_0^{v_1} z_1 + \pi_0 = 0$, $z_2^2 + z_1^{v_2} z_2 + z_1 = 0$, $W = \langle(1, \pi_0)\rangle$ for $(e_0,v_1,v_2) \in \{(5,1,1),(5,1,2),(7,1,1),(7,1,2),(7,1,3),(7,2,1)\}$ | For $(5,1,1)$: $E_K=(2,7)$, $E_L=(4,12)$, $E_M=(8,22)$; $G_2(L/K)=v_2(\mathfrak{D}_{L/K})=\frac{1}{5}$, $G_2(M/L)=v_2(\mathfrak{D}_{M/L})=\frac{1}{10}$, $G_2(M/K)=v_2(\mathfrak{D}_{M/K})=\frac{3}{10}$ |
| Kernel bound $\ell_{C_0}(\ker\bar{\alpha}_2) = r \lfloor d/4 \rfloor$ and $e_L G_2 = d$ | $K = \mathbb{Q}_2(\pi_0)$ ($\pi_0^{17} = 2$), $z_1^2 + \pi_0^v z_1 + \pi_0 = 0$ ($v = 1,\dots,6$, $d = 2v$), $W = \langle(1, \pi_0)\rangle$ | Exact $\ell(\ker\bar{\alpha}_2) = \lfloor v/2 \rfloor = \lfloor d/4 \rfloor$, $\ell(\operatorname{im}\bar{\alpha}_2) = 2v - \lfloor v/2 \rfloor$, $Q_2 \cong C_L/(z_1^{2v-\lfloor v/2 \rfloor}) \oplus C_L/(z_1^{\lfloor v/2 \rfloor})$ |
| Stage-1 bound $e_L G_1 = r \lfloor (d+2)/4 \rfloor$ (strictly half of `rounds/105/Descent.md:7` for $4 \mid d$) | $d = 2$: $e_0 = 2, y = \pi_0$ ($g_1 = 1$); $d \in \{4, 8\}$: $e_0 = 5, f_0 = 2, r = 2, B = [w,\; \pi_0 w]$, $v \in \{2, 4\}$ | $v = 2$ ($d=4$): $g_1 = 2 = 2\lfloor 6/4 \rfloor < 4$; $v = 4$ ($d=8$): $g_1 = 4 = 2\lfloor 10/4 \rfloor < 8$ |
| Nonzero $G_1$ at both tower steps ($r = 2$) | $K = \mathbb{Q}_2(w, \pi_0)$ ($f_0 = 2$, $\pi_0^3 = 2$), $d_1 = d_2 = 2$, $B = [w,\; \pi_0 w]$ | $E_1/f_0$: $3 \to 5 \to 9$, giving $e_L G_1(L/K) = 1$ and $e_M G_1(M/L) = 1$ (contrasting with Theorem 3.2(4) for $r=1$) |

### 4.2 Genuine Counterexamples to Three Naive Extrapolations

1. **Failure of stage-two elementary-divisor halving $z^{\lfloor d/2 \rfloor} A_2(M) \subseteq A_2(K) C_M$ (`local conditional deduction` / `experiment`):**
   Unlike stage 1 (`rounds/105/Descent.md:7`), $A_2(M)/A_2(K) C_M$ is **not** annihilated by $z^{\lfloor d/2 \rfloor}$:
   - *Wild quadratic ($d = 2$):* $K = \mathbb{Q}_2(\pi_0)$ ($\pi_0^3 = 2$), $L: z_1^2 + \pi_0 z_1 + \pi_0 = 0$, $W = \langle(1, \pi_0)\rangle$ gives $A_2(L)/A_2(K) C_L \cong C_L/(z_1^2)$ (annihilator $2 = d > 1 = \lfloor d/2 \rfloor$).
   - *Higher-break wild quadratic ($d = 12$):* $e_0 = 17$, $v = 6$, $W = \langle(1, \pi_0)\rangle$ gives $Q_2 \cong C_L/(z_1^9) \oplus C_L/(z_1^3)$ ($9 > 6 = \lfloor d/2 \rfloor$).
   - *Depth-two wild tower ($d_{M/K} = 6$):* $K = \mathbb{Q}_2(w, \pi_0)$ ($f_0 = 2, \pi_0^3 = 2$), $d_1 = d_2 = 2$, $B = \binom{\pi_0^2}{w}$ gives $Q_2(M/K) \cong C_M/(z_2^4) \oplus C_M/(z_2)$ ($4 > 3 = \lfloor d_{M/K}/2 \rfloor$).
   - *Tame cubic ($d = 2$):* $K = \mathbb{Q}_2(\sqrt{2})$, $L = K(\pi_0^{1/3})$, $W = \langle(1, 1 + 2\pi_0)\rangle$ has $E_1(K) = E_1(L) = 0$ and $A_2(L)/A_2(K) C_L \cong C_L/(z_1^2)$ ($2 > 1$), arising directly from the fourth-power equation $\pi_0 (a+b)^4 \equiv 0 \pmod 2$.
   - *Structural diagnosis:* Stage 2 combines fourth powers $a^{[4]}$ with quadratic carries $w(a,b)^{[2]}$; a single cyclic summand of $Q_2$ can attain exponent up to $d - \lfloor d/4 \rfloor$ (and $d$ at $d = 2$). The valid replacement at stage 2 is $z^{\lfloor d/2 \rfloor}(1+q) A_2(M) \subseteq A_2(K) C_M$ (Lemma 2.3(2)) together with the combined length bound of Theorem 3.1.
2. **Failure of separate $\frac{r}{2} v_2(\mathfrak{D})$ bounds on $G_2^{\mathrm{sub}}$ and $G_2^{\mathrm{quot}}$ (`experiment`):**
   - $G_2^{\mathrm{quot}}$ attains $1 \cdot r v_2(\mathfrak{D})$ on the tame cubic $e_0 = 2, y = 1+2\pi_0, z_1^3 = \pi_0$ ($b = 3, d = 2, g_{\mathrm{sub}} = 0, g_{\mathrm{quot}} = 2$) and $\frac{3}{4} r v_2(\mathfrak{D})$ on the wild quadratic $e_0 = 17, v = 6, y = \pi_0$ ($d = 12, g_{\mathrm{sub}} = 3, g_{\mathrm{quot}} = 9$). (On the wild quadratic $e_0 = 3, y = \pi_0, d = 2$, total $G_2 = 1 \cdot r v_2(\mathfrak{D})$ splits evenly as $g_{\mathrm{sub}} = 1, g_{\mathrm{quot}} = 1$, i.e., $G_2^{\mathrm{quot}} = \frac{1}{2} r v_2(\mathfrak{D})$.)
   - $G_2^{\mathrm{sub}}$ attains $1 \cdot r v_2(\mathfrak{D})$ on $e_0 = 5, f_0 = 2, B = \binom{\pi_0^4}{w}, b = 3, d = 2$ ($g_{\mathrm{sub}} = 2, g_{\mathrm{quot}} = 0$) and $\frac{3}{4} r v_2(\mathfrak{D})$ on the wild quartic $z^4 + \pi_0 z + \pi_0 = 0$ ($d = 4, g_{\mathrm{sub}} = 3, g_{\mathrm{quot}} = 1$, elementary divisors $[3, 1]$).
   - Thus no proof of $G_2 \le r v_2(\mathfrak{D})$ can succeed by bounding $G_2^{\mathrm{sub}}$ and $G_2^{\mathrm{quot}}$ independently by $\frac{r}{2} v_2(\mathfrak{D})$.
3. **Failure of IR71a's unramified different floor $v_2(\mathfrak{D}_{M/K}) \ge k$ when applied naively to relative extensions over a ramified base (Section 5 below).**

---

## 5. Explicit Comparison with IR71a (`brox/6259b957/research/independent/73a-qwitt-different.md`) Over Ramified Dyadic Bases

Take $l = 3$, $K_0 = \mathbb{Q}_2(w)$ ($f_0 = 3$, $w^3 + w + 1 = 0$), and the IR71a orbit hyperplane $W = \ker(w, w^2, -1) \subset K_0^3$ ($r = 2, m = 1$, chart $B = [w,\; w^2]$; `brox/6259b957/research/independent/73a-qwitt-different.md:7-16`). At depth $j = 2$, $J = 2$, $k = w(2) = 2$, and IR71a Theorem 1 (`brox/6259b957/research/independent/73a-qwitt-different.md:18-33`) gives the absolute minimum $\widetilde{E}_2 = 2^{-2} + 2^{-4} = \frac{5}{16}$, attained over $K_0$ iff $4 \mid e_M$ and $v_2(u_b) + \nu_2(b) \ge 1$ for all $1 \le b < e_M$ (i.e., $2 \mid u_b$ for all odd $b$), forcing absolute different $v_2(\mathfrak{D}_{M/K_0}) \ge 2$.

Over a **ramified dyadic base $K/K_0$ with $e_0 = 2$**, the relative different budget splits sharply by the base Eisenstein coefficients ($v_2(\mathfrak{D}_{M/K_0}) = v_2(\mathfrak{D}_{K/K_0}) + v_2(\mathfrak{D}_{M/K})$):
- **$K_{\mathrm{pure}}: \pi_0^2 = 2$** ($v_2(\mathfrak{D}_{K/K_0}) = \frac{3}{2}$, $\widetilde{E}_2(K_{\mathrm{pure}}) = \frac{3}{8}$):
  The minimal-break step $L/K_{\mathrm{pure}}: z_1^2 + \pi_0 z_1 + \pi_0 = 0$ ($d_1 = 2$, $v_2(\mathfrak{D}_{L/K}) = \frac{1}{2}$) has $z_1^4 = 2(1 + 2 z_1 + z_1^2)$, satisfying IR71a (2) with $v_2(\mathfrak{D}_{L/K_0}) = \frac{3}{2} + \frac{1}{2} = 2$, and **attains $\widetilde{E}_2(L) = \frac{5}{16}$** with relative different $\frac{1}{2} < k = 2$ (prepaid by $K_{\mathrm{pure}}$).
- **$K_{\mathrm{eisen}}: \pi_0^2 + 2 \pi_0 + 2 = 0$** ($v_2(\mathfrak{D}_{K/K_0}) = 1$, $\widetilde{E}_2(K_{\mathrm{eisen}}) = \frac{3}{8}$):
  The same minimal-break step $L/K_{\mathrm{eisen}}: z_1^2 + \pi_0 z_1 + \pi_0 = 0$ ($d_1 = 2$, $v_2(\mathfrak{D}_{L/K}) = \frac{1}{2}$, $e_L = 4$) has $z_1^4 \equiv 2(1 + z_1^3) \pmod 4$, **failing** IR71a (2) at odd exponent $b = 3$ with $v_2(\mathfrak{D}_{L/K_0}) = \frac{3}{2} < 2$, and achieves **zero gain** ($\widetilde{E}_2(L) = \frac{3}{8}$, $\Delta_2(L/K) = 0$). Continuing to a depth-two wild tower $K_{\mathrm{eisen}} \subset L \subset M$ ($e_M = 8$):
  - $M_{d_2=2}$ ($z_2^2 + z_1 z_2 + z_1 = 0$, $v_2(\mathfrak{D}_{M/L}) = \frac{1}{4}$, $v_2(\mathfrak{D}_{M/K}) = \frac{3}{4}$, $v_2(\mathfrak{D}_{M/K_0}) = \frac{7}{4} < 2$): $\widetilde{E}_2(M) = \frac{11}{32} > \frac{5}{16}$ (still non-optimal).
  - $M_{d_2=4}$ ($z_2^2 + z_1^2 z_2 + z_1 = 0$, $v_2(\mathfrak{D}_{M/L}) = \frac{1}{2}$, $v_2(\mathfrak{D}_{M/K}) = 1$, $v_2(\mathfrak{D}_{M/K_0}) = 2$): $z_2^8 \equiv 2(1 + z_2^6) \pmod 4$ satisfies IR71a (2) and attains $\widetilde{E}_2(M) = \frac{5}{16}$, concentrating all gain ($\Delta_2(M/L) = \frac{1}{16}$) in the second step.

---
