# Two-Cycle Alternating Ghost Planes in q-Witt Orders

Local conditional deduction and exact computation on IR70 (`brox/2ab6dc6e/research/independent/72-qwitt-filtered-planes.md`), IR70a (`brox/2ab6dc6e/research/independent/72a-qwitt-prime-slopes.md`), IR71 (`brox/6259b957/research/independent/73-absolute-planes.md`), IR71a (`brox/6259b957/research/independent/73a-qwitt-different.md`), Moving (`rounds/101/Moving.md`), Orbit (`rounds/103/Orbit.md`), and Degree (`rounds/104/Degree.md`), pending independent second-reader review. No P0 target inequality (`abc`, Vojta, or modified determinant upper bound) is assumed or claimed (`brox/main/MASTER_PLAN.md:7-24,97`).

---

## 1. Two-Cycle Model and Binary Chart Normalization

Let $p$ be a prime (primarily $p = 2$), $K/\mathbf{Q}_p$ a finite extension with integer ring $C = \mathcal{O}_K$, uniformizer $\pi$, maximal ideal $\mathfrak{m}_C = (\pi)$, absolute ramification index $e = v_\pi(p)$, residue degree $f = [\kappa_C : \mathbf{F}_p]$, maximal unramified subring $U \subseteq C$, $K_0 = U[1/p]$, arithmetic Frobenius $\phi$ on $U$, and valuation normalized by $v_p(p) = 1$ (so $v_p(\pi) = 1/e$). Let $M_j(C) = W_j(C)$ be the $q$-Witt order on ghost layers $0, \dots, j$, with $O_i = \mathbf{Z}_p[q]/\Phi_{p^i}(q)$, $\varphi_i = \varphi(p^i)$ ($\varphi_0 = 1$), $c_j = \sum_{a=0}^j a \varphi_{j-a} = (p^j - 1)/(p - 1)$, forget-top map $F : M_j(C) \to M_{j-1}(C)$, Verschiebung $V : M_{j-1}(C) \to M_j(C)$ ($FV = p$), and Teichmüller lifts $\tau_i(z)$ (`72-qwitt-filtered-planes.md:7-29`, `73-absolute-planes.md:9-20`).

For any sequence of $r$-planes $\mathbf{W} = (W_0, W_1, \dots, W_j)$ in $K^n$, put $L_i = W_i \cap C^n$ (saturated in $C^n$), pick quotient surjections $\Pi_i : C^n \to C^m$ ($m = n - r$, $\ker \Pi_i = L_i$), and define
$$
P_j(\mathbf{W}) = \prod_{i=0}^j (L_i \otimes_{\mathbf{Z}_p} O_i), \qquad T_j(\mathbf{W}) = M_j(C)^n \cap P_j(\mathbf{W}),
$$
$$
\Delta_i(\mathbf{W}; K) = \ell_{\mathbf{Z}_p}\!\big((L_i \otimes O_i) / \operatorname{top} T_i(\mathbf{W}_{\le i})\big), \qquad E_j(\mathbf{W}; K) = \ell_{\mathbf{Z}_p}\!\big(P_j(\mathbf{W}) / T_j(\mathbf{W})\big) - e f r c_j.
$$
A **two-cycle** of distinct $r$-planes $P_0, P_1 \subset K^n$ ($P_0 \ne P_1$) assigns $W_i = P_{(i+\varepsilon) \bmod 2}$ ($\varepsilon \in \{0, 1\}$; default bottom-anchored $\varepsilon = 0$, so even ghosts carry $P_0$, odd ghosts carry $P_1$, and level $j$ has top phase $\sigma_j = j \bmod 2$; setting $\varepsilon = 1$ swaps $P_0 \leftrightarrow P_1$).

**Lemma 1 (Binary Chart Normalization).** For every prime $p \ge 2$ and every pair of distinct lines $P_0 \ne P_1$ in $K^2$ ($n = 2, r = 1$), there exists $g \in \mathrm{GL}_2(\mathbf{Z}_p)$ placing both lines in a single integral Grassmann chart:
$$
g(P_0) = \langle(1, y_0)\rangle, \qquad g(P_1) = \langle(1, y_1)\rangle, \qquad y_0, y_1 \in C, \quad y_0 \ne y_1.
$$
Because $g$ has constant $\mathbf{Z}_p$-entries, it induces an automorphism of $M_j(C)^2$ preserving every $\Delta_i$, $E_j$, and all local extensions $K'/K$.

*Proof.* Since $|\mathbf{P}^1(\mathbf{F}_p)| = p + 1 \ge 3 > 2$, at least one point $\bar{R} \in \mathbf{P}^1(\mathbf{F}_p)$ is distinct from both reductions $\overline{P}_0, \overline{P}_1 \in \mathbf{P}^1(\kappa_C)$. Since $\mathrm{GL}_2(\mathbf{Z}_p)$ acts transitively on $\mathbf{P}^1(\mathbf{F}_p)$, choose $g \in \mathrm{GL}_2(\mathbf{Z}_p)$ sending $\bar{R}$ to $[0:1]$. Then neither $g(\overline{P}_0)$ nor $g(\overline{P}_1)$ equals $[0:1]$, so both first coordinates are units in $C$. $\square$

In a normalized binary chart $(y_0, y_1) \in C^2$ ($y_0 \ne y_1$), the governing invariants are:
- **Direct separation (contact depth)**: $s := v_p(y_0 - y_1) = e^{-1} v_\pi(y_0 - y_1) \in e^{-1}\mathbf{Z}_{\ge 0}$ ($\mathrm{GL}_2(C)$-invariant: $s = v_p(\det[v_0, v_1])$ for primitive $v_0 \in L_0, v_1 \in L_1$).
- **Directional depth-1 Frobenius-twisted contact depths**:
  $$
  \mu_0 := \min\!\big(1,\, v_p(y_0^p - y_1)\big), \qquad \mu_1 := \min\!\big(1,\, v_p(y_1^p - y_0)\big).
  $$
- **Frobenius two-cycle distance**: letting $U_2 = W(\mathbf{F}_{p^2}) \subset \mathcal{O}_{\overline{K}}$,
  $$
  t_2(y_0, y_1) := \sup_{a \in U_2} \min\!\big(v_p(y_0 - a),\, v_p(y_1 - \phi(a))\big).
  $$
  When $y_0, y_1 \in U_2$, $\phi^2 = \mathrm{id}$ gives $t_2(y_0, y_1) = v_p(y_1 - \phi(y_0)) \in \mathbf{Z}_{\ge 0} \cup \{\infty\}$; when $y_0, y_1 \in \mathbf{Z}_p$, $\phi(y_0) = y_0$ so $t_2(y_0, y_1) = s$.

---

## 2. Exact Top Defect and Field Cost in a Binary Chart

### 2.1 General Depth-1 Closed Form (Arbitrary Base $K/\mathbf{Q}_p$)

**Theorem 2 (Exact Depth-1 Top Defect and Field Cost).** For any finite extension $K/\mathbf{Q}_p$ and any binary pair $P_0 = \langle(1, y_0)\rangle$, $P_1 = \langle(1, y_1)\rangle$ ($y_0, y_1 \in C$), let $m_1 := e_K(1 - \mu_1) = e_K - \min(e_K, v_\pi(y_1^p - y_0)) \in \{0, \dots, e_K\}$. Then
$$
\Delta_1(P_0, P_1; K) = E_1(P_0, P_1; K) = f_K \left\lceil \frac{m_1}{p} \right\rceil, \qquad \frac{\Delta_1(P_0, P_1; K)}{e_K f_K} = \frac{\lceil e_K (1 - \mu_1)/p \rceil}{e_K}.
$$
Over any finite extension $K'/K$ with relative ramification index $e_{\mathrm{rel}} = e_{K'}/e_K$,
$$
\frac{\Delta_1(P_0, P_1; K')}{e_{K'} f_{K'}} = \frac{\lceil e_{\mathrm{rel}} m_1 / p \rceil}{e_{\mathrm{rel}} e_K}, \qquad \min_{K'/K} \frac{\Delta_1(P_0, P_1; K')}{e_{K'} f_{K'}} = \frac{1 - \mu_1}{p}, \qquad \min_{K'/K} \frac{E_1(P_0, P_1; K')}{e_{K'} f_{K'} p} = \frac{1 - \mu_1}{p^2}.
$$
Attainment of the minimum holds **if and only if** $p \mid e_{\mathrm{rel}} m_1$. When $p = 2$:
1. For a tame relative extension of odd degree $b = e_{\mathrm{rel}}$ (relative different $v_2(\mathfrak{D}_{K'/K}) = (b - 1)/(b e_K)$),
   $$
   \frac{E_1(K)}{2 e_K f_K} - \frac{E_1(K')}{2 e_{K'} f_{K'}} =
   \begin{cases}
   0 & m_1 \text{ even}, \\
   \dfrac{b - 1}{4 b e_K} = \dfrac{1}{4} v_2(\mathfrak{D}_{K'/K}) & m_1 \text{ odd},
   \end{cases}
   $$
   matching $(1 - 2^{-1})\frac{1}{2}v_2(\mathfrak{D}_{K'/K})$ with exact equality whenever $m_1$ is odd, even over a ramified base $K$.
2. When $m_1$ is odd (e.g. $e_K = 1$ and $y_1^2 \not\equiv y_0 \pmod 2$), attaining $\Delta_1^{\min}$ forces $2 \mid e_{\mathrm{rel}}$ (wild ramification) with minimal quadratic different valuation $v_2(\mathfrak{D}_{K'/K}) \ge 1/e_K$, attained by $\pi'^2 + \pi_K \pi' + \pi_K = 0$.

*Proof.* Write a top vector in $L_1 \otimes O_1$ as $(u, y_1 u)$ with $u = \sum_{t=0}^{p-2} u_t q^t$ ($u_t \in C$). Lifting by $\sum_t q^t \tau_1(u_t)$ and $\sum_t q^t \tau_1(y_1 u_t)$ produces bottom ghost $(\sum_t u_t^p,\; y_1^p \sum_t u_t^p)$. Since $\ker(\operatorname{top}: M_1^2) = V C^2 = (p C^2, 0)$, the top vector lifts to $T_1(P_0, P_1)$ iff $\Pi_0(\sum_t u_t^p, y_1^p \sum_t u_t^p) \in p C$, i.e.
$$
(y_1^p - y_0) \sum_{t=0}^{p-2} u_t^p \equiv 0 \pmod{p C} \iff \sum_{t=0}^{p-2} u_t^p \equiv 0 \pmod{\pi^{m_1}}.
$$
Since $m_1 \le e_K = v_\pi(p)$, $(x + y)^p \equiv x^p + y^p \pmod{\pi^{m_1}}$, so $\Phi : C^{p-1} \to C/\pi^{m_1} C$, $(u_t) \mapsto \sum_t u_t^p \bmod \pi^{m_1}$, is additive. Expanding $u_t$ on the $U$-basis $\{1, \pi, \dots, \pi^{e_K-1}\}$ with Teichmüller lifts of a residue basis shows $\operatorname{im}(\Phi)$ is the $\kappa_C$-span of $\{\pi^{pb} : 0 \le pb < m_1\}$, of $\mathbf{F}_p$-dimension $f_K \lceil m_1 / p \rceil$. Replacing $K$ by $K'$ multiplies $m_1$ by $e_{\mathrm{rel}}$, giving the remaining formulas. For a wild quadratic Eisenstein polynomial $T^2 + a T + b$ over $K$ ($v_{\pi_K}(a) \ge 1, v_{\pi_K}(b) = 1$), $v_{\pi'}(2\pi' + a) = \min(2 e_K + 1, 2 v_{\pi_K}(a)) \ge 2$, giving $v_2(\mathfrak{D}_{K'/K}) \ge 1/e_K$ with equality for $a = b = \pi_K$. $\square$

### 2.2 Exact All-Depth Closed Form for $U_2$-Binary Two-Cycles (Including All Rational Pairs)

**Theorem 3 (Explicit $\mathrm{GL}_2(M_j(U_2))$ Gauge Reduction).** Let $P_0 = \langle(1, y_0)\rangle$, $P_1 = \langle(1, y_1)\rangle$ with $y_0, y_1 \in U_2 = W(\mathbf{F}_{p^2})$, and set $\delta := y_1 - \phi(y_0)$ and $k := v_p(\delta) \in \mathbf{Z}_{\ge 0} \cup \{\infty\}$ (for rational $y_0, y_1 \in \mathbf{Z}_p$, $k = s = v_p(y_0 - y_1)$).
1. If $k = \infty$ ($y_1 = \phi(y_0)$), then $\Delta_i = E_j = 0$ for all $i, j \ge 1$ and all extensions $K'/K$.
2. If $k < \infty$, write $\delta = p^k \delta_0$ ($\delta_0 \in U_2^\times$), $N = \delta_0 \phi(\delta_0) \in \mathbf{Z}_p^\times$, and pick $\theta \in U_2^\times$ with $\phi(\theta) = -\theta$ (at $p = 2$: $\theta = 2\zeta_3 + 1 = \zeta_3 - \phi(\zeta_3)$). Set $\beta = \theta \delta_0 \in U_2^\times$ and $c = -p^k N \zeta_3$ (for $p = 2$) or $c = -\frac{1}{2} p^k N \theta$ (for $p \ge 3$). Then
   $$
   g := \begin{pmatrix} 1 & 0 \\ \phi(\delta) & -\phi(\delta)/\delta \end{pmatrix} \in \mathrm{GL}_2(U_2), \qquad M := \begin{pmatrix} 1 & 0 \\ c & \beta \end{pmatrix} \in \mathrm{GL}_2(U_2)
   $$
   satisfy $g \phi(g) = I_2$, $g(1, \delta)^T = (1, 0)^T$, and $\phi(M) = M g$. Over any finite extension $C'$ of $C \cdot U_2$, the additive Teichmüller lift $\widetilde{M} = \tau_j^{\mathrm{add}}(\phi^j(M))$ composed with $\begin{pmatrix} 1 & 0 \\ -\tau_j^{\mathrm{add}}(\phi^j(y_0)) & 1 \end{pmatrix}$ lies in $\mathrm{GL}_2(M_j(C'))$ and maps $T_j(P_0, P_1; C')$ isomorphically onto the **fixed-plane** lattice $T_j(W_{\mathrm{fix}}(k); C')$ for $W_{\mathrm{fix}}(k) = \langle(1, c)\rangle$, which has prime-field distance $t(c) = k$.

*Proof.* On ghost $h$, $\tau_j^{\mathrm{add}}(\phi^j(x))$ evaluates to $\phi^{2j - h}(x) = \phi^h(x)$ since $\phi^2 = \mathrm{id}$ on $U_2$. At even $h$, the composite matrix sends $(1, y_0)^T \mapsto (1, 0)^T \mapsto (1, c)^T$. At odd $h$, it sends $(1, y_1)^T \mapsto (1, y_1 - \phi(y_0))^T = (1, \delta)^T \mapsto \phi(M)(1, \delta)^T = M g(1, \delta)^T = M(1, 0)^T = (1, c)^T$. Because $\det(M) = \beta \in U_2^\times$, both matrices are invertible over $M_j(C')$. Passing from $C$ to $C \cdot U_2$ is unramified, preserving every normalized defect $\Delta_i/(ef)$ and $E_j/(ef p^j)$ (`73-absolute-planes.md:244-250`). $\square$

**Corollary 4 (Exact Closed Forms and Field Cost on $U_2$).** Under Theorem 3 with $k < \infty$:
1. **Unramified base ($K = \mathbf{Q}_p$ or $U_2[1/p]$, degree $f_K$)**: by IR70 Theorem 3 (`72-qwitt-filtered-planes.md:92-99`),
   $$
   \frac{\Delta_i(P_0, P_1; K)}{f_K} =
   \begin{cases}
   0 & 1 \le i \le k, \\
   \dfrac{p^{i - k} - (-1)^{i - k}}{p + 1} & i > k,
   \end{cases}
   \qquad
   \frac{E_j(P_0, P_1; K)}{f_K p^j} = \sum_{\substack{k < h \le j \\ h - k \text{ odd}}} p^{-h}.
   $$
2. **Absolute minimum over $\overline{K}$**: by IR71 (15) (`73-absolute-planes.md:195-203`), $d_a^{(0)} = d_a^{(1)} = \mathbf{1}_{a > k,\, a - k \text{ odd}}$, so
   $$
   \min_{K'/K} \frac{\Delta_i(P_0, P_1; K')}{e_{K'} f_{K'}} = \sum_{\substack{k < a \le i \\ a - k \text{ odd}}} \varphi_{i-a} p^{-a},
   \qquad
   \min_{K'/K} \frac{E_j(P_0, P_1; K')}{e_{K'} f_{K'} p^j} = \sum_{\substack{k < a \le j \\ a - k \text{ odd}}} p^{-2a}.
   $$
3. **Ramification and different cost for attainment**: if $j \le k$, $E_j(K) = 0$ (zero field cost). If $j > k$, let $J_k := \max\{a \le j : a > k,\, a - k \text{ odd}\}$. Since $E_j = \sum_{i=1}^j \Delta_i$ and $\Delta_i \ge \Delta_i^{\min}$ termwise, attaining $E_j^{\min}$ forces attaining $E_{J_k}^{\min}$ (exact denominator $p^{2 J_k}$ vs $e_{K'} p^{J_k}$), hence **$p^{J_k} \mid e_{K'}$** (wild ramification; `73-absolute-planes.md:231`).
   - For $k = 0$ (e.g. rational distinct reductions $s = 0$): $W_{\mathrm{fix}}(0)$ is an $l = 2$ Frobenius-orbit hyperplane in IR71a (`73a-qwitt-different.md:26-35`), so $\pi^e = p u(\pi)$ attains $E_j^{\min}$ iff $p^{J_0} \mid e$ and $v_p(u_b) + \lceil \nu_p(b)/2 \rceil \ge \lceil j/2 \rceil - 1$ ($1 \le b < e$), with **exact minimal different valuation** $v_p(\mathfrak{D}_{K'/K}) = \lceil j/2 \rceil$ attained at $e = p^{J_0}$ by $\pi^{p^{J_0}} = p(1 + p^{\lceil j/2 \rceil - 1}\pi)$.
   - For $k \ge 1$ (e.g. $p = 2, k = 1$): $e = 2^{J_1} = 4$ suffices at $j = 2, 3$ ($E_2^{\min}/(4e) = E_3^{\min}/(8e) = 1/16$), with Eisenstein polynomial sensitivity across $j$: $\pi^4 = 2(1 + \pi)$ ($v_2(\mathfrak{D}) = 1$) attains $j = 2$ but fails $j = 3$ ($3/32 > 1/16$), whereas $\pi^4 = 2(1 + \pi^3)$ ($v_2(\mathfrak{D}) = 3/2$) and $\pi^4 = 2(1 + 2\pi)$ ($v_2(\mathfrak{D}) = 2$) attain both.

### 2.3 Cross-Coupled Two-Phase Recursions and New Phenomena Outside $U_2$

Outside $U_2$ (either unramified with $f \ge 3$ where $\phi^2 \ne \mathrm{id}$, or ramified bases with fractional contact depth $s = k + \theta$, $\theta \in (0, 1)$), a two-cycle is **not** gauge-equivalent to any fixed binary line. Two coupled recursions govern it:

1. **Two-phase descending elimination (generalizing IR70 §3, `72-qwitt-filtered-planes.md:142-208`)**: with $Z_\tau = \{z \in \mathcal{X} : g_0(z) \in P_\tau\}$ ($\tau \in \{0, 1\}$), top phase $\sigma \in \{0, 1\}$, and $\Lambda_0^{(\sigma)} = A$,
   $$
   \Lambda_{a+1}^{(\sigma)} = A + S\!\Big(\big(\Lambda_a^{(\sigma)} \cap Z_{(\sigma - a) \bmod 2}\big) + p \Lambda_a^{(\sigma)}\Big),
   \qquad
   \delta_a^{(\sigma)} = \ell_{\mathbf{Z}_p}\!\Big(\Pi_{(\sigma - a) \bmod 2}\big(g_0(\Lambda_a^{(\sigma)})\big) / D_{(\sigma - a) \bmod 2}\Big),
   $$
   yielding
   $$
   E_j(\mathbf{W}; K) = \sum_{a=0}^j \varphi_{j-a} \delta_a^{(j \bmod 2)},
   \qquad
   \Delta_j(\mathbf{W}; K) = \sum_{a=1}^j \varphi_{j-a}\!\big(\delta_a^{(j \bmod 2)} - \delta_{a-1}^{(1 - j \bmod 2)}\big).
   $$
2. **Cross-coupled IR71 square-matrix recursion (generalizing IR71 §2, `73-absolute-planes.md:23-56,89-125`)**: starting with $B_0^{(\sigma)}(h) = I_n$ and imposing $\Pi_{(\sigma - a) \bmod 2}$ at step $a$ yields two sequences $Q_a^{(\sigma)} = \Pi_{(\sigma - a) \bmod 2} B_a^{(\sigma)}(0) C^n$. Crucially, the top-lift kernel $V U_{j-1, a-1}$ of $U_{j, a}$ starts at layer $j - 1$, which has the **opposite** top phase $1 - \sigma$, so IR71 (8) becomes
   $$
   A_{j, a} / A_{j, a+1} \simeq \Big(\big(Q_a^{(\sigma)} / p Q_{a-1}^{(1 - \sigma)}\big) \otimes_C S\Big) \otimes O_{j-a},
   \qquad
   d_a^{(\sigma)} := \frac{1}{e}\ell_C\!\big(Q_a^{(\sigma)} / p Q_{a-1}^{(1 - \sigma)}\big) \in [0, m].
   $$
   In a binary chart ($m = 1$, $q_a^{(\sigma)} = v_p(Q_a^{(\sigma)})$), $d_a^{(\sigma)} = 1 + q_{a-1}^{(1 - \sigma)} - q_a^{(\sigma)}$. Attainment in $C[\pi^{1/p^j}]$ (IR71 §3, `73-absolute-planes.md:127-159`) survives verbatim, giving
   $$
   \min_{K'/K} \frac{\Delta_i(\mathbf{W}; K')}{e_{K'} f_{K'}} = \sum_{a=1}^i \varphi_{i-a} \frac{d_a^{(i \bmod 2)}}{p^a},
   \qquad
   \min_{K'/K} \frac{E_j(\mathbf{W}; K')}{e_{K'} f_{K'} p^j} = \frac{1}{p^j}\sum_{i=1}^j \sum_{a=1}^i \varphi_{i-a} \frac{d_a^{(i \bmod 2)}}{p^a}.
   $$
   Over an unramified base $U$, $q_a^{(\sigma)} = a - \delta_a^{(\sigma)}/f$, so $d_a^{(\sigma)} = (\delta_a^{(\sigma)} - \delta_{a-1}^{(1-\sigma)})/f \in \mathbf{Z}_{\ge 0}$ and $\Delta_j(U)/f = \sum_{a=1}^j \varphi_{j-a} d_a^{(j \bmod 2)}$.

**Theorem 5 (Fractional-Separation Closed Form, $P_0 = \langle(1, 0)\rangle, P_1 = \langle(1, y)\rangle$, $v_p(y) = k + \theta$, $\theta \in (0, 1)$).**
1. For $1 \le a \le k$: $d_a^{(0)} = d_a^{(1)} = 0$.
2. At $a = k + 1$: $d_{k+1}^{(\sigma)} = 1 - \theta$ for $\sigma \equiv k \pmod 2$, and $d_{k+1}^{(\sigma)} = \max(0, 1 - p\theta)$ for $\sigma \equiv k + 1 \pmod 2$.
3. When $\theta \ge 1/p$ (for $p = 2$: $\theta \in [1/2, 1)$): the fractional digit appears only once at $a = k + 1$, and for **all** $a \ge k + 2$, $d_a^{(0)} = d_a^{(1)} = \mathbf{1}_{a - k \text{ even}}$ (snapping to integer period-2 digits, unlike IR71 (15) which oscillates $(1-\theta, \theta)$ forever).
4. When $0 < \theta \le 1/p^2$ (for $p = 2$: $\theta \in (0, 1/4]$): for all $a \ge k + 1$, both phases remain period-2 with asymmetric fractional digits $(1 - \theta, p\theta)$ for $\sigma \equiv k \pmod 2$ and $(1 - p\theta, \theta)$ for $\sigma \equiv k + 1 \pmod 2$.
5. Separation $s = v_p(y_0 - y_1)$ alone does not determine $d_a^{(\sigma)}$ when both planes are nonrational: e.g. $P_0 = \langle(1, \pi)\rangle, P_1 = \langle(1, -\pi)\rangle$ over $\mathbf{Q}_2(\pi)$ ($\pi^e = 2$) has $s = 1 + 1/e$ yet $d_a^{(0)} = d_a^{(1)} = 1 - 1/e, 1/e, \dots$, identical to the fixed line $\langle(1, \pi)\rangle$.

*Proof.* Follow IR71 (16) (`73-absolute-planes.md:207-224`) on $(x_h^{(0)}, z_h^{(0)}) = (-y_{(\sigma - h) \bmod 2}, 1)$. For $a < k$, $v_p(z_h^{(a)}) = a < k + \theta$ and the correction in (16) has valuation $\ge a + p(k + \theta - a) > k + \theta$, giving $q_a^{(\sigma)} = a$ and $d_a^{(\sigma)} = 0$. Dividing by $p^k$ at $a = k$, the step $k \to k+1$ yields $q_{k+1}^{(\sigma)} = k + \theta$ for $\sigma \equiv k \pmod 2$ and $k + \min(1, p\theta)$ for $\sigma \equiv k + 1 \pmod 2$. When $p\theta \ge 1$, two further steps produce $(q_{k+2}^{(\sigma)}, q_{k+2}^{(1-\sigma)}) = (k+1, k+\theta)$ and $(q_{k+3}^{(\sigma)}, q_{k+3}^{(1-\sigma)}) = (k+1+\theta, k+2)$, returning to the $a = k + 1$ valuation profile shifted by $+1$, proving $d_a = \mathbf{1}_{a-k \text{ even}}$ for all $a \ge k + 2$. When $p^2\theta \le 1$, both phases pivot on $x_0$ at $a = k+1$ with $\theta + p(1 - p\theta) \ge 1$, giving $q_{k+2}^{(0)} = q_{k+2}^{(1)} = k + 1$ and repeating with period 2. $\square$

**Proposition 6 (Exact Period-4 Witness over $\mathbf{Z}_2[\zeta_5]$: Breakdown of Monotonicity and Convergence).** Take $U = \mathbf{Z}_2[\zeta_5]$ ($f = 4$, $\phi(\zeta_5) = \zeta_5^2$) and $P_0 = \langle(1, \zeta_5)\rangle$, $P_1 = \langle(1, \zeta_5^3)\rangle$ (so $\phi(P_1) = P_0$ while $\phi(P_0) \ne P_1$). Then:
1. $B_2^{(0)} = 2^{-1} U^2$ and $B_4^{(1)} = 2^{-2} U^2$, giving $\delta_a^{(0)}/f = \lceil a/2 \rceil$ and $\delta_a^{(1)}/f = 2\lfloor(a+2)/4\rfloor$ for all $a \ge 0$.
2. The cross-coupled digits are strictly **period-4**: $d^{(0)} = (1, 1, 0, 0, \dots)$, $d^{(1)} = (0, 1, 1, 0, \dots)$ (impossible for any fixed binary line under IR71 (15)).
3. $B_1^{(1)} = U^2 + 2^{-1}U(1, \zeta_5) \not\subseteq U^2 + 2^{-2}U(1, \zeta_5^2) = B_2^{(1)}$ (direct counterexample to $B_a$-monotonicity in `rounds/104/Degree.md:26` and `72-qwitt-filtered-planes.md:208`).
4. Over $U$, $E_{2m}/(f 2^{2m}) = \frac{2}{3}(1 - 4^{-m}) \to \frac{2}{3}$ while $E_{2m+1}/(f 2^{2m+1}) = \frac{8}{15}(1 - 16^{-\lfloor(2m+1)/4\rfloor}) \to \frac{8}{15}$, so $E_j/(f 2^j)$ **strictly decreases** at every $2m \to 2m + 1$ ($m \ge 2$) and **does not converge** as $j \to \infty$ (refuting IR70a (6) monotonicity, `72a-qwitt-prime-slopes.md:27,70-78`). Likewise $\min_{K'/K} E_j/(ef 2^j)$ oscillates between $\frac{4}{17}$ (even $j$) and $\frac{8}{51}$ (odd $j$).
5. Over the ramified extension $\pi^4 = 2$ ($e = 4, u = [1,0,0,0]$), $\delta_a^{(0)}/f = (0, 2, 1, 3, 2, 4, 3, \dots)$ **strictly decreases** at every odd-to-even step $a = 2m-1 \to 2m$.

---

## 3. Survival of the Dyadic Degree Theorem (Repaired `Degree.md`)

**Theorem 7 (Repaired `Degree.md` for Arbitrary Varying-Ghost Planes over an Unramified Dyadic Base).** Let $K/\mathbf{Q}_2$ be unramified (residue degree $f_0$), $\mathbf{W} = (W_0, \dots, W_j)$ **any** sequence of $r$-planes in $K^n$ (in particular any two-cycle), and $K'/K$ any finite extension with absolute ramification index $e$, residue degree $f$, and relative different exponent $d = e v_2(\mathfrak{D}_{K'/K})$. Then for every $j \ge 1$,
$$
0 \le \frac{E_j(\mathbf{W}; K)}{f_0 2^j} - \frac{E_j(\mathbf{W}; K')}{e f 2^j} \le (1 - 2^{-j}) \frac{r d}{2 e}.
$$

*Proof (isolating and repairing the broken §1 of `rounds/104/Degree.md:12-27`).* Enlarge $K$ to the maximal unramified subring $U \subset C = \mathcal{O}_{K'}$ without changing normalized $E_j$ by IR71 Theorem 3 (which survives verbatim since every $W_h$ is $K$-defined; see §4). Put $P = 2^j - 1$, $B = E_j(\mathbf{W}; U)/f \le rP$, $H = E_j(\mathbf{W}; C)/f$, and $c = \lceil e/2 \rceil$.

*Step 1 (Repaired downstairs overlap bound).* In the unramified descending recursion $B_0 = U^n$, $B_a = \phi(B_{a-1} + \frac{1}{2}(B_{a-1} \cap W_{j-a+1}))$, although $B_{a-1} \subseteq B_a$ fails (Proposition 6(3)), $U^n \subseteq B_a$ still holds inductively, so $\ell_U(B_a/U^n) = a r$ and iterating $B_a \supseteq \phi(B_{a-1}) + \frac{1}{2}\phi(L_{j-a+1})$ yields
$$
B_a \supseteq U^n + \frac{1}{2}\sum_{t=1}^a \phi^t(L_{h + t}), \qquad h := j - a.
$$
Define the layer-indexed residual subspaces $V_{h, a} := \overline{W}_h + \sum_{t=1}^a \phi^t(\overline{W}_{h+t})$ ($0 \le h \le j$, $0 \le a \le j - h$), $d_{h, a} := \dim_\kappa V_{h, a}$ ($d_{h, 0} = r$), $g_{h, a} := d_{h, a} - d_{h, a-1}$, and
$$
G_{\mathrm{proj}} := \sum_{h=0}^{j-1} \varphi_h \sum_{a=1}^{j-h} g_{h, a} = \sum_{h=0}^{j-1} \varphi_h (d_{h, j-h} - r).
$$
Since $\dim\sum_{t=1}^{j-h} \phi^t(\overline{W}_{h+t}) = \dim \phi^{-1}(\dots) = d_{h+1, j-h-1}$, the overlap length $s_{j-h} = \ell_U((B_{j-h} \cap W_h)/L_h)$ satisfies $s_{j-h} \ge \dim(\overline{W}_h \cap \sum_{t=1}^{j-h} \phi^t(\overline{W}_{h+t})) = r - (d_{h, j-h} - d_{h+1, j-h-1})$. Multiplying $rP - B = \sum_{h=0}^{j-1} \varphi_h s_{j-h}$ by $2$ and adding $G_{\mathrm{proj}}$ gives
$$
2(rP - B) + G_{\mathrm{proj}} \ge \sum_{h=0}^{j-1} \varphi_h r - \sum_{h=0}^{j-1} \varphi_h d_{h, j-h} + \sum_{k=1}^{j} 2 \varphi_{k-1} d_{k, j-k}.
$$
At $p = 2$, $2\varphi_{k-1} = \varphi_k$ for all $k \ge 2$, $\varphi_0 = \varphi_1 = 1$, $\sum_{h=0}^{j-1}\varphi_h = 2^{j-1}$, and $d_{j,0} = r$. Every intermediate $d_{k, j-k}$ ($2 \le k \le j-1$) cancels identically, leaving for all $j \ge 1$:
$$
2(rP - B) + G_{\mathrm{proj}} \ge rP + \big(r - (d_{0, j} - d_{1, j-1})\big) = rP + \dim\!\big(\overline{W}_0 \cap \phi(V_{1, j-1})\big) \ge rP,
$$
hence $G_{\mathrm{proj}} \ge 2B - rP$.

*Step 2 (Scalar filtration and ghostwise projection).* `rounds/104/Degree.md:28-41` ($D_{i, h}$ and deficit bound (3), $\sum_{h<i} b_{i, h} \le (c - e + d/2) 2^{i-1}$) depends only on the scalar order $M_i(C)$ and survives verbatim. In `rounds/104/Degree.md:43-65`, project ghost $s$ by $\Pi_{W_s}$, filter $R_h$ by vanishing above $h$, and for each $i > h$ ($a = i - h$) multiply $x \in M_i(C)$ ($Fx = V^{a-1} z$) by the Frobenius-lifted column $\tilde{v} \in M_i(U)^n$ of a column $v \in L_{W_i}$ and apply $V^{j-i}$. Ghost $s > i$ is $0$; ghost $i$ lies in $L_{W_i} \otimes O_i = \ker \Pi_{W_i}$; ghosts $h < s < i$ vanish via $V^{a-1} z$; ghost $h$ contributes $2^{j-h-1} z_h \Pi_{W_h}(\phi^a v)$. Selecting $g_{h, a} \le r$ columns of $L_{W_{h+a}}$ extending the residual span modulo $\overline{W}_h$ and projecting to positive $\pi$-powers modulo $2$ (killing the unramified $B$ contribution) gives
$$
H \ge B + \sum_{0 \le h < i \le j} g_{h, i-h}\big((c-1)\varphi_h - b_{i, h}\big) \ge B + (c-1)G_{\mathrm{proj}} - r(c - e + d/2)P.
$$
Combining with $G_{\mathrm{proj}} \ge 2B - rP$ and $(2c - e - 1) \in \{-1, 0\}$ gives $eB - H \le rdP/2 + (2c - e - 1)(rP - B) \le rdP/2$. $\square$

---

## 4. Step-by-Step Classification of Fixed-Plane Proof Steps

| Source & Step | Cited the notes Lines | Status | Exact Mechanism / First Breaking Step |
|---|---|---|---|
| **IR70 Thm 1 (1), (7)**: bounds & $E_j = \sum_{i=1}^j \Delta_i$ | `72-qwitt-filtered-planes.md:34,107-115` | **Survives** | $\ker(\operatorname{top}: T_j) = V T_{j-1}$ uses only saturation of each $L_h$; $\theta_i = q^{p^{i-1}}-1$ kills lower ghosts. |
| **IR70 Thm 1 (1$\Leftrightarrow$2)**: $E_j = 0 \Leftrightarrow \operatorname{top} T_j = L_j \otimes O_j$ | `72-qwitt-filtered-planes.md:37-40,105` | **Survives** | Lifted $r \times r$ unit minor of $L_j$ stays invertible in $M_j(C)$, forcing $(A_{W_0}, \dots, A_{W_j}) \in M_j(C)^{(n-r)\times r}$ and $\Delta_i = 0$ for all $i \le j$. |
| **IR70 Thm 1 (3)**: $E_j = 0 \Leftrightarrow A \in \mathbf{Z}_p + p^j C$ | `72-qwitt-filtered-planes.md:41-43,103` | **Breaks first** | Constant-tuple criterion fails: $(\zeta_3, \zeta_3^2)$ over $\mathbf{Z}_2[\zeta_3]$ has $E_j = 0$ (all $j$) with nonrational entries; $(0, 1)$ over $\mathbf{Z}_2$ has rational entries with $E_1 = 1$. Replaced by $(A_{W_0}, \dots, A_{W_j}) \in M_j(C)$. |
| **IR70 Thm 2 & Lemma 4**: single $\delta_a$, $\Lambda_a$ increasing | `72-qwitt-filtered-planes.md:45-73,156-208` | **Breaks first at single $Z$ / $\Lambda_a$-monotonicity** | Splits into two phases $(\Lambda_a^{(\sigma)}, \delta_a^{(\sigma)})$; $B_1^{(1)} \not\subseteq B_2^{(1)}$ for $(\zeta_5, \zeta_5^3)$ over $\mathbf{Z}_2[\zeta_5]$; $\delta_a^{(0)}/f = (0,2,1,3,2,4,3)$ decreases at $e=4$. |
| **IR70 Thm 3 (6)**: binary unramified formula | `72-qwitt-filtered-planes.md:92-99,370` | **Survives on $U_2$ ($t_0 \mapsto k$); breaks for $f \ge 3$** | Theorem 3 gauge-reduces $U_2$-pairs to $W_{\mathrm{fix}}(k)$; fails on $(\zeta_5, \zeta_5^3)$ (period-4 digits, oscillating $E_j/(f 2^j)$). |
| **IR70a (6) & Moving**: monotonicity of $E_j/p^j$ in $j$ | `72a-qwitt-prime-slopes.md:27,70-78`; `rounds/101/Moving.md:3-7` | **Breaks** | $E_j/(f 2^j)$ strictly decreases from $j=3$ ($5/8$) to $j=4$ ($1/2$) on $(\zeta_5, \zeta_5^2)$ and at every $2m \to 2m+1$ ($m \ge 2$) on $(\zeta_5, \zeta_5^3)$. |
| **IR71 Lemma 2, Thm 1 (3), §3**: square recursion, $K'/K$ nonincrease, $C[\pi^{1/p^j}]$ attainment | `73-absolute-planes.md:23-56,77-159` | **Modifies cleanly (cross-coupled)** | Splits into $Q_a^{(\sigma)}$ with **opposite-phase** ambiguity $p Q_{a-1}^{(1-\sigma)}$ in (8), giving $d_a^{(\sigma)} = 1 + q_{a-1}^{(1-\sigma)} - q_a^{(\sigma)}$. Same-phase uncoupled formula fails (gives $2 \notin [0,1]$ on $(\zeta_5, \zeta_5^3)$). Monotonicity in $K'/K$ and $C[\pi^{1/p^j}]$ attainment survive verbatim. |
| **IR71 §4 (15)**: binary formula $(1-\theta)D_j(k) + \theta D_j(k+1)$ | `73-absolute-planes.md:192-225` | **Survives on $U_2$; breaks on fractional $s$ & $f \ge 3$** | Fails at $j=1$ on $(0, \pi)$ over $\mathbf{Q}_2(\sqrt{2})$ (gives $1/8$ vs true $0$) and on period-4 $(\zeta_5, \zeta_5^3)$. |
| **IR71 Thm 3 (18)**: trace bound | `73-absolute-planes.md:244-273` | **Survives verbatim** | Each $W_h$ is $K$-defined, so ghostwise $\operatorname{Tr}_{K'/K}$ preserves $T_i(\mathbf{W})$ and $\theta_i(L_i\otimes O_i) \subseteq A_i \subseteq A_i'$. |
| **Orbit.md §1**: coordinate-block reduction | `rounds/103/Orbit.md:15-26` | **Breaks first at line 21** | Requires independence of **shifted alternating** translates $\overline{W}_i, \phi^{-1}\overline{W}_{i-1}, \dots, \phi^{-i}\overline{W}_0$. Impossible in a binary chart for $j \ge 2$ ($(j+1)r > 2$); even in $n=3, r=1, j=2$, individually independent $P_0 = \langle(1,\zeta_5,\zeta_5^2)\rangle$ and $P_1 = \phi(P_0)$ collide ($W_2 = \phi^{-1} W_1$), dropping $E_2/(4f)$ from $3/4$ to $1/2$. Scalar bounds in §§2–3 (`rounds/103/Orbit.md:27-63`) survive verbatim. |
| **Degree.md §1**: $B_a$-monotonicity & single $g_a$ | `rounds/104/Degree.md:12-27` | **Breaks first at lines 14–26 (repaired)** | $B_a$ is not monotone and single-layer $G_{\mathrm{naive},0} = \sum 2^{j-a} g_{0,a} < 2B - rP$ fails on $(\zeta_5, \zeta_5^3)$ at $j=4$ ($4 < 5$). Repaired in Theorem 7 via $G_{\mathrm{proj}}$ and $2\varphi_{k-1} = \varphi_k$. |
| **Degree.md §§2–3 & Theorem (1)**: unramified dyadic degree bound | `rounds/104/Degree.md:5-10,28-70` | **Survives (via Theorem 7)** | Holds for **all** varying-ghost sequences $\mathbf{W}$ over an unramified dyadic base, with sharp attainment when shifted alternating translates are independent (e.g. $n=3, r=1, j=2, e=3$, gain $= 1/4 = (3/4)(2/6)$). |

---
