# Marked Differential Image Under Extension and Chart Change on Logarithmic Curves (Image)

**Status:** Local conditional deduction and exact verification (`studies/Image/Image.py`). This note audits `rounds/081/Tower.md:1-18` line by line (finite truncation, pullback exactness, global wild loss bound, sharp wild example, and five hidden hypotheses), establishes the exact invariance scope under chart change on a logarithmic curve (Theorem 3.1), and exhibits four explicit wildly ramified chart-change mismatch counterexamples (Theorems 4.1–4.4), including a smooth good-reduction elliptic curve over $\mathbb{Z}_2$ over the wild tower $\mathbb{Z}_2 \subset \mathbb{Z}_2[\sqrt{2}] \subset \mathbb{Z}_2[\sqrt[4]{2}]$. No Diophantine conjecture or target height inequality is assumed, no global statement is inferred from finite samples, and no P0 exit claim is made.

---

## 1. Analysis of `rounds/081/Tower.md`

### 1.1 Fixed-chart marked logarithmic module and colength (`rounds/081/Tower.md:1-7`)

Let $C = \mathcal{O}_K$ be the ring of integers of a finite extension $K/\mathbb{Q}_p$, with uniformizer $\pi = \pi_C$, absolute ramification index $e_C = v_\pi(p)$, residue degree $f_C$, maximal unramified subring $U_C = W(k_C)$, Eisenstein polynomial $f_C(T) \in U_C[T]$, and absolute different exponent $d_C = v_\pi(f_C'(\pi))$ (`rounds/081/Quotient.md:5,21`).

By `rounds/081/Quotient.md:25-29`, adjoining logarithm symbols $L(t)$ with $L(tu) = L(t) + L(u)$ and $[t] = t L(t)$ represents absolute logarithmic $U_C$-derivations (equivalently $\mathbb{Z}_p$-derivations into $p$-power torsion $C$-modules, since $U_C/\mathbb{Z}_p$ is étale so $\Omega^1_{U_C/\mathbb{Z}_p} = 0$). Writing $M_C := \Omega^{\log}_{C/U_C}$ for the marked logarithmic differential module with positive mark at the closed point $(\pi)$:
$$M_C = C / (\pi f_C'(\pi))\, d\log\pi \;\cong\; C / (\pi^{D_C}), \qquad D_C := d_C + 1.$$
Since $d_C \ge e_C - 1$ for every finite extension $K/\mathbb{Q}_p$ (with equality iff $K/\mathbb{Q}_p$ is tamely ramified, including $C = \mathbb{Z}_p$ where $e_C = 1, d_C = 0, D_C = 1$), the bound $D_C \ge e_C$ holds unconditionally (`rounds/081/Tower.md:16`).

**Proposition 1.1 (Well-Definedness and Colength Formula, `rounds/081/Tower.md:3-7`).** *Fix integral coordinates $z_i \in C$ ($i \in I$) and nonzero integral logarithmic coordinates $t_a \in C \setminus \{0\}$ ($a \in A$). Because $C = U_C[\pi]$, write $z_i = Z_i(\pi)$ with $Z_i \in U_C[T]$, and $t_a = \pi^{n_a} u_a$ with $n_a = v_\pi(t_a) \ge 0$ and $u_a = U_a(\pi) \in C^\times$ ($U_a \in U_C[T]$). Then the $C$-submodule $J_C := \langle dz_i,\, d\log t_a \rangle_C \subseteq M_C$ satisfies $J_C = \pi^{m_C} M_C$ with colength and length*
$$m_C = \min\!\Big(\{D_C\} \cup \{v_\pi(\pi Z_i'(\pi)) : i \in I\} \cup \{v_\pi(n_a + \pi U_a'(\pi)/u_a) : a \in A\}\Big) \in [0, D_C], \qquad \ell_C = D_C - m_C,$$
*independent of the polynomial representatives $Z_i, U_a \in U_C[T]$.*

*Proof.* In $M_C$, $dz_i = d(Z_i(\pi)) = Z_i'(\pi)\, d\pi = \pi Z_i'(\pi)\, d\log\pi$ and $d\log t_a = n_a\, d\log\pi + u_a^{-1} du_a = (n_a + \pi U_a'(\pi)/u_a)\, d\log\pi$ (`rounds/081/Quotient.md:29`). Replacing $Z_i(T)$ by $Z_i(T) + Q(T) f_C(T)$ shifts $\pi Z_i'(\pi)$ by $\pi Q(\pi) f_C'(\pi) \in (\pi^{D_C})$, which vanishes in $M_C$; replacing $U_a(T)$ shifts $\pi U_a'(\pi)/u_a$ by $\pi Q(\pi) f_C'(\pi)/u_a \in (\pi^{D_C})$ since $u_a \in C^\times$. Because $C$ is a DVR, the submodules of the cyclic module $M_C \cong C/(\pi^{D_C})$ form the chain $0 = \pi^{D_C} M_C \subset \dots \subset \pi^0 M_C = M_C$, so $J_C = \pi^{m_C} M_C$ with $m_C$ the capped minimum valuation and $\operatorname{length}_C(J_C) = D_C - m_C$. $\square$

### 1.2 Pullback exactness under extension $C \to B$ (`rounds/081/Tower.md:9`)

Let $C \to B$ be a finite extension of DVRs of relative ramification index $r = e(B/C)$, residue degree $f = f(B/C)$, and relative different exponent $d_{\mathrm{rel}} = v_{\pi_B}(\mathfrak{D}_{B/C})$. Set the relative wild excess $w := d_{\mathrm{rel}} - r + 1 \ge 0$ (`rounds/081/Tower.md:9`; `rounds/079/Wild.md:7`).

**Proposition 1.2 (Exact Pullback and Global Full-Length Invariance, `rounds/081/Tower.md:9`).** *Under $C \to B$ with positive marks on both traits (`brox/d9acfe0d/research/independent/49-logarithmic-lines.md:99-119`, IR47 §3):*
1. *$D_B = r D_C + w$, and the canonical pullback map $M_C \otimes_C B \to M_B$ is **injective** with image $\pi_B^w M_B$ of colength $w$.*
2. *Pulling back the identical coordinate list $(z_i, t_a)$ yields $J_B := \langle dz_i, d\log t_a \rangle_B = \pi_B^{r m_C + w} M_B$, hence $m_B = r m_C + w$ and $\ell_B = r \ell_C$.*
3. *Globally, for a finite number-field extension $L/K$ and a marked finite place $v$ of $K$ whose mark is pulled back to **all** places $w_j \mid v$ of $L$:*
   $$\sum_{w_j \mid v} \ell_{B_{w_j}} \frac{\log(N w_j)}{[L : \mathbb{Q}]} = \ell_{C_v} \frac{\log(N v)}{[K : \mathbb{Q}]}.$$

*Proof.* (1) Transitivity of the different gives $d_B = r d_C + d_{\mathrm{rel}}$, so $D_B = d_B + 1 = r(d_C + 1) + (d_{\mathrm{rel}} - r + 1) = r D_C + w$. Passing first through the maximal unramified subextension $C^{\mathrm{ur}}/C$ preserves $\pi_C$, $d_C$, and $M_C \otimes_C B$. Write the Eisenstein equation of $\pi_B$ over $C^{\mathrm{ur}}$ as $g(X) = X^r + \pi_C h(X)$ with $h(\pi_B) \in B^\times$ (`brox/d9acfe0d/research/independent/49-logarithmic-lines.md:107-115`). Differentiating $\pi_C = -\pi_B^r / h(\pi_B)$ gives
$$d\log\pi_C = \left(r - \frac{\pi_B h'(\pi_B)}{h(\pi_B)}\right) d\log\pi_B = \pi_B^{1 - r} g'(\pi_B)\, d\log\pi_B$$
in $M_B = B/(\pi_B^{D_B})\, d\log\pi_B$. Since $v_{\pi_B}(g'(\pi_B)) = d_{\mathrm{rel}}$, the multiplier has $\pi_B$-valuation $d_{\mathrm{rel}} - r + 1 = w$. Thus $M_C \otimes_C B \cong B/(\pi_B^{r D_C})\, d\log\pi_C$ maps onto $\pi_B^w M_B \subseteq B/(\pi_B^{r D_C + w})\, d\log\pi_B$ with kernel $(\pi_B^{r D_C + w} : \pi_B^w)/(\pi_B^{r D_C}) = 0$ and cokernel $B/(\pi_B^w)$ of length $w$.
(2) Flatness of $B/C$ implies $J_C \otimes_C B \hookrightarrow M_C \otimes_C B \hookrightarrow M_B$ maps $J_C = \pi_C^{m_C} M_C$ onto $\pi_B^{r m_C} \cdot \pi_B^w M_B = \pi_B^{r m_C + w} M_B$ (valid since $m_C \le D_C \implies r m_C + w \le r D_C + w = D_B$), so $m_B = r m_C + w$ and $\ell_B = D_B - m_B = r(D_C - m_C) = r \ell_C$.
(3) With $r_j = e(w_j/v)$, $f_j = f(w_j/v)$, $\sum_{w_j \mid v} r_j f_j = [L:K]$, and $\log(N w_j) = f_j \log(N v)$,
$$\sum_{w_j \mid v} (r_j \ell_{C_v}) \frac{f_j \log(N v)}{[L:K][K:\mathbb{Q}]} = \ell_{C_v} \frac{\log(N v)}{[K:\mathbb{Q}]} \cdot \frac{\sum_{w_j \mid v} r_j f_j}{[L:K]} = \ell_{C_v} \frac{\log(N v)}{[K:\mathbb{Q}]}. \quad \square$$

### 1.3 Finite truncation $\ell_C(h), \ell_B(h)$, sharpened exact loss formula, and sharp example (`rounds/081/Tower.md:11-18`)

For an integer $h \ge 1$, let $\ell_C(h) := \operatorname{length}_C\!\big(\operatorname{im}(J_C \to M_C / p^h M_C)\big)$ and $\ell_B(h) := \operatorname{length}_B\!\big(\operatorname{im}(J_B \to M_B / p^h M_B)\big)$ (`rounds/081/Tower.md:11`).

**Theorem 1.3 (Exact Finite-Truncation Formulas, Sharpened Loss Identity, and Global Wild Bound).** *For every $h \ge 1$, $e_C \ge 1$, $D_C \ge e_C$, $0 \le m_C \le D_C$, $r \ge 1$, and $w \ge 0$:*
1. $\ell_C(h) = \max\!\big(0,\, \min(D_C, e_C h) - m_C\big)$ *and*
   $$\ell_B(h) = \max\!\big(0,\, \min(r D_C + w,\, r e_C h) - (r m_C + w)\big) = \max\!\big(0,\, \min(r \ell_C,\, r(e_C h - m_C) - w)\big)$$
   *(`rounds/081/Tower.md:13-14`, verified in `rounds/081/check.py:29-31`).*
2. *The exact truncation loss for **all** $h \ge 1$ is (sharpening `rounds/081/Tower.md:16`):*
   $$r \ell_C(h) - \ell_B(h) = \begin{cases} \min(r \ell_C(h),\; w), & e_C h \le D_C \quad (\text{automatic at } h = 1 \text{ since } D_C \ge e_C), \\ \min\!\big(r \ell_C,\; \max(0,\; w - r(e_C h - D_C))\big), & e_C h > D_C. \end{cases}$$
   *In particular, $0 \le r \ell_C(h) - \ell_B(h) \le w$ for every $h \ge 1$, and the loss vanishes identically whenever $e_B h \ge D_B$ (i.e. $h \ge \lceil D_B / e_B \rceil$, matching `rounds/081/Quotient.md:31`).*
3. *For a finite set $S$ of marked places of a number field $K$ pulled back to all $w_j \mid v$ in $L/K$ of degree $N = [L:K]$, the global normalized truncation loss obeys (`rounds/081/Tower.md:16`; `rounds/079/Wild.md:7-13`):*
   $$0 \;\le\; \sum_{v \in S} \frac{\log(N v)}{[K:\mathbb{Q}]} \ell_{C_v}(h) - \sum_{v \in S} \sum_{w_j \mid v} \frac{\log(N w_j)}{[L:\mathbb{Q}]} \ell_{B_{w_j}}(h) \;\le\; \sum_{v \in S} \sum_{w_j \mid v} \frac{w(w_j/v) \log(N w_j)}{[L:\mathbb{Q}]} \;\le\; W(L/K) \;\le\; B(N).$$
4. *(Sharpness, `rounds/081/Tower.md:18`.) For $C = \mathbb{Z}_p$ ($e_C = 1, D_C = 1$), $t = p$ ($m_C = 0, \ell_C = 1$), and $B = \mathbb{Z}_p[\pi_B]/(\pi_B^p - p)$ ($r = p, d_{\mathrm{rel}} = 2p - 1, w = p, D_B = 2p, e_B = p, m_B = p, \ell_B = p$): $(\ell_C(1), \ell_B(1)) = (1, 0)$ (exact loss $p = w$, 100% vanishing at $h = 1$) and $(\ell_C(2), \ell_B(2)) = (1, p)$ (0 loss at $h = 2$). By contrast, $(J_C \otimes_C B)/p(J_C \otimes_C B) = B/pB$ has length $p \ne 0$ at $h = 1$ because $J_B = p M_B$ maps to $0$ in $M_B / p M_B$.*

*Proof.* Since $M_C/p^h M_C \cong C/(\pi_C^{\min(D_C, e_C h)})$, the image of $\pi_C^{m_C} M_C$ has length $\max(0, \min(D_C, e_C h) - m_C)$, and similarly for $B$ with $e_B = r e_C$, $D_B = r D_C + w$, $m_B = r m_C + w$, giving (1). For (2), set $A = r \ell_C \ge 0$ and $X = r(e_C h - m_C)$, so $r \ell_C(h) = \max(0, \min(A, X))$ and $\ell_B(h) = \max(0, \min(A, X - w))$. Since $u \mapsto \max(0, \min(A, u))$ is nondecreasing and $1$-Lipschitz, $0 \le r \ell_C(h) - \ell_B(h) \le w$. If $e_C h \le D_C$, then $X \le A$, so $r\ell_C(h) = \max(0, X)$ and $\ell_B(h) = \max(0, X - w)$, yielding $r\ell_C(h) - \ell_B(h) = \min(\max(0, X), w) = \min(r\ell_C(h), w)$. If $e_C h > D_C$, then $X > A$, so $r\ell_C(h) = A$ and $A - \ell_B(h) = \min(A, \max(0, A - (X - w))) = \min(r\ell_C, \max(0, w - r(e_C h - D_C)))$; this equals $0$ whenever $r(e_C h - D_C) \ge w \iff e_B h \ge D_B$. Part (3) follows by summing $r_j \ell_{C_v}(h) - \ell_{B_{w_j}}(h) \le w(w_j/v)$ with weights $f_j \log(Nv)/[L:\mathbb{Q}] = \log(Nw_j)/[L:\mathbb{Q}]$ using $\sum_{w_j \mid v} r_j f_j = [L:K]$, and invoking `rounds/079/Wild.md:11-21`. Part (4) is direct substitution. $\square$

---

## 2. Five Hidden Hypotheses and Scope Boundaries of `rounds/081/Tower.md`

Auditing `rounds/081/Tower.md:3-18` against `rounds/081/Quotient.md:25-31`, `brox/d9acfe0d/research/independent/49-logarithmic-lines.md:21,99-121`, and `brox/f3bcdeb3/research/independent/57-qwitt-euler.md:376-384` isolates five conditions on which the inequalities strictly depend:

1. **H1 (Positive mark required — unmarked tame failure):** If $v$ is unmarked ($\epsilon_v = 0$, ordinary differentials $\Omega^1_{C/U_C} \cong C/(\pi_C^{d_C})$), then $d\pi_C = g'(\pi_B)\, d\pi_B$ has valuation $d_{\mathrm{rel}} = w + r - 1$ rather than $w$. Hence $m_B^{\mathrm{ord}} = r m_C^{\mathrm{ord}} + d_{\mathrm{rel}}$ and the finite truncation loss is bounded by $d_{\mathrm{rel}} = w + r - 1$, **not** $w$: even a tamely ramified extension ($w = 0, r > 1$) incurs positive truncation loss up to $r - 1$ (Negative Control NC1: $e_C = 4, d_C = 5, m_C^{\mathrm{ord}} = 0, r = 3, w = 0, d_{\mathrm{rel}} = 2, h = 1$ gives loss $2 > 0 = w$).
2. **H2 (Complete mark pullback across all $w_j \mid v$, `rounds/081/Tower.md:16`):** Omitting the mark on even one place $w_j \mid v$ above a marked prime $v$ destroys the local degree identity $\sum_{w_j \mid v} r_j f_j = [L:K]$ and breaks global normalized length invariance (Negative Control NC6: wild cubic $X^3 - 9X + 6$ at $p = 2$, dropping the ramified place drops the normalized length from $1$ to $1/3$).
3. **H3 (Identical coordinates pulled back verbatim over $U_C$):** The pullback identity $m_B = r m_C + w$ holds strictly when the *exact same* coordinate functions $(z_i, t_a)$ are reused upstairs without $B$-defined automorphisms, birational blowups, or non-smooth coordinate substitutions (Section 4).
4. **H4 (Affine integrality and nonvanishing at $P$):** `rounds/081/Tower.md:3` requires $z_i \in C$ and $t_a \in C \setminus \{0\}$. On a proper curve $X$, changing affine charts when $P$ approaches a pole is unavoidable and requires an integral model $(\mathcal{X}, \mathcal{D})/U_C$ (Section 3).
5. **H5 (Relative truncation drop vs absolute truncation defect and open height inequality):** Theorem 1.3 bounds only the *relative* drop $r\ell_C(h) - \ell_B(h) \le w$. At fixed $h$, the downstairs truncated length $\ell_C(h)$ already trails $\ell_C$ by $\max(0, \min(\ell_C, D_C - e_C h))$ whenever $e_C h < D_C$ (compare `brox/f3bcdeb3/research/independent/57-qwitt-euler.md:376-384`), and as `rounds/081/Tower.md:18` and `rounds/080/Status.md:7` record, relating the local chart image $\ell_C(h)$ to global heights remains open (exact first unsupported step for any global degree/height inequality).

---

## 3. Exact Invariance Scope Under Chart Change on a Logarithmic Curve

Let $(X, D)$ be a smooth proper curve over $K = \operatorname{Frac}(C)$ with reduced effective divisor $D \subset X$, and let $P \in (X \setminus D)(K)$.

**Theorem 3.1 (Exact Invariance Scope Under Logarithmic Chart Change).** *Suppose $(\mathcal{X}, \mathcal{D})$ is a **fixed** smooth integral model of $(X, D)$ with a reduced relative normal crossings divisor $\mathcal{D}$ **defined over $U_C$** (e.g. $\mathbb{Z}_p$) in an open neighborhood $\mathcal{U} \ni \bar{\mathcal{P}}$ of the closed point $\bar{\mathcal{P}}$ of the section $\mathcal{P} : \operatorname{Spec} C \to \mathcal{X}$ extending $P$. Let $(z_i, t_a)$ be any integral chart on $\mathcal{U}$ ($z_i \in \mathcal{O}_{\mathcal{X}}(\mathcal{U})$, $t_a \in \mathcal{O}_{\mathcal{X}}(\mathcal{U})$ local equations of $\mathcal{D} \cap \mathcal{U}$, nonvanishing at $P$) whose differentials $\{dz_i, d\log t_a\}$ **generate the full stalk** $\Omega^1_{\mathcal{X}/U_C}(\log \mathcal{D})_{\bar{\mathcal{P}}}$ as an $\mathcal{O}_{\mathcal{X},\bar{\mathcal{P}}}$-module. Then:*
1. *The marked image $J_C(z, t) = \operatorname{im}\!\big(\mathcal{P}^* \Omega^1_{\mathcal{X}/U_C}(\log \mathcal{D}) \to M_C\big) \subseteq M_C$ (and hence $m_C, \ell_C, \ell_C(h), \ell_B(h)$) depends **only** on the triple $(\mathcal{X}/U_C, \mathcal{D}/U_C, \mathcal{P})$ and is **strictly invariant** under all $U_C$-integral logarithmic chart changes:*
   - *Case A ($\bar{\mathcal{P}} \notin \mathcal{D}$, away from the divisor):* any $U_C$-defined coordinate automorphism $\tilde{z} = \phi(z) \in U_C[[z]]$ with $\phi'(z) \in U_C[[z]]^\times$ and any $\tilde{t} = u(z) t$ with $u \in U_C[[z]]^\times$ yields $d\tilde{z} = \phi'(z(\mathcal{P}))\, dz$ (unit multiple in $C^\times$) and $d\log\tilde{t} = d\log t + (u'(z(\mathcal{P}))/u(z(\mathcal{P})))\, dz$, leaving $J_C$ identical.
   - *Case B ($\bar{\mathcal{P}} \in \mathcal{D}$, smooth branch $\{t = 0\}$ over $U_C$):* $\widehat{\mathcal{O}}_{\mathcal{X},\bar{\mathcal{P}}} \cong U_C[[t]]$, $\Omega^1_{\mathcal{X}/U_C}(\log \mathcal{D})_{\bar{\mathcal{P}}}$ is generated by $d\log t$, and any $U_C$-defined logarithmic chart change $\tilde{t} = u(t)\, t$ with $u \in U_C[[t]]^\times$ satisfies
     $$d\log\tilde{t} = \left(1 + \frac{t u'(t)}{u(t)}\right) d\log t.$$
     Since $\bar{\mathcal{P}} \in \mathcal{D}$ gives $v_\pi(t(\mathcal{P})) \ge 1$ while $u(t(\mathcal{P})) \in C^\times$, the factor $1 + t(\mathcal{P}) u'(t(\mathcal{P}))/u(t(\mathcal{P}))$ lies in $1 + \pi C \subset C^\times$ and is a **unit**, leaving $J_C = C\, d\log t$ identical.
2. *Each of the four hypotheses — (i) chart change defined over $U_C$ (not $C$), (ii) fixed integral model $\mathcal{X}/U_C$ (no birational blowup), (iii) special-fiber smoothness/generating property of $\{dz_i, d\log t_a\}$ (not merely generic étaleness over $K$), and (iv) reduced relative normal crossings of $\mathcal{D}/U_C$ (no wild multiplicity-$\ge 2$ special-fiber divisor or inseparable log-cover) — is **strictly necessary** (Section 4).*

*Proof.* Under the hypotheses, the canonical evaluation $\mathcal{P}^* : \Omega^1_{\mathcal{X}/U_C}(\log \mathcal{D})_{\bar{\mathcal{P}}} \to M_C = \Omega^{\log}_{C/U_C}$ is a well-defined $U_C$-derivation map (factoring through the $C$-linear base change $\mathcal{P}^* \Omega^1_{\mathcal{X}/U_C}(\log \mathcal{D}) \to M_C$) because $\mathcal{X}, \mathcal{D}$ are defined over $U_C$ and $P \notin D$. Any two sets of $\mathcal{O}_{\mathcal{X},\bar{\mathcal{P}}}$-module generators of the stalk $\Omega^1_{\mathcal{X}/U_C}(\log \mathcal{D})_{\bar{\mathcal{P}}}$ therefore have the exact same $C$-span image $J_C \subseteq M_C$. Cases A and B follow explicitly from the chain rule over $U_C$ (where $d(U_C) = 0$ in $M_C$), and part (2) is established by Theorems 4.1–4.4 below. $\square$

*Remark (Reconciling `rounds/081/Tower.md:7` with IR47).* `brox/d9acfe0d/research/independent/49-logarithmic-lines.md:21,34` defines $C^-$ using a fixed smooth proper model with relative normal crossings over the base (so $C^-$ is the determinant of the derived fiber of logarithmic differential evaluation, matching Theorem 3.1). By contrast, `rounds/081/Tower.md:3-7` works with an arbitrary fixed coordinate list $(z_i, t_a)$, which is only chart-invariant within the exact scope of Theorem 3.1.

---

## 4. Four Explicit Wild Chart-Change Mismatch Counterexamples

We show that dropping **any one** of the four hypotheses (i)–(iv) of Theorem 3.1 causes an explicit mismatch in $m_B$, $\ell_B$, and $\ell_B(h)$ on a wildly ramified logarithmic curve.

### 4.1 Mismatch 1: $B$-defined automorphism of $(\mathbb{P}^1_B, \{0, \infty\})$ (drops $U_C$-base hypothesis (i))

**Theorem 4.1.** *Take the sharp wild example of `rounds/081/Tower.md:18`: $(X, D) = (\mathbb{P}^1, \{0, \infty\})$, $C = \mathbb{Z}_p \to B = \mathbb{Z}_p[\pi_B]/(\pi_B^p - p)$ ($r = p$, $e_B = p$, $d_{\mathrm{rel}} = 2p - 1$, $w = p$, $D_B = 2p$), and the point $P$ with $t(P) = p = \pi_B^p$. Replacing $t$ by $\tilde{t} := (1 + \pi_B) t$ is an **isomorphism** of the integral logarithmic curve $(\mathbb{P}^1_B, \{0, \infty\})$ over $B$ fixing $0, \infty$ and preserving $v_{\pi_B}(\tilde{t}(P)) = p$, yet:*
- *Original $\mathbb{Z}_p$-chart $t$:* $d\log t = p\, d\log\pi_B \implies (m_B,\, \ell_B,\, \ell_B(1),\, \ell_B(2)) = (p,\, p,\, 0,\, p)$.
- *$B$-isomorphic chart $\tilde{t}$:* $\tilde{t}(P) = \pi_B^p(1 + \pi_B) \implies d\log\tilde{t} = \big(p + \frac{\pi_B}{1 + \pi_B}\big)\, d\log\pi_B$. Since $v_{\pi_B}(p) = p \ge 2$ and $v_{\pi_B}(\pi_B/(1+\pi_B)) = 1$,
  $$(m_B(\tilde{t}),\, \ell_B(\tilde{t}),\, \ell_B(\tilde{t}; 1),\, \ell_B(\tilde{t}; 2)) = (1,\, 2p - 1,\, p - 1,\, 2p - 1).$$

*Proof.* Direct evaluation of `rounds/081/Tower.md:5` with $n_a = p$, $U_a(T) = 1 + T$, $U_a'(\pi_B) = 1$, and $u_a = 1 + \pi_B \in B^\times$. Because $M_B = \Omega^{\log}_{B/\mathbb{Z}_p}$ is an absolute differential module over $U_B = \mathbb{Z}_p$, $d\log(1 + \pi_B) \ne 0$ in $M_B$. $\square$

### 4.2 Mismatch 2: $\mathbb{Z}_p$-defined birational blowup $\mathrm{Bl}_{(t=0, p=0)} \mathbb{P}^1_{\mathbb{Z}_p}$ (drops fixed-model hypothesis (ii))

**Theorem 4.2.** *Keep $(X, D) = (\mathbb{P}^1_{\mathbb{Q}_p}, \{0, \infty\})$ and $B = \mathbb{Z}_p[\pi_B]/(\pi_B^p - p)$ ($D_B = 2p, e_B = p$), and apply the **strictly $\mathbb{Z}_p$-defined** birational blowup $\mathcal{X}_2 = \mathrm{Bl}_{(t=0,p=0)} \mathbb{P}^1_{\mathbb{Z}_p}$ with affine integral chart coordinate $y = t/p \in \mathcal{O}_{\mathcal{X}_2}$ (integral whenever $v_{\pi_B}(t(P)) \ge p$):*
1. *(Total logarithmic collapse at $t(P) = p$.)* *In $\mathcal{X}_1 = \mathbb{P}^1_{\mathbb{Z}_p}$ with log coordinate $t = p$, $(m_B, \ell_B, \ell_B(2)) = (p, p, p)$. In the blowup chart $y = t/p = 1$ (keeping the strict-transform horizontal divisor $\{y = 0\}$ and omitting the vertical exceptional divisor $\{p = 0\}$), $dy = 0$ and $d\log y = 0$, giving $(m_B, \ell_B, \ell_B(h)) = (2p, 0, 0)$ for all $h \ge 1$.*
2. *(Ordinary length jump by $+p$ at $t(P) = p(1 + \pi_B^2)$, $p \ge 3$.)* *With ordinary coordinate $z_1 = t = p + p \pi_B^2$, $dt = (2p \pi_B^2)\, d\log\pi_B$ (since $p \cdot p = p^2 \in (\pi_B^{2p})$ vanishes in $M_B$), so $v_{\pi_B}(dt) = p + 2$ and $(m_B, \ell_B, \ell_B(1)) = (p + 2,\, p - 2,\, 0)$. With the blowup integral coordinate $y = t/p = 1 + \pi_B^2$, $dy = 2\pi_B^2\, d\log\pi_B$ has $v_{\pi_B}(dy) = 2$, so $(m_B, \ell_B, \ell_B(1)) = (2,\, 2p - 2,\, p - 2)$.*

*Proof.* (1) $d\log t = d\log p + d\log y$; dropping the vertical component $\{p = 0\}$ loses $d\log p = p\, d\log\pi_B$. (2) $Z_t(T) = p + p T^2$ gives $\pi_B Z_t'(\pi_B) = 2 p \pi_B^2$ of valuation $p + 2 < 2p$ for $p \ge 3$ (as $p \nmid 2$), whereas $Z_y(T) = 1 + T^2$ gives $\pi_B Z_y'(\pi_B) = 2\pi_B^2$ of valuation $2$. $\square$

### 4.3 Mismatch 3: Wildly ramified good-reduction hyperbolic logarithmic elliptic curve $(E_2, D)$ over $\mathbb{Z}_2$ (drops special-fiber smoothness (iii) and reduced relative normal crossings (iv), purely over $\mathbb{Z}_2$)

**Theorem 4.3.** *Consider the smooth proper elliptic curve over $\mathbb{Z}_2$*
$$E_2 / \mathbb{Z}_2 : \; y^2 + y = x^3 + x, \qquad \Delta(E_2) = -91 = -7 \cdot 13 \in \mathbb{Z}_2^\times \quad (\text{good reduction at } p = 2),$$
*and the wildly ramified tower*
$$\mathbb{Z}_2 \;\subset\; C = \mathbb{Z}_2[\pi_C]/(\pi_C^2 - 2) \;\subset\; B = \mathbb{Z}_2[\pi_B]/(\pi_B^4 - 2) \quad (\pi_C = \pi_B^2),$$
*for which $(e_C, d_C, D_C) = (2, 3, 4)$ and $(r, e_B, d_{\mathrm{rel}}, w, d_B, D_B) = (2, 4, 5, 4, 11, 12)$ (since $g(X) = X^2 - \pi_C$ has $d_{\mathrm{rel}} = v_{\pi_B}(2\pi_B) = 4 + 1 = 5$, $w = 5 - 2 + 1 = 4$, and $d_B = v_{\pi_B}(4\pi_B^3) = 8 + 3 = 11$). On $E_2$, $(2y + 1)\, dy = (3x^2 + 1)\, dx$. At the smooth $\mathbb{F}_2$-point $\bar{\mathcal{P}} = (1, 0)$, $2y + 1 \equiv 1 \pmod 2$ is a unit while $3x^2 + 1 \equiv 0 \pmod 2$; hence $x$ is the smooth $\mathbb{Z}_2$-uniformizer at $(1, 0)$, whereas $y$ is integral over $\mathbb{Z}_2$ and étale on the generic fiber $E_{2,\mathbb{Q}_2}$ near $(1, 0)$ yet ramified modulo $2$.*

1. *(Positive baseline at $(0, 0)$ — Theorem 3.1 confirmed.)* *At $P_0 \in (E_2 \setminus \{\infty\})(C)$ with $x(P_0) = \pi_C$, Hensel lifting gives a unique $y(P_0) \in \pi_C C$ with $3x(P_0)^2 + 1 \in C^\times$ and $2y(P_0) + 1 \in C^\times$, so both $x$ and $y$ are smooth $\mathbb{Z}_2$-uniformizers and give the **identical** values $m_C(x) = m_C(y) = 1$, $m_B(x) = m_B(y) = 6$, and $v_{\pi_C}(d\log x) = v_{\pi_C}(d\log y) = 0$.*
2. *(Mismatch 3a — ordinary $\mathbb{Z}_2$-charts on the hyperbolic logarithmic curve $(E_2, \{\infty\})$.)* *At $P_1 \in (E_2 \setminus \{\infty\})(C)$ with $x(P_1) = 1 + \pi_C$, Hensel's lemma yields a unique $y(P_1) \in \pi_C^3 C$ ($y(P_1)^2 + y(P_1) = 8 + 6\pi_C$, $v_{\pi_C}(y(P_1)) = 3$) with $3x(P_1)^2 + 1 = 10 + 6\pi_C$ ($v_{\pi_C} = 2$) and $2y(P_1) + 1 \in C^\times$. Both $x$ and $y$ are generically étale integral $\mathbb{Z}_2$-coordinates at $P_1$, yet:*
   - *Smooth $\mathbb{Z}_2$-chart $z = x$:* $v_{\pi_C}(dx) = 1$, $v_{\pi_B}(dx) = 6$:
     $$(m_C, \ell_C, m_B, \ell_B) = (1, 3, 6, 6), \qquad (\ell_C(1), \ell_B(1)) = (1, 0), \quad (\ell_C(2), \ell_B(2)) = (3, 2) \text{ (loss } 4 = w\text{)}, \quad (\ell_C(3), \ell_B(3)) = (3, 6).$$
   - *Generically étale $\mathbb{Z}_2$-chart $z = y$:* $v_{\pi_C}(dy) = v_{\pi_C}(3x^2 + 1) + v_{\pi_C}(dx) = 2 + 1 = 3$, $v_{\pi_B}(dy) = 2(3) + 4 = 10$:
     $$(m_C, \ell_C, m_B, \ell_B) = (3, 1, 10, 2), \qquad (\ell_C(1), \ell_B(1)) = (0, 0), \quad (\ell_C(2), \ell_B(2)) = (1, 0), \quad (\ell_C(3), \ell_B(3)) = (1, 2).$$
3. *(Mismatch 3b — logarithmic divisors with identical contact order $v_{\pi_C} = 2$.)* *At $P_2 \in E_2(C)$ with $x(P_2) = 3 + 2\pi_C = 1 + \pi_C^2(1 + \pi_C)$, Hensel's lemma gives a unique $y(P_2) \in \pi_C^2 C$ with $v_{\pi_C}(y(P_2)) = 2 = v_{\pi_C}(x(P_2) - 1)$:*
   - *Smooth reduced $\mathbb{Z}_2$-divisor $D_1 = \{x - 1 = 0\}$:* $t_1 = \pi_C^2(1 + \pi_C) \implies d\log t_1 = (2 + \pi_C/(1+\pi_C))\, d\log\pi_C$, giving $(m_C, \ell_C, m_B, \ell_B) = (1, 3, 6, 6)$ and $(\ell_C(1), \ell_B(1)) = (1, 0)$, $(\ell_C(2), \ell_B(2)) = (3, 2)$.
   - *Non-reduced-mod-$2$ horizontal divisor $D_2 = \{y = 0\}$ ($x^3 + x \equiv x(x-1)^2 \pmod 2$):* $y(P_2) = \pi_C^2 u_2$ gives $v_{\pi_C}(d\log y) = 2$ and $v_{\pi_B}(d\log y) = 8$, hence $(m_C, \ell_C, m_B, \ell_B) = (2, 2, 8, 4)$ and $(\ell_C(1), \ell_B(1)) = (0, 0)$, $(\ell_C(2), \ell_B(2)) = (2, 0)$ (full wild loss $w = 4$ at $h = 2$).

*Proof.* The Weierstrass invariants of $y^2 + y = x^3 + x$ ($a_1 = a_2 = a_6 = 0, a_3 = a_4 = 1$) are $b_2 = 0, b_4 = 2, b_6 = 1, b_8 = -1$, so $\Delta = -8 b_4^3 - 27 b_6^2 = -64 - 27 = -91 \in \mathbb{Z}_2^\times$, proving good reduction at $p = 2$. For $x \in C$ with $x \equiv 1 \pmod{\pi_C}$ (or $x \equiv 0 \pmod{\pi_C}$), $x^3 + x \equiv 0 \pmod{\pi_C}$ and $F(y) = y^2 + y - (x^3 + x)$ has $F(0) \equiv 0 \pmod{\pi_C}$ and $F'(0) = 1 \in C^\times$, so Hensel's lemma gives a unique root $y \in \pi_C C$. Differentiating $y^2 + y = x^3 + x$ in $M_C$ gives $(2y + 1)\, dy = (3x^2 + 1)\, dx$. At $P_0$: $3x^2 + 1 \equiv 1 \pmod{\pi_C}$, so $v_{\pi_C}(dy) = v_{\pi_C}(dx) = 1$. At $P_1$: $3x(P_1)^2 + 1 = 3(1 + 2\pi_C + 2) + 1 = 10 + 6\pi_C = \pi_C^2(5 + 3\pi_C)$ has $v_{\pi_C} = 2$, so $v_{\pi_C}(dy) = 2 + 1 = 3$; pullback by Proposition 1.2 ($r = 2, w = 4$) gives $m_B(x) = 6, m_B(y) = 10$ (also verified directly in $B = \mathbb{Z}_2[\pi_B]/(\pi_B^4 - 2)$ mod $2^{16}$). At $P_2$: $x(P_2) = 3 + 2\pi_C$ gives $x^3 + x = (3 + 2\pi_C)^3 + (3 + 2\pi_C) = 27 + 54\pi_C + 72 + 16\pi_C + 3 + 2\pi_C = 102 + 72\pi_C \equiv 2 \pmod{4}$ (so $y = \pi_C^2 u_2$ with $u_2 = a_0 + a_1\pi_C$, $a_0$ odd, $a_1$ even because $y^2 + y \equiv 2\pi_C^0 + 0\pi_C^1 \pmod 4 \implies y \equiv 2(a_0 + a_1 \pi_C) \pmod 8$ has $4 a_0^2 + 2 a_0 \equiv 102 \equiv 6 \pmod 8$ and $2 a_1 \equiv 72 \equiv 0 \pmod 8 \implies 4 \mid a_1$!). Hence in $d\log y = (2 + \pi_C a_1/u_2)\, d\log\pi_C$, $v_{\pi_C}(2) = 2$ and $v_{\pi_C}(\pi_C a_1/u_2) \ge 5$, giving $v_{\pi_C}(d\log y) = 2$ (and $v_{\pi_B}(d\log y) = 8 = 2(2) + 4$), whereas $t_1 = \pi_C^2(1 + \pi_C)$ has $a_1 = 1$ (odd), giving $v_{\pi_C}(2 + \pi_C/(1+\pi_C)) = 1$ (and $v_{\pi_B} = 6 = 2(1) + 4$). $\square$

### 4.4 Mismatch 4: Wild Kummer log-cover $\phi : (\mathbb{P}^1_{\mathbb{Z}_p}, \{0, \infty\}) \to (\mathbb{P}^1_{\mathbb{Z}_p}, \{0, \infty\})$ (drops separability mod $p$)

**Theorem 4.4.** *Let $\phi(s) = t = s^p$ on $(\mathbb{P}^1_{\mathbb{Z}_p}, \{0, \infty\})$, which is log-étale on the generic fiber ($d\log t = p\, d\log s$ is invertible over $\mathbb{Q}_p$) yet inseparable modulo $p$. At $Q$ over $B = \mathbb{Z}_p[\pi_B]/(\pi_B^p - p)$ with $s(Q) = \pi_B$ and $t(\phi(Q)) = p \in \mathbb{Z}_p$:*
- *Pulled-back downstairs coordinate $t = p$:* $(m_B, \ell_B, \ell_B(1), \ell_B(2)) = (p, p, 0, p)$.
- *Upstairs smooth coordinate $s = \pi_B$:* $(m_B, \ell_B, \ell_B(1), \ell_B(2)) = (0, 2p, p, 2p)$ (differs by $v_{\pi_B}(p) = p$ at every $h \ge 1$). $\square$

---
