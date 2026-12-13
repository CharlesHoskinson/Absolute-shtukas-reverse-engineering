# Smooth metrics and the Bott–Chern remainder

[Guide](Studies.md) · [Finite checks](Metric.py) · Conditional deduction pending independent review.

## 1. Independent Recomputation of IR42 §5: Smooth Metrics and Bott–Chern Cancellation

### 1.1. Moriwaki's discriminant normalization (`44-two-modifications.md:153-163`)

In Moriwaki `alg-geom/9305005v1` §1.1 (p. 8), $\operatorname{ch}(T_1,\dots,T_d) = \sum_{i=1}^d e^{T_i}$ gives $\operatorname{ch}_1 = c_1$ and $\operatorname{ch}_2 = \frac{1}{2}c_1^2 - c_2$. By Gillet–Soulé / Moriwaki §1.9 (pp. 11–12), polynomial identities among characteristic classes hold identically in $\widehat{\operatorname{CH}}^*(X)_{\mathbb{R}}$, so
$$
\widehat{c}_2(\bar{E}) - \frac{d-1}{2d}\,\widehat{c}_1(\bar{E})^2
= \frac{1}{2d}\,\widehat{c}_1(\bar{E})^2 - \widehat{\operatorname{ch}}_2(\bar{E}).
\tag{M1}
$$
Moriwaki's Main Theorem (p. 4, proved pp. 39–42) requires $f: X \to \operatorname{Spec} O_K$ to be a regular projective flat arithmetic surface with smooth geometrically irreducible generic fiber and $\bar{E} = (E, h)$ a smooth $F_\infty$-invariant Hermitian vector bundle of rank $d$ semistable on $X_{\overline{\mathbb{Q}}}$, yielding $\widehat{\Delta}(\bar{E}) = \widehat{\deg}\big(\frac{1}{2d}\widehat{c}_1(\bar{E})^2 - \widehat{\operatorname{ch}}_2(\bar{E})\big) \ge 0$. IR42 §2 (`44-two-modifications.md:82`) constructs $X$ regular, projective, and flat over $O_K$ with smooth geometrically integral generic fiber, and §4 (`44-two-modifications.md:126-150`) proves geometric generic semistability under the separation hypothesis (1) (`44-two-modifications.md:10-12`). Dividing arithmetic degrees by $l = [K(C):\mathbb{Q}(T)] = [K:\mathbb{Q}]\,l_0$ preserves the inequality sign. Thus eq. (6) (`44-two-modifications.md:156-161`) matches Moriwaki exactly.

### 1.2. Disjoint disks, smooth cutoff $\phi_\delta$, and local constancy modulo $D, F$ (`44-two-modifications.md:165-173`)

Let $a,b \in \mathbb{Z}_{>0}$ be coprime, $c = a+b$, $z = -a/b < 0$, and $0 < \alpha, \beta \le 1$.

1. **Strict disjointness of support disks.** The disks $\Delta_1 = \{|T-1|<1\}$ and $\Delta_2 = \{|T-z|<|z|\}$ lie in $\{\operatorname{Re} T > 0\}$ and $\{\operatorname{Re} T < 0\}$ respectively. For $u = \log(|T-w|/R)$ ($w \in \{1, z\}$, $R \in \{1, |z|\}$) and smooth $\chi: \mathbb{R} \to [0,1]$ with $\chi(v) = 1$ for $v \le -1$ and $\chi(v) = 0$ for $v \ge -1/2$, the cutoff
   $$
   \phi_\delta(u) = u\,\chi(u/\delta)^2 \le 0
   \tag{M2}
   $$
   is supported in the closed disk $\overline{D}(w, R e^{-\delta/2})$. For every $\delta > 0$, these two closed support disks are strictly disjoint and strictly avoid $\{0, \infty\}$. Since $w \in \mathbb{R}$, $|T-w|$ is invariant under complex conjugation.
2. **Smoothness on $\mathcal{O}(D), \mathcal{O}(F)$.** On the inner disk $|T-w| \le R e^{-\delta}$, $\phi_\delta(u) = \log(|T-w|/R)$. On $X_{\mathbb{C}}$, $D = \alpha\pi^* A$ and $F = \beta\pi^* B$ are integral Cartier divisors (`44-two-modifications.md:87-90`). Near a point $x \in X_{\mathbb{C}}$ over $w$ with local coordinate $q$ and $\pi^*(T-w) = u_{\mathrm{hol}} q^e$ ($u_{\mathrm{hol}}(x) \ne 0$), $s_D$ has local equation $q^{\alpha e}$ ($\alpha e \in \mathbb{Z}_{>0}$) and $\|s_D / q^{\alpha e}\| = |u_{\mathrm{hol}}|^\alpha R^{-\alpha}$, which is smooth and strictly positive.
3. **Smoothness of $k = (1 - 1/h)^{1/2}$ at the cutoff and at $J$.** With $h = \|s_J\|^{-2} = e^{-2\gamma \phi_\delta(u)}$ ($\gamma \in \{\alpha, \beta\}$), write $g(u) = 2\gamma(-u)\chi(u/\delta)^2 \ge 0$ and $\psi(g) = (1-e^{-g})/g = \sum_{n\ge 0} (-g)^n/(n+1)! > 0$ (entire, strictly positive). Then
   $$
   k = (1 - 1/h)^{1/2} = \chi(u/\delta)\sqrt{2\gamma(-u)\,\psi(g(u))}.
   \tag{M3}
   $$
   Three hypotheses in `44-two-modifications.md:165-169,201` are simultaneously essential here: (i) $\chi$ is squared in $\phi_\delta$, (ii) $\chi \ge 0$ (so $\sqrt{\chi^2} = \chi$ has no sign-change cusp), and (iii) the cutoff lies in $u \le -\delta/2 < 0$ (so $-u \ge \delta/2 > 0$ on a neighborhood of the cutoff, avoiding any $\sqrt{-u}$ singularity). Near $J = \{f=0\}$, $h|f|^2$ is smooth and positive and $k = (1 - |f|^2/(h|f|^2))^{1/2} \to 1$ is smooth.
4. **Local constancy of quotient rows on $D, F$ (uses $\alpha, \beta \le 1$).** The Galois closure of $\mathbb{Q}(T)(T^{1/N}, (T-1)^\alpha, U^\beta, z^{1/N}, (z-1)^\alpha)$ is branched geometrically only at $\{0, 1, z, \infty\}$ (`44-two-modifications.md:82,173`), so each connected component $U_x$ of $\pi^{-1}(\Delta_1)$ (resp. $\pi^{-1}(\Delta_2)$) is a disk with a unique center $x$ above $1$ (resp. $z$), and $t = T^{1/N}$ has a single holomorphic branch on $U_x$. Since $0 < \alpha \le 1$, $D = \alpha\pi^*A \le \pi^*A = \operatorname{div}(\pi^*(T-1))$, hence $\pi^*(T-1) \in \mathcal{O}_{U_x}(-D)$, and therefore
   $$
   t^{-N\theta_i} = t(x)^{-N\theta_i}\big(1 + (T-1)\big)^{-\theta_i} \equiv t(x)^{-N\theta_i} \pmod{\mathcal{O}_{U_x}(-D)}.
   $$
   Likewise $\beta \le 1$ gives $\pi^*(T-z) \in \mathcal{O}_{U_y}(-F)$ and $\lambda_i t^{-N\theta_i} \equiv \lambda_i t(y)^{-N\theta_i} \pmod{\mathcal{O}_{U_y}(-F)}$. If $\alpha > 1$ or $\beta > 1$, this constancy fails (see §4.3 below). At $x$ over $1$, $|t(x)| = 1$, so the row norm is $\sqrt{d}$ and the induced quotient norm on $1 \in L_1$ is $d^{-1/2}$; at $y$ over $z$, $|t(y)| = |z|^{1/N}$, so the row norm is $P = (\sum_i |\lambda_i|^2 |z|^{-2\theta_i})^{1/2}$ and the induced quotient norm on $1 \in L_2$ is $P^{-1}$. Since the first metric change is supported outside $\Delta_2$, $E_1|_{\Delta_2} = E_0|_{\Delta_2}$ isometrically.

### 1.3. Pair bundle $M = E \times_{L|_J} L$ and exact Bott–Chern cancellation (`44-two-modifications.md:175-204`)

On each disk component over $J \in \{D, F\}$, $E = V \oplus L$ splits holomorphically and orthogonally, giving $M = V \oplus P_J$ where $P_J = L \times_{L|_J} L = \{(\ell_1,\ell_2) : \ell_1 \equiv \ell_2 \pmod J\}$. In coordinates $(\ell_1,\ell_2)$ away from $J$, the metric relative to $h_L$ is
$$
H_{\mathrm{std}} = h\begin{pmatrix} 1 & -k \\ -k & 1 \end{pmatrix}, \qquad H_{\mathrm{std}}^{-1} = \begin{pmatrix} 1 & k \\ k & 1 \end{pmatrix}, \qquad \det H_{\mathrm{std}} = h^2(1-k^2) = h.
$$
At $J = \{f = 0\}$, in the local holomorphic basis $b_1 = (1,1), b_2 = (f,0)$ of $P_J$ with change-of-basis matrix $C = \begin{pmatrix} 1 & f \\ 1 & 0 \end{pmatrix}$:
$$
H_{\mathrm{hol}} = C^* H_{\mathrm{std}} C = \begin{pmatrix} \dfrac{2}{1+k} & \dfrac{f}{1+k} \\[6pt] \dfrac{\bar{f}}{1+k} & h|f|^2 \end{pmatrix}, \qquad \det H_{\mathrm{hol}} = \frac{|f|^2}{(1+k)^2}\big(2h(1+k)-1\big) = h|f|^2,
\tag{M4}
$$
using $h(1-k) = \frac{1}{1+k}$ and $2h(1+k)-1 = h(2+2k-(1-k^2)) = h(1+k)^2$. Every entry is smooth across $f=0$, $H_{11} = \frac{2}{1+k} > 0$, and $\det H_{\mathrm{hol}} = h|f|^2 > 0$. Outside the disk, $h=1, k=0$, so $H_{\mathrm{std}} = I_2$ glues smoothly to $E \oplus L$.

For the two exact sequences $\mathcal{E}_1: 0 \to E' \to M \to L \to 0$ and $\mathcal{E}_2: 0 \to L(-J) \to M \to E \to 0$ (`44-two-modifications.md:189-191`):

- **Induced metrics:** The subbundle $L(-J) = \operatorname{span}(b_2)$ receives $H_{22} h_L = h|f|^2 h_L = h_{L(-J)}$ (matching the dual metric $\|e_J^*\|_{\mathcal{O}(-J)}^2 = |f|^2/\|s_J\|^2 = h|f|^2$), and the quotient $L$ receives Schur complement $\det(H_{\mathrm{hol}})/H_{22} \cdot h_L = h_L$. Swapping $(\ell_1,\ell_2) \mapsto (\ell_2,\ell_1)$ is a holomorphic isometry $\tau$ of $P_J$ intertwining $\mathcal{E}_1|_{P_J}$ and $\mathcal{E}_2|_{P_J}$, so $\mathcal{E}_2$ also carries the exact prescribed induced metrics.
- **Explicit second fundamental form and why exact cancellation is essential.** Away from $J$, the $(2,1)$ Chern-connection entry of $H_{\mathrm{std}}^{-1}\partial H_{\mathrm{std}}$ is $\theta_{21} = k\partial h - \partial(hk) = -h\partial k$. Thus on $P_J$ the second fundamental forms $A_1, A_2$ satisfy
  $$
  \frac{\sqrt{-1}}{2\pi}\operatorname{tr}(A_1^*\wedge A_1) = \frac{\sqrt{-1}}{2\pi}\operatorname{tr}(A_2^*\wedge A_2) = \frac{\sqrt{-1}}{2\pi}\, h\,\bar\partial k \wedge \partial k = -\frac{\sqrt{-1}}{2\pi}\frac{\partial k \wedge \bar\partial k}{1-k^2}
  $$
  pointwise on $X_\sigma$ (smooth across $J$ because $\partial k$ carries a factor of $\bar{f}$ cancelling $|f|^{-2}$ in $h$). Notably, each individual Bott–Chern integral diverges logarithmically as $\delta \downarrow 0$: on the inner disk $u \le -\delta$ where $t = 1 - k^2 = e^{2\gamma u}$,
  $$
  \int_{-\infty}^{-\delta} \frac{(k'(u))^2}{1-k(u)^2}\,du = \frac{\gamma}{2}\int_0^{e^{-2\gamma\delta}}\frac{dt}{1-t} = -\frac{\gamma}{2}\log\big(1 - e^{-2\gamma\delta}\big) \sim \frac{\gamma}{2}\log\frac{1}{2\gamma\delta} \longrightarrow +\infty.
  $$
  Only the **exact pointwise cancellation** $\widetilde{\operatorname{ch}}_2(\mathcal{E}_{2,\sigma}) - \widetilde{\operatorname{ch}}_2(\mathcal{E}_{1,\sigma}) \equiv 0$ (via Moriwaki §1.9 p. 12 and Lemma 7.1 p. 37, with $\widetilde{c}_1(\mathcal{E}_i) = 0$ for induced metrics) eliminates this divergence and proves eq. (7) (`44-two-modifications.md:178-183`) identically in $\widehat{\operatorname{CH}}^k(X)_{\mathbb{R}}$ for $k=1,2$.

---

## 2. Independent Recomputation of IR42 §6: Intersections and Exact $O(\delta)$ Constant

We use Moriwaki's arithmetic degree convention (`alg-geom/9305005v1` §§1.4–1.8, pp. 9–11): $\widehat{c}_1(L,h) = (\operatorname{div}(s), \sum_\sigma -2\log\|s\|_\sigma)$, $c_1 = -dd^c\log\|s\|^2 + \delta_{\operatorname{div}(s)}$ with $dd^c = \frac{\sqrt{-1}}{2\pi}\partial\bar\partial$, and $\widehat{\deg}(Z, \sum_\sigma g_\sigma) = \deg_{\mathrm{fin}}(Z) + \frac{1}{2}\sum_\sigma \int_{X_\sigma} g_\sigma$. All normalized products below are divided by $l = [K:\mathbb{Q}]\,l_0$.

1. **$\widehat{c}_1(\bar{L}_1)\bar{D} = \frac{\alpha}{2}\log d$ (`44-two-modifications.md:211`).** Here $\bar{L}_1 = f^*(O_K, \|1\|_\sigma = d^{-1/2})$ has $g_{\bar{L}_1,\sigma} = -2\log(d^{-1/2}) = \log d$ and zero curvature. By the projection formula, $\frac{1}{l}\widehat{\deg}(\widehat{c}_1(\bar{L}_1)\bar{D}) = \frac{1}{[K:\mathbb{Q}]l_0}\cdot \frac{1}{2}[K:\mathbb{Q}](\log d)(\alpha l_0) = \frac{\alpha}{2}\log d$.
2. **$\widehat{c}_1(\bar{L}_2)\bar{F} = \beta\mathcal{H}$ (`44-two-modifications.md:212,220`).** For a fractional ideal $\mathfrak{a}$ of $O_K$ with local valuation $m_p$ in the normalization $v(p)=1$ (so $\operatorname{ord}_{\mathfrak{p}}(\mathfrak{a}) = e(\mathfrak{p}/p)m_p$), the rational section $1 \in K = \mathfrak{a}\otimes K$ satisfies $1 = \varpi_{\mathfrak{p}}^{-e(\mathfrak{p}/p)m_p}\cdot (\text{generator})$, so $\operatorname{ord}_{\mathfrak{p}}(1) = -e(\mathfrak{p}/p)m_p$. Summing over $\mathfrak{p}\mid p$ gives $-\sum_{\mathfrak{p}\mid p} e(\mathfrak{p}/p)f(\mathfrak{p}/p) m_p \log p = -[K:\mathbb{Q}] m_p \log p$. With $\|1\|_\sigma = P^{-1}$ ($g_\sigma = 2\log P$), $\widehat{\deg}(\mathfrak{a}, \|\cdot\|) = [K:\mathbb{Q}](\log P - \sum_p m_p \log p) = [K:\mathbb{Q}]\mathcal{H}$. By the projection formula ($\deg F_K = \beta l_0$), $\frac{1}{l}\widehat{\deg}(\widehat{c}_1(\bar{L}_2)\bar{F}) = \beta\mathcal{H}$.
3. **$\bar{D}\bar{F} = \alpha\beta H$ (`44-two-modifications.md:213,222`).** By projection down to $Y \xrightarrow{\rho} \mathbb{P}^1_{\mathbb{Z}}$, $(A \cdot B)_Y = (\rho^*[1] \cdot B)_Y = ([1] \cdot \rho_*B)_{\mathbb{P}^1_{\mathbb{Z}}} = ([1]\cdot[z])_{\mathbb{P}^1_{\mathbb{Z}}}$. Pulling back the primitive equation $X_1 - X_0$ of $[1]$ to $[z] = [b:-a]$ gives $-a-b = -c$, so the finite intersection is $\sum_p v_p(c)\log p = \log c = H$. Since the supports of $g_{\bar{A}}$ and $g_{\bar{B}}$ are strictly disjoint, the archimedean cross term is identically $0$. Hence $\frac{1}{l}\widehat{\deg}(\bar{D}\bar{F}) = \alpha\beta H$.
4. **Exact formula for $\bar{D}^2 = -\alpha^2 C_\chi \delta$ (`44-two-modifications.md:214,222-228`).** On $\mathbb{P}^1_{\mathbb{Z}}$, take $s' = \frac{1}{T-1}s_{[1]}$, whose divisor $[\infty]$ is disjoint from $[1]$ and satisfies $g_{s'}(1) = 0$ (normal frame $1/(T-1)$ has norm $1$). For radial $u = \log(|T-1|)$, $c_1(\bar{\mathcal{O}}([1])) = -\frac{1}{2\pi}\phi_\delta''(u)\,du\wedge d\theta$ (total integral $-\int_{-\delta}^{-\delta/2}\phi_\delta''(u)\,du = 1$). Both Moriwaki §1.8 pairings ($g_1*g_2$ and $g_2*g_1$) yield, with $\psi_0(v) = v\chi(v)^2$ ($v = u/\delta \in [-1, -1/2]$),
   $$
   \widehat{\deg}(\bar{A}^2) = \int_{-\delta}^{-\delta/2}\phi_\delta(u)\phi_\delta''(u)\,du = \int_{-\delta}^{-\delta/2}(\phi_\delta(u)-u)\phi_\delta''(u)\,du = \delta\left(1 - \int_{-1}^{-1/2}(\psi_0'(v))^2\,dv\right) =: -\delta\,C_\chi.
   \tag{M5}
   $$
   Since $\int_{-1}^{-1/2} \psi_0'(v)\,dv = \psi_0(-1/2)-\psi_0(-1) = 1$, Cauchy–Schwarz on $[-1,-1/2]$ (length $1/2$) gives $\int_{-1}^{-1/2}(\psi_0'(v))^2\,dv \ge 2$, hence $C_\chi \ge 1$ and $\widehat{\deg}(\bar{A}^2) \le -\delta < 0$ for **every** smooth cutoff $\chi$. Moreover, since $\psi_0'(-1) = 1 < 2 = \text{mean}(\psi_0')$ and $\psi_0'(-1/2) = 0$, $\psi_0''$ necessarily changes sign on $(-1, -1/2)$, so $c_1(\bar{A})$ is not everywhere positive. For explicit Hermite splines (`Metric.py`, Module 1):
   - $C^2$ quintic $\chi_2(v) = 1 - 10t^3 + 15t^4 - 6t^5$ ($t = 2v+2$): $C_{\chi_2} = \frac{57990}{24871} > 1$;
   - $C^3$ septic $\chi_3(v) = 1 - 35t^4 + 84t^5 - 70t^6 + 20t^7$: $C_{\chi_3} = \frac{717261496}{277272567} > 1$.
   Thus $\frac{1}{l}\widehat{\deg}(\bar{D}^2) = -\alpha^2 C_\chi \delta = O(\alpha^2\delta)$.
5. **Dual-method verification of $\bar{F}^2 = \beta^2(-H - C_\chi\delta)$ (`44-two-modifications.md:75-80,215,223-228`).**
   - *Method 1 (strict-section equation (5) and normal frame $1/U$):* For $U = (T-z)/(ac/b)$, at $p \mid a$ ($p \nmid bc$) $v_p(ac/b) = v_p(a)$ matches the last blowup chart $(T-z)/p^{v_p(a)}$; at $p \mid c$ ($p \nmid ab$) $v_p(ac/b) = v_p(c)$ matches $(T-z)/p^{v_p(c)}$; at $p \mid b$ ($p \nmid ac$, $S=1/T$), $T-z = -zT(S-1/z)$ gives $U = \frac{a p^{v_p(b)}}{bc}\cdot\frac{S-1/z}{p^{v_p(b)}}$ along $B$, where $v_p\big(\frac{a p^{v_p(b)}}{bc}\big) = 0$. Hence $U$ is an exact local equation of $B$ over every prime $p$, so $s' = s_B/U$ has zero finite intersection with $B$ and archimedean norm $\|s'(z)\| = \frac{|T-z|/|z|}{|T-z|/(ac/b)} = \frac{ac/b}{a/b} = c$. Therefore $\widehat{\deg}(\bar{B}^2)_Y = -\log c - C_\chi\delta = -H - C_\chi\delta$.
   - *Method 2 (direct blowup arithmetic on $\mathbb{P}^1_{\mathbb{Z}}$):* Before blowing up, using $s_2 = \frac{X_1}{bX_1+aX_0}s_{[z]}$ ($\operatorname{div} s_2 = [0]$) gives $([z]\cdot[0]) = \log a$ and $\|s_2(z)\| = 1/b$, hence $\widehat{\deg}(\overline{[z]}^2)_{\mathbb{P}^1_{\mathbb{Z}}} = \log(ab) - C_\chi\delta$. Blowing up the regular closed points of contact with $[0],[\infty],[1]$ ($v_p(a), v_p(b), v_p(c)$ times respectively) subtracts $\log a + \log b + \log c$, giving $\widehat{\deg}(\bar{B}^2)_Y = \log(ab) - \log(abc) - C_\chi\delta = -H - C_\chi\delta$. Both methods agree identically, and $\frac{1}{l}\widehat{\deg}(\bar{F}^2) = \beta^2(-H - C_\chi\delta)$.

---

## 3. Independent Recomputation of IR42 §§7–8 and Sharpness Controls

### 3.1. Discriminant algebra (`44-two-modifications.md:230-251`)

Applying eq. (7) twice to metrically trivial $\bar{E}_0$ using $\widehat{\operatorname{ch}}_1(\bar{L}(-\bar{J})) - \widehat{\operatorname{ch}}_1(\bar{L}) = -\bar{J}$ and $\widehat{\operatorname{ch}}_2(\bar{L}(-\bar{J})) - \widehat{\operatorname{ch}}_2(\bar{L}) = -l\bar{J} + \frac{1}{2}\bar{J}^2$ gives $\widehat{c}_1(\bar{E}_2) = -\bar{D}-\bar{F}$ and $\widehat{\operatorname{ch}}_2(\bar{E}_2) = -l_1\bar{D} - l_2\bar{F} + \frac{1}{2}(\bar{D}^2+\bar{F}^2)$. Therefore, identically in $\widehat{\operatorname{CH}}^2(X)_{\mathbb{R}}$,
$$
\widehat{\Delta}(\bar{E}_2)
= \frac{1}{2d}(-\bar{D}-\bar{F})^2 - \widehat{\operatorname{ch}}_2(\bar{E}_2)
= l_1\bar{D} + l_2\bar{F} + \frac{1}{d}\,\bar{D}\bar{F} - \frac{d-1}{2d}\,\bar{D}^2 - \frac{d-1}{2d}\,\bar{F}^2.
\tag{M6}
$$
Substituting §2 into (M6) before taking $\delta \downarrow 0$ yields
$$
0 \le \frac{\alpha}{2}\log d + \beta\mathcal{H} + \frac{\alpha\beta}{d}H + \frac{d-1}{2d}\,\beta^2 H + \frac{d-1}{2d}(\alpha^2+\beta^2)C_\chi\delta.
\tag{M7}
$$
Since $C_\chi > 0$, the finite-$\delta$ error term is strictly positive and vanishes as $\delta \downarrow 0$, recovering eq. (3) (`44-two-modifications.md:36-41`) and Corollary IR42.2 eq. (4) (`44-two-modifications.md:57-67`, where at $\alpha=1/q, \beta=1/(dq)$ the exact $H$-coefficient is $\frac{3d-1}{2d^2 q} = \frac{3}{2dq} - \frac{1}{2d^2 q}$). Every sign in IR42 §§5–7 is verified.

### 3.2. IR42 §8 sign check and the Pythagorean sharp family (`44-two-modifications.md:253-261`)

1. **IR42 §8 verification:** For $(a,b,c) = (1, 11^3, 1332)$, $d=2$, $\theta=(0,1/3)$, $\lambda=(1,-1/11)$, $(\alpha,\beta)=(1/6,1/12)$: separation $1/3 \ge 1/8$, $P^2 = 2$, $1332 = 2^2\cdot 3^2\cdot 37$, $m_2 = m_3 = 1/3$, all other $m_p = 0$, so $e^{6\mathcal{H}} = 2^3/6^2 = 2/9 < 1$ ($\mathcal{H} = \frac{1}{2}\log 2 - \frac{1}{3}\log 6 < 0$) and (3) holds ($2^{56}\cdot 1332^5 \ge 9^8$).
2. **Scope gap of §8 alone:** Because $2/9 > 1/64 = 2^{-6}$, $\mathcal{H} > -\log 2 = -\frac{\alpha}{2\beta}\log d$, so §8 refutes $\mathcal{H} \ge 0$ but does **not** test the signs of the $H$-terms ($\bar{D}\bar{F}$ and $\bar{F}^2$).
3. **Pythagorean sharp family (local conditional deduction):** For coprime $s > t \ge 1$ of opposite parity, set $A = s^2-t^2$, $B = 2st$, $C = s^2+t^2$, $(a,b,c) = (A^2, B^2, C^2)$, $d=2$, $\theta=(0,1/2)$, $\lambda = (sB, tA)$, $\alpha=1/2$, and any $\beta \in (0, 1/2]$. Then $tA - sB = -tC$, $P^2 = CB^2$, $m_p = v_p(B)$ for $p\mid B$, $m_p = 0$ for $p\mid A$, and $m_p = v_p(C)$ for $p\mid C$ (so $\prod_p p^{m_p} = BC$), giving
   $$
   e^{4\mathcal{H}} = \frac{(CB^2)^2}{(BC)^4} = \frac{1}{C^2} = \frac{1}{c} \implies \mathcal{H} = -\frac{1}{4}H \qquad \text{(exact, independent of }\beta\text{)}.
   \tag{M8}
   $$
   Optimizing $\beta = H^{-1/2}$ as $C \to \infty$ shows (3) gives $-\frac{1}{4}H - O(\sqrt{H})$, so the mixed coefficient $-\frac{\alpha}{d} = -\frac{1}{4}$ is **asymptotically sharp**. Even at the smallest member $(s,t)=(2,1)$ ($(a,b,c)=(9,16,25)$), flipping the sign of $\bar{F}^2$ (at $\beta=1/2$: $400 < 625$), flipping $\bar{D}\bar{F}$ (at $\beta=1/2$), flipping $l_1\bar{D}$ (at $\beta=1/100$), or flipping $l_2\bar{F}$ (at $\lambda=(1,100)$) each produces an immediate exact counterexample, and $(s,t)=(1000,1)$ at $\beta=1/10$ falsifies weakening $\frac{1}{d}=\frac{1}{2}$ to $\frac{3}{10}$ (`Metric.py`, NC-1 through NC-6).

---

## 4. Combining $k \ge 3$ and Multirow ($r_j \ge 1$) Modifications: Exact Cancellation Criterion and Extra Terms

Consider $k$ successive elementary modifications $E_0 \supset E_1 \supset \cdots \supset E_k$ along effective Cartier divisors $J_j = \alpha_j\pi^* D_j$ over points $w_j \in \mathbb{P}^1_{\mathbb{C}}\setminus\{0,\infty\}$ with rank-$r_j$ quotients $E_{j-1} \to L_j|_{J_j}$ given by rank-$r_j$ matrices $A_j$ in the $X_i = t^{N\theta_i}e_i$ frame (`CP-S03:25-59`).

### 4.1. Exact Non-Split Bott–Chern and Quotient-Metric Theorem (local conditional deduction)

Let $0 \to E' \to E \xrightarrow{q} L|_J \to 0$ be a rank-$r$ elementary modification on $X$ where $q$ extends on a neighborhood $U_\sigma \supset \operatorname{supp}(J_\sigma)$ to a surjective holomorphic map $\tilde{q}_\sigma: E_\sigma|_{U_\sigma} \to L_\sigma|_{U_\sigma}$ with kernel $V_\sigma = \ker\tilde{q}_\sigma$, induced quotient metric $h_{L,\sigma}^{\mathrm{quot}}$, and second fundamental form $B_\sigma \in \mathcal{A}^{1,0}(U_\sigma, \operatorname{Hom}(V_\sigma, V_\sigma^\perp))$ of $V_\sigma \subset (E_\sigma, h_{E,\sigma})$. In the $C^\infty$ orthogonal splitting $E_\sigma = V_\sigma \oplus L_{1,\sigma}$, the pair bundle $M = E \times_{L|_J} L$ has $C^\infty$ decomposition $V_\sigma \oplus L_{1,\sigma} \oplus L_{2,\sigma}$ with
$$
\bar\partial_M = \begin{pmatrix} \bar\partial_V & -B^* & 0 \\ 0 & \bar\partial_{L_1} & 0 \\ 0 & 0 & \bar\partial_{L_2} \end{pmatrix},
\qquad
h_M = \begin{pmatrix} h_V & 0 & 0 \\ 0 & h\,h_L^{\mathrm{quot}} & -hk\,h_L^{\mathrm{quot}} \\ 0 & -hk\,h_L^{\mathrm{quot}} & h\,h_L^{\mathrm{quot}} \end{pmatrix},
$$
smooth and positive definite across $J$ (via any local holomorphic lift $\sigma_{\mathrm{hol}}: L \to E$ of $\tilde{q}$).

1. **Induced metrics survive even when $B \ne 0$.** For $\mathcal{E}_1: 0 \to E' \to M \to L_2 \to 0$, $S_1 = V \oplus L_1$ gets $h_{E'} = h_V \oplus (h\,h_L^{\mathrm{quot}})$ and its orthogonal complement $W_1(\ell) = (0, k\ell, \ell)$ carries $h_L^{\mathrm{quot}}$. For $\mathcal{E}_2: 0 \to L_2(-J) \to M \to E \to 0$, $S_2 = L_2$ gets $h\,h_L^{\mathrm{quot}}$ and its orthogonal complement $W_2(v,\ell_1) = (v,\ell_1,k\ell_1)$ carries $h_V \oplus h_L^{\mathrm{quot}} = h_E$.
2. **Exact second fundamental forms of $\mathcal{E}_1$ and $\mathcal{E}_2$.** Computing $-A_i^* = \operatorname{Proj}_{S_i}(\bar\partial_M W_i)$ directly:
   - $\bar\partial_M(0, k\ell, \ell) = (-k B^*(\ell), (\bar\partial k)\ell, 0) \in \mathcal{A}^{0,1}(S_1)$, so
     $$\operatorname{tr}(A_1^*\wedge A_1) = k^2\operatorname{tr}(B^*\wedge B) + r\,h\,\bar\partial k \wedge \partial k.$$
   - $\bar\partial_M(v,\ell_1,k\ell_1) = (\bar\partial_V v - B^*(\ell_1), \bar\partial_{L_1}\ell_1, (\bar\partial k)\ell_1 + k\bar\partial_{L_1}\ell_1)$; projecting onto $S_2$ via $(x,y_1,y_2) = (x,y_1,ky_1) + (0,0,y_2-ky_1)$ eliminates $B^*$ identically, leaving $-A_2^*(v,\ell_1) = (0,0,(\bar\partial k)\ell_1)$ and
     $$\operatorname{tr}(A_2^*\wedge A_2) = r\,h\,\bar\partial k \wedge \partial k.$$
3. **Exact Bott–Chern remainder.** Subtracting $\mathcal{E}_1$ from $\mathcal{E}_2$ via Moriwaki §1.9 (p. 12) and Lemma 7.1 (p. 37) yields, in $\widehat{\operatorname{CH}}^2(X)_{\mathbb{R}}$ (with $\tilde{h}_L$ agreeing with $h_L^{\mathrm{quot}}$ on $\operatorname{supp}(k_\sigma)$),
   $$
   \widehat{\operatorname{ch}}_2(\bar{E}') - \widehat{\operatorname{ch}}_2(\bar{E})
   = \Big(\widehat{\operatorname{ch}}_2(L(-\bar{J}),\tilde{h}_L\otimes h_{\mathcal{O}(-J)}) - \widehat{\operatorname{ch}}_2(L,\tilde{h}_L)\Big)
     - a\!\left(\sum_{\sigma \in K_\infty} \frac{\sqrt{-1}}{2\pi}\,k_\sigma^2\,\operatorname{tr}(B_\sigma^*\wedge B_\sigma)\right).
   \tag{M9}
   $$
   Taking $\widehat{\deg}$ (calibrated on the global $\mathbb{P}^1_{\mathbb{Z}}$ Euler sequence $0 \to \mathcal{O}(-1) \to \mathcal{O}^2 \to \mathcal{O}(1) \to 0$ modified at $J=[0]$ with Fubini–Study metrics, where both direct computation and (M9) give $\widehat{\deg}\,\widehat{\operatorname{ch}}_2(\bar{E}') = -\frac{1}{4} + \frac{1}{4} = 0$ and $\widehat{\Delta}(\bar{E}') = \frac{1}{8}$; verified symbolically in `Metric.py`, Module 3):
   $$
   \Delta_{\mathrm{BC}} := \widehat{\deg}\Big(\text{Bott–Chern remainder in }\widehat{\operatorname{ch}}_2\Big) = +\frac{1}{2\pi}\sum_{\sigma\in K_\infty}\int_{U_\sigma}(1-\|s_J\|_\sigma^2)\,|B_\sigma|^2\,d\operatorname{Area}_\sigma \ge 0.
   \tag{M10}
   $$
   Comparing $\widehat{c}_1(L,\tilde{h}_L)\cdot\bar{J}$ against a constant metric $h_L^{\mathrm{const}}$ with $\det\tilde{h}_L = e^{-2\eta_\sigma}\det h_L^{\mathrm{const}}$ ($\eta_\sigma(x)=0$ at $x \in J_\sigma$) adds a second exact term
   $$
   \Delta_{\mathrm{met}} := \widehat{\deg}\Big(\big(\widehat{c}_1(L,\tilde{h}_L)-\widehat{c}_1(L,h_L^{\mathrm{const}})\big)\cdot\bar{J}\Big) = \sum_{\sigma\in K_\infty}\int_{U_\sigma}\eta_\sigma\,c_1(\bar{J}_\sigma).
   \tag{M11}
   $$
   In $\widehat{\Delta}(\bar{E}') = \widehat{\deg}(\frac{1}{2d}\widehat{c}_1^2 - \widehat{\operatorname{ch}}_2)$, $\Delta_{\mathrm{met}}$ enters with $+$ and $\Delta_{\mathrm{BC}}$ enters with $-$, so the **net extra term** in $\widehat{\Delta}(\bar{E}')$ relative to the naive constant-metric split formula is $\Delta_{\mathrm{net}} = \Delta_{\mathrm{met}} - \Delta_{\mathrm{BC}}$.

### 4.2. Regimes Where Bott–Chern Cancellation IS Preserved ($B_\sigma \equiv 0$, $k \ge 3$ and $r_j \ge 1$)

First note that under CP-S03's separation hypothesis (`CP-S03:29-37`), $\min_{i\ne i'}\|\theta_i-\theta_{i'}\|_{\mathbb{R}/\mathbb{Z}} \ge \tau/d$ with $\tau = \sum_{j=1}^k r_j a_j$ implies by circle packing that $\tau \le 1$, hence automatically $0 < a_j \le 1/r_j \le 1$ for every $j$. Also by Moriwaki §1.9 axiom (III), for rank $r_j \ge 1$, $\widehat{\operatorname{ch}}_2(\bar{L}_j(-\bar{J}_j)) - \widehat{\operatorname{ch}}_2(\bar{L}_j) = -l_j\bar{J}_j + \frac{r_j}{2}\bar{J}_j^2$ ($\widehat{\operatorname{ch}}_2(\bar{L}_j)$ cancels), and summing over $j=1,\dots,k$ yields CP-S03 eq. (S03.2) (`CP-S03:50-52`):
$$
\widehat{\Delta}(\bar{E}_k) = \sum_{j=1}^k l_j\bar{J}_j - \sum_{j=1}^k \frac{r_j(d-r_j)}{2d}\,\bar{J}_j^2 + \frac{1}{d}\sum_{1 \le i < j \le k} r_i r_j\,\bar{J}_i\bar{J}_j.
\tag{M12}
$$
Cancellation holds identically ($\Delta_{\mathrm{BC}} = \Delta_{\mathrm{met}} = 0$) in two regimes, **each with exact extra metric/intersection terms for $k \ge 3$**:

1. **Regime 1A — Pairwise disjoint disks ($0 < \alpha_j \le 1$, induced rank-$r_j$ metric):** Choose pairwise disjoint disks $\Delta_j = \{|T-w_j| < R_j\}$ avoiding $\{0,\infty\}$ (always possible for finite distinct $w_1,\dots,w_k \in \mathbb{C}^\times$). Set $D_{w_j} := \operatorname{diag}\big(|w_j|^{-2\theta_1},\dots,|w_j|^{-2\theta_d}\big)$ (with positive square root $D_{w_j}^{1/2} = \operatorname{diag}(|w_j|^{-\theta_1},\dots,|w_j|^{-\theta_d})$). On $\Delta_j$, $(E_{j-1},h_{j-1}) = (E_0,h_0)$ is constant orthonormal, $Q_j^{(x)} = A_j\operatorname{diag}(t(x)^{-N\theta_i})$ is constant mod $J_j$, and its Gram matrix
   $$
   G_{\mathrm{quot},j}^{-1} = Q_j^{(x)}(Q_j^{(x)})^* = A_j D_{w_j} A_j^* = (A_j D_{w_j}^{1/2})(A_j D_{w_j}^{1/2})^*
   $$
   is **strictly independent of the sheet $x \in \pi^{-1}(w_j)$** (all roots of unity $\xi_x^{-N\theta_i}$ cancel in $D_x D_x^*$). Thus $B_\sigma \equiv 0$, the tensor-product pair metric $H_{\mathrm{std}}\otimes G_{\mathrm{quot},j}$ gives exact Bott–Chern cancellation, and (M12) holds.
   - **Exact extra terms for $k \ge 3$:**
     - *Unavoidable disk-shrinking self-intersection cost:* Among any $k \ge 3$ points $w_1,\dots,w_k \in \mathbb{R}^\times$, at least two share a sign ($0 < w_1 < w_2$ or $w_2 < w_1 < 0$), and for $0 < w_1 < w_2$ the maximal disk $\{|T-w_1|<w_1\}$ is strictly contained in $\{|T-w_2|<w_2\}$ (since $(x-w_2)^2+y^2-w_2^2 = (x-w_1)^2+y^2-w_1^2 - 2(w_2-w_1)x < 0$). Shrinking $R_j < |w_j|$ shifts $\widehat{\deg}(\bar{D}_{j,R_j}^2)$ by exactly $+\log(R_j/|w_j|) < 0$ (matching IR44's $-\log 8$ at $R_1=1/8$, `46-number-fields.md:113`), adding $+\frac{r_j(d-r_j)}{2d}\alpha_j^2\log(|w_j|/R_j) > 0$ to $\widehat{\Delta}(\bar{E}_k)$.
     - *All $\binom{k}{2}$ cross-intersections:* $+\frac{1}{d}\sum_{i<j} r_i r_j\,\bar{J}_i\bar{J}_j$ (purely finite when disks are disjoint).
     - *Integral/vertical surjectivity:* At primes $p$ where $\ge 3$ sections collide (or for $r_j \ge 2$), surjectivity of $E_{j-1} \to L_j|_{J_j}$ on all vertical components of $X$ is not automatic (`CP-S03:45`).
2. **Regime 1B — Nested flat-region disks ($\Delta_j \subset \Delta_i^{\mathrm{flat}}$ for $i < j$, $0 < \alpha_j \le 1$; generalizing IR44 §3, `46-number-fields.md:105-119`, to $k \ge 3$):** If $\Delta_j$ lies strictly inside the inner flat disk $\{0 < |T-w_i| < R_i e^{-\delta_i}\}$ of $\Delta_i$, then $(E_i, h_i)$ is flat on $\Delta_j$ with holomorphic orthonormal frame given by $V_i$ together with $((T-w_i)/R_i)^{\alpha_i} V_i^\perp$. Re-framing $q_j$ mod $J_j$ preserves $B_\sigma \equiv 0$ and exact Bott–Chern cancellation. Even in a $k=3$ nested chain $\Delta_3 \subset \Delta_2^{\mathrm{flat}} \subset \Delta_1^{\mathrm{flat}}$, the sheet phase $U_\omega = \Pi_{V_1} + \omega\Pi_{V_1^\perp}$ cancels identically in $F_1(w_3)F_2(w_3)(F_1(w_3)F_2(w_3))^*$, so $G_{\mathrm{quot},3}$ remains sheet-independent.
   - **Exact extra terms:** (i) non-commuting projector coupling $F_1(w_3)F_2(w_3)$ inside $h_{L_3}$ ($[\Pi_{V_1^\perp}, \Pi_{V_2^\perp}] \ne 0$ for generic $k \ge 3$), and (ii) exact archimedean Green cross-terms $+\frac{r_i r_j}{d}\alpha_i\alpha_j\log\frac{R_i}{|w_j-w_i|} > 0$ in $\bar{J}_i\bar{J}_j$ for every nested pair $i < j$ (note: for two nested disks at the **same** center $w$ with $\delta_2 > 2\delta_1$, the $O(\delta)$ cross-integral $\int_{-1}^{-1/2} v\,\psi_0''(v)\,dv = 0$ vanishes identically).

### 4.3. Regimes Where Bott–Chern Cancellation FAILS (Exact Nonzero Remainders)

1. **Regime 2 — Overlapping curvature annuli / non-flat $(E_{j-1}, h_{j-1})$ on $\Delta_j$:** Suppose step $j$ ($r_j = 1$, constant row $q_j = (a,b)$ with $A_0 = \|a\|^2 > 0$ on $V_i$ and $B_0 = \|b\|^2 > 0$ on $V_i^\perp$) has disk $\Delta_j$ overlapping the support of an earlier weight $h_{j-1} = I_{V_i} \oplus e^{-2\phi_i} I_{V_i^\perp}$ (without flat re-framing, or overlapping the curvature annulus $A_i$ where $\partial\bar\partial\phi_i \ne 0$ so no flat re-framing exists). Then $h_{L_j}^{\mathrm{quot}} = (A_0 + e^{2\phi_i}B_0)^{-1}$, and setting $p(z) = \frac{A_0}{A_0 + e^{2\phi_i(z)}B_0} \in (0,1)$:
   $$
   |B_j(z)|^2 = 4\,p(z)\big(1-p(z)\big)\,|\partial\phi_i(z)|^2 > 0,
   \qquad
   dd^c\eta_j = -\frac{1}{2}(1-p)\,c_1(\bar{J}_i) + \frac{1}{2\pi}|B_j|^2\,d\operatorname{Area}.
   \tag{M13}
   $$
   Integrating $\Delta_{\mathrm{met}}^{(j)} = \int g_{\bar{J}_j} dd^c\eta_j$ by parts and subtracting $\Delta_{\mathrm{BC}}^{(j)}$ yields the exact net extra term in $\widehat{\Delta}(\bar{E}_j)$:
   $$
   \Delta_{\mathrm{net}}^{(j)} = -\frac{1}{2}\sum_\sigma \int_{X_\sigma}(1-p_\sigma)\,g_{\bar{J}_j,\sigma}\,c_1(\bar{J}_{i,\sigma}) + \frac{1}{2\pi}\sum_\sigma \int_{X_\sigma}\Psi(g_{\bar{J}_j,\sigma})\,|B_{j,\sigma}|^2\,d\operatorname{Area}_\sigma,
   \qquad
   \Psi(x) := x - (1 - e^{-x}) \ge 0,
   \tag{M14}
   $$
   together with the archimedean cross-curvature term $+\frac{r_i r_j}{2d}\sum_\sigma \int g_{\bar{J}_j,\sigma}\,c_1(\bar{J}_{i,\sigma})$ inside $\frac{r_i r_j}{d}\bar{J}_i\bar{J}_j$. Because the angle weight $-(1-p_\sigma)/2$ differs from $+r_i r_j/(2d)$, these cross-curvature integrals do not cancel.
2. **Regime 3 — Higher-order thickening ($\alpha_j > 1$, non-constant row mod $J_j$):** When $\alpha > 1$ (violating circle-packing $\tau \le 1$ or merging same-row thickenings at one point), $w_i(\zeta) = t(x)^{-N\theta_i}(1+\zeta)^{-\theta_i}$ is non-constant mod $\mathcal{O}(-J)$, giving Fubini–Study second fundamental form at $\zeta = 0$:
   $$
   |B(0)|^2 = \frac{d\sum_{i=1}^d \theta_i^2 - (\sum_{i=1}^d \theta_i)^2}{d^2} = \frac{1}{d}\sum_{i=1}^d(\theta_i - \bar{\theta})^2 = \operatorname{Var}(\theta) > 0.
   $$
   Since $dd^c\eta = \frac{1}{2\pi}|B|^2\,d\operatorname{Area}$, both $\Delta_{\mathrm{BC}} > 0$ and $\Delta_{\mathrm{met}} > 0$ are strictly nonzero, and because $\Psi(x) = x - (1-e^{-x}) > 0$ for all $x > 0$, $\Delta_{\mathrm{met}}$ strictly dominates $\Delta_{\mathrm{BC}}$: as $\delta \downarrow 0$,
   $$
   \frac{1}{l}\Delta_{\mathrm{net}} = \frac{1}{2\pi l}\sum_\sigma\int_{|\zeta|<R}\left(2\alpha\log\frac{R}{|\zeta|} - 1 + \left(\frac{|\zeta|}{R}\right)^{2\alpha}\right)|B(\zeta)|^2\,d\operatorname{Area} = R^2\operatorname{Var}(\theta)\,\frac{\alpha^2}{2(\alpha+1)} + O(R^4) > 0,
   \tag{M15}
   $$
   weakening the Bogomolov–Gieseker bound; shrinking $R \to 0$ cannot remove this without incurring $+\frac{r(d-r)}{2d}\alpha^2\log(|w|/R) \to +\infty$ in $-\frac{r(d-r)}{2d}\bar{J}^2$.
3. **Regime 4 — Multirow ($r_j \ge 2$) with naive diagonal metric instead of $G_{\mathrm{quot},j}$:** With $D_{w_j} := \operatorname{diag}\big(|w_j|^{-2\theta_1},\dots,|w_j|^{-2\theta_d}\big)$, the squared norm of the $\nu$-th weighted row $(Q_j^{(x)})_\nu$ is $\|(A_j D_{w_j}^{1/2})_\nu\|^2 = (A_j D_{w_j} A_j^*)_{\nu\nu} = \sum_{i=1}^d |A_{j,\nu i}|^2 |w_j|^{-2\theta_i}$. Replacing $G_{\mathrm{quot},j} = (A_j D_{w_j} A_j^*)^{-1}$ by the naive diagonal product $\operatorname{diag}\big((A_j D_{w_j} A_j^*)_{\nu\nu}^{-1}\big)$ breaks the induced-metric hypothesis of Moriwaki Lemma 7.1 and shifts $\widehat{\deg}(\bar{L}_j)$ by the exact Hadamard/Gram defect
   $$
   \widehat{\deg}(\bar{L}_j^{\mathrm{quot}}) - \widehat{\deg}(\bar{L}_j^{\mathrm{diag}}) = \frac{1}{2}\log\frac{\det(A_j D_{w_j} A_j^*)}{\prod_{\nu=1}^{r_j}\|(A_j D_{w_j}^{1/2})_\nu\|^2} = \frac{1}{2}\log\frac{\det(A_j D_{w_j} A_j^*)}{\prod_{\nu=1}^{r_j}(A_j D_{w_j} A_j^*)_{\nu\nu}} \le 0,
   $$
   strictly negative whenever the $D_{w_j}$-weighted rows $(A_j D_{w_j}^{1/2})_\nu$ are non-orthogonal (equal to $0$ iff they are orthogonal, e.g. $A_j = I_2$ with $D_{w_j} = \operatorname{diag}(1/4, 1/16)$; for $A_j = \begin{pmatrix}1&1\\1&2\end{pmatrix}$ and $D_{w_j} = \operatorname{diag}(1/4, 1/16)$, the ratio is $\frac{1/64}{5/32} = \frac{1}{10} < 1$, whereas misusing $D_{w_j}$ in place of $D_{w_j}^{1/2}$ in the denominator gives $\frac{256}{85} > 1$, reversing the sign).
