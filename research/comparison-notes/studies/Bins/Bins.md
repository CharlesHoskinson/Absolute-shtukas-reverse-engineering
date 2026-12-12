# Varying-Degree Uniformity, Unit Ambiguity, and Torsion Audit of `Energy.md` and `Projective.md`

## Main claim

This document presents a line-by-line mathematical audit of:
- `rounds/085/Energy.md` (lines 1–37), and
- `rounds/086/Projective.md` (lines 1–42),

together with the unit-packing lemma they invoke from `rounds/084/Moment.md` (lines 21–29), the height/ideal conventions of `rounds/085/Packing.md` (lines 1–7), and the downstream/test context in `rounds/084/Norm.md` (lines 1–26), `rounds/085/Bound.md` (lines 1–53), `rounds/085/Quadratic.md` (lines 1–11), `rounds/085/check.py` (lines 1–89), `rounds/086/Bound.md` (lines 1–39), `rounds/086/Tests.md` (lines 1–5), `rounds/086/check.py` (lines 1–81), `rounds/088/Status.md` (lines 1–13), `formal/PowerSaving.lean` (lines 1–29), `formal/SelectivePacking.lean` (lines 1–56), and `formal/ChargeMoment.lean` (lines 1–34).

Neither `rounds/085/Energy.md` nor `rounds/086/Projective.md` depends on external PDF pages or on Brox's trace-norm comparison conjecture: as recorded in `rounds/084/Moment.md:3` and `rounds/085/Bound.md:5`, the counting arguments rely solely on the product formula, Dedekind ideal arithmetic, Dirichlet's unit theorem, and Minkowski's convex body theorem. No target Diophantine inequality (abc, Vojta, or comparison norm lower bound) is used anywhere in the proofs or in this audit, and no general claim is inferred from finite computation.

### Audit Outcome (Local Conditional Deduction Pending Independent Review)

1. **Main inequalities hold uniformly in $d = [F:\mathbb{Q}]$.** Both `rounds/085/Energy.md:9,17` (equations (1)–(2), under $h \le H$, $\delta \le H + C_\delta$, $k \in \{2,3,5\}$) and `rounds/086/Projective.md:7–8` (equation (1), for all $h \le H$, all integers $k \ge 2$, and **without** any upper bound on $\delta$) admit a complete, $d$-uniform proof with explicit $d$-independent constants, no dependence on the regulator $R_F$, and full validity under arbitrary non-principal class groups and arbitrary torsion $\mu(F)$ (including $k \mid |\mu(F)|$ and $k^2 \mid |\mu(F)|$). Specifically, with $E = 1 + H/\log(H+2)$:
   - **Theorem A** (repairing and making explicit `rounds/085/Energy.md:9,17`): for every number field $F$ of degree $d \ge 1$, every $H \ge 0$, every $k \in \{2,3,5\}$, and every nonempty unit bin with $h \le H$,
     $$q \le R - M + 41 E,$$
     and when $\delta \le H$ (explicit general formula in $C_\delta$ and $k$ given in Section 5),
     $$2q \le 2\delta + R + M - x + 220 E.$$
   - **Theorem B** (repairing and making explicit `rounds/086/Projective.md:7–8`): for every number field $F$ of degree $d \ge 1$, every $\delta \ge 0$, every $H \ge 0$, every integer $k \ge 2$, and every nonempty unit bin with $h \le H$,
     $$2q \le R - r_c - x + \tau_k + \max(q, 2r_c) + 134 E + 3\log k,$$
     $$2q \le R + M - x + \tau_k + 134 E + 3\log k.$$
     In particular, the $k$-dependence in `rounds/086/Projective.md:3,7–8` is strictly **logarithmic** ($3\log k$), whereas `rounds/085/Energy.md:25,31` scales linearly in $k$.
2. **Four concrete proof-level defects/omissions identified and repaired (Audit Flags F1–F4).** Although the target inequalities hold, the source prose contains four specific imprecisions that require explicit repair for a rigorous uniform proof:
   - **F1 (`rounds/085/Energy.md:13`) — Conflation of fixed-radical exponent choices with fixed-ideal divisor counts.** On large primes ($N\mathfrak{p} > Y$), `Energy.md:13` claims *"the product of the factors $(1+\text{exponent})$ is $\exp(O(dE))$"* to count exponent choices for a fixed radical. That formula counts divisors of a fixed ideal, not exponent tuples for a fixed radical (and can strictly undercount: NC8). Repaired in Lemma 2 via the hockey-stick identity $\binom{S_2}{m_2} \le 2^{S_2}$.
   - **F2 (`rounds/085/Energy.md:23`) — Omission of convex-body volume factor $2^{r_1}\pi^{r_2}$ and Minkowski factor $2^d$.** `Energy.md:23` compares $\prod_{v \mid \infty} R_v^{d_v}$ directly against $\operatorname{covol}(J^{-1}) = 2^{-r_2}\sqrt{|\mathrm{disc}\, F|}/NJ$. Repaired in Lemma 5 across all signatures $(r_1, r_2)$: in real/imaginary coordinates $\mathbb{R}^{r_1} \times \mathbb{R}^{2r_2}$, $\operatorname{vol}_d(K_c) / (2^d \operatorname{covol}(J^{-1})) = c^d (\pi/2)^{r_2}$, giving margin $2^d (\pi/2)^{r_2} \ge 2^d$ at $c=2$ (and already $\ge 1$ at $c=1$).
   - **F3 (`rounds/085/Energy.md:3,25,31` vs `rounds/086/Projective.md:3,24,34,42`) — Exact role of $\delta \le H + C_\delta$ and linear vs logarithmic $k$-dependence.** Dropping $\delta \le H + O(1)$ falsifies `Energy.md:25,31`'s intermediate $O(H+1)$ height and ideal-size bounds (NC7); by contrast, `Projective.md` requires no bound on $\delta$ at any step.
   - **F4 (`rounds/085/Energy.md:7,15,29,31`, `rounds/086/Projective.md:3,5,12,20,34`) — Implicit bin-width slack, torsion kernel sharpness, and root-of-unity collision analysis.** Unit-bin slack shifts $|\mathrm{rad}\, Y| = r_a - x$ by up to $+2$ and $r_i$ by up to $+1$ (explicitly tracked in Theorems A–B). The cyclic torsion factor $\gcd(w_F, k)$ in $|\mathcal{O}_F^\times / \mathcal{O}_F^{\times k}| = \gcd(w_F, k) k^{r_1+r_2-1} \le k^{r_1+r_2} \le k^d$ cannot be dropped (NC3). Choosing one $k$-th root $u$ per ordered off-diagonal pair preserves injectivity even when $k^2 \mid w_F$ and $t/t'$ is a root of unity making $P_k(z)$ a unit (verified exactly in $\mathbb{Q}(\zeta_8)$, $\mathbb{Q}(\zeta_9)$, and $\mathbb{Q}(\zeta_{25})$ in `Bins.py` Suite 6A).

---

## 2. Exact Notation, Height Conventions, and Analytic Helpers

Let $F/\mathbb{Q}$ be a number field of degree $d = [F:\mathbb{Q}] = r_1 + 2r_2$, ring of integers $\mathcal{O}_F$, discriminant $\mathrm{disc}\, F$, root-of-unity group $\mu(F)$ of even order $w_F = |\mu(F)|$, fractional ideal group $I_F$, class group $\mathrm{Cl}(F)$, and normalized log discriminant $\delta = \frac{1}{d}\log|\mathrm{disc}\, F| \ge 0$ (`rounds/085/Energy.md:3`, `rounds/086/Projective.md:3`).

- **Normalized ideal size.** For any nonzero integral ideal $I \subseteq \mathcal{O}_F$, $|I| = \frac{1}{d}\log NI \ge 0$ (`rounds/085/Packing.md:3`, `rounds/086/Projective.md:3`).
- **Primitive ideals and projective height.** For a projective point $P = (a:b:c) \in \mathbb{P}^2(F)$ with $a+b=c$ and $abc \ne 0$, let $J = (a)+(b)+(c)$ be the common fractional ideal. Because $a+b=c$, we have $(a)+(b) = (a)+(c) = (b)+(c) = J$, so $I_1 = (a)J^{-1}$, $I_2 = (b)J^{-1}$, $I_3 = (c)J^{-1}$ are pairwise coprime nonzero integral ideals (`rounds/085/Packing.md:3`). With archimedean weights $d_v = 1$ (real) and $d_v = 2$ (complex), ordinary complex absolute value $|\cdot|_v$, and $M_v = \max(|a|_v, |b|_v, |c|_v)$, the projective max-height is
  $$h(P) = \frac{1}{d}\sum_{v \mid \infty} d_v \log M_v - \frac{1}{d}\log NJ = \frac{1}{d}\sum_{\sigma : F \hookrightarrow \mathbb{C}} \log M_\sigma - \frac{1}{d}\log NJ.$$
  By the product formula $\sum_\sigma \log|\sigma(a)| = \log N(a) = \log NJ + \log NI_1$, we have $h_i := |I_i| \le h(P)$ (`rounds/085/Packing.md:3`), and for any quotient $x_i/x_j$, $h(x_i/x_j) \le h(P) \le H$ (`rounds/086/Projective.md:12`).
- **Whole prime-power split.** For $k \ge 2$ and coordinate $i$, we split $I_i = X^k Y$ by assigning to $X^k$ a specified collection of **whole** prime powers $\mathfrak{p}^{e_\mathfrak{p}}$ with $k \mid e_\mathfrak{p}$ (`rounds/085/Energy.md:7`, `rounds/086/Projective.md:5`). Because whole prime powers are assigned, $\gcd(X, Y) = \mathcal{O}_F$, so $\mathrm{rad}(I_i) = \mathrm{rad}(X)\cdot \mathrm{rad}(Y)$ and $|\mathrm{rad}\, Y| = r_i - x$ where $r_i = |\mathrm{rad}\, I_i|$ and $x = |\mathrm{rad}\, X|$. Dropping the whole-prime-power condition breaks $|\mathrm{rad}\, Y| = r_i - x$ (`Bins.py` NC5).
- **Error scale and unit bins.** For $H \ge 0$, set $E = 1 + H/\log(H+2) \ge 1$ (`rounds/085/Energy.md:5`, `rounds/086/Projective.md:3`). Fix one nonempty bin of points with $h(P) \le H$ in which each of $r_1, r_2, r_3, x$ lies in a fixed half-open interval of width $1$, and let $(r_1, r_2, r_3, x)$ denote the exact values of a representative point $P_0$ in the bin (with $R = r_1 + r_2 + r_3$, $M = \max_i r_i$). Then every point $P$ in the bin satisfies:
  $$r_m(P) \le r_m + 1 \quad (m \in \{1,2,3\}), \qquad |\mathrm{rad}\, Y(P)| = r_i(P) - x(P) \le r_i - x + 2.$$
  Note also that summing over all $(\lfloor H \rfloor + 1)^4$ bins contributes at most $\frac{4}{d}\log(H+1) \le 4\log(H+2) < 4E$ to normalized log counts, uniformly in $d \ge 1$.

### Elementary Helper Bounds (All $H \ge 0$, Certified in `Bins.py` Suite 1)

- **Helper H1:** $\log(H+2) < E$ for all $H \ge 0$.
  *Proof.* Set $f(H) = H + \log(H+2) - (\log(H+2))^2$. At $H=0$, $f(0) = \log 2 (1 - \log 2) > 0$. For $x = H+2 \ge 2$, $f'(H) = (x + 1 - 2\log x)/x$; since $g(x) = x + 1 - 2\log x$ has $g'(x) = 1 - 2/x \ge 0$ and $g(2) = 3 - \log 4 > 0$, we have $f'(H) > 0$ for all $H \ge 0$. Hence $f(H) > 0$, i.e. $\log(H+2) < 1 + H/\log(H+2) = E$. $\square$
- **Helper H2:** $\sqrt{H}\log(H+2) < 3 H/\log(H+2) < 3E$ for all $H \ge 4$.
  *Proof.* For $H \ge 4$, $H + 2 \le \frac{3}{2} H$. Writing $u = \log(H+2) > 0$, we have $e^{u/4} \ge e \cdot (u/4)$, so $u^2 e^{-u/2} \le 16/e^2$. Thus $(\log(H+2))^2 / \sqrt{H} \le \sqrt{3/2} \cdot 16/e^2 < 11/4 < 3$. $\square$
- **Helper H3:** $(H+1)/\log(\sqrt{H}) < \frac{7}{2} H/\log(H+2) < \frac{7}{2} E$ for all $H \ge 4$.
  *Proof.* Both $(H+1)/H$ and $\log(H+2)/\log H$ are strictly decreasing on $[4, \infty)$. At $H=4$, $\frac{2(H+1)}{H} \frac{\log(H+2)}{\log H} = \frac{5}{2} \frac{\log 6}{\log 4} < \frac{7}{2}$ (certified in `Bins.py` Suite 1). $\square$
- **Helper H4:** $4/\log(3/2) < 10$ (since $e^2 < (3/2)^5 = 243/32$) and $4\log 2/\log(3/2) < 7$ (exact integer inequality $2^4 \cdot 2^7 = 2048 < 2187 = 3^7$).

---

## 3. Uniform Lemmas with Explicit $d$-Independent Constants

### Lemma 1 (Uniform Ideal Count — auditing `rounds/085/Energy.md:13`)

For every number field $F$ of degree $d \ge 1$, every $H \ge 0$, and every $L \ge 0$,
$$\#\{I \subseteq \mathcal{O}_F : |I| \le L\} \le \exp\left(d\left(L + \frac{L}{H+1} + \log(H+2)\right)\right).$$
In particular, if $L \le C_L (H+1)$, the count is at most $\exp(d(L + C_L + \log(H+2))) \le \exp(d(L + (C_L + 1)E))$.

*Proof.* For any $\sigma > 1$, Rankin's trick gives $\sum_{NI \le e^{dL}} 1 \le e^{d\sigma L}\zeta_F(\sigma)$. Above every rational prime $p$, the prime ideals $\mathfrak{p} \mid p$ satisfy $\sum_{\mathfrak{p} \mid p} e_\mathfrak{p} f_\mathfrak{p} = d$, so there are at most $d$ such prime ideals and each satisfies $N\mathfrak{p} = p^{f_\mathfrak{p}} \ge p$. Hence $\prod_{\mathfrak{p} \mid p} (1 - (N\mathfrak{p})^{-\sigma})^{-1} \le (1 - p^{-\sigma})^{-d}$, and taking the product over all $p$ yields $\zeta_F(\sigma) \le \zeta(\sigma)^d$. Setting $\sigma = 1 + 1/(H+1)$ gives $\zeta(\sigma) \le 1 + \int_1^\infty x^{-\sigma}\,dx = 1 + (H+1) = H+2$, whence the bound follows. Helper H1 gives $\log(H+2) < E$. $\square$

### Lemma 2 (Uniform Fixed-Radical Exponent-Choice Count — repairing Audit Flag F1 at `rounds/085/Energy.md:13`)

Let $R_0 \subseteq \mathcal{O}_F$ be any fixed squarefree integral ideal, let $H \ge 0$, and let $B = C_B(H+1)$ with $C_B \ge 1$. Let $\mathcal{E}(R_0; B) = \{I \subseteq \mathcal{O}_F : \mathrm{rad}(I) = R_0, \; |I| \le B\}$. Then
$$\#\mathcal{E}(R_0; B) \le \exp\Big(\big(5 C_B + 6 + 3\log(2 C_B + 1)\big) d E\Big).$$
Combined with Lemma 1, for any $L \in [0, C_B(H+1)]$,
$$\#\{I \subseteq \mathcal{O}_F : |\mathrm{rad}\, I| \le L, \; |I| \le C_B(H+1)\} \le \exp\Big(d\big(L + (6 C_B + 7 + 3\log(2C_B + 1)) E\big)\Big).$$
For $C_B = 1$ (covering $|I| \le H$), $5 + 6 + 3\log 3 < 15$ and $6 + 7 + 3\log 3 < 17$, giving $\#\mathcal{E}(R_0; H+1) \le \exp(15 d E)$ and $\#\{I : |\mathrm{rad}\, I| \le L, |I| \le H\} \le \exp(d(L + 17 E))$.

*Audit note (Flag F1).* `rounds/085/Energy.md:13` writes for large primes: *"For larger norms the total exponent is $O(dH/\log H)$, hence the product of the factors $(1+\text{exponent})$ is $\exp(O(dE))$."* That sentence conflates the divisor count $\prod (1 + a_\mathfrak{p})$ of a fixed ideal $I$ with the exponent-choice count for a fixed radical $R_0$ (where the exponents are not fixed; indeed for $m_2 = 2, S_2 = 6$, the fixed-ideal divisor product $2^{m_2} = 4$ is strictly smaller than the actual composition count $\binom{6}{2} = 15$, cf. `Bins.py` NC8). The valid proof uses weak compositions on small primes and positive compositions via the hockey-stick identity on large primes.

*Proof.* Set $Y = \max(2, \sqrt{H})$ and partition $\{\mathfrak{p} \mid R_0\}$ into $\mathcal{P}_1 = \{\mathfrak{p} : N\mathfrak{p} \le Y\}$ ($m_1 = |\mathcal{P}_1|$) and $\mathcal{P}_2 = \{\mathfrak{p} : N\mathfrak{p} > Y\}$ ($m_2 = |\mathcal{P}_2|$).
1. **Small primes ($\mathcal{P}_1$).** Every $\mathfrak{p} \in \mathcal{P}_1$ lies over a rational prime $p \le Y$, so $m_1 \le d\pi(Y) \le dY$. Write $e_\mathfrak{p} = 1 + b_\mathfrak{p}$ with $b_\mathfrak{p} \ge 0$; then $\sum_{\mathfrak{p} \in \mathcal{P}_1} b_\mathfrak{p} \le \lfloor S_1 \rfloor$ where $S_1 = d B / \log 2$. For $m_1 = 0$ there is $1$ choice; for $m_1 \ge 1$, the number of weak compositions with total $\le \lfloor S_1 \rfloor$ is
   $$\binom{\lfloor S_1 \rfloor + m_1}{m_1} \le \left(\frac{e(S_1 + m_1)}{m_1}\right)^{m_1} \le \exp\left(dY \left(1 + \log\left(1 + \frac{C_B(H+1)}{Y\log 2}\right)\right)\right),$$
   using $\binom{N}{k} \le (eN/k)^k$ and strict monotonicity of $x \mapsto x + x\log(1 + S_1/x)$ for $x > 0$ (derivative $1 + \log(1+u) - u/(1+u) > 0$).
   - If $0 \le H < 4$ ($Y = 2$): $H+1 < 5$ and $5/(2\log 2) < 4$, so $2(1 + \log(1 + 4C_B)) \le 2 + 2\log 2 + 2\log(2C_B + 1) < 3(2 + \log(2C_B + 1)) \le 3(2 + \log(2C_B+1)) E$.
   - If $H \ge 4$ ($Y = \sqrt{H}$): $(H+1)/(\sqrt{H}\log 2) \le \frac{5}{4\log 2}\sqrt{H} < 2\sqrt{H}$ (since $e^5 < 256 = 2^8$), so $1 + 2C_B\sqrt{H} \le (2C_B+1)(H+2)$, and since $\log(H+2) \ge \log 6 > 1$, $1 + \log(1 + 2C_B\sqrt{H}) \le (2 + \log(2C_B+1))\log(H+2)$. Multiplying by $\sqrt{H}$ and applying Helper H2 yields $\le 3(2 + \log(2C_B+1)) E$.
2. **Large primes ($\mathcal{P}_2$).** Every $I \in \mathcal{E}(R_0; B)$ has $(e_\mathfrak{p})_{\mathfrak{p} \in \mathcal{P}_2} \in \mathbb{Z}_{\ge 1}^{m_2}$ with $\sum_{\mathfrak{p} \in \mathcal{P}_2} e_\mathfrak{p} \le S_2 := \lfloor d B / \log Y \rfloor$. If $m_2 = 0$ there is $1 \le 2^{S_2}$ tuple; if $m_2 > S_2$ there are $0$; if $1 \le m_2 \le S_2$, the hockey-stick identity gives
   $$\sum_{s = m_2}^{S_2} \binom{s-1}{m_2-1} = \binom{S_2}{m_2} \le 2^{S_2} \le \exp\left(\frac{C_B \log 2}{\log Y} d(H+1)\right).$$
   - If $0 \le H < 4$ ($Y = 2$): $\frac{C_B \log 2}{\log 2}(H+1) < 5 C_B \le 5 C_B E$.
   - If $H \ge 4$ ($Y = \sqrt{H}$): Helper H3 gives $\frac{C_B \log 2}{\log \sqrt{H}}(H+1) < \frac{7\log 2}{2} C_B E < 5 C_B E$.
3. Multiplying the two factors gives $\#\mathcal{E}(R_0; B) \le \exp((5C_B + 6 + 3\log(2C_B+1)) d E)$. Combining with Lemma 1 for $R_0$ (with $C_L = C_B$, adding $(C_B + 1)E$) yields the second bound. $\square$

### Lemma 3 (Uniform Ideal Divisor Bound — auditing `rounds/085/Energy.md:13`)

For every nonzero integral ideal $I \subseteq \mathcal{O}_F$ with $|I| \le C_B(H+1)$ ($C_B \ge 1, H \ge 0$),
$$\tau(I) = \prod_{\mathfrak{p}^a \parallel I} (1 + a) \le \exp\Big(\big(5 C_B + 3 + 3\log(2 C_B + 1)\big) d E\Big).$$
In particular: for $C_B = 1$, $\tau(I) \le \exp(12 d E)$; for $C_B = 3$ (covering $|D| \le 3H + \log 2 \le 3(H+1)$ in `rounds/086/Projective.md:24`), $18 + 3\log 7 < 24$ (since $7^3 = 343 < e^6$), so $\tau(D) \le \exp(24 d E)$ and $\tau(D)^2 \le \exp(48 d E)$.

*Proof.* Split $\mathfrak{p} \mid I$ at $Y = \max(2, \sqrt{H})$. On $\mathcal{P}_1$ ($m_1 \le dY$), AM-GM and monotonicity of $x \mapsto x\log(1 + S_1/x)$ yield $\prod_{\mathcal{P}_1} (1 + a_\mathfrak{p}) \le (1 + C_B(H+1)/(Y\log 2))^{dY} \le \exp(3(1 + \log(2C_B+1)) d E)$ by the exact same small-$H$/large-$H$ case split as in Lemma 2 (without the extra $e^{m_1}$ factor). On $\mathcal{P}_2$, $1 + a \le 2^a$ for all $a \in \mathbb{Z}_{\ge 0}$ gives $\prod_{\mathcal{P}_2} (1 + a_\mathfrak{p}) \le 2^{\sum_{\mathcal{P}_2} a_\mathfrak{p}} \le \exp(\frac{C_B\log 2}{\log Y} d(H+1)) \le \exp(5 C_B d E)$. $\square$

### Lemma 4 (Uniform Regulator-Free Unit-Multiplicity Bound — auditing `rounds/085/Energy.md:15` and `rounds/084/Moment.md:21–29`)

For every number field $F$ of degree $d = r_1 + 2r_2 \ge 1$, every fixed fractional ideal $\mathfrak{a} \in I_F$, and every $T \ge 0$,
$$\#\{\alpha \in F^\times : (\alpha) = \mathfrak{a}, \; h(\alpha) \le T\} \le 3^d \left(1 + \frac{4T}{\log(3/2)}\right)^{r_1 + r_2 - 1} \le 3^d \left(1 + \frac{4T}{\log(3/2)}\right)^d.$$
In particular, by Helper H4 ($4/\log(3/2) < 10$, $4\log 2/\log(3/2) < 7$) and Helper H1 ($\log(H+2) < E$):
- For $T = H$: $\le \exp(5 d E)$ (since $\log 30 + 1 < 5$).
- For $T = 2H$: $\le \exp(6 d E)$ (since $\log 60 + 1 < 6$).
- For $T = 4H + (k+1)\log 2$ ($k \ge 2$): $\le \exp(d(6 E + \log k))$ (since $3(40+7k)/k \le 81 < e^5$, so $\log(120+21k) + \log(H+2) < 5 + \log k + E \le 6E + \log k$).
- For general $T \le C_T(H+1)$ ($C_T \ge 1$): $\le \exp(d(\log(30(C_T+1)) + 1)E)$.

*Proof.* If the fiber is empty the bound is trivial. Otherwise fix $\alpha_0$ in the fiber; for every $\alpha$ in the fiber, $\eta = \alpha/\alpha_0 \in \mathcal{O}_F^\times$ satisfies $h(\eta) \le h(\alpha) + h(\alpha_0) \le 2T$ (since $h(\alpha_0^{-1}) = h(\alpha_0)$ by the product formula). Partition these units into the at most $3^d$ residue classes of $\mathcal{O}_F / 3\mathcal{O}_F$.

For distinct units $\eta_1 \ne \eta_2$ in the same mod-$3$ class, $u = \eta_1/\eta_2 \in \mathcal{O}_F^\times \setminus \{1\}$ satisfies $u - 1 = \eta_2^{-1}(\eta_1 - \eta_2) \in 3\mathcal{O}_F \setminus \{0\}$, so $|N_{F/\mathbb{Q}}(u - 1)| \ge 3^d$. At every complex embedding $\sigma : F \hookrightarrow \mathbb{C}$, $|\sigma(u) - 1| \le |\sigma(u)| + 1 \le 2\max(1, |\sigma(u)|)$. Taking the product over all $d$ embeddings and noting $|u|_v = 1$ at all finite places gives
$$3^d \le \prod_\sigma |\sigma(u) - 1| \le 2^d \prod_\sigma \max(1, |\sigma(u)|) = 2^d \exp(d h(u)) \implies h(u) \ge \log(3/2).$$
Because every root of unity $\zeta \in \mu(F)$ has $h(\zeta) = 0 < \log(3/2)$, **no two distinct units in the same mod-$3$ class can differ by a root of unity** (in particular $\mu(F) \hookrightarrow (\mathcal{O}_F/3\mathcal{O}_F)^\times$ is injective, so $w_F < 3^d$; replacing modulus $3$ by $2$ fails because $-1 \equiv 1 \pmod 2$, cf. `Bins.py` NC2).

Embed $\mathcal{O}_F^\times$ into $V = \{x \in \mathbb{R}^d : x_{\bar\tau} = x_\tau, \, \sum_\sigma x_\sigma = 0\} \subset \mathbb{R}^d$ ($\dim V = r_1 + r_2 - 1$) via $L(\eta)_\sigma = \log|\sigma(\eta)|$, equipped with the norm $\|x\| = \frac{1}{2d}\sum_\sigma |x_\sigma|$. For any unit $\eta$, $\sum_\sigma \log|\sigma(\eta)| = 0$, so $\sum_\sigma \log^+|\sigma(\eta)| = \sum_\sigma \log^-|\sigma(\eta)|$, giving $\|L(\eta)\| = h(\eta)$ (`rounds/084/Moment.md:25`). Thus within each mod-$3$ class, $L$ is injective, $\|L(\eta)\| \le 2T$, and distinct images satisfy $\|L(\eta_1) - L(\eta_2)\| = h(\eta_1/\eta_2) \ge \log(3/2)$. Setting $\rho = \frac{1}{2}\log(3/2)$, the open $\|\cdot\|$-balls of radius $\rho$ centered at the points of a single class are pairwise disjoint and contained in the ball of radius $2T + \rho$. By homogeneity of Lebesgue volume on $V$ (dimension $r_1 + r_2 - 1$, or on ambient $\mathbb{R}^d$ as in `Moment.md:29`), each class contains at most $((2T+\rho)/\rho)^{r_1+r_2-1} = (1 + 4T/\log(3/2))^{r_1+r_2-1} \le (1 + 4T/\log(3/2))^d$ units (at $r_1 + r_2 - 1 = 0$, $V = \{0\}$, so at most $1 = (1 + 4T/\log(3/2))^0$ unit per class). Summing over the at most $3^d$ classes completes the proof. $\square$

### Lemma 5 (Minkowski Representative & Auxiliary Ideals — repairing Audit Flag F2 at `rounds/085/Energy.md:23–25`)

Let $F$ have degree $d = r_1 + 2r_2$ and $\delta = \frac{1}{d}\log|\mathrm{disc}\, F|$. For any projective point $(a:b:c)$ with $a+b=c$, $abc \ne 0$, common fractional ideal $J = (a)+(b)+(c)$, archimedean maxima $M_v$, and projective height $h$:
1. Under the standard real/imaginary embedding $\iota : F \hookrightarrow \mathbb{R}^{r_1} \times \mathbb{R}^{2r_2}$, $\alpha \mapsto (\sigma_i(\alpha), \operatorname{Re}\tau_j(\alpha), \operatorname{Im}\tau_j(\alpha))$, the Jacobian of each complex pair is $|\det\begin{psmallmatrix} 1 & i \\ 1 & -i \end{psmallmatrix}| = 2$, so $\operatorname{covol}(\iota(J^{-1})) = 2^{-r_2}\sqrt{|\mathrm{disc}\, F|}/NJ$.
2. For any scaling constant $c \ge 1$ (`rounds/085/Energy.md:23` uses $c = 2$), the compact centrally symmetric convex body
   $$K_c = \left\{(x_i, z_j) \in \mathbb{R}^{r_1} \times \mathbb{C}^{r_2} : |x_i| \le \frac{c e^{h+\delta/2}}{M_i}, \; |z_j| \le \frac{c e^{h+\delta/2}}{M_{r_1+j}}\right\}$$
   has Euclidean volume
   $$\operatorname{vol}_d(K_c) = 2^{r_1}\pi^{r_2} \prod_{v \mid \infty} \left(\frac{c e^{h+\delta/2}}{M_v}\right)^{d_v} = 2^{r_1}\pi^{r_2} c^d \frac{\sqrt{|\mathrm{disc}\, F|}}{NJ} = c^d \left(\frac{\pi}{2}\right)^{r_2} \cdot 2^d \operatorname{covol}(\iota(J^{-1})),$$
   because $\prod_{v \mid \infty} M_v^{d_v} = e^{dh} NJ$. Since $c \ge 1$ and $\pi/2 > 1$, $\operatorname{vol}_d(K_c) \ge 2^d \operatorname{covol}(\iota(J^{-1}))$ for **every** signature $(r_1, r_2)$ (at $c = 2$, the ratio is $2^d (\pi/2)^{r_2} \ge 2^d > 1$). By Minkowski's convex body theorem there exists $\lambda \in J^{-1} \setminus \{0\}$ in $K_c$.
3. Scaling $(a, b, c) \mapsto (\lambda a, \lambda b, \lambda c)$ produces an integral representative in $\mathcal{O}_F^3$ with every conjugate bounded by $c e^{h+\delta/2} \le c e^{H+\delta/2}$ and common integral ideal $G = \lambda J \subseteq \mathcal{O}_F$ satisfying
   $$NG = |N_{F/\mathbb{Q}}(\lambda)| NJ \le \left(\prod_\sigma \frac{c e^{h+\delta/2}}{M_\sigma}\right) NJ = c^d e^{d\delta/2} \implies |G| \le \frac{\delta}{2} + \log c.$$
4. Applying the same theorem to the lattice $\iota(X)$ (covolume $NX \cdot 2^{-r_2}\sqrt{|\mathrm{disc}\, F|}$) with constant radii $c e^{|X|+\delta/2}$ yields $u \in X \setminus \{0\}$ with $|\sigma(u)| \le c e^{|X|+\delta/2}$ for all $\sigma$ and $(u) = X P$ with $P \subseteq \mathcal{O}_F$ integral of size $|P| \le \frac{\delta}{2} + \log c$.

*Audit note (Flag F2).* `rounds/085/Energy.md:23` omits the volume factor $2^{r_1}\pi^{r_2}$ and Minkowski factor $2^d$, jumping directly from $\prod_v R_v^{d_v} = 2^d e^{d\delta/2}/NJ$ to $\operatorname{covol}(J^{-1}) = 2^{-r_2}\sqrt{|\mathrm{disc}\, F|}/NJ$. Writing out the full ratio $c^d (\pi/2)^{r_2}$ confirms validity across all signatures $(r_1, r_2)$ (and shows $c = 1$ already suffices, removing $\log 2$ from $|G|, |P|$; reversing the covolume exponent to $2^{+r_2}$ fails Minkowski for all $r_2 \ge 1$ at $c=1$, cf. `Bins.py` NC6).

### Lemma 6 (Unramified $k$-Selmer Exact Sequence & Torsion Kernel — auditing `rounds/086/Projective.md:12`)

For every number field $F$ of degree $d = r_1 + 2r_2$, torsion order $w_F = |\mu(F)|$, and integer $k \ge 2$, define
$$S_k(F) := \{[\gamma] \in F^\times / F^{\times k} : (\gamma) \in I_F^k\}.$$
Then the map $\Phi : S_k(F) \to \mathrm{Cl}(F)[k]$ sending $[\gamma]$ to $[\mathfrak{a}]$ (where $\mathfrak{a} \in I_F$ is the unique fractional ideal with $\mathfrak{a}^k = (\gamma)$) is a well-defined surjective group homomorphism fitting into the exact sequence
$$1 \longrightarrow \mathcal{O}_F^\times / \mathcal{O}_F^{\times k} \longrightarrow S_k(F) \xrightarrow{\;\Phi\;} \mathrm{Cl}(F)[k] \longrightarrow 1.$$
Consequently,
$$|S_k(F)| = |\mathcal{O}_F^\times / \mathcal{O}_F^{\times k}| \cdot |\mathrm{Cl}(F)[k]| = \gcd(w_F, k) \cdot k^{r_1 + r_2 - 1} \cdot |\mathrm{Cl}(F)[k]| \le k^{r_1 + r_2} |\mathrm{Cl}(F)[k]| \le k^d |\mathrm{Cl}(F)[k]|,$$
and $\frac{1}{d}\log|S_k(F)| \le \frac{r_1+r_2}{d}\log k + \tau_k \le \log k + \tau_k$.

*Proof.* Since $I_F$ is a free abelian group on prime ideals, $I_F$ is torsion-free, so the $k$-th root $\mathfrak{a}$ of $(\gamma) \in I_F^k$ is unique, and $[\mathfrak{a}]^k = [(\gamma)] = 1$ in $\mathrm{Cl}(F)$. Changing $\gamma$ to $\gamma z^k$ changes $\mathfrak{a}$ to $\mathfrak{a}(z)$, leaving $[\mathfrak{a}] \in \mathrm{Cl}(F)[k]$ unchanged. Surjectivity holds because if $[\mathfrak{a}] \in \mathrm{Cl}(F)[k]$ then $\mathfrak{a}^k = (\gamma)$ for some $\gamma \in F^\times$. For the kernel: $[\gamma] \in \ker\Phi \iff \mathfrak{a} = (z)$ is principal $\iff (\gamma z^{-k}) = \mathcal{O}_F \iff \gamma z^{-k} \in \mathcal{O}_F^\times$. Finally, $\mathcal{O}_F^\times / \mathcal{O}_F^{\times k} \to F^\times / F^{\times k}$ is injective: if $\varepsilon = z^k \in \mathcal{O}_F^\times$ with $z \in F^\times$, then $(z)^k = \mathcal{O}_F \implies (z) = \mathcal{O}_F \implies z \in \mathcal{O}_F^\times$. By Dirichlet's unit theorem $\mathcal{O}_F^\times \cong \mu(F) \times \mathbb{Z}^{r_1+r_2-1}$ with $\mu(F)$ finite cyclic of order $w_F$, so $|\mu(F)/\mu(F)^k| = \gcd(w_F, k) \le k$ and $|\mathcal{O}_F^\times / \mathcal{O}_F^{\times k}| = \gcd(w_F, k) k^{r_1+r_2-1} \le k^{r_1+r_2} \le k^d$ (using $r_1 + r_2 \le r_1 + 2r_2 = d$). $\square$

*Torsion sharpness check.* Even when $k \mid w_F$, cyclicity of $\mu(F)$ caps the torsion quotient at $k$ (not $w_F$). On totally real fields ($r_2 = 0, w_F = 2$) at $k = 2$, $|\mathcal{O}_F^\times / \mathcal{O}_F^{\times 2}| = 2 \cdot 2^{d-1} = 2^d$, showing `Projective.md:12`'s $k^d$ bound is sharp; conversely, omitting the torsion factor $\gcd(w_F, k)$ fails already at $\mathbb{Q}$ ($k=2$: $2 > 1$) and $\mathbb{Q}(\zeta_3)$ ($k=3$: $3 > 1$, cf. `Bins.py` NC3).

---

## 4. Complete Uniform Proof of `rounds/085/Energy.md` (Theorem A)

**Theorem A.** Let $F$ be a number field of degree $d \ge 1$, $H \ge 0$, $E = 1 + H/\log(H+2)$, and fix a nonempty unit bin of projective triples $a+b=c$ ($abc \ne 0$) with $h \le H$, bin-representative parameters $(r_1, r_2, r_3, x)$, $R = \sum r_m$, $M = \max_m r_m$, and $q = \frac{1}{d}\log N_{\mathrm{bin}}$.
1. **Two-coordinate bound (`rounds/085/Energy.md:17`, eq. (2)).** Without any hypothesis on $\delta$:
   $$q \le R - M + 41 E, \qquad \text{and for any } i \ne l, \quad q \le r_i + r_l + 41 E.$$
2. **Energy difference bound (`rounds/085/Energy.md:9`, eq. (1)).** Suppose $\delta \le H + C_\delta$ ($C_\delta \ge 0$) and $k \ge 2$, with $I_i = X^k Y$ a specified whole prime-power assignment. Setting
   $$C_\Delta = k + 2 + \frac{k+1}{2} C_\delta, \qquad D_\Delta = 5 C_\Delta + 3 + 3\log(2 C_\Delta + 1),$$
   $$U_1 = \log\big(30(3 + C_\delta/2)\big) + 1, \qquad U_y = \log\big(30(k + 4 + (k+1)C_\delta/2)\big) + 1,$$
   we have
   $$2q \le 2\delta + R + M - x + \Big(86 + 2 C_\delta + 2 D_\Delta + 2 U_y + 4 U_1 + \log(k-1)\Big) E.$$
   In particular, for $k \in \{2, 3, 5\}$ and $\delta \le H$ ($C_\delta = 0$), the error coefficient is strictly less than $220$, giving
   $$2q \le 2\delta + R + M - x + 220 E.$$

*Proof.*
- **Part 1 (Eq. (2)).** For any pair of distinct coordinates $(j, l)$, the quotient $x_j / x_l$ determines the projective triple $(a:b:c)$ uniquely via $a + b = c$, generates the fractional ideal $I_j / I_l$, and satisfies $h(x_j/x_l) \le h(P) \le H$. Within the bin, $|\mathrm{rad}\, I_j| \le r_j + 1$ and $|I_j| \le H$, so Lemma 2 ($C_B = 1$) gives at most $\exp(d(r_j + 1 + 17E)) \le \exp(d(r_j + 18E))$ choices for $I_j$, and likewise $\exp(d(r_l + 18E))$ for $I_l$. Given $(I_j, I_l)$, Lemma 4 ($T = H$) gives at most $\exp(5 d E)$ choices for $x_j/x_l$. Multiplying gives $q \le r_j + r_l + (18 + 18 + 5)E = r_j + r_l + 41E$. Choosing $\{j, l\} = \{1,2,3\} \setminus \{\arg\max_m r_m\}$ gives $q \le R - M + 41E$.
- **Part 2 (Eq. (1)).** Change signs if needed (`rounds/085/Energy.md:29`) so that the powered coordinate $i$ appears on the left: $a_0 + b_0 = c_0$ with $(a_0)$ carrying $I_i = X^k Y$, $(b_0)$ carrying $I_j$, $(c_0)$ carrying $I_l$ (if $i=3$, rewrite $c + (-a) = b$; this preserves all norms, heights, and primitive ideals).
  1. *Representatives and pairs $(G, P)$ (`Energy.md:23–25`).* By Lemma 5 with $c = 2$, choose **one** integral representative $(a, b, c) \in \mathcal{O}_F^3$ per point with $|\sigma(a)|, |\sigma(b)|, |\sigma(c)| \le 2 e^{H + \delta/2}$ and common integral ideal $G$ with $|G| \le \delta/2 + \log 2$, and choose **one** $u \in X \setminus \{0\}$ with $|\sigma(u)| \le 2 e^{|X|+\delta/2}$ and $(u) = X P$ with $|P| \le \delta/2 + \log 2$. Set $y = a/u^k$, so $(y) = G Y / P^k$ and $y u^k + b = c$. Since $\delta \le H + C_\delta$, $|G|, |P| \le (1 + C_\delta/2)(H+1)$, so Lemma 1 gives at most $\exp(d(\delta/2 + \log 2 + (1 + C_\delta/2) + \log(H+2))) \le \exp(d(\delta/2 + (3 + C_\delta/2)E))$ choices for each of $G$ and $P$, hence at most $\exp(d(\delta + (6 + C_\delta)E))$ pairs $(G, P)$.
  2. *Heights.* Since $a, b, c, u \in \mathcal{O}_F$ and $k|X| \le |I_i| \le H$:
     - $h(a), h(b), h(c) \le H + \delta/2 + \log 2 \le (2 + C_\delta/2)(H+1)$,
     - $h(u) \le H/k + \delta/2 + \log 2 \le (2 + C_\delta/2)(H+1)$,
     - for any $u, u'$ at the same pair $(G, P)$, $w = u - u' \in \mathcal{O}_F$ has $|\sigma(w)| \le 4 e^{H/k + \delta/2}$, so $h(w) \le H/k + \delta/2 + \log 4 \le (2 + C_\delta/2)(H+1)$,
     - $h(y) \le h(a) + k h(u) \le 2H + \frac{k+1}{2}\delta + (k+1)\log 2 \le (k + 3 + \frac{k+1}{2}C_\delta)(H+1)$.
     Applying Lemma 4 gives normalized log unit bounds $\le U_1 E$ for $b, c, w$ and $\le U_y E$ for $y$.
  3. *Fixed pair $(G, P)$ row and $c$-counts (`Energy.md:29`).* Fix one pair $(G, P)$ with $T = T_{G,P}$ assigned points, grouped into rows indexed by $(y, b)$.
     - $Y$ has $|\mathrm{rad}\, Y| \le r_i - x + 2$ and $|Y| \le H$, giving $\le \exp(d(r_i - x + 19E))$ ideals $Y$ (Lemma 2), and $\le \exp(d U_y E)$ choices of $y$ per $Y$ (since $(y) = GY/P^k$).
     - $I_j$ has $\le \exp(d(r_j + 18E))$ choices, and $b$ given $I_j$ has $\le \exp(d U_1 E)$ choices.
     - Thus $|R_{\mathrm{rows}}| \le \exp(d(r_i - x + r_j + (37 + U_y + U_1)E))$.
     - Likewise the number of distinct $c$ is $\le \exp(d(r_l + (18 + U_1)E))$.
     - Within any row $(y, b)$, $c$ determines $a = c - b$ and hence the projective point uniquely, so distinct points in a row have distinct $c$.
  4. *Off-diagonal reconstruction (`Energy.md:31`).* For any ordered pair of distinct points in a common row $(y, b)$ with distinct $c \ne c'$, put $\Delta = c - c' = y(u^k - u'^k) \ne 0$. Then $u^k \ne u'^k$, hence $w = u - u' \ne 0$ (even if $\mu_k \subset F$, since $u' = \zeta_k u$ forces $c' = c$). Because $u, u' \in \mathcal{O}_F$, $I_\Delta := (\Delta)P^k/G = Y(u^k - u'^k)$ is a nonzero integral ideal with
     $$|I_\Delta| = |(\Delta)| + k|P| - |G| \le (H + \delta/2 + \log 4) + k(\delta/2 + \log 2) \le C_\Delta (H+1).$$
     Therefore:
     - $Y \mid I_\Delta$ has at most $\tau(I_\Delta) \le \exp(d D_\Delta E)$ choices (Lemma 3),
     - $y$ given $Y$ has at most $\exp(d U_y E)$ choices (Lemma 4),
     - $w = u - u'$ divides $\Delta/y = u^k - u'^k$ in $\mathcal{O}_F$, so $(w) \mid I_\Delta/Y$ has at most $\tau(I_\Delta) \le \exp(d D_\Delta E)$ choices, and $w$ given $(w)$ has at most $\exp(d U_1 E)$ choices,
     - for fixed $(y, \Delta, w)$, $U^k - (U - w)^k = k w U^{k-1} + \dots + (-1)^{k-1} w^k = \Delta/y$ has degree $k - 1 \ge 1$ in characteristic $0$ (since $kw \ne 0$), giving at most $k - 1 \le \exp(d\log(k-1) E)$ roots $u$, each uniquely determining $b = c - y u^k$ and hence the row $(y, b)$ and both points.
     Multiplying by at most $\exp(d(2r_l + (36 + 2U_1)E))$ ordered pairs $(c, c')$ gives
     $$\sum_\rho m_\rho(m_\rho - 1) \le \exp\Big(d\big(2 r_l + M_{\mathrm{off}} E\big)\Big), \qquad M_{\mathrm{off}} := 36 + 2D_\Delta + U_y + 3U_1 + \log(k-1).$$
  5. *Cauchy–Schwarz and summation (`Energy.md:33–37`).* By Cauchy–Schwarz and the diagonal bound $T \le N_{\mathrm{bin}} \le \exp(d(r_i + r_l + 41E))$ (Part 1, with $41 < M_{\mathrm{off}}$),
     $$T^2 \le |R_{\mathrm{rows}}|\left(T + \sum_\rho m_\rho(m_\rho - 1)\right) \le \exp\Big(d\big(r_i - x + r_j + \max(r_i + r_l, 2r_l) + (37 + U_y + U_1 + M_{\mathrm{off}} + 1)E\big)\Big),$$
     using $A + B \le 2\max(A, B)$ and $\frac{1}{d}\log 2 < E$. Since $r_i - x + r_j + \max(r_i + r_l, 2r_l) = R + \max(r_i, r_l) - x \le R + M - x$ (`formal/PowerSaving.lean:20–24`), taking square roots and summing $N_{\mathrm{bin}} = \sum_{(G,P)} T_{G,P}$ over the at most $\exp(d(\delta + (6 + C_\delta)E))$ pairs $(G, P)$ yields
     $$2q \le 2\delta + R + M - x + \big(86 + 2C_\delta + 2D_\Delta + 2U_y + 4U_1 + \log(k-1)\big)E.$$
     At $k = 5, C_\delta = 0$, certified interval evaluation (`Bins.py` Suite 1) verifies $86 + 2D_\Delta + 2U_y + 4U_1 + \log 4 < 220$; since $C_\Delta, D_\Delta, U_y$, and $\log(k-1)$ are strictly increasing in $k \ge 2$, the bound $220E$ holds for all $k \in \{2, 3, 5\}$. $\square$

---

## 5. Complete Uniform Proof of `rounds/086/Projective.md` (Theorem B)

**Theorem B.** Let $F$ be **any** number field of degree $d \ge 1$ (with **no** bound assumed on $\delta$), $H \ge 0$, $E = 1 + H/\log(H+2)$, $k \ge 2$ an integer, and $\tau_k = \frac{1}{d}\log\#\mathrm{Cl}(F)[k]$. For every nonempty unit bin of projective triples $a+b=c$ ($abc \ne 0$) with $h \le H$, signs adjusted so the powered coordinate is $a$ with specified whole prime-power split $I_a = X^k Y$ ($\gcd(X, Y) = \mathcal{O}_F$), representative parameters $(r_a, r_b, r_c, x)$, $R = r_a + r_b + r_c$, $M = \max(r_a, r_b, r_c)$, and $q = \frac{1}{d}\log N_{\mathrm{bin}}$:
$$2q \le R - r_c - x + \tau_k + \max(q, 2r_c) + 134 E + 3\log k,$$
$$2q \le R + M - x + \tau_k + 134 E + 3\log k.$$

*Proof.* Normalize each projective point to $t + 1 = s$ with $t = a/b$, $s = c/b$; then $(t) = X^k Y / I_b$, $(s) = I_c / I_b$, and $h(t), h(s) \le h(P) \le H$ (`rounds/086/Projective.md:12`).

1. **Row count (`Projective.md:12–16`).** Group points into rows indexed by $(Y, I_b, [t] \in F^\times / F^{\times k})$.
   - By Lemma 2 ($C_B = 1$) and bin width $1$, there are at most $\exp(d(r_a - x + 19E))$ ideals $Y$ and at most $\exp(d(r_b + 18E))$ ideals $I_b$.
   - Fix $(Y, I_b)$ with at least one point, and pick a reference $t_0$. For any other point $t$ with the same $(Y, I_b)$, $(t/t_0) = (X X_0^{-1})^k \in I_F^k$, so $[t/t_0] \in S_k(F)$. By Lemma 6, there are at most $|S_k(F)| \le k^d |\mathrm{Cl}(F)[k]| = \exp(d(\tau_k + \log k))$ classes $[t] \in F^\times / F^{\times k}$ per $(Y, I_b)$.
   - Multiplying gives
     $$|R_{\mathrm{rows}}| \le \exp\Big(d\big(R - r_c - x + \tau_k + 37 E + \log k\big)\Big).$$
2. **Off-diagonal reconstruction across all rows (`Projective.md:20–38`).** Let $(P, P')$ be an ordered pair of distinct points in the **same** row, with data $(t, s, X, I_c)$ and $(t', s', X', I_c')$ (and shared $Y, I_b$). Since $[t] = [t']$ in $F^\times / F^{\times k}$, $t/t' \in F^{\times k}$; choose **one** $k$-th root $u \in F^\times$ with $u^k = t/t'$ (any choice among the $\gcd(w_F, k)$ roots $\zeta_k^j u$ works).
   - *Distinctness and nonvanishing.* Because $P \ne P'$, $t \ne t'$ and $s \ne s'$, so $u^k = t/t' \ne 1$ (hence $u \ne 1$) and $w := s/s' \ne 1$.
   - *Ideal $D$ and integrality.* Because both points share $I_b$, $(w) = (s)/(s') = I_c / I_c'$. Moreover $w - 1 = (s - s')/s' = (t - t')/s' = (u^k - 1)t'/s'$, so multiplying by $I_c' = (s')I_b$ gives
     $$D := (w - 1) I_c' = (s - s') I_b = (u^k - 1)(X')^k Y.$$
     Since $(s)I_b = I_c \subseteq \mathcal{O}_F$ and $(s')I_b = I_c' \subseteq \mathcal{O}_F$, $v_\mathfrak{p}(s - s') + v_\mathfrak{p}(I_b) \ge \min(v_\mathfrak{p}(I_c), v_\mathfrak{p}(I_c')) \ge 0$ for every prime ideal $\mathfrak{p}$, proving $D$ is a nonzero integral ideal.
   - *Norm bound on $D$ (independent of $\delta$ and $k$).* We have $h(w) \le h(s) + h(s') \le 2H$ and $h(w - 1) \le h(w) + \log 2 \le 2H + \log 2$. By the product formula, $\frac{1}{d}\log|N_{F/\mathbb{Q}}(\alpha)| = \frac{1}{d}\sum_{v \mid \infty} d_v \log|\alpha|_v \le h(\alpha)$ for every $\alpha \in F^\times$. Therefore
     $$|D| = \frac{1}{d}\log|N_{F/\mathbb{Q}}(w - 1)| + |I_c'| \le h(w - 1) + |I_c'| \le (2H + \log 2) + H = 3H + \log 2 \le 3(H+1).$$
   - *Factorization $D = Y T B_{\mathrm{br}}$.* From $(u)^k = (t)/(t') = (X/X')^k$ and torsion-freeness of $I_F$, $(u) = X/X'$. Thus $T := (u - 1)X'$ has $v_\mathfrak{p}(T) \ge \min(v_\mathfrak{p}(X), v_\mathfrak{p}(X')) \ge 0$ (integral), and $B_{\mathrm{br}} := (1 + u + \dots + u^{k-1})(X')^{k-1}$ has $v_\mathfrak{p}(B_{\mathrm{br}}) \ge \min_{0 \le j \le k-1}(j v_\mathfrak{p}(X) + (k-1-j)v_\mathfrak{p}(X')) \ge 0$ (integral), with $D = Y T B_{\mathrm{br}}$. Hence both $Y$ and $T$ divide $D$.
   - *Generator $P_k(z)$ and height bound.* Put $z = 1/(u-1) \in F^\times$ and $P_k(Z) = (Z+1)^k - Z^k$. Then
     $$P_k(z) = \left(\frac{u}{u-1}\right)^k - \left(\frac{1}{u-1}\right)^k = \frac{u^k - 1}{(u-1)^k} \ne 0, \qquad \frac{D}{Y T^k} = \frac{(u^k - 1)(X')^k Y}{Y (u-1)^k (X')^k} = (P_k(z)).$$
     Notice $X'$ cancels identically (no principality of $X'$, $Y$, or $T$ is needed). Since $k h(u) = h(u^k) = h(t/t') \le 2H$, we have $h(u) \le 2H/k$, whence
     $$h(P_k(z)) \le h(u^k - 1) + k h(u - 1) \le (2H + \log 2) + k\left(\frac{2H}{k} + \log 2\right) = 4H + (k+1)\log 2.$$
   - *Injective recovery (`Projective.md:34–38`, `formal/SelectivePacking.lean:46–51`).* The map sending an ordered off-diagonal pair $(P, P')$ (with its chosen $u$) to $(I_c, I_c', w, Y, T, P_k(z), z)$ is **injective**: $z$ gives $u = 1 + 1/z$ and $u^k$; from $u^k t' + 1 = w(t' + 1)$ we have $(u^k - w)t' = w - 1 \ne 0$, so $u^k - w \ne 0$ and
     $$t' = \frac{w - 1}{u^k - w}, \qquad t = u^k t'$$
     recover $(P, P')$ uniquely (independent of any torsion ambiguity in $u$, because choosing one $u$ per pair defines a single-valued map whose image $(w, z)$ already recovers $(P, P')$).
   - *Counting the image.*
     - $I_c$ and $I_c'$: $\le \exp(d(r_c + 18E))$ each (Lemma 2);
     - $w$ given $(I_c, I_c')$: $(w) = I_c/I_c'$, $h(w) \le 2H \implies \le \exp(6 d E)$ (Lemma 4);
     - $(Y, T)$ dividing $D$: $|D| \le 3(H+1) \implies \le \tau(D)^2 \le \exp(48 d E)$ (Lemma 3);
     - $P_k(z)$ given $(D, Y, T)$: $(P_k(z)) = D/(Y T^k)$, $h(P_k(z)) \le 4H + (k+1)\log 2 \implies \le \exp(d(6E + \log k))$ (Lemma 4);
     - $z$ given $P_k(z)$: $\deg P_k = k - 1$ in characteristic $0$ (leading term $k Z^{k-1} \ne 0$), so $\le k - 1 < k \le \exp(d\log k)$ roots.
     Multiplying yields the total off-diagonal count across **all** rows simultaneously:
     $$\sum_\rho m_\rho(m_\rho - 1) \le \exp\Big(d\big(2r_c + (18 + 18 + 6 + 48 + 6)E + 2\log k\big)\Big) = \exp\Big(d\big(2r_c + 96 E + 2\log k\big)\Big).$$
3. **Cauchy–Schwarz and second inequality (`Projective.md:42`).** Applying Cauchy–Schwarz to the row sizes $m_\rho$ ($\sum_\rho m_\rho = N_{\mathrm{bin}} = e^{dq}$), using $A + B \le 2\max(A, B)$ and $\frac{1}{d}\log 2 < E$, gives
   $$2q \le (R - r_c - x + \tau_k + 37 E + \log k) + E + \max(q, 2r_c + 96 E + 2\log k)$$
   $$\le R - r_c - x + \tau_k + \max(q, 2r_c) + 134 E + 3\log k.$$
   Substituting the two-coordinate bound $q \le r_a + r_c + 41 E$ (Theorem A Part 1) into the first display, since $41 < 96$:
   $$\max(q, 2r_c + 96E + 2\log k) \le r_c + \max(r_a, r_c) + 96E + 2\log k \le r_c + M + 96E + 2\log k,$$
   yielding $2q \le R + M - x + \tau_k + 134 E + 3\log k$. $\square$

---

## 6. Analysis Ledger

| Source File:Lines | Claim Audited | Status | Audit Finding / Repair Reference |
|---|---|---|---|
| `rounds/085/Energy.md:3–9` | Setup, $E = 1 + H/\log(H+2)$, unit bins, whole prime powers, eq. (1) | Valid (with F4 bin slack) | Whole prime powers necessary for $\|\mathrm{rad}\, Y\| = r_i - x$ (NC5); unit-bin shift explicitly $+5$ in $2q$; $\delta \le H + C_\delta$ required (F3, NC7). |
| `rounds/085/Energy.md:13` | Ideal count $\exp(d(L+O(E)))$, fixed-radical exponent choices, divisor bound | **Flag F1 (repaired)** | Ideal count and divisor count valid (Lemmas 1, 3). Large-prime fixed-radical prose conflates $\prod(1+\text{exp})$ with compositions; repaired via hockey-stick $\binom{S_2}{m_2} \le 2^{S_2}$ (Lemma 2, NC8). |
| `rounds/085/Energy.md:15–19` | Unit multiplicity $\exp(O(d\log(H+2)))$ via `rounds/084/Moment.md:21–29`, eq. (2) | Valid (explicit in Lemma 4, Thm A.1) | Mod-$3$ separation excludes all torsion collisions without regulator dependence (NC2); gives $q \le R - M + 41E$. |
| `rounds/085/Energy.md:23–25` | Minkowski covolume $2^{-r_2}\sqrt{\|\mathrm{disc}\, F\|}/NJ$, radii $2e^{h+\delta/2}/M_v$, $(G, P)$ count | **Flag F2 (repaired)** | Covolume exact in $\mathbb{R}^{r_1} \times \mathbb{R}^{2r_2}$, but $2^{r_1}\pi^{r_2}$ and $2^d$ omitted; full ratio is $c^d(\pi/2)^{r_2} \ge 2^d$ at $c=2$ (Lemma 5, NC6). Height bounds require $\delta \le H + C_\delta$ (F3, NC7). |
| `rounds/085/Energy.md:29–37` | Rows $(y, b)$, collision $\Delta = y(u^k - u'^k)$, degree $k-1$, Cauchy–Schwarz, $k=1$ failure | Valid (explicit in Thm A.2) | Handles non-principal ideals (`rounds/085/Quadratic.md:9`) and $\mu_k \subset F$; $k \ge 2$ necessary (NC1); gives explicit $220E$ for $k \in \{2,3,5\}, \delta \le H$. |
| `rounds/086/Projective.md:3–8` | Setup, $k \ge 2$, $\tau_k = \log\#\mathrm{Cl}(F)[k]/d$, eq. (1) | Valid (strengthened) | Holds for all $d \ge 1, \delta \ge 0, k \ge 2$ with explicit $134E + 3\log k$ (strictly logarithmic in $k$, F3). |
| `rounds/086/Projective.md:12–16` | Rows $(Y, I_b, [t] \in F^\times/F^{\times k})$, $\Phi : S_k \to \mathrm{Cl}(F)[k]$, kernel $\le k^d$ | Valid (sharp, F4) | Exact sequence gives $\|\mathcal{O}_F^\times/\mathcal{O}_F^{\times k}\| = \gcd(w_F, k) k^{r_1+r_2-1} \le k^d$ (Lemma 6); torsion factor essential (NC3); unmerged class rows essential (NC4a/b). |
| `rounds/086/Projective.md:20–38` | $D = (w-1)I_c' = (u^k-1)(X')^k Y$, $\|D\| \le 3H+\log 2$, $T = (u-1)X'$, $D/(YT^k)=(P_k(z))$, recovery | Valid (explicit in Thm B) | Exact even when $k^2 \mid w_F$ and $P_k(z)$ is a unit (`Bins.py` Suite 6A), and for nontrivial $\mathrm{Cl}(F)[3]$ in $\mathbb{Q}(\sqrt{-23})$ (Suite 6D). $h(P_k(z)) \le 4H + (k+1)\log 2$. |
| `rounds/086/Projective.md:42` | $2r_c + O_k(E)$ off-diagonal bound, Cauchy–Schwarz, $\delta$-independence | Valid (explicit in Thm B) | Truly $\delta$-independent (`rounds/086/Bound.md:12` re-introduces $\delta \le H$ only to bound $\tau_k \le \delta/2 + O(E)$). |

---
