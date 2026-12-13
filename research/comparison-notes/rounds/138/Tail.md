# Thresholds for the order and index cutoffs

[Guide](Studies.md) · [Finite examples](Tail.py)

The support range can be enlarged. Primorial exponents exhibit limits of the index and order cutoffs.

**Scope & provenance.** This note audits [`rounds/124/Orders.md`](../../rounds/124/Orders.md), [`rounds/125/Tail.md`](../../rounds/125/Tail.md), and [`rounds/126/Window.md`](../../rounds/126/Window.md) (and their supporting scripts and Lean fragments) against Proposition IR44.2, tests every uniform $o(1)$ claim, real-place clustering step, and exponent-lifting step, proves four sharper explicit thresholds/constants, and proves four exact structural barriers showing where the method stops.  No target inequality (`abc`, Vojta, or P0 in [`brox/f43f023d/MASTER_PLAN.md:7-24,97`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/MASTER_PLAN.md#L7-L24)) is assumed.

---

## 1. Exact Location and Hypotheses of IR44.2

The file [`brox/63189622/research/independent/44-two-modifications.md`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63189622796cde44a685e1d8b15aa982fa5b3d93/research/independent/44-two-modifications.md) contains **IR42** (`Theorem IR42.1`, lines 7–42; `Corollary IR42.2`, lines 46–67; surface, semistability, smooth-metric Bott–Chern cancellation, and Moriwaki Bogomolov–Gieseker discriminant at lines 69–251), where $z = -a/b < 0$ avoids the close archimedean regime. Its sequel [`brox/63189622/research/independent/45-general-height.md`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63189622796cde44a685e1d8b15aa982fa5b3d93/research/independent/45-general-height.md) is **IR43** (`Theorem IR43.1`, lines 10–17; common-residue `Lemma IR43.2`, lines 48–103), still excluding close real places ($z < 0$ or $z \ge 2$).

**Proposition IR44.2** is located at [`brox/1d7774d6/research/independent/46-number-fields.md:78-86`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/1d7774d6b55f09e513425d81ee9520fd460ae668/research/independent/46-number-fields.md#L78-L86), with notation at lines 36–76 and proof at lines 88–120 (building on IR42 §§2–7). Specialized to $K = \mathbb{Q}$ ($D = 1$) and $z = u/v \in \mathbb{Q}_{>1}$ with coprime integers $u > v \ge 1$ and $H = h(z) = \log u$:

- $S_0 = \{p : p \mid u\}$, $S_\infty = \{p : p \mid v\}$, $S_1 = \{p : p \mid (u - v)\}$ are pairwise disjoint; $e_p = v_p(z)$, $k_p = \max(v_p(1 - z), 0) = v_p(u - v)$ for $p \in S_1$ (`46-number-fields.md:36-42`), and $B_{\mathrm{IR44}} = \log(u - v)$.
- The real place is **close** iff $|z - 1| \le 1/2$, i.e. $2(u - v) \le v$. Putting $J_\infty = -\log(z - 1) = \log(v/(u-v))$ if close and $0$ otherwise (`46-number-fields.md:44-50`), we have the exact identity
  $$A = B_{\mathrm{IR44}} + J_\infty = \begin{cases} \log v & \text{if } 2(u - v) \le v \text{ (close)}, \\ \log(u - v) & \text{if } 2(u - v) > v \text{ (nonclose)}, \end{cases}$$
  so $A < H = \log u$ unconditionally in both cases.
- For any integer $d \ge 2$, rational weights $0 < \alpha, \beta \le 1$, rational labels $\theta_1, \dots, \theta_d$ with $\|\theta_i - \theta_j\|_{\mathbb{R}/\mathbb{Z}} \ge (\alpha + \beta)/d$ ($i \ne j$), and nonzero rationals $\lambda_1, \dots, \lambda_d \in \mathbb{Q}^\times$, setting $v_i = \lambda_i \exp(-\theta_i \operatorname{Log} z) = \lambda_i z^{-\theta_i}$ (the real branch vanishes at $z = 1$, matching `46-number-fields.md:67`), $v_* = \frac{1}{d}\sum_{i=1}^d v_i$, $\delta_\infty = \exp(-\alpha J_\infty) \in (0, 1]$,
  $$P_\infty^2 = \sum_{i=1}^d |v_i - v_*|^2 + d \delta_\infty^2 |v_*|^2, \qquad \mathcal{H} = \log P_\infty - \sum_p m_p \log p,$$
  with $m_p = \min_i(v_p(\lambda_i) - \theta_i e_p)$ for $p \notin S_1$ and $m_p = \min(v_p(\lambda_1) + \alpha k_p, \min_{i>1} v_p(\lambda_i - \lambda_1))$ for $p \in S_1$ (`46-number-fields.md:54-74`), **Proposition IR44.2** asserts $\mathcal{H} \ge -K_0(A)$ where (`46-number-fields.md:78-86`)
  $$K_0(A) = \frac{\alpha}{2\beta}\log d + \frac{\alpha A}{d} + \frac{d-1}{2d}\left(\frac{\alpha^2}{\beta}\log 8 + \beta(A + \log 8)\right).$$

**Review status of IR44.2.** Per [`brox/63189622/checkpoints/CP-IR42-two-modifications.md:5`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63189622796cde44a685e1d8b15aa982fa5b3d93/checkpoints/CP-IR42-two-modifications.md#L5) and [`brox/1d7774d6/checkpoints/CP-IR44-number-fields.md:5`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/1d7774d6b55f09e513425d81ee9520fd460ae668/checkpoints/CP-IR44-number-fields.md#L5), IR42 and IR44.2 are Brox reconstructions pending independent mathematical review. Every deduction in rounds 124–126 and Section 3 below that invokes IR44.2 is therefore a **local conditional deduction** on IR44.2.

---

## 2. Line-by-Line Audit of Rounds 124–126

### 2.1 Round 124 ([`rounds/124/Orders.md:1-80`](../../rounds/124/Orders.md), [`rounds/124/check.py:1-72`](../../rounds/124/check.py), `formal/OrderLabels.lean:1-36`)

**Verdict on deduction from IR44.2:** Every step is valid, non-circular, and genuinely uniform in $a > b \ge 1$ coprime and $p \mid (a^n - b^n)$ as $n \to \infty$.

1. **Finite inequality (3) (`Orders.md:17-34`).** For $p \ge n$, $z = (a/b)^n$, $e = v_p(a^n - b^n) \ge 1$, $\alpha = 1/e \in (0, 1]$, rational $0 < \beta \le \alpha$, $s = \lceil 2n/(ed) \rceil$, $N = \lfloor n/s \rfloor \ge d$, and $\theta_i = is/n$ ($0 \le i < N$):
   - Circular separation $\ge s/n \ge 2\alpha/d \ge (\alpha+\beta)/d$, including the last gap $1 - (N-1)s/n \ge s/n$ (also in `formal/OrderLabels.lean:25-32`).
   - $R = \lfloor p(d-1)/N \rfloor + 1$ satisfies $NR > p(d-1)$ and $R \le p$ (from $N \ge d > d-1$). The hypothesis $p \ge n \ge N$ is used specifically for $R \le p(d-1)/N + 1 \le pd/N$ (violated when $p < N$; see NC-2).
   - **Edge case $R = p$:** This actually occurs when $p = n = N = d$ (e.g. $n = p = d = 3, a = 4, b = 1, e = 2 \implies s = 1, N = R = 3 = p$), producing residue $0 \bmod p$ with $r_i = p$. Because $v_p(\lambda_1) = 1 \ge 0$, $\alpha e = 1$, and $v_p(\lambda_i - \lambda_1) \ge 1$, IR44.2 still gives $m_p \ge 1$, confirming `Orders.md:32`.
   - At $q \notin S_1$, $v_q(\lambda_i) - \theta_i v_q(z) = v_q(r_i) \ge 0$; at $q \in S_1 \setminus \{p\}$, $v_q(r_i) \ge 0$ and $\alpha k_q > 0$, so $m_q \ge 0$.
   - At the real place, $v_i = r_i$, and by the orthogonal identity $\sum_i (r_i - r_*)^2 + d r_*^2 = \sum_i r_i^2$ with $\delta_\infty^2 \le 1$, we have $P_\infty^2 \le \sum_i r_i^2 \le d R^2$ in both close and nonclose cases (`Orders.md:34`). Since $A < H$, IR44.2 yields eq. (3) (`Orders.md:23-24`).

2. **Optimization and uniformity (`Orders.md:36-44`).** Put $T = H/e$. If $T \ge L^2/\log L$, eq. (1) holds with zero error. Otherwise $L \le \log p < T < L^2/\log L$ and $H = n \log a \ge n \log 2$ give $e > n \log(2) \log L / L^2$. Taking $d = \lceil L \rceil$, we have $2n/(ed) \le 2L/(\log(2)\log L)$ (independent of $a, b, p$), so $s = O(L/\log L)$, $N \ge d$ for all $n \ge 50$, and $\log(N/d) \ge L - O(\log L)$ uniformly. Since $\log d < L \le T$ for $n \ge 3$, $\beta_* = \alpha\sqrt{\log d / T} < \alpha$ strictly; because $s, N, R$ do not depend on $\beta \in (0, \alpha]$, eq. (3) passes by continuity along rationals $\beta \uparrow \beta_*$. The $\log 8$ terms satisfy $\alpha^2/\beta = \alpha\sqrt{T/\log d} \le L^3/(n \log(2) (\log L)^2) \to 0$ uniformly in $a, b, p$.

3. **Removing $p \ge n$ and lifting (`Orders.md:46-58`).**
   - For odd $p \mid (a^n - b^n)$, let $t = \operatorname{ord}_p(a/b)$; then $t \mid n$, $p \ge t + 1$, and odd-prime LTE gives $e = v_p(a^t - b^t) + v_p(n/t)$.
   - For $t \le \sqrt{n}$: $e \le \sqrt{n}\log a / \log 2 + L/\log 2$, whose ratio to $H\log L/L^2$ is at most $L^2/(\sqrt{n}\log 2\log L) + L^3/(n (\log 2)^2\log L) \to 0$ uniformly in $a, b, p$.
   - For $t > \sqrt{n}$: in fact $n/t < \sqrt{n} < t + 1 \le p$, so **$v_p(n/t) = 0$ identically**! Applying the $p \ge t$ bound at $t > \sqrt{n}$ gives a uniform $o_t(1) = o_n(1)$, and $x \mapsto x\log\log x / (\log x)^2$ has log-derivative $x^{-1}(1 - 2/\log x + 1/(\log x\log\log x)) > 0$ for all $x > e^2$, so $e \le (1 + o(1)) H\log L/L^2$ uniformly.
   - For $p = 2$ and $a, b$ odd: 2-adic LTE gives $v_2(a^n - b^n) = v_2(a - b)$ for odd $n$ and $v_2(a^2 - b^2) + v_2(n) - 1$ for even $n$ (never naive odd-prime LTE; see NC-3), hence $e \le v_2(a^2 - b^2) + v_2(n) \le 2H/(n\log 2) + L/\log 2 = o(H\log L/L^2)$ uniformly.
   - Radical bound (`Orders.md:56`): $a^n - b^n \ge a^{n-1}$ gives $\log\operatorname{rad}(a^n-b^n) \ge (1 - o(1))L^2/\log L$ uniformly.

4. **Cyclotomic isolation (`Orders.md:60-78`).** By Möbius inversion, $\log\Phi_n(a,b) = \varphi(n)\log a + \sum_{d \mid n}\mu(n/d)\log(1 - (b/a)^d)$. For $n > 1$, exactly $2^{\omega(n)-1} \le \tau(n)/2$ divisors have $\mu(n/d) = +1$, and $1 - (b/a)^d \ge 1/a$ yields $\log\Phi_n(a,b) \ge (\varphi(n) - 2^{\omega(n)-1})\log a \ge (\varphi(n) - \tau(n))\log a$ with explicit constant $1$ (`Orders.md:70`). For $n > 2$, every nonprimitive prime factor $p \mid \Phi_n(a,b)$ satisfies $n = t p^j$ ($j \ge 1$) with $t \mid (p-1)$ (odd $p$) or $n = 2^j$ ($p = 2$), hence $v_p(\Phi_n(a,b)) = 1$ and $p = P^+(n) \mid n$, costing at most $\log P^+(n) \le \log n$ (`Orders.md:66`). All remaining primes have order $n$, hence $p \ge n + 1$, giving (2) and the divisor-sum bound (`Orders.md:76-78`, using $\sum_{m \mid n}(\log m)^2 \ge \tau(n) L^2/4$ by pairing $m, n/m$ and Cauchy–Schwarz).

---

### 2.2 Round 125 ([`rounds/125/Tail.md:1-51`](../../rounds/125/Tail.md), [`rounds/125/check.py:1-56`](../../rounds/125/check.py), `formal/MultiplicityTail.lean:1-29`)

**Verdict on deduction from IR44.2:** Every step is valid and non-circular. Uniformity holds in $a, b$ for exact powers, and in $u, v$ for **each fixed** $C$ in small support ($W \le C L$, NOT uniform in $C$).

1. **Parameters & $B$ (`Tail.md:21-28`).** $z = u/v > 1$ gives $A < H$, and $H \ge e^L\log 2$ holds in both regimes. With $k = \lceil (1 + \ell^{-1/2}) H\ell/L^2 \rceil$, $\alpha = 1/k$, $d = \lceil L \rceil$, we have $\alpha H \le L^2/(\ell + \sqrt{\ell})$ and $\alpha H \sim L^2/\ell \gg \ell \sim \log d$, so $\beta_* = \alpha\sqrt{\log d/(\alpha H)} < \alpha$ for large $L$. Rational approximations $\beta \uparrow \beta_*$ keep $Q, N, J, D$ fixed and spacing $\ge 2\alpha/d > (\alpha+\beta)/d$. Substituting into $B = \frac12\log d + K_0(H)$ gives $B \le L - (\frac12 + o(1)) L/\sqrt{\ell}$.

2. **Counting alternative (`Tail.md:30-35`).** If both $\log Q > B + D$ and $\log(N/(2dJ)) > B + D$, choosing $G \in (B + D, \min(\log Q, \log(N/(2dJ))))$ gives:
   - $Q e^{-G} > 1 \implies R = \lfloor Q e^{-G} \rfloor \ge Q e^{-G}/2$ (exact for all real $x \ge 1$).
   - $G > B + D > \frac12\log 2 > 0 \implies 1 \le R < Q$, so $r \mapsto r w_i \bmod Q$ is injective for each $i$ because $w_i$ is a $Q$-unit ($\gcd(uv, u-v) = 1$).
   - $NR > dJQ > (d-1)JQ$ supplies $d$ distinct labels in one class and residue mod $Q$.
   - At $p \mid (u-v)$, $\alpha e_p = e_p/k \ge \lfloor e_p/k \rfloor = v_p(Q)$ and $v_p(r_1) \ge 0$, so $m_p \ge v_p(Q)$ (including non-unit residues mod $Q$). At $p \mid uv$, $m_p \ge \min_i E_{ip}$; at real $\infty$, $w_i z^{-\theta_i} = \prod_{p \mid uv} p^{E_{ip}}$, so $\mathcal{H} \le \frac12\log d - G + D < \frac12\log d - B = -K_0(H) \le -K_0(A)$, contradicting IR44.2.

3. **Two regimes (`Tail.md:36-39`).**
   - Exact powers: $J = 1, D = 0$, $s = O(L/\ell)$, $\log(N/(2d)) = L - O(\ell) > B$.
   - Small support ($W \le C L$, $C$ fixed): $\theta_i = 2i/(kd)$, $N = \lfloor kd/2 \rfloor$ has last gap $(kd - 2N + 2)/(kd) \ge 2/(kd) = 2\alpha/d$ and $\log(N/(2d)) = L - \ell - O(1)$. Rounding down gives $E_{ip} = -\{\theta_i v_p(z)\} \in (-1, 0]$; binning by $\lfloor M\{\theta_i v_p(z)\} \rfloor \in \{0, \dots, M-1\}$ with $M = \lceil \ell \rceil$ gives $D \le W/M$ and $J \le M^r$, where $r = \omega(uv)$ satisfies $\log(r!) < W \le CL \implies r \le (1 + o_C(1)) CL/\ell$. Thus $D + \log J = O_C(L\log\ell / \ell) = o(L/\sqrt{\ell})$, beating $B$.
   - Euclidean division $e \le (2k-1)\lfloor e/k \rfloor$ for $e \ge k$ (`formal/MultiplicityTail.lean:12-18`) gives (1) and (2).

4. **Real-place clustering (`Tail.md:41-46`).**
   - Outside the close case ($u - v > v/2$), $u/(u-v) < 3$, so $\log(u/(u-v)) < \log 3$.
   - In the close case ($2(u-v) \le v$), $z = u/v \in (1, 3/2]$, so the branch $\operatorname{Log} z$ vanishing at $1$ is the real logarithm $\log(u/v)$, and $\log(u/(u-v)) \le J_\infty + \log(3/2) < J_\infty + \log 2$.
   - Suppose $\alpha J_\infty \ge L$. Within a largest finite-error box ($\ge N/J$ labels), $\log v_i = \sum_{p \mid uv} E_{ip}\log p$ lies in an interval of length $\le D$ (boxing is essential; omitting it breaks the spread bound — see NC-7). Partitioning into $\le 1 + D e^G$ pieces of length $\le e^{-G}$ with $G = L - L/(4\sqrt{\ell})$ satisfies $\log(N/J) - \log(d(1 + De^G)) \ge L/(4\sqrt{\ell}) - O_C(L\log\ell/\ell) > 0$ for large $L$, yielding $d$ distinct labels in one piece.
   - Setting $\lambda_j = w_{i_j} \in \mathbb{Q}_{>0}$ and $V = \max_j v_{i_j}$, $v_{\min} = \min_j v_{i_j}$: since $\log V - \log v_{\min} \le e^{-G}$ and $1 - e^{-x} \le x$ for all $x \ge 0$, we have $V - v_{\min} \le V e^{-G}$, hence $|v_{i_j} - v_*| \le V e^{-G}$ and $\delta_\infty v_* \le V e^{-\alpha J_\infty} \le V e^{-G}$. Thus $P_\infty^2 \le 2d V^2 e^{-2G}$ (tightening to $\frac54 d V^2 e^{-2G}$ by Popoviciu's inequality).
   - At $p \in S_1$, $v_p(w_{i_j}) = 0 \implies m_p \ge 0$; at $p \mid uv$, $m_p = \min_j E_{i_j p}$, so $\log V - \sum_{p \mid uv} m_p\log p \le \sum_{p \mid uv}(\max_j E_{i_j p} - \min_j E_{i_j p})\log p \le D$. Hence $\mathcal{H} \le \frac12\log d + \frac12\log 2 - G + D$, forcing $G \le B + D + \frac12\log 2$, contradicting $G - (B + D) \ge (\frac14 - o(1)) L/\sqrt{\ell}$. Therefore $J_\infty < kL$ and $\log(u/(u-v)) < kL + \log 2 = o(H)$.
   - **Sanity check ($u - v = 1$, $S_1 = \emptyset$):** IR44.2 allows $S_1 = \emptyset$ (`46-number-fields.md:16`); here $B_{\mathrm{IR44}} = 0$, $A = \log v < H$, and $J_\infty = \log(u-1) \sim H$, so $\alpha J_\infty \sim L^2/\ell \gg L$ triggers the contradiction for large $L$, consistently ruling out large $S$-unit solutions $u - v = 1$ with $W(uv) \le C L$.

---

### 2.3 Round 126 ([`rounds/126/Window.md:1-55`](../../rounds/126/Window.md), [`rounds/126/check.py:1-54`](../../rounds/126/check.py), `formal/OrderWindow.lean:1-34`)

**Verdict on deduction from IR44.2 + `Orders.md`:** Every step is valid and non-circular.

1. **Lifting (`Window.md:7,45`).** For odd $p \nmid a$ with $d = \operatorname{ord}_p(a)$ and $j = (p-1)/d < p$, $p \nmid j$ implies $v_p(a^{p-1} - 1) = v_p(a^d - 1) = h_p$. For $d \mid n$, $p \nmid d$ implies $v_p(a^n - 1) = h_p + v_p(n)$, with lifting sum $\sum_{p \mid (a^n-1)} v_p(n)\log p \le \log n$ (omitting $v_p(n)$ fails at $(a, n, p) = (3, 55, 11)$; see NC-6). At $p = 2$, $v_2(a^n - 1) \le v_2(a^2 - 1) + v_2(n)$ for odd $a$ and $0$ for even $a$.
2. **Divisor averages (`Window.md:21-33`).** Under $\varphi(d)/n$, $\mathbb{P}(q^r \mid (n/d)) = q^{-r}$ exactly, giving $E_{\varphi/n}[\log(n/d)] < \sum_{q \mid n} \log q / (q - 1)$. Using $\prod_{q \in (m, 2m]} q \mid \binom{2m}{m} \le 4^m$ on dyadic intervals $(2^k, 2^{k+1}]$ covering $(1, L]$ and $\sum_{q \mid n,\, q > L} \log q/(q-1) \le L/(L-1)$ yields the explicit elementary bound $E_{\varphi/n}[\log(n/d)] \le 2\ell + \log 4 + L/(L-1)$ (zero Prime Number Theorem). Under $d/\sigma(n)$, $\mathbb{P}_\sigma(q^r \mid (n/d)) \le q^{-r}$, so the same bound holds and Markov's inequality proves $\sigma(n)/(2n) \le 1 + C\ell$ (eq. (3)).
3. **Order and index cutoffs (`Window.md:35-43`).** Using $\log\Phi_d(a) \le \varphi(d)\log(a+1)$ and Markov on (2) bounds $n/d > \exp(\ell^2)$ by $O_a(n/\ell)$. For retained $d$ ($\log d \ge L - \ell^2$), `Orders.md` (1) gives $h_p \le (1+o(1)) \log a \cdot d\ell/L^2$; with at most $J$ candidates $p = 1 + jd$ (`formal/OrderWindow.lean:7-21`) and $\log p \le 2L$, summing over $d \mid n$ gives $O_a((J\ell/L)\sigma(n)) = O_a((J\ell^2/L)n)$, which is $O_a(n/\ell)$ at $J = L/\ell^3$ and $o_a(n)$ for any $J = o(L/\ell^2)$.
4. **Counterexample concentration (`Window.md:47-53`).** Immediate from (1) and $\sum_{d \mid n}\varphi(d) = n$ (since $d = n$ is always retained).
5. **Uniformity in arbitrary coprime bases $a > b \ge 1$:** Tracing every $a$-dependent factor ($\log\Phi_d(a,b) \le \varphi(d)\log(a+b) \le 2\varphi(d)\log a$, $h_p \le (1+o(1))d\log a \cdot \ell/L^2$, $v_2(a^2 - b^2)\log 2 < 2\log a$, and $\log n \le H/(\log 2 \cdot n/\log n)$) shows `Window.md` (1) holds **uniformly for all coprime $a > b \ge 1$** (replacing $a^n - 1$ by $a^n - b^n$, $d = \operatorname{ord}_p(a/b)$, $h_p = v_p(a^d - b^d)$) with error $O(H/\ell)$, where $H = n\log a$.

---

## 3. Four Sharper Explicit Thresholds and Constants (Local Conditional Deductions)

### Sharpening S1: Optimal Rank $d = \lceil 2L \rceil$ and Extended Small-Support Range

In `Orders.md:38` and `Tail.md:23`, choosing $d = \lceil L / y \rceil$ ($y > 0$) gives at $T \approx L^2/\ell$:
$$\sqrt{T \log(L/y)} + \frac{T y}{L} = \sqrt{T \ell}\left(1 + \frac{y - \frac{1}{2}\log y}{\ell} + O\left(\frac{1}{\ell^2}\right)\right).$$
The strictly convex function $h(y) = y - \frac12\log y$ has unique global minimum $h(1/2) = \frac{1 + \log 2}{2} \approx 0.84657 < 1 = h(1)$. Taking $d = \lceil 2L \rceil$ (so $y = 1/2$):

- **In `Orders.md` (1):** Sharpens the second-order uniform bound from $e \le \frac{H\ell}{L^2}(1 + \frac{2+o(1)}{\ell})$ to
  $$e \le \frac{H\ell}{L^2}\left(1 + \frac{1 + \log 2 + o(1)}{\ell}\right) \qquad (1 + \log 2 \approx 1.69315 < 2).$$
- **In `Tail.md` (exact powers):** Removes the $\ell^{-1/2}$ cushion in $k$: for any fixed $\varepsilon > 0$ (and all sufficiently large $L$), $k = \left\lceil \left(1 + \frac{1 + \log 2 + \varepsilon}{\ell}\right) \frac{H\ell}{L^2} \right\rceil$ yields $B \le L - (\frac{\varepsilon}{2} - o(1))\frac{L}{\ell} < L - O(\ell) \le \log(N/(2d))$, hence $\log Q(k) \le B < L$.
- **In `Tail.md` (small support):** Sharpens the cushion for fixed $C$ from $\ell^{-1/2}$ to $O_C(\log\ell/\ell)$, and extends the allowed support range from $W \le CL$ to **any $W = o(L\ell/\log\ell)$**: for growing $W$, $\log(r!) < W$ gives $r \le (1 + o(1))W/\log W$, choosing $M = \lceil \max(2, \ell) \rceil$ gives $D + \log J \le (1 + o(1))\frac{W\log\ell}{\ell} + o(L/\ell) = o(L)$ (split at $W=L/\ell^3$. Above it $\log W\sim\ell$, below it $r=O(1+W)$ suffices), so setting $\eta = \max(\frac{3}{\ell}, \frac{3 W\log\ell}{L\ell}) \to 0$ and $k = \lceil (1 + \eta)H\ell/L^2 \rceil$ preserves $k = (1 + o(1))H\ell/L^2$, $\log Q(k) \le L$, $\log(u/(u-v)) = o(H)$, and $\log\operatorname{rad}(u-v) \ge (1 - o(1))L^2/\ell$.

### Sharpening S2: Exact Multi-Threshold Integer Tail Lemma ($2 \to 2\sqrt{2} - 1 \approx 1.8284$)

**Lemma (Exact Multi-Threshold Integer Inequality — unconditional elementary proof).** For every integer $m \ge 1$ and $k \ge 1$, set $t_j = k + \lceil jk/m \rceil$ ($0 \le j \le m$, so $t_0 = k, t_m = 2k$), $w_0 = t_1 - 1$, and $w_j = t_{j+1} - t_j$ ($1 \le j \le m - 1$). Then $w_j \ge 0$, $\sum_{j=0}^{m-1} w_j = 2k - 1$, and for **every** integer $e \ge k$:
$$e \le \sum_{j=0}^{m-1} w_j \left\lfloor \frac{e}{t_j} \right\rfloor.$$

*Proof.* Put $q = \lfloor e/k \rfloor \ge 1$. If $q = 1$ ($k \le e \le 2k - 1$), let $r \in \{0, \dots, m-1\}$ satisfy $t_r \le e < t_{r+1}$; then $\lfloor e/t_j \rfloor = 1$ for $j \le r$ and $0$ for $j > r$, so the RHS equals $\sum_{j=0}^r w_j = t_{r+1} - 1 \ge e$. If $q \ge 2$ ($e \ge 2k$), then $\lfloor e/t_0 \rfloor = q$ and $\lfloor e/t_j \rfloor \ge 1$ for $1 \le j \le m - 1$ (since $t_j \le 2k \le e$). Because $\lceil k/m \rceil \ge 1$, we have $w_0 = k + \lceil k/m \rceil - 1 \ge k$, hence
$$\sum_{j=0}^{m-1} w_j \left\lfloor \frac{e}{t_j} \right\rfloor \ge q w_0 + \sum_{j=1}^{m-1} w_j = (q - 1) w_0 + (2k - 1) \ge (q - 1)k + 2k - 1 = (q + 1)k - 1 \ge e. \qquad \square$$

**Application to `Tail.md` (1) (conditional on IR44.2).** For each $t_j \in [k, 2k)$, $\alpha_j = 1/t_j \le \alpha$ implies $N(t_j) \ge N(k)$ while $B(t_j) \le (1 + o(1))L\sqrt{k/t_j}$. Since $D + \log J = o(L)$ in both exact-powers and $W = o(L\ell/\log\ell)$ small-support regimes, the counting alternative gives $\log Q(t_j) \le (1 + o(1))L\sqrt{k/t_j}$ simultaneously for $0 \le j < m$. Multiplying the Lemma by $\log p$ and summing over $e_p \ge k$ gives
$$\sum_{e_p \ge k} e_p \log p \le \sum_{j=0}^{m-1} w_j \log Q(t_j) \le (1 + o(1))\left(1 + \frac{1}{m} + \frac{1}{m}\sum_{j=1}^{m-1}\frac{1}{\sqrt{1 + j/m}}\right) \frac{H\ell}{L}.$$
At $m = 1$ this recovers `Tail.md`'s constant $2$; already at $m = 2$ it gives $\frac32 + \frac{1}{\sqrt{6}} < 1.909$; letting $m \to \infty$ gives the exact optimal constant
$$\sum_{e_p \ge k} e_p \log p \le \left(2\sqrt{2} - 1 + o(1)\right) \frac{H\ell}{L} \qquad (2\sqrt{2} - 1 \approx 1.82843 < 2).$$

### Sharpening S3: Elementary MGF Bound & Sharper `Window.md` Order Cutoff ($\exp(\ell^2) \to \exp(\ell\log\ell)$)

**Proposition (Elementary Divisor MGF Bound — unconditional elementary proof).** For every integer $n \ge 1619$ (so $L = \log n > e^2$, $\ell = \log L > 2$) and $t = 1/\ell \in (0, 1/2)$:
$$E_{\sigma}\!\left[\left(\frac{n}{d}\right)^{1/\ell}\right] \le E_{\varphi/n}\!\left[\left(\frac{n}{d}\right)^{1/\ell}\right] < e^{10}.$$

*Proof.* Both distributions factor independently across prime powers $q^e \parallel n$ (`Window.md:23-29`). For each $q^e \parallel n$, $\mathbb{P}_{\varphi/n}(v_q(n/d) \ge r) = q^{-r} \ge \mathbb{P}_\sigma(v_q(n/d) \ge r)$ for $1 \le r \le e$, so summation by parts gives
$$E_\sigma\!\left[q^{t v_q(n/d)}\right] \le E_{\varphi/n}\!\left[q^{t v_q(n/d)}\right] = 1 + \sum_{r=1}^e \frac{q^{rt} - q^{(r-1)t}}{q^r} < 1 + \frac{q^t - 1}{q - q^t} = \frac{q - 1}{q - q^t}.$$
Split the primes $q \mid n$:
- $q \in \{2, 3\}$: since $t < 1/2$, $\frac{1}{2 - 2^t}\cdot\frac{2}{3 - 3^t} < \frac{1}{2 - \sqrt{2}}\cdot\frac{2}{3 - \sqrt{3}} < 2.70 < e$, contributing $< 1$ to the log.
- $5 \le q \le L$: here $t\log q \le 1$, so $q^t \le e$, $q^t - 1 \le (e - 1) t\log q$ by convexity of $e^x$, and $(q - q^t)/(q - 1) \ge (5 - e)/4$. Covering $[5, L]$ by dyadic intervals $(2^k, 2^{k+1}]$ for $2 \le k \le K$ ($2^K < L$) uses $K - 1 < \ell/\log 2 - 1$ intervals, each contributing $\le \log 4 = 2\log 2$ by $\prod_{q \in (m, 2m]} q \mid \binom{2m}{m} \le 4^m$, so $\sum_{5 \le q \le L} \log q/(q-1) < 2\ell$. Hence $\sum_{5 \le q \le L} \log\frac{q-1}{q - q^t} < \frac{8(e - 1)}{5 - e} < 6.04$.
- $q > L$: $q^{t-1} < L^{t-1} = e/L < e^{-1}$, so $\frac{q^t - 1}{q - q^t} < \frac{e}{e - 1} q^{t-1} < \frac{e^2}{(e - 1)L}$. There are $< L/\ell$ primes $q \mid n$ exceeding $L$, contributing $< \frac{e^2}{(e - 1)\ell} < \frac{e^2}{2(e - 1)} < 2.17$.

Summing gives $\log E_{\varphi/n}[(n/d)^{1/\ell}] < 1 + 6.04 + 2.17 = 9.21 < 10$. $\square$

**Consequence for `Window.md`:** By exponential Markov, for every $B \ge 1$ and $n \ge 1619$,
$$\sum_{\substack{d \mid n \\ n/d > \exp(B\ell)}} \log\Phi_d(a, b) \le e^{10 - B} n \log(a + b).$$
- Taking $B = \log\ell$ tightens `Window.md`'s order cutoff from $n/d \le \exp(\ell^2)$ down to **$n/d \le \exp(\ell\log\ell) = L^{\log\log L}$** at the same $O(H/\ell)$ error!
- Taking $B = \ell$ shows `Window.md`'s original cutoff $n/d \le \exp(\ell^2)$ actually has order-cutoff error **$O(H/L)$**, not merely $O(H/\ell)$.

### Sharpening S4: Non-Primorial Index Cutoff

In `Window.md:41`, the index-cutoff sum is $O((J\ell/L)(\sigma(n)/n) H)$. While $\sigma(n)/n \asymp \ell$ on primorials forces $J = o(L/\ell^2)$, for every $n$ with $\sigma(n)/n = O(1)$ (including all prime/prime-power $n$ and natural density $1$ of all integers, since $\sum_{n \le X} \sigma(n)/n \sim \zeta(2) X$), the index cutoff sharpens by a full factor of $\ell$ to $J = o(L/\ell)$.

---

## 4. Four Exact Barriers Showing Where the Method Stops

### Barrier B1: Universal IR44.2 + Counting Threshold Floor ($T < L^2/\ell$)

In ANY application of IR44.2 (`46-number-fields.md:78-86`) with $N$ circularly $(\alpha+\beta)/d$-separated labels on $\mathbb{R}/\mathbb{Z}$ (even with zero rounding error $D = 0, J = 1$ and dropping the $\log 8$ terms of $K_0$), $N \le d/(\alpha + \beta)$ forces $\log(N/d) \le \log(1/\alpha) = L_A - \log T$ where $T = \alpha A$, $L_A = \log A$. Minimizing $K_0^{\mathrm{core}} = \frac{\alpha}{2\beta}\log d + \frac{\alpha A}{d} + \frac{d-1}{2d}\beta A$ over all $\beta > 0$ by AM–GM gives $K_0^{\mathrm{core}} \ge \sqrt{\frac{d-1}{d} T \log d} + \frac{T}{d}$. Thus a counting contradiction requires $\sqrt{\frac{d-1}{d} T \log d} + \frac{T}{d} < L_A$.

**Theorem (Universal IR44.2 Barrier — unconditional elementary proof).** For **every** real $L > 1$ ($\ell = \log L > 0$), **every** real $T \ge L^2/\ell$, and **every** integer $d \ge 2$:
$$\sqrt{\frac{d-1}{d} T \log d} + \frac{T}{d} > L.$$

*Proof.* It suffices to prove $\sqrt{(1 - 1/d)\frac{\log d}{\ell}} + \frac{L}{d\ell} > 1$.
1. If $d \ge L$: $\log d \ge \ell$, so $\sqrt{(1-1/d)\frac{\log d}{\ell}} \ge \sqrt{1-1/d} \ge 1 - \frac{1}{d}$, and $L > \ell \implies \frac{L}{d\ell} > \frac{1}{d}$, giving LHS $> 1$.
2. If $2 \le d < L$ and $y := L/d \ge \ell$: already $\frac{L}{d\ell} = \frac{y}{\ell} \ge 1$, so LHS $> 1$.
3. If $2 \le d < L$ and $1 < y < \ell$: then $0 < \log y < \ell$ and $0 < 1 - y/\ell < 1$. Expanding and using $\log x \le x/e$ at $x = y$ and $x = L$:
$$\left(1 - \frac{y}{L}\right)\left(1 - \frac{\log y}{\ell}\right) - \left(1 - \frac{y}{\ell}\right)^2 = \frac{y - \log y}{\ell} + \frac{y(\ell - y)}{\ell^2} - \frac{y}{L}\left(1 - \frac{\log y}{\ell}\right) > \frac{y - \log y}{\ell} - \frac{y}{L} \ge \frac{y(e - 2)}{e\ell} > 0,$$
since $e > 2$. Taking square roots gives $\sqrt{(1 - 1/d)\frac{\log d}{\ell}} > 1 - \frac{y}{\ell}$, hence LHS $> 1$. $\square$

Asymptotically, writing $T = \frac{L^2}{\ell}(1 - \kappa/\ell)$ and minimizing over $y = L/d$ yields $\sqrt{\frac{d-1}{d}T\log d} + \frac{T}{d} \ge L(1 + \frac{1 + \log 2 - \kappa}{2\ell} + O(\ell^{-2}))$, so **no** choice of $(d, \alpha, \beta)$ in IR44.2 can push the single-prime or tail threshold below $k = \frac{A\ell_A}{L_A^2}(1 + \frac{1 + \log 2 - o(1)}{\ell_A})$. Sharpening S1 ($d = \lceil 2L \rceil$) hits this two-term ceiling exactly.

### Barrier B2: Multiplicity-Tail Blind Spot and Sharpness of $2\sqrt{2} - 1$

1. **Blind spot $[2, k)$ (`Tail.md:47-51`):** Any multiplicity spectrum with $e_p < k$ for all $p \mid (u-v)$ has $Q(k) = \prod p^{\lfloor e_p/k \rfloor} = 1$, satisfying `Tail.md`'s bound $\log Q(t) = 0 \le B(t)$ for all $t \ge k$ while allowing $\sum_{2 \le e_p < k} (e_p - 1)\log p$ to be $(1 - 1/r) H$. Concretely, for every odd squarefree $s \ge 3$ and $r \ge 2$, the coprime difference of squares $u = ((s^r + 1)/2)^2$, $v = ((s^r - 1)/2)^2$ has $u - v = s^r$ (every prime has multiplicity exactly $r$), so $Q(r + 1) = 1$ while $Q_{\mathrm{rad}}(u - v) = s^{r-1} = (u - v)^{1 - 1/r}$. By Barrier B1, $k$ grows nearly linearly with $H$, so IR44.2 + common-residue moduli cannot control $\sum_{2 \le e_p < k}(e_p - 1)\log p$ or prove $\log\operatorname{rad}(u-v) \sim H$.
2. **Exact optimality of $2\sqrt{2} - 1$:** Any nonnegative Stieltjes measure $d\Phi$ on $[1, \infty)$ satisfying $\int_1^\infty \lfloor x/u \rfloor\,d\Phi(u) \ge x$ for all $x \ge 1$ must satisfy $\Phi(x) = \int_1^x d\Phi \ge x$ on $[1, 2)$ (since $\lfloor x/u \rfloor = \mathbf{1}_{u \le x}$ there) and $\Phi(u) \ge 2$ on $[2, \infty)$ by monotonicity. Integration by parts then forces
   $$\int_1^\infty u^{-1/2}\,d\Phi(u) \ge \frac{1}{2}\int_1^2 u^{-1/2}\,du + \frac{1}{2}\int_2^\infty 2 u^{-3/2}\,du = 2\sqrt{2} - 1.$$
   Thus S2's constant $2\sqrt{2} - 1$ is unimprovable from the family of bounds $\log Q(t) \le L\sqrt{k/t}$ ($t \ge k$).

### Barrier B3: Small-Support Boxing Ceiling at $W \asymp L\ell/\log\ell$

For any $u, v$ with $W = \log\operatorname{rad}(uv)$ and $r = \omega(uv) \ge 1$ distinct prime factors, the full-support boxing cost of `Tail.md:37` satisfies the exact global minimum over all real $M > 0$:
$$D + \log J = \frac{W}{M} + r \log M \ge r\left(1 + \log\left(\frac{W}{r}\right)\right)$$
(attained uniquely at $M = W/r$). On a primorial support $uv = \prod_{q \le X} q$ ($W = \theta(X) \sim X$, $r = \pi(X) \sim W/\log W$), whenever $W \ge (1 + \varepsilon) \frac{L\ell}{\log\ell}$ we have $r(1 + \log(W/r)) \ge (1 + \varepsilon - o(1))L > L$ for every integer $M \ge 2$, destroying $\log(N/(2dJ)) > B + D$ for **every** $k \ge 1$. Extending beyond $W \asymp L\ell/\log\ell$ requires dropping full-support boxing in favor of the truncated small-exponent cutoff $m(u)$ of IR43.2 / IR44.3 (`45-general-height.md:53-70`, `46-number-fields.md:134-147`).

### Barrier B4: Primorial Obstruction to `Window.md` Index and Order Cutoffs

On primorial exponents $n = P_x = \prod_{q \le x} q$ ($x \sim L$):
1. **Index cutoff floor $J = o(L/\ell^2)$:** Under $\varphi(d)/n$, prime divisibility events $\mathbf{1}_{q \mid (n/d)}$ are independent Bernoulli$(1/q)$, giving the exact identity $E_{\varphi/n}[d/\varphi(d)] = \sigma(n)/n \asymp \ell$, and moreover $E_{\varphi/n}[\log(n/\varphi(n)) - \log(d/\varphi(d))] = \sum_{q \le x} q^{-1}\log\frac{q}{q-1} = O(1)$, so by Markov's inequality $d/\varphi(d) = \Theta_\varepsilon(\ell)$ on at least $1-\varepsilon$ of the $\varphi(d)/n$ mass for each fixed $0<\varepsilon<1$. Consequently even tightening `Window.md:41` by replacing each term with $\min(\varphi(d), \frac{J\ell}{L} d)$ gives $\frac{1}{n}\sum_{d \mid n}\min(\varphi(d), \frac{J\ell}{L} d) = E_{\varphi/n}[\min(1, \frac{J\ell}{L}\frac{d}{\varphi(d)})] \asymp \min(1, J\ell^2/L)$, hitting $\Theta(1)$ at $J = \Theta(L/\ell^2)$. Nor can the Brun–Titchmarsh sieve save over the trivial prime count $J$ for $J \le L$: because every prime $q \le x \sim L$ divides $P_x$, $\gcd(1 + j P_x, P_x) = 1$ for all $j$, leaving no primes $\le \sqrt{J} < L$ to sieve.
2. **Order cutoff floor $n/d \le \exp(\omega(1)\cdot\ell)$:** Under $\varphi(d)/n$ on $P_x$, omitting $2C_0$ distinct primes from $(x^{1/2}, x]$ (where $\sum_{x^{1/2} < q \le x} 1/q = \log 2 + o(1)$) occurs with probability $\Omega_{C_0}(1)$ independently of $x$ and forces $\log(n/d) > C_0 \ell$. Thus any cutoff $n/d \le \exp(O(\ell))$ leaves $\Omega(n)$ excluded mass, matching Sharpening S3's threshold $n/d \le \exp(B\ell)$ ($B \to \infty$).

---
