# Independent Analysis of `rounds/088/Escape.md`

- **Target:** `rounds/088/Escape.md:1-29`
- **Overall Verdict:** `passed` (every field-theoretic, Galois-theoretic, height, discriminant, and IR60/IR61 presentation-cost claim in `rounds/088/Escape.md` is verified; minor unstated steps and sharp threshold details are closed explicitly below; external Diophantine hypotheses of IR60/IR61 remain conditional).

---

## Main claim

1. **All core mathematical claims of `rounds/088/Escape.md:1-29` hold unconditionally for every prime $p \equiv 7 \pmod{120}$** (an infinite family by Dirichlet's theorem since $\gcd(7,120)=1$), with $q = 10p + 12$ and $g(X) = q(C_p(X) + C_{p-1}(X)) - 1$.
2. **Exact closure of minor omitted details in `Escape.md` and `check.py`:**
   - **Eisenstein primitivity and intermediate coefficients (`Escape.md:15`):** $g(X)$ has content $1$, leading coefficient $q$ with $v_2(q) = 1$, all non-constant coefficients divisible by $q$ (hence even), and constant term $g(0) = -2q - 1$ (odd). Thus $g^{\mathrm{rev}}(Y) = Y^p g(1/Y)$ is primitive and Eisenstein at $2$.
   - **Full state-space periodicity mod $5$ (`Escape.md:21`, `rounds/088/check.py:36`):** `check.py:36` only checks the projected output `table(i) == table(i+120)` for $1 \le i \le 120$, which does not by itself close the induction on the $4$-tuple recurrence state $S_n(x) = (C_{n-1}(x), C_n(x), C'_{n-1}(x), C'_n(x)) \bmod 5$. Checking the full state shows preperiod $0$ and minimal periods $(20, 30, 5, 10, 15)$ at $x = 0, 1, 2, 3, 4$, so $S_1(x) = S_{61}(x) = S_{121}(x)$ and exact period $60 \mid 120$ for all $n \ge 1$.
   - **Bonus unconditional mod-$5$ squarefreeness:** `Escape.md:21` correctly notes that unramifiedness at $5$ is *not required* (any nonidentity element of $D(\mathfrak P/5)$ fixes the two $\mathbf Q_5$-roots, which suffices to exclude $\operatorname{AGL}_1(\mathbf F_p)$). Independently, eliminating $u = z^p$ from $H(z) \equiv z H'(z) \equiv 0 \pmod 5$ yields $\operatorname{Res}_u(A, B) = 4 z^2 (z^4 + 2z^3 + z^2 + 2z + 1) \in \mathbf F_5[z]$; the quartic is irreducible over $\mathbf F_5$ with $\operatorname{ord}(z) = 13$, whereas the unique common root $u$ satisfies $u^{13} = -1 \ne 1$ ($\operatorname{ord}(u) = 26$), proving $g(X) \bmod 5$ is actually squarefree (and $5$ is unramified in $A$ and its splitting field) for *all* $p \equiv 7 \pmod{120}$.
   - **Non-squarefree $q$:** $q = 10p+12$ is not always squarefree (the first three primes $p \equiv 7 \pmod{120}$ with non-squarefree $q$ are $p = 7927$, $q = 2 \cdot 7^2 \cdot 809$; $p = 13807$, $q = 2 \cdot 7^2 \cdot 1409$; and $p = 19687$, $q = 2 \cdot 7^4 \cdot 41$). Because $2^p > 10p+12$ for all $p \ge 7$, every $\ell \mid q$ has $1 \le v_\ell(q) < p$ and $\gcd(v_\ell(q), p) = 1$, so all Newton-polygon, valuation, projective-height, and integrality proofs remain completely valid without assuming $q$ is squarefree.
   - **Exactness of the exponent window $-p \le j < p$ (`Escape.md:27`):** $q \theta^j$ is an algebraic integer if and only if $|j| \le p$ (negative control `NC4` verifies denominator $q = 82$ in the characteristic polynomial of $q\theta^{\pm 8}$ at $p = 7$). Moreover $\operatorname{disc}(L_0) = q^2 \operatorname{disc}(H)$, explicitly verified at $p = 7$ against Hadamard's bound $(2p)^{2p} q^{4p}$.
   - **Exact degree and strictness of the IR60 tower (`Escape.md:29`):** `Escape.md:29` states relative degrees "at most $p$ and $2p$" and final degree "$\le 2p^2$", without proving strict inclusion $K_1 \subsetneq K_2$ required by `IR60 §1` (`brox/d9cd78fc/research/independent/62-fourier-towers.md:12`). Because $K_1 = \mathbf Q(q^{1/p})$ has prime degree $p$ and mixed signature $(1, (p-1)/2)$, it cannot embed into the CM Galois closure $\widetilde{A(\theta)}$; hence $K_1$ and $A(\theta)$ are linearly disjoint over $\mathbf Q$, giving exact degrees $r_1 = p$, $r_2 = 2p$, $[K_2 : \mathbf Q] = 2p^2$, and proving $K_2$ is **non-CM for every $p \equiv 7 \pmod{120}$ (including $p = 7$)**.
   - **Exact small-$p$ crossover thresholds:**
     - `rounds/087/Barrier.md:26`'s house-only CM exclusion $q^{1/p} < \sqrt{2} \iff (10p+12)^2 < 2^p$ fails at $p = 7$ ($82^2 = 6724 > 128 = 2^7$, verified in `NC6`) and holds for all $p \ge 15$ (hence all $p \equiv 7 \pmod{120}$ with $p \ge 127$).
     - The CM projective cost $2\log(10p+12)$ beats the totally real lower bound $\frac{p}{4}\log(3\sqrt{3}/2)$ strictly starting at $p = 53$ ($27^p > 4^p (10p+12)^{16}$), hence for every $p \equiv 7 \pmod{120}$ with $p \ge 127$.
     - The non-CM IR60 cost term $2\log(10p+12)$ beats the CM IR60 lower bound $\frac{p}{2}\log 2$ strictly starting at $p = 34$ ($2^p > (10p+12)^4$), hence for every $p \equiv 7 \pmod{120}$ with $p \ge 127$.
3. **Scope of `formal/CMBridge.lean`:** As acknowledged in `rounds/088/Status.md:7`, `formal/CMBridge.lean:9-39` verifies only three elementary lemmas (`trace`, `flat`, `last_peak`); all other claims in `Escape.md` are proved analytically below and checked symbolically/arithmetically in `studies/EscapeCM/EscapeCM.py`.
4. **Conditional Diophantine boundary:** All field, Galois, height, discriminant, and presentation-cost assertions are unconditional local deductions, whereas the Diophantine inequalities of `IR61 Theorem 1` (`brox/f9579a49/research/independent/63-small-generators.md:5,16-45`) and `IR60 Theorem 1` (`brox/d9cd78fc/research/independent/62-fourier-towers.md:5,27-35`) retain their external hypotheses (`IR53`/`IR54`/`IR58`, December adelic tensor comparison).

---

## 1. Setup, Chebyshev Recurrence, and Eisenstein Irreducibility

**Source:** `rounds/088/Escape.md:3-5,11,15`; `formal/CMBridge.lean:9-23`; `rounds/088/check.py:21-25,39-55`.

### 1.1. Infinitude and elementary divisibility of $q = 10p + 12$

Since $\gcd(7, 120) = 1$, Dirichlet's theorem on primes in arithmetic progressions yields infinitely many primes $p \equiv 7 \pmod{120}$ (`Escape.md:11`). For every such prime $p$:
- $p \ge 7$ is odd, with $p \equiv 7 \pmod 8$, $p \equiv 1 \pmod 3$, and $p \equiv 2 \pmod 5$.
- $q = 10p + 12$ satisfies:
  - $q = 2(5p + 6)$ with $5p + 6$ odd, hence $q \equiv 2 \pmod 4$ and $v_2(q) = 1$;
  - $q \equiv 2 \pmod 5$, hence $5 \nmid q$;
  - $q \equiv p \equiv 1 \pmod 3$, hence $3 \nmid q$;
  - $q \equiv 12 \pmod p$, and since $p \ge 7$, $\gcd(q, p) = \gcd(12, p) = 1$.
- For all $p \ge 7$, $2^p > 10p + 12$ (at $p = 7$, $2^7 = 128 > 82 = 10\cdot 7 + 12$; inductively $2^{p+1} = 2\cdot 2^p > 20p + 24 > 10(p+1) + 12$). Hence for **every** prime $\ell \mid q$, writing $a = v_\ell(q)$, we have $2^a \le \ell^a \le q < 2^p$, so
  $$1 \le a < p, \qquad \gcd(a, p) = 1.$$
  In particular, $q$ is never a $p$-th power, even when $q$ is not squarefree (e.g. $p = 7927 \implies q = 79282 = 2 \cdot 7^2 \cdot 809$; $p = 13807 \implies q = 138082 = 2 \cdot 7^2 \cdot 1409$; $p = 19687 \implies q = 196882 = 2 \cdot 7^4 \cdot 41$; verified across all $73$ primes $p \equiv 7 \pmod{120}$ up to $20000$ in `EscapeCM.py` §2).

### 1.2. Chebyshev polynomials $C_n(X)$ and sparse Laurent polynomial $H(T)$

Define $C_n(X) \in \mathbf Z[X]$ by $C_0(X) = 2$, $C_1(X) = X$, and $C_{n+2}(X) = X C_{n+1}(X) - C_n(X)$ (`rounds/087/Barrier.md:3`, `formal/CMBridge.lean:9-12`). Over any commutative ring $R$, if $zw = 1$ then $C_n(z + w) = z^n + w^n$ by two-step induction (`formal/CMBridge.lean:14-23`, depending only on `[propext, Quot.sound]`, `rounds/088/lean.txt:3`).

By induction on $n$:
- $\deg C_n = n$ and $C_n$ is monic for every $n \ge 1$;
- $C_n(-X) = (-1)^n C_n(X)$;
- $C_{2m+1}(0) = 0$ and $C_{2m}(0) = 2(-1)^m$.

For $p \equiv 7 \pmod{120}$, $p$ is odd and $(p-1)/2 \equiv 3 \pmod 4$ is odd, so $C_p(0) = 0$ and $C_{p-1}(0) = -2$. Therefore
$$g(X) = q(C_p(X) + C_{p-1}(X)) - 1 = q X^p + \sum_{k=1}^{p-1} c_k X^k + g(0) \in \mathbf Z[X]$$
has $\deg g = p$, leading coefficient $c_p = q$, intermediate coefficients $c_k \in q\mathbf Z$ ($1 \le k \le p-1$), and constant term
$$g(0) = q(0 - 2) - 1 = -2q - 1.$$
Substituting $X = T + T^{-1}$ and multiplying by $T^p$ yields the palindromic five-term polynomial (`rounds/088/check.py:50-54`):
$$H(T) := T^p g(T + T^{-1}) = q T^{2p} + q T^{2p-1} - T^p + q T + q \in \mathbf Z[T].$$
`EscapeCM.py` §1 verifies this exact polynomial identity for $p \in \{7, 127, 367, 487\}$.

### 1.3. Eisenstein irreducibility at $2$

Let $g^{\mathrm{rev}}(Y) := Y^p g(1/Y) = g(0) Y^p + c_1 Y^{p-1} + \dots + c_{p-1} Y + q \in \mathbf Z[Y]$ (`Escape.md:15`).
1. **Primitivity:** Any prime dividing all coefficients of $g$ divides $c_p = q$ and $g(0) = -2q - 1$, hence divides $1$. Thus $\operatorname{cont}(g) = \operatorname{cont}(g^{\mathrm{rev}}) = 1$.
2. **Eisenstein at $2$:**
   - Leading coefficient $g(0) = -2q - 1$ is odd ($2 \nmid g(0)$).
   - Every lower coefficient $c_1, \dots, c_{p-1}, q$ is a multiple of $q$, hence divisible by $2$.
   - Constant coefficient $q$ satisfies $v_2(q) = 1$, so $4 \nmid q$.
3. By Eisenstein's criterion and Gauss's lemma, $g^{\mathrm{rev}}(Y)$ is irreducible in $\mathbf Q[Y]$. Since $g(0) \ne 0$, reversal preserves irreducibility over $\mathbf Q$, so $g(X)$ is irreducible in $\mathbf Q[X]$ and $[A : \mathbf Q] = p$ where $A = \mathbf Q(x)$, $g(x) = 0$.

- **Negative control `NC1` (`EscapeCM.py` §7):** Mutating $q = 82 \to q' = 80$ at $p = 7$ yields $v_2(q') = 4 \ne 1$, which is rejected by `pred_eisenstein_reciprocal_at_2`.

---

## 2. Real Roots in $(-2, 2)$ and the CM Quadratic Extension $A(\theta)$

**Source:** `rounds/088/Escape.md:7,15-19`; `formal/CMBridge.lean:32-35`.

### 2.1. Alternating peaks and $p$ real roots in $(-2, 2)$

For $t \in \mathbf R$, putting $z = e^{it}$ gives $C_n(2\cos t) = 2\cos(nt)$, hence by the cosine sum-to-product identity:
$$C_p(2\cos t) + C_{p-1}(2\cos t) = 2\cos(pt) + 2\cos((p-1)t) = 4 \cos\!\left(\frac{(2p-1)t}{2}\right) \cos\!\left(\frac{t}{2}\right).$$
Evaluate at the $p$ points $t_j = \frac{2\pi j}{2p-1}$ ($j = 0, 1, \dots, p-1$) (`Escape.md:15-17`):
- $0 = t_0 < t_1 < \dots < t_{p-1} = \frac{2\pi(p-1)}{2p-1} < \pi$, so the points $x_j := 2\cos t_j$ satisfy
  $$2 = x_0 > x_1 > \dots > x_{p-1} > 2\cos\pi = -2.$$
- At each $t_j$: $\cos\left(\frac{(2p-1)t_j}{2}\right) = \cos(\pi j) = (-1)^j$, giving
  $$C_p(x_j) + C_{p-1}(x_j) = 4(-1)^j \cos(t_j/2).$$
- Since $0 \le t_j/2 \le \frac{\pi(p-1)}{2p-1} = \frac{\pi}{2} - \frac{\pi}{4p-2} < \frac{\pi}{2}$ and $\cos$ is positive and strictly decreasing on $[0, \pi/2)$, the minimum magnitude occurs at $j = p - 1$:
  $$4\cos(t_{p-1}/2) = 4\sin\!\left(\frac{\pi}{4p-2}\right).$$
- By concavity of $\sin$ on $[0, \pi/2]$, $\sin u \ge \frac{2}{\pi} u$, so for $u = \frac{\pi}{4p-2} \in (0, \pi/2)$:
  $$4\sin\!\left(\frac{\pi}{4p-2}\right) \ge 4 \cdot \frac{2}{\pi} \cdot \frac{\pi}{4p-2} = \frac{4}{2p-1}.$$
- Multiplying by $q = 10p + 12$ gives (`formal/CMBridge.lean:32-35`, `Escape.md:19`):
  $$q \cdot 4\cos(t_j/2) \ge \frac{4(10p + 12)}{2p - 1} = \frac{40p + 48}{2p - 1} > 20 > 1 \qquad (\forall p \ge 1).$$
- Because $p$ is odd, $p - 1$ is even, so the signs of $g(x_j) = 4q(-1)^j\cos(t_j/2) - 1$ strictly alternate:
  $$g(x_0) > 0,\quad g(x_1) < 0,\quad \dots,\quad g(x_{p-2}) < 0,\quad g(x_{p-1}) > 0.$$
  (Note $x_0 = 2$ has $g(2) = 4q - 1 > 0$, so $2$ is not a root.)
- Finally at $t = \pi$ ($x = -2$), $C_p(-2) + C_{p-1}(-2) = 2(-1)^p + 2(-1)^{p-1} = -2 + 2 = 0$, so $g(-2) = -1 < 0$.
- Consequently $g$ changes sign strictly across each of the $p$ disjoint open subintervals
  $$(x_1, x_0),\; (x_2, x_1),\; \dots,\; (x_{p-1}, x_{p-2}),\; (-2, x_{p-1}) \subset (-2, 2).$$
  By the Intermediate Value Theorem and $\deg g = p$, $g$ has $p$ distinct real roots, all strictly inside $(-2, 2)$. Thus $A = \mathbf Q(x)$ is **totally real** of degree $p$, and $|\sigma(x)| < 2$ for every real embedding $\sigma : A \hookrightarrow \mathbf R$.

- **Exact verification (`EscapeCM.py` §3):** Exact primitive integer Sturm sequences independently confirm that $g$ is squarefree and has exactly $p$ real roots in $(-2, 2)$ (and $p$ real roots in $\mathbf R$) for $p \in \{7, 127, 367\}$.
- **Negative control `NC3` (`EscapeCM.py` §7):** Replacing $q = 82$ by $q' = 1$ at $p = 7$ breaks both $4q' > 2p-1$ and total reality: exact Sturm counting gives only $5$ real roots in $(-2, 2)$ for $C_7(X) + C_6(X) - 1$.

### 2.2. Quadratic CM extension $A(\theta) = \mathbf Q(\theta)$

Define $\theta$ by $\theta + \theta^{-1} = x$, i.e. $\theta^2 - x\theta + 1 = 0$ (`Escape.md:7`).
- For every real embedding $\sigma : A \hookrightarrow \mathbf R$, the discriminant $\sigma(x)^2 - 4 < 0$ because $|\sigma(x)| < 2$.
- Hence $T^2 - xT + 1$ has no root in $A$, so $[A(\theta) : A] = 2$ and $[A(\theta) : \mathbf Q] = 2p$.
- Every embedding $\tau : A(\theta) \hookrightarrow \mathbf C$ extends some real $\sigma : A \hookrightarrow \mathbf R$, so $\tau(\theta)$ and $\overline{\tau(\theta)}$ are the two non-real roots of $T^2 - \sigma(x)T + 1$, whence $|\tau(\theta)|^2 = \tau(\theta)\overline{\tau(\theta)} = 1$, i.e. $|\tau(\theta)| = 1$ for all $2p$ complex conjugates (`Escape.md:19`).
- Therefore $A(\theta)$ is a totally imaginary quadratic extension of the totally real field $A$ — i.e., a **CM field** of degree $2p$.
- Since $x = \theta + \theta^{-1} \in \mathbf Q(\theta)$, we have $A \subseteq \mathbf Q(\theta) \subseteq A(\theta) = A(\theta)$, so $A(\theta) = \mathbf Q(\theta)$, and $H(T) = q T^{2p} + q T^{2p-1} - T^p + q T + q$ is the primitive irreducible defining polynomial of $\theta$ over $\mathbf Q$.

---

## 3. Modulo-$5$ Analysis, Splitting Group, and Totally Real Lower Bound

**Source:** `rounds/088/Escape.md:7,21,23`; `rounds/088/check.py:28-38`; `rounds/087/Projective.md:15-21`; `brox/f9579a49/research/independent/63-small-generators.md:232-247`.

### 3.1. Full state-space period dividing $120$ (exact period $60$) and Hensel lifting

Modulo $5$, $q = 10n + 12 \equiv 2 \pmod 5$ is independent of $n$, so $g_n(X) \equiv 2(C_n(X) + C_{n-1}(X)) - 1 \pmod 5$ and $g'_n(X) \equiv 2(C'_n(X) + C'_{n-1}(X)) \pmod 5$. Differentiating $C_{k+1}(X) = X C_k(X) - C_{k-1}(X)$ gives the deterministic $\mathbf F_5^4$-recurrence for $S_k(x) := (C_{k-1}(x), C_k(x), C'_{k-1}(x), C'_k(x)) \bmod 5$:
$$(u, v, d, e) \longmapsto (v,\; x v - u,\; e,\; v + x e - d) \pmod 5, \qquad S_1(x) = (2, x, 0, 1).$$

**Conceptual proof of period dividing $120$ (`Escape.md:21`):**
- For $x \in \mathbf F_5 \setminus \{\pm 2\} = \{0, 1, 4\}$, write $x = z + z^{-1}$ with $z \in \mathbf F_{25}^\times$ ($z \ne \pm 1$). Then $C_k(x) = z^k + z^{-k}$ and $C'_k(x) = k \frac{z^k - z^{-k}}{z - z^{-1}}$. Since $|\mathbf F_{25}^\times| = 24$, $z^k$ has period dividing $24$, and $k \bmod 5$ has period $5$; as $\gcd(24, 5) = 1$, $S_k(x)$ has period dividing $24 \cdot 5 = 120$. (Explicitly, the multiplicative orders of $z$ for $x = 0, 1, 4$ are $4, 6, 3$ respectively, giving exact minimal state periods $20, 30, 15$.)
- For $x = 2$: $C_k(2) = 2$ (period $1$) and $C'_k(2) = k^2$ (proved by induction: $C'_{k+1}(2) = 2 + 2k^2 - (k-1)^2 = (k+1)^2$), so $S_k(2) \bmod 5$ has period $5 \mid 120$.
- For $x = 3 \equiv -2 \pmod 5$: by parity $C_k(-2) = 2(-1)^k$ and $C'_k(-2) = (-1)^{k-1} k^2$, so $S_k(3) \bmod 5$ has period $10 \mid 120$.

**Exact inductive closure (`EscapeCM.py` §4):** Whereas `rounds/088/check.py:36` only checks projected outputs `table(i) == table(i+120)` for $1 \le i \le 120$, checking the full 4-tuple state verifies preperiod $0$, minimal periods $(20, 30, 5, 10, 15)$ with $\operatorname{lcm} = 60 \mid 120$, and exact state closure $S_1(x) = S_{61}(x) = S_{121}(x)$ for all $x \in \mathbf F_5$. Since the transition map is autonomous, $S_{n+60}(x) = S_n(x)$ (hence $S_{n+120}(x) = S_n(x)$) for **all** $n \ge 1$.

At $p \equiv 7 \pmod{120}$ (indeed $p \equiv 7 \pmod{60}$), direct evaluation at $n = 7$ gives (`Escape.md:21`, `check.py:37`):

| $x \bmod 5$ | $0$ | $1$ | $2$ | $3$ | $4$ |
|---|---:|---:|---:|---:|---:|
| $g(x) \bmod 5$ | $0$ | $0$ | $2$ | $4$ | $1$ |
| $g'(x) \bmod 5$ | $1$ | $4$ | $0$ | $1$ | $4$ |

**Precisely two roots in $\mathbf Q_5$:**
1. **Integrality at $5$:** Since $q = 10p + 12 \equiv 2 \not\equiv 0 \pmod 5$, $q \in \mathbf Z_5^\times$, so $q^{-1} g(X) \in \mathbf Z_5[X]$ is monic. Every root of $g$ in $\overline{\mathbf Q}_5$ is integral over $\mathbf Z_5$; in particular every root of $g$ in $\mathbf Q_5$ lies in $\mathbf Z_5$ and reduces to a root of $\bar g \in \mathbf F_5[X]$.
2. **Simple Hensel lifting:** In $\mathbf F_5$, $\bar g$ vanishes precisely at $x = 0$ and $x = 1$, both with nonzero derivative ($g'(0) \equiv 1$, $g'(1) \equiv 4 \pmod 5$). Hence $X$ and $X - 1$ divide $\bar g(X)$ to multiplicity $1$ each, and by Hensel's lemma each lifts to a **unique** root $\alpha_0, \alpha_1 \in \mathbf Z_5$ (and no other root in $\overline{\mathbf Q}_5$ reduces to $0$ or $1$ mod $5$). At $x = 2, 3, 4$, $\bar g(x) \ne 0$. Therefore $g$ has **precisely two** roots in $\mathbf Q_5$ (`Escape.md:21`).
   - `EscapeCM.py` §4 lifts $\alpha_0, \alpha_1$ explicitly modulo $5^6$ for $p = 7, 127$.
   - Negative controls `NC2` ($p' = 13$ has only $1$ simple root $\{1\}$ in $\mathbf F_5$; note `p'=11` in `check.py:38` has a different table yet still has two simple roots $\{0, 4\}$, whereas $p'=13$ genuinely breaks the two-root condition) and `NC5` ($q' = 80$ divisible by $5$ collapses $\bar g \equiv -1 \pmod 5$ and breaks $\mathbf Z_5$-integrality).

### 3.2. Decomposition group and bonus unconditional mod-$5$ squarefreeness

Let $K$ be the splitting field of $g$ over $\mathbf Q$, $G = \operatorname{Gal}(K/\mathbf Q) \hookrightarrow S_p$ acting faithfully and transitively on the $p$ roots of $g$, and let $D = D(\mathfrak P/5) \cong \operatorname{Gal}(K_{\mathfrak P}/\mathbf Q_5) \le G$ be the decomposition group of a prime $\mathfrak P \mid 5$ of $K$.
- By local Galois theory in characteristic $0$, a root of $g$ is fixed by all of $D$ if and only if it lies in $\mathbf Q_5$.
- Hence $\operatorname{Fix}(D) = \{\alpha_0, \alpha_1\}$ has size $2$.
- Since $p \ge 7 > 2$, $D$ cannot be trivial, so there exists a nonidentity element $\sigma \in D \setminus \{1\} \subset G$.
- Every such $\sigma$ fixes $\alpha_0$ and $\alpha_1$ (at least two distinct roots). **No assumption that $5$ is unramified is required** (`Escape.md:21`).

**Bonus check (mod-$5$ squarefreeness actually holds unconditionally):** Over $\overline{\mathbf F}_5$, we have $\bar g(\pm 2) \ne 0$. For $X = z + z^{-1}$ with $z \ne 0, \pm 1$, $dX/dz = 1 - z^{-2} \ne 0$, so $\bar g(X) = \bar g'(X) = 0 \iff H(z) = z H'(z) = 0$ in $\overline{\mathbf F}_5$. Because $p \equiv 2 \pmod 5$ and $q \equiv 2 \pmod 5$, setting $u = z^p$ and clearing $z^{-1}$ gives
$$A(u) = (2z + 2) u^2 + 4z\, u + (2z^2 + 2z) = 0, \qquad B(u) = (3z + 1) u^2 + 3z\, u + 2z^2 = 0.$$
Exact computation in $\mathbf F_5[z]$ (`EscapeCM.py` §4) gives $\operatorname{Res}_u(A, B) = 4 z^2 (z^4 + 2z^3 + z^2 + 2z + 1)$. The quartic $m(z) = z^4 + 2z^3 + z^2 + 2z + 1$ is irreducible over $\mathbf F_5$, so $z \in \mathbf F_{625}^\times$ has degree $4$ (ruling out $2z+2=0$, $3z+1=0$, and $\operatorname{coef}_u = z(z+3)=0$) and multiplicative order $\operatorname{ord}(z) = 13$. Eliminating $u^2$ yields a unique common root $u \in \mathbf F_5(z)$ satisfying $u^{13} = 4 \equiv -1 \ne 1$ ($\operatorname{ord}(u) = 26$). Because $(z^p)^{13} = (z^{13})^p = 1 \ne -1$, $u = z^p$ has **no solution for any integer $p$**. Thus $\bar g \in \mathbf F_5[X]$ is unconditionally squarefree for every $p \equiv 7 \pmod{120}$, $5$ is unramified in $K$, and $\operatorname{Frob}_5 \in G$ has precisely two fixed points.

### 3.3. Nonabelian simple factor $N$ and avoidance of IR61 Theorem 2

We verify `rounds/087/Projective.md:17-19` line-by-line (invoked by `Escape.md:23`):
1. **Minimal normal subgroup $N \trianglelefteq G$ is transitive and nonabelian:** Since $G$ is transitive of prime degree $p$, the orbits of any nontrivial normal subgroup form equal-sized blocks dividing $p$, hence a single orbit of size $p$ (so $p \mid |N|$). If a minimal nontrivial normal subgroup $N$ were abelian, then any stabilizer $N_\omega$ would fix every point $m\cdot\omega$ ($m \in N$), so $N_\omega = 1$ and $|N| = p$ acting regularly by translation on $\mathbf F_p$. Then $G \le N_{S_p}(N) = \operatorname{AGL}_1(\mathbf F_p) = \{z \mapsto az + b : a \in \mathbf F_p^\times, b \in \mathbf F_p\}$. No nonidentity affine map fixes two distinct points ($a z_1 + b = z_1, a z_2 + b = z_2 \implies a = 1, b = 0$; exhaustively checked for $p \in \{7, 11, 13, 17, 19\}$ in `EscapeCM.py` §4 and `NC6`). This contradicts the existence of $1 \ne \sigma \in D \le G$ fixing $\alpha_0 \ne \alpha_1$. Therefore $N$ is **nonabelian** and $p \mid |N|$.
2. **$N$ is simple:** Let $M$ be a minimal nontrivial normal subgroup of $N$. Since $N$ is transitive of prime degree $p$, $M$ is transitive. If some $G$-conjugate $M' = g M g^{-1} \ne M$, then $M'$ is also a minimal normal subgroup of $N$, so $M \cap M' = 1$ and $[M, M'] \le M \cap M' = 1$. Any element of $C_{S_p}(M)$ fixing one point fixes all points (by transitivity of $M$), so $C_{S_p}(M)$ acts freely on $p$ points and has order $\le p$. Since $M' \le C_{S_p}(M)$ is transitive, $|M'| = p$, hence $|M| = p$, so $M$ is abelian and $M \le C_{S_p}(M)$ forces $C_{S_p}(M) = M$, contradicting $M' \le C_{S_p}(M)$ with $M' \ne M$. Hence $M \trianglelefteq G$, and minimality of $N$ gives $M = N$. Thus **$N$ is nonabelian simple** with $p \mid |N|$.
   - *Concrete certificate at $p = 7$ (`EscapeCM.py` §4):* Frobenius cycle types of $g_7$ at unramified primes $\ell = 5, 23, 31, 499$ are $(1,1,5)$, $(7,)$, $(1,6)$, and $(1,1,1,1,1,2)$ (transposition), certifying $G = \operatorname{Gal}(K/\mathbf Q) = S_7$ with minimal normal subgroup $N = A_7$ ($|A_7| = 2520$, $7 \mid 2520$).
3. **Escaping all three clauses of `IR61 Theorem 2` (`63-small-generators.md:47-53`):**
   - Solvable normal closure: excluded because $N$ is nonabelian simple.
   - Bounded nonabelian simple factor order $|S| \le c_0$: excluded as $p \to \infty$ because $p \mid |N| \implies |N| \ge p$.
   - Bounded permutation degree $S \hookrightarrow S_a$ with $a \le C W^b$: $N \hookrightarrow S_a \implies p \mid a! \implies a \ge p$, which grows exponentially in $W = 1 + \log(2d) = O(\log p)$.
   - Since $A \subset A(\theta)$, $\operatorname{Gal}(\widetilde{A(\theta)}/\mathbf Q)$ surjects onto $G$ and retains $N$ as a composition factor, so $A(\theta)$ itself also escapes all three clauses of `IR61 Theorem 2`.

### 3.4. Unavoidable large nonsolvable step and totally real lower bound

Let $L \supseteq A$ be any finite extension with tower $\mathbf Q = F_0 \subsetneq F_1 \subsetneq \dots \subsetneq F_m = L$ (`r_i = [F_i : F_{i-1}]`), Galois closure $\widetilde L \supseteq K$, $\widetilde G = \operatorname{Gal}(\widetilde L / \mathbf Q)$, $H_i = \operatorname{Gal}(\widetilde L / F_i)$, and restriction images $G_i = \pi(H_i) \le G = \operatorname{Gal}(K/\mathbf Q)$ (`Projective.md:19`).
1. $G_0 = G \supseteq N$, whereas $G_m \le \operatorname{Gal}(K/A) = G_x$ fixes the root $x$, so $N \not\le G_m$ (as $N$ is transitive). Let $i \in \{1, \dots, m\}$ be the first index with $N \le G_{i-1}$ and $N \not\le G_i$.
2. In the left-multiplication action of $G_{i-1}$ on $G_{i-1}/G_i$ (degree $s = [G_{i-1}:G_i]$), the kernel in $N$ is a proper normal subgroup of the simple group $N$, hence trivial. Thus $N \hookrightarrow S_s$, so $p \mid |N| \mid s!$, giving $s \ge p$. Since $H_{i-1}/H_i \twoheadrightarrow G_{i-1}/G_i$, we obtain $r_i = [H_{i-1}:H_i] \ge s \ge p$.
3. **Noncyclic and non-radical:** Because $G_{i-1}/\operatorname{Core}_{G_{i-1}}(G_i)$ is a quotient of the relative normal closure Galois group $H_{i-1}/\operatorname{Core}_{H_{i-1}}(H_i)$ and contains $N$, step $i$ has **nonsolvable** relative normal closure (`rounds/088/Barrier.md:21-23`). In particular it is neither cyclic nor a single-radical step ($x^n \in F_{i-1}$, whose relative normal closure is metabelian), so neither zero-charge discount of `IR61 Theorem 1` (`63-small-generators.md:45`) applies.
4. **Totally real lower bound (`Projective.md:21`, `IR61 §7`, `63-small-generators.md:232-245`):** Now assume $L$ is totally real. Then its Galois closure $\widetilde L$ is totally real. Let $\alpha \in F_i$ generate $F_i = F_{i-1}(\alpha)$, with $r_i \ge p \ge 7$ distinct nonzero relative conjugates $\alpha_1, \dots, \alpha_{r_i} \in \widetilde L$. At least one ratio $t = \alpha_j / \alpha_1 \in \widetilde L$ avoids $\{0, 1, -1\}$.
   - By the Weil projective height definition (matching `IR61 §2` Eq. (3), verified directly in §4.2 below),
     $$\eta_i = h([\gamma\alpha]_{\gamma : F_i \hookrightarrow \overline{\mathbf Q} \text{ over } F_{i-1}}) = h([1 : \alpha_2/\alpha_1 : \dots : \alpha_{r_i}/\alpha_1]) \ge h(t).$$
   - For $u \in \mathbf R$, $F(u) := \frac{|u(u^2-1)|}{\max(1, |u|)^4}$ satisfies $F(-u) = F(u)$ and $F(1/u) = F(u)$, so $\sup_{u \in \mathbf R} F(u) = \sup_{u \in [0, 1]} u(1 - u^2)$. By the exact polynomial identity (`EscapeCM.py` §3)
     $$4 - 27 u^2 (1 - u^2)^2 = (1 - 3 u^2)^2 (4 - 3 u^2) \ge 0 \qquad (u \in [0, 1]),$$
     we have $F(u) \le \frac{2}{3\sqrt{3}}$ at every real place of $\widetilde L$.
   - At every finite place $v$ of $\widetilde L$, the ultrametric inequality gives $|t(t^2-1)|_v \le \max(1, |t|_v)^4$.
   - Applying the product formula to $t(t^2 - 1) \in \widetilde L^\times$ across the totally real field $\widetilde L$ yields $0 \le \log\left(\frac{2}{3\sqrt{3}}\right) + 4 h(t)$, hence
     $$\eta_i \ge h(t) \ge \frac{1}{4}\log\!\left(\frac{3\sqrt{3}}{2}\right), \qquad r_i \eta_i \ge \frac{p}{4}\log\!\left(\frac{3\sqrt{3}}{2}\right).$$
   Every step of `Escape.md:7,23` is verified.

---

## 4. Local Norms, Projective Height $\eta$, and Discriminant of $A(\theta)$

**Source:** `rounds/088/Escape.md:7-9,27`; `formal/CMBridge.lean:25-30`; `brox/f9579a49/research/independent/63-small-generators.md:11-43,56-71`.

### 4.1. Local valuations of $x$ and $\theta$ at all finite places

Let $\ell$ be any rational prime and $v$ any valuation on $\overline{\mathbf Q}$ extending $v_\ell$ with $v(\ell) = 1$.
- **Case $\ell \nmid q$:** Then $v(q) = 0$, so $q^{-1} H(T) = T^{2p} + T^{2p-1} - q^{-1} T^p + T + 1 \in \mathbf Z_\ell[T]$ is monic with constant term $1 \in \mathbf Z_\ell^\times$. Hence every conjugate of $\theta$ has $v(\theta) = 0$ (a $v$-adic unit), and $v(x) = v(\theta + \theta^{-1}) \ge 0$.
- **Case $\ell \mid q$, $a := v_\ell(q) \ge 1$:**
  - If $v(x) \ge 0$, then $v(q(C_p(x)+C_{p-1}(x))) \ge a \ge 1 > 0 = v(-1)$, so $v(g(x)) = 0$, contradicting $g(x) = 0$.
  - Hence $v(x) < 0$. Because $C_p + C_{p-1} \in \mathbf Z[X]$ is monic of degree $p$, every lower-degree term satisfies $v(b_k x^k) \ge k v(x) > p v(x) = v(x^p)$. By the strict ultrametric inequality, $v(C_p(x)+C_{p-1}(x)) = p v(x)$, so $q(C_p(x)+C_{p-1}(x)) = 1$ gives $a + p v(x) = 0$, i.e. $v(x) = -a/p$.
  - The two reciprocal roots $\theta, \theta^{-1}$ above $x$ satisfy $v(\theta) + v(\theta^{-1}) = 0$ and $\min(v(\theta), v(\theta^{-1})) = v(x) = -a/p < 0$ (strict because the two valuations have opposite signs and are nonzero), yielding $\{v(\theta), v(\theta^{-1})\} = \{-a/p, +a/p\}$ (`Escape.md:27`, `formal/CMBridge.lean:25-30`).
  - Equivalently, the $\ell$-adic Newton polygon of $H(T) = q T^{2p} + q T^{2p-1} - T^p + q T + q$ is the lower convex hull of $\{(0,a), (1,a), (p,0), (2p-1,a), (2p,a)\}$, which consists of exactly two segments: $(0,a) \to (p,0)$ (slope $-a/p$, $p$ roots with $v = +a/p$) and $(p,0) \to (2p,a)$ (slope $+a/p$, $p$ roots with $v = -a/p$). Verified in `EscapeCM.py` §5 for all $73$ primes $p \equiv 7 \pmod{120}$ up to $20000$, including the non-squarefree $q$ cases $p \in \{7927, 13807, 19687\}$.

### 4.2. Projective height $\eta = \log(q)/p$ and $r\eta = 2\log(q)$

Apply `IR61 §2` Eq. (3) (`63-small-generators.md:58-71`) to the single step $K = \mathbf Q$ ($k = 1$) $\subset L = A(\theta) = \mathbf Q(\theta)$ ($r = 2p$) with generator $\theta$:
$$k \eta = \sum_{\sigma : K \hookrightarrow \mathbf C} \log H_\sigma - \sum_{\mathfrak p} a_{\mathfrak p} \log N\mathfrak p,$$
which coincides exactly with the standard absolute logarithmic Weil projective height $h([\gamma \theta]_\gamma)$ (checked by decomposing places of a Galois closure $\widetilde L$ over places of $K$ using $\sum_{w \mid \mathfrak p} e(w/\mathfrak p) f(w/\mathfrak p) = [\widetilde L : K]$).
- **Archimedean place ($\sigma = \mathrm{id}_{\mathbf Q}$):** $|\gamma \theta| = 1$ for all $2p$ conjugates $\gamma \theta$, so $H_\sigma = 1$ and $\log H_\sigma = 0$.
- **Finite places ($\ell$ prime):** $a_\ell = \min_{w \mid \ell} v_{\ell, w}(\theta)$ equals $0$ for $\ell \nmid q$ and $-v_\ell(q)/p$ for $\ell \mid q$.
- Summing over all places yields:
  $$\eta = 0 - \sum_{\ell \mid q} \left(-\frac{v_\ell(q)}{p}\right)\log \ell = \frac{1}{p}\sum_{\ell \mid q} v_\ell(q)\log \ell = \frac{\log q}{p}, \qquad r\eta = 2p \cdot \frac{\log q}{p} = 2\log q.$$
  (For comparison, the naive Weil height of $\theta$ itself is $h(\theta) = \frac{\log q}{2p} = \eta / 2$ because half the conjugates have valuation $+a/p$ and half have $-a/p$, whereas the projective tuple height picks up the full maximum $\ell^{a/p}$ at every place above $\ell \mid q$.)
- **Exact crossover vs totally real lower bound (`EscapeCM.py` §5):** $r_{\mathrm{CM}}\eta_{\mathrm{CM}} = 2\log(10p+12) < \frac{p}{4}\log(3\sqrt{3}/2) \iff 4^p (10p+12)^{16} < 27^p$. This fails at $p = 7$ ($4^7 \cdot 82^{16} > 27^7$) and holds strictly for all integers $p \ge 53$, hence for **every** prime $p \equiv 7 \pmod{120}$ with $p \ge 127$.

### 4.3. Discriminant bound $\delta_{A(\theta)} \le \log(2p) + 2\log q$

Consider the $2p$ elements $b_j := q \theta^j$ for $-p \le j < p$ (`Escape.md:27`):
1. **Integrality:** At $\ell \nmid q$, $v(q \theta^j) = 0 \ge 0$. At $\ell \mid q$ with $a = v_\ell(q)$,
   $$v(q \theta^j) = a + j v(\theta) = a\left(1 \pm \frac{j}{p}\right) \ge 0 \qquad (\forall\, |j| \le p).$$
   Thus $b_j \in \mathcal O_{A(\theta)}$ for all $-p \le j < p$ (indeed for $-p \le j \le p$).
   - **Sharpness (`NC4`, `EscapeCM.py` §§5,7):** For $|j| > p$, conjugates with $v(\theta) = -\operatorname{sgn}(j) a/p$ give $v(q \theta^j) = a(1 - |j|/p) < 0$. At $p = 7$, exact Faddeev–LeVerrier characteristic polynomials confirm $q\theta^j \in \mathcal O_{A(\theta)}$ for all $-7 \le j \le 7$, whereas $q\theta^{8}$ and $q\theta^{-8}$ fail integrality with denominator $q = 82$. The symmetric shift $-p \le j < p$ (rather than $0 \le j < 2p$) is essential.
2. **Linear independence and house:** $\sum_{j=-p}^{p-1} c_j q \theta^j = 0 \iff \sum_{k=0}^{2p-1} c_{k-p} \theta^k = 0 \implies c_j = 0$ since $[\mathbf Q(\theta):\mathbf Q] = 2p$. Hence $L_0 := \bigoplus_{j=-p}^{p-1} \mathbf Z b_j \subseteq \mathcal O_{A(\theta)}$ is a full-rank sublattice. Every complex embedding $\sigma$ satisfies $|\sigma(q\theta^j)| = q |\sigma(\theta)|^j = q$, so $|b_j|_\square = q$.
3. **Hadamard bound:** Each column of the $2p \times 2p$ embedding matrix $M = (\sigma_i(b_j))$ has Euclidean norm $q\sqrt{2p}$, so $|\det M| \le (q\sqrt{2p})^{2p} = (2p)^p q^{2p}$. Since $|\operatorname{disc}(A(\theta))|$ divides $|\operatorname{disc}(L_0)| = |\det M|^2$:
   $$|\operatorname{disc}(A(\theta))| \le |\operatorname{disc}(L_0)| \le (2p)^{2p} q^{4p} \implies \delta_{A(\theta)} = \frac{1}{2p}\log|\operatorname{disc}(A(\theta))| \le \log(2p) + 2\log q.$$
   Since $q = 10p + 12$, $\delta_{A(\theta)} \le 3\log p + O(1) = O(\log p)$, and in `IR61 Theorem 1` (`63-small-generators.md:11-43`), $W = 1 + \log(4p) = O(\log p)$, $E = W + \delta_{A(\theta)} = O(\log p)$, $\Omega = E + 2\log q = O(\log p)$, and $G = W^3 \Omega = O((\log p)^4)$ (compared to $\Omega(p \log^3 p)$ over any totally real enlargement).
4. **Exact check at $p = 7$ (`EscapeCM.py` §5):** Factoring $q\sigma_i(\theta)^{-p}$ from row $i$ of $M$ and using $\prod_i \sigma_i(\theta) = q/q = 1$ gives the exact identity $\operatorname{disc}(L_0) = q^{4p}\prod_{i<j}(\theta_i-\theta_j)^2 = q^2 \operatorname{disc}(H)$. At $p = 7$ ($q = 82$), exact Bareiss determinants of the $14 \times 14$ Gram matrix $(\operatorname{Tr}(b_j b_k))$ and the Sylvester matrices of $g_7, H_7$ yield:
   - $\operatorname{disc}(g_7) = 5711050137843946212333628311616$ with $v_2 = v_{41} = 6 = p - 1$;
   - $\operatorname{disc}(H_7) = -10665462632368325749741767967875224400866764001331107895773786112 < 0$ (matching $r_2 = 7$ odd) with $v_2 = v_{41} = 12 = 2(p - 1)$;
   - $\operatorname{disc}(L_0) = q^2 \operatorname{disc}(H_7) = -71714570740044622341263647815993008871428121144950369491182937817088$, strictly below the Hadamard bound $14^{14} \cdot 82^{28} = 4291215908873921225100059138800708759831484826565328166430813104111616$.
5. **Ramification contrast with round 87 (`rounds/088/Barrier.md:3-17`):** At every $\ell \mid q$, since $1 \le v_\ell(q) < p$ and $p \nmid q$, $A$ has tame ramification index $p$ over $\ell$, and $T^2 - xT + 1$ splits over $A_{\mathfrak l}$ (its roots have distinct valuations $\pm a/p$), so $\ell$ splits into two primes of ramification index $p$ in $A(\theta)$ (confirmed by $v_2(\operatorname{disc}(H_7)) = v_{41}(\operatorname{disc}(H_7)) = 2(p-1) = 12$). Thus $\operatorname{rad}(q)^{2(p-1)} \mid \operatorname{disc}(A(\theta))$, giving $\delta_{A(\theta)} \ge \frac{p-1}{p}\log\operatorname{rad}(q)$ — growing ramification $e = p$, in direct contrast to the round-87 family $F_p$ which has bounded ramification $e \le 3$ (`rounds/088/Barrier.md:11-17`).

---

## 5. Direct IR60 Integral Tower and Exact CM vs Integral Tower Distinction

**Source:** `rounds/088/Escape.md:29`; `rounds/087/Barrier.md:7-12,24-30`; `brox/d9cd78fc/research/independent/62-fourier-towers.md:9-25`; `brox/f9579a49/research/independent/63-small-generators.md:84-99,161-164`.

### 5.1. Construction, integrality, exact degrees, and IR60 cost $O((\log p)^3)$

Put $z = q^{1/p} \in \mathbf R_{>0}$ (real root of $T^p - q$) and $\beta = z\theta$ (`Escape.md:29`), forming the two-step tower
$$\mathbf Q = K_0 \subsetneq K_1 := \mathbf Q(z) \subsetneq K_2 := K_1(\beta) = \mathbf Q(z, \theta) = A(\theta, z).$$
1. **Integrality of $z$ and $\beta$:** $z$ is a root of monic $T^p - q \in \mathbf Z[T]$. At every finite place $\ell \nmid q$, $v(z) = v(\theta) = 0 \implies v(\beta) = 0$; at every $\ell \mid q$ with $a = v_\ell(q)$, $v(z) = a/p$ and $v(\theta) \in \{-a/p, +a/p\} \implies v(\beta) \in \{0, 2a/p\} \ge 0$. Directly, substituting $\theta = \beta/z$ into $q H(\theta) = 0$ and using $z^p = q$ gives the explicit **monic** polynomial over $\mathbf Z[z]$ (`EscapeCM.py` §1):
   $$P_\beta(T) = T^{2p} + z T^{2p-1} - T^p + q z^{p-1} T + q^2 \in \mathbf Z[z][T], \qquad P_\beta(z\theta) \equiv q H(\theta) \pmod{z^p - q}.$$
   Hence $z \in \mathcal O_{K_1}$ and $\beta \in \mathcal O_{K_2}$, satisfying IR60's integrality requirement (`62-fourier-towers.md:14`).
2. **Exact houses:** For every complex embedding $\sigma : K_2 \hookrightarrow \mathbf C$, $|\sigma(z)| = q^{1/p}$ and $|\sigma(\theta)| = 1$, so $|\sigma(\beta)| = q^{1/p}$. Therefore $|z|_\square = |\beta|_\square = q^{1/p} > 1$ and
   $$h_\square(z) = h_\square(\beta) = \frac{\log q}{p}.$$
3. **Exact relative degrees and strictness of the tower (closing `Escape.md:29`'s "at most $p$ and $2p$"):**
   - $T^p - q$ is Eisenstein at $2$ ($v_2(q) = 1$), so $r_1 = [K_1 : \mathbf Q] = p$ exactly.
   - Because $p \ge 7$ is odd, $T^p - q$ has $1$ real root and $(p-1)/2 \ge 3$ complex conjugate pairs (verified by exact Sturm count $= 1$ in `EscapeCM.py` §6 for $p \in \{7, 127, 367\}$).
   - Now consider the Galois closure $\widetilde{A(\theta)}$ of the CM field $A(\theta)$ over $\mathbf Q$. A compositum of CM fields is CM, so complex conjugation induces a single well-defined automorphism $c \in \operatorname{Aut}(\widetilde{A(\theta)})$ satisfying $\sigma(c(u)) = \overline{\sigma(u)}$ for all embeddings $\sigma : \widetilde{A(\theta)} \hookrightarrow \mathbf C$. Any subfield $E \subseteq \widetilde{A(\theta)}$ admitting a real embedding $\sigma_0$ must have $c|_E = \mathrm{id}_E$, hence $\overline{\sigma(u)} = \sigma(u)$ for *every* $\sigma$, i.e. $E$ must be totally real. Since $K_1$ has a real embedding yet is not totally real, $K_1 \not\subseteq \widetilde{A(\theta)}$.
   - Because $[K_1 : \mathbf Q] = p$ is prime, $K_1 \cap \widetilde{A(\theta)} = \mathbf Q$. As $\widetilde{A(\theta)}/\mathbf Q$ is Galois, $K_1$ and $\widetilde{A(\theta)}$ (hence $K_1$ and $A(\theta)$) are linearly disjoint over $\mathbf Q$.
   - Therefore $r_2 = [K_2 : K_1] = [A(\theta) : \mathbf Q] = 2p$ and $D := [K_2 : \mathbf Q] = 2p^2$ **exactly**, establishing strict inclusions $K_0 \subsetneq K_1 \subsetneq K_2$ (`62-fourier-towers.md:12`) and showing $A \subset A(\theta) \subset K_2$.
4. **Discriminant bound $\delta_{K_2} = O(\log p)$:** The $D = 2p^2$ integral monomials $z^i \beta^j$ ($0 \le i < p$, $0 \le j < 2p$) form a $\mathbf Q$-basis of $K_2$ contained in $\mathcal O_{K_2}$. Every embedding satisfies
   $$|\sigma(z^i \beta^j)| = q^{(i+j)/p} \le q^{(3p-2)/p} < q^3$$
   (`Escape.md:29`; `EscapeCM.py` §6). Hadamard's inequality on the $D \times D$ embedding matrix gives $|\operatorname{disc}(K_2)| \le D^D q^{6D}$, hence
   $$\delta_{K_2} \le \log(2p^2) + 6\log q = 8\log p + O(1) = O(\log p).$$
   (Using exact column norms $\sqrt{D}\, q^{(i+j)/p}$ with mean exponent $\frac{1}{2p^2}\sum_{i,j}\frac{i+j}{p} = \frac{3}{2} - \frac{1}{p}$ sharpens this to $\delta_{K_2} \le \log(2p^2) + (3 - \frac{2}{p})\log q$, consistent with the compositum bound $\delta_{K_2} \le \delta_{K_1} + \delta_{A(\theta)} \le \log(2p^2) + (3 - \frac{1}{p})\log q$.)
5. **Displayed IR60 cost $\mathcal C = Z U^2 = O((\log p)^3)$ (`62-fourier-towers.md:17-22`):**
   - $l = 2$, $R = \max(2, p, 2p) = 2p$, so $U = 1 + l + \log R = 3 + \log(2p) = O(\log p)$.
   - $\max(r_1 h_\square(z), r_2 h_\square(\beta)) = \max(\log q, 2\log q) = 2\log q = O(\log p)$.
   - $Z = 1 + \delta_{K_2} + \log(2D) + 2\log q \le 1 + \log(8p^4) + 8\log(10p+12) = O(\log p)$.
   - Therefore $\mathcal C = Z U^2 = O((\log p)^3)$ (saving a full factor of $W = O(\log p)$ over `IR61 §4`'s generic $G = W^3 \Omega = O((\log p)^4)$ because one single radical $z = q^{1/p}$ balances $\theta$ directly without adjoining $\mu_{2p}$ or binary-splitting radicands).

### 5.2. Exact CM vs Integral Tower Distinction

| Setting | Permitted enlargement $L \supseteq A$ | Generator type | Minimum presentation cost | Status for `Escape.md` family |
|---|---|---|---|---|
| **IR61 projective** | Totally real $L \supseteq A$ | Arbitrary nonzero $\theta_i \in F_i^\times$ | $\max_i r_i\eta_i \ge \frac{p}{4}\log(3\sqrt{3}/2)$, $G = \Omega(p\log^3 p)$ | Linear barrier holds (`Projective.md` §2 + `IR61 §7`) |
| **IR61 projective** | Quadratic **CM** $L = A(\theta)$ ($[L:\mathbf Q] = 2p$) | **Nonintegral** $\theta$ ($|\theta|_\infty = 1$, $v_\ell(\theta) = \pm a/p$) | $r\eta = 2\log q$, $\delta = O(\log p)$, $G = O(\log^4 p)$ | **Escapes linear barrier** (beats TR bound for $p \ge 53$, i.e. all $p \equiv 7 \pmod{120}, p \ge 127$) |
| **IR60 integral** | Any totally real **or CM** $L \supseteq A$ | **Integral** $\theta_i \in \mathcal O_{K_i}$ | $\max_i r_i h_\square(\theta_i) \ge \frac{p}{2}\log 2$, $\mathcal C \ge \frac{p}{2}\log 2\cdot (2+\log p)^2$ | **Linear barrier STILL holds** (by `rounds/087/Barrier.md:26-28`, since $A$ is non-Galois of prime degree $p$) |
| **IR60 integral** | **Non-CM** $K_2 = A(\theta, q^{1/p})$ ($[K_2:\mathbf Q] = 2p^2$) | **Integral** $z = q^{1/p}$, $\beta = z\theta$ | $\max_i r_i h_\square(\theta_i) = 2\log q$, $\mathcal C = O(\log^3 p)$ | **Escapes linear barrier**, NOT CM (beats CM IR60 bound for $p \ge 34$, i.e. all $p \equiv 7 \pmod{120}, p \ge 127$) |

Two sharp points on the non-CM status of $K_2 = A(\theta, z)$:
1. **By `rounds/087/Barrier.md:26` (house argument, `Escape.md:29`):** Any nonzero non-root-of-unity algebraic integer in a CM or totally real field has house $\ge \sqrt{2}$ (otherwise $\alpha\bar\alpha - 1 \in \mathcal O_L$ has all conjugates in $(-1, 1)$, forcing norm $0$ and $|\alpha|_\infty = 1$, hence a root of unity by Kronecker). Since $|z|_\square = |\beta|_\square = q^{1/p} < \sqrt{2} \iff (10p+12)^2 < 2^p$, which fails at $p = 7$ ($82^2 = 6724 > 128 = 2^7$, `NC6`) and holds for all $p \ge 15$, the house argument alone rules out $K_2$ being CM for all $p \equiv 7 \pmod{120}$ with $p \ge 127$ ("for large $p$"). Furthermore, because $A$ is non-Galois of prime degree $p$, $A \cap B = \mathbf Q$ for every cyclotomic field $B$, so `rounds/087/Barrier.md:28` proves **no** CM or totally real enlargement $L \supseteq A$ admits an IR60 integral tower beating $\max_i r_i h_\square(\theta_i) \ge \frac{p}{2}\log 2$.
2. **By direct signature obstruction (stronger, valid for all $p \equiv 7 \pmod{120}$ including $p = 7$):** As proved in §5.1, $K_1 = \mathbf Q(q^{1/p}) \subset K_2$ has $1$ real embedding and $(p-1)/2 \ge 3$ complex pairs, so $K_1$ cannot lie inside any CM field; hence $K_2$ is **never CM** even at $p = 7$. (Note $K_2$ is totally imaginary because it contains the totally imaginary field $A(\theta)$, illustrating the distinction between totally imaginary and CM.)

---
