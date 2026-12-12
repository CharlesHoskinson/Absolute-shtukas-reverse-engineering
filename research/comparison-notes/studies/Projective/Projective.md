# Rigorous Audit of `rounds/087/Projective.md` and `rounds/087/Density.md` Against IR61 and Exact CM Dichotomy

- **Primary Targets:** `rounds/087/Projective.md:1-21`, `rounds/087/Density.md:1-25`
- **Upstream & Companion Inputs:** `brox/f9579a49/research/independent/63-small-generators.md` (IR61), `rounds/087/Barrier.md:1-30`, `rounds/087/Parity.md:1-17`, `rounds/087/check.py:1-65`, `rounds/087/check.txt:1-23`, `rounds/087/Status.md:1-13`, `formal/TowerBarrier.lean:1-57`, `rounds/088/Escape.md:1-29`, `rounds/088/Barrier.md:1-33`, `rounds/088/Unit.md:1-19`

---

## Main claim

1. **Both `rounds/087/Projective.md:1-21` and `rounds/087/Density.md:1-25` hold unconditionally as algebraic/number-theoretic field and height theorems** (while Diophantine transfer in `IR61 Theorem 1` retains the external hypotheses of `IR60`/`IR53`/`IR54`/`IR58`, `brox/f9579a49/research/independent/63-small-generators.md:5,16-45`).
2. **Closed omissions and sharpenings identified in this audit:**
   - **Exact mod-$7$ state-space closure (`rounds/087/Projective.md:9-13`, `rounds/087/check.py:39-53`):** `check.py:47-51` tests only 11 finite values `range(11, 3400, 336)` without proving state closure. Auditing the full $4$-tuple state $S_n(x) = (S_{n-1}(x), S_n(x), S'_{n-1}(x), S'_n(x)) \bmod 7$ proves preperiod $0$, minimal periods $(28, 42, 7, 56, 56, 14, 21)$ at $x = 0, \dots, 6$, and exact state closure $S_0(x) = S_{168}(x) = S_{336}(x)$ ($\operatorname{lcm} = 168 \mid 336$) for **all** $n \ge 1$. Conceptually, for $x = z + z^{-1} \in \mathbf F_7 \setminus \{\pm 2\}$, $z^7 \in \{z, z^{-1}\}$ forces $z^{24} = 1$, giving $\operatorname{lcm}(24, 7) = 168 \mid 336$.
   - **Concrete Galois certificate at $p = 11$:** `f_11 mod 7` has squarefree factor degrees `(1, 1, 2, 7)`, so $\operatorname{Frob}_7^7 \in G \le S_{11}$ is a transposition $(2, 1^9)$ in a transitive prime-degree-$11$ group, certifying $\operatorname{Gal}(f_{11}/\mathbf Q) = S_{11}$ (minimal normal subgroup $A_{11}$, order $19{,}958{,}400$) directly from $\ell = 7$ alone.
   - **Stronger non-radical exclusion (`rounds/087/Projective.md:19`, `brox/f9579a49/research/independent/63-small-generators.md:45`):** Because $N$ embeds in $G_{i-1}/\operatorname{Core}_{G_{i-1}}(G_i)$ (a quotient of the relative normal closure Galois group of step $i$), step $i$ has **nonsolvable** relative normal closure (`rounds/088/Barrier.md:21-23`), ruling out **both** the cyclic discount AND the single-radical discount ($x^n \in F_{i-1}$, metabelian normal closure) of `IR61 Theorem 1`.
   - **Zero-float proof of `Density.md:7, 25`'s odd-$b$ parameter inequality:** For $N_b = \lceil 1024 b^2 \log(2b) \rceil$, exact rational `atanh` brackets yield $N_1 = 710$, $N_3 = 16513$, $N_5 = 58947$, with $N_b < 1025 b^2 \log(2b)$ even at $b = 1$ ($710 < 1025\log 2$), $\frac{\log N_b}{N_b} < \frac{7}{512 b^2} < \frac{\log 2}{16 b^2}$ ($>3\times$ safety margin), and exact integer power checks $N_b^{16 b^2} < 2^{N_b}$ for $b \in \{1, 3, 5\}$.
   - **Sharp endpoint ramification check ($e_{\max} \le 3$):** At $\ell = 17, p = 29 \equiv 12 \pmod{17}$, the quadratic $Q(X) = p(13 - X^2) - 3X$ has a double root at $X = 2$, yet the factor $(4 - X^2)$ on the LHS of $(4 - X^2) f'_p = Q(X) S_p + 3p f_p$ forces multiplicity $\le 2$ (verified exact multiplicity $2$), while in characteristic $2$, $f_p \equiv (X + 1) S_p \pmod 2$ with $X + 1 \nmid S_p \bmod 2$ gives multiplicity $\le 2$ everywhere.
   - **Exact CM extension vs CM escape dichotomy (§3):** A unified finite-place CM projective bound $r\eta \ge \min(\frac{p}{8}\log(3\sqrt{3}/2), \frac{p\log 2}{2 e_{\max}^2 b^3})$ separates bounded-ramification fields (`rounds/087/Projective.md` / `rounds/087/Barrier.md` $F_p$, $e_{\max} \le 3 \implies r\eta \ge \frac{p\log 2}{18 b^3}$ for all CM enlargements of degree $b$) from growing-ramification fields (`rounds/088/Escape.md` $A$, $e_{\max} = p, b = 2 \implies r\eta = 2\log(10p+12)$, violating $\frac{p\log 2}{144}$ starting at the exact prime $p = 4447 \equiv 7 \pmod{120}$, verified in `NC6`). Meanwhile, for IR60 integral towers, CM enlargements of **any** degree $b$ still suffer $\max_i r_i h_\square(\theta_i) \ge \frac{p}{2}\log 2$ for both families (`rounds/087/Barrier.md:26-28`).
3. **Formalization scope:** `formal/TowerBarrier.lean:1-57` (`rounds/087/Status.md:5`, `rounds/087/lean.txt:1-6`) machine-checks only `pell` ($C_n^2 + (4-X^2)S_n^2 = 4$), `incompatible` (common-zero exclusion), `gap` ($0 < x < 2 \implies |x-1| < 1$), and `sumBound` (scalar step of `Parity.md`). All prime-progression, Galois, tower-step, Vandermonde, and CM-dichotomy arguments are audited below and verified by exact computation in `studies/Projective/Projective.py`.

---

## 1. Analysis of `rounds/087/Projective.md`

**Source:** `rounds/087/Projective.md:1-21`; `rounds/087/Barrier.md:3-22`; `rounds/087/check.py:1-53`; `brox/f9579a49/research/independent/63-small-generators.md:11-55,232-247`.

### 1.1. Base fields $F_p$, Dirichlet progression, and irreducibility (`rounds/087/Projective.md:3-5`, `rounds/087/Barrier.md:3-22`)

For every prime $p \ge 5$, define $C_n, S_n \in \mathbf Z[X]$ by $P_{n+1} = X P_n - P_{n-1}$ with $(C_0, C_1) = (2, X)$ and $(S_0, S_1) = (0, 1)$, and set
$$f_p(X) := C_p(X) - 3 S_p(X), \qquad F_p := \mathbf Q[X]/(f_p).$$
1. **Dirichlet progression (`Projective.md:5`):** $336 = 2^4 \cdot 3 \cdot 7$ and $\gcd(11, 336) = 1$, so Dirichlet's theorem gives infinitely many primes $p \equiv 11 \pmod{336}$ (the 11 primes below $10000$ begin with $11, 347, 683, 1019, 2027, 2699, 3371$; `Projective.py` Suite 2).
2. **Real roots and total reality (`rounds/087/Barrier.md:14-16`):** At the $p - 1$ roots $2\cos(j\pi/p)$ ($j = 1, \dots, p-1$) of $S_p$, $f_p(2\cos(j\pi/p)) = 2(-1)^j$ alternates signs ($p - 2$ sign changes inside $(-2, 2)$). Since $p$ is odd, $f_p(2\cos((p-1)\pi/p)) = +2 > 0$, while $f_p(-2) = -2 - 3p < 0$, giving a $(p-1)$-st root in $(-2, 2)$. At $x = 2$, $f_p(2) = 2 - 3p < 0$, while at $x = 4 = z + z^{-1}$ ($z = 2 + \sqrt{3} > 1$),
   $$\frac{C_p(4)}{S_p(4)} = (z - z^{-1})\frac{z^p + z^{-p}}{z^p - z^{-p}} > z - z^{-1} = \sqrt{12} > 3 \implies f_p(4) > 0,$$
   giving a unique outlying root in $(2, 4)$. `Projective.py` Suite 1 independently verifies by exact primitive-integer Sturm sequences that $f_p$ has $p - 1$ roots in $(-2, 2)$, $1$ root in $(2, 4)$, and $p$ total real roots for $p \in \{5, 7, 11, 13, 17, 19, 23, 347\}$.
3. **Irreducibility (`rounds/087/Barrier.md:18`):** Any proper monic integral factor of $f_p$ missing the unique outlying root has all roots $x \in (-2, 2)$, so $x = z + z^{-1}$ for an algebraic integer $z$ with all conjugates on $|z| = 1$, hence $z$ is a root of unity (Kronecker). Then $C_p(x) = 3 S_p(x)$ is divisible by $3$ with every conjugate bounded in modulus by $2$. Taking norms forces $|N(C_p(x))| \le 2^{\deg} < 3^{\deg}$ while $3^{\deg} \mid N(C_p(x))$, so $C_p(x) = S_p(x) = 0$, contradicting the Pell identity $C_p^2 + (4 - X^2) S_p^2 = 4$ (`formal/TowerBarrier.lean:16-32`, verified polynomially in `Projective.py` Suite 1). Thus $F_p$ is totally real of degree $p$, and `Projective.py` Suite 6 verifies exact Bareiss trace discriminants $0 < \operatorname{disc}(f_p) \le (4p)^p 16^{p-1}$ with $3 \nmid \operatorname{disc}(f_p)$ for all 13 primes $5 \le p \le 47$ (while `NC2` confirms $3 \mid \operatorname{disc}(f_3) = 756$ and `NC3` confirms reducibility at perturbation $a = 0$).

### 1.2. Modulo-$7$ Frobenius with precisely two fixed points (`Projective.md:7-13`)

1. **Exact state-space periodicity ($168 \mid 336$):** Write $C_n = 2 S_{n+1} - X S_n$, so $f_n(X) = 2 S_{n+1}(X) - (X + 3) S_n(X)$ and $f'_n(X) = 2 S'_{n+1}(X) - S_n(X) - (X + 3) S'_n(X)$ (`rounds/087/check.py:45`). The autonomous $\mathbf F_7^4$-recurrence for $S_n^{\mathrm{st}}(x) := (S_n(x), S_{n+1}(x), S'_n(x), S'_{n+1}(x)) \bmod 7$,
   $$(u, v, du, dv) \longmapsto (v,\; x v - u,\; dv,\; v + x\, dv - du) \pmod 7, \qquad S_0^{\mathrm{st}}(x) = (0, 1, 0, 0),$$
   determines $(f_n(x), f'_n(x)) \bmod 7$.
   - For $x \in \mathbf F_7 \setminus \{\pm 2\} = \{0, 1, 3, 4, 6\}$, writing $x = z + z^{-1}$ with $z \in \mathbf F_{49}^\times$ satisfies $z^7 \in \{z, z^{-1}\}$ (since $x^7 = x$), so $z^6 = 1$ or $z^8 = 1$, hence $z^{24} = 1$ (stronger than the $|\mathbf F_{49}^\times| = 48$ bound in `Projective.md:9`). Differentiating introduces a factor $n \bmod 7$, so the period divides $\operatorname{lcm}(24, 7) = 168 \mid 336$.
   - At $x = 2$: $S_n(2) = n$, $S'_n(2) = \binom{n+1}{3} = \frac{n(n^2-1)}{6}$ (period $7$). At $x = 5 \equiv -2$: parity gives $S_n(-2) = (-1)^{n-1} n$, $S'_n(-2) = (-1)^n \frac{n(n^2-1)}{6}$ (period $14$).
   - `Projective.py` Suite 2 verifies exact preperiod $0$, minimal periods $(28, 42, 7, 56, 56, 14, 21)$ at $x = 0, \dots, 6$ ($\operatorname{lcm} = 168 \mid 336$), and exact state closure $S_0^{\mathrm{st}}(x) = S_{168}^{\mathrm{st}}(x) = S_{336}^{\mathrm{st}}(x)$, proving for **all** $p \equiv 11 \pmod{336}$ (closing `check.py:47-51`'s finite sample):
     $$f_p(0, 1, 2, 3, 4, 5, 6) \equiv (3, 4, 4, 1, 0, 0, 2) \pmod 7.$$
   - Negative control `NC1` (`check.py:52`) confirms mutating $p = 11$ by $+48$ ($p' = 59$, dropping the $\bmod 7$ endpoint constraint) fails the mod-$7$ value table.
2. **Exact derivative identity and squarefreeness mod $7$ (`Projective.md:11-13`):** From $C'_p = p S_p$ and $(4 - X^2) S'_p = X S_p - p C_p$ (verified polynomially in `Projective.py` Suite 1), substituting $C_p = f_p + 3 S_p$ yields
   $$(4 - X^2) f'_p(X) = \big(p(13 - X^2) - 3X\big) S_p(X) + 3p f_p(X).$$
   At any root $x \in \overline{\mathbf F}_7$ of $f_p$, $S_p(x) \ne 0$ by $C_p^2 + (4 - X^2) S_p^2 = 4$ in characteristic $7$. For $p \equiv 11 \equiv 4 \pmod 7$, the quadratic factor reduces to
   $$4(13 - X^2) - 3X \equiv 3(X^2 + 6X + 1) \equiv 3(X - 3)(X - 5) \pmod 7.$$
   Thus any repeated root of $f_p \bmod 7$ in $\overline{\mathbf F}_7$ must belong to $\{2, -2\} \cup \{3, 5\} = \{2, 3, 5\} \subset \mathbf F_7$:
   - $x = 2$: $f_p(2) \equiv 4 \ne 0 \pmod 7$ (not a root);
   - $x = 3$: $f_p(3) \equiv 1 \ne 0 \pmod 7$ (not a root);
   - $x = 5 \equiv -2$: $f'_p(-2) = C'_p(-2) - 3 S'_p(-2) = p^2 + 3 \cdot \frac{p(p^2 - 1)}{6} = p^2 + \frac{p(p^2 - 1)}{2} \equiv 2 + 2 = 4 \ne 0 \pmod 7$ (simple root).
   Hence $f_p \bmod 7$ is squarefree, $7$ is unramified in the splitting field $K$ of $f_p$, and $\operatorname{Frob}_7 \in G = \operatorname{Gal}(K/\mathbf Q)$ acts on the $p$ roots with **precisely two fixed points** (lifting $4, 5 \in \mathbf F_7$). Since $p \ge 11 > 2$, $\operatorname{Frob}_7 \ne 1$.
3. **Direct Galois certificate at $p = 11$ (`Projective.py` Suite 2):** Distinct-degree factorization gives $f_{11} \bmod 7$ of degree multiset `(1, 1, 2, 7)` (and `(11,)` mod $19$). Raising $\operatorname{Frob}_7$ to the $7$-th power yields a **transposition** $(2, 1^9) \in G$ inside a transitive prime-degree-$11$ group, certifying $G = \operatorname{Gal}(f_{11}/\mathbf Q) = S_{11}$ (minimal normal subgroup $A_{11}$ of order $19{,}958{,}400$).

### 1.3. Group simplicity, unavoidable nonsolvable step, and totally real lower bound (`Projective.md:15-21`)

1. **Nonabelian simple minimal normal subgroup $N \trianglelefteq G$ (`Projective.md:17-19`):**
   - Since $G \le S_p$ is transitive of prime degree $p$, every nontrivial normal subgroup has equal-sized orbits dividing $p$, hence is transitive (divisible by $p$).
   - If a minimal nontrivial normal subgroup $N \trianglelefteq G$ were abelian, any point stabilizer $N_\omega$ would fix every point $m\cdot\omega$ ($m \in N$), so $N_\omega = 1$ and $|N| = p$ acting regularly on $\mathbf F_p$. Then $G \le N_{S_p}(N) = \operatorname{AGL}_1(\mathbf F_p) = \{z \mapsto az + b : a \in \mathbf F_p^\times, b \in \mathbf F_p\}$. No nonidentity affine map fixes two distinct points ($a z_1 + b = z_1, a z_2 + b = z_2 \implies a = 1, b = 0$; verified exhaustively for $p \in \{5, 7, 11, 13, 17\}$ in `Projective.py` Suite 2), contradicting $\operatorname{Frob}_7 \ne 1$ fixing two roots. Hence $N$ is **nonabelian** and $p \mid |N|$.
   - Let $M$ be a minimal nontrivial normal subgroup of $N$. Since $N$ is transitive of prime degree $p$, $M$ is transitive. If some $G$-conjugate $M' = g M g^{-1} \ne M$, then $M' \trianglelefteq N$ is also minimal normal, so $M \cap M' = 1$ and $[M, M'] \le M \cap M' = 1$. Any element of $C_{S_p}(M)$ fixing a point fixes all points by transitivity of $M$, so $C_{S_p}(M)$ acts freely ($|C_{S_p}(M)| \le p$). Transitivity of $M' \le C_{S_p}(M)$ forces $|M'| = |M| = p$, so $M$ is abelian and $M \le C_{S_p}(M)$ forces $C_{S_p}(M) = M$, contradicting $M' \ne M$. Hence $M \trianglelefteq G$, and minimality of $N$ gives $M = N$. Thus **$N$ is nonabelian simple** with $p \mid |N|$.
2. **Escaping all three clauses of `IR61 Theorem 2` (`63-small-generators.md:47-53`):** $N$ is nonabelian (non-solvable), $|N| \ge p \to \infty$ (unbounded order), and any embedding $N \hookrightarrow S_a$ requires $p \mid |N| \mid a! \implies a \ge p$, growing exponentially in $W = 1 + \log(2d) = O(\log p)$.
3. **Unavoidable nonsolvable step $r_i \ge p$ (`Projective.md:19`, `rounds/088/Barrier.md:21-23`):** For **any** finite extension $L \supseteq F_p$ and any tower $\mathbf Q = F_0 \subsetneq F_1 \subsetneq \dots \subsetneq F_m = L$ ($r_i = [F_i : F_{i-1}]$), take a finite Galois closure $\widetilde L \supseteq K$, $H_i = \operatorname{Gal}(\widetilde L / F_i)$, and restriction images $G_i = \pi(H_i) \le G$. Since $N \le G_0 = G$ and $N \not\le G_m \le \operatorname{Gal}(K/F_p)$ (by transitivity of $N$), let $i$ be the first step with $N \le G_{i-1}$ and $N \not\le G_i$. Because $N$ is simple, $N$ acts faithfully on $G_{i-1}/G_i$ (size $s$), forcing $p \mid |N| \mid s! \implies s \ge p$, hence $r_i = [H_{i-1} : H_i] \ge s \ge p$. Moreover, $N$ embeds in $G_{i-1}/\operatorname{Core}_{G_{i-1}}(G_i)$, a quotient of the relative normal closure Galois group $H_{i-1}/\operatorname{Core}_{H_{i-1}}(H_i)$. Thus step $i$ has **nonsolvable** relative normal closure, ruling out **both** the cyclic discount AND the single-radical discount ($x^n \in F_{i-1}$, metabelian normal closure) of `IR61 Theorem 1` (`63-small-generators.md:45`).
4. **Totally real lower bound (`Projective.md:21`, `63-small-generators.md:69,232-247`):** When $L$ is totally real, so is $\widetilde L$. For any relative generator $\theta_i$ of $F_i/F_{i-1}$, among its $r_i \ge p \ge 11$ distinct nonzero relative conjugates some ratio $t = \theta_{i,a}/\theta_{i,b} \notin \{0, \pm 1\}$. The absolute projective height $\eta_i = h([\gamma\theta_i]_\gamma)$ (normalized per `IR61 §2` Eq. (3), `63-small-generators.md:69`) satisfies $\eta_i \ge h(t)$. By sign/inversion symmetry and the exact polynomial identity (`Projective.py` Suite 3)
   $$4 - 27 u^2 (1 - u^2)^2 = (1 - 3 u^2)^2 (4 - 3 u^2) \ge 0 \qquad (u \in [0, 1]),$$
   we have $|t(t^2-1)|/\max(1,|t|)^4 \le 2/(3\sqrt{3})$ at every real place and $\le 1$ at every finite place, so the product formula gives $\eta_i \ge h(t) \ge \frac{1}{4}\log(3\sqrt{3}/2)$ and $r_i \eta_i \ge \frac{p}{4}\log(3\sqrt{3}/2)$.

---

## 2. Analysis of `rounds/087/Density.md`

**Source:** `rounds/087/Density.md:1-25`; `rounds/087/check.py:54-65`.

### 2.1. Real-embedding fraction and variance averaging (`Density.md:3-15`)

Allow **any** finite enlargement $L \supseteq F_p$ with real embedding fraction $\rho := r_1(L)/[L:\mathbf Q] > 0$ satisfying $p\rho \ge 4$, and let $E/K$ ($E = K(\theta)$, $r = [E:K] \ge p$, $k = [K:\mathbf Q]$) be the nonsolvable step from §1.3.
1. **Monotonicity $u \ge \rho$ (`Density.md:9`):** Every real embedding of $L$ restricts to a real embedding of $E$, and each real embedding of $E$ has at most $[L:E]$ lifts to $L$, so $r_1(L) \le [L:E] r_1(E) \implies u := r_1(E)/[E:\mathbf Q] \ge \rho$.
2. **Mean real lift count (`Density.md:9`):** For each of the $k$ complex embeddings $\sigma : K \hookrightarrow \mathbf C$, let $a_\sigma := \#\{\gamma : E \hookrightarrow \mathbf R \mid \gamma|_K = \sigma\}$ (zero for non-real $\sigma$). Then $\sum_\sigma a_\sigma = r_1(E) = u r k$, so $\mathbf E_\sigma[a_\sigma] = ru$.
3. **Admissible pair fraction (`Density.md:11-15`):** Fix a finite Galois closure $\Omega$ of $L/\mathbf Q$ containing the $r$ distinct nonzero relative conjugates $\theta_1, \dots, \theta_r$. At each embedding $\tau : \Omega \hookrightarrow \mathbf C$ extending $\sigma = \tau|_K$, at least $a_\sigma$ of the entries $\tau(\theta_1), \dots, \tau(\theta_r)$ are real. Each real entry matches at most itself and its negative among distinct real entries, yielding at least $\max(0, a_\sigma(a_\sigma - 2)) \ge a_\sigma^2 - 2 a_\sigma$ ordered distinct pairs $(i, j)$ ($i \ne j$) with $\tau(\theta_i), \tau(\theta_j) \in \mathbf R$ and $\tau(\theta_i/\theta_j) \ne \pm 1$.
   - Since every $\sigma$ has the exact same number $[\Omega:\mathbf Q]/k$ of extensions $\tau$, averaging first over $\tau$ (using $\mathbf E[a_\sigma^2] - (\mathbf E[a_\sigma])^2 = \operatorname{Var}(a_\sigma) \ge 0$) and then over the $r(r - 1)$ ordered distinct pairs yields a fixed pair $(i_0, j_0)$ whose ratio $t := \theta_{i_0}/\theta_{j_0}$ has admissible embedding fraction
     $$\alpha \ge \frac{r^2 u^2 - 2 r u}{r(r - 1)}.$$
   - Because $ru \ge p\rho \ge 4$, we have $2ru \le \frac{1}{2} r^2 u^2$, so $r^2 u^2 - 2ru \ge \frac{1}{2} r^2 u^2$, and $r(r-1) < r^2$ yields
     $$\alpha > \frac{u^2}{2} \ge \frac{\rho^2}{2}.$$
   - Verified across rational grids and discrete $a_\sigma$ distributions in `Projective.py` Suite 3. **Negative control `NC4`** confirms that dropping $p\rho \ge 4$ breaks this step: at $p = r = 11$ and $u = \rho = 1/4$ ($p\rho = 11/4 < 4$), $(r^2 u^2 - 2ru)/(r(r-1)) = \frac{3}{160} < \frac{1}{32} = \rho^2/2$.

### 2.2. Vandermonde product $V(t)$ and product-formula height estimate (`Density.md:15-25`)

1. **Nonvanishing:** Since $\alpha > 0$, $t$ has a real conjugate $\ne 0, \pm 1$, so $t$ is not a root of unity, hence
   $$V(t) := \prod_{0 \le i < j < N} (t^{2j} - t^{2i}) \ne 0.$$
   (Negative control `NC5` confirms $V(\pm 1) = 0$.)
2. **Degree and inversion symmetry (`Density.md:19`, `check.py:56-64`):** Each index $k \in \{0, \dots, N-1\}$ appears in $N - 1$ pairs, so
   $$D := \sum_{0 \le i < j < N} 2(i + j) = 2(N - 1)\frac{N(N - 1)}{2} = N(N - 1)^2 < N^3.$$
   Since $t^{-2j} - t^{-2i} = -t^{-2(i+j)}(t^{2j} - t^{2i})$, we have $V(1/t) = (-1)^{\binom{N}{2}} t^{-D} V(t)$, so $F_v(t) := |V(t)|_v / \max(1, |t|_v)^D$ is invariant under $t \mapsto 1/t$ at every place $v$. Thus we may assume $|t|_v \le 1$ at each place individually.
3. **Local bounds with $|t|_v \le 1$:**
   - *Finite places:* $|t^{2j} - t^{2i}|_v \le 1 \implies F_v(t) \le 1$.
   - *All archimedean embeddings $\tau : \Omega \hookrightarrow \mathbf C$:* Writing $x_k = \tau(t)^{2k}$ ($|x_k| \le 1$), $V(\tau(t)) = \det(x_k^m)_{0 \le k,m < N}$ is an $N \times N$ Vandermonde determinant whose rows have Euclidean norm $\le \sqrt{N}$, so Hadamard gives $|V(\tau(t))| \le N^{N/2}$.
   - *Admissible real embeddings $\tau$:* Here $x_k = \tau(t)^{2k} \in [0, 1]$. Partitioning $[0, 1] = [0, 1/2] \cup (1/2, 1]$ with $a$ and $b = N - a$ nodes puts $\binom{a}{2} + \binom{b}{2} = \frac{a^2 + b^2 - N}{2} \ge \frac{N(N-2)}{4}$ pairs into the same half (each contributing $\le 1/2$, remaining pairs $\le 1$), giving $|V(\tau(t))| \le 2^{-N(N-2)/4}$ (verified for $4 \le N \le 100$ and all $0 \le a \le N$, plus $105$ exact rational evaluations for $4 \le N \le 24$, in `Projective.py` Suite 4).
4. **Product formula (`Density.md:21-25`):** Counting all $[\Omega:\mathbf Q]$ complex embeddings individually:
   $$D h(t) \ge \alpha \cdot \frac{N(N - 2)}{4}\log 2 - (1 - \alpha)\cdot \frac{N}{2}\log N \ge \frac{\rho^2 N(N - 2)\log 2}{8} - \frac{N}{2}\log N.$$
   For any integer $N \ge 4$ ($N - 2 \ge N/2$) satisfying $\frac{\log N}{N} \le \frac{\rho^2\log 2}{16}$ ($\frac{N}{2}\log N \le \frac{\rho^2 N^2 \log 2}{32}$):
   $$D h(t) \ge \frac{\rho^2 N^2\log 2}{16} - \frac{\rho^2 N^2\log 2}{32} = \frac{\rho^2 N^2\log 2}{32}.$$
   Since $\eta \ge h(t)$, $D < N^3$, and $r \ge p$:
   $$r \eta \ge \frac{p \rho^2 \log 2}{32 N}.$$
5. **Odd relative degree $b = [L : F_p]$ (`Density.md:7, 25`):** Every real embedding of $F_p$ has at least one real lift to $L$ (an odd-degree real polynomial has at least one real root), so $\rho \ge 1/b$ and $p\rho \ge 4$ holds for all $p \ge 4b$. Setting $N_b := \lceil 1024 b^2 \log(2b) \rceil \ge 710 \ge 4$:
   - For all $b \ge 1$, $\log(2b) < 2b$ gives $N_b < 1024 b^2 (2b) + 1 = 256 (2b)^3 + 1 < 1025 (2b)^3$, and $1025 < 2^{11} \le (2b)^{11}$, hence
     $$\log N_b < \log 1025 + 3\log(2b) < 14\log(2b), \qquad \frac{\log N_b}{N_b} < \frac{14\log(2b)}{1024 b^2 \log(2b)} = \frac{7}{512 b^2} < \frac{\log 2}{16 b^2} \le \frac{\rho^2\log 2}{16}$$
     (exact rational bracket in `Projective.py` Suite 4 verifies $\frac{7}{512} < \frac{\log 2}{16}$ with $>3\times$ headroom, computes exact ceilings $N_1 = 710$, $N_3 = 16513$, $N_5 = 58947$, confirms $N_b < 1025 b^2 \log(2b)$ even at $b = 1$, and directly certifies the integer power inequality $N_b^{16 b^2} < 2^{N_b}$ for $b \in \{1, 3, 5\}$).
   - Thus $r\eta \ge \frac{p\log 2}{32800 b^4 \log(2b)} = \Omega\!\left(\frac{p}{b^4\log(2b)}\right)$ for all odd $b \ge 1$ and $p \ge 4b$.
6. **Scope remark:** Because `Density.md` uses only the nonsolvable step $r \ge p$ from `Projective.md` §2, the identical bound $r\eta \ge p\rho^2\log(2)/(32 N)$ applies equally to `rounds/088/Escape.md`'s family $A$ ($p \equiv 7 \pmod{120}$).

---

## 3. Sharp CM Extension vs CM Obstruction Classification

**Source:** `rounds/087/Density.md:25`; `rounds/087/Barrier.md:7-12,24-30`; `rounds/087/Parity.md:3-17`; `rounds/088/Barrier.md:3-33`; `rounds/088/Escape.md:7-9,27-29`; `rounds/088/Unit.md:3-19`.

### 3.1. Why `Projective.md` and `Density.md` stop at CM enlargements

Every CM field $L$ is totally imaginary, so $r_1(L) = 0$ and $\rho = 0$. The group-theoretic argument of §1.3 survives unconditionally over any CM enlargement $L \supseteq F$ (yielding a nonsolvable step $E/K$ of degree $r \ge p$ with base degree $k = [K:\mathbf Q] = \frac{bp}{[L:E] r} \le b = [L:F]$ and at least one non-torsion conjugate ratio $t = \theta_i/\theta_j$). However, in a CM normal closure $\widetilde L$, complex conjugation commutes with all embeddings, so $t\bar t$ is totally positive real of height $\le 2\eta$. Applying `IR61 §7` to $t\bar t$ (`rounds/088/Barrier.md:27`) gives the sharp archimedean dichotomy:
$$\text{either}\quad \eta \ge \frac{1}{8}\log\!\left(\frac{3\sqrt{3}}{2}\right) \qquad\text{or}\qquad t\bar t = 1 \text{ (i.e. } |\tau(t)| = 1 \text{ at every archimedean embedding } \tau\text{).}$$
When $t\bar t = 1$ everywhere at $\infty$, the archimedean contribution to $\eta$ vanishes, and Kronecker's theorem forces a nonzero valuation spread at some **finite place** $\ell$.

### 3.2. Unified finite-place CM projective bound

Let $F/\mathbf Q$ be a totally real field of prime degree $p$ with a nonabelian simple factor $N$ ($p \mid |N|$) and maximal ramification index $e_{\max} := \max_\ell e(F/\mathbf Q, \ell)$, and let $L \supseteq F$ be any CM enlargement of relative degree $b = [L:F]$.
- In the second branch ($\eta < \frac{1}{8}\log(3\sqrt{3}/2)$), $t\bar t = 1$ for every ratio $\theta_i/\theta_j$, so $\theta_i\bar\theta_i = C$ is independent of $i$, meaning $[\theta_i^{-1}] = [\bar\theta_i]$ in $\mathbf P^{r-1}(\widetilde L)$ has the same projective height $\eta$ (`rounds/088/Barrier.md:27`).
- Summing `IR61 §2` Eq. (3) (`63-small-generators.md:69`) for $[\theta_i]$ and $[\theta_i^{-1}]$ expresses $2\eta$ as the weighted sum of local valuation spreads $\frac{1}{k}\sum_{\mathfrak p \mid \ell} e(\mathfrak p/\ell) f(\mathfrak p/\ell) \log\ell \cdot (\max_{w\mid\mathfrak p} v_\ell(\theta) - \min_{w\mid\mathfrak p} v_\ell(\theta))$.
- At a finite place $\ell$ where the non-torsion ratio $t = \theta_i/\theta_j$ has $v_\ell(\theta_i) \ne v_\ell(\theta_j)$, each valuation lies in $\frac{1}{e_m}\mathbf Z$ with $e_m \le b e_{\max}$, so the minimum nonzero spread is at least $\frac{1}{(b e_{\max})^2}$ (sharply $\frac{1}{b e_{\max}(b e_{\max}-1)}$ when $e_1 \ne e_2$; verified for $2 \le M \le 30$ in `Projective.py` Suite 5). Using $k \le b$ and $\log\ell \ge \log 2$ gives:
  $$2\eta \ge \frac{\log 2}{k (b e_{\max})^2} \ge \frac{\log 2}{e_{\max}^2 b^3} \implies r\eta \ge \min\!\left(\frac{p}{8}\log\!\left(\frac{3\sqrt{3}}{2}\right),\; \frac{p\log 2}{2 e_{\max}^2 b^3}\right).$$

### 3.3. Complete four-regime dichotomy (obstruction vs escape)

1. **Regime 1 — IR60 integral towers over ANY CM enlargement (`rounds/087/Barrier.md:26-28`):** Unconditional linear obstruction $\max_i r_i h_\square(\theta_i) \ge \frac{p}{2}\log 2$ and $\mathcal C \ge \frac{p}{2}\log 2 \cdot (2+\log p)^2$ for **both** $F_p$ and `Escape.md`'s $A$, regardless of $b = [L:F]$ or $e_{\max}$ (any non-torsion algebraic integer in a CM field has house $\ge \sqrt{2}$).
2. **Regime 2 — Arbitrary enlargements with odd $b$ or positive real density $\rho > 0$ (`rounds/087/Parity.md:3-17`, `rounds/087/Density.md:5-7`):** Obstructions hold for both families without CM restriction: IR60 $\max_i r_i h_\square(\theta_i) \ge p/(16 b^2)$ for odd $b$, and IR61 $r\eta \ge \frac{p\rho^2\log 2}{32 N} = \Omega\!\left(\frac{p}{b^4\log(2b)}\right)$ for odd $b$, $p \ge 4b$.
3. **Regime 3 — IR61 projective towers over CM enlargements of bounded-ramification $F_p$ (`rounds/088/Barrier.md:5-33`):** For $f_p = C_p - 3 S_p$, Hasse multiplicities satisfy $e_{\max} \le 3$ (at odd $\ell$, $(4-X^2) f'_p = Q(X) S_p + 3p f_p$ with $\deg Q = 2$ gives $m \le 3$, and $m \le 2$ at $x_0 = \pm 2$ even at the sharp $\ell = 17, p = 29 \equiv 12 \pmod{17}$ double-root-of-$Q$ witness; at $\ell = 2$, $f_p \equiv (X+1) S_p$ with $X+1 \nmid S_p$ gives $m \le 2$; `Projective.py` Suite 1). Plugging $e_{\max} = 3$ into §3.2 (and verifying the finite-place branch is strictly tighter than the archimedean branch for all $b \ge 1$, `Projective.py` Suite 5) extends the projective obstruction to **every** CM enlargement $L \supseteq F_p$ of degree $b$:
   $$r\eta \ge \frac{p\log 2}{18 b^3}.$$
   In particular, polylogarithmic $r\eta$ is blocked for all CM enlargements with $b = o((p/\log^c p)^{1/3})$.
4. **Regime 4 — IR61 projective towers over CM enlargements of growing-ramification $A$ (`rounds/088/Escape.md:7-9,27`):** For $g(X) = q(C_p + C_{p-1}) - 1$ ($p \equiv 7 \pmod{120}$, $q = 10p+12$), every $\ell \mid q$ has ramification index $e_{\max} = p$. The unified bound §3.2 at $b = 2, e_{\max} = p$ collapses to $\frac{\log 2}{16 p} \to 0$, and the quadratic CM extension $A(\theta)$ ($\theta + \theta^{-1} = x$, $b = 2$) realizes an explicit **CM escape** with $\eta = \log(q)/p$, $r\eta = 2\log(10p+12) = O(\log p)$, and $\delta_{A(\theta)} = O(\log p)$. **Negative control `NC6`** verifies that `Escape.md`'s $r\eta = 2\log(10p+12)$ violates the bounded-ramification CM lower bound $p\log(2)/144$ ($b = 2$) for every $p \ge 4447$ (with $p = 4447 = 37 \cdot 120 + 7$ itself prime, $2^{4447} > 44482^{288}$).
5. **Open boundary:** For $F_p$ ($e_{\max} \le 3$), unbounded-degree CM enlargements ($b \gtrsim p^{1/3}$) and totally imaginary non-CM enlargements ($\rho = 0$, reduced to small nontorsion units in `rounds/088/Unit.md:5-7`) remain open.

---
