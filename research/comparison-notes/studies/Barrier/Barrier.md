# Conditional proof of Rounds 087 and 088 Barrier Arguments

- **Primary targets:** `rounds/087/Barrier.md` (`1-30`), `rounds/088/Barrier.md` (`1-33`)
- **Cited dependencies audited:** `rounds/087/Projective.md` (`1-21`), `rounds/087/Parity.md` (`1-17`), `rounds/087/check.py` (`1-65`), `rounds/088/check.py` (`1-84`), `rounds/088/check.txt` (`1-3`), `rounds/088/Escape.md` (`1-29`), `rounds/088/Unit.md` (`1-19`), `rounds/088/Status.md` (`1-13`), `brox/d9cd78fc/research/independent/62-fourier-towers.md` (`7-40`), `brox/f9579a49/research/independent/63-small-generators.md` (`7-100`, `232-249`), `formal/TowerBarrier.lean` (`1-57`), `formal/CMBridge.lean` (`1-40`)
- **Audit verdict:** `passed` (complete conditional proof of both `rounds/087/Barrier.md` and `rounds/088/Barrier.md`; zero unsupported steps, zero mathematical errors, zero circularity)
- **Companion executable certificate:** `studies/Barrier/Barrier.py` (stdlib-only, zero floats, 10 positive suites / 2168 exact checks + 5 deliberate failing negative controls)

---

## Main claim

We audited every algebraic, local-field, group-theoretic, and height-theoretic arrow in `rounds/087/Barrier.md:1-30` and `rounds/088/Barrier.md:1-33` (including the Frobenius and simplicity steps invoked from `rounds/087/Projective.md:7-20` and the cost/height definitions invoked from IR60 `brox/d9cd78fc/research/independent/62-fourier-towers.md:9-23` and IR61 `brox/f9579a49/research/independent/63-small-generators.md:25-73,232-245`).

**Main finding.** Both barrier theorems are **mathematically sound** as conditional deductions from the IR60 and IR61 presentation-cost definitions (their field-theoretic lower bounds are unconditional algebraic number theory, while their interpretation as presentation-cost barriers rests on the IR60/IR61 cost expressions). No step is false, circular, or inferred from finite samples. Seven compressed justifications in the source notes required full expansion and independent verification; all seven hold rigorously, and our audit establishes several **strictly sharper structural facts** and explicit witnesses:

1. **Characteristic 2 exactness and absence of $2$-index divisors (`rounds/088/Barrier.md:17`).** The source proves root multiplicity $\le 3$ mod $2$. For every prime $p \ge 5$, $f_p(X) \equiv (X+1) U_p(X)^2 \pmod 2$ where $U_p(X) = 1 + \sum_{k=1}^{(p-1)/2} C_k(X)$ is separable in $\mathbb{F}_2[X]$ and $U_p(1) = 1 \ne 0$, so the exact maximum root multiplicity mod $2$ is **$2$** (multiplicity $3$ occurs only at the excluded prime $p = 3$, NC1). Moreover, the exact $\mathbb{Z}[X]$ identity $f_p(X) = (X - 2) A_p(X)^2 - 3 A_p(X) B_p(X) + 2$ (with $A_p = \Phi_p^+$, $B_p(X) = (-1)^{(p-1)/2} A_p(-X)$) implies by Dedekind's index criterion that **$2$ never divides $[\mathcal{O}_{F_p} : \mathbb{Z}[x]]$** for any prime $p \ge 5$, and determines the exact $2$-adic factorization $2\mathcal{O}_{F_p} = \mathfrak{P}_0 \prod_j \mathfrak{P}_j^2$ ($e(\mathfrak{P}_0/2) = 1$, $e(\mathfrak{P}_j/2) = 2$).
2. **Odd primes, positive-characteristic derivatives, sharpness of $e \le 3$, and genuine odd index divisors (`rounds/088/Barrier.md:11-17`).** The multiplicity bound $m \le 3$ from $(4 - X^2) f_p' = (p(13 - X^2) - 3X) S_p + 3p f_p$ survives even when $\ell \mid m$ (vanishing order rises to $\ge m > m-1$) and at $a = \pm 2$ (where $4 - X^2$ forces $m \le 2$). At $\ell = 3$ and $\ell = p$ ($p \ge 5$), $f_p$ is in fact **squarefree** ($m = 1$). Conversely, **$e = 3$ is sharp even within $p \equiv 11 \pmod{336}$**: at $(p, \ell, a) = (3371, 11, 3)$, the $11$-adic Newton polygon of $f_{3371}(3 + \varepsilon)$ has single segment $(0,1) \to (3,0)$, giving an exact cubic ramification index $e = 3$ (likewise at $(13, 19, 5)$ and $(71, 11, 3)$). Furthermore, **genuine odd index divisors occur in $f_p$** at $\ell = 17$ whenever $17^2 \mid (3p \mp 2)$ (e.g., $p = 97$ at $a = 2$, $p = 3371 \equiv 11 \pmod{336}$ at $a = -2$, and $p = 155579 \equiv 11 \pmod{336}$ at $a = 2$, where $f_p$ splits into two unramified $\mathbb{Q}_{17}$-linear factors despite $m = 2$). Thus the Hensel-factorization argument in `rounds/088/Barrier.md:11` (allowing arbitrary, even essential, index divisors) is genuinely necessary and airtight.
3. **Relative coset-action group theory and $k \le b$ (`rounds/087/Projective.md:7-20`, `rounds/088/Barrier.md:19-24`).** Every group-theory arrow holds verbatim, including in non-split central extensions (verified explicitly on $\Gamma = S_5 \times C_2 \twoheadrightarrow S_5$ and non-split $\Gamma = \operatorname{SL}_2(\mathbb{F}_5) \twoheadrightarrow \operatorname{PSL}_2(\mathbb{F}_5) \cong A_5$). The compressed claim $k = [K:\mathbb{Q}] \le b$ (`rounds/088/Barrier.md:21`) follows immediately from $k r = [E:\mathbb{Q}] \mid [L:\mathbb{Q}] = p b$ and $r \ge p$.
4. **CM inverse-tuple identity, valuation denominators, and exact constant $p\log(2)/(18 b^3)$ (`rounds/088/Barrier.md:25-33`).** When $\eta < \frac{1}{8}\log(3\sqrt{3}/2)$, the relation $t_{ij} c(t_{ij}) = 1$ holds as an exact algebraic identity in the CM Galois closure $\widetilde{E}$, forcing $\theta_i^{-1} = \lambda^{-1} c(\theta_i)$ ($\lambda = \theta_1 c(\theta_1) \in (K \cap \mathbb{R})^\times$) at **all** places (finite and archimedean), so $h([\theta_i^{-1}]) = h([\theta_i]) = \eta$ without any integrality assumption on $\theta$. Each $v_w(\theta_i)$ lies in $\frac{1}{e_i}\mathbb{Z}$ with $e_i = e(\sigma_i(L)_{w_i}/\mathbb{Q}_\ell) \le 3b$ independently of further ramification in $\widetilde{L}/\sigma_i(L)$, distinct conjugates give gap $\ge \frac{1}{3b(3b-1)} > \frac{1}{9b^2}$ (while naive $1/(3b)$ fails at every $b \ge 1$, NC4), the local-degree weight sum over $u \mid \mathfrak{p}$ equals $\frac{e(\mathfrak{p}/\ell) f(\mathfrak{p}/\ell)}{k} \ge \frac{1}{k}$, and the initial alternative $\frac{1}{8}\log(3\sqrt{3}/2)$ exceeds $\frac{\log 2}{18 b^3}$ for all $b \ge 1$ by the exact integer inequality $27^9 = 7625597484987 > 67108864 = 4^9 \cdot 2^8$.

---

## Audit Matrix

| Step | Source Citation | Claim Audited | Verdict | Matching `Barrier.py` Check |
|---|---|---|---|---|
| 1.1 | `rounds/087/Barrier.md:3-5,16,18`; `formal/TowerBarrier.lean:9-32` | Chebyshev recurrence, Pell identity $C_p^2+(4-X^2)S_p^2=4$, $p$ real roots ($p-1$ in $(-2,2)$, 1 in $(2,4)$) | `passed` | Suite 1, Suite 2 |
| 1.2 | `rounds/087/Barrier.md:18` | Irreducibility of $f_p = C_p - 3S_p$ for all primes $p \ge 5$ via Kronecker | `passed` | Suite 1, Suite 2 |
| 1.3 | `rounds/087/Barrier.md:20` | Mod-3 squarefreeness, linear factor at $0$, index prime to $3$, $F_p$ non-Galois | `passed` | Suite 2, NC1 |
| 1.4 | `rounds/087/Barrier.md:7,12,22` | Vandermonde + Hadamard bound $\operatorname{disc}(f_p) \le (4p)^p 16^{p-1}$ and $\delta_{F_p} \le \log p + \log 100$ | `passed` | Suite 2 |
| 1.5 | `rounds/087/Barrier.md:7-12,24-30`; `brox/d9cd78fc/research/independent/62-fourier-towers.md:9-23` | CM house gap $|\theta|_\square < \sqrt{2} \Rightarrow$ torsion, cyclotomic base change $B$, IR60 bounds | `passed` | (Pure proof) |
| 2.1 | `rounds/088/Barrier.md:11` | Local Hensel factorization: root mult in $\bar f$ bounds $e(\mathfrak{P}/\ell)$ even with essential index divisors | `passed` | Suite 5 |
| 2.2 | `rounds/088/Barrier.md:13-17` | Odd-$\ell$ derivative identity, $m \le 3$ (incl. $\ell \mid m$, $\ell = 3, p$, $a = \pm 2$), sharpness $e = 3$, odd index divisors | `passed` | Suite 1, Suite 4, Suite 5 |
| 2.3 | `rounds/088/Barrier.md:17` | Char-2 factorization $C_p = XS_p$, double zeros of $S_p$, sharper max mult $= 2$ and $2 \nmid [\mathcal{O}_{F_p}:\mathbb{Z}[x]]$ | `passed` | Suite 3, NC1 |
| 3.1 | `rounds/087/Projective.md:7-13`; `rounds/087/check.py:39-53` | Mod-7 values `[3,4,4,1,0,0,2]`, $f_p'(-2) \equiv 4$, squarefree $\Rightarrow \operatorname{Frob}_7$ has 2 fixed points | `passed` | Suite 6, NC2 |
| 3.2 | `rounds/087/Projective.md:17-19` | Affine exclusion $\operatorname{AGL}_1(\mathbb{F}_p)$, minimal normal $N \trianglelefteq G$ is nonabelian simple, $p \mid |N|$ | `passed` | Suite 7, NC3 |
| 3.3 | `rounds/088/Barrier.md:19-24` | First step losing $N$: coset group $A/C$ has $N$ as subquotient, nonsolvable, $r \ge p$, $k \le b$, nontorsion $t=\theta_i/\theta_j$, $h(t) \le \eta$ | `passed` | Suite 7 |
| 4.1 | `rounds/088/Barrier.md:7,27`; `brox/f9579a49/research/independent/63-small-generators.md:232-245` | CM Galois closure, IR61 §7 real estimate, $\eta < \log(3\sqrt{3}/2)/8 \Rightarrow t_{ij}c(t_{ij})=1$, $h([\theta_i^{-1}]) = \eta$ | `passed` | Suite 8, Suite 9 |
| 4.2 | `rounds/088/Barrier.md:5,29-33`; `brox/f9579a49/research/independent/63-small-generators.md:35-36,58-70` | Denominators $\le 3b$, spread $\ge 1/(9b^2)$, weight $\ge 1/k$, $2\eta \ge \log(2)/(9b^2k) \ge \log(2)/(9b^3)$, $r\eta \ge p\log(2)/(18b^3)$ | `passed` | Suite 8, Suite 9, Suite 10, NC4, NC5 |

---

## 1. Complete Audit of `rounds/087/Barrier.md`

### 1.1 Chebyshev recurrence, Pell identity, and root intervals (`rounds/087/Barrier.md:3-5,16`)

Define $C_n, S_n \in \mathbb{Z}[X]$ by the linear recurrence $P_{n+1} = X P_n - P_{n-1}$ with initial pairs $(C_0, C_1) = (2, X)$ and $(S_0, S_1) = (0, 1)$. By induction in $\mathbb{Z}[z, z^{-1}]$ (also formalized for $C_n$ in `formal/CMBridge.lean:14-23`), for $X = z + z^{-1}$:
$$C_n(z + z^{-1}) = z^n + z^{-n}, \qquad S_n(z + z^{-1}) = \frac{z^n - z^{-n}}{z - z^{-1}},$$
which for $z = e^{it}$ gives $C_n(2\cos t) = 2\cos(nt)$ and $S_n(2\cos t) = \sin(nt)/\sin t$. In any commutative ring $R$, induction on $n$ proves the exact Pell identity (`rounds/087/Barrier.md:18`, formalized in `formal/TowerBarrier.lean:16-26` and verified in $\mathbb{Z}[X]$ in `Barrier.py` Suite 1):
$$C_n(X)^2 + (4 - X^2) S_n(X)^2 = 4.$$

For every prime $p \ge 5$, $C_p$ is monic of degree $p$ (odd polynomial) and $S_p$ is monic of degree $p-1$ (even polynomial), so $f_p = C_p - 3 S_p \in \mathbb{Z}[X]$ is monic of degree $p$.

**Root counting (`rounds/087/Barrier.md:16`).**
- The $p-1$ roots of $S_p$ are $x_j = 2\cos(j\pi/p)$ ($j = 1, \dots, p-1$), ordered strictly inside $(-2, 2)$ as $-2 < x_{p-1} < x_{p-2} < \dots < x_1 < 2$.
- At each $x_j$, $f_p(x_j) = C_p(x_j) = 2\cos(j\pi) = 2(-1)^j$.
- At $X = -2$ ($t = \pi$): $C_p(-2) = -2$ and $S_p(-2) = p$ (since $p$ is odd), so $f_p(-2) = -2 - 3p < 0$. Since $p - 1$ is even, $f_p(x_{p-1}) = +2 > 0$, forcing a root in $(-2, x_{p-1})$.
- Across the $p-2$ consecutive intervals $(x_j, x_{j-1})$ ($j = p-1, \dots, 2$), the signs alternate $\pm 2$, forcing $p-2$ roots in $(x_{p-1}, x_1)$. Together with $(-2, x_{p-1})$, this accounts for $p-1$ distinct real roots strictly inside $(-2, 2)$.
- At $X = 2$ ($t = 0$): $C_p(2) = 2$ and $S_p(2) = p$, so $f_p(2) = 2 - 3p < 0$.
- At $X = 4$: write $4 = z + z^{-1}$ with $z = 2 + \sqrt{3} > 1$. Then $S_p(4) = (z^p - z^{-p})/(z - z^{-1}) > 0$ and
  $$\frac{C_p(4)}{S_p(4)} = (z - z^{-1})\frac{z^p + z^{-p}}{z^p - z^{-p}} > z - z^{-1} = 2\sqrt{3} = \sqrt{12} > 3,$$
  hence $f_p(4) > 0$. This forces a $p$-th real root in $(2, 4)$.
- Since $\deg f_p = p$, all $p$ roots are real and distinct: $p-1$ lie in $(-2, 2)$ and a **unique** outlying root lies in $(2, 4)$. Every claim in `rounds/087/Barrier.md:16` is exact.

### 1.2 Irreducibility (`rounds/087/Barrier.md:18`)

Suppose $f_p = g h$ with $g, h \in \mathbb{Z}[X]$ monic of positive degrees (by Gauss's lemma). Since $f_p$ has a unique root outside $(-2, 2)$, one factor — say $g$ — has all its roots in $(-2, 2)$. Let $x$ be a root of $g$. Because $g \in \mathbb{Z}[X]$ is monic, $x$ is an algebraic integer whose every $\mathbb{Q}$-conjugate $\sigma(x)$ lies in $(-2, 2)$. Let $z$ satisfy $z^2 - xz + 1 = 0$ (so $x = z + z^{-1}$). Then $z$ is a nonzero algebraic integer, and for every embedding $\sigma: \mathbb{Q}(z) \hookrightarrow \mathbb{C}$, the quadratic $T^2 - \sigma(x) T + 1$ has negative discriminant $\sigma(x)^2 - 4 < 0$, so its roots are complex conjugates of product $1$, giving $|\sigma(z)| = 1$. By Kronecker's theorem (finiteness of monic integer polynomials of degree $\le [\mathbb{Q}(z):\mathbb{Q}]$ with all roots on the unit circle applied to the powers $z^n$), $z$ is a root of unity.

Consequently $C_p(x) = z^p + z^{-p}$ satisfies $|\sigma(C_p(x))| \le 2$ at every embedding $\sigma$. Since $f_p(x) = 0$ and $S_p \in \mathbb{Z}[X]$, the element $S_p(x) = C_p(x)/3$ is an algebraic integer with $|\sigma(S_p(x))| \le 2/3 < 1$ for every embedding $\sigma$. Taking the norm to $\mathbb{Q}$ gives $|N_{\mathbb{Q}(x)/\mathbb{Q}}(S_p(x))| \le (2/3)^{[\mathbb{Q}(x):\mathbb{Q}]} < 1$; being an integer, the norm vanishes, so $S_p(x) = 0$ and hence $C_p(x) = 3 S_p(x) = 0$. This contradicts $C_p(x)^2 + (4 - x^2) S_p(x)^2 = 4 \ne 0$ (`formal/TowerBarrier.lean:28-32`). Thus $f_p$ is irreducible over $\mathbb{Q}$, and $F_p = \mathbb{Q}[X]/(f_p)$ is a totally real number field of degree $p$. **Airtight.**

### 1.3 Non-Galois proof via mod 3 (`rounds/087/Barrier.md:20`)

In $\mathbb{F}_3[X]$, $f_p \equiv C_p \pmod 3$. Differentiating $C_p(2\cos t) = 2\cos(pt)$ yields the $\mathbb{Z}[X]$ identity $C_p'(X) = p S_p(X)$ (verified in `Barrier.py` Suite 1). Since $p \ge 5$ is prime, $3 \nmid p$, so $C_p'$ and $S_p$ have the same roots in $\overline{\mathbb{F}}_3$. By the Pell identity $C_p^2 + (4 - X^2) S_p^2 = 4 \equiv 1 \pmod 3$, $\gcd(C_p, S_p) = 1$ in $\mathbb{F}_3[X]$, hence $\gcd(f_p, f_p') = 1$ in $\mathbb{F}_3[X]$ ($f_p \bmod 3$ is squarefree). Therefore $3 \nmid \operatorname{disc}(f_p)$. Because $\operatorname{disc}(f_p) = [\mathcal{O}_{F_p} : \mathbb{Z}[x]]^2 \operatorname{disc}(F_p)$, both $3 \nmid \operatorname{disc}(F_p)$ ($3$ is unramified in $F_p$) and $3 \nmid [\mathcal{O}_{F_p} : \mathbb{Z}[x]]$ (index prime to $3$). Dedekind–Kummer therefore applies at $3$. Since $p$ is odd, $C_p(0) = 0$, so $X \mid f_p(X) \pmod 3$, giving a degree-$1$ prime ideal above $3$. If $F_p/\mathbb{Q}$ were Galois, all primes above $3$ would have the same residue degree $1$, forcing $f_p \bmod 3$ to split into $p$ distinct linear factors over $\mathbb{F}_3$; impossible since $p \ge 5 > |\mathbb{F}_3| = 3$. Hence $F_p/\mathbb{Q}$ is non-Galois. (At excluded $p = 3$, $f_3 = X^3 - 3X^2 - 3X + 3 \equiv X^3 \pmod 3$ and $\operatorname{disc}(f_3) = 756 \equiv 0 \pmod 3$; verified as NC1 in `Barrier.py`.) **Airtight.**

### 1.4 Discriminant bound (`rounds/087/Barrier.md:7,12,22`)

Let $x_1, \dots, x_{p-1} \in (-2, 2)$ and $x_p \in (2, 4)$ be the roots of $f_p$, and form the $p \times p$ matrix $M$ whose $i$-th row is $(1, C_1(x_i), C_2(x_i), \dots, C_{p-1}(x_i))$. Note the deliberate use of $1$ rather than $C_0 = 2$ in the $0$-th column (`rounds/087/Barrier.md:22`): since $1, C_1, \dots, C_{p-1}$ are all monic of degrees $0, 1, \dots, p-1$, the change-of-basis matrix from the power basis $(1, X, \dots, X^{p-1})$ is unitriangular of determinant $1$, so $(\det M)^2 = \prod_{i < j} (x_i - x_j)^2 = \operatorname{disc}(f_p)$.

- For each interior root $x_i = 2\cos t_i \in (-2, 2)$: $1^2 + \sum_{j=1}^{p-1} (2\cos(j t_i))^2 \le 1 + 4(p-1) < 4p$, so the Euclidean row norm satisfies $\|M_i\|_2 < 2\sqrt{p}$.
- For the exterior root $x_p = z + z^{-1} \in (2, 4)$ with $1 < z < 2 + \sqrt{3} < 4$: for every $1 \le j \le p-1$, $C_j(x_p) = z^j + z^{-j} < 4^j + 1 \le 2 \cdot 4^{p-1}$, and $1 < 2 \cdot 4^{p-1}$, so $\|M_p\|_2^2 < p(2 \cdot 4^{p-1})^2 = 4p \cdot 16^{p-1}$, giving $\|M_p\|_2 < 2\sqrt{p} \cdot 4^{p-1}$.
- By Hadamard's inequality,
  $$\operatorname{disc}(f_p) = (\det M)^2 \le \prod_{i=1}^p \|M_i\|_2^2 \le (4p)^p 16^{p-1}.$$
- Since $\operatorname{disc}(F_p) \mid \operatorname{disc}(f_p)$ and both are positive (as $F_p$ is totally real),
  $$\delta_{F_p} = \frac{1}{p}\log|\operatorname{disc}(F_p)| \le \frac{1}{p}\log\operatorname{disc}(f_p) \le \log(4p) + \frac{p-1}{p}\log(16) < \log(64p) < \log p + \log 100.$$

*Minor notation remark (`rounds/087/Barrier.md:12`):* In the sentence "no fixed power of $1 + \delta + \log p$ bounds this cost in that class", $\delta$ denotes $\delta_{F_p}$ (the point field's normalized log discriminant from `rounds/087/Barrier.md:7`), not $\delta_L$ of the arbitrary auxiliary field $L$. **Airtight** (verified for all 20 primes $5 \le p \le 79$ in `Barrier.py` Suite 2).

### 1.5 CM house gap, cyclotomic base change, and IR60 cost bounds (`rounds/087/Barrier.md:7-12,24-30`)

**Expanded Lemma 1.5.1 (CM Galois closure and subfield stability).** *Let $M_0$ be a CM field (totally imaginary quadratic extension of a totally real field $M_0^+$), and let $\widetilde{M_0} \subset \mathbb{C}$ be its Galois closure over $\mathbb{Q}$. Then $\widetilde{M_0}$ is CM, complex conjugation $\iota: \mathbb{C} \to \mathbb{C}$ restricts to a central involution $c \in Z(\operatorname{Gal}(\widetilde{M_0}/\mathbb{Q}))$ commuting with every embedding $\sigma: \widetilde{M_0} \hookrightarrow \mathbb{C}$, and every subfield $E \subseteq \widetilde{M_0}$ is either totally real or CM. Moreover, a finite compositum of totally real or CM fields is totally real or CM.*

*Proof.* Write $M_0 = M_0^+(\sqrt{-\alpha})$ with $\alpha \in M_0^+$ totally positive. Every conjugate $\sigma(M_0) = \sigma(M_0^+)(\sqrt{-\sigma(\alpha)})$ is stable under $\iota$ (since $\sigma(M_0^+) \subset \mathbb{R}$ and $\sigma(\alpha) > 0$), so $\iota(\widetilde{M_0}) = \widetilde{M_0}$. For every $g \in \operatorname{Gal}(\widetilde{M_0}/\mathbb{Q})$, $g$ maps $\sigma(M_0^+)$ into $\mathbb{R}$ (where $\iota = \mathrm{id}$) and maps $y = \sqrt{-\sigma(\alpha)}$ to a square root of $-g(\sigma(\alpha)) < 0$, which is purely imaginary, so $\iota(g(y)) = -g(y) = g(-y) = g(\iota(y))$. Since these elements generate $\widetilde{M_0}$, $c := \iota|_{\widetilde{M_0}} \in Z(\operatorname{Gal}(\widetilde{M_0}/\mathbb{Q}))$. Hence for any subgroup $H = \operatorname{Gal}(\widetilde{M_0}/E)$, $c H c^{-1} = H$, so $c(E) = E$; either $c|_E = \mathrm{id}$ ($E$ totally real) or $c|_E$ has order $2$ ($E$ totally imaginary quadratic over $E^{\langle c \rangle} = E \cap \mathbb{R}$, hence CM). The same generator check shows that any finite compositum of totally real/CM fields in $\mathbb{C}$ is stable under $\iota$ with $\iota$ commuting with all embeddings, hence totally real or CM. $\square$

*Clarification on `rounds/087/Barrier.md:12`:* Consequently, the relaxed hypothesis "every generator $\theta_i$ individually belongs to a totally real or CM field" implies that $L = \mathbb{Q}(\theta_1, \dots, \theta_l)$ is itself totally real or CM (so the two hypotheses in `rounds/087/Barrier.md:7` and `12` are in fact equivalent).

**House gap (`rounds/087/Barrier.md:26`).** Let $\theta \in \mathcal{O}_L \setminus \{0\}$ where $L$ is totally real or CM. By Lemma 1.5.1, $c(\theta) \in \mathcal{O}_L$, so $\theta c(\theta) - 1 \in \mathcal{O}_L$. For every embedding $\sigma: L \hookrightarrow \mathbb{C}$, $\sigma(\theta c(\theta) - 1) = |\sigma(\theta)|^2 - 1$. If $|\theta|_\square < \sqrt{2}$, then $0 < |\sigma(\theta)|^2 < 2$ at every embedding, so $|\sigma(\theta c(\theta) - 1)| < 1$ (`formal/TowerBarrier.lean:34-36`). Taking the norm forces $N_{L/\mathbb{Q}}(\theta c(\theta) - 1) = 0$, hence $|\sigma(\theta)| = 1$ for all $\sigma$, and Kronecker's theorem forces $\theta$ to be a root of unity. Contrapositively, every non-root-of-unity $\theta \in \mathcal{O}_L \setminus \{0\}$ satisfies $h_\square(\theta) = \log\max(1, |\theta|_\square) \ge \frac{1}{2}\log 2$.

**Cyclotomic base change and IR60 bounds (`rounds/087/Barrier.md:7-10,28`; `brox/d9cd78fc/research/independent/62-fourier-towers.md:12-22`).** Let $\mathbb{Q} = K_0 \subsetneq \dots \subsetneq K_l = L$ ($K_i = K_{i-1}(\theta_i)$, $\theta_i \in \mathcal{O}_{K_i}$, $r_i = [K_i : K_{i-1}]$) be any IR60 §1 tower with $L \supseteq F_p$ totally real or CM. Note $\theta_i \ne 0$ (as $K_i \supsetneq K_{i-1}$) and $l \ge 1$ (as $[L:\mathbb{Q}] \ge p > 1$). Let $B$ be the finite cyclotomic (hence abelian Galois) field generated by all root-of-unity generators among $\theta_1, \dots, \theta_l$ (with $B = \mathbb{Q}$ if none). Since $F_p/\mathbb{Q}$ is non-Galois of prime degree $p$ and every subfield of $B$ is Galois over $\mathbb{Q}$, $F_p \cap B = \mathbb{Q}$. By natural irrationalities, $[B F_p : B] = p$, so $p \mid [B L : B] = \prod_{i=1}^l [B K_i : B K_{i-1}]$. Because $p$ is prime, some step $i$ satisfies $p \mid [B K_i : B K_{i-1}]$. Then:
- $[B K_i : B K_{i-1}] \ge p > 1$, so $\theta_i \notin B$, meaning $\theta_i$ is **not** a root of unity;
- $r_i = [K_{i-1}(\theta_i) : K_{i-1}] \ge [(B K_{i-1})(\theta_i) : B K_{i-1}] = [B K_i : B K_{i-1}] \ge p$;
- $h_\square(\theta_i) \ge \frac{1}{2}\log 2$, so $\max_j r_j h_\square(\theta_j) \ge (p/2)\log 2$.

Inserting this into the IR60 §1 cost formula (`brox/d9cd78fc/research/independent/62-fourier-towers.md:17-22`), we have $R = \max(\{2\} \cup \{r_j\}) \ge p \ge 5$, $l \ge 1$, so $U = 1 + l + \log R \ge 2 + \log p$, while $\delta_L \ge 0$ (as $|\operatorname{disc} L| \ge 1$) and $1 + \log(2[L:\mathbb{Q}]) > 0$, giving $Z > \max_j r_j h_\square(\theta_j) \ge (p/2)\log 2$ and hence
$$\mathcal{C} = Z U^2 > \frac{p}{2}\log 2 \cdot (2 + \log p)^2.$$
Every step of `rounds/087/Barrier.md` is **complete and airtight**.

---

## 2. Complete Audit of `rounds/088/Barrier.md` §1: Bounded Ramification, Characteristic 2, and Index Divisors

### 2.1 Local Hensel factorization allows arbitrary index divisors (`rounds/088/Barrier.md:11`)

**Lemma 2.1.1.** *Let $F = \mathbb{Q}(\alpha)$ where $\alpha$ is a root of a monic irreducible $f \in \mathbb{Z}[X]$, and let $\ell$ be any prime (possibly an index divisor or essential index divisor of $\mathbb{Z}[\alpha] \subseteq \mathcal{O}_F$). For every prime $\mathfrak{P} \mid \ell$ of $\mathcal{O}_F$, the ramification index $e(\mathfrak{P}/\ell)$ is at most the maximum root multiplicity of $\bar f = f \bmod \ell$ in $\overline{\mathbb{F}}_\ell$.*

*Proof.* Since $f$ is separable over $\mathbb{Q}$, $F \otimes_{\mathbb{Q}} \mathbb{Q}_\ell \cong \mathbb{Q}_\ell[X]/(f)$ decomposes into $\prod_{j=1}^s F_{\mathfrak{P}_j} \cong \prod_{j=1}^s \mathbb{Q}_\ell[X]/(g_j)$ where $f = \prod_{j=1}^s g_j$ is the monic irreducible factorization of $f$ in $\mathbb{Q}_\ell[X]$. Because $f \in \mathbb{Z}_\ell[X]$ is monic, every root of each $g_j$ is integral over $\mathbb{Z}_\ell$, so $g_j \in \mathbb{Z}_\ell[X]$. By Hensel's lemma, $\bar g_j := g_j \bmod \ell \in \mathbb{F}_\ell[X]$ cannot factor into two coprime nonconstant polynomials (otherwise $g_j$ would split over $\mathbb{Z}_\ell$); hence $\bar g_j = h_j^{m_j}$ for a single monic irreducible $h_j \in \mathbb{F}_\ell[X]$ and $m_j \ge 1$.

In the completion $F_{\mathfrak{P}_j} = \mathbb{Q}_\ell(\alpha_j)$ (with $\alpha_j \in \mathcal{O}_{F_{\mathfrak{P}_j}}$), reducing $g_j(\alpha_j) = 0$ modulo $\mathfrak{P}_j$ gives $h_j(\bar\alpha_j)^{m_j} = 0$ in the residue field $k(\mathfrak{P}_j)$, hence $h_j(\bar\alpha_j) = 0$. Since $h_j$ is irreducible over $\mathbb{F}_\ell$, $\mathbb{F}_\ell(\bar\alpha_j) \subseteq k(\mathfrak{P}_j)$ has degree $\deg(h_j)$, so $\deg(h_j) \mid [k(\mathfrak{P}_j) : \mathbb{F}_\ell] = f(\mathfrak{P}_j/\ell)$. Comparing degrees yields
$$e(\mathfrak{P}_j/\ell) \cdot f(\mathfrak{P}_j/\ell) = [F_{\mathfrak{P}_j} : \mathbb{Q}_\ell] = \deg(g_j) = m_j \deg(h_j) \implies m_j = e(\mathfrak{P}_j/\ell) \cdot \frac{f(\mathfrak{P}_j/\ell)}{\deg(h_j)} \ge e(\mathfrak{P}_j/\ell).$$
Since $\mathbb{F}_\ell$ is perfect, $h_j$ is separable, and $\bar f = \prod_{j=1}^s h_j^{m_j}$, so every root of $h_j$ in $\overline{\mathbb{F}}_\ell$ has multiplicity $\sum_{i: h_i = h_j} m_i \ge m_j \ge e(\mathfrak{P}_j/\ell)$ in $\bar f$. $\square$

*Essential index divisor check (`Barrier.py` Suite 5).* For Dedekind's cubic $f_D(X) = X^3 - X^2 - 2X - 8$ at $\ell = 2$, $f_D$ has three distinct roots in $\mathbb{Z}_2$ certified by Hensel's lemma ($x \in \{20, 22, 23\} \bmod 32$, distinct mod $4$ with $v_2(f_D(x)) \in \{7, 7, 6\} > 2 v_2(f_D'(x)) \in \{2, 2, 0\}$), so $2$ splits completely ($e = 1, f = 1$ for all three primes, hence $2$ is an essential index divisor), while $\bar f_D = X^2(X+1)$ has multiplicities $2$ and $1$, both $\ge e = 1$.

### 2.2 Odd primes $\ell$, positive-characteristic derivatives, sharpness ($e = 3$), and genuine odd index divisors (`rounds/088/Barrier.md:13-17`)

Differentiating $C_p(2\cos t) = 2\cos(pt)$ and $S_p(2\cos t) = \sin(pt)/\sin t$ gives the $\mathbb{Z}[X]$ identities $C_p' = p S_p$ and $(4 - X^2) S_p' = X S_p - p C_p$ (`rounds/087/Projective.md:13`, verified in `Barrier.py` Suite 1). Substituting $C_p = f_p + 3 S_p$ into $(4 - X^2) f_p' = (4 - X^2) C_p' - 3(4 - X^2) S_p'$ yields the exact $\mathbb{Z}[X]$ identity (`rounds/088/Barrier.md:15`, verified in `Barrier.py` Suite 1):
$$(4 - X^2) f_p'(X) = Q_p(X) S_p(X) + 3p f_p(X), \qquad Q_p(X) := p(13 - X^2) - 3X.$$

Let $\ell$ be any **odd** prime and $a \in \overline{\mathbb{F}}_\ell$ a root of $f_p \bmod \ell$ of multiplicity $m \ge 1$.
1. **Non-vanishing of $S_p(a)$:** Since $f_p(a) = 0$, $C_p(a) = 3 S_p(a)$. If $S_p(a) = 0$, then $C_p(a) = 0$, contradicting $C_p(a)^2 + (4 - a^2) S_p(a)^2 = 4 \ne 0$ in $\overline{\mathbb{F}}_\ell$ (as $\ell$ is odd).
2. **Order-of-vanishing bound (including $\ell \mid m$ and $a = \pm 2$):** Write $f_p(X) = (X - a)^m h(X)$ in $\overline{\mathbb{F}}_\ell[X]$ with $h(a) \ne 0$. Then $f_p'(X) = m (X - a)^{m-1} h(X) + (X - a)^m h'(X)$ is divisible by $(X - a)^{m-1}$ **in every characteristic** (if $\ell \mid m$, then $(X - a)^m \mid f_p'$, which is even stronger!). Since $(X - a)^m \mid 3p f_p(X)$ as well, $(X - a)^{m-1}$ divides $(4 - X^2) f_p'(X) - 3p f_p(X) = Q_p(X) S_p(X)$. Because $S_p(a) \ne 0$, $(X - a)^{m-1} \mid Q_p(X)$ in $\overline{\mathbb{F}}_\ell[X]$. (At $a = \pm 2$, the factor $4 - X^2$ supplies an extra factor $(X - a)$, giving $(X - a)^m \mid Q_p(X)$ and hence $m \le 2$.)
3. **Non-vanishing of $Q_p(X)$:** The coefficients of $Q_p(X) = -p X^2 - 3X + 13p$ are $(-p, -3, 13p)$. Since $p \ge 5$ is prime ($p \ne 3$), no odd prime $\ell$ divides both $p$ and $3$, so $Q_p \not\equiv 0 \pmod \ell$ and $\deg(Q_p \bmod \ell) \le 2$. Hence $m - 1 \le \deg(Q_p \bmod \ell) \le 2$, i.e. **$m \le 3$**.

**Sharper facts and explicit witnesses proved in this audit (`Barrier.py` Suites 4–5):**
- **$\ell = p$ is always unramified ($m = 1$):** At $\ell = p$ ($p \ge 5$), $Q_p(X) \equiv -3X \pmod p$. Any repeated root $a$ must satisfy $(X - a) \mid (-3X)$, forcing $a = 0$; but $f_p(0) = -3(-1)^{(p-1)/2} = \pm 3 \not\equiv 0 \pmod p$. Thus $f_p \bmod p$ is squarefree for every prime $p \ge 5$.
- **Sharpness of $e \le 3$ inside $p \equiv 11 \pmod{336}$:** For odd $\ell \nmid p$, $Q_p$ has a double root iff $\ell \mid \operatorname{disc}(Q_p) = 9 + 52 p^2$, at $a = -3/(2p) \bmod \ell$. Exact $2 \times 2$ matrix-jet computation mod $\ell^2$ (`Barrier.py` Suite 4) exhibits triple roots with single-segment Newton polygon $(0,1) \to (3,0)$ (hence irreducible local cubic factor with **exact ramification index $e = 3$**) at $(p, \ell, a) = (13, 19, 5)$, $(71, 11, 3)$, and within $p \equiv 11 \pmod{336}$ at **$(p, \ell, a) = (3371, 11, 3)$**, where
  $$f_{3371}(3 + \varepsilon) \equiv 33 + 110\varepsilon + 22\varepsilon^2 + 70\varepsilon^3 \pmod{11^2, \varepsilon^4} \qquad (v_{11} = (1, 1, 1, 0)).$$
  Thus `rounds/088/Barrier.md:11`'s bound $e \le 3$ cannot be tightened to $e \le 2$.
- **Genuine odd index divisors occur in $f_p$:** At $X = \pm 2$, $f_p(\pm 2) = \pm 2 - 3p$ and $f_p'(\pm 2) = p^2 \mp \frac{p(p^2 - 1)}{2}$. When $3p \mp 2 \equiv 0 \pmod \ell$, substituting $p \equiv \pm 2/3$ yields $f_p'(\pm 2) \equiv \mp \frac{p}{2}\cdot\frac{-17}{9} \pmod \ell$, which vanishes iff $\ell = 17$. Whenever $17^2 \mid (3p \mp 2)$, Dedekind's index criterion yields $17 \mid [\mathcal{O}_{F_p} : \mathbb{Z}[x]]$. Explicit witnesses (`Barrier.py` Suite 5): $p = 97$ ($3\cdot 97 - 2 = 17^2$, $a = 2$), $p = 3371 \equiv 11 \pmod{336}$ ($3\cdot 3371 + 2 = 35 \cdot 17^2$, $a = -2 \equiv 15$, where $f_{3371}(15 + \varepsilon) \equiv 0 + 3298\varepsilon + 1281\varepsilon^2 \pmod{17^3, \varepsilon^3}$ has local discriminant $4335 = 15 \cdot 17^2$ with $15 \equiv 7^2 \pmod{17}$, so $f_{3371}$ splits into two unramified $\mathbb{Q}_{17}$-roots despite $m = 2$), and $p = 155579 \equiv 11 \pmod{336}$ ($17^3 \mid 3p - 2$, $a = 2$). This confirms that `rounds/088/Barrier.md:11`'s index-divisor-tolerant Hensel proof is genuinely required.

### 2.3 Characteristic 2: verification and exact $2$-adic structure (`rounds/088/Barrier.md:17`)

In $\mathbb{F}_2[X]$, $C_0 = 2 \equiv 0 = X S_0$ and $C_1 = X = X S_1$, and both $C_n$ and $X S_n$ satisfy $P_{n+1} = X P_n + P_{n-1}$, so $C_p = X S_p$ and $f_p = C_p - 3 S_p \equiv (X + 1) S_p \pmod 2$. Substituting $X(z) = z + z^{-1}$ in $\mathbb{F}_2[z, z^{-1}]$ gives
$$S_p(z + z^{-1}) = \frac{z^p - z^{-p}}{z - z^{-1}} = \frac{z^{-p}(z^p - 1)^2}{z^{-1}(z - 1)^2} = z^{-(p-1)}\left(\frac{z^p + 1}{z + 1}\right)^2.$$
For every nonidentity $p$-th root of unity $\zeta \in \overline{\mathbb{F}}_2^\times$ ($\zeta^p = 1, \zeta \ne 1$):
- since $p$ is odd, $\zeta$ is a simple root of $z^p + 1$ (derivative $p \zeta^{p-1} = \zeta^{p-1} \ne 0$), hence a **double** root of $(z^p + 1)^2$, while the denominator $(z + 1)^2$ is nonzero at $\zeta$;
- since $\zeta^2 = 1 \iff (\zeta + 1)^2 = 0 \iff \zeta = 1$ in char $2$, we have $\zeta \ne \zeta^{-1}$; hence $X(z) - (\zeta + \zeta^{-1}) = z^{-1}(z - \zeta)(z - \zeta^{-1})$ has exact order $1$ at $z = \zeta$ (equivalently $X'(\zeta) = 1 + \zeta^{-2} = (1 + \zeta^{-1})^2 \ne 0$);
- therefore $x_0 = \zeta + \zeta^{-1}$ is a root of $S_p(X)$ of exact multiplicity $2$, and the $(p-1)/2$ distinct inverse pairs $\{\zeta, \zeta^{-1}\}$ give $(p-1)/2$ distinct roots of $S_p$, accounting for $2 \cdot \frac{p-1}{2} = p - 1 = \deg S_p$.

Multiplying by $X + 1$ gives root multiplicity $\le 3$ (`rounds/088/Barrier.md:17`), which is **valid**.

**Sharper Theorem 2.3.1 (Exact char-2 multiplicity $= 2$ and $2 \nmid [\mathcal{O}_{F_p} : \mathbb{Z}[x]]$).** *For every prime $p \ge 5$:*
1. *$S_p(X) \equiv U_p(X)^2 \pmod 2$ where $U_p(X) = 1 + \sum_{k=1}^{(p-1)/2} C_k(X) \in \mathbb{F}_2[X]$ is separable and $U_p(1) = 1 \ne 0$. Hence $f_p(X) \equiv (X + 1) U_p(X)^2 \pmod 2$ has exact maximum root multiplicity **$2$** (multiplicity $3$ occurs only at excluded $p = 3$).*
2. *In $\mathbb{Z}[X]$, let $A_p(X) = \Phi_p^+(X) = \prod_{k=1}^{(p-1)/2}(X - (\zeta_p^k + \zeta_p^{-k}))$ and $B_p(X) = (-1)^{(p-1)/2} A_p(-X)$. Then $C_p(X) - 2 = (X - 2) A_p(X)^2$, $S_p(X) = A_p(X) B_p(X)$, and*
   $$f_p(X) = (X - 2) A_p(X)^2 - 3 A_p(X) B_p(X) + 2 = (X - 5) A_p(X)^2 + 2\big(1 - 3 A_p(X) D_p(X)\big)$$
   *where $B_p = A_p + 2 D_p$ ($D_p \in \mathbb{Z}[X]$). In particular, writing $f_p = (X + 1) \widetilde{U}_p^2 + 2 R$ for any monic lift $\widetilde{U}_p \in \mathbb{Z}[X]$ of $U_p = A_p \bmod 2$ yields $R \equiv 1 \pmod{U_p}$ in $\mathbb{F}_2[X]$, so $\gcd(U_p, R) = 1$ in $\mathbb{F}_2[X]$. By Dedekind's index criterion, **$2 \nmid [\mathcal{O}_{F_p} : \mathbb{Z}[x]]$**, and $2\mathcal{O}_{F_p} = \mathfrak{P}_0 \prod_j \mathfrak{P}_j^2$ ($e(\mathfrak{P}_0/2) = 1$, $e(\mathfrak{P}_j/2) = 2$).*

*Proof.* (1) With $m = (p-1)/2$, $z^{-m}(z^p + 1)/(z + 1) = 1 + \sum_{k=1}^m (z^k + z^{-k}) = U_p(z + z^{-1})$, so $S_p \equiv U_p^2 \pmod 2$ with $U_p$ separable of degree $m$. At $X = 1$, $z + z^{-1} = 1 \iff z^2 + z + 1 = 0$ (primitive cube roots of unity); since $3 \nmid p$, $z^p \ne 1$, so $U_p(1) \ne 0$, i.e. $U_p(1) = 1 \in \mathbb{F}_2$. (2) Comparing roots and leading coefficients in $\mathbb{Z}[X]$: the roots of $C_p(X) - 2$ are $2\cos(2k\pi/p)$ (simple at $k=0$, double for $1 \le k \le m$), giving $C_p(X) - 2 = (X - 2) A_p(X)^2$; the roots of $S_p(X)$ split into even $j = 2k$ (roots of $A_p$) and odd $j = p - 2k$ (roots of $B_p$), giving $S_p = A_p B_p$. Since $A_p(-X) \equiv A_p(X) \pmod 2$, $B_p = A_p + 2 D_p$ for some $D_p \in \mathbb{Z}[X]$, yielding $f_p = (X - 5) A_p^2 + 2(1 - 3 A_p D_p)$. For any lift $\widetilde{U}_p = A_p + 2 E_p$, $\widetilde{U}_p^2 = A_p^2 + 4 A_p E_p + 4 E_p^2$, so $(f_p - (X+1)\widetilde{U}_p^2)/2 = -3 A_p^2 - 3 A_p D_p + 1 - 2(X+1)(A_p E_p + E_p^2) \equiv 1 \pmod{A_p, 2}$. Dedekind's index criterion gives $2 \nmid [\mathcal{O}_{F_p} : \mathbb{Z}[x]]$, and Dedekind–Kummer gives $2\mathcal{O}_{F_p} = \mathfrak{P}_0 \prod_j \mathfrak{P}_j^2$. $\square$

Verified across all 23 primes $5 \le p \le 89$ plus $p = 347$ in `Barrier.py` Suite 3.

---

## 3. Complete Audit of `rounds/088/Barrier.md` §2 and `rounds/087/Projective.md`: Frobenius and Relative Group Quotients

### 3.1 Mod-7 Frobenius with two fixed points (`rounds/087/Projective.md:7-13`)

Assume $p \equiv 11 \pmod{336}$ (so $p \equiv 11 \pmod{48}$ and $p \equiv 4 \pmod 7$, with $p \ge 11$).
- For $x \in \mathbb{F}_7 \setminus \{\pm 2\} = \{0, 1, 3, 4, 6\}$, writing $x = z + z^{-1}$ gives $z \in \mathbb{F}_{49}^\times$ of order dividing $48$; since $p \equiv 11 \pmod{48}$, $f_p(x) \equiv f_{11}(x) \pmod 7$.
- At $x = 2$: $f_p(2) = 2 - 3p \equiv 2 - 12 \equiv 4 \pmod 7$. At $x = 5 \equiv -2$: $f_p(-2) = -2 - 3p \equiv -14 \equiv 0 \pmod 7$.
- Direct evaluation gives $(f_p(0), \dots, f_p(6)) \equiv (3, 4, 4, 1, 0, 0, 2) \pmod 7$, so $f_p \bmod 7$ has exactly two roots in $\mathbb{F}_7$: $x = 4$ and $x = 5$.
- Squarefreeness mod $7$: at any root $a \in \overline{\mathbb{F}}_7 \setminus \{\pm 2\}$ with $f_p'(a) = 0$, the identity $(4 - a^2) f_p'(a) = Q_p(a) S_p(a)$ (with $S_p(a) \ne 0$) forces $Q_p(a) = 0$. Since $p \equiv 4 \pmod 7$, $Q_p(X) \equiv 4(6 - X^2) - 3X \equiv 3(X - 3)(X - 5) \pmod 7$, whose only roots are $3$ (not a root of $f_p$) and $5 \equiv -2$. At $a = 2$, $f_p(2) \equiv 4 \ne 0$. At $a = -2 \equiv 5$, differentiating the Chebyshev recurrence at endpoints gives $C_p'(-2) = p^2$ and $S_p'(-2) = -p(p^2 - 1)/6$, so $f_p'(-2) = p^2 + p(p^2 - 1)/2 \equiv 2 + 2 = 4 \not\equiv 0 \pmod 7$.
- Thus $f_p \bmod 7$ is squarefree, $7 \nmid \operatorname{disc}(f_p)$, $7$ is unramified in the splitting field $M$ of $f_p$, and $\operatorname{Frob}_7 \in G = \operatorname{Gal}(M/\mathbb{Q})$ fixes exactly two of the $p$ roots of $f_p$. Since $p \ge 11 > 2$, $\operatorname{Frob}_7 \ne 1$. (Verified in `Barrier.py` Suite 6; wrong period $p = 59 = 11 + 48$ rejected as NC2.) **Airtight.**

### 3.2 Simplicity and nonabelianness of minimal normal subgroup $N \trianglelefteq G$ (`rounds/087/Projective.md:17-19`)

Let $G = \operatorname{Gal}(M/\mathbb{Q})$ act faithfully and transitively on the $p$ roots $\Omega$ of $f_p$, and let $N \trianglelefteq G$ be a minimal nontrivial normal subgroup.
1. Every nontrivial normal subgroup of a transitive prime-degree group is transitive (its orbits form blocks of equal size dividing $p$, and size $1$ violates faithfulness). Thus $N$ is transitive and $p \mid |N|$.
2. $N$ is **nonabelian**: if $N$ were abelian, a point stabilizer $N_\alpha$ would fix every point (by transitivity and commutativity), so $|N| = p$, $N$ acts regularly as translations on $\mathbb{F}_p$, and $G \le N_{S_p}(N) = \operatorname{AGL}_1(\mathbb{F}_p)$. No nonidentity affine map $x \mapsto cx + d$ fixes two distinct points ($(c-1)(x_1 - x_2) = 0 \implies c = 1 \implies d = 0$), contradicting $\operatorname{Frob}_7 \in G$ (verified exhaustively for $p \in \{5, 7, 11\}$ in `Barrier.py` Suite 7 and NC3).
3. $N$ is **simple**: choose a minimal nontrivial normal subgroup $M_0 \trianglelefteq N$. Since $N$ is transitive of prime degree $p$, $M_0$ is transitive. If $M_0$ were not normal in $G$, some $G$-conjugate $M_0^g \ne M_0$ would also be a minimal normal subgroup of $N$, forcing $M_0 \cap M_0^g = 1$ and hence $[M_0, M_0^g] \le M_0 \cap M_0^g = 1$. Any subgroup of $S_p$ centralizing a transitive subgroup acts freely; being both transitive and free, $M_0^g$ (and hence $M_0$) has order $p$, so $M_0$ is abelian regular and $C_{S_p}(M_0) = M_0$, contradicting $M_0^g \le C_{S_p}(M_0)$ with $M_0^g \ne M_0$. Therefore $M_0 \trianglelefteq G$, so $M_0 = N$ by minimality of $N$, proving $N$ is nonabelian simple. **Airtight.**

### 3.3 Relative coset action, subquotient arrows, $k \le b$, and nontorsion ratio (`rounds/088/Barrier.md:19-24`)

Let $L \supseteq F_p$ with $b = [L : F_p]$ (so $[L : \mathbb{Q}] = p b$), presented by any tower $\mathbb{Q} = K_0 \subsetneq \dots \subsetneq K_m = L$. Let $\Omega$ be a finite Galois closure of $L/\mathbb{Q}$ (so $M \subseteq \Omega$), $\Gamma = \operatorname{Gal}(\Omega/\mathbb{Q})$, $\pi: \Gamma \twoheadrightarrow G = \operatorname{Gal}(M/\mathbb{Q})$ the restriction surjection, $H_j = \operatorname{Gal}(\Omega/K_j)$, and $\overline{H}_j = \pi(H_j) \le G$. Since $\overline{H}_0 = G \supseteq N$ and $\overline{H}_m \le \operatorname{Gal}(M/F_p)$ fixes a root of $f_p$ (hence cannot contain the transitive group $N$), there is a first index $i \in \{1, \dots, m\}$ with $N \le \overline{H}_{i-1}$ and $N \not\le \overline{H}_i$. Set $K = K_{i-1}$, $E = K_i$, $A = H_{i-1}$, $B = H_i < A$, $r = [E : K] = [A : B]$, and $k = [K : \mathbb{Q}]$.

Every group-theory arrow in `rounds/088/Barrier.md:21` checks out rigorously:
1. **Coset action and relative normal closure:** $A$ acts by left multiplication on $A/B$ (of size $r$) with kernel $C = \operatorname{core}_A(B) = \bigcap_{a \in A} a B a^{-1} \trianglelefteq A$. The fixed field $\Omega^C$ is the relative normal closure $\widetilde{E}_K$ of $E/K$, and the image of the coset action is $A/C \cong \operatorname{Gal}(\widetilde{E}_K/K) \hookrightarrow S_r$.
2. **Image of kernel:** Since $C \le B$ and $C \trianglelefteq A$ with $\pi|_A : A \twoheadrightarrow \overline{A}$ surjective, $\pi(C) \le \overline{B}$ and $\pi(C) \trianglelefteq \overline{A}$.
3. **Trivial intersection with $N$:** Since $N \le \overline{A}$ and $\pi(C) \trianglelefteq \overline{A}$, $\pi(C) \cap N \trianglelefteq N$. Because $N \not\le \overline{B}$ and $\pi(C) \le \overline{B}$, $\pi(C) \cap N \ne N$. By simplicity of $N$, $\pi(C) \cap N = 1$.
4. **Subquotient surjection onto $N$:** Put $\widetilde{N} = A \cap \pi^{-1}(N) \le A$. Since $N \le \pi(A)$, $\pi|_{\widetilde{N}}: \widetilde{N} \twoheadrightarrow N$ is surjective. For any $x \in \widetilde{N} \cap C$, $\pi(x) \in N \cap \pi(C) = 1$, so $\widetilde{N} \cap C \le \ker(\pi|_{\widetilde{N}})$. Therefore $\pi|_{\widetilde{N}}$ factors through $\widetilde{N}/(\widetilde{N} \cap C) \cong \widetilde{N} C / C \le A/C$, giving a surjection
   $$\widetilde{N} C / C \twoheadrightarrow N.$$
5. **Nonsolvability, noncyclicity, $r \ge p$, and $k \le b$:** Because the nonabelian simple group $N$ is a quotient of a subgroup of $A/C$, $A/C = \operatorname{Gal}(\widetilde{E}_K/K)$ is **nonsolvable** (hence $E/K$ is noncyclic). Moreover $p \mid |N| \mid |A/C| \mid r!$, forcing **$r \ge p$**. Finally (expanding `rounds/088/Barrier.md:21`'s compressed claim):
   $$k \cdot r = [E : \mathbb{Q}] \mid [L : \mathbb{Q}] = p b, \quad r \ge p \implies k = \frac{[E : \mathbb{Q}]}{r} \le \frac{p b}{p} = b.$$
   All arrows are explicitly verified on finite covers $S_5 \times C_2 \twoheadrightarrow S_5$ and non-split $\operatorname{SL}_2(\mathbb{F}_5) \twoheadrightarrow \operatorname{PSL}_2(\mathbb{F}_5) \cong A_5$ in `Barrier.py` Suite 7.

**Nontorsion ratio and height bound (`rounds/088/Barrier.md:23`).** Let $E = K(\theta)$ ($\theta \in E^\times$, not assumed integral) and let $\theta_1, \dots, \theta_r \in \widetilde{E}_K^\times$ be the $r$ distinct $K$-conjugates of $\theta$ (with $\theta_1 = \theta$).
- If every ratio $\zeta_j = \theta_j / \theta_1$ were a root of unity, then putting $N_0 = \operatorname{lcm}(\operatorname{ord}(\zeta_1), \dots, \operatorname{ord}(\zeta_r))$ gives $\theta_j^{N_0} = \theta_1^{N_0}$ for all $j$, so every $\tau \in \operatorname{Gal}(\widetilde{E}_K/K)$ fixes $\theta_1^{N_0}$, hence $a := \theta_1^{N_0} \in K^\times$. Adjoining $\mu_{N_0}$ gives an abelian extension $K' = K(\mu_{N_0})/K$ and a cyclic Kummer extension $K'(\theta_1)/K'$ containing $\widetilde{E}_K$ (as $\theta_j = \zeta_j \theta_1 \in K'(\theta_1)$). Thus $\widetilde{E}_K/K$ sits inside a Galois extension $K'(\theta_1)/K$ whose Galois group is cyclic-by-abelian, hence solvable — contradicting nonsolvability of $\operatorname{Gal}(\widetilde{E}_K/K)$. Therefore some ratio $t = \theta_i / \theta_j$ is **not** a root of unity.
- For every pair $(i, j)$ and arbitrary nonintegral $\theta_1, \dots, \theta_r \in M^\times$, the product formula $\sum_u n_u \log|\theta_j|_u = 0$ gives
  $$h(\theta_i/\theta_j) = \frac{1}{[M:\mathbb{Q}]} \sum_u n_u \big(\log\max(|\theta_i|_u, |\theta_j|_u) - \log|\theta_j|_u\big) \le \frac{1}{[M:\mathbb{Q}]} \sum_u n_u \log\max_{1 \le m \le r} |\theta_m|_u = \eta.$$
**Airtight.**

---

## 4. Complete Audit of `rounds/088/Barrier.md` §3: CM Inverse-Tuple Argument and Exact Constant $p\log(2)/(18 b^3)$

### 4.1 CM closure, IR61 §7 real estimate, and inverse-tuple proportionality (`rounds/088/Barrier.md:7,27`)

Assume $E$ is contained in a CM field $M_0$ (in particular this holds whenever $L$ is totally real or CM, `rounds/088/Barrier.md:5,7`). By Lemma 1.5.1, the Galois closure $\widetilde{E} \subseteq \widetilde{M_0}$ of $E/\mathbb{Q}$ is either totally real or CM, and complex conjugation restricts to a central automorphism $c \in Z(\operatorname{Gal}(\widetilde{E}/\mathbb{Q}))$ satisfying $\sigma(c(x)) = \overline{\sigma(x)}$ for every embedding $\sigma: \widetilde{E} \hookrightarrow \mathbb{C}$ (with $c = \mathrm{id}$ if $\widetilde{E}$ is totally real).

**IR61 §7 real-place bound (`brox/f9579a49/research/independent/63-small-generators.md:234-245`).** By the exact $\mathbb{Z}[t]$ identity (verified in `Barrier.py` Suite 8):
$$4 - 27 t^2(t^2 - 1)^2 = (1 - 3 t^2)^2 (4 - 3 t^2),$$
every real $t$ with $|t| \le 1$ satisfies $t^2(t^2 - 1)^2 \le 4/27$, i.e. $|t(t^2 - 1)| \le 2/(3\sqrt{3})$. Replacing $t$ by $1/t$ for $|t| \ge 1$ gives $|t(t^2 - 1)|/\max(1, |t|)^4 \le 2/(3\sqrt{3})$ for all $t \in \mathbb{R}$. At every finite place $u$, $|t(t^2 - 1)|_u \le \max(1, |t|_u)^3 \le \max(1, |t|_u)^4$. For any totally real algebraic number $u \notin \{0, \pm 1\}$, the product formula on $u(u^2 - 1) \ne 0$ gives $1 \le (2/(3\sqrt{3}))^{[M:\mathbb{Q}]} e^{4[M:\mathbb{Q}] h(u)}$, hence
$$h(u) \ge \frac{1}{4}\log\left(\frac{3\sqrt{3}}{2}\right).$$

**Applying to $s_{ij} = t_{ij} c(t_{ij})$ (`rounds/088/Barrier.md:27`).** Assume $\eta < \frac{1}{8}\log(3\sqrt{3}/2)$. For every pair $(i, j)$, $t_{ij} = \theta_i/\theta_j \in \widetilde{E}^\times$ satisfies $h(t_{ij}) \le \eta$ and $h(c(t_{ij})) = h(t_{ij}) \le \eta$ (since $c \in \operatorname{Gal}(\widetilde{E}/\mathbb{Q})$). Hence $s_{ij} := t_{ij} c(t_{ij})$ satisfies $h(s_{ij}) \le h(t_{ij}) + h(c(t_{ij})) \le 2\eta < \frac{1}{4}\log(3\sqrt{3}/2)$, and at every embedding $\sigma: \widetilde{E} \hookrightarrow \mathbb{C}$, $\sigma(s_{ij}) = |\sigma(t_{ij})|^2 > 0$ (totally real and totally positive, so $s_{ij} \notin \{0, -1\}$). By the IR61 §7 bound above, $s_{ij} = 1$ for **every** pair $(i, j)$.

(Note: if $\widetilde{E}$ is totally real, $c = \mathrm{id}$ gives $t_{ij}^2 = 1 \implies t_{ij} = \pm 1$, already contradicting that some $t_{ij}$ is nontorsion; hence the totally real case never leaves the first alternative $\eta \ge \frac{1}{8}\log(3\sqrt{3}/2)$.)

**Exact inverse-tuple identity at all places (`rounds/088/Barrier.md:27`).** Because $\frac{\theta_i}{\theta_j}\cdot\frac{c(\theta_i)}{c(\theta_j)} = 1$ holds as an **exact algebraic equality** in $\widetilde{E}^\times$ for all $i, j$, the element $\lambda := \theta_1 c(\theta_1) \in \widetilde{E}^\times$ satisfies $\theta_i c(\theta_i) = \lambda$ for all $i = 1, \dots, r$ (in fact $\lambda \in (K \cap \mathbb{R})^\times$ since every $\tau \in \operatorname{Gal}(\widetilde{E}/K)$ commutes with $c$ and permutes $\{\theta_i\}$). Therefore
$$\theta_i^{-1} = \lambda^{-1} c(\theta_i) \qquad (1 \le i \le r),$$
so $[\theta_1^{-1} : \dots : \theta_r^{-1}] = [c(\theta_1) : \dots : c(\theta_r)]$ in $\mathbb{P}^{r-1}(\widetilde{E})$! By projective invariance (product formula for $\lambda^{-1} \ne 0$, no integrality needed) and $\operatorname{Gal}(\widetilde{E}/\mathbb{Q})$-invariance of the absolute Weil projective height:
$$h([\theta_1^{-1} : \dots : \theta_r^{-1}]) = h([c(\theta_1) : \dots : c(\theta_r)]) = h([\theta_1 : \dots : \theta_r]) = \eta.$$
Every archimedean embedding also satisfies $|\sigma(\theta_i)| = |\sigma(\theta_j)|$ (constant modulus). **Airtight.**

### 4.2 Exact place weights, valuation denominators, and final constant $p\log(2)/(18 b^3)$ (`rounds/088/Barrier.md:5,29-33`)

Let $M = \widetilde{L}$ (or $\widetilde{E}$, noting all places of $\widetilde{E}$ lift to $\widetilde{L}$ and projective height is field-independent). For each place $u$ of $M$, let $n_u = [M_u : \mathbb{Q}_u]$ with the standard normalized absolute value $|\ell|_u = \ell^{-1}$ for $u \mid \ell$ and $|x|_u = |\sigma_u(x)|$ for $u \mid \infty$.

1. **Equivalence of Weil projective height and IR61 Formula (3) (`brox/f9579a49/research/independent/63-small-generators.md:35-36,58-70`):**
   - At $u \mid \infty$: grouping the $[M:\mathbb{Q}]$ embeddings $\tau: M \hookrightarrow \mathbb{C}$ by $\sigma = \tau|_K$ (counting both members of each complex conjugate pair of $K$, matching `brox/f9579a49/research/independent/63-small-generators.md:58`) gives $\frac{1}{k}\sum_{\sigma: K \hookrightarrow \mathbb{C}} \log H_\sigma$.
   - At $u \mid \mathfrak{p} \mid \ell$: since $M/K$ is Galois, $\operatorname{Gal}(M/K)$ acts transitively on $\{u \mid \mathfrak{p}\}$ and permutes $\{\theta_1, \dots, \theta_r\}$, so BOTH $\max_m |\theta_m|_u$ and $\min_m |\theta_m|_u$ are **constant** over $u \mid \mathfrak{p}$ (`rounds/088/Barrier.md:29`). With $v_\mathfrak{p}$ normalized to value group $\mathbb{Z}$ on $K$ (so $v_\mathfrak{p}(\ell) = e(\mathfrak{p}/\ell)$), $\log\max_m |\theta_m|_u = -\frac{\log\ell}{e(\mathfrak{p}/\ell)} a_\mathfrak{p}$, while the degree sum gives
     $$\frac{1}{[M:\mathbb{Q}]} \sum_{u \mid \mathfrak{p}} [M_u : \mathbb{Q}_\ell] = \frac{[K_\mathfrak{p} : \mathbb{Q}_\ell]}{k} = \frac{e(\mathfrak{p}/\ell) f(\mathfrak{p}/\ell)}{k}.$$
     Multiplying cancels $e(\mathfrak{p}/\ell)$ and yields $-\frac{1}{k} a_\mathfrak{p} \log N\mathfrak{p}$, matching IR61 (3) (`brox/f9579a49/research/independent/63-small-generators.md:69`) identically.

2. **Sum of projective heights as weighted local log spreads (`rounds/088/Barrier.md:29`):**
   Adding $h([\theta_m])$ and $h([\theta_m^{-1}])$ (noting $\log\max_m |\theta_m^{-1}|_u = -\log\min_m |\theta_m|_u$) gives
   $$2\eta = h([\theta_m]) + h([\theta_m^{-1}]) = \frac{1}{[M:\mathbb{Q}]} \sum_{u \in M_M} n_u \Big(\log\max_m |\theta_m|_u - \log\min_m |\theta_m|_u\Big),$$
   where every term is $\ge 0$.

3. **Nonzero finite-place valuation spread and denominator bound $\le 3b$ (`rounds/088/Barrier.md:29`):**
   Take the nontorsion ratio $t = \theta_i / \theta_j$. Because $|\sigma(t)| = 1$ at all archimedean embeddings, if $v_u(t) = 0$ at every finite place $u$ of $M$, then $t \in \mathcal{O}_M^\times$ would have all conjugates on the unit circle, hence would be a root of unity by Kronecker's theorem (note: no integrality of $\theta$ is assumed — $v_u(t) = 0$ for all finite $u$ forces integrality of $t$ directly!). Thus there exists a finite place $w$ of $M$ (lying over $\mathfrak{p}$ of $K$ and rational prime $\ell \ge 2$) with $v_w(\theta_i) \ne v_w(\theta_j)$, where $v_w$ is normalized by $v_w(\ell) = 1$.

   Each $\theta_m = \sigma_m(\theta)$ lies in the conjugate field $\sigma_m(E)^\times \subseteq \sigma_m(L)^\times$, and $\sigma_m(L)$ contains $\sigma_m(F) \cong F$ with $[\sigma_m(L) : \sigma_m(F)] = b$. The restriction $w_m = w|_{\sigma_m(L)}$ has value group $\frac{1}{e_m}\mathbb{Z}$ on $\sigma_m(L)^\times$ (independent of further ramification in $M / \sigma_m(L)$), where by multiplicativity of ramification indices and Section 2:
   $$e_m = e(\sigma_m(L)_{w_m} / \mathbb{Q}_\ell) = e(\sigma_m(L)_{w_m} / \sigma_m(F)_{w_m'}) \cdot e(\sigma_m(F)_{w_m'} / \mathbb{Q}_\ell) \le b \cdot 3 = 3b.$$
   Since $v_w(\theta_i) = a_i / e_i \ne a_j / e_j = v_w(\theta_j)$ with $a_i, a_j \in \mathbb{Z}$ and $1 \le e_i, e_j \le 3b$,
   $$\max_m v_w(\theta_m) - \min_m v_w(\theta_m) \ge |v_w(\theta_i) - v_w(\theta_j)| = \frac{|a_i e_j - a_j e_i|}{e_i e_j} \ge \frac{1}{e_i e_j} \ge \frac{1}{9 b^2}.$$
   (In fact, since distinct fractions with denominators $\le 3b$ have sharp minimum gap $\frac{1}{3b(3b-1)} > \frac{1}{9b^2}$, verified on signed grids for $1 \le b \le 15$ in `Barrier.py` Suite 9; claiming a linear gap $1/(3b)$ fails already at $b = 1$ since $1/2 - 1/3 = 1/6 < 1/3$, NC4.)

4. **Final lower bound (`rounds/088/Barrier.md:5,31,33`):**
   Retaining only the places $u \mid \mathfrak{p}$ in the nonnegative sum for $2\eta$ and using constancy of the local log spread $S_u = (\max_m v_u(\theta_m) - \min_m v_u(\theta_m))\log\ell \ge \frac{\log\ell}{9b^2} \ge \frac{\log 2}{9b^2}$ over $u \mid \mathfrak{p}$, together with $\frac{e(\mathfrak{p}/\ell) f(\mathfrak{p}/\ell)}{k} \ge \frac{1}{k}$ and $k \le b$:
   $$2\eta \ge \frac{e(\mathfrak{p}/\ell) f(\mathfrak{p}/\ell)}{k} \cdot \frac{\log \ell}{9 b^2} \ge \frac{\log 2}{9 b^2 k} \ge \frac{\log 2}{9 b^3} \implies \eta \ge \frac{\log 2}{18 b^3}.$$
   Checking the initial alternative (`rounds/088/Barrier.md:33`): for every $b \ge 1$,
   $$\frac{1}{8}\log\left(\frac{3\sqrt{3}}{2}\right) > \frac{\log 2}{18} \ge \frac{\log 2}{18 b^3} \iff \left(\frac{27}{4}\right)^9 > 2^8 \iff 27^9 = 7625597484987 > 67108864 = 4^9 \cdot 2^8$$
   (verified exactly in `Barrier.py` Suite 8). Therefore in BOTH branches $\eta \ge \frac{\log 2}{18 b^3}$, and multiplying by $r \ge p$ yields
   $$r\eta \ge \frac{p \log 2}{18 b^3}.$$
   This holds for arbitrary tower lengths and nonintegral generators whenever $E$ is contained in a CM field (in particular whenever $L$ is totally real or CM). **Complete conditional proof verified.**

### 4.3 Concrete exact CM instantiation: $E = F_{11}(i)$ over $K = \mathbb{Q}(i)$ (`Barrier.py` Suite 9)

To test every finite-place and inverse-tuple mechanism on a nonintegral CM generator with **all archimedean moduli equal to $1$**, take $p = 11 \equiv 11 \pmod{336}$, $L = E = F_{11}(i)$ ($b = 2$, CM), $K = \mathbb{Q}(i)$ ($k = 2$, $r = 11$), and $\theta = (x + i)/(x - i) \in E^\times$ (a primitive generator since $x = i(\theta+1)/(\theta-1)$).
- At every archimedean embedding, $x$ is real so $|\gamma(\theta)| = 1$ ($\log H_\sigma = 0$ for both $\sigma: K \hookrightarrow \mathbb{C}$).
- Exact evaluation gives $N_{E/K}(x - i) = -f_{11}(i) = -(267 - 199 i)$ with $\gcd(267, 199) = 1$ and norm $|f_{11}(i)|^2 = 110890 = 2 \cdot 5 \cdot 13 \cdot 853$ (squarefree, with $5, 13, 853 \equiv 1 \pmod 4$ splitting in $\mathbb{Z}[i]$).
- At $\mathfrak{q}_2 = (1 + i)$: $v_{\mathfrak{q}_2}(N_{E/K}(x - i)) = 1$, while $v_{\mathfrak{q}_2}((x+i)-(x-i)) = v_{\mathfrak{q}_2}(2i) = 2 > 1$, forcing $v_{\mathfrak{q}_2, w}(x+i) = v_{\mathfrak{q}_2, w}(x-i)$ at every $w \mid \mathfrak{q}_2$ (exact cancellation at $2$).
- At each split prime $q \in \{5, 13, 853\}$, one prime $\mathfrak{q}_+$ divides $N_{E/K}(x-i)$ to power $1$ (giving $a_{\mathfrak{q}_+}(\theta) = -1, b_{\mathfrak{q}_+}(\theta) = 0$) and its conjugate $\mathfrak{q}_-$ divides $N_{E/K}(x+i)$ to power $1$ (giving $a_{\mathfrak{q}_-}(\theta) = 0, b_{\mathfrak{q}_-}(\theta) = +1$).
- Hence $\eta = h([\theta_m^{-1}]) = \frac{1}{2}\log(5 \cdot 13 \cdot 853) = \frac{1}{2}\log(55445)$, the weighted local spread sum equals $\frac{1}{2}(2\log 5 + 2\log 13 + 2\log 853) = \log(55445) = 2\eta$, and $r\eta = \frac{11}{2}\log(55445) > \frac{11\log 2}{144}$ (exact integer check $55445^{72} > 2$).

### 4.4 Exact contrast with `rounds/088/Escape.md` and relation to `Parity.md` / `Unit.md`

- **Why `rounds/088/Escape.md` escapes (`Barrier.py` Suite 10 & NC5):** The family $g(X) = q(C_p + C_{p-1}) - 1$ ($p \equiv 7 \pmod{120}$, $q = 10p + 12$, `rounds/088/Escape.md:3-9`) has reciprocal $X^p g(1/X)$ Eisenstein at $2$ ($v_2(q) = 1$), so $2$ is **totally ramified** with $e = p \to \infty$, violating `rounds/088/Barrier.md:11`'s bounded ramification $e \le 3$. Consequently, in its quadratic CM extension $A(\theta)/A$ ($b = 2$), $\eta = \log(q)/p$ breaks `rounds/088/Barrier.md:5`'s bound $\eta \ge \log(2)/(18 b^3) = \log(2)/144$ as soon as $q^{144} < 2^p$; the first prime witness is $p = 2287 \equiv 7 \pmod{120}$, $q = 22882$ ($22882^{144}$ has $2086$ bits $< 2287$ bits of $2^{2287}$, rejected as NC5).
- **Complementary barriers (`rounds/087/Parity.md:1-17`, `rounds/088/Unit.md:1-19`):** `Parity.md` removes the CM hypothesis for odd relative degree $b$ in integral towers ($\max_i r_i h_\square(\theta_i) \ge p/(16 b^2)$); `Unit.md` shows that any sufficiently cheap unrestricted (non-CM, even-$b$) presentation of $F_p$ would still force all ratios $\theta_i/\theta_j$ to be algebraic units of log house $\le b^2 \eta$. Neither is contradicted by our audit.

---

## 5. Circularity, Non-Sample-Inference, and Scope Audit

1. **Zero circularity:** Neither `rounds/087/Barrier.md` nor `rounds/088/Barrier.md` invokes any target Diophantine inequality (Vojta/abc/IR60 Theorem 1 conclusion/IR61 Theorem 1 conclusion) to prove its lower bounds. Both prove purely field-theoretic inequalities on the algebraic presentation quantities $\max_i r_i h_\square(\theta_i)$, $\mathcal{C}$, and $r\eta$.
2. **Zero inference from finite samples:** Every theorem in Sections 1–4 is proved universally for all primes $p \ge 5$ (`rounds/087/Barrier.md`) or all primes $p \equiv 11 \pmod{336}$ (`rounds/088/Barrier.md`). The script `studies/Barrier/Barrier.py` serves strictly as an independent exact algebraic check of polynomial identities, discriminant bounds, Dedekind index criteria, sharpness/index-divisor witnesses, finite group arrows, rational height inequalities, and deliberate failing negative controls — never as inductive proof from finite data.
3. **Explicit scope boundaries:**
   - The barrier bounds **sufficient presentation costs** in IR60 and IR61 only (`rounds/087/Barrier.md:12`, `rounds/088/Status.md:9`). It gives no counterexample to any Diophantine height inequality and makes no claim regarding P0.
   - As `rounds/088/Barrier.md:33` notes, the bound $r\eta \ge p\log(2)/(18 b^3)$ degenerates when $b = [L : F_p]$ grows with $p$ (specifically $b \gtrsim p^{1/3}$), and does not rule out unbounded CM enlargements or bounded-degree non-CM enlargements with even $b$.

---

## 6. 1-for-1 Mapping to `studies/Barrier/Barrier.py`

- **Suite 1 (92 checks, 23 primes):** Exact $\mathbb{Z}[X]$ Pell identity $C_p^2 + (4-X^2)S_p^2 = 4$, $C_p' = p S_p$, $(4-X^2)S_p' = X S_p - p C_p$, and $(4-X^2)f_p' = (p(13-X^2)-3X)S_p + 3p f_p$ for all primes $5 \le p \le 89$ plus $p = 347$.
- **Suite 2 (20 primes):** Endpoints $f_p(-2)=-2-3p<0$, $f_p(2)=2-3p<0$, $f_p(4)>0$, exact Bareiss discriminant $0 < \operatorname{disc}(f_p) \le (4p)^p 16^{p-1}$, $64^p < 100^p$, $3 \nmid \operatorname{disc}(f_p)$, $f_p(0) \equiv 0 \pmod 3$, mod-3 squarefreeness for $5 \le p \le 79$.
- **Suite 3 (23 primes):** Exact char-2 identities $C_p \equiv X S_p$, $f_p \equiv (X+1) U_p^2$, separability of $U_p$, $U_p(1) = 1$, exact max mult $= 2$, exact $\mathbb{Z}[X]$ identity $C_p - 2 = (X-2)A_p^2$ and $S_p = A_p B_p$ ($p \le 47$), and Dedekind index check $R \equiv 1 \pmod{U_p}$ proving $2 \nmid [\mathcal{O}_{F_p}:\mathbb{Z}[x]]$.
- **Suite 4 (204 checks):** Exact Hasse-derivative multiplicities $\le 3$ across 201 $(p, \ell)$ pairs (exact $= 1$ at $\ell = 3, p$; exact $= 2$ at $\ell = 2$) plus 3 Newton-polygon $e = 3$ sharpness witnesses: $(13, 19, 5)$, $(71, 11, 3)$, and $(3371, 11, 3)$ ($3371 \equiv 11 \pmod{336}$).
- **Suite 5 (4 checks):** Odd index divisors at $\ell = 17$ for $p = 97$, $p = 3371 \equiv 11 \pmod{336}$ (splitting unramified over $\mathbb{Q}_{17}$ despite $m = 2$), and $p = 155579 \equiv 11 \pmod{336}$ ($17^3 \mid 3p-2$), plus Dedekind's essential index divisor cubic $X^3 - X^2 - 2X - 8$ (3 pairwise disjoint Hensel balls mod $32$, mult $2 \ge e = 1$).
- **Suite 6 (13 checks):** Mod-7 value table `[3, 4, 4, 1, 0, 0, 2]`, $f_n'(-2) \equiv 4$, quadratic roots $\{3, 5\}$, and squarefreeness for all 11 values $n \equiv 11 \pmod{336}$ below $3400$ plus full $\mathbb{F}_7[X]$ checks at $p = 11, 347$.
- **Suite 7 (173 checks):** Exhaustive affine exclusion across 169 nonidentity maps of $\operatorname{AGL}_1(\mathbb{F}_p)$ ($p \in \{5, 7, 11\}$) plus 4 explicit relative coset-action subquotient chains on $\Gamma = S_5 \times C_2 \twoheadrightarrow S_5$ and non-split $\Gamma = \operatorname{SL}_2(\mathbb{F}_5) \twoheadrightarrow \operatorname{PSL}_2(\mathbb{F}_5) \cong A_5$.
- **Suite 8 (1622 checks):** Exact $\mathbb{Z}[t]$ identity $4 - 27 t^2(t^2-1)^2 = (1 - 3t^2)^2(4 - 3t^2)$, 1620 rational grid checks of IR61 §7, and exact alternative comparison $27^9 = 7625597484987 > 67108864 = 4^9 \cdot 2^8$.
- **Suite 9 (16 checks):** Signed denominator grids for $b = 1, \dots, 15$ (exact gap $\frac{1}{3b(3b-1)} > \frac{1}{9b^2}$) and exact CM instantiation $F_{11}(i)/\mathbb{Q}(i)$, $\theta = (x+i)/(x-i)$, $\exp(2\eta) = 55445 = 5 \cdot 13 \cdot 853$, $55445^{72} > 2$.
- **Suite 10 (1 check):** `Escape.md` contrast at $p = 7, q = 82$: reciprocal is $2$-Eisenstein ($e = p = 7 > 3$).
- **5 Deliberate Failing Negative Controls (5/5 rejected as required):**
  - **NC1:** Excluded prime $p = 3$ rejected ($\operatorname{disc}(f_3) = 756 \equiv 0 \pmod 3$, $\mathrm{mult}_2 = 3$, $\mathrm{mult}_3 = 3$).
  - **NC2:** Wrong congruence period $p = 59 = 11 + 48 \not\equiv 11 \pmod{336}$ rejected (mod-7 table `[3, 4, 0, 1, 0, 3, 2]`).
  - **NC3:** Solvable affine group $\operatorname{AGL}_1(\mathbb{F}_7)$ rejected (no $2$-fixed-point element and derived series trivializes).
  - **NC4:** Over-tightened linear denominator gap $1/(3b)$ rejected at $b = 1$ ($|1/2 - 1/3| = 1/6 < 1/3$).
  - **NC5:** Unbounded-ramification CM family (`Escape.md` at $p = 2287 \equiv 7 \pmod{120}, q = 22882, b = 2$) rejected ($22882^{144} < 2^{2287}$, violating $\eta \ge \log(2)/(18 b^3)$).
