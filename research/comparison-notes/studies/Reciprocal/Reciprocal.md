# Line-by-Line Mathematical Audit of Round 91: `Reciprocal.md`, `Equivalence.md`, and `Separation.md`

  - `rounds/091/Reciprocal.md:1-32`
  - `rounds/091/Equivalence.md:1-42`
  - `rounds/091/Separation.md:1-26`
  - `rounds/091/Status.md:1-12`, `rounds/091/check.py:1-108`, `rounds/091/check.txt:1-5`
  - `rounds/090/Quadratic.md:1-40`, `rounds/090/Lift.md:1-23`, `rounds/090/Pairs.md:1-41`
  - `rounds/092/Barrier.md:1-32`, `rounds/092/Dual.txt:25-38`, `rounds/094/Status.md:1-11`
  - `formal/ReciprocalCount.lean:40-51`
  - `brox/472f66f8/research/independent/67-qwitt-planes.md:1-55,251-340` (IR65)
  - `brox/2369d9ad/research/independent/66-qwitt-rank.md:1-56,183-225` (IR64)
  - `brox/1f876092/research/independent/64-qwitt-slopes.md:1-155` (IR62)
  - `brox/main/MASTER_PLAN.md:7-24,97`
- **Exact verification companion**: `studies/Reciprocal/Reciprocal.py` (pure Python stdlib, 0 floats, 239 static `assert`s, 10/10 deliberate mutated negative controls caught).

---

## Main claim

All core algebraic identities, ideal factorizations, trace-dual formulas, lattice-minimum bounds, and conditional equivalences in `rounds/091/Reciprocal.md`, `rounds/091/Equivalence.md`, and `rounds/091/Separation.md` **hold as stated** conditional on the cited upstream `IR62` / `IR64` / `IR65` lattice and metric conventions (`64-qwitt-slopes.md:45-95,103-150`, `66-qwitt-rank.md:7-55,183-218`, `67-qwitt-planes.md:7-23,251-306`). No circular use of rational $abc$, Vojta, or P0 occurs anywhere in the three documents.

At the same time, line-by-line inspection establishes **seven sharpenings and precision clarifications** that are either looser than sharp or left implicit in `rounds/091/`:

1. **Exact 2-adic budget ratio in `Reciprocal.md:10,22` and `check.py:42`**: Whereas `check.py:42` only asserts $\rho_2 := \frac{N(\Gamma)|\Delta|}{\operatorname{rad}(|ab|)^2 \operatorname{sf}(c)} \in \{2^{-2}, \dots, 2^3\}$, an exhaustive 9-subcase 2-adic classification proves the sharp set is $\rho_2 \in \{1, 2, 4\}$, so $0 \le (R + \delta) - (\log \operatorname{rad}(|ab|) + \frac{1}{2}\log \operatorname{sf}(c)) \le \log 2$ identically.
2. **Exact Mahler measure / height bracket in `Reciprocal.md:9,20`**: Across all reciprocal quadratic points (imaginary and both real regimes), $\frac{1}{4} < \frac{\exp(2h)}{M} \le \frac{3 + \sqrt{5}}{2}$, i.e., $-\log 2 < h - \frac{1}{2}\log M \le \log\bigl(\frac{1+\sqrt{5}}{2}\bigr)$, with upper equality at $(a, b, c) = (1, 1, 5)$ and lower infimum $1/4$ approached as $a/b \to -4$.
3. **Sharpness of the level-one $+\frac{1}{2}\log 2$ excess in `Reciprocal.md:12,28-30`**: $[J:(r)] = 2$ occurs if and only if $e_2 = 2$ and $v_2(a) \ge 2$ is even (subcases D1, D2b, E2b). Whenever $F$ is imaginary quadratic with $\mathfrak{p}_2$ non-principal (e.g., $\Delta = -24$ at $(-4, 7, 24)$ or $\Delta = -56$ at $(-28, 9, 8)$), $J$ is non-principal and **no** $F$-linear map beats $h - R - \delta + \frac{1}{2}\log 2$; conversely, when $\mathfrak{p}_2$ is principal and balanced (e.g., $\Delta = -8$ at $(-4, 3, 8)$ or $\Delta = 8$ at $(4, 1, 8)$), a non-rational field element $\lambda \in J$ attains $h - R - \delta$, while for real quadratic $\Delta = 12$ at $(12, 1, 16)$, rational $r = 2$ strictly beats every generator $\pm(1+\sqrt{3})(2+\sqrt{3})^k$ of $\mathfrak{p}_2$ in max-embedding norm.
4. **Maximal order $\mathcal{O}_F$ vs. non-maximal orders**: The equation order $\mathbb{Z}[bx]$ has discriminant $ac = \mathfrak{f}_{\mathrm{eq}}^2 \Delta$ (always divisible by $\Delta$ with $\mathfrak{f}_{\mathrm{eq}} \in \mathbb{Z}_{\ge 1}$, reaching $\mathfrak{f}_{\mathrm{eq}} = 133$ on the $150$-grid and $(A-B) \mid \mathfrak{f}_{\mathrm{eq}}$ on the $abc$ subfamily), while $\mathbb{Z}[\sqrt{D_{\mathrm{sf}}}]$ for $D_{\mathrm{sf}} \equiv 1 \pmod 4$ has conductor $2$ and a strictly larger trace dual (index $2$). Unique ideal factorization for $P^2 = (a)$, $\Gamma = \operatorname{rad}_{\mathcal{O}_F}((ab))$, and $\Gamma^* = \Gamma^{-1}/\sqrt{\Delta}$ requires the maximal order $\mathcal{O}_F$.
5. **Exact 2-adic total and rational vector in `Equivalence.md:20,36-40`**: The 2-adic part of $R + \delta$ on the $abc$ subfamily satisfies $T_2 \in \{0, \log 2, \frac{3}{2}\log 2, 2\log 2\}$, strictly sharper than `Equivalence.md:20`'s bound $(5/2)\log 2$; and $(h - R - \delta) - (\log C - \log\operatorname{rad}(ABC)) \in \{-2\log 2, -\frac{3}{2}\log 2, -\log 2, -\frac{1}{2}\log 2, 0\}$. Moreover, the inverted element in `Equivalence.md:38-40` collapses to a **rational** element $z = c_2/\operatorname{rad}(ABC) \in \Gamma^* \cap \mathbb{Q}$ ($c_2 \in \{1/2, 1, 2\}$) with $\|z\|_1/\exp(-R-\delta) \in \{\sqrt{2}, 2\}$, directly attaining the Minkowski/AM-GM floor $\sqrt{2}\exp(-R-\delta)$ in four of the six 2-adic subcases.
6. **Quantifier precision in `Equivalence.md:3-11,26-32`**:
   - For fixed $\varepsilon > 0$, $(3)_\varepsilon \implies (1)_\varepsilon$ preserves $\varepsilon$, whereas $(1)_{\varepsilon/2} \implies (2)_\varepsilon$ halves $\varepsilon$ because $h = \frac{1}{2}\log M + O(1)$. Thus $\forall \varepsilon > 0$ (with $K = O_\varepsilon(1)$ independent of $F$) is required for exact equivalence. Reversing to $\exists K\ \forall \varepsilon > 0$ fails unconditionally (tested on $1 + (3^{2^k}-1) = 3^{2^k}$), and allowing field-dependent $K(F) = 2\delta_F$ destroys the implication $(3) \implies (1)$ (tested on the Reyssat triple).
   - For ordinary IR64 in `Equivalence.md:11`, the quantifier over levels is **existential** ("at level one, or at arbitrary levels with full primitive support"), not universal over prescribed levels $N$: at $N = p$, the naive lift $z \otimes 1$ fails integrality into $\mathscr{D}_p$ because $t_p(\tau_1(p)) = p^{p-1} + p - 1 \not\equiv 0 \pmod p$ (tested in NC6b). Furthermore, ordinary IR64 equivalence holds only on subfamily (3), not on the full locus (2), where `rounds/092/Barrier.md:25-30` proves an unconditional positive lower bound $L \ge h/9 + \frac{1}{2}\log\rho - O(1)$.
   - In the converse $(1) \implies (2)$ (`Equivalence.md:28`), the sharp bound on $C$ is $\frac{1}{4}M \le C \le 5M$ (both endpoints attained: $(-8, 1, -4)$ gives $C = M/4$, $(1, 1, 5)$ gives $C = 5M$), and three valid reciprocal points $(-8,1,-4)$, $(-2,1,2)$, $(4,1,8)$ reduce to the $A = B$ triple $(1,1,2)$, confirming that Statement (1) must retain $A = B = 1, C = 2$.
7. **Exact gap cancellation & sieve note in `Separation.md:19-24`**: On the separation family $a = -n, b = (n+1)/2, c = n+2$, substituting $h = \frac{1}{2}\log(n+1) - \frac{1}{2}\log 2$ cancels the $\frac{1}{2}\log 2$ terms identically, giving $L_{\mathrm{IR64,full}} - L_{\mathrm{IR65,1}} \ge h + \frac{1}{4}\log 3 > h$ cleanly. In `Separation.md:24`, coprimality of odd $n, n+2$ is required to make $\Delta = -n(n+2)$ squarefree (`Separation.md:13`), while the union-bound elimination count $X/p^2 + 2$ holds per odd prime $p \le \sqrt{X+2}$ without needing disjointness.

---

## Part 1: Analysis of `rounds/091/Reciprocal.md`

### 1.1 Parameterization (`Reciprocal.md:3-7`)

Let $x \in \overline{\mathbb{Q}}$ be a quadratic point on $\mathbb{P}^1$ whose Galois conjugate is $\bar{x} = x^{-1}$. Since $[\mathbb{Q}(x):\mathbb{Q}] = 2$, necessarily $x \notin \{0, 1, -1, \infty\}$, $x\bar{x} = 1$, and $x + \bar{x} = x + x^{-1} \in \mathbb{Q}$. Writing $x + x^{-1} - 2 = a/b$ with $a \in \mathbb{Z}$, $b \in \mathbb{Z}_{>0}$, $\gcd(a, b) = 1$, and setting $c := a + 4b$:

- The minimal polynomial is $P_x(X) = b X^2 - (a + 2b) X + b$, which is primitive because $\gcd(b, -(a+2b), b) = \gcd(b, a) = 1$.
- Its discriminant is $\operatorname{disc}(P_x) = (a + 2b)^2 - 4b^2 = a(a + 4b) = ac$, with roots
  $$x, x^{-1} = \frac{a + 2b \pm \sqrt{ac}}{2b}.$$
- $P_x$ is irreducible over $\mathbb{Q}$ if and only if $ac$ is not a rational square (in particular $ac \neq 0$, since $a = 0 \iff x = 1$ and $c = 0 \iff x = -1$). Conversely, every $(a, b)$ with $b > 0$, $\gcd(a,b) = 1$, and $ac$ non-square defines a unique conjugate pair $\{x, x^{-1}\}$ generating $F = \mathbb{Q}(\sqrt{ac})$.
- **Regimes**: $ac < 0 \iff -4b < a < 0$ gives imaginary quadratic $F$ with $|x| = |x^{-1}| = 1$; $ac > 0$ gives real quadratic $F$ with either $a > 0$ (both roots positive, one $> 1$) or $a < -4b < 0$ (both roots negative, one $< -1$).

**Audit verdict for lines 3–7**: Verified completely.

### 1.2 Fractional Ideals $C$, $P$, $\Gamma$, and Denominator Ideal (`Reciprocal.md:14-20`)

Work in the **maximal order** $\mathcal{O}_F$ of $F = \mathbb{Q}(\sqrt{ac})$ (a Dedekind domain). Write the principal fractional ideal $(x) = \mathfrak{u}\mathfrak{v}^{-1}$ with coprime integral ideals $\mathfrak{u}, \mathfrak{v} \subseteq \mathcal{O}_F$.

1. **Conjugation symmetry and splitting at primes of $b$**: Since $\sigma(x) = x^{-1}$ for the nontrivial $\sigma \in \operatorname{Gal}(F/\mathbb{Q})$, unique factorization yields $\sigma(\mathfrak{u}) = \mathfrak{v}$ and $\sigma(\mathfrak{v}) = \mathfrak{u}$. Because $\mathfrak{u} + \mathfrak{v} = \mathcal{O}_F$, no prime $\mathfrak{p} \mid \mathfrak{u}\mathfrak{v}$ can satisfy $\sigma(\mathfrak{p}) = \mathfrak{p}$; hence **every prime $p$ below $\mathfrak{u}\mathfrak{v}$ splits completely in $F$**. Directly from $ac = a^2 + 4ab$:
   - If $p \mid b$ is odd, then $p \nmid a$ so $ac \equiv a^2 \pmod p$ is a nonzero square, hence $p$ splits.
   - If $2 \mid b$, then $a$ is odd so $a^2 \equiv 1 \pmod 8$ and $4ab \equiv 0 \pmod 8$, hence $ac \equiv 1 \pmod 8$, forcing $D_{\mathrm{sf}} \equiv 1 \pmod 8$, so $2$ splits completely in $\mathcal{O}_F$.
2. **Exact valuations of $\mathfrak{u}, \mathfrak{v}$**: For $p \mid b$ with $v_p(b) = k \ge 1$, $v_p(a + 2b) = 0$ (true also at $p = 2$ since $a$ is odd), so $v_\mathfrak{p}(x + x^{-1}) = -k$ at both split primes $\mathfrak{p}, \sigma(\mathfrak{p})$ above $p$. Hence $|v_\mathfrak{p}(x)| = k$, with opposite signs at $\mathfrak{p}$ and $\sigma(\mathfrak{p})$. For $p \nmid b$, $x$ satisfies the monic equation $X^2 - ((a+2b)/b)X + 1 = 0$ over $\mathcal{O}_{F,\mathfrak{p}}$ with constant term $1$, so $x$ is a $\mathfrak{p}$-adic unit. Therefore $\mathfrak{u}\mathfrak{v} = (b)\mathcal{O}_F$ and $N(\mathfrak{u}) = N(\mathfrak{v}) = b$.
3. **Hermitian line $C$, zero ideal $P$, and contact ideal $\Gamma$**: With $C = \mathcal{O}_{\mathbb{P}^1}(1)|_{[x:1]} = \mathcal{O}_F e + \mathcal{O}_F(xe) = \mathfrak{v}^{-1}e$ (`rounds/090/Quadratic.md:13`, `rounds/090/Lift.md:11`) and $f = (x - 1)e$:
   - At $\mathfrak{p} \mid \mathfrak{u}$ (resp. $\mathfrak{p} \mid \mathfrak{v}$), a local primitive pair $[X:Y]$ is $[x:1]$ (resp. $[1:x^{-1}]$), so exactly one of $X, Y$ vanishes to order $v_p(b)$ while the other and $X - Y$ are units; thus $f$ generates $C_\mathfrak{p}$ and $v_\mathfrak{p}(P) = 0 = \frac{1}{2}v_\mathfrak{p}(a)$.
   - At $\mathfrak{p} \nmid (b)$, $[x:1]$ is locally primitive with both coordinates units, and $\frac{(X-Y)^2}{XY} = \frac{(x-1)^2}{x} = \frac{a}{b}$ gives $2v_\mathfrak{p}(X - Y) = v_\mathfrak{p}(a)$ unconditionally (including $\mathfrak{p} \mid 2$).
   - Globally, $P = (x-1)\mathfrak{v} \subseteq \mathcal{O}_F$ satisfies
     $$P^2 = (a)\mathcal{O}_F, \qquad N(P) = |a|, \qquad C = P^{-1}f.$$
     (As an immediate corollary, in the ideal class group $\operatorname{Cl}(\mathcal{O}_F)$, $[C] = [\mathfrak{v}]^{-1} = [P]$ satisfies $[C]^2 = 1$, so $[C]$ always has order $1$ or $2$.)
   - The three marks $\{0, 1, \infty\}$ meet $[x:1]$ at primes dividing $\mathfrak{u}$, $P$, and $\mathfrak{v}$ respectively, which are pairwise coprime and have the same prime support as $\mathfrak{u}\mathfrak{v}P^2 = (ab)\mathcal{O}_F$. Hence the reduced contact ideal (no omissions) is $\Gamma = \operatorname{rad}_{\mathcal{O}_F}((ab)) = \prod_{\mathfrak{p} \mid (ab)} \mathfrak{p}$, with norm
     $$N(\Gamma) = \prod_{p \mid ab} p^{2/e_p}.$$
   - Note that $(X+Y)^2/(XY) = c/b$ gives $Q_+^2 = (c)$ for contact with the unmarked point $-1$, explaining why primes of $c$ do not enter $\Gamma$.

**Exact check (`Reciprocal.py`)**: Verified directly on actual 2D HNF lattices $\mathfrak{u}, \mathfrak{v}, C, P, \Gamma$ for all $1{,}933$ valid parameters with $b \in [1, 40], a \in [-40, 40]$, plus 9 class-group/sharpness witnesses.

### 1.3 Archimedean Norms, Mahler Measure, and Sharp Height Estimate (`Reciprocal.md:9,20`)

Under the sup metric on $\mathcal{O}(1)$ (`rounds/090/Quadratic.md:13`, `rounds/090/Lift.md:11`), $\|e\|_\sigma = 1/\max(1, |\sigma(x)|)$, so at both embeddings $\sigma : F \hookrightarrow \mathbb{C}$,
$$\|f\|_\sigma = \frac{|\sigma(x) - 1|}{\max(1, |\sigma(x)|)} = \frac{|\sigma(x)^{-1} - 1|}{\max(1, |\sigma(x)^{-1}|)},$$
which is invariant under $x \mapsto x^{-1}$ and therefore equal at both embeddings. By the normalized Arakelov degree formula (`64-qwitt-slopes.md:81`), using $s = e$ (with $[C : \mathcal{O}_F e] = N(\mathfrak{v}) = b$) gives
$$h = \widehat{\deg}_F(C) = \frac{1}{2}\left(\log b + \sum_{\sigma} \log\max(1, |\sigma(x)|)\right) = \frac{1}{2}\log M(P_x),$$
where $M(P_x) = b \prod_\sigma \max(1, |\sigma(x)|)$ is the Mahler measure of $P_x$; using $s = f$ (with $[C : \mathcal{O}_F f] = N(P) = |a|$) gives $h = \frac{1}{2}\log|a| - \log\|f\|_\sigma$, hence $\|f\|_\sigma = \sqrt{|a|}\exp(-h)$ (also directly verifiable in each regime). Notice $M(P_x) \ge b \ge 1$, so $h \ge 0$ identically.

**Sharpened absolute bracket for `Reciprocal.md:9`**: Put $M = \max(|a|, b)$.
- If $ac < 0$ ($-4b < a < 0$): $M(P_x) = b$, so $\frac{1}{4} < \frac{M(P_x)}{M} \le 1$ (attaining $1$ at $(-1, 1, 3)$, approaching $1/4$ as $a/b \to -4^+$).
- If $a > 0$: $M(P_x) = \frac{a + 2b + \sqrt{a(a+4b)}}{2}$. In $t = a/b \in (0, 1]$ (where $M = b$) or $u = b/a \in (0, 1]$ (where $M = a$), $M(P_x)/M$ is strictly increasing and maximized at $a = b$ (giving $(1, 1, 5)$ with $\frac{3 + \sqrt{5}}{2} = \phi^2$). Hence $1 < \frac{M(P_x)}{M} \le \frac{3+\sqrt{5}}{2}$.
- If $c < 0$ ($a < -4b$, $M = |a|$): $M(P_x)/M = \frac{1 - 2u + \sqrt{1 - 4u}}{2}$ for $u = b/|a| \in (0, 1/4)$, strictly decreasing from $1$ down to $1/4$.

Combining all three regimes yields the sharp global inequality
$$-\log 2 < h - \frac{1}{2}\log M \le \log\left(\frac{1 + \sqrt{5}}{2}\right),$$
verified without floats on all $27{,}336$ grid points in `Reciprocal.py`.

### 1.4 Discriminants, Non-Maximal Orders, and Exact 9-Subcase 2-Adic Classification (`Reciprocal.md:10,22`)

Let $D_{\mathrm{sf}} = \operatorname{sgn}(ac)\frac{\operatorname{sf}(a)\operatorname{sf}(c)}{\gcd(\operatorname{sf}(a), \operatorname{sf}(c))^2}$ be the squarefree kernel of $ac$, and $\Delta = \operatorname{disc}(\mathcal{O}_F) = D_{\mathrm{sf}}$ if $D_{\mathrm{sf}} \equiv 1 \pmod 4$, else $4 D_{\mathrm{sf}}$.

- **Odd primes**: Since $c = a + 4b$ and $\gcd(a,b) = 1$, we have $\gcd(a, c) = \gcd(a, 4)$ and $\gcd(b, c) = 1$. Hence for any odd prime $p$, the events $p \mid a$, $p \mid b$, $p \mid c$ are pairwise disjoint:
  1. $p \mid a$ with $v_p(a)$ odd $\implies v_p(ac)$ odd $\implies e_p = 2, v_p(\Delta) = 1, v_p(N\Gamma) = 1 \implies v_p(N\Gamma |\Delta|) = 2 = v_p(\operatorname{rad}(|ab|)^2 \operatorname{sf}(c))$.
  2. $p \mid a$ with $v_p(a) > 0$ even $\implies e_p = 1, v_p(\Delta) = 0, v_p(N\Gamma) = 2 \implies$ total $2$.
  3. $p \mid b \implies e_p = 1, v_p(\Delta) = 0, v_p(N\Gamma) = 2 \implies$ total $2$.
  4. $p \mid c \implies v_p(N\Gamma) = 0, v_p(\Delta) = (v_p(c) \bmod 2) = v_p(\operatorname{sf}(c))$.
  Thus $\rho_2 := \frac{N(\Gamma)|\Delta|}{\operatorname{rad}(|ab|)^2 \operatorname{sf}(c)}$ is a pure power of $2$.

- **Exact 9-subcase 2-adic table** (proving $\rho_2 \in \{1, 2, 4\}$ and $2 \mid e_2 v_2(a)$ in every case):

| Subcase | 2-adic condition on $(a, b)$ | $v_2(c)$ | $D_{\mathrm{sf}} \bmod 4$ (or $8$) | $e_2$ | $v_2(\Delta)$ | $v_2(N\Gamma)$ | $\rho_2$ | $[J:(r)]$ | Grid count ($27{,}336$) |
|---|---|---:|---|---:|---:|---:|---:|---:|---:|
| A | $2 \mid b$ ($a$ odd) | $0$ | $\equiv 1 \pmod 8$ | $1$ | $0$ | $2$ | $1$ | $1$ | $9{,}103$ |
| B | $2 \nmid b$, $a$ odd | $0$ | $\equiv 5 \pmod 8$ | $1$ | $0$ | $0$ | $1$ | $1$ | $9{,}102$ |
| C | $2 \nmid b$, $v_2(a)=1$ | $1$ | $\equiv 3 \pmod 4$ | $2$ | $2$ | $1$ | $1$ | $1$ | $4{,}608$ |
| D1 | $2 \nmid b$, $v_2(a)=2$, $v_2(c)\ge 3$ odd | odd $\ge 3$ | $2 \mid D_{\mathrm{sf}}$ | $2$ | $3$ | $1$ | $2$ | $2$ | $1{,}552$ |
| D2a | $2 \nmid b$, $v_2(a)=2$, $v_2(c)\ge 4$ even | even $\ge 4$ | $\equiv 1 \pmod 4$ | $1$ | $0$ | $2$ | $1$ | $1$ | $365$ |
| D2b | $2 \nmid b$, $v_2(a)=2$, $v_2(c)\ge 4$ even | even $\ge 4$ | $\equiv 3 \pmod 4$ | $2$ | $2$ | $1$ | $2$ | $2$ | $381$ |
| E1 | $2 \nmid b$, $v_2(a)\ge 3$ odd | $2$ | $2 \mid D_{\mathrm{sf}}$ | $2$ | $3$ | $1$ | $4$ | $1$ | $1{,}494$ |
| E2a | $2 \nmid b$, $v_2(a)\ge 4$ even | $2$ | $\equiv 1 \pmod 4$ | $1$ | $0$ | $2$ | $1$ | $1$ | $357$ |
| E2b | $2 \nmid b$, $v_2(a)\ge 4$ even | $2$ | $\equiv 3 \pmod 4$ | $2$ | $2$ | $1$ | $2$ | $2$ | $374$ |

Proof of Case C: $a = 2a'$, $c = 2(a'+2b)$ with $a', b$ odd $\implies ac/4 = (a')^2 + 2a'b \equiv 1 + 2 = 3 \pmod 4 \implies D_{\mathrm{sf}} \equiv 3 \pmod 4 \implies e_2 = 2$.
Proof of $\Delta \mid ac$: $D_{\mathrm{sf}} \not\equiv 1 \pmod 4$ occurs only in C, D, E, where $v_2(ac) \ge 2$, so $4 D_{\mathrm{sf}} = \Delta \mid ac$ always, and $\mathfrak{f}_{\mathrm{eq}} := \sqrt{ac/\Delta} \in \mathbb{Z}_{\ge 1}$ is the conductor of the equation order $\mathbb{Z}[bx] = \mathbb{Z}[\frac{a+2b+\sqrt{ac}}{2}]$ inside $\mathcal{O}_F$.

- **Consequence**: Equation (1) of `Reciprocal.md:10` holds with the sharp error
  $$0 \le (R + \delta) - \left(\log\operatorname{rad}(|ab|) + \frac{1}{2}\log\operatorname{sf}(c)\right) \le \log 2,$$
  strictly sharpening `check.py:42` ($\{2^{-2}, \dots, 2^3\}$).
- **Maximal vs. non-maximal order necessity**: Replacing $\mathcal{O}_F$ by $\mathbb{Z}[\sqrt{D_{\mathrm{sf}}}]$ when $D_{\mathrm{sf}} \equiv 1 \pmod 4$ inflates the discriminant by $4$ and enlarges the trace dual by index $2$ (verified on $\Delta = -15$, NC2a); replacing $\Delta$ by $D_{\mathrm{sf}}$ when $D_{\mathrm{sf}} \equiv 2,3 \pmod 4$ omits $\frac{1}{2} \in \mathcal{O}_F^\vee$ (verified on $\Delta = -24$, NC2b); replacing $\mathcal{O}_F$ by the equation order $\mathbb{Z}[bx]$ inflates $|\operatorname{disc}|$ by $\mathfrak{f}_{\mathrm{eq}}^2$ (e.g., $\mathfrak{f}_{\mathrm{eq}} = 56$ already on the $abc$ triple $(1, 8, 9)$ and $\max \mathfrak{f}_{\mathrm{eq}} = 133$ on the $150$-grid), destroying the square-part cancellation $\frac{1}{2}\log\operatorname{sf}(c)$.

### 1.5 Cancellation of $J = P\Gamma^{-1}$, Trace Dual, Level-One & Dyadic IR65 Maps (`Reciprocal.md:12,24-32`)

1. **Valuations of $J = P\Gamma^{-1}$**: For every prime $\mathfrak{p} \mid p$ of $\mathcal{O}_F$,
   $$v_\mathfrak{p}(J) = \begin{cases} \frac{1}{2}e_p v_p(a) - 1 & p \mid a, \\ -1 & p \mid b \text{ (where } e_p = 1\text{)}, \\ 0 & p \nmid ab. \end{cases}$$
   Because $e_p$ depends only on $p$, $v_\mathfrak{p}(J)$ is constant over primes above $p$. For odd $p \mid a$ with $e_p = 2$, $v_p(a)$ is odd so $v_\mathfrak{p}(J) = v_p(a) - 1$ is even, hence divisible by $e_p = 2$. Therefore the **unique** obstruction to $e_p \mid v_\mathfrak{p}(J)$ is $p = 2 \mid a$ with $e_2 = 2$ and $v_2(a)$ even (subcases D1, D2b, E2b), where $v_{\mathfrak{p}_2}(J) = v_2(a) - 1$ is odd.
2. **Rational multiplier $r$**: Defining $r \in \mathbb{Q}_{>0}$ by $v_p(r) = \lceil v_\mathfrak{p}(J)/e_p \rceil = -\lfloor -v_\mathfrak{p}(J)/e_p \rfloor$ (rounding **up** at $2$, matching `check.py:37`), we have $(r)\mathcal{O}_F \subseteq J$ with
   $$[J : (r)\mathcal{O}_F] = \frac{N((r))}{N(J)} = \frac{r^2 N(\Gamma)}{|a|} \in \{1, 2\},$$
   and $[J : (r)\mathcal{O}_F] = 2$ iff we are in subcases D1, D2b, or E2b (in which case $(r) = \mathfrak{p}_2 J$). Rounding down at $2$ breaks containment $(r) \subseteq J$ and map integrality (NC5).
3. **Trace dual and level-one map $\psi_1$**: Under the unnormalized trace pairing $\operatorname{Tr}_{F/\mathbb{Q}}(xy)$ (`rounds/092/Dual.txt:25-37`, `64-qwitt-slopes.md:55-59`), $\mathcal{O}_F^\vee = \mathfrak{D}_F^{-1} = \frac{1}{\sqrt{\Delta}}\mathcal{O}_F$ for every quadratic field (checked directly on the $\mathbb{Z}$-basis $\{1, \omega\}$ in both $D_{\mathrm{sf}} \equiv 1$ and $2, 3 \pmod 4$), so $\Gamma^* = \frac{1}{\sqrt{\Delta}}\Gamma^{-1}$, with sum-of-embeddings squared covolume $\operatorname{covol}(\Gamma^*)^2 = (N(\Gamma)^2|\Delta|)^{-1}$. Defining the $F$-linear map $\psi_1 : C_F \to \Gamma^*_F$ by $\psi_1(f) = r/\sqrt{\Delta}$ gives
   $$\psi_1(C) = P^{-1}\frac{r}{\sqrt{\Delta}} = \frac{(r)P^{-1}}{\sqrt{\Delta}} \subseteq \frac{\Gamma^{-1}}{\sqrt{\Delta}} = \Gamma^*,$$
   with $[\Gamma^* : \psi_1(C)] = [J : (r)] \in \{1, 2\}$. Moreover, $\psi_1$ is **primitive at every rational prime $p$** ($\psi_1(C) \not\subseteq p\Gamma^*$, so $\|\psi_1\|_p = 1$ for all $p < \infty$): even when $[J:(r)] = 2$, $\psi_1(C) = \mathfrak{p}_2\Gamma^* \not\subseteq \mathfrak{p}_2^2\Gamma^* = 2\Gamma^*$.
4. **Archimedean operator norm & cost**: At both embeddings $\sigma : F \hookrightarrow \mathbb{C}$, the component operator norm is
   $$\|\psi_1\|_\sigma = \frac{|r/\sqrt{\Delta}|}{\|f\|_\sigma} = \frac{r/\sqrt{|\Delta|}}{\sqrt{|a|}\exp(-h)} = \exp(h - R - \delta)\sqrt{[J:(r)]}.$$
   Because $\|\psi_1\|_{\sigma_1} = \|\psi_1\|_{\sigma_2}$, the real restriction-of-scalars map $\psi_{1,\mathbb{R}} : C_{\mathbb{R}} \to \Gamma^*_{\mathbb{R}}$ in the IR65 sum-of-squares metric (`67-qwitt-planes.md:15,260`) is an exact homothety with $\|\psi_1\|_\infty = \|\psi_1\|_\sigma$. Since all finite norms are $1$,
   $$\mathcal{L}(\psi_1) = h - R - \delta + \frac{1}{2}\log[J:(r)] \in \left\{h - R - \delta,\; h - R - \delta + \frac{1}{2}\log 2\right\}.$$
   The lower bound $\mathcal{L}(\psi) \ge h - R - \delta$ is IR65 Theorem 3 (15) (`67-qwitt-planes.md:262-266`) at $k = bN/m = 1$.
5. **Class-group independence and optimality sharpness**: Because $J = P\Gamma^{-1}$ cancels all non-principal odd ramified primes, the construction succeeds regardless of class number $h_F$. Across 9 exact witnesses in `Reciprocal.py`:
   - Non-principal $P, \Gamma$ with $[J:(r)] = 1$: imaginary $(-3, 2, 5)$ ($\Delta = -15, h_F = 2$) and real $(2, 7, 30)$ ($\Delta = 60, h_F = 2$, proved non-principal by $x^2 - 15y^2 \not\equiv \pm 2 \pmod 5$).
   - Odd class number $h_F = 3$: $(-1, 6, 23)$ ($\Delta = -23$, split primes above $2, 3$ non-principal while $\mathfrak{v} = \mathfrak{p}_2\mathfrak{p}_3$ is principal).
   - **Sharpness of $+\frac{1}{2}\log 2$**: For imaginary $(-4, 7, 24)$ ($\Delta = -24, h_F = 2$) and $(-28, 9, 8)$ ($\Delta = -56, h_F = 4$, both $P$ and $J$ non-principal), exact Gauss reduction on $J$ proves $\min_{\lambda \in J \setminus \{0\}} [J : (\lambda)] = 2$, so **every** nonzero $F$-linear level-1 map has $\mathcal{L}(\phi) \ge h - R - \delta + \frac{1}{2}\log 2$.
   - Conversely, when $\mathfrak{p}_2$ is principal and balanced—imaginary $(-4, 3, 8)$ ($\Delta = -8$, $\lambda = \sqrt{-2}/3$) or real $(4, 1, 8)$ ($\Delta = 8$, $\lambda = \sqrt{2}$)—a non-rational multiplier attains $h - R - \delta$; whereas on real $(12, 1, 16)$ ($\Delta = 12, h_F = 1$, $\mathfrak{p}_2 = (1+\sqrt{3})$), every generator $\pm(1+\sqrt{3})(2+\sqrt{3})^k$ of $J$ has $\max(|\sigma_1|, |\sigma_2|) \ge 1 + \sqrt{3} > 2 = r$, so the rational multiplier beats every principal generator.
6. **Dyadic primitive-top lift (`Reciprocal.md:12,30`)**: For $N = 2^j$ ($j \ge 1$), weight $b = 1$, and **primitive top** conductor $m = N = 2^j$ (so $k = bN/m = 1$), the cyclotomic codifferent satisfies $O_{2^j}^* = 2^{-(j-1)} O_{2^j}$, hence $N O_N^* = 2 O_{2^j} = (1 - \zeta_2) O_{2^j}$ (verified by exact trace-matrix inversion for $j = 1, 2, 3, 4$). Multiplying $\psi_1$ by $1 - \zeta_2 = 2$ on the top component $m = 2^j$ (and $0$ on $m < 2^j$) yields an integral map into $\mathscr{D}_{2^j}$ by the pure projection test of IR65 §9 (`67-qwitt-planes.md:302-306`, `rounds/090/Lift.md:13-17`). Its $1/\sqrt{N}$ Parseval factors cancel, multiplying $\|\cdot\|_\infty$ by $2$, while remaining primitive at $2$ even when $[J:(r)] = 2$ ($2\mathfrak{p}_2\Gamma^* \not\subseteq 4\Gamma^*$). Thus it adds **at most $\log 2$** (in fact exactly $\log 2$ for $j \ge 1$, matching IR65 (16)'s lower allowance $\beta(2^j) = \log 2$, and $0$ for $j = 0$). **Clarification**: this $+\log 2$ bound applies specifically to the pure **primitive-top** ($m = N = 2^j$, $k = 1$) comparison named in `Reciprocal.md:12,30`; lower conductors $m = 2^{r'} < N$ have $k = 2^{j-r'} \ge 2$ and incur $(k-1)h$ plus $(1-\eta_2)(j-r')\log 2$ in IR65 (15)–(16).

**Audit verdict for `Reciprocal.md`**: Every claim verified (modulo upstream IR65 Theorem 3 / §9). Exact reproduction of `check.txt:1` (`[14036, 1300, 10993, 1007]`, total $27{,}336$).

---

## Part 2: Analysis of `rounds/091/Equivalence.md`

### 2.1 Logical Structure, Quantifiers, and Non-Circularity (`Equivalence.md:3-11`)

Let the three universal-in-$\varepsilon$ statements be:
- **(1) Rational $abc$**: $\forall \varepsilon > 0,\; \exists K_1(\varepsilon) \in \mathbb{R},\; \forall (A, B, C) \in \mathbb{Z}_{>0}^3$ with $A + B = C, \gcd(A, B) = 1$:
  $$\log C \le \log\operatorname{rad}(ABC) + \varepsilon \log C + K_1(\varepsilon).$$
  (For $0 < \varepsilon < 1$, dividing by $1 - \varepsilon$ shows exact equivalence with standard $C \le K'(\varepsilon') \operatorname{rad}(ABC)^{1 + \varepsilon'}$ via $\varepsilon' = \varepsilon/(1-\varepsilon)$; for $\varepsilon \ge 1$ the inequality is trivial.)
- **(2) Uniform IR65 on all reciprocal quadratic points**: $\forall \varepsilon > 0,\; \exists K_2(\varepsilon)$ (independent of $F$), $\forall$ reciprocal quadratic $x$: there exists a nonzero rational-order-linear IR65 map $\psi$ with $\mathcal{L}(\psi) \le \varepsilon h + K_2(\varepsilon)$ (equivalently at $(N, b) = (1, 1)$, or at any prescribed dyadic level $(2^j, 1)$, or allowing arbitrary $(N, b) \in \mathbb{Z}_{\ge 1}^2$).
- **(3) Restricted to the $abc$ imaginary quadratic family**: Same cost assertion restricted to $y = ((A-B) + 2\sqrt{-AB})^2/C^2$ for coprime positive $A + B = C$ with $A \neq B$.
- **(3-IR64) Ordinary IR64 variant on subfamily (3)**: Same cost assertion for ordinary IR64 maps at level $1$, or equivalently at **some** level $N \ge 1$ with full primitive support (allowing arbitrary ordinary finite scalar extensions).

**Non-circularity check**: Every step of $(1) \implies (2) \implies (3) \implies (1)$ and $(1) \implies (3\text{-IR64}) \implies (1)$ is purely elementary number theory plus the unconditional lower/upper inequalities of `Reciprocal.md`, `Separation.md` (1), IR65 (15), and IR64 (5). Neither side is proved; no Diophantine inequality is assumed.

### 2.2 From Triples to Points: $(3) \implies (1)$ and $(3\text{-IR64}) \implies (1)$ (`Equivalence.md:13-24`)

Given coprime positive $A + B = C$ with $A \neq B$, let $x = ((A-B) + 2\sqrt{-AB})/C$ and $y = x^2$.
- Since $(A-B)^2 + 4AB = C^2$ (`formal/ReciprocalCount.lean:41`), $x\bar{x} = 1$, so $\bar{x} = x^{-1}$ and $\bar{y} = y^{-1}$.
- Because $A, B > 0$ and $A \neq B$, $y = \frac{(A-B)^2 - 4AB + 4(A-B)\sqrt{-AB}}{C^2}$ has nonzero imaginary part, so $y$ is genuinely quadratic and generates $F = \mathbb{Q}(\sqrt{-AB}) = \mathbb{Q}(\sqrt{-d})$ where $d = \operatorname{sf}(AB) = \operatorname{sf}(A)\operatorname{sf}(B)$.
- Direct identities:
  $$y + y^{-1} - 2 = (x - x^{-1})^2 = -\frac{16AB}{C^2}, \qquad y + y^{-1} + 2 = (x + x^{-1})^2 = \frac{4(A-B)^2}{C^2}$$
  (`formal/ReciprocalCount.lean:42`). Putting $g = \gcd(16, C^2) \in \{1, 4, 16\}$, $a = -16AB/g$, $b = C^2/g$, and $c = a + 4b = 4(A-B)^2/g$:
  - $\gcd(a, b) = \gcd(16AB, C^2)/g = \gcd(16, C^2)/g = 1$ since $\gcd(AB, C) = 1$.
  - $c$ is a nonzero integer square in all three $g$-cases: $g = 1 \implies (2(A-B))^2$; $g = 4 \implies (A-B)^2$; $g = 16 \implies 4 \mid C$, so $A, B$ are both odd, hence $2 \mid (A-B)$ and $c = ((A-B)/2)^2$.
  - (Replacing $16$ by $4$ fails immediately: on $(1, 2, 3)$, $c_{\mathrm{mut}} = 28$ is not a square; `rounds/091/Status.md:6`, `check.py:108`, NC4.)
- Because $ac < 0$, $|y| = |y^{-1}| = 1$, so $h = \frac{1}{2}\log b = \log C - \frac{1}{2}\log g \ge 0$ (even at the smallest triple $(1, 3, 4)$ where $g = 16, b = 1, h = 0$).
- At every odd prime $p$, $p \mid ABC \iff p \mid ab$ (since $\gcd(a, b) = 1$ and $c$ is a square, $\operatorname{sf}(c) = 1$), contributing $\log p$ to $R + \delta$, and no odd prime outside $ABC$ contributes.
- **Exact 6-subcase 2-adic classification** (since $A + B = C$ guarantees $2 \mid ABC$, so $v_2(\operatorname{rad}(ABC)^2) = 2$):

| Subcase | Condition on $(A, B, C)$ | $g$ | $-d \bmod 4$ | $e_2$ | $v_2(\Delta)$ | $v_2(N\Gamma)$ | $T_2 / \log 2$ | $\text{ratio}_2$ | Shift $(h-R-\delta)-(\log C-\log\operatorname{rad})$ | $c_2$ ($z = c_2/\operatorname{rad}$) | $\|z\|_1 / e^{-R-\delta}$ | Triple count ($76{,}114$) |
|---|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1a | $v_2(C) = 1$ | $4$ | $3$ | $2$ | $2$ | $1$ | $3/2$ | $2$ | $-\frac{3}{2}\log 2$ | $1$ | $2$ | $12{,}632$ |
| 1b(i) | $v_2(C) = 2$ | $16$ | $1$ | $1$ | $0$ | $0$ | $0$ | $1/4$ | $-\log 2$ | $2$ | $\sqrt{2}$ | $6{,}402$ |
| 1b(ii) | $v_2(C) \ge 3$ | $16$ | $1$ | $1$ | $0$ | $2$ | $1$ | $1$ | $-2\log 2$ | $1$ | $\sqrt{2}$ | $6{,}380$ |
| 2a | $C$ odd, $v_2(AB)$ odd | $1$ | $2 \mid d$ | $2$ | $3$ | $1$ | $2$ | $4$ | $-\log 2$ | $1/2$ | $\sqrt{2}$ | $33{,}764$ |
| 2b-1 | $C$ odd, $v_2(AB)$ even, $d \equiv 1$ | $1$ | $3$ | $2$ | $2$ | $1$ | $3/2$ | $2$ | $-\frac{1}{2}\log 2$ | $1$ | $2$ | $8{,}458$ |
| 2b-3 | $C$ odd, $v_2(AB)$ even, $d \equiv 3$ | $1$ | $1$ | $1$ | $0$ | $2$ | $1$ | $1$ | $0$ | $1$ | $\sqrt{2}$ | $8{,}478$ |

This sharpens `Equivalence.md:20` ("between zero and $(5/2)\log 2$") to the exact set $T_2 \in \{0, \log 2, \frac{3}{2}\log 2, 2\log 2\}$ (since $v_2(N\Gamma) = 2$ requires $e_2 = 1$, forcing $v_2(\Delta) = 0$) and pins down the exact discrepancy:
$$-2\log 2 \le (h - R - \delta) - (\log C - \log\operatorname{rad}(ABC)) \le 0.$$

- **Lower bounds**:
  - For IR65 at any $(N, b)$ and nonzero component $m \mid N$: IR65 (15) (`67-qwitt-planes.md:265`) gives $\mathcal{L}(\psi) \ge k h - R - \delta \ge h - R - \delta$ because $k = bN/m \ge 1$ and $h \ge 0$.
  - For ordinary IR64 at any level $N$ with full primitive support ($s = N$) over any finite extension $E$: IR64 (5) (`66-qwitt-rank.md:50-55,218`) gives $\mathcal{L}(\psi) \ge h - B_F + \frac{1}{2}\log d_0 \ge h - R - \delta$ since $d_0 \ge 1$.
- Hence if $\mathcal{L}(\psi) \le \varepsilon h + K_3(\varepsilon)$, then $\log C - \log\operatorname{rad}(ABC) - 2\log 2 \le \varepsilon h + K_3(\varepsilon) \le \varepsilon \log C + K_3(\varepsilon)$ for all coprime $A + B = C$ with $A \neq B$. The sole omitted coprime triple with $A = B$ is $(1, 1, 2)$, where $\log 2 - \log 2 = 0$. This proves $(3)_\varepsilon \implies (1)_\varepsilon$ and $(3\text{-IR64})_\varepsilon \implies (1)_\varepsilon$ with the **same** $\varepsilon$ and explicit $K_1(\varepsilon) = \max(0, K_3(\varepsilon) + 2\log 2)$.

### 2.3 From Rational $abc$ Back to the Whole Locus: $(1) \implies (2) \implies (3)$ (`Equivalence.md:26-32`)

For any valid reciprocal parameter $(a, b)$ with $c = a + 4b$ and $M = \max(|a|, b)$:
1. Set $g_0 = \gcd(|a|, 4b, |c|) = \gcd(|a|, 4) \in \{1, 2, 4\}$ and $(u, v, w) = (a/g_0, 4b/g_0, c/g_0)$. Then $u + v = w$ with nonzero pairwise coprime integers.
2. Rearranging signs gives coprime positive $A + B = C$:
   - $a > 0$: $(A, B, C) = (u, v, w)$; $\frac{1}{4}M < C \le 5M$ (upper equality at $(1, 1, 5)$).
   - $-4b < a < 0$: $(A, B, C) = (-u, w, v)$; $\frac{1}{4}M < C \le 4M$.
   - $a < -4b < 0$: $(A, B, C) = (v, -w, -u)$; $\frac{1}{4}M \le C \le M$ (lower equality at $(-8, 1, -4)$).
   Thus $\frac{1}{4}M \le C \le 5M$ and $|c| \le 5M$ globally (with $(-8, 1, -4)$, $(-2, 1, 2)$, $(4, 1, 8)$ mapping to $(1, 1, 2)$, which Statement (1) includes).
3. Writing $|c| = s t^2$ ($s = \operatorname{sf}(c)$), $\operatorname{rad}(|c|) = \operatorname{rad}(st) \le st = \sqrt{|c|\operatorname{sf}(c)}$, and since $ABC \mid 4|abc|$, $\operatorname{rad}(ABC) \le 2\operatorname{rad}(|ab|)\operatorname{rad}(|c|) \le 2\sqrt{5}\,\operatorname{rad}(|ab|)\sqrt{M\operatorname{sf}(c)}$.
4. Applying Statement (1) with $\varepsilon/2$ (note the factor of $2$, matching `formal/ReciprocalCount.lean:43-47`):
   $$\log M - \log 4 \le \log C \le \log(2\sqrt{5}) + \log\operatorname{rad}(|ab|) + \frac{1}{2}\log M + \frac{1}{2}\log\operatorname{sf}(c) + \frac{\varepsilon}{2}(\log M + \log 5) + K_1(\varepsilon/2).$$
   Subtracting $\frac{1}{2}\log M$ and substituting $h - \log\phi \le \frac{1}{2}\log M < h + \log 2$ and $\log\operatorname{rad}(|ab|) + \frac{1}{2}\log\operatorname{sf}(c) \le R + \delta$ (from $\rho_2 \ge 1$) gives
   $$h - R - \delta \le \varepsilon h + \log\phi + \log(8\sqrt{5}) + \varepsilon\log(2\sqrt{5}) + K_1(\varepsilon/2),$$
   with constant strictly independent of $F$. Adding the balanced IR65 construction of `Reciprocal.md` (overhead $\le \frac{1}{2}\log 2$ at level $1$, or $\le \frac{3}{2}\log 2$ at any prescribed dyadic level $2^j$, weight $1$) proves $(1)_{\varepsilon/2} \implies (2)_\varepsilon \implies (3)_\varepsilon$.

### 2.4 Ordinary IR64 Sufficiency on the Triple Family: $(1) \implies (3\text{-IR64})$ (`Equivalence.md:34-40`)

At every odd prime $p$, $m_0 := \operatorname{rad}(ABC)/d \in \mathbb{Z}_{>0}$ satisfies $v_\mathfrak{p}((\sqrt{-d})\cdot m_0) = v_\mathfrak{p}(\Gamma)$ (for $p \mid d$, $e_p = 2$, $v_\mathfrak{p}(\sqrt{-d}) = 1$ and $p \nmid m_0$; for $p \mid ABC, p \nmid d$, $e_p = 1$, $v_\mathfrak{p}(\sqrt{-d}) = 0$ and $p \parallel m_0$). Crucially, inverting this generator together with $\sqrt{\Delta}$ yields a **rational number**, because $\sqrt{\Delta}\sqrt{-d} = -d$ (if $-d \equiv 1 \pmod 4$) or $-2d$ (if $-d \equiv 2, 3 \pmod 4$):
$$z_0 = \frac{1}{\sqrt{\Delta}\sqrt{-d}\,m_0} \in \left\{-\frac{1}{\operatorname{rad}(ABC)},\; -\frac{1}{2\operatorname{rad}(ABC)}\right\} \subset \mathbb{Q}^\times.$$
Adjusting by the exact 2-adic factor $c_2 \in \{1/2, 1, 2\}$ in the 6-subcase table above produces $z = c_2/\operatorname{rad}(ABC) \in \Gamma^* \cap \mathbb{Q}$ (primitive in $\Gamma^* \cap \mathbb{Q}$, i.e., $z/2 \notin \Gamma^*$) with exact sum-metric length
$$\|z\|_1 = \sqrt{2}|z| \in \left\{\sqrt{2}\exp(-R-\delta),\; 2\exp(-R-\delta)\right\}.$$
(By `IR62 Lemma 2`, `64-qwitt-slopes.md:137`, every nonzero vector of $\Gamma^*$ has $\|v\|_1 \ge \sqrt{2}\exp(-R-\delta)$, so $z$ attains the exact Minkowski/AM-GM shortest length in 4 of the 6 subcases.) By `Separation.md` (1), mapping $C$ to the rational line $\mathbb{Q} z \subset \Gamma^*$ at level $1$ costs $L \le h + \log\|z\|_1 \le h - R - \delta + \log 2$, which combined with $(1)$ proves $(3\text{-IR64})$ at level $1$ (hence also existentially at arbitrary levels with full primitive support).

**Scope warning**: Do not misread `Equivalence.md:11` as claiming every *prescribed* level $N$ admits the naive lift $z \otimes 1 \in \mathscr{D}_N$; for $F = \mathbb{Q}, \Gamma = (3), N = 3$, $t_3(\tau_1(3)) = (3^3 + 2\cdot 3)/3 = 11 \not\equiv 0 \pmod 3$, so $\frac{1}{3}\otimes 1 \notin \mathscr{D}_3$ (NC6b).

**Audit verdict for `Equivalence.md`**: Every claim verified (modulo IR65 (15), IR64 (5), and `Separation.md` (1)). Exact reproduction of `check.txt:5` ($76{,}114$ triples and all 6 `(g, ratio2)` counts).

---

## Part 3: Analysis of `rounds/091/Separation.md` (and `Barrier.md` Cross-Check)

### 3.1 Optimal Ordinary Level-One and Multi-Level Cost Bounds (`Separation.md:3-9`)

Let $F$ be quadratic, $\Gamma$ a nonzero integral ideal, $\lambda = \lambda_1(\Gamma^*)$ the shortest Euclidean length of $\Gamma^*$ in the sum-of-embeddings metric (`64-qwitt-slopes.md:48-49`), and $T$ a Hermitian line of degree $h$ over a number field $E$.

1. **Cost identity**: For any nonzero $E$-linear map $\psi : T_E \to \Gamma^* \otimes_{\mathbb{Z}} E$ with saturated image line $W_{\mathcal{O}_E} = \psi(T_E) \cap (\Gamma^* \otimes_{\mathbb{Z}} \mathcal{O}_E)$, the product of local operator norms (`66-qwitt-rank.md:188-191`) compares the Arakelov degrees of $T$ and $W_{\mathcal{O}_E}$ via any nonzero section $s \in T_E$:
   $$\mathcal{L}(\psi) = \widehat{\deg}_E(T) - \widehat{\deg}_E(W_{\mathcal{O}_E}) = h - \widehat{\deg}_E(W_{\mathcal{O}_E}).$$
2. **Upper bound $L \le h + \log \lambda$**: A shortest nonzero vector $v \in \Gamma^*$ is primitive, so $\mathbb{Z} v \subset \Gamma^*$ is saturated of degree $-\log\lambda$. Extending scalars to $E$ preserves saturation and normalized degree (`64-qwitt-slopes.md:127`), so any nonzero isomorphism $T_E \xrightarrow{\sim} E(v \otimes 1)$ achieves $\mathcal{L}(\psi) = h + \log\lambda$.
3. **Lower bound $L \ge h + \log\lambda - \frac{1}{2}\log(2/\sqrt{3})$**: By invariance of maximum slope under ordinary finite scalar extension (`IR62 Lemma 1`, `64-qwitt-slopes.md:118-127`), $\widehat{\deg}_E(W_{\mathcal{O}_E}) \le \mu_{\max}(\Gamma^* \otimes \mathcal{O}_E) = \mu_{\max}(\Gamma^*)$. Since $\operatorname{rank}_{\mathbb{Z}}(\Gamma^*) = 2$,
   $$\mu_{\max}(\Gamma^*) = \max\left(-\log\lambda,\; -\frac{1}{2}\log\operatorname{covol}(\Gamma^*)\right).$$
   Extending a primitive shortest vector $v_1$ ($\|v_1\| = \lambda$) to a $\mathbb{Z}$-basis $\{v_1, v_2\}$ and subtracting an integer multiple of $v_1$ gives $v_2'$ with $\|v_2'^\parallel\| \le \lambda/2$ and $\|v_2'\| \ge \lambda$, hence $\|v_2'^\perp\| \ge \frac{\sqrt{3}}{2}\lambda$ and $\operatorname{covol}(\Gamma^*) = \|v_1\|\|v_2'^\perp\| \ge \frac{\sqrt{3}}{2}\lambda^2$ (Hermite's constant $\gamma_2 = 2/\sqrt{3}$). Taking $-\frac{1}{2}\log$ yields $\mu_{\max}(\Gamma^*) \le -\log\lambda + \frac{1}{2}\log(2/\sqrt{3})$, proving `Separation.md` (1).
4. **Multi-level and partial support**: For any nonzero $E$-linear $\psi : T_E \to \mathscr{D}_N \otimes E$ with primitive weight fraction $\rho = s/N > 0$, IR64 (9) (`66-qwitt-rank.md:196-198`) extracts a nonzero $\psi_0 : T_E \to \Gamma^* \otimes E$ with $\mathcal{L}(\psi_0) \le \mathcal{L}(\psi) + \frac{1}{2}\log(1/\rho)$. Applying the level-1 lower bound to $\psi_0$ yields
   $$\mathcal{L}(\psi) \ge h + \log\lambda - \frac{1}{2}\log(2/\sqrt{3}) - \frac{1}{2}\log(1/\rho).$$

### 3.2 Growing-Gap Family and Exact Lattice Minimum (`Separation.md:11-26`)

Let $n \ge 3$ be odd with both $n$ and $n + 2$ squarefree, and set $a = -n$, $b = (n+1)/2$, $c = a + 4b = n + 2$.
1. **Discriminant and ideals**: Since $n$ is odd, $\gcd(n, n+2) = 1$, so $n(n+2)$ is squarefree; moreover $n(n+2) \equiv 3 \pmod 4$, hence $\Delta = -n(n+2) \equiv 1 \pmod 4$ is the fundamental discriminant of the imaginary quadratic field $F = \mathbb{Q}(\sqrt{-n(n+2)})$. Since $\gcd(b, n) = \gcd(b, n+2) = 1$, all primes of $b$ are unramified in $F$, while every prime $p \mid n$ is odd and ramified. Hence $P^2 = (n)$, $\Gamma = P \cdot (\operatorname{rad} b)$, $R = \frac{1}{2}\log n + \log\operatorname{rad} b$, $J = P\Gamma^{-1} = (\operatorname{rad} b)^{-1}$ (so $[J:(r)] = 1$ with $r = 1/\operatorname{rad} b$), and
   $$\Gamma^* = \frac{P^{-1}}{(\operatorname{rad} b)\sqrt{\Delta}} = \frac{P}{n(\operatorname{rad} b)\sqrt{\Delta}}.$$
2. **Exact membership in $P$**: Every $\alpha \in \mathcal{O}_F$ has the form $\alpha = (s + t\sqrt{\Delta})/2$ with $s, t \in \mathbb{Z}$, $s \equiv t \pmod 2$. For each odd prime $p \mid n$ with $(p) = \mathfrak{p}^2$, $2$ is a $\mathfrak{p}$-unit and $\sqrt{\Delta} \in \mathfrak{p}$, so $\alpha \in \mathfrak{p} \iff p \mid s$. Since $n$ is squarefree, $\alpha \in P \iff n \mid s$.
3. **Exact shortest vector**: In the sum-of-embeddings metric, $\|\alpha\|_1^2 = 2\bigl|\frac{s + it\sqrt{n(n+2)}}{2}\bigr|^2 = \frac{s^2 + n(n+2)t^2}{2}$. Putting $s = kn$ ($k \equiv t \pmod 2$ since $n$ is odd):
   - $t = 0, k \neq 0 \implies |k| \ge 2 \implies \|\alpha\|_1^2 \ge 2n^2$ (attained at $\alpha = \pm n$).
   - $t \neq 0$ even $\implies |t| \ge 2 \implies \|\alpha\|_1^2 \ge 2n(n+2) > 2n^2$.
   - $t$ odd $\implies |t| \ge 1, |k| \ge 1 \implies \|\alpha\|_1^2 = \frac{n}{2}(k^2 n + (n+2)t^2) \ge n(n+1)$ (attained at $\frac{\pm n \pm \sqrt{\Delta}}{2}$).
   Since $2n^2 - n(n+1) = n(n-1) > 0$ for $n \ge 3$, $\lambda_1(P)^2 = n(n+1)$, hence
   $$\lambda^2 = \lambda_1(\Gamma^*)^2 = \frac{n(n+1)}{n^2 (\operatorname{rad} b)^2 |\Delta|} = \frac{n+1}{n (\operatorname{rad} b)^2 |\Delta|}, \qquad \log\lambda = -R - \delta + \frac{1}{2}\log(n+1).$$
4. **Height-scale gap and negative signed costs**: Here $h = \frac{1}{2}\log b = \frac{1}{2}\log(n+1) - \frac{1}{2}\log 2$, IR65 level-1 cost is exactly $h - R - \delta$, while any ordinary full-support IR64 map costs at least
   $$L \ge (h - R - \delta) + \frac{1}{2}\log(n+1) - \frac{1}{2}\log(2/\sqrt{3}) = (h - R - \delta) + h + \frac{1}{4}\log 3.$$
   Thus the gap exceeds $h + \frac{1}{4}\log 3$, while $L_{\mathrm{IR64,1}} = h + \log\lambda = \frac{1}{2}\log\bigl(\frac{(n+1)^2}{2n^2(n+2)(\operatorname{rad}b)^2}\bigr) < 0$ for all $n \ge 3$ (verified via exact Gauss reduction on all $963$ pairs $3 \le n < 3000$, matching `check.txt:2`, without `check.py:51`'s truncated box).
5. **Infinitude sieve (`Separation.md:24`)**: Among the $\frac{1}{2}X - O(1)$ odd integers $n \in [3, X]$, each odd prime $p \le \sqrt{X+2}$ eliminates at most two residue classes mod $2p^2$ ($n \equiv p^2$ and $n \equiv p^2 - 2$), i.e., at most $2(\frac{X}{2p^2} + 1) = \frac{X}{p^2} + 2$ candidates. Telescoping $(2k+1)^{-2} < \frac{1}{2}(\frac{1}{2k-1} - \frac{1}{2k+1})$ for $k \ge 2$ gives $\sum_{\text{odd } j \ge 3} j^{-2} < \frac{1}{9} + \frac{1}{6} = \frac{5}{18}$, leaving at least $(\frac{1}{2} - \frac{5}{18})X - O(\sqrt{X}) = \frac{2}{9}X - O(\sqrt{X})$ valid $n \le X$ (verified up to $X = 50{,}000$: $16{,}143$ survivors vs. lower bound $10{,}662$).
6. **Cross-check with `rounds/092/Barrier.md:7-30`**: While `Separation.md` only exhibits negative signed costs with a growing gap, `Barrier.md` applies `Separation.md` (1) to the real quadratic family $a = 4G^3, b = 1, c = 4(G^3+1)$ ($G = (36s^3+9s+1)/2$, odd $s \ge 1$) with $4(G^3+1) = 3(G+1)(1+3s^2)(12s^2+1)^2$, yielding $L \ge h/9 + \frac{1}{2}\log\rho - O(1)$ and disproving uniform sublinear full-support ordinary IR64 cost on the full reciprocal locus (verified for 50 odd $s \in [1, 99]$ plus full HNF/Gauss check at $s = 1, 3$). This confirms why `Equivalence.md:11` restricts ordinary IR64 equivalence strictly to subfamily (3).

**Audit verdict for `Separation.md`**: Every claim verified (modulo IR62 Lemma 1 descent and IR64 (9) extraction). Exact reproduction of `check.txt:2` ($963$ pairs).
