# Analysis of `rounds/088/Unit.md`, Super-Polylogarithmic Obstruction for All Non-CM Quadratic Enlargements, and Unit-Escape Analysis

- **Companion Exact Script:** `studies/NonCM/NonCM.py` (stdlib-only, zero floats, 19 positive checks + 6 deliberate failing negative controls)
- **Epistemic Scope:** Every proof below is a **local conditional deduction** (pending independent review) built explicitly on the cited read-only `the source notes` inputs; no P0 proof or independent review is claimed.

---

## Main claim

1. **Audit of `rounds/088/Unit.md` (Section 1):** Every mathematical step in `rounds/088/Unit.md:1-19` is **valid** conditional on its cited inputs from `rounds/088/Barrier.md:3,11-23`, `rounds/087/Projective.md:9-19`, and `IR61 §7` (`brox/f9579a49/research/independent/63-small-generators.md:232-245`). No hidden gap breaks the Galois-averaging argument over $H = \operatorname{Gal}(\Omega/M)$: constancy of $h \mapsto D_i(\sigma h)$ holds on **left** cosets $h H_i$ of $H_i = \operatorname{Gal}(\Omega / (M \cdot g_i L))$ even when $H_i$ is non-normal in $H$ (whereas right cosets fail; verified in `NonCM.py` B2 and NC2). We also identify three sharp refinements:
   - In `rounds/088/Unit.md:5`, the first term of $\min(c/b^2, \log(2)/(9b^4))$ is strictly redundant for all integers $b \ge 1$ because $c = \frac{1}{4}\log(3\sqrt{3}/2) > \frac{1}{3}\log 2 > \frac{1}{9}\log 2$ (exact integer proof: $3^{27} = 7{,}625{,}597{,}484{,}987 > 67{,}108{,}864 = 2^{26}$, and even $3^9 = 19{,}683 > 16{,}384 = 2^{14}$; `NonCM.py` A2).
   - Retaining $k = [K:\mathbb{Q}] \le b$, $m_i = [M \cdot g_i L : M] \le b$, the place-specific contribution $\eta_w$, and the exact Farey gap $\frac{1}{3b(3b-1)} > \frac{1}{9b^2}$ (`NonCM.py` A3) yields $D_i(\sigma) \le b k \eta_w$, $\log \overline{|t|} \le b k \eta_\infty \le b k \eta$, and unit forcing whenever $\eta < \min\!\left(\frac{c}{b^2}, \frac{\log 2}{3 b^2 k (3b-1)}\right)$.
   - `rounds/088/check.py:77-82` only tested cyclic shifts on `permutations(range(n))`; it did not test non-abelian $G$, non-normal $H_i \le H$, or nontrivial $k > 1$. `NonCM.py` (B1–B3) closes that verification gap directly.
2. **Extension to ALL Non-CM Quadratic Enlargements ($b = 2$, Section 2):** For $F_p = \mathbb{Q}[X]/(C_p - 3 S_p)$ with $p \equiv 11 \pmod{336}$ (`rounds/088/Barrier.md:3`, `rounds/087/Projective.md:5`), we **extend the super-polylogarithmic obstruction to every quadratic enlargement $L/F_p$ of arbitrary signature** (totally real $s = p$, CM $s = 0$, and **all** non-CM mixed signatures $(r_1, r_2) = (2s, p - s)$ with $1 \le s \le p - 1$):
   - **Theorem A (Subfield Rigidity):** Every mixed-signature quadratic extension $L/F_p$ has subfield lattice $\{\mathbb{Q}, F_p, L\}$ (forcing $k = 1$ in every step).
   - **Theorem B (Norm & Valuation Trichotomy):** Every tower presenting $L$ is either two-step $\mathbb{Q} \subsetneq F_p \subsetneq L$ (giving $r\eta \ge p c$) or single-step $\mathbb{Q} \subsetneq L = \mathbb{Q}(\theta)$ ($r = 2p$). In the single-step case:
     - $N_{L/F_p}(\theta) \notin \mathbb{Q} \implies \eta \ge c/2$, $r\eta \ge p c$ (linear in $p$, generalizing to $r\eta \ge p c$ for any single-step $L/F_p$ of degree $b$ with $N_{L/F_p}(\theta) \notin \mathbb{Q}$);
     - $N_{L/F_p}(\theta) = q \in \mathbb{Q}_{>0}$ with nonconstant valuation at some finite prime $\ell \implies$ inverse-tuple symmetry + $e(L/\mathbb{Q}) \in \{1, 2, 3, 4, 6\}$ gives valuation spread $\ge 1/3$, hence $\eta \ge \frac{\log 2}{6}$, $r\eta \ge \frac{p\log 2}{3}$ (linear in $p$);
     - $N_{L/F_p}(\theta) = q \in \mathbb{Q}_{>0}$ with constant finite valuations $\implies u := \theta^2/q = \theta/\iota(\theta) \in U_1(L/F_p) \subset \mathcal{O}_L^\times$ is a primitive non-torsion reciprocal unit ($\mathbb{Q}(u) = L$, $\operatorname{rank} U_1(L/F_p) = s$) with $2(p - s)$ conjugates on $|z| = 1$, $s$ positive real pairs $(\lambda_j, \lambda_j^{-1})$, and exact height $\eta = \frac{1}{2}\log \overline{|u|}$, $r\eta = p \log \overline{|u|}$.
   - **Theorem C (Elementary Vandermonde Bound, Large-$s$ Regime):** Using $V(u) = \prod_{0 \le a < b < N}(u^b - u^a) \in \mathcal{O}_L \setminus \{0\}$, exact pairwise cancellation $(\lambda^b - \lambda^a)(\lambda^{-a} - \lambda^{-b}) = (2\sinh((b-a)\eta_j))^2$, Hadamard $|V(z)| \le N^{N/2}$ on $|z| = 1$, and $2\sinh(1/5) < 1/2$, we obtain $r\eta > \frac{2p}{5}$ for $s \ge p/2$ and $r\eta > \frac{\log 2}{10} \frac{s}{\log(3p)}$ for $1 \le s < p/2$ (sharpening `rounds/087/Density.md:5-7`'s $\rho^4/\log(2/\rho)$ to $\rho/\log(2/\rho)$ for fixed $\rho = s/p > 0$).
   - **Theorem D (Self-Contained Confluent Vandermonde / Cantor–Straus Bound, Small-$s$ Regime):** Using Theorem A to show $\deg(u^q) = 2p$ for every integer $q \ge 1$ (eliminating all prime-divisibility exceptions), Hasse-derivative confluent Vandermonde determinant $\Delta = \det(W)$ with $\prod_{r=1}^m q_r^{kd} \mid \Delta$, Hadamard's bound, $q_r \ge r + 1$, and Rosser–Schoenfeld's $q_r \le 2 r \log(r + 2)$, we obtain for all $p \ge 11$ ($d = 2p \ge 22$):
     $$\log M(u) \ge \frac{1}{215}\left(\frac{\log\log(2p)}{\log(2p)}\right)^3 \implies r\eta \ge \frac{p}{s}\log M(u) \ge \frac{p}{215 s}\left(\frac{\log\log(2p)}{\log(2p)}\right)^3$$
     (sharpened to $1/4$ with Voutier 1996, and to $\log\lambda_L$ under Lehmer's conjecture).
   - **Theorem E (Unified Non-CM Quadratic Barrier):** Taking the geometric mean of Theorems C and D cancels $s$ identically, proving for **every** prime $p \equiv 11 \pmod{336}$, **every** quadratic extension $L/F_p$ of **any** signature ($0 \le s \le p$), and **every** tower presenting $L$ (allowing arbitrary non-integral generators and zero-cost cyclic steps):
     $$\max_i r_i \eta_i \;>\; \frac{1}{80}\,\frac{\sqrt{p}\,(\log\log(2p))^{3/2}}{(\log(2p))^2}$$
     (constant $1/11$ via Voutier 1996; $> \frac{1}{10}\sqrt{p/\log(3p)}$ under Lehmer's conjecture). The same lower bound holds for IR60's integral cost $\max_i r_i h_\square(\theta_i)$. Consequently, **no quadratic enlargement of $F_p$ — CM, totally real, or non-CM — can achieve polylogarithmic cost $O((\log p)^A)$ or reproduce `rounds/088/Escape.md`'s $O(\log p)$ / $O((\log p)^3)$ saving.**
3. **Explicit Algebraic/Unit Obstruction to Linear $\Omega(p)$ via Unit-Only Arguments (Section 3):**
   - On $F_p$ itself ($p \equiv 11 \pmod{336}$), $L_p = F_p(\sqrt{\alpha_p^2 - 4})$ ($s = 1$, signature $(2, p-1)$) admits a primitive Salem unit $u_p \in U_1(L_p/F_p)$ with **zero finite height** ($\eta_{\text{fin}}(u_p) = 0$, $\overline{|u_p|} \in (330/100, 331/100)$ for $p \in \{5, 7, 11, 13\}$; `NonCM.py` D1), explicitly breaking `rounds/088/Barrier.md:27-31`'s CM Kronecker/finite-place mechanism.
   - Over general totally real fields, explicit small-house non-CM quadratic units defeat every constant-threshold house barrier of `rounds/087/Barrier.md:28` ($\frac{\log 2}{2}$) and `rounds/087/Projective.md:5` ($c = \frac{1}{4}\log(3\sqrt{3}/2)$): Lehmer's quintic $K_5 \subset L_{10}$ ($s = 1$, $\eta(u_L) < 17/100 < c < \frac{\log 2}{2}$; `NonCM.py` D2) and its quadratic lift $K_{10} = \mathbb{Q}[w]/(P_L(w^2-2)) \subset L_{20}$ ($s = 2$, $P_L(w^2-2)$ irreducible via primes $3, 17$, $L(z^2)$ irreducible of degree $20$ despite splitting mod every prime, $\eta(u_2) = \frac{1}{2}\log\lambda_L < 82/1000 < \log\lambda_L$, attaining equality $M(u_2) = \overline{|u_2|}^s$; `NonCM.py` D3).
   - Asymptotically, Robinson (1962) supplies totally real integers in $[-2, 2 + \varepsilon]$ for arbitrarily small $\varepsilon > 0$, whose equilibrium distribution has $s \asymp p\eta$ and $\log M(u) \asymp p\eta^2$; balancing $\log M(u) = \Theta(1)$ sits precisely at $s \asymp \sqrt{p}$, $\eta \asymp 1/\sqrt{p}$, $r\eta \asymp \sqrt{p}$ — matching Theorem E up to logarithmic factors. Thus upgrading Theorem E from $\tilde{\Omega}(\sqrt{p})$ to linear $\Omega(p)$ cannot come from unit/signature constraints alone.

---

## 1. Analysis of `rounds/088/Unit.md`

### 1.1 Setup and Inherited Hypotheses (`rounds/088/Unit.md:3-7`)

`rounds/088/Unit.md:3` imports $(F, L, b, E/K, k, r, \theta_i)$ from `rounds/088/Barrier.md:3,11-23` while dropping the totally real / CM hypothesis on $L$:
- $F = F_p = \mathbb{Q}[X]/(f_p)$ with $f_p = C_p - 3 S_p$ and prime $p \equiv 11 \pmod{336}$ (`rounds/087/Barrier.md:3-7`, `rounds/087/Projective.md:5`, `rounds/088/Barrier.md:3`). $F_p$ is totally real of prime degree $p \ge 11$ (`rounds/087/Barrier.md:16-18`).
- $L \supseteq F$ is any finite extension of arbitrary signature with $b = [L:F]$.
- Any tower $\mathbb{Q} = F_0 \subsetneq \cdots \subsetneq F_m = L$ contains a noncyclic step $E/K$ ($E = K(\theta)$, $\theta \ne 0$) of relative degree $r = [E:K] \ge p$ whose relative normal closure is nonsolvable (`rounds/088/Barrier.md:3,21`, citing `rounds/087/Projective.md:17-19`).
  - **Check of $k = [K:\mathbb{Q}] \le b$ (`rounds/088/Barrier.md:21`):** Since $K \subset E \subset L$ and $[L:\mathbb{Q}] = bp$, we have $k p \le k r \le [L:E] r k = bp$, hence $k \le b$. **Verified.**
  - **Check of nontorsion ratio (`rounds/088/Barrier.md:23`, `rounds/088/Unit.md:7`):** If every ratio $\theta_i / \theta_j$ among the $r$ relative conjugates of $\theta$ over $K$ were a root of unity, then a common positive integer $N$ would satisfy $\theta_1^N = \dots = \theta_r^N$, forcing $\theta^N \in K^\times$ by Galois invariance; adjoining the roots of unity $\theta_i/\theta_j$ to $K$ gives an abelian extension over which $K(\theta_1, \dots, \theta_r)$ is Kummer radical, hence solvable, contradicting nonsolvability of the relative normal closure (`rounds/088/Barrier.md:21-23`). Thus at least one ratio $t = \theta_i/\theta_j$ is nontorsion. **Verified.**
- $\eta = h([\gamma\theta]_{\gamma : E \hookrightarrow \overline{\mathbb{Q}}\text{ over }K})$ is the IR61 relative projective height (`brox/f9579a49/research/independent/63-small-generators.md:35-36,69`), and $c = \frac{1}{4}\log(3\sqrt{3}/2)$ (`rounds/088/Unit.md:3`, `brox/f9579a49/research/independent/63-small-generators.md:243-244`).
- **Inherited ramification bound (`rounds/088/Barrier.md:11-17`):** Every ramification index of $F_p/\mathbb{Q}$ is $\le 3$. Specifically, local Hensel factorization over $\mathbb{Q}_\ell$ shows $e_v \le m_i$ even when $\ell$ divides $[\mathcal{O}_{F_p} : \mathbb{Z}[\alpha_p]]$ (`rounds/088/Barrier.md:11`). For odd $\ell$, $(4 - X^2) f_p' = (p(13 - X^2) - 3X) S_p + 3p f_p$ (`rounds/088/Barrier.md:15`) and $C_p^2 + (4 - X^2) S_p^2 = 4$ (`rounds/088/Barrier.md:13`) force $S_p(a) \ne 0$ at every root $a$ of $\bar{f}_p$ in $\overline{\mathbb{F}}_\ell$, so multiplicity $m$ forces the nonzero polynomial $q(X) = -p X^2 - 3X + 13p$ (of degree $\le 2$, nonzero even at $\ell = p$ or $\ell = 3$ since $p \ne 3$) to vanish to order $\ge m - 1$, giving $m \le 3$ (`rounds/088/Barrier.md:17`). At $\ell = 2$, $f_p \equiv (X + 1) S_p \pmod 2$; each pair $\{\zeta, \zeta^{-1}\}$ of nontrivial $p$-th roots of unity yields a double root of $S_p$, and since $p \ge 5$ is prime ($3 \nmid p$), $S_p(1) \equiv 1 \pmod 2$, so $X = 1$ is a simple root and every root has multiplicity $\le 2$ (stronger than $\le 3$; verified for $p \in \{11, 347\}$ in `NonCM.py` A5). **Verified (conditional input).**

### 1.2 Audit of the Relative Norm Step (`rounds/088/Unit.md:9`)

> **Claim (`rounds/088/Unit.md:9`):** Take a finite Galois closure $\Omega$ of $L/\mathbb{Q}$, $M$ the Galois closure of $F/\mathbb{Q}$, and $H = \operatorname{Gal}(\Omega/M)$. For $t = \theta_i/\theta_j$, $[M(t):M] \le b^2$, $h(N_{M(t)/M}(t)) \le b^2 \eta$, and if $\eta < c/b^2$ then $N_{M(t)/M}(t) = \pm 1$; in particular $\prod_{h \in H} h(t)$ has absolute value $1$ at every place.

**Line-by-line verification:**
1. **Totally real $M \subset \Omega$:** Since $F \subset L \subset \Omega$ and $\Omega/\mathbb{Q}$ is Galois, $\Omega$ contains the Galois closure $M$ of $F/\mathbb{Q}$, which is the compositum of all $\mathbb{Q}$-conjugates of $F$. Since $F$ is totally real, every embedding of $M$ into $\mathbb{C}$ maps every conjugate of $F$ into $\mathbb{R}$, so $M$ is totally real. **Verified.**
2. **Degree bound $[M(t) : M] \le b^2$:** For each $i \in \{1, \dots, r\}$, $\theta_i$ is a conjugate of $\theta$ over $K$, so there exists $g_i \in \operatorname{Gal}(\Omega/K)$ with $g_i(\theta) = \theta_i \in g_i(L)$. Since $F \subset L$, we have $g_i(F) \subset g_i(L)$ with $[g_i(L) : g_i(F)] = [L : F] = b$. Because $M$ is Galois over $\mathbb{Q}$ and contains $F$, $g_i(F) \subset M$. Hence $g_i(F) \subset M \cap g_i(L)$, giving
   $$[M(\theta_i) : M] \le [M \cdot g_i(L) : M] = [g_i(L) : M \cap g_i(L)] \le [g_i(L) : g_i(F)] = b.$$
   The same holds for $\theta_j$, so $M(t) \subset M(\theta_i) \cdot M(\theta_j)$ yields $d_t := [M(t) : M] \le [M(\theta_i):M][M(\theta_j):M] \le b^2$. **Verified.**
3. **Height bound $h(N_{M(t)/M}(t)) \le b^2 \eta$:** First, at every place $v \in M_\Omega$,
   $$\log\max(1, |\theta_i/\theta_j|_v) = \log\max(|\theta_i|_v, |\theta_j|_v) - \log|\theta_j|_v \le \log\max_{1 \le u \le r}|\theta_u|_v - \log|\theta_j|_v.$$
   Averaging with weights $n_v/[\Omega:\mathbb{Q}]$ and applying the product formula to $\theta_j \ne 0$ gives $h(t) \le \eta$ (`rounds/088/Barrier.md:23`). Second, $N_{M(t)/M}(t) = \prod_{\tau : M(t) \hookrightarrow \Omega\text{ over }M} \tau(t)$ is a product of $d_t$ $\mathbb{Q}$-conjugates of $t$. By subadditivity $h(\alpha\beta) \le h(\alpha) + h(\beta)$ and Galois invariance $h(\tau(t)) = h(t)$,
   $$h\big(N_{M(t)/M}(t)\big) \le d_t h(t) \le b^2 \eta.$$
   **Verified.**
4. **Totally real estimate forcing $N_{M(t)/M}(t) = \pm 1$:** Write $\nu = N_{M(t)/M}(t) \in M^\times$. Suppose $\nu \notin \{1, -1\}$. By `IR61 §7` (`brox/f9579a49/research/independent/63-small-generators.md:236-245`), for every real number $x \in \mathbb{R}$, inversion symmetry $x \leftrightarrow 1/x$ reduces $|x(x^2-1)|/\max(1,|x|)^4 \le \frac{2}{3\sqrt{3}}$ to $x \in [-1, 1]$, where it follows from the exact algebraic identity (`NonCM.py` A1)
   $$4 - 27 x^2 (x^2 - 1)^2 = (1 - 3x^2)^2 (4 - 3x^2) \ge 0 \qquad (x \in [-1, 1]).$$
   At every finite place $v \nmid \infty$ of $M$, the ultrametric inequality gives $|\nu(\nu^2 - 1)|_v \le \max(1, |\nu|_v)^3 \le \max(1, |\nu|_v)^4$. Since $\nu(\nu^2 - 1) \ne 0$ and $M$ is totally real ($\sum_{v \mid \infty} n_v = [M:\mathbb{Q}]$), the product formula gives $0 \le 4 h(\nu) - \log(3\sqrt{3}/2)$, so $h(\nu) \ge c = \frac{1}{4}\log(3\sqrt{3}/2)$. If $\eta < c/b^2$, then $h(\nu) \le b^2 \eta < c$, contradiction. Hence $\nu = \pm 1$. **Verified.**
5. **Full $H$-norm product:** Since $H = \operatorname{Gal}(\Omega/M)$ and $M \subset M(t) \subset \Omega$,
   $$\prod_{h \in H} h(t) = N_{\Omega/M}(t) = \big(N_{M(t)/M}(t)\big)^{[\Omega : M(t)]} = (\pm 1)^{[\Omega : M(t)]} \in \{1, -1\},$$
   which has absolute value $1$ at every place (archimedean and non-archimedean). **Verified.**

### 1.3 Audit of Place-Wise Deficits $D_i(\sigma), D(\sigma)$ (`rounds/088/Unit.md:11-15`)

Fix a rational place $w \in M_{\mathbb{Q}}$ ($w = \infty$ or $w = \ell$ prime), let $\mathbb{C}_w$ be its completed algebraic closure with the standard absolute value $|\cdot|_w$, and let $\Sigma_w = \operatorname{Hom}_{\mathbb{Q}}(\Omega, \mathbb{C}_w)$ ($|\Sigma_w| = N_\Omega := [\Omega:\mathbb{Q}]$). For $\sigma \in \Sigma_w$, define (`rounds/088/Unit.md:13`)
$$D_i(\sigma) := \log\max_{1 \le j \le r} |\sigma\theta_j|_w - \log|\sigma\theta_i|_w \ge 0, \qquad D(\sigma) := \frac{1}{r}\sum_{i=1}^r D_i(\sigma) \ge 0.$$

**Line-by-line verification:**
1. **Identification with place weights:** Since $\Omega \otimes_{\mathbb{Q}} \mathbb{Q}_w \cong \prod_{v \mid w} \Omega_v$, each place $v \mid w$ of $\Omega$ is induced by exactly $n_v = [\Omega_v : \mathbb{Q}_w]$ embeddings $\sigma \in \Sigma_w$. Setting $\eta_w := \frac{1}{N_\Omega}\sum_{\sigma \in \Sigma_w} D(\sigma) \ge 0$, only finitely many rational places $w$ have $|\sigma\theta_i|_w \ne 1$ for any $i, \sigma$; summing over all $w \in M_{\mathbb{Q}}$ gives
   $$\sum_{w \in M_{\mathbb{Q}}} \eta_w = \frac{1}{N_\Omega}\sum_{w \in M_{\mathbb{Q}}} \sum_{\sigma \in \Sigma_w} \log\max_{1 \le j \le r} |\sigma\theta_j|_w - \frac{1}{r}\sum_{i=1}^r \underbrace{\frac{1}{N_\Omega}\sum_{v \in M_\Omega} n_v \log|\theta_i|_v}_{=\,0\text{ by product formula}} = \eta.$$
   This matches `IR61 §2 (3)` (`brox/f9579a49/research/independent/63-small-generators.md:69,73`). Because every $\eta_w \ge 0$, we obtain $\eta_w \le \eta$ for each fixed rational place $w$. **Verified.**
2. **Dependence on $\sigma|_K$ and $D(\sigma) \le k \eta_w \le k \eta$ (`rounds/088/Unit.md:15`):** Let $P(X) = \prod_{j=1}^r (X - \theta_j) \in K[X]$ be the minimal polynomial of $\theta$ over $K$. The multiset $\{\sigma\theta_1, \dots, \sigma\theta_r\}$ is the root set of $(\sigma|_K)(P) \in \mathbb{C}_w[X]$, so both $\max_j |\sigma\theta_j|_w$ and $\prod_{i=1}^r |\sigma\theta_i|_w = |(\sigma|_K)(P(0))|_w$ depend only on $\sigma|_K$. There are **exactly** $k = [K:\mathbb{Q}]$ distinct field embeddings $\tau : K \hookrightarrow \mathbb{C}_w$, and each extends to exactly $[\Omega : K] = N_\Omega / k$ embeddings $\sigma \in \Sigma_w$. Therefore
   $$\frac{1}{k}\sum_{\tau : K \hookrightarrow \mathbb{C}_w} D(\tau) = \eta_w \le \eta.$$
   By nonnegativity $D(\tau) \ge 0$, every $\sigma \in \Sigma_w$ satisfies $D(\sigma) \le k \eta_w \le k \eta$. (Remark: working over field embeddings $\tau : K \hookrightarrow \mathbb{C}_w$ rather than places is essential for equal multiplicities, since distinct places $\mathfrak{p} \mid \ell$ can have different local degrees $n_{\mathfrak{p}}$; in fact $n_{\mathfrak{p}} D(\tau) \le k \eta_w$ is even tighter when $n_{\mathfrak{p}} > 1$.) **Verified.**

### 1.4 Audit of the $H$-Averaging and Left-Coset Step (`rounds/088/Unit.md:17`)

**Line-by-line verification:**
1. **Independence of $i$ in $\operatorname{mean}_{h \in H} D_i(\sigma h)$:** Fix $\sigma \in \Sigma_w$ and any $i, j \in \{1, \dots, r\}$. For each $h \in H = \operatorname{Gal}(\Omega/M)$, $\sigma \circ h \in \Sigma_w$ and the leading maximum term $\log\max_u |\sigma(h(\theta_u))|_w$ cancels identically in the difference:
   $$D_i(\sigma h) - D_j(\sigma h) = \log|\sigma(h(\theta_j))|_w - \log|\sigma(h(\theta_i))|_w = -\log|\sigma(h(\theta_i/\theta_j))|_w.$$
   (Crucially, $h$ need **not** preserve $K$ or permute $\{\theta_1, \dots, \theta_r\}$; the cancellation is pointwise in $h$.) Summing over $h \in H$ and using Section 1.2 item 5 gives
   $$\sum_{h \in H} \big(D_i(\sigma h) - D_j(\sigma h)\big) = -\log\left|\sigma\!\left(\prod_{h \in H} h(\theta_i/\theta_j)\right)\right|_w = -\log|\sigma(\pm 1)|_w = 0.$$
   Hence $\frac{1}{|H|}\sum_{h \in H} D_i(\sigma h)$ is independent of $i$, and averaging over $i = 1, \dots, r$ shows it equals
   $$\frac{1}{|H|}\sum_{h \in H} D(\sigma h) \le k \eta_w \le k \eta.$$
   **Verified.**
2. **Equal-multiplicity LEFT cosets of $H_i$ (valid without normality!):** Fix $i$ and choose $g_i \in \operatorname{Gal}(\Omega/K)$ with $g_i(\theta) = \theta_i$. Set $L_i := g_i(L)$ and $H_i := \operatorname{Gal}(\Omega / (M \cdot L_i)) \le H$. Since $g_i$ fixes $K$ pointwise and $K \subset E \subset L$, we have **both** $K = g_i(K) \subset L_i$ and $\theta_i = g_i(\theta) \in L_i$. For any $h \in H$ and $u \in H_i$:
   - $u$ fixes $M \cdot L_i$ pointwise, so $(h \circ u)(\theta_i) = h(u(\theta_i)) = h(\theta_i)$;
   - $(h \circ u)|_K = h|_K \circ u|_K = h|_K$, so $(h \circ u)(P) = h(P)$, meaning the root set $\{(h \circ u)(\theta_1), \dots, (h \circ u)(\theta_r)\}$ equals $\{h(\theta_1), \dots, h(\theta_r)\}$ (even if other roots $\theta_j$ lie outside $L_i$!).
   Therefore $D_i(\sigma \circ h \circ u) = D_i(\sigma \circ h)$: the map $h \mapsto D_i(\sigma h)$ is constant on each **left** coset $h H_i$ of $H_i$ in $H$. Every left coset has cardinality $|H_i|$, and the number of left cosets is
   $$m_i := [H : H_i] = [M \cdot L_i : M] = [L_i : M \cap L_i] \le [L_i : g_i(F)] = b.$$
   Because $H_i$ is the identity coset ($1 \cdot H_i$) and $D_i(\sigma h) \ge 0$ for all $h \in H$,
   $$\frac{1}{m_i} D_i(\sigma) = \frac{1}{|H|}\sum_{h \in H_i} D_i(\sigma h) \le \frac{1}{|H|}\sum_{h \in H} D_i(\sigma h) \le k \eta_w \le k \eta,$$
   hence $D_i(\sigma) \le m_i k \eta_w \le b k \eta_w \le b k \eta \le b^2 \eta$.
   *Important subtlety verified in `NonCM.py` B2 & NC2:* Normality of $H_i$ in $H$ is **not** needed because left cosets $h H_i$ suffice; by contrast, constancy on right cosets $H_i h$ fails for non-normal $H_i \le H$ (explicitly demonstrated on $G = S_3 \times S_3$, $H = S_3$, $b = 3$ in `NonCM.py` B2/NC2). **Verified.**

### 1.5 Audit of Log-Ratio Bound, Finite Denominator Gap, and Threshold (`rounds/088/Unit.md:5,19`)

1. **No factor-of-2 loss in log ratios (`rounds/088/Unit.md:19`):** For any $w \in M_{\mathbb{Q}}$, $\sigma \in \Sigma_w$, and $i, j \in \{1, \dots, r\}$,
   $$\log|\sigma(\theta_i/\theta_j)|_w = D_j(\sigma) - D_i(\sigma).$$
   Since both $D_i(\sigma), D_j(\sigma) \in [0, b k \eta_w] \subseteq [0, b^2 \eta]$, we have $|D_j(\sigma) - D_i(\sigma)| \le \max(D_i(\sigma), D_j(\sigma)) \le b k \eta_w \le b^2 \eta$. **Verified.**
2. **Finite-place denominator cost (`rounds/088/Unit.md:19`, citing `rounds/088/Barrier.md:29`):** At a finite prime $w = \ell$ (normalized by $v_\ell(\ell) = 1$), $\theta_i \in g_i(L)$ where $g_i(L) \cong L$ over $\mathbb{Q}$, and every ramification index of $L/\mathbb{Q}$ satisfies $e \le 3 b$ (since $e(F_p/\mathbb{Q}) \le 3$ and $[L:F_p] = b$). Hence $v_\ell(\sigma\theta_i) = a_i / e_i$ and $v_\ell(\sigma\theta_j) = a_j / e_j$ with $a_i, a_j \in \mathbb{Z}$ and $1 \le e_i, e_j \le 3b$. If $v_\ell(\sigma\theta_i) \ne v_\ell(\sigma\theta_j)$, then (in fact sharply, `NonCM.py` A3)
   $$|v_\ell(\sigma\theta_i) - v_\ell(\sigma\theta_j)| = \frac{|a_i e_j - a_j e_i|}{e_i e_j} \ge \frac{1}{3b(3b-1)} > \frac{1}{9 b^2},$$
   so $|\log|\sigma(\theta_i/\theta_j)|_\ell| = |v_\ell(\sigma\theta_i) - v_\ell(\sigma\theta_j)|\log \ell \ge \frac{\log 2}{9 b^2}$.
   If $\eta < \frac{\log 2}{9 b^4}$, then $b^2 \eta < \frac{\log 2}{9 b^2}$, forcing $|\sigma(\theta_i/\theta_j)|_\ell = 1$ at every finite prime $\ell$ and every embedding $\sigma$. Thus every ratio $t = \theta_i/\theta_j$ is an algebraic unit with archimedean log house $\log\overline{|t|} = \max_{\sigma:\Omega\hookrightarrow\mathbb{C}} \log|\sigma(t)|_\infty \le b k \eta_\infty \le b^2 \eta$, and at least one is nontorsion. **Verified.**
3. **Refinement — Redundancy of $c/b^2$ in `rounds/088/Unit.md:5`:** Because $c = \frac{1}{4}\log(3\sqrt{3}/2) = \frac{1}{8}\log(27/4)$, we have
   $$\frac{\log 2}{9} < \frac{\log 2}{3} < c \iff 2^8 < \left(\frac{27}{4}\right)^3 \iff 2^{14} = 16{,}384 < 19{,}683 = 3^9$$
   (and directly $\frac{\log 2}{9} < c \iff 2^{26} = 67{,}108{,}864 < 7{,}625{,}597{,}484{,}987 = 3^{27}$; `NonCM.py` A2). Therefore, for **every** integer $b \ge 1$,
   $$\frac{\log 2}{9 b^4} \le \frac{\log 2}{9 b^2} < \frac{c}{b^2},$$
   so $\min(c/b^2, \log(2)/(9b^4)) = \frac{\log 2}{9 b^4}$ unconditionally. The `min` expression in `rounds/088/Unit.md:5` is logically sound (recording the separate norm threshold $c/b^2$ and integrality threshold $\log(2)/(9b^4)$), though the second branch always governs.
4. **Gap in `rounds/088/check.py:77-82`:** `rounds/088/check.py:77-82` only checks cyclic shifts (`(i+h) % n`) on `permutations(range(n))`, which models an abelian cyclic group $H = C_n$ with $k = 1$ and $b = n$. It does not exercise non-abelian $G$, non-normal $H_i \le H$, or $k > 1$. Our `NonCM.py` verifies `G = C_2 wr S_3` (order 48, $b = 2, k = 1$, achieving sharp equality $\max |D_j - D_i| = b k \eta_w$; B1), `G = S_3 x S_3` (order 36, $b = 3, k = 1$, non-normal $H_i$ in $H = S_3$; B2), and `G = S_3 x C_2` (order 12, $b = 2, k = 2$ with $K \not\subset M$; B3), in addition to replaying `rounds/088/check.py:77-82` (B4).

---

## 2. Extension to ALL Non-CM Quadratic Enlargements ($b = 2$)

Let $F_p = \mathbb{Q}[X]/(C_p - 3 S_p)$ with prime $p \equiv 11 \pmod{336}$ (so $p \ge 11$). Let $L/F_p$ be a quadratic extension ($b = [L:F_p] = 2$). Write $L = F_p(\sqrt{\alpha})$ with $\alpha \in F_p^\times \setminus (F_p^\times)^2$, and let $s \in \{0, 1, \dots, p\}$ count the real embeddings $\sigma : F_p \hookrightarrow \mathbb{R}$ at which $\sigma(\alpha) > 0$. Then $L$ has signature $(r_1(L), r_2(L)) = (2s, p - s)$:
- $s = p$: $L$ is totally real, already blocked linearly ($r\eta \ge p c$) by `rounds/087/Projective.md:5`;
- $s = 0$: $L$ is CM, already blocked linearly ($r\eta \ge \frac{p\log 2}{144}$) by `rounds/088/Barrier.md:5`;
- **$1 \le s \le p - 1$: $L$ is a non-CM, non-totally-real (mixed-signature) quadratic enlargement.**

We now resolve the entire mixed-signature case $1 \le s \le p - 1$.

### 2.1 Theorem A (Subfield Rigidity of Mixed-Signature Quadratic Extensions)

> **Theorem A (local conditional deduction, given `rounds/087/Projective.md:9-13`).** If $L/F_p$ ($p \equiv 11 \pmod{336}$) is a mixed-signature quadratic extension ($1 \le s \le p - 1$), then the complete subfield lattice of $L$ is $\{\mathbb{Q}, F_p, L\}$.

**Proof.** Any subfield $K \subseteq L$ has $[K:\mathbb{Q}] \in \{1, 2, p, 2p\}$.
1. **No quadratic subfield ($[K:\mathbb{Q}] = 2$ impossible):** Since $p$ is odd, $\gcd(2, p) = 1$, so $K \cap F_p = \mathbb{Q}$ and $[K \cdot F_p : \mathbb{Q}] = 2p = [L:\mathbb{Q}]$, forcing $L = K \cdot F_p = F_p(\sqrt{d})$ for some $d \in \mathbb{Q}^\times \setminus (\mathbb{Q}^\times)^2$. Because $d \in \mathbb{Q}$ has constant sign across all $p$ real embeddings of $F_p$, $d > 0$ gives $s = p$ (totally real) and $d < 0$ gives $s = 0$ (CM), contradicting $1 \le s \le p - 1$.
2. **Uniqueness of the degree-$p$ subfield ($K = F_p$):** Suppose $K \subset L$ has $[K:\mathbb{Q}] = p$ and $K \ne F_p$. In a Galois closure $\Omega/\mathbb{Q}$ with group $G_\Omega = \operatorname{Gal}(\Omega/\mathbb{Q})$, let $H_L, H_F, H_K$ be the subgroups fixing $L, F_p, K$. Then $[H_F : H_L] = [H_K : H_L] = 2$, so $H_L \trianglelefteq H_F$ and $H_L \trianglelefteq H_K$, hence $H_L \trianglelefteq \langle H_F, H_K \rangle$. Because $[G_\Omega : H_F] = p$ is prime, $H_F$ is maximal in $G_\Omega$; since $H_K \ne H_F$, $\langle H_F, H_K \rangle = G_\Omega$, forcing $H_L \trianglelefteq G_\Omega$. Thus $L/\mathbb{Q}$ would be Galois of degree $2p$, so the Galois closure $M$ of $F_p$ would satisfy $[M:\mathbb{Q}] \mid 2p$, forcing $\operatorname{Gal}(M/\mathbb{Q})$ to be cyclic ($C_p, C_{2p}$) or dihedral ($D_{2p}$). However, by `rounds/087/Projective.md:9-13` (`NonCM.py` A5), $\operatorname{Frob}_7$ acts on the $p$ roots of $f_p$ with **exactly two fixed points** (and $p > 7$), whereas every nonidentity element of $C_p, C_{2p}$, or $D_{2p}$ ($p$ odd) has $0$ or $1$ fixed points (equivalently, $\operatorname{Gal}(M/\mathbb{Q})$ is nonsolvable by `rounds/087/Projective.md:17-19`). Contradiction. (Negative control NC6 in `NonCM.py` confirms that dropping non-Galois/nonsolvable allows $D_{10}$ to have $5$ distinct degree-$5$ subfields.) $\square$

**Immediate Corollary:** Every tower $\mathbb{Q} = F_0 \subsetneq \cdots \subsetneq F_m = L$ presenting $L$ is either:
- **Two-step tower $\mathbb{Q} \subsetneq F_p \subsetneq L$:** Step 1 is $F_p/\mathbb{Q}$ ($r_1 = p$, noncyclic since $F_p/\mathbb{Q}$ is non-Galois, totally real), so `IR61 §7` (`brox/f9579a49/research/independent/63-small-generators.md:243-244`) gives unconditionally
  $$r_1 \eta_1 \ge p c = \frac{p}{4}\log(3\sqrt{3}/2).$$
- **One-step tower $\mathbb{Q} \subsetneq L = \mathbb{Q}(\theta)$:** A single noncyclic step with $K = \mathbb{Q}$ ($k = 1$), $E = L$ ($r = 2p$), and arbitrary nonzero primitive element $\theta \in L^\times$ (non-integral allowed).

### 2.2 Theorem B (Exact Norm & Valuation Trichotomy for One-Step Presentations)

Let $\theta \in L^\times$ satisfy $\mathbb{Q}(\theta) = L$, let $\iota$ be the nontrivial involution of $\operatorname{Gal}(L/F_p)$, and set $\gamma := N_{L/F_p}(\theta) = \theta \cdot \iota(\theta) \in F_p^\times$, $x := \operatorname{Tr}_{L/F_p}(\theta) = \theta + \iota(\theta) \in F_p$, and $\eta := h([\theta_1 : \dots : \theta_{2p}])$.

> **Theorem B (local conditional deduction, given `rounds/088/Barrier.md:11-17` and Theorem A).** Exactly one of three mutually exclusive cases holds:
> 1. **Case 1 ($\gamma \notin \mathbb{Q}$):** $\eta \ge c/2 = \frac{1}{8}\log(3\sqrt{3}/2)$ and $r\eta = 2p\eta \ge p c = \frac{p}{4}\log(3\sqrt{3}/2)$.
> 2. **Case 2a ($\gamma = q \in \mathbb{Q}_{>0}$ and some finite prime $\ell$ has nonconstant valuation among $\theta_1, \dots, \theta_{2p}$):** $\eta \ge \frac{\log 2}{6}$ and $r\eta = 2p\eta \ge \frac{p\log 2}{3}$.
> 3. **Case 2b ($\gamma = q \in \mathbb{Q}_{>0}$ and $v_\ell(\theta_j) = v_\ell(q)/2$ for every prime $\ell$ and every $j$):** Then $u := \theta^2/q = \theta/\iota(\theta) \in U_1(L/F_p) := \ker(N_{L/F_p} : \mathcal{O}_L^\times \to \mathcal{O}_{F_p}^\times)$ is a primitive non-torsion reciprocal algebraic unit ($\mathbb{Q}(u) = L$, $\deg u = 2p$, $\operatorname{rank} U_1(L/F_p) = s$) with $2(p - s)$ conjugates on $|z| = 1$, $s$ positive real pairs $(\lambda_j, \lambda_j^{-1})$ ($\lambda_j > 1$), and exact projective height
>    $$\eta = \frac{1}{2}\log\overline{|u|} = \frac{1}{2}\max_{1 \le j \le s} \log \lambda_j, \qquad r\eta = p\log\overline{|u|}.$$

**Proof.**
- **Case 1 ($\gamma \notin \mathbb{Q}$):** Since $[F_p : \mathbb{Q}] = p$ is prime, $\mathbb{Q}(\gamma) = F_p$. Let $\gamma_1, \dots, \gamma_p$ be the conjugates of $\gamma$ in $\Omega$. Each $\gamma_u = \theta_{u^+} \theta_{u^-}$ is the product of two conjugates of $\theta$, so at every place $v \in M_\Omega$ (regardless of whether $\max_j |\theta_j|_v$ is $< 1$ or $\ge 1$, verified in `NonCM.py` B5),
  $$\max_{1 \le u \le p} |\gamma_u|_v \le \left(\max_{1 \le j \le 2p} |\theta_j|_v\right)^2 \implies \log\max_{1 \le u \le p} |\gamma_u|_v \le 2 \log\max_{1 \le j \le 2p} |\theta_j|_v.$$
  Summing with weights $n_v / [\Omega:\mathbb{Q}]$ over all $v \in M_\Omega$ gives $h([\gamma_1 : \dots : \gamma_p]) \le 2\eta$. Applying `IR61 §7` (`brox/f9579a49/research/independent/63-small-generators.md:243-244`) to the primitive element $\gamma$ of the totally real field $F_p$ yields $h([\gamma_1 : \dots : \gamma_p]) \ge c$, hence $\eta \ge c/2$ and $r\eta = 2p\eta \ge p c$. *(Generalization: for any single-step extension $L = \mathbb{Q}(\theta)$ of $F_p$ of arbitrary degree $b$, if $N_{L/F_p}(\theta) \notin \mathbb{Q}$ then $h([\gamma_1:\dots:\gamma_p]) \le b\eta \implies \eta \ge c/b \implies r\eta = bp\eta \ge pc$.)*
- **Case 2 ($\gamma = q \in \mathbb{Q}^\times$):** First, since $s \le p - 1$, $L$ has at least one complex conjugate pair $(\tau_u^+, \tau_u^-)$ above a real embedding $\sigma_u : F_p \hookrightarrow \mathbb{R}$, on which $\tau_u^+(\iota(\theta)) = \tau_u^-(\theta) = \overline{\tau_u^+(\theta)}$; hence $q = \sigma_u(q) = |\tau_u^+(\theta)|^2 > 0$, so $q \in \mathbb{Q}_{>0}$. Second, the inverse-tuple identity $(\theta_u^+)^{-1} = q^{-1}\theta_u^-$ and $(\theta_u^-)^{-1} = q^{-1}\theta_u^+$ implies that $[\theta_1^{-1} : \dots : \theta_{2p}^{-1}]$ equals $[\theta_1 : \dots : \theta_{2p}]$ up to permutation and the common rational scalar $q^{-1}$. Thus $h([\theta_1^{-1} : \dots : \theta_{2p}^{-1}]) = \eta$, and since $K = \mathbb{Q}$ ($k = 1$), $\max_j |\theta_j|_w$ and $\min_j |\theta_j|_w$ are independent of $\sigma \in \Sigma_w$, giving
  $$2\eta = h([\theta_1:\dots:\theta_{2p}]) + h([\theta_1^{-1}:\dots:\theta_{2p}^{-1}]) = \sum_{w \in M_{\mathbb{Q}}} \left(\log\max_{1 \le j \le 2p}|\theta_j|_w - \log\min_{1 \le j \le 2p}|\theta_j|_w\right),$$
  a sum of nonnegative local log-spreads.
  - **Subcase 2a (nonconstant valuation at some prime $\ell$):** For every pair $(\theta_u^+, \theta_u^-)$, $v_\ell(\theta_u^+) + v_\ell(\theta_u^-) = v_\ell(q) \in \mathbb{Z}$. Since $e(F_p/\mathbb{Q}) \in \{1, 2, 3\}$ (`rounds/088/Barrier.md:11-17`) and $[L:F_p] = 2$, every ramification index $e$ of $L/\mathbb{Q}$ belongs to $\{1, 2, 3, 4, 6\}$. If $v_\ell(\theta_u^+) \ne v_\ell(q)/2$ for some $u$, write $v_\ell(\theta_u^+) = a/e$ ($a \in \mathbb{Z}$, $e \in \{1, 2, 3, 4, 6\}$). Then $v_\ell(\theta_u^+) - v_\ell(\theta_u^-) = \frac{2a - e v_\ell(q)}{e}$: for $e \in \{1, 2, 3\}$ the nonzero numerator has absolute value $\ge 1$ (giving $\ge 1/3$), and for $e \in \{4, 6\}$ the numerator is even and nonzero, hence $\ge 2$ (giving $\ge 2/6 = 1/3$; verified exhaustively in `NonCM.py` A4). Thus the local log-spread at $\ell$ is at least $\frac{1}{3}\log\ell \ge \frac{1}{3}\log 2$, yielding $2\eta \ge \frac{\log 2}{3}$, i.e. $\eta \ge \frac{\log 2}{6}$ and $r\eta \ge \frac{p\log 2}{3}$.
  - **Subcase 2b (constant valuation $v_\ell(\theta_j) = v_\ell(q)/2$ for all $\ell, j$):** Set $u := \theta^2/q = \theta/\iota(\theta) \in L^\times$.
    1. At every prime $\ell$ and embedding $\tau : L \hookrightarrow \mathbb{C}_\ell$, $v_\ell(\tau(u)) = 2(v_\ell(q)/2) - v_\ell(q) = 0$, so $u \in \mathcal{O}_L^\times$ (even if $\theta$ is non-integral and $q \notin \mathbb{Z}$!). Also $N_{L/F_p}(u) = u \cdot \iota(u) = 1$, so $u \in U_1(L/F_p)$. By Dirichlet's unit theorem, $\operatorname{rank}\mathcal{O}_L^\times = 2s + (p - s) - 1 = p + s - 1$, $\operatorname{rank}\mathcal{O}_{F_p}^\times = p - 1$, and $N_{L/F_p}(\mathcal{O}_L^\times) \supseteq (\mathcal{O}_{F_p}^\times)^2$ has rank $p - 1$, so $\operatorname{rank} U_1(L/F_p) = s$.
    2. At each of the $p - s$ complex conjugate pairs, $\tau_j^-(u) = \overline{\tau_j^+(u)} = \tau_j^+(u)^{-1}$, so $|\tau_j^\pm(u)| = 1$. At each of the $s$ real pairs, $\tau_j^+(\theta), \tau_j^-(\theta) \in \mathbb{R}^\times$ are distinct with product $q > 0$, so $\tau_j^+(\theta) \ne \pm\tau_j^-(\theta)$ and $\tau_j^+(u) = \tau_j^+(\theta)^2/q \in \mathbb{R}_{>0} \setminus \{1\}$; relabeling $\pm$ gives $\lambda_j := \tau_j^+(u) > 1$ and $\tau_j^-(u) = \lambda_j^{-1} \in (0, 1)$. Thus $u$ is non-torsion.
    3. Since $u \notin F_p$ (if $u \in F_p$ then $u^2 = N_{L/F_p}(u) = 1 \implies u = \pm 1$, impossible since $\lambda_1 > 1$), Theorem A forces $\mathbb{Q}(u) = L$, so $\deg_{\mathbb{Q}}(u) = 2p$.
    4. Computing $\eta$ directly: at every finite prime $\ell$, $\log\max_j |\theta_j|_\ell = -\frac{v_\ell(q)}{2}\log\ell = \frac{1}{2}\log|q|_\ell$; at $w = \infty$, $\max_j |\theta_j|_\infty = \sqrt{q}\max_{1 \le j \le s} \sqrt{\lambda_j} = \sqrt{q\,\overline{|u|}}$. By the product formula $\log q + \sum_\ell \log|q|_\ell = 0$ (verified on non-integral $q = 5/7$ in `NonCM.py` B5),
       $$\eta = \frac{1}{2}\log q + \frac{1}{2}\log\overline{|u|} + \frac{1}{2}\sum_\ell \log|q|_\ell = \frac{1}{2}\log\overline{|u|}, \qquad r\eta = 2p\eta = p\log\overline{|u|}. \qquad \square$$

### 2.3 Theorem C (Elementary Vandermonde-Conjugate Lower Bound, Large-$s$ Regime)

> **Theorem C (local conditional deduction — completely self-contained).** In Case 2b of Theorem B (with $u \in U_1(L/F_p)$, $1 \le s \le p - 1$, $\eta = \frac{1}{2}\log\overline{|u|}$):
> 1. For every integer $N \ge 2$ satisfying $(N - 1)\log 2 \ge \frac{p - s}{s}\log N$, we have $\eta > \frac{1}{5(N - 1)}$.
> 2. If $s \ge p/2$, then $\eta > \frac{1}{5}$ and $r\eta > \frac{2p}{5}$.
> 3. If $1 \le s < p/2$, setting $A := \frac{p - s}{s \log 2} > \frac{1}{\log 2} > 1$ and $N := \lceil 2A\log(2A) \rceil + 1$ gives
>    $$\eta > \frac{\log 2}{20}\,\frac{s}{(p - s)\log\!\left(\frac{2(p - s)}{s \log 2}\right)} > \frac{\log 2}{20}\,\frac{s}{p\log(3p)}, \qquad r\eta > \frac{\log 2}{10}\,\frac{s}{\log(3p)}.$$

**Proof.**
1. For any integer $N \ge 2$, define the Vandermonde product $V(u) := \prod_{0 \le a < b < N} (u^b - u^a) \in \mathcal{O}_L$. Because $u$ is not a root of unity, $u^b \ne u^a$ for $a < b$, so $V(u) \ne 0$, and hence $|N_{L/\mathbb{Q}}(V(u))| \ge 1$.
2. **Complex embeddings ($2(p - s)$ conjugates with $|z| = 1$):** Writing $V(z) = \det\big((z^a)^b\big)_{0 \le a, b < N}$, every entry has modulus $1$, so each row has Euclidean norm $\sqrt{N}$ and Hadamard's inequality gives $|V(z)| \le N^{N/2}$.
3. **Real pairs ($s$ pairs $(\lambda_j, \lambda_j^{-1})$ with $\lambda_j = e^{2\eta_j}$, $0 < \eta_j \le \eta$):** For every $0 \le a < b < N$, the powers cancel identically (`NonCM.py` C2):
   $$(\lambda_j^b - \lambda_j^a)(\lambda_j^{-a} - \lambda_j^{-b}) = \lambda_j^{b - a} + \lambda_j^{-(b - a)} - 2 = \left(\lambda_j^{(b-a)/2} - \lambda_j^{-(b-a)/2}\right)^2 = \big(2\sinh((b - a)\eta_j)\big)^2.$$
   By monotonicity of $\sinh$ on $[0, \infty)$, each of the $\binom{N}{2} = \frac{N(N-1)}{2}$ pairs satisfies $2\sinh((b - a)\eta_j) \le 2\sinh((N - 1)\eta)$, hence
   $$|V(\lambda_j)| \cdot |V(\lambda_j^{-1})| \le \big(2\sinh((N - 1)\eta)\big)^{N(N - 1)}.$$
4. **Norm product:** Multiplying over all $2p$ conjugates gives
   $$1 \le |N_{L/\mathbb{Q}}(V(u))| \le \big(N^{N/2}\big)^{2(p - s)} \cdot \big(2\sinh((N - 1)\eta)\big)^{s N(N - 1)}.$$
   Taking logarithms and dividing by $N > 0$:
   $$0 \le (p - s)\log N + s (N - 1)\log\big(2\sinh((N - 1)\eta)\big).$$
   By certified Taylor tail arithmetic (`NonCM.py` C1), $2\sinh(1/5) < 1/2$, so if $(N - 1)\eta \le 1/5$ then $\log(2\sinh((N - 1)\eta)) < -\log 2$, yielding $(N - 1)\log 2 < \frac{p - s}{s}\log N$. Contrapositively, whenever $(N - 1)\log 2 \ge \frac{p - s}{s}\log N$, we must have $\eta > \frac{1}{5(N - 1)}$. This proves (1).
5. **Explicit $N$:** If $s \ge p/2$, then $\frac{p - s}{s} \le 1$, so $N = 2$ satisfies $(2 - 1)\log 2 \ge \frac{p - s}{s}\log 2$, yielding $\eta > 1/5$ and $r\eta > 2p/5$, proving (2). If $1 \le s < p/2$, then $A = \frac{p - s}{s\log 2} > \frac{1}{\log 2} > 1$. Let $t_0 := 2A\log(2A)$ and $h(t) := t - A\log(t + 1)$ for $t \ge t_0$. Since $t_0 \ge (2\log 2) A > A$, we have $h'(t) = 1 - \frac{A}{t+1} > 0$. At $t_0$, $h(t_0) = A\log\!\left(\frac{4A^2}{2A\log(2A)+1}\right) > 0$ because $g(A) := 2A - \log(2A) - \frac{1}{2A}$ satisfies $g(1) = \frac{3}{2} - \log 2 > 0$ and $g'(A) = 2 - \frac{1}{A} + \frac{1}{2A^2} > 0$ on $A \ge 1$. Hence $N := \lceil t_0 \rceil + 1$ satisfies $N - 1 \ge A\log N$, i.e. $(N - 1)\log 2 \ge \frac{p - s}{s}\log N$. Moreover, since $2A\log(2A) \ge 2\log 2 > 1$ for $A \ge 1$, we have $N - 1 < 2A\log(2A) + 1 < 4A\log(2A)$, and $2A = \frac{2(p-s)}{s\log 2} < \frac{2p}{\log 2} < 3p$ (since $e^2 < 8 \iff 2/\log 2 < 3$; verified in `NonCM.py` C3). Substituting into (1) proves (3). $\square$

*Remark:* For any fixed positive real density $\rho = s/p \in (0, 1)$, Theorem C gives $\eta \gg \frac{\rho}{\log(2/\rho)}$ and $r\eta \gg \frac{\rho}{\log(2/\rho)} p$, sharpening `rounds/087/Density.md:5-7`'s $\frac{\rho^4}{\log(2/\rho)} p$ by three powers of $\rho$ in the $b = 2$ Case 2b setting.

### 2.4 Theorem D (Self-Contained Confluent Vandermonde / Cantor–Straus Bound, Small-$s$ Regime)

> **Theorem D (local conditional deduction, using Theorem A and Rosser–Schoenfeld's $q_r \le 2 r \log(r + 2)$).** In Case 2b of Theorem B (where $u \in U_1(L/F_p)$ has degree $d = 2p \ge 22$ and Mahler measure $M(u) = \prod_{j=1}^s \lambda_j$):
> 1. For **every** positive integer $q \ge 1$, $\mathbb{Q}(u^q) = L$ and $\deg_{\mathbb{Q}}(u^q) = d = 2p$.
> 2. For every integer $k \ge 1$ and any $m \ge 1$ distinct primes $q_1 < \dots < q_m$, setting $N := d(k + m)$,
>    $$k\sum_{r=1}^m \log q_r - \frac{k^2 + m}{2}\log N + \sum_{t=0}^{k-1}\log(t!) \le (k + m)\left(k + \sum_{r=1}^m q_r\right)\log M(u).$$
> 3. For every $p \ge 11$ ($d = 2p \ge 22$), choosing $k = \lceil 3 \log d / \log\log d \rceil \ge 9$, $m = k^2 \ge 81$, and the first $m$ primes yields
>    $$\log M(u) \ge \frac{1}{215}\left(\frac{\log\log(2p)}{\log(2p)}\right)^3, \qquad r\eta = p\log\overline{|u|} \ge \frac{p}{s}\log M(u) \ge \frac{p}{215 s}\left(\frac{\log\log(2p)}{\log(2p)}\right)^3.$$
>    *(External constant sharpenings: Voutier 1996 replaces $1/215$ by $1/4$ for all $d \ge 2$; Lehmer's conjecture would replace it by $\log\lambda_L > 0.1623$.)*

**Proof.**
1. **Unconditional full degree of $u^q$:** Since $u^q \in L$, Theorem A implies that if $\mathbb{Q}(u^q) \subsetneq L$ then $u^q \in F_p$. Then $\iota(u^q) = u^q$, whereas $\iota(u^q) = \iota(u)^q = u^{-q}$, forcing $u^{2q} = 1$, contradicting that $u$ is non-torsion. Hence $\mathbb{Q}(u^q) = L$ for every $q \ge 1$.
2. **Confluent Vandermonde master inequality (following Cantor–Straus 1982):** Let $u_1, \dots, u_d$ be the distinct conjugates of $u$ over $\mathbb{Q}$ and $P(X) = \prod_{i=1}^d (X - u_i) \in \mathbb{Z}[X]$ its minimal polynomial. Form the $N \times N$ matrix $W$ ($N = d(k + m)$, columns $j = 0, \dots, N - 1$) with:
   - $d k$ Type-1 rows indexed by $(i, t)$ ($1 \le i \le d$, $0 \le t \le k - 1$): entries $\binom{j}{t} u_i^{j-t}$ (zero for $j < t$);
   - $d m$ Type-2 rows indexed by $(r, i)$ ($1 \le r \le m$, $1 \le i \le d$): entries $u_i^{q_r j}$.
   By the divided-difference limit of the ordinary Vandermonde determinant (using Hasse derivatives $\frac{1}{t!}\frac{d^t}{dx^t} x^j = \binom{j}{t} x^{j-t}$, which cancels all $t!$ factors exactly; verified in `NonCM.py` C4),
   $$\Delta := \det(W) = \pm\left(\prod_{1 \le i < i' \le d} (u_{i'} - u_i)^{k^2}\right)\left(\prod_{r=1}^m R_{q_r}^k\right)\left(\prod_{1 \le r < r' \le m}\prod_{i, i' = 1}^d (u_i^{q_{r'}} - u_{i'}^{q_r})\right)\left(\prod_{r=1}^m \prod_{1 \le i < i' \le d}(u_{i'}^{q_r} - u_i^{q_r})\right),$$
   where $R_{q_r} := \prod_{i=1}^d \prod_{i'=1}^d (u_i^{q_r} - u_{i'}) = \prod_{i=1}^d P(u_i^{q_r}) = \operatorname{Res}(P(X), P(X^{q_r})) \in \mathbb{Z}$.
   - **Nonvanishing ($\Delta \ne 0$):** By (1), $u_1^{q_r}, \dots, u_d^{q_r}$ are pairwise distinct for every $r$. If $u_i^{q_{r'}} = u_{i'}^{q_r}$ for $q_r \ne q_{r'}$ (or $u_i^{q_r} = u_{i'}$), then taking absolute Weil heights gives $q_{r'} h(u) = q_r h(u)$ (resp. $q_r h(u) = h(u)$), contradicting $h(u) > 0$. Thus every factor of $\Delta$ is nonzero, so $\Delta \ne 0$.
   - **Divisibility lower bound ($|\Delta| \ge \prod_{r=1}^m q_r^{kd}$):** By Fermat's Little Theorem and the multinomial theorem in $\mathbb{Z}[X]$, $P(X^{q_r}) - P(X)^{q_r} = q_r Q_r(X)$ for some $Q_r(X) \in \mathbb{Z}[X]$. Evaluating at $X = u_i$ gives $P(u_i^{q_r}) = q_r Q_r(u_i)$, so $R_{q_r} = q_r^d \prod_{i=1}^d Q_r(u_i) \in q_r^d \mathbb{Z}$ (verified on concrete irreducible polynomials including Lehmer's $L(z)$ in `NonCM.py` C5; falsified on roots of unity in NC4). Since every other factor of $\Delta$ lies in $\mathcal{O}_\Omega$, we have $\Delta = \left(\prod_{r=1}^m q_r^{kd}\right) B$ with $B \in \mathcal{O}_\Omega \setminus \{0\}$. Every $\sigma \in \operatorname{Gal}(\Omega/\mathbb{Q})$ permutes the rows of $W$, so $\sigma(\Delta) = \pm \Delta$, hence $\Delta^2 \in \mathbb{Z} \setminus \{0\}$ and $B^2 \in \mathcal{O}_\Omega \cap \mathbb{Q} = \mathbb{Z} \setminus \{0\}$, giving $|B| \ge 1$ and $|\Delta| \ge \prod_{r=1}^m q_r^{kd}$.
   - **Hadamard upper bound:** For Type-1 row $(i, t)$, every nonzero entry has $j \ge t$ and $\left|\binom{j}{t} u_i^{j-t}\right| \le \frac{N^t}{t!}\max(1, |u_i|)^{N-1}$, so $\|w_{i,t}\|_2 \le \frac{N^{t+1/2}}{t!}\max(1,|u_i|)^{N-1}$. For Type-2 row $(r, i)$, $\|w_{r,i}\|_2 \le N^{1/2}\max(1,|u_i|)^{q_r(N-1)}$. Since $\sum_{t=0}^{k-1}(t + \tfrac{1}{2}) = \frac{k^2}{2}$ and $\prod_{i=1}^d \max(1, |u_i|) = M(u)$, Hadamard's inequality gives
     $$\prod_{r=1}^m q_r^{kd} \le |\Delta| \le \frac{N^{d(k^2+m)/2}}{\left(\prod_{t=0}^{k-1} t!\right)^d}\, M(u)^{(N-1)\left(k + \sum_{r=1}^m q_r\right)}.$$
     Taking logarithms, dividing by $d$, and using $\frac{N-1}{d} < k + m$ proves (2). (For $d = 22$, $(k, m) = (7, 16)$ yields $\log M(u) > 14/1000$ in `NonCM.py` C6, already exceeding Voutier's $1/4(\log\log 22/\log 22)^3 \approx 0.01217$.)
3. **Closed-form explicit constant for all $d = 2p \ge 22$:** Write $L := \log d \ge \log 22 > 3.091$, $LL := \log L > 1.128$, and set $k := \lceil 3 L / LL \rceil$, $m := k^2$. Since $L/\log L \ge e$ for all $L > 1$, $k \ge \lceil 3e \rceil = 9$ and $m \ge 81$. Dropping $\sum_{t=0}^{k-1}\log(t!) \ge 0$ in (2):
   - *LHS lower bound:* Trivially $q_r \ge r + 1$, so $\sum_{r=1}^m \log q_r \ge \sum_{j=2}^{m+1}\log j \ge \int_1^{m+1}\log x\,dx > m\log m - m = k^2(2\log k - 1)$. Since $\frac{k^2+m}{2} = k^2$,
     $$\text{LHS} > k^2\big(2 k \log k - L - k - \log(k^2 + k)\big).$$
     For all $t > 0$, $\frac{1}{2}t - \log t + \log 3 \ge 1 + \log(3/2) > 0$, hence $\log k \ge \log 3 + LL - \log LL > \frac{1}{2} LL$ and $k\log k \ge \frac{3L}{LL}\cdot\frac{1}{2}LL = \frac{3}{2}L$, i.e. $L \le \frac{2}{3}k\log k$. For all $k \ge 9$: (i) $e^2 < 9$ (`NonCM.py` C6) gives $\log k > 2$, so $k < \frac{1}{2}k\log k$; (ii) $k^2 + k < 2k^2 < k^3 \implies (k^2+k)^3 < k^9 \le k^k$, so $\log(k^2+k) < \frac{1}{3}k\log k$. Combining yields
     $$\text{LHS} > k^2\left(2 - \frac{2}{3} - \frac{1}{2} - \frac{1}{3}\right) k\log k = \frac{1}{2}k^3\log k.$$
   - *RHS coefficient upper bound:* By Rosser–Schoenfeld (1962, Cor. of Thm. 3), $q_r < r(\log r + \log\log r) < 2 r \log(r + 2)$ for all $r \ge 6$ (and directly verified for all $1 \le r \le 200$ in `NonCM.py` C6). Thus $\sum_{r=1}^m q_r \le 2\log(m+2)\sum_{r=1}^m r = m(m+1)\log(m+2)$. For $k \ge 9$ ($m = k^2 \ge 81$, $\log k > 2$), $k + m \le \frac{10}{9}k^2$ and
     $$\frac{k + k^2(k^2+1)\log(k^2+2)}{k^4\log k} \le \frac{1}{729 \cdot 2} + \frac{82}{81}\left(2 + \frac{2}{81 \cdot 2}\right) < \frac{11}{5}$$
     (`NonCM.py` C6), hence $(k + m)(k + \sum_{r=1}^m q_r) < \frac{10}{9}\cdot\frac{11}{5} k^6\log k = \frac{22}{9}k^6\log k < \frac{5}{2}k^6\log k$.
   - *Division and $k$ bound:* Dividing gives $\log M(u) > \frac{\frac{1}{2}k^3\log k}{\frac{5}{2}k^6\log k} = \frac{1}{5 k^3}$. Since $L/LL \ge e > 5/2$, we have $k < 3(L/LL) + 1 < \frac{7}{2}(L/LL)$, so $5 k^3 < 5(7/2)^3(L/LL)^3 = \frac{1715}{8}(L/LL)^3 < 215(L/LL)^3$ (`NonCM.py` C6). Finally $M(u) = \prod_{j=1}^s \lambda_j \le \overline{|u|}^s$ gives $r\eta = p\log\overline{|u|} \ge \frac{p}{s}\log M(u)$. $\square$

### 2.5 Theorem E (Unified Barrier for ALL Quadratic Enlargements $b = 2$ of Any Signature)

> **Theorem E (local conditional deduction).** Let $p \equiv 11 \pmod{336}$ be prime, $F_p = \mathbb{Q}[X]/(C_p - 3 S_p)$, and $L/F_p$ be **any** quadratic extension ($b = 2$, arbitrary signature: totally real, CM, or non-CM mixed). Then every tower $\mathbb{Q} = F_0 \subsetneq \cdots \subsetneq F_m = L$ (allowing arbitrary non-integral generators and zero-cost cyclic steps per `IR61 Theorem 1`, `brox/f9579a49/research/independent/63-small-generators.md:25-45`) satisfies
> $$\max_i r_i \eta_i \;>\; \frac{1}{80}\,\frac{\sqrt{p}\,(\log\log(2p))^{3/2}}{(\log(2p))^2}.$$
> Using Voutier's (1996) constant $1/4$ sharpens $\frac{1}{80}$ to $\frac{1}{11}$; under Lehmer's conjecture ($\log M(u) \ge \log\lambda_L > 0.1623$), $\max_i r_i \eta_i > \frac{1}{10}\sqrt{\frac{p}{\log(3p)}}$. For integral IR60 towers (`brox/d9cd78fc/research/independent/62-fourier-towers.md:9-23`), $\max_i r_i h_\square(\theta_i) \ge \max_i r_i \eta_i$ satisfies the exact same lower bounds.

**Proof.**
- **Mixed signature ($1 \le s \le p - 1$), Case 2b with $1 \le s < p/2$:** Taking the geometric mean of Theorem C(3) and Theorem D(3) cancels $s$ identically:
  $$r\eta \ge \sqrt{\left(\frac{\log 2}{10}\,\frac{s}{\log(3p)}\right)\left(\frac{p}{215 s}\left(\frac{\log\log(2p)}{\log(2p)}\right)^3\right)} = \sqrt{\frac{\log 2}{2150}}\,\frac{\sqrt{p}\,(\log\log(2p))^{3/2}}{(\log(2p))^{3/2}(\log(3p))^{1/2}}.$$
  For all $p \ge 1$, $3p < 4p^2 = (2p)^2 \implies \log(3p) < 2\log(2p)$, replacing $2150$ by $4300$. Since $6400\log 2 > 4300$ (`NonCM.py` C6), $\sqrt{\frac{\log 2}{4300}} > \frac{1}{80}$. (Replacing $215$ by $4$ gives $\sqrt{\frac{\log 2}{80}} > \frac{1}{11}$ since $121\log 2 > 80$.)
- **All remaining cases (linear in $p$, strictly dominating the $\tilde{\Omega}(\sqrt{p})$ bound for all $p \ge 11$):**
  - Mixed signature, Case 2b with $s \ge p/2$: $r\eta > \frac{2p}{5}$ (Theorem C(2)).
  - Mixed signature, two-step tower or Case 1: $r\eta \ge p c > 0.238 p$ (Theorems A & B).
  - Mixed signature, Case 2a: $r\eta \ge \frac{p\log 2}{3} > 0.231 p$ (Theorem B).
  - Totally real ($s = p$): $r\eta \ge p c$ (`rounds/087/Projective.md:5`).
  - CM ($s = 0$): $r\eta \ge \frac{p\log 2}{144}$ (`rounds/088/Barrier.md:5`), which exceeds $\frac{1}{11}\frac{\sqrt{p}(\log\log(2p))^{3/2}}{(\log(2p))^2}$ for all $p \ge 11$ (at $p = 11$, $11\log(2)/144 \approx 0.05295 > 0.0378 > 0.00520$).
- **IR60 integral towers:** If $\theta \in \mathcal{O}_E$, then every finite valuation is $\ge 0$, so $a_{\mathfrak{p}} \ge 0$ in `IR61 §2 (3)` (`brox/f9579a49/research/independent/63-small-generators.md:69`), giving $\eta \le \frac{1}{k}\sum_\sigma \log H_\sigma \le h_\square(\theta)$. $\square$

---

## 3. Explicit Algebraic and Unit Obstruction to Linear $\Omega(p)$ via Unit-Only Arguments

Theorem E establishes that no quadratic enlargement of $F_p$ of any signature can achieve polylogarithmic cost $O((\log p)^A)$ (ruling out `rounds/088/Escape.md:9,29`-style savings). We now establish **why** the CM linear argument of `rounds/088/Barrier.md:27-31` fails to yield a linear $\Omega(p)$ bound across all mixed-signature quadratic extensions, and why unit-only arguments hit a sharp obstruction at $\Theta(\sqrt{p})$.

### 3.1 Explicit Zero-Finite-Height Unit Escape on $F_p$ Itself

On $F_p = \mathbb{Q}(\alpha_p)$ ($f_p = C_p - 3 S_p$), exact Sturm root counting proves that for $p \in \{5, 7, 11, 13\}$ (and by `rounds/087/Barrier.md:16` for all primes $p \ge 5$), $f_p$ has $p - 1$ roots in $(-2, 2)$ and $1$ root in $(3605/1000, 361/100) \subset (2, 4)$ (`NonCM.py` D1). Therefore:
- $L_p := F_p(\sqrt{\alpha_p^2 - 4})$ is a **non-CM quadratic extension** of $F_p$ with $s = 1$ and signature $(r_1, r_2) = (2, p - 1)$.
- $u_p := \frac{\alpha_p + \sqrt{\alpha_p^2 - 4}}{2} \in U_1(L_p/F_p) \subset \mathcal{O}_{L_p}^\times$ satisfies $u_p^2 - \alpha_p u_p + 1 = 0$, is a **primitive Salem unit** ($\mathbb{Q}(u_p) = L_p$) with $2(p - 1)$ conjugates on $|z| = 1$ and $2$ real conjugates $\lambda_p \in (330/100, 331/100)$ and $\lambda_p^{-1}$.
- Crucially, **$u_p$ has zero finite-place height ($\eta_{\text{fin}}(u_p) = 0$)** while remaining non-torsion. This directly refutes extending `rounds/088/Barrier.md:27-31`'s Kronecker/finite-place valuation mechanism to non-CM quadratic extensions (verified in `NonCM.py` D1 and NC5).

### 3.2 Explicit Small-House Non-CM Quadratic Units Defeating Constant Barriers

To show that unit and signature constraints alone cannot force any fixed constant lower bound $\eta \ge c_0 > 0$ (such as `rounds/087/Barrier.md:28`'s $\frac{\log 2}{2} \approx 0.3466$ or `rounds/087/Projective.md:5`'s $c \approx 0.2387$), we verify two explicit non-CM quadratic extensions with exact Sturm chains and mod-$p$ irreducibility (`NonCM.py` D2, D3):

1. **Lehmer's quintic $K_5$ and $L_{10} = K_5(\sqrt{v^2 - 4})$ ($s = 1$, signature $(2, 4)$):**
   - $P_L(v) = v^5 + v^4 - 5v^3 - 5v^2 + 4v + 3$ is irreducible mod $17$, hence irreducible over $\mathbb{Q}$, with $z^5 P_L(z + z^{-1}) = L(z) = z^{10} + z^9 - z^7 - z^6 - z^5 - z^4 - z^3 + z + 1$.
   - $L(z)$ has mod-$3$ factor degrees $(2, 8)$ and mod-$17$ factor degrees $(5, 5)$ (empty common proper subset sum), proving $L(z)$ irreducible of degree $10$ over $\mathbb{Q}$.
   - Exact Sturm counts prove $P_L$ has $4$ roots in $(-2, 2)$ and $1$ root in $(2026/1000, 2027/1000)$, so $u_L \in U_1(L_{10}/K_5)$ has $\overline{|u_L|} = \lambda_L \in (1176/1000, 1177/1000)$ and
     $$\eta(u_L) = \log\lambda_L < \frac{17}{100} < c = \frac{1}{4}\log(3\sqrt{3}/2) < \frac{\log 2}{2}.$$
2. **Quadratic lift $K_{10} = \mathbb{Q}[w]/(P_L(w^2 - 2))$ and $L_{20} = K_{10}(\sqrt{w^2 - 4})$ ($s = 2$, signature $(4, 8)$):**
   - $P_{L2}(w) := P_L(w^2 - 2) = w^{10} - 9w^8 + 27w^6 - 31w^4 + 12w^2 - 1$ has mod-$3$ factor degrees $(2, 8)$ and mod-$17$ factor degrees $(5, 5)$, hence is irreducible of degree $10$ over $\mathbb{Q}$.
   - Exact Sturm counts prove all $10$ roots of $P_{L2}$ are real: $8$ in $(-2, 2)$ and $2$ outside $[-2, 2]$, namely one in $(-2007/1000, -2006/1000)$ and one in $(2006/1000, 2007/1000)$.
   - Because $K_{10}$ is totally real while $u_2$ (with $u_2 + u_2^{-1} = w$, satisfying $L(u_2^2) = 0$) is non-real at $8$ embeddings, $u_2 \notin K_{10}$, forcing $[\mathbb{Q}(u_2) : \mathbb{Q}] = 20$ (so $L(z^2)$ is irreducible of degree $20$ over $\mathbb{Q}$, even though it splits modulo every prime $p$).
   - Its primitive reciprocal unit $u_2 \in U_1(L_{20}/K_{10})$ has $16$ conjugates on $|z| = 1$, $s = 2$ real pairs $(\pm\sqrt{\lambda_L}, \pm\lambda_L^{-1/2})$, $\overline{|u_2|} \in (1084/1000, 1085/1000)$, and
     $$\eta(u_2) = \log\overline{|u_2|} = \frac{1}{2}\log\lambda_L < \frac{82}{1000} < \log\lambda_L,$$
     strictly beating even Lehmer's Salem house while achieving exact equality in $M(u_2) = \overline{|u_2|}^s$ (`NonCM.py` D3).

### 3.3 Potential-Theoretic Scaling and Structural Limits

1. **Why $\tilde{\Omega}(\sqrt{p})$ is the natural limit of unit-only arguments at $b = 2$:** By Robinson (1962), every interval $[-2, 2 + \varepsilon]$ ($\varepsilon > 0$) has logarithmic capacity $1 + \varepsilon/4 > 1$ and contains infinitely many complete sets of conjugate algebraic integers. For any such totally real integer $v$ of degree $d$ with $d - s$ conjugates in $(-2, 2)$ and $s \ge 1$ conjugates in $(2, 2 + 4\sinh^2\eta]$, the non-CM quadratic extension $L = \mathbb{Q}(v)(\sqrt{v^2 - 4})$ admits the primitive reciprocal unit $u \in U_1(L/\mathbb{Q}(v))$ with $\log\overline{|u|} \le 2\eta \to 0$. Under the equilibrium arcsine measure on $[-2, 2 + 4\sinh^2\eta]$, the root fraction above $2$ is $s/d \sim \frac{2}{\pi}\eta$ and the log Mahler measure is $\log M(u) \sim d\eta^2$. Setting $\log M(u) = \Theta(1)$ pins the extremal regime to
   $$s \asymp \sqrt{d}, \qquad \eta \asymp \frac{1}{\sqrt{d}}, \qquad r\eta = 2d\eta \asymp \sqrt{d},$$
   matching Theorem E up to logarithmic factors! Consequently, upgrading Theorem E to a **linear** $\Omega(p)$ bound for $F_p$ cannot come purely from the unit/signature properties yielded by `rounds/088/Unit.md`: it requires either arithmetic/discriminant rigidity specific to $F_p$ ruling out small-house elements $v \in \mathcal{O}_{F_p}$ in $[-2, 2 + O(1/p)]$, or (at $s = O(1)$) Lehmer's conjecture.
2. **Why $b \ge 3$ remains open beyond `rounds/088/Unit.md`:** Three ingredients specific to $b = 2$ fail at $b \ge 3$: (i) Theorem A's subfield rigidity ($K = \mathbb{Q}$) no longer holds because $K$ may have degree $k \in \{2, \dots, b\}$; (ii) $N_{L/F_p}(\theta) \in \mathbb{Q}^\times$ no longer forces pairwise inverse symmetry $[\theta_j^{-1}] = [\theta_j]$; and (iii) non-real conjugates of units in $L$ need no longer lie on $|z| = 1$ (since $z + z^{-1} \in \mathbb{R} \iff z \in \mathbb{R}^\times \lor |z| = 1$ is specific to quadratic extensions of totally real fields).

---

## 4. Exact Concordance with `studies/NonCM/NonCM.py`

Every numerical inequality, algebraic identity, finite Galois check, polynomial example, and falsification test in this document is verified with **zero floating-point arithmetic** (`int`, `fractions.Fraction`, exact integer `math` ops, `itertools`) in `studies/NonCM/NonCM.py`:

| Section / Result | `NonCM.py` Check ID | What is Verified (Zero Floats) |
|---|---|---|
| §1.2 `IR61 §7` SOS identity | `A1` | $4 - 27 t^2(t^2-1)^2 = (1-3t^2)^2(4-3t^2) \ge 0$ on polynomial coeffs & grid |
| §1.5 Threshold redundancy | `A2` | $3^{27} > 2^{26}$, $3^9 > 2^{14}$, certified $\frac{\log 2}{9b^4} < \frac{c}{b^2}$ for $1 \le b \le 10$ |
| §1.5 Farey denominator grid | `A3` | Exact gap $\frac{1}{3b(3b-1)} > \frac{1}{9b^2}$ for $1 \le b \le 12$ |
| §2.2 Sharp $b=2$ symmetric gap | `A4` | Exact min nonzero $|2a/e - m| = 1/3$ for $e \in \{1, 2, 3, 4, 6\}$ |
| §1.1, §2.1 $F_p$ ramification & $\operatorname{Frob}_7$ | `A5` | Derivative identity, char-2 mult $\le 2$, odd-$\ell$ Hasse mult $\le 3$, mod-7 values at $p \in \{11, 347\}$ |
| §1.3–1.4 Non-abelian `Unit.md` ($b=2, k=1$) | `B1` | $G = C_2 \wr S_3$ (order 48), sharp equality $\max|D_j - D_i| = b k \eta_w = 10/3$ |
| §1.4 Non-normal $H_i \le H$ ($b=3, k=1$) | `B2` | $G = S_3 \times S_3$ (order 36), left cosets $h H_i$ constant, right cosets fail |
| §1.3–1.4 Nontrivial base $k=2$, $K \not\subset M$ | `B3` | $G = S_3 \times C_2$ (order 12), $H = C_2$, $b=2, k=2, r=3$ |
| §1.5 Replay of `rounds/088/check.py:77-82` | `B4` | Cyclic orbit shift checks for $2 \le n \le 6$ |
| §2.2 Case 1 norm & Case 2b $q = 5/7$ cancel | `B5` | Local norm inequality (incl. negative log-moduli) & $q = 5/7$ product-formula cancel |
| §2.3 Certified $2\sinh(1/5) < 1/2$ | `C1` | Exact Taylor series + geometric tail bound in `Fraction` |
| §2.3 Pairwise Vandermonde cancellation | `C2` | Exact rational check of $(L^b - L^a)(L^{-a} - L^{-b}) = (L^{(b-a)/2} - L^{-(b-a)/2})^2$ |
| §2.3 Theorem C $N$-bound | `C3` | Certified $(N-1)\log 2 \ge \frac{p-s}{s}\log N$ and $N-1 \le 4A\log(2A)$ across $(p, s)$ grid |
| §2.4 Confluent Vandermonde formula | `C4` | Exact $\det(W) = \prod_{a<b}(x_b - x_a)^{m_a m_b}$ with Hasse derivatives (zero factorials) |
| §2.4 Fermat resultant divisibility | `C5` | $q^d \mid \operatorname{Res}(P(X), P(X^q)) \ne 0$ for 4 non-cyclotomic polys incl. Lehmer $L(z)$ |
| §2.4–2.5 Theorems D & E exact constants | `C6` | $q_r \le 2r\log(r+2)$ ($r \le 200$), $90^3 < 9^9$, $22/9 < 5/2$, $1715/8 < 215$, $6400\log 2 > 4300$, $d=22$ master bound $> 14/1000$ |
| §3.1 $F_p$ Salem unit ($p \in \{5, 7, 11, 13\}$) | `D1` | Exact Sturm counts ($p-1$ in $(-2,2)$, $1$ in $(3.605, 3.61)$), $\overline{|u_p|} \in (3.30, 3.31)$ |
| §3.2 Lehmer quintic $K_5 \subset L_{10}$ ($s=1$) | `D2` | Exact irred mod $3, 17$, Sturm counts, $\lambda_L \in (1.176, 1.177)$, $\eta(u_L) < 0.17 < c < \frac{\log 2}{2}$ |
| §3.2 Quadratic lift $K_{10} \subset L_{20}$ ($s=2$) | `D3` | Exact irred of $P_L(w^2-2)$ mod $3, 17$, Sturm counts ($8$ in $(-2,2)$, $2$ outside), $\overline{|u_2|} \in (1.084, 1.085)$, $\eta(u_2) < 0.082 < \log\lambda_L$ |
| Negative Control 1 | `NC1` | Dropped $H$-norm condition on $C_2 \wr S_3 \implies$ `Unit.md` bound $D_i \le b k \eta_w$ fails ($10 > 10/3$) |
| Negative Control 2 | `NC2` | Right cosets $H_i h$ on non-normal $H_i \le S_3 \implies$ constancy fails |
| Negative Control 3 | `NC3` | Unbounded ramification $e = p$ (`rounds/088/Escape.md`) $\implies$ gap $2/127 < 1/36$, $\eta < \frac{\log 2}{144}$ at $p = 2647$ |
| Negative Control 4 | `NC4` | Cyclotomic torsion $\Phi_5(X)$ in Theorem D $\implies \operatorname{Res}(\Phi_5(X), \Phi_5(X^2)) = 0$ |
| Negative Control 5 | `NC5` | CM constant-archimedean-modulus claim on $L_{10}/K_5 \implies$ fails (only $4 < 5$ roots in $(-2, 2)$) |
| Negative Control 6 | `NC6` | Dropped nonsolvable hypothesis in Theorem A ($D_{10}$, $p=5$) $\implies 5 \ne 1$ degree-$5$ subfields |

---

## 5. Cited `the source notes` Sources

- `rounds/088/Unit.md:1-19`
- `rounds/088/Barrier.md:1-33`
- `rounds/088/Escape.md:1-29`
- `rounds/088/check.py:1-84`
- `rounds/088/Status.md:1-13`
- `rounds/087/Barrier.md:1-30`
- `rounds/087/Projective.md:1-21`
- `rounds/087/Density.md:1-25`
- `brox/f9579a49/research/independent/63-small-generators.md:25-45,56-100,232-245`
- `brox/d9cd78fc/research/independent/62-fourier-towers.md:7-40`
- `formal/CMBridge.lean:1-40` (inspected; covers only trace recurrence and two scalar lemmas for `Escape.md`, not `Unit.md`)
