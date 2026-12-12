# Rigorous Audit of `rounds/079/Wild.md` and Descent Comparison with DSR1

- **Status / Label**: `local conditional deduction` (unreviewed reading deliverable; no P0 exit claim; `established proof` intentionally withheld pending independent review)

---

## Main claim

We audited every algebraic, $p$-adic, and global step of `rounds/079/Wild.md:1-35` together with its exact arithmetic script `rounds/079/wild.py:1-34`, its logarithmic-different source `brox/main/manuscript/02-logarithmic.md:60-84` (Theorem L3), and its controlled-descent benchmark `brox/main/manuscript/14-controlled-descent.md:7-66` (Theorems DSR1–DSR2).

1. **Upper bound $B(n)$ and comparisons (`rounds/079/Wild.md:5-21`)**: **Sound.** Every step of the upper bound $W(L/K) \le B(n)$ and its comparisons with $\log\operatorname{lcm}(1,\dots,n)$ holds without gap for all $n \ge 1$ and all degree-$n$ number-field extensions $L/K$. We sharpen two points:
   - The lower bound $x\lfloor n/x \rfloor > n/2$ is *strict* for every integer $1 \le x \le n$, giving $B(n) > \frac{1}{2}\log\operatorname{lcm}(1,\dots,n)$ strictly for all $n \ge 2$ (equality at $n=1$). Asymptotically $B(n) \sim \frac{\pi^2}{12} n \approx 0.8225\,n$ (under the Prime Number Theorem), saving only a constant factor $1 - \frac{\pi^2}{12} \approx 17.75\%$ relative to $\log\operatorname{lcm}(1,\dots,n) = \psi(n) \sim n$.
   - Term-by-term comparison with Legendre's formula yields $B(n) < \log(n!)$ strictly for every $n \ge 3$ (equality at $n \in \{1, 2\}$).
   - At $p = 2$, equality $W_2(L/\mathbb{Q}) = B_2(n)$ uniquely forces the splitting type $\{(2^a, 1) : \text{bit } a \text{ of } n \text{ is } 1\}$. Consequently, for every $n$ with binary digit sum $s_2(n) \ge 3$ (starting at $n = 7$), **$2$ is an essential common index divisor** of every optimal degree-$n$ field $L/\mathbb{Q}$ (no optimal field is monogenic at $2$, and $v_2(\operatorname{disc} P) > v_2(\operatorname{Disc} L)$ for every integral defining polynomial $P$).

2. **Simultaneous local-to-global attainment (`rounds/079/Wild.md:23-29`)**: **Sound once four compressed steps are made explicit.** No fatal flaw exists at $p = 2$, composite degrees, repeated degrees, or small degrees ($n = 1, 2, 3$). The four omitted justifications we fill explicitly are:
   - **(G1)** Why the inverse-Jacobian norm exponent satisfies $b \ge 0$ (required both for the Lipschitz bound $\rho^{d-1} \le \rho$ on $B(0, \rho)$ and for $p^{-b-3-M} \le p^{-M-1}$): because $f_j \in \mathbb{Z}_p[X]$ gives $\|D\|_{\mathrm{op}} \le 1$, hence $\|D^{-1}\|_{\mathrm{op}} \ge 1$.
   - **(G2)** Why the $\ell^\infty$ operator norm of $D^{-1}$ equals its max matrix entry and why the nonlinear remainder $R(h)$ has Lipschitz constant $\le \rho$ on $B(0, \rho)$ with zero combinatorial blowup: both rely strictly on the non-Archimedean ultrametric inequality and multiplicativity of the Gauss norm on $\mathbb{Q}_p[X]$.
   - **(G3)** Exact derivative-margin threshold and integer back-translation: since $c_i \in \mathbb{Z} \subset \mathbb{Z}_p$, $h_i^*(Y+c_i)$ inherits divisibility by $p^{b+3+M}$. For $m = p^a$ ($a \ge 1$), the **exact sharp uniform threshold** on lower nonconstant coefficients $\beta_j$ is $v_p(\beta_j) \ge v_p(m) + 1$ (at $v_p(\beta_1) = v_p(m)$, the $j=1$ derivative term strictly drops $d_w$; see Negative Control NC1). Thus `rounds/079/Wild.md:27`'s choice $M \ge \max_m v_p(m) + 1$ gives $v_p(\beta_j) \ge b+3+M \ge \max_m v_p(m) + 4$, a surplus of at least $3$ valuations above the sharp threshold (and ensures $v_p(\beta_0) \ge 2$ for Eisenstein preservation even without relying on $+b+3$).
   - **(G4)** Distinctness, local-vs-global order, and auxiliary prime redundancy: distinctness $\|\tilde{f}_j - \tilde{f}_i\|_p = \|f_j - f_i\|_p \ge p^{-b} > 0$ holds *already* at radius $p^{-b-3}$ without extra shrinking (testing $D$ on $h_i = 1, h_j = -1$). Local Eisenstein monogenicity $\mathcal{O}_{L_w} = \mathbb{Z}_p[\pi_w]$ secures the exact local differents even when $s_p(n) > p$ forces a nontrivial global index $p \mid [\mathcal{O}_L : \mathbb{Z}[\alpha]]$ (NC6). Finally, imposing Eisenstein at an auxiliary prime $q > n$ is valid and harmless (tame, contributing $0$ to $W$), and is in fact **strictly redundant** for global irreducibility once the base-$p$ local factorizations hold at all $p \mid n$ (since every $\mathbb{Q}$-factor degree must be divisible by $\prod_{p \mid n} p^{v_p(n)} = n$).

3. **Comparison with DSR1 in actual controlled descent (`brox/main/manuscript/14-controlled-descent.md:7-66`)**:
   - **Qualitative DSR2 viability**: For fixed $(g, n, d, \epsilon)$, replacing a Galois extension of bounded degree $N$ by a non-Galois extension of bounded degree $N$ unramified outside a fixed $B^+$ **does not break the leading coefficient $(1+\epsilon)$** in DSR2 (`14-controlled-descent.md:65`), because $(1+\epsilon) B(N)$ remains a curve- and height-independent additive constant.
   - **Quantitative / effective breakdown**: Replacing DSR1's Galois bound $\log M_{g,n}$ by $B(M_{g,n})$ at the same degree $N = M_{g,n}$ inflates the additive descent budget by $\Theta(M_{g,n}/\log M_{g,n})$: a factor $> 2.006$ at $(g,n)=(0,3)$ ($M_{0,3}=6$), $> 5.801$ at $(0,4)$ ($M_{0,4}=24$), $> 19.9$ at $(0,5)$ ($M_{0,5}=120$), $> 89.8$ at $(0,6)$ ($M_{0,6}=720$), $> 1880$ at $(1,1)$ ($M_{1,1}=23040$, blowing $\log M_{1,1} \approx 10.05$ up to $B(23040) > 18900$), and $> 2.27 \times 10^{16}$ at $(2,1)$ ($M_{2,1} = 2815842631680000000$). This is catastrophic for effective constants (`F0.5d`, `brox/main/MASTER_PLAN.md:19`) and super-exponential if $n$ grows.
   - **Descent architecture**: DSR1's field $E/K$ is inherently Galois (`14-controlled-descent.md:27`), so DSR1 keeps its tight $\log M_{g,n}$ bound untouched. Conversely, if a descent step needs only a single non-Galois degree-$n$ extension $L/K$, charging $B(n) \sim \frac{\pi^2}{12} n$ strictly beats passing to its degree-$n!$ Galois closure and charging $\log(n!) \sim n\log n$ (for all $n \ge 3$). Moreover, by L3 additivity (`02-logarithmic.md:70-76`), any **subnormal tower of Galois extensions** $K = K_0 \subset \dots \subset K_s = L$ still obeys the Galois bound $W(L/K) \le \log([L:K])$.
   - **P0 scope boundary**: Per `rounds/079/Wild.md:35`, `rounds/080/Status.md:7`, and `brox/main/MASTER_PLAN.md:18,22,23,97`, this analysis settles a local descent-cost inequality only and does not advance or satisfy the P0 exit gate.

---

## Part 1: Audit of the Upper Bound $B(n)$, L3 Linkage, and $\operatorname{lcm}$ / $n!$ Comparisons

### 1.1 Exact Linkage with Theorem L3

In `brox/main/manuscript/02-logarithmic.md:52-66,78-84`, for a number-field extension $L/K$ of degree $n = [L:K]$ and a reduced finite-prime divisor $B$ on $\operatorname{Spec}\mathcal{O}_K$ with reduced inverse image $B_L$, Theorem L3 states:
$$r_L(B_L) + d_L = r_K(B) + d_K + \frac{1}{[L:\mathbb{Q}]} \sum_{w} E_w \log Nw, \qquad E_w = \begin{cases} \delta_{w/v} - (e_{w/v}-1), & v \in B, \\ \delta_{w/v}, & v \notin B. \end{cases}$$
In `rounds/079/Wild.md:5-9`, $d_w := \delta_{w/v}$ and
$$W(L/K) := \frac{1}{[L:\mathbb{Q}]} \sum_{w} (d_w - e(w/v) + 1)\log Nw.$$
- **When $B$ contains all primes of $K$ that ramify in $L/K$**: every $w \mid v$ with $v \notin B$ has $e(w/v) = 1$ and $d_w = 0$, so $E_w = 0 = d_w - e(w/v) + 1$. Thus the L3 normalized excess equals $W(L/K)$ identically (`rounds/079/Wild.md:9`).
- **For arbitrary $B$**: rewriting $E_w = (d_w - e(w/v) + 1) + \mathbf{1}_{v \notin B}(e(w/v) - 1)$ separates the wild excess $W(L/K)$ from the tame ramification term outside $B$. (Note: if a wildly ramified prime lies outside $B$, its wild part $d_w - e + 1$ stays inside $W(L/K)$ and its tame part $e - 1$ goes into the outside-$B$ residual.)
- **Important support caveat**: In `rounds/079/Wild.md:13,29`, the attainment theorem explicitly allows $B$ to vary with $L$ ("The boundary here may vary with $L$"). By contrast, DSR1 (`14-controlled-descent.md:19,33,35`) restricts ramification to the fixed enlarged set $B^+ = B \cup \{v : v \mid 15\}$ (or $B$ when $g=0$). We return to this distinction in Part 3.

### 1.2 Proof Audit of the Upper Bound $W(L/K) \le B(n)$

Let $v$ be a finite place of $K$ above rational prime $p$, and $w \mid v$ a place of $L$ with ramification index $e = e(w/v)$ and residue degree $f = f(w/v)$. Valuations are normalized to have value group $\mathbb{Z}$ (`rounds/079/Wild.md:17`), so $v_v(p) = e(v/p)$ and $\operatorname{ord}_w(e) = e(w/p) v_p(e) = e \cdot v_v(p) \cdot v_p(e)$.

1. **Local different estimate (`14-controlled-descent.md:46-49`, `rounds/079/Wild.md:17`)**: Passing to the maximal unramified subextension $T/K_v$ (different $(1)$) and taking the Eisenstein minimal polynomial $g(X) = X^e + \sum_{j=0}^{e-1} a_j X^j$ of a uniformizer $\pi_w$ of $L_w/T$, we have $\mathcal{O}_{L_w} = \mathcal{O}_T[\pi_w]$ and $\mathfrak{D}_{L_w/T} = (g'(\pi_w))$. The nonzero terms $j a_j \pi_w^{j-1}$ ($1 \le j \le e$, $a_e = 1$) of $g'(\pi_w)$ have $w$-valuations
   $$v_w(j a_j \pi_w^{j-1}) = e v_T(j a_j) + j - 1 \equiv j - 1 \pmod{e},$$
   which are pairwise distinct modulo $e$. By the ultrametric inequality,
   $$d_w = v_w(g'(\pi_w)) = \min_{1 \le j \le e} v_w(j a_j \pi_w^{j-1}) \le v_w(e \pi_w^{e-1}) = e - 1 + e v_v(p) v_p(e).$$
   Thus $d_w - e + 1 \le e v_v(p) v_p(e)$ holds unconditionally for all $e \ge 1$ (including $e = 1$, where both sides are $0$).

2. **Partition mass bound (`rounds/079/Wild.md:17-19`)**: For fixed $v \mid p$, the fundamental identity gives $\sum_{w \mid v} f_w e_w = n$. Expanding $v_p(e_w) = \sum_{a \ge 1} \mathbf{1}_{p^a \mid e_w}$:
   $$\sum_{w \mid v} f_w e_w v_p(e_w) = \sum_{a \ge 1} \sum_{\substack{w \mid v \\ p^a \mid e_w}} f_w e_w.$$
   For each $a \ge 1$, every summand $f_w e_w$ in the inner sum is a positive integer multiple of $p^a$, and their sum is at most $\sum_{w \mid v} f_w e_w = n$. The greatest multiple of $p^a$ not exceeding $n$ is $p^a \lfloor n/p^a \rfloor$ (which vanishes for $p^a > n$). Hence
   $$\sum_{w \mid v} f_w e_w v_p(e_w) \le \sum_{\substack{a \ge 1 \\ p^a \le n}} p^a \lfloor n / p^a \rfloor.$$

3. **Global normalization (`rounds/079/Wild.md:21`)**: Since $\log Nw = f(w/p)\log p = f(w/v) f(v/p)\log p$, multiplying by $v_v(p) f(v/p)\log p$ and summing over $v \mid p$ uses $\sum_{v \mid p} v_v(p) f(v/p) = [K:\mathbb{Q}]$ and $[L:\mathbb{Q}] = n [K:\mathbb{Q}]$:
   $$W_p(L/K) := \frac{1}{[L:\mathbb{Q}]} \sum_{v \mid p} \sum_{w \mid v} (d_w - e(w/v) + 1)\log Nw \le \frac{1}{n} \sum_{\substack{a \ge 1 \\ p^a \le n}} p^a \lfloor n/p^a \rfloor \log p =: B_p(n).$$
   Summing over all primes $p$ (with $B_p(n) = 0$ for $p > n$) gives $W(L/K) \le B(n)$ (`rounds/079/Wild.md:11,13`). Edge cases $n=1$ ($B(1)=0$) and $n=2$ ($B(2)=\log 2$) hold cleanly.

### 1.3 Equality Characterization, 2-adic Rigidity, and Essential Index Divisors

**Theorem 1.1 (Equality characterization and 2-adic non-monogenicity).**
Fix a prime $p \le n$ and write $n = \sum_{a \ge 0} c_a p^a$ ($0 \le c_a \le p-1$). For a place $v \mid p$, equality $\sum_{w \mid v} f_w e_w v_p(e_w) = \sum_{a \ge 1} p^a \lfloor n/p^a \rfloor$ holds if and only if
$$\sum_{\substack{w \mid v \\ p^a \parallel e_w}} f_w e_w = c_a p^a \qquad \text{for every } a \ge 0.$$
In particular, at $p = 2$ (where every $c_a \in \{0, 1\}$):
1. Whenever $c_a = 1$, the sum $\sum_{2^a \parallel e_w} f_w e_w = 2^a$ forces a **unique** place $w_a \mid v$ with $2^a \parallel e_{w_a}$, and it must satisfy $e_{w_a} = 2^a$ and $f_{w_a} = 1$.
2. Therefore, for every degree-$n$ extension $L/\mathbb{Q}$ attaining $W(L/\mathbb{Q}) = B(n)$, the splitting type of $(2)$ in $\mathcal{O}_L$ is **uniquely forced** to be $\{(2^a, 1) : c_a = 1\}$, consisting of exactly $s_2(n) = \sum_a c_a$ distinct primes of residue degree $1$.
3. Whenever $s_2(n) \ge 3$ (the smallest being $n = 7, 11, 13, 14, 15, \dots$), $\mathcal{O}_L / 2\mathcal{O}_L$ surjects onto $\mathbb{F}_2^{s_2(n)}$ and therefore admits at least $3$ distinct $\mathbb{F}_2$-algebra homomorphisms to $\mathbb{F}_2$, whereas $\mathbb{Z}[\alpha]/2\mathbb{Z}[\alpha] \cong \mathbb{F}_2[X]/(\bar{P})$ admits at most $2$ (evaluation at $0$ and $1$). Hence $2 \mid [\mathcal{O}_L : \mathbb{Z}[\alpha]]$ for **every** $\alpha \in \mathcal{O}_L$: **$2$ is an essential common index divisor** of every optimal field $L/\mathbb{Q}$ with $s_2(n) \ge 3$.

*Proof.* Equality in the sum over $a \ge 1$ holds iff $S_a := \sum_{p^a \mid e_w} f_w e_w = p^a \lfloor n/p^a \rfloor$ for all $a \ge 1$ (with $S_0 = n$ automatic). Subtracting $S_{a+1}$ from $S_a$ gives $\sum_{p^a \parallel e_w} f_w e_w = p^a \lfloor n/p^a \rfloor - p^{a+1}\lfloor n/p^{a+1} \rfloor = c_a p^a$. At $p=2$, $c_a = 1$ allows only one positive multiple of $2^a$ summing to $2^a$, proving (1)–(2); the $\mathbb{F}_2$-homomorphism count gives (3). $\square$

*Contrast at odd $p$*: When $c_a \ge 2$ at an odd prime $p$, the optimal partition is **not** unique (e.g., at $p=3, n=6$, $(e,f) \in \{(3,1),(3,1)\}$, $\{(6,1)\}$, and $\{(3,2)\}$ all yield $f e v_3(e) = 6$). Verified exhaustively in `WildSharp.py` for $1 \le n \le 40$ at $p=2$ (unique optimum in all 40 cases) and $p=3, n=6$; $p=5, n=10$ (non-unique).

*Structural consequence for `rounds/079/Wild.md:27,33`*: Theorem 1.1 proves that the non-unit Jacobian inverse norm $p^b$ ($b \ge 1$) in `rounds/079/Wild.md:27` is **genuinely indispensable** at $p = 2, s_2(n) \ge 3$ (no choice of centers can yield mod-$2$ coprime factors with $b=0$), and that the Dedekind index-1 shortcut used for the cubic witness $X^3 - 9X + 6$ in `rounds/079/Wild.md:33` cannot generalize to $n = 7$ (confirmed quantitatively by NC6).

### 1.4 Comparisons with $\log\operatorname{lcm}(1, \dots, n)$, $\log(n!)$, and $\log n$

Write $\psi(n) = \log\operatorname{lcm}(1, \dots, n) = \sum_{p^a \le n,\, a \ge 1} \log p$. Comparing term-by-term:
$$B(n) = \sum_{\substack{p^a \le n \\ a \ge 1}} \frac{p^a \lfloor n/p^a \rfloor}{n} \log p, \qquad \log(n!) = \sum_{\substack{p^a \le n \\ a \ge 1}} \lfloor n/p^a \rfloor \log p.$$

1. **Strict upper bound vs $\log\operatorname{lcm}(1,\dots,n)$ (`rounds/079/Wild.md:13`)**: For each prime power $x = p^a \le n$, $\frac{x\lfloor n/x \rfloor}{n} \le 1$, with equality iff $x \mid n$. For $n \ge 3$, $n - 1 \ge 2$ is coprime to $n$, so every prime factor $q \mid (n-1)$ satisfies $q \le n - 1 < n$ and $q \nmid n$ (if $n-1$ is itself a prime power, $n-1 \nmid n$ directly). Hence $B(n) < \log\operatorname{lcm}(1,\dots,n)$ iff $n \ge 3$ (equality at $n=1,2$).
2. **Strict lower bound vs $\frac{1}{2}\log\operatorname{lcm}(1,\dots,n)$ (`rounds/079/Wild.md:13`)**: For every integer $1 \le x \le n$, let $q = \lfloor n/x \rfloor \ge 1$. Then $n < (q+1)x \le 2qx = 2 x \lfloor n/x \rfloor$, so $x\lfloor n/x \rfloor > n/2$ *strictly*. Hence $B(n) > \frac{1}{2}\log\operatorname{lcm}(1,\dots,n)$ strictly for all $n \ge 2$ (equality $0=0$ at $n=1$).
3. **Elementary lower bound $\operatorname{lcm}(1,\dots,n) \ge 2^n/(n+1)$ (`rounds/079/Wild.md:13`)**: By Legendre's valuation formula, for every prime $p$ and $0 \le k \le n$,
   $$v_p\!\left(\binom{n}{k}\right) = \sum_{j=1}^{\lfloor \log_p n \rfloor} \left(\left\lfloor \frac{n}{p^j} \right\rfloor - \left\lfloor \frac{k}{p^j} \right\rfloor - \left\lfloor \frac{n-k}{p^j} \right\rfloor\right) \le \lfloor \log_p n \rfloor = v_p(\operatorname{lcm}(1,\dots,n)),$$
   since each summand lies in $\{0, 1\}$ and all terms with $p^j > n$ vanish. Thus $\binom{n}{k} \mid \operatorname{lcm}(1,\dots,n)$ for all $0 \le k \le n$. Since $\sum_{k=0}^n \binom{n}{k} = 2^n$, the maximum binomial coefficient satisfies $\operatorname{lcm}(1,\dots,n) \ge \max_k \binom{n}{k} \ge 2^n/(n+1)$, yielding
   $$B(n) \ge \frac{1}{2}\big(n\log 2 - \log(n+1)\big) = \Omega(n),$$
   which rules out any $O(\log n)$ degree-only bound for arbitrary non-Galois extensions.
4. **PNT asymptotic constant**: Writing $\lfloor n/k \rfloor = \sum_{m \ge 1} \mathbf{1}_{k \le n/m}$ gives $B(n) = \frac{1}{n}\sum_{m=1}^n \sum_{k \le n/m} k\Lambda(k)$. By the Prime Number Theorem, $\sum_{k \le X} k\Lambda(k) = X\psi(X) - \int_1^X \psi(t)\,dt \sim \frac{1}{2}X^2$, so
   $$\frac{B(n)}{n} \longrightarrow \frac{1}{2}\sum_{m=1}^{\infty}\frac{1}{m^2} = \frac{\zeta(2)}{2} = \frac{\pi^2}{12} \approx 0.822467.$$
   Thus $B(n)$ improves on $\log\operatorname{lcm}(1,\dots,n) \sim n$ by a constant factor $\approx 0.8225$, remaining linear in $n$. (Exact rational enclosure at $n=2000$ in `WildSharp.py` certifies $0.80 < B(2000)/2000 < 0.85$ without floats.)
5. **Strict upper bound vs $\log(n!)$**: Comparing $B(n) = \sum_{p^a \le n} \frac{p^a}{n}\lfloor n/p^a\rfloor \log p$ term-by-term with Legendre's $\log(n!) = \sum_{p^a \le n} \lfloor n/p^a\rfloor \log p$, every factor $\frac{p^a}{n} \le 1$, and for $n \ge 3$ the term $p^a = 2$ has $\frac{2}{n} < 1$ with $\lfloor n/2 \rfloor \ge 1$. Therefore:
   $$\log n < B(n) < \min\!\big(\log\operatorname{lcm}(1,\dots,n),\; \log(n!)\big) \qquad \text{for all } n \ge 3$$
   (with $B(n) = \log n = \log\operatorname{lcm}(1,\dots,n) = \log(n!)$ for $n \in \{1, 2\}$). Every inequality above is verified by exact integer comparison in `WildSharp.py` for $1 \le n \le 150$.

---

## Part 2: Step-by-Step Audit of Simultaneous Local-to-Global Attainment

We now audit every step of `rounds/079/Wild.md:23-29`, supplying the four compressed justifications **(G1)–(G4)**.

### 2.1 Local Models and Pairwise Coprimality (`rounds/079/Wild.md:25,27`)

For $n = 1$, there are no primes $p \le 1$ and $L = \mathbb{Q}$ attains $W(\mathbb{Q}/\mathbb{Q}) = 0 = B(1)$ trivially. Fix $n \ge 2$ and a prime $p \le n$. Let $m_1, \dots, m_r$ be the base-$p$ parts of $n$ (so $\sum_{i=1}^r m_i = n$, each $m_i = p^{a_i}$ with $a_i \ge 0$, and at least one part has $a_i \ge 1$ since $p \le n$). Choose pairwise distinct integer centers $c_1, \dots, c_r \in \mathbb{Z}$ and set
$$f_i(X) := (X - c_i)^{m_i} - p \in \mathbb{Z}[X].$$
- Each $f_i(Y + c_i) = Y^{m_i} - p$ is monic Eisenstein at $p$ (for $m_i \ge 2$; monic linear for $m_i = 1$), hence irreducible over $\mathbb{Q}_p$.
- **Pairwise coprimality over $\mathbb{Q}_p$ (even when $c_i \equiv c_j \pmod p$!)**: Two monic irreducible polynomials over $\mathbb{Q}_p$ are coprime iff they are distinct. For $i \ne j$, if $m_i \ne m_j$ they have different degrees; if $m_i = m_j = m \ge 1$, their $X^{m-1}$ coefficients are $-m c_i$ and $-m c_j$, which are unequal in $\mathbb{Q}_p$ (characteristic $0$) because $m \ge 1$ and $c_i \ne c_j$. Hence $f_1, \dots, f_r$ are pairwise coprime in $\mathbb{Q}_p[X]$ for *any* distinct integer centers $c_1, \dots, c_r$, even when $r > p$ forces congruence mod $p$ (or when repeated degrees share congruent centers, as tested for $p=3, n=6, c=[0,3]$ in `WildSharp.py`). Conversely, if $c_i = c_j$ for a repeated degree $m_i = m_j$, coprimality fails and $\det D = 0$ (NC4).

### 2.2 Factorization Jacobian $D$, Filled Gap (G1): $b \ge 0$, and Filled Gap (G2): Ultrametric Norm & Lipschitz Bound (`rounds/079/Wild.md:27`)

Let $F(f_1, \dots, f_r) := \prod_{i=1}^r f_i$. On perturbations $h = (h_1, \dots, h_r) \in V := \bigoplus_{i=1}^r \mathbb{Q}_p[X]_{< m_i}$ ($\dim V = n$),
$$F(f + h) = F(f) + D(h) + R(h),$$
where $D(h) = \sum_{i=1}^r h_i \prod_{j \ne i} f_j \in W := \mathbb{Q}_p[X]_{< n}$ ($\dim W = n$) and
$$R(h) = \sum_{\substack{S \subseteq \{1,\dots,r\} \\ |S| \ge 2}} \left(\prod_{i \in S} h_i\right)\left(\prod_{j \notin S} f_j\right).$$

- **Invertibility of $D$ over $\mathbb{Q}_p$**: If $D(h) = 0$, reducing modulo $f_k$ gives $h_k \prod_{j \ne k} f_j \equiv 0 \pmod{f_k}$. Since $\gcd(f_k, \prod_{j \ne k} f_j) = 1$ in $\mathbb{Q}_p[X]$, $f_k \mid h_k$, forcing $h_k = 0$ because $\deg h_k < \deg f_k$. Since $\dim V = \dim W = n$, $D$ is an isomorphism over $\mathbb{Q}_p$. (Moreover, $D$ is the generalized Sylvester/CRT matrix, with $|\det D| = \prod_{1 \le i < j \le r} |\operatorname{Res}(f_i, f_j)|$, verified across all 29 Jacobian cases in `WildSharp.py`.)
- **Filled Gap (G2a) — Non-Archimedean operator norm**: Equip $V \cong \mathbb{Q}_p^n$ and $W \cong \mathbb{Q}_p^n$ with the coefficient max norm (Gauss norm) $\|u\|_p = \max_k |u_k|_p$. By the ultrametric inequality, for any $A \in M_n(\mathbb{Q}_p)$,
  $$\|A v\|_p = \max_i \left|\sum_j A_{ij} v_j\right|_p \le \left(\max_{i,j} |A_{ij}|_p\right) \|v\|_p,$$
  with equality attained on standard basis vectors $v = e_j$. Thus $\|D^{-1}\|_{\mathrm{op}} = \max_{i,j} |(D^{-1})_{ij}|_p$ with no dimension factor $n$.
- **Filled Gap (G1) — Proof that $b \ge 0$**: Because each $f_j(X) = (X - c_j)^{m_j} - p \in \mathbb{Z}[X]$ is monic with integral coefficients, every entry of $D$ lies in $\mathbb{Z} \subset \mathbb{Z}_p$, so $\|D\|_{\mathrm{op}} \le 1$. Since $I = D \circ D^{-1}$, $1 = \|I\|_{\mathrm{op}} \le \|D\|_{\mathrm{op}} \|D^{-1}\|_{\mathrm{op}} \le \|D^{-1}\|_{\mathrm{op}}$. Therefore any integer $b$ with $p^b \ge \|D^{-1}\|_{\mathrm{op}}$ necessarily satisfies **$b \ge 0$** (`rounds/079/Wild.md:27` uses this implicitly).
- **Filled Gap (G2b) — Ultrametric Lipschitz bound for $R(h)$**: Since each $f_j \in \mathbb{Z}[X]$ is monic, its Gauss norm is $\|f_j\|_p = 1$, and the Gauss norm on $\mathbb{Q}_p[X]$ is multiplicative and ultrametric. For any $\rho \le 1$ and $h, h' \in B(0, \rho) := \{u \in V : \|u\|_p \le \rho\}$, telescoping each subset product $S = \{i_1, \dots, i_k\}$ with $k = |S| \ge 2$ gives
  $$\left\|\prod_{i \in S} h_i - \prod_{i \in S} h'_i\right\|_p = \left\|\sum_{t=1}^k \left(\prod_{s < t} h_{i_s}\right)(h_{i_t} - h'_{i_t})\left(\prod_{s > t} h'_{i_s}\right)\right\|_p \le \rho^{k-1} \|h - h'\|_p \le \rho \|h - h'\|_p,$$
  because $k - 1 \ge 1$ and $\rho \le 1$. Multiplying by $\prod_{j \notin S} f_j$ preserves the Gauss norm, and summing over $|S| \ge 2$ via the ultrametric inequality yields
  $$\|R(h) - R(h')\|_p \le \rho \|h - h'\|_p \quad \text{and} \quad \|R(h)\|_p \le \rho^2 \qquad \forall h, h' \in B(0, \rho).$$
  (Note: this bound with zero combinatorial factor is strictly non-Archimedean; over $\mathbb{R}$, polynomial multiplication and subset counts would introduce $n$-dependent factors.)

### 2.3 Contraction Radius $p^{-2b-3-M}$ and Picard Iteration (`rounds/079/Wild.md:27`)

Fix any integer $M \ge 0$ (specifically $M \ge \max_m v_p(m) + 1 \ge 2$), and set
$$\delta_M := p^{-2b-3-M}, \qquad \rho_M := p^{-b-3-M}.$$
Because $b \ge 0$ (G1) and $M \ge 0$, we have $\rho_M \le p^{-3} < 1$. For any output perturbation $g \in W$ with $\|g\|_p \le \delta_M$, define $T(h) := D^{-1}(g - R(h))$ on the closed ball $B(0, \rho_M) \subset V$:
1. **Self-map**: For $h \in B(0, \rho_M)$, $\|R(h)\|_p \le \rho_M^2 = p^{-2b-6-2M} \le p^{-2b-3-M} = \delta_M$, so $\|g - R(h)\|_p \le \max(\|g\|_p, \|R(h)\|_p) \le \delta_M$, hence
   $$\|T(h)\|_p \le \|D^{-1}\|_{\mathrm{op}} \|g - R(h)\|_p \le p^b \cdot p^{-2b-3-M} = p^{-b-3-M} = \rho_M.$$
2. **Contraction**: For $h, h' \in B(0, \rho_M)$,
   $$\|T(h) - T(h')\|_p = \|D^{-1}(R(h') - R(h))\|_p \le p^b \rho_M \|h - h'\|_p = p^{-3-M} \|h - h'\|_p \le p^{-3}\|h - h'\|_p.$$
3. **Convergence**: Since $B(0, \rho_M)$ is complete in $\mathbb{Q}_p^n$, Picard iteration starting at $h^{(0)} = 0$ converges to a unique fixed point $h^* \in B(0, \rho_M)$ satisfying $D(h^*) + R(h^*) = g$, i.e., $\prod_{i=1}^r (f_i + h_i^*) = F + g$. (When $r = 1$, $R \equiv 0$, $D = I$, $b = 0$, and $h_1^* = g$ in one step.)

*Necessity of the $2b$ scaling*: The factor $p^{-2b}$ is essential when $b > 0$: in NC2 ($p=3, n=6, c=[0,3]$ where $b = 3$), perturbing by $\|g\|_3 = 3^{-b-1} = 3^{-4}$ causes $h^{(1)} = D^{-1}(g)$ to have norm $3^{-1}$, $R(h^{(1)})$ to have norm $3^{-2}$, and $h^{(2)} = D^{-1}(g - R(h^{(1)}))$ to leave $\mathbb{Z}_3$ ($v_3 < 0$).

### 2.4 Filled Gap (G3): Back-Translation, Eisenstein Preservation, and Sharp Derivative-Margin Threshold (`rounds/079/Wild.md:27,29`)

Set $\tilde{f}_i(X) := f_i(X) + h_i^*(X)$. Since $\|h_i^*\|_p \le p^{-b-3-M}$ and $b \ge 0$, every coefficient of $h_i^*(X)$ lies in $p^{b+3+M}\mathbb{Z}_p \subseteq p^{M+3}\mathbb{Z}_p \subseteq p^{M+1}\mathbb{Z}_p$.

1. **Integer back-translation**: Substituting $X = Y + c_i$ with $c_i \in \mathbb{Z} \subset \mathbb{Z}_p$ expands $h_i^*(Y + c_i) = \sum_{j=0}^{m_i - 1} \beta_j Y^j$ via integer binomial coefficients, preserving $v_p(\beta_j) \ge b + 3 + M \ge M + 3 \ge M + 1$ for all $0 \le j \le m_i - 1$. Thus
   $$g_i(Y) := \tilde{f}_i(Y + c_i) = Y^{m_i} + \sum_{j=1}^{m_i - 1} \beta_j Y^j + (\beta_0 - p).$$
2. **Eisenstein preservation**: For $m_i = 1$, $g_i(Y) = Y + (\beta_0 - p)$ is monic linear over $\mathbb{Z}_p$ (unramified, $e=1, f=1, d_w = 0$). For $m_i = p^{a_i}$ with $a_i \ge 1$, since $M \ge \max_m v_p(m) + 1 \ge 2$, we have $v_p(\beta_0) \ge M + 3 \ge 5 > 1 = v_p(-p)$, so $v_p(\beta_0 - p) = 1$, and $v_p(\beta_j) \ge M + 3 \ge 5 \ge 1$ for $1 \le j \le m_i - 1$. Therefore $g_i(Y)$ is monic Eisenstein at $p$, hence irreducible over $\mathbb{Q}_p$, and a root $\pi_i$ of $g_i$ generates $\mathcal{O}_{L_{w_i}} = \mathbb{Z}_p[\pi_i]$.
3. **Exact derivative-margin check**: Evaluating $g_i'(\pi_i) = m_i \pi_i^{m_i - 1} + \sum_{j=1}^{m_i - 1} j \beta_j \pi_i^{j-1}$, the leading term has valuation $v_{w_i}(m_i \pi_i^{m_i - 1}) = m_i v_p(m_i) + m_i - 1$. Every lower term ($1 \le j \le m_i - 1$) satisfies
   $$v_{w_i}(j \beta_j \pi_i^{j-1}) = m_i v_p(j) + m_i v_p(\beta_j) + (j - 1) \ge m_i(M + 1).$$
   - **Sufficiency of `rounds/079/Wild.md:27,29`**: Since $M \ge v_p(m_i) + 1$,
     $$m_i(M + 1) \ge m_i(v_p(m_i) + 2) = m_i v_p(m_i) + 2 m_i > m_i v_p(m_i) + m_i - 1.$$
     Hence the leading term strictly dominates every lower term, giving $d_{w_i} = v_{w_i}(g_i'(\pi_i)) = m_i v_p(m_i) + m_i - 1$ identically!
   - **Exact sharp threshold**: In fact, $m_i(T) > m_i v_p(m_i) + m_i - 1 \iff T > v_p(m_i) + 1 - 1/m_i \iff T \ge v_p(m_i) + 1$ (since $T$ is an integer). At $j = 1$ ($v_p(1) = 0, j-1 = 0$), taking $v_p(\beta_1) = v_p(m_i)$ gives $v_{w_i}(\beta_1) = m_i v_p(m_i) < m_i v_p(m_i) + m_i - 1$ for every $m_i \ge 2$, **strictly lowering** $d_{w_i}$ (confirmed by NC1 for $(p,m) \in \{(2,2), (3,3), (2,4)\}$). Thus $v_p(\beta_j) \ge v_p(m_i) + 1$ is both necessary and sufficient for $m_i = p^{a_i} \ge 2$ (and already implies $v_p(\beta_0) \ge 2$). `rounds/079/Wild.md:27`'s choice $M \ge \max_m v_p(m) + 1$ gives $M + 1 \ge \max_m v_p(m) + 2$ (and actual $b+3+M \ge \max_m v_p(m)+4$), providing at least $3$ valuations of safety margin above the sharp threshold and protecting $v_p(\beta_0) \ge 2$ even for tame factors with $v_p(m) = 0$.

### 2.5 Filled Gap (G4): Automatic Distinctness, Local-vs-Global Order, Auxiliary Prime Redundancy, and CRT (`rounds/079/Wild.md:29`)

1. **Automatic distinctness without further shrinking**: For any distinct indices $i \ne j$, let $u \in V$ have $u_i = 1$, $u_j = -1$ (valid since $\deg u_i = 0 < m_i$ and $\deg u_j = 0 < m_j$), and $u_\ell = 0$ for $\ell \notin \{i, j\}$. Then $\|u\|_p = 1$ and $D(u) = (f_j - f_i)\prod_{\ell \ne i,j} f_\ell$, whose Gauss norm is $\|D(u)\|_p = \|f_j - f_i\|_p$. Hence
   $$1 = \|u\|_p = \|D^{-1}(D(u))\|_p \le p^b \|f_j - f_i\|_p \implies \|f_j - f_i\|_p \ge p^{-b}.$$
   Since $\|h_j^* - h_i^*\|_p \le p^{-b-3-M} < p^{-b} \le \|f_j - f_i\|_p$, the ultrametric inequality yields
   $$\|\tilde{f}_j - \tilde{f}_i\|_p = \|(f_j - f_i) + (h_j^* - h_i^*)\|_p = \|f_j - f_i\|_p \ge p^{-b} > 0.$$
   Thus `rounds/079/Wild.md:29`'s "by taking sufficiently small neighborhoods" requires **no extra shrinking** beyond radius $p^{-b-3}$. Because the monic irreducible factors $\tilde{f}_1, \dots, \tilde{f}_r$ are pairwise distinct over $\mathbb{Q}_p$, they are pairwise coprime, so $\mathbb{Q}_p[X]/(F+g) \cong \prod_{i=1}^r \mathbb{Q}_p[X]/(\tilde{f}_i)$.

2. **Local-vs-global order subtlety**: When $s_p(n) > p$ (necessarily at $p = 2$ for every $n$ with $s_2(n) \ge 3$, Theorem 1.1), the ring $\mathbb{Z}_p[X]/(P)$ has strict $p$-power index inside $\mathcal{O}_{L,p} = \prod_{w \mid p} \mathcal{O}_{L_w}$, so $v_p(\operatorname{disc} P) > v_p(\operatorname{Disc} L)$. This does **not** harm `rounds/079/Wild.md:29`, because each local completion $L_w = \mathbb{Q}_p[X]/(\tilde{f}_i)$ has maximal order $\mathcal{O}_{L_w} = \mathbb{Z}_p[\pi_w]$ by Eisensteinness of $\tilde{f}_i(Y + c_i)$, so the *field* different $d_w = v_w(\tilde{f}_i'(\pi_w + c_i))$ equals $m_i v_p(m_i) + m_i - 1$ exactly. However, substituting $v_p(\operatorname{disc} P)$ for $v_p(\operatorname{Disc} L)$ fails (NC6 at $n=7, p=2$: $v_2(\operatorname{disc} P_7) = 16$ vs $v_2(\operatorname{Disc} L_7) = 14$, giving naive wild excess $12 > 10$).

3. **Theorem 2.2 (Automatic irreducibility of base-$p$ optima; auxiliary prime redundancy)**.
   *Let $n \ge 2$ and let $P(X) \in \mathbb{Z}[X]$ be any monic polynomial of degree $n$ whose irreducible $\mathbb{Q}_p$-factor degrees match the base-$p$ expansion of $n$ for every prime $p \mid n$. Then $P(X)$ is irreducible over $\mathbb{Q}$, even without imposing an auxiliary Eisenstein prime $q > n$.*

   *Proof.* Suppose $P = A B$ in $\mathbb{Q}[X]$ with $1 \le \deg A < n$. For each prime $p \mid n$, every part $m_i = p^{a_i}$ in the base-$p$ expansion of $n$ satisfies $a_i \ge v_p(n)$, so $p^{v_p(n)} \mid m_i$. In the UFD $\mathbb{Q}_p[X]$, $A$ is a product of a subset of the irreducible $\mathbb{Q}_p$-factors of $P$, so $\deg A$ is a sum of a subset of the parts $\{m_i\}$, hence $p^{v_p(n)} \mid \deg A$. Since this holds for every prime $p \mid n$, $n = \prod_{p \mid n} p^{v_p(n)} \mid \deg A$, contradicting $1 \le \deg A < n$. $\square$

   - Therefore `rounds/079/Wild.md:29`'s auxiliary prime $q > n$ is **valid, tame, harmless** (every prime $\ell > n$ has $e(w/\ell) \le n < \ell$, hence tame with $d_w - e + 1 = 0$), and **strictly redundant** for the base-$p$ optimum!
   - By contrast, for *non-optimal* local prescriptions whose degree subsets share a common divisor (e.g., $n = 4$ with $(2, 2)$ at both $p = 2$ and $p = 3$), omitting $q > n$ DOES allow globally reducible polynomials $P = Q_1 Q_2$ satisfying all $p \le n$ local bounds (confirmed explicitly by NC3 in `WildSharp.py`).

4. **Global CRT assembly and arbitrary base fields**: Applying integer CRT coefficientwise modulo $\{p^{2b_p+3+M_p} : p \le n\} \cup \{q^2\}$ yields a monic $P \in \mathbb{Z}[X]$ defining a degree-$n$ number field $L = \mathbb{Q}[X]/(P)$ with $W_p(L/\mathbb{Q}) = B_p(n)$ for all $p \le n$ and $W_\ell(L/\mathbb{Q}) = 0$ for all $\ell > n$, hence $W(L/\mathbb{Q}) = B(n)$. (Executed explicitly in `WildSharp.py` for $n = 2, 3, 4, 5, 6, 7$.) Note that the same proof extends over any base number field $K$ by weak approximation in $\mathcal{O}_K$ across all finite $v \mid p$ ($p \le n$) using local models $(X - c_i)^{m_i} - \pi_v$ and derivative-margin shift $M_v \ge e(v/p)\max_m v_p(m) + 1$, plus an Eisenstein prime ideal $\mathfrak{q}$ over $q > n$.

### 2.6 Audit of the Cubic Witness (`rounds/079/Wild.md:33`) and `rounds/079/wild.py:1-34`

- **Cubic witness $f(X) = X^3 - 9X + 6$**:
  - Polynomial discriminant: $-4(-9)^3 - 27(6)^2 = 1944 = 2^3 \cdot 3^5$. Exact match.
  - At $p = 3$: Eisenstein ($3 \mid 0, -9, 6$; $9 \nmid 6$), with $f'(\pi) = 3\pi^2 - 9$, $v_w(3\pi^2) = 5 < 6 = v_w(-9)$, so $d_3 = 5$ and $d_3 - (e-1) = 3$. Notice $-9$ sits exactly at the sharp threshold $v_3(-9) = 2 = v_3(3) + 1$; mutating to $X^3 - 3X + 6$ drops $d_3$ from $5$ to $3$ (NC1).
  - At $p = 2$: $f(X) \equiv X(X+1)^2 \pmod 2$, $f(1) = -2$ has $v_2(-2) = 1$ (passes Dedekind's index test, so $2 \nmid [\mathcal{O}_L : \mathbb{Z}[\alpha]]$). Exact $2$-adic Hensel lift gives $f(X) = (X - \alpha_0) Q(X)$ with $\alpha_0 \equiv 6 \pmod 8$ and $Q(Y + 1) = Y^2 + c_1 Y + c_0$ Eisenstein at $2$ with $v_2(c_0) = 1$ and $v_2(c_1) \ge 3 \ge 2$, so $d_2 = 3$ and $d_2 - (e-1) = 2$.
- **Scope of `rounds/079/wild.py:1-34`**: As honestly disclaimed in `rounds/079/Wild.md:35`, `wild.py` checks only the DP partition optimum and integer bounds for $n \le 150$ plus the discriminant of $X^3 - 9X + 6$; it performs zero Jacobian, Picard contraction, Eisenstein, derivative-margin, or global CRT checks. `studies/WildSharp/WildSharp.py` supplies all of these exact checks.

---

## Part 3: Direct Comparison of $B(n)$ vs DSR1 in Actual Controlled Descent

### 3.1 How DSR1 and DSR2 Use the Wild-Ramification Budget

In `brox/main/manuscript/14-controlled-descent.md:11-25,45-59`, for a pointed curve $(C, P, Q)/K$ of genus $g$ with reduced divisor $Q$ of degree $n$ ($2g - 2 + n + 1 > 0$) and bad-reduction set $B$, Theorem DSR1 constructs an explicit **Galois** extension $E/K$ splitting all marks of $Q$ and adjoining $J[3], J[5]$ (for $g \ge 1$), unramified outside $B^+ = B \cup \{v : v \mid 15\}$ ($B^+ = B$ for $g=0$), of degree dividing
$$M_{g,n} = \begin{cases} n!, & g = 0, \\ n!\,|\operatorname{GL}_{2g}(\mathbb{F}_3)|\,|\operatorname{GL}_{2g}(\mathbb{F}_5)|, & g \ge 1. \end{cases}$$
Because $E/K$ is Galois, every $e(w/v)$ divides $[E:K] \mid M_{g,n}$, yielding $W(E/K) \le \log([E:K]) \le \log M_{g,n}$ (`14-controlled-descent.md:51-59`) and
$$r_E(B_E) + d_E \le r_K(B) + d_K + \log M_{g,n} + \log 15 \qquad (\text{omit }\log 15\text{ for } g=0).$$
In Theorem DSR2 (`14-controlled-descent.md:63-65`, `16-global-cornerstone.md:19-25`), if $\operatorname{GP}(g, n, D, \epsilon)$ holds for split everywhere-stable models over fields of degree $\le D = d M_{g,n}$ with uniform constant $C_{g,n,D,\epsilon}$, then by extension invariance of $h_\psi$ (S5),
$$h_\psi(C, P, Q) \le (1 + \epsilon)(r_K(B) + d_K) + (1 + \epsilon)(\log M_{g,n} + \log 15) + C_{g, n, d M_{g,n}, \epsilon}.$$
The same Galois splitting budget $\log(m!)$ is used in multi-marked and hyperelliptic conditional transfers (`brox/main/manuscript/44-multimarked-conditional-transfer.md:37,51`).

### 3.2 Replacing DSR1's Galois Bound $\log N$ by Non-Galois $B(N)$: Qualitative Viability vs Quantitative Collapse

Suppose a descent step passes to a **non-Galois** extension $L/K$ of bounded degree $N$ unramified outside $B^+$. By `rounds/079/Wild.md:11-21` and L3 (`02-logarithmic.md:81`),
$$r_L(B_L) + d_L \le r_K(B) + d_K + B(N) + \log 15.$$

1. **Qualitative DSR2 survival (leading coefficient intact)**: For fixed $(g, n, d, \epsilon)$ and fixed degree bound $N$, the quantity $(1+\epsilon)(B(N) + \log 15)$ is independent of the curve $(C, P, Q)$, the ground field $K$ (with $[K:\mathbb{Q}] \le d$), and the conductor/discriminant $r_K(B) + d_K$. Therefore **wild ramification in a fixed-degree non-Galois extension still does NOT disturb the leading coefficient $(1+\epsilon)$** in qualitative DSR2 (`14-controlled-descent.md:65`), *provided* ramification remains confined to a fixed enlarged support $B^+$. (By contrast, if an uncontrolled CRT extension introduces new ramified primes outside $B^+$, those primes add tame terms $\frac{1}{[L:\mathbb{Q}]}\sum_{w \mid v \notin B^+}(e_w - 1)\log Nw$ to $r_L(B_L) + d_L$, which depend on the auxiliary primes and are NOT bounded by $B(N)$ alone!)

2. **Quantitative / effective breakdown at actual DSR1 degrees $M_{g,n}$**: Replacing $\log M_{g,n} = O(g^2 + n\log n)$ by $B(M_{g,n}) \sim \frac{\pi^2}{12} M_{g,n} = \Theta(n!\cdot 15^{4g^2})$ creates an exponential blowup in the additive constant (a doubly exponential blowup in multiplicative conductor/discriminant scale $\exp(\text{loss})$). Exact rational bounds certified in `WildSharp.py`:

| Case $(g, n)$ | DSR1 Degree $M_{g,n}$ | Galois Budget $\log M_{g,n}$ | Non-Galois $B(M_{g,n})$ | Certified Ratio $B(M_{g,n})/\log M_{g,n}$ |
| --- | ---: | ---: | ---: | --- |
| $(0, 3)$ (abc / 4-pt $\mathbb{P}^1$) | $6$ | $\log 6 \approx 1.792$ | $\approx 3.595$ | $\in (2.006,\; 2.007)$ (exact integers) |
| $(0, 4)$ (5-pt $\mathbb{P}^1$) | $24$ | $\log 24 \approx 3.178$ | $\approx 18.44$ | $\in (5.801,\; 5.802)$ (exact integers) |
| $(0, 5)$ (6-pt $\mathbb{P}^1$) | $120$ | $\log 120 \approx 4.787$ | $\approx 95.6$ | $\in (19.9,\; 20.0)$ (exact integers) |
| $(0, 6)$ (7-pt $\mathbb{P}^1$) | $720$ | $\log 720 \approx 6.579$ | $\approx 591.5$ | $\in (89.84,\; 89.96)$ (exact rational) |
| $(1, 1)$ (elliptic, 1 mark) | $23{,}040$ | $\log 23040 \approx 10.045$ | $\in (18900,\; 19000)$ | $\in (1880,\; 1900)$ (exact rational) |
| $(2, 1)$ (genus 2, 1 mark) | $2{,}815{,}842{,}631{,}680{,}000{,}000$ | $\approx 42.48$ | $> 9.6 \times 10^{17}$ | $> 2.27 \times 10^{16}$ (exact elementary) |

Thus, for **effective descent constants** (`F0.5d`, `brox/main/MASTER_PLAN.md:19`, `14-controlled-descent.md:61`, `16-global-cornerstone.md:25`) or any regime where $n$ or $g$ varies, replacing $\log M_{g,n}$ by $B(M_{g,n})$ **breaks the effective descent budget exponentially**: even in genus $1$, the additive constant jumps from $\approx 12.75$ (with $\log 15$) to $> 18{,}900$, and in genus $2$ from $\approx 45.2$ to $> 9.6 \times 10^{17}$.

### 3.3 Structural Trade-Off: Non-Galois Degree-$n$ Field vs Galois Closure, and Subnormal Towers

Three sharp structural consequences govern actual descent design:

1. **DSR1 cannot be degraded by `Wild.md`**: DSR1's field $E$ splits *all* $n$ marks and all of $J[3], J[5]$ (`14-controlled-descent.md:27`), making $E/K$ inherently Galois. Hence DSR1 genuinely attains $\log M_{g,n}$ and never incurs $B(M_{g,n})$.
2. **Non-Galois degree-$n$ beats its degree-$n!$ Galois closure**: Conversely, if an auxiliary descent step only needs a single non-Galois degree-$n$ extension $L/K$ (e.g., adjoining one root rather than splitting all $n$), charging `Wild.md`'s sharp bound $B(n) \sim \frac{\pi^2}{12} n$ is **strictly cheaper** than passing to the Galois closure $E/K$ of degree dividing $n!$ and charging DSR1's $\log(n!) \sim n\log n$, for every $n \ge 3$ (Part 1.4, item 5). A non-Galois semistable reduction field $L$ beats a Galois one $E$ in wild-ramification budget precisely when $B([L:K]) < \log([E:K])$, i.e., roughly $[L:K] \lesssim \frac{12}{\pi^2}\log([E:K])$.
3. **Subnormal Galois-tower generalization via L3**: Suppose $L/K$ is **not** Galois over $K$, yet admits a tower $K = K_0 \subset K_1 \subset \dots \subset K_s = L$ in which each step $K_i/K_{i-1}$ is Galois of degree $d_i$ ($\prod d_i = n$). By L3 additivity (`brox/main/manuscript/02-logarithmic.md:70-76`),
   $$W(L/K) = \sum_{i=1}^s W(K_i / K_{i-1}) \le \sum_{i=1}^s \log d_i = \log n.$$
   For example, $L = \mathbb{Q}(\sqrt[4]{2})/\mathbb{Q}$ (non-Galois of degree $4$, minimal polynomial $X^4 - 2$, $\operatorname{Disc}(L) = -2^{11}$) factors as two quadratic (Galois) steps $\mathbb{Q} \subset \mathbb{Q}(\sqrt{2}) \subset \mathbb{Q}(\sqrt[4]{2})$ and has $W(L/\mathbb{Q}) = \frac{11-3}{4}\log 2 = \log 4 < B(4) = 2\log 2 + \frac{3}{4}\log 3$. Only extensions with genuinely non-subnormal Galois closures (where a prime $p$ can divide a local $e_w$ to a higher power than $v_p([L:K])$) can exceed $\log n$.

---

## Cited the source notes Sources

- `rounds/079/Wild.md:1-35` (primary target: upper bound, lcm comparison, simultaneous attainment, cubic witness, disclaimers)
- `rounds/079/wild.py:1-34` (upstream DP/arithmetic script)
- `rounds/080/Status.md:1-9` (current round status, no P0 exit)
- `brox/main/manuscript/02-logarithmic.md:52-84` (Theorem L3: exact divisor defect and tower additivity)
- `brox/main/manuscript/14-controlled-descent.md:7-66` (Theorems DSR1 and DSR2: Galois splitting/torsion field and descent budget)
- `brox/main/manuscript/16-global-cornerstone.md:19-25` (GP target and DSR1–DSR2 reduction)
- `brox/main/manuscript/44-multimarked-conditional-transfer.md:37,51` (DSR1 splitting budget $\log(m!)$ in multi-marked transfer)
- `brox/main/MASTER_PLAN.md:7-24,97` (P0 table, F0.5d effectivity, P0 exit gate)
