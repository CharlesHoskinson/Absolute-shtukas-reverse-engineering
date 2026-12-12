# Analysis and Stress-Test of `rounds/094/Extraction.md`

## Main claim

Under the exact local lattice, trace-duality, and Parseval-metric definitions of IR65 (`brox/472f66f8/research/independent/67-qwitt-planes.md:7-23,56-107,251-306`), IR62a (`brox/1f876092/research/independent/64a-qwitt-simultaneous.md:84-106`), IR62 (`brox/1f876092/research/independent/64-qwitt-slopes.md:43-101`), and IR56 (`brox/894e4a13/research/independent/58-qwitt-trace.md:7-22,68-157`), **every mathematical inequality and reduction claimed in `rounds/094/Extraction.md:1-35` holds** across:

- simultaneous composite conductors $N = \prod p_i^{j_i}$ and $m = \prod p_i^{r_i}$ with multiple primes and incomparable active conductors,
- overlapping prime-power layers $p^0, p^1, \dots, p^j$ with arbitrary mixed higher active components,
- non-disjoint number fields and cyclotomic fields ($F \cap \mathbb{Q}(\zeta_m) \neq \mathbb{Q}$, both ramified and unramified overlap, as well as non-Galois fields),
- arbitrary positive weights $b \ge 1$ (including $p \mid b$),
- wildly ramified primes, arbitrary mark multiplicities $\epsilon_v = \operatorname{ord}_v(\Gamma) \ge 0$, and non-principal Hermitian lines $C$ ($\operatorname{Cl}(F) \neq 1$).

Our audit also establishes four sharp structural findings beyond `rounds/094/Extraction.md`:

1. **Exact local condition (single-prime-slice minimality):** The proof at prime $p \mid m$ only requires $\psi_{m/p^s} = 0$ for every $p \mid m$ and $1 \le s \le v_p(m)$, strictly weaker than full divisor-minimality when $\omega(m) \ge 2$ (exhibited on $N = 6$ with active support $\{1, 6\}$, where $m = 6$ is not divisor-minimal yet $u_i \in \mathbb{Z}$ for all $0 \le i < 6$).
2. **Parseval + IR63 support companion lower bound:** From the exact same integrality $z(C^{\otimes k}) \subseteq I \otimes_{\mathbb{Z}} m O_m^*$ and the IR63 §11 zero-sum array support bound $|\{i : u_i \neq 0\}| \ge 2^{\omega(m)}$ (`brox/34f5e722/research/independent/65-qwitt-minimum.md:325-336`), Parseval yields the companion lower bound
   $$L \ge \log \mu_{2,k} + \frac{1}{2} \log \frac{m \cdot 2^{\omega(m)}}{\varphi(m)} = \log \mu_{2,k} + \frac{1}{2} \sum_{p \mid m} \log \frac{2p}{p-1},$$
   where $\mu_{2,k} = \min_{0 \neq u \in \operatorname{Hom}_{\mathcal{O}_F}(C^k, I)} \left(d^{-1}\sum_\sigma \|u\|_\sigma^2\right)^{1/2}$. For CM fields where all embeddings of a minimizer have equal norm (so $\mu_{2,k} = \lambda_k$), this strictly improves both $\log(m/\varphi(m))$ and IR65's pure cyclotomic term $\sum_{p \mid m} (\log p)/(p-1)$ at every prime $p \ge 5$ (and matches IR65 at $p = 3$).
3. **Strict necessity of every stated hypothesis (4 exact boundary exhibits and 8 mutated negative controls):** Dropping any single hypothesis—divisor/slice minimality, the small-section assumption on $C$ (even when $\widehat{\deg}_F(C) > 0$), rational-order linearity, the $1/m$ trace normalization, the tensor-product distinction $F \otimes_{\mathbb{Q}} \mathbb{Q}(\zeta_m)$ vs compositum $F(\zeta_m)$, or IR65's weight divisibility $N \mid w$—produces an explicit exact counterexample verified in pure `Fraction`/`int` arithmetic in `studies/Minimal/Minimal.py`.
4. **Finite-scope gaps in `rounds/094/check.py` and `formal/MinimalLayer.lean` (plus one terminological looseness):** `rounds/094/check.py:1-30` only checks Ramanujan-sum identities on zero-sum arrays in $\mathbb{Z}[q]/(q^m-1)$ for $1 \le m \le 120$ and never constructs $\mathscr{T}_{N,b}(C)$, $\mathscr{J}_N$, $\mathscr{D}_N$, or any number field $F \neq \mathbb{Q}$; `formal/MinimalLayer.lean:7-12` only formalizes the elementary complex triangle inequality (`MinimalLayer.coefficient`). Line 19 of `rounds/094/Extraction.md` also writes "dual order" where the target $\mathscr{D}_N$ is an $\mathscr{M}_N$-module (trace-dual lattice), not in general an order; the argument only uses $\mathbb{Z}_p$-duality with $\mathscr{J}_N$, so the proof is unaffected.

---

## 2. Analysis of `rounds/094/Extraction.md`

### 2.1 Setup, Definition of $\lambda_k$, and Main Inequality (1) (`Extraction.md:3-7`)

**Cited inputs:** `rounds/094/Extraction.md:3-7`; IR65 §1, §9 (`brox/472f66f8/research/independent/67-qwitt-planes.md:7-23,253-260`); IR62 §2 (`brox/1f876092/research/independent/64-qwitt-slopes.md:45-82`).

- **Objects:** Let $F$ be a number field of degree $d = [F:\mathbb{Q}]$, $\Gamma \subseteq \mathcal{O}_F$ a nonzero integral ideal with local valuations $\epsilon_v = \operatorname{ord}_v(\Gamma) \ge 0$, $I = \Gamma^* = \mathfrak{D}_F^{-1} \Gamma^{-1}$ its ordinary trace dual under $\operatorname{Tr}_{F/\mathbb{Q}}$, and $C$ a Hermitian line (rank $r = 1$ projective $\mathcal{O}_F$-module with conjugate-invariant Hermitian norms $\|\cdot\|_\sigma$ at embeddings $\sigma: F \hookrightarrow \mathbb{C}$).
- **Existence of $\lambda_k$ (`Extraction.md:3`):** For $k \ge 1$, $\operatorname{Hom}_{\mathcal{O}_F}(C^{\otimes k}, I) \cong C^{-\otimes k} \otimes_{\mathcal{O}_F} I$ is a full $\mathbb{Z}$-lattice of rank $d$ in the $d$-dimensional real vector space $\operatorname{Hom}_F(C_F^{\otimes k}, F) \otimes_{\mathbb{Q}} \mathbb{R}$. The functional $u \mapsto \max_{\sigma: F \hookrightarrow \mathbb{C}} \|u\|_\sigma$ is a norm on this real vector space (using conjugate invariance $\|u\|_{\bar\sigma} = \|u\|_\sigma$). By discreteness of a lattice in a finite-dimensional real normed space, the minimum
  $$\lambda_k = \min\Big\{ \max_{\sigma: F \hookrightarrow \mathbb{C}} \|u\|_\sigma : 0 \neq u \in \operatorname{Hom}_{\mathcal{O}_F}(C^{\otimes k}, I) \Big\} > 0$$
  exists and is attained by a $\mathbb{Z}$-primitive nonzero integral map.
- **Rational-order-linear maps and signed cost $L = \mathcal{L}(\psi)$ (`Extraction.md:3`, IR65 §9 `67-qwitt-planes.md:255-260`):**
  The ambient rational spaces are
  $$\mathscr{T}_{N,b}(C)_{\mathbb{Q}} = \bigoplus_{m \mid N} C_F^{\otimes (bN/m)} \otimes_{\mathbb{Q}} \mathbb{Q}(\zeta_m), \qquad \mathscr{D}_{N,\mathbb{Q}} = H_N = F \otimes_{\mathbb{Q}} \mathbb{Q}[q]/(q^N-1) \cong \bigoplus_{m \mid N} F \otimes_{\mathbb{Q}} \mathbb{Q}(\zeta_m).$$
  Because $r = 1$, $\operatorname{Sym}_F^k C_F = C_F^{\otimes k}$ and the symmetric quotient metric from the Hilbert tensor power has monomial norm factor $\binom{k}{k}^{-1/2} = 1$ (`67-qwitt-planes.md:15,147`). Both $\mathscr{T}_{N,b}(C)_{\mathbb{R}}$ and $\mathscr{D}_{N,\mathbb{R}}$ carry the Parseval metric $\frac{1}{N} \sum_{\sigma: F \hookrightarrow \mathbb{C}} \sum_{\zeta^N = 1} \|\cdot\|_{\sigma, \zeta}^2$ (`67-qwitt-planes.md:15`; `64-qwitt-slopes.md:48-50`).
  A $\mathbb{Q}$-linear map $\psi: \mathscr{T}_{N,b}(C)_{\mathbb{Q}} \to \mathscr{D}_{N,\mathbb{Q}}$ commuting with $H_N = F \otimes_{\mathbb{Q}} \mathbb{Q}[q]/(q^N-1)$ decomposes diagonally into components
  $$\psi_m \in \operatorname{Hom}_{F \otimes_{\mathbb{Q}} \mathbb{Q}(\zeta_m)}\big(C_F^{\otimes (bN/m)} \otimes_{\mathbb{Q}} \mathbb{Q}(\zeta_m),\; F \otimes_{\mathbb{Q}} \mathbb{Q}(\zeta_m)\big) \cong \operatorname{Hom}_F(C_F^{\otimes (bN/m)}, F) \otimes_{\mathbb{Q}} \mathbb{Q}(\zeta_m)$$
  for each $m \mid N$. Since $\psi \neq 0$, its active conductor set $S(\psi) = \{ d \mid N : \psi_d \neq 0 \}$ is finite and nonempty, so $S(\psi)$ possesses at least one divisor-minimal element $m$ (for every proper divisor $d \mid m$, $\psi_d = 0$).

### 2.2 Scaling and Primitivity (`Extraction.md:13`)

**Cited inputs:** `rounds/094/Extraction.md:13`; IR65 §9 (`brox/472f66f8/research/independent/67-qwitt-planes.md:260,289`).

Both $\mathscr{T}_{N,b}(C)$ and $\mathscr{D}_N$ are full $\mathbb{Z}$-lattices of rank $dN$ in $\mathscr{T}_{N,b}(C)_{\mathbb{Q}}$ and $\mathscr{D}_{N,\mathbb{Q}}$. In fixed $\mathbb{Z}$-bases, $\psi$ is represented by a nonzero rational $dN \times dN$ matrix $A$. For each rational prime $p$, the finite operator norm is $\|\psi\|_p = p^{-\operatorname{ord}_p(A)}$ where $\operatorname{ord}_p(A) = \min_{i,j} v_p(A_{ij}) \in \mathbb{Z}$ vanishes for almost all $p$. Setting $c = \prod_p p^{-\operatorname{ord}_p(A)} \in \mathbb{Q}_{>0}$ and $\tilde\psi = c \psi$:

- $\|\tilde\psi\|_p = |c|_p \|\psi\|_p = 1$ for every rational prime $p$, so $\tilde\psi(\mathscr{T}_{N,b}(C)) \subseteq \mathscr{D}_N$ (integral) and $\tilde\psi(\mathscr{T}_{N,b}(C)) \not\subseteq p \mathscr{D}_N$ (primitive) at every prime $p$;
- by the product formula on $\mathbb{Q}$, $\sum_p \log |c|_p + \log |c|_\infty = 0$, so
  $$L = \mathcal{L}(\psi) := \sum_p \log \|\psi\|_p + \log \|\psi\|_\infty = \mathcal{L}(\tilde\psi) = \log \|\tilde\psi\|_\infty.$$

**Subtlety check:** Primitivity of $\tilde\psi$ holds for the full map $\mathscr{T}_{N,b}(C) \to \mathscr{D}_N$, not necessarily on the single $m$-component $z = \tilde\psi_m$. This does not harm the proof: integrality alone yields $u_i(C^k) \subseteq I$, and $\lambda_k$ is defined over all nonzero integral maps $C^k \to I$, so any nonzero $u_i$ satisfies $\max_\sigma \|u_i\|_\sigma \ge \lambda_k$ even if $z$ is divisible by a prime.

### 2.3 Local Generator, Simultaneous-Prime Splitting, Truncation, and Trace Duality (`Extraction.md:15-23`)

**Cited inputs:** `rounds/094/Extraction.md:15-23`; IR65 §2-3, §9 (`67-qwitt-planes.md:58-106,287-297`); IR62a §3 (`64a-qwitt-simultaneous.md:84-106`); IR62 §2 (`64-qwitt-slopes.md:55-74`); IR56 §2-4 (`58-qwitt-trace.md:68-157`).

Fix a divisor-minimal active conductor $m \mid N$ (in fact, any $m \in S(\psi)$ satisfying the weaker **single-prime-slice minimality** condition: $\psi_{m/p^s} = 0$ for every prime $p \mid m$ and every $1 \le s \le v_p(m)$). Put $k = bN/m \ge b \ge 1$ and $z = \tilde\psi_m \in \operatorname{Hom}_F(C_F^{\otimes k}, F) \otimes_{\mathbb{Q}} \mathbb{Q}(\zeta_m)$. Define
$$u_i = \frac{1}{m} (\operatorname{id}_F \otimes \operatorname{Tr}_{\mathbb{Q}(\zeta_m)/\mathbb{Q}})(\zeta_m^{-i} z) \in \operatorname{Hom}_F(C_F^{\otimes k}, F), \qquad 0 \le i < m.$$

We verify $z(C^{\otimes k}) \subseteq I \otimes_{\mathbb{Z}} m O_m^*$ locally at **every** rational prime $p$ (covering $p \mid m$, $p \mid N$ with $p \nmid m$, and $p \nmid N$):

1. **Local decomposition of source and target at $p$:** Write $N = p^j L_0$ with $p \nmid L_0$ ($j \ge 0$), and $m = p^r n$ with $0 \le r \le j$ and $n \mid L_0$ ($p \nmid n$).
   - Over $\mathbb{Z}_p$, $\mathcal{O}_F \otimes_{\mathbb{Z}} \mathbb{Z}_p = \prod_{v \mid p} \mathcal{O}_{F_v}$ and $R_{L_0} \otimes_{\mathbb{Z}} \mathbb{Z}_p \cong \prod_{n' \mid L_0} (O_{n'} \otimes_{\mathbb{Z}} \mathbb{Z}_p)$ integrally, because $(p, L_0) = 1$ makes the derivative $L_0 q^{L_0-1}$ a unit in $\mathbb{Z}_p[q]/(q^{L_0}-1)$, so the cyclotomic polynomials $\Phi_{n'}$ ($n' \mid L_0$) are pairwise comaximal over $\mathbb{Z}_p$ (`64a-qwitt-simultaneous.md:86`; `67-qwitt-planes.md:78-85`).
   - On each local place $v \mid p$ and prime-to-$p$ conductor $n \mid L_0$, the $(v, n)$-direct factor of $\mathscr{T}_{N,b}(C) \otimes_{\mathbb{Z}} \mathbb{Z}_p$ is $T_{j, b L_0 / n}(C_v) \otimes_{\mathbb{Z}_p} (O_n \otimes_{\mathbb{Z}} \mathbb{Z}_p)$ (`67-qwitt-planes.md:78-83`).
   - Because $C_v$ is a rank-1 free module over the DVR $\mathcal{O}_{F_v}$, pick a local integral frame $x_v$ ($C_v = \mathcal{O}_{F_v} x_v$, even when $C$ is globally non-principal). For $r = 1$ and $w = b L_0 / n \ge 1$, the single monomial in IR65 §3 eq. (6) (`67-qwitt-planes.md:98-104`) is $\alpha = (w p^j)$, which satisfies $v_p(\alpha) = j + v_p(w) \ge j$, hence $l_j(\alpha) = \min(j, v_p(\alpha)) = j$ and $j - l_j(\alpha) = 0$ **for every weight $b \ge 1$, including $p \mid b$**. Thus
     $$T_{j, w}(C_v) = M_j(\mathcal{O}_{F_v}) \cdot \tau_j(x_v^w),$$
     where the local generator $g_{v, n} = \tau_j(x_v^w) \otimes 1 \in T_{j, w}(C_v) \otimes_{\mathbb{Z}_p} (O_n \otimes_{\mathbb{Z}} \mathbb{Z}_p)$ has ghost coordinate $x_v^{w p^{j-i}} = x_v^{b N / (p^i n)}$ at conductor $p^i n$ ($0 \le i \le j$) and $0$ at all other places $v' \neq v$ and all other prime-to-$p$ factors $n' \neq n$. In particular, at $i = r$ (conductor $m = p^r n$), its coordinate is $x_v^{bN/m} = x_v^k$ (`67-qwitt-planes.md:287`).
   - On the target side, because $R_N \cong R_{p^j} \otimes R_{L_0}$ carries the tensor product of the pairings $t_{p^j}$ and $t_{L_0}$ (`64-qwitt-slopes.md:61-74`), distinct prime-to-$p$ factors $n' \mid L_0$ are orthogonal under $t_{L_0}(ab) = L_0^{-1}\sum_{n' \mid L_0} \operatorname{Tr}_{\mathbb{Q}(\zeta_{n'})/\mathbb{Q}}(a_{n'} b_{n'})$, $L_0 \in \mathbb{Z}_p^\times$, and $(O_n \otimes_{\mathbb{Z}} \mathbb{Z}_p)^* = O_n \otimes_{\mathbb{Z}} \mathbb{Z}_p$ since $p \nmid n$. Hence the $(v, n)$-direct factor of $\mathscr{D}_N \otimes_{\mathbb{Z}} \mathbb{Z}_p$ is exactly
     $$(\mathscr{D}_N)_{v, n} = D_j(\mathcal{O}_{F_v}, \epsilon_v) \otimes_{\mathbb{Z}_p} (O_n \otimes_{\mathbb{Z}} \mathbb{Z}_p)$$
     (for $j = 0$, $D_0(\mathcal{O}_{F_v}, \epsilon_v) = I_v = \mathfrak{D}_{F_v/\mathbb{Q}_p}^{-1} \Gamma_v^{-1}$).

2. **Application of $\tilde\psi$ and truncation $F_p^{j-r}$:** Because $\tilde\psi$ is $H_N$-linear, $\tilde\psi \otimes \mathbb{Q}_p$ commutes with the integral orthogonal idempotents $e_v e_n$ ($v \mid p$, $n \mid L_0$). Applying $\tilde\psi$ to $g_{v, n}$ yields a tuple
   $$w = (w_0, w_1, \dots, w_j) \in D_j(\mathcal{O}_{F_v}, \epsilon_v) \otimes_{\mathbb{Z}_p} (O_n \otimes_{\mathbb{Z}} \mathbb{Z}_p), \qquad w_i = \tilde\psi_{p^i n}(x_v^{b N / (p^i n)}).$$
   Notice that **all active conductors $m'$ whose prime-to-$p$ part differs from $n$** (including incomparable minimal conductors $m' \nmid m, m \nmid m'$) lie in orthogonal factors $n' \neq n$ and do not enter $w$.
   Now apply the $p$-adic Frobenius truncation $F_p^{j-r}: D_j(\mathcal{O}_{F_v}, \epsilon_v) \to D_r(\mathcal{O}_{F_v}, \epsilon_v)$, which forgets coordinates $r+1, \dots, j$ with **no scalar** (`58-qwitt-trace.md:143-149`, eq. (10); `64a-qwitt-simultaneous.md:99`). Indeed, $V_p: J_s \to J_{s+1}$ acts on ghosts as $(y_0, \dots, y_s) \mapsto (p y_0, \dots, p y_s, 0)$ (realized by multiplication by $\Phi_{p^{s+1}}(q)$, hence $q_p$-linear), so
   $$t_{p^{s+1}}(w \cdot V_p y) = \frac{1}{p^{s+1}} \sum_{i=0}^s \sum_{\zeta \text{ prim } p^i} w_i(\zeta) (p y_i(\zeta)) = \frac{1}{p^s} \sum_{i=0}^s \sum_{\zeta \text{ prim } p^i} w_i(\zeta) y_i(\zeta) = t_{p^s}((F_p w) \cdot y).$$
   Thus $F_p^{j-r}(w) = (w_0, \dots, w_r) \in D_r(\mathcal{O}_{F_v}, \epsilon_v) \otimes_{\mathbb{Z}_p} (O_n \otimes_{\mathbb{Z}} \mathbb{Z}_p)$, cleanly discarding all higher conductors $p^s n$ ($r < s \le j$).

3. **Minimality and top surjectivity:** By divisor-minimality (or single-prime-slice minimality) of $m = p^r n$, every lower conductor $p^i n$ ($0 \le i < r$) properly divides $m$ with the same prime-to-$p$ part $n$, so $w_i = 0$ for all $0 \le i < r$. Thus $F_p^{j-r}(w) = (0, \dots, 0, w_r)$ with $w_r = z_v(x_v^k)$.
   - For $r = 0$: $J_0(\mathcal{O}_{F_v}, \epsilon_v) = \Gamma_v$, so $w_0 \in I_v \otimes_{\mathbb{Z}_p} (O_n \otimes_{\mathbb{Z}} \mathbb{Z}_p) = I_v \otimes_{\mathbb{Z}_p} (p^0 O_1^*) \otimes_{\mathbb{Z}_p} (O_n \otimes_{\mathbb{Z}} \mathbb{Z}_p)$.
   - For $r \ge 1$: by top surjectivity of $J_r(\mathcal{O}_{F_v}, \epsilon_v) \twoheadrightarrow \Gamma_v \otimes_{\mathbb{Z}_p} O_{p^r, p}$ (`58-qwitt-trace.md:82-99`, eq. (6); valid for every $\epsilon_v \ge 0$ by `64-qwitt-slopes.md:71`, since $q_p^a \tau_r(y)$ for $y \in \Gamma_v, 0 \le a < \varphi(p^r)$ already surjects onto $\Gamma_v \otimes_{\mathbb{Z}_p} O_{p^r, p}$), pairing $(0, \dots, 0, w_r)$ against lifts of arbitrary elements of $\Gamma_v \otimes_{\mathbb{Z}_p} O_{p^r, p} \otimes_{\mathbb{Z}_p} (O_n \otimes_{\mathbb{Z}} \mathbb{Z}_p)$ tests $w_r$ against the **entire** tensor-product lattice under the tensor product of the three nondegenerate $\mathbb{Q}_p$-bilinear forms:
     $$B_1 = \operatorname{Tr}_{F_v/\mathbb{Q}_p}, \qquad B_2 = p^{-r}\operatorname{Tr}_{\mathbb{Q}_p(\zeta_{p^r})/\mathbb{Q}_p}, \qquad B_3 = L_0^{-1}\operatorname{Tr}_{(\mathbb{Q}(\zeta_n)\otimes \mathbb{Q}_p)/\mathbb{Q}_p}.$$
   - Because the dual of a tensor product of free $\mathbb{Z}_p$-lattices under a tensor product of nondegenerate pairings is the tensor product of the duals—**entirely independent of whether $F_v$, $\mathbb{Q}_p(\zeta_{p^r})$, and $\mathbb{Q}(\zeta_n) \otimes \mathbb{Q}_p$ are linearly disjoint**—we obtain
     $$z_v(x_v^k) \in I_v \otimes_{\mathbb{Z}_p} (p^r O_{p^r, p}^*) \otimes_{\mathbb{Z}_p} (O_n \otimes_{\mathbb{Z}} \mathbb{Z}_p),$$
     where $p^r O_{p^r, p}^* = (\zeta_{p^r}^{p^{r-1}} - 1) O_{p^r, p}$ (`64a-qwitt-simultaneous.md:102`, eq. (6)).

4. **Global assembly and integrality of $u_i$:** Since $\gcd(p^r, n) = 1$, $O_m = O_{p^r} \otimes_{\mathbb{Z}} O_n$ integrally, so $m O_m^* = (p^r O_{p^r}^*) \otimes_{\mathbb{Z}} (n O_n^*)$. Because $p \nmid n$, $n \in \mathbb{Z}_p^\times$ and $O_n^* \otimes_{\mathbb{Z}} \mathbb{Z}_p = O_n \otimes_{\mathbb{Z}} \mathbb{Z}_p$. Hence at every rational prime $p$,
   $$z(C^{\otimes k} \otimes_{\mathbb{Z}} \mathbb{Z}_p) \subseteq (I \otimes_{\mathbb{Z}} m O_m^*) \otimes_{\mathbb{Z}} \mathbb{Z}_p.$$
   By the local-global principle for $\mathbb{Z}$-lattices in $F \otimes_{\mathbb{Q}} \mathbb{Q}(\zeta_m)$, $z(C^{\otimes k}) \subseteq I \otimes_{\mathbb{Z}} m O_m^*$. For any $y \in C^{\otimes k}$, writing $z(y) = \sum_t a_t \otimes (m \beta_t)$ with $a_t \in I$ and $\beta_t \in O_m^*$, we have $\zeta_m^{-i} \in O_m$, so
   $$u_i(y) = \sum_t a_t \cdot \frac{1}{m}\operatorname{Tr}_{\mathbb{Q}(\zeta_m)/\mathbb{Q}}(\zeta_m^{-i} \cdot m \beta_t) = \sum_t a_t \operatorname{Tr}_{\mathbb{Q}(\zeta_m)/\mathbb{Q}}(\zeta_m^{-i} \beta_t) \in I.$$
   Thus every $u_i \in \operatorname{Hom}_{\mathcal{O}_F}(C^{\otimes k}, I)$ is integral (`Extraction.md:17,23`).

### 2.4 Infinite Estimate, Inverse DFT, Small-Section Optimum, and Three-Marked $\mathbb{P}^1$ (`Extraction.md:9,25-28`)

**Cited inputs:** `rounds/094/Extraction.md:9,25-28`; `formal/MinimalLayer.lean:7-12`; `rounds/094/Power.md:3,11`; IR47 (`brox/d9acfe0d/research/independent/49-logarithmic-lines.md:20-33`).

1. **Inverse Fourier transform and nonvanishing (`Extraction.md:27`):** Fix any embedding $\sigma: F \hookrightarrow \mathbb{C}$. Under $\sigma \otimes \tau_\zeta$ ($\zeta \in \mu_m^{\text{prim}}$), $z$ gives $\mathbb{C}$-linear maps $z_{\sigma, \zeta}: C_\sigma^{\otimes k} \to \mathbb{C}$. Define $f_\sigma(\zeta) = z_{\sigma, \zeta}$ for $\zeta \in \mu_m^{\text{prim}}$ and $f_\sigma(\zeta) = 0$ for nonprimitive $\zeta \in \mu_m \setminus \mu_m^{\text{prim}}$. Then
   $$\sigma(u_i) = \frac{1}{m} \sum_{\zeta \in \mu_m^{\text{prim}}} \zeta^{-i} z_{\sigma, \zeta} = \frac{1}{m} \sum_{\zeta \in \mu_m} \zeta^{-i} f_\sigma(\zeta)$$
   is the exact inverse DFT of $f_\sigma$ on $\mathbb{Z}/m\mathbb{Z}$. By Fourier inversion, $f_\sigma(\zeta) = \sum_{i=0}^{m-1} \sigma(u_i) \zeta^i$ for all $\zeta \in \mu_m$. Since $z \neq 0$, at least one $u_i$ is nonzero (in fact, the zero-sum conditions $\sum_{i \equiv t \bmod m/p} u_i = 0$ for each $p \mid m$ force $|\{i : u_i \neq 0\}| \ge 2^{\omega(m)}$ by IR63 §11 `65-qwitt-minimum.md:335`).
2. **Real vs. complex operator norm (`Extraction.md:27`):** For any real-linear map $\tilde\psi: V_{\mathbb{R}} \to W_{\mathbb{R}}$ between real Hilbert spaces, its complexification satisfies $\|\tilde\psi_{\mathbb{C}}\|_{\mathbb{C}\text{-op}} = \|\tilde\psi\|_{\mathbb{R}\text{-op}}$ (for $v = x + iy$, $\|\tilde\psi(x+iy)\|^2 = \|\tilde\psi(x)\|^2 + \|\tilde\psi(y)\|^2 \le \|\tilde\psi\|_{\mathbb{R}}^2 (\|x\|^2 + \|y\|^2)$). On the complexification, $\tilde\psi_{\mathbb{C}}$ is diagonal on the orthogonal $(\sigma, \zeta)$-summands, and both domain and range share the identical Parseval factor $1/N$, so
   $$\max_{\sigma: F \hookrightarrow \mathbb{C}} \max_{\zeta \in \mu_m^{\text{prim}}} \|z_{\sigma, \zeta}\|_{\text{op}} \le \|\tilde\psi_{\mathbb{C}}\|_{\mathbb{C}\text{-op}} = \|\tilde\psi\|_{\mathbb{R}\text{-op}} = \exp L.$$
3. **Triangle inequality (`Extraction.md:27`, `formal/MinimalLayer.lean:7-12`):** For every $0 \le i < m$ and every $\sigma: F \hookrightarrow \mathbb{C}$,
   $$\|u_i\|_\sigma = \left\|\frac{1}{m} \sum_{\zeta \in \mu_m^{\text{prim}}} \zeta^{-i} z_{\sigma, \zeta}\right\|_{\text{op}} \le \frac{\varphi(m)}{m} \max_{\zeta \in \mu_m^{\text{prim}}} \|z_{\sigma, \zeta}\|_{\text{op}} \le \frac{\varphi(m)}{m} \exp L.$$
   Choosing any $i$ with $u_i \neq 0$, $\lambda_k \le \max_\sigma \|u_i\|_\sigma \le \frac{\varphi(m)}{m} \exp L$, proving inequality (1):
   $$L \ge \log \lambda_k + \log \frac{m}{\varphi(m)}.$$
4. **Parseval + IR63 support companion bound (new refinement):** At every $\sigma$, Parseval on $\mathbb{Z}/m\mathbb{Z}$ gives
   $$\frac{\varphi(m)}{m} (\exp L)^2 \ge \frac{1}{m} \sum_{\zeta \in \mu_m^{\text{prim}}} \|z_{\sigma, \zeta}\|_{\text{op}}^2 = \sum_{i=0}^{m-1} \|u_i\|_\sigma^2.$$
   Averaging over all $d$ embeddings $\sigma$ and using $|\{i : u_i \neq 0\}| \ge 2^{\omega(m)}$ gives
   $$(\exp L)^2 \ge \frac{m}{\varphi(m)} \sum_{i : u_i \neq 0} \left(\frac{1}{d}\sum_\sigma \|u_i\|_\sigma^2\right) \ge \frac{m \cdot 2^{\omega(m)}}{\varphi(m)} \mu_{2,k}^2,$$
   hence $L \ge \log \mu_{2,k} + \frac{1}{2} \sum_{p \mid m} \log \frac{2p}{p-1}$.
5. **Small-section reduction and attainment (`Extraction.md:9,27`):** If $C$ possesses a nonzero integral section $t \in C$ with $\|t\|_\sigma \le 1$ at every embedding $\sigma$, then for any $k \ge b \ge 1$ and any nonzero integral $u: C^{\otimes k} \to I$, precomposing $u$ with $s \mapsto s \otimes t^{\otimes (k-b)}$ yields a nonzero integral map $u': C^{\otimes b} \to I$ with $\|u'\|_\sigma = \|u\|_\sigma \|t\|_\sigma^{k-b} \le \|u\|_\sigma$. Hence $\lambda_b \le \lambda_k$ (and $\lambda_1 \le \lambda_k$), so $L \ge \log \lambda_b$ for fixed weight $b$ and $L \ge \log \lambda_1$ over all $(N, b)$. Conversely, a minimizer $u_b: C^{\otimes b} \to I$ attaining $\lambda_b$ is a level-1 ($N = 1$), weight-$b$ rational-order-linear map from $\mathscr{T}_{1,b}(C) = C^{\otimes b}$ to $\mathscr{D}_1 = I$ with $\|u_b\|_p = 1$ for all $p$ (primitivity follows from minimality) and $\|u_b\|_\infty = \lambda_b$, attaining $L(u_b) = \log \lambda_b$.
6. **Three-marked $\mathbb{P}^1$ (`Extraction.md:9`, `Power.md:3`):** For $P = [x_0 : x_1] \in \mathbb{P}^1(F)$ with $C = P^* \mathcal{O}_{\mathbb{P}^1}(1)$ (with no omitted places and the sup metric $\|a X + b Y\|_\sigma = |a \sigma(x_0) + b \sigma(x_1)| / \max(|\sigma(x_0)|, |\sigma(x_1)|)$), the pullback of the second coordinate section $Y$ is integral, nonzero away from $\infty = [1:0]$, and satisfies $\|P^* Y\|_\sigma = |\sigma(x_1)| / \max(|\sigma(x_0)|, |\sigma(x_1)|) \le 1$ at every embedding $\sigma$ (and $P^* X$ has norm $1$ at $\infty$).

### 2.5 Consequences for the Degree Problem and Exact Excess Formula (`Extraction.md:29-35`)

**Cited inputs:** `rounds/094/Extraction.md:29-35`; IR65 §9 (`67-qwitt-planes.md:299-300`); IR61 §2 (`brox/f9579a49/research/independent/63-small-generators.md:75-80`).

For $M = \operatorname{Hom}_{\mathcal{O}_F}(C, I) \cong C^{-1} \otimes_{\mathcal{O}_F} I$, we have $\widehat{\deg}_F(M) = \widehat{\deg}_F(I) - \widehat{\deg}_F(C) = B - h$, where $B = \delta_F + R$ and $h = h_C = \widehat{\deg}_F(C)$. For any nonzero integral $F$-linear map $u: C \to I$, let $J = u(C) I^{-1} \subseteq \mathcal{O}_F$ (so $[M : \mathcal{O}_F u] = [I : u(C)] = \mathrm{N} J$) and $a_\sigma = \log \|u\|_\sigma$. By the Arakelov degree formula for $M$,
$$B - h = \widehat{\deg}_F(M) = \frac{\log \mathrm{N} J}{d} - \frac{1}{d} \sum_\sigma a_\sigma = \frac{\log \mathrm{N} J}{d} - \operatorname{mean}_\sigma a_\sigma,$$
so $\operatorname{mean}_\sigma a_\sigma = (h - B) + d^{-1}\log \mathrm{N} J$, and therefore
$$\max_\sigma a_\sigma - (h - B) = \frac{\log \mathrm{N} J}{d} + \max_\sigma a_\sigma - \operatorname{mean}_\sigma a_\sigma \ge 0,$$
confirming `Extraction.md:31-33`. By weighted Minkowski on $M$ (`67-qwitt-planes.md:299-300`; `63-small-generators.md:75-80`), a nonzero integral $u \in M$ exists with $\max_\sigma a_\sigma \le h - B + \delta_F/2 - (r_2/d)\log(\pi/2) \le h - B + \delta_F/2$.

---

## 3. Scope Audit of `rounds/094/check.py`, `formal/MinimalLayer.lean`, and Related IR Notes

1. **`rounds/094/check.py:1-30` vs. global integrality (`rounds/094/Status.md:9`):**
   `check.py` computes the Ramanujan sums $c_m(i)$ for $1 \le m \le 120$, checks $c_m(0) = \varphi(m) \not\equiv 0 \pmod m$ for $1 < m \le 120$ (119 unrestricted-layer controls), and checks $\sum_{j=0}^{m-1} u_j c_m((i-j)\bmod m) = m u_i$ on $a \in \{0, \dots, \min(m,7)-1\}$ shifts of $\prod_{p \mid m}(1 - q^{m/p})$ (50,764 cases). It does **not** construct $\mathscr{T}_{N,b}(C)$, $\mathscr{J}_N$, $\mathscr{D}_N$, any $F \neq \mathbb{Q}$, any non-disjoint cyclotomic factor, any ramified prime, any non-principal line $C$, or any weight $b > 1$. Our script `studies/Minimal/Minimal.py` reproduces all 50,764 + 119 checks and extends exact verification to the full q-Witt lattice construction across 9 number fields and 207 $(F, \Gamma, C, N, b)$ systems.
2. **`formal/MinimalLayer.lean:7-12` (`rounds/094/lean.txt:1-7`):**
   Of the 5 Lean theorems in `MinimalLayer.lean`, only `MinimalLayer.coefficient` (lines 7-12) pertains to `Extraction.md`, proving the elementary triangle inequality $\|\left(\sum_{i \in s} v_i\right)/m\| \le |s| \cdot B / m$. Global lattice integrality, local truncation, Fourier inversion, and level-1 reduction are not formalized in Lean.
3. **Comparison with IR64 (`66-qwitt-rank.md:48-55,183-220`), IR65a (`67a-qwitt-divided.md:32-58,81-101`), and IR66 (`68-qwitt-gaussian.md:7-14`):**
   - IR64 §5 studies maps from a Hermitian line $T$ over a scalar extension $E/\mathbb{Q}$ into $\mathscr{D}_N \otimes E$ without $q$-linearity, extracting a map to $\Gamma^* \otimes E$ with rank-density loss $\frac{1}{2}\log(N/s)$. Extraction.md avoids that loss by enforcing rational-order linearity on $\mathscr{T}_{N,b}(C)_{\mathbb{Q}} \to \mathscr{D}_{N,\mathbb{Q}}$ over $F$ itself.
   - IR65a's divided-power closure $\mathcal{P}_n(E)$ splits primitive components as direct sums and depends on $v_p(k)$ via $I_{v_p(k), 0}(\mathcal{O}_{F_v})$; by contrast, IR65's $\mathscr{T}_{N,b}(C)$ is locally free of rank 1 over $M_j(\mathcal{O}_{F_v})$ for every $b \ge 1$ regardless of $v_p(b)$.
   - IR66's fixed-stage weight-$w$ lattice $\mathcal{H}_{N;w}(C) = V_{N/g}\mathscr{T}_{g, w/g}(C)$ ($g = \gcd(N, w)$) equals $\mathscr{T}_{N,b}(C)$ iff $N \mid w$; when $g < N$, the extra $V_{N/g}$ multiplier weakens integrality of multipliers by the exact factor $N/g$ (Exhibit 4.4 below).

---

## 5. Non-Circularity and Relation to P0

Neither `rounds/094/Extraction.md` nor this audit assumes abc, Vojta's conjecture, Szpiro's conjecture, or any P0 exit target (`brox/main/MASTER_PLAN.md:7-24,97`). As `Extraction.md:35` and `Status.md:9` correctly state, reducing homogeneous rational-order-linear comparisons to the level-1 arithmetic minimum $\lambda_1$ does **not** prove a uniform upper bound on $\log \lambda_1$ or on the excess $d^{-1}\log \mathrm{N} J + \max a_\sigma - \operatorname{mean} a_\sigma$; P0 remains open.
