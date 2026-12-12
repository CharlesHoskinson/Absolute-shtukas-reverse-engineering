# Audit of `rounds/091/Count.md` and `rounds/091/Determinant.md`, Hodge-Dual Determinant Tightening to `X^(10/23+o(1))`, and Exact Extremal Obstructions

## Main claim

Main findings (all numerical, algebraic, determinant, CRT, Farkas, and obstruction claims verified 1-for-1 in exact pure stdlib Python by `studies/Exceptions/Exceptions.py`: `checks=16`, `asserts=30715`, `negative_controls=8`, verdict `passed`):

1. **Line-by-line audit of `rounds/091/Determinant.md:1-17` and `rounds/091/Count.md:1-64` (`local conditional deduction`, audit verdict `passed` with explicit minor technical repairs):**
   - Both arguments establishing the unconditional sparsity bound $X^{4/9+o(1)}$ on coprime pairs $(a,b)$ with $b>0$, $X \le \max(|a|,b) < 2X$, $ac \ne 0$, $c = a + 4b$, and $\mathrm{rad}(|ab|)\sqrt{\mathrm{sf}(c)} \le K\sqrt{X}$ are mathematically sound.
   - Minor unstated technicalities identified and repaired explicitly:
     - In `rounds/091/Count.md:11,54-64`, the block radical exponents $(s_2, s_3, s_4)$ (and in our sharpened proof $c_{\ge 5}, g_{\ge 5}$) must be included in the initial $O(\log X)$-width binning *before* applying the block controls (`Count.md:54-60`), so every retained point uniformly inherits the limit bounds $s_2 \le U+o(1)$, $s_3, s_4 \le 2U+o(1)$ prior to the finite-$X$ selection step.
     - In `rounds/091/Count.md:50`, the wild-prime $p=2$ root bound for $d z^2 \equiv 4w \pmod{2^k}$ requires checking $k \in \{1,2\}$ (at most $2$ roots; $d$ may be even for $k \le 2$) separately from $k \ge 3$ (where $d$ squarefree forces $d$ odd and $2 \parallel z$, yielding at most $8$ roots). Dropping squarefreeness of $d$ (`4 | d`) gives $16$ roots mod $32$ (verified in `Exceptions.py` negative control `NC4`).
     - In `rounds/091/Determinant.md:9-17`, uniformity of the $o(1)$ error in $(d, B, C)$ requires fixing $l = \lceil (K+1)/\eta \rceil$ independent of $(d, B, C, x)$ and requiring $X \ge X_0(e, K, \eta, \varepsilon_\cdot)$ where $t \le X^{x + \varepsilon_X}$.
2. **Exact obstruction explaining the `4/9` barrier of `Count.md` without tightening `Determinant.md` (`counterexample` to any claim $q < 4/9$ under original `Determinant.md`):**
   - Even after tightening the $z$-interval length for $H < 1$, extending the Pell bound to all even multiplicities ($s_{\mathrm{even}} \le M$), and allowing optimal selection over arbitrary divisors $D \mid |v|$, the explicit extremal profile **`OBS-1`**:
     $$(q, A, B, C, H) = \left(\frac{4}{9},\; \frac{1}{9},\; \frac{1}{3},\; \frac{1}{9},\; \frac{7}{9}\right), \qquad v = p_1 p_*^3 \quad \left(\log_X p_1 = \frac{1}{9},\; \log_X p_* = \frac{2}{9}\right)$$
     satisfies every constraint of `Count.md` (and `v`-differencing) and defeats every divisor $D \mid |v|$. Hence `4/9` cannot be improved without tightening `Determinant.md` itself (`NC7`).
3. **Provably sharper unconditional bound: `X^(10/23 + o(1))` (saving `2/207` over `4/9`, `local conditional deduction` pending independent review):**
   - Combining four elementary upgrades:
     1. **Hodge-Dual Newton-Polygon Determinant Lemma** (Section 3): for $d z^2 = B t^e + C$ ($e \ge 2$, $dBC \ne 0$, $g = \gcd(d, B, C)$) with $1 \le t \le T = X^{x+o(1)}$, $|z| \le Z = X^{\zeta+o(1)}$, and primitive scaled height $\Phi_0 = \log_X(\max(|d|Z^2, |B|T^e, |C|)/g)$, the integral solution count is uniformly at most $X^{\max(0,\, x/2 + (2\zeta - \Phi_0)/(2e)) + o(1)}$. In `Count.md` ($g \mid 4$, $\Phi_0 = 1$, $2\zeta \le 1 - C$), this improves $X^{x/2+o(1)}$ to $X^{\max(0,\, x/2 - C/(2e)) + o(1)}$, strengthening the cube block bound from $s_3 \le 2M$ to $s_3 \le \max(M,\, 2M - C/3)$.
     2. **Sharper $z$-interval length when $H < 1$** (Section 4.1): since $\max(|w|, |v|) \in [X, 2X)$, $H < 1$ forces $|w| \ge X \gg 4|v|$ and $z \ge \sqrt{X/(2|d|)}$, tightening the interval length for $z$ from $O(X^{(H-C)/2})$ to $O(X^{H - 1/2 - C/2 + o(1)})$ uniformly for all $H \in [0, 1]$ and reducing the CRT gain target from $T_{\mathrm{old}} = A + C/2 + H/2 - q$ to $T = A + C/2 + H - 1/2 - q$.
     3. **Combined even-multiplicity quadratic-ring bound** (Section 4.2): writing $v = V t^2$ with $t = \prod_{2 \mid v_p(v)} p^{v_p(v)/2}$ removes all even-multiplicity primes from $\mathrm{rad}(|V|)$ simultaneously without requiring $t$ squarefree, yielding $s_{\mathrm{even}} = s_2 + s_4 + s_6 + \cdots \le M := A + B + C - q$.
     4. **Ignore-cubes CRT selection and 8 exact rational Farkas identities (`ID0`–`ID6`)** (Section 4.3): for every $q > 10/23$, the non-cubic excess alone satisfies $G_{\ne 3} = (H-B) - 2s_3 > T$ and every failure mode of accumulating individual $e \ge 5$ primes, individual $e = 4$ primes, and the square block $e = 2$ is refuted by an explicit nonnegative rational Farkas identity.
4. **Exact sharpness obstruction at `10/23` (`counterexample` to any claim $q < 10/23$ within the upgraded framework):**
   - Two distinct realizable extremal prime-power profiles at $(q, A, B, C) = (\frac{10}{23}, \frac{3}{23}, \frac{7}{23}, \frac{3}{23})$ — **`OBS-2`** (cube bottleneck: $H = \frac{17}{23}$, $v = p_1 p_*^3$, $\log_X p_* = \frac{5}{23} = 2M - C/3$) and **`OBS-3`** (5th-power bottleneck: $H = 1$, $v = p_1 p_*^5$, $\log_X p_* = \frac{4}{23} = \mathrm{Cap}$) — satisfy every constraint of the upgraded framework and defeat every divisor $D \mid |v|$ (`NC8`).
5. **Special regime `C = 0` (`c = z^2`), triple subfamily, and `rounds/085/Packing.md` / `rounds/086/Bound.md` comparison (Section 6):**
   - When $C = 0$ (which includes the triple subfamily $a = -16AB/g, b = C_{\mathrm{abc}}^2/g$ of `rounds/091/Equivalence.md:15-22`), the bound tightens to $X^{3/8+o(1)}$ with matching obstruction **`OBS-4`** at $(q,A,B,C,H) = (\frac{3}{8}, \frac{1}{8}, \frac{3}{8}, 0, \frac{7}{8})$, $v = p_1 p_*^3$. On the triple subfamily ($X \asymp C_{\mathrm{abc}}^2$), $X^{10/23} \asymp C_{\mathrm{abc}}^{20/23}$ and $X^{3/8} \asymp C_{\mathrm{abc}}^{3/4}$ both remain weaker than `rounds/086/Bound.md:6-8`'s $C_{\mathrm{abc}}^{28/45}$.
   - Neither `rounds/091/Count.md` nor the sharpened $X^{10/23+o(1)}$ bound yields finiteness or a pointwise height bound; **P0 remains open** (`brox/main/MASTER_PLAN.md:97`, `rounds/091/Status.md:10`, `rounds/094/Status.md:9`). No circular use of `abc`, `Vojta`, or `P0` is made anywhere.

---

## 2. Analysis of `rounds/091/Determinant.md` and `rounds/091/Count.md`

### 2.1 Audit of `rounds/091/Determinant.md` (lines 1–17)

| Source lines | Claim audited | Audit analysis and uniformity check | Status |
|---|---|---|---|
| `Determinant.md:3-7` | For fixed $e \ge 2, K$, nonzero integers $|d|, |B|, |C| \le X^K$, $1 \le t \le X^{x+o(1)}$, $|z| \le X^K$, $d z^2 = B t^e + C$ has $\le X^{x/2+o(1)}$ integral solutions. | Valid and uniform in $(d, B, C)$ once the $o(1)$ in $t \le X^{x+\varepsilon_X}$ is uniform across the family. Nonzero $C$ is essential for even $e$: $C=0, e=4$ gives $z=t^2$ with $T = X^x$ solutions (`rounds/091/check.py:81`, `Exceptions.py` `NC1`). For $e=1$, $z^2 = t$ gives $\lfloor \sqrt{T} \rfloor$ solutions, so $x/2$ is sharp at $e=1$. | `passed` |
| `Determinant.md:9` | Fix $\eta > 0$; choose prime $p \asymp_{K,\eta,e} X^{x/2+\eta}$ avoiding $2edBC$ by Bertrand's postulate; $\le 2p$ smooth classes mod $p$. | Since $x \ge 0$, $X^{x/2+\eta} \ge X^\eta$. Any prime $\ge X^\eta$ dividing $2edBC$ ($\le 2e X^{3K}$) reduces the remaining product by a factor $\ge X^\eta$, so at most $M_0 = \lfloor (3K+1)/\eta \rfloor$ such primes exist for $X \ge 2e$ (uniform in $d,B,C,x$). Applying Bertrand's postulate on $M_0+1$ consecutive dyadic intervals $(2^j Y, 2^{j+1}Y]$ ($Y = X^{x/2+\eta}$) produces $p \in (Y, 2^{M_0+1}Y]$ avoiding $2edBC$. For each $t \in \mathbb{F}_p$, $z^2 \equiv d^{-1}(Bt^e+C)$ has $\le 2$ roots ($\le 2p$ classes). Partials $2dz$ and $-eBt^{e-1}$ vanish together mod $p$ only at $t \equiv z \equiv 0 \pmod p$, forcing $p \mid C$, contradiction. Exhaustively verified across 45 smooth curves (`Exceptions.py` Check 01); bad prime $p \mid C$ fails smoothness and $p^{\binom{N}{2}}$ divisibility (`NC2`). | `passed` |
| `Determinant.md:11` | $2l \times 2l$ determinant of $\{t^i, z t^i\}_{0 \le i < l}$ on $2l$ points in one smooth mod-$p$ class is divisible by $p^{l(2l-1)}$. | Valid in both local parameter directions: if $z_0 \not\equiv 0 \pmod p$ then $2dz_0 \in \mathbb{Z}_p^\times$ yields $z - z_0 \in \mathbb{Z}_p[[t - t_0]]$ recursively with integral $p$-adic coefficients; if $z_0 \equiv 0 \pmod p$ then $t_0 \not\equiv 0 \pmod p$ and $eBt_0^{e-1} \in \mathbb{Z}_p^\times$ yields $t - t_0 \in \mathbb{Z}_p[[z - z_0]]$. Convergence on $p\mathbb{Z}_p$ and Hensel uniqueness identify the series with every integral point in the class. Multilinearity of $\det$ kills duplicate column exponents, forcing $\sum_{r=1}^{2l} m_r \ge \sum_{j=0}^{2l-1} j = l(2l-1)$. Verified in both directions across 44 Hensel lift tests (`Exceptions.py` Check 02). | `passed` |
| `Determinant.md:13-17` | Size bound $|\det| \le (2l)! X^{(x+o(1))l(l-1)+Kl}$; choosing $l$ large in terms of $K,\eta$ forces $\det = 0$, giving $P(t)+zQ(t)=0$ and $O_e(l)$ points per class. | Product of column maxima is $T^{2\binom{l}{2}} Z^l = X^{(x+\varepsilon_X)l(l-1)+Kl}$. Difference of divisibility and size exponents is $l[\frac{x}{2} + \eta(2l-1) - K - \varepsilon_X(l-1)]$ (checked in `formal/ReciprocalCount.lean:29-32` and `Exceptions.py` Check 03). Fixing $l = \lceil(K+1)/\eta\rceil$ (independent of $d,B,C,x$) makes $\eta(2l-1)-K \ge 1$; for $X \ge X_0(e,K,\eta,\varepsilon_\cdot)$ with $\varepsilon_X(l-1) < 1/2$ and $(2l)! < X^{l/4}$, $|\det| < p^{l(2l-1)}$ forces $\det = 0$. Rank $< 2l$ yields $(P,Q) \ne (0,0)$ of degrees $< l$. Since $B,C \ne 0, e \ge 2$, $Bt^e+C$ has $e$ simple roots in $\overline{\mathbb{Q}}$, so $dP^2 - (Bt^e+C)Q^2 \not\equiv 0$ of degree $\le e + 2l - 2$, giving $\le 2(e+2l-2)$ solutions per class. Uniformity requires keeping $l$ fixed before letting $X \to \infty$, then letting $\eta \to 0$. | `passed` |

### 2.2 Audit of `rounds/091/Count.md` (lines 1–64)

| Source lines | Claim audited | Audit analysis and uniformity check | Status |
|---|---|---|---|
| `Count.md:3-7` | Coprime $a,b$ with $b>0$, $X \le \max(|a|,b) < 2X$, $ac \ne 0$, $c = a+4b$, $\mathrm{rad}(|ab|)\sqrt{\mathrm{sf}(c)} \le K\sqrt{X}$ number $\le X^{4/9+o(1)}$. Includes bounded-cost points of `rounds/091/Reciprocal.md:7-12`. | Exact match with `Reciprocal.md:9-10`: $h = \frac{1}{2}\log M + O(1)$ and $R+\delta = \log\mathrm{rad}(|ab|) + \frac{1}{2}\log\mathrm{sf}(c) + O(1)$ (verified on integer grid in `rounds/091/check.py:19-45`). Note $|c| = |a+4b| < 10X$, $\gcd(b,c)=1$, $\gcd(a,c) \mid 4$. | `passed` |
| `Count.md:11-21` | Bin sizes in $\log_X$ with width $1/\log X$; pass to convergent subsequence; integers $\le O(X)$ of radical $\le X^r$ number $\le X^{r+o(1)}$ (`rounds/085/Energy.md:13`); $q \le A+B \le (1-C)/2$, $C \le 1-2q$, $B \le H \le 1$. | Valid; over $\mathbb{Q}$, $E = 1 + \log X / \log(\log X + 2)$ gives $\exp(O(E)) = X^{o(1)}$. **Technical repair:** the block exponents $(s_2, s_3, s_4)$ used in `Count.md:54-64` must be binned *at this initial step* (adding 3 bounded parameters costs only $O((\log X)^3) = X^{o(1)}$ bins) so every point in the retained bin shares the limiting block bounds uniformly. | `passed` (repaired) |
| `Count.md:23-42` | Grouping by $(v,d)$, $d(z_1-z_2)(z_1+z_2) = \alpha(w_1-w_2)$ gives $2q \le B+C+\max(q,2A)$; for $q > 4/9$ forces $B+C \ge q$, $A \le U = 1-2q$, $M = A+B+C-q \le U$, $\mathrm{Cap} = q-A-C \ge 5q-2 > 2U$, $T_{\mathrm{old}} = A+C/2+H/2-q \le 2U$, $H-B > T_{\mathrm{old}}$. | Valid. Distinct points in one $(v,d)$-row necessarily satisfy $w_1 \ne w_2$ (else $c_1=c_2 \implies z_1=z_2$ since $z>0, d \ne 0$), so $0 < |\alpha(w_1-w_2)| \le 16X$ has $X^{o(1)}$ factorizations into $d$, $z_1-z_2$, $z_1+z_2$, determining $z_1, z_2, v$. Note $B+C \ge q$ already holds for $q > 2/5$ (`Exceptions.py` Check 13 `ID0`). All budget inequalities match `formal/ReciprocalCount.lean:7-17` and `Exceptions.py` Check 12. | `passed` |
| `Count.md:44-50` | For $D \mid |v|$ (product of whole prime powers, radical $X^x$, size $X^y$), $q \le \max(A+C+x,\, A+C/2+H/2-(y-x))$; odd primes $\le 2$ roots, $p=2$ unit $\le 4$ roots, $p=2$ valuation-2 above $2^2$ forces $d$ odd and $2 \parallel z$ giving $\le 8$ roots. | Valid, with **explicit completion of $k \in \{1,2\}$ at $p=2$**: for $2^k \parallel D$ and $\alpha = 4$, $k=1,2$ admit even $d$ ($2 \parallel d$) with at most $2$ roots mod $2^k$; for $k \ge 3$, $v_2(4w)=2 < k$ and $v_2(d) \in \{0,1\}$ (from $d$ squarefree) force $v_2(d)=0$ and $v_2(z)=1$, dividing by $4$ gives $d(z/2)^2 \equiv w \pmod{2^{k-2}}$ ($\le 4$ roots for $z/2 \bmod 2^{k-2}$, lifting to $\le 8$ roots for $z \bmod 2^k$). Verified exhaustively in `Exceptions.py` Checks 07–09; `4 | d` gives $16$ roots mod $32$ (`NC4`), non-coprime moduli break CRT independence (`NC5`), dropping multiplicity collapses gain (`NC6`). **Tightening (Section 4.1):** for $H < 1$, the $z$-interval length shrinks from $O(X^{(H-C)/2})$ to $O(X^{H-1/2-C/2+o(1)})$. | `passed` (repaired + tightened) |
| `Count.md:52-58` | Exact squares $v = V t^2$ give $(dz)^2 - d\beta V t^2 = d\alpha w$ with $X^{o(1)}$ solutions uniformly in $(w,d,V)$, hence $s_2 \le M \le U$. | Valid and completely uniform across signatures, wild 2-ramification, and non-maximal orders. Set $D_0 = d\beta V$, $N_0 = d\alpha w \ne 0$, $|D_0|, |N_0| \le O(X^2)$, $|dz|, |t| \le O(X^{3/2})$. If $D_0 = m^2$, factor $N_0$ ($\le 2\tau(|N_0|) = X^{o(1)}$). Otherwise $dz + t\sqrt{D_0} \in \mathbb{Z}[\sqrt{D_0}] \subseteq \mathcal{O}_K$ ($K = \mathbb{Q}(\sqrt{D_0})$) has norm $N_0$. Integral ideals of $\mathcal{O}_K$ of norm $|N_0|$ number at most $\tau(|N_0|) = X^{o(1)}$ uniformly (splitting gives $e+1$, ramification $1$, inert $\le 1$ at each $p^e \parallel |N_0|$). For units: imaginary $K$ has $|\mathcal{O}_K^\times| \le 6$; real $K$ has any unit $\varepsilon > 1$ satisfying $\varepsilon \pm \varepsilon^{-1} = T \in \mathbb{Z}$ with $T \ge 1$ ($N=-1$) or $T \ge 3$ ($N=+1$), forcing $\varepsilon \ge (1+\sqrt{5})/2$ uniformly, hence $O(\log X)$ generators within polynomial conjugate bounds. Verified in `Exceptions.py` Check 11 (1860 ideal counts, unit lower bound). **Tightening (Section 4.2):** $t$ need not be squarefree, so taking all even multiplicities gives $s_{\mathrm{even}} = s_2 + s_4 + s_6 + \cdots \le M$. | `passed` (tightened) |
| `Count.md:60-64` | $s_3, s_4 \le 2U$ via `Determinant.md`; primes $e \ge 5$ have cost $\le 1/5 < 2/9 < \mathrm{Cap}$; whole-block selection gives contradiction for $q > 4/9$. | Valid once $(s_2, s_3, s_4)$ are binned initially (`formal/ReciprocalCount.lean:19-27`, `Exceptions.py` Check 12). **Sharpness barrier (`OBS-1`):** without improving `Determinant.md`, no selection rule can push past `4/9` (Section 5.1, `NC7`). | `passed` (barrier + upgraded below) |

---

## 3. Upgraded Hodge-Dual Newton-Polygon Determinant Lemma

### 3.1 Statement (`local conditional deduction`, pending independent review)

**Theorem 1 (Hodge-Dual Newton-Polygon Determinant Estimate).** Let $e \ge 2$ and $K \ge 1$ be fixed. Let $d, B, C$ be nonzero integers with $|d|, |B|, |C| \le X^K$ and $g := \gcd(d, B, C)$. Let $T = X^{x + \varepsilon_X} \ge 1$ and $Z = X^{\zeta + \varepsilon_X} \ge 1$ with fixed $x, \zeta \ge 0$ and $\varepsilon_X \to 0$ uniformly, and suppose the primitive scaled curve height satisfies
$$\Phi := \log_X \frac{\max(|d| Z^2,\; |B| T^e,\; |C|)}{g} \ge \Phi_0 - \varepsilon_X$$
for a fixed constant $\Phi_0 \ge 0$. Then the number of integral solutions $(t, z)$ to
$$d z^2 = B t^e + C, \qquad 1 \le t \le T, \qquad |z| \le Z$$
is at most
$$X^{\theta + o(1)}, \qquad \theta := \max\!\left(0,\; \frac{x}{2} + \frac{2\zeta - \Phi_0}{2e}\right),$$
uniformly in $(d, B, C)$.

**Corollary 1 (Application to `Count.md`).** For the equation $d z^2 = \beta V t^e + \alpha w$ in `Count.md:60` with $e \ge 2$, $\gcd(w, v) = 1$, $\max(|w|, |v|) \in [X, 2X)$, $|d| \asymp X^C$, and $1 \le t \le X^{x+o(1)}$:
- $g = \gcd(d, \beta V, \alpha w) \mid \gcd(\beta v, \alpha w) \mid 4$, so $\log_X g = o(1)$;
- $Z := \sqrt{10 X / |d|} = X^{(1-C)/2 + o(1)}$, so $2\zeta = 1 - C$;
- $\max(|d| Z^2,\, |\beta V| T^e,\, |\alpha w|) \ge \max(|\beta v|,\, |\alpha w|) \ge X$, so $\Phi_0 = 1$.

Hence for fixed $(w, d, V)$ the number of integral solutions $(t, z)$ is uniformly at most
$$X^{\max\left(0,\; \frac{x}{2} - \frac{C}{2e}\right) + o(1)}.$$
Summing over $X^{A + C + B - s_e + o(1)}$ triples $(w, d, V)$ yields
$$q \le A + B + C - s_e + \max\!\left(0,\; \frac{s_e}{2} - \frac{C}{2e}\right) \implies s_e \le \max\!\left(M,\; 2M - \frac{C}{e}\right) \qquad (M := A + B + C - q).$$
In particular, for $e = 3$:
$$s_3 \le \max\!\left(M,\; 2M - \frac{C}{3}\right).$$

### 3.2 Complete Proof of Theorem 1

1. **Primitive reduction.** Divide by $g = \gcd(d, B, C)$ and set $(d', B', C') = (d/g, B/g, C/g)$, so $\gcd(d', B', C') = 1$, $|d'|, |B'|, |C'| \le X^K$, $F(t, z) := d' z^2 - B' t^e - C' = 0$, and $\|F\|_{T, Z} := \max(|d'| Z^2, |B'| T^e, |C'|) \ge X^{\Phi_0 - \varepsilon_X}$.
2. **Good prime choice and smoothness.** Fix $\eta > 0$. Since $\theta \ge 0$, $\theta + \eta \ge \eta > 0$. By Bertrand's postulate on $M_0 + 1$ dyadic intervals $(2^j Y, 2^{j+1}Y]$ with $Y = X^{\theta + \eta}$ and $M_0 = \lfloor (3K+1)/\eta \rfloor$ (valid for $X \ge 2e$), there exists a prime $p \nmid 2 e d' B' C'$ with $X^{\theta + \eta} < p \le 2^{M_0+1} X^{\theta + \eta}$. As in `Determinant.md:9`, $F(t, z) \equiv 0 \pmod p$ has at most $2p$ solution classes, all smooth mod $p$.
3. **Newton-polygon weighted-degree spaces.** Fix an integer $m \ge 1$ (depending only on $e, K, \eta$). Give $t$ weight $2$ and $z$ weight $e$, and set
   $$\mathcal{R} := \{(a, b) \in \mathbb{Z}_{\ge 0}^2 : 2a + e b \le 2 e m\}, \qquad \mathcal{S} := \{(i, j) \in \mathbb{Z}_{\ge 0}^2 : 2i + e j \le 2 e (m+1)\},$$
   with $R := |\mathcal{R}|$, $S := |\mathcal{S}|$, and $N := S - R$. Clearly $\mathcal{R} + (0, 2) \subset \mathcal{S}$, $\mathcal{R} + (e, 0) \subset \mathcal{S}$, and $\mathcal{R} \subset \mathcal{S}$. Direct lattice-point summation (verified exactly for $e \in \{2,\dots,7\}, m \in \{1,\dots,12\}$ in `Exceptions.py` Check 04) gives:
   $$R(m) = e m^2 + (\lfloor e/2 \rfloor + 2)m + 1, \qquad N(m) = 2em + e + \lfloor e/2 \rfloor + 2,$$
   $$\binom{N(m)}{2} = 2 e^2 m^2 + O_e(m), \qquad \Delta_i(m) := \sum_{\mathcal{S}} i - \sum_{\mathcal{R}} a = e^2 m^2 + O_e(m), \qquad \Delta_j(m) := \sum_{\mathcal{S}} j - \sum_{\mathcal{R}} b = 2 e m^2 + O_e(m).$$
   For $e = 3$ specifically, the exact closed forms are $R(m) = 3m^2+3m+1$, $N(m) = 6m+6$, $\binom{N}{2} = 18m^2+33m+15$, $\Delta_i(m) = 9m^2+15m+7$, and $\Delta_j(m) = 6m^2+9m+4$.
4. **Hodge-dual integrality and exact triangular minors.** Let $A \in \mathbb{Z}^{R \times S}$ be the matrix whose row $(a,b) \in \mathcal{R}$ represents the polynomial $t^a z^b F(t,z)$ in the monomial basis $\mathcal{S}$ (nonzero entries $+d'$ at $(a,b+2)$, $-B'$ at $(a+e,b)$, $-C'$ at $(a,b)$).
   - **Primitivity:** For every prime $q$, $F \not\equiv 0 \pmod q$ (since $\gcd(d', B', C') = 1$) and $\mathbb{F}_q[t, z]$ is an integral domain, so $F \cdot H \equiv 0 \pmod q$ implies $H \equiv 0 \pmod q$. Hence $\operatorname{rank}_{\mathbb{F}_q}(A) = R$ for every prime $q$, which by Smith Normal Form gives $U \in \mathrm{GL}_R(\mathbb{Z})$, $V \in \mathrm{GL}_S(\mathbb{Z})$ with $U A V = (I_R \; 0)$ and $\gcd_{|I^c|=R} \det(A_{I^c}) = 1$.
   - **Exact Hodge duality:** Let $M \in \mathbb{Z}^{N \times S}$ evaluate the monomials in $\mathcal{S}$ at any $N$ integral solutions $(t_1, z_1), \dots, (t_N, z_N)$ in one smooth mod-$p$ class. Since $M A^T = 0$, we have $M V^{-T} (U A V)^T = 0$, so $M V^{-T} = (0_{N \times R} \; \widetilde{M})$ for an integer matrix $\widetilde{M} \in \mathbb{Z}^{N \times N}$. Put $\Delta_0 := \det(\widetilde{M}) \in \mathbb{Z}$. By Cauchy–Binet and Jacobi's complementary minor identity on $V \in \mathrm{GL}_S(\mathbb{Z})$, for every $I \subset \mathcal{S}$ of size $N$ with complement $I^c$ of size $R$:
     $$\det(M_I) = \pm \Delta_0 \cdot \det(A_{I^c}).$$
   - **Three triangular minors:** Ordering $\mathcal{R}$ by increasing $b$ (for $I_1^c = \mathcal{R}+(0,2)$), increasing $a$ (for $I_2^c = \mathcal{R}+(e,0)$), or increasing $a+b$ (for $I_3^c = \mathcal{R}$) makes $A_{I_1^c}, A_{I_2^c}, A_{I_3^c}$ triangular with constant diagonals $d', -B', -C'$ respectively, hence:
     $$|\det(A_{I_1^c})| = |d'|^R, \qquad |\det(A_{I_2^c})| = |B'|^R, \qquad |\det(A_{I_3^c})| = |C'|^R.$$
     Verified with nonzero $\Delta_0$ on four pairwise-coprime curves across $e \in \{2,3,4\}$ in `Exceptions.py` Check 05 (and failing when $g=19$ is not divided out in `NC3`).
5. **$p$-adic divisibility and size bound.**
   - Every monomial $t^i z^j$ expands on the smooth mod-$p$ class as an integral $p$-adic power series in the local parameter $\xi \in p\mathbb{Z}_p$ ($\xi = t - t_0$ when $z_0 \not\equiv 0$, or $\xi = z - z_0$ when $z_0 \equiv 0$). Therefore $p^{\binom{N}{2}} \mid \det(M_{I_1}) = \pm \Delta_0 (d')^R$. Since $p \nmid d'$, we obtain
     $$p^{\binom{N}{2}} \mid \Delta_0.$$
     Verified in both parameter directions at $e=3, N=9$ ($p^{36} \mid \det(M_{I_k})$) in `Exceptions.py` Check 06.
   - For $k \in \{1, 2, 3\}$, the monomial product over $I_k = \mathcal{S} \setminus I_k^c$ satisfies $\prod_{I_1} T^i Z^j = Z^{-2R} \prod_{\mathcal{S}} T^i Z^j / \prod_{\mathcal{R}} T^a Z^b$, $\prod_{I_2} T^i Z^j = T^{-eR} \prod_{\mathcal{S}} T^i Z^j / \prod_{\mathcal{R}} T^a Z^b$, and $\prod_{I_3} T^i Z^j = \prod_{\mathcal{S}} T^i Z^j / \prod_{\mathcal{R}} T^a Z^b$. Choosing $k$ attaining $\|F\|_{T,Z} = \max(|d'|Z^2, |B'|T^e, |C'|)$ gives
     $$|\Delta_0| = \frac{|\det(M_{I_k})|}{|\det(A_{I_k^c})|} \le \frac{N!\, T^{\Delta_i(m)} Z^{\Delta_j(m)}}{\|F\|_{T,Z}^{R(m)}}.$$
6. **Exponent comparison and vanishing.** Comparing $\log_X(p^{\binom{N}{2}}) > (\theta + \eta)\binom{N}{2}$ against $\log_X |\Delta_0|$:
   $$(\theta + \eta)\binom{N}{2} - \big((x+\varepsilon_X)\Delta_i + (\zeta+\varepsilon_X)\Delta_j - (\Phi_0 - \varepsilon_X) R\big) \ge 2 e^2 \eta m^2 - O_{e,K}(m) - O_e(m^2)\varepsilon_X,$$
   because $\theta \ge \frac{x}{2} + \frac{2\zeta - \Phi_0}{2e}$ cancels the leading $m^2$ term $e^2 x + 2e\zeta - e\Phi_0 = 2e^2(\frac{x}{2} + \frac{2\zeta - \Phi_0}{2e})$ identically (`Exceptions.py` Check 04). Fixing $m = m(e, K, \eta)$ large enough that $2e^2 \eta m^2$ exceeds twice the $O_{e,K}(m)$ error, and then taking $X \ge X_0(e, K, \eta, \varepsilon_\cdot)$ large enough that $O_e(m^2)\varepsilon_X + \log_X(N!) < \frac{1}{2} e^2 \eta m^2$, forces $|\Delta_0| < p^{\binom{N}{2}}$ and hence **$\Delta_0 = 0$** uniformly in $(d, B, C)$.
7. **Weighted-degree elimination.** Since $\Delta_0 = 0$ for every $N$-tuple in the class, every $N \times N$ minor of the evaluation matrix $M_{\mathrm{all}}$ vanishes, so $\operatorname{rank}(M_{\mathrm{all}}) < N = S - R$ and $\dim \ker(M_{\mathrm{all}}) > R = \dim W_m$. Thus there exists $G \in \ker(M_{\mathrm{all}}) \setminus W_m$ supported on $\mathcal{S}$. Because the top weighted-homogeneous part $d' z^2 - B' t^e$ of $F$ has weight $2e$ and $\mathbb{Q}[t,z]$ is a domain, any multiple $G = F \cdot H$ supported on $\mathcal{S}$ satisfies $\operatorname{wdeg}(H) = \operatorname{wdeg}(G) - 2e \le 2em$, i.e. $H \in \mathcal{R}$ and $G \in W_m$, contradiction. Thus $F \nmid G$. Replacing $d' z^2$ by $B' t^e + C'$ reduces $G$ modulo $F$ to a nonzero $P(t) + z Q(t)$ with $\deg P \le e(m+1)$, $\deg Q \le e(m+1) - e/2$. As $B' t^e + C'$ has simple roots, $d' P(t)^2 - (B' t^e + C') Q(t)^2 \not\equiv 0$ of degree $\le 2e(m+1)$, bounding the class by at most $4e(m+1) = O_{e,K,\eta}(1)$ points. Summing over $\le 2p$ classes and letting $\eta \to 0$ proves Theorem 1. $\square$

---

## 4. Proof of the Sharpened `X^(10/23 + o(1))` Bound (`local conditional deduction`)

**Theorem 2 (Improved Reciprocal Quadratic Sparsity Bound).** For every fixed $K > 0$ and $X \ge 2$, the number of coprime integers $a, b$ with $b > 0$, $X \le \max(|a|, b) < 2X$, $ac \ne 0$, $c = a + 4b$, and $\mathrm{rad}(|ab|)\sqrt{\mathrm{sf}(c)} \le K\sqrt{X}$ is at most $X^{10/23 + o(1)}$ as $X \to \infty$.

*(Saves $\frac{4}{9} - \frac{10}{23} = \frac{2}{207}$ over `rounds/091/Count.md:7`.)*

### 4.1 Sharper $z$-Interval Length and CRT Bound (1')

Keep the setup of `Count.md:11-21`, binning all 9 bounded exponents $(A, B, C, H, s_2, s_3, s_4, c_{\ge 5}, g_{\ge 5})$ in width $1/\log X$ initially (where $c_{\ge 5} = \sum_{p^e \parallel v,\, e \ge 5} \log_X p$ and $g_{\ge 5} = \sum_{p^e \parallel v,\, e \ge 5} (e-1)\log_X p \ge 4 c_{\ge 5}$), and passing to a convergent subsequence with limit count exponent $q > 10/23$.

**Lemma 1 (Sharpened CRT bound).** For any deterministic selection rule yielding a product $D \mid |v|$ of whole prime powers of $|v|$ with binned radical exponent $x$ and size exponent $y$:
$$q \le \max\!\left(A + C + x,\;\; A + \frac{C}{2} + H - \frac{1}{2} - (y - x)\right). \tag{1'}$$

*Proof.* Fix $(w, d, D)$. As verified in Section 2.2, $d z^2 \equiv \alpha w \pmod D$ has at most $8 \cdot 2^{\omega(D)} = X^{o(1)}$ residue classes for $z \pmod D$. For the interval length $L_z$ of permitted positive $z$:
- If $H = 1$, then $z^2 = (\alpha w + \beta v)/d$ varies in an interval of length $O(X^{1-C})$, so $L_z \le \sqrt{O(X^{1-C})} = O(X^{(1-C)/2}) = O(X^{H - 1/2 - C/2})$.
- If $H < 1$, then for sufficiently large $X$ we have $4|v| < X/2$, while $\max(|w|, |v|) \ge X$ forces $|w| \ge X$. Thus $|d z^2| = |\alpha w + \beta v| \ge |\alpha w| - |\beta v| \ge X/2$, so every permitted $z > 0$ satisfies $z \ge \sqrt{X / (2|d|)}$. Any two permitted $z_1, z_2$ therefore satisfy
  $$|z_2 - z_1| = \frac{|\beta(v_2 - v_1)|/|d|}{z_1 + z_2} \le \frac{O(X^{H-C})}{2\sqrt{X/(2|d|)}} = O\!\left(X^{H - \frac{1}{2} - \frac{C}{2} + o(1)}\right).$$
  (Verified in exact integers across 24 cases in `Exceptions.py` Check 10.)

Counting progressions modulo $D$ gives $O(X^{A + C + x + o(1)}(1 + X^{H - 1/2 - C/2 - y}))$, proving `(1')`. $\square$

### 4.2 Combined Even-Multiplicity Bound and Base Constraints

Write $v = V t^2$ with $t = \prod_{2 \mid v_p(v)} p^{v_p(v)/2}$ (all even multiplicities combined). Then $\gcd(V, t) = 1$ and $\log_X \mathrm{rad}(|V|) \le B - s_2 - s_4$ (`Exceptions.py` Check 11). By the uniform quadratic-ring bound of `Count.md:54-58` (Section 2.2), fixing $(w, d, V)$ leaves $X^{o(1)}$ solutions $(z, t)$, giving
$$s_2 + s_4 \le M := A + B + C - q.$$
By Corollary 1 ($e = 3$), $s_3 \le \max(M,\, 2M - C/3)$. We also have mass identities $s_2 + s_3 + s_4 + c_{\ge 5} \le B$, $s_2 + 2s_3 + 3s_4 + g_{\ge 5} = H - B$, $g_{\ge 5} \ge 4 c_{\ge 5}$, and $w$-differencing $2q \le B + C + \max(q, 2A)$. Set
$$\mathrm{Cap} := q - A - C, \qquad T := A + \frac{C}{2} + H - \frac{1}{2} - q, \qquad G_{\ne 3} := s_2 + 3 s_4 + g_{\ge 5} = (H - B) - 2 s_3.$$

### 4.3 Exact Rational Farkas Certificates (`ID0`–`ID6`)

Define the nonnegative base linear forms:
- $E_{\mathrm{rad}} := 1 - 2A - 2B - C \ge 0$, $E_{\mathrm{pair}} := A + B - q \ge 0$, $E_C := E_{\mathrm{rad}} + 2 E_{\mathrm{pair}} = 1 - 2q - C \ge 0$,
- $E_{\mathrm{ord}} := B - A \ge 0$, $E_H := 1 - H \ge 0$, $E_{\mathrm{diff}} := B + C - q \ge 0$ (once $B + C \ge q$),
- $E_{mB} := B - s_2 - s_3 - s_4 - c_{\ge 5} \ge 0$, $E_{mH}^- := -H + B + s_2 + 2s_3 + 3s_4 + g_{\ge 5} = 0$,
- $E_{\mathrm{even}} := M - s_2 - s_4 \ge 0$, $E_{s_3, M} := M - s_3 \ge 0$, $E_{s_3, H} := 2M - \frac{C}{3} - s_3 \ge 0$.

Every inequality needed for Theorem 2 is an exact polynomial identity (verified in `Exceptions.py` Check 13 and cross-checked via exact rational simplex in Check 14):

| ID | Proved inequality | Exact nonnegative Farkas decomposition | Threshold |
|---|---|---|---|
| `ID0` | If $B + C < q$, then $1 - \frac{5}{2}q \ge 0$ | $E_{\mathrm{rad}} + \frac{1}{2} E_{\mathrm{pair}} + \frac{1}{2} E_{\mathrm{ord}} + (2A+B+C-2q)$ | $q \le \frac{2}{5}$ |
| `ID1` | $\mathrm{Cap} \ge 5q - 2$ | $\frac{1}{2} E_{\mathrm{rad}} + E_{\mathrm{diff}} + \frac{3}{2} E_C$ | $\mathrm{Cap} > \frac{4}{23}$ |
| `ID2` | $\mathrm{Cap} - M \ge 7q - 3$ | $E_{\mathrm{rad}} + E_{\mathrm{diff}} + 2 E_C$ | $q > \frac{3}{7}$ |
| `ID3` | $B + 4\mathrm{Cap} - H \ge 23q - 10$ | $E_H + 2 E_{\mathrm{rad}} + 5 E_{\mathrm{diff}} + 7 E_C$ | $q > \frac{10}{23}$ |
| `ID4a` | $G_{\ne 3} - T \ge 5q - 2$ (if $s_3 \le M$) | $E_{mH}^- + 2 E_{s_3, M} + \frac{3}{2} E_{\mathrm{rad}} + E_C$ | $q > \frac{2}{5}$ |
| `ID4b` | $G_{\ne 3} - T \ge \frac{23q - 10}{3}$ (if $s_3 \le 2M - \frac{C}{3}$) | $E_{mH}^- + 2 E_{s_3, H} + \frac{5}{2} E_{\mathrm{rad}} + \frac{4}{3} E_C$ | $q > \frac{10}{23}$ |
| `ID5` | $\mathrm{Cap} - \frac{2}{3} T \ge \frac{23q - 10}{3}$ | $\frac{2}{3} E_H + \frac{5}{6} E_{\mathrm{rad}} + \frac{5}{3} E_{\mathrm{diff}} + \frac{13}{6} E_C$ | $q > \frac{10}{23}$ |
| `ID6` | $\mathrm{Cap} - (c_{\ge 5} + s_4 + s_2) \ge \frac{7q - 3}{2} + \frac{1}{2}(T - g_{\ge 5} - 3 s_4)$ | $\frac{1}{2}(T - g_{\ge 5} - 3 s_4) + \frac{1}{2} E_{mH}^- + \frac{1}{2} E_{\mathrm{even}} + E_{mB} + \frac{1}{2} s_4 + E_{\mathrm{rad}} + \frac{3}{4} E_C$ | $q > \frac{3}{7}$ |

### 4.4 Ignore-Cubes Selection Rule and Contradiction for $q > 10/23$

Suppose $q > \frac{10}{23}$ and set $\Delta := q - \frac{10}{23} > 0$. By `ID0`, $B + C \ge q$. By `ID1`, $\mathrm{Cap} > \frac{4}{23} > 0$, so the empty selection $D = 1$ in `(1')` gives $T \ge 0$. Fix $\varepsilon$ with $0 < \varepsilon < \min(\frac{23\Delta}{6},\, \frac{1}{46})$ and set $t_0 := T + \varepsilon$. For each point in the retained bin (at sufficiently large $X$), construct a divisor $D \mid |v|$ using *only* prime powers of multiplicity $e \ne 3$:

1. **Branch 1 (Single non-cubic item):** If some individual prime power $p^e \parallel v$ ($e \ge 5$), some individual $p^4 \parallel v$, or the whole square block $t_2^2$ has gain $\ge t_0$, choose that item as $D$.
   - Gain $\ge t_0 = T + \varepsilon$.
   - Cost: for $p^e$ ($e \ge 5$), exact integer divisibility $|v|/\mathrm{rad}(|v|) \ge p^{e-1} \ge p^4$ gives $\log_X p \le \frac{H(v)-B(v)}{4} \to \frac{H-B}{4} \le \mathrm{Cap} - \frac{23\Delta}{4}$ by `ID3`. For $p^4$ or $t_2^2$, cost $\le s_2(v) + s_4(v) \to s_2 + s_4 \le M \le \mathrm{Cap} - (7q-3) < \mathrm{Cap} - \frac{1}{23}$ by `ID2`.
2. **Branch 2 (Accumulate $e \ge 5$):** Otherwise every individual $e \ge 5$ prime has gain $< t_0$ (cost $< t_0/4$) and every individual $e = 4$ prime has gain $< t_0$ (cost $< t_0/3$). If $g_{\ge 5}(v) \ge t_0$, multiply $e \ge 5$ prime powers in increasing order of $p$ until gain first reaches $\ge t_0$.
   - Gain $\ge t_0$. Cost $< \frac{t_0}{4} + \frac{t_0}{4} = \frac{1}{2} t_0 < \frac{2}{3} t_0 \le \mathrm{Cap} - \frac{46\Delta}{9}$ by `ID5`.
3. **Branch 3 (All $e \ge 5$ plus $e = 4$):** Otherwise $g_{\ge 5}(v) < t_0$. If $g_{\ge 5}(v) + 3 s_4(v) \ge t_0$, put $R(v) := \frac{t_0 - g_{\ge 5}(v)}{3} > 0$.
   - *Subbranch 3a:* If some $p^4 \parallel v$ has $\log_X p \ge R(v)$, choose the smallest such $p$ and take $D = (\text{all } e \ge 5) \cdot p^4$. Gain $= g_{\ge 5}(v) + 3 \log_X p \ge t_0$; cost $= c_{\ge 5}(v) + \log_X p < \frac{g_{\ge 5}(v)}{4} + \frac{t_0}{3} < \frac{7}{12} t_0 < \frac{2}{3} t_0 \le \mathrm{Cap} - \frac{46\Delta}{9}$ (`ID5`).
   - *Subbranch 3b:* Otherwise every $p^4 \parallel v$ has $\log_X p < R(v)$. Starting from all $e \ge 5$ prime powers, multiply $p^4 \parallel v$ in increasing order of $p$ until the added $e = 4$ radical exponent first reaches $\ge R(v)$. Gain $\ge t_0$; cost $< c_{\ge 5}(v) + 2 R(v) \le \frac{g_{\ge 5}(v)}{4} + \frac{2(t_0 - g_{\ge 5}(v))}{3} = \frac{2}{3} t_0 - \frac{5}{12} g_{\ge 5}(v) \le \frac{2}{3} t_0 \le \mathrm{Cap} - \frac{46\Delta}{9}$ (`ID5`).
4. **Branch 4 (All non-cubic prime powers: $e \ge 5$, $e = 4$, and $e = 2$):** Otherwise $g_{\ge 5}(v) + 3 s_4(v) < t_0$. Take $D$ to be the product of all prime powers of $v$ of multiplicity $e \in \{2, 4\} \cup [5, \infty)$.
   - Gain $= G_{\ne 3}(v) \to G_{\ne 3} \ge T + \min(5q-2, \frac{23\Delta}{3}) > t_0 + \frac{23\Delta}{6}$ by `ID4a`/`ID4b`, so gain $\ge t_0$ for all large $X$.
   - Cost $= c_{\ge 5}(v) + s_4(v) + s_2(v)$.

Pigeonhole into the most populous of the 4 branches (factor $\le 4$), bin $(x, y) = (\log_X \mathrm{rad}(D), \log_X D)$ into $O((\log X)^2) = X^{o(1)}$ sub-bins, and pass to a convergent subsequence (preserving $q$). If Branch 4 is retained, every point in the sub-bin satisfies $g_{\ge 5}(v) + 3 s_4(v) < t_0$, so in the limit $T - g_{\ge 5} - 3 s_4 \ge -\varepsilon$, and `ID6` gives
$$x = c_{\ge 5} + s_4 + s_2 \le \mathrm{Cap} - \frac{7q - 3}{2} + \frac{\varepsilon}{2} < \mathrm{Cap} - \frac{1}{46} + \frac{1}{92} = \mathrm{Cap} - \frac{1}{92}.$$
In all four branches, the limiting $(x, y)$ satisfy $x \le \mathrm{Cap} - \mu$ with $\mu := \min(\frac{23\Delta}{4}, \frac{46\Delta}{9}, \frac{1}{92}) > 0$ and $y - x \ge T + \varepsilon$. Substituting into `(1')` gives $q \le \max(q - \mu,\, q - \varepsilon) < q$, contradiction. $\square$

---

## 5. Exact Extremal Obstruction Profiles (`counterexample` to further improvement within each method)

All four profiles below are exhaustively verified in `Exceptions.py` Check 15 (`verify_obstruction_profile` checks every base inequality, `w`-differencing, `v`-differencing, even-power Pell bound, every $e \in \{3,5,7\}$ determinant bound, and every subset $D \mid |v|$ against CRT bound `(1')`):

| Profile | Framework obstructed | $(q, A, B, C, H)$ | Prime-power profile of $v$ | Active tight constraints |
|---|---|---|---|---|
| **`OBS-1`** | Original `Count.md` + `Determinant.md` (no Hodge-dual saving) | $\left(\frac{4}{9}, \frac{1}{9}, \frac{1}{3}, \frac{1}{9}, \frac{7}{9}\right)$ | $v = p_1 p_*^3$, $(\log_X p_1, \log_X p_*) = (\frac{1}{9}, \frac{2}{9})$ | $\mathrm{Cap} = \frac{2}{9} = s_3 = 2M$; $T = 0$; $D = 1, p_1$ give gain $0 = T$; $D = p_*^3$ gives cost $\frac{2}{9} = \mathrm{Cap}$. Refutes $q < 4/9$ (`NC7`). |
| **`OBS-2`** | Upgraded Hodge-dual + CRT + even-block framework (cube bottleneck) | $\left(\frac{10}{23}, \frac{3}{23}, \frac{7}{23}, \frac{3}{23}, \frac{17}{23}\right)$ | $v = p_1 p_*^3$, $(\log_X p_1, \log_X p_*) = (\frac{2}{23}, \frac{5}{23})$ | $\mathrm{Cap} = \frac{4}{23}$; $s_3 = \frac{5}{23} = 2M - \frac{C}{3} > \mathrm{Cap}$; $T = 0$; $D = 1, p_1$ give gain $0 = T$; $D = p_*^3$ exceeds $\mathrm{Cap}$. Refutes $q < 10/23$ (`NC8`). |
| **`OBS-3`** | Upgraded Hodge-dual + CRT + even-block framework (5th-power bottleneck) | $\left(\frac{10}{23}, \frac{3}{23}, \frac{7}{23}, \frac{3}{23}, 1\right)$ | $v = p_1 p_*^5$, $(\log_X p_1, \log_X p_*) = (\frac{3}{23}, \frac{4}{23})$ | $\mathrm{Cap} = \frac{4}{23} = s_5 < 2M - \frac{C}{5} = \frac{27}{115}$; $B + 4\mathrm{Cap} = 1 = H$; $T = \frac{6}{23}$; $D = p_*^5$ has cost $\mathrm{Cap}$. Refutes $q < 10/23$ (`NC8`). |
| **`OBS-4`** | Square-$c$ special regime ($C = 0$, $c = z^2$) | $\left(\frac{3}{8}, \frac{1}{8}, \frac{3}{8}, 0, \frac{7}{8}\right)$ | $v = p_1 p_*^3$, $(\log_X p_1, \log_X p_*) = (\frac{1}{8}, \frac{1}{4})$ | $C = 0$ kills the $-C/(2e)$ Hodge-dual saving; $\mathrm{Cap} = \frac{1}{4} = s_3 = 2M$; $T = \frac{1}{8}$; $D = 1, p_1$ have gain $0 < T$; $D = p_*^3$ has cost $\mathrm{Cap}$. |

**Obstruction takeaway:** To push below `10/23` unconditionally on the full reciprocal quadratic locus, any new method must break **both** `OBS-2` (requiring a stronger saving on $d z^2 = \beta V t^3 + \alpha w$ beyond the Newton-polygon Hodge-dual saving $-C/6$, e.g. exploiting $H < 1$ via a $z$-shift or genus-1 Chabauty/height methods) **and** `OBS-3` (requiring a stronger bound on the genus-2 curve $d z^2 = \beta V t^5 + \alpha w$ at $H = 1$ than $X^{s_5/2 - C/10 + o(1)}$, such as a uniform Mordell/Dimitrov–Gao–Habegger–Kühne bound with controlled rank, or breaking the $B + C \ge q$ differencing barrier).

---

## 6. Uniformity Across Regimes and Cross-Audit of Related Files

1. **Special regime $C = 0$ ($c = z^2$) and triple subfamily (`rounds/091/Status.md:8`, `rounds/091/Equivalence.md:15-24`):**
   - When $C = 0$, `ID0` improves to $2q \le 2A + B \le \frac{3}{4} \implies q \le \frac{3}{8}$ if $B < q$; if $B \ge q$, then $2M \le 1 - 2q < 2q - \frac{1}{2} \le \mathrm{Cap}$ already for $q > \frac{3}{8}$, giving $X^{3/8+o(1)}$ (sharp for this method by `OBS-4`).
   - On the rational abc triple subfamily $a = -16AB/g, b = C_{\mathrm{abc}}^2/g$ (`rounds/091/Equivalence.md:20`, `rounds/091/check.py:90-107`, re-verified across 1084 triples in `Exceptions.py` Check 16), $X \asymp C_{\mathrm{abc}}^2$ and $C = 0$. The resulting exponents in $C_{\mathrm{abc}}$ satisfy the exact rational ordering (`Exceptions.py` Check 16):
     $$\frac{28}{45}\ \text{(\texttt{rounds/086/Bound.md:8})} \;<\; \frac{3}{4}\ \text{($C=0$ locus)} \;<\; \frac{20}{23}\ \text{(new general locus)} \;<\; \frac{8}{9}\ \text{(\texttt{Count.md:7})}.$$
     Thus the general reciprocal locus count still does not beat `rounds/086/Bound.md`'s rational triple count, confirming `rounds/091/Status.md:8`.
2. **Audit of `rounds/085/Packing.md:1-21` and `rounds/086/Bound.md:1-39` (uniformity over arbitrary number fields $F$ of degree $d$ and signature $(r_1, r_2)$):**
   - `Packing.md:3-19` relies only on the triangle inequality ($M_\sigma \le 2\,\mathrm{mid}_\sigma$), the product formula, and unit-height-shell cell packing with $L = \max(0, B-S)+5$ (yielding $B - 2h(P) + 1 + \log 2 - L < S - 2h(P) - 1 \le S - h(P) - h(P')$). Every constant is absolute and uniform in degree $d$, signature $(r_1, r_2)$, and discriminant $\delta$.
   - `Bound.md:12-37` combines `rounds/086/Projective.md:5-42` (using $\tau_k = \log\#\mathrm{Cl}(F)[k]/d \le \delta/2 + O(E)$ via Minkowski's convex body bound and `rounds/085/Energy.md:13`), the combined even-multiplicity bound $A + C \le 3P$ (`Bound.md:16`), and the selective-packing scalar implications verified in `formal/SelectivePacking.lean:22-43` ($10q \le 7R-h+3\delta/2$, $45q \le h+27R+13\delta/2$, $13q \le 3h+5R+3\delta/2$), giving $C(\alpha) = \min(2\alpha/3, \max((1+27\alpha)/45, (3+5\alpha)/13))$ and $C(1) = 28/45$ (`Exceptions.py` Check 16).
   - Structural contrast: `Count.md` / Theorem 2 operate strictly over $\mathbb{Q}$ (exploiting $\mathbb{Z}$-CRT arithmetic progressions and a trivial unit group for $z$), whereas `Packing.md` / `Bound.md` work uniformly over arbitrary number fields $F$ by replacing CRT with archimedean product-formula packing.
3. **Audit of `rounds/091/Mean.md:1-15`, `rounds/094/Status.md:1-11`, and `brox/main/MASTER_PLAN.md:7-24,97`:**
   - `Mean.md:5-15` constructs the mixed quadratic extension $L = \mathbb{Q}(z)$ ($z+z^{-1}=x$, $C_p(x) - 3S_p(x) = 0$) with $O(\log^3 p)$ IR67 cost, explicitly noting no general-field bound is inferred; this is orthogonal to the counting estimate of `Count.md` and `Determinant.md`.
   - Per `brox/main/MASTER_PLAN.md:97` and `rounds/094/Status.md:9-11`, the P0 exit gate requires an unconditional, noncircular comparison theorem with independent review and a nontrivial new pointwise arithmetic inequality; unconditional sparsity bounds permitting infinitely many exceptions (`4/9`, `10/23`, `28/45`) do not fulfill the P0 exit gate.

---

## 7. Summary of `studies/Exceptions/Exceptions.py` Checks and Negative Controls

- **16 check blocks, 30,715 assertions (`status=passed`):**
  - Checks 01–03: `Determinant.md` smoothness (45 curves), both-direction Hensel $p^{l(2l-1)}$ divisibility (44 tests), exponent-gap positivity.
  - Checks 04–06: Newton-polygon polynomials ($e=2\dots 7, m=1\dots 12$) and leading $m^2$ cancellation; global Hodge-dual identity and triangular minors ($d^R, B^R, C^R$) on 4 concrete curves ($e=2,3,4$, nonzero $\Delta_0$); $p^{36} \mid \Delta_0$ in both parameter directions ($N=9$).
  - Checks 07–11: Odd-prime CRT ($\le 2$ roots, 342 tests); wild prime $p=2$ exact maxima (unit $=4$, val-2 $k \le 2$ $=2$, val-2 $k \ge 3$ $=8$); coprime CRT multiplicativity (60 tests); sharpened $H < 1$ $z$-interval integer inequality (24 tests); Pell unit lower bound, uniform quadratic ideal count $\le \tau(N_0)$ (1860 tests), and combined even-multiplicity factorization (499 tests).
  - Checks 12–16: Original `4/9` budget identities; all 8 exact rational Farkas certificates (`ID0`–`ID6`) for `10/23`; exact rational simplex cross-check of all 5 ignore-cubes failure modes (max $= 10/23$); exhaustive verification of `OBS-1`, `OBS-2`, `OBS-3`, `OBS-4`; $C=0$ (`3/8`), `Bound.md` (`28/45`), and triple subfamily identities (1084 triples).
- **8 deliberate mutated failing negative controls (`NC1`–`NC8`, all rejected with `AssertionError`):**
  - `NC1`: Dropping $C \ne 0$ for even $e=4$ ($z^2 = t^4$ gives $64 > 32 = 4\sqrt{64}$ solutions).
  - `NC2`: Bad prime $p = 5 \mid C$ on $z^2 = t^3 + 25$ (singular class $(0,0) \bmod 5$ gives $\det \equiv 5625 \not\equiv 0 \pmod{5^6}$).
  - `NC3`: Non-primitive curve $g = \gcd(d,B,C) = 19$ breaks $d^R \mid \det(M_{I_1})$.
  - `NC4`: Non-squarefree $d$ ($4 \mid d$) gives $16 > 8$ roots mod $32$.
  - `NC5`: Non-coprime moduli $(12, 18)$ ($\gcd = 6$) break CRT product ($4 \ne 4 \cdot 2$).
  - `NC6`: Dropping prime-power multiplicity ($D \mapsto \mathrm{rad}(D)$) collapses CRT gain to $0$ ($17/25 \ge 11/25$).
  - `NC7`: Over-optimistic $q < 4/9$ without Hodge-dual saving refuted by `OBS-1`.
  - `NC8`: Over-optimistic $q < 10/23$ with Hodge-dual saving refuted by `OBS-2` and `OBS-3`.
