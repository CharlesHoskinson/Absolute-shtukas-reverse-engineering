# Uniform Progression Determinant, 2-Adic CRT, and the Exact 25/58 Barrier

We audit `rounds/102/Progression.md:1-52` across the full reciprocal family (`rounds/091/Reciprocal.md:3-12`, `rounds/091/Count.md:3-64`, `rounds/091/Determinant.md:1-17`, `rounds/102/check.py:1-38`, `formal/ProgressionBudget.lean:6-37`).

**Main conclusions (local conditional deduction + exact computation; not an independent P0 review):**
1. **Proof audit (`passed`):** Every step of the `X^(25/58 + o(1))` bound in `rounds/102/Progression.md:3-50` holds unconditionally on the full reciprocal family once two compressed steps are made explicit: (i) the uniform shifted-curve determinant argument for `F(u, z) = d z^2 - beta V (r + L u)^e - alpha w = 0` including `u = 0` and both smooth parameter directions (`p nmid 2 d z` and `p nmid f'(u)`), and (ii) the exact 2-adic valuation law forcing the odd part `L` of `|d|` in `Progression.md:30-32` (since `2 | d` forces `2 | a`, making the mod-2 congruence degenerate `0 = 0 (mod 2)`).
2. **Exact structural barrier (`25/58` is optimal for the proposed method):** No strict improvement below `25/58` is possible within the reciprocal progression method (binning, differencing, subset/partial-exponent CRT `(1)`, progression determinant `(2)` for all `e >= 3`, and all-even quadratic norm bounds) — not even under an oracle reducing every single-block curve `d z^2 = beta V t^e + alpha w` (`e >= 2`) to `X^o(1)` points (`s_e <= M`). An exact integer Farkas identity certifies `q <= 25/58` and proves **uniqueness** of the extremal parameter vector `(q, A, B, C, H) = (25, 8, 17, 8, 58)/58` with `(s_1, s_2, s_3, s_4, s_5, s_{>=6}) = (3, 0, 5, 5, 4, 0)/58` and **atomic indivisibility** of the three single-prime blocks `e in {3, 4, 5}`.

---

## 1. Exact Setup, Reciprocal Locus, and 2-Adic Structure

Fix `K > 0` and `X >= 2`. Consider coprime `a, b in Z` with `b > 0`, `X <= max(|a|, b) < 2X`, `c = a + 4b`, `a c != 0`, and
$$\operatorname{rad}(|ab|) \sqrt{\operatorname{sf}(c)} \le K \sqrt{X} \qquad (\texttt{rounds/102/Progression.md:3-7}).$$
This covers all exceptional points of the reciprocal locus `rounds/091/Reciprocal.md:5-10` (which additionally excludes `ac = square`). Write `c = d z^2` with `d` signed squarefree (`sf(c) = |d|`) and `z > 0`, and order `{a, b}` as `(w, v)` with `rad|w| <= rad|v|`, so `d z^2 = alpha w + beta v` with `{alpha, beta} = {1, 4}` (`rounds/102/Progression.md:11`).

**Lemma 1 (Coprimality and exact 2-adic valuation law).** For every valid pair `(a, b)`:
1. `gcd(b, c) = 1`, `gcd(a, c) in {1, 2, 4}`, and `|c| = |a + 4b| < 10X`.
2. Exactly four 2-adic regimes occur for `c = a + 4b` (using `gcd(a, b) = 1`, so `2 | a => 2 nmid b`):
   - `v_2(a) = 0 => v_2(c) = 0 => 2 nmid d, 2 nmid z`;
   - `v_2(a) = 1 => v_2(c) = 1 => 2 || d, 2 nmid z`;
   - `v_2(a) = 2 => v_2(c) >= 3 => 2 | z` (both `2 || d` and `2 nmid d` occur, e.g., `(a, b) = (4, 1)` gives `c = 8, d = 2, z = 2`; `(a, b) = (12, 1)` gives `c = 16, d = 1, z = 4`);
   - `v_2(a) >= 3 => v_2(c) = 2 => 2 nmid d, 2 || z`.
3. Consequently, `2 | d => v_2(a) in {1, 2}`, so `2 | a` and `gcd(|d|, ab) >= 2`. In contrast, the odd part `L = |d| / 2^{v_2(d)}` is odd, squarefree, satisfies `L in {|d|, |d|/2}`, and satisfies `gcd(L, ab) = 1` (if an odd prime `p | L` divided `w` or `v`, then `p | alpha w + beta v` and `p nmid alpha beta = 4` would force `p | gcd(w, v) = 1`).

*Proof.* Immediate from `c = a + 4b`, `gcd(a, b) = 1`, and the ultrametric triangle inequality at `p = 2`. Verified exhaustively on all `4405` coprime pairs with `1 <= b <= 60`, `|a| <= 60`, `ac != 0` (`CHECK 01`; `NC2` confirms `gcd(|d|, ab) != 1` when `2 | d`).

---

## 2. Binning, Differencing, and CRT Compatibility at `p = 2`

Subdivide `rad|w|, rad|v|, |d|, |v|` into multiplicative bins of width `1 / log X` (plus signs, ordering, and the fixed finite list of block exponents `s_2, s_3, s_4, s_5, x, g` and selected `D`-exponents; `<= 12` binned quantities total, costing `O((log X)^12) = X^o(1)`). By Rankin's bound over `Q` (`rounds/091/Count.md:11`, `rounds/085/Energy.md:13`),
$$\#\{1 \le n \le 2X : \operatorname{rad}(n) \le Y\} \le (2X)^\varepsilon Y \prod_p \left(1 + \frac{1}{p(p^\varepsilon - 1)}\right) = O_\varepsilon(Y X^\varepsilon) = Y X^{o(1)}.$$
Along a convergent subsequence with limiting base-`X` log exponents `(q, A, B, C, H)` and `q > 25/58`:
$$q \le A + B \le \frac{1 - C}{2}, \qquad 0 \le A \le B \le H \le 1, \qquad C \ge 0, \qquad 2q \le B + C + \max(q, 2A)$$
(`rounds/102/Progression.md:13`; the last inequality is Cauchy-Schwarz on `(v, d)` rows using `d(z_1 - z_2)(z_1 + z_2) = alpha(w_1 - w_2)` from `rounds/091/Count.md:25-31`). If `B + C < q`, then `2A > q` and `A <= (1 - C)/4` give `2q <= (1 - C)/2 + C + (1 - C)/4 = 3/4 + C/4 <= 1 - q/2`, so `q <= 2/5 < 25/58`, contradiction; hence `B + C >= q` (`rounds/102/Progression.md:15`). Define
$$U = 1 - 2q, \quad M = A + B + C - q, \quad P = q - A - C, \quad T = A + \frac{C}{2} + H - \frac{1}{2} - q, \quad G = H - B.$$

**Lemma 2 (Exact CRT root counts at `p = 2` and odd primes; congruence `(1)`).** Let `D | |v|` be any selected product of whole prime powers of `|v|`, with `rad(D) = X^{x + o(1)}` and `D / rad(D) = X^{y + o(1)}`.
1. At each odd prime power `p^k || D`: `p nmid alpha w`, so `d z^2 = alpha w (mod p^k)` has `0` roots if `p | d` and `0` or `2` roots if `p nmid d`.
2. At `p = 2` (`2^k || D`, so `w` is odd and `v_2(d) in {0, 1}`):
   - **Unit case (`alpha = 1, beta = 4`, i.e., `v = b` even):** `d z^2 = w (mod 2^k)` has `0` roots when `2 | d`, and exact maxima `(1, 2, 4, 4, 4, ...)` for `k = 1, 2, 3, 4, 5, ...` when `2 nmid d`.
   - **Dyadic case (`alpha = 4, beta = 1`, i.e., `v = a` even):** `d z^2 = 4w (mod 2^k)` has exact maxima `(2, 2, 2, 4, 8, 8, ...)` for `k = 1, 2, 3, 4, 5, 6, ...`. For every `k >= 3`, a solution forces `v_2(d z^2) = 2`, hence `2 nmid d` (squarefreeness of `d` is essential: `4 | d` gives `16` roots mod `32`, `NC1`) and `z = 2 z'` with `z'` odd, reducing to `d (z')^2 = w (mod 2^{k-2})` with `<= 4` roots mod `2^{k-2}` and `<= 8` lifts `z = 2 z' (mod 2^k)`.
   By CRT over coprime prime powers, `# {z mod D : d z^2 = alpha w (mod D)} <= 8 * 2^{omega_odd(D)} <= 4 * 2^{omega(D)} = X^{o(1)}` (`CHECK 02`, `17566` checks).
3. **Sharpened `z`-interval (`rounds/102/Progression.md:28`):**
   - If `H = 1`, `|c| < 10X` gives `0 < z < sqrt(10 X / |d|) = O(X^{1/2 - C/2 + o(1)}) = O(X^{H - 1/2 - C/2 + o(1)})`.
   - If `H < 1`, then for large `X` the bin satisfies `|v| in [V_0, e V_0]` with `4 e V_0 < X / 2`, so `max(|w|, |v|) >= X` forces `X <= |w| < 2X` and `|c| = |alpha w + beta v| in [X/2, 9X]` regardless of signs. Thus `z >= z_min >= sqrt(X / (2|d|))`, while `z_max^2 - z_min^2 <= 4(e - 1) V_0 / |d|`, whence
     $$z_{\max} - z_{\min} = \frac{z_{\max}^2 - z_{\min}^2}{z_{\max} + z_{\min}} \le \frac{4(e - 1) V_0 / |d|}{2 \sqrt{X / (2|d|)}} = O\!\left(X^{H - 1/2 - C/2 + o(1)}\right)$$
     (`CHECK 03`, `40` exact integer/Fraction checks).
4. Summing `floor(L_z / D) + 1` over `<= X^{A + C + x + o(1)}` choices of `(w, d, D)` and `X^{o(1)}` classes gives
   $$q \le \max\!\left(A + C + x,\; A + \frac{C}{2} + H - \frac{1}{2} - y\right) \iff x \ge P \text{ or } y \le T \qquad (1).$$
   Note `(w, d, z)` uniquely recovers `v = (d z^2 - alpha w)/beta`. Taking `D = 1` (`x = y = 0`) and `P >= 5q - 2 > 0` forces `T >= 0`.

---

## 3. Uniform Determinant Bound in an Arithmetic Progression

Fix `e >= 3` (in particular `e in {3, 5}`) and write `v = V t^e`, where `t = prod_{p^e || |v|} p` has log exponent `s_e`, so `rad|V| = rad|v| / t` has exponent `B - s_e` (`rounds/102/Progression.md:30`). Fixing `(w, d, V)` costs `<= X^{A + C + B - s_e + o(1)}` choices.

**Why `L` must be the odd part of `|d|`:** By Lemma 1, when `2 | d` we have `v_2(a) in {1, 2}` and `b` odd, so for both `(alpha, beta) = (1, 4)` (`w = a` even) and `(alpha, beta) = (4, 1)` (`2 | V` since `e >= 3`), the congruence `beta V t^e = -alpha w (mod 2)` degenerates to `0 = 0 (mod 2)` (`CHECK 04`, `NC2`). Passing to the odd squarefree part `L = |d| / 2^{v_2(d)}` preserves `log_X L -> C` while guaranteeing `gcd(beta V, L) = gcd(alpha w, L) = 1`.

Modulo each prime `p | L`, `beta V t^e = -alpha w (mod p)` has `0` or `gcd(e, p - 1) <= e` roots in `F_p^*`; by CRT there are `<= e^{omega(L)} = X^{o(1)}` classes `r in [0, L)`. Writing `t = r + L u` gives an exact bijection with `u in Z` satisfying `0 <= u <= U_max := max(1, floor(t_max / L_min)) = X^{y_0 + o(1)}`, where `y_0 = max(s_e - C, 0)` (`CHECK 04`, `598` checks).

**Proposition 1 (Uniform shifted-curve determinant bound; fills in `rounds/102/Progression.md:34` and `rounds/091/Determinant.md:3-17`).** For fixed `e >= 2`, `eta in (0, 1)`, and all sufficiently large `X` (uniformly in `w, d, V, r, L` inside the bin), the curve
$$F(u, z) := d z^2 - f(u) = 0, \qquad f(u) := \beta V (r + L u)^e + \alpha w,$$
has at most `O_{e, eta}(X^{y_0 / 2 + eta})` integral solutions `(u, z)` with `0 <= u <= U_max` and `0 < z < sqrt(10 X)`. Consequently,
$$s_e \le M + \frac{\max(s_e - C, 0)}{2}, \qquad \text{hence } s_e \le \max(M, 2M - C) \le U \qquad (2).$$

*Proof.*
1. **Uniform auxiliary prime:** Set `P_bad = |2 e d alpha beta V w| <= 320 e X^3`. For `X >= 320 e`, the number of primes `p >= X^{y_0/2 + eta}` dividing `P_bad` is at most `log(320 e X^3) / ((y_0/2 + eta) log X) <= 4 / eta`. By Bertrand's postulate on `floor(4/eta) + 1` consecutive dyadic intervals starting at `X^{y_0/2 + eta}`, there exists a prime `p nmid P_bad` with `X^{y_0/2 + eta} <= p <= 2^{floor(4/eta) + 1} X^{y_0/2 + eta}` uniformly. Since `L | d`, `p nmid L` automatically.
2. **Smoothness and class bound mod `p`:** Since `p nmid L`, `u -> r + L u (mod p)` is a bijection on `F_p`. The partial derivatives `F_z = 2 d z` and `F_u = -e L beta V (r + L u)^{e-1}` cannot both vanish on `F(u, z) = 0 (mod p)`, because `p nmid 2 d` and `p nmid e L beta V` would force `z = 0` and `r + L u = 0 (mod p)`, hence `alpha w = 0 (mod p)`, contradicting `p nmid alpha w`. For each `u in F_p`, `d z^2 = f(u) (mod p)` has `<= 2` roots `z`, so `|E_u(F_p)| <= 2p` (`CHECK 05`, `40` checks; `NC3` shows `p | L` creates singular points).
3. **`p^{ell(2 ell - 1)}` divisibility over `Z / p^{ell(2 ell - 1)} Z`:** Let `(u_1, z_1), ..., (u_{2 ell}, z_{2 ell})` be `2 ell` solutions in one smooth class `(u_0, z_0) mod p` (allowing `u_j = 0`), and let `M` be the `2 ell x 2 ell` matrix with rows `(1, u_j, ..., u_j^{ell - 1}, z_j, ..., z_j u_j^{ell - 1})`. By smoothness, either `p nmid F_z(u_1, z_1)` or `p nmid F_u(u_1, z_1)`. By formal Hensel inversion over `Z_p`, the dependent coordinate expands about `(u_1, z_1)` as a `Z_p`-integral power series in the parameter difference (`Delta u_j in p Z` or `Delta z_j in p Z`), which uniquely determines the solution in that class. Truncating modulo `p^{ell(2 ell - 1)}` turns `det(M)` into a finite `Z_p`-linear combination of `det((Delta_j)^{m_k})`; equal `m_k` give zero determinant, and distinct nonnegative `m_k` satisfy `sum m_k >= 0 + 1 + ... + (2 ell - 1) = ell(2 ell - 1)`. Hence `p^{ell(2 ell - 1)} | det(M)` (`CHECK 06`, `38` exact checks across `ell = 2, 3, 4` in both parameter directions and explicit `u = 0`; `NC4` shows a two-branch singular class at `p = 5 | alpha w` drops `v_5(det)` to `4 < 6`).
4. **Uniform size comparison (including `u = 0` and `y_0 = 0`):** Using `|u_j| <= U_max` (`0^0 = 1`) and `0 < z_j < sqrt(10 X)`, Leibniz expansion yields `|det(M)| <= (2 ell)! (10 X)^{ell/2} U_max^{ell(ell - 1)}`. Comparing exponents with `p^{ell(2 ell - 1)} >= X^{(y_0/2 + eta) ell(2 ell - 1)}`, the normalized gap per `ell` is
   $$\eta(2\ell - 1) + \frac{y_0 - 1}{2} - \varepsilon_X(\ell - 1) - \frac{\log((2\ell)!\,10^{\ell/2})}{\ell \log X}.$$
   Choosing the fixed integer `ell = floor(1 / (2 eta)) + 2` gives `eta(2 ell - 1) + (y_0 - 1)/2 > 1/2` uniformly for all `y_0 >= 0` (`CHECK 06`, `16` exact checks). For all sufficiently large `X`, `|det(M)| < p^{ell(2 ell - 1)}`, forcing `det(M) = 0`.
5. **Uniform nonvanishing after eliminating `z`:** Every class has rank `< 2 ell`, giving `(P, Q) != (0, 0)` of degree `< ell` with `P(u) + z Q(u) = 0` on the class, so `R(u) := d P(u)^2 - f(u) Q(u)^2` vanishes on all `u` in the class. Over `Z[u]`, `f` satisfies the **exact uniform Bezout identity**
   $$e L \cdot f(u) - (r + L u) \cdot f'(u) = e L \alpha w \ne 0,$$
   with exact Sylvester resultant `Res_u(f, f') = (e beta V L^e)^e (alpha w)^{e - 1} != 0` (`CHECK 05`, `20` checks; `NC5` confirms `w = 0` collapses `f` to a square). Thus `f(u)` is squarefree of degree `e >= 1` in `Q[u]` and cannot equal `d (P/Q)^2` in `Q(u)`. Hence `R != 0`, `deg R <= 2 ell - 2 + e`, each class has `<= 2 ell - 2 + e` positive-`z` solutions, and summing over `<= e^{omega(L)}` classes `r` and `<= 2p` classes mod `p` gives `O_{e, eta}(X^{y_0/2 + eta + o(1)})` solutions. Letting `X -> infinity` then `eta -> 0^+` yields `s_e <= M + max(s_e - C, 0)/2`, and `2M - C = U - (1 - 2A - 2B - C) <= U` (`CHECK 08`).

**Remark (Why Hodge-dual divisibility gives no further saving on the progression curve):** Because `beta V r^e + alpha w = 0 (mod L)` and `L | d`, **every** coefficient of `F(u, z)` is divisible by `L`. Dividing by `L` yields the primitive curve `F_1(u, z) = d_0 z^2 - beta V L^{e-1} u^e - ... + k_0 = 0` with `d_0 = d / L in {+-1, +-2}`: the `d`-factor cancels completely from `z^2` (`NC6`). Choosing the leading Hodge-dual monomial to be `-beta V L^{e-1} u^e` instead yields divisibility by `(|V| L^{e-1})^{e m^2}` against `Z^{2 e m^2}` and `p^{2 e^2 m^2}`, giving exponent `((1 - C) - (H - e s_e + (e - 1)C)) / (2 e) = (s_e - C)/2 + (1 - H)/(2 e) >= (s_e - C)/2`, equal at `H = 1` and strictly worse for `H < 1` (`CHECK 06`, `12` checks).

**All-even quadratic norm bound (`rounds/102/Progression.md:38`, `rounds/091/Count.md:54-58`):** Writing `v = V_odd t_even^2` with `t_even = prod_{k >= 1} prod_{p^{2k} || v} p^k` removes **all** even-multiplicity primes from `V_odd` (`rad|V_odd| = rad|v| / prod_{k>=1} R_{2k}`). Fixing `(w, d, V_odd)` gives `(d z)^2 - (d beta V_odd) t_even^2 = d alpha w` with `X^{o(1)}` solutions (when `L > 1`, `v_p(d beta V_odd) = 1` for `p | L` so `d beta V_odd` is never a square; imaginary orders have `<= 6` units; real quadratic units `eps > 1` satisfy `eps >= (1 + sqrt(5))/2` uniformly via integral trace `T` and norm `N in {+-1}` giving `T >= 1` if `N = -1` and `T >= 3` if `N = 1`, hence `T^2 - 4N >= 5`; ideal count of norm `|N_0|` is `<= tau(|N_0|) = X^{o(1)}`). Hence `S_even := sum_{k >= 1} s_{2k} <= M`, strengthening `s_2 + s_4 <= M` (`CHECK 07`, `129` checks).

---

## 4. Exact Integer Farkas Proof of `q <= 25/58` and the Complete Structural Barrier

Let `x, g` be the total cost and gain of prime powers of exponent `e >= 5` in `|v|`, so `4x <= g` and `G = H - B = s_2 + 2 s_3 + 3 s_4 + g`. For `q > 25/58 > 3/7`:
- Every single prime power of exponent `e >= 5` has cost `<= max(s_5, G/5) <= max(U, (2 - 3q)/5) < P` with uniform margins `P - U >= 7q - 3 > 1/58` and `P - (2 - 3q)/5 >= 4(7q - 3)/5 > 4/290` (`CHECK 08`).
- Since `2P - T >= 2(7q - 3) > 2/58`, if `g > T` then choosing `R in (T, min(g, 2P))` and either taking one item of gain `>= R` or accumulating items until first reaching `R` (giving gain in `[R, 2R)` and cost `<= (1/4)(2R) = R/2 < P`) contradicts `(1)` after binning `(rad D, D / rad D)`. Hence `4x <= g <= T` (`rounds/102/Progression.md:42-44`).
- Using `G - (T + q) = (1 - C)/2 - (A + B) >= 0` (`H` cancels identically!) and `q - 3U = 7q - 3 > 1/58`: adjoining cubes to `e >= 5` omits gain `s_2 + 3 s_4 <= 3M <= 3U < q` (so gain `> T`, forcing `x + s_3 >= P`), and adjoining fourth powers omits gain `s_2 + 2 s_3 <= 3U < q` (forcing `x + s_4 >= P`).

**Theorem 1 (Exact Integer Farkas Identity and Uniqueness).** As an exact identity of linear forms in `(q, A, B, C, H, s_2, s_3, s_4, x, g)` (`CHECK 08`, `16` checks):
$$4(25 - 58q) = 8(H - B - s_2 - 2s_3 - 3s_4 - g) + 91(1 - 2A - 2B - C) + 140(A + B - q) + 50(B + C - q) + 10(1 - H) + 8 s_2 + 10(g - 4x) + 2(T - g) + 16(x + s_3 - P) + 24(x + s_4 - P).$$
Hence `q <= 25/58` (improving `10/23` by `5/1334` and `4/9` by `7/522`). Moreover, because all 9 inequality multipliers `(91, 140, 50, 10, 8, 10, 2, 16, 24)` are strictly positive and every strict margin (`q > 3U`, `P > U`, `2P > T`) still holds at `q = 25/58`, **any** limiting profile attaining `q = 25/58` must zero all 9 slacks simultaneously, uniquely fixing (`CHECK 09`, exact `9 x 9` rational solve):
$$(q, A, B, C, H) = \left(\frac{25}{58}, \frac{8}{58}, \frac{17}{58}, \frac{8}{58}, 1\right), \qquad (s_1, s_2, s_3, s_4, s_5, s_{\ge 6}) = \left(\frac{3}{58}, 0, \frac{5}{58}, \frac{5}{58}, \frac{4}{58}, 0\right),$$
with `(U, M, P, T, G) = (8, 8, 9, 16, 41)/58`. Under full subset-CRT `(1)`, each of `s_3, s_4, s_5` must furthermore be a **single indivisible prime atom**:
- If `s_4` or `s_5` splits (`>= 3` atoms in `{e in {4, 5}}` summing to `P = 9/58`), dropping the smallest atom (cost `c_min <= P/3 = 3/58`, gain `<= 4 c_min <= 12/58`) leaves cost `< P` and gain `>= 31/58 - 12/58 = 19/58 > 16/58 = T`, contradicting `(1)` (`NC8`).
- If `s_3` splits (`>= 2` atoms in `{e = 3}`), dropping the smallest `e = 3` atom (cost `c_min <= s_3/2 = 5/116`, gain `<= 5/58`) from `{e in {3, 5}}` leaves cost `< P` and gain `>= 26/58 - 5/58 = 21/58 > 16/58 = T`, contradicting `(1)`.

**Theorem 2 (Exact Structural Barrier at `25/58`).** The unique atomic profile `{(1, 3/58), (3, 5/58), (4, 5/58), (5, 4/58)}` (`rounds/102/Progression.md:52`) satisfies:
1. All basic inequalities and **both** differencing inequalities (`2q <= B + C + max(q, 2A)` and symmetric `2q <= A + C + max(q, 2B)`).
2. All `2^4 = 16` subset-CRT inequalities `(1)` and all `2 * 4 * 5 * 6 = 240` partial-exponent divisors `D = p_1^{f_1} p_3^{f_3} p_4^{f_4} p_5^{f_5}` (`0 <= f_i <= e_i`).
3. All progression-determinant bounds `(2)` for every `e >= 2` (and all-multiples-of-`e` blocks), the all-even quadratic norm bound `S_even = 5/58 <= 8/58 = M`, and **even the unbeatable single-curve oracle floor** `s_e <= M` (with strict slack `>= 3/58` and `s_e < C = 8/58`, so `u = 0` already for every `e >= 2`!).
4. Symmetric `w`-bounds (since `B + C = 25/58 = q`, fixing `(v, d)` already saturates `q`) and the Pell/continued-fraction gap bound `q <= B + C - S_even + max(E_2 + H_w - (H + C)/2, 0)` for all `H_w in [28/58, 1]`.

Consequently, **`25/58` is the sharp, unimprovable ceiling of the reciprocal progression method** (`CHECK 09`, `272` checks; `NC7` refutes `q < 25/58`). By contrast:
- When `C = 0` (`|d| = X^{o(1)}`), `q > 3/8` forces `P >= 2q - 1/2 > 1 - 2q >= T` and `2M < P`, giving `g_{>=3} <= T` and `q <= M <= 1/2 - q` (contradiction); the sharp ceiling is `q = 3/8`, attained by `(q, A, B, C, H) = (3, 1, 3, 0, 8)/8` with atoms `{(2, 1/8), (3, 2/8)}`.
- If prime-power blocks were infinitely divisible (no large single primes), continuous knapsack duality (`lambda P + sum max(e - 1 - lambda, 0) s_e <= T`) gives `G - T <= (T/P)(B - P)`, hence `P q <= T M` and `3q^2 - 6q + 2 >= 0`, forcing `q <= 1 - 1/sqrt(3) in (422/1000, 423/1000) < 3/7 < 25/58` (`CHECK 09`). Thus **atomic indivisibility of the three primes `(p_3, p_4, p_5)`** is the exact obstruction preventing improvement below `25/58`. Breaking `25/58` requires a genuinely multi-block method acting simultaneously on at least two of `(p_3, p_4, p_5)` (beating the heuristic congruence count `X^{s_i + s_j - C}`) or avoiding fixing `d`.

---
