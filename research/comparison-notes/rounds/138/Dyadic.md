# First exceptional polynomial shadows

[Guide](Studies.md) · [Finite examples](Dyadic.py)

The first exceptional support occurs at six and fails the AHE14 divisibility test.

Target: F0.5c-H Q3 ([`brox/f43f023d/MASTER_PLAN.md:23,97`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/MASTER_PLAN.md#L23)), classifying the exceptional cases $r_0 > r$ or $e > 0$ left open in [`rounds/127/Rigidity.md:53`](../../rounds/127/Rigidity.md) and checking the actual minimal model, discriminant, conductor, and dyadic node of AHE14 ([`brox/3185b14c/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md:7-14`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md#L7-L14)). All theorems below are local conditional deductions pending independent second-reader review; no abc, Vojta, or P0 claim is made or assumed.

## 1. Exact Setup and Structural Degree Bounds

From [`rounds/127/Rigidity.md:7-20`](../../rounds/127/Rigidity.md), work over $\mathbb{Q}$ with nonconstant reduced rational functions $F = P/Q$ and $G = L/R$ ($\gcd(P,Q) = \gcd(L,R) = 1$) satisfying:

1. $P + Q = c X^r$ ($c \in \mathbb{Q}^\times$, $r \ge 1$) and $X^r \mid (L + R)$.
2. $F(X) = 1 + O(X^{-s})$ and $G(X) = 1 + O(X^{-s})$ as $X \to \infty$, for an integer $s \ge 1$.
3. Every complex zero of $L$ is a zero of $P$, and every complex zero of $R$ is a zero of $Q$ (sign-preserving support inclusion).

Define $t = \#\operatorname{roots}(PQ)$, $r_0 = \operatorname{ord}_0(L+R) \ge r$, $s_0 = \operatorname{ord}_\infty(G - 1) \ge s$, $s_F = \operatorname{ord}_\infty(F - 1) \ge s$, $z = t - \#\operatorname{roots}(LR) \ge 0$, and the nonzero repeated-root excess
$$e = \sum_{\alpha \in \mathbb{C}^\times} \max\big(0,\, \operatorname{ord}_\alpha(L + R) - 1\big) = \deg(L+R) - r_0 - (\#\operatorname{roots}(L+R) - 1).$$
Let $B_P = \operatorname{rad}(P)$ and $B_Q = \operatorname{rad}(Q)$ be the monic squarefree parts of $P$ and $Q$, $B = B_P B_Q$ ($\deg B = t$), $U = B F'/F$, and $V = B G'/G$ ([`rounds/127/Rigidity.md:31-35`](../../rounds/127/Rigidity.md)).

**Lemma 0 (Degree and support ceiling).** Under hypotheses (1)–(3):
- $\deg P = \deg Q = r$ and $\deg L = \deg R = \deg(L+R) = m \ge 1$; in particular $t \le 2r$.
- Under the conductor threshold $t - r_0 - e \le s$ ([`rounds/127/Rigidity.md:17`](../../rounds/127/Rigidity.md)), equality holds with $s_0 = s$, $z = 0$, $t = r_0 + s + e$, and
  $$(r_0 - r) + e = t - r - s \le r - s.$$
  Hence every exceptional case ($r_0 > r$ or $e > 0$) requires $r \ge s + 1 \ge 2$ and $t \ge 4$. In particular, no exceptional case exists at $r = 1$ ($t = 2$).

*Proof.* Since $F = P/Q \to 1$ at $\infty$, $\deg P = \deg Q = d \ge 1$ and $\operatorname{lc}(P) = \operatorname{lc}(Q) = a \neq 0$. In characteristic $0$, $\operatorname{lc}(P) + \operatorname{lc}(Q) = 2a \neq 0$, so $\deg(P+Q) = d$. Since $P + Q = c X^r$ with $c \neq 0$, $d = r$ and $c = 2a$, giving $t \le \deg(PQ) = 2r$. The same leading-coefficient sum gives $\deg L = \deg R = \deg(L+R) = m$. By [`rounds/127/Rigidity.md:35-39`](../../rounds/127/Rigidity.md), $t - s_0 - 1 = \deg V \ge r_0 - 1 + e + z$, so $t \ge r_0 + s_0 + e + z$. Combined with $t - r_0 - e \le s \le s_0$ and $z \ge 0$, we obtain $s_0 = s$, $z = 0$, $t = r_0 + s + e \le 2r$, hence $(r_0 - r) + e \le r - s$. Since $s \ge 1$, $(r_0 - r) + e \ge 1$ forces $r \ge 2$ and $t = r + s + (r_0 - r + e) \ge 4$. $\square$

## 2. Theorem 1: Unconditional Exclusion of $r_0 > r$ and the Universal Dyadic Valuation Law

Normalize $P, Q$ monic of degree $r$ ($P + Q = 2 X^r$) and $L, R$ monic of degree $m \ge 1$. Since $\gcd(P,Q) = \gcd(L,R) = 1$ and $X^r$ divides $P+Q$ and $L+R$, $P(0) = -Q(0) \neq 0$ and $L(0) = -R(0) \neq 0$. Expand at $X = 0$:
$$F(X) = -1 + \alpha_F X^r + O(X^{r+1}), \qquad G(X) = -1 + \alpha_G X^r + O(X^{r+1}),$$
where $\alpha_F = -2/P(0) \neq 0$ and $\alpha_G = -[X^r](L+R)/L(0) \in \mathbb{Q}$ (with $\alpha_G = 0 \iff r_0 > r$).

**Theorem 1 (Partial-fraction rigidity and universal dyadic law).** Assume ONLY hypotheses (1)–(3) of [`rounds/127/Rigidity.md:7-11`](../../rounds/127/Rigidity.md) (neither threshold (1), nor $e = 0$, nor $z = 0$ is needed; the polynomial identity holds over any field of characteristic $0$). Then:
1. $\alpha_G / \alpha_F = m / r$.
2. In particular $\alpha_G \neq 0$, so **$r_0 = r$ unconditionally**: no exceptional case with $r_0 > r$ exists at any $(r, s, t, e)$.
3. Clear denominators so $P, Q, L, R \in \mathbb{Z}[X]$ have positive leading coefficients, and for $X = 2^n$ write $F(2^n) = a_n/b_n$ and $G(2^n) = L_n/R_n$ in positive lowest terms with $H_n = L_n + R_n$. For all $n > \max(v_2(P(0)), v_2(L(0)), v_2(\tilde C(0)))$ with $P(2^n), Q(2^n), L(2^n), R(2^n) > 0$ (where $L + R = X^r \tilde C$), the proposed shadow numerator $u_n = a_n H_n / (a_n + b_n) \in \mathbb{Q}$ has exact $2$-adic valuation
   $$v_2(u_n) = v_2(m) - v_2(r).$$
   Once $v_2(H_n) = rn + v_2(\alpha_G) > 4$, the AHE14 dyadic node condition $8 \mid u_n$ ([`brox/3185b14c/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md:7-14`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md#L7-L14)) therefore requires **$v_2(m) \ge v_2(r) + 3$**.

*Proof.* Set $\rho = \alpha_G / \alpha_F \in \mathbb{Q}$. Near $X = 0$, $F'/F = -r \alpha_F X^{r-1} + O(X^r)$ and $G'/G = -r \alpha_G X^{r-1} + O(X^r)$. Since $B(0) \neq 0$, the polynomial $V - \rho U = B(G'/G - \rho F'/F)$ vanishes at $0$ to order at least $r$, so $V(X) - \rho U(X) = X^r H_0(X)$ for some $H_0 \in \mathbb{Q}[X]$. Because $s_0, s_F \ge 1$, $\deg V = t - s_0 - 1 \le t - 2$ and $\deg U = t - s_F - 1 \le t - 2$; hence either $H_0 \equiv 0$ or $\deg H_0 \le t - r - 2$.

Write $P = M_P B_P$ and $Q = M_Q B_Q$, so $\deg M_P = r - \deg B_P$, $\deg M_Q = r - \deg B_Q$, and $M_P B_P + M_Q B_Q = 2 X^r$. Substituting $X^r = (M_P B_P + M_Q B_Q)/2$ into $(V - \rho U)/B$ gives
$$\frac{L'}{L} - \rho \frac{P'}{P} - \frac{H_0 M_Q}{2 B_P} \;=\; \frac{R'}{R} - \rho \frac{Q'}{Q} + \frac{H_0 M_P}{2 B_Q}.$$
By hypothesis (3), the left side has finite poles only in $Z(B_P)$ and the right side only in $Z(B_Q)$; since $\gcd(B_P, B_Q) = 1$, their common value $\Phi(X)$ is a polynomial. If $H_0 \not\equiv 0$, then
$$\deg(H_0 M_Q) - \deg B_P \le (t - r - 2) + (r - \deg B_Q) - \deg B_P = -2,$$
and similarly $\deg(H_0 M_P) - \deg B_Q \le -2$. Since $L'/L - \rho P'/P = O(X^{-1})$, we have $\Phi(X) \to 0$ as $X \to \infty$, so $\Phi \equiv 0$. Hence
$$\frac{L'}{L} - \rho \frac{P'}{P} = \frac{H_0 M_Q}{2 B_P} = O(X^{-2}) \qquad (X \to \infty).$$
Comparing the $X^{-1}$ coefficient at $\infty$ gives $m - \rho r = 0$, proving (1) and (2).

For (3), $P(0) = -Q(0) \neq 0$ implies $v_2(P(2^n)) = v_2(Q(2^n)) = v_2(P(0))$ for $n > v_2(P(0))$, so dividing by $\gcd(P(2^n), Q(2^n))$ yields odd $a_n, b_n$ with $v_2(a_n + b_n) = rn + v_2(c) - v_2(P(0)) = rn + v_2(\alpha_F)$. Similarly $L_n, R_n$ are odd and, for $n > \max(v_2(L(0)), v_2(\tilde C(0)))$, $v_2(H_n) = rn + v_2(\tilde C(0)) - v_2(L(0)) = rn + v_2(\alpha_G)$. Since $a_n$ is odd, $v_2(u_n) = v_2(H_n) - v_2(a_n + b_n) = v_2(\alpha_G / \alpha_F) = v_2(m) - v_2(r)$. $\square$

**Immediate corollaries.**
- Any power $G = F^k$ ($k$ odd, even with $e > 0$) has $m = kr$, hence $v_2(u_n) = v_2(k) = 0$ and fails $8 \mid u_n$ (generalizing [`rounds/127/Rigidity.md:45-51`](../../rounds/127/Rigidity.md) and `formal/DyadicShadow.lean:5-15` to all $e \ge 0$).
- Any antisymmetric pair ($Q(X) = -P(-X)$, $R(X) = -L(-X)$, such as [`rounds/127/check.py:42-45`](../../rounds/127/check.py) where $r = 3, m = 11, \alpha_G/\alpha_F = 11/3$) requires $m$ odd for $G(\infty) = 1$, hence $v_2(u_n) = -v_2(r) \le 0$ and always fails $8 \mid u_n$.
- Dropping sign-preservation (hypothesis (3)) breaks Theorem 1: for $P = (X+2)(X+3)$, $Q = (X-6)(X+1)$ ($P+Q = 2X^2$, $r = 2$), the mixed-sign function $G = (X+2)^7(X-6)/((X+3)^7(X+1))$ has $G'/G = 14 X^2/(PQ)$, so $\operatorname{ord}_0(V) = 2 \ge r$ (verified as negative control `NC1`).

## 3. Complete Exclusion of All Exceptional Cases at Support $t \le 5$

By Lemma 0 and Theorem 1, $r_0 = r$ always, so an exceptional case at threshold (1) must have $e \ge 1$ and $t = r + s + e \le 2r$. No tuple has $t \le 3$; the unique tuple at $t = 4$ is $(r, s, r_0, e, t) = (2, 1, 2, 1, 4)$, and the unique tuple at $t = 5$ is $(3, 1, 3, 1, 5)$. Both are completely excluded — in fact, without even assuming threshold (1) or $e \ge 1$.

**Lemma 1 (Universal impossibility of $G = F^k$ when $e = 1$).** If $G = F^k$ ($k \ge 1$ odd) satisfies threshold (1) with $r_0 = r$, then $e \neq 1$.

*Proof.* At threshold (1) with $r_0 = r, e = 1$, [`rounds/127/Rigidity.md:39`](../../rounds/127/Rigidity.md) gives $V(X) = \kappa X^{r-1}(X - \gamma)$ with $\gamma \in \mathbb{Q}^\times \subset \mathbb{R}$ (the unique root of a linear polynomial in $\mathbb{Q}[X]$) satisfying $L(\gamma) + R(\gamma) = 0$, i.e. $F(\gamma)^k = -1$. Since $F(\gamma) \in \mathbb{Q} \subset \mathbb{R}$ and $k$ is odd, this forces $F(\gamma) = -1$, so $P(\gamma) + Q(\gamma) = c \gamma^r = 0$, contradicting $\gamma \neq 0$. $\square$

**Theorem 2 (Complete exclusion of $r \in \{1, 2\}$, in particular $t \le 4$).** Under hypotheses (1)–(3) alone (without assuming threshold (1) or $e = 0$), every solution with $r \in \{1, 2\}$ satisfies $G = F^k$ ($k \ge 1$ odd) and $e = 0$. In particular, the minimal exceptional tuple $(r, s, r_0, e, t) = (2, 1, 2, 1, 4)$ has no solutions over $\mathbb{R}$ or $\mathbb{Q}$.

*Proof.* For $r = 1$, $t = 2$ and $\deg V = 0$ forces $V = \lambda U$, hence $G = F^k$ ($k$ odd) by [`rounds/127/Rigidity.md:41-43`](../../rounds/127/Rigidity.md), and $e = 0$. For $r = 2$, write $P = X^2 + uX + v$, $Q = X^2 - uX - v$ ($v \neq 0$). Since $\operatorname{disc}(P) = u^2 - 4v$ and $\operatorname{disc}(Q) = u^2 + 4v$ cannot both vanish, $t \in \{3, 4\}$. If $t = 3$, $\deg V \le 1$ and $X \mid V$ force $V = \lambda U$ and $G = F^k$ ($k$ odd) with $e = 0$.

Now let $t = 4$, so $B = PQ$, $\deg V \le 2$, and $X \mid V$. By Theorem 1, $V - \frac{m}{2} U = \eta X^2 = \frac{\eta}{2}(P + Q)$ for some $\eta \in \mathbb{Q}$. Unique partial-fraction separation in Theorem 1 yields
$$\frac{L'}{L} = \frac{m}{2} \frac{P'}{P} + \frac{\eta}{2P}, \qquad \frac{R'}{R} = \frac{m}{2} \frac{Q'}{Q} - \frac{\eta}{2Q}.$$
If $\eta = 0$, then $G = F^k$ ($k$ odd); since $U = -2X(uX + 2v)$ has at most one nonzero root $\gamma = -2v/u \in \mathbb{Q}^\times$, Lemma 1 gives $e = 0$.

Suppose $\eta \neq 0$. At the distinct roots $\alpha_1, \alpha_2$ of $P$ and $\beta_1, \beta_2$ of $Q$, the multiplicities $a_i = \operatorname{ord}_{\alpha_i}(L) \in \mathbb{Z}_{\ge 0}$ and $b_i = \operatorname{ord}_{\beta_i}(R) \in \mathbb{Z}_{\ge 0}$ satisfy
$$a_1 - a_2 = \frac{\eta}{\alpha_1 - \alpha_2} \neq 0, \qquad b_1 - b_2 = -\frac{\eta}{\beta_1 - \beta_2} \neq 0.$$
Hence $\alpha_1 - \alpha_2, \beta_1 - \beta_2 \in \mathbb{Q}^\times$, so $u^2 - 4v = p^2$ and $u^2 + 4v = q^2$ for positive $p, q \in \mathbb{Q}_{>0}$ with $p^2 + q^2 = 2u^2$ and $p \neq q$ (as $v \neq 0$). In particular $u \neq 0$. Replacing $X \mapsto -X$ if needed gives $u > 0$, and swapping $P \leftrightarrow Q$ (hence $G \mapsto 1/G$) if needed gives $v > 0$, so $0 < p < u < q$. Ordering $\alpha_1 = (-u+p)/2$, $\alpha_2 = (-u-p)/2$, $\beta_1 = (u+q)/2$, $\beta_2 = (u-q)/2$, we have $|\alpha_1||\alpha_2| = |\beta_1||\beta_2| = v$, $|\alpha_1|/|\alpha_2| = (1 - s_*)/(1 + s_*)$, and $|\beta_1|/|\beta_2| = (t_* + 1)/(t_* - 1)$, where $s_* = p/u \in (0, 1)$ and $t_* = q/u = \sqrt{2 - s_*^2} \in (1, \sqrt{2})$. Using $a_1 + a_2 = b_1 + b_2 = m$,
$$\log |G(0)| = \frac{a_1 - a_2}{2}\log\frac{1 - s_*}{1 + s_*} - \frac{b_1 - b_2}{2}\log\frac{t_* + 1}{t_* - 1} = \frac{\eta}{2u}\left(\frac{1}{t_*}\log\frac{t_*+1}{t_*-1} - \frac{1}{s_*}\log\frac{1+s_*}{1-s_*}\right).$$
Via $\frac{1}{2a}\log\frac{1+a}{1-a} = \int_0^1 \frac{d\xi}{1 - a^2 \xi^2}$ ($0 < a < 1$) and $t_*^2 = 2 - s_*^2$,
$$\log |G(0)| = -\frac{\eta}{u} \int_0^1 \frac{(1 - s_*^2)(1 - \xi^2)}{(1 - s_*^2 \xi^2)(2 - s_*^2 - \xi^2)}\, d\xi.$$
For $s_* \in (0, 1)$, the integrand is strictly positive on $[0, 1)$ (bounded below by $\frac{1}{2}(1 - s_*^2)(1 - \xi^2)$, so $|\log|G(0)|| \ge \frac{|\eta|}{3u}(1 - s_*^2) > 0$). Thus $|G(0)| \neq 1$, contradicting $G(0) = -1$. $\square$

**Theorem 3 (Complete exclusion of $t = 5$ over $\mathbb{Q}$).** Under hypotheses (1)–(3) over $\mathbb{Q}$ (even without assuming threshold (1)), no non-power $G \neq F^k$ exists with $r = 3, t = 5$, and no exceptional case ($e > 0$) exists at $t = 5$.

*Proof.* At $t = 5$, $r \le 2$ gives $t \le 4$, $r \ge 5$ gives $t \ge r + 1 \ge 6$, and $r = 4$ gives $5 = t \ge r_0 + s_0 + e + z = 4 + s_0 + e + z \ge 5 \implies e = 0$. Thus any exceptional case at $t = 5$ has $r = 3$, so $\deg(PQ) = 6$ and $t = 5$: swapping $P \leftrightarrow Q$ if needed, $P$ has a double root and $Q$ is squarefree. Since $P \in \mathbb{Q}[X]$ is a cubic with a double root, both roots lie in $\mathbb{Q}^\times$. Scaling $X$ places the double root at $1$, so $P(X) = (X - 1)^2(X - \beta)$ ($\beta \in \mathbb{Q} \setminus \{0, 1\}$) and $Q(X) = 2 X^3 - P(X) = X^3 + (2 + \beta) X^2 - (1 + 2\beta) X + \beta$. Here $B_P = (X - 1)(X - \beta)$, $M_P = X - 1$, $B_Q = Q$, $M_Q = 1$.

Since $\deg V = 5 - s_0 - 1 \le 3$ and $X^2 \mid V$, Theorem 1 gives $V - \frac{m}{3} U = \eta X^3$ ($\eta \in \mathbb{Q}$), and partial-fraction separation yields
$$\frac{L'}{L} = \frac{m}{3} \frac{P'}{P} + \frac{\eta}{2 B_P}, \qquad \frac{R'}{R} = \frac{m}{3} \frac{Q'}{Q} - \frac{\eta(X - 1)}{2 Q}.$$
If $\eta = 0$, then $G = F^k$ ($k$ odd) and Lemma 1 forces $e = 0$ (since $\deg U \le 3$ and $X^2 \mid U$). Suppose $\eta \neq 0$, and examine the factorization of $Q$ over $\mathbb{Q}$:

1. *$Q$ irreducible over $\mathbb{Q}$:* Galois invariance forces $\operatorname{ord}_z(R)$ constant on $Z(Q)$, hence $\operatorname{Res}_z((X-1)/Q)$ is constant on $Z(Q)$. Because $\deg(X-1) = 1 \le \deg Q - 2$, the sum of these residues is $0$, forcing $z - 1 = 0$ on $Z(Q)$, impossible.
2. *$Q = (X - \rho) Q_2(X)$ with $Q_2$ irreducible over $\mathbb{Q}$:* Since $Q(0) = \beta \neq 0$ and $Q(1) = 2 \neq 0$, $\rho \in \mathbb{Q} \setminus \{0, 1\}$. Solving $Q(\rho) = 0$ gives
   $$\beta = \frac{-\rho(\rho^2 + 2\rho - 1)}{(\rho - 1)^2}, \qquad Q_2(X) = X^2 + c_1 X + c_0, \qquad c_1 = \frac{-2(\rho^2 + \rho - 1)}{(\rho - 1)^2}, \quad c_0 = \frac{\rho^2 + 2\rho - 1}{(\rho - 1)^2}.$$
   At the two conjugate roots $r_2, r_3$ of $Q_2$, equal residues of $(X - 1)/Q$ give
   $$\frac{r_2 - 1}{(r_2 - \rho)(r_2 - r_3)} = \frac{r_3 - 1}{(r_3 - \rho)(r_3 - r_2)} \iff (r_2 - 1)(r_3 - \rho) + (r_3 - 1)(r_2 - \rho) = 0 \iff 2 c_0 + (1 + \rho) c_1 + 2\rho = 0.$$
   Direct algebraic expansion gives $2 c_0 + (1 + \rho) c_1 + 2\rho = \frac{-6\rho}{\rho - 1} \neq 0$, contradiction (verified in `C3`).
3. *$Q$ splits completely over $\mathbb{Q}$:* Then $\operatorname{disc}(Q_2) = c_1^2 - 4 c_0 = \frac{4(2\rho^3 + 3\rho^2 - 6\rho + 2)}{(\rho - 1)^4}$ is a nonzero rational square. Setting $X = 2\rho - 1 \in \mathbb{Q}$ and $y = (\rho - 1)^2 \sqrt{\operatorname{disc}(Q_2)} \in \mathbb{Q}^\times$ yields a rational point $(X, y)$ on the elliptic curve
   $$E: y^2 = X(X^2 + 6X - 3), \qquad \Delta_E = 6912 = 2^8 \cdot 3^3.$$
   We determine $E(\mathbb{Q})$ completely by elementary $2$-isogeny descent (Silverman, *Arithmetic of Elliptic Curves*, X.4.9, checked exhaustively in `C4`):
   - For $\phi: E \to E'$ ($E': Y^2 = X(X^2 - 12 X + 48)$), the homogeneous spaces $C_d: w^2 = d u^4 + 6 u^2 v^2 - \frac{3}{d} v^4$ ($d \mid -3$ squarefree) have global points at $d = 1$ ($O$) and $d = -3$ ($T = (0,0)$), while $d \in \{-1, 3\}$ have no primitive solution modulo $9$ (mod $3$ forces $3 \mid w$ and $3 \mid u$ for $d=-1$, or $3 \mid v$ for $d=3$, and mod $9$ then forces $3$ to divide the other variable). Hence $|\operatorname{Sel}^{(\phi)}(E/\mathbb{Q})| = 2$.
   - For $\hat\phi: E' \to E$, the homogeneous spaces $C'_d: w^2 = d u^4 - 12 u^2 v^2 + \frac{48}{d} v^4$ ($d \mid 48$ squarefree) satisfy $d u^4 - 12 u^2 v^2 + \frac{48}{d} v^4 = d(u^2 - \frac{6}{d} v^2)^2 + \frac{12}{d} v^4 < 0$ for all $d < 0$ (no $\mathbb{R}$-points); have global points at $d = 1$ ($O'$) and $d = 3$ ($T' = (0,0)$); and for $d \in \{2, 6\}$ have no primitive solution in $\mathbb{Q}_2$ (if $2 \nmid u$ then $v_2(\text{RHS}) = 1$; if $2 \mid u, 2 \nmid v$ then $v_2(\text{RHS}) = 3$; both odd). Hence $|\operatorname{Sel}^{(\hat\phi)}(E'/\mathbb{Q})| = 2$.
   - Therefore $4 \cdot 2^{\operatorname{rank} E(\mathbb{Q})} \le |\operatorname{Sel}^{(\phi)}(E/\mathbb{Q})| \cdot |\operatorname{Sel}^{(\hat\phi)}(E'/\mathbb{Q})| = 4$, giving $\operatorname{rank} E(\mathbb{Q}) = 0$.
   - Since $5 \nmid \Delta_E$, $E$ has good reduction at $p = 5$ with $\#E(\mathbb{F}_5) = 6$. By injectivity of reduction mod $5$ on $E(\mathbb{Q})_{\text{tors}}$, $|E(\mathbb{Q})| \le 6$, so the six explicit points $O, (0,0), (1, \pm 2), (-3, \pm 6)$ exhaust $E(\mathbb{Q})$.
   - These map to $\rho = (X+1)/2 \in \{1/2, 1, -1\}$, all degenerate: $\rho = 1/2$ gives $\operatorname{disc}(Q_2) = 0$; $\rho = 1$ is a pole of $\beta$; $\rho = -1$ gives $Q_2(-1) = 0$ (double root of $Q$ at $-1$, $t = 4$).

Hence no solution with $\eta \neq 0$ exists over $\mathbb{Q}$. $\square$

## 4. Exact Analysis at the First Realized Support $t = 6$ and AHE14 Verification

By Lemma 0 and Theorem 1, $t = r + s + e = 6 \le 2r$ with $r_0 = r, s \ge 1, e \ge 1$ admits exactly three parameter tuples: $(3, 2, 3, 1, 6)$, $(4, 1, 4, 1, 6)$, and $(3, 1, 3, 2, 6)$.

**Theorem 4a (Complete exclusion of $(3, 2, 3, 1, 6)$).** No solution exists over $\mathbb{R}$ or $\mathbb{Q}$.

*Proof.* Here $r = 3$, $s = 2$, $e = 1$, $t = 6 = 2r$ ($P, Q$ squarefree), and $s_F \ge 2$ forces $P = X^3 + uX + v$, $Q = X^3 - uX - v$ ($v \neq 0$). By Theorem 1, $\frac{L'}{L} = \frac{m}{3}\frac{P'}{P} + \frac{\eta}{2P}$ and $\frac{R'}{R} = \frac{m}{3}\frac{Q'}{Q} - \frac{\eta}{2Q}$. Lemma 1 rules out $\eta = 0$, so $\eta \neq 0$. Since
$$\operatorname{disc}(P) + \operatorname{disc}(Q) = (-4 u^3 - 27 v^2) + (4 u^3 - 27 v^2) = -54 v^2 < 0,$$
at least one of $P, Q$ (say $P$) has a non-real complex conjugate pair $\alpha, \bar\alpha$ and a real root $\alpha_1$. Because $L \in \mathbb{R}[X]$, $\operatorname{ord}_\alpha(L) = \operatorname{ord}_{\bar\alpha}(L)$, forcing $P'(\alpha) = P'(\bar\alpha)$. Since $P'(\alpha) - P'(\bar\alpha) = 3(\alpha - \bar\alpha)(\alpha + \bar\alpha) = 0$ and $\alpha \neq \bar\alpha$, we get $\alpha + \bar\alpha = 0$. The vanishing $X^2$-coefficient of $P$ gives $\alpha_1 = -(\alpha + \bar\alpha) = 0$, contradicting $P(0) = v \neq 0$. $\square$

**Theorem 4b (Exclusion of $(4, 1, 4, 1, 6)$ Type $(2,2)+(1,1,1,1)$).** At $(4, 1, 4, 1, 6)$, $\deg M_P + \deg M_Q = 2$ splits into three root-multiplicity types up to $P \leftrightarrow Q$: $(2,2)+(1,1,1,1)$, $(3,1)+(1,1,1,1)$, and $(2,1,1)+(2,1,1)$. Lemma 1 rules out $G = F^k$ in all three types, and Theorem 1 requires $32 \mid m$ for AHE14 admissibility. In Type $(2,2)+(1,1,1,1)$, $P = S^2$ ($S = X^2 + p_1 X + p_0$ squarefree, $p_0 \neq 0$) and $Q = 2 X^4 - S^2$ is squarefree: no solution exists over $\mathbb{Q}$.

*Proof.* By Theorem 1, $V - \frac{m}{4} U = \eta X^4$ ($\eta \neq 0$), so the shift on $R'/R$ is $-\frac{\eta S}{2 Q}$. Since $2 r^4 = S(r)^2$ has no nonzero solution in $\mathbb{Q}$, $Q$ has no rational roots. If $Q$ is irreducible over $\mathbb{Q}$, equal residues of $S/Q$ force $S = 0$ on $Z(Q)$, impossible. If $Q = Q_1 Q_2$ factors into irreducible quadratics over $\mathbb{Q}$, then over $\mathbb{Q}(\sqrt{2})$ we have $Q = (\sqrt{2} X^2 - S)(\sqrt{2} X^2 + S)$, and the two roots $r_1, r_3$ of $Q_1$ are $\operatorname{Gal}(\mathbb{Q}(\sqrt{2})/\mathbb{Q})$-conjugate roots of $(\sqrt{2}-1)X^2 - p_1 X - p_0$ and $(\sqrt{2}+1)X^2 + p_1 X + p_0$, with discriminants $D_\pm = (p_1^2 - 4 p_0) \pm 4 p_0 \sqrt{2}$. Using $Q'(r) = 8 r^3 - 2 S(r) S'(r)$ and $S(r_1) = \sqrt{2} r_1^2$, $S(r_3) = -\sqrt{2} r_3^2$, we compute $\operatorname{Res}_{r_1}(S/Q) = \pm 1/(2\sqrt{D_+})$ and $\operatorname{Res}_{r_3}(S/Q) = \mp 1/(2\sqrt{D_-})$. Equality in $\mathbb{Q}$ requires $D_+ = D_-$, contradicting $D_+ - D_- = 8 p_0 \sqrt{2} \neq 0$. $\square$

**Theorem 4c (Complete classification of $G = F^k$ at $(3, 1, 3, 2, 6)$ — first explicit exceptional family).** Among all power solutions $G = F^k$ at $(r, s, r_0, e, t) = (3, 1, 3, 2, 6)$ over $\mathbb{Q}$, up to scaling $X \mapsto \lambda X$ ($\lambda \in \mathbb{Q}^\times$) and swapping $P \leftrightarrow Q$, the **unique** family is
$$P(X) = 2 X^3 + 3 X^2 + 3, \qquad Q(X) = 2 X^3 - 3 X^2 - 3, \qquad L = P^k, \qquad R = Q^k \quad (k \text{ odd},\; 3 \mid k).$$
For $k = 3$, $P + Q = 4 X^3$ and
$$L + R = P^3 + Q^3 = 4 X^3 (X^2 + 3)^2 (4 X^2 + 3),$$
giving $r = r_0 = 3$, $s = s_0 = 1$, $t = 6$, $e = 2$, and exact threshold equality $t - r_0 - e = 6 - 3 - 2 = 1 = s$.

*Proof.* Write monic $P = X^3 + \Delta$, $Q = X^3 - \Delta$ with $\Delta = a X^2 + b X + c$ ($a, c \neq 0$, since $s_F = 1$ and $P(0) \neq 0$). Scaling $X$ sets $a = 1$. Then $U = B F'/F = -2 X^2 W(X)$ with $W(X) = X^2 + 2b X + 3c$. For $G = F^k$ ($k$ odd) to achieve $e = 2$, both roots $\gamma_1, \gamma_2$ of $W$ must satisfy $F(\gamma_i)^k = -1$. If $\gamma_1 = \gamma_2$ or $\gamma_1 \in \mathbb{R}$, then $F(\gamma_1) \in \mathbb{R}$ forces $F(\gamma_1) = -1 \implies \gamma_1 = 0$, impossible. Thus $\gamma_1, \gamma_2$ are complex conjugates ($b^2 < 3c$) and $F(\gamma_1) = \zeta$ is a primitive $2d$-th root of unity ($d \mid k$, $d \ge 3$ odd) lying in the quadratic field $\mathbb{Q}(\gamma_1)$. Hence $\varphi(d) = [\mathbb{Q}(\zeta) : \mathbb{Q}] \le 2$, which for odd $d \ge 3$ forces $d = 3$ uniquely (for every odd $d \ge 5$, $\varphi(d) \ge 4$). Thus $3 \mid k$ and $P(\gamma_1)^2 - P(\gamma_1) Q(\gamma_1) + Q(\gamma_1)^2 = \gamma_1^6 + 3\Delta(\gamma_1)^2 = 0$.

Exact reduction of $X^6 + 3\Delta(X)^2$ modulo $W(X) = X^2 + 2b X + 3c$ (`C7`) gives the remainder $r_1(b, c) X + r_0(b, c)$ with
$$r_0 = c(12 c - 27 c^2 - 9 b^2 + 108 b^2 c - 48 b^4), \qquad r_1 = b(12 c - 54 c^2 - 6 b^2 + 96 b^2 c - 32 b^4).$$
- If $b = 0$: $r_1 = 0$ identically and $r_0 = 3 c^2(4 - 9c) = 0 \implies c = 4/9$ uniquely. Rescaling $X \mapsto \frac{2}{3} X$ and clearing denominators yields $P = 2 X^3 + 3 X^2 + 3$, $Q = 2 X^3 - 3 X^2 - 3$. Here $\operatorname{disc}(P) \neq 0$, $\operatorname{disc}(Q) \neq 0$, $\gcd(P,Q) = 1$ ($t = 6$), and $P^3 + Q^3 = 4 X^3 (X^2 + 3)^2 (4 X^2 + 3)$. For any odd multiple $k$ of $3$, $y^k + 1$ has simple roots at $e^{\pm i\pi/3}$, so $(X^2 + 3)^2 \parallel (P^k + Q^k)$ and all other nonzero roots are simple, preserving $e = 2$.
- If $b \neq 0$: setting $B = b^2 > 0$, eliminating $c^2$ between $r_0/c = 0$ and $r_1/b = 0$ gives $c = B(16 B + 3)/(3(10 B + 1))$; substituting into $r_0/c = 0$ produces numerator $9 B (4B + 1)(16B + 3)(3B + 1) = 0$, whose nonzero roots $B \in \{-1/4, -3/16, -1/3\}$ are all strictly negative, impossible over $\mathbb{R}$. $\square$

**Theorem 4d (Actual AHE14 model, conductor, and dyadic obstruction on the $t = 6, e = 2$ family).** For $P = 2X^3 + 3X^2 + 3$, $Q = 2X^3 - 3X^2 - 3$, $L = P^3$, $R = Q^3$, specialize at $X = 2^n$ ($n \ge 1$) with $a_n = P(2^n)$, $b_n = Q(2^n)$, $L_n = a_n^3$, $R_n = b_n^3$, $H_n = L_n + R_n = 4 X^3 C_n$, $C_n = (X^2 + 3)^2(4 X^2 + 3)$. Then for every $n \ge 1$:
1. $a_n, b_n, C_n$ are positive and odd, $\gcd(a_n, b_n) = 1$, $a_n + b_n = 2^{3n+2}$, and $v_2(H_n) = 3n + 2 \ge 5 > 4$.
2. On the Frey curve $y^2 = x(x - L_n)(x - H_n)$ (sorted roots $0 < L_n < H_n$, as in [`rounds/123/Even.md:5`](../../rounds/123/Even.md)), the substitution $x = 4 X_w, y = 8 Y_w + 4 X_w$ gives the global integral minimal semistable Weierstrass equation
   $$Y_w^2 + X_w Y_w = X_w^3 - \frac{L_n + H_n + 1}{4} X_w^2 + \frac{L_n H_n}{16} X_w,$$
   with $a_2 \equiv 0 \pmod 2$ (split multiplicative) at $n = 1$ and $a_2 \equiv 1 \pmod 2$ (non-split multiplicative) for all $n \ge 2$, $a_4 \equiv 0 \pmod 2$, $\mathbb{F}_2$-rational singular point $(0, 0) \pmod 2$ (matching [`brox/3185b14c/research/arithmetic-hodge-extension/01-integral-weierstrass-lift-and-certified-size.md:11,35`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/01-integral-weierstrass-lift-and-certified-size.md#L11)), $c_4 = L_n^2 + L_n R_n + R_n^2$, $\Delta = (L_n R_n H_n)^2 / 2^8$, $\gcd(c_4, \Delta) = 1$, and $v_2(\Delta) = 6n - 4$.
3. The exact conductor is $N_n = \operatorname{rad}(L_n R_n H_n) = 2 M_n$ with $M_n = \operatorname{rad}(a_n b_n (X^2+3)(4 X^2+3))$ odd, satisfying the uniform non-asymptotic bound $N_n < 2 X H_n$ (so $\log(N_n/H_n) < \log X + \log 2$, realizing the $X^2$ polynomial conductor saving from $e = 2$ predicted by [`rounds/127/Rigidity.md:25`](../../rounds/127/Rigidity.md)).
4. **AHE14 dyadic obstruction:** With $d_L = \operatorname{rad}(a_n)$, $d_R = \operatorname{rad}(b_n)$, $d_H = 8 \operatorname{rad}(C_n)$ ($d_L d_R d_H = 4 N_n$, `07-frey-shadow-grid-and-certified-density.md:7-14`), the proposed shadow $u_0 = a_n C_n$ satisfies $u_0 \equiv 5 \pmod 8$ ($n = 1$) and $u_0 \equiv 1 \pmod 8$ ($n \ge 2$). It fails $8 \mid u$ for all $n \ge 1$ (agreeing with Theorem 1, $v_2(u_0) = 0$). The entire AHE14 admissible grid is $u = u_0 + q M_n$ with $q \equiv -u_0 M_n^{-1} \pmod 8$, so $\min |q| \in \{1, 3\}$ (exact $\min |q| = 1$ for $n = 1, \dots, 12$, `C9`), reproducing the translated-grid obstruction of [`rounds/123/Even.md:9-13`](../../rounds/123/Even.md) even at $e = 2$.

*Proof.* Since $a_n + b_n = 2^{3n+2}$ and $a_n$ is odd, $\gcd(a_n, b_n) = 1$. At $n = 1$, $a_1 = 31, b_1 = 1$; for $n \ge 2$, $4 \mid X$ gives $a_n \equiv 3 \pmod 8$, $L_n = a_n^3 \equiv 3 \pmod 8$, $H_n \equiv 0 \pmod{256}$, so $a_2 = -(L_n + H_n + 1)/4$ is an odd integer and $a_4 = L_n H_n / 16$ is even (at $n = 1$, $L_1 \equiv 7 \pmod 8$, so $a_2$ is even). Computing Tate invariants yields $c_4 = L_n^2 + L_n R_n + R_n^2$ and $\Delta = (L_n R_n H_n)^2/2^8$, coprime exactly as in [`brox/628bd329/research/independent/32-cubic-hodge-obstruction.md:37`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/628bd329fae52d59274ebb1dc54757d0c7f721d0/research/independent/32-cubic-hodge-obstruction.md#L37). For (3), $N_n \le 2 a_n b_n (X^2+3)(4 X^2 + 3) = \frac{4 X^6 - 9(X^2+1)^2}{2 X^3 (X^2+3)} H_n < 2 X H_n$ since $-9(X^2+1)^2 < 12 X^4$. For (4), $u_0 = a_n C_n$ meets all odd congruences $d_L \operatorname{rad}(C_n) \mid u_0$ and $d_R \operatorname{rad}(C_n) \mid (H_n - u_0)$ while $u_0$ is odd, leaving the translated AHE14 grid $u_0 + q M_n$ with $q \equiv -u_0 M_n^{-1} \pmod 8$. $\square$

**Theorem 4e (Degree lower bound for non-power $G \neq F^k$).** Whenever $P, Q$ are squarefree ($t = 2r$) and $z = 0$, any nonconstant solution with $G \neq F$ satisfies $m = \deg L \ge 2r + 1$ over $\mathbb{C}$. In particular, at $(3, 1, 3, 2, 6)$, degree $m = 6$ is impossible over $\mathbb{C}$ (despite $138$ transitive $S_6$ dessins with ramification $(3,3)$ over $-1$ and three zeros/poles, `C10`), and any AHE14-admissible non-power solution at $(3, 1, 3, 2, 6)$ must have $8 \mid m$ (Theorem 1), hence $m \ge 8$.

*Proof.* Since $P, Q$ are squarefree and $z = 0$, $P \mid L$ and $Q \mid R$: write monic $L = M_L P$, $R = M_R Q$, and $L + R = 2 X^r C$ with $\deg M_L = \deg M_R = \deg C = m - r > 0$. At every root $\alpha$ of $P$, $Q(\alpha) = 2\alpha^r \neq 0$ and $L(\alpha) = 0$ give $M_R(\alpha) \cdot 2\alpha^r = 2\alpha^r C(\alpha)$, so $P \mid (M_R - C)$. Because $M_R$ and $C$ are monic of degree $m - r$, $\deg(M_R - C) \le m - r - 1$. If $m \le 2r$, then $\deg(M_R - C) < r = \deg P$, forcing $M_R \equiv C$ identically, so $C \mid \gcd(R, L+R) = \gcd(L, R) = 1$, contradicting $\deg C = m - r > 0$. $\square$
