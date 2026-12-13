# Audit of IR72a and Fixed-Field / Constrained-Ramification Restrictions

- **Primary audited sources (read-only under `the notes`):**
  - `brox/a0264cb2/research/independent/74a-hodge-all-sharp.md` (IR72a)
  - `brox/a0264cb2/computations/CP-IR72/check_hodge_all_sharp.py`
  - `brox/a0264cb2/research/independent/74-marked-surface.md` (IR72)
  - `brox/a0264cb2/checkpoints/CP-IR72-marked-surface.md`
  - `brox/main/research/arithmetic-hodge-extension/01-integral-weierstrass-lift-and-certified-size.md` (AHE1-2)
  - `brox/main/MASTER_PLAN.md` (`L7-L24`, `L97`)
- **Companion executable checker:** `heavy/SharpField/SharpField.py` (pure Python stdlib, zero floats, `12227` exact checks, `9` mutated failing negative controls, exit `0`).

---

## 1. Definitions and Normalization Bridge

Fix an integer $d \ge 2$ and set (`74a-hodge-all-sharp.md:L7-L11`, `L48-L51`):
$$a_0 = d^d, \quad A_0 = (d+1)^d, \quad b_0 = A_0 - a_0, \quad c_0 = \frac{d}{d+1}, \quad \gamma = c_0^d = \frac{a_0}{A_0},$$
$$e = d b_0, \qquad h = d(d+1)^{d+1} = d(d+1) A_0, \qquad \kappa_d = \frac{d-1}{h}.$$
On $X = \mathbf{P}(2,3,1)$ with weighted coordinates $[C:D:T]$ (`74-marked-surface.md:L9-L17`), set $\Delta = C^3 - D^2$, $D_0 = \{\Delta = 0\}$, $P = [1:1:1]$, $V = [0:0:1]$, and
$$f_1 = C - T^2, \qquad f_2 = D - TC, \qquad f_3 = 2D - 3TC + T^3.$$
Let $\pi : Y \to X$ resolve the cyclic quotient singularities $[1:0:0], [0:1:0]$ crepantly, blow up $P$ twice along $D_0$ (producing $E_1, E_2$), and resolve $V$ to normal crossings; let $B = \pi^{-1}(D_0 \cup \{f_1 f_2 f_3 = 0\})_{\mathrm{red}}$ and $A = \pi^*\mathcal{O}_X(6)$.

For a number field $F$ of degree $d = [F:\mathbf{Q}]$, $C, D, T \in F$ with $\Delta \ne 0$, and fractional ideal $\mathfrak{a}$ with $C \in \mathfrak{a}^2, D \in \mathfrak{a}^3, T \in \mathfrak{a}$, put $n_v = v(\mathfrak{a})$ at each finite place $v$ (`74-marked-surface.md:L50-L59`):
$$d_v = v(\Delta) - 6 n_v - v(1728) \ge 0, \qquad b_v = v(D - TC) - 3 n_v \ge 0,$$
with the semistable nodal-lift condition
$$d_v > 0 \implies v(C) = 2 n_v, \quad v(D) = 3 n_v, \quad b_v \ge 1. \tag{2-IR72}$$
Define (`74-marked-surface.md:L69-L91`)
$$W = \frac{1}{d}\sum_{d_v > 0} \log Nv, \qquad R_\sigma = \max(|\sigma C|^{1/2}, |\sigma D|^{1/3}), \qquad H = \frac{1}{d}\!\left(\sum_\sigma \log R_\sigma - \log N\mathfrak{a}\right),$$
$$M = \frac{1}{d}\sum_\sigma \log^+\!\frac{|\sigma T|}{R_\sigma}, \qquad Q_i = \frac{1}{d}\!\left(\sum_v \min(d_v, i b_v)\log Nv + \sum_\sigma \min\!\left(\log^+\frac{R_\sigma^6}{|\sigma\Delta|},\, i\log^+\frac{R_\sigma^3}{|\sigma(D-TC)|}\right)\right),$$
and $\delta_F = d^{-1}\log|\operatorname{disc} F|$.

---

## 2. Line-by-Line Audit of IR72a (`74a-hodge-all-sharp.md`)

**Audit verdict:** No unsupported mathematical step or counterexample was found in `74a-hodge-all-sharp.md`. Every step of §§1–7 holds under its stated definitions and classical inputs. Three sharpening/audit findings are recorded below (exact minimal exponent $k_{\min}(d) = d^{d+1}$, exact Newton-polygon parameters $J_p, D_3, n_{\min}$ for $d=2,3$, and the exact tame discriminant-contact coupling in Section 3).

### 2.1 Belyi polynomial $t(z)$, derivative quotient $P(z)$, and sharp exponent in (6)

From `74a-hodge-all-sharp.md:L56-L79`:
$$u(z) = z^d(1 - c_0 z), \qquad v(z) = (1 - u(z))^d, \qquad t(z) = \frac{v^{a_0}(1 - v)^{b_0}}{\gamma^{a_0}(1-\gamma)^{b_0}}, \qquad P(z) = \frac{z^{d-1}}{z^d - 1}\frac{t(1-t)}{t'}.$$

1. **Degrees and parity (`L63-L69`):** $\deg u = d+1$, $\deg v = d(d+1)$, $\deg t = (a_0+b_0)d(d+1) = d(d+1)^{d+1} = h$. Since one of $d, d+1$ is even and the other odd, $b_0 = (d+1)^d - d^d$ is always odd, so the leading coefficient of $t$ is $-(a_0/b_0)^{b_0} \ne 0$. Hence $t(1-t)/t' \sim (-1/h) z t(z)$ and $P(z)/t(z) \to -1/h$ as $z \to \infty$, giving $\deg P = h$.
2. **Critical values and polynomiality (`L65`):** By the chain rule,
   $$t'(z) = \frac{-d^2(a_0+b_0)}{\gamma^{a_0}(1-\gamma)^{b_0}}\, v^{a_0-1}(1-v)^{b_0-1}(\gamma - v)(1-u)^{d-1} z^{d-1}(1-z).$$
   Every factor vanishing forces $t(z) \in \{0, 1\}$ (at $z=0$, $u=0, v=1, t=0$; at $z=1$, $u = 1/(d+1), 1-u = c_0, v = \gamma, t = 1$). Hence $t(1-t)/t' \in \mathbf{Q}[z]$ vanishes to exact order $1$ at every distinct root of $t(1-t)$ and nowhere else. For every $d$-th root of unity $\zeta^d = 1$, $u(\zeta) = 1 - c_0\zeta$, so $1 - u(\zeta) = c_0\zeta$ and $v(\zeta) = (c_0\zeta)^d = c_0^d = \gamma$, whence $t(\zeta) = 1$. Thus $(z^d - 1) \mid t(1-t)/t'$, proving $P(z) \in \mathbf{Q}[z]$ with $\operatorname{ord}_0(P) = d$, $\operatorname{ord}_\zeta(P) = 0$ ($\zeta^d = 1$), and $\operatorname{ord}_\alpha(P) = 1$ at every other root $\alpha$ of $t(1-t)$.
3. **Local expansion at $z = 0$ (`L72-L79`):** Since $d \ge 2$ implies $2d \ge d+2$, $1 - v(z) = d z^d(1 - c_0 z + O(z^d))$, so $v^{a_0} = 1 + O(z^d) = 1 + O(z^2)$ and $(1-v)^{b_0} = d^{b_0} z^e(1 - b_0 c_0 z + O(z^2))$, giving eq. (5):
   $$t(z) = t_0 z^e(1 - b_0 c_0 z + O(z^2)), \quad t_0 = \frac{d^{b_0}}{\gamma^{a_0}(1-\gamma)^{b_0}} > 0, \qquad P(z) = -\frac{z^d}{e}(1 + O(z)).$$
4. **Sharp minimal exponent in eq. (6) (`L87, L91`) and exact denominators:** The multiplicities of all roots of $t(z)(1-t(z))$ are: $e = d b_0$ at $z = 0$ (where $\operatorname{ord}_0(P(z^d-1)) = d$, ratio $b_0$); $d a_0 = d^{d+1}$ at each simple root of $1 - u(z) = 0$ (where $\operatorname{ord}(P(z^d-1)) = 1$, ratio $d^{d+1}$); $b_0$ at other roots of $1 - v = 0$; $4$ at $z = 1$; $2$ at $\zeta \ne 1$ ($\zeta^d = 1$) and other roots of $v = \gamma$; and $1$ elsewhere. Since $(1 + 1/d)^d < 3 \le d+1$ gives $b_0 = (d+1)^d - d^d < d^{d+1}$ and $d^{d+1} \ge 8 > 4$ for all $d \ge 2$, the **sharp minimal exponent** $k$ making $(P(z)(z^d-1))^k / (t(z)(1-t(z))) \in \mathbf{Q}[z]$ is $k_{\min}(d) = d^{d+1} < h$. Hence IR72a's choice $k = h$ (`L87`) is valid and conservative.
   - Exact computation in `SharpField.py` (Module 1) certifies for $d = 2$ ($h = 54, e = 10$): $k = 8$ divides exactly with $\operatorname{den}(R_8) = 2^{64} 3^{24} 5^{30}$ while $k = 7$ fails (`NC-1`), $\operatorname{den}(t) = 2^8 5^5$, $\operatorname{den}(P) = 2^{10} 3^3 5^5$, giving the exact minimal prime set $\Sigma_2 = \{2, 3, 5\}$, exact Newton-polygon minimal depths $J_2 = 4, J_5 = 2$, exact 3-adic clearing $D_3 = 4$, and $n_{\min} = 1$.
   - For $d = 3$ ($h = 768, e = 111$): $\operatorname{den}(t) = 3^{81} 37^{37}$, $\operatorname{den}(P) = 2^8 3^{83} 37^{37}$, exact minimal $J_2 = 4, J_{37} = 2$, $D_3 = 84$, and $n_{\min} = 82$ (since $\min_k v_3(((t-1)/(z^3-1))_k) = -81$).
   - **Audit note on `check_hodge_all_sharp.py:L134-L137`:** Its illustrative `J = 5` is detached from model coefficients, yet by our exact Newton-polygon calculation $J = 5 \ge \max(4, 2)$ actually satisfies the $p \in \Sigma \setminus \{3\}$ local conditions for both $d = 2$ and $d = 3$ (whereas $J = 3$ fails $v_2(P(\eta)) \ge 3$ at $d = 2$, verified in `NC-6`).

### 2.2 Progressions, Eisenstein irreducibility, exact degree, and discriminant (`L83-L114`)

Given $J$, $L$ divisible by $2d$ and all $\varphi(p^J)$ for $p \in \Sigma \setminus \{3\}$, and a prime $q \notin \Sigma$ with $q \nmid L$:
- CRT yields $s > 1$ with $s \equiv 1 + q \pmod{q^2}$ and $s \equiv 1 \pmod{p^J}$ for every $p \in \Sigma$ (hence $\gcd(s, \Sigma) = 1$, $q \nmid s$, $3 \nmid s$).
- For $n \in L q(q-1)\mathbf{Z}_{>0}$ and $m \in \mathbf{Z}_{>0}$ with $L \mid m, m \equiv 1 \pmod q$ (feasible since $\gcd(L, q) = 1$; note $2d \mid m$): $3^n \equiv 1 \pmod{q^2}$ and $s^m \equiv 1 + mq \equiv 1 + q \pmod{q^2}$, so $N = s^m - 3^n \equiv q \pmod{q^2}$, i.e., $v_q(N) = 1$. For $p \in \Sigma \setminus \{3\}$, $s^m \equiv 1 \equiv 3^n \pmod{p^J}$, so $v_p(N) \ge J$. At $p = 3$, $N \equiv 1 \pmod 3$, so $3 \nmid N$.
- Even when $N < 0$ (as required in §6, `L181`), $X^d - N \in \mathbf{Z}[X]$ is Eisenstein at $q$, hence irreducible over $\mathbf{Q}$. Thus $\alpha = s^{m/d}\eta \in \mathcal{O}_F$ generates $F = \mathbf{Q}(\eta)$ of exact degree $[F:\mathbf{Q}] = d$, with solvable normal closure $\mathbf{Q}(\zeta_d, N^{1/d})$, and
  $$|\operatorname{disc} F| \le |\operatorname{disc}(\mathbf{Z}[\alpha])| = d^d |N|^{d-1} \implies \delta_F \le \log d + \left(1 - \frac{1}{d}\right)\log|N|. \tag{8-IR72a}$$
- Since $s > 1$ and $3 \nmid s$, $(A_n \log 3)/(A_m \log s) \notin \mathbf{Q}$ for progression steps $A_n = L q(q-1), A_m = L q$, so Kronecker's theorem makes $3^n/s^m$ dense in $\mathbf{R}_{>0}$ even with arbitrarily large $m, n$ (`L114`).

### 2.3 Semistable minimal models, AHE1 integral splitting, and height normalization (`L118-L236`)

On $E : y^2 = x(x+1-t)(x-t)$ with $t = t(\eta)$, $m_0 = \lambda P(\eta)$ (`L121-L136`), exact polynomial identities over $\mathbf{Q}[t, m_0]$ verified in `SharpField.py` (Module 2) give:
$$C^3 - D^2 = 1728 \Delta_{\mathrm{raw}} = 1728 \cdot 16 t^2(1-t)^2, \qquad D - TC = -96(1-2t)t(1-t) - 192 m_0(1-t+t^2),$$
$$C - T^2 = 48 t(1-t) + 96(1-2t) m_0 - 144 m_0^2.$$
All four finite-place regimes satisfy (2-IR72) and AHE1 (`01-integral-weierstrass-lift-and-certified-size.md:L21-L35`):
- **$v \notin \Sigma$, $v \nmid s$ (`L138`):** $\eta \in \mathcal{O}_{F,v}$ and $\eta^d - 1 = -3^n/s^m \in \mathcal{O}_{F,v}^\times$. Whenever $v(t(1-t)) > 0$, eq. (6) forces $v(P(\eta)) \ge 1$, hence $v(m_0) \ge 1$, $v(C) = 0$, $v(D-TC) \ge 1$, $n_v = 0$.
- **$v \mid p \in \Sigma \setminus \{2, 3\}$ (`L138`):** $v(\eta) \ge (J/d) v(p)$ forces $v(t) \ge v(p), v(m_0) \ge v(p)$, $v(C) = 0$, $n_v = 0$.
- **$v \mid 3$ (`L140`):** $v(\eta) = 0$, $v(\eta^d - 1) = n v(3)$. For $n \ge n_{\min}$ (forced automatically as $\lambda \to \infty$ since $3^n > s^m$ and $m > (\log\lambda)^2$), $v(t - 1) \ge v(3)$, $v(C) = 0$; imposing $3^{D_3} \mid \lambda$ gives $v(m_0) \ge v(3)$ and $b_v \ge 2 v(3) \ge 2$.
- **$v \mid 2$ (`L142-L148`):** $v_2(t) \ge 6, v_2(m_0) \ge 3$; under $x = 4X, y = 8Y + 4X$ the curve transforms to $Y^2 + XY = X^3 - (t/2)X^2 - (t(1-t)/16)X$ with $c_4' = C/16 \equiv 1$, $c_6' = D/64 \equiv -1$, $\Delta' = \Delta_{\mathrm{raw}}/4096$, $T' = T/4$, $m_0' = m_0/4 \equiv 0$, $n_v = 2 v(2) = v(4)$.
- **$v \mid s$ (`L150`):** Since $2d \mid m$, $u_s = s^{-hm/(2d)} \in \mathbf{Q}^\times$, $v(\eta) = -(m/d)v(s)$, $v(t) = 2 v(u_s)$, $v(1/u_s^2) > 0$, $n_v = 2 v(u_s) = -(hm/d)v(s)$. Imposing $\lambda \equiv h \pmod s$ (CRT-compatible with $3^{D_3} \mid \lambda$ since $\gcd(3, s) = 1$) gives $(D - TC)/t^3 = -192(1 + m_0/t) + O_v(t^{-1}) \equiv -192(1 - \lambda/h) \equiv 0 \pmod{\mathfrak{m}_v}$, so $b_v \ge 1$.
- **Coefficient ideal and height normalization (`L154-L159`, `74-marked-surface.md:L137-L147`):** $\mathfrak{a} = (4 s^{-hm/d})$ has $-\frac{1}{d}\log N\mathfrak{a} = \frac{hm}{d}\log s - \log 4$. At every finite place $v$, under (2-IR72), $d_v > 0 \implies e_v = 0$ and $d_v = 0 \implies 6 e_v \le v(\Delta) - 6 n_v = v(1728)$, so $0 \le e_v \le v(1728)/6$, giving $h_A(y) = 6(H + M) - \frac{6}{d}\sum_v e_v \log Nv = 6(H + M) + O(1)$ with explicit error in $[-\log 1728, 0]$.
- **Contact lower bound (`L163-L174`):** At every $v \mid N$, $k_v = v(N) = d v(\eta) \in d\mathbf{Z}_{>0}$, so $k_v - 1 \ge (1 - 1/d) k_v$ unconditionally (no squarefree assumption). Away from $\Sigma$, $v(t) \ge b_0 k_v \ge k_v$ and $v(m_0) \ge k_v$, so $\min(d_v, b_v) - 1 \ge k_v - 1$; at $p \in \Sigma \setminus \{3\}$ the loss is $O_d(v(p))$, summing to $O_d(1)$. All places $v \nmid N$ contribute $\ge 0$ (as $d_v = 0 \implies \min(0, b_v) = 0$ and $d_v > 0 \implies \min(d_v, b_v) \ge 1$). Thus $Q_1 - W \ge (1 - 1/d)\log|N| - O_d(1)$ (`L170`).
- **Archimedean sizes (`L178-L236`):** Taking $\rho = 3^n/s^m - 1 = \frac{d}{\lambda\log\lambda}(1 + O(1/\log\lambda)) > 0$ with $m > (\log\lambda)^2$, every embedding $\sigma: F \hookrightarrow \mathbf{C}$ satisfies $z^d = -\rho$, $t = -t_0 \rho^{b_0}(1 + O_d(\rho^{1/d}))$ (odd $b_0$), and $m_0 = \frac{\lambda\rho}{e}(1 + O_d(\rho^{1/d}))$. The Hodge decomposition $v = \alpha w - (\pi/A)\overline{w}$ with $\alpha = -b_2/12 - (\pi^2/(3\Omega_1^2))E_2^*(\tau)$ holds identically for complex $\Omega_1 \in \mathbf{C}^\times$ (since $\frac{\pi\overline{\Omega_1}}{A\Omega_1} = \frac{\pi}{\Omega_1^2 Y}$), giving $S_\sigma = \frac{A}{12\pi}|T - 12\theta| = |\pi Y m_0 - 1| + O_d(Y|t|) = \frac{\log\log\lambda + O_d(1)}{\log\lambda} \to 0$ uniformly over all $\sigma$. Moreover, $R_\sigma = 4 + O_d(\rho^{b_0})$ cancels $-\log 4$ in $-\frac{1}{d}\log N\mathfrak{a}$ to give $H = \frac{hm}{d}\log s + o(1)$, while $|\sigma T| = 4 - 12 m_0 + O_d(\rho^{b_0}) < R_\sigma$ for large $\lambda$ gives $M = 0$ eventually! Finally $\log|N| = m\log s + \log\rho = m\log s - o(m)$ (using $m > (\log\lambda)^2$), proving eq. (1) and forcing $c \ge 1$ in eq. (2) (with $c < 0$ reduced to $c = 0$ via Minkowski's $\delta_F > 0$).

### 2.4 Point fields, Zariski escape, and pairwise distinct fields (`L238-L266`)

1. $j(z) = J_0 z^{-2e}(1 + 2 b_0 c_0 z + O_d(z^2))$ ($J_0 = 256 t_0^{-2} > 0$, $e \ge 10 > 2$). Since $z_k^{-2e} = \rho^{-2b_0}$ is shared across all $d$ conjugates $z_k$ of $\eta$ while $|z_k - z_\ell| \ge 2\sin(\pi/d)\rho^{1/d}$, the nonzero linear term $2 b_0 c_0 z$ separates all $d$ conjugates for small $\rho > 0$, proving $F = \mathbf{Q}(j) = \mathbf{Q}(x)$.
2. Any nonzero weighted homogeneous $f(C,D,T) = \sum_k g_k(C,D) T^k \in \overline{\mathbf{Q}}[C,D,T]$ cannot vanish identically on $(C(z), D(z), 12\lambda P(z) - b_2(z))$ for infinitely many $\lambda$, else $g_k(C(z), D(z)) \equiv 0$, impossible since $C(z)^3/D(z)^2 = j(z)/(j(z)-1728)$ is nonconstant. Countable enumeration of $\overline{\mathbf{Q}}[C,D,T]$ plus infinitely many distinct pairs $(m,n)$ in the Kronecker interval $I_\lambda$ (unique because $\gcd(3, s) = 1$) avoids every fixed proper algebraic subset over $\overline{\mathbf{Q}}$ (and hence over $\mathbf{C}$).
3. For fixed $s$ and fixed $F$, over $K = F(\zeta_d)$ with $S_K = \{\infty\} \cup \{w \mid 3sd\}$, $\prod_{j=0}^{d-1}(1 - \zeta_d^j \eta) = 3^n/s^m$ makes $u_1 = (1-\zeta_d\eta)/(1-\zeta_d)$ and $u_2 = -\zeta_d(1-\eta)/(1-\zeta_d)$ $S_K$-units solving $u_1 + u_2 = 1$, which is finite by Siegel-Mahler-Lang (`L259-L265`).

---

## 3. New Fixed-Field and Constrained-Ramification Restriction Theorems

We now test what happens to IR72a when the number field $F$ of degree $d$ is **fixed** (so $\delta_F = O_F(1)$) or when **ramification is constrained**, establishing four coupled structural results.

### Theorem FF-1 (Unrestricted-$s$ Fixed-Field / Fixed-Ramification Finiteness of IR72a, with Sharp $d=2$ Boundary)

*Fix $d \ge 2$ and a finite set $S_{\mathrm{ram}}$ of rational primes (in particular, fix any number field $F$ of degree $d$ and take $S_{\mathrm{ram}} = \{p : p \mid \operatorname{disc} F\}$). Allow the base $s > 1$ ($\gcd(s, 3) = 1$) to vary **unrestrictedly over all integers**, along with all integers $m, n \ge 1$ with $2d \mid m$ (and only $d \mid m$ when $d \ge 3$) such that $F = \mathbf{Q}(\eta)$ ($\eta^d = 1 - 3^n/s^m$) is unramified outside $S_{\mathrm{ram}}$. Then:*
1. *(Elementary Radical-Ramification Lemma)* Write $N = s^m - 3^n = N_0 y^d$ with $y \in \mathbf{Z}_{>0}$ and $N_0 \in \mathbf{Z} \setminus \{0\}$ $d$-th-power-free ($0 \le v_p(N_0) \le d-1$ for all $p$). Then every rational prime $p \mid N_0$ ramifies in $F$ with ramification index $e(\mathfrak{p}/p) \ge d/\gcd(d, v_p(N_0)) \ge 2$, hence $p \mid \operatorname{disc} F$ and $p \in S_{\mathrm{ram}}$. In particular $N_0$ lies in the explicit finite set $\mathcal{N}(d, S_{\mathrm{ram}}) = \{\pm \prod_{p \in S_{\mathrm{ram}}} p^{r_p} : 0 \le r_p \le d-1\}$ of size at most $2 d^{|S_{\mathrm{ram}}|}$.
2. *(Finiteness even for varying $s$)* There are **only finitely many** tuples $(s, m, n, \eta)$ satisfying these conditions.
3. *(Sharpness of the $2d = 4 \mid m$ condition at $d = 2$)* If $d = 2$ and $4 \mid m$ is relaxed to $2 \mid m$ ($m = 2$, $s$ varying), then over fixed real quadratic fields in which $3$ splits (explicitly $F = \mathbf{Q}(\sqrt{13})$ via $(4+\sqrt{13})^k = x_k + y_k\sqrt{13}$, $x_k^2 - 13 y_k^2 = 3^k$, $\gcd(x_k, 3) = 1$), there are **infinitely many** coprime solutions $(s = x_k, m = 2, n = k)$; however $3^k/x_k^2 < 3^{-k} \to 0$ exponentially (for $k \ge 2$), so $\eta_k^2 = 1 - 3^k/x_k^2 \to +1$ and IR72a's $\rho \to 0^+$ small-size regime collapses.

*Proof (`local conditional deduction`, using Dedekind's discriminant theorem, Mahler 1933, and Siegel-Mahler 1929/1934):*
1. Since $d \mid m$, $\alpha_0 := s^{m/d}\eta / y \in F$ satisfies $\alpha_0^d = N_0$, so $\alpha_0 \in \mathcal{O}_F$ (this requires no irreducibility hypothesis on $X^d - N_0$). For any prime $p \mid N_0$, put $r = v_p(N_0) \in \{1, \dots, d-1\}$ and pick any prime ideal $\mathfrak{p} \mid p$ of $\mathcal{O}_F$. Then $r \cdot e(\mathfrak{p}/p) = v_{\mathfrak{p}}(N_0) = d \cdot v_{\mathfrak{p}}(\alpha_0)$, so $(d/\gcd(d, r)) \mid e(\mathfrak{p}/p)$. Since $1 \le r \le d-1$, $d/\gcd(d, r) \ge 2$, hence $e(\mathfrak{p}/p) \ge 2$ and $p \mid \operatorname{disc} F$ by Dedekind's discriminant theorem.
2. Put $x = s^{m/d} \in \mathbf{Z}_{>1}$. Since $\gcd(s, 3) = 1$ and $x^d - N_0 y^d = 3^n$, $\gcd(x, y) = 1$. For $d \ge 3$, $X^d - N_0 Y^d$ has $d \ge 3$ distinct roots in $\overline{\mathbf{Q}}$, so for each of the finitely many $N_0 \in \mathcal{N}(d, S_{\mathrm{ram}})$, the Thue-Mahler equation $x^d - N_0 y^d = 3^n$ ($\gcd(x, y) = 1$) has only finitely many solutions $(x, y, n)$ by Mahler's theorem (1933). For $d = 2$ with $4 \mid m$, put $X = s^{m/4} \in \mathbf{Z}_{>1}$, giving $X^4 - N_0 y^2 = 3^n$ ($\gcd(X, 3) = 1$). Writing $n = 4q + r$ ($r \in \{0, 1, 2, 3\}$) and $(u, v) = (X/3^q, y/3^{2q})$ produces a $\{3\}$-integral point on the smooth genus-$1$ curve $N_0 v^2 = u^4 - 3^r$ ($\operatorname{disc}(u^4 - 3^r) = -256 \cdot 3^{3r} \ne 0$), which has only finitely many solutions by Siegel-Mahler (1929/1934). Each $x > 1$ admits only finitely many representations $x = s^{m/d}$ with $s > 1$ ($m \le d \log_2 x$).
3. For $F = \mathbf{Q}(\sqrt{13})$, $(4+\sqrt{13})(4-\sqrt{13}) = 3$, so $x_k + y_k\sqrt{13} = (4+\sqrt{13})^k$ solves $x_k^2 - 13 y_k^2 = 3^k$ with $x_k \equiv 4^k \equiv 1 \pmod 3$, hence $\gcd(x_k, 3) = \gcd(x_k, y_k) = 1$, and $x_k > \frac{1}{2}(4+\sqrt{13})^k > 3^k$ for $k \ge 2$ gives $3^k/x_k^2 < 3^{-k}$. $\square$

### Theorem FF-2 (Exact Tame Discriminant-Contact Coupling and Constrained-Ramification Threshold $\alpha = 1$)

*For every IR72a tuple $(d, s, m, n, \lambda)$ with $N = s^m - 3^n$ and $F = \mathbf{Q}(N^{1/d})$ ($[F:\mathbf{Q}] = d \ge 2$):*
1. *(Exact tame discriminant and surplus identities)* Putting $g_p = \gcd(d, v_p(N))$,
   $$\delta_F = \sum_{\substack{p \mid N \\ p \nmid d}}\!\left(1 - \frac{g_p}{d}\right)\log p + O_d(1),$$
   $$Q_1 - W \ge \delta_F + \log\frac{|N|}{\operatorname{rad}(N)} - O_d(1), \qquad \log\frac{|N|}{\operatorname{rad}(N)} \ge \left(1 - \frac{1}{d}\right)\log|N| - \delta_F - O_d(1).$$
2. *(Exact threshold at $\alpha = 1$)* Suppose an infinite Zariski-dense IR72a subsequence (fixed $s$, $H \to \infty$) obeys a constrained-ramification upper bound $\delta_F \le \alpha \kappa_d H + o(H)$ for some fixed $\alpha \in [0, 1)$. Then unconditionally:
   - the coefficient $c$ in (2) (`74a-hodge-all-sharp.md:L30-L31`) is forced to satisfy $c \ge 1/\alpha > 1$ (and $c = +\infty$ when $\alpha = 0$), contradicting [V] Theorem A;
   - the non-squarefree excess obeys $\log(|N|/\operatorname{rad}(N)) \ge (1 - \alpha)(1 - 1/d)\log|N| - o(\log|N|)$, yielding infinitely many coprime triples $s^m + |N| = 3^n$ of ABC quality
     $$q_{\mathrm{abc}}(s^m, |N|, 3^n) = \frac{\log(3^n)}{\log\operatorname{rad}(3 s |N|)} \ge \frac{1}{1 - (1 - \alpha)(1 - 1/d)} - o(1) > 1.$$
   Thus $\alpha = 1$ ($\delta_F \sim \kappa_d H$ and $\log(|N|/\operatorname{rad}(N)) = o(\log|N|)$) is the **exact asymptotic threshold** separating compatibility with $c = 1$ (and ABC / [V] Theorem A) from contradiction with both.

*Proof (`local conditional deduction`, using Dedekind's tame different formula):*
For every prime $p \mid N$ with $p \nmid d$, let $a = v_p(N) \ge 1$, $g = \gcd(d, a)$, $e = d/g$. In $F = \mathbf{Q}(N^{1/d})$, every prime ideal $\mathfrak{p} \mid p$ has tame ramification index $e(\mathfrak{p}/p) = e$ (since $p \nmid d \implies p \nmid e$), so $v_{\mathfrak{p}}(\mathfrak{D}_{F/\mathbf{Q}}) = e - 1$, $\sum_{\mathfrak{p} \mid p} f_{\mathfrak{p}} = d/e = g$, and $v_p(\operatorname{disc} F) = (e - 1)g = d - g$. Dividing by $d$ gives the $\delta_F$ formula (primes $p \mid d$ contribute $O_d(1)$ since $v_p(\operatorname{disc}(X^d - N_0)) \le d v_p(d) + (d-1)^2$). At each $\mathfrak{p} \mid p$, $k_{\mathfrak{p}} = e a$, so the $p$-contribution to $\frac{1}{d}\sum_{\mathfrak{p} \mid N}(k_{\mathfrak{p}} - 1)\log N\mathfrak{p}$ is $\frac{1}{d}(ea - 1)g\log p = (a - g/d)\log p$. Now apply the two exact prime-by-prime identities (verified for all $2 \le d \le 30, 1 \le a \le 60$ in `SharpField.py`, Module 3):
$$\left(a - \frac{g}{d}\right) - \left(1 - \frac{g}{d}\right) = a - 1, \qquad (a - 1) - \left(\left(1 - \frac{1}{d}\right)a - \left(1 - \frac{g}{d}\right)\right) = \frac{a - g}{d} \ge 0$$
(with equality in the second iff $a \mid d$, since $g = \gcd(d, a) \le a$). Summing over all $p \mid N$ (noting $p \in \Sigma \cup \{p \mid d\}$ changes each side by $O_d(1)$) yields both inequalities in (1). Under $\delta_F \le \alpha \kappa_d H + o(H) = \alpha(1 - 1/d)\log|N| + o(\log|N|)$, combining $Q_1 - W \ge (\kappa_d - o(1))H$ with (2) gives $\kappa_d \le c \alpha \kappa_d + \epsilon$, forcing $c \ge 1/\alpha$; meanwhile the second inequality gives $\log\operatorname{rad}(N) \le (1 - (1-\alpha)(1-1/d))\log|N| + o(\log|N|)$, while $\log(3^n) = \log|N| + o(\log|N|)$ and $\log\operatorname{rad}(3s) = O(1)$, yielding the stated ABC quality bound. $\square$

### Theorem FF-3 (Unconditional Fixed-Field Exceptional-Curve Witness on $(Y, B)$ Over Every Real Quadratic Field)

*Drop Zariski density (fix $\lambda = h = 54$, confining to the single rational curve $\Gamma_{54} \subset Y \setminus B$ for $d = 2$) and drop $S_\sigma \to 0$. Fix **any** squarefree integer $D > 1$ and the fixed real quadratic field $F = \mathbf{Q}(\sqrt{D})$ ($\delta_F = O_F(1)$). Let $(x_k, y_k)$ run through the periodic congruence subsequence of Pell solutions $x_k^2 - D y_k^2 = 1$ with $x_k \equiv 1 \pmod{30}$ and $60 \mid y_k$, and set $z_k = y_k\sqrt{D}/x_k \in F$. Then:*
1. *(Fixed-field semistable AHE1 sequence)* For all $k$ in this subsequence (excluding at most finitely many boundary intersections), $y_k = \phi(z_k) \in (Y \setminus B)(F)$ satisfies **every** local minimal semistable and AHE1 nodal condition (2-IR72) at **every** finite place of $F$ with $\mathfrak{a} = (4 x_k^{-54})$, has $F = \mathbf{Q}(j) = \mathbf{Q}(y_k)$ (since $1 - t(\sigma_1 z_k) \asymp x_k^{-8}$ while $1 - t(\sigma_2 z_k) \asymp x_k^{-4}$, giving $|j(\sigma_1 z_k)|/|j(\sigma_2 z_k)| \asymp x_k^8 \to \infty$), has $H(y_k) = 54 \log x_k + O_F(1) \to \infty$, $M(y_k) = O_F(1)$, and
   $$Q_1 - W \ge \log|y_k| - O_F(1) = \frac{1}{54} H(y_k) - O_F(1) = \kappa_2^{\mathrm{IR72a}} H(y_k) - O_F(1), \qquad \delta_F = O_F(1).$$
   Consequently, by Theorem 2 eq. (4) of `74-marked-surface.md:L105-L106`,
   $$h_{K_Y + B}(y_k) - N^{(1)}(B, y_k; F) \ge \frac{1}{324} h_A(y_k) - O_F(1)$$
   with $\delta_F = O_F(1)$ constant!
2. *(Exact geometric mechanism forcing $\Gamma_{54}$ into the Vojta exceptional set)* The morphism $\phi : \mathbf{P}^1_z \to \Gamma_{54} \subset Y$ misses all three special points $V, [1:0:0], [0:1:0]$ ($\gcd(C, T) = \gcd(D, T) = \gcd(C, D) = 1$) and maps $z = \infty$ to $P = [1:1:1]$; its exact intersection degrees are
   $$\deg \phi^*(\mathcal{E}_1) = 55, \quad \deg \phi^*(\mathcal{E}_2) = 110, \quad \deg \phi^*(K_Y + B) = 8 \cdot 54 - 55 - 110 = 267, \quad |S_\phi| = |\phi^{-1}(B)| = 268.$$
   Because $z_k^2 - 1 = -x_k^{-2}$ avoids both boundary preimages $z = \pm 1 \in S_\phi$ at every finite place, $N^{(1)}(B, \phi(z_k); F) \le (268 - 2) h(z_k) + O_F(1) = 266 h(z_k) + O_F(1)$, producing the exact gap $267 - 266 = +1$ per unit of $h(z_k) = H/54$. Unconditionally, $\Gamma_{54}$ must belong to the Vojta exceptional set $Z_\epsilon$ of $(Y, B)$ over $F = \mathbf{Q}(\sqrt{D})$ for every $0 < \epsilon < 1/324$.
3. *(Physical Hodge size contrast)* At the two real embeddings $z_k \to \pm 1$, $P(1) = -1/8, P(-1) = -1/4$ give $T(1) = -77, T(-1) = -158 \ne +4 = \lim 12\theta$, while $Y_\sigma \asymp \log x_k$, forcing $S_\sigma \asymp H \to \infty$ (unlike IR72a's $\max_\sigma S_\sigma \to 0$).

*Proof (`local conditional deduction` + exact PID certification in `SharpField.py`, Module 4):*
Since $\Sigma_2 = \{2, 3, 5\}$ with exact Newton-polygon depths $v_2(z) \ge 2, v_3(z) \ge 1, v_5(z) \ge 1$ (Section 2.1), $60 \mid y_k$ and $\gcd(x_k, 30) = 1$ enforce all local conditions at $p \in \Sigma_2$ simultaneously (at $p = 3$, $z_k \equiv 0$, avoiding the $z^2 \equiv 1$ regime entirely!). At $v \mid x_k$ ($v \notin \Sigma_2$), $u_s = x_k^{-27} \in \mathbf{Q}^\times$ and $\lambda = 54 = h$ satisfies $m_0/t = 54 P(z_k)/t(z_k) \equiv -1 \pmod{\mathfrak{m}_v}$. At all other finite places $v$, $z_k \in \mathcal{O}_{F,v}$ and $z_k^2 - 1 = -x_k^{-2} \in \mathcal{O}_{F,v}^\times$, so $R_8(z_k)$ enforces $v(t(1-t)) > 0 \implies v(m_0) \ge 1$. At every $v \mid y_k$ outside $\Sigma_2$, $v(t) \ge 10 v(y_k)$ and $v(m_0) \ge 2 v(y_k)$, giving $\min(d_v, b_v) - 1 \ge 2 v(y_k) - 1 \ge v(y_k)$, which sums to $\frac{1}{2}\sum_{v \mid y_k} v(y_k)\log Nv - O_F(1) = \log|y_k| - O_F(1)$. All geometric degrees ($267, 268, 55, 110$, coprimality) and full Euclidean PID certification (global minimality, semistability, and complete prime-ideal coverage of $\Delta_{\min}$ by $(D-TC)_{\min}$ in $108$ Euclidean gcd steps) are verified in `SharpField.py` for both $F = \mathbf{Q}(\sqrt{2})$ ($x_6 = 19601, y_6 = 13860$) and $F = \mathbf{Q}(\sqrt{3})$ ($x_6 = 1351, y_6 = 780$). $\square$

### Theorem FF-4 (Unconditional $F = \mathbf{Q}$ 2-Torsion Pell Family on $\{f_3 = 0\}$)

*Already over $F = \mathbf{Q}$ ($\delta_{\mathbf{Q}} = 0$), let $(T_1, r)$ run through $T_1 + 8 r\sqrt{3} = -(97 + 56\sqrt{3})^m$ ($m \ge 1$), so $T_1^2 - 192 r^2 = 1$ and $T_1 \equiv -1 \pmod{12}$. Set $m_0 = (1 + T_1)/12 \in 2\mathbf{Z}$ and $a_6(r) = (-(1 + T_1) + 24 r^2(T_1 - 3))/864 \in \mathbf{Z}$. Then the explicit global minimal semistable elliptic curve over $\mathbf{Z}$*
$$E_r : y^2 + xy = x^3 - r^2 x + a_6(r)$$
*with AHE1 integral lift $(x + m_0) w$ (whose negative shift $(-m_0, m_0/2)$ is an exact $\mathbf{Q}$-rational $2$-torsion point of $E_r$ reducing to the node at every bad prime $p \mid 3r$) satisfies:*
$$C = 1 + 48 r^2, \quad D = T_1(1 - 24 r^2), \quad T = T_1, \quad \Delta_{\min} = 9 r^4, \quad \mathfrak{a} = (1),$$
$$D - TC = -72 T_1 r^2, \qquad C - T^2 = -144 r^2, \qquad 2D - 3TC + T^3 = 0,$$
$$\gcd(C, \Delta_{\min}) = \gcd(D, \Delta_{\min}) = 1, \qquad M = \log 2 + o(1), \qquad H = \log r + \frac{1}{2}\log 3 + o(1),$$
$$Q_1 - W \ge 2\log r - \log\operatorname{rad}(r) + \log 3 \ge H + \frac{1}{2}\log 3 - o(1), \qquad \delta_{\mathbf{Q}} = 0.$$

*Proof (`local conditional deduction` + exact verification for $m = 1, \dots, 10$ in `SharpField.py`, Module 5):*
Since $(T_1 - 1)(T_1 + 1) = 192 r^2$ and $T_1 \equiv -1 \pmod{12}$, the identity $-(1+T_1) + 24 r^2(T_1 - 3) = \frac{96 r^2 \cdot 48 r^2(5 - T_1)}{-(1 - T_1)^2}$ has $v_3 \ge 3$ and $v_2 \ge 8 > 5 = v_2(864)$, proving $a_6(r) \in \mathbf{Z}$; direct expansion of Tate's formulas gives $C, D, \Delta_{\min}, T$ and $2D - 3TC + T^3 = 0$ identically, and substituting $x_0 = -m_0, y_0 = m_0/2$ verifies $y_0^2 + x_0 y_0 = x_0^3 - r^2 x_0 + a_6(r)$ and $2 y_0 + x_0 = 0$. Since $\gcd(T_1, 6r) = 1$, $\gcd(\Delta_{\min}, |D - TC|) = 9 r^2 \gcd(r^2, 8) \ge 9 r^2$, while $\operatorname{rad}(\Delta_{\min}) = \operatorname{rad}(3r) \le 3r$, yielding $\exp(Q_1 - W) \ge \gcd(\Delta_{\min}, |D-TC|)/\operatorname{rad}(\Delta_{\min}) \ge 3r$ and hence $Q_1 - W \ge \log(3r) = H + \frac{1}{2}\log 3 - o(1)$. On the single-form surface $(Y_{f_1}, B_{f_1})$, $Z = \{f_3 = 0\} \cong \mathbf{P}^1_u$ ($u = C/T^2$) meets $B_{f_1}$ in only two points ($u = 1$ over $P$ and $u = 1/4$ on $D_0^{\mathrm{strict}}$), so $(K_{Y_{f_1}} + B_{f_1}) \cdot \widetilde{Z} = -2 + 2 = 0$ (a log-canonical-zero $\mathbf{G}_m$-curve forced into $B$ or $Z_\epsilon$). $\square$

---
