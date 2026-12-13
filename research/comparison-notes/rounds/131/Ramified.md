# Prime-square elimination through the boundary e = p

[Guide](Studies.md) · [Finite checks](Ramified.py) · Conditional deduction pending independent review.

## 1. Exact Setup and General Eisenstein Base

Let $p$ be a prime, $K/\mathbb{Q}_p$ a finite extension with integer ring $C$, maximal unramified subring $U \subseteq C$, residue degree $f = [k:\mathbb{F}_p]$ ($k = U/pU = C/\pi C$), arithmetic Frobenius $\sigma$ on $U$ and $k$, and absolute ramification index $e$ with $2 \le e \le p$. Let $\pi$ be a uniformizer satisfying an **arbitrary Eisenstein polynomial** over $U$:
$$
f(\pi) = \pi^e + p \sum_{i=0}^{e-1} \gamma_i \pi^i = 0,
\qquad \gamma_i \in U, \quad \gamma_0 \in U^\times,
$$
so $\pi^e = p u_\pi$ with $u_\pi = -\sum_{i=0}^{e-1} \gamma_i \pi^i \in C^\times$ and constant residue $u_0 := -\gamma_0 \bmod p \in k^\times$. (By contrast, `brox/2ab6dc6e/research/independent/72-qwitt-filtered-planes.md:389` and `rounds/121/check.py:29-36` test only $\pi^e = p(1 + u\pi)$ with $u \in \{0,1\}$, where $u_0 = 1$ always, and only $f \in \{1,2,4\}$.)

Fix rank $r \ge 0$, corank $c \ge 0$, $n = r + c$, and a $K$-subspace $W \subseteq K^n$ of dimension $r$. Since $C$ is a DVR, after permuting coordinates $L = W \cap C^n$ has an integral Grassmann chart (`brox/2ab6dc6e/research/independent/72-qwitt-filtered-planes.md:18,41`, `rounds/121/Square.md:19`):
$$
L = \{(a, Y a) : a \in C^r\}, \qquad Y = A + \sum_{i=1}^{e-1} \pi^i B_i \in M_{c \times r}(C), \quad A, B_i \in M_{c \times r}(U).
$$
Let $P(a, b) = b - Y a : K^n \to K^c$ ($\ker P = W$, $P(C^n) = C^c$). Over $k$, reduce $A, B_i$ modulo $p$, stack $B = (B_1; \dots; B_{e-1}) \in M_{(e-1)c \times r}(k)$, and put (`rounds/121/Square.md:21`):
$$
D = \sigma(A) - A \in M_{c \times r}(k), \quad H = \ker D \cap \ker B \subseteq k^r, \quad x = r - \dim_k H, \quad d = \operatorname{rank}_k D.
$$
With $O_i = \mathbb{Z}_p[q]/\Phi_{p^i}(q)$, $D_i = C \otimes_{\mathbb{Z}_p} O_i$, $M_j = W_j(C)$, $P_j(W) = \prod_{i=0}^j (L \otimes O_i)$, and $T_j(W) = M_j^n \cap P_j(W)$ (`brox/2ab6dc6e/research/independent/72-qwitt-filtered-planes.md:10-29`), IR70 Theorem 2 eq. (2) (`72-qwitt-filtered-planes.md:45-49`) and eq. (7) (`72-qwitt-filtered-planes.md:107-115`) give
$$
E_1(W) = \delta_1 = \ell_{\mathbb{Z}_p}\!\big((L \otimes O_1)/\operatorname{top} T_1(W)\big),
$$
$$
E_2(W) = (p-1)\delta_1 + \delta_2, \qquad
E_2(W) - E_1(W) = (p-2)\delta_1 + \delta_2 = \ell_{\mathbb{Z}_p}\!\big((L \otimes O_2)/\operatorname{top} T_2(W)\big).
$$

## 2. Independent Elimination via Theorem HQ1 (Bypassing IR70's $\Lambda_a$ Recursion)

Instead of `Square.md:25-49` (which applies IR70 eq. (9) in the auxiliary space $\mathcal{X} = K_0^n \oplus N[1/p]$), we eliminate the two HQ1 graph constraints directly inside $W_1(C)^n$ and $W_2(C)^n$.

### Step 1: Exact ring map $\gamma_2 : E_2 \to W_1(C)/p W_1(C)$ for arbitrary Eisenstein $f(\pi)$

By Theorem HQ1 (`brox/main/manuscript/47-higher-ramified-qwitt.md:17-27`),
$$
W_1(C) = \{(x_0, x_1) \in C \times D_1 : x_0 \bmod pC = F(x_1 \bmod (\zeta_p - 1) D_1)\},
$$
$$
W_2(C) = \{(a, b) \in W_1(C) \times D_2 : a \bmod p W_1(C) = \gamma_2(b \bmod (q^p - 1) D_2)\},
$$
where $F(z) = z^p$ on $C/pC$, $\gamma_2 : (C/pC)[q]/(q^p-1) \to W_1(C)/p W_1(C)$ is a ring homomorphism sending $q \mapsto (1, \zeta_p) \bmod p W_1(C)$ and $c \in C \mapsto \tau_1(c^p) = (c^{p^2}, c^p) \bmod p W_1(C)$.

**Proposition 1 (General Eisenstein $\gamma_2$ formula for $2 \le e \le p$).**
1. For $a \in U$, $\gamma_2(a \bmod p) = (\sigma^2(a), \sigma(a)) \bmod p W_1(C)$.
2. For $1 \le b \le e-1$,
   $$
   \gamma_2(\pi^b \bmod p) =
   \begin{cases}
   \big(0,\, -u_0 (\zeta_p - 1)^{p-1}\big) \bmod p W_1(C) & \text{if } e = p \text{ and } b = 1, \\
   0 & \text{otherwise,}
   \end{cases}
   $$
   and when $e = p$, $\gamma_2((q-1)\pi) = 0 \bmod p W_1(C)$.

*Proof.*
(1) Write $a^p = \sigma(a) + p \delta$ ($\delta \in U$). Then $a^{p^2} = (\sigma(a) + p\delta)^p \equiv \sigma(a)^p = \sigma^2(a) + p \sigma(\delta) \pmod{p^2 U}$ (valid for $p = 2$ since $p^p = 4 = p^2$, and for $p \ge 3$ since $p^p \in p^3 U$). Hence $\frac{1}{p}(\tau_1(a^p) - (\sigma^2(a), \sigma(a))) \equiv (\sigma(\delta), \delta)$ has layer $0 \equiv \delta^p \pmod{pU}$, so it lies in $W_1(U)$.
(2) Consider $\frac{1}{p}\tau_1(\pi^{bp}) = (\pi^{bp^2}/p,\, \pi^{bp}/p)$. Since $2 \le e \le p$ and $b \ge 1$, $v_\pi(\pi^{bp^2}/p) = bp^2 - e \ge p(p-1) \ge p \ge e$, so layer $0$ lies in $pC$.
- If $bp > e$, then $v_\pi(\pi^{bp}/p) = bp - e \ge 1$, so $(\pi^{bp}/p)^p \in \pi^p C \subseteq pC$; thus $\frac{1}{p}\tau_1(\pi^{bp}) \in W_1(C)$ and $\gamma_2(\pi^b) = 0$.
- If $bp = e$, then $e = p$ and $b = 1$, so $\pi^p = p u_\pi$ with $u_\pi = u_0 + \pi v$ ($v \in C$). In $\mathbb{Z}_p[\zeta_p]$, $p = \Phi_p(1) = \prod_{j=1}^{p-1}(1 - \zeta_p^j)$ gives $\omega_p := (\zeta_p - 1)^{p-1}/p \in \mathbb{Z}_p[\zeta_p]^\times$ with $\omega_p \equiv (-1)^{p-1}/(p-1)! \equiv -1 \pmod{\zeta_p - 1}$ for every prime $p \ge 2$ (extending HQ3 `47-higher-ramified-qwitt.md:64-67` to arbitrary $u_\pi$). Thus
  $$
  \frac{1}{p}\Big(\tau_1(\pi^p) + \big(0,\, u_0(\zeta_p-1)^{p-1}\big)\Big)
  = \big(p^{p-1} u_\pi^p,\; u_\pi + u_0 \omega_p\big)
  $$
  has layer $0 \in pC$ and layer $1 \equiv u_\pi - u_0 = \pi v \pmod{(\zeta_p - 1)D_1}$, whose $p$-th power is $\pi^p v^p = p u_\pi v^p \in pC$. Hence this quotient lies in $W_1(C)$, proving the formula for $\gamma_2(\pi)$. Finally, $\frac{1}{p}(0, (\zeta_p-1)^p) = (0, (\zeta_p-1)\omega_p) \in W_1(C)$, so $(q-1)^p \in p W_1(C)$ and $\gamma_2((q-1)\pi) = 0$. $\square$

### Step 2: Depth-1 image $M = P_1(W_1(C)^n)$ and exact depth-2 identity

Define $P_1 : W_1(C)^n \to C^c \times D_1^c$ by $P_1(w_0, w_1) = (P(w_0), P(w_1))$, with $\ker P_1 = T_1(W)$, and set $M := P_1(W_1(C)^n)$. Eliminating dependent coordinates $(v_0, v_1) = (y_0 + Y u_0, y_1 + Y u_1) \in W_1(C)^c$ for $(u_0, u_1) \in W_1(C)^r$ gives
$$
y_0 - F(y_1 \bmod (\zeta_p - 1)) \equiv (F(Y) - Y) F(u_1 \bmod (\zeta_p - 1)) \pmod{pC^c}.
$$
Since $e \le p$, $F(\pi) = 0$ in $C/pC$, so $F(u_1 \bmod (\zeta_p - 1))$ sweeps $k^r$ and $F(Y) - Y \equiv D - \sum_{i=1}^{e-1} \pi^i B_i \pmod{pC}$. Letting $I_1 := \{(D z - \sum_{i=1}^{e-1} \pi^i B_i z) : z \in k^r\} \subseteq (C/pC)^c$ ($\dim_k I_1 = x$), we obtain:
$$
M = \big\{(y_0, y_1) \in C^c \times D_1^c : y_0 - F(y_1 \bmod (\zeta_p - 1)) \bmod pC^c \in I_1\big\}.
$$
In particular, $\delta_1 = E_1(W) = \ell(M/W_1(C)^c) = \dim_{\mathbb{F}_p} I_1 = f x$.

Now let $x_2 = (a_2, Y a_2) \in L \otimes O_2$. By HQ1, $x_2 \in \operatorname{top} T_2(W)$ iff $\gamma_2(x_2 \bmod \theta_2) \in (T_1(W) + p W_1(C)^n)/p W_1(C)^n$, which under the isomorphism $P_1 : W_1(C)^n/(T_1(W) + p W_1(C)^n) \xrightarrow{\sim} M/pM$ holds iff
$$
(w_0, w_1) := P_1\big(\gamma_2(x_2 \bmod \theta_2)\big) \in p M.
$$
Expand $a_2 \equiv \sum_{s=0}^{p-1} (q-1)^s \sum_{j=0}^{e-1} \pi^j \alpha_{s,j} \pmod{(p, q^p-1)}$ with $\alpha_{s,j} \in U^r$. Applying Proposition 1 and $P_1(u,v) = v - Yu$ (with $\varepsilon_{e=p} = \mathbf{1}_{e=p}$):
$$
w_0 = (\sigma^2(A) - Y)\sigma^2(\alpha_{0,0}),
$$
$$
w_1 = \sum_{s=0}^{p-2} (\zeta_p - 1)^s (\sigma(A) - Y)\sigma(\alpha_{s,0})
+ p \omega_p \Big[(\sigma(A) - Y)\sigma(\alpha_{p-1,0}) - \varepsilon_{e=p} u_0 \big(\sigma(B_1)\sigma(\alpha_{0,0}) + (\sigma(A) - Y)\sigma(\alpha_{0,1})\big)\Big].
$$
Because $1, (\zeta_p - 1), \dots, (\zeta_p - 1)^{p-2}$ is a free $C$-basis of $D_1$, membership $(w_0, w_1) \in p M$ is equivalent to three exact conditions:
1. **$w_1 \in p D_1^c$**: for each $s \in \{0, 1, \dots, p-2\}$, $(\sigma(A) - Y)\sigma(\alpha_{s,0}) \equiv 0 \pmod{p C^c}$, i.e., $\sigma(\bar{\alpha}_{s,0}) \in H$. For $s = 1, \dots, p-2$, $\bar{\alpha}_{s,0}$ appears nowhere else, contributing codimension $(p-2) f x$.
2. **$w_0 \in p C^c$**: writing $z := \sigma(\bar{\alpha}_{0,0}) \in H$, we have $\sigma(D)\sigma(z) = 0$, so $w_0 \equiv (D - \sum_{i=1}^{e-1} \pi^i B_i)\sigma(z) \pmod{p C^c}$. Thus $w_0 \in p C^c \iff \sigma(z) \in H$, i.e., $z \in H \cap \sigma^{-1}(H)$. Setting
   $$
   q_2 := \dim_k H - \dim_k(H \cap \sigma^{-1}(H)) = \operatorname{rank}_k\big((D, -B) \circ \sigma|_H\big),
   $$
   Conditions (1)+(2) on $\bar{\alpha}_{0,0}$ impose codimension $f(x + q_2)$, restricting $\bar{\alpha}_{0,0}$ to $V_0 := \sigma^{-1}(H \cap \sigma^{-1}(H))$ of $k$-dimension $r - x - q_2$.
3. **$y_0 - F(y_1 \bmod (\zeta_p - 1)) \bmod p C^c \in I_1$** (where $y_0 = w_0/p$, $y_1 = w_1/p$):
   Writing $\eta_0 = (\sigma(A) - Y)\sigma(\alpha_{0,0})/p \in C^c$, its $\pi^i$-terms ($i \ge 1$) lie in $\pi C^c$ and are killed by $F$ (since $e \le p$), so $F(\eta_0) \equiv \sigma((\sigma(A)-A)\sigma(\alpha_{0,0})/p) = (\sigma^2(A)-\sigma(A))\sigma^2(\alpha_{0,0})/p \pmod{p C^c}$, which cancels identically against the leading part of $y_0 = (\sigma^2(A) - Y)\sigma^2(\alpha_{0,0})/p$. Using $\omega_p \equiv -1 \pmod{\zeta_p - 1}$ and setting $w := \sigma^2(\bar{\alpha}_{p-1,0}) - \varepsilon_{e=p} \sigma(u_0)\sigma^2(\bar{\alpha}_{0,1}) \in k^r$ (completely free!), Condition (3) reduces to
   $$
   \Theta(\bar{\alpha}_{0,0}) + S_D(w) = 0 \quad \text{in } (C/pC)^c / I_1,
   $$
   where $S_D(w) := [\sigma(D) w] \bmod I_1$ and $\Theta : V_0 \to (C/pC)^c / I_1$ is the $\sigma^2$-semilinear well-defined map (changing the lift $\alpha_{0,0} \mapsto \alpha_{0,0} + p\beta$ shifts $\Theta$ by $(D - \sum \pi^i B_i)\sigma^2(\beta) \in I_1$):
   $$
   \Theta(\bar{\alpha}_{0,0}) := \left[
     \frac{(\sigma(A) - Y)\sigma^2(\alpha_{0,0})}{p}
     - \varepsilon_{e=p} \sigma(u_0) \sigma^2(B_1)\sigma^2(\alpha_{0,0})
   \right] \bmod I_1.
   $$
   Note that no $\pi^e$-wrap-around occurs in $(\sigma(A) - Y)\sigma^2(\alpha_{0,0})$, since $\sigma^2(\alpha_{0,0}) \in U^r$ has no $\pi$ powers. Lifting $\operatorname{im}(\Theta) + \operatorname{im}(S_D)$ to a $k$-subspace $J_2 \subseteq (C/pC)^c$ containing $I_1$, the codimension of Condition (3) is $f(\dim_k J_2 - x)$.

Adding the three codimensions and cancelling $(p-2)fx$ from $(p-2)\delta_1 + \delta_2$ yields our **Exact Depth-2 Formula**:

**Theorem A (Exact HQ1 formula for $2 \le e \le p$, arbitrary Eisenstein $f(\pi)$).**
$$
\delta_1 = f x, \qquad \delta_2 = f y, \qquad
y = q_2 + \dim_k J_2 = x + q_2 + \dim_k\big(\operatorname{im}(\Theta) + \operatorname{im}(S_D)\big),
$$
where $J_2 = I_1 + \operatorname{im}(\sigma(D)) + \operatorname{im}(\widetilde{\Theta}) \subseteq (C/pC)^c$.

### Step 3: Four-line derivation of all `Square.md` upper bounds

From Theorem A alone:
1. **First upper bound ($f \ge 1$)**: $\dim_k \operatorname{im}(\Theta) \le \dim_k V_0 = r - x - q_2$ and $\dim_k \operatorname{im}(S_D) \le \operatorname{rank}_k \sigma(D) = d \le \min(r, c)$, so
   $$
   y \le x + q_2 + (r - x - q_2) + d = r + d \le \min(2r, r + c).
   $$
2. **Second upper bound ($f \ge 2$)**: $\dim_k J_2 \le \dim_k (C/pC)^c = ec = N$, and $q_2 \le \dim_k H = r - x$. For $f = 2$, $\sigma^2 = \mathrm{id} \implies \sigma(D) = -D$, so $z \in H \implies D\sigma(z) = -\sigma(D)\sigma(z) = 0$; hence $(D,-B)\sigma|_H$ lands in $(\pi C/pC)^c$, giving $q_2 \le (e-1)c =: t$. For $f \ge 3$, $q_2 \le N =: t$. Thus $y \le N + \min(r - x, t)$.
3. **Weighted bound ($f \ge 2$)**: with $u = \min(r, N)$ and $v = \min(2r, r+c, N) + \min(r - u, t)$, for $r \le N$ we use $y \le \min(2r, r+c, N + r - x)$ and $(p-1)x + (N + r - x) = (p-2)x + r + N \le (p-1)r + N$; for $r > N$ we use $\min(r-x, t) \le \min(r-N, t) + (N-x)$, giving $(p-1)x + y \le (p-2)x + N + v \le (p-1)N + v$ (matching `Square.md:45-47` and `formal/RamifiedSquare.lean:8-26`).
4. **Totally ramified bound ($f = 1$)**: $\sigma = \mathrm{id} \implies D = 0, d = 0, q_2 = 0, S_D = 0$, $I_1 \subseteq (\pi C/pC)^c$, $\sigma(A) - Y = -\sum_{i=1}^{e-1} \pi^i B_i$ has zero $\pi^0$-slot, and for $z \in H = \ker B$ the $e=p$ carry term $-\sigma(u_0)\sigma^2(B_1)\sigma(z) = -u_0 B_1 z = 0$. Hence $J_2 \subseteq (\pi C/pC)^c$ of dimension $(e-1)c$, giving $y \le \min(r, (e-1)c) = u = v$.

## 3. Resolution of the Three Audit Questions

### (a) The $e = p$ Carry Mechanism

In Theorem A, the $e = p$ carry enters solely through $\gamma_2(\pi) = (0, -u_0(\zeta_p - 1)^{p-1}) \bmod p W_1(C)$ and splits into two parts inside Condition (3):
- $-\sigma(u_0)\sigma(D)\sigma^2(\bar{\alpha}_{0,1})$, which is absorbed into $\operatorname{im}(S_D) = (\operatorname{im}(\sigma(D)) + I_1)/I_1$;
- $-\sigma(u_0)\sigma^2(B_1)\sigma(z)$ for $z = \sigma(\bar{\alpha}_{0,0}) \in H \cap \sigma^{-1}(H)$, which lies in the $\pi^0$-slot of $\Theta(\bar{\alpha}_{0,0})$.

**Exact vanishing threshold.** Since $\sigma^2(B_1)\sigma(z) = \sigma^2(B_1 \sigma^{-1}(z))$ while $z, \sigma(z) \in \ker B_1$, this carry term vanishes identically whenever **any** of the following holds:
1. $e < p$ ($\varepsilon_{e=p} = 0$);
2. $f \le 2$ (for $f=1$, $\sigma^{-1}(z) = z \in \ker B_1$; for $f=2$, $\sigma^{-1}(z) = \sigma(z) \in \ker B_1$);
3. $r \le 2$ (if $z, \sigma(z)$ are $k$-independent in $k^2$, then $\ker B_1 = k^2 \implies B_1 = 0$; if $\sigma(z) = \lambda z$, then $\sigma^{-1}(z) = \sigma^{-1}(\lambda^{-1}) z \in \ker B_1$).

Conversely, at the **unique minimal parameter tuple $(p, e, f, r, c) = (2, 2, 3, 3, 1)$** (and odd-prime sign witness $(3, 3, 3, 3, 1)$), the carry is genuinely nonzero and changes $\delta_2(Y)$ on a fixed chart $Y$ when $u_0 = -\gamma_0 \bmod p$ varies!
- **Minimal witness $(p, e, f, r, c) = (2, 2, 3, 3, 1)$**, $U = \mathbb{Z}_2[t]/(t^3+t+1)$: take $z = (1, t, t^2)^T$, $B_1 \equiv (t, t^2, 1+t+t^2) \pmod 2$ lifted mod $4$ so $B_1 \sigma(z) \equiv 0 \pmod 4$, and $A = 2(t, 0, 0)$. Then $x = 1$, $q_2 = 1$, $\sigma^2(B_1)\sigma(z) \equiv t + t^2 \equiv (\sigma(A_1) - A_1)\sigma(z) \pmod 2$.
  - For $u_0 = 1$: the carry cancels $(\sigma(A_1)-A_1)\sigma(z)$ identically, giving $(E_1, E_2, \delta_1, \delta_2) = (3, 9, 3, 6)$ for every intermediate term $g_1 \in \{0, 1, t, 1+t+t^2\}$.
  - For $u_0 \in \{t, t^2\}$: the carry does not cancel, giving $(E_1, E_2, \delta_1, \delta_2) = (3, 12, 3, 9)$ for every intermediate term $g_1$.
- **Odd-prime sign witness $(p, e, f, r, c) = (3, 3, 3, 3, 1)$**, $U = \mathbb{Z}_3[t]/(t^3 - t + 1)$: engineered so $(\sigma(A_1)-A_1)\sigma(z) \equiv \sigma^2(B_1)\sigma(z) \neq 0 \pmod 3$.
  - For $u_0 = +1$ ($g_0 = 2$): exact cancellation gives $(E_1, E_2, \delta_1, \delta_2) = (3, 12, 3, 6)$ across binomial and non-binomial $(g_1, g_2)$.
  - For $u_0 = -1$ ($g_0 = 1$) or $u_0 = -t$: no cancellation gives $(E_1, E_2, \delta_1, \delta_2) = (3, 15, 3, 9)$, confirming the exact minus sign in $-\sigma(u_0)\sigma^2(B_1)\sigma(z)$.

### (b) Rank-Asymmetric Witnesses and Weighted Trade-Off

Unlike the unramified case $e = 1$ (`rounds/120/Maximum.md:7,22`), where duality $W \leftrightarrow W^\perp$ forces $\max E_j(r,c) = \max E_j(c,r)$, ramification $2 \le e \le p$ breaks duality because $F$ collapses the $e$-dimensional $k$-algebra $C/pC$ onto $k$: the stacked discrepancy map $(D; -B) : k^r \to (C/pC)^c \cong k^{ec}$ is intrinsically rectangular ($ec \times r$, or $(e-1)c \times r$ for $f=1$), and the second pole $(D, -B)\sigma|_H$ adds dimension beyond $N = ec$ only when $r > ec$ (never when $c > er$).

- **Explicit swap-asymmetry pairs** (verified over non-binomial Eisenstein rings by both engines):
  - $(p, e, f) = (3, 3, 1)$: $(r, c) = (2, 1) \implies \max E_2 = 6$ vs $(1, 2) \implies \max E_2 = 3$ (asymmetric already at depth 1).
  - $(p, e, f) = (2, 2, 2)$: $(2, 1) \implies E_2 = 8$ vs $(1, 2) \implies E_2 = 6$; $(3, 1) \implies E_2 = 10$ (second pole active) vs $(1, 3) \implies E_2 = 6$.
  - $(p, e, f) = (2, 2, 3)$: $(4, 1) \implies E_2 = 18$ (both $B$- and $D$-pivots repeated) vs $(1, 4) \implies E_2 = 9$.
- **Four row/column rank regimes for $f \ge 2$** ($b = (e-1)c$, $N = ec$), all attained simultaneously by `Square.md:53-57` (and our `build_witness`):
  1. *Tall ($r \le c$)*: $\operatorname{rank} B = \operatorname{rank} D = x = r$, $H = 0$, $y = 2r$ (e.g. $(3,3,2,1,1)$: $x=1, y=2, E_2=8$).
  2. *Intermediate ($c < r \le b$, requires $e \ge 3$)*: $D$ is row-rank saturated ($\operatorname{rank} D = c < r$) while $B$ retains full column rank ($\operatorname{rank} B = r$), $x = r, H = 0, y = r+c$ (e.g. $(3,3,2,2,1)$: $d=1 < 2 = \operatorname{rank} B$, $x=2, y=3, E_2=14$).
  3. *Near-full ($b < r \le N$)*: both $B$ ($\operatorname{rank} B = b$) and $D$ ($\operatorname{rank} D = c$) are row-rank saturated while stacked $(D;-B)$ has full column rank $r$, $H = 0$, $y = N$ (e.g. $(3,3,2,3,1)$: $x=3, y=3, E_2=18$).
  4. *Over-wide ($r > N$)*: stacked $(D;-B)$ is row-rank saturated ($u = N < r$), forcing $\dim H = r - N > 0$ and second-pole contribution $q_2 = \min(r-N, t)$ with $t = b$ for $f=2$ (since $D\sigma(H)=0$) and $t = N$ for $f \ge 3$ (repeating $D$-pivots by $\lambda = \beta/\alpha \notin \mathbb{F}_p$ with $\operatorname{Tr}(\alpha)=\operatorname{Tr}(\beta)=0$; e.g. $(3,3,2,5,1)$ attains $q_2=2, y=5$ and saturates at $r=6$; $(2,2,3,4,1)$ attains $q_2=2=N, y=4, E_2=18$).
- **Sharp weighted trade-off witness ($\delta_2 > f v$ while $E_2 = \max E_2$)**: at $(p, e, f, r, c) = (2, 2, 3, 2, 1)$ ($u = 2, v = 2, \max E_2 = 12$), setting $A = (a_1, a_2)$ and $B_1 = D = (d_1, d_2)$ with $d_i = \sigma(a_i) - a_i$ $\mathbb{F}_2$-independent gives $x = 1 < u$, $q_2 = 1$, $\dim_k J_2 = 2$, so $\delta_1 = 3 < 6 = fu$ and $\delta_2 = 9 > 6 = fv$, while $E_2 = 3 + 9 = 12 = \max E_2$. This proves that `Square.md:15`'s weighted-sum caveat is sharp and unavoidable.

### (c) Non-Binomial Eisenstein Bases: Invariance Proof and Sharp Boundary

For $2 \le e \le p$ and arbitrary $f(\pi) = \pi^e + p \sum_{i=0}^{e-1} \gamma_i \pi^i = 0$ ($\gamma_0 \in U^\times$):
1. **Theorem B (No counterexample to $\max E_2$ over non-binomial Eisenstein bases).** The maximum $\max E_2 = f((p-1)u + v)$ is **strictly invariant** across all Eisenstein polynomials $f(\pi)$ with $2 \le e \le p$. *Proof*: Theorem A proves the upper bound for every Eisenstein polynomial without assuming binomiality; in our 4-regime witness construction, for $r \le N$ we have $H = 0 \implies V_0 = 0 \implies \Theta = 0$ (so $J_2 = I_1 + \operatorname{im}(\sigma(D))$ depends only on $A, B_i \bmod p$), for $r > N$ we have $I_1 = (C/pC)^c \implies J_2 = (C/pC)^c$ (so $y = q_2 + N$ depends only on $A, B_i \bmod p$), and for $f = 1$ we have $u = x \le y \le v = u$ (automatic equality).
2. **Theorem C (Fixed-chart invariance in intermediate coefficients).** For any fixed coordinate chart $Y = A + \sum_{i=1}^{e-1} \pi^i B_i$, $(\delta_1, \delta_2, E_2)$ is **strictly invariant** under all intermediate coefficients $\gamma_1, \dots, \gamma_{e-1} \in U$ and under $p$-adic perturbations of $\gamma_0$ preserving $u_0 = -\gamma_0 \bmod p$, because Theorem A depends on $f(\pi)$ only through $\varepsilon_{e=p} \cdot u_0$. When $e < p$, $f \le 2$, or $r \le 2$, $(\delta_1, \delta_2, E_2)$ is invariant under the entire Eisenstein polynomial.
3. **Sharpness of $e \le p$**: at $e = p + 1$, both `Square.md:25` ($\pi^p/p \notin C$) and `Square.md:7-13` fail immediately. At $(p, e, f, r, c) = (2, 3, 2, 1, 1)$ over $\pi^3 + 2 + 2\pi = 0$ with $Y = (\zeta_3)$, direct ghost computation gives $E_1 = \delta_1 = 4 > 2 = fu$ and $E_2 = 8 > 6 = f((p-1)u + v)$ (consistent with `rounds/113/FixedRanks.md:5-8`, where $M = 2$).

## 4. Audit of `rounds/121/Square.md` Proof Steps

No fatal gap or counterexample was found in `rounds/121/Square.md:1-59` under its hypothesis $2 \le e \le p$. Four minor unstated justifications in `Square.md`'s $\Lambda_a$ presentation were verified and closed explicitly:
1. `Square.md:27`: $\pi_u(A \cap Z)$ can differ from $\operatorname{graph}_U(A)$ by $p U^n$ wrap-around terms from $\pi^e = p u_\pi$; these divide by $p$ into $U^n$ and are absorbed in $L_1 = U^{r+c} + p^{-1}\operatorname{graph}_U(\sigma A)$.
2. `Square.md:33,49`: For general Eisenstein $\pi^p = p u_\pi$, $\pi^p/p \equiv u_0 \in k^\times \pmod{\pi C}$ scales $G_1$ by $u_0 \in k^\times$, leaving $u_0 G_1 = G_1$ unchanged; wrap-around products $\pi^i B_i \cdot \pi^b x_b^{\mathrm{free}}$ ($i+b \ge e$) vanish mod $p$ in the $\pi^1$-coefficient of $g_0(g)$; and IR70's truncation inequality $p^c/e \ge c + 1/(p-1)$ (`72-qwitt-filtered-planes.md:136`) automatically forces $c \ge 2$ whenever $e = p$, retaining position $l=1$.
3. `Square.md:55`: Injectivity of $B$ on $(u, v) \in G_1 + G_2$ with $v - Au = 0, Bu = 0$ directly yields $u = 0 \implies v = 0$, confirming trivial projected kernel for $r \le c$.
4. `rounds/121/check.py:29-36`: Covered only $f \in \{1, 2, 4\}$ and $u_0 = 1$ ($\pi^e = p(1+u\pi)$), missing $f = 3$ and general $u_0 \neq 1$; our `Ramified.py` closes this coverage gap.
