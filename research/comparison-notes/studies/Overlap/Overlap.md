# Audit of `rounds/104/Degree.md` for Arbitrary Rank and Overlapping Translates

## 1. Audit Verdict and Scope

Line-by-line audit of `rounds/104/Degree.md:1-70` (together with its scalar dependencies in `rounds/103/Orbit.md:1-65`, `brox/2ab6dc6e/research/independent/72-qwitt-filtered-planes.md:1-395` [IR70], `brox/6259b957/research/independent/73-absolute-planes.md:1-279` [IR71], and `brox/2ab6dc6e/research/independent/72a-qwitt-prime-slopes.md:1-62` [IR70a]) finds **no mathematical gap or counterexample** to Theorem (1) (`rounds/104/Degree.md:5-10`) for arbitrary rank $r$, arbitrary codimension $m = n - r$, arbitrary overlapping Frobenius translates, higher $2$-adic digit non-descent, and arbitrary finite extensions $K'/K$ of an unramified dyadic base $K/\mathbb{Q}_2$.

The audit fills **five compressed steps** that are implicit in `rounds/104/Degree.md` and `rounds/103/Orbit.md`:
1. **Additive Frobenius ring lift $\sigma_k$ vs. non-additive $\tau_k$** (`rounds/103/Orbit.md:33`; `rounds/104/Degree.md:30,53`): $M_k(C)$ is a $U$-algebra via $\sigma_k(u) = (\varphi^{k-h}(u))_{h=0}^k$, NOT via the multiplicative Teichmüller map $\tau_k$ (for $\omega_1 = 1, \omega_2 = \zeta_3 \in \mathbb{Z}_2[\zeta_3]$, $\tau_1(\omega_1 + \omega_2) - \tau_1(\omega_1) - \tau_1(\omega_2) = V(\zeta_3) \notin 2 M_1(U)$; NC5).
2. **Explicit surjectivity of $F: M_i(U) \twoheadrightarrow M_{i-1}(U)$** (`rounds/104/Degree.md:36`): since $FV = 2 \ne VF$, hitting $V^{i-1-h}(q^a \sigma_h(u))$ uses the cyclotomic product $\big(\prod_{m=h+1}^{i-1}\Phi_{2^m}(q)\big) q^a \sigma_i(\varphi^{-(i-h)}(u)) \in M_i(U)$, paired with $M_{i-1}(U) \cap 2M_{i-1}(C) = 2M_{i-1}(U)$.
3. **Graded-piece baseline inclusion** (`rounds/104/Degree.md:45`): the baseline $N_h = 2^{j-h}(C^m \otimes O_h)$ is contained in each graded piece $R_h$, NOT as a direct product $\prod_{h=0}^j N_h \subseteq Q$ (falsified for $W = \langle (1, 2\zeta_3)\rangle$ at $j=1$; NC6).
4. **Exact decoupling of $U_h = R_h^{\mathrm{unr}}$ with arbitrary denominators** (`rounds/104/Degree.md:47,57`): because $C = U \oplus C_+$ ($C_+ = \bigoplus_{b=1}^{e-1} U\pi^b$) is a $U$-module splitting, the positive-$\pi$ projection $\operatorname{pr}_+: C^m \otimes O_h \to C_+^m \otimes O_h$ annihilates ALL of $U_h$ regardless of $2$-adic depth and maps $N_h$ into $2^{j-h}(C_+^m \otimes O_h)$.
5. **General non-rational Eisenstein units $u = \sum_{b=0}^{e-1} u_b \pi^b$ ($u_b \in U$)** (`rounds/103/Orbit.md:53-57`): the codimension-versus-different argument holds over arbitrary $U = \mathcal{O}_{K'_0}$, not only the $u_b \in \{0,1\}$ cases tested in `rounds/103/check.py:31-35` and `rounds/104/check.py:61`.

In addition, keeping the $h = 0$ slack $2\varphi_0 = 2 = 2^0 + 1$ in `rounds/104/Degree.md:26` yields a minor sharpening of (2) and (1):
$$G \ge 2B - rP + (r - g_j), \qquad eB - H \le \frac{rdP}{2} + (2c - e - 1)(rP - B) - (c - 1)(r - g_j). \tag{S}$$
On the second-digit plane $W = \langle (1, 2\zeta_3)\rangle$ over $\mathbb{Z}_2[\zeta_3]$ at $j=2$, $e=3$, $d=2$, $g = [0,0]$, $B = H = 1$, (S) gives $eB - H = 2 \le 3 - 1 = 2$ (tight), whereas (1) gives $2 \le 3$.

---

## 2. Exact Definitions and Conditional Premises

Let $K/\mathbb{Q}_2$ be finite unramified of residue degree $f_0$, $W \subseteq K^n$ a $K$-subspace of dimension $r$ ($m = n - r$), $K'/K$ a finite extension with absolute ramification index $e = e(K'/\mathbb{Q}_2) = e(K'/K)$, residue degree $f = f(K'/\mathbb{Q}_2)$, ring of integers $C = \mathcal{O}_{K'}$, uniformizer $\pi$, maximal unramified subring $U \subseteq C$ (with arithmetic Frobenius $\varphi$), and relative different exponent $d = v_\pi(\mathfrak{D}_{K'/K}) = v_\pi(\mathfrak{D}_{C/U})$ (`rounds/104/Degree.md:5,14`). For $j \ge 1$, put $P = 2^j - 1$, $c = \lceil e/2 \rceil$, $O_h = \mathbb{Z}_2[q]/(\Phi_{2^h}(q))$, and $\varphi_h = \operatorname{rank}_{\mathbb{Z}_2} O_h$ ($\varphi_0 = 1$, $\varphi_h = 2^{h-1}$ for $h \ge 1$; `IR70:10-12`, `rounds/104/Degree.md:14,22,30`).

All deductions below are **conditional on three upstream Brox-reconstruction inputs**:
- **P1 (q-Witt order structure; `IR70:10-29,107-115`, `IR71:9-19,87,262`):** For $R \in \{U, C\}$ and $k \ge 0$, $M_k(R) \subseteq \prod_{h=0}^k (R \otimes_{\mathbb{Z}_2} O_h)$ is a commutative subring of $\mathbb{Z}_2$-colength $e_R f_R (2^k - 1)$ containing $q = (\zeta_{2^h})_{h=0}^k$ and $\tau_k(x) = (x^{2^{k-h}})_{h=0}^k$ for all $x \in R$, with exact sequence $0 \to M_{k-1}(R) \xrightarrow{V} M_k(R) \xrightarrow{\operatorname{top}_k} R \otimes O_k \to 0$, forgetting map $F: M_k(R) \to M_{k-1}(R)$ satisfying $FV = 2$, $M_k(U) = M_k(C) \cap \prod_{h=0}^k (U \otimes O_h)$, and $M_k(\mathbb{Z}_2) = \mathbb{Z}_2[q]/(q^{2^k}-1)$.
- **P2 (Extra index and unramified recursion; `IR70:17-29,45-49,66-73,208`):** For $L_R = W_{R[1/2]} \cap R^n$, $P_j(R) = \prod_{h=0}^j (L_R \otimes O_h)$, and $T_j(R) = M_j(R)^n \cap P_j(R)$, $E_j(R) = \ell_{\mathbb{Z}_2}(P_j(R)/T_j(R)) - e_R f_R r P$; for $R = U$, $B_0 = U^n$ and $B_a = \varphi(B_{a-1} + \frac{1}{2}(B_{a-1} \cap W))$ satisfy $E_j(U) = \sum_{a=1}^j \varphi_{j-a} \ell_{\mathbb{Z}_2}(\Pi B_a / \Pi U^n)$.
- **P3 (Monotonicity, odd-prime bound, global Parseval degree; `IR71:21,85,244-273`, `IR70a:7,20,62`):** $E_j(K)/f_0 = E_j(U)/f \ge E_j(C)/(ef)$; for odd $p$ (arbitrary base ramification), $\frac{1}{p^j}(E_j(K)/(e_K f_K) - E_j(K')/(e_{K'} f_{K'})) \le r\frac{1-p^{-j}}{p-1} v_p(\mathfrak{D}_{K'/K})$; globally $\deg_N(W/F) = -h_2(W) - \frac{r}{2}\delta_F - \mathcal{E}_N(W/F)$ with extension-invariant Plücker height $h_2(W)$.

---

## 3. Verified Local Conditional Proof (with Filled Compressed Steps)

### 3.1 Normalization and Base Enlargement (`rounds/104/Degree.md:5-10,14`)

Since $K/\mathbb{Q}_2$ is unramified, $e_K = 1$ and $\mathfrak{D}_{U/\mathcal{O}_K} = (1)$ ($v_2 = 0$), so by P3 (`IR71:246-250`) — and directly by flat base change $B_a(U) = B_a(\mathcal{O}_K) \otimes_{\mathcal{O}_K} U$ in P2 — we have $B := E_j(U)/f = E_j(K)/f_0$. Set $H := E_j(C)/f$. Then (1) (`rounds/104/Degree.md:7-8`) is equivalent to
$$0 \le eB - H \le \frac{rdP}{2}. \tag{1'}$$
The left inequality $eB - H \ge 0$ is P3 (`IR71:85`).

### 3.2 Downstairs Overlap Price (`rounds/104/Degree.md:14-26`)

Let $L = W \cap U^n$ (saturated in $U^n$) and $\overline{L} = L/2L \subseteq \mathbb{F}_{2^f}^n$ ($\dim_{\mathbb{F}_{2^f}} \overline{L} = r$). Define $V_a = \sum_{t=0}^a \overline{\varphi}^t(\overline{L}) \subseteq \mathbb{F}_{2^f}^n$, $g_a = \dim_{\mathbb{F}_{2^f}} V_a - \dim_{\mathbb{F}_{2^f}} V_{a-1} \in [0, r]$ ($a \ge 1$), and $G = \sum_{a=1}^j 2^{j-a} g_a$ (`rounds/104/Degree.md:14-16`).

**Proposition 1 (`local conditional deduction`).** $B \le rP$ and $G \ge 2B - rP + (r - g_j) \ge 2B - rP$.

*Proof.* By induction on $a$ from $B_0 = U^n$ and $B_a = \varphi(B_{a-1} + \frac{1}{2}(B_{a-1}\cap W))$ (P2, `IR70:69,208,235`), we have $U^n = B_0 \subseteq B_1 \subseteq \dots \subseteq B_a$ and $B_a \supseteq \frac{1}{2}\sum_{t=1}^a \varphi^t(L)$ (since $L \subseteq U^n \subseteq B_{a-1}$ gives $B_{a-1} + \frac{1}{2}(B_{a-1}\cap W) \supseteq \frac{1}{2}\sum_{t=0}^{a-1}\varphi^t(L)$). Saturation of $B_{a-1} \cap W$ in $B_{a-1}$ gives $\ell_U(B_a/U^n) = ar$. Since $U^n \subseteq B_a$, the map $B_a/U^n \twoheadrightarrow \Pi B_a / \Pi U^n$ has kernel $(B_a \cap (U^n + W))/U^n = ((B_a \cap W) + U^n)/U^n \cong (B_a \cap W)/L$, of $U$-length $s_a := \ell_U((B_a \cap W)/L) \ge 0$. Hence $\ell_U(\Pi B_a / \Pi U^n) = ar - s_a$. By P2 (`IR70:26,48,73`), using $\sum_{a=1}^j a\varphi_{j-a} = P$,
$$rP - B = \sum_{a=1}^j \varphi_{j-a} s_a \ge 0, \tag{2a}$$
giving $B \le rP$. Next, $\overline{\varphi}$ is a semilinear automorphism of $\mathbb{F}_{2^f}^n$ and $\overline{L} + \overline{\varphi}(V_{a-1}) = V_a$, so
$$\dim_{\mathbb{F}_{2^f}}\big(\overline{L} \cap \overline{\varphi}(V_{a-1})\big) = \dim \overline{L} + \dim \overline{\varphi}(V_{a-1}) - \dim V_a = r - g_a.$$
Lift an $\mathbb{F}_{2^f}$-basis $v_1,\dots,v_{r-g_a}$ of $\overline{L} \cap \overline{\varphi}(V_{a-1})$ to $w_1,\dots,w_{r-g_a} \in L$. Each $w_\nu$ lies in $\sum_{t=1}^a \varphi^t(L) + 2U^n$, so $\frac{1}{2}w_\nu \in \frac{1}{2}\sum_{t=1}^a \varphi^t(L) + U^n \subseteq B_a \cap W$. Multiplication by $2$ identifies $(L + \sum_\nu U\frac{1}{2}w_\nu)/L$ with $\operatorname{span}_{\mathbb{F}_{2^f}}(v_1,\dots,v_{r-g_a}) \subseteq L/2L$, hence $s_a \ge r - g_a$ (`rounds/104/Degree.md:26`). Since $2\varphi_0 = 2 = 2^0 + 1$ and $2\varphi_h = 2^h$ for $h \ge 1$,
$$2(rP - B) = \sum_{a=1}^j 2\varphi_{j-a} s_a \ge \sum_{a=1}^j 2\varphi_{j-a}(r - g_a) = rP - G + (r - g_j),$$
yielding $G \ge 2B - rP + (r - g_j) \ge 2B - rP$. $\square$

### 3.3 Scalar Image Filtration and Deficits (`rounds/104/Degree.md:30-41`; `rounds/103/Orbit.md:29-63`)

Expand any $u \in U$ on a Teichmüller $\mathbb{Z}_2$-basis $\omega_1,\dots,\omega_f \in \mu_{2^f-1} \subset U$: $u = \sum c_\nu \omega_\nu$. Then $\sigma_k(u) := \sum c_\nu \tau_k(\omega_\nu) = (\varphi^{k-h}(u))_{h=0}^k \in M_k(U) \subseteq M_k(C)$ is a **ring homomorphism** $U \to M_k(U)$ (whereas $\tau_k$ is not additive mod $2M_k(U)$; NC5), making $M_k(C)$ a $U$-algebra with $F(\sigma_{k+1}(u)x) = \sigma_k(\varphi(u)) F(x)$ and $V(\sigma_{k-1}(u)y) = \sigma_k(\varphi^{-1}(u)) V(y)$.

Since $C \otimes O_m$ is $\mathbb{Z}_2$-free, $0 \to M_{m-1}/2M_{m-1} \xrightarrow{\overline{V}} M_m/2M_m \xrightarrow{\overline{\operatorname{top}}_m} (C/2C)\otimes O_m \to 0$ is exact. For $1 \le i \le j$ ($k = i-1$), put $I_k = (F M_{k+1}(C) + 2M_k(C))/2M_k(C) \subseteq M_k(C)/2M_k(C)$, $L_k = \dim_{\mathbb{F}_2} I_k$, and filter $I_k$ by $F_h I_k = I_k \cap \overline{V}^{k-h}(M_h/2M_h)$ ($0 \le h \le k$), with graded piece
$$D_{i,h} := \overline{\operatorname{top}}_h\big(\overline{V}^{-(k-h)}(F_h I_k)\big) \subseteq (C/2C) \otimes O_h.$$
Since $I_k$, $\overline{V}$, and $\overline{\operatorname{top}}_h$ are $\overline{\varphi}^{\pm 1}$-semilinear or linear over $\mathbb{F}_{2^f}$, each $D_{i,h}$ is an $\mathbb{F}_{2^f}$-subspace, so $f \mid \dim_{\mathbb{F}_2} D_{i,h}$ and $\sum_{h=0}^{i-1} \dim_{\mathbb{F}_2} D_{i,h} = L_{i-1}$.

**Proposition 2 (`local conditional deduction`).** Write $\pi^e = 2u$ with $u = \sum_{b=0}^{e-1} u_b \pi^b \in C^\times$ ($u_b \in U$, $u_0 \in U^\times$). For all $0 \le h < i \le j$:
1. $(U/2U)\otimes O_h \subseteq D_{i,h} \subseteq D_{i-1,h} \subseteq \dots \subseteq D_{h+1,h} = \operatorname{span}_{\mathbb{F}_{2^f}}\{1, \pi^2, \dots, \pi^{2c-2}\} \otimes O_h$.
2. Setting $b_{i,h} := c\varphi_h - \dim_{\mathbb{F}_2}(D_{i,h})/f$, one has $b_{i,h} \in \mathbb{Z}$, $0 \le b_{i,h} \le (c-1)\varphi_h$, and
$$\sum_{h=0}^{i-1} b_{i,h} = c 2^{i-1} - \frac{L_{i-1}}{f} \le \Big(c - e + \frac{d}{2}\Big) 2^{i-1}. \tag{3}$$

*Proof.*
- *Top image and $\ker(\overline{\operatorname{top}}_k|_{I_k}) \subseteq \overline{V}(I_{k-1})$ (`rounds/103/Orbit.md:29-49`):* Since $F(VM_k) = 2M_k$, $I_k$ is spanned over $\mathbb{F}_{2^f}$ (via $\sigma_k$) by $q^a \tau_k(\pi^{2b})$ ($0 \le b < e$, $0 \le a < 2^k$). Modulo $2C$, $\pi^{2b} = 0$ for $b \ge c$ while $1, \pi^2, \dots, \pi^{2c-2}$ are $\mathbb{F}_{2^f}$-independent, so $\overline{\operatorname{top}}_k(I_k) = \operatorname{span}_{\mathbb{F}_{2^f}}\{1, \pi^2, \dots, \pi^{2c-2}\} \otimes O_k$ of $\mathbb{F}_2$-dimension $f c \varphi_k$. For $k \ge 1$, $\overline{\operatorname{top}}_k(\sum_{b=0}^{e-1} \sigma_k(\tilde{P}_b(q))\tau_k(\pi^{2b})) = 0$ iff $\Phi_{2^k}(q) \mid \bar{P}_b(q)$ in $\mathbb{F}_{2^f}[q]$ for $0 \le b < c$.
  - For $0 \le b < c$, $\Phi_{2^k}(q)$ vanishes at ghost $k$ and equals $2$ at every ghost $h < k$, so $\Phi_{2^k}(q)\tau_k(\pi^{2b}) = V(\tau_{k-1}(\pi^{4b})) = V(F(\tau_k(\pi^{2b})))$.
  - For $c \le b < e$, put $y_b = u \pi^{2b-e}$. Then $\tau_k(2) - 2 = V(z)$ for $z \in M_{k-1}(\mathbb{Z}_2) = \mathbb{Z}_2[q]/(q^{2^{k-1}}-1)$ with $z_h = 2^{2^{k-h}-1} - 1 \equiv 1 \pmod 2$, so $z \in M_{k-1}(\mathbb{Z}_2)^\times$ is a unit (since $(2, q-1)$ is maximal). Using $V(z)\tau_k(y_b) = V(z F(\tau_k(y_b)))$, we get $\tau_k(\pi^{2b}) = \tau_k(2y_b) \equiv V(z F(\tau_k(y_b))) \pmod{2M_k}$, and lifting $z$ to $\tilde{z}(q) \in \mathbb{Z}_2[q]$ removes the unit factor $z$ on polynomials in $q$.
  - Since $\Psi_{k-1}: (C/2C)\otimes O_k \twoheadrightarrow I_{k-1}$, $\bar{x} \mapsto F(\text{lift of }\bar{x}) \bmod 2M_{k-1}$, is well-defined (as $FV = 2$), additive, and $\mathbb{F}_{2^f}$-semilinear, $\ker(\overline{\operatorname{top}}_k|_{I_k}) = \overline{V}(\Psi_{k-1}(S \otimes O_k)) \subseteq \overline{V}(I_{k-1})$, where $S = \operatorname{span}_{\mathbb{F}_{2^f}}(\{\pi^{2b} : 0 \le b < c\} \cup \{u\pi^{2b-e} : c \le b < e\}) \subseteq C/2C$.
- *Upper inclusion and nesting:* Injectivity of $\overline{V}$ and $\ker(\overline{\operatorname{top}}_m|_{I_m}) \subseteq \overline{V}(I_{m-1})$ imply $F_h I_{m} \subseteq \overline{V}(F_h I_{m-1})$ for $m > h$, hence $D_{i,h} \subseteq D_{i-1,h} \subseteq \dots \subseteq D_{h+1,h} = \overline{\operatorname{top}}_h(I_h) = \operatorname{span}_{\mathbb{F}_{2^f}}\{1, \pi^2, \dots, \pi^{2c-2}\} \otimes O_h$.
- *Lower inclusion (`rounds/104/Degree.md:36`):* For any $0 \le h < i$, $0 \le a < \varphi_h$, and $w \in U$, take $x = \big(\prod_{m=h+1}^{i-1}\Phi_{2^m}(q)\big) q^a \sigma_i(\varphi^{-(i-h)}(w)) \in M_i(U)$. On ghost $r \in (h, i-1]$, $\Phi_{2^r}(\zeta_{2^r}) = 0$; on ghost $r \le h$, each $\Phi_{2^m}(\zeta_{2^r}) = 2$, so $F(x) = V^{i-1-h}(q^a \sigma_h(w)) \in M_{i-1}(U)$. Moreover $M_{i-1}(U) \cap 2M_{i-1}(C) = 2M_{i-1}(U)$ (by $C = U \oplus C_+$ and P1's $M_{i-1}(U) = M_{i-1}(C) \cap \prod_r (U \otimes O_r)$). Thus $(U/2U)\otimes O_h \subseteq D_{i,h}$, giving $0 \le b_{i,h} \le (c-1)\varphi_h$.
- *Bound (3) (`rounds/103/Orbit.md:45-63`):* With $h_{\mathrm{cod}} = \operatorname{codim}_{\mathbb{F}_{2^f}}(S)$, surjectivity of $\Psi_{k-1}$ gives $0 \le f c \varphi_k + L_{k-1} - L_k \le f h_{\mathrm{cod}} 2^{k-1}$. For $f(X) = X^e - 2\sum_{b=0}^{e-1} u_b X^b$, the terms of $f'(\pi) = e\pi^{e-1} - 2\sum_{b=1}^{e-1} b u_b \pi^{b-1}$ have pairwise distinct residues modulo $e$, so $d = v_\pi(f'(\pi)) = \min\big(e-1 + e\nu_2(e), \min_{1 \le b < e}(e + b - 1 + e v_2(b u_b))\big)$ even for non-rational $u_b \in U$. If $e$ is odd, $d = e - 1$ and $h_{\mathrm{cod}} = 0$, giving $L_k = fc 2^k = f(e - d/2)2^k$. If $e$ is even ($c = e/2$), $u_{\mathrm{even}}\pi^{2m}$ lies in List 1 mod $2$, so $h_{\mathrm{cod}} = (s-1)/2$ where $s$ is the least odd index with $u_s \in U^\times$ (or $e/2$ if none). Whenever $d < 3e/2$, the leading term $e-1+e\nu_2(e) \ge 2e-1 \ge 3e/2$ (even at $e=2$), all even-$b$ terms ($\ge 2e+1$), and all $2 \mid u_b$ terms ($\ge 2e$) are excluded, so $d = e + s - 1$ and $h_{\mathrm{cod}} = (d-e)/2$. Induction gives $2 L_k \ge f(2e-d)2^k$ for $e \le d < 3e/2$ (with equality at $d=e$), while for $d \ge 3e/2$ the top image alone gives $2 L_k \ge 2 f c \varphi_k \ge f(e/2)2^k \ge f(2e-d)2^k$. Summing $b_{i,h}$ over $h < i$ yields (3). $\square$

### 3.4 Projected Quotient, Simultaneous Directions, and Constant-Coefficient Subtraction (`rounds/104/Degree.md:45-69`)

Choose a split surjection $\Pi: U^n \twoheadrightarrow U^m$ ($m = n - r$) with kernel $L$. Its base change $\Pi_C: C^n \twoheadrightarrow C^m$ has kernel $L_C = L \otimes_U C = W_{K'} \cap C^n$. Denote ghostwise projection by $\widetilde{\Pi}: M_j(C)^n \to B_{\mathrm{full}} := \prod_{h=0}^j (C^m \otimes O_h)$, with image $Q = \widetilde{\Pi}(M_j(C)^n)$ and kernel $\ker \widetilde{\Pi} = M_j(C)^n \cap P_j(C) = T_j(C)$ (P1, `rounds/104/Degree.md:45`).

Filter $Q$ in descending ghost order: $Q_{\le h} = \{y \in Q : y_s = 0\text{ for all } s > h\}$, and let $R_h = \operatorname{proj}_h(Q_{\le h}) \subseteq C^m \otimes O_h$ and $U_h = R_h^{\mathrm{unr}} \subseteq U^m \otimes O_h \subseteq R_h$. Set $N_h = 2^{j-h}(C^m \otimes O_h)$.

**Proposition 3 (Projected length & unramified baseline; `local conditional deduction`).**
1. $N_h \subseteq R_h$ for all $0 \le h \le j$, and $H = \frac{1}{f} \sum_{h=0}^j \ell_{\mathbb{Z}_2}(R_h / N_h)$.
2. $U_h \cap N_h = 2^{j-h}(U^m \otimes O_h)$, $\frac{1}{f}\sum_{h=0}^j \ell_{\mathbb{Z}_2}((U_h + N_h)/N_h) = B$, and
$$H = B + \frac{1}{f} \sum_{h=0}^{j-1} \ell_{\mathbb{Z}_2}\big(R_h / (U_h + N_h)\big).$$

*Proof.* (1) Top surjectivity $M_h(C)^n \twoheadrightarrow C^n \otimes O_h$, surjectivity of $\Pi_C$, and applying $V^{j-h}$ give $N_h \subseteq R_h$ (note: only on each graded piece $R_h$, not as $\prod_h N_h \subseteq Q$; NC6). Exactness of $0 \to P_j(C)/T_j(C) \to A_{\mathrm{full}}/M_j(C)^n \to B_{\mathrm{full}}/Q \to 0$ (where $A_{\mathrm{full}} = \prod_h C^n \otimes O_h$ has colength $efnP$ over $M_j(C)^n$ by P1) and the graded pieces $\operatorname{gr}_h(B_{\mathrm{full}}/Q) \cong (C^m \otimes O_h)/R_h$ yield
$$E_j(C) = \ell_{\mathbb{Z}_2}(P_j/T_j) - efrP = efmP - \sum_{h=0}^j \ell_{\mathbb{Z}_2}\big((C^m \otimes O_h)/R_h\big) = \sum_{h=0}^j \ell_{\mathbb{Z}_2}(R_h / N_h),$$
using $\sum_{h=0}^j (j-h)efm\varphi_h = efmP$. Dividing by $f$ gives (1).
(2) The $U$-module decomposition $C = U \oplus C_+$ ($C_+ = \bigoplus_{b=1}^{e-1} U\pi^b$) splits $C^m \otimes O_h = (U^m \otimes O_h) \oplus (C_+^m \otimes O_h)$, so $U_h \cap N_h = U_h \cap 2^{j-h}(U^m \otimes O_h) = 2^{j-h}(U^m \otimes O_h)$. Hence $(U_h + N_h)/N_h \cong U_h / 2^{j-h}(U^m \otimes O_h)$, whose lengths sum to $f B$ by (1) applied to $U$. Since $R_j = C^m \otimes O_j = N_j$, additivity along $N_h \subseteq U_h + N_h \subseteq R_h$ gives (2). $\square$

**Proposition 4 (Simultaneous directions and constant-coefficient subtraction; `local conditional deduction`).**
$$H \ge B + \sum_{0 \le h < i \le j} g_{i-h}\big((c-1)\varphi_h - b_{i,h}\big) \ge B + (c-1)G - r\Big(c - e + \frac{d}{2}\Big)P. \tag{4}$$

*Proof.* Since $\Pi: U^n \twoheadrightarrow U^m$ splits with kernel $L$, $\ker(\overline{\Pi}: \mathbb{F}_{2^f}^n \to \mathbb{F}_{2^f}^m) = \overline{L} = V_0 \subseteq V_{a-1}$ for all $a \ge 1$. Hence $\dim \overline{\Pi}(V_a) - \dim \overline{\Pi}(V_{a-1}) = \dim V_a - \dim V_{a-1} = g_a$. Taking $a = 1, \dots, j$ sequentially, choose $v_{a,1}, \dots, v_{a,g_a} \in L$ so that $\bar{e}_{a,t} := \overline{\Pi}(\overline{\varphi}^a(\overline{v}_{a,t}))$ ($1 \le t \le g_a$) extend a basis of $\overline{\Pi}(V_{a-1})$ to $\overline{\Pi}(V_a)$. Then for each $0 \le h < j$, the union $\{\bar{e}_{a,t} : 1 \le a \le j-h,\, 1 \le t \le g_a\} \subseteq \mathbb{F}_{2^f}^m$ is **simultaneously $\mathbb{F}_{2^f}$-linearly independent**.

Fix $0 \le h < i \le j$ and set $a = i - h \ge 1$. Any $\bar{w} \in D_{i,h}$ is represented by $x_0 \in M_i(C)$ and $z \in M_h(C)$ with $\overline{\operatorname{top}}_h(z) = \bar{w}$ and $F(x_0) - V^{a-1}(z) = 2y$ ($y \in M_{i-1}(C)$). Setting $x = x_0 - V(y) \in M_i(C)$ gives the exact identity $F(x) = V^{a-1}(z)$ (`rounds/104/Degree.md:49-53`). Applying $\sigma_i$ entrywise to $v_{a,t} \in L$ produces $\sigma_i(v_{a,t}) \in M_i(U)^n$ with ghost $r$ equal to $\varphi^{i-r}(v_{a,t})$. Form $u = V^{j-i}(x \cdot \sigma_i(v_{a,t})) \in M_j(C)^n$:
- ghosts $r > i$ vanish by $V^{j-i}$;
- ghost $i$ is $2^{j-i} x_i v_{a,t} \in L_C \otimes O_i$, killed by $\Pi_C$;
- ghosts $r \in (h, i)$ vanish because $(Fx)_r = (V^{a-1}z)_r = 0$;
- ghost $h$ of $\widetilde{\Pi}(u)$ is $2^{j-i} \cdot 2^{a-1} \operatorname{top}_h(z) \Pi(\varphi^a(v_{a,t})) = 2^{j-h-1} \operatorname{top}_h(z) \Pi(\varphi^a(v_{a,t}))$.

Thus $\widetilde{\Pi}(u) \in Q_{\le h}$, so all such ghost-$h$ vectors generate a subgroup $S_h \subseteq R_h \cap 2^{j-h-1}(C^m \otimes O_h)$. Apply the $U$-linear projection $\operatorname{pr}_+: C^m \otimes O_h \to C_+^m \otimes O_h$ followed by division by $2^{j-h-1}$ and reduction mod $2$:
$$\Theta_h: S_h \xrightarrow{\operatorname{pr}_+} 2^{j-h-1}(C_+^m \otimes O_h) \twoheadrightarrow (C_+/2C_+)^m \otimes O_h.$$
Because $\operatorname{pr}_+(U_h) = 0$ and $\operatorname{pr}_+(N_h) \subseteq 2^{j-h}(C_+^m \otimes O_h)$, we have $S_h \cap (U_h + N_h) \subseteq \ker(\Theta_h)$, so $\ell_{\mathbb{Z}_2}(R_h/(U_h + N_h)) \ge \ell_{\mathbb{Z}_2}((S_h + U_h + N_h)/(U_h + N_h)) \ge \dim_{\mathbb{F}_2}(\operatorname{im}\Theta_h)$. Since $\Pi(\varphi^a(v_{a,t})) \in U^m$ commutes with $\operatorname{pr}_+$,
$$\operatorname{im}(\Theta_h) = \sum_{a=1}^{j-h} \sum_{t=1}^{g_a} \overline{\operatorname{pr}}_+(D_{h+a, h}) \cdot \bar{e}_{a,t} \subseteq \big((C_+/2C_+) \otimes O_h\big) \otimes_{\mathbb{F}_{2^f}} \mathbb{F}_{2^f}^m.$$
Simultaneous $\mathbb{F}_{2^f}$-independence of $\{\bar{e}_{a,t}\}$ decouples the sum into a direct sum. By Proposition 2(1), $\ker(\overline{\operatorname{pr}}_+|_{D_{i,h}}) = D_{i,h} \cap ((U/2U)\otimes O_h) = (U/2U)\otimes O_h$ of $\mathbb{F}_2$-dimension $f\varphi_h$, so $\dim_{\mathbb{F}_2}(\overline{\operatorname{pr}}_+(D_{i,h})) = f((c-1)\varphi_h - b_{i,h})$. Summing over $0 \le h < j$ in Proposition 3(2) gives the first inequality in (4). Reindexing by $a = i - h$ uses $\sum_{h=0}^{j-a} \varphi_h = 2^{j-a}$ to yield $(c-1)G$; charging $g_{i-h} b_{i,h} \le r b_{i,h}$ (since $g_{i-h} \le r$, $b_{i,h} \ge 0$) and summing (3) over $1 \le i \le j$ ($\sum_{i=1}^j 2^{i-1} = P$) yields the second inequality in (4). $\square$

### 3.5 Final Combination, Sharpness, and Global Consequence (`rounds/104/Degree.md:5-10,66-70`)

Since $c \ge 1$, substituting $G \ge 2B - rP + (r - g_j)$ from Proposition 1 into (4) gives
$$eB - H \le (e-1)B - (c-1)\big(2B - rP + (r - g_j)\big) + r\Big(c - e + \frac{d}{2}\Big)P = \frac{rdP}{2} + (2c - e - 1)(rP - B) - (c - 1)(r - g_j).$$
Since $2c - e - 1 \in \{-1, 0\} \le 0$, $rP - B \ge 0$, $c - 1 \ge 0$, and $r - g_j \ge 0$, we obtain $eB - H \le rdP/2$, proving (1') and hence (1) (`rounds/104/Degree.md:7-8`).

- **Sharpness (`rounds/104/Degree.md:10,70`; `rounds/103/Orbit.md:21-25,59`):** When $g_1 = \dots = g_j = r$, `Orbit.md` (1) gives $H = r\sum_{k=0}^{j-1} L_k/f$ and $B = rP$; when $e$ is odd ($d = e-1$) or $d = e$, $L_k = fc2^k$ with $2c = 2e - d$, giving $eB - H = rdP/2$ identically.
- **Global nonincrease (`rounds/104/Degree.md:10`; P3):** For a number field $F$ unramified above $2$ and any finite extension $F'/F$ and level $N \ge 1$, the change in $-h_2(W) - \frac{r}{2}\delta_F - \mathcal{E}_N(W/F)$ splits place-by-place: at $p \nmid N$ only the nonnegative discriminant charge enters; at odd $p^j \parallel N$, P3 (`IR71:246-250`) pays the drop because $\frac{1-p^{-j}}{p-1} \le \frac{1}{2}$ (allowing ramification at odd primes); at $v' \mid v \mid 2$ with $2^j \parallel N$, (1) leaves a net degree loss before place weight $\frac{e_{v'} f_{v'}}{[F':\mathbb{Q}]}$ of at least $\frac{r d_{v'} \log 2}{2 e_{v'} 2^j} \ge 0$.

---
