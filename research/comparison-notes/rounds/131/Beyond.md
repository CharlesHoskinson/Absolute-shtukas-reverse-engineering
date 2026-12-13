# Prime-square tails for p < e < 2p

[Guide](Studies.md) · [Finite checks](Beyond.py) · Conditional deduction pending independent review.

## 1. Exact Setup and First Failure of `Square.md` Beyond $e \le p$

Let $K/\mathbf Q_p$ be a finite extension with ring of integers $C$, maximal unramified subring $U$ ($K_0 = U[1/p]$, arithmetic Frobenius $\sigma$, residue field $k = U/pU \cong \mathbf F_{p^f}$), absolute ramification index $e$ satisfying **$p < e < 2p$**, and residue degree $f \ge 1$. Because $p < e < 2p$, we always have $\gcd(p, e) = 1$, so $K/K_0$ is tamely ramified.

Fix an arbitrary uniformizer $\pi$ of $C$ (normalized valuation $v_\pi(\pi) = 1$, $v_\pi(p) = e$, $v_p = v_\pi / e$). Its Eisenstein equation over $U$ has the general form
$$\pi^e = p\,\alpha, \qquad \alpha = \sum_{i=0}^{e-1} \alpha_i \pi^i \in C^\times, \qquad \alpha_0 \in U^\times,\ \alpha_i \in U.$$
For a $K$-subspace $W \subseteq K^n$ of rank $r \ge 1$ and corank $c = n - r \ge 1$, put $L = W \cap C^n$, $M_j = W_j(C)$, $O_i = \mathbf Z_p[q]/\Phi_{p^i}(q)$, $P_j(W) = \prod_{i=0}^j L \otimes O_i$, and $T_j(W) = M_j^n \cap P_j(W)$ (`72-qwitt-filtered-planes.md:7-29`). In an integral unit Grassmann chart (`72-qwitt-filtered-planes.md:41,105`),
$$L = \{(s, Ys) : s \in C^r\} \subseteq C^r \oplus C^c, \qquad Y = \sum_{i=0}^{e-1} \pi^i B_i \in M_{c \times r}(C)\ (B_i \in M_{c \times r}(U)),$$
with quotient projection $\Pi(a, b) = b - Ya \in K^c$ and $D_{\mathrm{lat}} = \Pi(C^n) = C^c$. Set $D := \sigma(B_0) - B_0 \in M_{c \times r}(U)$ and $s_f := \mathbf 1_{f=1}$. At prime-square level $j = 2$ (`72-qwitt-filtered-planes.md:45-50,119-131`),
$$E_2(W) = (p - 1)\delta_1(W) + \delta_2(W), \qquad \delta_a(W) = \ell_{\mathbf Z_p}\big(\Pi(Y_a)/C^c\big).$$

### First unsupported step of `rounds/121/Square.md` when $p < e < 2p$

The argument of `rounds/121/Square.md` breaks at **line 25**:
> "Every coefficient $\pi^{bp^l}/p^l$ for $b\ge 1, l\ge 1$ is integral since $p^l \ge le$. The other positions have integral inputs. Thus $g_0(\Lambda_i) = L_i + C^{r+c}$."

For $p < e < 2p$, the $(l=1, b=1)$ coefficient has $v_\pi(\pi^p / p) = p - e \in [-(p-1), -1] < 0$, so $g_0(\Lambda_i) \neq L_i + C^{r+c}$. This first failure invalidates four downstream claims of `Square.md`:
1. **`Square.md:27`** ($L_1 = U^{r+c} + p^{-1}\operatorname{graph}(\sigma A)$): misses the nonintegral tail $\frac{\pi^p}{p}\sigma(w_1)$ in $Y_1$.
2. **`Square.md:33-35`** ($y \le r + d$): already fails at $(p, e, f, r, c) = (2, 3, 1, 1, 1)$ where $r + d = 1$ yet $Y = (\pi)$ attains $(\delta_1, \delta_2) = (1, 3)$, i.e. $y = 3 > 1$ (NC-1).
3. **`Square.md:49`** ($f = 1$: "the second pole vanishes" and "constant slot vanishes", giving $y \le \min(r, (e-1)c)$): **both** fail for $p < e < 2p$: the constant slot $\frac{1}{p}k^c$ is already hit at $r = 1$ ($Y = (\pi)$ at $(2,3,1,1,1)$ gives $y = 3 = ec > (e-1)c = 2$), a **genuine $1/p^2$ second pole** already occurs at $f = 1$ on rank-$2$ planes whenever $e \ge p + 2$ (e.g. $(3,5,1,2,1)$ with $Y = (\pi,\pi^4)$ gives $-\frac{\pi^4}{9} \in \Pi(Y_2)\setminus p^{-1}C$, NC-11), and for $r > pc$ it pushes the simultaneous $(x=u(r))$ maximum $\max E_2/f$ above $(p-1)u(r) + ec$ (e.g. $(3,5,1,4,1)$ attains $(\delta_1,\delta_2)=(4,6)$ with $y = 6 > ec = 5$, NC-2).
4. **`Square.md:13,57-59`** ($f \ge 2$ second-pole onset $r > ec$): shifts down to $r > pc$; at $(p,e,f,r,c)=(2,3,2,3,1)$ ($r = ec = 3$), $(\delta_1,\delta_2) = (6, 8)$ attains $y = 4 > ec = 3$ (NC-3).

---

## 2. Exact Nonintegral-Tail Inventory and Elimination (Theorem A)

Take truncation parameter $c_{\mathrm{tr}} = 3$ in IR70 §3 (`72-qwitt-filtered-planes.md:133-161`). Starting from $\Lambda_0 = A$ (supported only at $l = 0$), two applications of $S$ only populate $l \in \{0, 1, 2\}$, so no generator is ever dropped in $a \le 2$ (zero truncation error, independent of IR55 Lemma 2). Every $z = (u; x_0, x_1, x_2) \in K_0^n \oplus (U^n)^{3(e-1)}$ has
$$g_0(u; x_0, x_1, x_2) = u + \sum_{b=1}^{e-1} \pi^b x_{0,b} + \sum_{b=1}^{e-1} \frac{\pi^{bp}}{p}\sigma(x_{1,b}) + \sum_{b=1}^{e-1} \frac{\pi^{bp^2}}{p^2}\sigma^2(x_{2,b}), \qquad S(u; x_0, x_1, x_2) = (p^{-1}\sigma u;\; 0,\; x_0,\; x_1).$$
Under the twisted $U$-action $\lambda \cdot (u; x_0, x_1, x_2) = (\lambda u;\; \lambda x_0,\; \sigma^{-1}(\lambda) x_1,\; \sigma^{-2}(\lambda) x_2)$, $g_0$ is $U$-linear, $A$ and $Z = g_0^{-1}(W)$ are $U$-stable, and $S$ is $\sigma$-semilinear. Hence $\Lambda_a$, $Y_a = g_0(\Lambda_a)$, and $\Pi(Y_a)/C^c$ are $U$-modules for all $a$, so $\delta_a = f \cdot \ell_U(\Pi(Y_a)/C^c) \in f\mathbf Z_{\ge 0}$. Write $x := \delta_1 / f$ and $y := \delta_2 / f$.

### Complete Valuation-Tail Table for $p < e < 2p$, $l \in \{0, 1, 2\}$, $1 \le b \le e - 1$

| Layer $(l, b)$ | Coefficient | $v_\pi = bp^l - le$ | $v_p = v_\pi / e$ | Role at $j = 2$ |
|---|---|---|---|---|
| $l = 0,\ 1 \le b < e$ | $\pi^b$ | $b \ge 1$ | $\in (0, 1)$ | Integral $U$-basis of $\pi C$ |
| $l = 1,\ b = 1$ | $\pi^p / p$ | $p - e \in [-(p-1), -1]$ | $\in (-1, 0)$ | **Always nonintegral**: produces $\mathbf v_1$ in $Y_1$ and decouples $w_0$ from $w_1$ in $Y_2$ |
| $l = 1,\ b = 2$ | $\pi^{2p} / p$ | $2p - e \in [1, p-1]$ | $\in (0, 1)$ | Integral; **boundary feedback** $v_\pi = 1 \iff e = 2p - 1$ ($\pi^{2p}/p \equiv \alpha_0 \pi \pmod{\pi^2 C}$) feeds into $d_1(w)$ |
| $l = 1,\ b \ge 3$ | $\pi^{bp} / p$ | $bp - e > p \ge 2$ | $> 0$ | Strictly in $\pi^2 C$ (zero mod $\pi^2 C$) |
| $l = 2,\ b = 1$ | $\pi^{p^2} / p^2$ | $p^2 - 2e$ | $> -1$ always | **Nonintegral iff $(p,e) \in \{(2,3),(3,5)\}$** ($v_\pi = -2, -1$); still $\subseteq p^{-1}C$ (never a $1/p^2$ pole!); $p\cdot(\pi^{p^2}/p^2)$ has $v_\pi = p^2 - e > 0$ (integral) |
| $l = 2,\ b \ge 2$ | $\pi^{bp^2} / p^2$ | $bp^2 - 2e \ge 2(p-1)^2 \ge 2$ | $> 0$ | Strictly in $\pi^2 C$ (zero mod $C$) |

### Theorem A (Exact Decomposition of $Y_1$ and $Y_2$ for ALL $r, c \ge 1$, $p < e < 2p$)

For any $w = (s, Ys) \in L$, write $w = \sum_{b=0}^{e-1} \pi^b w_b$ ($w_b = (s_b, y_b) \in U^r \oplus U^c$) and $\Psi(w) := \frac{\sigma(w_0)}{p} + \sum_{b=1}^{e-1}\frac{\pi^{bp}}{p}\sigma(w_b)$. Put $L_{\mathrm{ker}} := \{w \in L : \Pi(\Psi(w)) \in C^c\}$, and for $w \in L_{\mathrm{ker}}$ write $d(w) := -\Pi(\Psi(w)) = \sum_{i=0}^{e-1} \pi^i d_i(w) \in C^c$.

1. **Depth 1:** $Y_1 = C^n + \Psi(L)$, and $\Pi(Y_1)/C^c = \mathrm{im}(\Psi_1) \subseteq p^{-1}C^c/C^c$, where $\Psi_1(z_0, z_1) = \mathbf v_0(z_0) + \mathbf v_1(z_1)$ ($z_0 = \sigma(s_0), z_1 = \sigma(s_1) \in k^r$):
   $$\mathbf v_0(z_0) = \frac{1}{p}\!\left(D z_0 - \sum_{i=1}^{p-1}\pi^i B_i z_0 + \pi^p(\sigma(B_1) - B_p)z_0 - \sum_{i=p+1}^{e-1}\pi^i B_i z_0\right), \qquad \mathbf v_1(z_1) = \frac{\pi^p}{p}\!\left(D z_1 - \sum_{i=1}^{e-p-1}\pi^i B_i z_1\right).$$
2. **Depth 2:** $\Pi(Y_2)/C^c = \Pi(Y_1)/C^c + \mathrm{im}(\mathbf u_2) + \Pi(\Phi_2(L_{\mathrm{ker}}))/C^c$, where:
   - $S(pA)$ contributes only $C^n$ to both $g_0$ and $g_0 \circ S$;
   - $S(p S(L))$ contributes $\mathbf u_2(s_0) := \frac{1}{p}\Pi(\sigma^2(w_0)) \equiv \frac{1}{p}((\sigma^2 B_0 - B_0) - \sum_{i=1}^{e-1}\pi^i B_i)\sigma^2(s_0) \pmod{C^c}$, whose difference from $\mathbf v_0$ lies in the two-slot subspace $S_{0,p} := \frac{1}{p}k^c \oplus \frac{\pi^p}{p}k^c$:
     $$\mathbf v_0(z_0) - \mathbf u_2(\sigma^{-2}z_0) = \frac{1}{p}\big(-\sigma(D) + \pi^p \sigma(B_1)\big) z_0 \pmod{C^c};$$
   - Every $w \in L_{\mathrm{ker}}$ contributes
     $$\Pi(\Phi_2(w)) \equiv \frac{1}{p^2}\Pi(\sigma^2(w_0)) + \frac{\pi^{p^2}}{p^2}\Pi(\sigma^2(w_1)) + \frac{\sigma(d_0(w))}{p} + \frac{\pi^p}{p}\sigma(d_1(w)) \pmod{C^c}.$$
3. **Exact cancellation on $\pi^2 C^r \subseteq L_{\mathrm{ker}}$:** For every $2 \le j \le e-1$ and $s = \pi^j s_j$ ($s_j \in U^r$), one has $y_0 \equiv p\alpha_0 B_{e-j}s_j \pmod{p^2}$ and $d_0(w) \equiv -\sigma(\alpha_0)\sigma(B_{e-j})\sigma(s_j) \pmod p$, so $\frac{\sigma^2(y_0)}{p^2} + \frac{\sigma(d_0(w))}{p} \equiv 0 \pmod{C^c}$ identically. The sole survivor from $\pi^2 C^r$ occurs exclusively when **$e = 2p - 1$** at $j = 2$:
   $$\mathbf w_2(s_2) := \Pi(\Phi_2(\pi^2 s_2, \pi^2 Y s_2)) \equiv -\frac{\pi^p}{p}\sigma(\alpha_0)\sigma(D)\sigma^2(s_2) \pmod{C^c} \qquad (e = 2p - 1).$$
4. **Exact $s_1$-feedback formula on $\ker(\mathbf v_1)$:** For $w = (\pi s_1, \pi Y s_1)$ with $z_1 = \sigma(s_1) \in \ker(\mathbf v_1)$ (meaning $D z_1 = 0$ and $B_1 z_1 = \dots = B_{e-p-1} z_1 = 0$ mod $p$), $y_0 = p\alpha_0 B_{e-1} s_1$ again cancels its counterpart in $d_0(w)$. Because $d_0(w) \equiv -\sigma(\alpha_0)\sigma(B_{e-1})\sigma(s_1) + \alpha_0 B_{e-p}\sigma(s_1) \pmod p$ and $d_1(w) \equiv \alpha_1 B_{e-p}\sigma(s_1) + \alpha_0 B_{e-p+1}\sigma(s_1) - \delta_{e=2p-1}\alpha_0\sigma(B_1)\sigma(s_1) \pmod p$, applying $\sigma$ in $\frac{\sigma(d_0)}{p} + \frac{\pi^p}{p}\sigma(d_1)$ yields $\sigma^2(s_1) = \sigma(z_1)$ throughout:
   $$\mathbf w_1(s_1) := \Pi(\Phi_2(\pi s_1, \pi Y s_1)) \equiv \frac{\sigma(\alpha_0)\sigma(B_{e-p})\sigma^2(s_1)}{p} + \frac{\pi^p}{p}\Big(\sigma(\alpha_1)\sigma(B_{e-p})\sigma^2(s_1) + \sigma(\alpha_0)\sigma(B_{e-p+1})\sigma^2(s_1) - \delta_{e=2p-1}\sigma(\alpha_0)\sigma^2(B_1)\sigma^2(s_1)\Big) + \frac{\pi^{p^2}}{p^2}\big(D\sigma(z_1) - \sum_{i=1}^{e-1}\pi^i B_i\sigma(z_1)\big) \pmod{C^c}.$$
   Here the $b = 2$ feedback $-\delta_{e=2p-1}\frac{\pi^p}{p}\sigma(\alpha_0)\sigma^2(B_1)\sigma^2(s_1)$ is active for **every** $p \ge 2$ with $e = 2p - 1$ (for $r = 1, p \ge 3$ it vanishes only because $B_1 z_1 = 0 \implies B_1 = 0$, whereas at $r \ge 2, f \ge 2$ it survives: e.g. $(3, 5, 2, 2, 2)$ with $Y = \pi\begin{pmatrix}1 & t\\ t & t^2\end{pmatrix}$ raises $\delta_2$ from $6$ to $8$, NC-9). The last term ($\frac{\pi^{p^2}}{p^2}(\cdots)$, Term II) vanishes identically mod $C^c$ for all $(p,e) \notin \{(2,3),(3,5)\}$; at $(3,5)$ it reduces to $\frac{\pi^4}{3}\alpha_0 D\sigma(z_1)$ (vanishing if $f \le 2$); at $(2,3)$, since $\frac{\pi^4}{4} = \frac{\pi}{2}\alpha \equiv \frac{\pi}{2}\alpha_0 + \frac{\pi^2}{2}\alpha_1 \pmod C$, Term II reduces modulo $C^c$ to $\frac{\pi}{2}\alpha_0 D\sigma(z_1) + \frac{\pi^2}{2}\big(\alpha_1 D\sigma(z_1) - \alpha_0 B_1\sigma(z_1)\big)$ (verified on $(2, 3, 3, 2, 1)$ with $\alpha_1 = 1, B_1 = 0$, NC-10).

*Proof sketch:* By IR70 Lemma 4 (`72-qwitt-filtered-planes.md:161-199`), $\Lambda_1 = A + S(A \cap Z) + S(pA)$ and $\Lambda_2 = A + S(\Lambda_1 \cap Z) + S(p\Lambda_1)$. Every $z_v \in S(pA)$ has $g_0(z_v) \in C^n$; letting $a_v \in A$ satisfy $g_0(a_v) = g_0(z_v)$, the $\pi^0$-terms cancel in $g_0(S(z_v - a_v))$, the $\pi^p$-term shifts to $\frac{\pi^{p^2}}{p}C^n \subseteq \pi C^n$, and $\pi^{bp} \in pC$ ($b \ge 2$) shifts into $C^n$, so $z_v$ is absorbed into $A$ modulo $C^n$. Solving $g_0(a + S(w)) \in W$ in the chart $L = \{(s, Ys)\}$ yields $a = (t, Yt) + (0, d(w))$ with $t \in C^r$ arbitrary and $w \in L_{\mathrm{ker}}$. Applying $g_0 \circ S$, dropping all strictly integral $b \ge 2$ tails from the table above, and reducing $y_0, y_1 \bmod p^2$ via $\pi^e = p\alpha$ gives (1)–(4). $\square$

---

## 3. Exact Prime-Square Maximum for Rank One (Theorem B)

**Theorem B (Rank One, $r = 1$, ALL $p < e < 2p$, $f \ge 1$, $c \ge 1$, arbitrary $K/\mathbf Q_p$).**
For any rank-1 subspace $W \subset K^{1+c}$, $\Pi(Y_2) \subseteq p^{-1}C^c$ (no $1/p^2$ pole ever occurs in rank one), and the exact maxima $\max \delta_1 = f u_1$, $\max \delta_2 = f v_1$, and $\max E_2 = f((p-1)u_1 + v_1)$ hold independently and are **simultaneously attained** by a single explicit line:
$$u_1 = \begin{cases} 1 & f = 1 \text{ and } e = p + 1, \\ 2 & \text{otherwise,} \end{cases} \qquad v_1 = \begin{cases} 4 & e = 2p - 1,\ f \ge 2,\ \text{and NOT }(p = 2 \text{ and } (f = 2 \text{ or } c = 1)), \\ 3 & \text{otherwise.} \end{cases}$$

| Regime ($r = 1$, $p < e < 2p$) | $(u_1, v_1)$ | $\max E_2 / f$ | Explicit attaining chart $Y \in C^c$ ($\omega \in U$, $d_0 = \sigma\omega - \omega \in U^\times$) |
|---|---|---|---|
| (I) $f = 1,\ e = p + 1$ | $(1, 3)$ | $p + 2$ | $Y = (\pi, 0, \dots, 0)^T$ |
| (II) $f = 1,\ p + 2 \le e < 2p$ | $(2, 3)$ | $2p + 1$ | $Y = (\pi, 0, \dots, 0)^T$ |
| (III) $f \ge 2,\ p < e \le 2p - 2$ | $(2, 3)$ | $2p + 1$ | $Y = (\omega + \pi, 0, \dots, 0)^T$ |
| (IVa) $p = 2,\ e = 3,\ (f = 2 \text{ or } c = 1)$ | $(2, 3)$ | $5$ | $Y = (\omega + \pi, 0, \dots, 0)^T$ |
| (IVb) $p = 2,\ e = 3,\ f \ge 3 \text{ and } c \ge 2$ | $(2, 4)$ | $6$ | $Y = (\omega_1, \omega_2, 0, \dots, 0)^T$, $\sigma\omega_i - \omega_i$ $\mathbf F_2$-independent |
| (IVc) $e = 2p - 1,\ p \ge 3,\ f \ge 2$ (any $c \ge 1$) | $(2, 4)$ | $2p + 2$ | $Y = (\omega + \pi, 0, \dots, 0)^T$ |

**Proof.** For $r = 1$, $\Pi(Y_1)/C^c = \mathrm{span}_k\{\mathbf v_0, \mathbf v_1\}$. If $\mathbf v_1 \neq 0$, let $i_0 \in \{0, \dots, e-p-1\}$ be minimal with nonzero coefficient in $\mathbf v_1$; since $i_0 < p$, $\mathbf v_0$ has a nonzero $\pi^{i_0}/p$-slot where $\mathbf v_1$ vanishes, so $\mathbf v_0, \mathbf v_1$ are $k$-independent ($x = 2$). Thus $L_{\mathrm{ker}}$ has a complete trichotomy by $x \in \{0, 1, 2\}$:
- **Case A ($x = 2$):** $\mathbf v_1 \neq 0$ (impossible in Regime I since $D = 0$ and $e - p - 1 = 0$), so $L_{\mathrm{ker}} = pC + \pi^2 C$. By Theorem A(2)–(3), $\Pi(Y_2)/C^c = \mathrm{span}_k\{\mathbf v_0, \mathbf v_1, \mathbf u_2\}$ if $e \le 2p-2$ or $f = 1$ (hence $y \le 3$), and $\mathrm{span}_k\{\mathbf v_0, \mathbf v_1, \mathbf u_2, \mathbf w_2\}$ if $e = 2p-1, f \ge 2$ (hence $y \le 4$). In Regime IVa ($p = 2, e = 3$ with $f = 2$ or $c = 1$), $\mathbf v_1 = \frac{\pi^2}{2} D \neq 0$ and $\mathbf w_2 = -\frac{\pi^2}{2}\sigma(\alpha_0)\sigma(D)$; either $c = 1$ (scalars in $k$) or $f = 2$ ($\sigma(D) = -D$), so $\mathbf w_2 \in k \cdot \mathbf v_1$ identically, forcing $y \le 3$.
- **Case B ($x = 1$):** $\mathbf v_1 = 0$ and $\mathbf v_0 \neq 0$, so $D \equiv 0$, $B_1 \equiv \dots \equiv B_{e-p-1} \equiv 0 \pmod p$, and $L_{\mathrm{ker}} = pC + \pi C$. By Theorem A(3)–(4), $\mathbf w_2 = 0$ and $\Pi(Y_2)/C^c = \mathrm{span}_k\{\mathbf v_0, \mathbf u_2, \mathbf w_1\} \subseteq p^{-1}C^c/C^c$, giving $y \le 3$ (and if $e \ge p+2$, $B_1 \equiv 0 \implies \mathbf u_2 = \mathbf v_0 \implies y \le 2$).
- **Case C ($x = 0$):** $Y \in \mathbf Z_p^c + p C^c$. Shifting by the constant tuple $Y^{(0)} \in \mathbf Z_p^c$ (`72-qwitt-filtered-planes.md:103`) reduces to $Y = p\tilde Y$. Direct evaluation gives $\mathbf v_0 = \mathbf v_1 = \mathbf u_2 = 0$, $d_0(w) \equiv (\tilde B_0 - \sigma \tilde B_0)\sigma(s_0)$, $d_1(w) \equiv \tilde B_1\sigma(s_0) \pmod p$, and $\Pi(\Phi_2(w)) \equiv \mathbf v_0(\tilde Y)\sigma^2(s_0) \pmod{C^c}$ (all $s_1, \dots, s_{e-1}$ vanish), so $y \le 1$.

In all three cases $x \le u_1$ and $y \le v_1$. Attainment for each witness in the table follows by direct determinant check:
- Regime I ($Y = \pi e_1$): $\mathbf v_0 = -\frac{\pi}{p} + \frac{\pi^p}{p}$, $\mathbf v_0 - \mathbf u_2 = \frac{\pi^p}{p}$, $\mathbf w_1 = \frac{\alpha_0}{p} + \frac{\pi^p}{p}(\cdots)$ have distinct valuations $-e < -p < -1$, giving $(1, 3)$.
- Regime II ($Y = \pi e_1$): $\mathbf v_0 = -\frac{\pi}{p} + \frac{\pi^p}{p}$, $\mathbf v_0 - \mathbf u_2 = \frac{\pi^p}{p}$, $\mathbf v_1 = -\frac{\pi^{p+1}}{p}$ (nonzero since $p+1 < e$) have distinct $\pi$-valuations $1 - e < p - e < p + 1 - e < 0$, giving $(2, 3)$.
- Regimes III & IVa ($Y = (\omega + \pi)e_1$): on slots $(\pi^0, \pi^1, \pi^p)$, columns $(\mathbf v_0, \mathbf v_0 - \mathbf u_2, \mathbf v_1)$ have determinant $-d_0\sigma(d_0) \neq 0$, giving $(2, 3)$.
- Regime IVc ($Y = (\omega + \pi)e_1$, $p \ge 3, e = 2p-1$): on slots $(\pi^0, \pi^1, \pi^p, \pi^{p+1})$, columns $(\mathbf v_0, \mathbf v_0 - \mathbf u_2, \mathbf v_1, \mathbf w_2)$ form a block-lower-triangular matrix with determinant $\sigma(\alpha_0)\sigma(d_0)^2 \neq 0$, giving $(2, 4)$.
- Regime IVb ($Y = (\omega_1, \omega_2, 0, \dots)^T$, $p = 2, e = 3, f \ge 3, c \ge 2$): $D$ and $\sigma(D)$ are $k$-independent (since $\dim_{\mathbf F_2}\ker\mathrm{Tr}_{k/\mathbf F_2} = f - 1 \ge 2$), so $(\mathbf v_0, \mathbf v_0 - \mathbf u_2)$ span 2 dimensions in $\frac{1}{2}k^c$ and $(\mathbf v_1, \mathbf w_2)$ span 2 dimensions in $\frac{\pi^2}{2}k^c$, giving $(2, 4)$. $\square$

**Corollary (Rank-1 Fixed-Coordinate $\alpha$-Invariance).** In rank $r = 1$, not only is $\max E_2(W)$ independent of the Eisenstein relation $\alpha$, but for every fixed coordinate tuple $(B_0, \dots, B_{e-1})$, $(\delta_1, \delta_2)$ is independent of $\alpha$: in Cases A and C, $\alpha$ enters at most as a nonzero scalar $\sigma(\alpha_0)$ on $\mathbf w_2$; in Case B, if $B_{e-p} \neq 0$ then $\mathbf w_1$ is the unique vector with nonzero $\pi^0/p$-slot, while if $B_{e-p} = 0$ then $\alpha_1 B_{e-p} = 0$ and $\mathbf w_1$ only scales by $\sigma(\alpha_0)$. (By contrast, the actual subspace $\Pi(Y_2)/C^c \subset p^{-1}C^c/C^c$ *does* depend on $\alpha_0, \alpha_1$, which becomes visible in $\delta_2$ at $r \ge 2$ in §5.)

---

## 4. General Rank $r \ge 1$: Exact Large-Rank Maximum and Universal Bracket (Theorem C)

For arbitrary $(r, c)$ and $p < e < 2p$, set (`rounds/113/FixedRanks.md:5-7`):
$$u(r) := \min(r, pc) + \min\big(r,\; (e - s_f - p)c\big), \qquad t := \begin{cases} (e - p - 1)c & f = 1, \\ (e - 1)c & f = 2, \\ ec & f \ge 3. \end{cases}$$
Filter $\Pi(Y_2)/C^c$ by the first layer $\mathcal F_1 := (\Pi(Y_2) \cap p^{-1}C^c)/C^c$ and the second pole $\mathcal F_2 := (\Pi(Y_2) + p^{-1}C^c)/p^{-1}C^c$, so $y = \dim_k \mathcal F_1 + \dim_k \mathcal F_2$.

By Theorem A, every non-$\frac{1}{p^2}\Pi(\sigma^2 w_0)$ term lies in $p^{-1}C^c$ (even Term II at $(2,3),(3,5)$ has $v_\pi \ge -2 > -e$). Hence $\mathcal F_2$ is the image of $K_0 := \mathrm{proj}_{z_0}(\ker \Psi_1)$ under $z_0 \mapsto \frac{1}{p^2}(D\sigma z_0 - \sum_{i=1}^{e-1}\pi^i B_i\sigma z_0) \bmod p^{-1}C^c$. Since $\mathbf v_1$ vanishes on slots $0, \dots, p-1$ (and on slot $p$ if $f = 1$), every $z_0 \in K_0$ satisfies $D z_0 = B_1 z_0 = \dots = B_{p-1} z_0 = 0$ (and $B_p z_0 = 0$ if $f = 1$). Putting $r_1 := \dim_k \mathrm{im}(\mathbf v_1) \le \min(r, (e - s_f - p)c)$, rank-nullity on $\ker\Psi_1 \to K_0$ gives
$$\dim_k K_0 = (2r - x) - (r - r_1) = r - x + r_1, \qquad \dim_k \mathcal F_2 \le \min(r - x + r_1,\; t).$$
(At $f = 1$, $\sigma = \mathrm{id}$ forces $\dim_k \mathcal F_2 = \dim_k(\mathrm{im}\,\mathbf v_0 \cap \mathrm{im}\,\mathbf v_1) \le (e-p-1)c$, yielding three distinct thresholds: (i) a genuine $1/p^2$ pole ($\mathcal F_2 \neq 0$) exists on *some* rank-$r$ plane **iff $e \ge p + 2$ and $r \ge 2$**—for $r = 1$, $\mathrm{im}\,\mathbf v_0 \cap \mathrm{im}\,\mathbf v_1 = 0$ by Theorem B, whereas for $e \ge p + 2, r \ge 2$ the columns $(\pi e_1, \pi^{p+1} e_1, 0, \dots)$ with $s = (-\pi, 1, 0, \dots)^T \in L_{\mathrm{ker}}$ yield $-\frac{\pi^{p+1}}{p^2} e_1 \notin p^{-1}C^c$, e.g. $(3,5,1,2,1)$ with $r = 2 < pc = 3$ giving $(\delta_1,\delta_2)=(2,4)$ and $-\frac{\pi^4}{9}$ pole, NC-11; (ii) unrestricted $\max \delta_2/f > ec$ can already occur at $r = pc$ at sub-maximal $x < u(r)$—e.g. $(3,5,1,3,1)$ with $Y = (\pi,\pi^2,\pi^4)$ gives $(\delta_1,\delta_2) = (3,6)$ with $y = 6 > ec = 5$ and $E_2 = 12 < 13 = \max E_2$; (iii) simultaneous $(x = u(r),\, y > ec)$ and $\max E_2/f > (p-1)u(r) + ec$ hold **iff $e \ge p + 2$ and $r > pc$**, by Theorem C below.)

**Theorem C (Large-Rank Exact Formula and Universal Upper Bound for $p < e < 2p$).**
1. **Universal Upper Bound (ALL $r \ge 1, c \ge 1$):**
   $$\frac{E_2(W)}{f} \le (p - 1)u(r) + V_{\mathrm{up}}(p, e, f, r, c),$$
   where $V_{\mathrm{up}} = v_1$ for $r = 1$ (Theorem B), $V_{\mathrm{up}} = ec + \min(r - pc, t)$ for $r \ge pc$, and for $1 < r < pc$,
   $$V_{\mathrm{up}} = \min\!\Big(ec,\; u(r) + s_{\mathrm{ext}},\; 2r + \min(r, (2-s_f)c) + \mathbf 1_{\{e=2p-1, f \ge 2\}}\min(r, c)\Big),$$
   with $s_{\mathrm{ext}} := \big(2 + \mathbf 1_{\{(p,e)\in\{(2,3),(3,5)\},\, f \ge 3\}}\big)c$.
2. **Exact Sharpness for ALL $r \ge pc$:** For every $r \ge pc$, every $c \ge 1$, every $p < e < 2p$, every $f \ge 1$, and every local field $K/\mathbf Q_p$,
   $$\max_{r \ge pc} E_2(W) = f\Big((p - 1)(e - s_f)c + ec + \min(r - pc,\; t)\Big),$$
   attained simultaneously with $(\delta_1/f, \delta_2/f) = ((e - s_f)c,\; ec + \min(r - pc, t))$.

**Proof.** For $r \ge pc$, $r_1 \le (e - s_f - p)c = u(r) - pc$, so $r - x + r_1 \le (r - pc) + (u(r) - x)$ and $\dim_k \mathcal F_2 \le \min(r - pc, t) + (u(r) - x)$. With $\dim_k \mathcal F_1 \le ec$ and $p \ge 2$,
$$(p - 1)x + y \le (p - 1)u(r) + ec + \min(r - pc, t) - (p - 2)(u(r) - x) \le (p - 1)u(r) + ec + \min(r - pc, t).$$
For $1 < r < pc$: (i) $r_1 \le u(r) - r$ gives $r - x + r_1 \le u(r) - x$, yielding $(p - 1)x + y \le (p - 1)u(r) + ec$; (ii) let $S_{\mathrm{ext}} \subseteq p^{-1}C^c/C^c$ be $S_{0,p}$ plus the Term-II slot ($\frac{\pi^4}{3}k^c$ at $(3,5)$, $\frac{\pi}{2}k^c$ at $(2,3)$ when $f \ge 3$), of dimension $s_{\mathrm{ext}}$, and $M_0 := \Pi(Y_1) + S_{\mathrm{ext}} + C^c$; since $p \cdot \Pi(Y_2) \subseteq \Pi(S(pS(L))) + C^c \subseteq M_0$ and all $z_0 = 0$ elements of $L_{\mathrm{ker}}$ land in $M_0$, $\ell_U(\Pi(Y_2)/M_0) \le \dim_k K_0 \le u(r) - x$, giving $(p-1)x + y \le (p-1)u(r) + u(r) + s_{\mathrm{ext}}$; (iii) putting $M_1 := \Pi(Y_1) + \Pi(S(pS(L))) + \mathrm{im}(\mathbf w_2) + C^c$, $p \cdot \Pi(Y_2) \subseteq M_1$ gives $\ell_U(\Pi(Y_2)/M_1) \le \dim_k \ker(\Psi_1) = 2r - x$, so $y \le x + \min(r, (2-s_f)c) + \mathbf 1_{\{e=2p-1,f\ge 2\}}\min(r, c) + (2r - x)$.

For attainment at $r \ge pc$:
- **$f = 1$:** Put the first $pc$ columns as $\pi^i e_j$ ($1 \le i \le p$, $1 \le j \le c$). Their $\mathbf v_0, \mathbf v_1$ span slots $\pi^1/p, \dots, \pi^{e-1}/p$ ($x = (e-1)c$), while column $\pi^{e-p} e_j \in \ker(\mathbf v_1)$ feeds $\mathbf w_1 = \frac{\alpha_0}{p} e_j + \frac{\pi^p}{p}\alpha_1 e_j$ into slot $\pi^0/p$, filling all of $\mathcal F_1$ ($\dim_k \mathcal F_1 = ec$). Adding $\min(r - pc, (e-p-1)c)$ columns $\pi^{p+i} e_j$ ($1 \le i \le e-p-1$) pairs each with $-\pi \cdot (\text{col }\pi^i e_j)$ in $\ker(\Psi_1)$, producing independent second poles $-\frac{\pi^{p+i}}{p^2} e_j \in \mathcal F_2$.
- **$f \ge 2$:** Put the first $pc$ columns as $\omega e_j$ ($1 \le j \le c$, $d_0 = \sigma\omega - \omega \in U^\times$) and $\pi^i e_j$ ($1 \le i \le p-1$, $1 \le j \le c$); their $\mathbf v_0, \mathbf v_1$ already fill all of $p^{-1}C^c/C^c$ ($x = \dim_k \mathcal F_1 = ec$). Add up to $t$ columns in three blocks: (A) $\pi^{p+i} e_j$ ($0 \le i \le e-p-1$), cancelling $\mathbf v_1$ to produce $-\frac{\pi^{p+i}}{p^2} e_j$; (B) $\lambda \pi^i e_j$ ($1 \le i \le p-1$, $\bar\lambda \in k \setminus \mathbf F_p$), cancelling $\mathbf v_0$ (plus $\mathbf v_1$ on slot $\pi^p/p$ at $i=1$) to produce $-\frac{\pi^i}{p^2}(\sigma\lambda - \lambda)e_j$; (C, $f \ge 3$ only) $\omega' e_j$ with $\sigma\omega' - \omega'$ $\mathbf F_p$-independent of $d_0$, producing $\frac{1}{p^2}(\sigma\lambda - \lambda)d_0 e_j$ in slot $\pi^0/p^2$. $\square$

*(Remark: when $p = 2, c = 1$, $pc = 2$ leaves no middle rank $1 < r < pc$, so Theorems B and C are exact for all $r \ge 1$. For $p = 3, c = 1, r = 2$ ($1 < r < pc = 3$), explicit witnesses attain $(u(2), ec)$ in every case: $(\pi,\pi^2)$ for $f=1, e\in\{4,5\}$; $(\omega+\pi,\pi^2)$ for $f\ge 2, e=4$; and $(\omega+\pi^2,\pi)$ for $f\ge 2, e=5$—making Theorems B and C exact for all $r \ge 1$ at $p=3, c=1$ as well. Likewise, explicit witnesses in `Beyond.py` (`middle_rank_witnesses`) attain $V_{\mathrm{up}}$ for $(5,1,6)$ and $(5,2,9)$ at $c=1, r \in \{2,3,4\}$: $(\pi,\dots,\pi^r)$ for $(5,1,6)$, and $(\omega+\pi,\pi^2)$, $(\omega+\pi,\pi^2,\pi^3)$, $(\omega+\pi^4,\pi,\pi^2,\pi^3)$ for $(5,2,9)$. For general $1 < r < pc$, the exact determination between $V_{\mathrm{lo}}$ and $V_{\mathrm{up}}$ remains open.)*

---

## 5. Arbitrary Uniformizers $\pi' = u\pi$: Invariance vs Fixed-Coordinate Sensitivity

Because $p \nmid e$, Hensel's lemma gives a binomial uniformizer $\pi_{\mathrm{bin}}^e = p[\bar\alpha_0]$ in every extension $K/K_0$ ($p < e < 2p$), and isomorphism classes of $K/K_0$ are classified by $[\bar\alpha_0] \in k^\times / (k^\times)^e$ (size $\gcd(e, p^f - 1)$). Under an arbitrary uniformizer change $\pi' = u_0 \pi (1 + \gamma \pi + O(\pi^2))$ ($u_0 \in U^\times, \gamma \in U$):
- **Strictly uniformizer-invariant:** $M_j = W_j(C)$, $Y_a$, $\delta_1(W)$, $\delta_2(W)$, $E_2(W)$ for a fixed intrinsic plane $W \subset K^n$, and all maxima in Theorems B and C (which depend only on $(p, e, f, r, c)$, even across non-isomorphic fields such as $\pi^4 = 3$ vs $\pi^4 = -3$ over $\mathbf Q_3$ or $\pi^3 = 2$ vs $\pi^3 = 2\omega$ over $\mathbf Q_2(\zeta_3)$).
- **Uniformizer-dependent terms & exact covariance:** $\alpha'_0 \equiv u_0^e \alpha_0$, $\alpha'_1 \equiv u_0^{e-1}(\alpha_1 + e\gamma\alpha_0) \pmod p$ (since $p \nmid e$, any $\gamma \not\equiv 0 \pmod p$ creates a genuine non-binomial twist $\alpha'_1$). On $B_1 = \dots = B_{m-1} = 0$ ($m = e - p$), $B'_m \equiv u_0^{-m} B_m$ and $B'_{m+1} \equiv u_0^{-(m+1)}(B_{m+1} - m\gamma B_m) \pmod p$, so the twist shifts cancel modulo $p$ via $e - (e - p) = p \equiv 0$:
  $$\alpha'_1 B'_{e-p} + \alpha'_0 B'_{e-p+1} \equiv u_0^{p-1}\big(\alpha_1 B_{e-p} + \alpha_0 B_{e-p+1}\big) \pmod p,$$
  so every term of $\mathbf w_1(s_1)$ scales uniformly by $\sigma^2(u_0) = u_0^{p^2}$ (matching $s' = \pi' s_1 \equiv u_0 \pi s_1 \pmod{\pi^2 C^r}$, where the $\pi^2$-shift contributes $\mathbf w_2(u_0\gamma s_1) \propto \sigma(D)\sigma^2(s_1) = \sigma(D z_1) = 0$):
  - $B_{e-p}$ and $B_{e-p+1}$ terms: exponents $ep - (e-p)p = p^2$ and $p + (p-1)p = p^2$;
  - $b = 2$ feedback for **all** $e = 2p - 1$: $(\pi')^p/p \equiv u_0^p \pi^p/p \pmod C$ (zero $\gamma$-shift since $p\gamma\pi^{p+1}/p \in C$), giving exponent $p + ep - p^2 = p + (2p-1)p - p^2 = p^2$;
  - Term II at $(3,5)$: exponent $4 + 5 = 9 = 3^2$;
  - Term II at $(2,3)$: $\frac{\pi'}{2} = \frac{u_0\pi + u_0\gamma\pi^2}{2}$ and $\alpha'_1 \equiv u_0^2(\alpha_1 + 3\gamma\alpha_0) \equiv u_0^2(\alpha_1 + \gamma\alpha_0) \pmod 2$, so the two $\gamma\alpha_0 \frac{\pi^2}{2} D\sigma(z_1)$ shifts cancel via $(1 + e)\gamma = 4\gamma \equiv 0 \pmod 2$ (requiring the $+\frac{\pi^2}{2}\alpha_1 D\sigma(z_1)$ term!), leaving overall scaling $u_0^{1+3} = u_0^4 = \sigma^2(u_0)$.
  Similarly $\mathbf w_2(s_2)$ scales by $\sigma^2(u_0^2)$.
- **Explicit counterexamples when coordinates $(B_i)$ are frozen or $\alpha_1$ is dropped (rank $r = 2$):**
  1. **EX1 (Non-binomial twist $\alpha_1$ sensitivity):** $p = 3, f = 2, e = 5, r = 2, c = 1$, $Y = (\pi^2,\; 3t)$. For $\pi^5 = 3$, $(\delta_1, \delta_2) = (2, 4)$ ($E_2 = 8$); for $\pi^5 = 3(1 + \pi)$, $(\delta_1, \delta_2) = (2, 6)$ ($E_2 = 10$). Passing to $\pi' = \pi(1+\pi)$ on $\pi^5 = 3$ produces $(\pi')^5 = 3(1 + 2\pi' + 2(\pi')^2 + \dots)$; rewriting $Y$ in the $\pi'$-basis preserves $(2, 4)$ under the true Eisenstein relation, whereas naively setting $\alpha'_1 = 0$ gives $(2, 6)$ (NC-6).
  2. **EX2 (Pure-unit $\alpha_0$ sensitivity via $l = 2, b = 1$ tail $\pi^4/4$):** $p = 2, f = 3, e = 3, r = 2, c = 2$, $Y = \begin{pmatrix} t\pi & 2(t+t^2) \\ t^2\pi & 2t \end{pmatrix}$ ($t^3 + t + 1 = 0$ mod 2). For $\pi^3 = 2$ ($\alpha_0 = 1$), $(\delta_1, \delta_2) = (3, 9)$ ($E_2 = 12$); for $\pi^3 = 2t$ ($\alpha_0 = t$, the *same* field via pure unit scaling $\pi' = t^5 \pi$), the frozen coordinate tuple gives $(3, 12)$ ($E_2 = 15$, NC-7), while transforming $Y$ by $\pi = t^{-5}\pi'$ preserves $(3, 9)$.
