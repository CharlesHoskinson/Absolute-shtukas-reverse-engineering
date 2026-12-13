# Dyadic Degree Change Over Ramified Bases With Tame Relative Extensions

## 1. Question, Definitions, and Citations

We audit whether the unramified dyadic base hypothesis ($e_0 = 1$) in the half-different inequality of `rounds/104/Degree.md:5-10` (eq. (1)) can be removed for a ramified dyadic base $K/\mathbb{Q}_2$ ($e_0 \ge 2$, arbitrary residue degree $f_0 \ge 1$) with a **tame relative extension** $L/K$ (odd relative ramification index $b = e_{L/K}$), or whether a concrete counterexample occurs.

Fix $p = 2$. Following `brox/6259b957/research/independent/73-absolute-planes.md:9-19` (IR71 eq. (1)) and `brox/main/manuscript/47-higher-ramified-qwitt.md:7-27` (HQ1):

- Let $K/\mathbb{Q}_2$ be a finite extension with integer ring $C_0 = \mathcal{O}_K$, maximal unramified subring $U \subseteq C_0$, absolute ramification index $e_0 \ge 1$, residue degree $f_0 \ge 1$, uniformizer $\varpi_0$, and Eisenstein relation $\varpi_0^{e_0} = 2 u_0(\varpi_0)$ with $u_0 \in C_0^\times$ (`73a-qwitt-different.md:9-14`).
- Let $O_h = \mathbb{Z}_2[q]/(\Phi_{2^h}(q))$ of $\mathbb{Z}_2$-rank $\varphi_h$ ($\varphi_0 = 1$, $\varphi_h = 2^{h-1}$ for $h \ge 1$), and let $M_j(C_0) \subseteq \prod_{h=0}^j (C_0 \otimes_{\mathbb{Z}_2} O_h)$ be the truncated $q$-Witt ghost order, with forgetful Frobenius $F: M_j(C_0) \to M_{j-1}(C_0)$ (dropping ghost $j$), Verschiebung $V: M_{j-1}(C_0) \to M_j(C_0)$ (multiplying ghosts $h < j$ by $2$ and appending $0$ at ghost $j$), and Teichmüller lift $\tau_k(x)$ having $h$-th ghost $x^{2^{k-h}}$ (`47-higher-ramified-qwitt.md:11-25`, `73-absolute-planes.md:87`).
- For a rank-$r$ subspace $W \subset K^n$ ($m = n - r$), put $L_0 = W \cap C_0^n$, $P_j(C_0) = \prod_{h=0}^j (L_0 \otimes O_h)$, $T_j(C_0) = P_j(C_0) \cap M_j(C_0)^n$, and $A_i(C_0) = \operatorname{top}_i(T_i(C_0)) \subseteq L_0 \otimes O_i$. By `73-absolute-planes.md:79-83` (IR71 eq. (6)):
  $$E_j(K, W) = \sum_{i=1}^j d_i(K, W), \qquad d_i(K, W) = \ell_{\mathbb{Z}_2}\big((L_0 \otimes O_i) / A_i(C_0)\big).$$
- For a finite extension $L/K$ with $C' = \mathcal{O}_L$, $e' = e_0 e_{L/K}$, $f' = f_0 f_{L/K}$, and relative different $\mathfrak{D}_{L/K}$ of normalized $2$-adic valuation $v_2(\mathfrak{D}_{L/K}) = d_{\mathrm{rel}} / e'$ ($v_2(2) = 1$), define the normalized dyadic index drop
  $$\Delta_j(L/K, W) := \frac{E_j(K, W)}{e_0 f_0 2^j} - \frac{E_j(L, W)}{e' f' 2^j}.$$
  The general trace bound (`73-absolute-planes.md:244-250`, IR71 Theorem 3, eq. (18)) proves $0 \le \Delta_j(L/K, W) \le r(1 - 2^{-j}) v_2(\mathfrak{D}_{L/K})$ with no unramified assumption on $K$. The target half-different bound (`rounds/104/Degree.md:5-8`, eq. (1), left open for ramified bases in `rounds/104/Status.md:3`) is:
  $$0 \le \Delta_j(L/K, W) \le \frac{1}{2}(1 - 2^{-j}) r\, v_2(\mathfrak{D}_{L/K}). \tag{R1}$$

**Summary of findings.** We give a self-contained local conditional proof (independent of `Degree.md`'s unramified reduction) that **(R1) holds for all ramified dyadic bases $K/\mathbb{Q}_2$, all tame relative extensions $L/K$, and all rank-$r$ planes $W \subset K^n$ at depths $j = 1$ and $j = 2$** (Corollary E), with exact sharpness attained on ramified bases at both depths (Witnesses S1–S3). For all depths $j \ge 1$ we prove the exact $\mathbb{Z}/b\mathbb{Z}$-slice decomposition (Theorem A), bitwise monotonicity and exact kernel formula (Theorem B), the modular cyclotomic ring lemma (Theorem C), and both boundary single-bit flip bounds $s = 1$ and $s = j$ (Theorem D). For $j \ge 3$, we isolate the **first unsupported step**: intermediate single-bit carry flips $1 < s < j$, reduced to Claim $(\star)$ below. Across all exact direct-ghost checks up to $j = 4$ we find **0 counterexamples** to (R1) or Claim $(\star)$, while disproving three natural stronger proof shortcuts by explicit counterexamples (CE1–CE3). No global P0 conclusion (`brox/main/MASTER_PLAN.md:7-24,97`) is claimed.

---

## 2. Reduction to Totally Tamely Ramified Radical Extensions

Let $K_{\mathrm{unr}} \subseteq L$ be the maximal unramified subextension of $L/K$. Then $v_2(\mathfrak{D}_{K_{\mathrm{unr}}/K}) = 0$, so IR71 Theorem 3 (`73-absolute-planes.md:244-250`, eq. (18)) forces $E_j(K_{\mathrm{unr}}, W)/(e_0 f' 2^j) = E_j(K, W)/(e_0 f_0 2^j)$, while $v_2(\mathfrak{D}_{L/K_{\mathrm{unr}}}) = v_2(\mathfrak{D}_{L/K})$. Replacing $K$ by $K_{\mathrm{unr}}$, we may assume $L/K$ is totally tamely ramified of odd degree $b = e_{L/K} \ge 1$ ($f' = f_0$, $e' = b e_0$).

Pick any uniformizer $\pi_1$ of $C' = \mathcal{O}_L$ and write $\pi_1^b = \varpi_0 u$ with $u \in (C')^\times$. Since $L/K$ is totally ramified, the residue fields agree ($\kappa_{C'} = \kappa_{C_0}$), so we can factor $u = v u_1$ with $v \in C_0^\times$ (a lift of $u \bmod \pi_1 C'$) and $u_1 \in 1 + \pi_1 C'$. Because $2 \nmid b$, Hensel's lemma in the complete discrete valuation ring $C'$ gives $u_1 = w^b$ for a unique $w \in 1 + \pi_1 C'$. Setting $\pi := \pi_1 w^{-1}$ (still a uniformizer of $C'$) yields $\pi^b = \varpi_0 v$; replacing the base uniformizer $\varpi_0$ by $\varpi_0 v \in \varpi_0 C_0^\times$, we obtain $C' = C_0[\pi]$ with $\pi^b = \varpi_0$, Eisenstein derivative $b \pi^{b-1}$, $\mathfrak{D}_{L/K} = (\pi^{b-1})$, and $v_2(\mathfrak{D}_{L/K}) = (b - 1)/(b e_0)$.

---

## 3. Exact $\mathbb{Z}/b\mathbb{Z}$-Slice Decomposition and Single-Bit Reduction (All $j \ge 1$)

### Theorem A ($\mathbb{Z}/b\mathbb{Z}$-slice decomposition)
*Let $C' = C_0[\pi]$ with $\pi^b = \varpi_0$ ($b$ odd). For $\lambda \in \{0, \dots, b - 1\}$ and $0 \le h \le j$, set $r(\lambda, h) := (\lambda \cdot 2^{j-h}) \bmod b \in \{0, \dots, b - 1\}$ and $c_s(\lambda) := \lfloor 2 r(\lambda, s) / b \rfloor \in \{0, 1\}$ ($1 \le s \le j$), so $2 r(\lambda, s) = r(\lambda, s-1) + c_s(\lambda) b$. For any carry vector $c = (c_1, \dots, c_j) \in \{0, 1\}^j$, define the carry-twisted lattice $M_j^{(c)} \subseteq \prod_{h=0}^j (C_0 \otimes O_h)$ as the $\mathbb{Z}_2[q]$-span of $V^{j-k} \tau_k^{(c)}(u)$ ($0 \le k \le j$, $u \in C_0$), where $\tau_k^{(c)}(u)$ has $h$-th ghost $u^{2^{k-h}} \varpi_0^{w(c; k, h)}$ for $h \le k$ and $0$ for $h > k$, with $w(c; k, h) := \sum_{s=h+1}^k 2^{s-1-h} c_s$. Set $T_i^{(c_{\le i})} := (M_i^{(c_{\le i})})^n \cap P_i(C_0)$, $A_i^{(c_{\le i})} := \operatorname{top}_i(T_i^{(c_{\le i})})$, $d_i^{(c_{\le i})} := \ell_{\mathbb{Z}_2}((L_0 \otimes O_i) / A_i^{(c_{\le i})})$, and $E_j^{(c)} := \sum_{i=1}^j d_i^{(c_{\le i})}$. Then:*

1. $M_j(C') = \bigoplus_{\lambda=0}^{b-1} \pi^{r(\lambda, \bullet)} M_j^{(c(\lambda))}$, $E_j^{(0,\dots,0)} = E_j(K, W)$, and $E_j(L, W) = \sum_{\lambda=0}^{b-1} E_j^{(c(\lambda))}$.
2. *For every $1 \le s \le j$, $c_s(b - \lambda) = 1 - c_s(\lambda)$ for $1 \le \lambda \le b - 1$, hence $\sum_{\lambda=1}^{b-1} c_s(\lambda) = (b - 1)/2$.*
3. *Inequality (R1) for tame $L/K$ is algebraically equivalent to*
   $$\sum_{\lambda=1}^{b-1} \big(E_j^{(0,\dots,0)} - E_j^{(c(\lambda))}\big) \le \frac{b - 1}{2} r f_0 (2^j - 1). \tag{R2}$$

**Proof.** Since $b$ is odd, $\lambda \mapsto r(\lambda, h)$ is a permutation of $\mathbb{Z}/b\mathbb{Z}$ for each $h$. Give $\prod_{h=0}^j (C' \otimes O_h)$ a $\mathbb{Z}/b\mathbb{Z}$-grading by assigning $\pi^t$ on ghost $h$ to slice $\lambda \equiv t \cdot 2^{h-j} \pmod b$. An additive generator $V^{j-k} q^a \tau_k(u \pi^t)$ ($u \in C_0$, $0 \le t < b$) has $h$-th ghost $2^{j-k} q^a u^{2^{k-h}} \pi^{t 2^{k-h}}$ ($h \le k$), which lies purely in the single slice $\lambda$ with $r(\lambda, k) = t$. Inducting on $k - h$ from $2 r(\lambda, s) = r(\lambda, s-1) + c_s(\lambda) b$ yields $t \cdot 2^{k-h} = r(\lambda, h) + b \cdot w(c(\lambda); k, h)$, so $\pi^{t 2^{k-h}} = \pi^{r(\lambda, h)} \varpi_0^{w(c(\lambda); k, h)}$. Dividing ghost $h$ by $\pi^{r(\lambda, h)}$ identifies the $\lambda$-slice of $M_j(C')$ with $M_j^{(c(\lambda))}$. Because $W$ is defined over $K$ (slice degree $0$), $P_j(C')$ and $T_j(C') = M_j(C')^n \cap P_j(C')$ split orthogonally over $\lambda = 0, \dots, b - 1$, giving (1). For $1 \le \lambda \le b - 1$, $r(b - \lambda, s) = b - r(\lambda, s) \in \{1, \dots, b - 1\}$, so $2 r(\lambda, s) + 2 r(b - \lambda, s) = 2 b$ and $2 r(\lambda, s) \ne b$ ($b$ odd), yielding $c_s(b - \lambda) = 1 - c_s(\lambda)$ and (2). Substituting $e' = b e_0$, $f' = f_0$, $v_2(\mathfrak{D}_{L/K}) = (b - 1)/(b e_0)$ into (R1) and multiplying by $b e_0 f_0 2^j$ gives (R2). $\square$

Using $\sum_{s=1}^j (j - s + 1) \varphi_{s-1} = 2^j - 1$, if the **cumulative single-bit flip bound**
$$0 \le E_j^{(c)} - E_j^{(c')} \le (j - s + 1) r f_0 \varphi_{s-1} \tag{$\dagger$}$$
holds whenever $c, c' \in \{0, 1\}^j$ differ only at bit $s$ ($c_s = 0, c'_s = 1$), then telescoping from $(0, \dots, 0)$ to $c(\lambda)$ and summing over $\lambda = 1, \dots, b - 1$ using Theorem A(2) yields (R2) and hence (R1).

---

### Theorem B (Bitwise monotonicity and exact kernel formula)
*Fix $1 \le s \le j$ and $c, c' \in \{0, 1\}^j$ differing only at bit $s$ ($c_s = 0, c'_s = 1$). Put $a = j - s + 1$, $M_{s-1} = M_{s-1}^{(c_{<s})}$, $T_{s-1} = T_{s-1}^{(c_{<s})}$, $t = \tau_{s-1}(\varpi_0) \in M_{s-1}(C_0)$, $Z_j = M_{s-1}^n / (T_{s-1} + 2^a M_{s-1}^n)$, and $U_{i, a_i}^{(c)} = \{x \in (M_i^{(c_{\le i})})^n : x_h \in L_0 \otimes O_h \text{ for } s \le h \le i\}$ ($s \le i \le j$, $a_i = i - s + 1$). Let $N_i \subseteq Z_i = M_{s-1}^n / (T_{s-1} + 2^{a_i} M_{s-1}^n)$ be the image of $F^{a_i}(U_{i, a_i}^{(c)})$. Then:*

1. *For every $i \ge s$, $A_i^{(c_{\le i})} \subseteq A_i^{(c'_{\le i})}$, so $d_i^{(c_{\le i})} \ge d_i^{(c'_{\le i})}$ and $E_j^{(c)} \ge E_j^{(c')}$.*
2. *Choosing a split quotient $\Pi: C_0^n \to C_0^m$ with $\ker \Pi = L_0$, put $S_{s-1} := \Pi(M_{s-1}^n) \cong M_{s-1}^n / T_{s-1}$ and $\overline{X}_i := \Pi(F^{a_i}(U_{i, a_i}^{(c)})) \subseteq S_{s-1}$. Then $2^{a_i} S_{s-1} \subseteq \overline{X}_i \subseteq \overline{X}_{i-1}$, $2 \overline{X}_{i-1} \subseteq \overline{X}_i$, $N_i \cong \overline{X}_i / 2^{a_i} S_{s-1}$, and*
   $$E_j^{(c)} - E_j^{(c')} = \ell_{\mathbb{Z}_2}(N_j) - \ell_{\mathbb{Z}_2}(t(N_j)) = \ell_{\mathbb{Z}_2}\big(\ker(t: N_j \to Z_j)\big).$$

**Proof.** Define the diagonal ghost operator $\mathcal{D}_s$ multiplying ghost $h < s$ by $\varpi_0^{2^{s-1-h}} = t_h$ and acting as the identity on ghosts $h \ge s$. On generators $V^{i-k} q^a \tau_k^{(c)}(u)$ ($i \ge s$): for $k \ge s$, $w(c'; k, h) = w(c; k, h) + 2^{s-1-h}$ when $h < s$ and $w(c'; k, h) = w(c; k, h)$ when $h \ge s$, so $\mathcal{D}_s(V^{i-k} \tau_k^{(c)}(u)) = V^{i-k} \tau_k^{(c')}(u)$; for $k < s$, $\mathcal{D}_s(V^{i-k} \tau_k^{(c)}(u)) = V^{i-s+1}(t \cdot V^{s-1-k} \tau_k^{(c_{<s})}(u)) \in V^{i-s+1} M_{s-1}$. Hence
$$M_i^{(c'_{\le i})} = \mathcal{D}_s\big(M_i^{(c_{\le i})}\big) + V^{i-s+1} M_{s-1}. \tag{M1}$$
Since $\mathcal{D}_s$ acts by scalars in $C_0$ on each ghost, $\mathcal{D}_s(T_i^{(c_{\le i})}) \subseteq T_i^{(c'_{\le i})}$; on top ghost $i \ge s$, $\mathcal{D}_s = \mathrm{id}$, giving $A_i^{(c_{\le i})} \subseteq A_i^{(c'_{\le i})}$ and (1).

For (2), note $\ker(\Pi \circ F^{a_i} : U_{i, a_i}^{(c)} \to \overline{X}_i) = T_i^{(c_{\le i})}$, so $\overline{X}_i \cong U_{i, a_i}^{(c)} / T_i^{(c_{\le i})}$. Moreover $\ker(\mathrm{top}_i : M_i^{(c_{\le i})} \to C_0 \otimes O_i) = V(M_{i-1}^{(c_{<i})})$, and because $L_0 \otimes O_h$ is saturated in $(C_0 \otimes O_h)^n$, $\ker(\mathrm{top}_i : U_{i, a_i}^{(c)} \to B_i) = V(U_{i-1, a_i-1}^{(c)})$ where $B_i := \mathrm{top}_i(U_{i, a_i}^{(c)}) \subseteq L_0 \otimes O_i$. Since $F(V(y)) = 2 y$, the $3 \times 3$ lemma on $V(T_{i-1}) \to T_i \to A_i$ inside $V(U_{i-1, a_i-1}) \to U_{i, a_i} \to B_i$ gives $\overline{X}_i / 2 \overline{X}_{i-1} \cong B_i / A_i^{(c_{\le i})}$ (with $\overline{X}_{s-1} := S_{s-1}$). Furthermore $V^{a_i}(M_{s-1}^n) \subseteq U_{i, a_i}^{(c)}$ gives $2^{a_i} S_{s-1} \subseteq \overline{X}_i$, and $F(U_{i, a_i}^{(c)}) \subseteq U_{i-1, a_i-1}^{(c)}$ gives $\overline{X}_i \subseteq \overline{X}_{i-1}$. By (M1) and $\mathcal{D}_s = \mathrm{id}$ on ghosts $\ge s$, $U_{i, a_i}^{(c')} = \mathcal{D}_s(U_{i, a_i}^{(c)}) + V^{a_i} M_{s-1}^n$, so $B_i$ is identical for $c$ and $c'$, while $\overline{X}_j^{(c')} = t \overline{X}_j^{(c)} + 2^a S_{s-1}$. Telescoping $\ell_{\mathbb{Z}_2}(\overline{X}_j / 2^a S_{s-1}) = \sum_{i=s}^j \ell_{\mathbb{Z}_2}(B_i / A_i)$ for $c$ and $c'$ and subtracting gives:
$$E_j^{(c)} - E_j^{(c')} = \sum_{i=s}^j \ell_{\mathbb{Z}_2}(A_i^{(c'_{\le i})} / A_i^{(c_{\le i})}) = \ell_{\mathbb{Z}_2}(\overline{X}_j^{(c)} / 2^a S_{s-1}) - \ell_{\mathbb{Z}_2}((t \overline{X}_j^{(c)} + 2^a S_{s-1}) / 2^a S_{s-1}) = \ell_{\mathbb{Z}_2}(N_j) - \ell_{\mathbb{Z}_2}(t(N_j)).$$
By the first isomorphism theorem applied to the restriction $t: N_j \to Z_j$ (whose image is $t(N_j) = (t \overline{X}_j^{(c)} + 2^a S_{s-1}) / 2^a S_{s-1}$), $\ell_{\mathbb{Z}_2}(\ker(t: N_j \to Z_j)) = \ell_{\mathbb{Z}_2}(N_j) - \ell_{\mathbb{Z}_2}(t(N_j)) = E_j^{(c)} - E_j^{(c')}$. Moreover, for any finite $t$-invariant submodule $H \subseteq Z_j$ containing $N_j$, $\ker(t: N_j \to Z_j) \subseteq \ker(t: H \to H)$, and since $t: H \to H$ is an endomorphism of a finite abelian group, $E_j^{(c)} - E_j^{(c')} \le \ell_{\mathbb{Z}_2}(\ker(t: H \to H)) = \ell_{\mathbb{Z}_2}(H / t H)$. $\square$

---

### Theorem C (Cyclotomic ring lemma in $M_k(C_0) / 2 M_k(C_0)$)
*For $k \ge 1$, let $R_k \subseteq M_k(C_0) / 2 M_k(C_0)$ be the subring generated by $q$, $t = \tau_k(\varpi_0)$, and $\tau_k(\zeta)$ for $\zeta \in \mu_{2^{f_0} - 1}(U)$. Then $\Phi_{2^k}(q) \in t R_k$, and $\dim_{\mathbb{F}_2}(R_k / t R_k) \le f_0 \varphi_k$.*

**Proof.** In $M_k(\mathbb{Z}_2)$, $\tau_k(2) = 2 + V(z_k)$ with $z_k \in M_{k-1}(\mathbb{Z}_2)^\times$ (`rounds/103/Orbit.md:37-39`). Since $M_{k-1}(\mathbb{Z}_2) = \mathbb{Z}_2[q]/(q^{2^{k-1}} - 1)$ is local with maximal ideal $(2, q - 1)$, $z_k$ lifts to a polynomial $\tilde{z}_k(q) \in \mathbb{Z}_2[q] \subseteq M_k(\mathbb{Z}_2)^\times$. On $M_k(C_0)$, $\Phi_{2^k}(q) = q^{2^{k-1}} + 1$ vanishes on ghost $k$ and equals $2$ on every ghost $h < k$, so $\Phi_{2^k}(q) y = V(F(y))$ for all $y \in M_k(C_0)$; in particular $\tau_k(2) = 2 + \Phi_{2^k}(q) \tilde{z}_k(q)$.

From $\varpi_0^{e_0} = 2 u_0(\varpi_0)$, we obtain $t^{e_0} = \tau_k(2) \tau_k(u_0(\varpi_0)) \equiv V(F(\tilde{z}_k(q) \tau_k(u_0(\varpi_0)))) \pmod{2 M_k(C_0)}$. Expand $u_0(\varpi_0) \equiv \sum_{b=0}^{e_0-1} \zeta_b \varpi_0^b \pmod{2 C_0}$ with $\zeta_b \in \mu_{2^{f_0}-1}(U) \cup \{0\}$ and $\zeta_0 \ne 0$. By Theorem HQ1 (`47-higher-ramified-qwitt.md:21-25`), $x \mapsto F(\tau_k(x)) \bmod 2 M_{k-1}(C_0)$ factors through the ring homomorphism $\gamma_k$, so
$$F(\tau_k(u_0(\varpi_0))) \equiv F\Big(\sum_{b=0}^{e_0-1} \tau_k(\zeta_b) t^b\Big) \pmod{2 M_{k-1}(C_0)}.$$
Because $V(2 M_{k-1}(C_0)) \subseteq 2 M_k(C_0)$ and $V(F(y)) = \Phi_{2^k}(q) y$, we deduce
$$t^{e_0} \equiv \Phi_{2^k}(q) \cdot W_k \pmod{2 M_k(C_0)}, \qquad W_k := \tilde{z}_k(q) \sum_{b=0}^{e_0-1} \tau_k(\zeta_b) t^b \in R_k.$$
Now $\Phi_{2^k}(q)^2 = (q^{2^{k-1}} + 1)^2 = 2 \Phi_{2^k}(q) + (q^{2^k} - 1) = 2 \Phi_{2^k}(q) \in 2 M_k(C_0)$, so $(t^{e_0})^2 \equiv 0 \pmod{2 M_k(C_0)}$; thus $t$ is nilpotent in $R_k$. Since $\tilde{z}_k(q)$ and $\tau_k(\zeta_0)$ are units in $R_k$, $W_k \in R_k^\times$, giving $\Phi_{2^k}(q) = t^{e_0} W_k^{-1} \in t R_k$.

Finally, pick a generator $\zeta \in \mu_{2^{f_0} - 1}(U)$ of $\mathbb{F}_{2^{f_0}}^\times$ with minimal polynomial $P(X) \in \mathbb{Z}_2[X]$ of degree $f_0$. Every Frobenius conjugate $\zeta^{2^{k-h}}$ is a root of $P(X)$, so $P(\tau_k(\zeta)) = 0$ on every ghost, hence $P(\tau_k(\zeta)) = 0$ in $M_k(C_0)$. Therefore $R_k / t R_k$ is a quotient of $(\mathbb{Z}_2[X]/(2, P(X)))[q]/(\Phi_{2^k}(q)) \cong \mathbb{F}_{2^{f_0}}[q]/(\Phi_{2^k}(q))$, whose $\mathbb{F}_2$-dimension is $f_0 \varphi_k$. $\square$

---

### Theorem D (Boundary single-bit flip bounds for all $j \ge 1$)
*For every $j \ge 1$, every ramified dyadic base $K/\mathbb{Q}_2$, every rank-$r$ plane $W \subset K^n$, and every carry vector $c \in \{0, 1\}^j$:*

1. **(Top-bit flip, $s = j$):** *if $c_j = 0$ and $c' = (c_{<j}, 1)$, then*
   $$0 \le E_j^{(c)} - E_j^{(c')} = d_j^{(c)} - d_j^{(c')} \le r f_0 \varphi_{j-1}.$$
2. **(Bottom-bit flip, $s = 1$):** *if $c_1 = 0$ and $c' = (1, c_{>1})$, then*
   $$0 \le E_j^{(c)} - E_j^{(c')} \le j r f_0 = j r f_0 \varphi_0.$$

**Proof.** **(1) Top-bit flip ($s = j$, $a = 1$).** Choose an integral chart $L_0 = \operatorname{im}\binom{I_r}{A}$, $\Pi = [-A \;\; I_m]$, $G_0 = \begin{pmatrix} I_r & 0 \\ A & I_m \end{pmatrix} \in \mathrm{GL}_n(C_0)$. Any $x \in U_{j, 1}^{(c)}$ writes $x = \tau_j(G_0)\binom{u}{z}$ with $u \in (M_j^{(c)})^r$ and $\mathrm{top}_j(z) = 0$, i.e. $z = V(w_1)$ with $w_1 \in (M_{j-1}^{(c_{<j})})^m$. Applying $F$ gives $F(x) = F(\tau_j(G_0))\binom{F(u)}{2 w_1}$, so $N_j \subseteq Z_j = M_{j-1}^n / (T_{j-1} + 2 M_{j-1}^n)$ is the image of $F(\tau_j(G_0)) \binom{I_{j-1}^r}{0}$, where $I_{j-1} := F(M_j^{(c_{<j}, 0)}) \subseteq M_{j-1}$.

Because $F(V(y)) = 2 y$ and $c_j = 0$ implies $w((c_{<j}, 0); j, h) = w(c_{<j}; j - 1, h)$ for all $h < j$, restricting the ring homomorphism $\gamma_j$ of HQ1 (`47-higher-ramified-qwitt.md:21-25`) to the $\lambda$-slice shows that for every $u \equiv \sum_{b=0}^{e_0-1} \zeta_b \varpi_0^b \pmod{2 C_0}$,
$$F\big(q^a \tau_j^{(c_{<j}, 0)}(u)\big) \equiv q^a \Big(\sum_{b=0}^{e_0-1} \tau_{j-1}(\zeta_b^2) t^{2b}\Big) \tau_{j-1}^{(c_{<j})}(1) \pmod{2 M_{j-1}}.$$
Thus $I_{j-1} \bmod 2 M_{j-1} \subseteq R_{j-1} \cdot \varepsilon_0$ with $\varepsilon_0 := \tau_{j-1}^{(c_{<j})}(1) \bmod 2 M_{j-1}$ (where $R_0 := C_0 / 2 C_0$). Consequently $N_j$ sits inside the $R_{j-1}$-submodule $H_j \subseteq Z_j$ generated by the $r$ columns of $F(\tau_j(G_0))\binom{\varepsilon_0}{0}$. By Theorem B(2) and Theorem C (or directly $\dim_{\mathbb{F}_2}((C_0/2C_0)/\varpi_0(C_0/2C_0)) = f_0$ for $j = 1$),
$$E_j^{(c)} - E_j^{(c')} \le \ell_{\mathbb{Z}_2}(H_j / t H_j) \le r \dim_{\mathbb{F}_2}(R_{j-1} / t R_{j-1}) \le r f_0 \varphi_{j-1}.$$

**(2) Bottom-bit flip ($s = 1$, $a = j$).** Let $G_0, \dots, G_{j-1} \in \mathrm{GL}_n(C_0)$ and $\mathbf{B}_{j, k} \in M_n(M_{j-k}(C_0))$ ($0 \le k \le j$) be the recursion matrices of IR71 Lemma 2 (`73-absolute-planes.md:23-39,89-101`), so $\mathbf{B}_{j, 0} = I_n$, $\Pi(\mathbf{B}_{j, k} \tau_{j-k}(G_k))_{j-k} = [0 \;\; R_k]$ with $R_k \in M_m(C_0)$ injective, and $\mathbf{B}_{j, k+1} = F(\mathbf{B}_{j, k} \tau_{j-k}(G_k)) \operatorname{diag}(I_r, 2 I_m)$.

*Master Matrix Decomposition.* We prove by induction on $k \in \{1, \dots, j\}$ (putting $l = j - k$) that:
- (i) $F^k(U_{j, k}^{(c)}) \subseteq \mathbf{B}_{j, k} (M_l^{(c_{\le l})})^n$, and
- (ii) there exist $\mathbf{C}_{k, 0}, \dots, \mathbf{C}_{k, k-1} \in M_{n \times r}(M_l(C_0))$, $\mathbf{E}_{k, 0}, \dots, \mathbf{E}_{k, k-1} \in M_{r \times n}(M_l(C_0))$, $\mathbf{D}_k \in M_{n \times m}(M_l(C_0))$, and $\mathbf{F}_k \in M_{m \times n}(M_l(C_0))$ such that
  $$\mathbf{B}_{j, k} = \sum_{d=0}^{k-1} 2^d \mathbf{C}_{k, d} \mathbf{E}_{k, d} + 2^k \mathbf{D}_k \mathbf{F}_k.$$

For $k = 1$, $\mathbf{B}_{j, 1} = [\mathbf{P}_1 \;\; 2 \mathbf{Q}_1] = \mathbf{P}_1 [I_r \;\; 0] + 2 \mathbf{Q}_1 [0 \;\; I_m]$ and (i) holds as in part (1). For $k \to k + 1$ ($l = j - k \ge 1$), any $x \in U_{j, k+1}^{(c)}$ satisfies $F^k(x) = \mathbf{B}_{j, k} \tau_l(G_k)\binom{u}{z}$ with $u \in (M_l^{(c_{\le l})})^r$, $z \in (M_l^{(c_{\le l})})^m$ (since $\tau_l(G_k) \in \mathrm{GL}_n(M_l(C_0))$ preserves the $M_l(C_0)$-module $(M_l^{(c_{\le l})})^n$); imposing ghost $l \in L_0 \otimes O_l$ forces $\mathrm{top}_l(z) = 0$, hence $z = V(w')$ with $w' \in (M_{l-1}^{(c_{<l})})^m$, so $F^{k+1}(x) = \mathbf{B}_{j, k+1}\binom{F(u)}{w'} \in \mathbf{B}_{j, k+1}(M_{l-1}^{(c_{<l})})^n$, proving (i). For (ii), splitting $\mathbf{B}_{j, k+1} = F(\mathbf{B}_{j, k} \tau_l(G_k)) \operatorname{diag}(I_r, 2 I_m)$ into its first $r$ columns $\mathbf{C}_{k+1, 0} := \mathbf{B}_{j, k+1}\binom{I_r}{0}$ (with $\mathbf{E}_{k+1, 0} := [I_r \;\; 0]$) and substituting the inductive decomposition of $\mathbf{B}_{j, k}$ into its last $m$ columns $2 F(\mathbf{B}_{j, k} \tau_l(G_k))\binom{0}{I_m}$ gives (ii) at $k + 1$ with $\mathbf{C}_{k+1, d+1} := F(\mathbf{C}_{k, d})$, $\mathbf{E}_{k+1, d+1} := [0 \;\; F(\mathbf{E}_{k, d}\tau_l(G_k))\binom{0}{I_m}]$, $\mathbf{D}_{k+1} := F(\mathbf{D}_k)$, and $\mathbf{F}_{k+1} := [0 \;\; F(\mathbf{F}_k \tau_l(G_k))\binom{0}{I_m}]$.

Evaluating (i)–(ii) at $k = j$ ($l = 0$, $M_0 = C_0$, $T_0 = L_0$, $t = \varpi_0$) shows that every $v \in F^j(U_{j, j}^{(c)}) \subseteq C_0^n$ satisfies $v \equiv \sum_{d=0}^{j-1} 2^d \mathbf{C}_{j, d} u_d \pmod{2^j C_0^n}$ for some $u_d \in C_0^r$. Hence $N_j \subseteq Z_j = C_0^n / (L_0 + 2^j C_0^n)$ is contained in the finite $C_0$-submodule $H_j := (\sum_{d=0}^{j-1} 2^d \mathbf{C}_{j, d} C_0^r + L_0 + 2^j C_0^n)/(L_0 + 2^j C_0^n)$, which is generated over $C_0$ by $j r$ elements. By Theorem B(2),
$$E_j^{(c)} - E_j^{(c')} \le \ell_{\mathbb{Z}_2}(H_j / \varpi_0 H_j) \le j r \cdot \ell_{\mathbb{Z}_2}(C_0 / \varpi_0 C_0) = j r f_0. \qquad \square$$

---

### Corollary E (Removal of the unramified base hypothesis at depths $j = 1$ and $j = 2$)
*For every finite extension $K/\mathbb{Q}_2$ (arbitrary $e_0 \ge 1, f_0 \ge 1$), every tame relative extension $L/K$, every rank-$r$ plane $W \subset K^n$, and $j \in \{1, 2\}$, the half-different bound (R1) holds:*
$$0 \le \frac{E_j(K, W)}{e_0 f_0 2^j} - \frac{E_j(L, W)}{e' f' 2^j} \le \frac{1}{2}(1 - 2^{-j}) r\, v_2(\mathfrak{D}_{L/K}).$$
*Equality is attained on ramified bases at both depths:*
- **Witness S1 ($j = 1$, pure ramified $e_0 = 2, f_0 = 1$):** $K = \mathbb{Q}_2(\varpi_0)$ ($\varpi_0^2 = 2$), $W = \langle(1, \varpi_0)\rangle$, $L = K(\pi)$ with $\pi^b = \varpi_0$: $E_1(K) = 1$, $E_1(L) = 2$ ($b = 3$) or $3$ ($b = 5$), giving $\Delta_1 = 1/12 = \mathrm{RHS}_1$ ($b = 3$) and $\Delta_1 = 1/10 = \mathrm{RHS}_1$ ($b = 5$).
- **Witness S2 ($j = 1$, pure ramified $e_0 = 3, f_0 = 1$):** $\varpi_0^3 = 2$, $W = \langle(1, \varpi_0^2)\rangle$, $b = 3$: $E_1(K) = 1$, $E_1(L) = 2$, $\Delta_1 = 1/18 = \mathrm{RHS}_1$.
- **Witness S3 ($j = 2$, ramified $e_0 = 3, f_0 = 2$):** $C_0 = \mathbb{Z}_2[\omega, \varpi_0]/(\omega^2 + \omega + 1, \varpi_0^3 - 2)$, $W = \langle(1, \omega, \varpi_0^2)\rangle$, $b \in \{3, 5\}$: $E_2(K) = 10$, $E_2(L) = 24$ ($b = 3$) or $38$ ($b = 5$), giving $\Delta_2 = 1/12 = \mathrm{RHS}_2$ ($b = 3$) and $\Delta_2 = 1/10 = \mathrm{RHS}_2$ ($b = 5$).

**Proof.** At $j = 1$, the only bit position is $s = 1$; at $j = 2$, the only bit positions are $s = 1$ and $s = 2 = j$. Hence ($\dagger$) holds for all $1 \le s \le j$ by Theorem D, and summing over $\lambda = 1, \dots, b - 1$ via Theorem A(2)–(3) yields (R1). Sharpness on S1–S3 is checked by direct ghost arithmetic in `Relative.py` (Group 4). $\square$

---

## 4. First Unsupported Step for $j \ge 3$ and Falsified Proof Shortcuts

For $j \ge 3$, Theorems A–D prove ($\dagger$) for $s = 1$ and $s = j$, leaving **intermediate carry flips $1 < s < j$** (first occurring at $j = 3, s = 2$). Using Theorem B(2), form the $t$-closure $N_i^+ := \sum_{d \ge 0} t^d N_i \subseteq Z_i$ ($s \le i \le j$). Because $F(U_{i, a_i}^{(c)}) \subseteq U_{i-1, a_i-1}^{(c)}$ and $V(U_{i-1, a_i-1}^{(c)}) \subseteq U_{i, a_i}^{(c)}$, we have $2 N_i^+ \subseteq 2 N_{i-1}^+ \subseteq N_i^+$; hence the subquotient $Q_i := N_i^+ / 2 N_{i-1}^+$ is killed by $2$ and carries a natural $R_{s-1}$-module structure. By right-exactness of $(-) / t(-)$ on $0 \to 2 N_{i-1}^+ \to N_i^+ \to Q_i \to 0$ and injectivity of $\times 2: Z_{i-1} \hookrightarrow Z_i$, induction on $i = s, \dots, j$ gives $\ell_{\mathbb{Z}_2}(N_j^+ / t N_j^+) \le \sum_{i=s}^j \ell_{\mathbb{Z}_2}(Q_i / t Q_i)$.

- **First unsupported step (Claim $(\star)$):** *For $1 < s < i \le j$, $\ell_{\mathbb{Z}_2}(Q_i / t Q_i) \le r f_0 \varphi_{s-1}$* (equivalently, sufficient condition: $\mu_{R_{s-1}}(Q_i) \le r$, since $\dim_{\mathbb{F}_2}(R_{s-1} / t R_{s-1}) \le f_0 \varphi_{s-1}$ by Theorem C).
- **Evidence at $j = 3, 4$:** In `Relative.py` (Group 5), Claim $(\star)$, $\mu_{R_{s-1}}(Q_i) \le r$, ($\dagger$), and (R1) hold with **0 failures** across all 44 checks at $j = 3, 4$ (including sharp attainment of ($\dagger$) at $j = 3, s = 2$ on $e_0 = 3, f_0 = 2, W = \langle(1, \varpi_0 \omega, \varpi_0^2 \omega^2)\rangle$ with $E_3^{(0,0,0)} - E_3^{(0,1,0)} = 4 = 2 r f_0 \varphi_1$).

**Three falsified natural proof shortcuts (verified in Group 6):**
1. **CE1 (Stagewise single-bit bound fails for $i > s$):** The stronger stagewise inequality $d_i^{(c)} - d_i^{(c')} \le r f_0 \varphi_{s-1}$ fails at $i = 4, s = 2$ on $e_0 = 3, f_0 = 1, \varpi_0^3 = 2, W = \langle(1, \varpi_0^2)\rangle$: $d^{(0,0,0,0)} = (1, 1, 3, 7)$ vs $d^{(0,1,0,0)} = (1, 1, 3, 5)$, so $d_4^{(c)} - d_4^{(c')} = 2 > 1 = r f_0 \varphi_1$ (while cumulative $E_4^{(c)} - E_4^{(c')} = 2 \le 3$ holds).
2. **CE2 (Uncoupled $a = 2$ image containment fails):** Writing $F^2(x) = \mathbf{P}_2 F(u_1) + 2 \mathbf{Q}_2 w_2$ at $s = 2, a = 2$, the uncoupled inclusion $2 \Pi \mathbf{Q}_2 M_1^m \subseteq 2 \overline{X}_2$ fails on $e_0 = 3, f_0 = 1, \varpi_0^3 = 2, W = \langle(1, \varpi_0)\rangle$ with exact index gap $1$.
3. **CE3 (Untwisted generator count $\mu(B_i / A_i) \le r$ fails):** On $e_0 = 5, f_0 = 1, \varpi_0^5 = 2, W = \langle(1, \varpi_0, \varpi_0^2, \varpi_0^3)\rangle$ at $s = 2$, $\mu_{C_0 \otimes O_i}(B_i / A_i)$ equals $(1, 2, 3)$ for $i = (2, 3, 4)$, exceeding $r = 1$, while $t$-closure collapses $\mu_{R_1}(Q_i)$ to $(1, 1, 1)$.

**Wild relative extension boundary note:** Tame radical slicing (Theorem A) does not apply when $2 \mid e_{L/K}$. Direct ghost spot-checks in Group 6 on minimal-different wild quadratic extensions $\pi^2 + \varpi_0 \pi + \varpi_0 = 0$ over $e_0 = 2, f_0 = 1$ ($v_2(\mathfrak{D}_{L/K}) = 1/2$, W2) and $e_0 = 3, f_0 = 2$ ($v_2(\mathfrak{D}_{L/K}) = 1/3$, W5\_f2) also satisfy (R1) at $j = 1, 2$ with exact equality at $j = 1$ (W2, W5\_f2) and $j = 2$ (W5\_f2, $W = \langle(1, \omega, \varpi_0^2)\rangle$).

---
