# Analysis of `rounds/093/Sparse.md` and Exact True q-Witt Dual Membership Tests for Both Signs

- **Executable Verifier:** `studies/Sign/Sign.py` (pure Python stdlib, zero floats: `49925` positive checks across `70` true global q-Witt lattice cases and `10` deliberate mutated failing negative controls caught)

---

## 1. Exact Definitions, Normalization, and Closed-Form Sign Ratio (`Sparse.md:3-12`)

### 1.1 Pinned Lattice and Metric Inputs

Let $F = \mathbb{Q}(\sqrt{D_0})$ ($D_0 \in \mathbb{Z}\setminus\{0,1\}$ squarefree) be a quadratic field (real or imaginary) with discriminant $\Delta = D_0$ if $D_0 \equiv 1 \pmod 4$ and $\Delta = 4D_0$ if $D_0 \equiv 2,3\pmod 4$, Galois involution $\sigma$, and ring of integers $\mathcal{O}_F = \mathbb{Z}[\omega]$ where $\omega = \frac{1+\sqrt{D_0}}{2}$ ($D_0\equiv 1\pmod 4$) or $\omega = \sqrt{D_0}$ ($D_0\equiv 2,3\pmod 4$). Let $\Gamma \subseteq \mathcal{O}_F$ be a nonzero Galois-invariant reduced ideal ($\sigma(\Gamma)=\Gamma$ and $\epsilon_v = \operatorname{ord}_v(\Gamma)\in\{0,1\}$ for every finite place $v$).

From `brox/1f876092/research/independent/64-qwitt-slopes.md:45-79` (IR62 §2), `brox/894e4a13/research/independent/58-qwitt-trace.md:7-22,122-137` (IR56 §§1–3), and `rounds/092/Dual.txt:25-37`:
- Ambient space $H_N = F \otimes_{\mathbb{Q}} \mathbb{Q}[q]/(q^N-1)$ with Parseval Hermitian norm (`64-qwitt-slopes.md:48-50`):
  $$\|z\|_N^2 = \frac{1}{N} \sum_{\tau : F \hookrightarrow \mathbb{C}} \sum_{\zeta^N = 1} |z_\tau(\zeta)|^2 = \sum_{a=0}^{N-1} \sum_{\tau: F\hookrightarrow\mathbb{C}} |c_{a,\tau}|^2 \qquad \left(z = \sum_{a=0}^{N-1} c_a q^a\right).$$
- Unnormalized-in-$F$, normalized-in-$q$ trace pairing (`64-qwitt-slopes.md:55-59`; `58-qwitt-trace.md:125`):
  $$[x, y]_N = t_N \operatorname{Tr}_{F/\mathbb{Q}}(x y) = \frac{1}{N} \sum_{\zeta^N = 1} \operatorname{Tr}_{F/\mathbb{Q}}(x(\zeta)y(\zeta)), \qquad t_N\!\left(\sum_{a=0}^{N-1} b_a q^a\right) = b_0.$$
- Global marked q-Witt primal lattice $\mathscr{J}_N \subset H_N$ defined locally by $(\mathscr{J}_N)_p = \Gamma_p \otimes R_N \otimes \mathbb{Z}_p$ for $p \nmid N$, and for $N = p^j L$ with $(p, L) = 1$ (`64-qwitt-slopes.md:64-71`):
  $$(\mathscr{J}_N)_p = J_j(\mathcal{O}_F \otimes \mathbb{Z}_p, \epsilon_p) \otimes_{\mathbb{Z}_p} (R_L \otimes \mathbb{Z}_p), \quad J_j = \left\langle q_p^a V_p^{j-r}\tau_r(y) : 0 \le r \le j,\ a \ge 0,\ y \in \Gamma_p \right\rangle_{\mathbb{Z}_p}.$$
- Global trace dual $\mathscr{D}_N = \mathscr{J}_N^* = \{z \in H_N : [z, \mathscr{J}_N]_N \subseteq \mathbb{Z}\}$, satisfying $[\mathscr{M}_N : \mathscr{J}_N] = (\mathrm{N}\Gamma)^N$ and $[\mathscr{D}_N : \mathscr{M}_N] = (|\Delta|\mathrm{N}\Gamma)^N$ (`64-qwitt-slopes.md:76-79`).
- At $N = 1$, $I = \Gamma^* = \mathfrak{D}_F^{-1}\Gamma^{-1}$ (`rounds/092/Dual.txt:25-37`; `rounds/092/Barrier.md:15`). Write $F^+ = \mathbb{Q}$, $F^- = \mathbb{Q}\sqrt{D_0}$, $I_\pm = I \cap F^\pm = \mathbb{Z} v_\pm$, and $l_\pm = \|v_\pm\|_1 = \sqrt{2}\,|\tau(v_\pm)|$ under the $N=1$ Parseval metric (`Sparse.md:3`).
- For a nonzero $E$-linear map $\psi : T_E \to \mathscr{D}_N \otimes E$ from a Hermitian $\mathcal{O}_E$-line $T$ of normalized degree $h = \widehat{\deg}_E T$, the signed cost is (`brox/2369d9ad/research/independent/66-qwitt-rank.md:185-193`, IR64 §5):
  $$\mathcal{L}(\psi) = [E:\mathbb{Q}]^{-1}\left(\sum_{w<\infty} \log\|\psi\|_w + \sum_{\nu: E\hookrightarrow\mathbb{C}} \log\|\psi\|_\nu\right).$$
- Bad-part divisors (`Sparse.md:5-6`): $B_+$ is the full part of $N$ at primes below $\Gamma$; $B_-$ is the full part of $N$ at primes below $\Gamma$ or ramified in $F$. Put $M_\pm = N / B_\pm$, so $\gcd(B_\pm, M_\pm) = 1$ and $B_+ \mid B_-$.

### 1.2 Exact Local Classification of $I_\pm$ and Closed-Form Sign Ratio

Write $\Gamma = (g_{\mathrm{ur}}) \prod_{p \mid g_{\mathrm{ram}}} \mathfrak{p}_p$ with $g_{\mathrm{ur}}$ the product of unramified primes below $\Gamma$ and $g_{\mathrm{ram}} \mid \Delta$ the squarefree product of ramified primes below $\Gamma$. Setting $I \cap \mathbb{Q} = A_+^{-1}\mathbb{Z}$ and $I \cap \mathbb{Q}\sqrt{D_0} = A_-^{-1}\mathbb{Z}\sqrt{D_0}$ ($A_+, A_- \in \mathbb{Z}_{>0}$), direct local dual computation across all 8 prime-type/mark cases yields:

| Local type of rational prime $p$ | Mark $\epsilon_p$ | $v_p(A_+)$ | $v_p(A_-)$ | $v_p(A_-/A_+)$ |
|---|---|---|---|---|
| Unramified (split or inert, incl. $p=2, D_0\equiv 1\pmod 4$) | $0$ | $0$ | $0$ | $0$ |
| Unramified (split or inert) | $1$ | $1$ | $1$ | $0$ |
| Odd ramified ($p \mid D_0$, $p$ odd) | $0$ | $0$ | $1$ | $+1$ |
| Odd ramified ($p \mid D_0$, $p$ odd) | $1$ | $1$ | $1$ | $0$ |
| Ramified $p = 2$, $D_0 \equiv 2 \pmod 4$ | $0$ | $1$ | $2$ | $+1$ |
| Ramified $p = 2$, $D_0 \equiv 2 \pmod 4$ | $1$ | $2$ | $2$ | $0$ |
| Ramified $p = 2$, $D_0 \equiv 3 \pmod 4$ | $0$ | $1$ | $1$ | $0$ |
| Ramified $p = 2$, $D_0 \equiv 3 \pmod 4$ | $1$ | $1$ | $1$ | $0$ |

In row 8 ($p = 2$ ramified, $D_0 \equiv 3 \pmod 4$, $\Gamma_2 = \mathfrak{p}_2 = (1+\sqrt{D_0})$), $I_2 = \frac{1-\sqrt{D_0}}{4}\mathbb{Z}_2[\sqrt{D_0}]$, whose rational elements $(s=r)$ satisfy $\frac{r(1-D_0)}{4} \in \frac{1}{2}\mathbb{Z}_2$ (since $v_2(1-D_0)=1$) and whose trace-zero elements $(r=D_0 s)$ lie in $\frac{1}{2}\mathbb{Z}_2\sqrt{D_0}$. Hence $I_2 \cap F_2^\pm$ is **unchanged** from the unmarked case even though $I_2$ itself has index $2$ over $(\mathcal{O}_{F_2})^*$, because the new generator $\frac{1-\sqrt{D_0}}{4}$ is mixed.

Let $D_{\mathrm{mark}} = \gcd(|D_0|, g_{\mathrm{ram}})$ and $D_{\mathrm{unmark}} = |D_0| / D_{\mathrm{mark}}$. Since $A_-/A_+ = D_{\mathrm{unmark}}$, $l_+ = \sqrt{2}/A_+$, and $l_- = \sqrt{2|D_0|}/A_-$, we obtain the exact identity (verified on all `70` lattice cases in `Sign.py`):
$$\frac{l_-}{l_+} = \sqrt{\frac{D_{\mathrm{mark}}}{D_{\mathrm{unmark}}}}, \qquad \frac{l_-/\sqrt{B_-}}{l_+/\sqrt{B_+}} = \sqrt{\frac{D_{\mathrm{mark}}}{D_{\mathrm{unmark}} \cdot (B_-/B_+)}}.$$
Thus the plus sign strictly wins iff $D_{\mathrm{mark}} > D_{\mathrm{unmark}}(B_-/B_+)$. For example, on $F = \mathbb{Q}(\sqrt{10})$, $\Gamma = \mathfrak{p}_5$ ($D_{\mathrm{mark}} = 5, D_{\mathrm{unmark}} = 2$, $v_+ = \frac{1}{10}$, $l_+^2 = \frac{1}{50}$, $v_- = \frac{\sqrt{10}}{20}$, $l_-^2 = \frac{1}{20}$), the plus sign wins at $N = 2$ ($B_-/B_+ = 2$, $l_+^2/B_+ = 1/50 < l_-^2/B_- = 1/40$) and the minus sign overtakes it at $N = 4$ ($B_-/B_+ = 4$, $l_-^2/B_- = 1/80 < l_+^2/B_+ = 1/50$), verified by exact SVP and exact `Fraction` assertions in `Sign.py`.

---

## 2. Audit of the Unramified Twist (`Sparse.md:14-16`)

### 2.1 Claim Audited
`Sparse.md:16`: For every unmarked unramified $p^j \parallel N$, on the conductor $m$ component act by $\varphi_p^{j - v_p(m)} \in \{\mathrm{id}, \sigma\}$; the product $U$ is a rational isometry preserving the trace pairing, straightening $(\mathscr{J}_N)_p$ to $\mathcal{O}_{F_p} \otimes R_N \otimes \mathbb{Z}_p$ at unmarked unramified $p \mid N$ by `QL1` (`54-qwitt-refinement-and-limit.md:26`) as in `IR62 §5` (`64-qwitt-slopes.md:190`), and preserving all other local lattices.

### 2.2 Verification and Subtlety Flagged

1. **Exact verification for quadratic $F$ and Galois-invariant $\Gamma$:**
   - If $p$ is split unmarked, $\varphi_p = \mathrm{id}$, so $U_p = I$ and $W_j(\mathbb{Z}_p\times\mathbb{Z}_p) = (\mathcal{O}_F \otimes \mathbb{Z}_p) \otimes R_{p^j}$ is already straightened.
   - If $p$ is inert unmarked, $\mathcal{O}_{F_p}$ is the unramified quadratic extension of $\mathbb{Z}_p$ with $\varphi_p = \sigma$ of order $2$. In $R_N = R_{p^j} \otimes R_L$, $U_p$ acts on layer $r = v_p(m)$ of $R_{p^j}$ by $\sigma^{j-r}$ and as identity on $R_L$.
   - Since $[x, y]_N = \frac{1}{N} \sum_{m\mid N} \sum_{\zeta\text{ prim }m} \operatorname{Tr}_{F/\mathbb{Q}}(x_m(\zeta)y_m(\zeta))$ (with no inversion on $\zeta$) and $\sigma$ preserves $\operatorname{Tr}_{F/\mathbb{Q}}$ and permutes the two embeddings of $F$ in $\|z\|_N^2$, $U$ satisfies $U^2 = I$, $U^T G_{\mathrm{tr}} U = G_{\mathrm{tr}}$, $U^T G_{\mathrm{Par}} U = G_{\mathrm{Par}}$, and $U\sigma = \sigma U$.
   - At any prime $\ell \ne p$, $p \in \mathbb{Z}_\ell^\times$, so the cyclotomic factors $\Phi_{p^r}$ ($0\le r\le j$) are pairwise coprime over $\mathbb{Z}_\ell$ (`brox/main/manuscript/35-twisted-finite-stages.md:38-41`), giving the integral CRT splitting $R_{p^j}\otimes\mathbb{Z}_\ell \cong \prod_{r=0}^j (\mathbb{Z}_\ell[q_p]/\Phi_{p^r}(q_p))$. On each direct factor, $U_p$ acts on coefficients by $\sigma^{j-r}$, which preserves $J_{v_\ell(N)}(\mathcal{O}_F\otimes\mathbb{Z}_\ell, \epsilon_\ell)$ **because $\sigma(\Gamma) = \Gamma$**.
   - Hence $D_p = \mathcal{O}_{F_p} \otimes R_N \otimes \mathbb{Z}_p$ at every unmarked unramified $p \mid N$, and $D_\ell = (\mathscr{D}_N)_\ell$ identically at every other prime $\ell$. Verified on all `86` local prime checks across all `70` lattice cases in `Sign.py`.

2. **Quadratic-only exponent restriction (flagged subtlety, tested in `NC-2`):**
   - By `brox/f3bcdeb3/research/independent/57-qwitt-euler.md:56` (IR55 §2) and `brox/main/manuscript/47-higher-ramified-qwitt.md:21-25` (HQ1), a Teichmüller lift $\tau_j(y)$ over an unramified extension $U/\mathbb{Z}_p$ of degree $f$ has ghost $y^{p^{j-r}} = \varphi_p^{j-r}(y)$ in layer $r$, and $W_1(U) = \{(a_0, b_1) : a_0 \equiv \varphi_p(b_1(1)) \pmod p\}$.
   - Matching the gluing orientation in Wagner, *q-Hodge complexes over the Habiro ring*, `papers/pdf/wagner-q-hodge.pdf` pp. 15–17 (§2.7, Theorem 2.9, Remark 2.10) and `35-twisted-finite-stages.md:15-20,54` (`54-qwitt-refinement-and-limit.md:26`), straightening $W_j(U) \xrightarrow{\sim} U \otimes R_{p^j}$ for arbitrary residue degree $f$ acts on layer $r$ by $\varphi_p^{+r}$ (or equivalently $\varphi_p^{-(j-r)}$).
   - `Sparse.md:16` (following `64-qwitt-slopes.md:190` for $F=\mathbb{Q}(\sqrt{-3})$) writes the **positive** exponent $\varphi_p^{+(j-v_p(m))}$. This straightens $W_j(U)$ **only because $F$ is quadratic**, so $\varphi_p^2 = \mathrm{id}$ and $\varphi_p^{+(j-r)} = \varphi_p^{-(j-r)}$. For $f = 3$ ($\mathbb{F}_{2^3}/\mathbb{F}_2$, $p = 2, j = 1$), applying $\varphi_2^{+(1-r)}$ to $(t^2, t) \in W_1(U)$ gives $(t^4, t)$ with $t^4 \ne t$ (`NC-2` in `Sign.py`), whereas $\varphi_2^r$ and $\varphi_2^{-(1-r)}$ both straighten.

3. **Essentialness of Galois-invariance of $\Gamma$ (tested in `NC-7`):**
   - If $\sigma(\Gamma) \ne \Gamma$ (e.g., $F = \mathbb{Q}(\sqrt{5})$, $\Gamma = \mathfrak{p}_{11} = (11, \omega - 4)$ above split $11$, $N = 2$ with inert unmarked $2$), $U_2$ maps $\Gamma_{11} = \mathfrak{p}_{11}$ to $\sigma(\mathfrak{p}_{11}) \ne \mathfrak{p}_{11}$ on layer $0$, so $U_2(\mathscr{J}_2)_{11} \ne (\mathscr{J}_2)_{11}$ (`NC-7` in `Sign.py`), and $1\pm\sigma$ fails to preserve $\mathscr{D}_2$.

---

## 3. Audit of the Lower Bound and Coefficient Tests (`Sparse.md:18-26`)

### 3.1 Prime-by-Prime Verification of the Evaluation Lattice Inclusion

`Sparse.md:20-24` asserts that for any $z \in D^\pm = D \cap (F^\pm \otimes \mathbb{Q}[q]/(q^N-1))$, writing $z = \sum_{a=0}^{M_\pm - 1} c_a(q_B) q_M^a$ in $R_N = R_{B_\pm} \otimes R_{M_\pm}$, every $c_a(q_B) \bmod \Phi_m(q_B)$ ($m \mid B_\pm$) lies in $(I \cap F^\pm) \otimes_{\mathbb{Z}} \mathbb{Z}[\zeta_m]$.

We verify this prime by prime at every rational prime $p$:
- **$p \nmid N$:** $D_p = I_p \otimes R_B \otimes R_M \otimes \mathbb{Z}_p$; reading the $q_M^a$-coefficient and evaluating at $\zeta_m$ lands in $(I_p \cap F_p^\pm) \otimes O_m$.
- **$p \mid B_\pm$ ($p^j \parallel B_\pm$, so $p \nmid M_\pm$):** Locally $D_p = D_{p^j,p} \otimes (R_{B/p^j}\otimes\mathbb{Z}_p) \otimes (R_M\otimes\mathbb{Z}_p)$. Reading off the $q_M^a$-coefficient preserves integrality at $p$ (equivalently, as `Sparse.md:24` notes, CRT on $R_M\otimes\mathbb{Z}_p$ is integrally invertible). Writing $m = p^r m'$ ($0 \le r \le j$), evaluation at $\zeta_{m'}$ maps $R_{B/p^j}\otimes\mathbb{Z}_p \to O_{m'}\otimes\mathbb{Z}_p$, while the primitive $p^r$-projection of $D_{p^j,p}$ lies in $I_p \otimes O_{p^r}$ by `IR62a §3` (`brox/1f876092/research/independent/64a-qwitt-simultaneous.md:99-105`, cited via `IR64 §5`, `66-qwitt-rank.md:202`): $F_p^{j-r}(D_j) \subseteq D_r$, testing against $(q^{p^{r-1}}-1)J_r$ (top value $\xi_r \Gamma_p \otimes O_{p^r}$) and using $p^r O_{p^r}^* = \xi_r O_{p^r}$ forces the $r$-th ghost into $I_p \otimes O_{p^r}$ at every prime $p$ (including ramified/marked $p = 2$). Intersecting with $F_p^\pm$ gives $(I_p \cap F_p^\pm)\otimes O_m$.
- **$p \mid M_\pm$, unmarked unramified:** Straightening gives $D_p = \mathcal{O}_{F_p} \otimes R_N \otimes \mathbb{Z}_p = I_p \otimes R_B \otimes R_M \otimes \mathbb{Z}_p$, yielding $(I_p \cap F_p^\pm)\otimes O_m$.
- **$p \mid M_+$ unmarked ramified (plus sign only):** Since $y = 1 \in \mathcal{O}_{F_p}$ gives $\tau_j(1) = 1 \in R_{p^j}$, we have $R_N \otimes \mathbb{Z}_p \subseteq (\mathscr{J}_N)_p$, and $U$ fixes $R_N \otimes \mathbb{Z}_p$ elementwise (since $\sigma|_{\mathbb{Q}} = \mathrm{id}$). For $z = \sum_{k=0}^{N-1} \alpha_k q^k \in D_p^+$ ($\alpha_k \in \mathbb{Q}_p$), pairing with $q^{-k} \in U(\mathscr{J}_N)_p$ yields $[z, q^{-k}]_N = \operatorname{Tr}_{F/\mathbb{Q}}(\alpha_k) = 2\alpha_k \in \mathbb{Z}_p$, hence $\alpha_k \in \frac{1}{2}\mathbb{Z}_p$. Checking $\operatorname{Tr}_{F_p/\mathbb{Q}_p}(\mathcal{O}_{F_p})$:
  - Odd ramified $p$: $\operatorname{Tr}(a + b\pi) = 2a$ spans $2\mathbb{Z}_p = \mathbb{Z}_p$, so $I_p \cap \mathbb{Q}_p = \mathbb{Z}_p = \frac{1}{2}\mathbb{Z}_p$.
  - Ramified $p = 2$ (all 6 isomorphism classes $D_0 \in \{3, -1, 2, 6, 10, -2\}$): $D_0 \equiv 2,3\pmod 4$, so $\mathcal{O}_{F_2} = \mathbb{Z}_2[\sqrt{D_0}]$, $\operatorname{Tr}(a+b\sqrt{D_0}) = 2a$ spans $2\mathbb{Z}_2$, hence $I_2 \cap \mathbb{Q}_2 = \frac{1}{2}\mathbb{Z}_2$.
  Thus every $q_M$-coefficient of $z$ lies in $(I_p \cap \mathbb{Q}_p) \otimes (R_B \otimes \mathbb{Z}_p)$, and evaluation at $\zeta_m$ lands in $(I_p \cap \mathbb{Q}_p) \otimes O_m$.

Verified exhaustively in `Sign.py` (`4344` exact cyclotomic-reduction checks across the FULL $\mathbb{Z}$-bases of $D^+$ and $D^-$ on all `70` lattice cases). Negative control `NC-5b` confirms failure if a ramified prime is omitted from $B_-$.

### 3.2 Scalar Extension, Exact $\sqrt{2}$ Cancellation, and Sharpened Lower Bound ($-\tfrac12\log 2$)

Let $\psi : T_E \to \mathscr{D}_N \otimes E$ be any nonzero $E$-linear map and set $\tilde\psi = U \circ \psi : T_E \to D \otimes E$, so $\mathcal{L}(\tilde\psi) = \mathcal{L}(\psi)$. For any pure map $\eta : T_E \to D^\pm \otimes E$ ($\eta \ne 0$):
1. Write $\eta(t) = \sum_{a=0}^{M-1} c_a(q_B)(t) q_M^a$. Pick $a$ and $m \mid B$ with $c_a(q_B) \bmod \Phi_m(q_B) \ne 0$, and pick a field factor $K = E(\zeta_m^{(i)})$ of $E \otimes_{\mathbb{Q}} \mathbb{Q}(\zeta_m)$ where the evaluation $\phi(t) := c_a(\zeta_m^{(i)})(t) \in F^\pm \otimes_{\mathbb{Q}} K$ is nonzero.
2. Since $F^\pm$ is 1-dimensional over $\mathbb{Q}$, $F^\pm \otimes_{\mathbb{Q}} K$ is a 1-dimensional $K$-vector space (no linear disjointness between $E$, $F$, and $\mathbb{Q}(\zeta_m)$ is needed!), and $(I \cap F^\pm)\otimes_{\mathbb{Z}} \mathcal{O}_K = \mathcal{O}_K v_\pm$ is a rank-1 Hermitian $\mathcal{O}_K$-line under the $F$-embedding sum metric $\|\alpha v_\pm\|_{1,\tilde\nu} = |\tilde\nu(\alpha)|\,\|v_\pm\|_1 = |\tilde\nu(\alpha)|\,l_\pm$, of normalized degree $-\log l_\pm$.
3. Because $\mathbb{Z}[\zeta_m] \otimes_{\mathbb{Z}} \mathcal{O}_E \to \mathcal{O}_K$ is integral, flatness gives $[K:\mathbb{Q}]^{-1}\sum_{\tilde w<\infty}\log\|\phi\|_{\tilde w} \le [E:\mathbb{Q}]^{-1}\sum_{w<\infty}\log\|\eta\|_w$.
4. At every embedding $\tilde\nu : K \hookrightarrow \mathbb{C}$ extending $\nu : E \hookrightarrow \mathbb{C}$, Parseval in $R_M$ gives
   $$\|\eta(t)\|_\nu^2 = \frac{1}{B} \sum_{\zeta_B^B = 1} \sum_{a'=0}^{M-1} \|c_{a'}(\zeta_B)(t)\|_{1,\nu}^2 \ge \frac{1}{B}\|\phi(t)\|_{1,\tilde\nu}^2,$$
   so $\|\phi\|_{\tilde\nu} \le \sqrt{B}\,\|\eta\|_\nu$. Notice the $\sqrt{2}$ inside $l_\pm = \sqrt{2}|\tau(v_\pm)|$ matches $\|\cdot\|_1$ identically and cancels with zero discrepancy.
5. By the product formula for the nonzero $K$-linear map $\phi : T_K \to (I\cap F^\pm)\otimes K$:
   $$h + \log l_\pm = \widehat{\deg}_K(T_K) - \widehat{\deg}_K((I\cap F^\pm)\otimes K) = \mathcal{L}(\phi) \le \mathcal{L}(\eta) + \tfrac{1}{2}\log B_\pm.$$

**Sharpening `Sparse.md`'s $-\log 2$ to $-\tfrac{1}{2}\log 2$ (`local conditional deduction`):**
Set $\psi_+ = (1+\sigma)\tilde\psi$ and $\psi_- = (1-\sigma)\tilde\psi$. Both satisfy $\|\psi_\pm\|_w \le \|\tilde\psi\|_w$ at all finite places $w$ of $E$ (since $\sigma$ preserves $D$).
- **Case 1 (one of $\psi_+, \psi_-$ vanishes):** Then $\tilde\psi$ is already pure in $D^+\otimes E$ or $D^-\otimes E$, so step 5 applied directly to $\tilde\psi$ gives $\mathcal{L}(\psi) \ge h + \min_\pm(\log l_\pm - \tfrac12\log B_\pm)$ with **zero** $\log 2$ loss.
- **Case 2 (both $\psi_+ \ne 0$ and $\psi_- \ne 0$):** Because $\sigma$ is a unitary involution on $H_N\otimes\mathbb{C}$, $H_N^+$ and $H_N^-$ are orthogonal, so at every embedding $\nu : E \hookrightarrow \mathbb{C}$,
  $$\|\tilde\psi\|_\nu^2 = \frac{1}{4}\|\psi_+\|_\nu^2 + \frac{1}{4}\|\psi_-\|_\nu^2.$$
  By AM-GM superadditivity of the geometric mean, $\big(\prod_\nu (a_\nu + b_\nu)\big)^{1/r} \ge \big(\prod_\nu a_\nu\big)^{1/r} + \big(\prod_\nu b_\nu\big)^{1/r}$ for $a_\nu, b_\nu > 0$ ($r = [E:\mathbb{Q}]$). Multiplying by $\prod_{w<\infty} \|\tilde\psi\|_w^{2/r} \ge \prod_{w<\infty} \|\psi_\pm\|_w^{2/r}$ yields
  $$e^{2\mathcal{L}(\psi)} \ge \frac{1}{4} e^{2\mathcal{L}(\psi_+)} + \frac{1}{4} e^{2\mathcal{L}(\psi_-)} \ge \frac{1}{4} e^{2h}\!\left(\frac{l_+^2}{B_+} + \frac{l_-^2}{B_-}\right) \ge \frac{1}{2} e^{2h} \min_\pm\!\left(\frac{l_\pm^2}{B_\pm}\right).$$
  Taking $\frac{1}{2}\log$ proves unconditionally (under the pinned inputs):
  $$\inf L \;\ge\; h + \min_\pm(\log l_\pm - \tfrac12\log B_\pm) - \tfrac{1}{2}\log 2.$$

**Exact sharpness of $-\tfrac12\log 2$:** Take $F = \mathbb{Q}(i)$ ($D_0 = -1$), $\Gamma = \mathfrak{p}_2 = (1+i)$, $N = 1$ ($B_+ = B_- = 1$). Then $I = \frac{1-i}{4}\mathbb{Z}[i]$ is a square lattice of covolume $\frac{1}{4}$ and first minimum $\lambda_1(I) = \frac{1}{2}$ (so $\widehat\mu_{\max}(I) = -\log\frac{1}{2} = \log 2$, unchanged under any finite scalar extension $E$ since $\lambda_1(I)^2 = \operatorname{covol}(I)$), giving $\inf L = h - \log 2$. Meanwhile $l_+ = l_- = \frac{1}{\sqrt{2}}$, so $\inf L - h - \min_\pm(\log l_\pm - \tfrac12\log B_\pm) = -\tfrac12\log 2$ **exactly** (verified by exact SVP in `Sign.py`: $\lambda_1^2 / \mathrm{ref} = 1/2$).

---

## 4. Audit of the Upper Bound, Proof-Gap Repair, and Ramified-at-2 Dichotomy (`Sparse.md:28-32`)

`Sparse.md:30-32` takes $v_\pm$ generating $I\cap F^\pm$ and claims $2 v_\pm e_{B_\pm} \in D$, where $e_B = \frac{1}{B}\sum_{i=0}^{B-1} q_B^i \otimes 1 \in R_B \otimes R_M$ has Parseval norm $1/\sqrt{B}$.

### 4.1 Exact Written Proof Gap Located & Repaired at `Sparse.md:30` (Odd Ramified $p \mid M_+$)

`Sparse.md:30` writes for odd ramified $p \mid M_+$ (plus case, $y = a + b\pi$ with $\pi^2 = p u$):
> "The rational part of $y^{p^k}$ is congruent to $a^{p^k}$ modulo $p^k$ for $k \ge 1$ by the binomial expansion (each even $i \ge 2$ contributes valuation $\ge k - v_p(i) + i/2$). Therefore its sequence of rational parts satisfies the successive congruences modulo $p^k$ of a scalar Witt sequence."

- **Why the stated implication is incomplete:** Knowing only $a_k \equiv a^{p^k} \pmod{p^k}$ for all $k \ge 1$ does **not** imply $a_k \equiv a_{k-1} \pmod{p^k}$ for $k \ge 2$, because the congruence at index $k - 1$ only controls $a_{k-1} \bmod p^{k-1}$.
- **Explicit counterexample to the stated implication (`NC-8` in `Sign.py`):** At $p = 2, D_0 = 2$ ($\pi = \sqrt{2}$, $\pi^2 = 2$), the exact same binomial formula gives $k - v_2(i) + i/2 \ge k$ for all even $i \ge 2$, so $a_k \equiv a^{2^k} \pmod{2^k}$ holds for every $k \ge 1$. Yet for $y = 1 + \sqrt{2}$, we get $(a_0, a_1, a_2) = (1, 3, 17)$: $a_1 \equiv 1 \pmod 2$ and $a_2 \equiv 1 \pmod 4$, while $a_2 - a_1 = 14 \equiv 2 \not\equiv 0 \pmod 4$!
- **Exact repair:** For every **odd** prime $p \ge 3$ and every even $i = 2 p^t m \ge 2$ ($t = v_p(i) \ge 0$, $m \ge 1$),
  $$\frac{i}{2} - v_p(i) = p^t m - t \ge 3^t - t \ge 1.$$
  Therefore each even $i \ge 2$ term has $p$-adic valuation $\ge k + 1$ (not merely $\ge k$), giving the strictly stronger congruence
  $$a_r \equiv a^{p^r} \pmod{p^{r+1}} \qquad (\forall r \ge 1).$$
  Applying this at $r = k - 1$ (for $k \ge 2$) yields $a_{k-1} \equiv a^{p^{k-1}} \pmod{p^k}$, which together with $a_k \equiv a^{p^k} \pmod{p^k}$ and the Euler/Witt congruence $a^{p^k} \equiv a^{p^{k-1}} \pmod{p^k}$ proves $a_k \equiv a_{k-1} \pmod{p^k}$ for all $k \ge 1$ (for $k=1$, $a_0 = a$ identically and $a_1 \equiv a^p \equiv a \pmod p$). Verified on all `16224` odd-prime tests in `Sign.py`.

### 4.2 Dyadic Induction at Unmarked Ramified $p = 2 \mid M_+$ and Polynomial Integrality Criterion

For ramified $p = 2$ ($D_0 \equiv 2,3 \pmod 4$, $\mathcal{O}_{F_2} = \mathbb{Z}_2[\sqrt{D_0}]$), write $y^{2^k} = a_k + b_k\sqrt{D_0}$. Then $b_{k+1} = 2 a_k b_k$ gives $2^k \mid b_k$ by induction (`formal/SparseSigns.lean:6-14`), and $a_{k+1} = a_k^2 + D_0 b_k^2$.
- Base $k = 1$: $b_1 = 2 a_0 b_0$ is even, so $a_2 - a_1 = (a_1^2 - a_1) + D_0 b_1^2 \equiv 0 \pmod 2$.
- Step $k \to k + 1$ ($k \ge 1$): Assuming $2^k \mid (a_{k+1} - a_k)$, since $k \ge 1$, $a_{k+1} + a_k$ is even, so $2^{k+1} \mid (a_{k+1} - a_k)(a_{k+1} + a_k)$. Meanwhile $2^{2k} \mid b_k^2$ and $2^{2k+2} \mid b_{k+1}^2$ with $2k \ge k + 1$. Hence
  $$a_{k+2} - a_{k+1} = (a_{k+1} - a_k)(a_{k+1} + a_k) + D_0(b_{k+1}^2 - b_k^2) \equiv 0 \pmod{2^{k+1}}.$$
Thus $a_{k+1} \equiv a_k \pmod{2^k}$ for all $k \ge 1$, whence $2 a_m \equiv 2 a_{m-1} \pmod{2^m}$ for all $m \ge 1$ (including $m = 1$, since $2a_1 - 2a_0$ is even).

For any sequence $(c_k)_{k=0}^j$ in $\mathbb{Z}_p$ placed on layer $j - k$ (conductor $p^{j-k}$) of $R_{p^j}$, its unique polynomial is $P(q) = c_0 + \sum_{k=1}^j (c_k - c_{k-1}) E_k(q)$, where $E_k(q) = p^{-k}\sum_{t=0}^{p^k-1} q^{t p^{j-k}}$. Reading coefficients from $q^1$ upward shows $P(q) \in R_{p^j} \iff c_k \equiv c_{k-1} \pmod{p^k}$ for all $1 \le k \le j$. Moreover $V_p$ acts on $R_{p^s} \to R_{p^{s+1}}$ as multiplication by $\Phi_{p^{s+1}}(q) \in \mathbb{Z}_p[q]$, preserving integrality (`58-qwitt-trace.md:143-146`). Since $v_+ = u/2$ locally at unmarked ramified $2$ ($u \in \mathbb{Z}_2^\times$), $2v_+ = u \in \mathbb{Z}_2^\times$ pairs with $\tau_j(y)$ to $u \cdot \operatorname{Tr}(\tau_j(y))$ (ghosts $2 u a_k$), which lies in $R_{2^j}$ for all $y \in \mathcal{O}_{F_2}$.

**New sharpened vector for unmarked ramified $2^j \parallel M_+$ ($j \ge 1$):** Consider $w_{\mathrm{sharp}} := v_+ (1 + q^{N/2}) e_{B_+}$. In $R_{2^j}$, $1 + q_{2^j}^{2^{j-1}} = 2 \cdot \frac{1 + q_{2^j}^{2^{j-1}}}{2}$ has ghost $2$ on layers $0, \dots, j-1$ and $0$ on layer $j$, and Parseval norm $\sqrt{2}$. Pairing $w_{\mathrm{sharp}}$ against $\tau_j(y)$ multiplies by $v_+ \cdot 2 / 2^j = u / 2^j$ on layers $r = 0, \dots, j-1$, producing $u \cdot \frac{1}{2^{j-1}} \cdot \frac{1}{2}\operatorname{Tr}(y^{2^{j-r}}) = \frac{u}{2^{j-1}} a_{j-r}$ on layer $r \in \{0, \dots, j-1\}$, which corresponds to the polynomial $u\big(a_1 + \sum_{k=1}^{j-1}(a_{k+1} - a_k)E_k(q_{2^{j-1}})\big) \in R_{2^{j-1}}$ because $2^k \mid (a_{k+1} - a_k)$ holds for all $k \ge 1$ **without doubling**! Pairing against $V_2(x)$ reduces by adjunction to $[2 v_+ e_{B_+}, x] \in \mathbb{Z}_2$. Hence $U^{-1}(v_+(1+q^{N/2})e_{B_+}) \in \mathscr{D}_N$ always, with norm $\sqrt{2}\,l_+/\sqrt{B_+}$ (overhead $+\tfrac12\log 2$, verified on all `28` applicable cases in `Sign.py`).

### 4.3 Primes $p^j \parallel B_\pm$ and the Complete Exact Dichotomy for $v_\pm e_{B_\pm} \in D$

At $p^j \parallel B_\pm$, pairing $v e_{p^j}$ with $q_p^a V_p^{j-k}\tau_k(y)$ ($0 \le k \le j$, $y \in \Gamma_p$) evaluates to $\operatorname{Tr}_{F_p/\mathbb{Q}_p}(v \cdot y^{p^k}/p^k)$ (`Sparse.md:32`). Analyzing every case reveals an exact, asymmetric dichotomy:

1. **Minus sign ($v_- e_{B_-}$): ZERO factor-of-2 loss everywhere!**
   - At unmarked ramified $p \mid B_-$: in $\mathcal{O}_{F_p} = \mathbb{Z}_p[\beta]$ ($\beta = \pi$ for odd $p$, $\beta = \sqrt{D_0}$ for $p=2$), $v_- = \frac{u_0}{2\beta}$ ($u_0 \in \mathbb{Z}_p^\times$), so $\operatorname{Tr}(v_- y^{p^k}/p^k) = u_0 b_k/p^k \in \mathbb{Z}_p$ since $p^k \mid b_k$ inductively (for odd $p$, $(\pi^2)^{(p-1)/2} = (pu)^{(p-1)/2}$ has valuation $(p-1)/2 \ge 1$; for $p=2$, $b_{k+1} = 2a_k b_k$).
   - At marked unramified or odd ramified $p \mid B_-$: $v_{\mathfrak{m}}(y^{p^k}/p^k) \ge p^k - e_v k \ge 1$ for $k \ge 1$, so $y^{p^k}/p^k \in \Gamma_p$ directly.
   - At marked ramified $p = 2 \mid B_-$:
     - If $D_0 \equiv 2 \pmod 4$: $y = 2a_0' + b_0\sqrt{D_0} \in \mathfrak{p}_2$ implies $2 \mid a_k$ and $2^{2k} \mid b_k$ for all $k \ge 0$; since $v_- = \frac{u_0\sqrt{D_0}}{4}$, $\operatorname{Tr}(v_- y^{2^k}/2^k) = u_0(D_0/2)(b_k/2^k) \in \mathbb{Z}_2$.
     - If $D_0 \equiv 3 \pmod 4$: $v_- = \frac{u_0\sqrt{D_0}}{2}$, so $\operatorname{Tr}(v_- y^{2^k}/2^k) = u_0 D_0 (b_k/2^k) \in \mathbb{Z}_2$ since $2^k \mid b_k$.
   - **Conclusion:** $U^{-1}(v_- e_{B_-}) \in \mathscr{D}_N$ holds **unconditionally without the factor of $2$** (verified on all `70/70` lattice cases in `Sign.py`), giving $\inf L \le h + \log l_- - \tfrac12\log B_-$.

2. **Plus sign ($v_+ e_{B_+}$): Exact 3-case ramified-at-2 obstruction!**
   - $U^{-1}(2 v_+ e_{B_+}) \in \mathscr{D}_N$ holds always (at marked ramified $p=e=2$, $v_{\mathfrak{p}_2}(2 y^{2^k}/2^k) \ge 2 + (2^k - 2k) \ge 2 \ge 1$, covering $k=1,2$).
   - $U^{-1}(v_+ e_{B_+}) \in \mathscr{D}_N$ (without the factor of $2$) holds **if and only if** $(F, \Gamma, N)$ avoids all three of:
     - **(P1)** $2$ unmarked ramified ($2^j \parallel M_+$), $D_0 \equiv 3 \pmod 4$, $j \ge 1$: fails at $j = 1$ with $y = \sqrt{D_0}$ (`NC-3a`).
     - **(P2)** $2$ unmarked ramified ($2^j \parallel M_+$), $D_0 \equiv 2 \pmod 4$, $j \ge 2$: passes at $j = 1$ ($a_1 - a_0 = a_0^2 - a_0 + D_0 b_0^2 \equiv 0 \pmod 2$), fails for all $j \ge 2$ with $y = 1 + \sqrt{D_0}$ (`NC-3b`).
     - **(P3)** $2$ marked ramified ($2^j \parallel B_+$), $D_0 \equiv 2 \pmod 4$, $j \ge 1$: $v_+ = u/4$ and $y = \sqrt{D_0} \in \mathfrak{p}_2$ gives $\operatorname{Tr}(v_+ y^2/2) = u D_0 / 4 \equiv \frac{1}{2} \pmod{\mathbb{Z}_2}$ at $k = 1$ and $k = 2$ (`NC-4`). (By contrast, for $D_0 \equiv 3 \pmod 4$ marked ramified $2$, $v_+ = u/2$ and $y \in \mathfrak{p}_2$ implies $a_0 \equiv b_0 \pmod 2 \implies 4 \mid a_1, 4 \mid a_2$, and $2^k \mid a_k$ for all $k \ge 1$, so $v_+ e_{B_+} \in D$ with zero loss!)
   - Verified as an exact biconditional on all `70` lattice cases in `Sign.py` (`33` IN, `37` OUT, zero discrepancies).

### 4.4 Exact Sharpness of the $+\log 2$ Upper Endpoint (Even Over Arbitrary Finite Scalar Extensions $E$)

Let $F = \mathbb{Q}(\sqrt{D_0})$ with $D_0 = 2q$ ($q \ge 3$ odd squarefree, so $D_0 \equiv 2 \pmod 4$), $\Gamma = \mathfrak{p}_2 \mathfrak{p}_q$, and $N = 2$ ($B_+ = B_- = 2$). Then $v_+ = \frac{1}{4q}$, $l_+/\sqrt{2} = \frac{1}{4q}$, $v_- = \frac{\sqrt{2q}}{4q}$, and $l_-/\sqrt{2} = \frac{1}{2\sqrt{2q}} > \frac{1}{2q} = 2(l_+/\sqrt{2})$ (since $q \ge 3 \implies 2q > \sqrt{2q}$, in fact $q \ge 3$ gives $\sqrt{2q} \ge \sqrt{6} > 2$, so $\frac{1}{2\sqrt{2q}} = \frac{\sqrt{2q}}{4q} > \frac{2}{4q} = \frac{1}{2q}$). Thus $\min_\pm(l_\pm/\sqrt{B_\pm}) = \frac{1}{4q}$.

Now let $E$ be **any** number field, $T$ **any** Hermitian $\mathcal{O}_E$-line (possibly non-principal) of degree $h = \widehat{\deg}_E T$, and $\psi : T_E \to \mathscr{D}_2 \otimes E$ **any** nonzero $E$-linear map. Express $\psi(t)$ in ghost coordinates on layers $0, 1$ ($q = 1, -1$) as
$$\psi(t) = \big(\phi_{u_0}(t) + \phi_{w_0}(t)\sqrt{D_0},\; \phi_{u_1}(t) + \phi_{w_1}(t)\sqrt{D_0}\big),$$
defining four $E$-linear coordinate maps $\phi_{u_0}, \phi_{u_1}, \phi_{w_0}, \phi_{w_1} : T_E \to E$, where $E$ carries its standard trivial Hermitian line structure ($\mathcal{O}_E$, degree $0$, archimedean norm $|\cdot|_\nu$). At each finite place $w$ of $E$ (over rational prime $\ell$), let $t_w$ be a local generator of $T_w$ and pick $\alpha_w \in E_w^\times$ with $|\alpha_w|_w = \|\psi\|_w$, so $(u_0, w_0, u_1, w_1) := \alpha_w^{-1}\psi(t_w)$ lies in $\mathscr{D}_2 \otimes \mathcal{O}_{E,w}$. We split by residue prime $\ell$:
- **$w \mid 2$** ($q \in \mathcal{O}_{E,w}^\times$, $(\mathscr{J}_2)_2 = J_1(\mathbb{Z}_2[\sqrt{D_0}], 1)$): Since $\sqrt{D_0}, 2 \in \mathfrak{p}_2$, the four elements $V_2(\sqrt{D_0}) = (2\sqrt{D_0}, 0)$, $\tau_1(\sqrt{D_0}) = (2q, \sqrt{D_0})$, $q\tau_1(\sqrt{D_0}) = (2q, -\sqrt{D_0})$, and $\tau_1(2) = (4, 2)$ all belong to $(\mathscr{J}_2)_2$. Pairing via $[\cdot,\cdot]_2 = \frac{1}{2}\operatorname{Tr}((\cdot)_0 + (\cdot)_1)$ yields:
  1. Against $V_2(\sqrt{D_0})$: $2 D_0 w_0 = 4q w_0 \in \mathcal{O}_{E,w} \implies w_0 \in \frac{1}{4}\mathcal{O}_{E,w} = \frac{1}{4q}\mathcal{O}_{E,w}$.
  2. Against $\tau_1(\sqrt{D_0})$ and $q\tau_1(\sqrt{D_0})$: $2q(u_0 \pm w_1) \in \mathcal{O}_{E,w} \implies u_0 \pm w_1 \in \frac{1}{2}\mathcal{O}_{E,w} = \frac{1}{2q}\mathcal{O}_{E,w}$, whence $4u_0 \in \mathcal{O}_{E,w}$ and $w_1 \in \frac{1}{4}\mathcal{O}_{E,w} = \frac{1}{4q}\mathcal{O}_{E,w}$ (and if $w_1 = 0$, directly $u_0 \in \frac{1}{2q}\mathcal{O}_{E,w}$).
  3. Against $\tau_1(2)$: $4u_0 + 2u_1 \in \mathcal{O}_{E,w}$; since $4u_0 \in \mathcal{O}_{E,w}$, this forces $2u_1 \in \mathcal{O}_{E,w}$, i.e. $u_1 \in \frac{1}{2}\mathcal{O}_{E,w} = \frac{1}{2q}\mathcal{O}_{E,w}$.
- **$w \mid p \mid q$** ($p$ odd dividing $q$, so $2, q/p \in \mathcal{O}_{E,w}^\times$): Since $p \nmid 2$, $R_2 \otimes \mathbb{Z}_p \cong \mathbb{Z}_p \times \mathbb{Z}_p$ splits integrally and $(\mathscr{J}_2)_p = \Gamma_p \times \Gamma_p$ with $\Gamma_p = p\mathbb{Z}_p + \sqrt{D_0}\mathbb{Z}_p$. Testing against $(p, 0), (0, p), (\sqrt{D_0}, 0), (0, \sqrt{D_0}) \in (\mathscr{J}_2)_p$ yields $p u_0, p u_1, D_0 w_0, D_0 w_1 \in \mathcal{O}_{E,w}$, hence $u_0, u_1 \in \frac{1}{p}\mathcal{O}_{E,w} = \frac{1}{2q}\mathcal{O}_{E,w}$ and $w_0, w_1 \in \frac{1}{p}\mathcal{O}_{E,w} = \frac{1}{4q}\mathcal{O}_{E,w}$.
- **$w \nmid 2q$** ($2q \in \mathcal{O}_{E,w}^\times$): $(\mathscr{J}_2)_\ell = \mathcal{O}_{F_\ell} \times \mathcal{O}_{F_\ell}$ is self-dual, giving $u_0, u_1, w_0, w_1 \in \mathcal{O}_{E,w} = \frac{1}{2q}\mathcal{O}_{E,w} = \frac{1}{4q}\mathcal{O}_{E,w}$.

Combining all finite places $w$ of $E$ gives exact local operator-norm bounds: $\|\phi_{w_1}\|_w \le |1/(4q)|_w \|\psi\|_w$ unconditionally, and when $\phi_{w_1} = 0$, also $\|\phi_{u_0}\|_w, \|\phi_{u_1}\|_w \le |1/(2q)|_w \|\psi\|_w$ and $\|\phi_{w_0}\|_w \le |1/(4q)|_w \|\psi\|_w$. At each infinite embedding $\nu : E \hookrightarrow \mathbb{C}$, $\|\psi(t)\|_\nu^2 = |\phi_{u_0}(t)|_\nu^2 + |\phi_{u_1}(t)|_\nu^2 + 2q(|\phi_{w_0}(t)|_\nu^2 + |\phi_{w_1}(t)|_\nu^2)$, so $\|\phi_{u_0}\|_\nu, \|\phi_{u_1}\|_\nu \le \|\psi\|_\nu$ and $\|\phi_{w_0}\|_\nu, \|\phi_{w_1}\|_\nu \le \frac{1}{\sqrt{2q}}\|\psi\|_\nu$. Applying the product formula on $E$ ($\mathcal{L}(\phi) = \widehat{\deg}_E T - \widehat{\deg}_E \mathcal{O}_E = h$ for any nonzero $\phi : T_E \to E$, and $[E:\mathbb{Q}]^{-1}\sum_{w<\infty}\log|1/m|_w = \log m$):
- If $\phi_{w_1} \ne 0$: $h = \mathcal{L}(\phi_{w_1}) \le \mathcal{L}(\psi) + \log(4q) - \log\sqrt{2q}$, hence $\mathcal{L}(\psi) \ge h + \log\frac{\sqrt{2q}}{4q} > h + \log\frac{1}{2q}$.
- If $\phi_{w_1} = 0$: at least one of $\phi_{u_0}, \phi_{u_1}, \phi_{w_0}$ is nonzero; if $\phi_{u_0} \ne 0$ or $\phi_{u_1} \ne 0$, then $h \le \mathcal{L}(\psi) + \log(2q) \implies \mathcal{L}(\psi) \ge h + \log\frac{1}{2q}$; otherwise $\phi_{w_0} \ne 0$ gives $\mathcal{L}(\psi) \ge h + \log\frac{\sqrt{2q}}{4q} > h + \log\frac{1}{2q}$.

Since $2 v_+ e_2 \in \mathscr{D}_2$ achieves $\mathcal{L} = h + \log\frac{1}{2q}$, we obtain the **exact equality** over arbitrary finite scalar extensions and arbitrary (possibly non-principal) Hermitian lines $T$:
$$\inf L = h + \log\frac{1}{2q} = h + \min_\pm(\log l_\pm - \tfrac12\log B_\pm) + \log 2.$$
Verified by exact SVP in `Sign.py` for $D_0 \in \{6, 10, 14\}$ at $N = 2$ and $N = 4$ (all giving $\lambda_1^2 / \mathrm{ref} = 4$ identically), by direct ghost-coordinate checks on the full dual $\mathbb{Z}$-basis $B_{\mathscr{D}_2}$ (plus local verification of $\tau_1(2) \in (\mathscr{J}_2)_2 \setminus (\mathscr{J}_2)_q$) for $q \in \{3, 5, 7\}$, and by pure-plus doubling at $N = 8$ for $D_0 \in \{6, 10\}$.

---

## 5. Audit of Companion Files, Support Wording, Upstream Context, and Non-Circularity

1. **`rounds/093/check.py` (`lines 12-36`):**
   - **Coverage bug flagged:** `rounds/093/check.py:13` sets `d in [2, 3, 6, 7, -1, -2]` at $p = 2$. Because $(-1)\cdot 7 = -7 \equiv 1 \pmod 8$ is a 2-adic square, `7` and `-1` duplicate the same isomorphism class in $\mathbb{Q}_2^\times/(\mathbb{Q}_2^\times)^2$, while the 6th ramified class $2 \cdot 5 \equiv 10 \equiv -6 \pmod{16}$ is **omitted** (verified in `Sign.py` Suite 1).
   - **Scope limitation:** `check.py` checks only scalar recurrences in $\mathbb{Z}[\sqrt{d}]$; it constructs no q-Witt lattice $\mathscr{J}_N$, no trace dual $\mathscr{D}_N$, no half-integer ring $\mathbb{Z}[\frac{1+\sqrt{D_0}}{2}]$ ($D_0 \equiv 1\pmod 4$), no straightening map $U$, and no lower-bound cyclotomic evaluation tests. `studies/Sign/Sign.py` closes all of these gaps.
2. **`formal/SparseSigns.lean` (`lines 6-30`, checked via `rounds/093/lean.txt:3-9`):**
   - `SparseSigns.dyadic` proves $2^n \mid B_n$ cleanly.
   - `SparseSigns.squareStep` (`lines 16-21`) proves $a^2 + D(tx)^2 - b^2 = 2txy + Dt^2x^2$, which conflates $b_{k+1}$ with $tx = a - b$ and omits $-D b_k^2$ relative to the true recurrence step $(a_{k+1}^2 + D_0 b_{k+1}^2) - (a_k^2 + D_0 b_k^2)$.
   - `SparseSigns.extraction` and `threshold` (`lines 23-30`) are 1-line `linarith` rearrangements; as `rounds/093/Status.md:9` honestly notes, all lattice and field arguments remain handwritten.
3. **Support wording (`Sparse.md:12`):**
   - "A single supported conductor in the bad part suffices for the upper bound" refers specifically to conductor $1$ in the $R_{B_\pm}$ factor of $R_N = R_{B_\pm} \otimes R_{M_\pm}$. In the good factor $R_{M_\pm}$, full support across all divisors of $M_\pm$ (constant $1$ in $R_{M_\pm}$, or $1+q^{N/2}$ in the sharpened unmarked-ramified-2 construction) is required; collapsing $R_{M_\pm}$ to conductor $1$ too fails dual membership at unmarked unramified primes (`NC-6` in `Sign.py`).
4. **Relation to `IR63`, `IR65`, `IR65a`, `Barrier.md`, and `MASTER_PLAN.md`:**
   - Over $F = \mathbb{Q}$, `IR63 §11` (`brox/34f5e722/research/independent/65-qwitt-minimum.md:304-314`, Theorem 3) decomposes $N = AB$ ($A$ marked, $B$ unmarked) and obtains shortest dual length $1/(g\sqrt{A})$ at conductor $m = 1$ in $R_A$ with $2B$ orthogonal copies — the exact $d = 1$ ancestor of `Sparse.md`'s $B_+$.
   - In `IR65 §9` (`brox/472f66f8/research/independent/67-qwitt-planes.md:262-285`, Theorem 3, eq. (16)), pure-conductor homogeneous rational-order-linear maps $\mathscr{T}_{N,b}(C)_{\mathbb{Q}} \to \mathscr{D}_{N,\mathbb{Q}}$ incur $(1-\eta_p)(j-v_p(m))\log p$ at unmarked unramified primes (separating them from marked-or-ramified primes, analogous to $B_-$), while `IR65a` (`67a-qwitt-divided.md:47-56`) isolates the bottom Frobenius images $I_{s,0}(C)$ inside divided-power coefficients. `Sparse.md` explains why ordinary line comparisons over quadratic fields split further into $B_+$ (marked only) on $F^+$ and $B_-$ (marked or ramified) on $F^-$, feeding directly into `rounds/093/Amplify.md:5,25` (combined with `rounds/092/Barrier.md:19-28` and `rounds/091/Separation.md:5-9`).
   - **Non-circularity:** Neither `Sparse.md` nor our audit invokes abc, Vojta, or any P0 target inequality. Every deduction uses only the pinned local q-Witt lattices and Parseval/trace-dual structures. P0 remains open (`brox/main/MASTER_PLAN.md:18,97`; `rounds/093/Status.md:9`; `rounds/094/Status.md:9`).

---
