# Conditional proof of `Visibility.md` (A) from IR56 Theorem 2

- **Primary target**: `rounds/082/Visibility.md:1-50` (specifically formula `(A)` at lines `12-16`, restricted recurrence at lines `18-22`, odd-$p$ estimate at line `5`, dyadic threshold and bound `(B)` at lines `6, 26-32`, global consequence at lines `34-40`, and quadratic obstruction at lines `44-50`)

---

## Main claim

We attacked the identification `(A)` in `rounds/082/Visibility.md:12-14`,
$$
t_k = \ell - \frac{f n m - R_j(m)}{f n (p-1)}, \qquad j = k-1,\; n = p^j,\; m = \min(e, \ell),
$$
directly from IR56 Theorem 2 (`brox/894e4a13/research/independent/58-qwitt-trace.md:200-281`), HQ1 (`brox/main/manuscript/47-higher-ramified-qwitt.md:7-53`), QL3 (`brox/main/manuscript/54-qwitt-refinement-and-limit.md:60-88`), and IR55 §4.2 (`brox/f3bcdeb3/research/independent/57-qwitt-euler.md:125-141, 170-174, 190-276`), without assuming any shortcut from `rounds/082/Visibility.md` or `rounds/082/check.py`.

### Result of the Attack

1. **No counterexample to `(A)` or the dyadic threshold exists under the intended $C$-submodule hypotheses.** Under the upstream $q$-Witt/trace-dual inputs listed in §3 (`H1`–`H6`), formula `(A)`, the restricted $\kappa$-subspace recurrence $R_j(m)/f = \sum_{i=0}^j \varphi(p^{j-i}) A_i$, the odd-$p$ lower bound $t_k \ge \ell - \min(e,\ell)/(p-1)$, the exact dyadic threshold $t_k = 0 \iff 2^k \ell \le e$, the quantitative bound `(B)`, the global dyadic Jensen inequality, and the quadratic upper bound $t_k \le m 2^{-i_0} < 2 m^2 / e$ all hold rigorously for every finite local extension $L/\mathbb{Q}_p$, including nontrivial residue fields ($f \ge 2$), tame and wild ramification ($e \ge 2$, $p \mid e$), non-monomial Eisenstein relations with nontrivial unramified coefficients $c_i \in U \setminus \mathbb{Z}_p$, both marks $\epsilon \in \{0, 1\}$, and lengths $\ell > e$ (where $J \otimes_{\mathbb{Z}_p} O_k$ has higher $p$-power torsion).
2. **Five compressed or unstated steps in `rounds/082/Visibility.md` are exposed and proved explicitly below:**
   - **(G1) Mandatory $C$-submodule hypothesis on $J$ and length range $0 \le \ell \le d_C + \epsilon$.** `Visibility.md:16` invokes cyclicity of the ambient quotient to write $J = \pi^{-\ell} C / C$. This requires $J \subseteq S_0(\epsilon)$ to be a $C$-submodule (supplied by $C$-linearity of $\lambda : E^+ \to S_0(\epsilon)$ in `58-qwitt-trace.md:261`), not merely a $\mathbb{Z}_p$-submodule. Dropping the $C$-submodule requirement breaks `(A)` and the dyadic threshold at the same $\mathbb{Z}_p$-length (exact counterexample `NC1` in §9: at $p=2, f=2, e=2, k=1$, $J' = \langle \pi^{-2}, \pi^{-1}\rangle_{\mathbb{Z}_2}$ has $\mathbb{Z}_2$-length $2 = f \cdot 1$ yet $t_1(J') = 1/2 \neq 0 = t_{(A)}(\ell=1)$).
   - **(G2) Omitted inclusion $H \subseteq \theta_k D^{>}$.** `Visibility.md:16` represents the comparison kernel as classes $x/\theta_k \bmod D$ for $x \bmod \theta_k D \in \ker \gamma_k$ without checking $x/\theta_k \in D^{>} = \pi^{-(d_C+\epsilon)} D$. This does *not* follow from $D \subseteq \theta_k D^{>}$, which fails already at tame unmarked $(p, e, d_C, \epsilon) = (2, 3, 2, 0)$ where $\theta_k D^{>} = 2\pi^{-2} D = \pi D \subsetneq D$. Instead $H \subseteq \theta_k D^{>}$ holds specifically because $H = M_k \cap (0 \times L \otimes O_k[1/p]) \subseteq D_k^{\mathrm{tr}}(\epsilon) \cap (0 \times L \otimes O_k[1/p]) = 0 \times \theta_k D^{>}$ by trace integrality $M_k \subseteq D_k^{\mathrm{tr}}(\epsilon)$ (`58-qwitt-trace.md:120, 229-234`).
   - **(G3) Compressed odd-$p$ bridge $\pi^\ell x \in \theta_k D \iff \bar{x} \in Y[q]/(q^n - 1)$.** At odd $p \ge 3$, $\theta_k = \zeta_p - 1 \in O_k$ satisfies $\theta_k^{p-1} O_k = p O_k$, so $\theta_k D \neq p D$; replacing $\theta_k$ by $p$ in the comparison map destroys `(A)` (negative control `NC2` at $p=3, f=2, e=2, k=1, \ell=1$: $t_{\mathrm{bad}} = 0 \neq 1/2$). We supply two independent proofs (Lemma 2) that the equivalence $\pi^\ell x \in \theta_k D \iff (x \bmod \theta_k D) \in Y[q]/(q^n-1)$ is nevertheless exact at every prime $p$.
   - **(G4) Pure $p$-torsion of $K \cap (J \otimes O_k)$ even when $\ell > e$.** For wildly ramified traits with $d_C + \epsilon > e$, inputs with $e < \ell \le d_C + \epsilon$ produce higher $p$-power torsion in $J \otimes O_k$. We prove (Proposition 1) that $p \cdot K = 0$ always (since $p \in \theta_k O_k$), so $\operatorname{length}_{\mathbb{Z}_p}(K \cap (J \otimes O_k)) = \dim_{\mathbb{F}_p} \ker(\gamma_k|_{Y[q]/(q^n-1)})$ remains exact for $\ell > e$.
   - **(G5) Implicit dependence of $R_j(m)$ on $C/p^2C$ and perfectness of $\kappa$ for $f \ge 2$.** Although written $R_j(m)$ in `Visibility.md:12`, at wildly ramified places $R_j(m)$ depends on the Eisenstein polynomial modulo $p^2$ (not only on $(p, f, e, j, m)$): at $(p, f, e) = (2, 2, 4)$, $m = 2$, the monomial trait $\pi^4 = 2\omega$ gives $R_2(2) = 4, t_3 = 1/2$ and $R_3(2) = 8, t_4 = 1/2$, whereas the non-monomial trait $\pi^4 = 2(1 + \omega\pi)$ gives $R_2(2) = 6, t_3 = 3/4$ and $R_3(2) = 10, t_4 = 5/8$ (negative control `NC6`). Furthermore, well-definedness of $A_i = \dim_\kappa \phi(Y_i)$ when $f \ge 2$ uses Frobenius-semilinearity of $\phi$ and $\rho$ over the perfect field $\kappa = \mathbb{F}_{p^f}$ and vanishing of binomial cross-terms modulo $pC$ even when $p \mid e$ and $v_\pi(\widetilde{y}) = e/p$ (Proposition 4).
3. **Independent exact trace-lattice verification (`studies/Kernel/Kernel.py`).** `rounds/082/Visibility.md:42` explicitly notes that `rounds/082/check.py` only selects columns in IR55 ghost matrices at $f = 1$ and does *not* verify the trace-dual identification. Our script `studies/Kernel/Kernel.py` builds $M_k = W_k(C)$, $J_k(\epsilon)$, the trace pairing $\langle x, y \rangle_k = t_k \operatorname{Tr}_k(x y)$, and $D_k^{\mathrm{tr}}(\epsilon)$ directly in rational ghost space across 30 local traits ($p \in \{2,3,5\}$, $f \in \{1,2,3\}$, $e \in \{1,\dots,8\}$, unramified/tame/wild, monomial and non-monomial Eisenstein over $U$), verifying **170** trace-dual stages (76 with $f \ge 2$, 98 wild, 48 tame, 104 with full basis ring-closure checks), **1,029** exact $(trait, k, \epsilon, \ell)$ evaluations (322 with $f \ge 2$, 393 with $\ell > e$) with **0 disagreements** across all three independent pipelines, **858** dyadic cases (34 exact boundary equalities $2^k \ell = e$, 102 first-survival layers), **213** direct truncation quotient checks, **2** exact global dyadic Jensen checks, and **6** deliberate failing negative controls.

---

## 2. Notation Disambiguation Across Source Notes

Seven symbols collide across the cited the source notes notes. Throughout this document we use the disambiguated symbols in the rightmost column:

| Colliding symbol | Meaning in source A | Meaning in source B | Disambiguated symbol here |
|---|---|---|---|
| $D, D_i$ | $C[q]/\Phi_{p^i}(q) = C \otimes O_i$ (`47-higher-ramified-qwitt.md:8`, `Visibility.md:12`) | Trace dual $\{z : \operatorname{Tr}_j(z J_j(\epsilon)) \subset R_j\}$ (`58-qwitt-trace.md:19`) | $D_i^{\mathrm{cyc}} := C \otimes_{\mathbb{Z}_p} O_i$ and $D_j^{\mathrm{tr}}(\epsilon)$ |
| $m$ | $p^k - p^j$ (`58-qwitt-trace.md:206`) | $\min(e, \ell)$ (`Visibility.md:12`) | $m := \min(e, \ell)$ (write $\varphi(p^k)$ for $p^k - p^{k-1}$) |
| $n$ | $\varphi(p^r)$ (`57-qwitt-euler.md:257`) | $p^j = p^{k-1}$ (`Visibility.md:12`) | $n := p^j = p^{k-1}$ and $N_r := \varphi(p^r)$ |
| $S$ | $C / pC$ (`57-qwitt-euler.md:190`) | $S_0(\epsilon) = D_0^{\mathrm{tr}}(\epsilon)/C$ (`Comparison.md:5`, `58-qwitt-trace.md:21`) | $\overline{C} := C/pC$ and $S_r(\epsilon) := D_r^{\mathrm{tr}}(\epsilon)/M_r$ |
| $J$ | Marked $q$-Witt ideal $J_j(\epsilon) \subset M_j$ (`58-qwitt-trace.md:10`) | Differential image $J \subseteq S_0(\epsilon)$ (`Comparison.md:5`, `Visibility.md:3`) | $J_r^{\mathrm{id}}(\epsilon) \subset M_r$ and $J \subseteq S_0(\epsilon)$ |
| $F$ | $q$-Witt Frobenius $S_k \to S_{k-1}$ (`58-qwitt-trace.md:31`) | Residue Frobenius $y \mapsto y^p$ on $C/pC$ (`Visibility.md:18`) | $F_p$ ($q$-Witt Frobenius) and $\phi(y) = y^p$ (residue Frobenius) |
| $t_k$ | $q^0$-coefficient functional $R_k \to \mathbb{Z}_p$ (`58-qwitt-trace.md:122`) | Normalized single-layer image length (`Visibility.md:3`) | $\mathrm{ct}_k : R_k \to \mathbb{Z}_p$ and $t_k(\ell)$ |

---

## 3. Fixed Setup and Explicit External Hypotheses

Let $L/\mathbb{Q}_p$ be a finite extension with integer ring $C$, uniformizer $\pi$, maximal ideal $\mathfrak{m} = \pi C$, ramification index $e = v_\pi(p) \ge 1$, residue field $\kappa = C/\mathfrak{m} \cong \mathbb{F}_{p^f}$ of degree $f \ge 1$, maximal unramified subring $U \cong W(\kappa) \subset C$, and different exponent $d_C = v_\pi(\mathfrak{D}_{L/\mathbb{Q}_p})$. Let $\epsilon \in \{0, 1\}$ be the mark, and fix a layer $k \ge 1$ with $j := k - 1 \ge 0$ and $n := p^j = p^{k-1}$.

Set $R_r := \mathbb{Z}_p[q]/(q^{p^r}-1)$, $O_0 := \mathbb{Z}_p$, $O_r := \mathbb{Z}_p[q]/\Phi_{p^r}(q) \cong \mathbb{Z}_p[\zeta_{p^r}]$ for $r \ge 1$, $D_r^{\mathrm{cyc}} := C \otimes_{\mathbb{Z}_p} O_r$, and $\theta_k := q^{p^{k-1}} - 1 = q^n - 1 \in O_k$. All unmarked tensor products are over $\mathbb{Z}_p$.

- **H1 (Wagner $q$-Witt foundations).** For $p$-torsion-free $A$, the joint ghost map embeds $W_r(A) = q\text{-}W_{p^r}(A)$ into $\prod_{i=0}^r (A \otimes O_i)$ with exact sequence $0 \to W_{r-1}(A) \xrightarrow{V_p} W_r(A) \xrightarrow{\mathrm{gh}_1} A \otimes O_r \to 0$; $F_p$ forgets the top layer, $V_p$ multiplies lower layers by $p$ and appends $0$, $\tau_r(a)$ has ghost $a^{p^{r-i}}$ at layer $i$, and $W_r(\mathbb{Z}_p) = R_r$ (`47-higher-ramified-qwitt.md:9-14`, `54-qwitt-refinement-and-limit.md:12`, `57-qwitt-euler.md:56`). *Source note*: these citations invoke Ferdinand Wagner, *q-Witt vectors and q-Hodge complexes*, `arXiv:2410.23078` (October 8, 2025 PDF), §§2.13–2.15, Lemmas 2.17, 2.23, Corollaries 2.35, 2.37; that preprint is not cached locally under `$the source notes` (the locally cached PDF `papers/pdf/wagner-q-hodge.pdf` is Wagner's October 9, 2025 paper *q-Hodge complexes over the Habiro ring*, which cites `arXiv:2410.23078` as `[Wag24]` on p. 10 and p. 82).
- **H2 (HQ1 recursive graph description).** Writing $M_r := W_r(C)$, $E_k := D_k^{\mathrm{cyc}} / \theta_k D_k^{\mathrm{cyc}} = (C/pC)[q]/(q^n - 1)$, and $B_k := M_{k-1} / p M_{k-1}$, there is a canonical ring homomorphism $\gamma_k : E_k \to B_k$ fixing $q$ and sending $y \in C/pC$ to $g_j(y) := \tau_j(\widetilde{y}^p) \bmod p M_j$ such that
  $$
  M_k = \{(u, v) \in M_{k-1} \times D_k^{\mathrm{cyc}} : u \bmod p = \gamma_k(v \bmod \theta_k)\}
  $$
  (`47-higher-ramified-qwitt.md:16-28`).
- **H3 (IR56 marked ideals and trace duals).** The marked ideal $J_r^{\mathrm{id}}(\epsilon) = \langle q^a V_p^{r-t}\tau_t(y) : 0 \le t \le r,\, a \ge 0,\, y \in \mathfrak{m}^\epsilon \rangle_{\mathbb{Z}_p} \subset M_r$ fits in the exact sequence $0 \to J_{r-1}^{\mathrm{id}}(\epsilon) \xrightarrow{V_p} J_r^{\mathrm{id}}(\epsilon) \to \mathfrak{m}^\epsilon \otimes O_r \to 0$ (`58-qwitt-trace.md:10-14, 79-99`). With $\operatorname{Tr}_r$ the coefficientwise field trace on $L \otimes_{\mathbb{Q}_p} R_r[1/p]$, the trace dual $D_r^{\mathrm{tr}}(\epsilon) := \{z : \operatorname{Tr}_r(z J_r^{\mathrm{id}}(\epsilon)) \subset R_r\}$ satisfies $M_r \subseteq D_r^{\mathrm{tr}}(\epsilon)$, $S_r(\epsilon) := D_r^{\mathrm{tr}}(\epsilon)/M_r$ has $\mathbb{Z}_p$-length $f p^r (d_C + \epsilon)$, and $F_p : D_k^{\mathrm{tr}}(\epsilon) \twoheadrightarrow D_{k-1}^{\mathrm{tr}}(\epsilon)$ is surjective (`58-qwitt-trace.md:16-31, 118-157`).
- **H4 (IR56 Theorem 2 and §6.1 single-layer map).** For $h = 1$ ($a = \theta_k = q^n - 1$, $b = \Phi_{p^k}(q)$, $A = O_k$), the single-layer map
  $$
  \alpha : S_0(\epsilon) \otimes O_k \xrightarrow{\;\times a\;} \ker(F_p : S_k(\epsilon) \to S_{k-1}(\epsilon))
  $$
  sends $z + D_k^{\mathrm{cyc}} \in D_0^{\mathrm{tr}}(\epsilon) \otimes O_k / (C \otimes O_k)$ to $(0, \theta_k z) + M_k \in D_k^{\mathrm{tr}}(\epsilon) / M_k$, and fits into the exact sequence `58-qwitt-trace.md:220-224` (`QL3` supplies the Tor names `54-qwitt-refinement-and-limit.md:67-87`).
- **H5 (IR56 §6.1 / IR47 §2 $C$-linear evaluation frame).** The differential evaluation map $\lambda : E^+ \to S_0(\epsilon) = \pi^{-(d_C+\epsilon)} C / C$ (`49-logarithmic-lines.md:52-96`, `58-qwitt-trace.md:261-271`) is $C$-linear, so its image $J := \operatorname{im}(\lambda) \subseteq S_0(\epsilon)$ is a $C$-submodule of $C$-length $\ell \in \{0, 1, \dots, d_C + \epsilon\}$.
- **H6 (IR55 Lemma 2 unit $u_{r-1, 1}$ and division identity).** For $r \ge 1$, $u_{r-1, 1} := p^{-1}\tau_{r-1}(p^p) - 1$ belongs to $W_{r-1}(\mathbb{Z}_p)^\times = R_{r-1}^\times$, and for every $z \in C$ one has $\tau_r(pz) = p\tau_r(z) + V_p(u_{r-1, 1}\tau_{r-1}(z^p))$ in $M_r$ (`57-qwitt-euler.md:125-140, 170-174`).

---

## 4. Exact Trace-Dual Kernel from IR56 Theorem 2 and HQ1

We first unpack IR56 Theorem 2 at $h = 1$ completely, resolving **(G2)** and **(G4)**.

### Proposition 1 (Single-layer trace-dual kernel and pure $p$-torsion)
Assume **H1–H4**. Let $D := D_k^{\mathrm{cyc}} = C \otimes O_k$, $D^{>} := \{z \in L \otimes_{\mathbb{Q}_p} O_k[1/p] : \operatorname{Tr}(z (\mathfrak{m}^\epsilon \otimes O_k)) \subseteq O_k\}$, and $H := M_k \cap (0 \times L \otimes_{\mathbb{Q}_p} O_k[1/p])$ (identified with its top component in $L \otimes_{\mathbb{Q}_p} O_k[1/p]$). Then:
1. $D_0^{\mathrm{tr}}(\epsilon) = \pi^{-(d_C + \epsilon)} C$, $S_0(\epsilon) = \pi^{-(d_C+\epsilon)} C / C$, and $D^{>} = D_0^{\mathrm{tr}}(\epsilon) \otimes O_k = \pi^{-(d_C+\epsilon)} D$, so $S^{>} := D^{>} / D = S_0(\epsilon) \otimes O_k$.
2. $\ker(F_p : D_k^{\mathrm{tr}}(\epsilon) \to D_{k-1}^{\mathrm{tr}}(\epsilon)) = 0 \times \theta_k D^{>}$.
3. $\theta_k D \subseteq H \subseteq \theta_k D^{>}$, and $H = \{x \in D : (x \bmod \theta_k D) \in \ker \gamma_k\}$.
4. The kernel $K := \ker(\alpha : S_0(\epsilon) \otimes O_k \to \ker(F_p : S_k(\epsilon) \to S_{k-1}(\epsilon)))$ equals $(\theta_k^{-1} H) / D \subseteq D^{>} / D$. Multiplication by $\theta_k$ induces an $R_k$-module isomorphism
   $$
   K = (\theta_k^{-1} H) / D \xrightarrow[\sim]{\;\times \theta_k\;} H / \theta_k D = \ker(\gamma_k : E_k \to B_k).
   $$
5. $p \cdot K = 0$, so every subgroup of $K$ is an $\mathbb{F}_p$-vector space whose $\mathbb{Z}_p$-length equals its $\mathbb{F}_p$-dimension.

**Proof.**
1. At $r = 0$, $R_0 = \mathbb{Z}_p$, $M_0 = C$, $J_0^{\mathrm{id}}(\epsilon) = \pi^\epsilon C$, so $D_0^{\mathrm{tr}}(\epsilon) = \{z \in L : \operatorname{Tr}_{L/\mathbb{Q}_p}(z \pi^\epsilon C) \subseteq \mathbb{Z}_p\} = \pi^{-\epsilon} \mathfrak{D}_{L/\mathbb{Q}_p}^{-1} = \pi^{-(d_C+\epsilon)} C$. For $D^{>}$, expand $z = \sum_{r=0}^{\varphi(p^k)-1} z_r \otimes q^r \in L \otimes_{\mathbb{Q}_p} O_k[1/p]$ in the free $\mathbb{Z}_p$-basis $\{1, q, \dots, q^{\varphi(p^k)-1}\}$ of $O_k$. Since $1 \in O_k$ and $\operatorname{Tr}$ is $O_k[1/p]$-linear (`58-qwitt-trace.md:16, 209`), testing against $\pi^\epsilon C \otimes 1$ forces $\operatorname{Tr}_{L/\mathbb{Q}_p}(z_r \pi^\epsilon C) \subseteq \mathbb{Z}_p$ for every $r$, i.e. $z_r \in D_0^{\mathrm{tr}}(\epsilon)$. Conversely, $z \in D_0^{\mathrm{tr}}(\epsilon) \otimes O_k$ satisfies $\operatorname{Tr}(z (\pi^\epsilon C \otimes O_k)) \subseteq \mathbb{Z}_p \cdot O_k = O_k$. Since $O_k$ is free over $\mathbb{Z}_p$, $D^{>}/D = (D_0^{\mathrm{tr}}(\epsilon)/C) \otimes O_k = S_0(\epsilon) \otimes O_k$.
2. In $R_k[1/p] \cong R_{k-1}[1/p] \times O_k[1/p]$ (CRT on $q^{p^k}-1 = (q^n - 1)\Phi_{p^k}(q)$), an element $f(q) \in R_k = \mathbb{Z}_p[q]/(q^{p^k}-1)$ vanishes on the low factor iff the monic polynomial $a = q^n - 1$ divides $f$ in $\mathbb{Z}_p[q]$, i.e. $f = a g$ with $g \in \mathbb{Z}_p[q]/\Phi_{p^k}(q) = O_k$. Hence $R_k \cap (0 \times O_k[1/p]) = 0 \times \theta_k O_k$ (`58-qwitt-trace.md:229`). An element of $L \otimes R_k[1/p]$ in $\ker F_p$ has the form $(0, w)$ with $w \in L \otimes O_k[1/p]$. For $y \in J_k^{\mathrm{id}}(\epsilon)$ with top projection $y^{>} \in \mathfrak{m}^\epsilon \otimes O_k$, we have $\operatorname{Tr}_k((0, w) y) = (0, \operatorname{Tr}(w y^{>}))$. Since $J_k^{\mathrm{id}}(\epsilon) \twoheadrightarrow \mathfrak{m}^\epsilon \otimes O_k$ is surjective (**H3**, `58-qwitt-trace.md:82-84`), $(0, w) \in D_k^{\mathrm{tr}}(\epsilon)$ iff $\operatorname{Tr}(w (\mathfrak{m}^\epsilon \otimes O_k)) \subseteq \theta_k O_k$, iff $\operatorname{Tr}((\theta_k^{-1} w)(\mathfrak{m}^\epsilon \otimes O_k)) \subseteq O_k$, iff $w \in \theta_k D^{>}$.
3. By **H2** (`47-higher-ramified-qwitt.md:21-24`), $(0, x) \in M_k$ iff $x \in D$ and $\gamma_k(x \bmod \theta_k D) = 0$. In particular $\theta_k D \subseteq H \subseteq D$. For the upper inclusion **(G2)**, **H3** gives $M_k \subseteq D_k^{\mathrm{tr}}(\epsilon)$ (`58-qwitt-trace.md:120`), so intersecting both sides with $0 \times L \otimes O_k[1/p]$ and applying (2) yields $H \subseteq \theta_k D^{>}$.
4. By (2)–(3), $\alpha$ maps $z + D \in D^{>}/D$ to $(0, \theta_k z) + M_k \in \ker(F_p : S_k(\epsilon) \to S_{k-1}(\epsilon))$, and is well-defined because $\theta_k D \subseteq H \subseteq M_k$. A coset $z + D$ lies in $\ker \alpha$ iff $(0, \theta_k z) \in M_k$, iff $\theta_k z \in H$, iff $z \in \theta_k^{-1} H$. Since $\theta_k D \subseteq H \subseteq \theta_k D^{>}$, we have $D \subseteq \theta_k^{-1} H \subseteq D^{>}$, so $K = (\theta_k^{-1} H) / D$. Since $\theta_k$ is a non-zero-divisor in $O_k[1/p]$, multiplication by $\theta_k$ yields the $R_k$-module isomorphism $K \xrightarrow{\sim} H / \theta_k D = \ker \gamma_k$.
5. In $O_k = \mathbb{Z}_p[q]/\Phi_{p^k}(q)$, $\Phi_{p^k}(q) = \Phi_p(q^n) = \Phi_p(1 + \theta_k) = \theta_k^{p-1} + \sum_{s=1}^{p-2} \binom{p}{s+1}\theta_k^s + p = 0$, whence $p \in \theta_k O_k$ (specifically $p = -\theta_k^{p-1} u(\theta_k)^{-1}$ with $u(\theta_k) \in O_k^\times$). Thus $p D \subseteq \theta_k D$, so $E_k = D / \theta_k D$ is killed by $p$, and therefore $K \cong \ker \gamma_k \subseteq E_k$ satisfies $p \cdot K = 0$. $\square$

*Remark (Why **(G2)** is nontrivial).* At $p = 2, e = 3, d_C = 2, \epsilon = 0$ (tame unmarked), $\theta_k = -2$ and $D^{>} = \pi^{-2} D$, so $\theta_k D^{>} = 2\pi^{-2} D = \pi D \subsetneq D$. Here $H \subseteq \pi D$ holds because every $x \in H$ satisfies $x^2 \equiv 0 \pmod{2C}$, forcing $v_\pi(x) \ge \lceil 3/2 \rceil = 2 \ge 1$. In general, $M_k \subseteq D_k^{\mathrm{tr}}(\epsilon)$ guarantees $H \subseteq \theta_k D^{>}$ uniformly without case analysis.

---

## 5. Exact Submodule Intersection and Proof of Formula `(A)`

We now prove the key intersection step **(G3)** cleanly for every prime $p$ (odd and $p=2$), every $f \ge 1$, every $e \ge 1$, and every $0 \le \ell \le d_C + \epsilon$.

### Lemma 2 (Submodule intersection modulo $\theta_k D$)
Let $D = C \otimes_{\mathbb{Z}_p} O_k$, $\theta_k = q^n - 1 \in O_k$ ($n = p^{k-1}$), $\ell \ge 0$, and $m := \min(e, \ell)$. Define
$$
X_\ell := \{x \in D : \pi^\ell x \in \theta_k D\} = D \cap (\pi^{-\ell} \theta_k D).
$$
Then $\theta_k D \subseteq X_\ell \subseteq D$, and under the canonical identification $E_k = D / \theta_k D = (C/pC)[q]/(q^n - 1)$ (`47-higher-ramified-qwitt.md:17-19`),
$$
X_\ell / \theta_k D = Y[q]/(q^n - 1) = \left\{\sum_{r=0}^{n-1} y_r q^r : y_r \in Y\right\} \subseteq E_k, \qquad Y := \pi^{e-m} C / pC.
$$
In particular, $\dim_{\mathbb{F}_p}(X_\ell / \theta_k D) = f n m$.

We give two independent proofs.

**Proof A (Quotient $C$-module annihilator).**
Because $\theta_k \in O_k$ acts on the second factor of $D = C \otimes_{\mathbb{Z}_p} O_k$, the lattice $\theta_k D = C \otimes_{\mathbb{Z}_p} (\theta_k O_k)$ is a $C$-submodule of $D$. In particular $\pi^\ell (\theta_k D) \subseteq \theta_k D$, so $\theta_k D \subseteq X_\ell$. For any $x \in D$, letting $\bar{x} := x \bmod \theta_k D \in D / \theta_k D$,
$$
x \in X_\ell \iff \pi^\ell x \in \theta_k D \iff \pi^\ell \cdot \bar{x} = 0 \quad \text{in } D / \theta_k D.
$$
Now $O_k / \theta_k O_k = \mathbb{Z}_p[q]/(\Phi_{p^k}(q), q^n - 1) = \mathbb{Z}_p[q]/(p, q^n - 1) = \mathbb{F}_p[q]/(q^n - 1)$, since $\Phi_{p^k}(q) = 1 + q^n + \dots + q^{(p-1)n} \equiv p \pmod{q^n - 1}$. Tensoring with $C$ over $\mathbb{Z}_p$ gives the $C$-module isomorphism
$$
D / \theta_k D \cong C \otimes_{\mathbb{Z}_p} \big(\mathbb{F}_p[q]/(q^n - 1)\big) \cong (C/pC)[q]/(q^n - 1) = \bigoplus_{r=0}^{n-1} (C/\pi^e C) \cdot q^r,
$$
where $\pi^\ell$ acts coefficientwise on each summand $C/\pi^e C$. On $C/\pi^e C$, $\pi^\ell c \equiv 0 \pmod{\pi^e C}$ iff $v_\pi(c) \ge \max(0, e - \ell) = e - \min(e, \ell) = e - m$, i.e. $c \bmod pC \in \pi^{e-m} C / pC = Y$. Therefore $X_\ell / \theta_k D = \operatorname{Ann}_{D/\theta_k D}(\pi^\ell) = Y[q]/(q^n - 1)$. Since $Y = \pi^{e-m} C / \pi^e C$ has $C$-length $m$ and $\kappa = C/\pi C \cong \mathbb{F}_{p^f}$, $\dim_{\mathbb{F}_p}(Y) = f m$, so $\dim_{\mathbb{F}_p}(X_\ell / \theta_k D) = f n m$. $\square$

**Proof B (Explicit $\mathbb{Z}_p[\theta_k]$-basis decomposition — clarifying odd $p$).**
Put $\zeta := q^n \in O_k$ so $\theta_k = \zeta - 1$ satisfies $\Phi_p(1 + \theta_k) = 0$. Then $O_k = \mathbb{Z}_p[\theta_k][q]/(q^n - (1+\theta_k))$ is free over $\mathbb{Z}_p[\theta_k]$ with basis $1, q, \dots, q^{n-1}$, and $\mathbb{Z}_p[\theta_k]$ is free over $\mathbb{Z}_p$ with basis $1, \theta_k, \dots, \theta_k^{p-2}$. Hence
$$
D = \bigoplus_{r=0}^{n-1} B \cdot q^r, \qquad B := C \otimes_{\mathbb{Z}_p} \mathbb{Z}_p[\theta_k] = \bigoplus_{s=0}^{p-2} C \cdot \theta_k^s.
$$
Multiplying the basis elements of $B$ by $\theta_k$ gives $\theta_k \cdot \theta_k^s = \theta_k^{s+1}$ for $0 \le s \le p-3$, while $\theta_k \cdot \theta_k^{p-2} = \theta_k^{p-1} = -p - \sum_{s=1}^{p-2} \binom{p}{s+1}\theta_k^s$. Therefore
$$
\theta_k B = p C \oplus C \theta_k \oplus C \theta_k^2 \oplus \dots \oplus C \theta_k^{p-2}.
$$
Writing $x = \sum_{r=0}^{n-1} \left(\sum_{s=0}^{p-2} c_{r,s} \theta_k^s\right) q^r \in D$ ($c_{r,s} \in C$), we have $\pi^\ell x \in \theta_k D$ iff for every $0 \le r < n$, $\pi^\ell c_{r,0} \in pC$ and $\pi^\ell c_{r,s} \in C$ ($1 \le s \le p-2$). The conditions for $s \ge 1$ hold automatically because $c_{r,s} \in C$, while $\pi^\ell c_{r,0} \in pC = \pi^e C \iff c_{r,0} \in \pi^{e-m} C$. Reducing modulo $\theta_k D$ maps $x \mapsto \sum_{r=0}^{n-1} (c_{r,0} \bmod pC) q^r$, yielding $X_\ell / \theta_k D = Y[q]/(q^n - 1)$ directly. $\square$

*Remark (Why $\theta_k$ cannot be replaced by $p$ at odd $p$).* Proof B shows explicitly that at odd $p$, $\theta_k B$ contains $C\theta_k \oplus \dots \oplus C\theta_k^{p-2}$ without a factor of $p$, whereas $p B = p C \oplus \bigoplus_{s=1}^{p-2} p C \theta_k^s \subsetneq \theta_k B$. Substituting $p$ for $\theta_k$ in the comparison map destroys `(A)` (`NC2` in §9).

### Theorem 3 (Proof of `Visibility.md` formula `(A)`, odd-$p$ estimate, and truncation subtraction)
Assume **H1–H5**. Let $J \subseteq S_0(\epsilon)$ be a $C$-submodule of $C$-length $\ell$ ($0 \le \ell \le d_C + \epsilon$), so $J = \pi^{-\ell} C / C$, and set $m := \min(e, \ell)$, $Y := \pi^{e-m} C / pC$, and
$$
R_j(m) := \operatorname{rank}_{\mathbb{F}_p}\!\Big(\gamma_k\big|_{Y[q]/(q^n - 1)} : Y[q]/(q^n - 1) \longrightarrow B_k\Big).
$$
Then the normalized single-layer image length $t_k(\ell) := \operatorname{length}_{\mathbb{Z}_p}(\alpha(J \otimes O_k)) / (f \varphi(p^k))$ satisfies:
1. **Exact formula `(A)`** (`rounds/082/Visibility.md:14`):
   $$
   t_k(\ell) = \ell - \frac{f n m - R_j(m)}{f n (p-1)}.
   $$
2. **Odd-$p$ lower bound** (`rounds/082/Visibility.md:5`): for every prime $p$, $t_k(\ell) \ge \ell - m/(p-1)$; in particular, at odd $p \ge 3$, every nonzero $J$ ($\ell \ge 1$) satisfies $t_k(\ell) \ge \ell - \min(e, \ell)/(p-1) \ge \ell (p-2)/(p-1) > 0$ at every layer $k \ge 1$.
3. **Truncated comparison subtraction** (`rounds/082/Visibility.md:16`, `rounds/082/Comparison.md:5-11`): for any $C$-submodule $P \subseteq J$ of $C$-length $c \le \ell$ (in particular $P = J \cap p^h S_0(\epsilon)$, which is a $C$-submodule of $S_0(\epsilon)$),
   $$
   \frac{\operatorname{length}_{\mathbb{Z}_p}\big(\alpha(J \otimes O_k) / \alpha(P \otimes O_k)\big)}{f \varphi(p^k)} = t_k(\ell) - t_k(c).
   $$

**Proof.**
1. Because $S_0(\epsilon) = \pi^{-(d_C+\epsilon)} C / C$ is a cyclic $C$-module over the discrete valuation ring $C$, its unique $C$-submodule of $C$-length $\ell \in [0, d_C+\epsilon]$ is $J = \pi^{-\ell} C / C$ (note **(G1)**: $C$-linearity of $\lambda$ is essential here). Since $O_k$ is free of rank $\varphi(p^k) = n(p-1)$ over $\mathbb{Z}_p$, we have $J \otimes O_k = (\pi^{-\ell} D)/D \subseteq D^{>}/D = S^{>}$ (using $\ell \le d_C + \epsilon$) and $\operatorname{length}_{\mathbb{Z}_p}(J \otimes O_k) = f \ell \varphi(p^k) = f \ell n (p-1)$.
   By the first isomorphism theorem,
   $$
   \operatorname{length}_{\mathbb{Z}_p}(\alpha(J \otimes O_k)) = f \ell n (p-1) - \operatorname{length}_{\mathbb{Z}_p}\big(K \cap (J \otimes O_k)\big).
   $$
   By Proposition 1(4), $K = (\theta_k^{-1} H)/D$, and multiplication by $\theta_k$ induces an isomorphism
   $$
   K \cap (J \otimes O_k) = \frac{(\theta_k^{-1} H) \cap (\pi^{-\ell} D)}{D} \xrightarrow[\sim]{\;\times \theta_k\;} \frac{H \cap (\pi^{-\ell} \theta_k D)}{\theta_k D} = \frac{H \cap X_\ell}{\theta_k D}.
   $$
   Since both $H$ and $X_\ell$ contain $\theta_k D$, passing to $E_k = D / \theta_k D$ and applying Proposition 1(3) and Lemma 2 gives
   $$
   \frac{H \cap X_\ell}{\theta_k D} = \ker(\gamma_k) \cap \frac{X_\ell}{\theta_k D} = \ker\!\Big(\gamma_k\big|_{Y[q]/(q^n-1)}\Big).
   $$
   By Proposition 1(5) (resolving **(G4)** even when $\ell > e$), this group is killed by $p$, so its $\mathbb{Z}_p$-length equals its $\mathbb{F}_p$-dimension. By rank-nullity on the $\mathbb{F}_p$-linear map $\gamma_k|_{Y[q]/(q^n-1)}$ and Lemma 2 ($\dim_{\mathbb{F}_p}(Y[q]/(q^n-1)) = f n m$),
   $$
   \operatorname{length}_{\mathbb{Z}_p}\big(K \cap (J \otimes O_k)\big) = \dim_{\mathbb{F}_p} \ker\!\Big(\gamma_k\big|_{Y[q]/(q^n-1)}\Big) = f n m - R_j(m).
   $$
   Dividing $\operatorname{length}_{\mathbb{Z}_p}(\alpha(J \otimes O_k)) = f \ell n (p-1) - (f n m - R_j(m))$ by $f \varphi(p^k) = f n (p-1)$ yields `(A)`.
2. Since $R_j(m) \ge 0$, `(A)` immediately gives $t_k(\ell) = \ell - m/(p-1) + R_j(m)/(fn(p-1)) \ge \ell - m/(p-1)$. For odd $p \ge 3$ and $\ell \ge 1$, $m \le \ell$ gives $t_k(\ell) \ge \ell(1 - 1/(p-1)) = \ell(p-2)/(p-1) > 0$.
3. Flatness of $O_k$ over $\mathbb{Z}_p$ preserves $P \otimes O_k \subseteq J \otimes O_k$, hence $\alpha(P \otimes O_k) \subseteq \alpha(J \otimes O_k)$. Subtracting $\mathbb{Z}_p$-lengths and dividing by $f \varphi(p^k)$ gives $t_k(\ell) - t_k(c)$. $\square$

---

## 6. Restricted IR55 §4.2 Recurrence for Arbitrary Residue Degree $f \ge 1$ and Wild Ramification

We now verify `rounds/082/Visibility.md:18-22` directly from **H1, H2, H6** and `57-qwitt-euler.md:228-276`, paying explicit attention to nontrivial residue fields ($f \ge 2$) and wild ramification ($p \mid e$) (resolving **(G5)**).

Let $\overline{C} := C/pC$. Because $U \cong W(\kappa) \subset C$, the inclusion $\kappa = U/pU \hookrightarrow \overline{C}$ gives $\overline{C}$ a canonical $\kappa$-algebra structure $\overline{C} \cong \kappa[\bar{\pi}]/(\bar{\pi}^e)$ of $\kappa$-dimension $e$. Define the truncated valuation $v : \overline{C} \to \{0, 1, \dots, e-1, \infty\}$ by $v(0) = \infty$ and $v(y) = v_\pi(\widetilde{y})$ for any lift $\widetilde{y} \in C$ of $y \neq 0$ (well-defined because $v_\pi(pC) = e$).

### Proposition 4 (Frobenius-semilinearity of $\phi$ and $\rho$ at arbitrary $p, f, e$)
Define $\phi : \overline{C} \to \overline{C}$ by $\phi(y) = y^p$, and $\rho : \ker \phi \to \overline{C}$ by $\rho(y) = (\widetilde{y}^p / p) \bmod pC$ for any lift $\widetilde{y} \in C$ of $y \in \ker \phi$. Then:
1. $\phi$ is a well-defined Frobenius-semilinear map over $\kappa$ ($\phi(cy) = c^p \phi(y)$ for $c \in \kappa$), with $\ker \phi = \pi^{\lceil e/p \rceil} C / pC$.
2. $\rho$ is well-defined (independent of the lift $\widetilde{y}$), additive on $\ker \phi$ even when $p \mid e$ and $v(y) = e/p$, and Frobenius-semilinear over $\kappa$ ($\rho(cy) = c^p \rho(y)$).
3. Because $\kappa = \mathbb{F}_{p^f}$ is perfect, for every $\kappa$-subspace $Y \subseteq \overline{C}$, both $\phi(Y)$ and $\rho(Y \cap \ker \phi)$ are $\kappa$-subspaces of $\overline{C}$, hence $Y' := \phi(Y) + \rho(Y \cap \ker \phi)$ is a $\kappa$-subspace of $\overline{C}$ satisfying $\dim_\kappa Y' \le \dim_\kappa Y$.
4. At $p = 2$, for every nonzero $y \in \ker \phi$, $\rho(y) \neq 0$ and $v(\rho(y)) = 2 v(y) - e \in [0, e-2]$; in particular $\rho$ is injective on $\ker \phi$ when $p = 2$.

**Proof.**
1. Immediate from $(cy)^p = c^p y^p$ and $v_\pi(\widetilde{y}^p) = p v_\pi(\widetilde{y}) \ge e \iff v_\pi(\widetilde{y}) \ge \lceil e/p \rceil$.
2. For $y \in \ker \phi$, $\widetilde{y}^p \in pC$, so $\widetilde{y}^p / p \in C$. Changing the lift to $\widetilde{y} + p w$ ($w \in C$) changes $\widetilde{y}^p / p$ by $\sum_{r=1}^{p-1} \binom{p}{r} p^{r-1} \widetilde{y}^{p-r} w^r + p^{p-1} w^p$; since $p \mid \binom{p}{r}$ for $1 \le r \le p-1$ and $p - 1 \ge 1$, every term lies in $pC$, so $\rho(y)$ is lift-independent. For additivity on $y_1, y_2 \in \ker \phi$,
   $$
   \frac{(\widetilde{y}_1 + \widetilde{y}_2)^p - \widetilde{y}_1^p - \widetilde{y}_2^p}{p}
   = \sum_{r=1}^{p-1} \frac{\binom{p}{r}}{p}\, \widetilde{y}_1^r \widetilde{y}_2^{p-r}.
   $$
   Here $\binom{p}{r}/p \in \mathbb{Z}$, and since $v_\pi(\widetilde{y}_i) \ge e/p$ for $i = 1, 2$, every product $\widetilde{y}_1^r \widetilde{y}_2^{p-r}$ has $v_\pi$-valuation at least $r(e/p) + (p-r)(e/p) = e = v_\pi(p)$ (even in the wildest boundary case $p \mid e$ and $v_\pi(\widetilde{y}_1) = v_\pi(\widetilde{y}_2) = e/p$), so $\widetilde{y}_1^r \widetilde{y}_2^{p-r} \in pC$ and the sum vanishes modulo $pC$ (`57-qwitt-euler.md:239`). For $c \in \kappa$ lifted to $u \in U$, $(u \widetilde{y})^p / p = u^p (\widetilde{y}^p / p) \equiv c^p \rho(y) \pmod{pC}$.
3. Since $\kappa = \mathbb{F}_{p^f}$ is perfect, $\lambda \mapsto \lambda^{1/p}$ is an automorphism of $\kappa$. For $Y \subseteq \overline{C}$ a $\kappa$-subspace and $\lambda \in \kappa$, $\lambda \phi(y) = \phi(\lambda^{1/p} y) \in \phi(Y)$ and (for $y \in Y \cap \ker \phi$) $\lambda^{1/p} y \in Y \cap \ker \phi$ gives $\lambda \rho(y) = \rho(\lambda^{1/p} y) \in \rho(Y \cap \ker \phi)$. Twisting the target by $\mathrm{Frob}_p^{-1}$ converts $\phi|_Y$ and $\rho|_{Y \cap \ker\phi}$ into $\kappa$-linear maps without changing $\kappa$-dimensions, so rank-nullity gives
   $$
   \dim_\kappa Y' \le \dim_\kappa \phi(Y) + \dim_\kappa \rho(Y \cap \ker \phi) \le \dim_\kappa \phi(Y) + \dim_\kappa(Y \cap \ker \phi) = \dim_\kappa Y.
   $$
4. At $p = 2$, any nonzero $y \in \ker \phi$ satisfies $\lceil e/2 \rceil \le v(y) \le e - 1$, hence $0 \le 2 v(y) - e \le e - 2 < e$. Because $v_\pi$ is a discrete valuation on the field $L$, $v_\pi(\widetilde{y}^2 / 2) = 2 v(y) - e < e$, so $\widetilde{y}^2/2 \notin 2C$ and $v(\rho(y)) = 2 v(y) - e$. $\square$

### Theorem 5 (Restricted IR55 §4.2 recurrence for $R_j(m)$)
Assume **H1, H2, H6**. For any $\kappa$-subspace $Y \subseteq \overline{C} = C/pC$ and any $r \ge 0$, define $G_r(Y) := \gamma_{r+1}(Y[q]/(q^{p^r}-1)) \subseteq M_r / p M_r$. Starting with $Y_0 := Y$, iterate $Y_{i+1} := \phi(Y_i) + \rho(Y_i \cap \ker \phi)$ and put $A_i := \dim_\kappa \phi(Y_i)$. Then for all $r \ge 0$,
$$
\dim_{\mathbb{F}_p} G_r(Y) = f \sum_{i=0}^r \varphi(p^{r-i}) A_i.
$$
In particular, for $Y = \pi^{e-m} C / pC$ and $r = j = k - 1$, $R_j(m) / f = \sum_{i=0}^j \varphi(p^{j-i}) A_i$ (`rounds/082/Visibility.md:18-22`).

**Proof.**
Put $x := q - 1 \in R_r$. Since $\gamma_{r+1} : E_{r+1} \to M_r / p M_r$ is a ring homomorphism fixing $q$ and restricting to $g_r(y) = \tau_r(\widetilde{y}^p) \bmod p M_r$ on $\overline{C}$ (**H2**, `47-higher-ramified-qwitt.md:25`), $g_r$ is $\mathbb{F}_p$-linear and $G_r(Y) = \operatorname{span}_{\mathbb{F}_p[x]} g_r(Y)$ (as $x^{p^r} \equiv q^{p^r} - 1 = 0 \pmod{p R_r}$). We induct on $r$:

- **Base $r = 0$:** $M_0 / p M_0 = \overline{C}$, $x = 0$, $g_0(y) = \phi(y)$, so $G_0(Y) = \phi(Y)$ has $\mathbb{F}_p$-dimension $f \dim_\kappa \phi(Y) = f \varphi(1) A_0$.
- **Step $r - 1 \to r$ ($r \ge 1$):** Set $N_r := \varphi(p^r) = p^r - p^{r-1}$. Reducing the top exact sequence $0 \to M_{r-1} \xrightarrow{V_p} M_r \xrightarrow{\mathrm{gh}_1} D_r^{\mathrm{cyc}} \to 0$ (**H1**) modulo $p$ remains exact because $D_r^{\mathrm{cyc}}$ is free over $\mathbb{Z}_p$ ($\operatorname{Tor}_1^{\mathbb{Z}_p}(D_r^{\mathrm{cyc}}, \mathbb{F}_p) = 0$):
  $$
  0 \longrightarrow M_{r-1} / p M_{r-1} \xrightarrow{V_p \bmod p} M_r / p M_r \xrightarrow{\mathrm{top}} \overline{C}[x]/(x^{N_r}) \longrightarrow 0,
  $$
  where $D_r^{\mathrm{cyc}}/p = \overline{C}[q]/\Phi_{p^r}(q) = \overline{C}[x]/(x^{N_r})$ since $\Phi_{p^r}(1+x) \equiv x^{N_r} \pmod p$.
  Using additivity of $g_r$, any $w \in G_r(Y)$ has the form
  $$
  w = \sum_{t=0}^{N_r - 1} x^t g_r(y_t) + \sum_{s=0}^{p^{r-1} - 1} x^s \cdot x^{N_r} g_r(y_{N_r + s}), \qquad y_t \in Y.
  $$
  Since $\mathrm{top}(g_r(y)) = \phi(y) \cdot x^0$ and $x^{N_r} = 0$ in $\overline{C}[x]/(x^{N_r})$, we get $\mathrm{top}(w) = \sum_{t=0}^{N_r - 1} \phi(y_t) x^t$. Thus:
  1. The image $\mathrm{top}(G_r(Y))$ equals $\bigoplus_{t=0}^{N_r-1} \phi(Y) x^t$, of $\mathbb{F}_p$-dimension $N_r \cdot f \dim_\kappa \phi(Y) = f \varphi(p^r) A_0$.
  2. $\mathrm{top}(w) = 0$ iff $y_t \in Y \cap \ker \phi$ for every $0 \le t < N_r$.

  Now apply the two ghost identities of IR55 §4.2 (`57-qwitt-euler.md:260-264`):
  - **Identity 1:** In $M_r$, $\Phi_{p^r}(q) \tau_r(\widetilde{y}^p)$ has top ghost $0$ and lower ghost $p (\widetilde{y}^p)^{p^{r-i}} = p ((\widetilde{y}^p)^p)^{p^{(r-1)-i}}$ at each $i \le r - 1$, matching $V_p \tau_{r-1}((\widetilde{y}^p)^p)$. By ghost injectivity (**H1**) and $\Phi_{p^r}(q) \equiv x^{N_r} \pmod p$, we obtain $x^{N_r} g_r(y) = V_p g_{r-1}(\phi(y))$ in $M_r/p M_r$ for all $y \in \overline{C}$.
  - **Identity 2:** For $y \in \ker \phi$, write $\widetilde{y}^p = p z$ ($z \in C$, $z \bmod p = \rho(y)$). By **H6**, $\tau_r(\widetilde{y}^p) = \tau_r(pz) = p\tau_r(z) + V_p(u_{r-1,1}\tau_{r-1}(z^p))$, so modulo $p M_r$, $g_r(y) = V_p(u_{r-1, 1} g_{r-1}(\rho(y)))$ with $u_{r-1,1} \in (R_{r-1}/pR_{r-1})^\times = (\mathbb{F}_p[x]/(x^{p^{r-1}}))^\times$.

  On ghosts, $V_p : M_{r-1} \to M_r$ commutes with multiplication by $q$ (hence by $x = q - 1$), and $x^t = 0$ on $M_{r-1}/p M_{r-1}$ for all $t \ge p^{r-1}$ (which occurs in the first sum when $p \ge 3$, since $N_r = (p-1)p^{r-1} > p^{r-1}$). Because $u_{r-1, 1}$ is a unit in $\mathbb{F}_p[x]/(x^{p^{r-1}})$, multiplying by $u_{r-1, 1}$ preserves the $\mathbb{F}_p[x]$-submodule $G_{r-1}(\rho(Y \cap \ker \phi))$. Hence as $y_t \in Y \cap \ker \phi$ ($0 \le t < p^{r-1}$) and $y_{N_r + s} \in Y$ ($0 \le s < p^{r-1}$) vary independently,
  $$
  \ker\big(\mathrm{top}\big|_{G_r(Y)}\big) = V_p\Big(G_{r-1}(\phi(Y)) + G_{r-1}(\rho(Y \cap \ker \phi))\Big) = V_p\big(G_{r-1}(Y_1)\big).
  $$
  By injectivity of $V_p \bmod p$, $\dim_{\mathbb{F}_p} G_r(Y) = f \varphi(p^r) A_0 + \dim_{\mathbb{F}_p} G_{r-1}(Y_1)$. Proposition 4(3) ensures $Y_1$ is again a $\kappa$-subspace of $\overline{C}$, so the induction hypothesis applies to $Y_1$ and completes the proof. $\square$

*Remark (Non-stationarity and wild Eisenstein dependence).* Unlike $Y_0 = \overline{C}$ in IR55 Theorem 5 (`57-qwitt-euler.md:255`), a proper subspace $Y_0 = \pi^{e-m} C/pC$ need not satisfy $Y_1 \subseteq Y_0$: e.g. at $p=2, e=3, m=1$, $Y_0 = \kappa \bar{\pi}^2$, $Y_1 = \kappa \bar{\pi}$, $Y_2 = \kappa \bar{\pi}^2$ oscillates with period $2$ (matching `rounds/082/Rounding.md:15`). Moreover, since $\rho$ reads the Eisenstein relation $\pi^e = p \sum_{i=0}^{e-1} c_i \pi^i \pmod{p^2}$, $R_j(m)$ depends on the $C/p^2 C$ algebra structure at wild traits (`NC6` in §9).

---

## 7. Dyadic Threshold ($p = 2$), Bound `(B)`, Global Consequence, and Quadratic Scale

Specialize to $p = 2$, $k \ge 1$, $j = k - 1$, $n = 2^j$, $m = \min(e, \ell)$. By Theorems 3 and 5,
$$
t_k(\ell) = \ell - m + \frac{R_j(m)}{f 2^j}, \qquad \frac{R_j(m)}{f 2^j} = \sum_{i=0}^{j-1} 2^{-i-1} A_i + 2^{-j} A_j.
$$
Note that the weight of $A_i$ is $2^{-i-1}$ for $0 \le i < j$ and $2^{-j} = 2 \cdot 2^{-j-1} > 2^{-j-1}$ for $i = j$.

### Theorem 6 (Exact dyadic visibility threshold, quantitative bounds, and quadratic obstruction)
Assume **H1–H5** at $p = 2$, with $0 \le \ell \le d_C + \epsilon$ and $m = \min(e, \ell)$. Then:
1. **Exact vanishing threshold** (`rounds/082/Visibility.md:6, 26-28`):
   $$
   t_k(\ell) = 0 \iff 2^k \ell \le e,
   $$
   including the equality boundary $2^k \ell = e$, for arbitrary $f \ge 1$ and arbitrary wild or tame ramification $e \ge 1$.
2. **Quantitative lower bound `(B)`** (`rounds/082/Visibility.md:30`): with $b := \lfloor e / 2^k \rfloor$,
   $$
   t_k(\ell) \ge \ell - m + \frac{\max\big(0,\, m(m+1) - b(b+1)\big)}{4 e}.
   $$
3. **Global dyadic consequence** (`rounds/082/Visibility.md:36-40`): for a number field of degree $d$ with completions $L_v/\mathbb{Q}_2$ of ramification/residue degrees $(e_v, f_v)$ ($\sum_{v\mid 2} f_v e_v = d$) and levels $k_v \ge K \ge 1$, writing $X := \sum_{v \mid 2} f_v \ell_v / d$ and $Z := \sum_{v \mid 2} f_v t_{k_v}(\ell_v) / d$,
   $$
   4 Z \ge \min(X, 1)^2 + 4 \max(X - 1, 0) - 4^{-K},
   $$
   and if $K \ge 1 + \lfloor \log_2 d \rfloor$, the $-4^{-K}$ term may be dropped.
4. **Quadratic upper bound and sharp obstruction** (`rounds/082/Visibility.md:46-50`): if $1 \le \ell = m \le e$ and $i_0 \ge 0$ is minimal with $2^{i_0 + 1} m > e$, then
   $$
   t_k(m) \le m \cdot 2^{-i_0} < \frac{2 m^2}{e}.
   $$
   For $e = 2^s$ ($s \ge 0$) and $m = 1$ (any $f \ge 1$ and any Eisenstein polynomial over $U$), $t_k(1) = 0$ for $1 \le k \le s$ and $t_k(1) = 1/e = 2^{-s}$ for every $k > s$.

**Proof.**
1. *(Forward: $2^k \ell \le e \implies t_k(\ell) = 0$.)* Since $k \ge 1$, $\ell \le e/2^k < e$, so $m = \ell$ and $t_k(\ell) = R_j(m)/(f 2^j)$. We prove by induction on $i \in \{0, \dots, j\}$ that $v(y) \ge e - 2^i m$ for every $y \in Y_i$: at $i = 0$ this holds on $Y_0 = \pi^{e-m} C / 2C$. Given the bound at $i \le j$, since $2^{i+1} m \le 2^{j+1} m = 2^k m \le e$, every $y \in Y_i$ satisfies $2 v(y) \ge 2e - 2^{i+1} m \ge e$, so $\phi(y) = 0$ (hence $A_i = 0$ and $Y_i \subseteq \ker \phi$). By Proposition 4(4), every nonzero $y \in Y_i$ has $v(\rho(y)) = 2 v(y) - e \ge e - 2^{i+1} m$, so every element of $Y_{i+1} = \rho(Y_i)$ satisfies the bound at $i + 1$. Thus $A_0 = \dots = A_j = 0$ and $t_k(\ell) = 0$.
2. *(Converse and bound `(B)`.)* For each integer $a \in \{1, \dots, m\}$ with $2^k a > e$ (equivalently $b < a \le m$), since $a \le m \le e < 2^{j+1} a$, there is a unique $i(a) \in \{0, \dots, j\}$ such that $2^{i(a)} a \le e < 2^{i(a)+1} a$. Set $y_a^{(0)} := \bar{\pi}^{e-a} \in Y_0$, of exact valuation $e - a$. For $0 \le r < i(a)$, $2^{r+1} a \le 2^{i(a)} a \le e$, so inductively $y_a^{(r)} \in Y_r \cap \ker \phi$ has exact valuation $e - 2^r a \in [\lceil e/2 \rceil, e-1]$, and by Proposition 4(4), $y_a^{(r+1)} := \rho(y_a^{(r)}) \in Y_{r+1}$ is nonzero with exact valuation $2(e - 2^r a) - e = e - 2^{r+1} a$. At $r = i(a)$, $v(y_a^{(i(a))}) = e - 2^{i(a)} a \ge 0$ satisfies $2 v(y_a^{(i(a))}) = 2e - 2^{i(a)+1} a < e$, so $\phi(y_a^{(i(a))}) \in \phi(Y_{i(a)})$ is nonzero of exact valuation $2e - 2^{i(a)+1} a \in [0, e-1]$.
   For each fixed $i \in \{0, \dots, j\}$, the elements $\{\phi(y_a^{(i)}) : i(a) = i\}$ have strictly decreasing (hence pairwise distinct) valuations in $\{0, \dots, e-1\}$, so by the strict ultrametric inequality over $\kappa$ they are $\kappa$-linearly independent in $\phi(Y_i)$. Thus $A_i \ge |\{a \in (b, m] : i(a) = i\}|$. Since the weight of $A_i$ is at least $2^{-i-1}$ and $2^{i(a)} a \le e \implies 2^{-i(a)-1} \ge a/(2e)$,
   $$
   \frac{R_j(m)}{f 2^j} \ge \sum_{i=0}^j 2^{-i-1} A_i \ge \sum_{a=b+1}^m 2^{-i(a)-1} \ge \sum_{a=b+1}^m \frac{a}{2e} = \frac{\max(0, m(m+1) - b(b+1))}{4e},
   $$
   proving `(B)`. In particular, if $2^k \ell > e$, then either $\ell > e$ (so $\ell - m \ge 1$) or $\ell = m > b$ (so $m(m+1) - b(b+1) \ge 2m > 0$), giving $t_k(\ell) > 0$ and completing (1).
3. *(Global dyadic bound.)* Put $w_v := f_v e_v / d$ (so $\sum_{v \mid 2} w_v = 1$), $x_v := \ell_v / e_v$, $y_v := m_v / e_v = \min(x_v, 1)$, and $g(x) := \max(x-1, 0) + \min(x, 1)^2 / 4$. Dividing `(B)` by $e_v$:
   - If $m_v \le b_v$, then $m_v \le e_v / 2^{k_v} \le e_v / 2^K$, so $m_v^2 - e_v^2 4^{-K} \le 0 = \max(0, m_v(m_v+1) - b_v(b_v+1))$.
   - If $m_v \ge b_v + 1$, then $b_v - m_v \le -1$, so $m_v(m_v+1) - b_v(b_v+1) - m_v^2 = m_v - b_v - b_v^2 > -b_v^2 \ge -e_v^2 4^{-K}$.
   In both cases $t_{k_v}(\ell_v) / e_v \ge g(x_v) - 4^{-K}/4$. On $[0, 1]$, $g'(x) = x/2$ increases from $0$ to $1/2$; on $[1, \infty)$, $g'(x) = 1 > 1/2$; hence $g$ is convex on $[0, \infty)$. Jensen's inequality gives $Z = \sum_{v \mid 2} w_v (t_{k_v}(\ell_v)/e_v) \ge g(X) - 4^{-K}/4$, i.e. $4 Z \ge 4 g(X) - 4^{-K}$. When $K \ge 1 + \lfloor \log_2 d \rfloor$, $2^{k_v} \ge 2^K > d \ge e_v$ forces $b_v = 0$ at every $v \mid 2$, so $m_v(m_v+1) - b_v(b_v+1) = m_v(m_v+1) \ge m_v^2$ and $4^{-K}$ drops out.
4. *(Quadratic upper bound and sharp obstruction.)* By (1), $A_i = 0$ for $0 \le i < i_0$. By Proposition 4(3), $\dim_\kappa Y_i \le \dim_\kappa Y_0 = m$, so $A_i \le m$ for all $i$. If $j < i_0$ then $t_k(m) = 0$; if $j \ge i_0$, the remaining weights sum to $\sum_{i=i_0}^{j-1} 2^{-i-1} + 2^{-j} = 2^{-i_0}$, giving $t_k(m) \le m \cdot 2^{-i_0} < 2 m^2 / e$ (as $2^{i_0+1} m > e$). For $e = 2^s$ and $m = 1$, $Y_0 = \kappa \bar{\pi}^{e-1}$ is $1$-dimensional; for $0 \le i < s$, Proposition 4(4) gives $Y_i = \kappa y_i$ with $v(y_i) = 2^s - 2^i \ge 2^{s-1}$ and $A_i = 0$; at $i = s$, $Y_s = \kappa u_s$ with $v(u_s) = 0$ (a unit in $\overline{C}$). For every $i \ge s$, squaring a unit gives a unit, so $Y_i$ stays $1$-dimensional generated by a unit, $\ker(\phi|_{Y_i}) = 0$, and $A_i = 1$. Hence $t_k(1) = 0$ for $k \le s$, and $t_k(1) = \sum_{i=s}^{j-1} 2^{-i-1} + 2^{-j} = 2^{-s} = 1/e$ for all $k > s$. $\square$

---

## 8. Independent Exact Trace-Lattice Verification (`studies/Kernel/Kernel.py`)

To close the gap explicitly flagged at `rounds/082/Visibility.md:42` ("They do not verify the trace-dual identification") and extend beyond $f = 1$ (`rounds/082/check.py`, `rounds/082/check_trace.py`), `studies/Kernel/Kernel.py` executes three independent exact stdlib-only pipelines over 30 local traits ($p \in \{2, 3, 5\}$, $f \in \{1, 2, 3\}$, $e \in \{1, \dots, 8\}$, unramified, tame, wild, monomial and non-monomial Eisenstein polynomials with nontrivial coefficients $c_i \in U \setminus \mathbb{Z}_p$):

1. **Pipeline 1 (Direct trace-lattice quotient and kernel — zero shortcuts):** Constructs exact integer ghost matrices for $M_k = W_k(C)$ and $J_k^{\mathrm{id}}(\epsilon)$ in $V_k = \prod_{i=0}^k (L \otimes O_i[1/p])$, verifies $q$-closure of $M_k$ and $J_k^{\mathrm{id}}(\epsilon)$ (and full basis ring-closure $M_k \cdot M_k \subseteq M_k$ on all 104 stages with $N_k \le 24$), constructs the exact scalar trace Gram matrix $\mathbf{G}$ from $\langle x, y \rangle_k = \mathrm{ct}_k \operatorname{Tr}_k(x y)$ (`58-qwitt-trace.md:125`), directly verifies $M_k \subseteq D_k^{\mathrm{tr}}(\epsilon)$, $v_p(\det(\mathbf{J}^T \mathbf{G} \mathbf{M})) = f p^k (d_C + \epsilon)$ (IR56 Theorem 1), exact lattice equality $\ker(F_p : D_k^{\mathrm{tr}}(\epsilon) \to D_{k-1}^{\mathrm{tr}}(\epsilon)) = 0 \times \theta_k (D_0^{\mathrm{tr}}(\epsilon) \otimes O_k)$ (IR56 Theorem 2), exact cofiber length $\operatorname{length}_{\mathbb{Z}_p}(M_{k-1}/F_p(M_k)) = f n e - R_j(e)$ over $\mathbb{Z}/p^2\mathbb{Z}$, and computes the exact $p$-local Smith Normal Form invariant factors of both $\alpha(J \otimes O_k) = (M_k + (0 \times \theta_k \pi^{-\ell} D_k^{\mathrm{cyc}}))/M_k$ and $K_{\mathrm{direct}}(\ell)$ inside $J \otimes O_k$ for every $0 \le \ell \le d_C + \epsilon$.
2. **Pipeline 2 (Direct HQ1 graph map restriction):** Directly evaluates $\gamma_k(q^a \omega^s \pi^b) = q^a \tau_{k-1}((\omega^s \pi^b)^p) \bmod p M_{k-1}$ in the basis of $M_{k-1}$ and computes exact $\mathbb{F}_p$-ranks $R_j^{\mathrm{HQ1}}(0..e)$ in descending $\pi$-exponent order.
3. **Pipeline 3 (IR55 §4.2 $\kappa$-subspace recurrence):** Runs exact finite-field arithmetic over $\kappa = \mathbb{F}_p[\omega]/(P(\omega))$ ($f \in \{1, 2, 3\}$) to compute $Y_0, \dots, Y_j$, $A_0, \dots, A_j$, and $R_j^{\mathrm{rec}}(m) = f \sum_{i=0}^j \varphi(p^{j-i}) A_i$.

### Exact Summary Counts (Matching `Kernel.py` Output 1-for-1)

| Metric | Exact Count |
|---|---:|
| Total `(trait, k, eps)` trace-dual stages verified | `170` |
| Stages with nontrivial residue field ($f \ge 2$) | `76` |
| Tame ramified stages ($e \ge 2, p \nmid e$) | `48` |
| Wildly ramified stages ($p \mid e$) | `98` |
| Full basis ring-closure stages ($N_k \le 24$, $M_k \cdot M_k \subseteq M_k$) | `104` |
| Direct IR56 Thm 1 & Thm 2 trace-dual lattice equality checks | `170` |
| Direct outer cofiber $Q_{k,k-1} = M_{k-1}/F_p(M_k)$ checks over $\mathbb{Z}/p^2\mathbb{Z}$ | `170` |
| Total `(trait, k, eps, ell)` 3-way exact comparisons (0 disagreements) | `1029` |
| Cases with $f \ge 2$ | `322` |
| Cases with $\ell > e$ (higher $p$-power torsion in $J \otimes O_k$, verified $p \cdot K = 0$) | `393` |
| Dyadic ($p = 2$) cases checked for threshold, `(B)`, and quadratic upper bound | `858` |
| Dyadic exact equality boundaries ($2^k \ell = e$, all giving $t_k = 0$) | `34` |
| Dyadic exact first-survival layers ($2^{k-1} \ell \le e < 2^k \ell$, all $t_k > 0$) | `102` |
| Direct nested-quotient truncation subtraction checks (`Comparison.md`) | `213` |
| Sharp $e = 8, f = 1$ checks ($k = 1..4$: $0, 0, 0, 1/8$) | `4` |
| Sharp $e = 4, f = 2$ checks ($k = 1..3$ direct, $k = 3..6$ recurrence: $0, 0, 1/4, \dots, 1/4$) | `7` |
| Wild Eisenstein divergence checks at $(p, f, e) = (2, 2, 4)$ | `1` |
| Exact rational multi-place global dyadic Jensen checks (with and without $4^{-K}$) | `2` |
| Deliberate failing negative controls caught (`AssertionError`) | `6` |

### Selected Exact Witness Table (1-for-1 with `Kernel.py`, $\epsilon = 1$)

| Trait | $(p, f, e, d_C)$ | $k$ | $R_{k-1}(0..e)$ | $t_k(\ell)$ for $\ell = 0, 1, 2, 3$ |
|---|---|---|---|---|
| `p2_f1_e8_wild_sharp` ($\pi^8 = 2$) | $(2, 1, 8, 31)$ | $1$ | `[0,0,0,0,0,1,2,3,4]` | `0, 0, 0, 0` |
| `p2_f1_e8_wild_sharp` ($\pi^8 = 2$) | $(2, 1, 8, 31)$ | $2$ | `[0,0,0,1,2,3,4,5,6]` | `0, 0, 0, 1/2` |
| `p2_f1_e8_wild_sharp` ($\pi^8 = 2$) | $(2, 1, 8, 31)$ | $3$ | `[0,0,1,2,3,5,7,9,11]` | `0, 0, 1/4, 1/2` |
| `p2_f1_e8_wild_sharp` ($\pi^8 = 2$) | $(2, 1, 8, 31)$ | $4$ | `[0,1,2,4,6,10,14,18,22]` | `0, 1/8, 1/4, 1/2` |
| `p2_f2_e4_wild_mono_U` ($\pi^4 = 2\omega$) | $(2, 2, 4, 11)$ | $2$ | `[0,0,2,4,6]` | `0, 0, 1/2, 1` |
| `p2_f2_e4_wild_mono_U` ($\pi^4 = 2\omega$) | $(2, 2, 4, 11)$ | $3$ | `[0,2,4,8,12]` | `0, 1/4, 1/2, 1` |
| `p2_f2_e4_wild_nonmono_U` ($\pi^4 = 2(1+\omega\pi)$) | $(2, 2, 4, 4)$ | $2$ | `[0,0,2,4,8]` | `0, 0, 1/2, 1` |
| `p2_f2_e4_wild_nonmono_U` ($\pi^4 = 2(1+\omega\pi)$) | $(2, 2, 4, 4)$ | $3$ | `[0,2,6,10,16]` | `0, 1/4, 3/4, 5/4` |
| `p2_f3_e2_wild_U` ($\pi^2 = 2(\omega + (1+\omega^2)\pi)$) | $(2, 3, 2, 2)$ | $2$ | `[0,3,6]` | `0, 1/2, 1, 2` |
| `p3_f2_e3_wild_mono_U` ($\pi^3 = 3\omega$) | $(3, 2, 3, 5)$ | $2$ | `[0,0,2,6]` | `0, 1/2, 7/6, 2` |
| `p3_f2_e3_wild_nonmono_U` ($\pi^3 = 3(1+\omega+\omega\pi)$) | $(3, 2, 3, 3)$ | $2$ | `[0,0,2,6]` | `0, 1/2, 7/6, 2` |
| `p5_f2_e2_tame_U` ($\pi^2 = 5(1+2\omega+\omega\pi)$) | $(5, 2, 2, 1)$ | $1$ | `[0,0,2]` | `0, 3/4, 7/4` |

Wild Eisenstein divergence at identical $(p, f, e) = (2, 2, 4)$, $\ell = 2$: at $k = 3$, monomial $\pi^4 = 2\omega$ gives $t_3 = 1/2$ vs non-monomial $\pi^4 = 2(1+\omega\pi)$ giving $t_3 = 3/4$; at $k = 4$, $R_3(2) = 8$ ($t_4 = 1/2$) vs $R_3(2) = 10$ ($t_4 = 5/8$).

---

## 9. Deliberate Mutated Negative Controls (All 6 Caught)

Each control mutates one exact hypothesis or structural ingredient of `(A)` and asserts failure (`AssertionError`) against the direct trace-lattice ground truth in `studies/Kernel/Kernel.py`:

1. **`NC1_non_C_submodule_breaks_A`**: At $(p, f, e, k, \epsilon) = (2, 2, 2, 1, 0)$ ($\pi^2 = 2\omega$, $d_C = 3$), the $\mathbb{Z}_2$-submodule $J' = \langle \pi^{-2}, \pi^{-1}\rangle_{\mathbb{Z}_2} \subset S_0(0)$ has $\mathbb{Z}_2$-length $2 = f \cdot 1$ (matching $\ell = 1$), yet is not a $C$-submodule. Formula `(A)` at $\ell = 1$ predicts $t_1 = 0$, whereas direct trace-lattice computation gives $t_{\mathrm{actual}} = 1/2 \neq 0$. Proves **(G1)** is necessary.
2. **`NC2_replace_theta_by_p_at_odd_p`**: At odd $(p, f, e, k, \epsilon, \ell) = (3, 2, 2, 1, 0, 1)$, replacing $\theta_1 = q - 1$ by $p = 3$ in the top-layer comparison map sends all of $\pi^{-1} D$ into $H$, yielding $t_{\mathrm{bad}} = 0 \neq 1/2 = t_{\mathrm{true}}$. Proves **(G3)**'s distinction between $\theta_k$ and $p$ is sharp.
3. **`NC3_drop_nilpotent_recovery_rho`**: At $(p, f, e, k, \epsilon, \ell) = (2, 2, 2, 2, 1, 1)$, omitting $\rho(Y_i \cap \ker \phi)$ in the recurrence gives $t_{\mathrm{bad}} = 0 \neq 1/2$ (direct). Proves HQ3 nilpotent recovery is required inside the restricted kernel intersection.
4. **`NC4_omit_residue_degree_f`**: At $(p, f, e, k, \epsilon, \ell) = (2, 2, 3, 1, 1, 2)$, dropping the residue degree $f$ in `(A)` gives $t_{\mathrm{bad}} = 2 \neq 1$ (direct).
5. **`NC5_strict_dyadic_boundary_mutation`**: At the exact boundary $(p, f, e, k, \epsilon, \ell) = (2, 2, 4, 2, 1, 1)$ ($2^2 \cdot 1 = 4 = e$), direct computation gives $t_2 = 0$, falsifying the mutated strict-inequality threshold $2^k \ell < e$.
6. **`NC6_wrong_wild_eisenstein_rho`**: At $(p, f, e, k, \epsilon, \ell) = (2, 2, 4, 4, 1, 2)$, applying the monomial $\pi^4 = 2\omega$ recurrence to the non-monomial wild trait $\pi^4 = 2(1+\omega\pi)$ predicts $t_4 = 1/2 \neq 5/8$ (direct). Proves **(G5)**'s dependence on $C/p^2C$.

---

## 10. Scope Boundary and Open Points

- **Conditional status**: All theorems above are **local conditional deductions** from **H1–H6** (Wagner `arXiv:2410.23078` + Brox reconstructions HQ1, QL3, IR47 §2, IR55 §4.2, IR56 Theorems 1–2 & §6.1). Internal review of this file and independent verification of Wagner's uncached preprint `arXiv:2410.23078` remain external.
- **No global height or P0 exit claim**: Consistent with `rounds/082/Visibility.md:40, 50` and `rounds/088/Status.md:9`, this work establishes no geometric lower bound on the local input lengths $\ell_v$, no archimedean comparison, and no P0 exit.
