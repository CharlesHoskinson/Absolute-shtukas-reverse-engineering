# Mixed Localization Kernel Dimension with Explicit Fine Selmer Ranks (Rank)

**Scope.** This note derives the exact $\mathbb{Z}_p$-rank (rational dimension) of the mixed free localization kernel $H_{\mathrm{mix}} = \ker(f : G_{\mathrm{mix}} \to L_{\mathrm{mix}})$ from CB63 (`brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md`) and AP70 (`brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md`), audited against `rounds/026/Reduction.md`, `rounds/026/Rank.md`, and `rounds/026/Dual.md`. Both pure rational fine Selmer ranks $u = \dim_{\mathbb{Q}_p} F_{\mathrm{fine}}$ and $u_D = \dim_{\mathbb{Q}_p} F_{\mathrm{fine}}^D$ are carried explicitly as arbitrary nonnegative integer parameters through every exact sequence, dimension identity, and bound. Neither $u = 0$ nor $u_D = 0$ is ever assumed. Rational dimension statements are separated explicitly from integral saturation and lifting defects throughout.

---

## 1. Notation Bridge

Source files reuse several single-letter symbols ($m$, $G$, $F$, $H$) for different objects. To eliminate symbol collision, this note uses the unambiguous notation in column 1 and maps it to each source below.

| Symbol here | Meaning | CB63–64 (`brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md`) | AP70 (`brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md`) / CB98 (`brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md`) | Round 25/26 (`rounds/025/`, `rounds/026/`) |
|---|---|---|---|---|
| $p$ | Fixed active coefficient prime ($\delta = 1$) | $\ell$ (`brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L7`) | $\ell$ or $p$ (`brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:L28,L56`) / $\ell$ (`brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:L44`) | $p$ (`rounds/026/Rank.md:L5`) |
| $N$ | Number of active finite places of $E$ (including $p$) | $m$ (`brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L7`) | — | $N$ (`rounds/026/Rank.md:L5`) |
| $m_{\mathrm{def}}$ | Defect exponent ($p^{m_{\mathrm{def}}} = \operatorname{ord}[w]$ in $U_{\mathrm{mix}}/fG_{\mathrm{mix}}$) | — | — | $m$ (`rounds/025/Result.md:L7`, `rounds/026/Reduction.md:L5`) |
| $T, V, T^D, V^D$ | Pure lattice $\operatorname{Sym}^k T_p E(1)$, $V=T[1/p]$, Tate duals | $T, V, T^D, V^D$ (`brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L7,L82`) | $T_\ell, V_\ell$ (`brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:L28`) | $T, V, T^D, V^D$ (`rounds/026/Dual.md:L7`, `rounds/026/Rank.md:L5`) |
| $\mathcal{T}, \mathcal{V}$ | AP70 two-top mixed lattice and $\mathcal{V}=\mathcal{T}[1/p]$ | — | $\mathcal{T}_\ell, \mathcal{T}_\ell[1/\ell]$ (`brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:L30,L37`) | mixed $T, V$ (`rounds/025/Prior.md:L14`) |
| $A, A[1/p]$ | Pure global free $H^1(G_{\mathbb{Q},S},T)/\mathrm{tors}$ and $H^1(G_{\mathbb{Q},S},V)$ | $G = A[1/p]$ (`brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L9`) | — | $A, A[1/p]$ (`rounds/026/Reduction.md:L3,L13`) |
| $B, B_0$ | Pure local free $H^1(\mathbb{Q}_p,T)/\mathrm{tors}$ and $B_0=B[1/p]=H^1(\mathbb{Q}_p,V)$ | $H^1(\mathbb{Q}_\ell,V)$ (`brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L18`) | $\Lambda = B$ (`brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:L77`) | $B, B_0$ (`rounds/026/Reduction.md:L3`, `rounds/026/Rank.md:L32`) |
| $O, O^*$ | $\bigoplus_{v \in S\setminus\{p,\infty\}} H^1(\mathbb{Q}_v,V)$ and dual $\bigoplus_{v \ne p} H^1(\mathbb{Q}_v,V^D)$ | codomain of $R_{\mathrm{off}}$ (`brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L50`) | — | $O, O^*$ (`rounds/026/Rank.md:L32`) |
| $\lambda, \lambda_{\mathbb{Q}}$ | Pure localization at $p$ alone: $A \to B$, $A[1/p] \to B_0$ | $\operatorname{res}_\ell$ (`brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L53`) | $\operatorname{res}_p$ (`brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:L59`) | $\lambda$ (`rounds/026/Reduction.md:L3`, `rounds/026/Rank.md:L28`) |
| $K$ | Pure integral localization kernel at $p$: $\ker(\lambda: A \to B)$ | — | — | $K$ (`rounds/026/Kernel.md:L3`) |
| $G_{\mathrm{mix}}, L_v, L_{\mathrm{mix}}$ | Mixed free $H^1(G_{\mathbb{Q},S},\mathcal{T})/\mathrm{tors}$, $H^1(\mathbb{Q}_v,\mathcal{T})/\mathrm{tors}$, $\bigoplus_{v\in S} L_v$ | — | $G_\ell, L_v$ (`brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:L49,L80`) | $G, L$ (`rounds/025/Result.md:L7`, `rounds/026/Reduction.md:L3`) |
| $f, H_{\mathrm{mix}}$ | Mixed free localization $f: G_{\mathrm{mix}} \to L_{\mathrm{mix}}$, $H_{\mathrm{mix}} = \ker f$ | — | — | $f, H$ (`rounds/025/Result.md:L7`, `rounds/026/Rank.md:L5`) |
| $H_{\mathrm{mk}}$ | Marked zero-valuation class $X - rZ$ at $p$ | $H$ (`brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L65`) | $H$ (`brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:L13,L62`) | $H$ (`rounds/026/Kernel.md:L7`) |
| $E, E_0, P, P_0$ | Global/local rational marked planes $\operatorname{span}(\eta, x_K)$, saturations $A\cap E$, $B\cap P$ | $P_\ell$ (`brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L65`) | $P, P_p$ (`brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:L24,L77`) | $E, E_0, P, P_0$ (`rounds/026/Reduction.md:L3`, `rounds/026/Kernel.md:L3`) |
| $F_{\mathrm{fine}}, F_{\mathrm{fine}}^D$ | Pure rational all-place fine kernels; $u=\dim F_{\mathrm{fine}}$, $u_D=\dim F_{\mathrm{fine}}^D$ | $F, F^D, u, u_D$ (`brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L10-L12`) | — | fine kernels, $u, u_D$ (`rounds/026/Rank.md:L5,L34`) |
| $Y, y, q$ | $Y = \ker(H^1(G_{\mathbb{Q},S},V^D) \to O^*)$, $y = \dim Y$, $q = \dim \operatorname{loc}_p^D Y$ | — | — | $Y, y, q$ (`rounds/026/Rank.md:L7-L8`, `rounds/026/Dual.md:L28`) |
| $R_{\mathrm{off}}, \rho, D_{\mathrm{off}}$ | Off-$p$ valuation row map $A[1/p] \to O$, $\rho = \operatorname{rank} R_{\mathrm{off}}$, $D_{\mathrm{off}} = N-1-\rho$ | $R_{\mathrm{off}}, D_{\mathrm{off}}$ (`brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L50-L52`) | — | $R_{\mathrm{off}}, \rho, D_{\mathrm{off}}$ (`rounds/026/Rank.md:L38`) |
| $S_p^{\mathrm{rel}}, C_p, c$ | $S_p^{\mathrm{rel}} = \ker R_{\mathrm{off}}$, $C_p = \operatorname{loc}_p(S_p^{\mathrm{rel}})$, $c = \dim C_p$ | $S_\ell^{\mathrm{rel}}, C_\ell$ (`brox/main/research/grh-comparison/30-dual-reciprocity-and-relaxed-selmer.md:L58`, `brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L53`) | — | $C, c$ (`rounds/026/Rank.md:L38`) |
| $U_k, W_p, \ell_W, r_0$ | Indexed span $\operatorname{span}(g_a,g_b,g_c)$, $W_p=\operatorname{loc}_p(U_k)$, $\ell_W=\dim(C_p\cap W_p)$, $r_0=\dim R_{\mathrm{off}}(U_k)$ | $W_\ell$ (`brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L65`) | $U = U_k$ (`brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:L22`) | $W, l, r_0$ (`rounds/026/Rank.md:L38,L44`) |
| $U_B, M, F_{\mathrm{def}}$ | $U_B = B \cap \lambda(A[1/p])$, $M = \lambda A + P_0$, $F_{\mathrm{def}} = U_B / M$ | — | — | $U, M, F$ (`rounds/026/Dual.md:L9`) |

---

## 2. Complete Inventory of Inherited Hypotheses

Every deduction in Sections 3–7 is conditional on the explicit list of hypotheses below. No hypothesis is hidden, and Section 2.1 records which statements are **not** assumed.

- **H1 (Fiber, weight, active coefficient prime).** Fix a primitive positive triple $a+b=c$ ($c > 32$) with all three channels $a, b, c$ active, the Legendre elliptic curve $E : y^2 = z(z-1)(z-a/c)$ over $\mathbb{Q}$, a retained even weight $k \ge 4$, and an active coefficient prime $p$. Here $d_v = v_v(abc)$, $d'_v = \max(0, d_v - 4\mathbf{1}_{v=2})$, and a finite prime $v$ is *active* (potentially multiplicative) iff $d'_v > 0$. Let $N$ be the number of active finite places of $E$; since $p$ is active ($\delta = 1$), there are $N-1$ off-$p$ active finite places, and since the three active channels have pairwise disjoint supports, $N \ge 3$.
  - *Citations:* `brox/d7b5a1c8/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md:L5,L11-L15,L49`; `brox/main/research/grh-comparison/30-dual-reciprocity-and-relaxed-selmer.md:L3,L7`; `brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:L22`; `brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L7`; `rounds/026/Rank.md:L5`.
- **H2 (Common finite ramification set $S$).** Fix a finite set $S$ of places of $\mathbb{Q}$ containing $p$, $\infty$, all primes of bad reduction of $E$, and the ramification support of the cleared marked classes $D_k \eta, D_k x_K$. At finite/integral levels (especially at $p = 2$), cohomology at $\infty$ uses the modified Tate groups; rationally at $\infty$, positive-degree cohomology vanishes for all $p$ including $p = 2$.
  - *Citations:* `brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L7,L14,L32,L95,L100`; `brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:L44,L55`; `rounds/026/Dual.md:L7`.
- **H3 (Pure coefficient, Tate dual, and complex-conjugation eigenspaces).** Take $T = \operatorname{Sym}^k T_p E(1)$, $V = T[1/p] = \operatorname{Sym}^k H_p(1)$ (covariant Tate convention, $\dim_{\mathbb{Q}_p} V = k+1$), $T^D = \operatorname{Hom}_{\mathbb{Z}_p}(T, \mathbb{Z}_p(1))$, and $V^D = V^*(1)$. Complex conjugation has eigenvalues $\pm 1$ on $H_p$, hence on even-weight $V$ and $V^D$:
  $$\dim_{\mathbb{Q}_p} V^+ = \frac{k}{2}, \qquad \dim_{\mathbb{Q}_p} V^- = \frac{k}{2} + 1, \qquad \dim_{\mathbb{Q}_p} (V^D)^- = \frac{k}{2}.$$
  - *Citations:* `brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L7,L21,L82`; `brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:L28`.
- **H4 (Actual local cohomology dimensions and vanishing of global invariants).** Inherited from CB51 and CB60 as assembled in CB63:
  1. Global invariants vanish: $H^0(G_{\mathbb{Q},S}, V) = H^0(G_{\mathbb{Q},S}, V^D) = 0$ (by restricting to a good Frobenius away from $p$ and using nonzero Weil weights; no residual irreducibility assumed).
  2. At every off-$p$ potentially good finite place $v \in S$: $H^i(\mathbb{Q}_v, V) = H^i(\mathbb{Q}_v, V^D) = 0$ for $i = 0, 1, 2$.
  3. At every off-$p$ active Tate place $v \in S$ ($N-1$ places): $\dim H^0(\mathbb{Q}_v, V) = 0$, $\dim H^1(\mathbb{Q}_v, V) = 1$, $\dim H^2(\mathbb{Q}_v, V) = 1$, $\dim H^0(\mathbb{Q}_v, V^D) = 1$, $\dim H^1(\mathbb{Q}_v, V^D) = 1$, $\dim H^2(\mathbb{Q}_v, V^D) = 0$. The unnormalized AP19 Kummer valuation $v_{v,p} : H^1(\mathbb{Q}_v, V) \xrightarrow{\sim} \mathbb{Q}_p$ is an isomorphism, and $\operatorname{res}_v \eta$ satisfies $v_{v,p}(\eta) = d'_v > 0$, hence spans $H^1(\mathbb{Q}_v, V)$.
  4. At the active coefficient prime $p$ ($\delta = 1$): $\dim H^0(\mathbb{Q}_p, V) = 0$, $\dim H^1(\mathbb{Q}_p, V) = k+2$, $\dim H^2(\mathbb{Q}_p, V) = 1$, $\dim H^0(\mathbb{Q}_p, V^D) = 1$, $\dim H^1(\mathbb{Q}_p, V^D) = k+2$, $\dim H^2(\mathbb{Q}_p, V^D) = 0$; the ordinary Bloch–Kato finite subgroup $H^1_e(\mathbb{Q}_p, V) = H^1_f(\mathbb{Q}_p, V) = \ker v_{p,p}$ has dimension $k+1$.
  5. At $v = \infty$: $H^i(\mathbb{R}, V) = H^i(\mathbb{R}, V^D) = 0$ for all $i \ge 1$ rationally (including at $p = 2$).
  - *Citations:* `brox/main/research/grh-comparison/30-dual-reciprocity-and-relaxed-selmer.md:L14-L18,L27`; `brox/main/research/grh-comparison/35-geometric-dual-selmer.md:L13-L29`; `brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L14-L19,L63`.
- **H5 (Finite generation, local Tate duality, Poitou–Tate exactness, global Euler characteristic).** Over the finite ramification set $S$, finite-coefficient cohomology groups are finite in degrees $0, 1, 2$ (hence Mittag–Leffler in inverse limits), completed $\mathbb{Z}_p$-cohomology groups of $T, T^D, \mathcal{T}, \mathcal{T}^D$ are finitely generated $\mathbb{Z}_p$-modules, local cup pairings induce perfect rational (and compact/discrete Pontryagin) local Tate duality, and global cohomology satisfies the Poitou–Tate exact sequence and global Euler characteristic (Milne, *Arithmetic Duality Theorems*, 2nd ed., I.2, I.4.10, I.5.1–5.2; II §2, II Cor. 3.3).
  - *Citations:* `brox/main/research/grh-comparison/30-dual-reciprocity-and-relaxed-selmer.md:L67,L79`; `brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L21-L32,L95,L100,L108,L147`; `brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:L55-L65`.
- **H6 (AP70 simultaneous mixed extension and rank-two marked planes).** With the AP20 clearing scalar $D_k$, integral representatives of $D_k \eta, D_k x_K \in H^1(G_{\mathbb{Q},S}, T)$ define the exact sequence of continuous $G_{\mathbb{Q},S}$-representations
  $$0 \longrightarrow T \longrightarrow \mathcal{T} \longrightarrow \mathbb{Z}_p^2 \longrightarrow 0 \qquad (70.1)$$
  and rationally $0 \to V \to \mathcal{V} \to \mathbb{Q}_p^2 \to 0$. The rational connecting map $\mathbb{Q}_p^2 \to H^1(G_{\mathbb{Q},S}, V)$ has 2-dimensional image $E = \mathbb{Q}_p \eta + \mathbb{Q}_p x_K$ (by AP19 linear independence), and its localization at $p$ has 2-dimensional image $P = \operatorname{loc}_p(E) = \mathbb{Q}_p \operatorname{res}_p \eta + \mathbb{Q}_p H_{\mathrm{mk}} \subset B_0$ (since $v_{p,p}(\eta) = d'_p > 0$ and $H_{\mathrm{mk}} = \operatorname{res}_p x_K - \rho_p(x_K)\operatorname{res}_p \eta$ has zero valuation and nonzero first projected logarithm by AP65/AP70a/AP70c). Hence $\lambda_{\mathbb{Q}}|_E : E \xrightarrow{\sim} P$ is an isomorphism.
  - *Citations:* `brox/d7b5a1c8/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md:L49,L53-L57`; `brox/d7b5a1c8/research/additive-period-geometry/39-faithful-marked-quotient.md:L51-L53`; `brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:L13-L18,L22-L40,L56-L62`; `brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:L44-L53`; `rounds/026/Reduction.md:L3`.
- **H7 (Class field theory and Minkowski bound for the trivial top $\mathbb{Z}_p^2$).** Both $H^1(G_{\mathbb{Q},S}, \mathbb{Z}_p^2) = \operatorname{Hom}_{\mathrm{cont}}(G_{\mathbb{Q},S}, \mathbb{Z}_p^2)$ and $H^1(\mathbb{Q}_p, \mathbb{Z}_p^2) = \operatorname{Hom}_{\mathrm{cont}}(G_{\mathbb{Q}_p}, \mathbb{Z}_p^2)$ are torsion-free; for every finite prime $v \ne p$, the pro-$p$ quotient of $\mathbb{Z}_v^\times$ is finite (local class field theory); and $\mathbb{Q}$ admits no nontrivial everywhere unramified finite extension (Minkowski discriminant bound).
  - *Citations:* `brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:L52,L64`; `rounds/026/Reduction.md:L11`; `rounds/026/Rank.md:L24,L26`; `rounds/026/Dual.md:L5`.
- **H8 (Rank-three indexed span $W_p$ and disjoint channel witnesses — required ONLY in Section 6).** The indexed span $U_k = \operatorname{span}_{\mathbb{Q}_p}(g_a, g_b, g_c) \subseteq A[1/p]$ has dimension $3$, its local image $W_p = \operatorname{loc}_p(U_k) = \operatorname{span}_{\mathbb{Q}_p}(\operatorname{res}_p \eta, H_{\mathrm{mk}}, Z) \subseteq B_0$ has dimension $3$ at every active $p$ and even $k \ge 4$ (including $p=2$ and $p=3, d=1$ by AP65b), and the AP19 valuation matrix satisfies $\rho_{v,k}(g_j) = d'_v \delta_{ij}$ for $v$ in active channel $i$ with disjoint channel supports.
  - *Citations:* `brox/d7b5a1c8/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md:L5,L34,L49`; `brox/d7b5a1c8/research/additive-period-geometry/39-faithful-marked-quotient.md:L31-L53`; `brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L65`; `rounds/026/Rank.md:L38,L44`.
- **H9 (CB98 / Round 25 mixed lattice readout — required ONLY for $m_{\mathrm{def}}$ in Section 7.3–7.4).** On the saturated indexed line $Q_p^0 = G_{\mathrm{mix}} \cap Q_{\mathbb{Q}_p}$, a primitive generator $z_0 \in G_{\mathrm{mix}}$ satisfies $f z_0 = p^j w$ with $w \in L_{\mathrm{mix}}$ primitive ($j \ge 0$), and $p^{m_{\mathrm{def}}}$ is the order of $[w]$ in $U_{\mathrm{mix}}/fG_{\mathrm{mix}}$ where $U_{\mathrm{mix}} = L_{\mathrm{mix}} \cap (fG_{\mathrm{mix}} \otimes \mathbb{Q}_p)$.
  - *Citations:* `brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:L46-L53,L80-L91`; `rounds/025/Result.md:L7-L23`; `rounds/026/Reduction.md:L3-L9`; `rounds/026/Dual.md:L7-L11`.

### 2.1 Explicitly Unassumed Conditions

None of the following is assumed anywhere in this derivation:
1. Vanishing of either pure rational fine kernel ($u = 0$ or $u_D = 0$).
2. Vanishing of the dual off-$p$ localization kernel modulo $F_{\mathrm{fine}}^D$ ($q = 0$, equivalently $Y = F_{\mathrm{fine}}^D$ or surjectivity of $\lambda_{\mathbb{Q}}$).
3. Surjectivity of the primal off-$p$ valuation row map $R_{\mathrm{off}}$ ($D_{\mathrm{off}} = 0$) or of the dual off-$p$ map $\operatorname{loc}_{\mathrm{off}}^D$.
4. Primitivity of the cleared marked classes $D_k \eta, D_k x_K$ in $A$ or in $B$.
5. Vanishing of global or local $H^2$-torsion ($H^2(G_{\mathbb{Q},S}, T)_{\mathrm{tors}}$, $H^2(G_{\mathbb{Q},S}, T^D)_{\mathrm{tors}}$, or $K_2$).
6. Existence of a relaxed global dual detector (CB63 (63.6)) or any Archimedean/real norm comparison.

---

## 3. Reduction of the Mixed Kernel $H_{\mathrm{mix}}$ to Pure Localization at $p$ Alone

Throughout this section we assume H1–H7.

### Proposition 3.1 (Integral free exact sequences from AP70)

Set $A = H^1(G_{\mathbb{Q},S}, T)/\mathrm{tors}$, $G_{\mathrm{mix}} = H^1(G_{\mathbb{Q},S}, \mathcal{T})/\mathrm{tors}$, $E_0 = A \cap E$, $B = H^1(\mathbb{Q}_p, T)/\mathrm{tors}$, $L_p = H^1(\mathbb{Q}_p, \mathcal{T})/\mathrm{tors}$, and $P_0 = B \cap P$. The AP70 exact sequence (70.1) induces exact sequences of finite-rank free $\mathbb{Z}_p$-modules:
$$0 \longrightarrow A / E_0 \xrightarrow{\;\bar{\iota}\;} G_{\mathrm{mix}} \xrightarrow{\;\bar{\pi}\;} \operatorname{im}(\bar{\pi}) \longrightarrow 0, \qquad \operatorname{im}(\bar{\pi}) = \ker\!\left(\delta_1 : H^1(G_{\mathbb{Q},S}, \mathbb{Z}_p^2) \to H^2(G_{\mathbb{Q},S}, T)\right), \tag{3.1}$$
$$0 \longrightarrow B / P_0 \xrightarrow{\;\bar{\iota}_p\;} L_p \xrightarrow{\;\bar{\pi}_p\;} \operatorname{im}(\bar{\pi}_p) \longrightarrow 0, \qquad \operatorname{im}(\bar{\pi}_p) = \ker\!\left(\delta_{1,p} : H^1(\mathbb{Q}_p, \mathbb{Z}_p^2) \to H^2(\mathbb{Q}_p, T)\right). \tag{3.2}$$
In particular, $\operatorname{im}(\bar{\iota}) \cong A/E_0$ is **saturated** in $G_{\mathrm{mix}}$ and $\operatorname{im}(\bar{\iota}_p) \cong B/P_0$ is **saturated** in $L_p$, even if the cleared classes $D_k \eta, D_k x_K$ fail to be primitive in $A$ or $B$.

*Proof.* Take the continuous Galois cohomology long exact sequence of (70.1) over $G_{\mathbb{Q},S}$ (`brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:L28-L39,L47-L52`; `rounds/026/Rank.md:L24`; `rounds/026/Dual.md:L5`):
$$H^0(G_{\mathbb{Q},S}, \mathbb{Z}_p^2) \xrightarrow{\;\delta_{\mathrm{glob}}\;} H^1(G_{\mathbb{Q},S}, T) \xrightarrow{\;\iota\;} H^1(G_{\mathbb{Q},S}, \mathcal{T}) \xrightarrow{\;\pi\;} H^1(G_{\mathbb{Q},S}, \mathbb{Z}_p^2) \xrightarrow{\;\delta_1\;} H^2(G_{\mathbb{Q},S}, T).$$
1. By H5, $H^1(G_{\mathbb{Q},S}, T)$ and $H^1(G_{\mathbb{Q},S}, \mathcal{T})$ are finitely generated $\mathbb{Z}_p$-modules, so $A$ and $G_{\mathrm{mix}}$ are finite-rank free $\mathbb{Z}_p$-modules (`brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L32`; `brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:L49,L65`).
2. By H7, $H^1(G_{\mathbb{Q},S}, \mathbb{Z}_p^2) = \operatorname{Hom}_{\mathrm{cont}}(G_{\mathbb{Q},S}, \mathbb{Z}_p^2)$ is torsion-free (`brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:L52`; `rounds/026/Rank.md:L24`). Hence $\pi$ vanishes on $H^1(G_{\mathbb{Q},S}, \mathcal{T})_{\mathrm{tors}}$ and factors through a homomorphism $\bar{\pi} : G_{\mathrm{mix}} \to H^1(G_{\mathbb{Q},S}, \mathbb{Z}_p^2)$ with $\operatorname{im}(\bar{\pi}) = \operatorname{im}(\pi) = \ker(\delta_1)$.
3. Exactness at $G_{\mathrm{mix}}$: clearly $\bar{\pi} \circ \bar{\iota} = 0$. Conversely, if $\bar{x} \in \ker(\bar{\pi})$ lifts to $x \in H^1(G_{\mathbb{Q},S}, \mathcal{T})$, then $\pi(x) = 0$, so by integral exactness $x = \iota(a)$ for some $a \in H^1(G_{\mathbb{Q},S}, T)$; passing modulo torsion gives $\bar{x} = \bar{\iota}(\bar{a})$. Thus $\ker(\bar{\pi}) = \operatorname{im}(\bar{\iota})$. Since $\operatorname{im}(\bar{\pi}) \subseteq H^1(G_{\mathbb{Q},S}, \mathbb{Z}_p^2)$ is torsion-free, $G_{\mathrm{mix}} / \operatorname{im}(\bar{\iota}) \cong \operatorname{im}(\bar{\pi})$ is free, so $\operatorname{im}(\bar{\iota})$ is saturated in $G_{\mathrm{mix}}$.
4. Kernel of $\bar{\iota} : A \to G_{\mathrm{mix}}$: let $\bar{a} \in A$ lift to $a \in H^1(G_{\mathbb{Q},S}, T)$. Then $\bar{\iota}(\bar{a}) = 0$ iff $\iota(a) \in H^1(G_{\mathbb{Q},S}, \mathcal{T})_{\mathrm{tors}}$, which by finite generation (H5) holds iff $\iota_{\mathbb{Q}}(a \otimes 1) = 0$ in $H^1(G_{\mathbb{Q},S}, \mathcal{V}) = H^1(G_{\mathbb{Q},S}, \mathcal{T})[1/p]$. By rational exactness and H6, $\ker(\iota_{\mathbb{Q}}) = \operatorname{im}(\delta_{\mathrm{glob}}[1/p]) = E$ (`brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:L35-L40`). Therefore $\ker(\bar{\iota}) = A \cap E = E_0$ (`rounds/026/Rank.md:L24`; `rounds/026/Dual.md:L5`). This proves (3.1).
5. The identical argument over $G_{\mathbb{Q}_p}$, using torsion-freeness of $H^1(\mathbb{Q}_p, \mathbb{Z}_p^2)$ (H7) and $\ker(\iota_{p,\mathbb{Q}}) = \operatorname{im}(\delta_p[1/p]) = P$ (H6, `brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:L56-L64`; `rounds/026/Reduction.md:L11`), proves (3.2). $\square$

*Remark (Why $\delta_1$ does not pollute $H_{\mathrm{mix}}$).* Rationally, $\dim_{\mathbb{Q}_p} G_{\mathrm{mix}}[1/p] = \dim_{\mathbb{Q}_p} A[1/p] - 2 + \dim_{\mathbb{Q}_p} \ker(\delta_{1,\mathbb{Q}})$, where $\dim \ker(\delta_{1,\mathbb{Q}}) \in \{0, 1, 2\}$ depends on the global cup product with $(D_k\eta, D_k x_K)$ into $H^2(G_{\mathbb{Q},S}, V)$ and is not evaluated here. Proposition 3.2 shows that $\ker(\delta_1)$ is killed identically by localization at $p$, so it contributes zero to $H_{\mathrm{mix}}$.

### Proposition 3.2 (Rigidity of global top characters at $p$)

The localization map on the trivial top quotient at $p$ alone,
$$\operatorname{loc}_p^{\mathrm{top}} : H^1(G_{\mathbb{Q},S}, \mathbb{Z}_p^2) \longrightarrow H^1(\mathbb{Q}_p, \mathbb{Z}_p^2),$$
is **injective**.

*Proof.* Work coordinatewise on a continuous homomorphism $\chi : G_{\mathbb{Q},S} \to \mathbb{Z}_p$ with $\operatorname{loc}_p^{\mathrm{top}}(\chi) = 0$ (`rounds/026/Reduction.md:L11`; `rounds/026/Rank.md:L26`; `rounds/026/Dual.md:L5`).
1. At every finite prime $v \in S \setminus \{p\}$, local class field theory identifies the maximal abelian pro-$p$ quotient of the inertia group $I_v \subset G_{\mathbb{Q}_v}$ with the pro-$p$ completion of $\mathbb{Z}_v^\times \cong \mathbb{F}_v^\times \times (1 + v\mathbb{Z}_v)$, which is a **finite** cyclic $p$-group (since $1 + v\mathbb{Z}_v$ is pro-$v$ with $v \ne p$). Because $\mathbb{Z}_p$ is torsion-free, $\chi(I_v) = 0$.
2. At $v = \infty$, $G_{\mathbb{R}} \cong \mathbb{Z}/2\mathbb{Z}$ is finite and $\mathbb{Z}_p$ is torsion-free, so $\chi(G_{\mathbb{R}}) = 0$ (including at $p = 2$).
3. At $v = p$, $\chi|_{G_{\mathbb{Q}_p}} = 0$ by hypothesis, so $\chi(I_p) = 0$.
4. At every finite prime $v \notin S$, $\chi$ is unramified by definition of $G_{\mathbb{Q},S}$.
5. Consequently, for every $n \ge 1$, the reduction $\chi \bmod p^n : G_{\mathbb{Q},S} \to \mathbb{Z}/p^n\mathbb{Z}$ cuts out an everywhere unramified finite abelian extension of $\mathbb{Q}$. By Minkowski's discriminant bound (H7), no nontrivial such extension exists, so $\chi \bmod p^n = 0$ for all $n \ge 1$. Hence $\chi = 0$. $\square$

### Proposition 3.3 (Off-$p$ vanishing of the pure image in mixed free cohomology)

For every place $v \in S \setminus \{p\}$:
1. If $v$ is finite, the induced map $\bar{\iota}_v : H^1(\mathbb{Q}_v, T)/\mathrm{tors} \to L_v = H^1(\mathbb{Q}_v, \mathcal{T})/\mathrm{tors}$ is the **zero map**.
2. If $v = \infty$, $L_\infty = H^1(\mathbb{R}, \mathcal{T})/\mathrm{tors} = 0$.

*Proof.* Consider the rational long exact sequence of (70.1) at $v \in S \setminus \{p\}$:
$$\mathbb{Q}_p^2 \xrightarrow{\;\delta_{v,\mathbb{Q}}\;} H^1(\mathbb{Q}_v, V) \xrightarrow{\;\iota_{v,\mathbb{Q}}\;} H^1(\mathbb{Q}_v, \mathcal{V}) \xrightarrow{\;\pi_{v,\mathbb{Q}}\;} H^1(\mathbb{Q}_v, \mathbb{Q}_p^2).$$
- If $v \ne p$ is a potentially good finite prime, $H^1(\mathbb{Q}_v, V) = 0$ by H4(2) (`brox/main/research/grh-comparison/30-dual-reciprocity-and-relaxed-selmer.md:L14`; `brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L17`), so $\iota_{v,\mathbb{Q}} = 0$.
- If $v \ne p$ is an active finite prime, $\dim_{\mathbb{Q}_p} H^1(\mathbb{Q}_v, V) = 1$ and $\operatorname{res}_v \eta$ spans $H^1(\mathbb{Q}_v, V)$ because $v_{v,p}(\eta) = d'_v > 0$ by H4(3) (`brox/main/research/grh-comparison/30-dual-reciprocity-and-relaxed-selmer.md:L15,L18`; `brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L17`; `brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:L91`). Since $\operatorname{res}_v \eta \in \operatorname{im}(\delta_{v,\mathbb{Q}})$ by H6, $\delta_{v,\mathbb{Q}}$ is surjective onto $H^1(\mathbb{Q}_v, V)$, so by exactness $\iota_{v,\mathbb{Q}} = 0$ (`rounds/026/Reduction.md:L11`; `rounds/026/Rank.md:L26`).
- Because $H^1(\mathbb{Q}_v, \mathcal{T})$ is finitely generated over $\mathbb{Z}_p$ (H5), $\iota_{v,\mathbb{Q}} = 0$ implies that $\iota_v(H^1(\mathbb{Q}_v, T)) \subseteq H^1(\mathbb{Q}_v, \mathcal{T})_{\mathrm{tors}}$, hence $\bar{\iota}_v = 0$ in $L_v = H^1(\mathbb{Q}_v, \mathcal{T})/\mathrm{tors}$.
- At $v = \infty$, $H^1(\mathbb{R}, \mathcal{V}) = 0$ because $G_{\mathbb{R}}$ is finite (`brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L14,L32`; `brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:L91`), so $H^1(\mathbb{R}, \mathcal{T})$ is torsion and $L_\infty = 0$. $\square$

*Caution.* Proposition 3.3 does **not** assert $L_v = 0$ for finite $v \ne p$ (`brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:L91`): the unramified top group $H^1(\mathbb{Q}_v, \mathbb{Z}_p^2) \cong \mathbb{Z}_p^2$ is nonzero and can supply free directions in $L_v$ outside $\operatorname{im}(\bar{\iota}_v)$, and $H^1(\mathbb{Q}_v, \mathcal{T})$ can also have finite torsion. Only the image of pure cohomology inside the *free* quotient $L_v$ vanishes.

### Theorem 3.4 (Integral and rational identification of $H_{\mathrm{mix}}$)

Let $f = (f_v)_{v \in S} : G_{\mathrm{mix}} \to L_{\mathrm{mix}} = \bigoplus_{v \in S} L_v$ be the mixed free localization map, $H_{\mathrm{mix}} = \ker(f)$, and $K = \ker(\lambda : A \to B)$. Under H1–H7:
1. **(Support collapses to $p$ alone)** $H_{\mathrm{mix}} = \ker(f_p : G_{\mathrm{mix}} \to L_p) \subseteq \ker(\bar{\pi}) = \operatorname{im}(\bar{\iota})$.
2. **(Exact integral description)** Under $\bar{\iota} : A/E_0 \xrightarrow{\sim} \ker(\bar{\pi})$,
   $$H_{\mathrm{mix}} \cong \lambda^{-1}(P_0) / E_0, \tag{3.3}$$
   and there is a short exact sequence of $\mathbb{Z}_p$-modules with **finite** cokernel:
   $$0 \longrightarrow K \longrightarrow H_{\mathrm{mix}} \xrightarrow{\;\bar{\lambda}\;} (\lambda A \cap P_0) / \lambda(E_0) \longrightarrow 0. \tag{3.4}$$
3. **(Exact rational identification)** Inverting $p$, subtraction of the unique matching element in $E$ gives a canonical $\mathbb{Q}_p$-linear isomorphism
   $$H_{\mathrm{mix}}[1/p] \cong \lambda_{\mathbb{Q}}^{-1}(P) / E \xrightarrow{\;\sim\;} \ker(\lambda_{\mathbb{Q}}) = K[1/p], \tag{3.5}$$
   and hence
   $$\operatorname{rank}_{\mathbb{Z}_p} H_{\mathrm{mix}} = \dim_{\mathbb{Q}_p} H_{\mathrm{mix}}[1/p] = \dim_{\mathbb{Q}_p} \ker(\lambda_{\mathbb{Q}}) = \dim_{\mathbb{Q}_p} A[1/p] - \operatorname{rank}_{\mathbb{Q}_p} \lambda_{\mathbb{Q}}. \tag{3.6}$$

*Proof.*
1. Clearly $\ker(f) \subseteq \ker(f_p)$. Conversely, let $y \in \ker(f_p)$. Naturality of (3.1)–(3.2) gives $\operatorname{loc}_p^{\mathrm{top}}(\bar{\pi}(y)) = \bar{\pi}_p(f_p(y)) = 0$. By Proposition 3.2, $\bar{\pi}(y) = 0$, so by (3.1), $y = \bar{\iota}(a)$ for some $a \in A$. For every $v \in S \setminus \{p\}$, naturality and Proposition 3.3 give $f_v(y) = f_v(\bar{\iota}(a)) = \bar{\iota}_v(\operatorname{loc}_v(a)) = 0$ in $L_v$. Hence $y \in \ker(f) = H_{\mathrm{mix}}$ (`rounds/026/Reduction.md:L11`; `rounds/026/Rank.md:L26`; `rounds/026/Dual.md:L5`).
2. Since $H_{\mathrm{mix}} = \ker(f_p) \subseteq \ker(\bar{\pi}) = \bar{\iota}(A/E_0)$ and $\bar{\iota}_p : B/P_0 \hookrightarrow L_p$ is injective by (3.2), the commutative square $\bar{\iota}_p \circ (\lambda \bmod P_0) = f_p \circ \bar{\iota}$ gives for $a \in A$:
   $$f_p(\bar{\iota}(a + E_0)) = 0 \iff \lambda(a) \in P_0 \iff a \in \lambda^{-1}(P_0).$$
   Thus $H_{\mathrm{mix}} \cong \lambda^{-1}(P_0)/E_0$, proving (3.3) (`rounds/026/Kernel.md:L7`).
   Now $\lambda_{\mathbb{Q}}|_E : E \xrightarrow{\sim} P$ is an isomorphism by H6, so $K \cap E_0 = \ker(\lambda) \cap (A \cap E) = 0$. Thus $K \hookrightarrow \lambda^{-1}(P_0) \to \lambda^{-1}(P_0)/E_0 \cong H_{\mathrm{mix}}$ is injective, and $\lambda$ induces a surjection $\lambda^{-1}(P_0)/E_0 \twoheadrightarrow (\lambda A \cap P_0)/\lambda(E_0)$ with kernel $(K + E_0)/E_0 \cong K/(K \cap E_0) = K$, proving (3.4) (`rounds/026/Kernel.md:L5-L7`). The cokernel is a subquotient of $P_0 / \lambda(E_0)$, which is finite because $\lambda(E_0) \subseteq P_0$ are full $\mathbb{Z}_p$-lattices in the 2-dimensional space $P$.
3. Inverting $p$ kills the finite cokernel in (3.4) and yields (3.5) directly; explicitly, $\lambda_{\mathbb{Q}}|_E : E \xrightarrow{\sim} P$ decomposes $\lambda_{\mathbb{Q}}^{-1}(P) = \ker(\lambda_{\mathbb{Q}}) \oplus E$, so $x + E \mapsto x - (\lambda_{\mathbb{Q}}|_E)^{-1}(\lambda_{\mathbb{Q}}(x))$ is an isomorphism $\lambda_{\mathbb{Q}}^{-1}(P)/E \xrightarrow{\sim} \ker(\lambda_{\mathbb{Q}})$ (`rounds/026/Rank.md:L28`). Rank-nullity on $\lambda_{\mathbb{Q}} : A[1/p] \to B_0$ (equivalently $\dim A[1/p] - \operatorname{rank} \lambda_{\mathbb{Q}} - \dim E + \dim P$ with $\dim E = \dim P = 2$, `rounds/026/Reduction.md:L13`) gives (3.6). $\square$

### Remark 3.5 (Refutation of the off-$p$ primal kernel identification in `Hint.md`)

In `rounds/026/Hint.md:L7-L15`, the mixed localization kernel question was identified with CB63's off-$p$ row kernel $K_{\mathrm{off}} = \ker_{\mathbb{Z}_p} R_{\mathrm{off}}$ (whose rational span is $S_p^{\mathrm{rel}} = \ker R_{\mathrm{off}}$). Theorem 3.4 shows why that identification is **unjustified** (`rounds/026/Reduction.md:L9,L13`; `rounds/026/Rank.md:L3`; `rounds/026/Dual.md:L5`):
- In the mixed coefficient $\mathcal{T}$, every pure class already has zero off-$p$ free mixed localization (Proposition 3.3), regardless of its pure off-$p$ valuations. Hence primal correctors in $H_{\mathrm{mix}}$ are constrained **at $p$ alone** (pure localization $\lambda$), with **no** off-$p$ valuation vanishing imposed.
- By rational Poitou–Tate duality (Section 5), the dual condition governing $\operatorname{im}(\lambda_{\mathbb{Q}})$ is therefore vanishing **at every place other than $p$** (the group $Y$). CB63's $S_p^{\mathrm{rel}} = \ker R_{\mathrm{off}}$ reverses the primal and dual roles and governs a different rank problem.

---

## 4. CB63 Rational Dimensions and Poitou–Tate Duality with Explicit Fine Ranks $u, u_D$

Assume H1–H5. Define the pure rational all-place fine kernels (`brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L9-L12`):
$$F_{\mathrm{fine}} := \ker\!\left(\operatorname{loc} : A[1/p] \longrightarrow \bigoplus_{v \in S} H^1(\mathbb{Q}_v, V)\right), \qquad u := \dim_{\mathbb{Q}_p} F_{\mathrm{fine}}, \tag{4.1}$$
$$F_{\mathrm{fine}}^D := \ker\!\left(\operatorname{loc}^D : H^1(G_{\mathbb{Q},S}, V^D) \longrightarrow \bigoplus_{v \in S} H^1(\mathbb{Q}_v, V^D)\right), \qquad u_D := \dim_{\mathbb{Q}_p} F_{\mathrm{fine}}^D. \tag{4.2}$$

### Proposition 4.1 (Verification of CB63 (63.1) with $u, u_D$ explicit)

Under H1–H5 (with $p$ active, $\delta = 1$):
$$\begin{aligned}
\dim_{\mathbb{Q}_p} H^2(G_{\mathbb{Q},S}, V) &= N + u_D, & \dim_{\mathbb{Q}_p} H^2(G_{\mathbb{Q},S}, V^D) &= u, \\
\dim_{\mathbb{Q}_p} A[1/p] &= N + \frac{k}{2} + 1 + u_D, & \dim_{\mathbb{Q}_p} H^1(G_{\mathbb{Q},S}, V^D) &= \frac{k}{2} + u.
\end{aligned} \tag{4.3}$$
Furthermore, the fine ranks satisfy the consistency inequalities
$$0 \le u_D \le \frac{k}{2} + u, \qquad 0 \le u \le N + \frac{k}{2} + 1 + u_D. \tag{4.4}$$

*Proof.* Every step follows `brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L14-L32`:
1. By rational Poitou–Tate (H5) and $H^0(G_{\mathbb{Q},S}, V^D) = 0$ (H4(1)), the degree-2 tail for $V$ is exact:
   $$0 \longrightarrow (F_{\mathrm{fine}}^D)^* \longrightarrow H^2(G_{\mathbb{Q},S}, V) \longrightarrow \bigoplus_{v \in S} H^2(\mathbb{Q}_v, V) \longrightarrow H^0(G_{\mathbb{Q},S}, V^D)^* = 0.$$
   By H4(2)–(5), $\sum_{v \in S} \dim H^2(\mathbb{Q}_v, V) = (N-1)\cdot 1 + 1 + 0 = N$. Hence $\dim H^2(G_{\mathbb{Q},S}, V) = N + u_D$.
2. Symmetrically, by H5 and $H^0(G_{\mathbb{Q},S}, V) = 0$ (H4(1)), the degree-2 tail for $V^D$ is exact:
   $$0 \longrightarrow F_{\mathrm{fine}}^* \longrightarrow H^2(G_{\mathbb{Q},S}, V^D) \longrightarrow \bigoplus_{v \in S} H^2(\mathbb{Q}_v, V^D) \longrightarrow H^0(G_{\mathbb{Q},S}, V)^* = 0.$$
   By H4(2)–(5), $H^2(\mathbb{Q}_v, V^D) = 0$ for every $v \in S$ rationally. Hence $\dim H^2(G_{\mathbb{Q},S}, V^D) = u$.
3. By the rational global Euler characteristic (H5, `brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L21,L32`), $\dim H^0(G_{\mathbb{Q},S}, M) - \dim H^1(G_{\mathbb{Q},S}, M) + \dim H^2(G_{\mathbb{Q},S}, M) = -\dim M^-$. Substituting $\dim H^0 = 0$ (H4(1)) and $\dim V^- = k/2 + 1$, $\dim(V^D)^- = k/2$ (H3) gives
   $$\dim A[1/p] = (N + u_D) + \left(\frac{k}{2} + 1\right) = N + \frac{k}{2} + 1 + u_D, \qquad \dim H^1(G_{\mathbb{Q},S}, V^D) = u + \frac{k}{2}.$$
4. Since $F_{\mathrm{fine}}^D \subseteq H^1(G_{\mathbb{Q},S}, V^D)$ and $F_{\mathrm{fine}} \subseteq A[1/p]$, taking dimensions yields (4.4). $\square$

### Proposition 4.2 (Full localization images and middle-degree Poitou–Tate orthogonality)

Write $B_0 = H^1(\mathbb{Q}_p, V)$ and $O = \bigoplus_{v \in S \setminus \{p, \infty\}} H^1(\mathbb{Q}_v, V)$. By H4(2)–(5),
$$\dim_{\mathbb{Q}_p} B_0 = \dim_{\mathbb{Q}_p} B_0^* = k + 2, \qquad \dim_{\mathbb{Q}_p} O = \dim_{\mathbb{Q}_p} O^* = N - 1, \qquad \dim_{\mathbb{Q}_p}(B_0 \oplus O) = N + k + 1,$$
where local Tate duality (H5) identifies $B_0^* \cong H^1(\mathbb{Q}_p, V^D)$ and $O^* \cong \bigoplus_{v \in S \setminus \{p, \infty\}} H^1(\mathbb{Q}_v, V^D)$ (`rounds/026/Rank.md:L32`). Let $J := \operatorname{im}(\operatorname{loc} : A[1/p] \to B_0 \oplus O)$ and $J^D := \operatorname{im}(\operatorname{loc}^D : H^1(G_{\mathbb{Q},S}, V^D) \to B_0^* \oplus O^*)$. Then:
1. The defining short exact sequences
   $$0 \longrightarrow F_{\mathrm{fine}} \longrightarrow A[1/p] \xrightarrow{\;\operatorname{loc}\;} J \longrightarrow 0, \qquad 0 \longrightarrow F_{\mathrm{fine}}^D \longrightarrow H^1(G_{\mathbb{Q},S}, V^D) \xrightarrow{\;\operatorname{loc}^D\;} J^D \longrightarrow 0 \tag{4.5}$$
   give, with both $u$ and $u_D$ explicit:
   $$\dim_{\mathbb{Q}_p} J = N + \frac{k}{2} + 1 + u_D - u, \qquad \dim_{\mathbb{Q}_p} J^D = \frac{k}{2} + u - u_D. \tag{4.6}$$
2. Under the sum of local Tate pairings on $(B_0 \oplus O) \times (B_0^* \oplus O^*)$, global reciprocity and rational Poitou–Tate exactness (H5, `brox/main/research/grh-comparison/30-dual-reciprocity-and-relaxed-selmer.md:L65-L67`; `rounds/026/Rank.md:L32`) give exact orthogonal complements:
   $$J^D = J^\perp, \qquad J = (J^D)^\perp, \qquad \dim J + \dim J^D = N + k + 1 = \dim(B_0 \oplus O). \tag{4.7}$$

*Proof.* Exactness of (4.5) is the definition of $F_{\mathrm{fine}}, F_{\mathrm{fine}}^D$; (4.6) follows immediately from (4.3). Global reciprocity gives $J^D \subseteq J^\perp$, and (4.6) shows $\dim J^D = (N + k + 1) - \dim J = \dim J^\perp$ identically for all $(u, u_D)$ (note $u$ and $u_D$ cancel in the sum $\dim J + \dim J^D$ while remaining explicit in each summand). Hence $J^D = J^\perp$, and by nondegeneracy of the pairing, $J = (J^D)^\perp$. $\square$

### Remark 4.3 (Cross-check with CB63 (63.2)–(63.4))

For later use in Section 6, recall CB63's off-$p$ valuation row map $R_{\mathrm{off}} = \operatorname{pr}_O \circ \operatorname{loc} : A[1/p] \to O$ (`brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L50-L63`), with $\rho := \operatorname{rank} R_{\mathrm{off}} = \dim(\operatorname{pr}_O J)$, $D_{\mathrm{off}} := N - 1 - \rho \ge 0$, $S_p^{\mathrm{rel}} := \ker R_{\mathrm{off}}$, and $C_p := \operatorname{loc}_p(S_p^{\mathrm{rel}}) \subseteq B_0$. Because elements of $S_p^{\mathrm{rel}}$ vanish at all $v \ne p$ by H4(2)–(3), localization at $p$ gives the exact sequence (`brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L55`):
$$0 \longrightarrow F_{\mathrm{fine}} \longrightarrow S_p^{\mathrm{rel}} \xrightarrow{\;\operatorname{loc}_p\;} C_p \longrightarrow 0. \tag{4.8}$$
Hence, keeping both $u$ and $u_D$ explicit (`brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L57-L61`):
$$\begin{aligned}
\dim_{\mathbb{Q}_p} S_p^{\mathrm{rel}} &= \left(N + \frac{k}{2} + 1 + u_D\right) - (N - 1 - D_{\mathrm{off}}) = \frac{k}{2} + 2 + u_D + D_{\mathrm{off}}, \\
c := \dim_{\mathbb{Q}_p} C_p &= \frac{k}{2} + 2 + u_D - u + D_{\mathrm{off}}, \\
\dim_{\mathbb{Q}_p} C_p^\perp &= (k + 2) - c = \frac{k}{2} + u - u_D - D_{\mathrm{off}}.
\end{aligned} \tag{4.9}$$
Notice also from CB63 (63.2)–(63.3) (`brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L36-L46`) that the ordinary Bloch–Kato finite Selmer groups satisfy $\dim S_f(V) = k/2 + 1 + u_D + D_{\mathrm{all}}$ and $\dim S_f(V^D) = u_D + D_{\mathrm{all}}$ (so $S_f(V)$ can never vanish for $k \ge 4$), whereas $u$ and $u_D$ remain unrestricted nonnegative integers subject only to (4.4).

---

## 5. Exact Mixed Kernel Dimension Formula and Global Fine-Rank Bounds

Assume H1–H7. Define the dual off-$p$ vanishing space (`rounds/026/Rank.md:L7-L8`; `rounds/026/Dual.md:L28`):
$$Y := \ker\!\left(\operatorname{loc}_{\mathrm{off}}^D : H^1(G_{\mathbb{Q},S}, V^D) \longrightarrow O^*\right), \qquad y := \dim_{\mathbb{Q}_p} Y, \qquad q := \dim_{\mathbb{Q}_p}(\operatorname{loc}_p^D Y). \tag{5.1}$$
Since elements of $Y$ already vanish at every $v \in S \setminus \{p\}$ rationally, localization at $p$ on $Y$ has kernel precisely $F_{\mathrm{fine}}^D$:
$$0 \longrightarrow F_{\mathrm{fine}}^D \longrightarrow Y \xrightarrow{\;\operatorname{loc}_p^D\;} \operatorname{loc}_p^D(Y) \longrightarrow 0 \quad \Longrightarrow \quad q = y - u_D \ge 0. \tag{5.2}$$
And the definition of $Y$ gives the exact sequence
$$0 \longrightarrow Y \longrightarrow H^1(G_{\mathbb{Q},S}, V^D) \xrightarrow{\;\operatorname{loc}_{\mathrm{off}}^D\;} \operatorname{pr}_{O^*}(J^D) \longrightarrow 0 \quad \Longrightarrow \quad y + \operatorname{rank}(\operatorname{loc}_{\mathrm{off}}^D) = \frac{k}{2} + u. \tag{5.3}$$

### Theorem 5.1 (Exact mixed kernel dimension, two equivalent derivations)

Under H1–H7, with $u$ and $u_D$ kept completely explicit:
$$\operatorname{rank}_{\mathbb{Q}_p} \lambda_{\mathbb{Q}} = k + 2 - q = k + 2 + u_D - y, \tag{5.4}$$
$$\operatorname{rank}_{\mathbb{Z}_p} H_{\mathrm{mix}} = N - 1 - \frac{k}{2} + u_D + q = N - 1 - \frac{k}{2} + y = u + (N - 1) - \operatorname{rank}(\operatorname{loc}_{\mathrm{off}}^D). \tag{5.5}$$

*Proof (Derivation A: dual annihilator at $p$, `rounds/026/Rank.md:L32`).*
Under the perfect local Tate pairing on $B_0 \times B_0^*$, a functional $\psi \in B_0^*$ annihilates $\operatorname{im}(\lambda_{\mathbb{Q}}) = \operatorname{pr}_{B_0}(J)$ iff $(\psi, 0) \in B_0^* \oplus O^*$ annihilates $J \subseteq B_0 \oplus O$. By Proposition 4.2 (4.7), $(\psi, 0) \in J^\perp = J^D$, which holds iff there exists $z \in H^1(G_{\mathbb{Q},S}, V^D)$ with $\operatorname{loc}_p^D(z) = \psi$ and $\operatorname{loc}_{\mathrm{off}}^D(z) = 0$, i.e. $\psi \in \operatorname{loc}_p^D(Y)$. Therefore
$$(\operatorname{im} \lambda_{\mathbb{Q}})^\perp = \operatorname{loc}_p^D(Y) \subseteq B_0^*,$$
and since $\dim B_0 = k + 2$ (H4(4)),
$$\operatorname{rank}_{\mathbb{Q}_p} \lambda_{\mathbb{Q}} = (k + 2) - \dim(\operatorname{loc}_p^D Y) = k + 2 - q = k + 2 + u_D - y,$$
proving (5.4). Substituting (4.3) and (5.4) into Theorem 3.4 (3.6) gives
$$\operatorname{rank}_{\mathbb{Z}_p} H_{\mathrm{mix}} = \left(N + \frac{k}{2} + 1 + u_D\right) - (k + 2 - q) = N - 1 - \frac{k}{2} + u_D + q = N - 1 - \frac{k}{2} + y.$$
Finally, substituting $y = \frac{k}{2} + u - \operatorname{rank}(\operatorname{loc}_{\mathrm{off}}^D)$ from (5.3) gives $\operatorname{rank}_{\mathbb{Z}_p} H_{\mathrm{mix}} = u + (N - 1) - \operatorname{rank}(\operatorname{loc}_{\mathrm{off}}^D)$, proving (5.5).

*Proof (Derivation B: direct exact sequence on off-$p$ localization, `rounds/026/Rank.md:L34`).*
By Theorem 3.4 (3.5), $H_{\mathrm{mix}}[1/p] \cong \ker(\lambda_{\mathbb{Q}})$. An element $x \in \ker(\lambda_{\mathbb{Q}})$ has full localization $(0, \operatorname{loc}_{\mathrm{off}}(x)) \in J \cap (0 \oplus O)$, and vanishes under $\operatorname{loc}_{\mathrm{off}}$ iff $x \in F_{\mathrm{fine}}$. By (4.7), $(0, w) \in J = (J^D)^\perp$ iff $\langle w, \phi \rangle_O = 0$ for all $(\psi, \phi) \in J^D$, i.e. iff $w \in (\operatorname{pr}_{O^*} J^D)^\perp$ inside $O$. This yields the exact sequence
$$0 \longrightarrow F_{\mathrm{fine}} \longrightarrow H_{\mathrm{mix}}[1/p] \xrightarrow{\;\operatorname{loc}_{\mathrm{off}}\;} (\operatorname{pr}_{O^*} J^D)^\perp \longrightarrow 0. \tag{5.6}$$
Since $\dim O = N - 1$ and $\dim(\operatorname{pr}_{O^*} J^D) = \operatorname{rank}(\operatorname{loc}_{\mathrm{off}}^D)$, taking dimensions in (5.6) immediately gives $\operatorname{rank}_{\mathbb{Z}_p} H_{\mathrm{mix}} = u + (N - 1) - \operatorname{rank}(\operatorname{loc}_{\mathrm{off}}^D)$, and (5.3) recovers $N - 1 - \frac{k}{2} + y$. $\square$

### Corollary 5.2 (Global bounds, equality criteria, and fine-rank sensitivity)

Under H1–H7 (`rounds/026/Rank.md:L18-L20,L36`):
$$\max\!\left(u,\; N - 1 - \frac{k}{2} + u_D\right) \le \operatorname{rank}_{\mathbb{Z}_p} H_{\mathrm{mix}} \le u + N - 1. \tag{5.7}$$
Moreover:
1. **Left bound $u$**: $\operatorname{rank}_{\mathbb{Z}_p} H_{\mathrm{mix}} = u \iff \operatorname{loc}_{\mathrm{off}}^D : H^1(G_{\mathbb{Q},S}, V^D) \to O^*$ is surjective (equivalently $J \cap (0 \oplus O) = 0$, so every element of $H_{\mathrm{mix}}[1/p] \cong \ker \lambda_{\mathbb{Q}}$ lies in $F_{\mathrm{fine}}$).
2. **Left bound $N - 1 - \frac{k}{2} + u_D$**: $\operatorname{rank}_{\mathbb{Z}_p} H_{\mathrm{mix}} = N - 1 - \frac{k}{2} + u_D \iff q = 0 \iff Y = F_{\mathrm{fine}}^D \iff \lambda_{\mathbb{Q}} : A[1/p] \to B_0$ is surjective. In particular, vanishing of the dual fine kernel ($u_D = 0$) alone does **not** force equality: whenever $q = \dim(\operatorname{loc}_p^D Y) > 0$, the rank exceeds $N - 1 - \frac{k}{2} + u_D$ by $q$ (`rounds/026/Rank.md:L20`).
3. **Right bound $u + N - 1$**: $\operatorname{rank}_{\mathbb{Z}_p} H_{\mathrm{mix}} = u + N - 1 \iff \operatorname{loc}_{\mathrm{off}}^D = 0 \iff Y = H^1(G_{\mathbb{Q},S}, V^D)$ (equivalently $q = \frac{k}{2} + u - u_D$ and $\operatorname{rank} \lambda_{\mathbb{Q}} = \frac{k}{2} + 2 - u + u_D$).
4. **Weight $k = 4$ non-injectivity**: At $k = 4$, (5.7) becomes
   $$\max(u,\; N - 3 + u_D) \le \operatorname{rank}_{\mathbb{Z}_p} H_{\mathrm{mix}} \le u + N - 1.$$
   Hence for $N \ge 4$ active finite places, $\operatorname{rank}_{\mathbb{Z}_p} H_{\mathrm{mix}} \ge N - 3 + u_D \ge 1$ even when $u = u_D = 0$: rational injectivity of $f$ is impossible (`rounds/026/Rank.md:L20`).
5. **Direct effect of nonzero fine ranks**:
   - If $u > 0$, then $\operatorname{rank}_{\mathbb{Z}_p} H_{\mathrm{mix}} \ge u \ge 1$ unconditionally for *every* $N \ge 1$ and *every* even $k \ge 4$ (because $F_{\mathrm{fine}} \hookrightarrow H_{\mathrm{mix}}[1/p]$ directly in (5.6)).
   - If $u_D > 0$, the lower bound $N - 1 - \frac{k}{2} + u_D$ increases by $+u_D$; for instance, at $k = 4$ and $N = 3$, $u_D \ge 1$ already forces $\operatorname{rank}_{\mathbb{Z}_p} H_{\mathrm{mix}} \ge u_D \ge 1$.
   - Rational injectivity ($\operatorname{rank}_{\mathbb{Z}_p} H_{\mathrm{mix}} = 0$) requires **all three** of: $u = 0$, $N - 1 - \frac{k}{2} + u_D \le 0$, and $y = \frac{k}{2} - (N - 1)$ (equivalently $\operatorname{rank}(\operatorname{loc}_{\mathrm{off}}^D) = N - 1$).

*Proof.* In (5.3), $\operatorname{loc}_{\mathrm{off}}^D$ factors through $H^1(G_{\mathbb{Q},S}, V^D)/F_{\mathrm{fine}}^D \cong J^D$, which has dimension $\frac{k}{2} + u - u_D$ by (4.6), and maps into $O^*$ of dimension $N - 1$. Therefore
$$0 \le \operatorname{rank}(\operatorname{loc}_{\mathrm{off}}^D) \le \min\!\left(N - 1,\; \frac{k}{2} + u - u_D\right).$$
Substituting into (5.5) ($\operatorname{rank} H_{\mathrm{mix}} = u + (N - 1) - \operatorname{rank}(\operatorname{loc}_{\mathrm{off}}^D)$) yields
$$u + (N - 1) - \min\!\left(N - 1,\; \frac{k}{2} + u - u_D\right) = \max\!\left(u,\; N - 1 - \frac{k}{2} + u_D\right) \le \operatorname{rank}_{\mathbb{Z}_p} H_{\mathrm{mix}} \le u + N - 1.$$
All equality characterizations follow directly from (5.2)–(5.6). $\square$

---

## 6. Sharpened Primal-Row Bounds via CB63's $R_{\mathrm{off}}, C_p, W_p$ and Linear-Algebra Sharpness

We now incorporate CB63's off-$p$ primal row map $R_{\mathrm{off}}$ and (under H8) the rank-three indexed local span $W_p = \operatorname{loc}_p(U_k)$ (`brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L50-L69`; `rounds/026/Rank.md:L38-L44`). Recall from Remark 4.3:
$$\rho = \operatorname{rank} R_{\mathrm{off}} = \dim(\operatorname{pr}_O J) = N - 1 - D_{\mathrm{off}}, \qquad C_p = \operatorname{loc}_p(\ker R_{\mathrm{off}}), \qquad c = \dim C_p = \frac{k}{2} + 2 + u_D - u + D_{\mathrm{off}}.$$

### Proposition 6.1 (The graph-quotient map $\theta$ linking CB63 to $H_{\mathrm{mix}}$)

Under H1–H7, the subspace $J \subseteq B_0 \oplus O$ satisfies $J \cap (B_0 \oplus 0) = C_p \oplus 0$ and defines a well-defined $\mathbb{Q}_p$-linear map (`rounds/026/Rank.md:L42`)
$$\theta : \operatorname{pr}_O(J) \longrightarrow B_0 / C_p, \qquad \theta(v) := x_p \bmod C_p \quad \text{whenever } (x_p, v) \in J.$$
Then:
1. $\operatorname{im}(\theta) = \operatorname{pr}_{B_0}(J) / C_p = \operatorname{im}(\lambda_{\mathbb{Q}}) / C_p$, so $\operatorname{rank}_{\mathbb{Q}_p} \lambda_{\mathbb{Q}} = c + \operatorname{rank} \theta$.
2. $\ker(\theta) = \{v \in O : (0, v) \in J\} \cong J \cap (0 \oplus O)$, so $\dim \ker \theta = \rho - \operatorname{rank} \theta$.
3. $\dim(\operatorname{coker} \theta) = (k + 2 - c) - \operatorname{rank} \theta = \left(\frac{k}{2} + u - u_D - D_{\mathrm{off}}\right) - \operatorname{rank} \theta = q$.
4. The exact mixed kernel dimension in terms of CB63's parameters $(u, D_{\mathrm{off}}, \theta)$ is
   $$\operatorname{rank}_{\mathbb{Z}_p} H_{\mathrm{mix}} = u + \rho - \operatorname{rank} \theta = u + (N - 1 - D_{\mathrm{off}}) - \operatorname{rank} \theta. \tag{6.1}$$
   Without using $W_p$, $0 \le \operatorname{rank} \theta \le \min(\rho, k + 2 - c)$ immediately sharpens the upper bound of (5.7) to $\operatorname{rank}_{\mathbb{Z}_p} H_{\mathrm{mix}} \le u + \rho = u + N - 1 - D_{\mathrm{off}}$ while preserving the lower bound $\max(u, N - 1 - \frac{k}{2} + u_D)$.

*Proof.*
- *Well-definedness:* If $(x_p, v), (x'_p, v) \in J$, then $(x_p - x'_p, 0) \in J \cap (B_0 \oplus 0) = \operatorname{loc}(\ker R_{\mathrm{off}}) = C_p \oplus 0$, so $x_p \equiv x'_p \pmod{C_p}$.
- *Image and kernel:* Clearly $\operatorname{im}(\theta) = \operatorname{pr}_{B_0}(J)/C_p$. If $\theta(v) = 0$, then $(x_p, v) \in J$ for some $x_p \in C_p$; subtracting $(x_p, 0) \in J$ gives $(0, v) \in J$. Conversely $(0, v) \in J \implies \theta(v) = 0$.
- *Dimensions:* By (5.6), $\operatorname{rank}_{\mathbb{Z}_p} H_{\mathrm{mix}} = u + \dim(J \cap (0 \oplus O)) = u + \dim \ker \theta = u + \rho - \operatorname{rank} \theta$. Comparing $\operatorname{rank} \lambda_{\mathbb{Q}} = c + \operatorname{rank} \theta$ with (5.4) ($\operatorname{rank} \lambda_{\mathbb{Q}} = k + 2 - q$) gives $q = (k + 2 - c) - \operatorname{rank} \theta = \dim(\operatorname{coker} \theta)$, and substituting (4.9) for $c$ confirms both the cokernel formula and the cancellation of $D_{\mathrm{off}}$ in the lower bound $u + \rho - (k + 2 - c) = N - 1 - \frac{k}{2} + u_D$. $\square$

### Theorem 6.2 (Sharpened primal-row interval incorporating $W_p$ and $r_0$)

Assume H1–H8. Set $\ell_W := \dim_{\mathbb{Q}_p}(C_p \cap W_p) \in \{0, 1, 2, 3\}$, $O_0 := R_{\mathrm{off}}(U_k) \subseteq \operatorname{pr}_O(J)$, and $r_0 := \dim_{\mathbb{Q}_p} O_0$. Then:
1. $r_0 \in \{2, 3\}$ counts precisely the active channels possessing at least one active prime other than $p$ (`brox/d7b5a1c8/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md:L5,L34,L49`; `rounds/026/Rank.md:L44`). Moreover,
   $$3 - \ell_W \le r_0 \le \rho \le N - 1, \qquad D_{\mathrm{off}} \le N - 1 - r_0. \tag{6.2}$$
2. $\theta(O_0) = (W_p + C_p)/C_p$ has dimension $3 - \ell_W$, and the rank of $\theta$ satisfies
   $$3 - \ell_W \le \operatorname{rank} \theta \le \min\!\left(\frac{k}{2} + u - u_D - D_{\mathrm{off}},\; 3 - \ell_W + \rho - r_0\right). \tag{6.3}$$
3. Consequently, with $u$ and $u_D$ explicit (`rounds/026/Rank.md:L40,L44`):
   $$\max\!\left(N - 1 - \frac{k}{2} + u_D,\; u + r_0 + \ell_W - 3\right) \le \operatorname{rank}_{\mathbb{Z}_p} H_{\mathrm{mix}} \le u + \rho - (3 - \ell_W). \tag{6.4}$$
   Because $r_0 + \ell_W - 3 \ge 0$ by (6.2), the left side of (6.4) automatically dominates $\max(u, N - 1 - \frac{k}{2} + u_D)$.
4. **Specializations:**
   - *All three channels have an off-$p$ active prime ($r_0 = 3$):* the extra lower bound in (6.4) becomes $u + \ell_W$ (`rounds/026/Rank.md:L44`), giving
     $$\max\!\left(N - 1 - \frac{k}{2} + u_D,\; u + \ell_W\right) \le \operatorname{rank}_{\mathbb{Z}_p} H_{\mathrm{mix}} \le u + \rho - (3 - \ell_W).$$
   - *Minimal active support ($N = 3$ under H8):* each of the three disjoint active channels has exactly one active prime, so $p$ is the sole active prime in its channel ($r_0 = 2$). Then (6.2) forces $\rho = 2 = r_0$, $D_{\mathrm{off}} = 0$, and $\ell_W \ge 1$; the upper bound $u + \rho - (3 - \ell_W)$ and extra lower bound $u + r_0 + \ell_W - 3$ coincide, fixing the **exact** rank for every even $k \ge 4$:
     $$\operatorname{rank}_{\mathbb{Z}_p} H_{\mathrm{mix}} = u + \ell_W - 1 \qquad (N = 3,\; \text{H1–H8}).$$
   - *Link to CB63 (63.6):* with $t_p = \dim(C_p \cap P)$ (`brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L65-L73`), $0 \le t_p \le \ell_W \le t_p + 1 \le 3$, and a relaxed pure-dual detector exists iff $\ell_W = t_p$.

*Proof.*
1. By H8, the three channels $a, b, c$ are active and have pairwise disjoint prime supports (`brox/d7b5a1c8/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md:L5`), and $p$ lies in exactly one channel. Hence the other two channels each contain at least one active prime $\ne p$, so $r_0 \in \{2, 3\}$ ($r_0 = 3$ iff $p$'s channel also has another active prime; $r_0 = 2$ iff $p$ is the sole active prime in its channel, matching CB52's obstruction `brox/main/research/grh-comparison/30-dual-reciprocity-and-relaxed-selmer.md:L41-L44`). Clearly $O_0 = R_{\mathrm{off}}(U_k) \subseteq R_{\mathrm{off}}(A[1/p]) = \operatorname{pr}_O(J)$, so $r_0 \le \rho = N - 1 - D_{\mathrm{off}}$, giving $D_{\mathrm{off}} \le N - 1 - r_0$. Moreover, $\ker(R_{\mathrm{off}}|_{U_k}) = U_k \cap S_p^{\mathrm{rel}}$ has dimension $3 - r_0$. Since $\operatorname{loc}_p|_{U_k} : U_k \xrightarrow{\sim} W_p$ is an isomorphism by H8 ($\dim U_k = \dim W_p = 3$, `brox/d7b5a1c8/research/additive-period-geometry/39-faithful-marked-quotient.md:L51-L53`), $\operatorname{loc}_p(U_k \cap S_p^{\mathrm{rel}}) \subseteq C_p \cap W_p$, forcing $3 - r_0 \le \ell_W$, i.e. $3 - \ell_W \le r_0$.
2. For every $x \in U_k$, $(\operatorname{loc}_p(x), R_{\mathrm{off}}(x)) \in J$, so $\theta(R_{\mathrm{off}}(x)) = \operatorname{loc}_p(x) \bmod C_p$. Hence $\theta(O_0) = (W_p + C_p)/C_p \cong W_p / (C_p \cap W_p)$, which has dimension $3 - \ell_W$. Thus $\operatorname{rank} \theta \ge 3 - \ell_W$. Choosing any complement $O_1$ with $\operatorname{pr}_O(J) = O_0 \oplus O_1$ ($\dim O_1 = \rho - r_0$), we have $\operatorname{im}(\theta) = \theta(O_0) + \theta(O_1)$, so $\operatorname{rank} \theta \le (3 - \ell_W) + (\rho - r_0)$. Combining with $\operatorname{rank} \theta \le \dim(B_0/C_p) = k + 2 - c = \frac{k}{2} + u - u_D - D_{\mathrm{off}}$ gives (6.3).
3. Substituting (6.3) into (6.1) yields (6.4):
   - Upper bound: $\operatorname{rank} H_{\mathrm{mix}} = u + \rho - \operatorname{rank} \theta \le u + \rho - (3 - \ell_W)$.
   - Lower bound: $\operatorname{rank} H_{\mathrm{mix}} \ge u + \rho - \min(k + 2 - c,\; 3 - \ell_W + \rho - r_0) = \max(N - 1 - \frac{k}{2} + u_D,\; u + r_0 + \ell_W - 3)$.
   *(Geometric check of $u + r_0 + \ell_W - 3$:* every $z \in C_p \cap W_p$ equals both $\operatorname{loc}_p(x)$ for some $x \in S_p^{\mathrm{rel}}$ and $\operatorname{loc}_p(u_0)$ for a unique $u_0 \in U_k$; then $x - u_0 \in \ker(\lambda_{\mathbb{Q}})$ has off-$p$ image $-R_{\mathrm{off}}(u_0)$. Since $\dim \ker(R_{\mathrm{off}}|_{U_k}) = 3 - r_0$, at least $\ell_W - (3 - r_0)$ independent directions survive in $J \cap (0 \oplus O) \cong \ker(\lambda_{\mathbb{Q}})/F_{\mathrm{fine}}$, giving $\dim \ker(\lambda_{\mathbb{Q}}) \ge u + r_0 + \ell_W - 3$.)
4. The specializations at $r_0 = 3$ and $N = 3$ follow immediately by substitution into (6.2) and (6.4). $\square$

### Proposition 6.3 (Sharpness of (6.4) at the level of linear algebra)

Let nonnegative integers $(N, k, u, u_D, D_{\mathrm{off}}, r_0, \ell_W)$ satisfy the feasibility constraints forced by (4.4), (4.9), and (6.2)–(6.3): $k \ge 4$ even, $0 \le D_{\mathrm{off}} \le N - 1$, $\rho = N - 1 - D_{\mathrm{off}}$, $3 - \ell_W \le r_0 \le \rho$, $0 \le \ell_W \le \min(3, c)$ with $c = \frac{k}{2} + 2 + u_D - u + D_{\mathrm{off}}$, and $3 - \ell_W \le k + 2 - c = \frac{k}{2} + u - u_D - D_{\mathrm{off}}$. Then for **every** integer $R$ in the closed interval (6.4), there exist subspaces $J \subseteq B_0 \oplus O$ and $J^D = J^\perp \subseteq B_0^* \oplus O^*$ matching all prescribed dimensions $(c, \rho, r_0, \ell_W, \dim J, \dim J^D)$ with $\dim(J \cap (0 \oplus O)) + u = R$.

*Proof (`rounds/026/Rank.md:L44`).* Fix $C_p \subseteq B_0$ ($\dim c$), $W_p \subseteq B_0$ ($\dim 3$, $\dim(C_p \cap W_p) = \ell_W$), $O_0 \subseteq O_{\mathrm{im}} \subseteq O$ ($\dim O_0 = r_0$, $\dim O_{\mathrm{im}} = \rho$), and a surjective linear map $\theta_0 : O_0 \twoheadrightarrow (W_p + C_p)/C_p$ (possible since $3 - \ell_W \le r_0$). Choose complements $O_{\mathrm{im}} = O_0 \oplus O_1$ ($\dim O_1 = \rho - r_0$) and $B_0/C_p = ((W_p + C_p)/C_p) \oplus Q_1$ ($\dim Q_1 = (k + 2 - c) - (3 - \ell_W)$). For any integer $s$ with
$$0 \le s \le \min\!\left(\rho - r_0,\; (k + 2 - c) - (3 - \ell_W)\right),$$
pick a linear map $\theta_1 : O_1 \to Q_1$ of rank $s$, set $\theta = \theta_0 \oplus \theta_1 : O_{\mathrm{im}} \to B_0/C_p$ (so $\operatorname{rank} \theta = (3 - \ell_W) + s$), and define $J \subseteq B_0 \oplus O_{\mathrm{im}} \subseteq B_0 \oplus O$ to be the preimage of $\operatorname{graph}(\theta) \subseteq (B_0/C_p) \oplus O_{\mathrm{im}}$. Then:
- $J \cap (B_0 \oplus 0) = C_p \oplus 0$, $\operatorname{pr}_O(J) = O_{\mathrm{im}}$, and $\theta(O_0) = (W_p + C_p)/C_p$;
- $\dim J = c + \rho = \left(\frac{k}{2} + 2 + u_D - u + D_{\mathrm{off}}\right) + (N - 1 - D_{\mathrm{off}}) = N + \frac{k}{2} + 1 + u_D - u$, matching (4.6);
- $J^D := J^\perp$ has dimension $(N + k + 1) - \dim J = \frac{k}{2} + u - u_D$, matching (4.6);
- $u + \dim(J \cap (0 \oplus O)) = u + \rho - (3 - \ell_W) - s$, which sweeps **every** integer from $u + \rho - (3 - \ell_W)$ (at $s = 0$) down to $\max(N - 1 - \frac{k}{2} + u_D,\; u + r_0 + \ell_W - 3)$ (at $s = \min(\rho - r_0,\; (k+2-c) - (3 - \ell_W))$).

This establishes sharpness at the level of linear algebra only; it asserts no arithmetic realization by an elliptic fiber (`rounds/026/Rank.md:L44`). $\square$

---

## 7. Rational Dimension vs. Integral Saturation

The exact formulas in Sections 5–6 determine only the **rational dimension** $\operatorname{rank}_{\mathbb{Z}_p} H_{\mathrm{mix}} = \dim_{\mathbb{Q}_p} H_{\mathrm{mix}}[1/p]$. Across CB64, AP70, `Reduction.md`, `Rank.md`, `Dual.md`, and `Kernel.md`, there are **five** distinct points where rational dimension and integral saturation diverge.

### 7.1 Global/local pure-in-mixed saturation vs. the local zero-valuation lattice index (AP70b–c)

- By Proposition 3.1 (and AP70b (70.3), `brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:L47-L52`), $A/E_0 \hookrightarrow G_{\mathrm{mix}}$ and $B/P_0 \hookrightarrow L_p$ are **saturated** (free cokernels), and globally the inverse image in $Q_{\mathbb{Q}_p}$ of the integral mixed image equals $Q_p^0 = \operatorname{im}(\Lambda_p^U \to U_{\mathbb{Q}_p}/P_{\mathbb{Q}_p})$ with no new denominator (`brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:L53`).
- Locally at an active $p$, however, torsion-freeness of $H^1(\mathbb{Q}_p, \mathbb{Z}_p^2)$ does **not** force equality between the quotient image of the zero-valuation sublattice $L_p^{\mathrm{quot}} = \operatorname{im}(\ker(v|_B) \to L_p)$ and the full mixed local image $L_p^{\mathrm{mix}} = \operatorname{im}(H^1(\mathbb{Q}_p, \mathcal{T})) \cap \operatorname{im}(H_p) = \operatorname{im}(B \to B/P_0)$ (`brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:L64-L82`): an integral lift from $T$ can differ rationally by a multiple of $\eta$. AP70c (70.4)–(70.5) proves the exact finite cyclic discrepancy
  $$L_p^{\mathrm{quot}} \subseteq L_p^{\mathrm{mix}} \subseteq (D_k d'_p)^{-1} L_p^{\mathrm{quot}}, \qquad L_p^{\mathrm{mix}} / L_p^{\mathrm{quot}} \simeq v(B) / v(B \cap P). \tag{7.1}$$

### 7.2 Integral index $[H_{\mathrm{mix}} : \operatorname{im} K]$ missed by rational kernel equality

- Rationally, Theorem 3.4 (3.5) gives $H_{\mathrm{mix}}[1/p] \xrightarrow{\sim} K[1/p]$ (`rounds/026/Rank.md:L28`), so $\operatorname{rank}_{\mathbb{Z}_p} H_{\mathrm{mix}} = \operatorname{rank}_{\mathbb{Z}_p} K$.
- Integrally, however, $H_{\mathrm{mix}} \cong \lambda^{-1}(P_0)/E_0$ does **not** equal $K$ in general: by (3.4), $K$ has finite index $|(\lambda A \cap P_0)/\lambda(E_0)|$ inside $H_{\mathrm{mix}}$ (`rounds/026/Kernel.md:L5-L13`), because the rational isomorphism $\lambda_{\mathbb{Q}}|_E : E \xrightarrow{\sim} P$ does not supply an integral inverse on the saturated marked planes $E_0 \to P_0$ (`rounds/026/Rank.md:L28`).

### 7.3 Rational kernel rank vs. the integral defect exponent $m_{\mathrm{def}}$

Assume H9 (`rounds/025/Result.md:L7-L23`; `rounds/026/Reduction.md:L5-L13`; `rounds/026/Dual.md:L7-L24`). For $f z_0 = p^j w$, Theorem 3.4 reduces $m_{\mathrm{def}}$ to the pure lattice at $p$ alone:
$$m_{\mathrm{def}} = \min\{b \ge 0 : p^b \hat{w} \in \lambda A + P_0\}, \tag{7.2}$$
where $\hat{w} \in B$ lifts $w_p$ (possible since $B/P_0 \hookrightarrow L_p$ is saturated and $p^j w$ comes from pure cohomology, `rounds/026/Reduction.md:L11`). Put $U_B = B \cap \lambda(A[1/p])$, $M = \lambda A + P_0$, and $F_{\mathrm{def}} = U_B / M$ (finite since $P \subseteq \lambda(A[1/p])$, `rounds/026/Dual.md:L9-L11`).

- **Only $\operatorname{rank}_{\mathbb{Z}_p} H_{\mathrm{mix}} = 0$ constrains $m_{\mathrm{def}}$:** if $\operatorname{rank}_{\mathbb{Z}_p} H_{\mathrm{mix}} = 0$, then $H_{\mathrm{mix}} = 0$ (since $G_{\mathrm{mix}}$ is torsion-free), so $p^b z_0 \in H_{\mathrm{mix}} + p^j G_{\mathrm{mix}} = p^j G_{\mathrm{mix}}$ forces $b \ge j$ by primitivity of $z_0$, hence $m_{\mathrm{def}} = j$ (`rounds/025/Result.md:L21-L23`).
- **Whenever $\operatorname{rank}_{\mathbb{Z}_p} H_{\mathrm{mix}} \ge 1$, rational rank decides nothing about $m_{\mathrm{def}}$ or the elementary divisors of $F_{\mathrm{def}}$** (`rounds/026/Rank.md:L46`):
  - Even for a single rank-1 kernel, the elementary map $f(x, y) = p^j x + p^a y$ on $\mathbb{Z}_p^2 \to \mathbb{Z}_p$ with $z_0 = (1, 0)$ has $\operatorname{rank} \ker f = 1$ for every $0 \le a \le j$, yet attains every value $m_{\mathrm{def}} = a$ (`rounds/025/Result.md:L23`).
  - Conversely, even at $j = 1$, a nonzero evaluation detecting $m_{\mathrm{def}} = 1$ in $F_{\mathrm{def}}$ can require a discrete dual character of order $> p$ (e.g., $M = p^2 \mathbb{Z}_p \subset U_B = B = \mathbb{Z}_p$ with $\hat{w} = p$, or made primitive by adjoining a second unit coordinate $M_2 = B_2 = \mathbb{Z}_p$, $\hat{w}_2 = 1$; `rounds/026/Dual.md:L24`).

### 7.4 CB64 full-tuple lifting defect vs. projected primal saturation defect (`Dual.md`)

Let $W = V/T$, $C = H^1(G_{\mathbb{Q},S}, W)$ (primal discrete, CB64), and $W^D = T^D[1/p]/T^D$, $C^D = H^1(G_{\mathbb{Q},S}, W^D)$ (dual discrete, `Dual.md`). Compare the two exact integral obstructions:

1. **CB64 full-tuple dual lifting defect (`brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L82-L143`).** For full local dual tuples in $\Lambda_{\mathrm{loc}}^D = \bigoplus_{v \in S} H^1(\mathbb{Q}_v, T^D)/\mathrm{tors}$, let $\mathcal{A}$ be the intersection of $\Lambda_{\mathrm{loc}}^D$ with the rational annihilator of full primal localization and $\mathcal{I}$ the image of integral global $H^1(G_{\mathbb{Q},S}, T^D)$. Compact/discrete Poitou–Tate duality yields
   $$(\mathcal{A}/\mathcal{I})^\vee \simeq K_2(T) / \partial(K_1(W)), \tag{7.3}$$
   where $K_2(T) = \ker(H^2(G_{\mathbb{Q},S}, T)_{\mathrm{tors}} \to \bigoplus_{v \in S} H^2(\mathbb{Q}_v, T)_{\mathrm{tors}})$ and $K_1(W) = \ker(C \to \bigoplus_{v \in S} H^1(\mathbb{Q}_v, W))$ (CB64 (64.4), `brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L120-L132`). Projecting to $p$ gives the finite quotient $\pi_p(\mathcal{A})/\pi_p(\mathcal{I})$ (CB64 (64.5), `brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L137-L143`). Thus, if $K_2(T) = 0$, the full-tuple lifting defect $\mathcal{A}/\mathcal{I}$ vanishes identically.
2. **Projected primal saturation defect $F_{\mathrm{def}} = U_B/(\lambda A + P_0)$ (`rounds/026/Dual.md:L13-L42`).** Let $K_1^D = \ker(C^D \to \bigoplus_{v\in S} H^1(\mathbb{Q}_v, W^D))$, $D^D \subset C^D$ the global rational image, $D_p \subset H^1(\mathbb{Q}_p, W^D)$ the local rational image (identified with $\operatorname{Hom}(B, \mathbb{Q}_p/\mathbb{Z}_p)$ by integral local Tate duality), $Y_0 \subset C^D$ the discrete image of $Y$, and
   $$X := \left\{x \in C^D : \operatorname{loc}_v x = 0\;\forall v \ne p,\;\; \operatorname{loc}_p x \in D_p,\;\; \langle P_0, \operatorname{loc}_p x \rangle = 0 \text{ in } \mathbb{Q}_p/\mathbb{Z}_p\right\}.$$
   Compact/discrete Poitou–Tate duality gives $\operatorname{loc}_p(X) = \operatorname{Hom}(B/M, \mathbb{Q}_p/\mathbb{Z}_p)$, $\operatorname{loc}_p(Y_0) = \operatorname{Hom}(B/U_B, \mathbb{Q}_p/\mathbb{Z}_p)$, $p^{m_{\mathrm{def}}} = |\{\langle \hat{w}, \operatorname{loc}_p x \rangle : x \in X\}|$, and (`rounds/026/Dual.md:L30,L36`):
   $$F_{\mathrm{def}}^\vee \cong X / (K_1^D + Y_0), \qquad 0 \longrightarrow \frac{X \cap D^D}{(K_1^D \cap D^D) + Y_0} \longrightarrow F_{\mathrm{def}}^\vee \longrightarrow \frac{\partial X}{\partial K_1^D} \longrightarrow 0. \tag{7.4}$$
   Here the right term $\partial X / \partial K_1^D$ is a subquotient of $K_2(T^D)/\partial(K_1^D)$ (the coefficient-interchanged analogue of CB64 (7.3)), **but the left term $(X \cap D^D)/((K_1^D \cap D^D) + Y_0)$ is a genuinely new projection defect**: rational representatives of classes in $X \cap D^D$ may have nonzero *integral* off-$p$ localizations (hence zero in $W^D$ off $p$, yet not in $Y$ whose off-$p$ localization vanishes *rationally*).
   - *Linear-algebra witness (`rounds/026/Dual.md:L38`):* let primal localization into $\mathbb{Z}_p^2$ (first coordinate at $p$, second off $p$) be generated by $(p, 1)$. Global localization is saturated (zero full-tuple defect, zero $H^2$-torsion), and no nonzero rational annihilator $(1, -p)$ vanishes off $p$ ($Y = 0$). Yet the discrete image of $(1/p, -1) \bmod \mathbb{Z}_p^2$ vanishes off $p$ and evaluates to $1/p$ on $(1, 0)$, detecting the projection defect $p$ of $p\mathbb{Z}_p \subset \mathbb{Z}_p$ at $p$. (Linear-algebra example only; asserts no elliptic-fiber realization.)
   - Consequently, even vanishing of global degree-2 torsion ($K_2(T^D) = 0$) does **not** force saturation of $\lambda A + P_0$ in $U_B$ (`rounds/026/Dual.md:L38,L42`).

### 7.5 Sensitivity to enlarging $S$ by potentially good primes

Adding a potentially good finite prime $v \ne p$ to $S$ leaves $A[1/p]$, $H^1(G_{\mathbb{Q},S}, V^D)$, $F_{\mathrm{fine}}$, $F_{\mathrm{fine}}^D$, $J$, $J^D$, and $\operatorname{rank}_{\mathbb{Z}_p} H_{\mathrm{mix}}$ **unchanged** (since $H^1(\mathbb{Q}_v, V) = H^1(\mathbb{Q}_v, V^D) = 0$ by H4(2), and Proposition 3.2 still holds for any finite $S$). Integrally, however, enlarging $S$ can alter finite torsion in $H^1(\mathbb{Q}_v, T)$, $H^2(G_{\mathbb{Q},S}, T)_{\mathrm{tors}}$, and saturation (`brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:L44`).

---

## 8. Source Citation Audit Index

| Result in this note | Exact `$the source notes` citations |
|---|---|
| Hypotheses H1–H3 (fiber, $S$, $V$, $V^D$, real eigenspaces) | `brox/d7b5a1c8/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md:L5,L11-L15,L49`; `brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L7,L14,L21,L82`; `brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:L44,L55` |
| Hypothesis H4 (local dimensions, off-$p$ $\eta$-span, global $H^0=0$) | `brox/main/research/grh-comparison/30-dual-reciprocity-and-relaxed-selmer.md:L14-L18,L27`; `brox/main/research/grh-comparison/35-geometric-dual-selmer.md:L13-L29`; `brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L14-L19,L63` |
| Hypothesis H5 (finiteness, Poitou–Tate, global Euler characteristic) | `brox/main/research/grh-comparison/30-dual-reciprocity-and-relaxed-selmer.md:L67,L79`; `brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L21-L32,L95,L100,L108,L147`; `brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:L55-L65` |
| Hypothesis H6 & Prop. 3.1 (AP70 (70.1), $E, P$, saturation) | `brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:L13-L18,L22-L40,L47-L64`; `brox/d7b5a1c8/research/additive-period-geometry/39-faithful-marked-quotient.md:L51-L53`; `rounds/026/Reduction.md:L3,L11`; `rounds/026/Rank.md:L24`; `rounds/026/Dual.md:L5` |
| Prop. 3.2–3.3 & Thm. 3.4 (top rigidity, off-$p$ vanishing, $H_{\mathrm{mix}} \cong \lambda^{-1}(P_0)/E_0$, $H_{\mathrm{mix}}[1/p] \cong \ker\lambda_{\mathbb{Q}}$) | `brox/main/research/grh-comparison/30-dual-reciprocity-and-relaxed-selmer.md:L14-L18`; `brox/main/research/grh-comparison/91-compact-support-and-jet-determinants.md:L91`; `rounds/026/Reduction.md:L11-L13`; `rounds/026/Rank.md:L3,L24-L28`; `rounds/026/Dual.md:L5`; `rounds/026/Kernel.md:L3-L7` |
| Remark 3.5 (refutation of `Hint.md` $K_{\mathrm{off}}$ identification) | `rounds/026/Hint.md:L7-L15`; `rounds/026/Reduction.md:L9,L13`; `rounds/026/Rank.md:L3`; `rounds/026/Dual.md:L5` |
| Prop. 4.1–4.2 & Rem. 4.3 (CB63 (63.1)–(63.4), $J^D = J^\perp$) | `brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L9-L63`; `rounds/026/Rank.md:L32` |
| Thm. 5.1 & Cor. 5.2 (exact rank formulas, fine-rank bounds, $k=4, N \ge 4$) | `rounds/026/Rank.md:L5-L20,L32-L36`; `rounds/026/Dual.md:L28` |
| Prop. 6.1, Thm. 6.2 & Prop. 6.3 ($\theta$, $W_p$, $r_0$, $N=3$ exactness, linear-algebra sharpness) | `brox/d7b5a1c8/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md:L5,L34,L49`; `brox/d7b5a1c8/research/additive-period-geometry/39-faithful-marked-quotient.md:L31-L53`; `brox/main/research/grh-comparison/30-dual-reciprocity-and-relaxed-selmer.md:L41-L44,L75`; `brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L50-L73`; `rounds/026/Rank.md:L38-L44` |
| Sec. 7.1–7.5 (AP70c (70.4)–(70.5), $[H_{\mathrm{mix}}:\operatorname{im}K]$, $m_{\mathrm{def}}$, CB64 (64.4)–(64.5) vs. `Dual.md` projection defect) | `brox/d7b5a1c8/research/additive-period-geometry/43-mixed-coefficient-quotient.md:L47-L52,L64-L82`; `brox/main/research/grh-comparison/38-selmer-ranks-integral-defect.md:L82-L143`; `rounds/025/Result.md:L7-L23`; `rounds/026/Reduction.md:L5-L13`; `rounds/026/Rank.md:L28,L46`; `rounds/026/Dual.md:L7-L42`; `rounds/026/Kernel.md:L3-L13` |
