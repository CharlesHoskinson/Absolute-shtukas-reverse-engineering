# Model (F0.2): Axiom-by-Axiom Audit of `01-cyclotomic.md`, Tensor Laws, Specialization Functors, and Minimal Counterexamples

- **Audit Scope**: Complete verification of definitions, morphisms, compatible Frobenius lifts, Tate objects, rigid symmetric monoidal / tensor laws, Habiro base extension, specialization functors, integral divided jets, integral cyclotomic gluing, reduced-support non-cocycle, and the determinant direction identity in `brox/main/manuscript/01-cyclotomic.md:1-123` and `brox/main/manuscript/00-framework.md:1-49`, benchmarked against `brox/main/MASTER_PLAN.md:12,97`, `rounds/077/P0.md:8`, and `rounds/criteria.json:15-24`.
- **Audit Verdict**: `passed` (for the audit deliverable; per-axiom verdicts below use the exact 10-value vocabulary `{proved, passed, failed, disproved, counterexample, timeout, unknown, unsupported, cancelled, tool-error}`).

---

## Main claim

1. **Every explicit theorem stated in `brox/main/manuscript/01-cyclotomic.md:9-123` holds algebraically** once standard implicit quantifiers and conventions are made explicit:
   - **Proposition C1** (`01-cyclotomic.md:17-21`) holds as a nonempty **$\mathbb{Z}$-linear rigid symmetric monoidal additive (Karoubian, exact) category** $\mathbf{C1}(R)$ over $R = \mathbb{Z}[q, q^{-1}]$, with Tate objects $T(j)$ ($j \in \mathbb{Z}$), $T(i) \otimes T(j) \simeq T(i+j)$, $T(j)^\vee \simeq T(-j)$, prime Frobenius lifts $\psi_p \bmod p$, and faithful rigid symmetric monoidal base extension to $\mathbf{C1}(\mathcal{H})$ over the Habiro completion $\mathcal{H} = \varprojlim_N \mathbb{Z}[q]/(\prod_{i=1}^N (1-q^i))$ (using Habiro's Theorem 4.2, `visual/pages/habiro-cyclotomic-p9.pdf`, p. 1 [= Publ. RIMS 40, p. 9], to prove $\mathcal{H} \hookrightarrow \mathbb{Z}[[q-1]]$ is an integral domain so $[n]_q$ is a nonzero-divisor in $\mathcal{H}$).
   - **Proposition C2** (`01-cyclotomic.md:27-55`) holds over every commutative ring $S$ containing $\zeta, a$ for the $q$-Newton expansion and orbit-jet kernel $B_k(T) \mid f(T)$, and the orbit grouping $B_{lm+r}(T) = (T^m - a^m)^l B_r(T)$ holds over any field of characteristic $0$ (and more generally any commutative ring in which $T^m - a^m = \prod_{j=0}^{m-1}(T - \zeta^j a)$, e.g. $\mathbb{Z}[\zeta_m]$ or fields with $\mathrm{char}(K) \nmid m$).
   - **Lemma C3a, Theorem C3b, Theorem C3c** (`01-cyclotomic.md:61-101`) hold unconditionally for every prime $p$, distinct layers $0 \le r_1 < \cdots < r_t$, and multiplicities $a_i \ge 1$, giving exact index $p^{\sum_{i < j} a_i a_j d_{r_i}}$ (with implicit hypothesis $0 \le r < s$ inherited from Lemma C3a into Theorem C3b).
   - **Section C4** (`01-cyclotomic.md:103-113`) and the **determinant direction inequality** (`01-cyclotomic.md:115-123`) hold unconditionally; in fact we strengthen C4 by proving that **no** finite-rank object of $\mathbf{C1}(R)$ or $\mathbf{C1}(\mathcal{H})$ can have $\det(\Phi_n|_{q=1}) = \mathrm{rad}(n)$.

2. **Exact first unsupported F0.2 items in `01-cyclotomic.md` (relative to `MASTER_PLAN.md:12` and `rounds/077/P0.md:8`)**:
   - **First unsupported item (`U1`, verdict: `unsupported` in manuscript)**: `MASTER_PLAN.md:12` and `rounds/077/P0.md:8` require *"specialization checked"* for the F0.2 test category. However, `01-cyclotomic.md` **never defines or checks any specialization functor on the category $\mathbf{C1}$** (it only specializes the polynomial identity of C2 at $q = \zeta$ in `01-cyclotomic.md:25,53`, evaluates scalar polynomials/determinants at $q = 1$ in `01-cyclotomic.md:69,105,117`, and mentions base extension $R \to \mathcal{H}$ in `01-cyclotomic.md:19`). Section 5 below supplies the complete classification of specialization functors on $\mathbf{C1}$ and exhibits minimal concrete counterexamples (`CE-4` through `CE-8`) showing exactly where integral $q=1$ specialization, root-of-unity specialization, finite Habiro quotient localization, and Galois descent fail.
   - **Second unsupported item (`U2`, verdict: `unsupported` in manuscript)**: `01-cyclotomic.md` never equips the divided jets $\partial_q^{(k)}$ of C2 (`01-cyclotomic.md:27-55`) with a $\mathbf{C1}$-object structure or Frobenius comparison functor. While $k=1$ satisfies $(T\partial_q^{(1)}) \circ \psi_n = [n]_q \cdot \psi_n \circ (T\partial_q^{(1)})$ for $\psi_n(T) = T^n$, naive $[n]_q^k$-scaling **fails already at $(n, r, k) = (2, 2, 2)$** (`CE-9`).
   - **Third structural boundary (`U3`, verdict: `unsupported` in manuscript, explicitly disclaimed in `00-framework.md:21`, `01-cyclotomic.md:5,21,55,123`, `MASTER_PLAN.md:97`)**: No Archimedean metric, real fiber (contrast Kottwitz's $\mathrm{Kt}_{\mathbb{R}}$ in `library/Rio.pdf`, p. 23 [= `visual/pages/Rio-p23.pdf`, p. 1]), nonabelian Galois realization, or global arithmetic comparison inequality is supplied by F0.2.

3. **Ten minimal concrete counterexamples (`CE-1` to `CE-10`)** pin down the exact sharpness of every axiom and block every over-claim:
   - `CE-1`: Composite Frobenius lift fails at $n = 4$: $\psi_4(1+q) - (1+q)^4 \equiv 2q^2 \not\equiv 0 \pmod 4$.
   - `CE-2`: $\mathbf{C1}$ is $\mathbb{Z}$-linear, **not** $R$-linear: $q \cdot \mathrm{id}_{T(0)}$ fails morphism equivariance at $n = 2$ ($q^2 \neq q$).
   - `CE-3`: $\mathbf{C1}$ is **not abelian** (even after base change to $\mathbb{Q}[q, q^{-1}]$): $2 \cdot \mathrm{id}_{T(0)}: T(0) \to T(0)$ and $(q-1): T(1) \to T(0)$ are non-isomorphism bimorphisms (both mono and epi in $\mathbf{C1}$).
   - `CE-4`: In finite Habiro quotients $A_N = \mathbb{Z}[q]/(P_N)$, $[n]_q$ is a **zero-divisor** for $N \ge n \ge 2$: at $N = 2, n = 2$, $(1-q)^2 \not\equiv 0 \pmod{P_2}$ while $(1-q)^2 [2]_q = P_2 \equiv 0 \pmod{P_2}$.
   - `CE-5`: Localization at $[2]_q$ does **not** commute with the Habiro inverse limit: $G(q) = \sum_{k=1}^\infty P_k(q) / [2]_q^{4^k} \in \varprojlim_N (A_N[1/[2]_q]) \setminus \mathcal{H}[1/[2]_q]$ (proved via exact $2$-adic valuations $v_2([t^m] G(1+t)) = v_2(m!) - 4^m$).
   - `CE-6`: Integral $q = 1$ specialization fails for $\Phi_n$ without inverting $n$: $T(-1)$ gives $\mathrm{ev}_1([2]_q^{-1}) = 1/2 \notin \mathbb{Z}$ and $T(1)$ gives $\mathrm{ev}_1([2]_q) = 2 \notin \mathbb{Z}^\times$.
   - `CE-7`: Root-of-unity specialization $\mathrm{ev}_{\zeta_m}$ ($m \ge 2$) **collapses** for all $m \mid n$: $\mathrm{ev}_{\zeta_m}([n]_q) = 0 \iff m \mid n$, so $R[1/[n]_q] \otimes_{R, \mathrm{ev}_{\zeta_m}} \mathbb{Q}(\zeta_m) = 0$.
   - `CE-8`: Even for $\gcd(n, m) = 1$, specialization at $\zeta_m$ does **not** give a $\mathrm{Gal}(\mathbb{Q}(\zeta_m)/\mathbb{Q})$-descent datum: $M_\chi = (R, \Phi_n = (-1)^{\Omega(n)}) \in \mathbf{C1}$ has $1 \equiv 7 \pmod 3$ ($\sigma_1 = \sigma_7 = \mathrm{id}$) yet $\Phi_{1,\zeta_3} = +1 \neq -1 = \Phi_{7,\zeta_3}$.
   - `CE-9`: Higher divided jets $\partial_q^{(k)}$ ($k \ge 2$) do **not** scale by $[n]_q^k$ under $\psi_n(T) = T^n$: at $(n, r, k) = (2, 2, 2)$, ${4 \brack 2}_q = 1 + q + 2q^2 + q^3 + q^4 \neq (1+q)^2 = [2]_q^2 {2 \brack 2}_{q^2}$.
   - `CE-10`: Reduced support is not a C1 cocycle ($C_p(q) C_p(q^p) = \Phi_p(q)\Phi_{p^2}(q) \neq \Phi_p(q) = C_{p^2}(q)$), and no C1 object of any finite rank has $\det(\Phi_n|_{q=1}) = \mathrm{rad}(n)$ ($\mathrm{rad}(p^2) = p \neq p^2$).
   - *(Bonus sharpness check `CE-0`)*: Finite projectivity is strictly necessary for rigidity: $M = R/(q-1)$ has $M^\vee = \mathrm{Hom}_R(M, R) = 0$, breaking evaluation/coevaluation and reflexivity.

---

## 2. Exact Line-Cited F0.2 Verification Checklist

Every row below cites the exact the source notes source (`file:line` or PDF page) and records a verdict from the exact 10-value vocabulary (`passed`, `counterexample`, `unsupported`).

| ID | F0.2 Axiom / Law | the source notes Source Citation | Verdict | Summary of Proof / Obstruction |
|---|---|---|---|---|
| **A1** | Base ring $R = \mathbb{Z}[q, q^{-1}]$, $[n]_q$, endomorphisms $\psi_n(q)=q^n$ | `brox/main/manuscript/01-cyclotomic.md:9` | `passed` | $R$ is a Noetherian UFD; $[n]_q \in \mathbb{Z}[q]$ is a nonzero-divisor; $\{\psi_n\}_{n \ge 1}$ is a commutative monoid action ($\psi_1=\mathrm{id}$, $\psi_m \circ \psi_n = \psi_{mn}$). |
| **A2** | Prime Frobenius lift $\psi_p \equiv \mathrm{Frob}_p \pmod p$ | `01-cyclotomic.md:17,19,61` | `passed` (for prime $p$); `counterexample` (composite $n$) | Holds for every prime $p$ on $R$ and on $\mathcal{H}$ (using $\mathbb{Z}$-freeness of $A_N$). Implicit quantifier "prime $p$" missing at line 17; fails at $n=4$ (`CE-1`). |
| **A3** | C1 objects & cocycle localization compatibility $[mn]_q = [m]_q \psi_m([n]_q)$ | `01-cyclotomic.md:9-15,17,19` | `passed` | $[mn]_q = [m]_q \psi_m([n]_q)$ makes $R[1/[mn]_q] = R[1/[m]_q, 1/\psi_m([n]_q)]$; base-change coherence $\psi_m^* \psi_n^* \cong \psi_{mn}^*$ satisfies Mac Lane associativity; $\Phi_{mn} = \Phi_{nm}$ forces commutativity. |
| **A4** | C1 morphisms, composition, identities, linearity | `01-cyclotomic.md:15,17` | `passed` ($\mathbb{Z}$-linear); `counterexample` ($R$-linear) | Identities and composites preserve $\Phi_n$-equivariance. Category is $\mathbb{Z}$-linear with $\mathrm{End}(T(0)) = \mathbb{Z}$, **not** $R$-linear (`CE-2`). |
| **A5** | Abelianness vs additive / Karoubian / exact structure of C1 | `01-cyclotomic.md:17` | `passed` (additive, Karoubian, exact); `counterexample` (abelian) | Finite direct sums, zero object, and splitting of idempotents hold. **Not abelian** (even over $\mathbb{Q}[q,q^{-1}]$): $2\cdot\mathrm{id}_{T(0)}$ and $(q-1):T(1)\to T(0)$ are non-isomorphism bimorphisms (`CE-3`). |
| **A6** | Symmetric monoidal / tensor laws (associator, unit $T(0)$, symmetry, $\psi_n$-compatibility) | `01-cyclotomic.md:17,19` | `passed` | $\psi_n^*$ is strong symmetric monoidal on $\mathrm{Mod}_R$ compatibly with $\mathrm{can}_{m,n}$; $\alpha, \lambda, \rho, \sigma$ commute with $\Phi_n$; pentagon/triangle/hexagon hold by faithfulness of forgetful functor to $\mathrm{Mod}_R$. |
| **A7** | Duals, evaluation, coevaluation, internal Hom, rigidity | `01-cyclotomic.md:9,17,19` | `passed` (finite projective); `counterexample` (general f.g.) | Finite projectivity makes $(\psi_n^* M^\vee)[1/[n]_q] \cong ((\psi_n^* M)[1/[n]_q])^\vee$; $\Phi_n^\vee = (\Phi_n^{-1})^t$ satisfies cocycle; $\mathrm{ev}_M, \mathrm{coev}_M$ commute with $\Phi_n$ and obey both snake identities; $\underline{\mathrm{Hom}}(M,N) = M^\vee \otimes N$. Fails for non-projective $R/(q-1)$ (`CE-0`). |
| **A8** | Tate objects $T(j)$, $T(i) \otimes T(j) \simeq T(i+j)$, $T(j)^\vee \simeq T(-j)$, $\mathrm{Hom}(T(i),T(j))$ | `01-cyclotomic.md:17,19`; `frobenius/result.md:7-16` | `passed` | $T(j)$ ($j \in \mathbb{Z}$) are pairwise non-isomorphic objects of C1; $\mathrm{Hom}_{\mathbf{C1}}(T(i), T(j)) = \mathbb{Z}\cdot(q-1)^{i-j}$ for $i \ge j$ and $0$ for $i < j$; $\mathbf{C1}$ is nonempty. |
| **A9** | Habiro ring $\mathcal{H}$, unit $q$, substitution $\widehat{\psi}_n$, base extension $\mathbf{C1}(R) \to \mathbf{C1}(\mathcal{H})$ | `01-cyclotomic.md:19,21`; `visual/pages/habiro-cyclotomic-p9.pdf` (p. 1 / p. 9); `visual/pages/wagner-q-hodge-p1.pdf` (p. 1) | `passed` (base extension); `counterexample` (commuting $\varprojlim_N$ & loc.) | $P_N(0)=1 \implies q \in \mathcal{H}^\times$; $1-q^i \mid 1-q^{ni} \implies \widehat{\psi}_n(I_N) \subseteq I_N$; Habiro Thm 4.2 gives $\mathcal{H} \hookrightarrow \mathbb{Z}[[q-1]]$ (domain, $[n]_q$ nonzero-divisor); base extension is faithful rigid symmetric monoidal. In $A_N$, $[n]_q$ is a zero-divisor (`CE-4`), and $\mathcal{H}[1/[2]_q] \subsetneq \varprojlim_N A_N[1/[2]_q]$ (`CE-5`). |
| **A10** | Specialization functors on $\mathbf{C1}$ ($q=1$, $q=\zeta_m$, mod $p$, $\mathbb{Z}_p[[q-1]]$, $q=0$) | `MASTER_PLAN.md:12`; `rounds/077/P0.md:8`; `01-cyclotomic.md:19,53,117`; `frobenius/result.md:28-30`; `library/Rio.pdf` (pp. 22-23) | `unsupported` (in `01-cyclotomic.md`); `passed` / `counterexample` (exact classification in §5) | Manuscript defines no specialization functor on $\mathbf{C1}$. Exact audit (§5): passes for $\mathrm{ev}_{1,\mathbb{Q}}$, $\mathrm{red}_p$, $\mathbb{Z}_p[[q-1]]$, and $\mathcal{H}$; fails for integral $\mathrm{ev}_{1,\mathbb{Z}}$ (`CE-6`), $\mathrm{ev}_{\zeta_m}$ when $m \mid n$ (`CE-7`), Galois descent at $\zeta_m$ when $\gcd(n,m)=1$ (`CE-8`), and $q=0$ (nonexistent). |
| **A11** | Integral divided jets $\partial_q^{(k)}$, $q$-Newton expansion, ordinary $D_\zeta^m=0$, Proposition C2 | `01-cyclotomic.md:25-55`; `brox/main/references.md:36`; `library/Rio.pdf` (pp. 25-26) | `passed` | ${n \brack k}_q \in \mathbb{Z}_{\ge 0}[q]$; $T^n = \sum_{j=0}^n {n \brack j}_q a^{n-j} B_j(T)$ holds over $\mathbb{Z}[q, a, T]$; exact orbit-jet kernel holds over any commutative ring $S$ for $B_k \mid f$, with orbit grouping $(T^m - a^m)^l B_r(T)$ when $\zeta$ is a primitive $m$-th root in char $0$ (or char $\nmid m$, or $\mathbb{Z}[\zeta_m]$); $q$-Leibniz and composition laws proved. |
| **A12** | Integration of C2 divided jets into C1 / Frobenius scaling of $\partial_q^{(k)}$ | `00-framework.md:17,21`; `01-cyclotomic.md:23-55` | `unsupported` (in manuscript); `counterexample` (naive $[n]_q^k$-scaling) | No C1-object structure on divided jets is defined in `01-cyclotomic.md`. Naive $[n]_q^k$-equivariance under $\psi_n(T) = T^n$ holds at $k=1$ for $T\partial_q^{(1)}$, but fails for $k \ge 2$ (`CE-9`). |
| **A13** | Cyclotomic layer congruence (Lemma C3a), two-layer overlap (Theorem C3b), thickened gluing index (Theorem C3c) | `01-cyclotomic.md:57-101`; `brox/main/computations/check_gluing.py:1-98`; `visual/pages/habiro-cyclotomic-p9.pdf` (p. 1 / p. 9, Lem 4.1) | `passed` | $f_s \equiv p \pmod{f_r}$ ($0 \le r < s$); Mayer–Vietoris exact sequence with cokernel $\mathbb{F}_p[q]/((q-1)^{d_r})$; Bareiss/resultant induction gives exact index $p^{\sum_{i<j} a_i a_j d_{r_i}}$, identical for $\mathcal{H}$. Implicit $0 \le r < s$ in Thm C3b noted. Cross-prime layers glue with index $1$. |
| **A14** | Reduced support is not a Tate cocycle (Section C4) | `01-cyclotomic.md:103-113`; `frobenius/result.md:32-45` | `passed` (and strengthened: `counterexample` to any C1 representation of $\mathrm{rad}$) | $C_{mn} = \mathrm{lcm}(C_m, C_n)$, $C_p(q)C_p(q^p) = \Phi_p(q)\Phi_{p^2}(q) \neq C_{p^2}(q)$ (`CE-10`). Strengthened: no finite-rank C1 object has $\det(\Phi_n|_{q=1}) = \mathrm{rad}(n)$. |
| **A15** | Determinant identity and its direction ($\sum_p r_p \log p \le \log |\det A(1)|$) | `01-cyclotomic.md:115-123` | `passed` | DVR Smith Normal Form over $\mathbb{Q}[q]_{(\Phi_p)}$ plus monicity of $\prod_p \Phi_p^{r_p}$ in $\mathbb{Z}[q]$ gives divisibility in $\mathbb{Z}[q]$ and $\prod_p p^{r_p} \le |\det A(1)|$. Direction warning is exact (strict gap can be arbitrarily large). |
| **A16** | Architectural scope vs `00-framework.md` Items 1–5 and `P0` exit gate | `00-framework.md:11-22,29-49`; `01-cyclotomic.md:3,5,21,55,123`; `MASTER_PLAN.md:12,97`; `rounds/criteria.json:15-24` | `passed` (scope disclaimers accurate); `unsupported` (for global comparison / P0 exit) | F0.2 provides an elementary coefficient test category and polynomial divided jets; no Archimedean metric, real fiber (`library/Rio.pdf`, p. 23), nonabelian Galois realization, or global comparison theorem is constructed. |

---

## 3. Detailed Audit and Proofs for Section C1 (Modification Category & Tensor Laws)

### 3.1. Base Ring, $q$-Integers, and Compatible Frobenius Lifts (`A1`, `A2`)
Let $R = \mathbb{Z}[q, q^{-1}]$ (`01-cyclotomic.md:9`). Since $\mathbb{Z}$ is a UFD and $R$ is the localization of $\mathbb{Z}[q]$ at the multiplicative set $\{1, q, q^2, \dots\}$, $R$ is a Noetherian UFD and integral domain. For each integer $n \ge 1$,
$$[n]_q := \frac{q^n - 1}{q - 1} = \sum_{k=0}^{n-1} q^k \in \mathbb{Z}[q] \subset R$$
is monic of degree $n-1$ with constant term $1$, hence nonzero and a nonzero-divisor in $R$, with $[1]_q = 1 \in R^\times$.

For each $n \ge 1$, the ring endomorphism $\psi_n: R \to R$ is uniquely defined by $\psi_n(q) = q^n$ and $\psi_n(q^{-1}) = q^{-n}$ (well-defined because $q^n \cdot q^{-n} = 1$ in $R$). Clearly $\psi_1 = \mathrm{id}_R$, and for all $m, n \ge 1$,
$$(\psi_m \circ \psi_n)(q) = \psi_m(q^n) = (q^m)^n = q^{mn} = \psi_{mn}(q),$$
and similarly on $q^{-1}$. Thus $\{\psi_n\}_{n \ge 1}$ is a commutative monoid action of $(\mathbb{Z}_{\ge 1}, \times)$ by injective ring endomorphisms of $R$.

**Prime Frobenius lift (`01-cyclotomic.md:17,19`).** Let $p$ be a prime and $f(q) = \sum_{k \in \mathbb{Z}} c_k q^k \in R$ (finite sum, $c_k \in \mathbb{Z}$). Reducing modulo $pR$ in $R/pR \cong \mathbb{F}_p[q, q^{-1}]$ gives
$$f(q)^p = \Big(\sum_k c_k q^k\Big)^p \equiv \sum_k c_k^p q^{pk} \equiv \sum_k c_k q^{pk} = \psi_p(f(q)) \pmod{pR}$$
by the Frobenius endomorphism of $\mathbb{F}_p[q, q^{-1}]$ and Fermat's little theorem ($c_k^p \equiv c_k \pmod p$).

- **Minor quantifier omission in `01-cyclotomic.md:17`**: Line 17 states *"The endomorphism $\psi_p$ lifts Frobenius modulo $p$"* without explicitly writing *"for prime $p$"* (prime $p$ is first stated explicitly at `01-cyclotomic.md:61`).
- **Counterexample `CE-1` (composite $n$)**: For $n = 4$ and $f(q) = 1 + q \in R$,
  $$(1 + q)^4 = 1 + 4q + 6q^2 + 4q^3 + q^4 \equiv 1 + 2q^2 + q^4 \pmod{4R},$$
  whereas $\psi_4(1+q) = 1 + q^4$, so $\psi_4(1+q) - (1+q)^4 \equiv 2q^2 \not\equiv 0 \pmod{4R}$.

### 3.2. Cocycle Localization Compatibility and Coherence (`A3`)
For every $m, n \ge 1$, in $\mathbb{Z}[q] \subset R$ we have the exact identity (`01-cyclotomic.md:19`, `frobenius/result.md:14`):
$$[m]_q \cdot \psi_m([n]_q) = \frac{q^m - 1}{q - 1} \cdot \frac{(q^m)^n - 1}{q^m - 1} = \frac{q^{mn} - 1}{q - 1} = [mn]_q.$$
Consequently, the multiplicative set generated by $[mn]_q$ has the same saturation as that generated by $[m]_q$ and $\psi_m([n]_q)$, giving a canonical equality of subrings of $\mathrm{Frac}(R) = \mathbb{Q}(q)$:
$$R[1/[mn]_q] = R[1/[m]_q, 1/\psi_m([n]_q)].$$

For an $R$-module $M$, the pullback (base change) is $\psi_n^* M := R \otimes_{\psi_n, R} M$, where $r' \otimes (r x) = (r' \psi_n(r)) \otimes x$ and $R$ acts on the left factor. For any $s \in R$, base change along $\psi_m$ commutes canonically with localization:
$$\psi_m^*(M[1/s]) = R \otimes_{\psi_m, R} (R[1/s] \otimes_R M) \xrightarrow{\sim} R[1/\psi_m(s)] \otimes_{\psi_m, R} M \cong (\psi_m^* M)[1/\psi_m(s)].$$
Applying this to $s = [n]_q$ and $\Phi_n: (\psi_n^* M)[1/[n]_q] \xrightarrow{\sim} M[1/[n]_q]$ yields
$$\psi_m^*(\Phi_n): (\psi_m^* \psi_n^* M)[1/\psi_m([n]_q)] \xrightarrow{\sim} (\psi_m^* M)[1/\psi_m([n]_q)].$$
Next, because $\psi_m \circ \psi_n = \psi_{mn}$ strictly as ring homomorphisms, we have the canonical base-change associativity isomorphism
$$\mathrm{can}_{m,n}^M: \psi_m^*(\psi_n^* M) = R \otimes_{\psi_m, R} (R \otimes_{\psi_n, R} M) \xrightarrow{\sim} R \otimes_{\psi_{mn}, R} M = \psi_{mn}^* M, \qquad r_1 \otimes (r_2 \otimes x) \longmapsto r_1 \psi_m(r_2) \otimes x,$$
which satisfies Mac Lane's triple coherence $\mathrm{can}_{l, mn}^M \circ \psi_l^*(\mathrm{can}_{m,n}^M) = \mathrm{can}_{lm, n}^M \circ \mathrm{can}_{l, m}^{\psi_n^* M}$ (both send $r_1 \otimes (r_2 \otimes (r_3 \otimes x))$ to $r_1 \psi_l(r_2) \psi_{lm}(r_3) \otimes x$) and unit coherence with $\mathrm{can}_1^M: \psi_1^* M \xrightarrow{\sim} M$ ($r \otimes x \mapsto rx$).

After further localizing $\psi_m^*(\Phi_n)$ at $[m]_q$ and $\Phi_m$ at $\psi_m([n]_q)$, both maps are defined over $R[1/[mn]_q]$, so the composite
$$\Phi_m \circ \psi_m^*(\Phi_n) : (\psi_{mn}^* M)[1/[mn]_q] \xrightarrow{\;(\mathrm{can}_{m,n}^M)^{-1}\;} (\psi_m^* \psi_n^* M)[1/[mn]_q] \xrightarrow{\;\psi_m^*(\Phi_n)\;} (\psi_m^* M)[1/[mn]_q] \xrightarrow{\;\Phi_m\;} M[1/[mn]_q]$$
is well-typed and shares exact domain and codomain with $\Phi_{mn}$ (`01-cyclotomic.md:12,15`). Since $mn = nm$ in $\mathbb{Z}_{\ge 1}$, imposing $\Phi_{mn} = \Phi_m \circ \psi_m^*(\Phi_n)$ for all $m, n \ge 1$ automatically enforces the commutativity relation $\Phi_m \circ \psi_m^*(\Phi_n) = \Phi_n \circ \psi_n^*(\Phi_m)$ on $R[1/[mn]_q]$ as well as all higher associativity relations.

### 3.3. Morphisms, Linearity, Additive/Karoubian Structure, and Non-Abelianness (`A4`, `A5`)
A morphism $f: (M, \Phi^M) \to (N, \Phi^N)$ in $\mathbf{C1}(R)$ is an $R$-linear map $f: M \to N$ such that for all $n \ge 1$,
$$\Phi_n^N \circ (\psi_n^* f)[1/[n]_q] = f[1/[n]_q] \circ \Phi_n^M : (\psi_n^* M)[1/[n]_q] \longrightarrow N[1/[n]_q]$$
(`01-cyclotomic.md:15`). Clearly $\mathrm{id}_M$ satisfies this, and if $f: M \to N$ and $g: N \to P$ are morphisms in $\mathbf{C1}(R)$, functoriality of $\psi_n^*$ and localization gives
$$\Phi_n^P \circ \psi_n^*(g \circ f) = \Phi_n^P \circ \psi_n^*(g) \circ \psi_n^*(f) = g \circ \Phi_n^N \circ \psi_n^*(f) = (g \circ f) \circ \Phi_n^M$$
over $R[1/[n]_q]$. Associativity and unit laws of composition are inherited from $\mathrm{Mod}_R$, and the forgetful functor $U: \mathbf{C1}(R) \to \mathrm{Mod}_R$ is faithful.

**Linearity (`CE-2`).** For $f, g \in \mathrm{Hom}_{\mathbf{C1}}(M, N)$ and $a \in \mathbb{Z}$, since $\psi_n(a) = a$, $\psi_n^*(af + g) = a\psi_n^*(f) + \psi_n^*(g)$, so $\mathrm{Hom}_{\mathbf{C1}}(M, N)$ is an abelian group ($\mathbb{Z}$-module) and composition is $\mathbb{Z}$-bilinear. However, **$\mathbf{C1}(R)$ is NOT $R$-linear**:
- **Counterexample `CE-2`**: Take $M = N = T(0) = (R, \Phi_n = \mathrm{id})$ and $f = q \cdot \mathrm{id}_R \in \mathrm{End}_R(R)$. For $n = 2$, $(\psi_2^* f)(1 \otimes 1) = 1 \otimes q = q^2 (1 \otimes 1)$, so
  $$\Phi_2 \circ (\psi_2^* f) = q^2 \neq q = f \circ \Phi_2 \quad \text{in } R[1/[2]_q].$$
  In fact, $\mathrm{End}_{\mathbf{C1}}(T(0)) = \{c \in R : c(q^n) = c(q)\ \forall n \ge 1\} = \mathbb{Z}$ (comparing maximum and minimum $q$-degrees of $c(q^2) = c(q)$ forces $c$ to be constant in $\mathbb{Z}$).

**Additive, Karoubian, and Exact Structure; Non-Abelianness (`CE-3`).**
- The zero module $(0, 0)$ is a zero object. For $(M, \Phi^M)$ and $(N, \Phi^N)$, the direct sum $(M \oplus N, \Phi^M \oplus \Phi^N)$ is a finite projective $R$-module with biproduct inclusions and projections commuting with $\Phi_n$, so $\mathbf{C1}(R)$ is a $\mathbb{Z}$-linear additive category (`01-cyclotomic.md:17`).
- **Karoubian (idempotent-complete)**: If $e \in \mathrm{End}_{\mathbf{C1}}(M)$ satisfies $e^2 = e$, then $M = \mathrm{im}(e) \oplus \ker(e)$ in $\mathrm{Mod}_R$, so $N = \mathrm{im}(e)$ is a direct summand of a finite projective $R$-module, hence finite projective; since $e$ commutes with $\Phi_n$, $\Phi_n$ restricts to an isomorphism $(\psi_n^* N)[1/[n]_q] \xrightarrow{\sim} N[1/[n]_q]$ satisfying the cocycle.
- **Exact structure**: Short sequences $0 \to M' \to M \to M'' \to 0$ in $\mathbf{C1}(R)$ that are exact in $\mathrm{Mod}_R$ (equivalently, split in $\mathrm{Mod}_R$ because $M''$ is projective) give $\mathbf{C1}(R)$ a Quillen exact structure.
- **Counterexample `CE-3` ($\mathbf{C1}(R)$ is NOT an abelian category, even after base change to $\mathbb{Q}[q, q^{-1}]$)**:
  Every object $(M, \Phi^M)$ of $\mathbf{C1}(R)$ is a finite projective $R$-module, hence torsion-free over the integral domain $R$ (and over $\mathbb{Z}$).
  1. *Arithmetic counterexample*: $f_1 = 2 \cdot \mathrm{id}_{T(0)}: T(0) \to T(0)$ is a morphism in $\mathbf{C1}(R)$. If $g: N \to T(0)$ has $f_1 \circ g = 0$, then $2g = 0 \implies g = 0$ (mono); if $h: T(0) \to N$ has $h \circ f_1 = 0$, then $2h = 0 \implies h = 0$ because $N$ is $\mathbb{Z}$-torsion-free (epi). Thus $f_1$ is a bimorphism, yet not an isomorphism ($1/2 \notin R$).
  2. *Geometric counterexample (survives over $\mathbb{Q}[q, q^{-1}]$)*: $f_2 = (q - 1): T(1) \to T(0)$ is a morphism in $\mathbf{C1}(R)$ because
     $$\Phi_n^{T(0)} \circ \psi_n^*(q - 1) = 1 \cdot (q^n - 1) = (q - 1)[n]_q = (q - 1) \cdot \Phi_n^{T(1)}.$$
     For any morphism $g: N \to T(1)$ with $(q-1)g = 0$, torsion-freeness of $R$ forces $g = 0$ (mono); for any $h: T(0) \to N$ with $h \circ (q-1) = 0$, $(q-1) h(1) = 0$ in the $R$-torsion-free module $N$ forces $h(1) = 0$, hence $h = 0$ (epi). Thus $f_2$ is both a monomorphism and an epimorphism in $\mathbf{C1}(R)$ (and in $\mathbf{C1}(\mathbb{Q}[q, q^{-1}])$), yet is not an isomorphism since $q-1$ is not a unit in $R$ or $\mathbb{Q}[q, q^{-1}]$ (its $\mathrm{Mod}_R$-cokernel $R/(q-1) \cong \mathbb{Z}$ is not projective over $R$). In $\mathbf{C1}(R)$, $\mathrm{coker}(f_2) = 0$, so $\ker(\mathrm{coker}(f_2)) = T(0) \not\cong T(1) = \mathrm{coker}(\ker(f_2))$.
  - *Conclusion on terminology*: Proposition C1 (`01-cyclotomic.md:17`) holds when *"rigid tensor category"* denotes a **$\mathbb{Z}$-linear rigid symmetric monoidal additive category** (Deligne–Milne additive tensor sense); it would **fail** under the stronger EGNO convention requiring a $k$-linear *abelian* category over a field.

### 3.4. Symmetric Monoidal / Tensor Laws and Frobenius Compatibility (`A6`)
For $(M, \Phi^M), (N, \Phi^N) \in \mathbf{C1}(R)$:
- **Underlying module**: $M \otimes_R N$ is finite projective over $R$ (if $M \oplus M' \cong R^a$ and $N \oplus N' \cong R^b$, then $(M \otimes_R N)$ is a direct summand of $R^{ab}$).
- **Frobenius compatibility with tensor product**: For each $n \ge 1$, the canonical $R$-module isomorphism
  $$\mu_n^{M, N}: \psi_n^*(M \otimes_R N) \xrightarrow{\sim} \psi_n^* M \otimes_R \psi_n^* N, \qquad r \otimes (x \otimes y) \longmapsto (r \otimes x) \otimes (1 \otimes y)$$
  (with inverse $(r \otimes x) \otimes (s \otimes y) \mapsto rs \otimes (x \otimes y)$) makes $\psi_n^*$ a strong symmetric monoidal functor on $\mathrm{Mod}_R$. It is strictly compatible with the base-change composition isomorphism $\mathrm{can}_{m,n}$: on $r_1 \otimes (r_2 \otimes (x \otimes y)) \in \psi_m^*(\psi_n^*(M \otimes_R N))$, both
  $$\mu_{mn}^{M,N} \circ \mathrm{can}_{m,n}^{M \otimes N} \qquad \text{and} \qquad (\mathrm{can}_{m,n}^M \otimes \mathrm{can}_{m,n}^N) \circ \mu_m^{\psi_n^* M, \psi_n^* N} \circ \psi_m^*(\mu_n^{M,N})$$
  send $r_1 \otimes (r_2 \otimes (x \otimes y))$ to $(r_1 \psi_m(r_2) \otimes x) \otimes (1 \otimes y)$.
- **Tensor modification isomorphism**: Define
  $$\Phi_n^{M \otimes N} := (\Phi_n^M \otimes \Phi_n^N) \circ \mu_n^{M,N}[1/[n]_q] : (\psi_n^*(M \otimes_R N))[1/[n]_q] \xrightarrow{\sim} (M \otimes_R N)[1/[n]_q].$$
  Then $\Phi_1^{M \otimes N} = \mathrm{id}_{M \otimes N}$, and over $R[1/[mn]_q]$, using compatibility of $\mu$ with $\mathrm{can}_{m,n}$ and functoriality of $\otimes$:
  $$\Phi_m^{M \otimes N} \circ \psi_m^*(\Phi_n^{M \otimes N}) = (\Phi_m^M \otimes \Phi_m^N) \circ (\psi_m^* \Phi_n^M \otimes \psi_m^* \Phi_n^N) = (\Phi_m^M \circ \psi_m^* \Phi_n^M) \otimes (\Phi_m^N \circ \psi_m^* \Phi_n^N) = \Phi_{mn}^M \otimes \Phi_{mn}^N = \Phi_{mn}^{M \otimes N}.$$
- **Functoriality on morphisms**: For $f: M \to M'$ and $g: N \to N'$ in $\mathbf{C1}(R)$, $\psi_n^*(f \otimes g)$ corresponds under $\mu_n$ to $\psi_n^*(f) \otimes \psi_n^*(g)$, so $f \otimes g$ commutes with $\Phi_n$, and $(f' \circ f) \otimes (g' \circ g) = (f' \otimes g') \circ (f \otimes g)$.
- **Unit, associator, and symmetry**:
  - Unit object $\mathbf{1} := T(0) = (R, \Phi_n = \mathrm{id})$.
  - Left unitor $\lambda_M: R \otimes_R M \xrightarrow{\sim} M$ ($r \otimes x \mapsto rx$), right unitor $\rho_M: M \otimes_R R \xrightarrow{\sim} M$ ($x \otimes r \mapsto rx$), associator $\alpha_{L,M,N}: (L \otimes_R M) \otimes_R N \xrightarrow{\sim} L \otimes_R (M \otimes_R N)$ ($(x \otimes y) \otimes z \mapsto x \otimes (y \otimes z)$), and symmetry $\sigma_{M,N}: M \otimes_R N \xrightarrow{\sim} N \otimes_R M$ ($x \otimes y \mapsto y \otimes x$).
  - Naturality and $\Phi_n$-equivariance hold immediately on elementary tensors (e.g., $\sigma_{M,N} \circ (\Phi_n^M \otimes \Phi_n^N)(u \otimes v) = \Phi_n^N(v) \otimes \Phi_n^M(u) = (\Phi_n^N \otimes \Phi_n^M) \circ \sigma_{\psi_n^* M, \psi_n^* N}(u \otimes v)$).
  - Mac Lane's pentagon, triangle, hexagon, and symmetry ($\sigma_{N,M} \circ \sigma_{M,N} = \mathrm{id}_{M \otimes N}$) identities hold in $\mathbf{C1}(R)$ because they hold in $\mathrm{Mod}_R$ and $U: \mathbf{C1}(R) \to \mathrm{Mod}_R$ is faithful.
  - Bilinearity of $\otimes$ over $\oplus$ holds identically as in $\mathrm{Mod}_R$.

### 3.5. Duals, Rigidity, and Internal Hom (`A7`)
Let $(M, \Phi^M) \in \mathbf{C1}(R)$. Set $M^\vee := \mathrm{Hom}_R(M, R)$.
1. **Finite projectivity & base-change commutativity**: Since $M$ is finite projective over $R$, $M^\vee$ is finite projective over $R$, and for every ring homomorphism $\theta: R \to S$ the canonical map
   $$\beta_\theta^M: S \otimes_{\theta, R} \mathrm{Hom}_R(M, R) \xrightarrow{\sim} \mathrm{Hom}_S(S \otimes_{\theta, R} M, S), \qquad (s \otimes \lambda)(s' \otimes x) = s s' \theta(\lambda(x))$$
   is an isomorphism (checked directly for $M = R^k$ and preserved by direct summands). Applying this to $\theta = \mathrm{loc}: R \to R[1/[n]_q]$ and $\theta = \mathrm{loc} \circ \psi_n: R \to R[1/[n]_q]$ identifies
   $$M^\vee[1/[n]_q] \cong \mathrm{Hom}_{R[1/[n]_q]}(M[1/[n]_q], R[1/[n]_q]), \qquad (\psi_n^* M^\vee)[1/[n]_q] \cong \mathrm{Hom}_{R[1/[n]_q]}((\psi_n^* M)[1/[n]_q], R[1/[n]_q]).$$
2. **Contragredient modification**: Since $\Phi_n^M: (\psi_n^* M)[1/[n]_q] \xrightarrow{\sim} M[1/[n]_q]$ is an isomorphism, its transpose $(\Phi_n^M)^t$ goes in the reverse direction $M^\vee[1/[n]_q] \xrightarrow{\sim} (\psi_n^* M^\vee)[1/[n]_q]$. Define the contragredient (inverse transpose):
   $$\Phi_n^{M^\vee} := \big((\Phi_n^M)^{-1}\big)^t : (\psi_n^* M^\vee)[1/[n]_q] \xrightarrow{\sim} M^\vee[1/[n]_q], \qquad \langle \Phi_n^{M^\vee}(\alpha), x \rangle := \langle \alpha, (\Phi_n^M)^{-1}(x) \rangle.$$
   Equivalently, $\langle \Phi_n^{M^\vee}(\alpha), \Phi_n^M(y) \rangle = \langle \alpha, y \rangle$ for all $\alpha \in (\psi_n^* M^\vee)[1/[n]_q]$ and $y \in (\psi_n^* M)[1/[n]_q]$.
3. **Dual cocycle check**: $\Phi_1^{M^\vee} = (\mathrm{id}^{-1})^t = \mathrm{id}_{M^\vee}$. Over $R[1/[mn]_q]$, taking inverses then transposes (both contravariant, so their composition is covariant in order!) of $\Phi_{mn}^M = \Phi_m^M \circ \psi_m^*(\Phi_n^M)$ gives
   $$\Phi_{mn}^{M^\vee} = \big(\psi_m^*(\Phi_n^M)^{-1} \circ (\Phi_m^M)^{-1}\big)^t = \big((\Phi_m^M)^{-1}\big)^t \circ \big(\psi_m^*((\Phi_n^M)^{-1})\big)^t = \Phi_m^{M^\vee} \circ \psi_m^*\big(\Phi_n^{M^\vee}\big),$$
   where $(\psi_m^*(h))^t = \psi_m^*(h^t)$ holds under $\beta_{\psi_m}$ because for $\alpha = r \otimes \gamma$ and $y = s \otimes x$, both sides pair to $rs \psi_m(\langle \gamma, h(x) \rangle)$.
4. **Evaluation and coevaluation**:
   - $\mathrm{ev}_M: M^\vee \otimes_R M \to R$, $\lambda \otimes x \mapsto \lambda(x)$. Over $R[1/[n]_q]$, on $\alpha \otimes y \in (\psi_n^* M^\vee \otimes \psi_n^* M)[1/[n]_q]$,
     $$\mathrm{ev}_M \circ (\Phi_n^{M^\vee} \otimes \Phi_n^M)(\alpha \otimes y) = \langle \Phi_n^{M^\vee}(\alpha), \Phi_n^M(y) \rangle = \langle \alpha, y \rangle = (\Phi_n^{T(0)} \circ \psi_n^*(\mathrm{ev}_M))(\alpha \otimes y).$$
     Thus $\mathrm{ev}_M$ is a morphism in $\mathbf{C1}(R)$.
   - $\mathrm{coev}_M: R \to M \otimes_R M^\vee$. Choose a finite projective dual basis $(e_i, e_i^*)_{i=1}^k$ ($x = \sum_i e_i^*(x) e_i$ for all $x \in M$); then $\mathrm{coev}_M(1) = \sum_i e_i \otimes e_i^*$ is independent of choice and corresponds to $\mathrm{id}_M$ under $M \otimes_R M^\vee \xrightarrow{\sim} \mathrm{End}_R(M)$. Over $R[1/[n]_q]$, applying $(\Phi_n^M \otimes \Phi_n^{M^\vee})(\sum_i (1 \otimes e_i) \otimes (1 \otimes e_i^*))$ as an endomorphism of $M[1/[n]_q]$ sends any $x \in M[1/[n]_q]$ to
     $$\sum_i \langle \Phi_n^{M^\vee}(1 \otimes e_i^*), x \rangle \, \Phi_n^M(1 \otimes e_i) = \Phi_n^M\Big(\sum_i \langle 1 \otimes e_i^*, (\Phi_n^M)^{-1}(x) \rangle \, (1 \otimes e_i)\Big) = \Phi_n^M\big((\Phi_n^M)^{-1}(x)\big) = x.$$
     Hence $(\Phi_n^M \otimes \Phi_n^{M^\vee}) \circ \psi_n^*(\mathrm{coev}_M) = \mathrm{coev}_M \circ \Phi_n^{T(0)}$, so $\mathrm{coev}_M$ is a morphism in $\mathbf{C1}(R)$.
   - Both snake (zig-zag) identities $(\mathrm{id}_M \otimes \mathrm{ev}_M) \circ (\mathrm{coev}_M \otimes \mathrm{id}_M) = \mathrm{id}_M$ and $(\mathrm{ev}_M \otimes \mathrm{id}_{M^\vee}) \circ (\mathrm{id}_{M^\vee} \otimes \mathrm{coev}_M) = \mathrm{id}_{M^\vee}$ hold in $\mathrm{Mod}_R$, hence in $\mathbf{C1}(R)$ by faithfulness.
5. **Internal Hom**: Define $\underline{\mathrm{Hom}}(M, N) := M^\vee \otimes_R N \cong \mathrm{Hom}_R(M, N)$ (with $\Phi_n^{\underline{\mathrm{Hom}}(M,N)}(h) = \Phi_n^N \circ h \circ (\Phi_n^M)^{-1}$). Because $\mathrm{ev}_M, \mathrm{coev}_M, \alpha, \lambda, \rho, \sigma$ are all morphisms in $\mathbf{C1}(R)$, the adjunction $\mathrm{Hom}_{\mathbf{C1}}(L \otimes M, N) \cong \mathrm{Hom}_{\mathbf{C1}}(L, M^\vee \otimes N)$ holds canonically.
6. **Sharpness Counterexample `CE-0` (finite projectivity is necessary for rigidity)**: If one replaces "finite projective" (`01-cyclotomic.md:9`) by "finitely generated", then $M = R/(q-1)$ equipped with $\Phi_n = \mathrm{id}$ (well-defined since $\psi_n(q-1) = (q-1)[n]_q$ and $[n]_q \mapsto n$ on $R/(q-1)$) has $M^\vee = \mathrm{Hom}_R(R/(q-1), R) = 0$ (as $R$ is an integral domain), so $M \not\cong M^{\vee\vee} = 0$ and no coevaluation can satisfy the snake identity for $M \neq 0$.

### 3.6. Tate Objects and Exact Hom-Spaces (`A8`)
For every $j \in \mathbb{Z}$, let $T(j) = (R \cdot e_j, \Phi_n^{T(j)})$ where, under the canonical identification $\psi_n^*(R \cdot e_j) \cong R \cdot (1 \otimes e_j)$,
$$\Phi_n^{T(j)}(1 \otimes e_j) := [n]_q^j \cdot e_j \in (R \cdot e_j)[1/[n]_q]$$
(`01-cyclotomic.md:17`; cf. `frobenius/result.md:7-14` where $L_k = R \cdot (q-1)^k \frac{dq}{q}$ carries divided pullback $[m]_q^k$).
- **Cocycle**: $\Phi_1^{T(j)} = [1]_q^j = 1$, and
  $$\Phi_m^{T(j)} \circ \psi_m^*(\Phi_n^{T(j)})(1 \otimes (1 \otimes e_j)) = \Phi_m^{T(j)}(\psi_m([n]_q^j) (1 \otimes e_j)) = \psi_m([n]_q)^j [m]_q^j e_j = [mn]_q^j e_j = \Phi_{mn}^{T(j)}(1 \otimes e_j).$$
- **Tensor and dual laws**: The map $e_i \otimes e_j \mapsto e_{i+j}$ gives $T(i) \otimes T(j) \xrightarrow{\sim} T(i+j)$ in $\mathbf{C1}(R)$, $T(0) = \mathbf{1}$, and the dual basis $e_j^*$ gives $T(j)^\vee \xrightarrow{\sim} T(-j)$ since $\Phi_n^{T(j)^\vee}(1 \otimes e_j^*) = [n]_q^{-j} e_j^*$.
- **Exact Hom computation (proving pairwise non-isomorphism)**: An $R$-linear map $f: T(i) \to T(j)$ is multiplication by $c(q) \in R$, and $\Phi_n$-equivariance is
  $$[n]_q^j c(q^n) = c(q) [n]_q^i \iff c(q^n) = [n]_q^{i-j} c(q) \quad \text{in } \mathbb{Q}(q)\ \text{for all } n \ge 1.$$
  Put $k = i - j$ and $h(q) := c(q)/(q-1)^k \in \mathbb{Q}(q)$. Since $(q^n - 1)^k = (q-1)^k [n]_q^k$, the equation becomes $h(q^n) = h(q)$ for all $n \ge 1$. Expanding $h(q)$ as a formal Laurent series in $t = q - 1$ inside $\mathbb{Q}((t))$ (using $\psi_2(t) = 2t + t^2$), if $h(1+t) = a_d t^d + O(t^{d+1})$ with $a_d \neq 0$, then $h(1 + 2t + t^2) = a_d 2^d t^d + O(t^{d+1})$, forcing $2^d = 1 \implies d = 0$; applying the same argument to $h(1+t) - a_0$ forces $h(1+t) = a_0 \in \mathbb{Q}$. Thus $c(q) = a_0 (q-1)^k$. Since $q-1$ is a non-unit irreducible in the UFD $R = \mathbb{Z}[q, q^{-1}]$:
  $$\mathrm{Hom}_{\mathbf{C1}(R)}(T(i), T(j)) = \begin{cases} \mathbb{Z} \cdot (q-1)^{i-j} & \text{if } i \ge j, \\ 0 & \text{if } i < j. \end{cases}$$
  In particular, $T(i) \cong T(j) \iff i = j$, and $\mathbf{C1}(R)$ contains infinitely many non-isomorphic objects (hence is nonempty).

**Non-diagonal, non-split test object (verified in `Model.py` Suite 1)**: To verify tensor/rigidity laws beyond diagonal Tate objects, define $E = (R^2, \Phi_n^E)$ with
$$\Phi_n^E = \begin{pmatrix} [n]_q & [n]_q(v_2(n) + q^n - q) \\ 0 & [n]_q \end{pmatrix} \in \mathrm{GL}_2(R[1/[n]_q]).$$
This is $g^{-1}(T(1) \otimes U)g$ for $g = \begin{pmatrix} 1 & q \\ 0 & 1 \end{pmatrix} \in \mathrm{GL}_2(R)$ and the unipotent cocycle $U = \begin{pmatrix} 1 & v_2(n) \\ 0 & 1 \end{pmatrix}$. Any $R$-splitting of $U$ requires $b \in R$ with $b(q^n) - b(q) = v_2(n)$, impossible at $n=2, q=1$ ($0 \neq 1$). `Model.py` checks cocycle, dual $E^\vee$, tensor $E \otimes F$, associator, symmetry, $\mathrm{ev}_E$, $\mathrm{coev}_E$, both snake identities, and internal Hom conjugation $\Phi_n^F \psi_n(H) (\Phi_n^E)^{-1}$ exactly over $R[1/[n]_q]$.

---

## 4. Detailed Audit of Habiro Completion and Base Extension (`A9`)

Let $P_N(q) := \prod_{i=1}^N (1 - q^i) \in \mathbb{Z}[q]$, $I_N := (P_N(q))$, $A_N := \mathbb{Z}[q]/I_N$, and $\mathcal{H} := \varprojlim_N A_N$ (`01-cyclotomic.md:19,21`). Note that Wagner (`visual/pages/wagner-q-hodge-p1.pdf`, p. 1, Abstract) writes $\mathcal{H} := \varprojlim_{m \in \mathbb{N}} \mathbb{Z}[q]^\wedge_{(q^m - 1)}$, which is canonically isomorphic to $\varprojlim_N A_N$ because for every $m, k \ge 1$, $(1 - q^m)^k$ divides $\prod_{j=1}^k (1 - q^{jm}) \mid P_{km}(q)$, so the ideal systems are cofinal.

1. **$q$ is a unit in $\mathcal{H}$ (`01-cyclotomic.md:21`)**: Since $P_N(0) = \prod_{i=1}^N (1 - 0) = 1$, we can write $P_N(q) = 1 + q Q_N(q)$ with $Q_N \in \mathbb{Z}[q]$. Then $q \cdot (-Q_N(q)) = 1 - P_N(q) \equiv 1 \pmod{I_N}$ for every $N \ge 1$, so $q$ is a unit in every $A_N$ and hence in $\mathcal{H}$. Thus $\mathbb{Z}[q] \to \mathcal{H}$ extends uniquely to a ring map $\iota: R = \mathbb{Z}[q, q^{-1}] \to \mathcal{H}$, which is injective because $\bigcap_{N \ge 1} I_N = (0)$ ($\deg P_N = N(N+1)/2 \to \infty$).
2. **Substitution maps $\widehat{\psi}_n: \mathcal{H} \to \mathcal{H}$ (`01-cyclotomic.md:19`)**: For every $n, i \ge 1$, $1 - q^{ni} = (1 - q^i) [n]_{q^i}$, so $1 - q^i \mid 1 - q^{ni}$ in $\mathbb{Z}[q]$. Taking the product over $1 \le i \le N$ gives $P_N(q) \mid \psi_n(P_N(q))$, i.e., $\psi_n(I_N) \subseteq I_N$. Passing to the inverse limit defines commuting continuous ring endomorphisms $\widehat{\psi}_n: \mathcal{H} \to \mathcal{H}$ extending $\psi_n$ with $\widehat{\psi}_1 = \mathrm{id}_{\mathcal{H}}$ and $\widehat{\psi}_m \circ \widehat{\psi}_n = \widehat{\psi}_{mn}$.
3. **Prime Frobenius lift on $\mathcal{H}$**: Because $(-1)^N P_N(q)$ is monic in $\mathbb{Z}[q]$, each $A_N$ is a finite free $\mathbb{Z}$-module (no $p$-torsion). For any $x = (x_N)_N \in \mathcal{H}$ and prime $p$, $\psi_{p,N}(x_N) - x_N^p \in p A_N$ has a **unique** quotient $y_N \in A_N$ with $p y_N = \psi_{p,N}(x_N) - x_N^p$. By $p$-torsion-freeness of $A_N$, the reduction of $y_{N+1}$ to $A_N$ equals $y_N$, so $y = (y_N)_N \in \mathcal{H}$ and $\widehat{\psi}_p(x) - x^p = p y \in p\mathcal{H}$.
4. **Domain property & non-zero-divisor status of $[n]_q$ in $\mathcal{H}$ (gap closed via Habiro Theorem 4.2)**: `01-cyclotomic.md:19-21` asserts that base extension to $\mathcal{H}$ is available without checking whether $[n]_q$ becomes a zero-divisor in $\mathcal{H}$. By Habiro's Theorem 4.2 (`visual/pages/habiro-cyclotomic-p9.pdf`, p. 1 [= Publ. RIMS 40, p. 9]), for any nonempty $S' \subset \mathbb{N}$ the map $\rho^{\mathbb{Z}}_{\mathbb{N}, S'}: \mathbb{Z}[q]^{\mathbb{N}} \to \mathbb{Z}[q]^{S'}$ is **injective**. Setting $S' = \{1\}$ yields an injective ring homomorphism
   $$\rho^{\mathbb{Z}}_{\mathbb{N}, \{1\}}: \mathcal{H} \hookrightarrow \mathbb{Z}[[q-1]].$$
   Since $\mathbb{Z}[[q-1]]$ is an integral domain and $[n]_q = n + \binom{n}{2}(q-1) + \cdots \neq 0$, $\mathcal{H}$ is an **integral domain**, every $[n]_q$ ($n \ge 1$) is a nonzero-divisor in $\mathcal{H}$, and $\mathcal{H} \hookrightarrow \mathcal{H}[1/[n]_q]$ is injective.
5. **Base extension functor $\mathcal{H} \otimes_R (-): \mathbf{C1}(R) \to \mathbf{C1}(\mathcal{H})$**: Because $\widehat{\psi}_n \circ \iota = \iota \circ \psi_n$, we have canonical isomorphisms $\widehat{\psi}_n^*(\mathcal{H} \otimes_R M) \cong \mathcal{H} \otimes_R (\psi_n^* M)$. Tensoring $\Phi_n$ with $\mathcal{H}[1/[n]_q]$ over $R[1/[n]_q]$ produces a well-defined $\mathbb{Z}$-linear rigid symmetric monoidal functor $\mathbf{C1}(R) \to \mathbf{C1}(\mathcal{H})$, which is faithful (since $R \hookrightarrow \mathcal{H}$ is injective and objects are flat over $R$) and full on the Tate subcategory $\{T(j)\}$ (by the same $t = q-1$ series argument inside $\mathbb{Z}[[t]]$ as in §3.6). As `01-cyclotomic.md:19` explicitly warns, this is not a classification or descent theorem for all Habiro objects.

6. **Counterexample `CE-4` (zero-divisors in finite Habiro quotients $A_N$)**: At finite level $N \ge n \ge 2$, $[n]_q$ **is** a zero-divisor in $A_N = \mathbb{Z}[q]/(P_N)$. Minimal witness ($N = 2, n = 2$):
   $$P_2(q) = (1-q)(1-q^2) = (1-q)^2 (1+q) = (1-q)^2 [2]_q.$$
   Since $\deg((1-q)^2) = 2 < 3 = \deg(P_2)$, $(1-q)^2 \neq 0$ in $A_2$, yet $(1-q)^2 \cdot [2]_q = 0$ in $A_2$. Thus $A_2 \to A_2[1/[2]_q]$ is not injective (it annihilates the $\Phi_2$-fiber at $q = -1$).

7. **Counterexample `CE-5` (localization does not commute with $\varprojlim_N$)**: Consider the formal Habiro-localized series
   $$G(q) := \sum_{k=1}^\infty \frac{P_k(q)}{[2]_q^{4^k}} \in \varprojlim_N \big(A_N[1/[2]_q]\big).$$
   - *Well-defined in $\varprojlim_N (A_N[1/[2]_q])$*: For every $N \ge 1$ and $k \ge N$, $P_N(q) \mid P_k(q)$, so $P_k(q) = 0$ in $A_N[1/[2]_q]$; hence the image of $G(q)$ in $A_N[1/[2]_q]$ is the finite sum $\sum_{k=1}^{N-1} P_k(q)/[2]_q^{4^k}$, manifestly compatible under transition maps $A_{N+1}[1/[2]_q] \to A_N[1/[2]_q]$.
   - *Not in $\mathcal{H}[1/[2]_q]$*: Expand in $t = q - 1$ inside $\mathbb{Q}[[t]]$ (using $[2]_q = 2 + t$). Since $1 - (1+t)^i = -it + O(t^2)$, we have $P_k(1+t) = (-1)^k k! \, t^k + O(t^{k+1}) \in \mathbb{Z}[t]$. For any $m \ge 2$:
     - Terms $k > m$ have $t$-order $\ge k > m$, contributing $0$ to $[t^m] G(1+t)$.
     - The $k = m$ term contributes $(-1)^m m! / 2^{4^m}$, which has $2$-adic valuation $v_2(m!) - 4^m \le m - 1 - 4^m$.
     - Every $1 \le k < m$ term is $P_k(1+t) \sum_{j \ge 0} \binom{-4^k}{j} 2^{-4^k - j} t^j$, whose $t^m$-coefficient has $2$-adic valuation $\ge -4^k - m \ge -4^{m-1} - m$.
     Since $4^m - m + 1 > 4^{m-1} + m$ for all $m \ge 2$ (check $m=2$: $15 > 6$), the $k=m$ term strictly dominates, giving exact valuation
     $$v_2\big([t^m] G(1+t)\big) = v_2(m!) - 4^m \qquad \text{for all } m \ge 2.$$
     If $G \in \mathcal{H}[1/[2]_q]$, there would exist $M \ge 0$ with $(2+t)^M G(1+t) \in \mathcal{H} \hookrightarrow \mathbb{Z}[[t]]$. For $m > M$,
     $$[t^m]\big((2+t)^M G(1+t)\big) = \sum_{r=0}^M \binom{M}{r} 2^{M-r} [t^{m-r}] G(1+t).$$
     The $r=0$ term has valuation $M + v_2(m!) - 4^m$, whereas every $1 \le r \le M$ term has valuation $\ge -4^{m-1}$. Once $3 \cdot 4^{m-1} > M + m$, the $r=0$ term strictly dominates with valuation $\le M + m - 1 - 4^m < 0$, contradicting integrality in $\mathbb{Z}[[t]]$. Thus $\mathcal{H}[1/[2]_q] \subsetneq \varprojlim_N (A_N[1/[2]_q])$. (Verified for $m = 2, \dots, 6$ in `Model.py` Suite 2.)

---

## 5. Complete Classification of Specialization Functors on $\mathbf{C1}$ (`A10`, `U1`)

`brox/main/manuscript/01-cyclotomic.md` **does not define or prove any specialization functor on the category $\mathbf{C1}$** (unlike e.g. the explicit five-case specialization list for Anderson–Goss $t$-motives in `library/Rio.pdf`, pp. 22–23 [= `visual/pages/Rio-p23.pdf`, p. 1] or the Frobenius-compatible $t=1$ specialization in `visual/pages/habiro-number-field-p14.pdf`, p. 1 [= arXiv:2412.04241v2, p. 14]). This is the **first unsupported F0.2 criterion** relative to `MASTER_PLAN.md:12` and `rounds/077/P0.md:8`. Below we audit every natural specialization of $R = \mathbb{Z}[q, q^{-1}]$ and classify precisely which functors exist and where obstructions arise.

### 5.1. Rational $q = 1$ Specialization (`passed`, non-faithful)
Consider $\mathrm{ev}_{1,\mathbb{Q}}: R \to \mathbb{Q}$, $q \mapsto 1$.
- $\mathrm{ev}_{1,\mathbb{Q}} \circ \psi_n = \mathrm{ev}_{1,\mathbb{Q}}$ for all $n \ge 1$, so $\mathrm{ev}_{1,\mathbb{Q}}^*(\psi_n^* M) = M_1 := M \otimes_{R, \mathrm{ev}_{1,\mathbb{Q}}} \mathbb{Q}$.
- $\mathrm{ev}_{1,\mathbb{Q}}([n]_q) = n \in \mathbb{Q}^\times$, so $\mathrm{ev}_{1,\mathbb{Q}}$ factors through $R[1/[n]_q]$ for every $n \ge 1$.
- Hence $\Phi_n$ specializes to $\varphi_n \in \mathrm{GL}(M_1)$ with $\varphi_1 = \mathrm{id}$ and $\varphi_{mn} = \varphi_m \circ \varphi_n$, defining a unique homomorphism $\mathbb{Q}_{>0}^\times \to \mathrm{GL}(M_1)$ (sending $a/b \mapsto \varphi_a \varphi_b^{-1}$).
- Thus $\mathrm{sp}_{1,\mathbb{Q}}: \mathbf{C1}(R) \to \mathrm{Rep}_{\mathbb{Q}}(\mathbb{Q}_{>0}^\times)$ is a well-defined $\mathbb{Z}$-linear **rigid symmetric monoidal functor**, sending $T(j) \mapsto (\mathbb{Q}, n \mapsto n^j)$.
- *Non-faithfulness*: $\mathrm{sp}_{1,\mathbb{Q}}$ kills the nonzero morphism $(q-1): T(1) \to T(0)$.

### 5.2. Integral $q = 1$ Specialization (`counterexample`: `CE-6`)
Consider $\mathrm{ev}_{1,\mathbb{Z}}: R \to \mathbb{Z}$, $q \mapsto 1$ (cf. `frobenius/result.md:28-30`).
- **Counterexample `CE-6`**: Since $\mathrm{ev}_{1,\mathbb{Z}}([n]_q) = n \notin \mathbb{Z}^\times$ for $n \ge 2$, $\mathrm{ev}_{1,\mathbb{Z}}$ does not factor through $R[1/[n]_q]$ without inverting $n$:
  - On $T(-1)$, $\Phi_2 = [2]_q^{-1}$ specializes to $1/2 \notin \mathbb{Z}$ (pole at $2$; no integral endomorphism of $\mathbb{Z}$).
  - On $T(1)$, $\Phi_2 = [2]_q$ specializes to $2: \mathbb{Z} \to \mathbb{Z}$ (not an automorphism of $\mathbb{Z}$).
- *What survives*: $\mathrm{ev}_{1,\mathbb{Z}}$ lands in the rigid symmetric monoidal category of finite free $\mathbb{Z}$-modules $L$ equipped with commuting automorphisms $\varphi_n \in \mathrm{Aut}_{\mathbb{Z}[1/n]}(L[1/n])$ ($\varphi_1 = \mathrm{id}$, $\varphi_{mn} = \varphi_m \circ \varphi_n$ on $L[1/(mn)]$). As `frobenius/result.md:30` notes, inverting all $[n]_q$ in $R$ collapses the $q=1$ section ring to $\mathbb{Q}$, erasing all finite primes.

### 5.3. Root-of-Unity Specialization $q = \zeta_m$ ($m \ge 2$) (`counterexample`: `CE-7`, `CE-8`)
Let $\zeta_m$ be a primitive $m$-th root of unity ($m \ge 2$), with $\mathrm{ev}_{\zeta_m}: R \to \mathbb{Z}[\zeta_m] \subset \mathbb{Q}(\zeta_m)$.
1. **Collapse at $m \mid n$ (`CE-7`)**: Since $\zeta_m \neq 1$,
   $$\mathrm{ev}_{\zeta_m}([n]_q) = \frac{\zeta_m^n - 1}{\zeta_m - 1} = 0 \iff \zeta_m^n = 1 \iff m \mid n \iff \Phi_m(q) \mid [n]_q \text{ in } \mathbb{Z}[q].$$
   Whenever $m \mid n$, $R[1/[n]_q] \otimes_{R, \mathrm{ev}_{\zeta_m}} \mathbb{Q}(\zeta_m) = 0$; on $T(-1)$, $\Phi_m = [m]_q^{-1}$ has a pole at $q = \zeta_m$, and on $T(1)$, $\Phi_m = [m]_q$ vanishes at $q = \zeta_m$. Hence **no specialization functor on $\mathbf{C1}$ can preserve $\Phi_n$ for $m \mid n$ at $q = \zeta_m$**.
2. **Exact integral unit criterion for $m \nmid n$**: When $m \nmid n$, put $d = \gcd(m, n)$ and $m' = m/d \ge 2$. Then $\zeta_m^n$ is a primitive $m'$-th root of unity, so over $\mathbb{Q}(\zeta_m)$, $\Phi_n$ specializes to a comparison between fibers at *distinct* roots of unity:
   $$\Phi_{n, \zeta_m}: M_{\zeta_m^n} \otimes_{\mathbb{Q}(\zeta_m^n)} \mathbb{Q}(\zeta_m) \xrightarrow{\sim} M_{\zeta_m}.$$
   Integrally, $\mathrm{ev}_{\zeta_m}([n]_q) = \frac{1 - \zeta_m^n}{1 - \zeta_m} \in \mathbb{Z}[\zeta_m]$ is a **unit in $\mathbb{Z}[\zeta_m]^\times$ if and only if**:
   $$\gcd(m, n) = 1 \qquad \text{OR} \qquad m' = m/\gcd(m, n) \text{ has at least two distinct prime factors.}$$
   *Proof*: Recall that $1 - \zeta_k \in \mathbb{Z}[\zeta_k]^\times$ iff $k$ is not a prime power, while for $k = p^r$ ($r \ge 1$), $(1 - \zeta_{p^r})^{\varphi(p^r)} = (p)$.
   - If $m'$ has $\ge 2$ distinct prime factors, so does $m$; hence both $1 - \zeta_m^n$ and $1 - \zeta_m$ are units in $\mathbb{Z}[\zeta_m]$, so their ratio is a unit (e.g., $m = 12, n = 2 \implies m' = 6$, and $|N(1 + \zeta_{12})| = |\mathrm{Res}(\Phi_{12}, [2]_q)| = 1$ even though $\gcd(12, 2) = 2 > 1$).
   - If $m = p^k$ is a prime power, then $m' = p^r$ ($1 \le r \le k$), and at the unique prime $\mathfrak{p} \mid p$ of $\mathbb{Z}[\zeta_{p^k}]$, $v_{\mathfrak{p}}(\frac{1 - \zeta_m^n}{1 - \zeta_m}) = \frac{\varphi(p^k)}{\varphi(p^r)} - 1 = p^{k-r} - 1$, which vanishes iff $r = k$, i.e., $\gcd(m, n) = 1$.
   - If $m$ is not a prime power but $m' = p^r$ is a prime power, then $1 - \zeta_m \in \mathbb{Z}[\zeta_m]^\times$ while $1 - \zeta_m^n$ is a non-unit dividing $p$ (e.g., $m = 6, n = 2 \implies m' = 3$, $|N(1 + \zeta_6)| = |\mathrm{Res}(\Phi_6, [2]_q)| = 3$). ∎
   (Verified exhaustively for all $2 \le m \le 15, 1 \le n \le 15$ via exact Bareiss resultants in `Model.py` Suite 3.)
3. **Failure of $\mathrm{Gal}(\mathbb{Q}(\zeta_m)/\mathbb{Q})$-descent even for $\gcd(n, m) = 1$ (`CE-8`)**:
   For $\gcd(n, m) = 1$, $\mathrm{ev}_{\zeta_m} \circ \psi_n = \sigma_n \circ \mathrm{ev}_{\zeta_m}$ where $\sigma_n \in \mathrm{Gal}(\mathbb{Q}(\zeta_m)/\mathbb{Q})$ sends $\zeta_m \mapsto \zeta_m^n$, and $\mathrm{ev}_{\zeta_m}([n]_q) \in \mathbb{Z}[\zeta_m]^\times$. Hence $\Phi_n$ specializes integrally to $\Phi_{n, \zeta_m}: \sigma_n^*(M_{\zeta_m}) \xrightarrow{\sim} M_{\zeta_m}$, giving a rigid symmetric monoidal functor to finite projective $\mathbb{Z}[\zeta_m]$-modules with a semilinear action of the multiplicative monoid $\{n \ge 1 : \gcd(n, m) = 1\}$.
   However, this does **not** in general factor through $\mathrm{Gal}(\mathbb{Q}(\zeta_m)/\mathbb{Q}) \cong (\mathbb{Z}/m\mathbb{Z})^\times$:
   - **Counterexample `CE-8`**: Define $M_\chi := (R, \Phi_n = (-1)^{\Omega(n)} \cdot \mathrm{id}) \in \mathbf{C1}(R)$, where $\Omega(n)$ is the number of prime factors of $n$ counted with multiplicity. Since $(-1)^{\Omega(1)} = 1$ and $(-1)^{\Omega(mn)} = (-1)^{\Omega(m)} (-1)^{\Omega(n)} \in R^\times$, $M_\chi$ is an object of $\mathbf{C1}(R)$. Specializing at $m = 3$ ($\zeta_3$): both $n_1 = 1$ and $n_2 = 7$ satisfy $n_i \equiv 1 \pmod 3$, so $\sigma_1 = \sigma_7 = \mathrm{id} \in \mathrm{Gal}(\mathbb{Q}(\zeta_3)/\mathbb{Q})$, yet
     $$\Phi_{1, \zeta_3} = (-1)^{\Omega(1)} = +1 \neq -1 = (-1)^{\Omega(7)} = \Phi_{7, \zeta_3}.$$
   Thus specialization at $\zeta_m$ does **not** produce a $\mathrm{Gal}(\mathbb{Q}(\zeta_m)/\mathbb{Q})$-descent datum on general $\mathbf{C1}$-objects (confirming `00-framework.md:18,21` that nonabelian/finite Galois descent requires extra structure beyond $\mathbf{C1}$).

### 5.4. Reduction Modulo $p$ (`passed`)
Let $p$ be a prime and $\mathrm{red}_p: R \to \bar{R}_p := \mathbb{F}_p[q, q^{-1}]$.
- $\mathrm{red}_p \circ \psi_n = \bar{\psi}_n \circ \mathrm{red}_p$, where $\bar{\psi}_p(f) = f^p$ is the absolute Frobenius of $\bar{R}_p$.
- Writing $n = p^v n_0$ ($p \nmid n_0$), in $\bar{R}_p$ we have $[n]_q = (q-1)^{p^v - 1} [n_0]_q^{p^v} \neq 0$, a nonzero-divisor in the PID $\bar{R}_p$. In particular $[p]_q \equiv (q-1)^{p-1} \pmod p$, so $\bar{R}_p[1/[p]_q] = \mathbb{F}_p[q, q^{-1}, (q-1)^{-1}]$.
- Therefore $\mathrm{red}_p: \mathbf{C1}(R) \to \mathbf{C1}(\mathbb{F}_p[q, q^{-1}])$ is a well-defined $\mathbb{Z}$-linear rigid symmetric monoidal functor; forgetting $n \neq p^k$ produces a local shtuka / Frobenius-modification bundle $(\bar{M}, \bar{\Phi}_p: (\mathrm{Frob}^* \bar{M})[1/(q-1)] \xrightarrow{\sim} \bar{M}[1/(q-1)])$ with modification supported strictly at $q = 1$ (sending $T(j) \mapsto (q-1)^{(p-1)j}$).

### 5.5. $q$-de Rham Prism Specialization $R \to \mathbb{Z}_p[[q-1]]$ (`passed`)
Since $\psi_n(q - 1) = q^n - 1 = (q-1)[n]_q \in (q-1)\mathbb{Z}[[q-1]]$, $\psi_n$ extends continuously to $\mathbb{Z}[[q-1]]$ and $\mathbb{Z}_p[[q-1]]$. In the $q$-de Rham prism $(\mathbb{Z}_p[[q-1]], ([p]_q))$ (cf. `visual/pages/bhatt-scholze-prisms-p9.pdf`, p. 1 [= Ann. Math. 196, p. 9, §16] and `library/Rio.pdf`, pp. 25–26), every $[n]_q$ is a nonzero-divisor (and a unit whenever $p \nmid n$, while $[p]_q$ is the distinguished prism generator). Base change along $R \hookrightarrow \mathcal{H} \hookrightarrow \mathbb{Z}[[q-1]] \hookrightarrow \mathbb{Z}_p[[q-1]]$ gives a faithful rigid symmetric monoidal functor from $\mathbf{C1}(R)$ (and $\mathbf{C1}(\mathcal{H})$) to $\mathbf{C1}(\mathbb{Z}_p[[q-1]])$, and forgetting $n \neq p^k$ yields a Laurent $F$-crystal over the $q$-de Rham prism.

### 5.6. Origin $q = 0$ (Does Not Exist)
Because $q \in R^\times$ ($q \cdot q^{-1} = 1$), no ring homomorphism $R \to S$ into any nonzero ring $S$ can send $q \mapsto 0$.

---

## 6. Detailed Audit of Section C2 (Integral Divided Jets and Orbit-Jet Kernel, `A11`, `A12`)

### 6.1. Integrality and Exact $q$-Newton Expansion (`01-cyclotomic.md:27-53`)
Define Gaussian binomial coefficients by ${n \brack 0}_q = 1$, ${n \brack k}_q = 0$ for $k < 0$ or $k > n$, and the Pascal $q$-recurrence
$${n + 1 \brack j}_q = {n \brack j - 1}_q + q^j {n \brack j}_q \qquad (0 \le j \le n + 1).$$
Equivalently ${n \brack k}_q = \frac{[n]_q!}{[k]_q![n-k]_q!}$ in $\mathbb{Q}(q)$ because $[j]_q + q^j [n+1-j]_q = [n+1]_q$. Induction on $n$ proves ${n \brack k}_q \in \mathbb{Z}_{\ge 0}[q]$, so $\partial_q^{(k)}(T^n) := {n \brack k}_q T^{n-k}$ (`01-cyclotomic.md:30`) is a well-defined $\mathbb{Z}[q]$-linear operator on $\mathbb{Z}[q][T]$ and specializes along $q \mapsto \zeta$ to any commutative ring $S$ with $\zeta \in S$.

**Exact $q$-Newton expansion over $\mathbb{Z}[q, a, T]$ (`01-cyclotomic.md:47-53`).** Set $B_0(T) = 1$ and $B_j(T) = \prod_{i=0}^{j-1}(T - q^i a)$. Then $T B_j(T) = B_{j+1}(T) + q^j a B_j(T)$. Induct on $n$ for $T^n = \sum_{j=0}^n {n \brack j}_q a^{n-j} B_j(T)$:
- Base $n = 0$: $1 = {0 \brack 0}_q a^0 B_0(T)$.
- Step $n \to n + 1$:
  $$T^{n+1} = \sum_{j=0}^n {n \brack j}_q a^{n-j}\big(B_{j+1}(T) + q^j a B_j(T)\big) = \sum_{j=0}^{n+1} \Big({n \brack j-1}_q + q^j {n \brack j}_q\Big) a^{n+1-j} B_j(T) = \sum_{j=0}^{n+1} {n+1 \brack j}_q a^{n+1-j} B_j(T).$$
By $\mathbb{Z}[q, a]$-linearity, for every $f(T) = \sum_{n=0}^d c_n T^n \in S[T]$ over **any** commutative ring $S$ and any $\zeta, a \in S$, specializing $q \mapsto \zeta$ (no denominators occur) gives
$$f(T) = \sum_{j=0}^d (\partial_\zeta^{(j)} f)(a) \cdot B_j(T), \qquad B_j(T) = \prod_{i=0}^{j-1}(T - \zeta^i a).$$
Since each $B_j(T)$ is **monic** of degree $j$ in $S[T]$, $\{B_0, \dots, B_d\}$ is a free $S$-basis of $S[T]_{\le d}$, and $B_k \mid B_j$ for $j \ge k$. Moreover, if $f = B_k g$ with $g \in S[T]_{\le d-k}$, expanding $g$ in the monic basis $\{\prod_{i=0}^{r-1}(T - \zeta^{k+i} a)\}_{r=0}^{d-k}$ writes $f = \sum_{r=0}^{d-k} b_r B_{k+r}(T)$, so uniqueness of expansion forces $(\partial_\zeta^{(i)} f)(a) = 0$ for all $0 \le i < k$. Conversely, $(\partial_\zeta^{(i)} f)(a) = 0$ for $0 \le i < k$ manifestly gives $B_k(T) \mid f(T)$ in $S[T]$. Note that this holds even at $a = 0$ (where $B_k(T) = T^k$ and $(\partial_\zeta^{(i)} f)(0) = [T^i] f$) and at $m = 1$ ($\zeta = 1$, classical Hasse–Schmidt divided derivatives).

**Orbit grouping (`01-cyclotomic.md:41-45`).** When $K$ is a characteristic-zero field (or more generally any field with $\mathrm{char}(K) \nmid m$, or the integral ring $\mathbb{Z}[\zeta_m]$) containing a primitive $m$-th root $\zeta$, the elements $1, \zeta, \dots, \zeta^{m-1}$ are the $m$ distinct roots of $X^m - 1$, so $\prod_{j=0}^{m-1}(T - \zeta^j a) = T^m - a^m$. Writing $k = lm + r$ ($0 \le r < m$) and using $\zeta^{qm+j} = \zeta^j$ gives
$$B_k(T) = (T^m - a^m)^l \prod_{j=0}^{r-1}(T - \zeta^j a).$$
Thus Proposition C2 (`01-cyclotomic.md:35-53`) holds completely.

### 6.2. Ordinary $q$-Derivative Vanishing, $q$-Leibniz, Composition, and C1–C2 Gap (`A11`, `A12`, `CE-9`)
1. **Vanishing of $D_\zeta^p$ vs retention by $\partial_\zeta^{(p)}$ (`01-cyclotomic.md:33`)**: For $(D_q f)(T) = \frac{f(qT) - f(T)}{(q-1)T}$ (cf. `library/Rio.pdf`, p. 25), $D_q(T^n) = [n]_q T^{n-1}$. At a primitive $p$-th root $\zeta$, $(\zeta T)^p = T^p$, so $D_\zeta(g(T^p)h) = g(T^p) D_\zeta h$. Moreover, $D_q^k(T^n) = [k]_q! \, {n \brack k}_q T^{n-k} = [k]_q! \, \partial_q^{(k)}(T^n)$. At a primitive $m$-th root $\zeta$, $[m]_\zeta = 0 \implies [m]_\zeta! = 0 \implies D_\zeta^m \equiv 0$ identically on all polynomials, whereas $\partial_\zeta^{(m)}(T^m) = {m \brack m}_\zeta = 1 \neq 0$.
2. **$q$-Leibniz rule and composition**: By the $q$-Vandermonde identity $\sum_{i+j=k} q^{j(a-i)} {a \brack i}_q {b \brack j}_q = {a+b \brack k}_q$,
   $$\partial_q^{(k)}(fg)(T) = \sum_{i+j=k} (\partial_q^{(i)} f)(q^j T) \cdot (\partial_q^{(j)} g)(T), \qquad \partial_q^{(i)} \circ \partial_q^{(j)} = {i+j \brack i}_q \partial_q^{(i+j)}.$$
   At a primitive $m$-th root $\zeta$, for $0 < i < m$, ${m \brack i}_\zeta = 0$, so $\partial_\zeta^{(i)} \circ \partial_\zeta^{(m-i)} = 0$ while $\partial_\zeta^{(m)} \neq 0$.
3. **Coordinate non-invariance** (cf. `library/Rio.pdf`, pp. 25–26): $\partial_q^{(k)}$ is dilation-equivariant ($T \mapsto \lambda T$ scales $\partial_q^{(k)}$ by $\lambda^k$) but **not** translation-invariant: $\partial_q^{(1)}((T+c)^2) = (1+q)T + 2c \neq (1+q)(T+c)$ for $q \neq 1, c \neq 0$.
4. **Unsupported C1–C2 bridge (`U2`) and Counterexample `CE-9`**: `01-cyclotomic.md` never equips divided jets with a $\mathbf{C1}$-object structure. Under the Frobenius lift $\psi_n(q) = q^n, \psi_n(T) = T^n$ on $R[T]$, at order $k = 1$ the logarithmic operator $T\partial_q^{(1)}$ satisfies
   $$(T\partial_q^{(1)})(\psi_n(T^r)) = [nr]_q T^{nr} = [n]_q [r]_{q^n} T^{nr} = [n]_q \cdot \psi_n((T\partial_q^{(1)})(T^r)),$$
   matching the $T(1)$ cocycle factor $[n]_q$. However, for $k \ge 2$, naive $[n]_q^k$-equivariance **fails**:
   - **Counterexample `CE-9`**: Take $n = 2, r = 2, k = 2$. Then
     $$(T^2 \partial_q^{(2)})(\psi_2(T^2)) = {4 \brack 2}_q T^4 = (1 + q + 2q^2 + q^3 + q^4) T^4,$$
     whereas
     $$[2]_q^2 \cdot \psi_2\big((T^2 \partial_q^{(2)})(T^2)\big) = [2]_q^2 {2 \brack 2}_{q^2} T^4 = (1 + 2q + q^2) T^4 \neq (1 + q + 2q^2 + q^3 + q^4) T^4$$
     (even at $q = 1$, $\binom{4}{2} = 6 \neq 4 = 2^2 \binom{2}{2}$). Thus higher divided jets cannot be modeled by diagonal Tate twists $T(k)$ alone; any C1 realization requires a non-split filtered jet prolongation.

---

## 7. Detailed Audit of Sections C3, C4, and the Determinant Identity (`A13`, `A14`, `A15`)

### 7.1. Integral Gluing of Cyclotomic Layers (`01-cyclotomic.md:57-101`, `A13`)
Let $p$ be prime, $A = \mathbb{Z}[q]$, $f_0(q) = q - 1$ ($d_0 = 1$), and $f_r(q) = \Phi_{p^r}(q) = \sum_{j=0}^{p-1} q^{j p^{r-1}}$ ($d_r = (p-1)p^{r-1}$) for $r \ge 1$.

- **Lemma C3a (`01-cyclotomic.md:63-69`)**: For $0 \le r < s$: if $r = 0$, $f_s(1) = p \implies f_s \equiv p \pmod{q-1}$. If $1 \le r < s$, then $p^r \mid p^{s-1}$, so $f_r(q) \mid (q^{p^r} - 1) \mid (q^{p^{s-1}} - 1)$, giving $q^{p^{s-1}} \equiv 1 \pmod{f_r}$ and $f_s(q) = \sum_{j=0}^{p-1} (q^{p^{s-1}})^j \equiv p \pmod{f_r}$. **Proved.**
- **Theorem C3b (`01-cyclotomic.md:71-81`)**: Note the implicit hypothesis $0 \le r < s$ inherited from Lemma C3a. Since $f_r, f_s$ are distinct monic irreducibles in $\mathbb{Q}[q]$, Gauss's lemma implies they are distinct primes in the UFD $A = \mathbb{Z}[q]$, so $(f_r) \cap (f_s) = (f_r f_s)$. By Lemma C3a, $(f_r, f_s) = (f_r, p)$. The Mayer–Vietoris exact sequence for two ideals $I, J \subset A$,
  $$0 \longrightarrow A/(I \cap J) \xrightarrow{a \mapsto (a \bmod I,\, a \bmod J)} A/I \oplus A/J \xrightarrow{(x, y) \mapsto (x - y) \bmod (I+J)} A/(I+J) \longrightarrow 0,$$
  is exact as $A$-modules (hence additive groups). Modulo $p$, $f_0 \equiv q - 1$ and $f_r(q) = \frac{q^{p^r}-1}{q^{p^{r-1}}-1} \equiv \frac{(q-1)^{p^r}}{(q-1)^{p^{r-1}}} = (q-1)^{d_r} \pmod p$ (matching Habiro Lemma 4.1(1), `visual/pages/habiro-cyclotomic-p9.pdf`, p. 1 / p. 9), so $A/(f_r, p) \cong \mathbb{F}_p$ ($r = 0$) and $\mathbb{F}_p[q]/((q-1)^{d_r})$ ($r \ge 1$). **Proved.**
- **Habiro specialization obstruction (`01-cyclotomic.md:81`)**: Because $f_{r_i}$ are pairwise coprime monic irreducibles in $\mathbb{Z}[q]$ and $f_r \mid (1 - q^{k p^r})$ for every $k \ge 1$, the product $\prod_{i=1}^t f_{r_i}^{a_i}$ divides $P_N(q) = \prod_{k=1}^N (1 - q^k)$ for every $N \ge \max_i (a_i p^{r_i})$. Since $\mathbb{Z}[q] \subset \mathcal{H}$ already surjects onto $A/(P_N)$, the image of $\mathcal{H} \to \bigoplus_i A/(f_{r_i}^{a_i})$ equals the image of $A = \mathbb{Z}[q]$, carrying the exact same index. **Proved.**
- **Theorem C3c (`01-cyclotomic.md:83-98`)**: For any monic $F, G \in A$ coprime over $\mathbb{Q}$, monicity gives $(F) \cap (G) = (FG)$ in $A$, so $[A/(F) \oplus A/(G) : A/(FG)] = |A/(F, G)| = |\mathrm{coker}(\mu_G: A/(F) \to A/(F))|$. In the power basis $1, q, \dots, q^{\deg F - 1}$ of the free $\mathbb{Z}$-module $A/(F)$, multiplication by $q$ is the companion matrix $C_F$, so $\mu_G = G(C_F)$. Triangularizing $C_F$ over $\mathbb{C}$ shows $\det(\mu_G) = \prod_{F(\alpha)=0} G(\alpha) = \mathrm{Res}(F, G) \neq 0$, hence $|A/(F, G)| = |\mathrm{Res}(F, G)|$ by Smith Normal Form. By Lemma C3a, every root $\alpha$ of $f_r$ ($r < s$) satisfies $f_s(\alpha) = p$, giving $\mathrm{Res}(f_r, f_s) = p^{d_r}$. By multiplicativity of resultants in each factor, $\mathrm{Res}(f_r^a, f_s^b) = p^{ab d_r}$. Inducting on $t$ via the composition of equal-rank injections $A/(FG) \hookrightarrow A/(F) \oplus A/(G) \hookrightarrow (\bigoplus_{i=1}^{t-1} A/(f_{r_i}^{a_i})) \oplus A/(G)$ multiplies the indices, yielding $p^{\sum_{1 \le i < j \le t} a_i a_j d_{r_i}}$. **Proved.** (Cross-checked independently on 20 cases in `Model.py` Suite 5; cf. `brox/main/computations/check_gluing.py:1-98`. Also note: by Habiro Lemma 4.1(2), `visual/pages/habiro-cyclotomic-p9.pdf`, p. 1 / p. 9, $(\Phi_m, \Phi_n) = (1)$ whenever $n/m$ is not a prime power, so distinct-prime layers glue with index $1$.)

### 7.2. Reduced Support Is Not a Tate Cocycle (`01-cyclotomic.md:103-113`, `A14`, `CE-10`)
Let $C_n(q) = \prod_{p \mid n} \Phi_p(q)$ ($C_1 = 1$). Then $C_n(1) = \prod_{p \mid n} p = \mathrm{rad}(n)$ and $C_{mn} = \mathrm{lcm}(C_m, C_n)$ because distinct $\Phi_p$ are distinct monic irreducibles.
- **Counterexample `CE-10` (failure of C1 cocycle)**: At $m = n = p$, $C_p(q) \psi_p(C_p(q)) = \Phi_p(q) \Phi_p(q^p) = \Phi_p(q)\Phi_{p^2}(q) = [p^2]_q \neq \Phi_p(q) = C_{p^2}(q)$.
- **Strengthened obstruction**: Suppose $(M, \{\Phi_n\})$ is **any** finite-rank object of $\mathbf{C1}(R)$ (or $\mathbf{C1}(\mathcal{H})$). Passing to the rational $q = 1$ fiber (§5.1) gives $\varphi_n = \mathrm{ev}_{1,\mathbb{Q}}^*(\Phi_n) \in \mathrm{GL}_r(\mathbb{Q})$ satisfying $\varphi_{mn} = \varphi_m \varphi_n$, so $n \mapsto \det(\varphi_n)$ is **completely multiplicative** ($\det(\varphi_{mn}) = \det(\varphi_m)\det(\varphi_n)$). Since $\mathrm{rad}(p^2) = p \neq p^2 = \mathrm{rad}(p)^2$, **no** finite-rank object of $\mathbf{C1}(R)$ or $\mathbf{C1}(\mathcal{H})$ can have $\det(\Phi_n|_{q=1}) = \mathrm{rad}(n)$ for all $n \ge 1$.

### 7.3. Determinant Identity and Its Direction (`01-cyclotomic.md:115-123`, `A15`)
Let $A(q) \in M_N(\mathbb{Z}[q])$ with $\det A(1) \neq 0$, and suppose that for each prime $p$ the specialized matrix $A(\zeta_p) \in M_N(\mathbb{Q}(\zeta_p))$ has rank defect $\ge r_p$ (i.e. $\mathrm{rank}_{\mathbb{Q}(\zeta_p)} A(\zeta_p) \le N - r_p$; only finitely many $p$ have $r_p > 0$ since $\det A(q) \neq 0$).
- Over the DVR $\mathcal{O}_p := \mathbb{Q}[q]_{(\Phi_p)}$ with uniformizer $\Phi_p$ and residue field $\mathbb{Q}(\zeta_p)$, Smith Normal Form gives $U A(q) V = \mathrm{diag}(\Phi_p^{e_1}, \dots, \Phi_p^{e_N})$ ($U, V \in \mathrm{GL}_N(\mathcal{O}_p)$, $0 \le e_1 \le \cdots \le e_N < \infty$).
- Reducing mod $\Phi_p$, $\mathrm{rank}_{\mathbb{Q}(\zeta_p)} A(\zeta_p) = \#\{i : e_i = 0\} \le N - r_p$, so at least $r_p$ exponents satisfy $e_i \ge 1$, giving $v_{\Phi_p}(\det A(q)) = \sum_i e_i \ge r_p$.
- Since $\Phi_p$ are distinct monic irreducibles in $\mathbb{Q}[q]$, $P(q) := \prod_p \Phi_p(q)^{r_p}$ divides $\det A(q)$ in $\mathbb{Q}[q]$. Because $P(q) \in \mathbb{Z}[q]$ is **monic**, polynomial division stays in $\mathbb{Z}[q]$, so $\det A(q) = P(q) Q(q)$ with $Q(q) \in \mathbb{Z}[q]$.
- Evaluating at $q = 1$: $\det A(1) = (\prod_p p^{r_p}) Q(1) \neq 0 \implies |Q(1)| \ge 1 \implies \prod_p p^{r_p} \le |\det A(1)|$, hence $\sum_p r_p \log p \le \log |\det A(1)|$.
- **Direction confirmation**: Multiplying any row of $A(q)$ by an arbitrary integer $M \ge 1$ multiplies $|\det A(1)|$ by $M$ without changing any $r_p$ (since $M \in \mathbb{Q}(\zeta_p)^\times$); hence the inequality bounds support **above** by determinant size, never determinant size above by support (`01-cyclotomic.md:123`).

---

## 8. Architectural Scope Check Against `00-framework.md` and `P0` Exit (`A16`, `U3`)

- `00-framework.md:11-22` lists five desired architectural components and states that Items 1–2 admit elementary test models in Chapters 1–2 while Item 3 (noncircular divided-jet positivity on geometrically prescribed metrics) is the P0 critical problem and Items 4–5 (nonabelian Galois realization and trace formalism) require further constructions.
- Checking `01-cyclotomic.md` against `00-framework.md:13-22`:
  - **Item 1** (cyclotomic coefficient geometry + compatible Frobenius pullbacks): satisfied as an elementary test model by $(R, \{\psi_n\})$ and $(\mathcal{H}, \{\widehat{\psi}_n\})$, with no Archimedean metric (`01-cyclotomic.md:21`).
  - **Item 2** (integral lattices, comparison maps, logarithmic modification data, functorial descent across fields): only the elementary modification category $\mathbf{C1}$ and prime-power gluing obstruction C3 appear here; reduced/logarithmic modifications are explicitly shown impossible inside $\mathbf{C1}$ by C4 (deferred to `02-logarithmic.md:26-45`), and functorial Galois descent across fields is absent (indeed blocked on general $\mathbf{C1}$-objects by `CE-8`).
  - **Item 3** (divided jets + geometric positivity): C2 supplies polynomial divided jets only, disconnected from $\mathbf{C1}$ (`U2`, `CE-9`), with no Archimedean metric or positivity bound (`01-cyclotomic.md:21,55,123`).
  - **Items 4–5 & Vojta benchmark (`00-framework.md:41-49`)**: explicitly outside Chapter 1 and not assumed; `MASTER_PLAN.md:97` confirms that F0 elementary models are scaffolding and do not satisfy the P0 exit gate (`rounds/criteria.json:15-24` currently marks `F0.2` as `local_status: "unverified"`).
- **Precedent boundary check**: `01-cyclotomic.md:5` and `brox/main/README.md:186` accurately disclaim any equivalence between $\mathbf{C1}$ and Kottwitz's $\mathrm{Kt}_F$ (`library/Rio.pdf`, p. 23 [= `visual/pages/Rio-p23.pdf`, p. 1]), Scholze's Habiro cohomology (`references.md:31`), GSWZ's number-field Habiro modules (`visual/pages/habiro-number-field-p1.pdf`, p. 1; `visual/pages/habiro-number-field-p14.pdf`, p. 1 [= p. 14]), or Wagner's $q$-Hodge descent (`visual/pages/wagner-q-hodge-p1.pdf`, p. 1).

---
