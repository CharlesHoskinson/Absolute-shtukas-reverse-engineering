# Tracing AP177 Through IR35–IR41 and RA192: Proper-Source Retention vs. Integrated Scalar Forgetting

- **Base Commit / Tree:** `7cddd5abadd0147c26ead28a978f678a6cf2ee2e` / `99bb0722f46de792fb7dfd9815558018142fe229`
- **Pinned Upstream Snapshots:** `rounds/077/upstream.tsv:1-10` (`main` `a26553bc`, `C` `3a87dff6` & `d7b5a1c8`, `E` `65ef8d73` & `7e6ff83c`, `independent` `0045463c`, `1af32833`, `3c9706c2`, `fc6a4e52`, `a25cb8e3`, `31134a40`, `1c52b099`); `brox/main/MASTER_PLAN.md:7-24,97`; `brox/main/research/benchmarks/marked-comparison-atlas.md:5,90-96` (`AT-17`, `AT-18`).
- **Audit Verdict:** `passed`
- **Status of AP177 Lift to Raw Logarithmic Support (`K_X(D) -> L_X{i+1}[3]`):** `unsupported` (and conditionally `disproved` under the scalar Thom, orientation, localization, and trace hypotheses of `IR36 §§2–3`).

---

## Main claim

Tracing the marked five-adic comparison chain from **AP177** through **IR35–IR41** and **RA192** (together with the adjacent total-Cartier and overlapping-support controls `AP171–172`, `AP176`, `AP181`, `AKS38–40`, `RA191`, `RA195–196`, `AP190–193`, `rounds/074/{Trace,Mark,Sum}.md`, `rounds/075/{Cover,Partitions}.md`, and `rounds/076/{Branches,Residue,Intersection}.md`) yields four exact conclusions:

1. **Exact split between input-retaining and input-forgetting constructions:**
   - **Retain individual inputs (proper source `K_X(D)`, individual row `D`, or individual generic branches):**
     - `AP166 / AP171`: constructs the individual saturated unit-root row `D = Spec B[V]/(V^M - a)` and the individual projected weighted cup `\alpha_j \in H^1_{\mathrm{syn}}(D, \Lambda(j+1))` (`brox/d7b5a1c8/research/additive-period-geometry/100-finite-power-row-gauge-transfer.md:39-47`, `brox/d7b5a1c8/research/additive-period-geometry/105-five-finite-gauge-and-exterior-defect.md:16-27`).
     - `AP177 §§1–3`: retains the **proper pushed source** `K_X(D)` of each individual row in the ordinary open-complement ambient supported map `f_\alpha : K_X(D) -> A_X{i+1}[3]` (`brox/d7b5a1c8/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md:27-47`), though its codomain `A_X` already discards the scheme-theoretic multiplicity `h^*C = D + M E` and the raw root nerve (`brox/d7b5a1c8/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md:47,57-59`).
     - `IR36`: retains `K_X(D)` as the morphism domain when testing lifts across `L_X -> A_X`; precomposing with localized generic branch idempotents `e_k` and pulling back to formal branch tests `Y_l` forces branchwise diagonalization (`\beta_{lk} = 0` for `l \neq k`) (`brox/0045463c/research/independent/38-supported-map.md:3,28-32,92-125`).
     - `IR35`: retains every individual generic branch `k \bmod M` of each individual row `D` (including `RA192`'s full `c = 13` smoothed theta input row-by-row in `IR35 §6`) (`brox/0045463c/research/independent/37-branch-periods.md:15-59,237-257`).
     - `rounds/075/Cover.md` & `rounds/076/Branches.md`: retain `K_X(D)` against finite overlapping single-generator Cartier product families `\bigoplus_b L_{C_b}` (`rounds/075/Cover.md:7-26`) and against finite separate-generator log charts `L(S)` (`rounds/076/Branches.md:3,16-22`, conditional on `rounds/076/Residue.md:7-37`).
     - `RA192 §1`: retains individual endpoints `d \in \{1, 5, 2\}` and individual saturated division rows `D_{pM, a'} -> D_{M, a}` via degree-`p` monic unit-root morphisms `V = (V')^p u^{-2j}` before mixing (`brox/7e6ff83c/research/relative-addition-geometry/80-complete-theta-row-mixing-and-integral-reference.md:5-15`).
     - `AKS38` & `AP190 / RA195`: retain the individual row strict/total Cartier chart (`S = A/(f) -> T = A/(b^M f)`) at the ordinary coherent `B`-module (`brox/main/research/grh-comparison/105-total-cartier-base-linear-and-multiplicative-correction.md:7-15`) or scalar relative log-prismatic (`brox/3a87dff6/research/additive-period-geometry/123-full-total-cartier-logarithmic-modification.md:43-53`; `brox/65ef8d73/research/relative-addition-geometry/83-total-cartier-grade-and-raw-row-transfer.md:25-49`) level, without constructing a supported morphism out of `K_X(D)` into `L_X`.
   - **Forget individual inputs (into unit classes, branch sums, mixed rows, single integrated scalars, or characteristic-zero lisse classes):**
     - `IR39`: explicitly forgets individual branches `g_k^*` into their mod-`p` sum `\sum_{k=0}^{p-1} g_k^*` over `O_{L'}` (`brox/fc6a4e52/research/independent/41-prismatic-trace.md:3,14-23`).
     - `IR40`: forgets the proper source `K_X(D)` via unit evaluation `\eta_D : \mathbf{1}_X -> K_X(D)`, forgets individual branches via integration and `AP164–166`'s monic power transition `Z_M \mapsto Z_p = Z_M^{M/p}`, reduces mod `p`, and retains only one positive row's integrated scalar over `L'` (`brox/a25cb8e3/research/independent/42-strict-traces.md:3,30-48,67,82-94`).
     - `RA192 §2`: mixes the `p` upstairs rows `a' = a + 2Mj` via the logarithmic norm product into row `a` and passes to a sequential inverse-limit **class** on the saturated root-action diagram (`brox/7e6ff83c/research/relative-addition-geometry/80-complete-theta-row-mixing-and-integral-reference.md:17-57`).
     - `RA192 §3`: forgets mixed-characteristic row inputs into a characteristic-zero lisse cohomology class `b_4 r_i R_{\mathrm{int}} \in H^1(\mathbb{G}_{m,\mathbb{Q}_5}, \operatorname{Sym}^4 H(1))` (`brox/7e6ff83c/research/relative-addition-geometry/80-complete-theta-row-mixing-and-integral-reference.md:59-73`).
     - `IR41`: forgets `K_X(D)`, individual branches, individual division rows, and (in projection `(d,j) = (2,1)`) even the distinction between the two Frobenius endpoints into a **single** integrated smoothed homogeneous scalar value for `v = 96 g_a + 119 g_b - 215 g_c` modulo `5` over `L'` (`brox/31134a40/research/independent/43-marked-trace.md:3,17-33,47-97`).
     - `rounds/061/Marks.md` + `rounds/074/Mark.md` + `rounds/075/Partitions.md`: passes to the commonly cleared homogeneous column `v_{\mathrm{cleared}} = 5v` modulo `25`, forgetting proper inputs completely (`rounds/061/Marks.md:14-27`; `rounds/074/Mark.md:19-21`; `rounds/075/Partitions.md:3-13`).
   - **Disjoint parallel bottlenecks (zero arrows to/from `AP177` or `RA192`):**
     - `IR37` (`BN-06`): prime-order density `j^0_{p,4} \le 1` via interval measure and matrix-pencil discriminant (`brox/1af32833/research/independent/39-weight-four.md:1-15`).
     - `IR38` (`BN-07`): small integral Hodge extensions `U_E` on semistable Frey curves via Gaussian integers (`brox/3c9706c2/research/independent/40-gaussian-lifts.md:1-24`).

2. **Exact first unsupported arrow (`U1`):**
   - Lifting the weighted `AP177` ordinary supported map `f_\alpha : K_X(D) -> A_X{i+1}[3]` across the canonical log-to-ordinary support map `\iota_{\mathrm{log}\to\mathrm{ord}} : L_X{i+1}[3] -> A_X{i+1}[3]` to a morphism `\widetilde{f}_\alpha : K_X(D) -> L_X{i+1}[3]` (`brox/d7b5a1c8/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md:57-61`; `brox/0045463c/research/independent/38-supported-map.md:23,34-48`).
   - Under `IR36 §§2–3`, this arrow is not merely unconstructed—its connecting obstruction in `\pi_0 \operatorname{cofib}(\operatorname{Map}_X(K_X(D), L_X{i+1}[3]) -> \operatorname{Map}_X(K_X(D), A_X{i+1}[3]))` is **nonzero** (`IR35.1` + `IR36.1`), forcing the uniform scalar multiplier on all moving contacts to be `0 \in \Lambda`.
   - On the `RA192` branch, the corresponding unsupported arrow (`U5`) is identifying `RA192`'s compatible saturated-diagram classes and characteristic-zero lisse reference `R_{\mathrm{int}}` with a raw mixed-characteristic supported mapping spectrum (`brox/7e6ff83c/research/relative-addition-geometry/80-complete-theta-row-mixing-and-integral-reference.md:55,73,77`; `brox/7e6ff83c/research/relative-addition-geometry/79-derived-row-descent-and-normalized-trace.md:51,59`).

3. **Exact first lossy arrows (`A5` on codomain, `L1` on domain):**
   - **Codomain support loss (`A5`):** `AP177 §2` factors through `A_X = \operatorname{fib}(\mathbf{1}_X -> j_{U,*}\mathbf{1}_U)`, which sees only the reduced closed subset `|C|` and discards the Cartier multiplicity `h^*C = D + M E` and the raw root nerve `H_\bullet` (`brox/d7b5a1c8/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md:43,47,57-59`).
   - **Domain input-forgetting loss (`L1`):** Precomposing `\operatorname{Map}_X(K_X(D), \mathcal{F}{i+1}[3])` with the adjunction unit `\eta_D : \mathbf{1}_X -> K_X(D)` (`\mathrm{ev}_{1_D}`) forgets the proper source `K_X(D)` into a single unit-evaluated class (`\beta \in H^1_{\mathrm{syn}}(C, \Lambda(i))` for `\mathcal{F} = L_X`), destroying access to localized branch idempotents `e_k` (`brox/0045463c/research/independent/38-supported-map.md:3,92-98,133`). Subsequent lossy arrows `L2` (integration/branch sum), `L3` (mod-`p` reduction + power transition `Z_M \mapsto Z_p` + extension to `L'`), `L4` (signed homogeneous combination `v`), and `L5` (common AP70 clearing `\times 5`) progressively discard branch, row, endpoint, and digit data.

4. **Strict mathematical separation proved at `M = 25`:**
   - Forgetting proper inputs via `L1–L5` strictly weakens the obstruction: on the cleared homogeneous line `5v` at `M = 25`, a **singleton contact-two raw witness** (`rounds/068/Trace.md:1-7,35-43`; `rounds/075/Partitions.md:5-13`) and an **isolated opposite contact-one pair** (`rounds/073/Pair.md:1-15`) **match** the integrated scalar value modulo `25`, whereas retaining the proper source `K_X(D)` still produces a nonzero obstruction even for overlapping product covers (`rounds/075/Cover.md:13,31-33,48-54`) and (conditionally on `Residue.md`) for separate-generator charts `L(S)` (`rounds/076/Branches.md:18-26`).

---

## 2. Category, Twist, and Shift Conventions (Reconciled Against Primary PDFs)

A precision hazard across the cited sources is the switch between **homological** and **cohomological** shift conventions:

- **Kipp (`supplement/kipp-solid.pdf#page=58`, Theorem 4.1.3(E),(F); visually verified in `visual/pages/kipp-solid-p58.pdf`):** Uses **homological** suspension shifts (`[1] = \Sigma`), so the Tate twist satisfies
  $$\mathcal{O}_{X^{\mathrm{syn}}}(-1) := \operatorname{cof}(\mathcal{O}_{X^{\mathrm{syn}}} \to f_*\mathcal{O}_{(\mathbb{P}^1)^{\mathrm{syn}}}), \qquad \mathcal{O}_{X^{\mathrm{syn}}}(1) \simeq \mathcal{O}_{X^{\mathrm{syn}}}\{1\}[-2],$$
  and for a smooth morphism `f : X -> S` of relative dimension `d`, `f^!\mathcal{O}_{S^{\mathrm{syn}}} \simeq \mathcal{O}_{X^{\mathrm{syn}}}(d) \simeq \mathcal{O}_{X^{\mathrm{syn}}}\{d\}[-2d]`.
- **AP125–126, GT37, IR36, Cover, Branches (`brox/0045463c/research/independent/38-supported-map.md:15,28-30,59-61`; `brox/d7b5a1c8/research/additive-period-geometry/69-absolute-cartier-residue-and-base-transfer.md:10-16,38`; `brox/main/research/grh-comparison/62-vertical-cartier-endpoints.md:19-22`):** Explicitly declare **cohomological** shifts (`H^r(K[m]) = H^{r+m}(K)`), with braces `\{w\}` for Breuil–Kisin twists. Throughout this document we use **cohomological shifts**:
  - A degree-1 syntomic class `\alpha_j \in H^1_{\mathrm{syn}}(D, \Lambda(i))` (`i = j+1`) is a morphism `\mathbf{1}_D \to \mathbf{1}_D\{i\}[+1]`.
  - A codimension-1 Cartier Gysin map `g_D` has cohomological shift `[+2]` and twist `\{+1\}`:
    $$g_D : K_X(D)\{-1\}[-2] \longrightarrow A_X \quad \Longleftrightarrow \quad g_D : K_X(D) \longrightarrow A_X\{1\}[+2].$$
    (In `AP177`, `brox/d7b5a1c8/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md:35,43`, the notation `K_X(D)(-1) -> A_X` uses Kipp's Tate twist `(-1)` which corresponds in cohomological convention to `\{-1\}[-2]`, matching `IR36`'s `K_X(D)\{i\}[1] \xrightarrow{g_D} A_X\{i+1\}[3]`.)
  - The scalar Thom equivalence of `IR36 (2)` (`brox/0045463c/research/independent/38-supported-map.md:59-61`) reads, for twist `b`:
    $$\operatorname{Map}_X(\mathbf{1}_X, L_X\{b\}) \simeq R\Gamma_{\mathrm{syn}}(C, \Lambda(b-1))[-2].$$
    Setting `b = i + 1` and shifting cohomologically by `[+3]` yields
    $$\operatorname{Map}_X(\mathbf{1}_X, L_X\{i+1\}[+3]) \simeq R\Gamma_{\mathrm{syn}}(C, \Lambda(i))[+1], \qquad \pi_0 \operatorname{Map}_X(\mathbf{1}_X, L_X\{i+1\}[+3]) \cong H^1_{\mathrm{syn}}(C, \Lambda(i)).$$
  - Oriented `\mathbb{P}^1_B`-integration `\pi_* : \pi_* \mathbf{1}_X\{1\}[+2] \to \mathbf{1}_B` (dual to `c_1(\mathcal{O}(1)) \in H^2(\mathbb{P}^1, \Lambda(1))`) lowers Breuil–Kisin twist by `1` and cohomological shift by `2`, so
    $$\pi_* : R\Gamma_{\mathrm{syn}}(X, \Lambda(i+1))[+3] \longrightarrow R\Gamma_{\mathrm{syn}}(B, \Lambda(i))[+1],$$
    sending `\pi_0` into `H^1_{\mathrm{syn}}(B, \Lambda(i))`. Every twist and degree in the entire diagram is therefore strictly consistent.

---

## 3. Master Commutative / Non-Commutative Arrow Diagram

Notation: `-->` denotes a constructed morphism (unconditional algebraic or conditional on stated comparison inputs); `= = >` or `..//..>` denotes an **unsupported / obstructed** arrow; `--[LOSSY]-->` denotes an **input-forgetting** arrow. Commutativity or failure of commutativity is annotated on every square.

### 3.1. Layer A & B — Ambient Blowup, Proper-Source Morphisms, and Branch-Test Obstruction (`AP171`, `AP176`, `AP177`, `AP181`, `AKS38–40`, `IR35–36`, `Cover`, `Branches`)

```text
====================================================================================================
LAYER A: GEOMETRY & AMBIENT BLOWUP (AP177, AP181, AKS38-40, RA191, RA195-196, AP190)
====================================================================================================
Base root atlas:  B = Z_5[r, T_*, T_0, T_1]/(r^M - 5, T_i^M - u_i^2),   M = 5^n,  b = r^v (v = d_i*l)
Ambient P^1:      X = P^1_B^hat (coord Z),  C = V(t) with t = Z^M - 5^v a,  U = X \ C,  j_U : U -> X
Blowup center:    J = (b, I_0) regular in X  ==>  h : W = Bl_J(X) -> X,  h^* C = D + M*E  [A0]
First chart of W: Z = b*V,  f = V^M - a,  F = b^M*f,  D = V(f) = Spec B[V]/(V^M - a),  E = V(b)
Raw vs saturated: C = B[Z]/(Z^M - b^M a)  --[A1: nonflat, Z |-> bV, cond b^{M-1}]-->  D  (AP171/RA191)
                  C  <..//..[U0: NO unscaled A-lin / C-lin lift; AP176/AP181/RA191]..  D
Coherent blowup:  S = A/(f)  --[A1b: B-linear s (AKS38), NOT A-lin (ord p^v), NOT mult (h_exc)]--> T = A/(b^M f)
Toric log mod:    Delta_log(A_tot)  --[A1c: equiv on fixed logged base (AP190)]--> P_Delta(Y = S U_J P^1_{A/c})

====================================================================================================
LAYER B: PROPER-SOURCE SOLID SYNTOMIC MORPHISMS (RETAINS INDIVIDUAL INPUTS K_X(D))
====================================================================================================
Category: F-Gauge^box_Delta(X) with Lambda = Z/M, i = j+1 (j in {1,2,3,4}), cohomological shifts.

                             [A2: cup alpha_j]                   [A3: g_D = h_# o Gys_D (AP177 s.2)]
          K_X(D)  -------------------------------------->  K_X(D){i}[+1]  -------------------------->  A_X{i+1}[+3]
            |                                                                                           ^   |
            |  [A4: 5^s * f_alpha = 5^s * g_D o (cup alpha_j)]                                          |   |
            |  ================================================================================>========+   |
            |                                                                                               |
            |    [U1: FIRST UNSUPPORTED ARROW — lift tilde{f}_alpha]                                        | [A6: forg]
            |    (OBSTRUCTED in pi_0 cofib by IR35.1 + IR36.1!)                                             |
            +..//..>  L_X{i+1}[+3]  ===========[A5: iota_{log->ord}, SUPPORT-LOSSY]=====================>---+
            |            |                                                                                  |
            |            | [A7: natural pullback w_l^* L_X -> L_{Y_l} (IR36 s.2)]                           v
            |            v                                                                              1_X{i+1}[+3]
            |         L_{Y_l}{i+1}[+3]   (formal test w_l : Y_l = Spf B'<u >, Z = z_l + 5^N u)              |
            |            |                                                                                  | [A8: pi_*]
  [proper base change    | [A9: Thom (IR36 (2)) BEFORE localization at xi]                                  | (AP177 s.3)
   on K_X(D), then       v                                                                                  v
   e_k in D_{B'[1/5]}] RGamma_syn(C_l, Lambda(i))[+1] --[inv xi]--> beta_{lk} = 0 (l != k)             1_B{i}[+1]
            |                                                            |                             ^
            +----[FORCES DIAGONALIZATION: beta_{kk} = Tr_D(5^s alpha e_k) = 5^s alpha_k]---------------+
                                                                         |
                                     [sum_k e_k = 1_D  ==>  beta in H^1_syn(C, Lambda(i)) matches 5^s alpha_k
                                      SEPARATELY on all M generic branches k mod M  ==>  CONTRADICTS IR35.1!]

  Multi-support proper-source extensions (STILL RETAIN K_X(D)):
    K_X(D) ..//..[U2: Cover.md]..>  (+/_b L_{C_b}){i+1}[+3]    (obstructed by IR35.1 + uniform N test)
    K_X(D) ..//..[U3: Branches.md, cond. on Residue.md]..> L(S){i+1}[+3]  (obstructed via vertical residue (2))
    Triangle (Cover.md):  L_1 (+) L_2 -> L_sep -> Q[+1]  ==>  image in pi_0 Map_X(K_X(D), Q{i+1}[+4]) has ord >= 5^{n-s}
```

### 3.2. Layer C & D — Input-Forgetting Descent to Integrated Scalars (`IR39`, `IR40`, `IR41`, `Marks`, `Partitions`) and `RA192` Saturated/Lisse Branch

```text
====================================================================================================
LAYER C: LOSSY (INPUT-FORGETTING) DESCENT FROM PROPER SOURCE TO INTEGRATED SCALARS (IR39-41)
====================================================================================================
[PROPER SOURCE: RETAINS K_X(D) & BRANCHES]
  pi_0 Map_X(K_X(D), L_X{i+1}[+3])  --[U1 obstructed by IR36]-->  pi_0 Map_X(K_X(D), A_X{i+1}[+3])
                 |                                                              |
                 |  [L1: FIRST DOMAIN-LOSSY ARROW: ev_{1_D} = (-) o eta_D]      | [L1': (-) o eta_D]
                 |  (FORGETS K_X(D) & localized idempotents e_k!)               |
                 v                                                              v
  pi_0 Map_X(1_X, L_X{i+1}[+3])                                  pi_0 Map_X(1_X, A_X{i+1}[+3])
         ||  [A9: scalar Thom (IR36 (2)), GT37/AP125]                           |
         vv                                                                     | [L2: pi_* o forg]
  H^1_syn(C, Lambda(i))  ------[L2: Tr_C = pi_* o forg o A5]-------------> H^1_syn(B, Lambda(i))
   (single raw class beta)     (FORGETS individual branches -> sum!)       ^    |   (strict side: Tr_D(alpha_j))
         |                                                                 |    |
         | [L3a: mod p + AP164-166 monic power transition Z_M |-> Z_p]     |    | [L3b: mod p + base ext B -> O_{L'}]
         v  (IR40 s.2: FORGETS 5^s digits s>=1 & v < i rows!)              |    v
  H^1_syn(Q, F_p(i))  ---[L3c: sum_{k=0}^{p-1} g_k^* to O_{L'} (IR39.1)]-> 0    |   Strict image in H^1_et(L', F_p(i)):
   Q = O[Z]/(Z^p - z^p),  ord(z) >= i/p                                         +-> [zeta]_p^j U K_p(A_j(x))
   (AKN 3-presentation overlap A_Z -> A_{ZZ'} -> A_Y -> A_inf = (colim A_Y)^)       NONZERO in 4 cases of IR40.1!
                                                                                |
                                                                                | [L4: IR41 — sum ALL RA192 rows + c=13
                                                                                |      smoothing + signed mark v = 96g_a+119g_b-215g_c]
                                                                                |  (FORGETS individual rows & (d=2,j=1) endpoint split!)
                                                                                v
                                                                      Single integrated scalar in H^1_et(L', F_5(j+1)):
                                                                        (2,1): 64(n_+ - n_-) D_{2,1} != 0  (beats JOINT endpoints!)
                                                                        (5,3): 256(n_+ - n_-) D_{5,3} != 0
                                                                        (5,4): 128(n_+ - n_-) D_{5,4} != 0
                                                                      Raw positive supports (w >= 2) --> 0  (IR41.1)
                                                                                |
                                                                                | [L5: common AP70 clearing x5 (Marks.md),
                                                                                |      test mod 25 (Mark.md / Partitions.md)]
                                                                                v
                                                                      Cleared line 5v mod 25 (order 5):
                                                                        - Joint product (>=2 high-contact or +-t_*+high): 0 (Sum.md)
                                                                        - SINGLETON contact-2 / isolated +-t_* pair:
                                                                          RAW WITNESS EXISTS (-5u in 068/Trace.md; Partitions.md)!
                                                                        ==> STRICT SEPARATION FROM PROPER-SOURCE OBSTRUCTION!

====================================================================================================
LAYER D: RA192 SATURATED ROW MIXING & CHARACTERISTIC-ZERO LISSE REFERENCE
====================================================================================================
  [RA192 s.1 — RETAINS individual endpoints d in {1,5,2} & individual saturated rows]
    D_{pM, a'} = B'[V']/((V')^{pM} - eps u^{a'})  --[A10: mu_j, V = (V')^p u^{-2j}]-->  D_{M, a}  (0 <= j < p, a' = a+2Mj)
    (NOTE: NO raw algebra map C_{pM, a'} -> C_{M, a} exists in general; RA196 gives B'-linear trace Tr_j with q-wrap!)
                                       |
                                       | [A11: RA192 s.2 — norm product over j=0..p-1 of theta_13(q, Z')
                                       |       in log multiplicative group + AP165/RA188 sat. root-action class]
                                       |  (MIXES p upstairs rows into downstairs row a; takes inv lim in M)
                                       v
    Compatible saturated theta system (positive + isolated cyclotomic + monomial) on saturated root diagram
            |                                 |                                   |
            | [A12: feed per-row generic      | [A13: feed full smoothed sum      | [U5: UNSUPPORTED BRIDGE]
            |  input into IR35 s.6 / IR36.1]  |  into IR41 s.3]                   | (RA192 s.2 L55, s.3 L73, L77; RA191 s.3)
            v                                 v                                   v
      IR35.1 / IR36.1 (STILL OBSTRUCTED   IR41.1 (STILL OBSTRUCTED          ..//..> Raw mixed-char supported
      on M/5 <= v <= 7M/25, s = n-1!)     on homogeneous mark v!)                   mapping spectrum / two cup homotopies
                                              ^
                                              | [restricts to 0 over L' (IR41 L64)]
    [RA192 s.3 — FORGETS mixed-char rows -> char-0 lisse class on G_{m, Q_5}]
      Rational AP42 ref R(s) --[A14: subtract coboundary d((8/5)B^3 X)]--> R_int in H^1(G_{m, Q_5}, Sym^4 H(1)) (torsion-free!)
      ==> Compatible lisse monomial sum = b_4 r_i R_int on G_m and formal lisse tube (RA179), NOT raw integral support!

====================================================================================================
DISJOINT PARALLEL BOTTLENECKS (ZERO ARROWS TO/FROM AP177 OR RA192)
====================================================================================================
  [IR37 (BN-06)] Unsmoothed weight-4 prime-order statistic j^0_{p,4} <= 1 (density > 1/600; interval measure + matrix pencil)
  [IR38 (BN-07)] Small integral Hodge lifts s(U_E) <= -h/Psi(h) on semistable Frey curves via Gaussian integers (Hodge route)
```

---

## 4. Exact Arrow Specification Table

Every arrow in the diagram is catalogued below with its exact domain, codomain, Breuil–Kisin twist & cohomological shift, functoriality/base-change scope, input-retention classification, status, and the source notes + PDF citations.

| ID | Arrow / Construction | Exact Domain | Exact Codomain | Twist & Cohom. Shift | Functoriality / Base-Change | Input Retention | Status | Citations (`file:line` & PDF `#page=`) |
|---|---|---|---|---|---|---|---|---|
| `A0` | Ambient blowup `h` | `W = Bl_{(b,I_0)}(X)` | `X = \widehat{\mathbb{P}}^1_B` | Geometric (`h^*C = D + ME`) | Universal smooth over `B_{\mathrm{univ}}`, derived base change to `B` | **RETAINS** `D` & multiplicity `M E` | Constructed (Brox) | `brox/d7b5a1c8/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md:7-23` |
| `A1` | Raw-to-saturated ring map | `C = B[Z]/(Z^M - b^M a)` | `D = B[V]/(V^M - a)` (`Z \mapsto bV`) | Degree 0 ring map | Nonflat, injective, conductor `b^{M-1}D`; descendable in `Mod(C)` (`M \le \exp \le M(M-1)+1`) | **RETAINS** individual row (nonflat index) | Constructed (Brox) | `brox/d7b5a1c8/research/additive-period-geometry/100-finite-power-row-gauge-transfer.md:49`; `brox/7e6ff83c/research/relative-addition-geometry/79-derived-row-descent-and-normalized-trace.md:9-27` |
| `U0` | Unscaled raw descent / reverse `D -> C` | Saturated class/section on `D` (or `T -> S` reverse) | Raw class/section on `C` (or `A`-lin lift `S -> T`) | Various (`H^0`, `H^1`, `Ext^1`) | Fails `C`-lin trace (`s \in b^{M-1}B`), `A`-lin (`p^v`), overlap Bockstein (`dX \wedge dY \neq 0`), raw/ratio (`\operatorname{ord} \kappa_M(V) = M`) | N/A (obstructed) | **Obstructed** | `brox/d7b5a1c8/research/additive-period-geometry/105-five-finite-gauge-and-exterior-defect.md:29-35`; `brox/d7b5a1c8/research/additive-period-geometry/109-ordinary-weighted-cup-overlap-obstruction.md:30-57`; `brox/d7b5a1c8/research/additive-period-geometry/114-total-cartier-log-support-correction.md:39-55`; `brox/7e6ff83c/research/relative-addition-geometry/79-derived-row-descent-and-normalized-trace.md:33-47`; `brox/main/research/grh-comparison/109-ordinary-conductor-and-thick-exceptional-kummer.md:21` |
| `A1b` | Coherent `B`-linear residue section `s` | `S = A/(f)` (rank `M^2` free over `B`) | `T = A/(b^M f)` | Coherent degree 0 | `B`-linear only (compatible with base change in `B`); NOT `A`-linear (order `p^v`), NOT multiplicative (`h_{\mathrm{exc}} > 0`) | **RETAINS** strict row as `B`-module | Constructed (algebraic, non-mult.) | `brox/main/research/grh-comparison/105-total-cartier-base-linear-and-multiplicative-correction.md:7-58` |
| `A1c` | Toric total-Cartier log modification `Y -> Spec A` | `\Delta_{\log}(A_{\mathrm{tot}})` | `P_\Delta(Y) = \operatorname{holim}(\Delta_{\log}(A_1) \to \Delta_{\log}(A_{12}) \leftarrow \Delta_{\log}(A_2))` | Raw/finite Nygaard scalar | Equivalence on fixed logged base `B` (`R\rho_*\mathcal{O}_Y = A`); cross-base filtered compatibility unaudited; branch gluing defect `J[1]` | **RETAINS** total chart `t = cf` (scalar) | Constructed (scalar, conditional) | `brox/3a87dff6/research/additive-period-geometry/123-full-total-cartier-logarithmic-modification.md:11-61`; `brox/3a87dff6/research/additive-period-geometry/124-first-supported-exceptional-gluing-defect.md:1-16`; `supplement/blmp-roots.pdf#page=13` |
| `A2` | Projected weighted cup `\cup \alpha_j` | `K_X(D)` | `K_X(D)\{i\}[+1]` (`i = j+1`) | `\{+i\}[+1]` | Over splitting cover `B` (AP171); solid projection formula for dualizable pulled-back gauge | **RETAINS** proper source `K_X(D)` & row `(i_{\mathrm{ch}},\ell,\varepsilon,j)` | Constructed (conditional on AP171/Kipp) | `brox/d7b5a1c8/research/additive-period-geometry/105-five-finite-gauge-and-exterior-defect.md:16-27`; `brox/0045463c/research/independent/38-supported-map.md:25-32`; `supplement/kipp-solid.pdf#page=58` |
| `A3` | Ambient blowup Gysin `g_D = h_\# \circ \mathrm{Gys}_D` | `K_X(D)\{i\}[+1]` | `A_X\{i+1\}[+3]` (`A_X = \operatorname{fib}(\mathbf{1}_X \to j_{U,*}\mathbf{1}_U)`) | `\{+1\}[+2]` | Solid six-functor proper base change & PBF; universal positive orientation; null on `U = X \setminus C` | **RETAINS** `K_X(D)` on domain; **LOSSY** on codomain (`A_X` sees only `|C|`) | Constructed (conditional on Kipp) | `brox/d7b5a1c8/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md:27-47`; `brox/0045463c/research/independent/38-supported-map.md:15-30`; `supplement/kipp-solid.pdf#page=58` |
| `A4` | Scaled weighted AP177 map `5^s f_\alpha` | `K_X(D)` | `A_X\{i+1\}[+3]` | `\{+i+1\}[+3]` | Composite `5^s \cdot (A3 \circ A2)`; commutes with proper base change on `X` | **RETAINS** proper source `K_X(D)` | Constructed (conditional on Kipp/AP171) | `brox/0045463c/research/independent/38-supported-map.md:28-34` |
| `A5` | Log-to-ordinary support comparison `\iota_{\mathrm{log}\to\mathrm{ord}}` | `L_X\{i+1\}[+3]` (`L_X = \operatorname{fib}(\mathbf{1}_X \to \operatorname{Tot}_b h_{b,*}\mathbf{1}_{H_b})`) | `A_X\{i+1\}[+3]` | `\{0\}[0]` | Canonical restriction from saturated infinite 5-power root nerve `H_\bullet` to open complement `U`; NOT an equivalence | **SUPPORT-LOSSY** (forgets Cartier multiplicity `D+ME` & root nerve) | Constructed (canonical) | `brox/d7b5a1c8/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md:57-59`; `brox/0045463c/research/independent/38-supported-map.md:18-23` |
| `U1` | **FIRST UNSUPPORTED ARROW:** Lift `\widetilde{f}_\alpha` of `5^s f_\alpha` to `L_X` | `K_X(D)` | `L_X\{i+1\}[+3]` | `\{+i+1\}[+3]` | Required to satisfy `\iota_{\mathrm{log}\to\mathrm{ord}} \circ \widetilde{f}_\alpha \simeq 5^s f_\alpha$ | Would **RETAIN** `K_X(D)` | **Unsupported / Obstructed** (`IR35.1` + `IR36.1`) | `brox/d7b5a1c8/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md:57-61`; `brox/0045463c/research/independent/38-supported-map.md:34-49,92-127`; `brox/0045463c/research/independent/37-branch-periods.md:35-59` |
| `U2` | Overlapping product-cover lift | `K_X(D)` | `\bigoplus_b L_{C_b}\{i+1\}[+3]` | `\{+i+1\}[+3]` | Sum of integrated outputs matches strict trace on localized `e_k` | Would **RETAIN** `K_X(D)` | **Unsupported / Obstructed** (`Cover.md`) | `rounds/075/Cover.md:7-27,31` |
| `U3` | Separate-generator chart lift | `K_X(D)` | `L(S)\{i+1\}[+3]` | `\{+i+1\}[+3]` | Arbitrary intersection boundary `Q` allowed; requires `Residue.md` vertical projection `(2)` | Would **RETAIN** `K_X(D)` | **Unsupported / Obstructed** (cond. on `Residue.md`) | `rounds/076/Branches.md:3-22`; `rounds/076/Residue.md:7-37`; `supplement/park-gysin.pdf#page=15` |
| `A6` | Forget ordinary support `\mathrm{forg}` | `A_X\{i+1\}[+3]` | `\mathbf{1}_X\{i+1\}[+3]` | `\{0\}[0]` | Canonical fiber projection `\operatorname{fib}(\mathbf{1}_X \to j_{U,*}\mathbf{1}_U) \to \mathbf{1}_X` | Drops support condition | Constructed | `brox/d7b5a1c8/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md:51` |
| `A7` | Formal branch-test pullback `w_l^*` | `L_X\{i+1\}[+3]` | `L_{Y_l}\{i+1\}[+3]` (`Y_l = \operatorname{Spf} B'\langle u\rangle`, `Z = z_l + 5^N u`) | `\{0\}[0]` | `w_l^* h_{b,*} \to h'_{b,*} w_{l,b}^*` + limit property; does NOT commute localization past `\operatorname{Tot}_b` | **RETAINS** individual branch `l` (kills `k \neq l`) | Constructed (conditional on IR36 §2) | `brox/0045463c/research/independent/38-supported-map.md:71,100-116` |
| `A8` | Oriented `\mathbb{P}^1_B`-integration `\pi_*` | `\mathbf{1}_X\{i+1\}[+3]` | `\mathbf{1}_B\{i\}[+1]` | `\{-1\}[-2]` | Positive Chern orientation; `\pi_* \circ \mathrm{forg} \circ g_D = \mathrm{Tr}_D` (checked on universal smooth `B_{\mathrm{univ}}`) | **LOSSY** (sums over all `M` branches) | Constructed (conditional on Kipp/AP164) | `brox/d7b5a1c8/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md:49-54`; `brox/0045463c/research/independent/38-supported-map.md:65,88` |
| `A9` | Scalar regular-Cartier Thom equivalence | `\operatorname{Map}_X(\mathbf{1}_X, L_X\{b\})` | `R\Gamma_{\mathrm{syn}}(C, \Lambda(b-1))[-2]` | `\{-1\}[-2]` | Natural on Tor-independent pullbacks BEFORE localizing at `\xi`; uses `GT37 §1`, `AP125`, `BLMP`, `Park` | Scalar only (requires unit domain `\mathbf{1}_X`) | Constructed (conditional on GT37/BLMP/Park) | `brox/0045463c/research/independent/38-supported-map.md:56-69`; `brox/main/research/grh-comparison/62-vertical-cartier-endpoints.md:17-36`; `supplement/blmp-log.pdf#page=26`; `supplement/park-gysin.pdf#page=12` |
| `L1` | **FIRST DOMAIN-LOSSY ARROW:** Unit evaluation `\mathrm{ev}_{1_D} = (-) \circ \eta_D` | `\operatorname{Map}_X(K_X(D), \mathcal{F}\{i+1\}[+3])` | `\operatorname{Map}_X(\mathbf{1}_X, \mathcal{F}\{i+1\}[+3])` | `\{0\}[0]` | Precomposition with `\eta_D : \mathbf{1}_X \to K_X(D)` | **FORGETS** proper source `K_X(D)` & localized idempotents `e_k` | Constructed (lossy) | `brox/0045463c/research/independent/38-supported-map.md:3,92-98,133`; `brox/a25cb8e3/research/independent/42-strict-traces.md:3,67` |
| `L2` | Integrated monic trace `\mathrm{Tr}_C = \pi_* \circ \mathrm{forg} \circ A5` | `H^1_{\mathrm{syn}}(C, \Lambda(i))` | `H^1_{\mathrm{syn}}(B, \Lambda(i))` | `\{0\}[0]` (after Thom `\{-1\}[-2]`) | Unweighted sum `\sum_{k \bmod M} \beta_k` after localizing at `\xi` (checked via `M^2` auxiliary trace / `rounds/074/Trace.md`) | **FORGETS** individual branches `k \bmod M` | Constructed (lossy) | `brox/0045463c/research/independent/38-supported-map.md:65,88`; `rounds/074/Trace.md:3-18` |
| `L3` | Mod-`p` reduction + power transition `Z_M \mapsto Z_p` + `O_{L'}` extension | `H^1_{\mathrm{syn}}(C_M, \mathbb{Z}/M(i))` | `H^1_{\mathrm{syn}}(Q, \mathbb{F}_p(i)) \xrightarrow{\sum g_k^*} H^1_{\mathrm{syn}}(O_{L'}, \mathbb{F}_p(i))` | `\{0\}[0]` | `AP164–166` monic transition (`Z_p = Z_M^{M/p}`) + `IR39.1` (`AKN` 3-presentation overlap + perfect `\delta`-ring `A_\infty`) | **FORGETS** `5^s` higher digits (`s \ge 1`), `v < i` rows (incl. `v=1`), & individual branches | Constructed (lossy; kills all raw `v \ge i`) | `brox/fc6a4e52/research/independent/41-prismatic-trace.md:7-25,44-54,185-193`; `brox/a25cb8e3/research/independent/42-strict-traces.md:30-48,82-94`; `supplement/akn-relative.pdf#page=4`; `supplement/akn-truncated.pdf#page=22` |
| `L4` | Full smoothed signed homogeneous trace (`IR41`) | Individual positive/isolated rows of `RA192` | Single class in `H^1_{\mathrm{et}}(L', \mathbb{F}_5(j+1))` for `v = 96 g_a + 119 g_b - 215 g_c` | `\{0\}[0]` (on `j`-bottom projection) | Sums all `a, m` in `g(q,Z)^{13^2}/g(q,Z^{13})`, drops monomials/ref over `L'`, takes `v` with `-24` eigenvalue | **FORGETS** individual rows, signs, & (at `(2,1)`) both endpoints' supports | Constructed (lossy; still nonzero mod 5!) | `brox/31134a40/research/independent/43-marked-trace.md:3,17-33,47-97` |
| `L5` | Common `AP70` clearing `\times 5` + mod-25 scalar test | Primitive homogeneous scalar `v` | Cleared scalar `5v \bmod 25` (order 5) | `\{0\}[0]` | Clears `D_4^1 = 5` on sum line `\eta`; singleton contact-2 (`068/Trace.md`) & isolated `\pm t_*` pair (`073/Pair.md`) HIT this scalar! | **FORGETS** proper source completely (separates scalar from map!) | Constructed (lossy; scalar witness exists!) | `rounds/061/Marks.md:14-27,48-50`; `rounds/074/Mark.md:17-27`; `rounds/075/Partitions.md:3-21`; `rounds/068/Trace.md:1-7,35-43` |
| `A10` | Saturated division-row map `\mu_j` (`RA192 §1`) | `D_{pM, a'}` (`a' = a + 2Mj`, `0 \le j < p`) | `D_{M, a}` (`V = (V')^p u^{-2j}`) | Degree-`p` finite-free monic | Over common root atlas `(r')^{pM} = 5`; retains `u^{8j}` wrap; NO raw algebra map `C_{pM,a'} \to C_{M,a}` exists in general | **RETAINS** individual endpoints `d=1,5,2` & saturated rows | Constructed (Brox) | `brox/7e6ff83c/research/relative-addition-geometry/80-complete-theta-row-mixing-and-integral-reference.md:5-15`; `brox/65ef8d73/research/relative-addition-geometry/83-total-cartier-grade-and-raw-row-transfer.md:53-73` |
| `A11` | Smoothed theta norm & inv-limit class (`RA192 §2`) | `\{\theta_{13}(q, Z')\}_{j=0}^{p-1}` on `D_{pM, a'}` | `\theta_{13}(q, Z)` on `D_{M, a}` & `\varprojlim_M` class | Log mult. group / `H^1_{\mathrm{syn}}` | Exact exponent cancellation (`A=14, B=-78, H=24, L=252`); `AP165` Kummer norm + `AP170/RA188` tail; no uniqueness mod `\lim^1` | **MIXES** `p` upstairs rows into `a`; stays on **saturated** diagram | Constructed (Brox, saturated only) | `brox/7e6ff83c/research/relative-addition-geometry/80-complete-theta-row-mixing-and-integral-reference.md:17-57` |
| `A12` | Row-wise smoothed input into `IR35 §6 / IR36.1` | `RA192` `\Theta_{13}(Q, Z)` on individual row `D` | Generic branch periods `A_k` in `IR35 (8)` | `\{j+1\}[+1]` | Monomial `Q^{A_c - 1} Z^{-65}` killed by `5^{n-1}` over `L`; higher unit factors strictly above cutoff `(11)` | **RETAINS** individual row & branches | Tested (`IR35.1` + `IR36.1` obstruct!) | `brox/0045463c/research/independent/37-branch-periods.md:51,237-257`; `brox/0045463c/research/independent/38-supported-map.md:47` |
| `A13` | Full smoothed sum into `IR41 §3` | `RA192` full `\theta_{13}` + `§3` ref | Integrated mod-5 homogeneous mark in `H^1_{\mathrm{et}}(L', \mathbb{F}_5(j+1))` | `\{j+1\}[+1]` | Monomials & `RA192 §3` ref vanish over `L'`; `C^2 - C^{-4} \equiv 3 \pmod 5` | **FORGETS** individual rows into single scalar | Tested (`IR41.1` obstructs!) | `brox/31134a40/research/independent/43-marked-trace.md:47-95` |
| `A14` | Char-0 lisse reference correction (`RA192 §3`) | Rational AP42 cocycle `R(s)` on `\mathbb{G}_{m,\mathbb{Q}_5}` | Integral cocycle `R_{\mathrm{int}} \in H^1(\mathbb{G}_{m,\mathbb{Q}_5}, \operatorname{Sym}^4 H(1))` | `H^1` (torsion-free!) | Subtracts `d((8/5)B^3 X)`; `H^0(\mathbb{G}_m, V/5) = 0 \implies H^1` torsion-free; propagates on formal lisse tube (`RA179`) | **FORGETS** mixed-char rows into char-0 lisse class | Constructed (Brox, lisse only) | `brox/7e6ff83c/research/relative-addition-geometry/80-complete-theta-row-mixing-and-integral-reference.md:59-73` |
| `U5` | Raw mixed-char lift of `RA192` | `RA192 §2` saturated class & `§3` lisse `b_4 r_i R_{\mathrm{int}}` | Raw mixed-char supported mapping spectrum / two cup homotopies | Higher supported gauge | Explicitly excluded from `RA192`; requires missing `RA191 §3` mapping-complex comparison + `AP176–177` lift | N/A | **Unsupported** | `brox/7e6ff83c/research/relative-addition-geometry/80-complete-theta-row-mixing-and-integral-reference.md:55,73,77`; `brox/7e6ff83c/research/relative-addition-geometry/79-derived-row-descent-and-normalized-trace.md:51,59` |

---

## 5. Stage-by-Stage Rigorous Audit

### 5.1. Stage 0 — Pre-AP177 Inputs (`AP164–166`, `AP171–172`, `AP176`)

On the AT-1 calibration cusp `x = 215/96` at matching prime `p = 5`, `AP171` computes the three actual inverse half-nomes `t_i = 5^{d_i} u_i` (`i \in \{*, 0, 1\}` for root, first Frobenius, second Frobenius) with depths `(d_*, d_0, d_1) = (1, 5, 2)` and units `(u_*, u_0, u_1) \equiv (48, 48, 73) \pmod{125}`, all congruent to `23 \pmod{25}` (`brox/d7b5a1c8/research/additive-period-geometry/105-five-finite-gauge-and-exterior-defect.md:7-10`; `brox/0045463c/research/independent/37-branch-periods.md:9`). Over the faithfully flat syntomic splitting cover
$$B = \mathbb{Z}_5[r, T_*, T_0, T_1]/(r^M - 5,\; T_i^M - u_i^2), \qquad M = 5^n,$$
the truncated log Kummer group splits as a direct sum of three constant tops `X_i` and common `\mu_M` bottom (`brox/d7b5a1c8/research/additive-period-geometry/105-five-finite-gauge-and-exterior-defect.md:12-15`; `brox/0045463c/research/independent/37-branch-periods.md:12`). For each individual row `(i, \ell > 0, \varepsilon = \pm 1)` with `v = d_i \ell`, `b = r^v`, `a = \varepsilon u_i^\ell`, the raw and saturated row algebras are
$$C = B[Z]/(Z^M - 5^v a), \qquad D = B[V]/(V^M - a), \qquad Z = b V$$
(`brox/d7b5a1c8/research/additive-period-geometry/105-five-finite-gauge-and-exterior-defect.md:16,31`; `brox/0045463c/research/independent/37-branch-periods.md:15-20`). On `D`, the split fourth symmetric weighted cup (`4! = 24 \in \mathbb{Z}_5^\times`) has `j`-bottom component (`0 \le j \le 4`, weight `i_{\mathrm{wt}} = j + 1`):
$$\alpha_j = \binom{4}{j}(2\ell)^{4-j} [\eta]_M^j \cup K_M(1 - Z) \in H^1_{\mathrm{syn}}(D, \Lambda(j+1)), \qquad \eta = V^4 / T_i^{2\ell}$$
(`brox/d7b5a1c8/research/additive-period-geometry/105-five-finite-gauge-and-exterior-defect.md:17-27`; `brox/0045463c/research/independent/37-branch-periods.md:24-33`).

Direct descent of this class along the nonflat map `C -> D` (conductor `b^{M-1}D`, `brox/d7b5a1c8/research/additive-period-geometry/100-finite-power-row-gauge-transfer.md:49`; `brox/d7b5a1c8/research/additive-period-geometry/105-five-finite-gauge-and-exterior-defect.md:42`) fails at **three distinct levels**:
1. **Weight-4 section obstruction (`AP171`):** On `C`, the first-bottom projection `\eta_i^{4(2\ell)^3}` has exact order `5^{\max(n - 3v_5(\ell), 0)}` modulo raw degree-0 `\mu_M`-morphisms (`brox/d7b5a1c8/research/additive-period-geometry/105-five-finite-gauge-and-exterior-defect.md:29-35`).
2. **Weighted cup overlap Bockstein (`AP176`):** On the first ordinary overlap `O = D \otimes_C D = D[g]/(g^M - 1, r^v(g-1))`, the difference of the two pullbacks of `\alpha_1` is `[g^{128}]_M \cup K_M(1 - r V_1) \in H^1_{\mathrm{syn}}(O, \mathbb{Z}/M(2))`; its integral Bockstein `K(g^{128}) \cup K(1 - r V_1)` (via Bhatt–Lurie Theorem 7.5.6, p. 184) projects under the multiplicative filtered Hodge map (Bhatt–Lurie Construction 5.5.3 / Theorem 7.6.2 / Remark 8.4.16) on `S = \mathbb{F}_5[X, Y]/(X^2, XY, Y^2)` (`r \mapsto Y, V_1 \mapsto 3, g \mapsto 1 + X`) to `-384\, dX \wedge dY = dX \wedge dY \neq 0 \in \Omega^2_{S/\mathbb{F}_5}` for both `M = 5` and `M = 25` (`brox/d7b5a1c8/research/additive-period-geometry/109-ordinary-weighted-cup-overlap-obstruction.md:7-57`).
3. **Coherent conductor & ordinary excision obstructions (`RA191`, `AKS39`):** Although `C -> D` is descendable in `\mathrm{Mod}(C)` with nilpotence exponent `M \le \exp_D(C) \le M(M-1) + 1`, underived equalizer descent fails (extra quotient `\bigoplus_{j=2}^{M-1} bB/b^j B`), and a `C`-linear reverse `\sigma : D -> C` satisfying `\mathrm{Tr}_{C/B}\sigma = s \mathrm{Tr}_{D/B}` exists iff `s \in b^{M-1}B` (least `5`-exponents `(1, 4, 2)` at `M = 5` and `(1, 5, 2)` at `M = 25`, `brox/7e6ff83c/research/relative-addition-geometry/79-derived-row-descent-and-normalized-trace.md:13-47`). Likewise, ordinary finite-flat excision `AKS39` holds for `R\Gamma_{\mathrm{fppf}}(-, G)` on the conductor square, yet the raw/ratio negative control `\kappa_M(V)` has exact order `M` in the cokernel (`brox/main/research/grh-comparison/109-ordinary-conductor-and-thick-exceptional-kummer.md:5-21`).

---

### 5.2. Stage 1 — AP177 Ambient Blowup Transfer and Thick Exceptional Obstructions (`AP177`, `AP181`, `AKS38`, `AKS40`, `RA195`, `AP190–193`)

To bypass raw row descent `C -> D`, `AP177` embeds `C = V(Z^M - b^M a)` inside `X = \widehat{\mathbb{P}}^1_B` and blows up the **regular ambient center** `J = (b, I_0)`:
$$h : W = \operatorname{Bl}_J(X) \longrightarrow X, \qquad h^* C = D + M E$$
(`brox/d7b5a1c8/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md:7-20`). Because `(b, Z)` is a regular sequence in `X` and the blowup is the base change of the smooth universal incidence hypersurface `Z s_0 = b s_1` over `B_{\mathrm{univ}} = \mathbb{Z}_p[b, a, a^{-1}]^\wedge_p` (`brox/d7b5a1c8/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md:23`), Kipp's ordinary solid six-functor formalism (`supplement/kipp-solid.pdf#page=58`, Theorem 4.1.3(C),(E),(F),(G); Construction 1.5.8) gives:
- `h_\# : K_X(W) -> \mathbf{1}_X` (graph-incidence Cartier Gysin + `\mathbb{P}^1`-bundle integration, restricting to `\mathrm{id}` on `U = X \setminus C`, `brox/d7b5a1c8/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md:27-31`);
- `g_D : K_X(D)\{-1\}[-2] \to K_X(W) \xrightarrow{h_\#} \mathbf{1}_X`, whose restriction to `U` is canonically null because `D \cap h^{-1}(U) = \varnothing` (`brox/d7b5a1c8/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md:33-43`), factoring through ordinary open-complement support `A_X := \operatorname{fib}(\mathbf{1}_X -> j_{U,*}\mathbf{1}_U)`;
- Precomposing with `\cup \alpha_j` on the **proper pushed unit** `K_X(D)` yields
  $$f_\alpha : K_X(D) \xrightarrow{\cup \alpha_j} K_X(D)\{i\}[+1] \xrightarrow{g_D} A_X\{i+1\}[+3]$$
  (`brox/d7b5a1c8/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md:43-45`; `brox/0045463c/research/independent/38-supported-map.md:28-30`).
- **Exact total trace normalization (`AP177 §3`):** On `B_{\mathrm{univ}}`, `\operatorname{Map}(g_* \mathbf{1}_{D_{\mathrm{univ}}}, \mathbf{1}_{B_{\mathrm{univ}}})` is discrete free rank `1` over `\mathbb{Z}_p` generated by `AP164`'s normalized monic trace; matching on the open `b \neq 0` (where `h` is an isomorphism) forces `\pi_* \circ \mathrm{forg} \circ g_D = \mathrm{Tr}_D` universally, and hence `\pi_* \circ \mathrm{forg} \circ f_\alpha = \mathrm{Tr}_D(\alpha_j \cup -)` on all `p`-flat test pullbacks (`brox/d7b5a1c8/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md:49-54`).

**Critical input-retention and support-loss audit of `AP177`:**
- **Domain:** `AP177` **retains individual inputs**—the domain is `K_X(D)` for one individual row `D`, keeping the weight section `\alpha_j` and Kummer unit `1 - Z` prior to forgetting support or integrating (`brox/d7b5a1c8/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md:45`; `brox/0045463c/research/independent/38-supported-map.md:32`).
- **Codomain (first support-lossy step `A5`):** `A_X` depends only on `|C| = |D \cup E|` and forgets the multiplicity `M E` and the raw root nerve `H_\bullet` (`brox/d7b5a1c8/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md:47,57-59`). Lifting `f_\alpha` across `\iota_{\mathrm{log}\to\mathrm{ord}} : L_X\{i+1\}[+3] -> A_X\{i+1\}[+3]` is the **exact first unsupported arrow (`U1`)**.

Five independent obstructions document the thick exceptional failure along `h^* C = D + M E`:
1. **`AP177 §4`:** On the thick exceptional divisor `b^M = 0` at `p = 5, v = 1`, reduction mod `p` maps to `\mathbb{F}_5[r]/(r^M)` (`V = 3`), where `1 - 3r` is not an `M`-th power (`brox/d7b5a1c8/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md:59`).
2. **`AKS40`:** Sharpens this to **exact order `M`** of `\kappa_M(1 - r^v V)` in ordinary fppf `H^1(\mu_M)` on the unsplit thick exceptional chart at all six AT-1 endpoint/precision combinations (`v = 1, 5, 2`; `M = 5, 25`), including `v = 5` where reduced differentials vanish (`brox/main/research/grh-comparison/109-ordinary-conductor-and-thick-exceptional-kummer.md:23-33`).
3. **`AP181` & `RA195`:** On the blowup ring `A = B[V^{\pm 1}, W^{\pm 1}]/(W^M - (1 - bV))` with `f = V^M - a`, `F = b^M f`, the relative log-cotangent comparison `K_F -> K_f` has nonzero cone `(A/b^M)[1]` (`brox/d7b5a1c8/research/additive-period-geometry/114-total-cartier-log-support-correction.md:25-31`), the first scalar residue sequence `0 -> A/(b^M) \xrightarrow{\cdot f} A/(b^M f) -> A/(f) -> 0` admits no unscaled `A`-linear section (obstruction order `p^v`, `brox/d7b5a1c8/research/additive-period-geometry/114-total-cartier-log-support-correction.md:35,41-55`), and globally on `W`, `R\Gamma(W, \mathcal{O}_T) = C_B \hookrightarrow D_B \oplus B/b` has cokernel `B/b \oplus \bigoplus_{j=1}^{M-1} B/b^j` (`brox/65ef8d73/research/relative-addition-geometry/83-total-cartier-grade-and-raw-row-transfer.md:25-46`).
4. **`AKS38`:** Constructs a genuine unscaled **`B`-linear** monomial section `s : S = A/(f) -> T = A/(b^M f)` (retaining strict rows as coherent `B`-modules!), but proves `s` is **non-multiplicative** even on the first square-zero thickening `T^{(1)} = A/(b^M f, f^2)`, with exact Jacobian-cokernel order exponent
   $$h_{\mathrm{exc}} = \min\{v,\, \max(n,\, \lceil 2n - v/M \rceil)\}$$
   evaluating to `(1, 1, 2)` at `M = 5` and `(1, 4, 2)` at `M = 25` for `v = (1, 5, 2)` (`brox/main/research/grh-comparison/105-total-cartier-base-linear-and-multiplicative-correction.md:13,19-58`; `brox/main/checkpoints/CP-081-prescribed-boundary-zero-and-total-cartier-correction.md:15-21`).
5. **`AP190–193`:** The toric log modification `Y = V(t X - c Y_{\mathrm{hom}}) \subset \mathbb{P}^1_A` (`Y = S \cup_J \mathbb{P}^1_{A/c}`) gives a scalar equivalence `\Delta_{\log}(A_{\mathrm{tot}}) \simeq P_\Delta(Y)` on a fixed logged base (`brox/3a87dff6/research/additive-period-geometry/123-full-total-cartier-logarithmic-modification.md:11-53`), but has first supported branch gluing defect `J[1]` (`brox/3a87dff6/research/additive-period-geometry/124-first-supported-exceptional-gluing-defect.md:11-16`), has an unaudited cross-base filtration compatibility when transporting the original one-generator root-stack filtration (`brox/3a87dff6/research/additive-period-geometry/123-full-total-cartier-logarithmic-modification.md:57-59`), and does **not** construct the `AP177` Gysin nullhomotopy on `Y` (`brox/3a87dff6/research/additive-period-geometry/123-full-total-cartier-logarithmic-modification.md:61`).

---

### 5.3. Stage 2 — Proper-Source Retention Forces Branchwise Agreement (`IR35`, `IR36`, `Cover`, `Branches`)

**`IR36` (`brox/0045463c/research/independent/38-supported-map.md:1-133`)** proves that keeping the proper source `K_X(D)` in the lift problem `U1` (`K_X(D) -> L_X\{i+1\}[+3]`) is fatal—even allowing arbitrary vertical/exceptional corrections in the same mapping problem:

1. **Stated conditional hypotheses (`IR36 §§2–3`, `brox/0045463c/research/independent/38-supported-map.md:51-89`; audited against primary PDFs):**
   - Solid six-functor unit mapping spectra, proper base change, and projection formula: `Kipp, Theorem 4.1.3(C),(D),(E),(G)` (`supplement/kipp-solid.pdf#page=58`).
   - Regular-equation scalar Thom equivalence `IR36 (2)`: `\operatorname{Map}_X(\mathbf{1}_X, L_X\{b\}) \simeq R\Gamma_{\mathrm{syn}}(C, \Lambda(b-1))[-2]` from `GT37 §1` (`brox/main/research/grh-comparison/62-vertical-cartier-endpoints.md:17-36`), `AP125` (`brox/d7b5a1c8/research/additive-period-geometry/69-absolute-cartier-residue-and-base-transfer.md:7-26`), `BLMP` (`supplement/blmp-log.pdf#page=26`, Theorem 3.20–3.22; `supplement/blmp-roots.pdf#page=13`, Lemma 5.3), `Park` (`supplement/park-gysin.pdf#page=12`, Construction 4.2 & Corollary 4.4), and `Park–Østvær` (`supplement/park-ostvaer.pdf#page=8`, Propositions 3.5–3.6). As noted in `rounds/074/Sources.md:5-10`, identifying the chosen syntomic Thom orientation across singular root nerves is a conditional geometric hypothesis (not proved solely by citing the smooth-chart theorems).
   - Forget-support + `\mathbb{P}^1` integration = unweighted monic trace (`GT37 §3`, `AP125–126`, `AP164–166`, `AP177 §3`; checked after localization at `\xi` without dividing by `M` using the unweighted integral trace reduced mod `M^2`, `brox/0045463c/research/independent/38-supported-map.md:65,88`).
   - Generic localization via a single base class `\xi` lifting `v_1^{5^{b-1}}` on `\mathbb{Z}_5`: `Bhatt–Lurie, Remark 8.4.2, eq. (46)` (`supplement/bhatt-lurie.pdf#page=197`) and `Bhatt–Mathew, Theorems 1.8 & 5.1` (`supplement/bhatt-mathew.pdf#page=3`). Crucially, Thom `(2)` is applied **before** localizing at `\xi`, so localization is never commuted past `\operatorname{Tot}_b` (`brox/0045463c/research/independent/38-supported-map.md:71,77`).

2. **Exact diagonalization mechanism (`IR36 §4`, `brox/0045463c/research/independent/38-supported-map.md:90-127`):**
   - A hypothetical lift `\widetilde{f} \in \pi_0 \operatorname{Map}_X(K_X(D), L_X\{i+1\}[+3])` of `5^s f_\alpha` produces, by unit evaluation `\mathrm{ev}_{1_D}` + Thom `(2)`, ONE integral class `\beta \in H^1_{\mathrm{syn}}(C, \Lambda(i))` before cyclotomic base change or localization (`brox/0045463c/research/independent/38-supported-map.md:92-97`).
   - Over `B' = B \otimes_{\mathbb{Z}_5} \mathbb{Z}_5[\zeta_M]` after inverting `\xi`, both `C` and `D` split into `M` copies of `B'[1/5]` indexed by `z_l = r^v V_0 \zeta_M^l` (`l \bmod M`). Because `K_X(D)` is retained, `\widetilde{f}` can be evaluated on each generic idempotent `e_k` of `D`, yielding matrix components `\beta_{lk}` on branch `l` of `C` (`brox/0045463c/research/independent/38-supported-map.md:79-86,98`).
   - Pulling back along the formal test `w_l : Y_l = \operatorname{Spf} B'\langle u \rangle \to X`, `Z = z_l + 5^N u` (`N = v + 3`), gives the regular equation `t|_{Y_l} = 5^N M z_l^{M-1} u \prod_{j \neq l}(1 + \frac{5^N}{z_l - z_j} u)` (generically `u = 0` on branch `l`, retaining the full vertical factor). Proper base change on `K_X(D)` kills `e_k` for `k \neq l` after localization, while functoriality `w_l^* L_X -> L_{Y_l}` + Tor-independent Thom `(2)` detects `\beta_{lk}`, forcing `\beta_{lk} = 0` for all `l \neq k` (`brox/0045463c/research/independent/38-supported-map.md:100-116`).
   - Integrating on `e_k` then yields `\beta_{kk} = \sum_l \beta_{lk} = \operatorname{Tr}_D(5^s \alpha e_k) = 5^s \alpha_k`, and summing `\sum_k e_k = 1_D` forces `\beta` to agree with `5^s \alpha` **separately on every generic branch** (`brox/0045463c/research/independent/38-supported-map.md:118-125`).

3. **Branchwise contradiction (`IR35`, `brox/0045463c/research/independent/37-branch-periods.md:35-259`):**
   - Over the simultaneous splitting DVR `O` of `X^M - 5` and `X^M - u_i`, `Bhatt–Mathew, Theorems 1.8 & 4.15` (`supplement/bhatt-mathew.pdf#page=3`) gives injectivity of `H^1_{\mathrm{syn}}(O, \mathbb{Z}/M(j+1)) \hookrightarrow H^1_{\mathrm{et}}(L, \mathbb{Z}/M(j+1))` for `j = 1, 2` (degree `1 < j+1`, regular DVR `O`; no injectivity on singular `C` is used! `brox/0045463c/research/independent/37-branch-periods.md:87-94`).
   - Bounds on the different `d \in [n + 1 - 1/M,\, n + 1 + 1/20]` (`brox/0045463c/research/independent/37-branch-periods.md:66-83`) and the absolute Hodge projection (`Bhatt–Lurie`, Construction 5.5.3, Theorem 7.6.2, Remark 8.4.16) produce explicit branch coordinates `A_k = 5^s y^j k^j \frac{\zeta^k (z' + k z t_\zeta)}{1 - z \zeta^k} \pmod M` (`brox/0045463c/research/independent/37-branch-periods.md:127`) versus constrained raw-quotient frequencies `(10)` (`brox/0045463c/research/independent/37-branch-periods.md:149-156`).
   - Applying shift-difference polynomials `P(T)` (`T : k \mapsto k+1`, table `(12)`, `brox/0045463c/research/independent/37-branch-periods.md:164-235`) strictly separates `A_k` from all raw sequences, ruling out ANY `\beta \in H^1_{\mathrm{syn}}(C, \mathbb{Z}/M(j+1))` on:
     - `\ell = 1, v = 1, 2, j = 1, s = 0` at **every** `n \ge 1` (even over `O`);
     - Root channel `i = *`, `s = n - 1` (last nonzero power of `5`) at `(n, v, j) = (1, 1, 1), (2, 7, 1), (3, 31, 2)`, and all `M/5 \le v \le 7M/25` (`5 \nmid v, j = 2`) for `n \ge 4`—**including `RA192`'s full `c = 13` smoothed theta input** (`brox/0045463c/research/independent/37-branch-periods.md:37-51,237-257`);
     - Wide unsmoothed range `15 n^2/\epsilon \le v \le (9/20 - \epsilon)M` (`5 \nmid v, j = 2, s = n - 1`, `brox/0045463c/research/independent/37-branch-periods.md:52-57`).
   - **Consequence (`Theorem IR36.1`):** The cofiber class of `5^s f_\alpha` in `(1)` is nonzero for all listed rows, and a simultaneous scalar multiple of the fourth symmetric map over **all** moving contacts with individual proper sources retained forces `s = n` (the zero scalar in `\Lambda`, `brox/0045463c/research/independent/38-supported-map.md:45-47,127`).

4. **Persistence on overlapping product covers (`rounds/075/Cover.md`) and separate-generator charts (`rounds/076/Branches.md`):**
   - Allowing a finite family of overlapping one-generator Cartier products `C_b = \prod_{a \in S_b} (Z^M - a)` whose **sum** of integrated maps agrees on localized `e_k` STILL fails: uniform choice of `N` makes `5^N/(z - z') \in 5B'` across all distinct roots, collapsing every unmatched output root to `0` on `e_k` and producing a single integral class `\beta = \sum_b \beta_b|_C \in H^1_{\mathrm{syn}}(C, \Lambda(i))` contradicting `IR35.1` (`rounds/075/Cover.md:7-27`; algebraic collapse formalized in `formal/CoverTrace.lean`). For a two-generator separate chart `L_{\mathrm{sep}}` with intersection total fiber `Q = \operatorname{fib}(A \to B_1 \times_E B_2)`, exactness of `L_1 \oplus L_2 \to L_{\mathrm{sep}} \to Q[+1]` forces the image of `x` in `\pi_0 \operatorname{Map}_X(K_X(D), Q\{i+1\}[+4])` to have order `\ge 5^{n-s}` (exact order `5^{n-s}` if `5^{n-s} x = 0`, `rounds/075/Cover.md:35-54`; note that on the scalar unit `\mathbf{1}_X`, `rounds/076/Intersection.md:5-11` shows `\pi_0 \operatorname{Map}_X(\mathbf{1}_X, Q\{3\}[+4]) \cong \mu_M(R)` contains `1 + 5^5` of exact order `25` at `M = 25, v = 7`, ruling out a naive small-exponent shortcut on `Q`).
   - Even WITHOUT assuming `Q = 0` or splitting through `\bigoplus_a L(a)`, `rounds/076/Branches.md:5-22` uses the separate-generator projection
     $$L(S) \longrightarrow \operatorname{fib}(C(X; S - a) \to C(X; S)) \simeq C(C_a; (S - a)|_{C_a})(b - 1)[-2]$$
     together with `rounds/076/Residue.md:17-37` (which maps vertical log charts `C(C_a; S - a) -> C(C_a; 5) -> C(C_a; r)` where the weighted deformation `sx = r, ty = r^M` multiplies the boundary by `M = 0 \bmod M`, lifting the generic period to an ordinary integral class on `C_a`!). Retaining `K_X(D)` again forces branchwise agreement and contradicts `IR35.1`.
   - **Scope warning (`rounds/076/Residue.md:7,37`; `rounds/077/Charts.md:5-10`):** `Residue.md` relies on extending `GT37 (3)` / `A149`'s dyadic weighted deformation and `Park, Corollary 5.6` (`supplement/park-gysin.pdf#page=15`) to the five-adic saturated-root nerve, including compatibility of divided Frobenius and oriented boundary on the infinite root tower—explicitly flagged as conditional reconstruction inputs (`rounds/076/Status.md:5,11`; `rounds/077/Charts.md:10`).

---

### 5.4. Stage 3 — Disjoint Parallel Bottlenecks (`IR37` and `IR38`)

For complete coverage of `IR35–IR41`, we audit `IR37` and `IR38` and confirm they are **completely disjoint** from the `AP177–RA192` marked supported-comparison diagram:

- **`IR37` (`brox/1af32833/research/independent/39-weight-four.md:1-368`, `brox/1af32833/checkpoints/CP-IR37-weight-four.md:1-19`) — Bottleneck `BN-06`:**
  - Proves `\liminf_{X \to \infty} \#\{5 < p \le X : j^0_{p,4} \le 1\}/\pi(X) \ge \frac{2\eta}{33 \cdot 17} > \frac{1}{600}` (`\eta = 342907/725760`) for the unsmoothed weight-four cyclotomic uniformizer irregularity order `j^0_{p,4} = v_p(G_{p,4})` (`brox/1af32833/research/independent/39-weight-four.md:5-15,138-142,352-366`).
  - Inputs: `IR26`, `CB62b` (integral Coleman isomorphism), Bachmann/Matsusaka interval measure `\lambda` on `\mathbb{Z}_p^\times`, rational matrix pencil `M(T) = A + T C`, and Sylvester discriminant height.
  - **Relation to `AP177` / `RA192`:** **None.** Zero occurrences of `AP177`, `RA192`, `K_X(D)`, `L_X`, `A_X`, or `x = 215/96`. Operates on global unsmoothed `p`-adic Bernoulli/Coleman scalars across varying primes `p \to \infty`.

- **`IR38` (`brox/3c9706c2/research/independent/40-gaussian-lifts.md:1-231`, `brox/3c9706c2/checkpoints/CP-IR38-gaussian-lifts.md:1-21`) — Bottleneck `BN-07`:**
  - On the semistable rational Frey family `E : y^2 = x(x + L)(x - R)` (`L + R = H`) built from Gaussian integers `W = (A + iB)^2/2`, `Y + iX = W^r`, `L = X^2, R = Y^2, H = D^k` (`k = 2r`), constructs integral primitive lifts of the truncated ordinary Hodge extension `U_E` (`AHE1–2`, `AHE14`, `IR30`) achieving `L/H \to t_* \in (0, 1)`, `s(U_E) \le \log S_{\mathrm{lift}} \le -h/\Psi(h)` for any `\Psi(h) \to \infty`, `\max_p v_p(LRH)\log p / \log H \to 0`, fixed valuations `v_2 = 8, v_3 = v_5 = 2`, good reduction at fixed `p \ge 7`, and escape from every fixed algebraic curve `F(L/H, u/H) = 0` (`brox/3c9706c2/research/independent/40-gaussian-lifts.md:7-24,28-94,209-229`).
  - **Relation to `AP177` / `RA192`:** **None.** Lives entirely on the semistable Hodge-extension route `F0.7a-H / BN-07` (`AHE1–2` / `IR30`), with zero arrows to or from `AP177` or `RA192`.

---

### 5.5. Stage 4 — Forgetting Individual Inputs Into Integrated Scalars (`IR39`, `IR40`, `IR41`, `Marks`, `Partitions`)

Because `IR36` requires the proper source `K_X(D)` (`brox/0045463c/research/independent/38-supported-map.md:133`), `IR39–IR41` systematically follow the **lossy arrows `L1 -> L2 -> L3 -> L4`** to test what survives after discarding individual inputs:

1. **`IR39` (`brox/fc6a4e52/research/independent/41-prismatic-trace.md:1-193`) — Purely Local Trace Vanishing on Branch Sums (`L3c`):**
   - Works purely in ordinary absolute syntomic cohomology (`\mathbb{F}_p(i)` coefficients, `p \ge 5`, `2 \le i \le p`), independent of any logarithmic support comparison (`brox/fc6a4e52/research/independent/41-prismatic-trace.md:3,7-23`).
   - For `Q = O[Z]/(Z^p - z^p)` with `e = e(O/\mathbb{Q}_p)` divisible by `p`, `\operatorname{ord}(z) \ge i/p`, and `g_k : Q \to O` (`Z \mapsto z \zeta^k`), `Theorem IR39.1` proves that the **sum of branch pullbacks**
     $$H^1_{\mathrm{syn}}(Q, \mathbb{F}_p(i)) \xrightarrow{\sum_{k=0}^{p-1} g_k^*} H^1_{\mathrm{syn}}(O, \mathbb{F}_p(i)) \longrightarrow H^1_{\mathrm{syn}}(O_{L'}, \mathbb{F}_p(i))$$
     is **identically zero** (`brox/fc6a4e52/research/independent/41-prismatic-trace.md:14-23`).
   - **External theorem audit:** Uses `AKN` relative prismatic cohomology (`supplement/akn-relative.pdf#page=4`, Theorem 1.2(2),(3),(8)) and relative quotient presentations (`supplement/akn-truncated.pdf#page=22`, Construction 3.28 / Proposition 3.30; plus Lemma 4.14 / Proposition 4.24). Three bounded `\delta`-pairs `(A_Z, Q)`, `(A_{ZZ'}, Q)`, `(A_Y, O)` (`brox/fc6a4e52/research/independent/41-prismatic-trace.md:45-53`) capture agreement of an absolute class on the single overlap `f = Z' - Z`, forcing `T`-order bounds `\operatorname{ord}_T h_l \ge (i-1)e` (`1 \le l < p`) and strict `\operatorname{ord}_T h_1 > (i-1)e + \frac{ie}{p(p-1)}` (`brox/fc6a4e52/research/independent/41-prismatic-trace.md:128-131,153`; boundary triples `(2/5, 5/2, >11/10)` at `i=2` and `(1, 25/4, >17/4)` at `i=5` recorded in `brox/fc6a4e52/checkpoints/CP-IR39-prismatic-trace.md:9`). Summing over `k = 0, \dots, p-1` pushes every term strictly above the auxiliary weight cutoff `C = ipe/(p-1)` (including the `i = p` boundary via `\sum_k W^{pk} = (W^p - 1)^{p-1}`, `brox/fc6a4e52/research/independent/41-prismatic-trace.md:157-183`), and passing to the perfect `\delta`-ring `A_\infty = (\varinjlim_\varphi A_Y)^\wedge_p` returns to absolute syntomic cohomology of `O_{L'}` via `AKN Theorem 1.2(8)` (`brox/fc6a4e52/research/independent/41-prismatic-trace.md:185-191`).
   - **Input retention:** **FORGETS individual branches** (`brox/fc6a4e52/research/independent/41-prismatic-trace.md:3`), testing only the sum `\sum g_k^*`.

2. **`IR40` (`brox/a25cb8e3/research/independent/42-strict-traces.md:1-203`) — Single-Row Integrated Scalar Obstruction (`L1 + L2 + L3`):**
   - Explicitly drops `K_X(D)` (`brox/a25cb8e3/research/independent/42-strict-traces.md:3,67`: *"The individual original inputs in IR36 are no longer needed for these tests"*, obstructing *"even agreement after evaluation on the unit of the proper source and integration"*).
   - For a single row `C_M = O_n[Z]/(Z^M - p^v c)`, `D_M = O_n[V]/(V^M - c)` (`v \ge i`, `2 \le i \le p`), reduces mod `p`, applies the `AP164–166` unweighted finite-free monic transition `Z_M \mapsto Z_p = Z_M^{M/p}` (`brox/a25cb8e3/research/independent/42-strict-traces.md:82-84`), and invokes `IR39.1` over `L' = (\bigcup_{m \ge n} L_m(\pi_n^{1/p^m}))^\wedge` to kill **every** raw class in `H^1_{\mathrm{syn}}(C_M, \mathbb{Z}/M(i))`.
   - Meanwhile, the strict sum `\sum_{b \bmod M} [\zeta_M]_M^j b^j \cup K_M(1 - r_n^v V_n \zeta_M^b)` reduces to `[\zeta]_p^j \cup K_p(A_j(x))` with `A_j(x) = \prod_{b=0}^{p-1}(1 - x\zeta^b)^{b^j}` (`x = r_1^v V_1`), which `Theorem IR40.1` proves is **nonzero** over `L'` in **exact** four cases (`brox/a25cb8e3/research/independent/42-strict-traces.md:39-47,96-201`):
     - `2 \le i = v \le p - 2` (all units `c`);
     - `i = v = p - 1` iff `\mathrm{prim}(c)` (`c^{p-1} \not\equiv 1 \pmod{p^2}`, Artin–Hasse exponential test `(8)`, `brox/a25cb8e3/research/independent/42-strict-traces.md:140-167`);
     - `i = p - 1, v = p` (all `c`, unramified remainder `1 - \omega \lambda^p`, `brox/a25cb8e3/research/independent/42-strict-traces.md:138`);
     - `i = v = p` iff `\mathrm{prim}(c)` (`brox/a25cb8e3/research/independent/42-strict-traces.md:169-201`).
   - On AT-1 (`p = 5`, `u_d \equiv 23 \pmod{25}`, `u_d^4 \equiv 16 \not\equiv 1 \pmod{25}`), this gives nonzero integrated strict traces at `(d, \ell, v, j) \in \{(1,2,2,1), (1,3,3,2), (1,4,4,3), (2,1,2,1), (2,2,4,3), (5,1,5,3), (5,1,5,4)\}` (`brox/a25cb8e3/research/independent/42-strict-traces.md:50-65`).
   - **What `L1–L3` lose:** Unlike `IR35–36`, `IR40` cannot test contact-one `v = 1 < i = 2`, cannot see `5^s` higher-digit obstructions (`s \ge 1`), and discards `K_X(D)` and individual branches—retaining only the single row's integrated mod-`p` value over `L'`.

3. **`IR41` (`brox/31134a40/research/independent/43-marked-trace.md:1-99`) — Single Integrated Homogeneous Scalar Obstruction (`L4`):**
   - Combines **every** row of `RA192`'s `c = 13` smoothed theta product (both tails `a + 2Mm` and `2Mm - a`, both moving signs `\pm`, the isolated zero row `Z^M = -1`, all monomials, and `RA192 §3`'s integral reference cocycle—all monomials, `j=4` zero-row term, and the `RA192 §3` reference vanish over `L'`, `brox/31134a40/research/independent/43-marked-trace.md:47-91`) into the **single homogeneous marked linear combination**
     $$v = 96 g_a + 119 g_b - 215 g_c$$
     (`n_+, n_- \in \{96, 119\}`, `n_+ - n_- = \pm 23 \not\equiv 0 \pmod 5`, `AP19` inverse eigenvalue `\alpha = -24` on the sum-zero plane—`5`-integral with NO clearing factor of `5`! `brox/31134a40/research/independent/43-marked-trace.md:17-23,95`).
   - **Theorem IR41.1 (`brox/31134a40/research/independent/43-marked-trace.md:25-33,95`; signed mod-5 residues `3, 2, 1` for `n_+ = 96` in `brox/31134a40/checkpoints/CP-IR41-marked-trace.md:10-12`):** Under `IR36 §§2–3`, the single integrated mod-5 trace over `L'` takes the three nonzero values:
     - `(d, j) = (2, 1)`: `64(n_+ - n_-)\mathcal{D}_{2,1} \neq 0` (persisting even when **all positive supports of BOTH Frobenius endpoints** `w \ge 2` are combined into one coordinate with arbitrary raw corrections, since every positive row on either endpoint has `w \ge 2 = i` and the depth-5 endpoint has no monomial containing the depth-2 top! `brox/31134a40/research/independent/43-marked-trace.md:33,37-43`);
     - `(d, j) = (5, 3)`: `256(n_+ - n_-)\mathcal{D}_{5,3} \neq 0`;
     - `(d, j) = (5, 4)`: `128(n_+ - n_-)\mathcal{D}_{5,4} \neq 0`.
   - On any joint simultaneous lift admitting the forgetful square from the two-cup fiber to this underlying supported comparison, the connecting obstruction is already nonzero before choosing either cup path (`brox/31134a40/research/independent/43-marked-trace.md:97`).
   - **Input retention:** **FORGETS ALL INDIVIDUAL INPUTS** (`K_X(D)`, branches, individual rows, and for `(2,1)` even separate endpoint supports) into one integrated scalar modulo `5` (`brox/31134a40/research/independent/43-marked-trace.md:3`).

4. **Common Clearing (`L5`) and the Sharp Separation at `M = 25` (`Marks.md`, `Mark.md`, `Partitions.md`, `068/Trace.md`):**
   - Applying `AP70`'s common clearing `D_4^1 = 5` (needed for the sum line `\eta` where `\beta = 252/5`) replaces `v` (multiplier `-24`) by `v_{\mathrm{cleared}} = 5v` (multiplier `-120`, `rounds/061/Marks.md:11-27`). Modulo `5`, `IR41` gives `0` on `v_{\mathrm{cleared}}`, moving the first nonzero strict value to the **order-5 line modulo 25** (`rounds/061/Marks.md:28-34,50`; `rounds/074/Mark.md:19-21`).
   - On a **single** Cartier product of `\ge 2` higher-contact factors (or both opposite contact-1 roots `\pm t_*` plus any higher contact), `rounds/074/Sum.md:3-7` + `rounds/074/Trace.md:3-18` still force raw vanishing modulo `25`, obstructing even the cleared scalar (`rounds/074/Mark.md:9-15`).
   - **HOWEVER, once individual proper inputs `K_X(D)` are forgotten**, `rounds/075/Partitions.md:5-13` proves that a finite family of independent one-generator product blocks **attains** the cleared order-5 scalar line modulo `25` iff some block is: (i) a block with a single contact-1 parameter (`rounds/072/Hit.md:7-14`), (ii) the isolated opposite contact-1 pair `\pm 5u` (`rounds/073/Pair.md:5-14`), or (iii) a **singleton contact-2 parameter** (`rounds/068/Trace.md:3-7,35-43`, giving trace `-5u \neq 0 \bmod 25`). Moreover, `rounds/075/Partitions.md:15-19` proves no trace-preserving inverse map can go from the separate-generator chart to the single product chart for the two native contact-2 factors.
   - **Contrast with `IR36` / `Cover.md` / `Branches.md`:** On the **very same** singleton or separate-generator charts, requiring a morphism on the **proper source `K_X(D)`** STILL fails (`rounds/075/Cover.md:31-33,48-54`; `rounds/076/Branches.md:18-26`). Thus **retaining `K_X(D)` vs. forgetting it into integrated scalars is a mathematically strict separation** at `M = 25`.

---

### 5.6. Stage 5 — `RA192` Saturated Division-Row Mixing and Characteristic-Zero Lisse Reference

`RA192` (`brox/7e6ff83c/research/relative-addition-geometry/80-complete-theta-row-mixing-and-integral-reference.md:1-77`) sits on the **saturated** and **characteristic-zero lisse** sides of the diagram and cleanly splits into three regimes of input retention:

1. **`RA192 §1` (`brox/7e6ff83c/research/relative-addition-geometry/80-complete-theta-row-mixing-and-integral-reference.md:5-15`) — Saturated division-row maps (`A10`, RETAINS individual saturated inputs):**
   - For each of the three original endpoints `t = 5^d u` (`d = 1, 5, 2`) separately, on the common root-atlas refinement `(r')^{pM} = 5, r = (r')^p`, the `p` upstairs rows `a' = a + 2Mj` (`0 \le j < p`) over `Z^M = \varepsilon t^a` satisfy `(Z')^p = q^j Z`.
   - Passing to normalized unit frames `Z = r^{da} V`, `Z' = (r')^{da'} V'` turns this into a genuine finite-free monic degree-`p` morphism of **saturated** rows `D_{pM, a'} -> D_{M, a}` given by `V = (V')^p u^{-2j}`, preserving the reduced top label `2a' \equiv 2a \pmod M`, the fourth-power wrap `u^{8j}`, and the relative variation `u` (`brox/7e6ff83c/research/relative-addition-geometry/80-complete-theta-row-mixing-and-integral-reference.md:11-15`).
   - Crucially, **no raw algebra morphism** `C_{pM, a'} -> C_{M, a}` exists in general; `RA196` later constructs only a `B'`-linear coherent module trace `\mathrm{Tr}_j((Z')^{Pi}) = P q^{ji} Z^i` carrying `C_{\mathrm{high}}` into `C_{\mathrm{low}}` with `q`-wrap, whose induced map on `D/C` is pro-zero at fixed mod `p^n` while the exceptional `B/b` term is NOT pro-zero (`brox/65ef8d73/research/relative-addition-geometry/83-total-cartier-grade-and-raw-row-transfer.md:53-79`).

2. **`RA192 §2` (`brox/7e6ff83c/research/relative-addition-geometry/80-complete-theta-row-mixing-and-integral-reference.md:17-57`) — Complete `c = 13` smoothed norm identity (`A11`, MIXES rows on saturated diagram):**
   - Proves exact norm compatibility `\prod_{j=0}^{p-1} N(\theta_c(q, Z')) = \theta_c(q, Z)` for `\theta_c(q, z) = q^A (-z)^B g(q, z)^{c^2}/g(q, z^c)` (`A = (c^2-1)/12`, `B = (c-c^2)/2`, `H = (c-1)(p-1)/2`, `L = (c^2-1)(p-1)(2p-1)/12 - p(c-1)(p-1)/4`), with exact exponent cancellations `(p^2-1)A + Bp(p-1)/2 + L = 0`, `(p-1)B + cH = 0`, and `(p-1)B + H = -(p-1)(c-1)^2/2` even (`brox/7e6ff83c/research/relative-addition-geometry/80-complete-theta-row-mixing-and-integral-reference.md:19-49`; verified verbatim for `c = 13, p = 5` and general valid `(c, p)` in `studies/Source/Source.py`).
   - Using `AP165`'s scalar Kummer norm, `RA188`'s base root atlas for monomials, and `AP170/RA188`'s `p`-adic tail convergence, this produces a compatible inverse-limit **class** on the saturated root-action diagram (without uniqueness mod `\lim^1`), keeping the positive, isolated cyclotomic, and monomial components separated (`brox/7e6ff83c/research/relative-addition-geometry/80-complete-theta-row-mixing-and-integral-reference.md:53-55`).
   - **Unsupported bridge (`U5`):** `RA192 §2` explicitly states (`brox/7e6ff83c/research/relative-addition-geometry/80-complete-theta-row-mixing-and-integral-reference.md:55,77`) that this compatible saturated class is **not** identified with the independently given raw supported gauge or the two original marked cup homotopies, and still faces the `AP176–177` obstructions.

3. **`RA192 §3` (`brox/7e6ff83c/research/relative-addition-geometry/80-complete-theta-row-mixing-and-integral-reference.md:59-73`) — Characteristic-zero lisse reference (`A14`, FORGETS mixed-characteristic rows):**
   - On the algebraic parameter torus `\mathbb{G}_{m, \mathbb{Q}_5}` (`q = T^2`) with `V = \operatorname{Sym}^4 H(1)`, subtracting the coboundary of `v = (8/5) B^3 X` turns `AP42`'s rational reference cocycle `R(s)` (last coefficient `16 s^5 / 5`) into an **integral cocycle** `R_{\mathrm{int}}` (geometric last term `16(s^5 - s)/5 \in \mathbb{Z}_5`, arithmetic coboundary `(8/5)(\chi^4 - 1) B^3 X \in \mathbb{Z}_5`, `brox/7e6ff83c/research/relative-addition-geometry/80-complete-theta-row-mixing-and-integral-reference.md:61-69`).
   - Proving `H^0(\mathbb{G}_m, V/5) = 0` makes `H^1(\mathbb{G}_m, V)` **torsion-free**, forcing the compatible lisse monomial sum to equal `b_4 r_i R_{\mathrm{int}}` integrally on `\mathbb{G}_m` and on `RA179`'s formal lisse tube—even at the exceptional prime `p = k + 1 = 5` (`brox/7e6ff83c/research/relative-addition-geometry/80-complete-theta-row-mixing-and-integral-reference.md:71-73`).
   - **Explicit boundary (`brox/7e6ff83c/research/relative-addition-geometry/80-complete-theta-row-mixing-and-integral-reference.md:73`):** *"RA179 factors the lisse diagram, including its already specified coherences, but does not lift this equality or the compatible row sums to the unknown original raw mixed-characteristic integral support. The missing integral mapping-complex comparison of RA191 remains necessary."* Moreover, specialized local `H^1` can have torsion and is not declared torsion-free by this argument (`brox/7e6ff83c/research/relative-addition-geometry/80-complete-theta-row-mixing-and-integral-reference.md:73`).

---

## 6. Classification Table: Which Marked Constructions Retain Individual Inputs vs. Forget Them

| Construction | Primary Source (`file:line`) | Individual Row `D`? | Proper Source `K_X(D)`? | Individual Branches `k`? | Multiplicity / Raw Log `L_X`? | Verdict / Obstruction Status |
|---|---|---|---|---|---|---|
| **`AP166 / AP171`** (saturated row cup `\alpha_j`) | `brox/d7b5a1c8/research/additive-period-geometry/100-finite-power-row-gauge-transfer.md:39-47`; `brox/d7b5a1c8/research/additive-period-geometry/105-five-finite-gauge-and-exterior-defect.md:16-27` | **RETAINS** | **RETAINS** (`\cup \alpha_j`) | **RETAINS** | Saturated only (raw `C -> D` obstructed by `AP171/176`) | Constructed on `D`; raw descent obstructed |
| **`AP177 §§1–3`** (blowup ordinary support `f_\alpha`) | `brox/d7b5a1c8/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md:27-54` | **RETAINS** | **RETAINS** (`K_X(D) -> A_X`) | **RETAINS** | **FORGETS** (`A_X` sees only `|C|`; `h^*C = D+ME` lost) | Constructed into `A_X`; lift `U1` to `L_X` **unsupported** |
| **`AP181 / AKS38 / AKS40`** (blowup chart `S -> T`) | `brox/d7b5a1c8/research/additive-period-geometry/114-total-cartier-log-support-correction.md:25-55`; `brox/main/research/grh-comparison/105-total-cartier-base-linear-and-multiplicative-correction.md:7-58`; `brox/main/research/grh-comparison/109-ordinary-conductor-and-thick-exceptional-kummer.md:23-33` | **RETAINS** | N/A (coherent / fppf chart) | N/A | **RETAINS** `b^M f` (exposes `p^v`, `h_{\mathrm{exc}}`, `\operatorname{ord}\kappa_M(U)=M`) | `B`-lin `s` constructed; `A`-lin & mult. **obstructed** |
| **`AP190–193 / RA195`** (toric log mod `Y` / global 1st grade) | `brox/3a87dff6/research/additive-period-geometry/123-full-total-cartier-logarithmic-modification.md:11-61`; `brox/65ef8d73/research/relative-addition-geometry/83-total-cartier-grade-and-raw-row-transfer.md:13-49` | **RETAINS** | N/A (scalar rel. prism) | N/A | **RETAINS** `t = cf` (`Y = S \cup_J \mathbb{P}^1_{A/c}`) | Scalar equivalence on fixed logged base; `f_\alpha` lift **unsupported** |
| **`IR36`** (proper-source lift obstruction) | `brox/0045463c/research/independent/38-supported-map.md:28-49,92-127` | **RETAINS** | **RETAINS** (`e_k` tests `Y_l`) | **RETAINS** (forces `\beta_{lk}=0`) | Tests raw single-gen `L_X` | **Obstructs** `U1` (cond. on `IR36 §§2–3`) |
| **`IR35`** (generic branch period obstruction) | `brox/0045463c/research/independent/37-branch-periods.md:35-59,237-257` | **RETAINS** (incl. `RA192` smoothed) | Fed by `IR36` | **RETAINS** (shift poly `P(T)`) | Tests raw `H^1_{\mathrm{syn}}(C, \Lambda(j+1))` | **Obstructs** branchwise `\beta` (incl. `s = n - 1`) |
| **`rounds/075/Cover.md`** (overlapping product covers) | `rounds/075/Cover.md:7-27,35-54` | **RETAINS** | **RETAINS** (`e_k` tests) | **RETAINS** | Tests `\bigoplus_b L_{C_b}` & `L_{\mathrm{sep}}` (`Q` bound `\ge 5^{n-s}`) | **Obstructs** `U2` (cond. on `IR36 §§2–3`) |
| **`rounds/076/Branches.md`** (separate-generator `L(S)`) | `rounds/076/Branches.md:3-26`; `rounds/076/Residue.md:7-37` | **RETAINS** | **RETAINS** (`e_k` tests) | **RETAINS** | Tests `L(S)` with arbitrary `Q` | **Obstructs** `U3` (cond. on `Residue.md` weighted step) |
| **`RA192 §1`** (saturated division maps `\mu_j`) | `brox/7e6ff83c/research/relative-addition-geometry/80-complete-theta-row-mixing-and-integral-reference.md:5-15` | **RETAINS** | Saturated `D_{pM,a'} \to D_{M,a}` | **RETAINS** | Saturated only (no raw `C` map; `RA196` linear trace only) | Constructed on saturated unit-root diagram |
| **`RA192 §2`** (`c=13` smoothed norm & `\varprojlim` class) | `brox/7e6ff83c/research/relative-addition-geometry/80-complete-theta-row-mixing-and-integral-reference.md:17-57` | **MIXES** `p` upstairs rows into `a` | **FORGETS** into compatible class | **MIXES** via norm | Saturated only (`U5` to raw support **unsupported**) | Constructed on saturated diagram; `U5` **unsupported** |
| **`RA192 §3`** (char-0 lisse reference `R_{\mathrm{int}}`) | `brox/7e6ff83c/research/relative-addition-geometry/80-complete-theta-row-mixing-and-integral-reference.md:59-73` | **FORGETS** | **FORGETS** | **FORGETS** | **FORGETS** mixed-char support (`\mathbb{G}_{m,\mathbb{Q}_5}` only) | Constructed on lisse torus/tube; raw lift **unsupported** |
| **`IR39`** (local prismatic branch-sum vanishing) | `brox/fc6a4e52/research/independent/41-prismatic-trace.md:3,14-23` | Single mod-`p` `Q` | **FORGETS** | **FORGETS** (only `\sum g_k^*`) | Pure absolute `H^1_{\mathrm{syn}}(Q, \mathbb{F}_p(i))` | Local theorem: raw sum `\to 0` over `O_{L'}` (`v \ge i`) |
| **`IR40`** (single-row integrated scalar obstruction) | `brox/a25cb8e3/research/independent/42-strict-traces.md:3,30-67` | **RETAINS** row `(d,\ell,\varepsilon)` | **FORGETS** (`\mathrm{ev}_{1_D}`) | **FORGETS** (`\mathrm{Tr}` + `Z_M \mapsto Z_p`) | Tests raw `C_M` mod `p` | **Obstructs** integrated scalar for 4 cases of `IR40.1` |
| **`IR41`** (smoothed homogeneous mark scalar) | `brox/31134a40/research/independent/43-marked-trace.md:3,17-33,95-97` | **FORGETS** (sums all `RA192` rows) | **FORGETS** | **FORGETS** | Tests combined positive supports `w \ge 2` mod `5` | **Obstructs** single scalar `(2,1), (5,3), (5,4)` mod `5` |
| **`Marks.md` / `Mark.md` / `Partitions.md`** (cleared `5v` mod `25`) | `rounds/061/Marks.md:14-27`; `rounds/074/Mark.md:19-27`; `rounds/075/Partitions.md:3-21` | **FORGETS** | **FORGETS** completely | **FORGETS** | Joint products obstructed; singleton contact-2 / `\pm t_*` pair **PASS** scalar! | **Strict separation** between scalar witness & `K_X(D)` map |
| **`IR37`** (`BN-06`, weight-4 prime order) | `brox/1af32833/research/independent/39-weight-four.md:1-15` | **DISJOINT** | **DISJOINT** | **DISJOINT** | **DISJOINT** | Parallel bottleneck (`j^0_{p,4} \le 1` density `> 1/600`) |
| **`IR38`** (`BN-07`, Gaussian Hodge lifts) | `brox/3c9706c2/research/independent/40-gaussian-lifts.md:1-24` | **DISJOINT** | **DISJOINT** | **DISJOINT** | **DISJOINT** | Parallel bottleneck (Frey `s(U_E) \le -h/\Psi(h)`) |

---

## 7. Non-Circularity and Anti-Extrapolation Checks

1. **No circular use of target inequalities:** None of `AP177`, `IR35–41`, `RA192`, `Cover.md`, or `Branches.md` assumes `abc`, Szpiro, Vojta, `GP`, or any uniform height/degree lower bound; all obstructions are local `5`-adic cohomological or algebraic incompatibilities (`brox/main/MASTER_PLAN.md:7-24,97`; `brox/0045463c/research/independent/38-supported-map.md:133`; `brox/31134a40/research/independent/43-marked-trace.md:97`).
2. **No inference from finite samples:** Every quantitative identity replayed in `studies/Source/Source.py` (AT-1 units mod `125`, `AP176` Bockstein coefficient `-384 \equiv 1 \pmod 5`, `AKS38` exponents `h_{\mathrm{exc}}`, `RA191` conductor exponents, `RA192` norm cancellation and coboundary integrality, `IR41` mark coefficients and eigenvalues, `Intersection.md` order-25 element `1 + 5^5 \bmod 5^7`, and two explicit failing negative controls) checks exact algebraic formulas; it does **not** claim to compute prismatic stacks or prove unconditional `P0` exit (`rounds/077/P0.md:3,21,28`).
3. **Explicit isolation of conditional geometric inputs:** Every obstruction in `IR36`, `IR40`, `IR41`, `Cover.md`, and `Branches.md` is conditional on the stated scalar Thom/orientation/trace/localization hypotheses (`IR36 §§2–3`, `rounds/074/Sources.md:5-10`, `rounds/076/Residue.md:7,37`, `rounds/077/Charts.md:5-10`), whereas the algebraic branch-period contradiction `IR35`, local mod-`p` trace vanishing `IR39`, `AKS38/40`, `AP176/181`, and `RA191/192` are local algebraic/prismatic proofs on their stated explicit rings.
