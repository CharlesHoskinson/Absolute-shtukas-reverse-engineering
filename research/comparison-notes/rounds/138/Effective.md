# Can the exceptional cut be found effectively?

[Guide](Studies.md) · [Finite examples](Effective.py)

The printed cutoff fails in a diagonal model. Even with the correction, termination depends on the external certificates.

**Verdict:** `unsupported` (first unsupported step identified with exact small countermodel in Axiom 3 at `IR79a §4:139`, plus uncertified external soundness axioms `[ACH]`/`[W]`/`[V]`; conditional internal chain verified after explicit repair)

---

## 1. Exact Target and Proof-Search Definitions

Theorem IR79.1 ([`brox/328e4725/research/independent/81-effective-degree.md:5-23`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/328e472550620b4750ca10b53ce7845e4556503f/research/independent/81-effective-degree.md#L5-L23)) proposes a computable proper closed cut $Z \subset X$ over a number field $K$ (containing $D$) and positive integers $b, C$ such that simultaneously for every finite extension $F/K$ (not required to be minimal) and every $x \in (X \setminus Z)(F)$,
$$
 h_{K_X+D}(x) \le N_S^{(1)}(D, x; F) + \epsilon h_A(x) + C E_F \exp\!\left(\frac{R}{L_{j_*}(R)^{1/b}}\right),
 \tag{IR79-(1)}
$$
where $d = [F:\mathbf Q]$, $R = 1 + \log(2d)$, $\delta_F = d^{-1}\log|\operatorname{disc} F|$, $E_F = R + \delta_F$, $L_0(R) = R$, $L_{j+1}(R) = 1 + \log(2 + L_j(R))$, and $j_* = 2n - 1$ for $n = \dim X > 0$.

The algorithm enumerates candidate triples $(Z, b, C)$ (a polynomial over $K$ plus an algebraic point off $Z \cup D$ certifying properness by finite arithmetic) in parallel with formal proofs of the success formula $\Phi(Z, b, C)$ in the recursive theory
$$
 T = \mathrm{ZFC}_{\Sigma_{1000}} + \{\text{Ax1}, \text{Ax2}, \text{Ax3}\}
$$
specified in [`brox/328e4725/research/independent/81a-transfer-models.md:9-15`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/328e472550620b4750ca10b53ce7845e4556503f/research/independent/81a-transfer-models.md#L9-L15):
- **Ax1** (`81a-transfer-models.md:24-70`, `(A1)`): numerical matrix exclusion over totally imaginary number fields with explicit rational thresholds ($R_* \ge \max(10^6, \lambda^{-1}, \beta^{-1}, \zeta^{-1}, \kappa, C_{\rm mask}, C_{\rm dim})$, $B > R_*^{1000}$, $n \ge B$, $X = nB$, $H_{\rm obs} > e^{10000 X}$, $T \ge H_{\rm obs}$, $h = T H_{\rm obs}$, $\log(rD) \le e^{-500X} h$).
- **Ax2** (`81a-transfer-models.md:12, 72-80`): finite sign/polarization, packet/line interpolation, Witt substitution and derivative-ideal identities at arbitrarily large primes $p$ (from external `[W]`/`[V]`), plus the degree-8 contact-lift assertions (5)–(6) of `IR48` ([`brox/aeaa8ada/research/independent/50-one-coordinate.md:123-144`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/aeaa8adaf8cea8226fbe034f2c54dbaf928321c6/research/independent/50-one-coordinate.md#L123-L144)).
- **Ax3** (`81a-transfer-models.md:81-174`, `(A2)`): geometric witness implication for a smooth projective geometrically integral rational variety $X$ over a number field with supplied finite presentation, flag, hyperplane-cut tree, partial resolutions, and rational tests `(A2)` and line `139`, concluding existence of `IR78 §1` polynomials $P_\alpha$ at sufficiently large completely split primes $p$ with ambient jet agreement through weight $(2ms + 2) P$.

Soundness of any halted output $(Z, b, C)$ is argued via Lévy reflection to a limit rank $V_\lambda \models T$ using a $\Sigma_{1000}$ partial satisfaction predicate (`81a-transfer-models.md:22`; cf. `supplement/vojta-2026.pdf` pp. 9–11).

---

## 2. First Unsupported Step and Exact Countermodel (`IR79a §4:139` vs `143, 163`)

### 2.1 Exact Statement of the Defect

In Axiom 3 ([`brox/328e4725/research/independent/81a-transfer-models.md:102, 132-143, 163`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/328e472550620b4750ca10b53ce7845e4556503f/research/independent/81a-transfer-models.md#L102)):
- Set $P = p^l$ ($l = s - 1$), $D = AP$, $L = \ell_0 A$, and $\omega \in \mathbf Q_{>0}$ with $A\omega \in \mathbf Z$.
- Line `139` imposes the numerical hypothesis
  $$
   4\omega A \ge 2ms + 2, \qquad \min(b_Y, b_Z) \ge s(2ms + 1).
  $$
- Line `143` states the **Conclusion of the geometric sentence**: the polynomials $P_\alpha$ of `IR78 §1` ([`brox/5dc7ad00/research/independent/80-single-point.md:29-40`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/5dc7ad00d2122a9989ff25a9ff1aa8873395c042/research/independent/80-single-point.md#L29-L40)) exist with ambient jet **agreement through weight $(2ms + 2) P$**.
- Line `163` states the verification via `[V]` Appendix B (`supplement/vojta-2026.pdf` pp. 103–104):
  > *"In the truncation of the retraction in Appendix B use $T_0 = T = A$ and cutoff $2\omega D$. The base factors start with exponent $(\ell_0 + 6\omega) D$ and retain at least $(\ell_0 + 4\omega) D$. ... Agreement holds through $2\omega D$ by the truncation argument."*

**Failure:** The truncation cutoff is $2\omega D = 2\omega A P$, NOT $4\omega A P$. While the retained base-factor exponent $(\ell_0 + 4\omega) D = (L + 4\omega A) P$ satisfies `IR78 §1` (1) (`80-single-point.md:35-36`, requiring $(L + 2ms + 1) P$) whenever $4\omega A \ge 2ms + 2$, the ambient jet agreement weight proved by line `163` is only $2\omega D = 2\omega A P$. On the entire nonempty parameter band
$$
 2ms + 2 \le 4\omega A < 4ms + 4 \qquad (A\omega \in \mathbf Z),
$$
the hypothesis of Axiom 3 (`81a-transfer-models.md:139`) **passes**, while the Appendix B truncation cutoff satisfies $2\omega A P < (2ms + 2) P$. Taking the minimal integer $A\omega = \lceil (2ms+2)/4 \rceil$, for **every** $m \ge 1, s \ge 2$ one has
$$
 4\omega A \ge 2ms + 2 \quad \text{yet} \quad 2\omega A < 2ms + 1 = j_* < 2ms + 2,
$$
where $j_* = 2ms + 1$ is the derivative weight required in `IR78 §3` (`80-single-point.md:157-163`) so that $f_{\alpha,\beta} = (\partial^{[\beta]} P_\alpha)(Y, Z)$ remain congruent through weight $P/2$.

### 2.2 Explicit Small Exact $W_2(\mathbf F_p)$ Countermodel

Take $m = 1$, $s = 2$ ($j_* = 5$, required agreement weight $6P$), $p \in \{3, 5\}$ ($P = p$), $A = 4$, $\omega = 1/2$ ($A\omega = 2 \in \mathbf Z$). Then $4\omega A = 8 \ge 6$ passes `81a-transfer-models.md:139`, while the retraction cutoff is $2\omega D = 4P < 5P = j_* P < 6P$.

Work in $W_2^2$ over $\mathbf F_p$ with ambient Witt coordinates $\xi = (X, Y)$, cone $C = \{Y = X\}$, retraction $r(X, Y) = (X, X)$, and retraction correction $\Gamma(\xi) = r(\xi) -_{W_2} \xi = (0, X -_{W_2} Y)$. At cone point $w = ((1,0), (1,0))$ plus transverse Witt increment $(0; \eta_0, \eta_1)$ ($\mathrm{wt}(\eta_0) = 1$, $\mathrm{wt}(\eta_1) = P$), we have $Y -_{W_2} X = (\eta_0, \eta_1)$ and $\Gamma_Y(w + \eta) = (-\eta_0, -\eta_1)$ (exact for odd $p$). Take two cone lifts differing by either the base-slot polynomial $F_{\rm base}(\xi) = Y_0 (Y_0 - X_0)^{4P+1}$ or the genuine slot-1 Witt polynomial $F_{\rm witt}(\xi) = Y_0 ((Y -_{W_2} X)_1)^4 (Y_0 - X_0)$ (both vanishing identically on $W_2(C)$, and preserving divisibility when multiplied by $(X_0 Y_0)^{(\ell_0+6\omega)D}$). Expanding in an independent Witt increment $\Delta = (\delta_0, \delta_1)$, truncating at $\Delta$-weight $\le 2\omega D = 4P$, and substituting $\Delta = \Gamma(\xi)$:
1. Both retracted lifts agree identically through ambient weight $4P = 2\omega D$.
2. Both strictly **disagree** at exact ambient weight $4P + 1 \le 5P = j_* P < 6P$ (verified over $p = 3$ at weight $13 \le 15 < 18$ and $p = 5$ at weight $21 \le 25 < 30$ in `Effective.py`, Group 1 and NC-1).
3. An invariant derivative $\partial^{[\beta]}$ of weight $4P + 1 \le j_* P$ yields unequal target values $f_{1,\beta}(w) \ne f_{2,\beta}(w)$, falsifying `IR78 §3:163`.

**Impact and repair:** Because Axiom 3 is adjoined directly to the proof-search theory $T$, an unsound implication inside Axiom 3 breaks the Lévy reflection soundness proof (`81a-transfer-models.md:22`), and an inconsistent $T$ causes proof search to halt spuriously on false candidates. **Repair:** strengthen `81a-transfer-models.md:139` to $2\omega A \ge 2ms + 2$ (equivalently $4\omega A \ge 4ms + 4$). Then `IR79a §4:173` still terminates (since $A$ is chosen arbitrarily large after fixing $\omega$), and our countermodel agrees identically through weight $6P$ (`Effective.py`, Group 1).

---

## 3. Audit of Termination, Soundness, Quantifier Order, Point-Field Dependence, and Oracle Inputs

### 3.1 Termination and Soundness of Proof Search (`IR79 §1`, `IR79a §1`)
- **Finite-list combination (`81-effective-degree.md:43-47`):** Because $X$ is integral over characteristic-0 $K$, the product of finitely many proper cut polynomials $f_1 \cdots f_m$ remains nonzero and admits an algebraic witness point off $\bigcup Z_i \cup D$. Because $R = 1 + \log(2d) > 1$ forces $L_{j_*}(R) > 1$, the exponent $R / L_{j_*}(R)^{1/b}$ is strictly increasing in $b \in \mathbf Z_{\ge 1}$ (`Effective.py` Group 3: 112 exact rational checks; NC-5 shows failure when $L < 1$). Thus failure for $(\bigcup Z_i, \max b_i, \max C_i)$ supplies a common witness to failure of the finite list, so non-termination + completeness + compactness + countable saturation yields one model $M \models T$ with a single witness $(F, x)$.
- **No circular use of target:** Neither `IR79`, `IR79a`, `IR79b`, `IR78`, nor `IR77-U` assumes any final Vojta, abc, or P0 inequality as a premise (`81-effective-degree.md:33`, `81a-transfer-models.md:5`, `79a-uniform-transport.md:5`).
- **Uncertified external soundness boundary (non-circular oracle gap):** Reflection soundness (`81a-transfer-models.md:22`) requires the **actual truth in $\mathbf V$** of all three added axioms:
  1. Ax1 (`81a-transfer-models.md:24-70`) depends on `[ACH]` Thm A.1(1)–(3) and `[W]` Thm 9.1, Prop 9.3, Prop 9.4, Prop 10.1, Cor 10.3 (`supplement/abc-2026.pdf` pp. 41–49), plus `[V]` §§5.1–5.5 (`supplement/vojta-2026.pdf` pp. 27–36). As documented in [`brox/1c52b099/checkpoints/CP-IR51/vojta/README.md:3`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/1c52b0995273689db8e970bd763a5becdc761f72/checkpoints/CP-IR51/vojta/README.md#L3), `[ACH]` Thm A.1(1)–(3) has not been independently audited.
  2. Ax2 (`81a-transfer-models.md:72-80`) depends on `[W]` §§5–7 and `[V]` §§4.2–4.3, §6, §12 (plus `IR48.2`).
  3. Ax3 (`81a-transfer-models.md:81-174`) depends on `[V]` Prop 13.3, §12, and Appendix B (`supplement/vojta-2026.pdf` pp. 101–105), modulo the §2 repair.
  In addition, `81a-transfer-models.md:19` informally asserts without formalization that all internal nonstandard-dimension geometry-of-numbers and Schur split-prime proofs fit inside $\mathrm{ZFC}_{\Sigma_{1000}}$ (see also [`brox/1c52b099/checkpoints/CP-IR51/vojta/02-geometry.md:7`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/1c52b0995273689db8e970bd763a5becdc761f72/checkpoints/CP-IR51/vojta/02-geometry.md#L7)). No running-time bound or explicit bound on $\deg Z, b, C$ is obtained (`81-effective-degree.md:3`, `CP-IR79-effective-degree.md:12`).

### 3.2 Quantifier Order and Small Falsifying Models
We explicitly distinguish valid vs invalid quantifier moves (verified in `Effective.py`, Group 2 and NC-2, NC-3):
1. **$\forall d\ \exists Z_d \not\Rightarrow \exists Z\ \forall d$ (Group 2a, NC-2):** On $\mathbf P^1$, the points $x_k = 2^{1/k}$ ($k = 1, \dots, D_0 + 1$) satisfy $2^{k+1} > 2^k \implies x_k > x_{k+1}$, so for every $d$ the locus $Z_d = \bigcup_{k=1}^d V(X^k - 2)$ is finite/proper, yet no single proper cut of fixed degree $D_0$ contains $\bigcup_{d \ge 1} Z_d$. This explains why bounded-degree `[V]` Thm A cannot yield a single cut $Z$.
2. **Existential height thresholds fail at nonstandard $(B, n)$ (Group 2b):** If an obstruction axiom asserts only $\forall n\ \exists H_0(n)\ \forall H \ge H_0(n)$ (e.g. $H_0(n) = 2^{2^n}$), then choosing $n_H$ minimal with $2^{2^{n_H}} > H$ satisfies $n_H \to \infty$ while $H < H_0(n_H)$ for every $H \ge 4$. Hence `IR79a §2` (A1) genuinely requires explicit rational thresholds ($H_{\rm obs} > e^{10000 X}$) rather than existential ones (`81a-transfer-models.md:3`; `supplement/vojta-2026.pdf` p. 10).
3. **Single height threshold $A_+ = A_-$ fails `IR78` (2) + (4) simultaneously (Group 2c, NC-3):** `IR78` (4) (`80-single-point.md:80-84`) charges $H_{\rm ch} = o(H/A_+)$ into helper houses, requiring $K^2 H_{\rm ch} \le e^{-150 X} H_{\rm obs}$ (`81b-simulation-scales.md:93, 106`), while `IR78` (2) with $\sigma = U^{-2}$ requires $\sigma H = o(H/A_-)$ with $U = u + \lceil A_- \rceil$. Since $B = U^{10010(W_0+s+1)} \ge U^{70070}$ and $X = nB \ge B \cdot 2^{4B^3}$, setting $A_+ = A_- \le U$ makes $e^{150 X} \gg B > A_+$ strictly for all $s \ge 2, U \ge 2$, falsifying single-threshold substitution (`CP-IR78-single-point.md:20`).
4. **Last-prime quantifier order (`81a-transfer-models.md:79`, `81b-simulation-scales.md:235-237`):** All parameters $J, u, B, K, Q, n, X, H_{\rm obs}$, apertures $\alpha$, list lengths $D$, and finally $T$ are fixed internally **before** the certificate prime $p$. Because `IR79a §2:44` quantifies "at arbitrarily large split $p$" ($\forall p_0\ \exists p > p_0$), internal prime thresholds from Ax2 and Ax3 have an internal maximum $P_{\max} \in \omega^M$, surpassed via Schur's theorem on the Galois closure of $J'(i)$, with no uniform residue convergence rate needed across fields. Simulation primes $\ell$, by contrast, lie in the bounded window $[e^{-400X} H_{\rm obs}, e^{-399X} H_{\rm obs}]$ and are counted explicitly by Chebyshev (`81b-simulation-scales.md:98-104`).

### 3.3 Hidden Dependence on Point Fields and Conditional Verification of Remaining Steps
Subject to the §2 repair (`2\omega A >= 2ms + 2`) and the named external axioms Ax1–Ax3, we audited the remaining chain for hidden dependence on $d = [F:\mathbf Q]$, $\delta_F$, or nonminimal $F/K(x)$:
- **Nonminimal $F$ (`81-effective-degree.md:45, 105-109`):** Defining $k_i = \{a \in F : h(a) = o(H/A_i)\}$ inside $F$ (not $K(x)$) keeps $y \in Y(F)$, $r_0 \ge 1$ (standard-degree algebraic coordinates over $k_0$ would force $H = o(H)$), relative algebraic closedness of $k_+$ in $F$, and exact alignment with $N_S^{(1)}(D, x; F)$.
- **Scale ladder and pigeonhole (`81-effective-degree.md:74-109`, `81b-simulation-scales.md:7-17`):** Both unlimited-$R$ ($R' = R$) and bounded-$R$ ($R' = \sqrt{\log(H/E_F)}$) cases satisfy (3) and `(B1)` on every adjacent equal-trdeg interval $r_i = r_{i+1}$ (15521 chains checked for $n = 1..8$ in Group 3), costing $j_* = 2n - 1$ iterated logs.
- **Matrix exclusion (A1) (`81a-transfer-models.md:24-70`):** All numerical inequalities ($c_0^{-1} \le R_*^3$, $t^{-1} \le R_*^5$, $e_{\rm gap}^{-1} \le R_*^{11}$, $L_c \le R_*^3$, and lines `56-58`) verified in exact `Fraction` arithmetic over 48 extremal/interior configurations (Group 4). Note that `IR79a §2:42, 66-68` replaces `[V]`'s $\log(r), \log(D) \le H$ with $\log(rD) \le e^{-500X} h$, satisfied by choosing $T$ last (`81b-simulation-scales.md:235`).
- **Cohomology `(A2) => (A3)` and `IR48.2` (`81a-transfer-models.md:94-130, 175-188`, `50-one-coordinate.md:148-163`):** Exponential-moment bound $-x - \log(1-x) \le 2x^2$ (21 exact checks), simplex cell volumes (36 exact checks), $g, g'$ bounds (328 exact checks), and `IR48.2`'s dyadic partition $\frac{61}{384} D + \frac{t}{3} - 2 > 2$ for $D, t \ge 128$ (12 exact checks) all verify (Group 5).
- **`IR78` core algebra & `IR79b` variable-tolerance transport (`80-single-point.md:91-361`, `81b-simulation-scales.md:58-237`):** Trace-dual Minkowski transference using last $d$ minima ($\lambda_{D-d+1} \le D^N t e^{-6\sigma H}$, NC-6 confirms necessity of $e^{-\delta_F}$), combining rows $g_Y = U_Y Y$ without $|Y_1|$ lower bounds, Witt clearing $r \mid [r_0]^s$ (3 symbolic $W_2(\mathbf F_p(r_0)[r_1])$ checks in Group 6; NC-4 refutes $[r_0]^{s-1}$), product formula with nonprimitive content (16 checks), $K$-independent $\deg A_\beta \le KMP + O(P)$, and factorial-denominator unit checks $b_{\rm int} < \ell$ at all simulation primes all verify cleanly.
- **Logarithmic descent (`81-effective-degree.md:111-218`, `51-jacobian-minors.md:146-176`):** Retaining the full local minimum in $h_{B'}$ at bad places of $k_+$, degree-8 extension $J/F$ with $k_\pm^J / k_\pm$ algebraic of degree $\le 8$, saturation perturbation $z$ costing $(2m_0+2)\eta H$, weak toroidalization preserving $k_+$-rationality of $T$, and the exterior-quotient projection of $0 \to \Omega^1_{k'/K}\otimes \mathcal O_{V_0} \to \Omega^1_{V_0/K}(\log B_0) \to \Omega^1_{V_0/k'}(\log B_0) \to 0$ for $r < n$ are conditionally sound.
- **Polylogarithmic / P0 obstruction (`79b-transport-review.md:75-88`, `CP-IR79-effective-degree.md:40`, `BOTTLENECKS.md:213-230`, `MASTER_PLAN.md:7-24, 97`):** R77-C proves $\inf_{u \ge u_0} \log(v e^{C_5 X(u)}) \gg R / L_1(R)^{1/(2s-2)}$ within the current transport template (Group 6c: 12 exact checks), ruling out polylogarithmic field error by parameter tuning alone; BN-02, BN-11, and the P0 exit gate (`MASTER_PLAN.md:97`) remain open.

---

## 4. CP-S05 Upstream Delta (`brox/f43f023d`)

Inspecting [`brox/f43f023d/checkpoints/CP-S05-IR77-79-reviewed-transfer.md:1-30`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/checkpoints/CP-S05-IR77-79-reviewed-transfer.md#L1-L30), [`brox/f43f023d/research/independent/81c-review-and-refinements.md:1-142`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/research/independent/81c-review-and-refinements.md#L1-L142), and [`brox/f43f023d/research/independent/81a-transfer-models.md:110-175`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/research/independent/81a-transfer-models.md#L110-L175):
- **No material change to the `unsupported` verdict.** Crucially, CP-S05 **did not detect or repair** the Axiom 3 factor-of-2 cutoff defect: [`brox/f43f023d/research/independent/81a-transfer-models.md:139`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/research/independent/81a-transfer-models.md#L139) still writes `$4\omega A \ge 2ms + 2$`, line `143` still claims agreement through weight `$(2ms+2)P$`, and line `163` still uses truncation cutoff `$2\omega D$`, leaving our §2 countermodel completely intact.
- **Refinements and narrowed points under CP-S05:**
  - `R79-B` (`81c-review-and-refinements.md:102-112`) narrows the fixed-$\Sigma_{1000}$ syntactic-level objection by allowing a sufficiently rich fixed $\Sigma_j$ fragment (or finitely many universally quantified elementary-arithmetic axioms), while explicitly confirming that reflection soundness remains conditional on the truth of the unverified external intermediate assertions (`81c:5, 110, 142`; `CP-S05:26`) and that no formal Lean encoding or terminating run exists (`81c:112`).
  - `R78-A` (`81c:7-37`) gives a cleaner projectively invariant trace-dual short-row bound; `R78-B` (`81c:54-74`) replaces homogeneous-parameter saturation in `IR79b` by finite avoidance at fixed degree $e$ (retaining countable saturation with an explicit countable type for `IR79 §4`'s perturbation $z$).
  - `R79-A` (`81c:76-100`, `81a:114-115`) sharpens `(A2)` via $q_0 = 5r^2\nu / H_l$ and exact mesh sum $\sum_{j=1}^l j 2^{j-l} = 2l - 2 + 2^{1-l}$ (verified for $l = 1..20$ in `Effective.py` Group 5); `R79-C` (`81c:130-136`) confirms our scale-separation analysis showing that any $n$ double-exponentially separated intervals satisfying `(B1)` force $\log\log A_1 = O(1 + \log^{(2n-1)} R')$.

---
