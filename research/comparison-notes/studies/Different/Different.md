# Different (`F0.4`): Rigorous Audit of Logarithmic Modifications, Coordinate Independence, Jet Index, and Tame/Wild Tower Different Costs

- **Primary target audited:** `brox/main/manuscript/02-logarithmic.md:L1-L84`
- **Cross-referenced the source notes sources:**
  - `brox/main/MASTER_PLAN.md:L14` (F0.4 row), `brox/main/manuscript/STATUS.md:L17-L19`
  - `rounds/077/P0.md:L10`, `rounds/criteria.json:L36-L44`
  - `brox/main/manuscript/00-framework.md:L29-L40` (valuation, height, $r_K(B)$, $d_K$, $s_N$ conventions)
  - `brox/main/manuscript/01-cyclotomic.md:L103-L114` (C4 reduced support vs. Tate cocycle)
  - `brox/main/manuscript/03-global-comparison.md:L37-L83` (G2 circularity obstruction; L2 weight match warning)
  - `brox/main/manuscript/14-controlled-descent.md:L7-L61` (DSR1 Galois wild-different bound via L3)
  - `brox/main/manuscript/20-prime-dependent-jets.md:L7-L56` (CJ1 contact-depth truncation)
  - `brox/main/manuscript/24-number-field-quotients.md:L7-L97` (NF1–NF3 number-field ideal quotient and L3 extension defect)
  - `brox/main/manuscript/44-multimarked-conditional-transfer.md:L35-L37` (L3 splitting-field transfer)
  - `brox/main/research/grh-comparison/84-ramified-prismatic-base-and-marked-log-comparison.md:L5-L40` (AKS9–AKS10 radical prism tower log different)
  - `brox/main/research/grh-comparison/85-uniformizer-free-base-and-marked-galois-cotangent.md:L51-L83` (AKS15 colimit log cotangent)
  - `brox/main/checkpoints/F0-5c-A-kummer-frobenius.md:L160-L170` (A7 L3 lower bound on moving support)
  - `brox/main/checkpoints/F0-5c-A3-ramified-transverse.md:L70-L92` (A18 tame cancellation and L3 excess)
  - `brox/main/README.md:L175,L303-L304`, `brox/main/references.md:L16,L44-L45,L98,L115`
  - `rounds/078/Labs.md:L13`, `rounds/078/tame.txt:L50-L59,L100-L105` (strictly for post-audit comparison only; NOT relied on as proof of `brox/main/manuscript/02-logarithmic.md`)
  - `library/Waterloo-statements.pdf` (pp. 3, 5–6, 11, 14: eqs. (2)–(3), (10)–(16), (35), (45)–(47))
- **Exact computation companion:** `studies/Different/Different.py` (stdlib only, `int` and `Fraction` exclusively, zero floats; `11,798` exact checks passed, `8` negative controls rejected).

---

## Main claim

### 0.1 Verdict on `brox/main/manuscript/02-logarithmic.md`

Every mathematical proposition and theorem actually asserted in `brox/main/manuscript/02-logarithmic.md:L1-L84` — **Proposition L1** (`L15-L22`), **Proposition L2** (`L36-L38`), **Theorem L3** (`L52-L68`), **L3 tower additivity** (`L70-L76`), and **L3 normalized degree conservation/excess** (`L78-L84`) — is **mathematically valid** (`local conditional deduction`) under the five standard algebraic number theory inputs (**C1–C5**) and five minor implicit readings/conventions (**U1–U5**) explicitly itemized below.

No circular use of conjectural height inequalities (abc, Vojta, GP) occurs anywhere in `brox/main/manuscript/02-logarithmic.md:L1-L84`, and the chapter's own disclaimers (`L3`, `L28`, `L40`, `L84`) accurately delimit its scope.

### 0.2 Classical Inputs Explicitly Used

- **C1 (Unique factorization in $\mathbb{Z}$ and ultrametric valuation axioms):** Used in L1 (`brox/main/manuscript/02-logarithmic.md:L11-L22`) and for prime-by-prime independence of $\{\log p\}$ in L3 (`L81`).
- **C2 (Fundamental degree identity for finite separable extensions of Dedekind domains):** For any finite extension $L/K$ of number fields and any finite prime $v$ of $K$, $\sum_{w \mid v} e_{w/v} f_{w/v} = [L:K]$, with $Nw = (Nv)^{f_{w/v}}$ (`brox/main/manuscript/02-logarithmic.md:L84`).
- **C3 (Transitivity of the different in towers):** For a tower of number fields $L/K/\mathbb{Q}$, $\mathfrak{D}_{L/\mathbb{Q}} = \mathfrak{D}_{L/K} \cdot (\mathfrak{D}_{K/\mathbb{Q}}\mathcal{O}_L)$ as integral ideals of $\mathcal{O}_L$, i.e., $\delta_{w/p} = \delta_{w/v} + e_{w/v} \delta_{v/p}$ at every finite prime $w \mid v \mid p$ (`brox/main/manuscript/02-logarithmic.md:L68`; `brox/main/references.md:L16`).
- **C4 (Dedekind–Serre local different theorem for finite extensions of local fields with perfect residue fields):** For each finite prime $w \mid v$ of $L/K$ (residue characteristic $p_v = \operatorname{char}(\mathcal{O}_K/\mathfrak{p}_v)$), $\delta_{w/v} = 0 \iff e_{w/v} = 1$ (unramified), $\delta_{w/v} \ge e_{w/v} - 1$ always with equality iff $p_v \nmid e_{w/v}$ (tamely ramified), and $\delta_{w/v} \le e_{w/v} - 1 + v_w(e_{w/v})$ (reproved directly in Section 3.1 below from the maximal unramified subextension and an Eisenstein minimal polynomial; `brox/main/manuscript/02-logarithmic.md:L44,L68`; `brox/main/manuscript/14-controlled-descent.md:L46-L49`; `brox/main/references.md:L16,L98`).
- **C5 (Ideal norm of the absolute different equals the absolute discriminant):** For every number field $K$, $N_{K/\mathbb{Q}}(\mathfrak{D}_{K/\mathbb{Q}}) = [\mathcal{O}_K : \mathfrak{D}_{K/\mathbb{Q}}] = |\operatorname{Disc}(K/\mathbb{Q})|$, valid without assuming $\mathcal{O}_K$ is monogenic (used implicitly in `brox/main/manuscript/02-logarithmic.md:L78-L81`).

### 0.3 Unstated Hypotheses, Implicit Conventions, and Citation Notes (U1–U5)

| ID | Location in `02-logarithmic.md` | Unstated Hypothesis / Implicit Convention | Severity & Mathematical Impact |
|---|---|---|---|
| **U1** | `L30`, `L36`, `L38` (Prop. L2) | The phrase "residue field of cardinality $Q$" implicitly assumes the residue field $k = V/\pi V$ is **finite**, hence $Q = p^f \ge 2$ ($Q - 1 \ge 1$). | **Necessary hypothesis.** Without $Q$ finite and $Q \ge 2$, neither $t^{Q-1} \in \pi V$ (used for $1 - t^{Q-1} \in V^\times$) nor finite quotient cardinality $Q$ is defined. Conversely, the stated hypothesis of mixed characteristic / $\operatorname{char}(\operatorname{Frac} V) = 0$ (`L30`) is *not* needed for Prop. L2's algebraic proof (it holds for any DVR with finite residue field, e.g. $\mathbb{F}_q[[u]]$), though mixed characteristic is required to contrast $\delta$ with Buium/Bhatt–Scholze $\delta$-rings (`L28`). |
| **U2** | `L36`, `L38` (Prop. L2) | (i) The symbol $s_N = N(N-1)/2$ is defined only in `brox/main/manuscript/00-framework.md:L39`, not in `02-logarithmic.md`. (ii) "the direct sum of powers indexed by $0 \le j < N$" means the **tensor/ideal powers of the modified rank-1 lattice**, $\bigoplus_{j=0}^{N-1} (\delta(t)V)^{\otimes j} / \bigoplus_{j=0}^{N-1} (tV)^{\otimes j} = \bigoplus_{j=0}^{N-1} \pi^{-j}t^j V / t^j V$, with $N \in \mathbb{Z}_{\ge 0}$ ($N \ge 2$ for $s_N > 0$, `brox/main/manuscript/03-global-comparison.md:L45`). | **Critical disambiguation.** Applying $\delta$ directly to $t^j$ ($1 \le j < N$) gives $\delta(t^j)V = \pi^{-1}t^j V$ of length $1$ per $j \ge 1$ and total index $Q^{N-1} \ne Q^{s_N}$ for all $N \ge 3$ (negative control NC2c). |
| **U3** | `L78-L82` (Thm. L3) | (i) Definitions $r_K(B) = [K:\mathbb{Q}]^{-1}\sum_{v \in B}\log Nv$ and $d_K = [K:\mathbb{Q}]^{-1}\log|\operatorname{Disc} K|$ are imported from `brox/main/manuscript/00-framework.md:L36` without restatement in Chapter 2. (ii) Passage from $\mathcal{C}_K(B) = B + \mathfrak{D}_{K/\mathbb{Q}}$ to $r_K(B) + d_K$ invokes **C5** ($N_{K/\mathbb{Q}}(\mathfrak{D}_{K/\mathbb{Q}}) = |\operatorname{Disc} K|$) without stating it in `L68` or `L84`. | **Minor omission; holds unconditionally** for all number fields (including non-monogenic rings of integers, verified on Dedekind's cubic M1). |
| **U4** | `L44`, `L68` (Thm. L3) | (i) Number fields have characteristic $0$ (separable) and finite (hence **perfect**) residue fields; C4's equivalences $\delta = 0 \iff e = 1$ and $\delta = e-1 \iff p \nmid e$ require separability and perfect residue fields. (ii) `L44` cites Serre, *Local Fields*, Ch. III §6 for both the different tower formula and the tame equality; strictly in Serre Ch. III, transitivity of the different is in §4 (Prop. 8) while the tame/wild computation and upper bound are in §6 (Prop. 13 and Remark). | **Minor citation imprecision; mathematically harmless** over number fields (where separability and perfectness are automatic). |
| **U5** | `L70-L76` (Thm. L3) | Tower additivity $E_{M/K}(B) = E_{M/L}(B_L) + \pi_{M/L}^* E_{L/K}(B)$ implicitly uses $(B_L)_M = B_M$ and requires that the intermediate boundary remain strictly $B_L$ (not enlarged by newly ramified primes outside $B$). | **Exact scope condition.** Enlarging $B_L$ mid-tower by a newly ramified prime outside $B$ breaks the cocycle identity for $B$ (negative control NC3b). |

### 0.4 Exact First Unsupported Step Beyond `02-logarithmic.md`

Inside `brox/main/manuscript/02-logarithmic.md:L1-L84` itself, there is **no unsupported deduction**. The **exact first unsupported steps** occur immediately outside Chapter 2 whenever one tries to upgrade F0.4's local/bookkeeping identities into F0.5 / GP / P0:

1. **Element-level or higher-jet functoriality of $\delta(t)$ (`brox/main/manuscript/02-logarithmic.md:L40`):** $\delta(t)$ is neither additive, nor $V^\times$-linear, nor canonical on higher quotients $\pi^{-j}t^j V / t^j V$ ($j \ge 2$) under nonlinear boundary-preserving coordinate changes, nor compatible with power maps $t \mapsto t^m$ ($m \ge 2$) or ramified base change $W/V$ ($e \ge 2$), where base pullback and re-reduction disagree by a quotient of exact $W$-length $e - 1$ (Section 2.3–2.4).
2. **Upgrading L1–L3's weight match $s_N$ and normalized budget $r_K(B) + d_K$ into a height upper bound (`brox/main/manuscript/02-logarithmic.md:L3,L84`; `brox/main/manuscript/03-global-comparison.md:L45-L83`):** Theorem G2 (`brox/main/manuscript/03-global-comparison.md:L45-L54`) proves that asserting an everywhere-integral rational isomorphism $T : E \to F$ on the L2-modified jet lattices with $\log\|\det T\|_\infty \le s_N(\varepsilon h + C)$ is logically equivalent to abc itself; nothing in L1–L3 supplies an independent geometric construction or Archimedean determinant bound (P0 / F0.5c remains open, `rounds/077/P0.md:L11,L14,L21`).
3. **Dropping the Galois hypothesis in DSR1's wild-excess bound $\le \log[L:K]$ (`brox/main/manuscript/14-controlled-descent.md:L51-L59`):** While DSR1 correctly imposes Galoisness of $E/K$, for a general **non-Galois** extension $L/K$ of degree $n$, the bound $(r_L(B_L) + d_L) - (r_K(B) + d_K) \le \log[L:K]$ is **false** already at $n = 3$: the explicit non-Galois cubic $L = \mathbb{Q}[x]/(x^3 - 9x + 6)$ with $B = \{2, 3\}$ has normalized wild excess $\frac{2}{3}\log 2 + \log 3 = \log(3 \cdot 2^{2/3}) > \log 3$ (Section 3.5 & Example W4).

---

## 1. Audit of Proposition L1 — Marked Projective Line (`brox/main/manuscript/02-logarithmic.md:L7-L25`)

### 1.1 Statement and Normalization Check

Let $a, b \in \mathbb{Z}_{>0}$ be coprime ($\gcd(a, b) = 1$) with $a + b = c$, and set $x = a/c \in \mathbb{Q} \cap (0, 1)$, so $1 - x = b/c \in (0, 1)$. By `brox/main/manuscript/00-framework.md:L31`, at each finite prime $p$, $|y|_p = p^{-v_p(y)}$ for $y \in \mathbb{Q}^\times$. Define (`brox/main/manuscript/02-logarithmic.md:L12`):
$$R_p = \max(1, |x|_p, |1-x|_p), \qquad r_p = \min(1, |x|_p, |1-x|_p).$$

**Proposition L1 (`brox/main/manuscript/02-logarithmic.md:L15-L20`, `local conditional deduction`).**
$$\log c = \sum_p \log R_p, \qquad \log_p(R_p/r_p) = v_p(abc), \qquad \log\operatorname{rad}(abc) = \sum_{R_p > r_p} \log p.$$
Moreover (`brox/main/manuscript/02-logarithmic.md:L24`), in this positive range $h(x) = \log c$.

### 1.2 Complete Case-by-Case Verification

First, $\gcd(a, b) = 1$ and $a + b = c$ imply pairwise coprimality of $a, b, c$: if a prime $p$ divides both $a$ and $c$, then $p \mid (c - a) = b$, contradicting $\gcd(a, b) = 1$; symmetrically $\gcd(b, c) = 1$. Since $a, b \ge 1$, $c = a + b \ge 2$ and $a, b, c$ are all nonzero. (The edge case $(a, b, c) = (1, 1, 2)$ satisfies all hypotheses: $\gcd(1, 1) = 1$, $a, b > 0$, $x = 1/2 = 1 - x$.)

Fix any finite prime $p$ and write $e = v_p(abc) \ge 0$. By pairwise coprimality, at most one of $v_p(a), v_p(b), v_p(c)$ is positive, exhausting four mutually exclusive cases:

| Case | $(|x|_p, |1-x|_p)$ | $(R_p, r_p)$ | $\log R_p$ | $\log_p(R_p/r_p)$ | $R_p > r_p$? |
|---|---|---|---|---|---|
| $p^e \parallel a$ ($e \ge 1$) | $(p^{-e}, 1)$ | $(1, p^{-e})$ | $0$ | $e = v_p(abc)$ | Yes ($p \mid abc$) |
| $p^e \parallel b$ ($e \ge 1$) | $(1, p^{-e})$ | $(1, p^{-e})$ | $0$ | $e = v_p(abc)$ | Yes ($p \mid abc$) |
| $p^e \parallel c$ ($e \ge 1$) | $(p^e, p^e)$ | $(p^e, 1)$ | $e \log p = v_p(c)\log p$ | $e = v_p(abc)$ | Yes ($p \mid abc$) |
| $p \nmid abc$ ($e = 0$) | $(1, 1)$ | $(1, 1)$ | $0$ | $0 = v_p(abc)$ | No |

Summing over all finite primes $p$ (all but finitely many terms vanish):
1. $\sum_p \log R_p = \sum_{p \mid c} v_p(c)\log p = \log c$ by C1.
2. $\log_p(R_p/r_p) = v_p(abc)$ holds pointwise at every prime $p$.
3. $R_p > r_p \iff v_p(abc) \ge 1 \iff p \mid abc$, so $\sum_{R_p > r_p} \log p = \sum_{p \mid abc} \log p = \log\operatorname{rad}(abc)$.
4. **Height calibration (`L24`):** By `brox/main/manuscript/00-framework.md:L31` and `library/Waterloo-statements.pdf` (p. 3, eq. (2)),
   $$h(x) = \log\max(1, |x|_\infty) + \sum_p \log\max(1, |x|_p).$$
   Because $a, b > 0$ and $a + b = c$, we have $0 < x = a/c < 1$, so $\log\max(1, |x|_\infty) = 0$. At every finite prime $p$, the ultrametric inequality yields $\max(1, |x|_p, |1-x|_p) = \max(1, |x|_p)$ (if $|x|_p > 1$, then $|1-x|_p = |x|_p$; if $|x|_p \le 1$, then $|1-x|_p \le 1$). Therefore $h(x) = \sum_p \log R_p = \log c$. $\square$

### 1.3 Worked Examples, Number-Field Extension, and Negative Control NC1

- **Example L1-A (`(1, 8, 9)`):** $x = 1/9$, $1-x = 8/9$. At $p=2$: $(R_2, r_2) = (1, 1/8)$, $\log_2(R_2/r_2) = 3 = v_2(72)$. At $p=3$: $(R_3, r_3) = (9, 1)$, $\log_3(R_3/r_3) = 2 = v_3(72)$. All $p \ge 5$: $(1, 1)$. Thus $\prod_p R_p = 9 = c = H(1/9)$ and $\prod_{R_p > r_p} p = 6 = \operatorname{rad}(72)$.
- **Example L1-B (`(1, 1, 2)` edge case):** $x = 1/2 = 1-x$. At $p=2$: $(R_2, r_2) = (2, 1)$, $\prod_p R_p = 2 = c = H(1/2)$, $\prod_{R_p>r_p} p = 2 = \operatorname{rad}(2)$.
- **Example L1-C (high contact depth vs. reduced support):** For $(1, 2\cdot 3^7, 5^4\cdot 7) = (1, 4374, 4375)$ and Reyssat's triple $(2, 3^{10}\cdot 109, 23^5) = (2, 6436341, 6436343)$, $\log_p(R_p/r_p)$ records full contact multiplicities ($v_3 = 7, v_5 = 4$ and $v_3 = 10, v_{23} = 5$), whereas $\sum_{R_p > r_p} \log p$ counts each bad prime with weight $1$ ($\log 210$ and $\log(2\cdot 3\cdot 23\cdot 109) = \log 15042$).
- **Negative Control NC1 (dropping positivity):** Take $(a, b, c) = (5, -2, 3)$, still pairwise coprime with $a + b = c$, $x = 5/3$, $1-x = -2/3$. The finite-prime identities still give $\prod_p R_p = 3 = |c|$, $R_p/r_p = p^{v_p(|abc|)}$, and $\prod_{R_p>r_p} p = 30 = \operatorname{rad}(30)$. However, $|x|_\infty = 5/3 > 1$, so $H(5/3) = \frac{5}{3}\cdot 3 = 5 \ne 3 = |c|$, i.e. $h(x) = \log 5 \ne \log|c|$. Thus positivity in `brox/main/manuscript/02-logarithmic.md:L9,L24` is strictly necessary for $h(x) = \log c$.
- **Number-field calibration note:** Over an arbitrary number field $K$, for $x \in K \setminus \{0, 1\}$, defining $R_v = \max(1, |x|_v, |1-x|_v)$ and $r_v = \min(1, |x|_v, |1-x|_v)$ at finite primes $v$ yields $R_v > r_v \iff$ $x$ or $1-x$ is not a $v$-unit, so $[K:\mathbb{Q}]^{-1}\sum_{R_v > r_v} \log Nv = \operatorname{lrad}(x)$ matches `library/Waterloo-statements.pdf` (p. 3, eq. (3)) and `brox/main/manuscript/24-number-field-quotients.md:L15` identically. By contrast, $[K:\mathbb{Q}]^{-1}\sum_{v \nmid \infty} \log R_v$ recovers only the finite-place part of $h(x)$ (omitting $\sum_{v \mid \infty} n_v \log\max(1, |x|_v)/[K:\mathbb{Q}]$).

---

## 2. Audit of Proposition L2 — Lattice-Level Coordinate Independence, Jet Index, and Base-Change Obstructions (`brox/main/manuscript/02-logarithmic.md:L26-L41`)

### 2.1 Setup, Explicit Hypotheses, and Proof of Proposition L2

Let $V$ be a discrete valuation ring with uniformizer $\pi$, discrete valuation $v_\pi : \operatorname{Frac}(V)^\times \to \mathbb{Z}$, and **finite** residue field $k = V/\pi V$ of cardinality $Q = p^f \ge 2$ (**U1**; `brox/main/manuscript/02-logarithmic.md:L30` also assumes mixed characteristic / $\operatorname{char}(\operatorname{Frac} V) = 0$, which fixes the arithmetic setting though is not needed in the algebra below). For any nonzero $t \in \pi V$ (so $k_t := v_\pi(t) \ge 1$), define (`brox/main/manuscript/02-logarithmic.md:L33`):
$$\delta(t) = \frac{t - t^Q}{\pi} \in V.$$

**Proposition L2 (`brox/main/manuscript/02-logarithmic.md:L36-L38`, `local conditional deduction` under U1–U2).**
1. **Lattice shift and quotient:** $\delta(t)V = \pi^{-1}t V \subseteq V$, and the quotient $(\delta(t)V)/(tV) = (\pi^{-1}tV)/(tV) \cong V/\pi V$ has $V$-length $1$ and cardinality $Q$.
2. **Unit-scaling invariance (at the lattice level):** For every $u \in V^\times$, $\delta(ut)/\delta(t) \in V^\times$, so $\delta(ut)V = \delta(t)V$.
3. **Uniformizer independence (at the lattice level):** Replacing $\pi$ by $\pi' = w\pi$ ($w \in V^\times$) gives $\delta_{\pi'}(t) = w^{-1}\delta_\pi(t)$, so $\delta_{\pi'}(t)V = \delta_\pi(t)V$.
4. **Graded jet direct-sum index (`U2`):** For any integer $N \ge 0$, forming the direct sum of tensor/ideal powers $J_N(t) = \bigoplus_{j=0}^{N-1} t^j V$ inside $\widetilde{J}_N(t) = \bigoplus_{j=0}^{N-1} (\delta(t)V)^j = \bigoplus_{j=0}^{N-1} \pi^{-j}t^j V$, the quotient $\widetilde{J}_N(t)/J_N(t) \cong \bigoplus_{j=0}^{N-1} V/\pi^j V$ has total $V$-length $s_N = N(N-1)/2$ (`brox/main/manuscript/00-framework.md:L39`) and cardinality index $[\widetilde{J}_N(t) : J_N(t)] = Q^{s_N}$.

**Proof.**
1. Since $t \in \pi V \setminus \{0\}$ and $Q \ge 2$ (**U1**), $v_\pi(t^{Q-1}) = (Q-1)k_t \ge 1$, so $t^{Q-1} \in \pi V$ and hence $1 - t^{Q-1} \in 1 + \pi V \subset V^\times$. Factoring $\delta(t) = \pi^{-1}t(1 - t^{Q-1})$ gives $v_\pi(\delta(t)) = k_t - 1 \ge 0$ and $\delta(t)V = \pi^{-1}tV \subseteq V$. Multiplication by $\pi^{-1}t$ induces a $V$-module isomorphism $V/\pi V \xrightarrow{\sim} (\pi^{-1}tV)/(tV)$, which is simple of $V$-length $1$ and cardinality $|V/\pi V| = Q$.
2. If $u \in V^\times$, then $ut \in \pi V \setminus \{0\}$, so $1 - (ut)^{Q-1} \in 1 + \pi V \subset V^\times$ as well, and
   $$\frac{\delta(ut)}{\delta(t)} = u \cdot \frac{1 - (ut)^{Q-1}}{1 - t^{Q-1}} \in V^\times,$$
   whence $\delta(ut)V = \delta(t)V$.
3. Replacing $\pi$ by $\pi' = w\pi$ ($w \in V^\times$) yields $\delta_{\pi'}(t) = (t - t^Q)/(w\pi) = w^{-1}\delta_\pi(t)$ with $w^{-1} \in V^\times$, so $\delta_{\pi'}(t)V = \delta_\pi(t)V$.
4. For each $0 \le j < N$, $(\delta(t)V)^j = \delta(t)^j V = \pi^{-j}t^j V$ (integral in $V$ because $v_\pi(\pi^{-j}t^j) = j(k_t - 1) \ge 0$). Multiplication by $\pi^{-j}t^j$ gives $V/\pi^j V \xrightarrow{\sim} (\pi^{-j}t^j V)/(t^j V)$, which has $V$-length $j$ (via the composition series $V/\pi^j V \supset \pi V/\pi^j V \supset \dots \supset 0$ with $j$ simple quotients $V/\pi V$) and cardinality $Q^j$. Taking the direct sum over $0 \le j < N$ gives length $\sum_{j=0}^{N-1} j = N(N-1)/2 = s_N$ and index $\prod_{j=0}^{N-1} Q^j = Q^{s_N}$. $\square$

### 2.2 Complete Classification of Admissible vs. Non-Admissible Logarithmic Coordinate Changes

To audit `brox/main/MASTER_PLAN.md:L14` ("Coordinate independence at the lattice level") and `brox/main/manuscript/02-logarithmic.md:L40`, we classify all local coordinate transformations on $t \in \pi V \setminus \{0\}$ (`local conditional deduction`):

1. **Preserved at the lattice level — Boundary-preserving formal/polynomial diffeomorphisms:**
   Let $\phi(T) = \sum_{m \ge 1} c_m T^m$ with $c_1 \in V^\times$ and $c_m \in V$ (a polynomial in $TV[T]$, or any power series in $TV[[T]]$ when $V$ is $\pi$-adically complete). Setting $t' = \phi(t)$ for $0 \ne t \in \pi V$, we have
   $$t' = u_{\mathrm{eff}}\, t, \qquad u_{\mathrm{eff}} = c_1 + \sum_{m \ge 2} c_m t^{m-1} \in c_1 + \pi V \subset V^\times.$$
   Thus every boundary-preserving coordinate change fixing $t = 0$ with unit derivative reduces at the point $t$ to unit scaling $t \mapsto u_{\mathrm{eff}} t$, preserving the ideal $t'V = tV$, the modified lattice $\delta(t')V = \delta(t)V$, and every jet lattice $(\delta(t')V)^j = (\delta(t)V)^j$.
   *Concrete check (`Different.py`, $V = \mathbb{Z}_3$, $t = 3$, $\phi(T) = 2T + 3T^2 + 5T^3$):* $t' = 168$, $v_3(t') = 1$, $\delta(3) = -8$, $v_3(\delta(t')/\delta(3)) = 0$.

2. **Failure Mode 1 — Element-level non-linearity and non-additivity (NC2b):**
   Although $\delta(ut)V = \delta(t)V$, the ratio $\delta(ut)/\delta(t) = u(1 - (ut)^{Q-1})/(1 - t^{Q-1})$ equals $u$ **if and only if** $u^{Q-1} = 1$ (Teichmüller roots of unity). On elements, $\delta$ is neither $V$-linear nor additive:
   - In $V = \mathbb{Z}_3$ ($\pi = 3, Q = 3$), for $t = 3, u = 2$: $\delta(3) = (3 - 27)/3 = -8$, $\delta(6) = (6 - 216)/3 = -70 \ne -16 = 2\delta(3)$, with ratio $\delta(6)/\delta(3) = 35/4 \in \mathbb{Z}_3^\times$ ($35/4 \equiv 2 \pmod 9$).
   - In $V = \mathbb{Z}_2$ ($\pi = 2, Q = 2$), for $t_1 = 2, t_2 = -2$: $\delta(2) = (2 - 4)/2 = -1$ and $\delta(-2) = (-2 - 4)/2 = -3$, so $\delta(2) + \delta(-2) = -4 \ne 0 = \delta(2 + (-2))$.

3. **Failure Mode 2 — Non-canonicality on higher jet quotients ($j \ge 2$, NC2b):**
   Consider the boundary-preserving coordinate change $t' = t + t^2$ (tangent-space identity $\phi'(0) = 1$) in $V = \mathbb{Z}_3$ at $t = 3$ ($t' = 12$). Then $\delta(3) = -8$ and $\delta(12) = (12 - 1728)/3 = -572$, giving ratio $r = \delta(12)/\delta(3) = 143/2 \equiv 1 + 3 \equiv 4 \pmod 9$. While $r \equiv 1 \pmod 3$ acts trivially on the $j = 1$ quotient $\delta(t)V/tV \cong \mathbb{F}_3$, on the $j = 2$ quotient $\delta(t)^2 V / t^2 V \cong \mathbb{Z}_3 / 9\mathbb{Z}_3$ it multiplies by $r^2 = 20449/4 \equiv 7 \not\equiv 1 \pmod 9$ ($v_3(r^2 - 1) = 1 < 2$). Furthermore, on a geometric jet bundle $J^N = \mathcal{O}_X/(T^N)$, a coordinate change $T \mapsto T + cT^2$ mixes jet degrees upper-triangularly rather than acting diagonally on $\bigoplus_{j=0}^{N-1} L^{\otimes j}$. This verifies `brox/main/manuscript/02-logarithmic.md:L40`.

4. **Failure Mode 3 — Unit inputs $t \in V^\times$ (NC2a):**
   The restriction $t \in \pi V$ is strictly necessary. Over $V = \mathbb{Z}_3$:
   - $t = 1 \in \mathbb{Z}_3^\times$: $\delta(1) = (1 - 1)/3 = 0$, lattice $0 \ne 3^{-1}\mathbb{Z}_3$.
   - $t = 4 = 1 + 3 \in \mathbb{Z}_3^\times$: $\delta(4) = (4 - 64)/3 = -20 \in \mathbb{Z}_3^\times$, valuation shift $0 \ne -1$.

5. **Failure Mode 4 — Applying $\delta$ to $t^j$ vs. taking $(\delta(t)V)^j$ (NC2c, NC2d):**
   Under a Kummer/power coordinate change $t \mapsto t^m$ ($m \ge 2$), $\delta(t^m)V = \pi^{-1}t^m V$ has valuation $mk_t - 1$, whereas $(\delta(t)V)^m = \pi^{-m}t^m V$ has valuation $m(k_t - 1)$. In $V = \mathbb{Z}_3$ at $t = 3, m = 2$: $v_3(\delta(9)) = 1 \ne 0 = v_3(\delta(3)^2)$. Consequently, replacing $\bigoplus_{j=0}^{N-1} (\delta(t)V)^j$ by $\bigoplus_{j=0}^{N-1} \delta(t^j)V$ yields length $N - 1$ (for $N = 5$: $4 \ne 10 = s_5$), confirming **U2**.

### 2.3 Behavior of L2 Under Unramified and Ramified DVR Base Change (The Bridge to L3)

Let $V \hookrightarrow W$ be a finite extension of mixed-characteristic DVRs with uniformizers $\pi_V, \pi_W$, ramification index $e = e(W/V)$ ($\pi_V = \varepsilon \pi_W^e$, $\varepsilon \in W^\times$), residue degree $f = f(W/V)$ ($Q_W = Q_V^f$), and local degree $ef$. Fix $0 \ne t \in \pi_V V \subset \pi_W^e W$.

- **Case 1: Unramified extension ($e = 1, f \ge 2$).**
  Here $\pi_W = \pi_V = \pi$ works as a common uniformizer. Base-changing the $V$-lattice gives $(\delta_V(t)V) \otimes_V W = \pi^{-1}tW = \delta_W(t)W$: **strict lattice agreement**, and the normalized log index agrees: $\frac{1}{f}\log Q_W = \frac{1}{f}\log(Q_V^f) = \log Q_V$. However, **at the element level**, $\delta_V(t) = (t - t^{Q_V})/\pi \ne (t - t^{Q_V^f})/\pi = \delta_W(t)$.
  *Explicit example (`Different.py`, $V = \mathbb{Z}_2 \subset W = \mathbb{Z}_2[\zeta_3]$, $e=1, f=2, Q_V=2, Q_W=4$, $t = 2$):* $\delta_V(2) = -1$, $\delta_W(2) = (2 - 16)/2 = -7$, same lattice $W$, ratio $\delta_W(2)/\delta_V(2) = 7 \in 1 + 2W \subset W^\times$.

- **Case 2: Ramified extension ($e \ge 2$).**
  Comparing the pulled-back base modification with the re-reduced modification on $W$:
  $$(\delta_V(t)V) \otimes_V W = \pi_V^{-1} t W = \pi_W^{-e} t W \supsetneq \pi_W^{-1} t W = \delta_W(t) W.$$
  Their quotient is
  $$\frac{(\delta_V(t)V)\otimes_V W}{\delta_W(t)W} = \frac{\pi_W^{-e}tW}{\pi_W^{-1}tW} \cong W/\pi_W^{e-1} W,$$
  of **exact $W$-length $e - 1$** (and on the $j$-th jet power, length $j(e-1)$, summing to $s_N(e-1)$ over $0 \le j < N$). Meanwhile, if $t_{\mathrm{new}} \in \pi_W W \setminus \pi_V W$ (so $1 \le v_{\pi_W}(t_{\mathrm{new}}) < e$), then $\pi_V^{-1} t_{\mathrm{new}} \notin W$ loses integrality entirely!
  *Explicit example (`Different.py`, $V = \mathbb{Z}_3 \subset W = \mathbb{Z}_3[\sqrt{3}]$, $e=2, f=1, \pi_V=3, \pi_W=\sqrt{3}, Q_V=Q_W=3$):*
  - For $t = 3 = \pi_W^2$: pullback lattice is $3^{-1}(3W) = W$ ($v_{\pi_W} = 0$, index $3^2 = 9$ over $3W$, normalized $\frac{1}{2}\log 9 = \log 3$), whereas $\delta_W(3) = (3 - 27)/\sqrt{3} = -8\sqrt{3}$ spans $\pi_W W$ ($v_{\pi_W} = 1$, index $3$ over $3W$, normalized $\frac{1}{2}\log 3$). The exact quotient $W/\pi_W W$ has $W$-length $e - 1 = 1$, matching the tame different $\delta_{W/V} = 1$.
  - For $t_{\mathrm{new}} = \sqrt{3} = \pi_W$: $\pi_V^{-1} t_{\mathrm{new}} = \frac{1}{3}\sqrt{3}$ has $v_{\pi_W} = -1 < 0$ (non-integral), while $\delta_W(\sqrt{3}) = -2 \in W^\times$.

  **Structural insight linking L2 to L3:** Re-reducing the local modification over a ramified extension drops the normalized index by $\frac{e-1}{e}\log Q_V$; in Theorem L3, adding the different $\mathfrak{D}_{L/K}$ restores $\frac{\delta_{w/v}}{e}\log Q_V$, leaving the exact nonnegative excess $\frac{\delta_{w/v} - (e-1)}{e}\log Q_V$. This confirms both `brox/main/manuscript/02-logarithmic.md:L40` and `brox/main/manuscript/24-number-field-quotients.md:L95`.

---

## 3. Audit of Theorem L3 — Exact Divisor Defect, Tower Functoriality, and Tame/Wild Tower Costs (`brox/main/manuscript/02-logarithmic.md:L42-L84`)

### 3.1 Self-Contained Verification of the Local Different Bounds (Input C4)

Let $L_w/K_v$ be a finite extension of $p$-adic local fields (completions of number fields $L/K$ at $w \mid v \mid p$) with ramification index $e = e_{w/v}$, residue degree $f = f_{w/v}$, and uniformizer $\pi_w$. Let $T/K_v$ be the maximal unramified subextension ($[T:K_v] = f$, $[L_w:T] = e$, residue field $k_T = k_w$ finite hence perfect). Because $T/K_v$ is unramified, $\mathfrak{D}_{T/K_v} = \mathcal{O}_T$ ($\delta_{T/K_v} = 0$), so by **C3** $\mathfrak{D}_{L_w/K_v} = \mathfrak{D}_{L_w/T}$. Since $L_w/T$ is totally ramified of degree $e$, $\mathcal{O}_{L_w} = \mathcal{O}_T[\pi_w]$ where $\pi_w$ satisfies an Eisenstein polynomial
$$\phi(X) = X^e + \sum_{i=0}^{e-1} c_i X^i \in \mathcal{O}_T[X], \qquad v_T(c_i) \ge 1\ (0 \le i < e),\quad v_T(c_0) = 1.$$
The different ideal of this monogenic local extension is $\mathfrak{D}_{L_w/T} = (\phi'(\pi_w))$, with
$$\phi'(\pi_w) = e\,\pi_w^{e-1} + \sum_{i=1}^{e-1} i c_i \pi_w^{i-1}.$$
The $w$-adic valuation of the leading term is $e - 1 + v_w(e) \equiv e - 1 \pmod e$ (since $v_w(e) = e \cdot v_T(e) \equiv 0 \pmod e$), while each nonzero lower term ($1 \le i \le e-1$) has valuation $(i - 1) + e \cdot v_T(i c_i) \equiv i - 1 \pmod e$. All $e$ candidate valuations lie in distinct residue classes modulo $e$, so no cancellation can occur, yielding the exact formula (`local conditional deduction`, matching `brox/main/manuscript/14-controlled-descent.md:L46-L49`):
$$\delta_{w/v} = v_w(\phi'(\pi_w)) = \min\!\Big(e - 1 + v_w(e),\; \min_{1 \le i \le e-1} \big((i-1) + e \cdot v_T(i c_i)\big)\Big).$$
Four immediate consequences follow:
1. **Lower bound:** Every lower term has $v_T(i c_i) \ge v_T(c_i) \ge 1$, so $(i-1) + e \cdot v_T(i c_i) \ge e > e - 1$, and $e - 1 + v_w(e) \ge e - 1$. Thus $\delta_{w/v} \ge e - 1$ always.
2. **Tame equality vs. wild strict inequality:** If $p \nmid e$, then $v_w(e) = 0$, so the leading term has valuation $e - 1 < e \le$ (every lower term), giving $\delta_{w/v} = e - 1$. If $p \mid e$, then $v_w(e) \ge e$, so $e - 1 + v_w(e) \ge 2e - 1 \ge e$, and every lower term is $\ge e$, giving $\delta_{w/v} \ge e$.
3. **Unramified equivalence:** $\delta_{w/v} = 0 \iff e = 1$ (if $e = 1$, $L_w = T$ is unramified so $\delta_{w/v} = 0$; if $e \ge 2$, $\delta_{w/v} \ge e - 1 \ge 1$).
4. **Serre upper bound:** $\delta_{w/v} \le e - 1 + v_w(e) = e - 1 + e_{w/p}\, v_p(e)$, with equality whenever $v_T(i c_i) \ge v_T(e) + 1$ for all $1 \le i \le e - 1$ (e.g., pure Eisenstein $\phi(X) = X^e - \pi_T$).

### 3.2 Audit of Theorem L3: Divisor Identity, Effectivity, and Vanishing (`brox/main/manuscript/02-logarithmic.md:L46-L68`)

Let $L/K$ be an extension of number fields, $\pi : \operatorname{Spec}\mathcal{O}_L \to \operatorname{Spec}\mathcal{O}_K$, and $B = \sum_{v \in S} [v]$ a reduced effective divisor supported on a finite set $S$ of finite primes of $K$. Its pullback is $\pi^* B = \sum_{v \in S} \sum_{w \mid v} e_{w/v}[w]$, and its reduced inverse image is $B_L = \sum_{v \in S} \sum_{w \mid v} [w]$. Define $\mathcal{C}_K(B) = B + \mathfrak{D}_{K/\mathbb{Q}}$ (`brox/main/manuscript/02-logarithmic.md:L49`).

**Theorem L3 (`brox/main/manuscript/02-logarithmic.md:L52-L68`, `local conditional deduction` from C3–C4):**
$$\mathcal{C}_L(B_L) = \pi^* \mathcal{C}_K(B) + E_{L/K}(B),$$
where $E_{L/K}(B) = \sum_w E_w [w]$ is a finitely supported effective divisor with
$$E_w = \begin{cases} \delta_{w/v} - (e_{w/v} - 1) & \text{if } v \in B, \\ \delta_{w/v} & \text{if } v \notin B, \end{cases}$$
and $E_{L/K}(B) = 0$ if and only if $L/K$ is tamely ramified at all primes over $B$ and unramified at all primes outside $B$.

**Proof verification:**
Subtracting $\pi^*\mathcal{C}_K(B) = \pi^* B + \pi^*\mathfrak{D}_{K/\mathbb{Q}}$ from $\mathcal{C}_L(B_L) = B_L + \mathfrak{D}_{L/\mathbb{Q}}$ and applying **C3** ($\mathfrak{D}_{L/\mathbb{Q}} - \pi^*\mathfrak{D}_{K/\mathbb{Q}} = \mathfrak{D}_{L/K}$) yields
$$E_{L/K}(B) = (B_L - \pi^* B) + \mathfrak{D}_{L/K}.$$
At a finite prime $w$ of $L$ lying over $v$ of $K$:
- If $v \in B$: $(B_L - \pi^* B)_w = 1 - e_{w/v}$, so $E_w = \delta_{w/v} - (e_{w/v} - 1)$. By Section 3.1 (**C4**), $E_w \ge 0$, with $E_w = 0 \iff p_v \nmid e_{w/v}$ (tame, including unramified).
- If $v \notin B$: $(B_L - \pi^* B)_w = 0$, so $E_w = \delta_{w/v}$. By Section 3.1 (**C4**), $E_w \ge 0$, with $E_w = 0 \iff e_{w/v} = 1$ (unramified).
Since $L/K$ ramifies at only finitely many primes, $E_w = 0$ for all but finitely many $w$. Thus $E_{L/K}(B)$ is a finite effective divisor vanishing iff $L/K$ is tame above $B$ and unramified outside $B$. $\square$

### 3.3 Audit of Tower Functoriality and Permanent Cost Monotonicity (`brox/main/manuscript/02-logarithmic.md:L70-L76`)

Let $M/L/K$ be a tower of number fields with morphisms $\pi_{M/L} : \operatorname{Spec}\mathcal{O}_M \to \operatorname{Spec}\mathcal{O}_L$, $\pi_{L/K} : \operatorname{Spec}\mathcal{O}_L \to \operatorname{Spec}\mathcal{O}_K$, and $\pi_{M/K} = \pi_{L/K} \circ \pi_{M/L}$.

**Verification of U5:** For any finite prime $u$ of $M$ above $w$ of $L$ above $v$ of $K$, $u \in (B_L)_M \iff w \in B_L \iff v \in B \iff u \in B_M$, so $(B_L)_M = B_M$. Also $\pi_{M/L}^* \circ \pi_{L/K}^* = \pi_{M/K}^*$ because $e_{u/v} = e_{u/w} e_{w/v}$.

Substituting $\mathcal{C}_L(B_L) = \pi_{L/K}^* \mathcal{C}_K(B) + E_{L/K}(B)$ into $\mathcal{C}_M(B_M) = \pi_{M/L}^* \mathcal{C}_L(B_L) + E_{M/L}(B_L)$ and comparing with $\mathcal{C}_M(B_M) = \pi_{M/K}^* \mathcal{C}_K(B) + E_{M/K}(B)$ gives (`brox/main/manuscript/02-logarithmic.md:L73`):
$$E_{M/K}(B) = E_{M/L}(B_L) + \pi_{M/L}^* E_{L/K}(B).$$
Equivalently, pointwise at $u \mid w \mid v$:
- For $v \in B$: $(\delta_{u/w} - e_{u/w} + 1) + e_{u/w}(\delta_{w/v} - e_{w/v} + 1) = (\delta_{u/w} + e_{u/w}\delta_{w/v}) - e_{u/w}e_{w/v} + 1 = \delta_{u/v} - (e_{u/v} - 1)$.
- For $v \notin B$: $\delta_{u/w} + e_{u/w}\delta_{w/v} = \delta_{u/v}$.

**Permanent-cost monotonicity (`local conditional deduction`):** Because both $E_{M/L}(B_L)$ and $E_{L/K}(B)$ are effective, $\pi_{M/L}^* E_{L/K}(B) \le E_{M/K}(B)$ coefficientwise. Thus **no subsequent field extension $M/L$ can cancel or reduce a defect already incurred in $L/K$** (confirming `brox/main/checkpoints/F0-5c-A-kummer-frobenius.md:L170`). Note that **U5** is essential: enlarging the intermediate boundary from $B_L$ to $B_L' = B_L + [w]$ at a newly ramified prime $w \notin B_L$ breaks the cocycle identity for $B$ (negative control NC3b).

### 3.4 Audit of Normalized Degree Identity and Exact Prime-by-Prime Equivalence (`brox/main/manuscript/02-logarithmic.md:L78-L84`)

For any finite-prime divisor $D = \sum_v n_v [v]$ on $\operatorname{Spec}\mathcal{O}_K$, define its normalized degree
$$\deg_{\mathrm{norm}, K}(D) := \frac{1}{[K:\mathbb{Q}]} \sum_v n_v \log Nv.$$
By `brox/main/manuscript/00-framework.md:L36` and **C5** (**U3**),
$$\deg_{\mathrm{norm}, K}(\mathcal{C}_K(B)) = \frac{1}{[K:\mathbb{Q}]}\sum_{v \in B} \log Nv + \frac{1}{[K:\mathbb{Q}]}\log N_{K/\mathbb{Q}}(\mathfrak{D}_{K/\mathbb{Q}}) = r_K(B) + d_K.$$
For any finite prime $v$ of $K$, using $Nw = (Nv)^{f_{w/v}}$ and **C2** ($\sum_{w \mid v} e_{w/v} f_{w/v} = [L:K]$):
$$\deg_{\mathrm{norm}, L}(\pi^*[v]) = \frac{1}{[L:\mathbb{Q}]}\sum_{w \mid v} e_{w/v} f_{w/v} \log Nv = \frac{[L:K]}{[L:\mathbb{Q}]} \log Nv = \frac{1}{[K:\mathbb{Q}]} \log Nv = \deg_{\mathrm{norm}, K}([v]).$$
By $\mathbb{Z}$-linearity, $\deg_{\mathrm{norm}, L}(\pi^*\mathcal{C}_K(B)) = r_K(B) + d_K$. Applying $\deg_{\mathrm{norm}, L}$ to Theorem L3 yields (`brox/main/manuscript/02-logarithmic.md:L81`):
$$r_L(B_L) + d_L = r_K(B) + d_K + \frac{1}{[L:\mathbb{Q}]} \sum_w E_w \log Nw.$$

**Exact prime-by-prime rational equivalence (`local conditional deduction`):** Because $\log Nw = f_{w/p} \log p$ for $w \mid p$ and $\{\log p : p \text{ prime}\}$ is $\mathbb{Q}$-linearly independent (**C1**), `brox/main/manuscript/02-logarithmic.md:L81` is equivalent to the exact rational identity at every rational prime $p$:
$$\frac{1}{[L:\mathbb{Q}]} \sum_{w \mid p} (1_{w \in B_L} + \delta_{w/p}) f_{w/p} = \frac{1}{[K:\mathbb{Q}]} \sum_{v \mid p} (1_{v \in B} + \delta_{v/p}) f_{v/p} + \frac{1}{[L:\mathbb{Q}]} \sum_{w \mid p} E_w f_{w/p}.$$
This allows exact floating-point-free verification in `studies/Different/Different.py`.

### 3.5 Sharp Global Wild-Excess Bounds: Galois vs. Non-Galois (`local conditional deduction`)

Let $L/K$ be an extension of number fields of degree $n = [L:K]$, unramified outside $B$, and let
$$\Delta_{\mathrm{wild}}(L/K, B) := (r_L(B_L) + d_L) - (r_K(B) + d_K) = \frac{1}{[L:\mathbb{Q}]} \sum_{w \mid v \in B} \big(\delta_{w/v} - (e_{w/v} - 1)\big) \log Nw.$$
At any rational prime $p$, Section 3.1 gives $E_w \le v_w(e_{w/v}) = e_{w/p} v_p(e_{w/v})$, so the $p$-component satisfies
$$\Delta_{\mathrm{wild}, p}(L/K, B) \le \frac{1}{[L:\mathbb{Q}]} \sum_{w \mid p} e_{w/p} f_{w/p} v_p(e_{w/v}) \log p \le \left(\max_{w \mid p} v_p(e_{w/v})\right) \log p,$$
using $\sum_{w \mid p} e_{w/p} f_{w/p} = [L:\mathbb{Q}]$ (**C2**), **independently of the base field $K$ and its own ramification at $p$**. Three sharp consequences follow:

1. **Single-prime wild bound (always valid):** Since $e_{w/v} \le n$, $\Delta_{\mathrm{wild}, p} \le \lfloor \log_p n \rfloor \log p \le \log n$. In particular, if $L/K$ is wildly ramified above at most one rational prime, $\Delta_{\mathrm{wild}} \le \log n$ holds even without Galoisness.
2. **Galois global bound (auditing DSR1, `brox/main/manuscript/14-controlled-descent.md:L51-L59`):** If $L/K$ is **Galois**, then $e_{w/v} \mid n$ for every $w \mid v$, so $v_p(e_{w/v}) \le v_p(n)$, and summing over all primes $p$ yields
   $$\Delta_{\mathrm{wild}}(L/K, B) \le \sum_{p \mid n} v_p(n) \log p = \log [L:K].$$
   DSR1 (`brox/main/manuscript/14-controlled-descent.md:L51`) explicitly invokes Galoisness of $E/K$ for this step; our audit confirms the proof is completely valid under Galoisness.
3. **Non-Galois global bound and failure of $\log[L:K]$:** For an arbitrary (non-Galois) extension $L/K$ of degree $n$, different primes $p \le n$ can have local ramification indices divisible by different prime powers $\le n$. Summing over $p \le n$ gives the unconditional bound
   $$\Delta_{\mathrm{wild}}(L/K, B) \le \sum_{p \le n} \lfloor \log_p n \rfloor \log p = \log \operatorname{lcm}(1, 2, \dots, n) = \psi(n),$$
   where $\psi$ is Chebyshev's second function ($\psi(n) \sim n$ as $n \to \infty$, far larger than $\log n$). For $n \in \{1, 2\}$, every extension is Galois, so $\Delta_{\mathrm{wild}} \le \log n$ always holds. At the minimal non-Galois degree $n = 3$, at $p = 2$ at most $e_1 = 2$ (out of $3$) can be wildly ramified, bounding $\Delta_{\mathrm{wild}, 2} \le \frac{2}{3}\log 2$ and $\Delta_{\mathrm{wild}, 3} \le \log 3$, hence $\Delta_{\mathrm{wild}} \le \frac{2}{3}\log 2 + \log 3 > \log 3$ — attained with exact equality by Example W4 below!

---

## 4. Explicit Concrete Tame, Outside-Boundary, Wild, Non-Galois, and Non-Monogenic Examples

Every example below is proved algebraically here (`local conditional deduction`) and verified in exact `int`/`Fraction` arithmetic in `studies/Different/Different.py` (`experiment`).

### 4.1 Example T1a — Tame Boundary-Supported Tower with Mixed Splitting (Exact Conservation)

Take $K_0 = \mathbb{Q} \subset K_1 = \mathbb{Q}(\sqrt{-7}) \subset K_2 = \mathbb{Q}(\zeta_7)$ (degrees $1, 2, 6$; $\operatorname{Disc}(K_1) = -7$, $\operatorname{Disc}(K_2) = -7^5$), with boundary $B = \{5, 7, 11\}$.

- At $p = 5$: $\left(\frac{-7}{5}\right) = \left(\frac{3}{5}\right) = -1$ (inert in $K_1$, $f = 2$); $\operatorname{ord}_7(5) = 6$ (inert in $K_2$, $f = 6$).
- At $p = 11$: $\left(\frac{-7}{11}\right) = \left(\frac{4}{11}\right) = +1$ (splits in $K_1$, two primes with $f = 1$); $\operatorname{ord}_7(11) = 3$ (two primes in $K_2$ with $f = 3$, so each $K_1$-prime stays inert with $f_{K_2/K_1} = 3$).
- At $p = 7$: totally tamely ramified: $e_{K_1/\mathbb{Q}} = 2, \delta_{K_1/\mathbb{Q}} = 1$; $e_{K_2/K_1} = 3, \delta_{K_2/K_1} = 2$; $e_{K_2/\mathbb{Q}} = 6, \delta_{K_2/\mathbb{Q}} = 5 = 2 + 3\cdot 1$.

All primes over $B$ are unramified or tamely ramified, and all extensions are unramified outside $B$. Hence $E_{K_1/\mathbb{Q}}(B) = 0$, $E_{K_2/K_1}(B_{K_1}) = 0$, $E_{K_2/\mathbb{Q}}(B) = 0$:

| Field $K$ | $[K:\mathbb{Q}]$ | $r_K(B_K)$ | $d_K$ | $r_K(B_K) + d_K$ |
|---|---|---|---|---|
| $\mathbb{Q}$ | $1$ | $\log 5 + \log 7 + \log 11$ | $0$ | $\log 5 + \log 7 + \log 11$ |
| $\mathbb{Q}(\sqrt{-7})$ | $2$ | $\log 5 + \frac{1}{2}\log 7 + \log 11$ | $\frac{1}{2}\log 7$ | $\log 5 + \log 7 + \log 11$ |
| $\mathbb{Q}(\zeta_7)$ | $6$ | $\log 5 + \frac{1}{6}\log 7 + \log 11$ | $\frac{5}{6}\log 7$ | $\log 5 + \log 7 + \log 11$ |

*Negative control NC3a:* Replacing the reduced pullback $B_{K_1}$ by the unreduced pullback $\pi^* B$ puts coefficient $2$ at $\mathfrak{p}_7$, yielding $2 + 1 = 3 \ne 2 + 0$ and breaking Theorem L3 by $e - 1 = 1$.

### 4.2 Example T1b — Multi-Step Tame 2-Tower Inside $\mathbb{Q}(\zeta_{17})$

Since $\operatorname{Gal}(\mathbb{Q}(\zeta_{17})/\mathbb{Q}) \cong C_{16}$, there is a unique tower $\mathbb{Q} = L_0 \subset L_1 \subset L_2 \subset L_3 \subset L_4 = \mathbb{Q}(\zeta_{17})$ with $[L_i : \mathbb{Q}] = 2^i$, unramified outside $17$ and totally tamely ramified at $17$ ($e_i = 2^i$, $f_i = 1$, $\delta_i = 2^i - 1$ since $17 \nmid 2^i$). For $B = \{17\}$, every step has $e_{L_{i+1}/L_i} = 2$, $\delta_{L_{i+1}/L_i} = 1$, $E_{L_{i+1}/L_i}(B_{L_i}) = 0$, and at every level $0 \le i \le 4$:
$$r_{L_i}(B_{L_i}) = 2^{-i}\log 17, \qquad d_{L_i} = (1 - 2^{-i})\log 17, \qquad r_{L_i}(B_{L_i}) + d_{L_i} = \log 17.$$
The reduced conductor shrinks exponentially to $0$ while the normalized discriminant rises to match it, conserving the total budget identically.

### 4.3 Example O1 — Outside-Boundary Tame Ramification & Cocycle Check

Take the same tower $\mathbb{Q} \subset K_1 = \mathbb{Q}(\sqrt{-7}) \subset K_2 = \mathbb{Q}(\zeta_7)$, now with $B = \{5\}$ so that $7 \notin B$. Even though $7$ is tamely ramified at both steps, $v = 7 \notin B$ triggers the second branch of Theorem L3:
- Step 1 ($K_1/\mathbb{Q}$): $E_{K_1/\mathbb{Q}}(B) = 1[\mathfrak{p}_7]$, normalized cost $\frac{1}{2}\log 7$.
- Step 2 ($K_2/K_1$ with $B_{K_1} = \{\mathfrak{p}_5\}$): $E_{K_2/K_1}(B_{K_1}) = 2[\mathfrak{q}_7]$, normalized cost $\frac{2}{6}\log 7 = \frac{1}{3}\log 7$.
- Direct ($K_2/\mathbb{Q}$): $E_{K_2/\mathbb{Q}}(B) = 5[\mathfrak{q}_7]$, normalized cost $\frac{5}{6}\log 7$.
- Cocycle verification: $E_{K_2/\mathbb{Q}}(B) = 5[\mathfrak{q}_7] = 2[\mathfrak{q}_7] + 3 \cdot 1[\mathfrak{q}_7] = E_{K_2/K_1}(B_{K_1}) + \pi_{K_2/K_1}^* E_{K_1/\mathbb{Q}}(B)$, and $\frac{1}{2}\log 7 + \frac{1}{3}\log 7 = \frac{5}{6}\log 7$.

*Negative control NC3b:* Enlarging $B_{K_1}$ to $B_{K_1}' = \{\mathfrak{p}_5, \mathfrak{p}_7\}$ mid-tower gives $E_{K_2/K_1}(B_{K_1}') = 0$, breaking the cocycle for $B = \{5\}$ ($5 \ne 0 + 3 \cdot 1$).

### 4.4 Example W1 — Cyclotomic Wild $p$-Towers $K_n = \mathbb{Q}(\zeta_{p^n})$ (Strictly Sub-Maximal Wild Growth)

Fix any prime $p$ and set $B = \{p\}$, $K_0 = \mathbb{Q}$, $K_n = \mathbb{Q}(\zeta_{p^n})$ ($n \ge 1$). Then $[K_n : \mathbb{Q}] = \varphi(p^n) = (p-1)p^{n-1}$, $K_n/\mathbb{Q}$ is unramified outside $p$, totally ramified at $p$ with uniformizer $\pi_n = \zeta_{p^n} - 1$, $f_n = 1$, and $\mathcal{O}_{K_n} = \mathbb{Z}[\zeta_{p^n}]$. Differentiating $X^{p^n} - 1 = (X^{p^{n-1}} - 1)\Phi_{p^n}(X)$ at $X = \zeta_{p^n}$ gives $\Phi_{p^n}'(\zeta_{p^n}) = p^n \zeta_{p^n}^{-1} / (\zeta_p - 1)$ (where $\zeta_p = \zeta_{p^n}^{p^{n-1}}$ has $v_{\pi_n}(\zeta_p - 1) = p^{n-1}$). Therefore:
$$\delta_{K_n/\mathbb{Q}} = v_{\pi_n}(\Phi_{p^n}'(\zeta_{p^n})) = n(p-1)p^{n-1} - p^{n-1} = \big(n(p-1) - 1\big)p^{n-1}.$$
For $n = 1$: $\delta_{K_1/\mathbb{Q}} = p - 2 = e_1 - 1$ (tame, so $E_{K_1/\mathbb{Q}}(\{p\}) = 0$; note for $p=2$, $K_1 = \mathbb{Q}$ and $\delta = 0$). For every wild step $K_{n+1}/K_n$ ($n \ge 1$, $e_{K_{n+1}/K_n} = p$), transitivity (**C3**) gives
$$\delta_{K_{n+1}/K_n} = \delta_{K_{n+1}/\mathbb{Q}} - p\,\delta_{K_n/\mathbb{Q}} = (p-1)p^n,$$
yielding exact L3 step defect, cumulative defect, and normalized budget:
$$E_{K_{n+1}/K_n}(B_{K_n}) = (p-1)(p^n - 1), \qquad \text{normalized step cost} = \left(1 - \frac{1}{p^n}\right)\log p < \log p,$$
$$E_{K_n/\mathbb{Q}}(\{p\}) = \big((n-1)(p-1) - 1\big)p^{n-1} + 1, \qquad r_{K_n}(B_{K_n}) + d_{K_n} = \left(n - \frac{1}{p-1} + \frac{1}{(p-1)p^{n-1}}\right)\log p.$$
Cocycle check: $(p-1)(p^n-1) + p\big(((n-1)(p-1)-1)p^{n-1} + 1\big) = (n(p-1)-1)p^n + 1 = E_{K_{n+1}/\mathbb{Q}}(\{p\})$.

Explicit numerical values at $p = 2$ and $p = 3$ (verified in `Different.py` for $p \in \{2,3,5,7\}$, $n \le 6$):

| Tower | Level $n$ | $[K_n:\mathbb{Q}]$ | $\delta_{K_n/\mathbb{Q}}$ | Step $E_{K_n/K_{n-1}}$ | Step norm. cost | $r_{K_n} + d_{K_n}$ |
|---|---|---|---|---|---|---|
| $\mathbb{Q}(\zeta_{2^n})$ | $1$ ($\mathbb{Q}$) | $1$ | $0$ | $0$ | $0$ | $1\cdot\log 2$ |
| $\mathbb{Q}(\zeta_{2^n})$ | $2$ ($\mathbb{Q}(i)$) | $2$ | $2$ | $1$ | $\frac{1}{2}\log 2$ | $\frac{3}{2}\log 2$ |
| $\mathbb{Q}(\zeta_{2^n})$ | $3$ ($\mathbb{Q}(\zeta_8)$) | $4$ | $8$ | $3$ | $\frac{3}{4}\log 2$ | $\frac{9}{4}\log 2$ |
| $\mathbb{Q}(\zeta_{2^n})$ | $4$ ($\mathbb{Q}(\zeta_{16})$) | $8$ | $24$ | $7$ | $\frac{7}{8}\log 2$ | $\frac{25}{8}\log 2$ |
| $\mathbb{Q}(\zeta_{3^n})$ | $1$ ($\mathbb{Q}(\zeta_3)$) | $2$ | $1$ | $0$ (tame) | $0$ | $1\cdot\log 3$ |
| $\mathbb{Q}(\zeta_{3^n})$ | $2$ ($\mathbb{Q}(\zeta_9)$) | $6$ | $9$ | $4$ | $\frac{2}{3}\log 3$ | $\frac{5}{3}\log 3$ |
| $\mathbb{Q}(\zeta_{3^n})$ | $3$ ($\mathbb{Q}(\zeta_{27})$) | $18$ | $45$ | $16$ | $\frac{8}{9}\log 3$ | $\frac{23}{9}\log 3$ |

Every wild step $K_{n+1}/K_n$ lies strictly below Serre's upper bound $\log p$ by $p^{-n}\log p$, while the cumulative budget still diverges linearly with slope $+1\cdot\log p$ per step.

### 4.5 Example W2 — Radical Eisenstein Wild $p$-Towers $K_n = \mathbb{Q}(p^{1/p^n})$ (Maximal Wild Growth, Matching AKS10)

Fix any prime $p$, $B = \{p\}$, and set $K_n = \mathbb{Q}(\pi_n)$ with $\pi_n = p^{1/p^n}$ and minimal polynomial $E_n(T) = T^{p^n} - p$ ($n \ge 0$, $[K_n:\mathbb{Q}] = p^n$).
- **Global monogenicity proof:** $E_n(T)$ is Eisenstein at $p$, so $E_n$ is irreducible and $\mathbb{Z}[\pi_n]$ is maximal at $p$. Its polynomial discriminant is $\Delta(E_n) = (-1)^{p^n(p^n-1)/2} (p^n)^{p^n} (-p)^{p^n - 1} = \pm p^{(n+1)p^n - 1}$, a pure power of $p$, so $\mathbb{Z}[\pi_n]$ is automatically maximal at every prime $q \ne p$ as well. Hence $\mathcal{O}_{K_n} = \mathbb{Z}[\pi_n]$ globally, $K_n/\mathbb{Q}$ is unramified outside $p$, and $p$ is totally ramified with $e_n = p^n, f_n = 1$.
- **Exact different and L3 defect:** $E_n'(\pi_n) = p^n \pi_n^{p^n - 1}$, so
  $$\delta_{K_n/\mathbb{Q}} = v_{\pi_n}(p^n \pi_n^{p^n - 1}) = n p^n + p^n - 1 = (n+1)p^n - 1,$$
  attaining Serre's upper bound $e_n - 1 + v_{\pi_n}(e_n)$ **with equality** at every $n$. At each step $K_{n+1}/K_n$ (Eisenstein polynomial $T^p - \pi_n$ over $\mathcal{O}_{K_n}$),
  $$\delta_{K_{n+1}/K_n} = p^{n+1} + p - 1, \qquad E_{K_{n+1}/K_n}(B_{K_n}) = p^{n+1}, \qquad \text{normalized step cost} = \frac{p^{n+1}}{p^{n+1}}\log p = \mathbf{1\cdot\log p}.$$
  Cumulatively, $E_{K_n/\mathbb{Q}}(\{p\}) = n p^n$ (cocycle: $(n+1)p^{n+1} = p^{n+1} + p(n p^n)$), $r_{K_n}(B_{K_n}) = p^{-n}\log p$, $d_{K_n} = (n + 1 - p^{-n})\log p$, and
  $$r_{K_n}(B_{K_n}) + d_{K_n} = (n + 1)\log p = r_{\mathbb{Q}}(\{p\}) + n\log p.$$
- **Exact match with AKS10 (`brox/main/research/grh-comparison/84-ramified-prismatic-base-and-marked-log-comparison.md:L37-L40`):** Setting $d = 1, \delta_0 = 0, D_n = p^n$ in AKS10's tower formula gives $(\delta_n + 1 - D_n)/D_n = n$, identically matching the normalized L3 wild defect $E_{K_n/\mathbb{Q}}(\{p\})/[K_n:\mathbb{Q}] = n$ in units of $\log p$.

### 4.6 Example W3 — Wild $C_2 \times C_2$ Diamond (Path-Dependence of Step Costs vs. Cocycle Invariance)

Consider $M = \mathbb{Q}(\zeta_8) = \mathbb{Q}(i, \sqrt{2})$ over $\mathbb{Q}$ with $B = \{2\}$. All three quadratic subfields $\mathbb{Q}(i)$, $\mathbb{Q}(\sqrt{2})$, $\mathbb{Q}(\sqrt{-2})$ have $e = 2, f = 1$ at $p = 2$, yet different wild differents:
- $\mathbb{Q}(i)$ ($\operatorname{Disc} = -4 = -2^2$): $\delta = 2$, $E = 1$, normalized cost $\frac{1}{2}\log 2$ (strictly below Serre's bound $\log 2$).
- $\mathbb{Q}(\sqrt{2})$ ($\operatorname{Disc} = 8 = 2^3$): $\delta = 3$, $E = 2$, normalized cost $\log 2$ (attains Serre's bound).
- $M = \mathbb{Q}(\zeta_8)$ ($\operatorname{Disc} = 256 = 2^8$): $\delta_{M/\mathbb{Q}} = 8$, $E_{M/\mathbb{Q}}(\{2\}) = 5$, total normalized cost $\frac{5}{4}\log 2$.

Comparing the two intermediate paths in the diamond:
- **Path 1 ($\mathbb{Q} \to \mathbb{Q}(i) \to \mathbb{Q}(\zeta_8)$):** $\delta_{M/\mathbb{Q}(i)} = 8 - 2(2) = 4$, $E_{M/\mathbb{Q}(i)} = 3$, step costs $\frac{1}{2}\log 2 + \frac{3}{4}\log 2 = \frac{5}{4}\log 2$ ($5 = 3 + 2\cdot 1$).
- **Path 2 ($\mathbb{Q} \to \mathbb{Q}(\sqrt{2}) \to \mathbb{Q}(\zeta_8)$):** $\delta_{M/\mathbb{Q}(\sqrt{2})} = 8 - 2(3) = 2$, $E_{M/\mathbb{Q}(\sqrt{2})} = 1$, step costs $\log 2 + \frac{1}{4}\log 2 = \frac{5}{4}\log 2$ ($5 = 1 + 2\cdot 2$).

This proves concretely that in wild ramification, $\delta_{w/v}$ is not determined by $e_{w/v}$ alone, while Theorem L3's cocycle forces every path to the same total budget.

### 4.7 Example W4 — Minimal Non-Galois Counterexample to $\Delta_{\mathrm{wild}} \le \log[L:K]$ (NC3c)

Let $f(x) = x^3 - 9x + 6 \in \mathbb{Z}[x]$ and $L = \mathbb{Q}(\alpha) = \mathbb{Q}[x]/(f(x))$ ($[L:\mathbb{Q}] = 3$), with $B = \{2, 3\}$.

**Exact algebraic proof of $\mathcal{O}_L$, $\operatorname{Disc}(L)$, and local differents (`local conditional deduction`, verified in `Different.py`):**
1. **Polynomial discriminant:** $\Delta(f) = -4(-9)^3 - 27(6)^2 = 2916 - 972 = 1944 = 2^3 \cdot 3^5$. No prime outside $\{2, 3\}$ divides $\Delta(f)$, so $L/\mathbb{Q}$ is unramified outside $B = \{2, 3\}$.
2. **At $p = 3$:** $f(x) = x^3 - 9x + 6$ is Eisenstein at $3$, hence irreducible over $\mathbb{Q}$ and $\mathbb{Q}_3$; $\mathbb{Z}[\alpha]$ is maximal at $3$, $(3) = \mathfrak{q}^3$ with $e = 3, f = 1$, and $f'(\alpha) = 3(\alpha^2 - 3)$ has $v_\mathfrak{q}(f'(\alpha)) = 3 + \min(2, 3) = 5$, so $\delta_{\mathfrak{q}/3} = 5$ and $E_\mathfrak{q} = 5 - (3 - 1) = 3$.
3. **At $p = 2$:** $f(x) \equiv x^3 + x = x(x+1)^2 \pmod 2$. Since $f(6) = 168 \equiv 0 \pmod 8$ and $f'(6) = 99 \equiv 1 \pmod 2$, Hensel's lemma yields a unique root $\alpha_0 \in \mathbb{Z}_2$ with $\alpha_0 \equiv 6 \pmod 8$. Factor $f(x) = (x - \alpha_0)g(x)$ in $\mathbb{Z}_2[x]$ with $g(x) = x^2 + \alpha_0 x + (\alpha_0^2 - 9)$. Substituting $x = y + 1$ gives
   $$g(y + 1) = y^2 + (2 + \alpha_0)y + (\alpha_0^2 + \alpha_0 - 8).$$
   Since $\alpha_0 \equiv 6 \pmod 8$, we have $2 + \alpha_0 \equiv 0 \pmod 8$ ($v_2(2 + \alpha_0) \ge 3$) and $\alpha_0^2 + \alpha_0 - 8 \equiv 36 + 6 - 8 = 34 \equiv 2 \pmod 4$. Thus $g(y + 1)$ is Eisenstein at $2$! Therefore $\mathbb{Z}_2[x]/(f(x)) \cong \mathbb{Z}_2 \times \mathbb{Z}_2[y]/(g(y+1))$ is already maximal at $2$, $(2) = \mathfrak{p}_1^2 \mathfrak{p}_2$ with $(e_1, f_1) = (2, 1)$ and $(e_2, f_2) = (1, 1)$, and at $\mathfrak{p}_1$:
   $$\delta_{\mathfrak{p}_1/2} = v_{\mathfrak{p}_1}(2y + (2 + \alpha_0)) = \min(2 + 1,\, 2 v_2(2 + \alpha_0)) = \min(3, \ge 6) = 3, \qquad E_{\mathfrak{p}_1} = 3 - 1 = 2, \qquad E_{\mathfrak{p}_2} = 0.$$
4. **Global maximality and L3 budget:** Since $\mathbb{Z}[\alpha]$ is maximal at both $2$ and $3$ and $\Delta(f) = 2^3 \cdot 3^5$, we have $\mathcal{O}_L = \mathbb{Z}[\alpha]$ and $\operatorname{Disc}(L) = 2^3 \cdot 3^5$. Over $B = \{2, 3\}$:
   - $r_{\mathbb{Q}}(B) + d_{\mathbb{Q}} = \log 2 + \log 3$;
   - $r_L(B_L) = \frac{1}{3}(2\log 2 + \log 3) = \frac{2}{3}\log 2 + \frac{1}{3}\log 3$;
   - $d_L = \frac{1}{3}(3\log 2 + 5\log 3) = \log 2 + \frac{5}{3}\log 3$;
   - $r_L(B_L) + d_L = \frac{5}{3}\log 2 + 2\log 3 = (\log 2 + \log 3) + \left(\frac{2}{3}\log 2 + \log 3\right)$.
5. **Rejection of the Galois bound $\le \log[L:\mathbb{Q}]$ (NC3c):**
   $$\Delta_{\mathrm{wild}}(L/\mathbb{Q}, \{2, 3\}) = \frac{2}{3}\log 2 + \log 3 > \log 3 = \log[L:\mathbb{Q}],$$
   verified in exact integers by $(2^{2/3} \cdot 3)^3 = 2^2 \cdot 3^3 = 108 > 27 = 3^3$ (while satisfying the non-Galois Chebyshev bound $\log\operatorname{lcm}(1, 2, 3) = \log 6$ since $108 \le 216 = 6^3$).

### 4.8 Example M1 — Non-Monogenic Dedekind Cubic (Verifying C5 & L3 Without Global Monogenicity)

Let $L = \mathbb{Q}(\alpha)$ where $\alpha^3 - \alpha^2 - 2\alpha - 8 = 0$ (Dedekind's classical non-monogenic cubic).
- $\Delta(x^3 - x^2 - 2x - 8) = -2012 = -2^2 \cdot 503$, where $503$ is prime.
- Setting $\theta = (\alpha^2 + \alpha)/2$, direct matrix computation (`Different.py`) verifies $\theta$ satisfies the monic integer polynomial $y^3 - 3y^2 - 10y - 8 = 0$ and the $\mathbb{Z}$-lattice $\mathbb{Z} \oplus \mathbb{Z}\alpha \oplus \mathbb{Z}\theta$ is closed under multiplication ($\alpha^2 = -\alpha + 2\theta$, $\alpha\theta = 4 + 2\theta$, $\theta^2 = 6 + 2\alpha + 3\theta$) with index $2$ over $\mathbb{Z}[\alpha]$, hence discriminant $-2012/2^2 = -503$ (squarefree!). Thus $\mathcal{O}_L = \mathbb{Z} \oplus \mathbb{Z}\alpha \oplus \mathbb{Z}\theta$ and $\operatorname{Disc}(L) = -503$.
- Reducing the multiplication table modulo $2$ gives $\alpha^2 \equiv \alpha, \alpha\theta \equiv 0, \theta^2 \equiv \theta$, admitting three distinct $\mathbb{F}_2$-algebra homomorphisms $(0,0), (0,1), (1,0)$ to $\mathbb{F}_2$, so $\mathcal{O}_L/2\mathcal{O}_L \cong \mathbb{F}_2^3$ and $(2) = \mathfrak{p}_1\mathfrak{p}_2\mathfrak{p}_3$ splits completely (proving $\mathcal{O}_L$ cannot be monogenic over $\mathbb{Z}$).
- Modulo $503$, $x^3 - x^2 - 2x - 8 \equiv (x - 299)(x - 354)^2 \pmod{503}$, so $(503) = \mathfrak{q}_1^2 \mathfrak{q}_2$ is tamely ramified with $\delta_{\mathfrak{q}_1/503} = 1$, $\delta_{\mathfrak{q}_2/503} = 0$.
- For $B = \{2, 503\}$: $r_L(B_L) = \frac{1}{3}(3\log 2 + 2\log 503) = \log 2 + \frac{2}{3}\log 503$ and $d_L = \frac{1}{3}\log 503$, summing to $\log 2 + \log 503 = r_{\mathbb{Q}}(B) + d_{\mathbb{Q}}$ with $E_{L/\mathbb{Q}}(B) = 0$.

---

## 5. Cross-Chapter Interface Audit in the source notes (`Brox reconstruction` & `Alpöge statement` Cross-Checks)

Auditing every downstream citation of `02-logarithmic.md` across `brox/main/` confirms consistency and isolates the open P0 gap:

1. **`brox/main/manuscript/01-cyclotomic.md:L103-L114` (C4):** Explains *why* Chapter 2 introduces logarithmic boundary divisors: reduced support $C_n(q) = \prod_{p \mid n}\Phi_p(q)$ satisfies $C_{mn} = \operatorname{lcm}(C_m, C_n)$ (idempotent union), not the multiplicative Tate cocycle $C_p(q)C_p(q^p) = \Phi_p\Phi_{p^2} \ne \Phi_p = C_{p^2}$.
2. **`brox/main/manuscript/03-global-comparison.md:L37-L83` (G1–G2 & F0.5):** Explicitly warns (`L66`) that the match of the triangular weight $s_N$ between the jet bundle determinant $\widehat{\deg}\bigoplus_{j=0}^{N-1} L_P^{\otimes j} = s_N \widehat{\deg} L_P$ and L2's local modification index $Q^{s_N}$ does **not** construct a comparison map or prove abc/GP.
3. **`brox/main/manuscript/14-controlled-descent.md:L35-L59` (DSR1) & `brox/main/manuscript/44-multimarked-conditional-transfer.md:L37`:** Apply L3 to a **Galois** splitting/stable-reduction field $E/K$ of degree dividing $M_{g,n}$ (or $m!$), unramified outside $B^+ = B \cup \{v \mid 15\}$ (or $B$ in genus $0$). Because $E/K$ is Galois, our Section 3.5 verifies the bound $r_E(B_E) + d_E \le r_K(B) + d_K + \log M_{g,n} + \log 15$ (`brox/main/manuscript/14-controlled-descent.md:L22`) is sound; our Example W4 shows the Galois hypothesis cannot be dropped without weakening $\log M_{g,n}$ to $\log\operatorname{lcm}(1, \dots, M_{g,n})$.
4. **`brox/main/manuscript/24-number-field-quotients.md:L70-L95` (NF2–NF3) & `brox/main/checkpoints/F0-5c-A3-ramified-transverse.md:L70-L92` (A18):** Tensor the relaxed quotient $T_K$ by $\mathfrak{D}_{K/\mathbb{Q}}^{-1}$ to get $\widehat{\deg}_{\mathrm{norm}}\mathcal{T}_K = r_K + d_K - h_2(a:b:c) + \frac{1}{2}\log 3$, whose extension jump under $E/K$ is exactly L3's normalized excess $[E:\mathbb{Q}]^{-1}\sum_w E_w \log Nw \ge 0$ (`brox/main/manuscript/24-number-field-quotients.md:L91-L95`). Both chapters correctly note this is a normalized-degree identity, not a naive base-change isomorphism of the integral lattices (matching our Section 2.3).
5. **`brox/main/research/grh-comparison/84-ramified-prismatic-base-and-marked-log-comparison.md:L16-L40` (AKS10) & `brox/main/research/grh-comparison/85-uniformizer-free-base-and-marked-galois-cotangent.md:L51-L83` (AKS15):** Quantify the exact logarithmic cotangent determinant charge on radical Breuil–Kisin prism towers: $(\delta_n + 1 - D_n)/D_n = (\delta_0 + 1)/d - 1 + n$, matching our Example W2 ($+1\cdot\log p$ per radical step) and showing that the wild tower excess cannot simply be renormalized away without paying the multiplication index $n D_n$.
6. **`brox/main/checkpoints/F0-5c-A-kummer-frobenius.md:L166-L170` (A7):** Correctly applies L3's permanent-cost monotonicity (Section 3.3) to show that moving-point Frobenius powers introduce linear-height new support whose combined conductor-plus-discriminant cost cannot be erased by any further field extension.
7. **Target specifications in `library/Waterloo-statements.pdf` (`Alpöge statement`, pp. 3, 5–6, 11, 14):** Eqs. (2)–(3) (p. 3) define $h(x)$ and $\operatorname{lrad}(x)$ matching L1 and `brox/main/manuscript/00-framework.md:L31,L36`; eqs. (10)–(16) (pp. 5–6) state rational, number-field, and relative abc with $\operatorname{lrad}(x) + \log|D_F|/[F:\mathbb{Q}]$ (the exact normalized quantity tracked by L3); eq. (35) (p. 11) and eqs. (45)–(47) (p. 14) state pointed-curve and Vojta inequalities. F0.4 (`brox/main/manuscript/02-logarithmic.md:L1-L84`) calibrates the right-hand arithmetic budget of these target statements only; it proves none of them.
8. **Comparison note with Round 078 local Lean replay (comparison only, NOT a premise of our audit):** `rounds/078/Labs.md:L13` and `rounds/078/tame.txt:L50-L59,L100-L105` record a local Lean 4.35 replay (`tame_log_balance`, `charge_le_different`, `emultiplicity_differentIdeal_eq_ramificationIdx_sub_one`) verifying at a single prime of a finite torsion-free separable extension of Dedekind domains that $\delta_{w/v} \ge e_{w/v} - 1$ generally and $\delta_{w/v} = e_{w/v} - 1$ when the residue extension is separable and $p_v \nmid e_{w/v}$. As `rounds/078/Labs.md:L13` explicitly records, that replay does **not** sum over places, prove the wild strict converse ($\delta_{w/v} \ge e_{w/v}$ when $p_v \mid e_{w/v}$), prove tower functoriality, establish L2 coordinate independence, or construct a global comparison. Our independent reading of `brox/main/manuscript/02-logarithmic.md:L1-L84` in Sections 1–4 neither depends on nor imports `rounds/078/Labs.md` or `rounds/078/tame.txt`, and covers all five missing pieces (wild converse + Serre upper bound in Section 3.1, tower cocycle in Section 3.3, global normalized sum in Section 3.4, L2 coordinate/ramification audit in Section 2, and explicit wild towers W1–W4 in Section 4).

---

## 6. Exact Computation Audit (`studies/Different/Different.py`, `experiment`)

`studies/Different/Different.py` uses Python's standard library only (`int` and `Fraction`; zero floating-point operations) and checks:
- **L1 (`9,353` exact checks + `1` negative control NC1):** All coprime positive triples $(a, b, c)$ with $c \le 60$ plus $(1, 2\cdot 3^7, 5^4\cdot 7)$ and Reyssat $(2, 3^{10}\cdot 109, 23^5)$; NC1 passes $(5, -2, 3)$ into `validate_L1_triple` and confirms rejection of $H(x) = |c|$.
- **L2 (`916` exact checks + `4` negative controls NC2a–NC2d):** Base DVR $\mathbb{Z}_p$ ($p \in \{2,3,5,7,11\}$, depths $k \in \{1,2,3,4\}$, unit scalings, uniformizer changes, cubic boundary-preserving coordinate changes, jet direct sums $0 \le N \le 12$), unramified $\mathbb{Z}_2[\zeta_3]/\mathbb{Z}_2$, ramified $\mathbb{Z}_3[\sqrt{3}]/\mathbb{Z}_3$, plus rejection of unit inputs (NC2a), element-level linearity/additivity and $j=2$ quotient triviality (NC2b), wrong jet sum $\delta(t^j)$ (NC2c), and Kummer power compatibility $t \mapsto t^2$ (NC2d).
- **L3 (`1,529` exact checks + `3` negative controls NC3a–NC3c):** Exact prime-by-prime `Fraction` verification of Examples T1a, T1b, O1, W1 ($p \in \{2,3,5,7\}, n \le 6$), W2 ($p \in \{2,3,5,7\}, n \le 6$), W3 (both diamond paths), W4 (Hensel lift to $2^{12}$, shifted Eisenstein verification, exact integer inequality $108 > 27$), and M1 (exact integral multiplication table of $\mathcal{O}_L = \mathbb{Z}[1,\alpha,(\alpha^2+\alpha)/2]$, mod-$2$ splitting, mod-$503$ factorization). Negative controls verify rejection of unreduced $\pi^* B$ (NC3a), mid-tower boundary enlargement breaking the cocycle (NC3b), and the Galois bound $\le \log 3$ on non-Galois W4 (NC3c; also runnable standalone via `--fail-control`, exiting with code `1` and `AssertionError: Wild excess beats log(3): 108 > 27 (exponent M=3)`).
