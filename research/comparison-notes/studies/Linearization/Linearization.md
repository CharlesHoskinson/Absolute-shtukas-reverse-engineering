# Analysis of `rounds/081/Quotient.md`, Wild Contribution Accounting, and Representation-Independence Counterexamples

**Primary targets:** `rounds/081/Quotient.md` (`L1-L41`), IR55 (`brox/f3bcdeb3/research/independent/57-qwitt-euler.md`), IR47 (`brox/d9acfe0d/research/independent/49-logarithmic-lines.md`), `brox/d9acfe0d/checkpoints/CP-IR47-logarithmic-lines.md`, `formal/FrobeniusImage.lean`, and Chapter 47 (`brox/main/manuscript/47-higher-ramified-qwitt.md`), with cross-checks against Chapter 54 (`brox/main/manuscript/54-qwitt-refinement-and-limit.md`) and IR55a (`brox/f3bcdeb3/research/independent/57a-qwitt-smith.md`).
**Companion exact computation:** `studies/Linearization/Linearization.py` (3,661 positive exact checks passed, 6/6 deliberate failing negative controls caught).

---

## 1. Scope, Inherited Hypotheses, and Notation Bridge

### 1.1 Inherited Hypotheses (Not Re-Proved from Scratch Here)

Every deduction below is conditional on the following explicit inputs from the `$the source notes` sources (none is silently assumed without citation; no global conjectural inequality or finite-sample extrapolation is used):

- **H1 (Local field setup).** $C$ is the ring of integers of a **finite** extension $K/\mathbb{Q}_p$, $U$ is the ring of integers of its maximal unramified subfield $K_0/\mathbb{Q}_p$, $\kappa = C/\mathfrak{m}_C = U/pU$ has $[\kappa:\mathbb{F}_p] = f$, $e = [K:K_0]$ is the absolute ramification index, $\pi$ is a uniformizer of $C$ with monic Eisenstein polynomial $f(T) \in U[T]$ of degree $e$, so $C = U[\pi] \cong U[T]/(f(T))$, and $d = v_\pi(\mathfrak{D}_{K/\mathbb{Q}_p}) = v_\pi(f'(\pi))$ is the different exponent (`rounds/081/Quotient.md:L5`, `brox/f3bcdeb3/research/independent/57-qwitt-euler.md:L7`, `brox/d9acfe0d/research/independent/49-logarithmic-lines.md:L54-L59,L71-L75`).
- **H2 (Wagner $q$-Witt axioms, Brox reconstruction).** For $p$-torsion-free rings $A$, Wagner's absolute truncated $q$-Witt ring $W_j(A) = q\text{-}W_{p^j}(A)$ embeds injectively via the joint ghost map into $\prod_{i=0}^j A[q]/\Phi_{p^i}(q)$ with $W_0(A) = A$, exact sequence $0 \to W_{j-1}(A) \xrightarrow{V_p} W_j(A) \xrightarrow{\mathrm{gh}_1} A[q]/\Phi_{p^j}(q) \to 0$, Frobenius $F_p$ forgetting the top ghost layer, Verschiebung $V_p$ multiplying lower ghosts by $p$ and appending $0$, Teichmüller lift $\tau_j(a)$ having $i$-th ghost $a^{p^{j-i}}$, and unramified surjectivity $F_p : W_k(U) \twoheadrightarrow W_{k-1}(U)$ with saturated inclusion $W_j(U) \subset W_j(C)$ (`brox/main/manuscript/47-higher-ramified-qwitt.md:L7-L14,L21-L27`, `brox/main/manuscript/54-qwitt-refinement-and-limit.md:L7-L26`, `brox/f3bcdeb3/research/independent/57-qwitt-euler.md:L56`).
- **H3 (IR55 polynomial disc decomposition and uniform $N_{j,h}$ bounds).** From H2, IR55 proves $W_j(U[T]) = \bigoplus_{m \ge 0} p^{a_j(m)} M_j(m)$ (`57-qwitt-euler.md:L74-L81`), the specialization map (7) (`57-qwitt-euler.md:L99-L107`), the uniform bound $N_{j,h} \subseteq p^{-c} B_j$ and stabilization $N_{j,h} = N_{j,2c+1}$ for $h \ge 2c+1$ where $c$ is minimal with $p^c(p-1) \ge e$ (`57-qwitt-euler.md:L30,L116-L148`), and the threshold Lemma 3: $N_{j,h} = B_j$ iff $e \le p$ (`57-qwitt-euler.md:L154-L177`).
- **H4 (Positive gap $h \ge 1$).** IR55 states $j \ge 0, h \ge 1$ (`57-qwitt-euler.md:L14`). `rounds/081/Quotient.md:L5` omits stating $h \ge 1$; as proved in Section 4.3 and tested in Negative Control NC1, `Quotient.md:L29` fails at $h = 0$.

### 1.2 Notation Collisions Reconciled Across Sources

| Concept | `rounds/081/Quotient.md` | IR55 (`57-qwitt-euler.md`) | IR47 (`49-logarithmic-lines.md`) |
|---|---|---|---|
| Length convention | $C$-length unless specified (`L5`) | $\mathbb{Z}_p$-length $= f \cdot (\text{$C$-length})$ (`L20-L24`) | $C$-length (`L35-L39,L107,L115`) |
| Symbol $d$ | Different exponent $v_\pi(f'(\pi))$ (`L5`) | Global degree $[F:\mathbb{Q}]$ (`L40`); local different $d_v$ (`L364`) | Global degree $[F:\mathbb{Q}]$ (`L9`); relative different $d_{w/v}$ (`L35`) |
| Symbol $f$ | Residue degree (`L5`), then Eisenstein poly $f(T)$ (`L21`) | Residue degree $f$ / $f_v$ (`L7,L47`) | Eisenstein poly $f(T)$ (`L54`) |
| Unramified base | $U$ (`L5`) | $U$ (`L7`) | $W = W(\kappa_v)$ (`L54`) |
| Stage-0 image / cofiber | $I_h = F_p^h W_h(C)$, $Q_h = C/I_h$ (`L5`) | $I_{h,0}$, $Q_{h,0}$ (`L11-L14`) | Not used directly; uses $C_v^\bullet = [\mathcal{O}_v \xrightarrow{q_v} \mathcal{O}_v]$ (`L82`) |
| Base field of $F$ | Calls $F$ "global field" with $[F:\mathbb{Q}]$ (`L31`) | Number field $F$ (`L40`) | Number field $F$ (`L9`) |

---

## 2. Analysis of `rounds/081/Quotient.md`

| `Quotient.md` lines | Claim audited | Supporting `$the source notes` lines | Audit status and findings |
|---|---|---|---|
| `L1-L3` | Local deduction from IR55 §§2–3 and IR47 §§2–3; uses quotient map on functions and multiplication law; abstract additive group alone is insufficient. | `57-qwitt-euler.md:L54-L150`; `49-logarithmic-lines.md:L52-L135`. | **Passed (minor citation note):** Line 35 also uses IR55 §1 (`57-qwitt-euler.md:L11-L31`) and line 41 reproduces IR55 §4 Lemma 3 (`57-qwitt-euler.md:L154-L177`) / Ch. 54 QL2 (`54-qwitt-refinement-and-limit.md:L56-L58`). |
| `L5` | Setup: $C, U, \pi, e, f, d$; $I_h = F_p^h W_h(C) \subset C$, $Q_h = C/I_h$; $C$-lengths unless specified. | `57-qwitt-euler.md:L7-L14`; `47-higher-ramified-qwitt.md:L8-L9`. | **Gap (omitted bound):** Requires $h \ge 1$ (from `57-qwitt-euler.md:L14`) and $K/\mathbb{Q}_p$ finite so $C = U[\pi]$ and $e, f < \infty$. At $h = 0$, line 29 fails (NC1). |
| `L9-L13` | Specialization of IR55 (6) at $j = 0$ shows $I_h = \operatorname{Span}_U\{p^{h-t} x^{p^t} : 0 \le t \le h, x \in C\}$; disc monomials give $x = \pi^b$ plus $U$; converse via $F_p^h V_p^{h-t} \tau_t(x)$ and unramified surjectivity. | `57-qwitt-euler.md:L56,L74-L81,L87-L99`; `54-qwitt-refinement-and-limit.md:L20`. | **Passed (conditional on H1–H3).** Complete proof in Section 3.1, including elementary Kummer-valuation proof that monomial span $=$ full $U$-span $=$ $\mathbb{Z}_p$-span (even for $f > 1$). |
| `L15` | $U$-derivation $D$ kills $I_h$ iff $p^h D(x) = 0$ for all $x \in C$ (necessity from $t=0$); checked in Lean for the span without q-Witt identification. | `formal/FrobeniusImage.lean:L7-L30`; `rounds/081/lean.txt:L1-L4`. | **Passed (machine-checked for span).** Verified line by line in Section 3.2; Lean axioms are `[propext, Classical.choice, Quot.sound]` only. |
| `L17-L21` | $M_{\mathrm{ord}}(h) := (C \otimes_U Q_h) / \langle [xy] - x[y] - y[x] : x,y \in C \rangle \cong \Omega^1_{C/U}/p^h \cong C/(f'(\pi), p^h)\,d\pi$; canonical map from $\Omega^1_{C/U}$ is iso iff $eh \ge d$; $C$-length $\min(eh, d)$; deliberately quotients IR55 (7). | `57-qwitt-euler.md:L99-L110`; `49-logarithmic-lines.md:L79-L86`. | **Passed with critical lift-quantifier qualification.** Valid **only** when $[xy]=x[y]+y[x]$ runs over **all** $(x,y) \in C \times C$ (including $x \in I_h$). The gloss "using actual lifts on the right. No multiplication of cosets is needed" fails if read as choosing one lift section $\sigma : Q_h \to C$ (Section 6.2, Counterexample 1, NC3). |
| `L25-L27` | Adjoin $L(t)$ ($t \in C \setminus \{0\}$) with $L(tu)=L(t)+L(u)$, $[t]=tL(t)$, $p^h L(t)=0$; represents log derivations over $(U, U^\times)$ into $p^h$-killed targets; equals $C/(\pi f'(\pi), p^h) L(\pi)$. | `49-logarithmic-lines.md:L79-L86`; `formal/FrobeniusImage.lean:L15-L27`. | **Passed (conditional on H1–H4).** Trivial base log condition $L(u)=0$ ($u \in U^\times$) is unstated on `L25` but follows from $[u]=uL(u)=0$ and $u \in C^\times$. Conversely, $p^h L(t)=0$ is indispensable (omitting it gives length $\min(eh+1, d+1)$, Section 4.2, NC2). |
| `L29` | Explicit formulas $L(\pi^n u) = nL(\pi)+u^{-1}[u]$, $[x]=\pi X'(\pi)L(\pi)$; independence from $\pi f'(\pi)=0$; length $\min(eh, d+1)$; absolute marking keeps $L(p)$ when nonzero; image length $\min(eh, d+1)-1$; kernel length $1$ if $eh \le d$ else $0$. | `49-logarithmic-lines.md:L86,L107-L115`; `rounds/081/Tower.md:L3-L18`. | **Passed for $h \ge 1$ (two precision notes).** (i) Fails at $h=0$ (NC1); requires $h \ge 1$. (ii) Well-definedness of $[x]=\pi X'(\pi)L(\pi)$ on $Q_h$ needs **both** $\pi f'(\pi)=0$ (lift independence) **and** $p^h L(\pi)=0$ (vanishing on $I_h$). Kernel length $1$ for $h \ge 1$ is purely wild ($p \mid e$). |
| `L31` | Length is $d+\epsilon$ for $h \ge \lceil(d+\epsilon)/e\rceil$; $d \le e-1+ev_p(e)$ gives sufficient $1+v_p(e)$, sharp for $X^e-p$; global $h = 1 + \lfloor\log_2 [F:\mathbb{Q}]\rfloor$; weighted sum gives $\delta_F + R$ in IR47; no archimedean positivity. | `49-logarithmic-lines.md:L9-L16,L28-L30,L71-L75`; `brox/d9acfe0d/checkpoints/CP-IR47-logarithmic-lines.md:L5-L7`. | **Passed (two minor qualifications).** (i) "global field $F$" with $[F:\mathbb{Q}]$ means **number field** $F$. (ii) Sharpness of $1+v_p(e)$ for $X^e-p$ holds for all $e \ge 2, \epsilon \in \{0,1\}$ and for $e=1, \epsilon=1$; at $e=1, \epsilon=0$, $\lceil 0/1 \rceil = 0$ (though $1$ is the least positive $h \ge 1$). |
| `L35-L37` | For $h \ge c+1$, $I_{j+h,j}/W_j(U) \subset pB_j$, so $\dim_{\mathbb{F}_p}(Q_{j+h,j}/pQ_{j+h,j}) = f(e-1)p^j$. For $h \ge 2c+1$, $N_{j,h}$ stabilizes, so $\ker(Q_{j+h+1,j}\to Q_{j+h,j}) = p^h N/p^{h+1}N$ has $\mathbb{F}_p$-dim $f(e-1)p^j$. Neither detects wild correction. | `57-qwitt-euler.md:L11-L30,L142-L150`; `rounds/081/check.py:L15-L20`. | **Passed (conditional on H2–H3).** Sharpness of $h \ge c+1$ is witnessed by $T^4+2T+2$ at $j=1, h=c=2$ ($p$-rank $5 < 6$, NC4). |
| `L39-L41` | Compare $\pi^p=p$ ($d=2p-1$) and $\pi^p=p(1+\pi)$ ($d=p$) over $\mathbb{Z}_p$: both have $I_h = \mathbb{Z}_p + p^h C$ for all $h$, identical stage-0 additive tower, yet different ordinary differential lengths at $h=2$. | `57-qwitt-euler.md:L154-L177`; `54-qwitt-refinement-and-limit.md:L56-L58`. | **Passed (and strengthened).** By IR55 Lemma 3, the **entire** higher-stage cofiber family $\{Q_{j+h,j}\}_{j\ge 0, h\ge 1}$ is identical for all $e=p$ wild extensions. Moreover, we extend the stage-0 non-determination to $e=p^2>p$ ($T^4-2$ vs $T^4+2T^2+2$, Section 5.3). |

---

## 3. Verification Part (1): Stage-Zero Specialization $I_h$, Generator Span, and `FrobeniusImage.lean`

### 3.1 Proof of the Stage-Zero Span Identity (`Quotient.md:L9-L13`)

**Proposition 3.1 (Conditional on H1–H3).** *At receiving stage $j = 0$ and for every $h \ge 0$, define*
$$S_h^{\mathrm{mono}}(\pi) := \operatorname{Span}_U\{p^{h-t}(\pi^b)^{p^t} : 0 \le t \le h,\; b \ge 0\}, \qquad S_h := \operatorname{Span}_U\{p^{h-t} x^{p^t} : 0 \le t \le h,\; x \in C\}.$$
*Then $I_h = F_p^h W_h(C) = S_h^{\mathrm{mono}}(\pi) = S_h = \operatorname{Span}_{\mathbb{Z}_p}\{p^{h-t} x^{p^t} : 0 \le t \le h,\; x \in C\}$.*

*Proof.*
1. **$I_h \subseteq S_h^{\mathrm{mono}}(\pi)$:** Let $A = U[T]$ and $\theta : A \to C$ send $T \mapsto \pi$. Because $C = U[\pi]$ (H1), $\theta$ is algebraically surjective without completion. By induction on $k$ using $0 \to W_{k-1} \xrightarrow{V_p} W_k \xrightarrow{\mathrm{gh}_1} D_k \to 0$ (H2, `47-higher-ramified-qwitt.md:L12-L13`, `57-qwitt-euler.md:L99`), $W_h(\theta) : W_h(A) \twoheadrightarrow W_h(C)$ is surjective. By IR55 (6) (`57-qwitt-euler.md:L74-L81`), $W_h(A) = \bigoplus_{m \ge 0} p^{a_h(m)} M_h(m)$, where $l_h(m) = \min(h, v_p(m))$, $a_h(m) = h - l_h(m)$, and $p^{a_h(m)}[m; u]_h$ ($u \in W_{l_h(m)}(U)$) has $0$-th ghost $p^{a_h(m)} u_0 T^m$. Since $F_p^h : W_h(A) \to W_0(A) = A$ projects onto the $0$-th ghost (H2, `57-qwitt-euler.md:L56`) and $u_0 \in U$, setting $t = l_h(m) \in [0, h]$ and writing $m = b p^t$ ($b \ge 0$, with $b = 0, t = h$ when $m = 0$) gives $\theta(F_p^h(p^{a_h(m)}[m; u]_h)) = u_0 p^{h-t} (\pi^b)^{p^t} \in S_h^{\mathrm{mono}}(\pi)$.
2. **$S_h^{\mathrm{mono}}(\pi) \subseteq S_h \subseteq I_h$:** Clearly $S_h^{\mathrm{mono}}(\pi) \subseteq S_h$. For any $x \in C$ and $0 \le t \le h$, the Teichmüller element $\tau_t(x) \in W_t(C)$ has $0$-th ghost $x^{p^t}$ (H2, `57-qwitt-euler.md:L56`). Applying $V_p^{h-t} : W_t(C) \to W_h(C)$ multiplies all ghosts $\le t$ by $p^{h-t}$, so $V_p^{h-t}\tau_t(x) \in W_h(C)$ has $0$-th ghost $p^{h-t} x^{p^t}$. Applying $F_p^h$ gives $p^{h-t} x^{p^t} = F_p^h(V_p^{h-t}\tau_t(x)) \in I_h$. Since $F_p^h : W_h(C) \to C$ is a ring map (joint ghost injectivity on $p$-torsion-free $C$, H2) and $F_p^h(W_h(U)) = U$ by unramified surjectivity (QL1(3), `54-qwitt-refinement-and-limit.md:L20`), $I_h$ is a $U$-subalgebra of $C$, hence contains $S_h$.
3. **Elementary multinomial check of $S_h = S_h^{\mathrm{mono}}(\pi)$ (independent of $q$-Witt vectors):** Write $x = \sum_{r=0}^{e-1} c_r \pi^r$ ($c_r \in U$). In the multinomial expansion of $x^{p^t}$, any tuple $(k_0, \dots, k_{e-1})$ with $\sum_r k_r = p^t$ has minimum valuation $s = \min_r v_p(k_r) \le t$. Picking $j$ with $v_p(k_j) = s$, the multinomial coefficient $\frac{(p^t)!}{\prod_r k_r!} = \binom{p^t}{k_j} \frac{(p^t - k_j)!}{\prod_{r \ne j} k_r!}$ has $p$-adic valuation $\ge v_p\binom{p^t}{k_j} = t - s$ (since $\binom{p^t}{k_j} = \frac{p^t}{k_j}\binom{p^t-1}{k_j-1}$), while $\prod_r \pi^{r k_r} = (\pi^{\sum_r r (k_r/p^s)})^{p^s}$. Multiplying by $p^{h-t}$ puts every multinomial term in $U \cdot p^{h-s}(\pi^b)^{p^s} \subseteq S_h^{\mathrm{mono}}(\pi)$.
4. **Equality with $\mathbb{Z}_p$-span for $f \ge 1$:** On $U/pU = \kappa \cong \mathbb{F}_{p^f}$, the $p^t$-th power map is bijective, so $\{u^{p^t} : u \in U\}$ spans $U/pU$ over $\mathbb{F}_p$; by Nakayama's lemma, it spans $U$ over $\mathbb{Z}_p$. Hence $u \cdot p^{h-t} x^{p^t} = \sum_i a_i p^{h-t} (v_i x)^{p^t}$ ($a_i \in \mathbb{Z}_p, v_i \in U$), giving $\operatorname{Span}_{\mathbb{Z}_p}\{p^{h-t} x^{p^t}\} = S_h$ even for $f > 1$. $\square$

### 3.2 Audit of `formal/FrobeniusImage.lean` (`Quotient.md:L15`)

`formal/FrobeniusImage.lean:L1-L30` proves two theorems for arbitrary commutative rings $U \to C$, a $C$-module $M$ (compatible with $U$), and arbitrary natural numbers $p, h \in \mathbb{N}$ (without assuming $p$ is prime or invoking $q$-Witt vectors):

- `FrobeniusImage.generators C p h` (`L7-L8`): $\{y \in C : \exists t \le h,\; \exists x \in C,\; y = p^{h-t} \cdot x^{p^t}\}$.
- `FrobeniusImage.differential` (`L10-L13`): For any $U$-derivation $D : C \to M$ and $t \le h$, $D(p^{h-t} \cdot x^{p^t}) = p^h \cdot (x^{p^t - 1} \cdot D x)$ (using `D.leibniz_pow` and `Nat.sub_add_cancel ht`).
- `FrobeniusImage.factors` (`L15-L27`): $\operatorname{Span}_U(\mathrm{generators}\;C\;p\;h) \le \ker(D) \iff \forall x \in C,\; p^h \cdot D x = 0$ (forward direction specializes to $t = 0$; reverse applies `differential` and `smul_comm`).
- Axiom check (`rounds/081/lean.txt:L1-L4`): Both theorems depend strictly on `[propext, Classical.choice, Quot.sound]`.

**Boundary of machine verification:** `Quotient.md:L15` accurately reports that Lean checks *only* both implications of the derivation criterion for the explicit span `generators C p h`. It does **not** formalize: (a) the $q$-Witt identification $I_h = \operatorname{Span}_U(\mathrm{generators}\;C\;p\;h)$ (which rests on H2–H3), (b) the universal-property isomorphisms $M_{\mathrm{ord}}(h) \cong \Omega^1_{C/U}/p^h$ and $M_{\mathrm{mark}}(h) \cong C/(\pi f'(\pi), p^h) L(\pi)$, or (c) any higher-stage $q$-Witt cofiber $Q_{j+h,j}$.

### 3.3 Exact Bridge Between IR55 (7) and Universal Linearization

At stage $j = 0$ on $A = U[T]$, IR55 §2 (`57-qwitt-euler.md:L58-L63,L99-L107`) has $\mathcal{E}_0 = A$, $D_0 = T\frac{d}{dT}$, $K_0 = (f(T)) \subset A$, and an **additive** quotient
$$Q_h = C/I_h \xrightarrow{\sim} \operatorname{im}\!\Big(C \xrightarrow{\;x \mapsto D_0 \widetilde{x}\;} A / \big(p^h A + D_0(K_0)\big)\Big).$$
Because $D_0(f g) = T f' g + T f g' \equiv T f' g \pmod{f}$ for $g \in A$, replacing the additive $U$-submodule $D_0(K_0)$ by the **$A$-ideal** $K_0 + A \cdot D_0(K_0) = (f(T), T f'(T))$ yields the canonical commutative triangle:
$$A / \big(p^h A + D_0(K_0)\big) \twoheadrightarrow A / \big(f(T),\, T f'(T),\, p^h\big) \cong C / (\pi f'(\pi), p^h) L(\pi) = M_{\mathrm{mark}}(h),$$
under which $D_0(X(T)) = T X'(T)$ descends to $\pi X'(\pi) L(\pi) = [X(\pi)] \in \operatorname{im}(\iota_h : M_{\mathrm{ord}}(h) \to M_{\mathrm{mark}}(h))$. Passing from the left-hand side to the right-hand side deliberately kills the additive obstruction of IR55 (7) — e.g., for $p$ odd, $f(T) = T^2 - p$, $h = 2$ (`57-qwitt-euler.md:L109`), $D_0(pT) = pT \notin p^2 A + D_0((T^2-p)A)$ (so $p\pi \notin I_2$), whereas $pT \in (T^2 - p, 2T^2, p^2)$ since $2$ is a unit and $p \equiv T^2 \pmod{T^2-p}$ (verified directly in `Linearization.py` Suite 5E).

---

## 4. Verification Part (2): Universal Linearization, Marked Presentation, Kernel Length, and Global Bound

### 4.1 Ordinary Linearization $M_{\mathrm{ord}}(h)$ (`Quotient.md:L17-L21`)

Define $M_{\mathrm{ord}}(h) := (C \otimes_U Q_h) / R_{\mathrm{Leib}}$, where $[x] := 1 \otimes (x \bmod I_h) \in C \otimes_U Q_h$ and
$$R_{\mathrm{Leib}} := \operatorname{Span}_C\!\big\{[xy] - x[y] - y[x] : (x, y) \in C \times C\big\}.$$

**Proposition 4.1 (Conditional on H1–H3).** *There is a canonical $C$-module isomorphism*
$$M_{\mathrm{ord}}(h) \xrightarrow{\;\sim\;} \Omega^1_{C/U} / p^h \Omega^1_{C/U} \cong C / (f'(\pi), p^h)\, d\pi.$$
*Its $C$-length is $\min(eh, d)$, and $\Omega^1_{C/U} \twoheadrightarrow M_{\mathrm{ord}}(h)$ is an isomorphism iff $eh \ge d$.*

*Proof.* For any $C$-module $N$, $\operatorname{Hom}_C(C \otimes_U Q_h, N) \cong \operatorname{Hom}_U(Q_h, N) \cong \{D \in \operatorname{Hom}_U(C, N) : D(I_h) = 0\}$ via $\phi([x]) = D(x)$. Vanishing of $\phi$ on $R_{\mathrm{Leib}}$ is equivalent to $D(xy) = x D(y) + y D(x)$ for **all** $x, y \in C$, i.e., $D \in \operatorname{Der}_U(C, N)$ with $D(I_h) = 0$. By Proposition 3.1 and `FrobeniusImage.factors` (`formal/FrobeniusImage.lean:L15-L27`), this holds iff $D \in \operatorname{Der}_U(C, N)$ with $p^h D(x) = 0$ for all $x \in C$, which by the universal property of Kähler differentials is $\operatorname{Hom}_C(\Omega^1_{C/U}/p^h \Omega^1_{C/U}, N)$. By Yoneda's lemma, $M_{\mathrm{ord}}(h) \cong \Omega^1_{C/U}/p^h \Omega^1_{C/U}$ canonically (independent of $\pi$ or $f$). Since $C = U[T]/(f(T))$ (H1), the conormal exact sequence gives $\Omega^1_{C/U} \cong C/(f'(\pi))\,d\pi$, hence $M_{\mathrm{ord}}(h) \cong C/(f'(\pi), p^h)\,d\pi = C/(\pi^{\min(d, eh)})\,d\pi$ of $C$-length $\min(eh, d)$. The surjection $C/(\pi^d) \twoheadrightarrow C/(\pi^{\min(d, eh)})$ is an isomorphism iff $eh \ge d$. (For $f > 1$, $\operatorname{length}_{\mathbb{Z}_p} M_{\mathrm{ord}}(h) = f \min(eh, d)$, and because $U \subseteq I_h$ forces $[ux] = u[x]$ via $[ux] = u[x] + x[u]$, tensoring over $\mathbb{Z}_p$ instead of $U$ gives the same module; verified in `Linearization.py` Suite 1.) $\square$

### 4.2 Marked Linearization $M_{\mathrm{mark}}(h)$, Indispensability of $p^h L(t)=0$, and Absolute vs. Relative Marking (`Quotient.md:L25-L29`)

Define $M_{\mathrm{mark}}(h)$ as the $C$-module generated by $[x]$ ($x \in Q_h$, $U$-linear) and $L(t)$ ($t \in C \setminus \{0\}$) modulo:
1. $[xy] = x[y] + y[x]$ for all $x, y \in C$,
2. $L(tu) = L(t) + L(u)$ for all $t, u \in C \setminus \{0\}$,
3. $[t] = t L(t)$ for all $t \in C \setminus \{0\}$,
4. $p^h L(t) = 0$ for all $t \in C \setminus \{0\}$.

**Proposition 4.2 (Conditional on H1–H4).**
1. *(Automatic trivial base log structure.)* For every $u \in U^\times$, $L(u) = 0$ in $M_{\mathrm{mark}}(h)$ without adding it as an extra relation: $u \in U \subseteq I_h \implies [u] = 0$, so $u L(u) = 0$, and multiplying by $u^{-1} \in C^\times$ gives $L(u) = 0$.
2. *(Universal property and explicit presentation.)* Restricted to $C$-modules $N$ killed by $p^h$, $\operatorname{Hom}_C(M_{\mathrm{mark}}(h), N) \cong \operatorname{Der}^{\log}_{(U, U^\times)}((C, C \setminus \{0\}), N)$, so $M_{\mathrm{mark}}(h) \cong \Omega^1_{(C, C \setminus \{0\})/(U, U^\times)} / p^h$. Explicitly, there is an isomorphism
   $$M_{\mathrm{mark}}(h) \xrightarrow{\;\sim\;} M_0 := C / (\pi f'(\pi), p^h)\, e, \qquad [x] \mapsto \pi X'(\pi)\,e, \quad L(\pi^n u) \mapsto (n + u^{-1}\pi U'(\pi))\,e,$$
   with inverse $e \mapsto L(\pi)$. Its $C$-length is $\min(eh, d + 1)$.
3. *(Precision check on `Quotient.md:L29` well-definedness.)* In verifying that $[x] \mapsto \pi X'(\pi) e$ descends from $U[T]$ to $Q_h = C/I_h$, independence of the polynomial lift $X$ uses $\pi f'(\pi) e = 0$ (since $X_1 - X_2 = f Q \implies \pi(X_1' - X_2')(\pi) = \pi f'(\pi) Q(\pi)$), whereas **vanishing on $I_h$ requires $p^h e = 0$** (since $Y(T) = p^{h-t} Z(T)^{p^t} \implies \pi Y'(\pi) = p^h \pi Z(\pi)^{p^t - 1} Z'(\pi) \in p^h C$). `Quotient.md:L29` states only "Independence follows from the relation $\pi f'(\pi) = 0$"; both relations are needed for the map to be well-defined on $Q_h$.
4. *(Indispensability of relation (4), $p^h L(t) = 0$.)* If relation (4) is omitted, $p^h [t] = 0$ still forces $p^h L(u) = 0$ for all $u \in C^\times$, but for $t = \pi$ yields only $p^h \pi L(\pi) = 0$. The resulting quotient is $C / (\pi f'(\pi), \pi p^h)\,L(\pi)$, of $C$-length $\min(eh + 1, d + 1)$ — strictly larger than $\min(eh, d + 1)$ whenever $eh \le d$ (verified directly in `Linearization.py` NC2).
5. *(Absolute vs. relative marking and exact $L(p)$ formula.)* Write $f(T) = T^e + p g(T)$ with $\deg g < e$ and $u := -g(\pi) \in C^\times$, so $p u = \pi^e$. As in IR47 §3 (`49-logarithmic-lines.md:L108-L115`), differentiating $f(\pi) = 0$ gives $f'(\pi) = \pi^{e-1}(e - \pi g'(\pi)/g(\pi))$, while $L(p) + L(u) = e L(\pi)$ gives
   $$L(p) = \left(e - \frac{\pi g'(\pi)}{g(\pi)}\right) L(\pi) = \pi^{1-e} f'(\pi)\, L(\pi) = (\text{unit}) \cdot \pi^w L(\pi), \qquad w := d - e + 1 \ge 0.$$
   Therefore, inside $M_{\mathrm{mark}}(h) \cong C / (\pi^{\min(eh, d+1)}) L(\pi)$:
   - $L(p) = 0 \iff w \ge \min(eh, d+1) \iff eh \le w$ (since $w = d - e + 1 < d + 1$ always).
   - The cyclic submodule $C \cdot L(p) \subseteq M_{\mathrm{mark}}(h)$ has $C$-length $\max(0, \min(eh, d+1) - w)$.
   - Imposing the relative relation $L(p) = 0$ produces $M_{\mathrm{mark}}^{\mathrm{rel}}(h) := M_{\mathrm{mark}}(h) / C \cdot L(p) \cong C / (\pi^{\min(eh, w)}) L(\pi)$, of $C$-length $\min(eh, w) = \min(eh, d - e + 1)$ — matching IR47 (2) (`49-logarithmic-lines.md:L38,L115`) once $eh \ge w$, and vanishing identically at every tame/unramified place ($w = 0$). $\square$

### 4.3 Exact Kernel of $\iota_h : M_{\mathrm{ord}}(h) \to M_{\mathrm{mark}}(h)$ (`Quotient.md:L29`)

**Proposition 4.3 (Conditional on H1–H4; requires $h \ge 1$).** *Let $\iota_h : M_{\mathrm{ord}}(h) \to M_{\mathrm{mark}}(h)$ be the canonical $C$-linear map sending $d\pi = [\pi] \mapsto \pi L(\pi)$. For every $h \ge 1$:*
$$\operatorname{length}_C(\operatorname{im} \iota_h) = \min(eh, d + 1) - 1, \qquad \operatorname{length}_C(\ker \iota_h) = \begin{cases} 1 & \text{if } eh \le d, \\ 0 & \text{if } eh > d. \end{cases}$$
*Moreover:*
1. *(Boundary failure at $h = 0$.)* At $h = 0$, $M_{\mathrm{ord}}(0) = M_{\mathrm{mark}}(0) = 0$, so both image and kernel have length $0$, whereas `Quotient.md:L29` yields $\min(0, d+1) - 1 = -1$ and kernel length $1$ (NC1). Thus $h \ge 1$ (H4) is strictly required.
2. *(Purely wild phenomenon for $h \ge 1$.)* At any unramified or tamely ramified place ($p \nmid e$), $d = e - 1 < e \le eh$ for all $h \ge 1$, so $\iota_h$ is **always injective** ($\ker \iota_h = 0$). Conversely, at every wildly ramified place ($p \mid e$), $d \ge e$, so $\ker \iota_h$ has length $1$ (generated by $\pi^{eh-1} d\pi$) for all $1 \le h \le \lfloor d/e \rfloor$, and in particular **always** at $h = 1$.

*Proof.* Set $N := \min(eh, d+1)$. Since $e \ge 1$, $h \ge 1$, and $d \ge 0$, we have $N \ge 1$. Under $M_{\mathrm{mark}}(h) \cong C/(\pi^N) L(\pi)$, $\operatorname{im}(\iota_h) = \pi C / \pi^N C \cong C/(\pi^{N-1})$, of $C$-length $N - 1 = \min(eh, d+1) - 1$. Hence $\operatorname{length}_C(\ker \iota_h) = \min(eh, d) - (\min(eh, d+1) - 1)$, which equals $eh - eh + 1 = 1$ when $eh \le d$ and $d - (d+1) + 1 = 0$ when $eh \ge d + 1$. $\square$

### 4.4 Stabilization Thresholds and Global Bound (`Quotient.md:L31`)

**Proposition 4.4 (Conditional on H1–H4).**
1. For $\epsilon \in \{0, 1\}$, $\min(eh, d + \epsilon) = d + \epsilon \iff h \ge \lceil (d + \epsilon)/e \rceil$.
2. Writing $f(T) = T^e + \sum_{k=0}^{e-1} a_k T^k$ ($p \mid a_k$, $v_p(a_0) = 1$), the $e$ terms $e\pi^{e-1}$ and $k a_k \pi^{k-1}$ ($1 \le k \le e-1$) of $f'(\pi)$ have pairwise distinct $\pi$-valuations modulo $e$ (namely $e-1, 0, 1, \dots, e-2$). By the ultrametric triangle inequality,
   $$d = v_\pi(f'(\pi)) = \min\!\Big(e - 1 + e v_p(e),\; \min_{1 \le k \le e-1} \big(k - 1 + e v_p(k a_k)\big)\Big) \le e - 1 + e v_p(e).$$
   Hence $d + \epsilon \le e(1 + v_p(e))$ for both $\epsilon \in \{0, 1\}$, so $h = 1 + v_p(e)$ always suffices. For $f(T) = X^e - p$, $d = e - 1 + e v_p(e)$, so $\lceil(d+\epsilon)/e\rceil = 1 + v_p(e)$ is sharp for all $e \ge 2, \epsilon \in \{0, 1\}$ and for $e = 1, \epsilon = 1$ (while at $e = 1, \epsilon = 0$, $\lceil 0/1 \rceil = 0$, with $1$ being the minimal positive $h \ge 1$).
3. For any **number field** $F$ of degree $n = [F:\mathbb{Q}] \ge 1$ (correcting "global field" on `Quotient.md:L31`), every finite place $v \mid p$ has $2^{v_p(e_v)} \le p^{v_p(e_v)} \le e_v \le n$, so $1 + v_p(e_v) \le 1 + \lfloor\log_2 n\rfloor$ (sharp at $n = 2^k, p = 2, F = \mathbb{Q}(2^{1/2^k})$).
4. Taking $M_{\mathrm{ord}}(h)$ at unmarked places ($\epsilon_v = 0$) and $M_{\mathrm{mark}}(h)$ at marked places ($\epsilon_v = 1$) with $h = 1 + \lfloor\log_2 n\rfloor$, the weighted sum over all finite places is
   $$\sum_{v \mid p} \frac{f_v \log p}{[F:\mathbb{Q}]}(d_v + \epsilon_v) = \frac{1}{[F:\mathbb{Q}]}\sum_v (d_v + \epsilon_v)\log N\mathfrak{p}_v = \delta_F + R,$$
   matching IR47 (1) (`49-logarithmic-lines.md:L12-L16,L28-L30,L73-L75`) and `CP-IR47-logarithmic-lines.md:L5-L7`. As `Quotient.md:L31` states, this recovers the local finite-place budget and supplies no archimedean positivity. $\square$

---

## 5. Verification Part (3): Exact Accounting of Wild Contributions (Extra Relations vs. Raw Additive Cofibers $Q_{j+h,j}$)

### 5.1 Verification of the Two Additive-Only Checks (`Quotient.md:L35-L37`)

Under H2–H3 (`57-qwitt-euler.md:L11-L30,L142-L150`), $B_j = W_j(C)/W_j(U)$ is free over $\mathbb{Z}_p$ of rank $f(e-1)p^j$, $Q_{j+h,j} \cong B_j / p^h N_{j,h}$, and $N_{j,h} \subseteq p^{-c} B_j$ where $c$ is minimal with $p^c(p-1) \ge e$:
- **Check 1 (`Quotient.md:L35`):** For $h \ge c + 1$, $p^h N_{j,h} \subseteq p^{h-c} B_j \subseteq p B_j$, so $Q_{j+h,j}/pQ_{j+h,j} \cong B_j / (pB_j + p^h N_{j,h}) = B_j / pB_j \cong \mathbb{F}_p^{f(e-1)p^j}$. The cutoff $h \ge c+1$ is sharp: for $C = \mathbb{Z}_2[\pi]/(\pi^4+2\pi+2)$ ($p=2, e=4, c=2$) at $j = 1, h = 2 = c$, exact ghost-matrix computation gives $Q_{3,1}$ with Smith profile $\{1:1, 2:4\}$, whose $p$-rank is $5 < 6 = f(e-1)p^1$ (`Linearization.py` Suite 4 and NC4).
- **Check 2 (`Quotient.md:L37`):** For $h \ge 2c + 1$, IR55 §3 (`57-qwitt-euler.md:L148`) proves $N_{j,h} = N_{j, 2c+1} =: N$ (using $p^{2c+1}/e \ge (1 + p + \dots + p^c) + \frac{1}{p-1} \ge 2c + 1 + \frac{1}{p-1}$). Hence $\ker(Q_{j+h+1,j} \twoheadrightarrow Q_{j+h,j}) = p^h N / p^{h+1} N \cong \mathbb{F}_p^{f(e-1)p^j}$, and every Smith exponent shifts by $+1$ (`Linearization.py` Suite 4).

Both invariants detect **only the tame different $f(e-1)p^j$** and zero wild excess $w = d - (e-1)$.

### 5.2 Four-Layer Origin of $d + \epsilon = (e - 1) + w + \epsilon$

| Layer of structure | Object | $C$-length (at $f=1$; multiply by $f$ for $\mathbb{Z}_p$-length) | Tame $(e-1)$ | Wild excess $w = d - (e-1)$ | Mark $\epsilon = 1$ |
|---|---|---|---|---|---|
| 0. Raw additive $q$-Witt cofiber | $Q_{j+h,j} = W_j(C)/I_{j+h,j}$ | $h(e-1)p^j - L_{j,h}/f$ | Recovered exactly via $p$-rank ($h \ge c+1$) or $\Delta_h$ ($h \ge 2c+1$) | **Not recovered** ($L_{j,h}$ enters with minus sign, vanishes for all $e=p$) | **0** |
| 1. Scalar extension (no Leibniz) | $C \otimes_U Q_h$ | $e(h(e-1) - L_{0,h}/f)$ | Present in rank | **0** for all $e=p$ (same length for all $w \in [1,p]$) | **0** |
| 2. Full Leibniz relations on all $(x,y) \in C^2$ | $M_{\mathrm{ord}}(h) \cong \Omega^1_{C/U}/p^h$ | $\min(eh, (e-1)+w)$ | Present for $h \ge 1$ | **Strictly enters here** via $[f(\pi)] = f'(\pi)[\pi] = 0$: first $+1$ at $h=1$, full $w$ at $h \ge \lceil d/e \rceil$ | **0** |
| 3a. Absolute log relations ($L(t), p^h L(t)=0$) | $M_{\mathrm{mark}}(h) \cong C/(\pi f'(\pi), p^h)$ | $\min(eh, e+w)$ | Present for $h \ge 1$ | Same origin as Layer 2; at $eh \le d$, $+1$ is swallowed into $\ker(\iota_h)$ of length $1$ | **Strictly enters here** at $eh \ge d+1$ |
| 3b. Relative log relation ($L(p)=0$) | $M_{\mathrm{mark}}^{\mathrm{rel}}(h) = M_{\mathrm{mark}}(h)/(L(p))$ | $\min(eh, w)$ | **Cancelled** | **Isolated purely** ($w = d - e + 1$, matching IR47 (2) and IR55 §6 reduction kernel `57-qwitt-euler.md:L360`) | **Cancelled** |

### 5.3 Wild Non-Determination in Both Directions (`Quotient.md:L41`, New $e = p^2$ Family, and IR55a §4)

The raw additive cofibers $\{Q_{j+h,j}\}$ and the linearized differential modules $\{M_{\mathrm{ord}}(h), M_{\mathrm{mark}}(h)\}$ are **strictly incomparable** invariants of a wildly ramified local field:

1. **All $e = p$ wild fields have identical $\{Q_{j+h,j}\}$ at every stage $j \ge 0$ and gap $h \ge 1$ (strengthening `Quotient.md:L41`).** For any prime $p$, consider the $p$ Eisenstein polynomials $f_0(T) = T^p - p$ ($d = 2p-1, w = p$) and $f_k(T) = T^p + p T^k + p$ for $1 \le k \le p-1$ ($f_k'(\pi) = p\pi^{p-1} + pk\pi^{k-1}$, so $d = p + k - 1, w = k$). By IR55 Lemma 3 (`57-qwitt-euler.md:L154-L177`), since $e = p \le p$, every one of these $p$ fields satisfies $I_{j+h,j} = W_j(\mathbb{Z}_p) + p^h W_j(C)$ and $Q_{j+h,j} \cong (\mathbb{Z}/p^h\mathbb{Z})^{(p-1)p^j}$ for **all** $j \ge 0, h \ge 1$ ($L_{j,h} = 0$). Thus **100% of the wild excess $w \in \{1, \dots, p\}$** comes strictly from the Leibniz multiplication relation $[f(\pi)] = f'(\pi)[\pi] = 0$.
   - *Subtlety at $h = 1$:* For $\pi^p = p$ vs. $\pi^p = p(1+\pi)$, both $M_{\mathrm{ord}}(1)$ and $M_{\mathrm{mark}}(1)$ have the same length $p$, yet the element $L(p)$ **already separates them at $h = 1$**: $L(p) = 0$ in the first ($w = p \ge p$), whereas $C \cdot L(p)$ has length $p - 1$ in the second ($w = 1 < p$; verified in `Linearization.py` Suite 2).
2. **Stage-0 non-determination persists strictly above $e = p$ (with nonzero additive loss $L_{0,h} > 0$).** Take $p = 2, e = p^2 = 4$, comparing $C_1: T^4 - 2$ ($d = 11, w = 8$) and $C_2: T^4 + 2T^2 + 2$ ($d = 9, w = 6$).
   - *Proof of identical stage-0 tower for all $h \ge 1$:* In $C_2$, $\pi^4 = -2(1 + \pi^2)$, so every even power $\pi^{2b}$ lies in the quadratic subring $R = \mathbb{Z}_2[\pi^2]$ satisfying $(\pi^2)^2 + 2\pi^2 + 2 = 0$, which has ramification index $e_R = 2 = p$. By IR55 Lemma 3 applied to $R$, for all $t \ge 1$ and $b \ge 1$, $(\pi^b)^{2^t} = ((\pi^2)^b)^{2^{t-1}} \in \mathbb{Z}_2 + 2^{t-1} R$. Multiplying by $2^{h-t}$ gives $I_h(C_2) = \mathbb{Z}_2 + 2^{h-1} R + 2^h C_2 = \mathbb{Z}_2 \cdot 1 \oplus 2^h \mathbb{Z}_2 \pi \oplus 2^{h-1} \mathbb{Z}_2 \pi^2 \oplus 2^h \mathbb{Z}_2 \pi^3 = I_h(C_1)$ for **every** $h \ge 1$ (with nontrivial loss $L_{0,h} = 1$).
   - *Adjacent cofibers at all $j \ge 0$:* In IR55 Theorem 5 (`57-qwitt-euler.md:L241-L255`), $Y_0 = \mathbb{F}_2[t]/(t^4)$ gives $A_0 = 2$ and $Y_1 = \operatorname{Span}\{1, t^2\}$ for both ($\rho(t^2) = 1$ vs. $1+t^2$, $\rho(t^3) = t^2$), hence $A_i = 1$ for all $i \ge 1$ and identical $Q_{j+1,j}$ for **all** $j \ge 0$ (and $\eta_j = 0$ for all $j \ge 0$).
   - *Separation:* Their linearizations separate at $h = 3$ ($\operatorname{length}_C M_{\mathrm{ord}}(3) = 11$ vs. $9$), while their higher-stage, higher-gap cofibers separate at $(j, h) = (1, 2)$: $Q_{3,1}(C_1)$ has Smith profile $\{1:1, 2:5\}$ (length $11$, $L_{1,2} = 1$) vs. $Q_{3,1}(C_2)$ with $\{1:2, 2:4\}$ (length $10$, $L_{1,2} = 2$) — notice that as $d$ **decreases** ($11 \to 9$), $L_{1,2}$ **increases** ($1 \to 2$) (`Linearization.py` Suite 4).
3. **Converse non-determination (same $d$, different $Q_{3,2}$).** By IR55a §4 (`57a-qwitt-smith.md:L121-L167`), $C_\alpha : \pi^8 = 2(1 + \alpha\pi^2 + \pi^7)$ ($\alpha \in \{0, 1\}$) both have $e = 8, f = 1, d = 14, w = 7$, hence **identical** $M_{\mathrm{ord}}(h), M_{\mathrm{mark}}(h), M_{\mathrm{mark}}^{\mathrm{rel}}(h)$ for all $h \ge 1$, yet $\dim_{\mathbb{F}_2} Q_{3,2}(C_\alpha) = 21 - \alpha$ ($21$ vs. $20$, reproduced directly in `Linearization.py` Suite 4).

---

## 6. Verification Part (4): Representation Independence — Invariance Proofs and Explicit Counterexamples

### 6.1 What IS Representation-Independent (Under Uniformizer and Eisenstein Changes)

**Proposition 6.1 (Conditional on H1–H4).** *For any uniformizer change $\pi' = u \pi$ ($u = U(\pi) \in C^\times$) with Eisenstein polynomial $g(T)$:*
1. $I_h = F_p^h W_h(C)$, $M_{\mathrm{ord}}(h)$, $M_{\mathrm{mark}}(h)$, $M_{\mathrm{mark}}^{\mathrm{rel}}(h)$, and $\ker(\iota_h)$ are **strictly invariant** (canonically isomorphic independent of $\pi, f$, even at small $h$ and wild places), because their defining presentations (`Quotient.md:L17-L25`) never reference $\pi$ or $f$.
2. Explicitly on cyclic generators, $d\pi' = (u + \pi U'(\pi))\,d\pi$ with $u + \pi U'(\pi) \in C^\times$, and
   $$L(\pi') = L(u\pi) = L(\pi) + u^{-1}[u] = \big(1 + u^{-1}\pi U'(\pi)\big) L(\pi),$$
   where $1 + u^{-1}\pi U'(\pi) \in 1 + \mathfrak{m}_C \subset C^\times$ is always a principal unit, preserving $(\pi f'(\pi), p^h) = (\pi' g'(\pi'), p^h) = (\pi^{\min(d+1, eh)})$.

Verified across 6 wild uniformizer changes via exact integer Faddeev–LeVerrier Eisenstein polynomials $g(T)$ and exact change-of-basis matrices in `Linearization.py` Suite 5A.

### 6.2 Counterexample 1: Lift-Section Dependence in $C \otimes_U Q_h$ (Exact Iff Theorem)

`Quotient.md:L21` writes: *"Equivalently take $C \otimes_U Q_h$ and impose all these relations, using actual lifts on the right. No multiplication of cosets is needed."* While literally true when quantified over **all** $(x, y) \in C \times C$ (`Quotient.md:L19`), any attempt to replace $(x, y) \in C \times C$ by a chosen set of lifts (a section $\sigma : Q_h \to C$) **fails representation independence** precisely when $Q_h$ is non-homocyclic:

**Theorem 6.2 (Exact criterion for lift-independence in $C \otimes_U Q_h$).** *For $z \in I_h$ and $y \in C$, changing the lift $x \mapsto x + z$ shifts the Leibniz relation $[xy] - x[y] - y[x] \in C \otimes_U Q_h$ by*
$$\Delta(z, y) := [zy] - z[y] \in C \otimes_U Q_h.$$
*Let $p^k = \exp(Q_h)$ ($0 \le k \le h$, so $p^k C \subseteq I_h$). Then $\Delta(z, y) = 0$ in $C \otimes_U Q_h$ for all $z \in I_h, y \in C$ **if and only if** $I_h = U + p^k C$ (equivalently, $Q_h \cong (U/p^k U)^{e-1}$ is homocyclic of full rank $e-1$).*

*Proof.* Write $C = U \oplus \bigoplus_{i=1}^{e-1} U \pi^i$, so $C \otimes_U Q_h = \bigoplus_{i=0}^{e-1} (\pi^i \otimes Q_h)$. For $z = c_0 + \sum_{i=1}^{e-1} c_i \pi^i \in I_h$ ($c_i \in U$) and $y \in C$,
$$\Delta(z, y) = 1 \otimes \overline{zy - c_0 y} - \sum_{i=1}^{e-1} \pi^i \otimes c_i \overline{y}.$$
If $I_h = U + p^k C$, then $c_i \in p^k U = \operatorname{Ann}_U(Q_h)$ for $i \ge 1$ and $zy - c_0 y \in p^k C \subseteq I_h$, so $\Delta(z, y) = 0$. Conversely, if $\Delta(z, y) = 0$ for all $y \in C$, the $\pi^i$-component ($1 \le i \le e-1$) forces $c_i Q_h = 0$, hence $c_i \in p^k U$, so $z \in U + p^k C$. $\square$

*Note on $p=2, e=3, \pi^3 = 2$:* At $h = 1$, $I_1 = \mathbb{Z}_2 + \pi^2\mathbb{Z}_2 + 2\pi\mathbb{Z}_2$ has conductor ideal $J_1 = \pi^2 C$ with $I_1 = \mathbb{Z}_2 + J_1$, yet $k = 1$, $I_1 \ne \mathbb{Z}_2 + 2C$, and $\Delta(\pi^2, \pi) = -\pi^2 \otimes \bar{\pi} \ne 0$ (because $C \otimes_U Q_h$ only passes $U$-scalars across $\otimes_U$). At $h = 2$, $I_2 = \mathbb{Z}_2 + 2C$ ($k = 1$), so $\Delta \equiv 0$ identically. Whenever $e > p$ at $h = 1$, or for wild $T^4 - 2$ at $h = 2$ ($2\pi^2 \in I_2$, $\exp Q_2 = 4$), $I_h \supsetneq U + p^k C$ and $\Delta \not\equiv 0$ (verified in `Linearization.py` Suite 5B1).

**Concrete quotient-module counterexamples (even for $\mathbb{F}_2$-linear sections $\sigma : Q_1 \to C$ with $\sigma(0) = 0$):**
- **Wild $p = 2, e = 4, f(T) = T^4 - 2, h = 1$** ($I_1 = \mathbb{Z}_2 + \mathbb{Z}_2\pi^2 + 2C$, $Q_1 = \mathbb{F}_2\bar{\pi} \oplus \mathbb{F}_2\overline{\pi^3}$, true $\Omega^1_{C/\mathbb{Z}_2}/2 \cong C/(\pi^4)$ of length $4$):
  - Linear section $\sigma_1(\bar{\pi}) = \pi, \sigma_1(\overline{\pi^3}) = \pi^3$: products $\pi^2, \pi^4, \pi^6$ all lie in $I_1$, leaving only $\pi([\pi^3] - \pi^2[\pi]) = 0$. Quotient is $(C/\pi^4) \oplus (C/\pi)$ of **$C$-length $5 \ne 4$** (Jordan profile `[4, 1]`, NC3).
  - Linear section $\sigma_2(\bar{\pi}) = \pi, \sigma_2(\overline{\pi^3}) = \pi^3 + \pi^2$ (same cosets in $Q_1$ since $\pi^2 \in I_1$): $\pi(\pi^3 + \pi^2) = 2 + \pi^3$ imposes $(1-\pi)([\pi^3] - \pi^2[\pi]) = 0$; since $1-\pi \in C^\times$, quotient collapses to $C/\pi^4$ of **$C$-length $4$** (Jordan profile `[4]`).
- **Wild $p = 2, e = 6, f(T) = T^6 - 2, h = 1$** ($Q_1 = \mathbb{F}_2\bar{\pi} \oplus \mathbb{F}_2\overline{\pi^3} \oplus \mathbb{F}_2\overline{\pi^5}$, true length $6$, Jordan profile `[6]`): four $\mathbb{F}_2$-linear sections with $\sigma(0) = 0$ produce **three distinct lengths ($8, 7, 6$)** and **two non-isomorphic $C$-modules of length $8$**:
  - $(\pi, \pi^3, \pi^5) \implies (C/\pi^6) \oplus (C/\pi)^2$, length $8$, Jordan profile `[6, 1, 1]`;
  - $(\pi+\pi^2, \pi^3, \pi^5) \implies (C/\pi^6) \oplus (C/\pi^2)$, length $8$, Jordan profile `[6, 2]`;
  - $(\pi+\pi^2, \pi^3+\pi^2, \pi^5) \implies (C/\pi^6) \oplus (C/\pi)$, length $7$, Jordan profile `[6, 1]`;
  - $(\pi+\pi^2, \pi^3+\pi^4, \pi^5+\pi^2) \implies C/\pi^6$, length $6$, Jordan profile `[6]`.
  (All verified by exact $\pi$-action Jordan-block computation in `Linearization.py` Suite 5B2.)

*Remark on why $p = 2$ exhibits monomial-section blowup at $h = 1$ whereas $p \ge 3$ does not:* For odd $p \ge 3$, every $k \ge 2$ with $p \nmid k$ can be written as $k = a + b$ with $a, b \ge 1$ and $p \nmid a, p \nmid b$, so the monomial section recovers $[\pi^k] = k\pi^{k-1}[\pi]$ inductively at $h = 1$. For $p = 2$, the unique nonzero residue mod $2$ satisfies $1 + 1 \equiv 0 \pmod 2$, so no odd power $\pi^{2m+1}$ is a product of two odd powers.

### 6.3 Counterexamples 2–5: Presentation, Functoriality, Chart-Derivation, and Marking Failures

2. **Counterexample 2 (Omitting $p^h L(t)=0$ at small $h$ and wild places).** As proved in Proposition 4.2(4) and verified in `Linearization.py` NC2, dropping $p^h L(t)=0$ gives $C/(\pi f'(\pi), \pi p^h) L(\pi)$ of length $\min(eh+1, d+1)$, which strictly exceeds $\min(eh, d+1)$ whenever $eh \le d$ (e.g., $T^2-2$ at $h=1$: length $3 \ne 2$; $T^4-2$ at $h=2$: length $9 \ne 8$) and kills the length-$1$ kernel of $\iota_h$.
3. **Counterexample 3 (Failure of IR47 §3 base-change exactness at small $h$ and wild places).** In IR47 §3 (`49-logarithmic-lines.md:L99-L115`), $0 \to M_{\mathrm{mark}}(C) \otimes_C B \to M_{\mathrm{mark}}(B) \to C_{B/C} \to 0$ is exact for full modules. Modulo $p^h$, for $C = \mathbb{Z}_p \to B = \mathbb{Z}_p[\pi]/(\pi^p - p)$ ($r = p, w_{\mathrm{rel}} = p$) at $h = 1$: $M_{\mathrm{mark}}(C, 1) \otimes_C B \cong (B/pB) L(p)$ has $B$-length $p$, while $L(p) \mapsto p L(\pi) = 0$ in $M_{\mathrm{mark}}(B, 1) \cong (B/pB) L(\pi)$ — the pullback map is the **zero map** (kernel length $p$, vs. injective at $h = 2$; cf. `rounds/081/Tower.md:L18` and `Linearization.py` Suite 5C). In general, for $C \to B$ of relative index $r$ and relative wild excess $w_{\mathrm{rel}} = d_{B/C} - r + 1$, the kernel of $M_{\mathrm{mark}}(C, h) \otimes_C B \to M_{\mathrm{mark}}(B, h)$ has $B$-length $A - \max(0, \min(A, T - w_{\mathrm{rel}}))$ where $A = r\min(e_C h, d_C + 1)$ and $T = \min(r e_C h, r(d_C+1) + w_{\mathrm{rel}})$, which is nonzero whenever $e_B h < d_B + 1$ and $w_{\mathrm{rel}} > 0$.
4. **Counterexample 4 (Uniformizer dependence of chart derivation $\pi\partial_\pi$ and unspecialized Frobenius $\Phi_v$).** On $C/pC = \kappa[\bar{\pi}]/(\bar{\pi}^e)$ (IR55 §6, `57-qwitt-euler.md:L323-L334,L360`), changing $\pi \mapsto \pi' = \pi u(\pi)$ scales $\pi' \partial_{\pi'} = (1 + \pi u'(\pi)/u(\pi))^{-1} \pi\partial_\pi$. Although $\ker(\pi'\partial_{\pi'}) = \ker(\pi\partial_\pi) = I_1/pC$ and the generated ideal $\pi(C/pC)$ are invariant, the **additive image subspace** $\operatorname{im}(\pi'\partial_{\pi'}) \subset \pi(C/pC)$ changes whenever $e > p$ and $u' \not\equiv 0$: e.g., for $(p, e) \in \{(3, 4), (3, 6), (2, 4)\}$ and $\pi' = \pi(1+\pi)$, $\operatorname{im}(\pi'\partial_{\pi'}) \ne \operatorname{im}(\pi\partial_\pi)$ as $\mathbb{F}_p$-subspaces (for $p=2, e=4$: $\operatorname{Span}\{\bar{\pi}+\bar{\pi}^2, \bar{\pi}^3\} \ne \operatorname{Span}\{\bar{\pi}, \bar{\pi}^3\}$; `Linearization.py` Suite 5D). Likewise, IR47 §2 (`49-logarithmic-lines.md:L63,L77`) notes that changing $\pi \mapsto \pi'$ preserves the specialized lattices $C^+, C^-$ but does not preserve the unspecialized Frobenius module $\Phi_v(1 \otimes e) = T^{\epsilon_v} f'(T) e$ on $W[[T]]$.
5. **Counterexample 5 (Wrong marking relations: relative $L(p)=0$ or marking only $L(p)$).** Imposing $L(p) = 0$ cuts length from $\min(eh, d+1)$ to $\min(eh, w)$ (e.g., $T^3 + 3T + 3$ at $h = 2$: length $1 \ne 4$, NC5). Conversely, adjoining only $L(p)$ with $[p] = p L(p) = 0$ (without $L(\pi)$) attaches a direct summand $(C/pC) L(p)$ of length $e$ rather than $+1$, giving length $\min(eh, d) + e$ (e.g., $T^3 + 3T + 3$ at $h = 2$: length $6 \ne 4$, NC6).

---

## 7. Summary of Audit Outcomes

1. **Core theorems of `rounds/081/Quotient.md`:** `passed` conditionally on H1–H4 (including the omitted $h \ge 1$ assumption for line 29, the $p^h L(\pi)=0$ well-definedness step on line 29, the number-field phrasing on line 31, and the all-pairs quantifier on line 19).
2. **Exact wild attribution:** Raw additive cofibers $Q_{j+h,j}$ recover only the tame different $f(e-1)p^j$ (lines 35–37) and are strictly incomparable with $d$ in the wild regime ($e=p$ has $L_{j,h}=0$ for all $w \in [1,p]$; $e=4, T^4-2$ vs. $T^4+2T^2+2$ have identical stage-0 and adjacent cofibers with $d=11$ vs. $9$; IR55a §4 has equal $d=14$ with $\dim Q_{3,2} = 21$ vs. $20$). The wild excess $w = d - (e-1)$ enters strictly from the multiplicative Leibniz relation $[f(\pi)] = f'(\pi)[\pi] = 0$, while the mark $+1$ enters from $L(t)$ at $eh \ge d+1$ (and is swallowed into a purely wild length-$1$ kernel of $\iota_h$ when $eh \le d$).
3. **Representation independence:** Strictly holds for canonical $M_{\mathrm{ord}}(h), M_{\mathrm{mark}}(h), M_{\mathrm{mark}}^{\mathrm{rel}}(h), \ker(\iota_h)$, and $I_h$ under uniformizer/Eisenstein changes, and **fails (`counterexample`)** for single-section lifts in $C \otimes_U Q_h$ (iff $I_h \supsetneq U + p^k C$), dropped $p^h L(t)=0$, finite-$h$ base-change exactness, chart-derivation image subspaces, and modified markings.
4. **No P0 / archimedean over-claim:** Consistent with `Quotient.md:L31` and `CP-IR47-logarithmic-lines.md:L9-L10`, this audit verifies a local finite-place presentation of $\delta_F + R$ and supplies no archimedean positivity or global Vojta height bound.
