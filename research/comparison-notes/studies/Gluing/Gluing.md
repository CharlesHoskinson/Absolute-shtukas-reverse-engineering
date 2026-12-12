# Independent Reconstruction and Audit of Finite Integral Cyclotomic Gluing at Arbitrary Thickness (`F0.3`)

- **Primary the source notes target**: `brox/main/manuscript/01-cyclotomic.md:57-102` (with context in `brox/main/manuscript/01-cyclotomic.md:1-56,103-123`, `brox/main/manuscript/00-framework.md:1-49`, `brox/main/MASTER_PLAN.md:13,97`, `rounds/077/P0.md:9`, `rounds/criteria.json:26-34`, `brox/main/computations/README.md:1-15`, `brox/main/computations/check_gluing.py:1-98`, `frobenius/result.md:30-47`, `Synthesis.md:19,58`, `papers/pdf/habiro-cyclotomic.pdf` p. 1, and `papers/pdf/habiro-number-field.pdf` pp. 4–7, 17, 59–65).
- **Accompanying exact computation**: `studies/Gluing/Gluing.py` (Python stdlib `int`/`fractions`/`math`/`itertools` only; zero floats; 409 certified $\mathbb{Z}$-Smith Normal Form matrices, 0 mismatches, 5/5 negative controls caught).

---

## Main claim

1. **Core theorems C3a, C3b (with explicit $0 \le r < s$), and C3c are mathematically valid at arbitrary finite thickness.** We give a complete, self-contained proof in Sections 2–3 reconstructing Lemma C3a (`brox/main/manuscript/01-cyclotomic.md:63-69`), Theorem C3b (`brox/main/manuscript/01-cyclotomic.md:71-79`), the Habiro inverse-system obstruction (`brox/main/manuscript/01-cyclotomic.md:21,81`), and Theorem C3c (`brox/main/manuscript/01-cyclotomic.md:83-98`) for arbitrary finite layer counts $t \ge 1$, distinct layers $0 \le r_1 < \dots < r_t$, and arbitrary finite thicknesses $a_1, \dots, a_t \in \mathbb{Z}_{\ge 1}$.
2. **Concrete gaps and unstated hypotheses pinpointed in `brox/main/manuscript/01-cyclotomic.md:57-102` (detailed in Section 5):**
   - **Gap G1 (Unstated ordering hypothesis in Theorem C3b):** `brox/main/manuscript/01-cyclotomic.md:71-77` omits $0 \le r < s$ (carried implicitly from Lemma C3a at `L63`). If $r > s$, the cokernel is $A/(f_s, p)$ of size $p^{d_s}$, not $A/(f_r, p)$ of size $p^{d_r} > p^{d_s}$; if $r = s$, $f_r$ and $f_s$ are not coprime and $(f_r) \cap (f_s) = (f_r) \ne (f_r^2)$.
   - **Gap G2 (Missing thickened overlap ring and abelian-group structure):** `brox/main/MASTER_PLAN.md:13` and `rounds/077/P0.md:9` ask for "exact overlap and index at arbitrary finite thickness", yet `01-cyclotomic.md` only identifies the overlap ring at thickness $a = b = 1$ (Theorem C3b, `L71-77`) and only the *index* (cardinality) at arbitrary thickness (Theorem C3c, `L83-98`). Crucially, the naive extrapolation $(f_r^a, f_s^b) \stackrel{?}{=} (f_r^a, p^b)$ is **false in general**: already at $p = 2, r = 0, s = 1, a = 2, b = 1$, $A/(f_0^2, f_1) \cong \mathbb{Z}/4\mathbb{Z}$ (cyclic of order 4), whereas $A/(f_0^2, 2) \cong (\mathbb{Z}/2\mathbb{Z})^2$ (same cardinality 4, non-isomorphic). Section 4 proves the exact base-$f_r$ expansion $f_s(q) = p u_{r,s}(q) + f_r(q)^{d_s/d_r}$ ($u_{r,s} \in 1 + f_r A$), derives the **exact if-and-only-if criterion**
     $$ (f_r^a, f_s^b) = (f_r^a, p^b) \iff \forall j \in \mathbb{Z} \text{ with } 1 \le j < \frac{a d_r}{d_s},\quad v_p\!\binom{b}{j} \ge j, $$
     and determines the exact Dedekind-quotient Smith Normal Form of $A/(\prod_{i=1}^{k-1} f_{r_i}^{a_i}, f_{r_k})$ for arbitrary left thicknesses.
   - **Gap G3 (Missing higher-layer $t \ge 3$ overlap obstruction):** `brox/main/manuscript/01-cyclotomic.md:71-98` does not remark that for $t \ge 3$ layers, pairwise compatibility on all $\binom{t}{2}$ two-layer overlaps is **strictly weaker** than global liftability even at thickness $1$. At $p = 2$ and layers $(f_0, f_1, f_2) = (q-1, q+1, q^2+1)$, the tuple $(0, 0, 1-q)$ lifts integrally on every pair yet fails to lift to $A/(f_0 f_1 f_2)$ (pairwise-compatible lattice index $4$ vs. true gluing index $8$, cokernel $\mathbb{Z}/2\mathbb{Z} \oplus \mathbb{Z}/4\mathbb{Z}$).
   - **Gap G4 (Compressed proof steps in Theorem C3c and Habiro remark):** `brox/main/manuscript/01-cyclotomic.md:95-97` compresses (i) $(F) \cap (G) = (FG)$ for arbitrary monic $\mathbb{Q}$-coprime $F, G$, (ii) injectivity of $m_G : A/(F) \to A/(F)$ and the SNF identity $|\operatorname{coker}(m_G)| = |\det(m_G)|$, and (iii) Snake-Lemma multiplicativity of finite cokernel indices in the induction on $t$. Similarly, `brox/main/manuscript/01-cyclotomic.md:81` omits the exact sharp Habiro truncation threshold $N_0 = \max_i(a_i p^{r_i})$ and surjectivity of $\widehat{\mathbb{Z}[q]} \twoheadrightarrow A/((q;q)_N)$. All are true and proved in full in Section 3.
   - **Gap G5 (Distinction from GSWZ §5.1–5.2 and computational checks):** `brox/main/manuscript/01-cyclotomic.md:59` cites Garoufalidis–Scholze–Wheeler–Zagier (GSWZ) §5.1–5.2, Propositions 5.1–5.4 (`papers/pdf/habiro-number-field.pdf`, pp. 59–65). We prove the exact bridge: GSWZ's Taylor target $\bigoplus_m \mathbb{Z}[\zeta_m][u]/(u^{a_m})$ differs from Brox's thickened cyclotomic target $\bigoplus_m \mathbb{Z}[q]/(\Phi_m^{a_m})$ by the exact within-layer discriminant index $\prod_m |\operatorname{disc}(\Phi_m)|^{\binom{a_m}{2}}$, and GSWZ's number-field Habiro ring (`pp. 6-7, 17, 64-65`) inverts discriminant primes $\Delta$ (`Synthesis.md:58`). We also note that `brox/main/computations/check_gluing.py:74-94` computes only Bareiss determinants (no SNF, no negative controls) on 17 cases and silently drops pairs if `layers` is unsorted (`L77-78`).
3. **Scope relative to `P0-exit`:** Confirming `brox/main/MASTER_PLAN.md:97` and `brox/main/manuscript/01-cyclotomic.md:3,101`, Theorem C3c is elementary algebraic scaffolding that quantifies an *obstruction* (quadratic-in-thickness growth $p^{N^2 (p^m - 1)/(p-1)}$ of unrestricted integral descent on the full prime-power tower); it does not construct the missing global arithmetic comparison of `F0.5`/`F0.5c`/`F0.7a`.

---

## 2. Setup and Cyclotomic Preliminaries

Fix a prime $p$ and work in the polynomial ring $A = \mathbb{Z}[q]$ (`brox/main/manuscript/01-cyclotomic.md:61`). Define:
$$ f_0(q) := q - 1 = \Phi_1(q), \qquad f_r(q) := \Phi_{p^r}(q) = \frac{q^{p^r} - 1}{q^{p^{r-1}} - 1} = \sum_{j=0}^{p-1} q^{j p^{r-1}} \quad (r \ge 1), $$
with degrees $d_0 := 1 = \varphi(1)$ and $d_r := (p-1)p^{r-1} = \varphi(p^r)$ for $r \ge 1$ (`brox/main/manuscript/01-cyclotomic.md:61`).

### Lemma 2.1 (Basic properties of prime-power cyclotomic layers)
For every prime $p$ and every integer $r \ge 0$:
1. $f_r \in A = \mathbb{Z}[q]$ is monic of degree $d_r$, and
   $$ q^{p^r} - 1 = \prod_{k=0}^{r} f_k(q) \quad \text{in } A, \qquad \sum_{k=0}^{r} d_k = p^r. $$
2. Modulo $p$ in $\mathbb{F}_p[q]$,
   $$ f_r(q) \equiv (q - 1)^{d_r} \pmod{p}. $$
3. $f_r(q)$ is irreducible in $\mathbb{Q}[q]$ (and hence irreducible in the UFD $A = \mathbb{Z}[q]$); in particular, for distinct $r \ne s$, $\gcd_{\mathbb{Q}[q]}(f_r, f_s) = 1$.

*Proof.*
1. For $r = 0$, $q^1 - 1 = q - 1 = f_0(q)$ and $d_0 = 1 = p^0$. For $r \ge 1$, the telescoping identity
   $$ (q^{p^{r-1}} - 1) \sum_{j=0}^{p-1} q^{j p^{r-1}} = q^{p^r} - 1 $$
   gives $q^{p^r} - 1 = (q^{p^{r-1}} - 1) f_r(q) = \prod_{k=0}^{r} f_k(q)$ by induction on $r$. Taking degrees yields $\sum_{k=0}^r d_k = p^r$, and $f_r$ is monic of degree $(p-1)p^{r-1} = d_r$.
2. For $r = 0$, $f_0(q) = q - 1 = (q-1)^1$. For $r \ge 1$, the Frobenius identity in $\mathbb{F}_p[q]$ gives $q^{p^r} - 1 = (q-1)^{p^r}$ and $q^{p^{r-1}} - 1 = (q-1)^{p^{r-1}}$. Since $\mathbb{F}_p[q]$ is a domain and $(q^{p^{r-1}} - 1) f_r(q) = q^{p^r} - 1$ holds in $\mathbb{Z}[q]$, cancelling $(q-1)^{p^{r-1}}$ in $\mathbb{F}_p[q]$ gives $\overline{f_r(q)} = (q-1)^{p^r - p^{r-1}} = (q-1)^{d_r}$ (matching `brox/main/manuscript/01-cyclotomic.md:79`).
3. For $r = 0$, $q - 1$ is linear and hence irreducible. For $r \ge 1$, put $t = q - 1$ and $g_r(t) = f_r(1 + t) \in \mathbb{Z}[t]$. By (2), $g_r(t) \equiv t^{d_r} \pmod{p}$, so $g_r$ is monic and every non-leading coefficient is divisible by $p$. Its constant term is $g_r(0) = f_r(1) = \sum_{j=0}^{p-1} 1 = p$, which is not divisible by $p^2$. By Eisenstein's criterion at $p$, $g_r(t)$ is irreducible in $\mathbb{Q}[t]$, so $f_r(q)$ is irreducible in $\mathbb{Q}[q]$. For $r \ne s$, the polynomials $f_r, f_s$ are distinct monic irreducibles in $\mathbb{Q}[q]$ (for $r, s$ with $d_r = d_s$, which occurs only at $p = 2, \{r, s\} = \{0, 1\}$, we have $f_0(q) = q - 1 \ne q + 1 = f_1(q)$; otherwise $d_r \ne d_s$), so $\gcd_{\mathbb{Q}[q]}(f_r, f_s) = 1$. $\square$

### Lemma 2.2 (Monic ideal intersection and free quotient rank)
Let $F, G \in A = \mathbb{Z}[q]$ be monic polynomials of degrees $m, n \ge 0$.
1. $A/(F)$ is a free $\mathbb{Z}$-module of rank $m$, with $\mathbb{Z}$-basis $\{1, \bar{q}, \dots, \bar{q}^{m-1}\}$ (for $m = 0$, $F = 1$ and $A/(1) = 0$).
2. If $\gcd_{\mathbb{Q}[q]}(F, G) = 1$, then in $A = \mathbb{Z}[q]$:
   $$ (F) \cap (G) = (FG), $$
   and multiplication by $G$ defines an injective $\mathbb{Z}$-linear endomorphism $m_G : A/(F) \to A/(F)$ with $\operatorname{coker}(m_G) \cong A/(F, G)$.

*Proof.*
1. Because $F$ is monic, Euclidean division by $F$ succeeds over $\mathbb{Z}[q]$: every $h \in \mathbb{Z}[q]$ writes uniquely as $h = Q F + R$ with $Q, R \in \mathbb{Z}[q]$ and $\deg R < m$. Uniqueness holds because a nonzero polynomial of degree $< m$ cannot be a multiple of the degree-$m$ monic polynomial $F$. Thus the classes $1, \bar{q}, \dots, \bar{q}^{m-1}$ form a $\mathbb{Z}$-basis of $A/(F)$.
2. Clearly $(FG) \subseteq (F) \cap (G)$. Conversely, let $h \in (F) \cap (G) \subseteq \mathbb{Z}[q]$. In the PID $\mathbb{Q}[q]$, $F \mid h$, $G \mid h$, and $\gcd_{\mathbb{Q}[q]}(F, G) = 1$ imply $FG \mid h$, so $h = (FG) W$ for some $W \in \mathbb{Q}[q]$. Since $FG \in \mathbb{Z}[q]$ is monic, Euclidean division of $h$ by $FG$ in $\mathbb{Z}[q]$ produces $h = (FG) Q + R$ with $Q, R \in \mathbb{Z}[q]$ and $\deg R < \deg(FG)$. By uniqueness of division in $\mathbb{Q}[q]$, $R = 0$ and $W = Q \in \mathbb{Z}[q]$ (equivalently by Gauss's lemma on polynomial content, `brox/main/manuscript/01-cyclotomic.md:79`). Hence $h \in (FG)$, proving $(F) \cap (G) = (FG)$.
   For $m_G : A/(F) \to A/(F)$, if $m_G(\bar{h}) = 0$, then $G h \in (F) \cap (G) = (FG)$, so $G h = F G w$ in the domain $A$, whence $h = F w \in (F)$ and $\bar{h} = 0$. Thus $m_G$ is injective. Its image is $(F, G)/(F) \subseteq A/(F)$, so the Third Isomorphism Theorem gives $\operatorname{coker}(m_G) = (A/(F))/((F, G)/(F)) \cong A/(F, G)$. $\square$

---

## 3. Independent Reconstruction of C3a, C3b, Habiro Obstruction, and C3c

### Proposition 3.1 (Lemma C3a; `brox/main/manuscript/01-cyclotomic.md:63-69`)
For every prime $p$ and integers $0 \le r < s$,
$$ f_s(q) \equiv p \pmod{f_r(q)} \quad \text{in } A = \mathbb{Z}[q]. $$

*Proof.* Since $0 \le r \le s - 1$, Lemma 2.1(1) gives $f_r(q) \mid \prod_{k=0}^{s-1} f_k(q) = q^{p^{s-1}} - 1$ in $A$ (uniformly for both $r = 0$ and $r \ge 1$). Therefore $q^{p^{s-1}} \equiv 1 \pmod{f_r(q)}$ in $A$. Since $s \ge 1$,
$$ f_s(q) = \sum_{j=0}^{p-1} \big(q^{p^{s-1}}\big)^j \equiv \sum_{j=0}^{p-1} 1^j = p \pmod{f_r(q)}. \quad \square $$

### Proposition 3.2 (Theorem C3b with explicit ordering hypothesis; `brox/main/manuscript/01-cyclotomic.md:71-79`)
Let $p$ be prime and **$0 \le r < s$** (hypothesis implicit in `brox/main/manuscript/01-cyclotomic.md:71`, here made explicit). There is a short exact sequence of $A$-modules (in particular, of additive abelian groups)
$$ 0 \longrightarrow A/(f_r f_s) \xrightarrow{\;\alpha\;} A/(f_r) \oplus A/(f_s) \xrightarrow{\;\beta\;} A/(f_r, p) \longrightarrow 0, $$
where $\alpha(h + (f_r f_s)) = (h + (f_r),\, h + (f_s))$ is the diagonal ring homomorphism and $\beta(u + (f_r),\, v + (f_s)) = (u - v) + (f_r, p)$ is the difference of the two canonical reductions. Moreover,
$$ A/(f_r, p) \cong \mathbb{F}_p[q]/((q-1)^{d_r}) \quad (\text{and for } r = 0,\; \mathbb{F}_p[q]/(q-1) \cong \mathbb{F}_p), $$
which as an abelian group is isomorphic to $(\mathbb{Z}/p\mathbb{Z})^{d_r}$ of cardinality $p^{d_r}$.

*Proof.* For any commutative ring $A$ and any two ideals $I, J \subseteq A$, the Mayer–Vietoris sequence
$$ 0 \longrightarrow A/(I \cap J) \xrightarrow{\;\alpha\;} A/I \oplus A/J \xrightarrow{\;\beta\;} A/(I + J) \longrightarrow 0 $$
with $\alpha(h + I \cap J) = (h + I, h + J)$ and $\beta(u + I, v + J) = (u - v) + (I + J)$ is exact:
- $\beta$ is well-defined because $I, J \subseteq I + J$, and surjective since $\beta(z + I, 0 + J) = z + (I + J)$.
- $\ker(\alpha) = \{h + I \cap J : h \in I \text{ and } h \in J\} = 0$.
- $\beta(\alpha(h + I \cap J)) = (h - h) + (I + J) = 0$.
- If $\beta(u + I, v + J) = 0$, then $u - v = x + y$ for some $x \in I, y \in J$; setting $h = u - x = v + y \in A$ gives $h \equiv u \pmod{I}$ and $h \equiv v \pmod{J}$, so $\alpha(h + I \cap J) = (u + I, v + J)$.

Take $I = (f_r)$ and $J = (f_s)$. By Lemmas 2.1(3) and 2.2(2), $I \cap J = (f_r f_s)$. By Proposition 3.1 ($r < s$), $f_s = p + u f_r$ for some $u \in A$, so $f_s \in (f_r, p)$ and $p = f_s - u f_r \in (f_r, f_s)$, giving $I + J = (f_r, f_s) = (f_r, p)$. Finally, reducing modulo $p$ first and applying Lemma 2.1(2) yields
$$ A/(f_r, p) \cong (\mathbb{Z}/p\mathbb{Z})[q]/(\overline{f_r}) = \mathbb{F}_p[q]/((q-1)^{d_r}), $$
which is a $d_r$-dimensional $\mathbb{F}_p$-vector space of cardinality $p^{d_r}$ (and equals $\mathbb{F}_p$ when $r = 0$, $d_0 = 1$). $\square$

*Remark (necessity of $r < s$).* If $r > s$, the exact sum ideal is $(f_s, f_r) = (f_s, p)$ of cardinality $p^{d_s} < p^{d_r}$ (unless $p = 2, s = 0, r = 1$ where $d_0 = d_1 = 1$, though even there $(q+1, 2) = (q-1, 2)$ only because $2 \mid (q+1)-(q-1)$). For $p = 3, r = 1, s = 0$, $A/(f_1, f_0) = A/(q-1, 3) \cong \mathbb{F}_3$ (order 3), whereas $A/(f_1, 3) \cong \mathbb{F}_3[q]/((q-1)^2)$ (order 9). If $r = s$, $(f_r) \cap (f_r) = (f_r) \ne (f_r^2)$.

### Corollary 3.3 (Habiro ring obstruction and exact truncation threshold; `brox/main/manuscript/01-cyclotomic.md:21,81`)
Let $\widehat{\mathbb{Z}[q]} := \varprojlim_{N \ge 1} \mathbb{Z}[q]/((q;q)_N)$ be the Habiro ring (`brox/main/manuscript/01-cyclotomic.md:21`; `papers/pdf/habiro-cyclotomic.pdf` p. 1), where $(q;q)_N = \prod_{k=1}^N (1 - q^k)$. Let $p$ be prime, $0 \le r_1 < \dots < r_t$, $a_1, \dots, a_t \in \mathbb{Z}_{\ge 1}$, and $F := \prod_{i=1}^t f_{r_i}^{a_i}$.
1. **Sharp truncation threshold:** $F \mid (q;q)_N$ in $A = \mathbb{Z}[q]$ if and only if
   $$ N \ge N_0 := \max_{1 \le i \le t} (a_i p^{r_i}). $$
2. **Exact Habiro image:** For every $N \ge N_0$, the natural evaluation map $\widehat{\mathbb{Z}[q]} \to \bigoplus_{i=1}^t A/(f_{r_i}^{a_i})$ factors as
   $$ \widehat{\mathbb{Z}[q]} \twoheadrightarrow A/((q;q)_N) \twoheadrightarrow A/(F) \hookrightarrow \bigoplus_{i=1}^t A/(f_{r_i}^{a_i}), $$
   where both left maps are surjective. Consequently, the image of $\widehat{\mathbb{Z}[q]}$ in $\bigoplus_{i=1}^t A/(f_{r_i}^{a_i})$ coincides identically with $\operatorname{im}\big(A/(F) \hookrightarrow \bigoplus_{i=1}^t A/(f_{r_i}^{a_i})\big)$. In particular, for any $0 \le r < s$, the local tuple $(0, 1) \in A/(f_r) \oplus A/(f_s)$ maps to $-1 \ne 0$ in $A/(f_r, p)$ and therefore does not lift to $A/(f_r f_s)$ or to $\widehat{\mathbb{Z}[q]}$.

*Proof.*
1. For each $k \ge 1$, $1 - q^k = -\prod_{d \mid k} \Phi_d(q)$ in $A$, so
   $$ (q;q)_N = (-1)^N \prod_{m=1}^{N} \Phi_m(q)^{\lfloor N/m \rfloor}. $$
   Because the cyclotomic polynomials $\Phi_m(q)$ are pairwise non-associate irreducibles in the UFD $\mathbb{Z}[q]$ (each being monic and irreducible in $\mathbb{Q}[q]$), the exact exponent of $f_{r_i} = \Phi_{p^{r_i}}$ in $(q;q)_N$ is $\lfloor N / p^{r_i} \rfloor$. Thus $F \mid (q;q)_N \iff \forall i,\; \lfloor N / p^{r_i} \rfloor \ge a_i \iff \forall i,\; N \ge a_i p^{r_i} \iff N \ge N_0$.
2. Because $(q;q)_N \mid (q;q)_{N+1}$, the canonical ring homomorphism $A \to \widehat{\mathbb{Z}[q]} \to A/((q;q)_N)$ is the quotient projection and hence surjective, so $\widehat{\mathbb{Z}[q]} \to A/((q;q)_N)$ is surjective; likewise $A/((q;q)_N) \to A/(F)$ is surjective since $F \mid (q;q)_N$. Thus $\operatorname{im}(\widehat{\mathbb{Z}[q]}) = \operatorname{im}(A/(F))$. Since $|A/(f_r, p)| = p^{d_r} \ge 2$, $1 \notin (f_r, p)$, so $\beta(0, 1) = -1 \ne 0$ in $A/(f_r, p)$, proving $(0, 1) \notin \operatorname{im}(\widehat{\mathbb{Z}[q]})$. $\square$

### Lemma 3.4 (Two-factor determinant, resultant, and finite index; `brox/main/manuscript/01-cyclotomic.md:95`)
Let $F, G \in A = \mathbb{Z}[q]$ be monic polynomials of degrees $m, n \ge 0$ with $\gcd_{\mathbb{Q}[q]}(F, G) = 1$. Factor $F(q) = \prod_{k=1}^m (q - \alpha_k)$ and $G(q) = \prod_{\ell=1}^n (q - \beta_\ell)$ over $\mathbb{C}$ (with multiplicity). Then:
1. The determinant of multiplication $m_G : A/(F) \to A/(F)$ in any $\mathbb{Z}$-basis of $A/(F)$ equals the Sylvester resultant
   $$ \det(m_G) = \operatorname{Res}(F, G) = \prod_{k=1}^m G(\alpha_k) = \prod_{k=1}^m \prod_{\ell=1}^n (\alpha_k - \beta_\ell) = (-1)^{mn} \operatorname{Res}(G, F) \in \mathbb{Z} \setminus \{0\}. $$
2. The natural map $\alpha : A/(FG) \to A/(F) \oplus A/(G)$ is an injection of free abelian groups of equal rank $m + n$, and its finite cokernel $A/(F, G)$ has exact cardinality
   $$ [A/(F) \oplus A/(G) : \operatorname{im}(\alpha)] = |A/(F, G)| = |\operatorname{coker}(m_G)| = |\det(m_G)| = |\operatorname{Res}(F, G)|. $$
   Moreover, the non-unit $\mathbb{Z}$-Smith Normal Form invariant factors of $\alpha$ coincide identically with those of $m_G : A/(F) \to A/(F)$ (and symmetrically with those of $m_F : A/(G) \to A/(G)$).
3. Resultants of monic polynomials are multiplicative in each argument:
   $$ \operatorname{Res}(F_1 F_2, G) = \operatorname{Res}(F_1, G)\operatorname{Res}(F_2, G), \qquad \operatorname{Res}(F, G_1 G_2) = \operatorname{Res}(F, G_1)\operatorname{Res}(F, G_2), $$
   and hence $\operatorname{Res}(F^a, G^b) = \operatorname{Res}(F, G)^{ab}$ for all $a, b \in \mathbb{Z}_{\ge 1}$.

*Proof.*
1. Base-changing $A/(F)$ to $\mathbb{C}$ leaves $\det(m_G)$ invariant and gives $\mathbb{C}[q]/(F)$. Write the distinct complex roots of $F$ as $\gamma_1, \dots, \gamma_u$ with multiplicities $e_1, \dots, e_u$ ($\sum_v e_v = m$). By CRT over the PID $\mathbb{C}[q]$,
   $$ \mathbb{C}[q]/(F) \cong \bigoplus_{v=1}^{u} \mathbb{C}[q]/((q - \gamma_v)^{e_v}) $$
   as $\mathbb{C}[q]$-modules, so $\det(m_G) = \prod_{v=1}^u \det\big(m_G \mid \mathbb{C}[q]/((q - \gamma_v)^{e_v})\big)$. On the local factor $\mathbb{C}[q]/((q - \gamma_v)^{e_v})$, expand $G(q) = \sum_{j=0}^n c_{v,j} (q - \gamma_v)^j$ with $c_{v,0} = G(\gamma_v)$. In the ordered $\mathbb{C}$-basis $\{1, (q - \gamma_v), \dots, (q - \gamma_v)^{e_v - 1}\}$, the matrix of multiplication by $G(q)$ is lower triangular with every diagonal entry equal to $G(\gamma_v)$. Therefore its determinant on that factor is $G(\gamma_v)^{e_v}$, and multiplying over $v$ gives
   $$ \det(m_G) = \prod_{v=1}^{u} G(\gamma_v)^{e_v} = \prod_{k=1}^{m} G(\alpha_k) = \prod_{k=1}^{m} \prod_{\ell=1}^{n} (\alpha_k - \beta_\ell) = \operatorname{Res}(F, G). $$
   Because $\gcd_{\mathbb{Q}[q]}(F, G) = 1$, no $\alpha_k$ equals any $\beta_\ell$, so $\det(m_G) \ne 0$. Swapping $F$ and $G$ negates each of the $mn$ factors $(\alpha_k - \beta_\ell)$, giving $\operatorname{Res}(F, G) = (-1)^{mn} \operatorname{Res}(G, F)$.
2. By Lemma 2.2(1)–(2) and the Mayer–Vietoris exact sequence of Proposition 3.2, $\alpha : A/(FG) \to A/(F) \oplus A/(G)$ is an injection of free $\mathbb{Z}$-modules of rank $m + n$ with $\operatorname{coker}(\alpha) \cong A/(F, G) \cong \operatorname{coker}(m_G) \cong \operatorname{coker}(m_F)$. Let $M_G \in M_m(\mathbb{Z})$ be the matrix of $m_G$ in the monomial basis of $A/(F)$. Since $\det(M_G) \ne 0$, the Smith Normal Form theorem over the PID $\mathbb{Z}$ produces unimodular $U, V \in GL_m(\mathbb{Z})$ and positive integers $e_1 \mid e_2 \mid \dots \mid e_m$ with $U M_G V = \operatorname{diag}(e_1, \dots, e_m)$. Thus
   $$ A/(F, G) \cong \operatorname{coker}(m_G) \cong \bigoplus_{i=1}^{m} \mathbb{Z}/e_i \mathbb{Z}, $$
   so $|A/(F, G)| = \prod_{i=1}^m e_i = |\det(U M_G V)| = |\det(M_G)| = |\operatorname{Res}(F, G)|$. By uniqueness of invariant factors of a finite abelian group, the non-unit invariant factors ($e_i > 1$) of $M_\alpha$, $M_G$, and $M_F$ are identical.
3. Immediate from the root-product formula $\operatorname{Res}(F, G) = \prod_{k=1}^m \prod_{\ell=1}^n (\alpha_k - \beta_\ell)$ applied to the concatenated root multisets of $F_1 F_2$ and $G_1 G_2$. $\square$

### Theorem 3.5 (Theorem C3c at arbitrary finite thickness; `brox/main/manuscript/01-cyclotomic.md:83-98`)
Let $p$ be prime, let $0 \le r_1 < r_2 < \dots < r_t$ be distinct nonnegative integers ($t \ge 1$), and let $a_1, \dots, a_t \in \mathbb{Z}_{\ge 1}$ be arbitrary positive integer thicknesses. Put $F_{\mathrm{tot}} := \prod_{i=1}^t f_{r_i}^{a_i}$. Then the canonical ring homomorphism
$$ \psi_t : A/(F_{\mathrm{tot}}) \longrightarrow \bigoplus_{i=1}^t A/(f_{r_i}^{a_i}), \qquad h + (F_{\mathrm{tot}}) \longmapsto \big(h + (f_{r_i}^{a_i})\big)_{i=1}^t, $$
is an injection of free abelian groups of equal rank $D = \sum_{i=1}^t a_i d_{r_i}$, and its exact lattice index is
$$ \Big[\bigoplus_{i=1}^t A/(f_{r_i}^{a_i}) : \operatorname{im}(\psi_t)\Big] = |\operatorname{coker}(\psi_t)| = p^{\sum_{1 \le i < j \le t} a_i a_j d_{r_i}}. $$
In particular, for the complete prime-power tower $r_i = i - 1$ ($0 \le r \le m$, $t = m + 1$ layers) at uniform thickness $a_i = N \ge 1$, the rank is $D = N p^m$ and the exact gluing index is
$$ \Big[\bigoplus_{r=0}^m A/(f_r^N) : A/\big((q^{p^m}-1)^N\big)\Big] = p^{N^2 (p^m - 1)/(p - 1)}. $$

*Proof.*
First evaluate the basic prime-power resultant: for $0 \le r < s$, Proposition 3.1 gives $f_s(q) = p + u(q) f_r(q)$ in $\mathbb{Z}[q]$. Evaluating at every complex root $\alpha$ of $f_r$ yields $f_s(\alpha) = p$. By Lemma 3.4(1) and Lemma 2.1(1),
$$ \operatorname{Res}(f_r, f_s) = \prod_{f_r(\alpha) = 0} f_s(\alpha) = p^{d_r} \qquad (0 \le r < s). $$
(Note that the sign is strictly positive $+p^{d_r}$ for all $0 \le r < s$, while in reverse order $\operatorname{Res}(f_s, f_r) = (-1)^{d_r d_s} p^{d_r}$, which is negative solely at $p = 2, r = 0, s = 1$.)

Now proceed by induction on $t \ge 1$. For $t = 1$, $\psi_1 = \operatorname{id}_{A/(f_{r_1}^{a_1})}$ is an isomorphism of free abelian groups of rank $a_1 d_{r_1}$, with cokernel $0$ of order $1 = p^0$, matching the empty sum $\sum_{1 \le i < j \le 1} = 0$.

For $t \ge 2$, set $P_{t-1} := \prod_{i=1}^{t-1} f_{r_i}^{a_i}$ and $G_t := f_{r_t}^{a_t}$. Both are monic in $\mathbb{Z}[q]$, of degrees $\sum_{i=1}^{t-1} a_i d_{r_i}$ and $a_t d_{r_t}$. Since $f_{r_t}$ is irreducible in $\mathbb{Q}[q]$ and distinct from $f_{r_1}, \dots, f_{r_{t-1}}$ (Lemma 2.1(3)), $\gcd_{\mathbb{Q}[q]}(P_{t-1}, G_t) = 1$. Factor $\psi_t$ as the composite
$$ A/(P_{t-1} G_t) \xrightarrow{\;\alpha_t\;} A/(P_{t-1}) \oplus A/(G_t) \xrightarrow{\;\psi_{t-1} \oplus \operatorname{id}\;} \Big(\bigoplus_{i=1}^{t-1} A/(f_{r_i}^{a_i})\Big) \oplus A/(G_t). $$
By Lemma 3.4(2), $\alpha_t$ is injective with finite cokernel $A/(P_{t-1}, G_t)$ of cardinality
$$ |\operatorname{coker}(\alpha_t)| = |\operatorname{Res}(P_{t-1}, G_t)| = \prod_{i=1}^{t-1} |\operatorname{Res}(f_{r_i}, f_{r_t})|^{a_i a_t} = \prod_{i=1}^{t-1} p^{a_i a_t d_{r_i}} = p^{\sum_{i=1}^{t-1} a_i a_t d_{r_i}}, $$
using Lemma 3.4(3). By the induction hypothesis, $\psi_{t-1}$ is injective with finite cokernel of cardinality $p^{\sum_{1 \le i < j \le t-1} a_i a_j d_{r_i}}$, so $\psi_{t-1} \oplus \operatorname{id}$ is injective with $\operatorname{coker}(\psi_{t-1} \oplus \operatorname{id}) \cong \operatorname{coker}(\psi_{t-1})$.

Therefore the composite $\psi_t = (\psi_{t-1} \oplus \operatorname{id}) \circ \alpha_t$ is injective, and the injectivity of $v := \psi_{t-1} \oplus \operatorname{id}$ yields the exact sequence of finite cokernels (Snake Lemma / Third Isomorphism Theorem applied to $\operatorname{im}(v \circ \alpha_t) \subseteq \operatorname{im}(v) \subseteq \bigoplus_{i=1}^t A/(f_{r_i}^{a_i})$):
$$ 0 \longrightarrow \operatorname{coker}(\alpha_t) \longrightarrow \operatorname{coker}(\psi_t) \longrightarrow \operatorname{coker}(\psi_{t-1}) \longrightarrow 0. $$
Taking cardinalities multiplies the finite orders:
$$ |\operatorname{coker}(\psi_t)| = |\operatorname{coker}(\alpha_t)| \cdot |\operatorname{coker}(\psi_{t-1})| = p^{\sum_{i=1}^{t-1} a_i a_t d_{r_i}} \cdot p^{\sum_{1 \le i < j \le t-1} a_i a_j d_{r_i}} = p^{\sum_{1 \le i < j \le t} a_i a_j d_{r_i}}. $$
Finally, for $r_i = i - 1$ ($0 \le r \le m$) and uniform thickness $a_i = N$, Lemma 2.1(1) gives $\prod_{r=0}^m f_r^N = (q^{p^m} - 1)^N$, rank $D = N \sum_{r=0}^m d_r = N p^m$, and exponent
$$ N^2 \sum_{s=1}^{m} \sum_{r=0}^{s-1} d_r = N^2 \sum_{s=1}^{m} p^{s-1} = N^2 \frac{p^m - 1}{p - 1}. \quad \square $$

*Quantitative confirmation of `brox/main/manuscript/01-cyclotomic.md:101`:* Per basis vector of $A/((q^{p^m}-1)^N)$, the average $p$-adic gluing exponent is $\frac{N(p^m - 1)}{(p-1)p^m}$, which grows linearly with thickness $N$ (total log-index $\Theta(N^2 p^{m-1} \log p)$), proving quantitatively that charging a bad prime once (or linearly in $m$ or $N$) cannot bound the unrestricted integral descent index.

---

## 4. Exact Overlap Structure at Arbitrary Finite Thickness (Closing the `01-cyclotomic.md` Gap)

Whereas `brox/main/manuscript/01-cyclotomic.md:71-77` characterizes the overlap ring $A/(f_r, f_s) = A/(f_r, p)$ only at thickness $a = b = 1$, and `brox/main/manuscript/01-cyclotomic.md:83-98` computes only the *cardinality* of the cokernel at arbitrary thickness, the exact overlap ideal $(f_r^a, f_s^b)$ and abelian-group invariant factors exhibit a sharp structural transition governed by the degree ratio $k := d_s / d_r$.

### Lemma 4.1 (Exact base-$f_r$ expansion of $f_s$)
Let $p$ be prime and $0 \le r < s$. Then $d_r \mid d_s$, with integer quotient
$$ k := \frac{d_s}{d_r} = \begin{cases} (p-1)p^{s-1} & \text{if } r = 0, \\ p^{s-r} & \text{if } r \ge 1. \end{cases} $$
There exists a unique polynomial $u_{r,s}(q) \in A = \mathbb{Z}[q]$ of degree $< d_s$ satisfying $u_{r,s}(q) \equiv 1 \pmod{f_r(q)}$ such that
$$ f_s(q) = p \cdot u_{r,s}(q) + f_r(q)^k \quad \text{in } A = \mathbb{Z}[q]. $$

*Proof.* Since $f_r$ is monic of degree $d_r$ and $f_s$ is monic of degree $d_s = k d_r$, repeated monic Euclidean division in $\mathbb{Z}[q]$ yields unique polynomials $c_0, c_1, \dots, c_{k-1} \in \mathbb{Z}[q]$ with $\deg c_j < d_r$ such that
$$ f_s(q) = f_r(q)^k + \sum_{j=0}^{k-1} c_j(q) f_r(q)^j. $$
Reducing modulo $p$ in $\mathbb{F}_p[q]$ and applying Lemma 2.1(2) gives
$$ (q-1)^{d_s} = \overline{f_s(q)} = \big((q-1)^{d_r}\big)^k + \sum_{j=0}^{k-1} \overline{c_j(q)}\, \overline{f_r(q)}^j = (q-1)^{d_s} + \sum_{j=0}^{k-1} \overline{c_j(q)}\, \overline{f_r(q)}^j, $$
so $\sum_{j=0}^{k-1} \overline{c_j(q)}\, \overline{f_r(q)}^j = 0$ in $\mathbb{F}_p[q]$. Because $\deg \overline{c_j} < d_r = \deg \overline{f_r}$ for every $j$, uniqueness of base-$\overline{f_r}$ expansion in $\mathbb{F}_p[q]$ forces $\overline{c_j} = 0$, i.e., $c_j(q) = p \tilde{c}_j(q)$ with $\tilde{c}_j \in \mathbb{Z}[q]$ for all $0 \le j \le k-1$. Moreover, reducing $f_s(q)$ modulo $f_r(q)$ gives remainder $c_0(q)$ of degree $< d_r$, while Proposition 3.1 gives $f_s(q) \equiv p \pmod{f_r(q)}$ with $\deg(p) = 0 < d_r$. By uniqueness of remainder modulo monic $f_r$, $c_0(q) = p$, hence $\tilde{c}_0(q) = 1$. Setting $u_{r,s}(q) := 1 + \sum_{j=1}^{k-1} \tilde{c}_j(q) f_r(q)^j \in 1 + f_r A$ completes the proof. $\square$

*Concrete examples:*
- $p = 2, r = 0, s = 1$ ($k = 1$): $f_1(q) = 2 + f_0(q)$, $u_{0,1} = 1$.
- $p = 2, r = 0, s = 2$ ($k = 2$): $f_2(q) = q^2 + 1 = 2(1 + f_0(q)) + f_0(q)^2$.
- $p = 3, r = 1, s = 2$ ($k = 3$): $f_2(q) = 3\big(1 + (q-1) f_1(q) - q f_1(q)^2\big) + f_1(q)^3$.

### Theorem 4.2 (Exact two-layer thickened overlap and sharp $(f_r^a, p^b)$ criterion)
Let $p$ be prime, $0 \le r < s$, $k = d_s / d_r \in \mathbb{Z}_{\ge 1}$, and $a, b \in \mathbb{Z}_{\ge 1}$.
1. **Universal presentation:** Since $f_r$ is nilpotent in $A/(f_r^a)$, the element $u_{r,s}(q) \in 1 + f_r A$ is a unit in $A/(f_r^a)$, and the exact two-layer overlap ring in $0 \to A/(f_r^a f_s^b) \to A/(f_r^a) \oplus A/(f_s^b) \to A/(f_r^a, f_s^b) \to 0$ is
   $$ A/(f_r^a, f_s^b) = A/\big(f_r^a,\; (p u_{r,s} + f_r^k)^b\big). $$
2. **Exact if-and-only-if criterion for the naive mod-$p^b$ overlap:**
   $$ (f_r^a, f_s^b) = (f_r^a, p^b) \iff \forall j \in \mathbb{Z} \text{ with } 1 \le j < \frac{a}{k},\quad v_p\!\binom{b}{j} \ge j $$
   (with the convention $v_p(0) = +\infty$, noting that if $b < a/k$ then $j = b$ satisfies $1 \le b < a/k$ and $v_p\binom{b}{b} = 0 < b$, so $b \ge \lceil a/k \rceil$ is necessary whenever $a > k$). When this criterion holds,
   $$ A/(f_r^a, f_s^b) = A/(f_r^a, p^b) \cong (\mathbb{Z}/p^b\mathbb{Z})[q]/(f_r^a) \cong (\mathbb{Z}/p^b\mathbb{Z})^{a d_r}. $$
   In particular:
   - **Thin lower-layer regime ($1 \le a \le k$, i.e., $a d_r \le d_s$):** the condition is vacuous, so $(f_r^a, f_s^b) = (f_r^a, p^b)$ holds for **all** $b \ge 1$ (generalizing Theorem C3b at $a = b = 1$ and the $a = 1$, arbitrary-$b$ case).
   - **Thick lower-layer regime ($a > k$):** the naive overlap $(f_r^a, p^b)$ fails whenever some $1 \le j < a/k$ has $v_p\binom{b}{j} < j$ (always at $b = 1$, and e.g. at $p = 2, r = 0, s = 1$ for $(a, b) = (2, 1), (2, 3), (3, 4), (5, 16)$), yet is *rescued* when $p$-divisibility of $b$ clears all $1 \le j < a/k$ (e.g. $p = 2, r = 0, s = 1$ at $(a, b) = (2, 2), (3, 8), (4, 8)$, and $p = 3, r = 0, s = 1$ at $(a, b) = (3, 3), (5, 9)$).

*Proof.*
1. Immediate from Lemma 4.1 and the Mayer–Vietoris sequence for $I = (f_r^a)$ and $J = (f_s^b)$.
2. By Theorem 3.5, $|A/(f_r^a, f_s^b)| = p^{a b d_r}$. Meanwhile, because $f_r^a$ is monic of degree $a d_r$, $A/(f_r^a, p^b) \cong (\mathbb{Z}/p^b\mathbb{Z})[q]/(f_r^a) \cong (\mathbb{Z}/p^b\mathbb{Z})^{a d_r}$ also has cardinality $p^{a b d_r}$. Therefore $(f_r^a, f_s^b) = (f_r^a, p^b)$ holds if and only if $(f_r^a, f_s^b) \subseteq (f_r^a, p^b)$, i.e., $f_s^b \in (f_r^a, p^b)$.

   Expand by Lemma 4.1:
   $$ f_s^b = (p u_{r,s} + f_r^k)^b = \sum_{j=0}^{b} \binom{b}{j} p^{b-j} u_{r,s}^{b-j} f_r^{k j}. $$
   - **($\Leftarrow$):** Suppose $v_p\binom{b}{j} \ge j$ for all $1 \le j < a/k$. The $j = 0$ term is $p^b u_{r,s}^b \in (p^b)$. Every term with $1 \le j < a/k$ has $v_p\big(\binom{b}{j} p^{b-j}\big) \ge b$, hence lies in $(p^b)$. Every term with $j \ge a/k$ has $k j \ge a$, hence lies in $(f_r^a)$. Thus $f_s^b \in (f_r^a, p^b)$.
   - **($\Rightarrow$):** Suppose to the contrary that there exists $j \in \mathbb{Z}$ with $1 \le j < a/k$ and $v_p\binom{b}{j} < j$, and choose the *smallest* such integer $j_0$. Note $j_0 \le b$ (since $\binom{b}{j} = 0$ for $j > b$) and $k j_0 + 1 \le a$. Consider the quotient ring $B := A/(f_r^{k j_0 + 1}, p^b)$, which is a quotient of $A/(f_r^a, p^b)$ and is a free $\mathbb{Z}/p^b\mathbb{Z}$-module with basis $\{q^i f_r^m : 0 \le i < d_r,\; 0 \le m \le k j_0\}$. In $B$:
     - the $j = 0$ term vanishes mod $p^b$;
     - every term with $1 \le j < j_0$ has $v_p\binom{b}{j} \ge j$, so $\binom{b}{j} p^{b-j} \equiv 0 \pmod{p^b}$ and the entire $j$-th summand vanishes in $B$;
     - every term with $j > j_0$ has $k j \ge k j_0 + k \ge k j_0 + 1$, so it vanishes in $B$;
     - since $u_{r,s} \equiv 1 \pmod{f_r}$, $u_{r,s}^{b-j_0} f_r^{k j_0} \equiv f_r^{k j_0} \pmod{f_r^{k j_0 + 1}}$.

     Hence in $B$, $f_s^b \equiv \binom{b}{j_0} p^{b - j_0} f_r^{k j_0} \pmod{(f_r^{k j_0 + 1}, p^b)}$. Because $v_p\big(\binom{b}{j_0} p^{b-j_0}\big) = b - j_0 + v_p\binom{b}{j_0} < b$, the coefficient of the basis element $1 \cdot f_r^{k j_0}$ in $B$ is nonzero. Thus $f_s^b \notin (f_r^{k j_0 + 1}, p^b) \supseteq (f_r^a, p^b)$, contradiction. $\square$

### Proposition 4.3 (Exact Dedekind-quotient SNF for arbitrary left thicknesses when $a_k = 1$)
Let $p$ be prime, $0 \le r_1 < \dots < r_{k-1} < r_k$, and $a_1, \dots, a_{k-1} \in \mathbb{Z}_{\ge 1}$, with $P_{k-1} := \prod_{i=1}^{k-1} f_{r_i}^{a_i}$ and $M := \sum_{i=1}^{k-1} a_i d_{r_i}$. Write $M = q_0 d_{r_k} + r_0$ with $q_0 \in \mathbb{Z}_{\ge 0}$ and $0 \le r_0 < d_{r_k}$. Then as rings and abelian groups:
$$ A/(P_{k-1}, f_{r_k}) \cong \mathbb{Z}[\zeta_{p^{r_k}}] / \mathfrak{p}_{r_k}^{M} \cong (\mathbb{Z}/p^{q_0 + 1}\mathbb{Z})^{r_0} \oplus (\mathbb{Z}/p^{q_0}\mathbb{Z})^{d_{r_k} - r_0}, $$
where $\mathfrak{p}_{r_k} = (\zeta_{p^{r_k}} - 1)$ is the unique prime ideal above $p$ in $\mathbb{Z}[\zeta_{p^{r_k}}]$.

*Proof.* Under $A/(f_{r_k}) \xrightarrow{\sim} \mathbb{Z}[\zeta_{p^{r_k}}]$ ($q \mapsto \zeta := \zeta_{p^{r_k}}$), $\mathfrak{p}_{r_k} = (\zeta - 1)$ satisfies $(p) = \mathfrak{p}_{r_k}^{d_{r_k}}$ and $N(\mathfrak{p}_{r_k}) = p$. For each $i < k$, Lemma 2.1(2) gives $f_{r_i}(\zeta) \equiv (\zeta - 1)^{d_{r_i}} \pmod{p}$. Because $r_i < r_k$, either $d_{r_i} < d_{r_k}$ (in which case $v_{\mathfrak{p}_{r_k}}((\zeta - 1)^{d_{r_i}}) = d_{r_i} < d_{r_k} = v_{\mathfrak{p}_{r_k}}(p)$, so $v_{\mathfrak{p}_{r_k}}(f_{r_i}(\zeta)) = d_{r_i}$), or $p = 2, r_i = 0, r_k = 1$ (where $f_0(-1) = -2$ generates $(2) = \mathfrak{p}_1^1 = \mathfrak{p}_1^{d_0}$ directly). In all cases, $\mathfrak{p}_{r_k}^{d_{r_i}} \mid (f_{r_i}(\zeta))$, while the ideal norm is $|N_{\mathbb{Q}(\zeta)/\mathbb{Q}}(f_{r_i}(\zeta))| = |\operatorname{Res}(f_{r_k}, f_{r_i})| = p^{d_{r_i}} = N(\mathfrak{p}_{r_k}^{d_{r_i}})$. Hence $(f_{r_i}(\zeta)) = \mathfrak{p}_{r_k}^{d_{r_i}}$ exactly in $\mathbb{Z}[\zeta]$, so
$$ (P_{k-1}(\zeta)) = \prod_{i=1}^{k-1} \mathfrak{p}_{r_k}^{a_i d_{r_i}} = \mathfrak{p}_{r_k}^{M}. $$
Passing to the $p$-adic completion $\mathbb{Z}_p[\zeta]$ (which preserves the finite $p$-group quotient), $\pi := \zeta - 1$ is a uniformizer with $(p) = (\pi^{d_{r_k}})$ and $\{1, \pi, \dots, \pi^{d_{r_k}-1}\}$ is a $\mathbb{Z}_p$-basis of $\mathbb{Z}_p[\zeta]$. For each $0 \le i < d_{r_k}$, the least $e \ge 0$ such that $p^e \pi^i \in (\pi^M)$ is $e = q_0 + 1$ for $0 \le i < r_0$ and $e = q_0$ for $r_0 \le i < d_{r_k}$, giving the stated $\mathbb{Z}$-Smith Normal Form decomposition. $\square$

### Proposition 4.4 (Failure of pairwise compatibility for $t \ge 3$ layers)
At $p = 2$ and three unthickened layers $(f_0, f_1, f_2) = (q - 1, q + 1, q^2 + 1)$ ($a_1 = a_2 = a_3 = 1$), let $L_{\mathrm{pw}} \subseteq A/(f_0) \oplus A/(f_1) \oplus A/(f_2) \cong \mathbb{Z}^4$ be the subgroup of tuples compatible on all three pairwise overlaps $(f_0, f_1)$, $(f_0, f_2)$, $(f_1, f_2)$. Then:
1. $[\mathbb{Z}^4 : L_{\mathrm{pw}}] = 4$, whereas $[\mathbb{Z}^4 : \operatorname{im}(\psi_3)] = 8$ (with $\operatorname{coker}(\psi_3) \cong \mathbb{Z}/2\mathbb{Z} \oplus \mathbb{Z}/4\mathbb{Z}$), leaving a genuine triple-overlap obstruction $[L_{\mathrm{pw}} : \operatorname{im}(\psi_3)] = 2$.
2. Explicitly, $v = (0 \bmod f_0,\; 0 \bmod f_1,\; (1 - q) \bmod f_2) \in L_{\mathrm{pw}} \setminus \operatorname{im}(\psi_3)$: it admits integral pairwise lifts $P_{01} = 0$, $P_{02} = 1 - q$, and $P_{12} = -q(q+1)$, yet admits no global lift in $A/(f_0 f_1 f_2) = A/(q^4 - 1)$, while $2v$ lifts via $(1-q)(1-q^2)$.

*Proof.* A tuple $(a, b, c_0 + c_1 q) \in \mathbb{Z} \oplus \mathbb{Z} \oplus (\mathbb{Z} \oplus \mathbb{Z}q)$ satisfies pairwise compatibility iff $a \equiv b \pmod 2$ (overlap $A/(f_0, f_1) \cong \mathbb{F}_2$), $a \equiv c_0 + c_1 \pmod 2$ (overlap $A/(f_0, f_2) \cong \mathbb{F}_2$), and $b \equiv c_0 - c_1 \pmod 2$ (overlap $A/(f_1, f_2) \cong \mathbb{F}_2$). Because $c_0 - c_1 \equiv c_0 + c_1 \pmod 2$, the third congruence follows from the first two; hence $L_{\mathrm{pw}}$ has index $2^2 = 4$ in $\mathbb{Z}^4$. By Theorem 3.5, $\operatorname{im}(\psi_3)$ has index $2^{d_0 + d_0 + d_1} = 2^3 = 8$. Any global lift $P(q)$ of $(0, 0, 1 - q)$ must be divisible by $f_0 f_1 = q^2 - 1$; since $q^2 - 1 \equiv -2 \pmod{q^2 + 1}$, every multiple of $q^2 - 1$ reduces mod $f_2$ into $2\mathbb{Z}[i]$, whereas $1 - i \notin 2\mathbb{Z}[i]$ (as $N(1-i) = 2 \nmid 4 = N(2)$). Meanwhile $P_{01} = 0$, $P_{02} = 1 - q$, and $P_{12} = -q(q+1) = (1-q) - (q^2+1)$ give exact pairwise lifts, and $(1-q)(1-q^2) \equiv (0, 0, 2 - 2q)$. $\square$

### Proposition 4.5 (Multi-prime comaximality and exact bridge to GSWZ Proposition 5.1)
1. **Cross-prime comaximality:** For distinct primes $p \ne \ell$ and integers $r, s \ge 1$,
   $$ |\operatorname{Res}(\Phi_{p^r}, \Phi_{\ell^s})| = 1, \qquad (\Phi_{p^r}^a, \Phi_{\ell^s}^b) = A \quad (\forall a, b \ge 1). $$
   Consequently, for any finite set $S$ of distinct primes, thickness $a_0 \ge 0$ on $f_0 = \Phi_1$, and positive prime-power layers $\{(p, r, a_{p,r}) : p \in S, r \ge 1\}$, the gluing index factors completely across primes:
   $$ \Big[\bigoplus : A/\Big(\Phi_1^{a_0} \prod_{p \in S} \prod_{r \ge 1} \Phi_{p^r}^{a_{p,r}}\Big)\Big] = \prod_{p \in S} p^{a_0 \sum_{r \ge 1} a_{p,r} + \sum_{1 \le r < s} a_{p,r} a_{p,s} d_{p,r}}. $$
2. **Within-layer Taylor index and GSWZ Proposition 5.1 bridge (`papers/pdf/habiro-number-field.pdf`, pp. 59–63):** For every integer $m \ge 1$ and thickness $a \ge 1$, the Taylor-expansion map
   $$ \tau_{m,a} : \mathbb{Z}[q]/(\Phi_m(q)^a) \longrightarrow \mathbb{Z}[\zeta_m][u]/(u^a), \qquad q \longmapsto \zeta_m(1 - u), $$
   is an injection of free $\mathbb{Z}$-modules of equal rank $a \varphi(m)$ with exact index $|\operatorname{disc}(\Phi_m)|^{\binom{a}{2}}$. Therefore, for every $N \ge 2$, the GSWZ truncated Habiro-to-Taylor embedding $\iota^N : \mathbb{Z}[q]/((q;q)_{N-1}) \to \mathcal{P}_{\mathbb{Z}}^N = \bigoplus_{m=1}^{N-1} \mathbb{Z}[\zeta_m][u]/(u^{a_m})$ ($a_m := \lfloor (N-1)/m \rfloor$, rank $N(N-1)/2$; `habiro-number-field.pdf` pp. 60–62, eqs. (303)–(315)) factors as
   $$ \mathbb{Z}[q]/((q;q)_{N-1}) \xrightarrow{\;\text{CRT gluing}\;} \bigoplus_{m=1}^{N-1} \mathbb{Z}[q]/(\Phi_m^{a_m}) \xrightarrow{\;\bigoplus \tau_{m,a_m}\;} \mathcal{P}_{\mathbb{Z}}^N, $$
   yielding the exact index factorization
   $$ |\det(M_N)| = \prod_{n=1}^{N-1} D_1(n) D_2(n) = \Bigg(\prod_{1 \le m < m' \le N-1} |\operatorname{Res}(\Phi_m, \Phi_{m'})|^{a_m a_{m'}}\Bigg) \cdot \Bigg(\prod_{m=1}^{N-1} |\operatorname{disc}(\Phi_m)|^{\binom{a_m}{2}}\Bigg). $$

*Proof.*
1. Let $\zeta$ be a primitive $p^r$-th root of unity. Since $\gcd(\ell, p) = 1$, both $\zeta^{\ell^s}$ and $\zeta^{\ell^{s-1}}$ are primitive $p^r$-th roots of unity, so in $\mathbb{Z}[\zeta]$, both $\zeta^{\ell^s} - 1$ and $\zeta^{\ell^{s-1}} - 1$ generate the same prime ideal $\mathfrak{p}_{p^r} = (\zeta - 1)$. Hence their quotient $\Phi_{\ell^s}(\zeta) = (\zeta^{\ell^s} - 1)/(\zeta^{\ell^{s-1}} - 1)$ is a unit in $\mathbb{Z}[\zeta]^\times$, so $|N_{\mathbb{Q}(\zeta)/\mathbb{Q}}(\Phi_{\ell^s}(\zeta))| = |\operatorname{Res}(\Phi_{p^r}, \Phi_{\ell^s})| = 1$. By Lemma 3.4(2)–(3), $|A/(\Phi_{p^r}^a, \Phi_{\ell^s}^b)| = 1$, so $(\Phi_{p^r}^a, \Phi_{\ell^s}^b) = A$. Inducting on factors via Lemma 3.4(2)–(3) multiplies all pairwise $|\operatorname{Res}|$, where cross-prime factors equal $1$ and each prime $p$ contributes its Theorem 3.5 factor.
2. Under $q = \zeta_m(1 - u)$, $\Phi_m(\zeta_m(1 - u)) = -\zeta_m \Phi_m'(\zeta_m) u + O(u^2) \in u \mathbb{Z}[\zeta_m][u]$, so $\Phi_m^a$ maps into $(u^a)$ and $\tau_{m,a}$ is well-defined and respects the $\Phi_m$-adic / $u$-adic filtrations of length $a$. On the $j$-th associated graded piece ($0 \le j \le a - 1$), $\Phi_m(q)^j g(q) \mapsto (-\zeta_m \Phi_m'(\zeta_m))^j g(\zeta_m) u^j + O(u^{j+1})$. Because $-\zeta_m \in \mathbb{Z}[\zeta_m]^\times$ is a unit and $|N_{\mathbb{Q}(\zeta_m)/\mathbb{Q}}(\Phi_m'(\zeta_m))| = |\operatorname{disc}(\Phi_m)|$, multiplication by $(-\zeta_m \Phi_m'(\zeta_m))^j$ on $\mathbb{Z}[\zeta_m]$ is injective of index $|\operatorname{disc}(\Phi_m)|^j$. Multiplying over $j = 0, \dots, a-1$ gives $\prod_{j=0}^{a-1} |\operatorname{disc}(\Phi_m)|^j = |\operatorname{disc}(\Phi_m)|^{\binom{a}{2}}$. Composing the CRT injection with $\bigoplus_{m=1}^{N-1} \tau_{m,a_m}$ multiplies the two finite lattice indices. (Note a minor indexing convention in GSWZ `habiro-number-field.pdf`, p. 62, eq. (313): for the rank-$N(N-1)/2$ matrix $M_N$ of $\iota^N : \mathbf{H}_{\mathbb{Z}}^N \to \mathcal{P}_{\mathbb{Z}}^N$ illustrated at $N = 5$ in eq. (312), the $N - 1$ diagonal blocks correspond to $n = 1, \dots, N - 1$, giving $|\det(M_5)| = 1 \cdot 4 \cdot 54 \cdot 6144 = 1{,}327{,}104$, which appears in the $N = 4$ column of GSWZ's table on p. 62.) $\square$

---

## 5. Analysis of Gaps, Unstated Hypotheses, and Scope Boundaries

| ID | the source notes citation | Finding | Severity / Resolution |
|---|---|---|---|
| **G1** | `brox/main/manuscript/01-cyclotomic.md:71-77` | Theorem C3b omits the hypothesis $0 \le r < s$ (present in Lemma C3a at `L63`). Reversing $r > s$ or taking $r = s$ falsifies the cokernel $A/(f_r, p)$. | Minor unstated hypothesis; repaired explicitly in Proposition 3.2 and tested by negative control NC2. |
| **G2** | `brox/main/manuscript/01-cyclotomic.md:71-98`; `brox/main/MASTER_PLAN.md:13`; `rounds/077/P0.md:9` | `01-cyclotomic.md` determines the exact overlap ring only at unthickened layers $a = b = 1$ (C3b) and only the cardinality/index at arbitrary thickness (C3c). Naive $(f_r^a, f_s^b) \stackrel{?}{=} (f_r^a, p^b)$ fails whenever $a > d_s/d_r$ and $\exists 1 \le j < a d_r/d_s$ with $v_p\binom{b}{j} < j$ (first counterexample: $p=2, r=0, s=1, a=2, b=1$, giving $\mathbb{Z}/4\mathbb{Z} \not\cong (\mathbb{Z}/2\mathbb{Z})^2$). | Genuine structural omission relative to F0.3 criterion ("exact overlap and index at arbitrary finite thickness"); resolved completely by Lemma 4.1, Theorem 4.2, and Proposition 4.3, verified across 74 SNF cases and NC3. |
| **G3** | `brox/main/manuscript/01-cyclotomic.md:71-98` | For $t \ge 3$ layers, pairwise compatibility on all $\binom{t}{2}$ pairs is not sufficient for global integral gluing even at thickness $1$. | Structural omission; witnessed explicitly by Proposition 4.4 at $p=2, (f_0, f_1, f_2)$ with $(0, 0, 1-q)$ and NC5. |
| **G4** | `brox/main/manuscript/01-cyclotomic.md:81,95-97` | Compressed proof steps: (i) $(F) \cap (G) = (FG)$ for general monic $\mathbb{Q}$-coprime $F, G$; (ii) injectivity of $m_G$ and SNF identity $|\operatorname{coker}(m_G)| = |\det(m_G)|$; (iii) Snake-Lemma multiplicativity of finite cokernel orders in the layer induction; (iv) explicit sharp Habiro truncation threshold $N_0 = \max_i(a_i p^{r_i})$ and surjectivity $\widehat{\mathbb{Z}[q]} \twoheadrightarrow A/((q;q)_N)$. | Presentation compression (no mathematical error); all four proved explicitly in Lemmas 2.2, 3.4, Corollary 3.3, and Theorem 3.5. |
| **G5** | `brox/main/manuscript/01-cyclotomic.md:59,99`; `brox/main/computations/check_gluing.py:74-94`; `papers/pdf/habiro-number-field.pdf` pp. 6–7, 59–65 | (a) GSWZ Propositions 5.1–5.4 target Taylor jets $\mathcal{P}_{\mathbb{Z}}^N$, adding the within-layer factor $\prod |\operatorname{disc}(\Phi_m)|^{\binom{a_m}{2}}$ over Brox's CRT target, and for number fields invert $\Delta$ (`pp. 6-7, 17, 64-65`; `Synthesis.md:58`). (b) `computations/check_gluing.py` computes only Bareiss determinants on 17 cases (no SNF, no negative control) and drops out-of-order pairs at `L77-78`. | Clarified by Proposition 4.5 and superseded locally by `studies/Gluing/Gluing.py`. |
| **G6** | `brox/main/MASTER_PLAN.md:13,97`; `brox/main/manuscript/01-cyclotomic.md:3,101`; `frobenius/result.md:30-45`; `Synthesis.md:19` | `F0.3` is elementary algebraic scaffolding (`brox/main/MASTER_PLAN.md:97`) showing an integral gluing *obstruction* (quadratic thickness growth). On the torus model, specialization counts every prime-power layer (`frobenius/result.md:34-45`), while inverting $S$-smooth $[n]$ collapses the section ring to $\mathbb{Z}[S^{-1}]$ (`frobenius/result.md:30`). Does not prove `F0.5`, `F0.5c`, `F0.7a`, or `P0-exit`. | Explicit scope boundary preserved throughout. |

---

## 6. Independent Exact Integer Smith Normal Form Verification (`studies/Gluing/Gluing.py`)

`studies/Gluing/Gluing.py` uses Python stdlib exact arithmetic only (`int`, `fractions.Fraction`, `math`, `itertools`; zero floats, zero external libraries). On every matrix $M$, `smith_normal_form_Z` certifies unimodular $U, V$ with explicit inverses $U U^{-1} = I$, $V V^{-1} = I$, $U M V = D$ diagonal with $0 < d_1 \mid \dots \mid d_r$, cross-checked against an independent fraction-free Bareiss determinant and (for $\dim \le 12$) exact `Fraction` inversion $M^{-1} = V D^{-1} U$ verifying $\operatorname{lcm}(\operatorname{denom}(M^{-1})) = d_{\max} = \exp(\operatorname{coker}(\psi))$.

Summary of executed results (`exit_code = 0`, `mismatches = 0`, 99 static `assert` statements):
- **409 certified $\mathbb{Z}$-SNF matrices** (up to dimension 25), including **124** single-prime Theorem C3c cases across $p \in \{2, 3, 5, 7\}$, $1 \le t \le 4$ layers, gapped and consecutive towers, and arbitrary thicknesses up to $a = 8$ (plus **105** exact `Fraction` inverse checks, **20** uniform prime-power tower checks of $p^{N^2 (p^m - 1)/(p-1)}$, **17/17** exact Bareiss replays of `brox/main/computations/check_gluing.py`, and **10** sharp Habiro truncation checks $F \mid (q;q)_{N_0}$ and $F \nmid (q;q)_{N_0 - 1}$).
- **15** cyclotomic product identities and **22** exact base-$f_r$ expansions verifying Lemma 4.1.
- **74** two-layer thickened overlap SNF checks verifying Theorem 4.2 (**44** matching $(f_r^a, p^b)$ including **16** nontrivial $a > k$ binomial-valuation rescues, **30** strict mismatches), plus **40** Dedekind-quotient SNF checks verifying Proposition 4.3 (including 8 multi-layer step-$k$ cases).
- **1** full triple-layer obstruction verification confirming Proposition 4.4 (exhaustive check on $(\mathbb{Z}/4\mathbb{Z})^4$: pairwise index $4$, global index $8$, explicit non-liftability of $(0, 0, 1-q)$).
- **16** multi-prime comaximality and factorization SNF checks and **32** GSWZ Proposition 5.1 bridge checks verifying Proposition 4.5 (including direct exact determinant/SNF verification of GSWZ table values $1, 4, 216, 1{,}327{,}104, 99{,}532{,}800{,}000$).
- **5/5 deliberate mutated negative controls caught (`AssertionError`)**:
  - `NC1`: unthickened formula $p^{\sum d_{r_i}}$ fails on $p = 2, [(0, 2), (1, 1)]$ (true index $4 \ne 2$).
  - `NC2`: reversed layer degree $d_{r_j}$ fails on $p = 3, [(0, 1), (1, 1)]$ (true index $3 \ne 9$).
  - `NC3`: naive $(f_r^a, f_s^b) = (f_r^a, p^b)$ fails on $p = 2, r = 0, s = 1, a = 2, b = 1$ (true SNF $(4,) \ne (2, 2)$).
  - `NC4`: mutated non-cyclotomic polynomial $q + 3$ in place of $f_1 = q + 1$ fails C3c ($4 \ne 2$).
  - `NC5`: pairwise-compatibility sufficiency fails for $t = 3$ at $p = 2, (f_0, f_1, f_2)$ on $(0, 0, 1 - q)$ ($U v = [0, -1, 0, 2]$ not divisible by $\operatorname{diag} = [1, 1, 2, 4]$).
