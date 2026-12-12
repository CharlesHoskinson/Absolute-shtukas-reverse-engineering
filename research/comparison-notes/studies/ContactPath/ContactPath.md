# Extension of the Differential Obstruction to Polynomial Horizontal Curves

---

## Main claim

We audit `rounds/080/Contact.md:1-33` line-by-line and resolve whether its differential obstruction extends to polynomial horizontal curves $\gamma(Z) \in \mathrm{UT}_{s+1}(L[Z])$ of degree $d \ge 2$ ($s \ge 2$):

1. **Exact boundary of the original affine two-zero law (`local conditional deduction`):**
   - A polynomial curve $\gamma(Z) = \gamma_0(I + ZN)$ of entrywise degree $1$ in $\mathrm{UT}_{s+1}(L[Z])$ is horizontal in $Z$ ($\gamma^{-1} D_Z\gamma \in \mathfrak{n}_1[Z]$) if and only if $N \in \mathfrak{n}_1$ and $N^2 = 0$, i.e., $N = \sum_{i \in S} c_i E_{i,i+1}$ with no consecutive simple-root indices in $S$ (Corollary 3.3).
   - For **every** entrywise degree-$1$ horizontal curve (even with multiple non-adjacent directions, $\partial c_i \ne 0$, and arbitrary nonconstant shift $\partial t \ne 0$), the original two-zero law and multiplier $(1 - 1/m)^{-1}$ of `rounds/080/Contact.md:13,17` hold **without modification**—even though for $s \ge 3$ the individual weight-$3$ Maurer–Cartan entries attain degree $2$ (Corollary 3.3).
   - The original affine two-zero law **breaks sharply at entrywise degree $d = 2$** (the exact lowest possible degree $\ge 2$), already at the smallest rank $s = 2$ ($\mathrm{UT}_3$), in two geometrically distinct ways (Theorem 4.1):
     - **Type I** (curved single-direction polynomial, $\partial_c \gamma = 0$, velocity degree $r = 1$, $d = 2$): $\gamma(Z) = I + Z(Z-1)E_{12}$, $g = I + X E_{23}$.
     - **Type IIa** (constant-velocity $1$-parameter horizontal subgroup, $r = 0$, $d = 2$, denominator $2$): $\gamma(Z) = \exp(Z(E_{12} + X E_{23}))$, $g = I - \frac{1}{2}X E_{23}$.
     - **Type IIb** (zero-denominator integral family in $\mathrm{UT}_3(\mathbb{Z}[X, Z])$, $D \ge 2$): $\gamma_D(Z)$ with $x(Z) = Z$, $y(Z) = -X q'(Z)$, $z(Z) = X(q(Z) - Z q'(Z))$, $q(Z) = \prod_{k=0}^{D-1}(Z-k)$, giving $(\theta(\gamma_D(Z)))_{1,3} = q(Z)$ with $g = I$, achieving $b_{\mathrm{in}} = 0 \to b_{\mathrm{out}} = 1$ at $m = D$ and exact sharpness $(m - D)y = mx$ for every $m > D$.
   - Moreover, **an explicit $8$-layer pure-$\mathbb{Z}[X, Z]$ path of degree-$2$ horizontal curves with $m = 2$, integer shifts $t = \pm 1$, and zero mismatch ($\varepsilon = 0$)** sends $(I, I) \in \mathrm{UT}_3(\mathbb{Z})^2$ to $(I + 4X E_{13}, I + 4X E_{13})$ (and with denominator $2$ sends $(I, I)$ to $(I + X E_{13}, I + X E_{13})$), directly refuting the transcendence-degree obstruction of `rounds/080/Contact.md:23` when $m_l \le D_l$ (Theorem 4.2).

2. **Rigorous extension to arbitrary polynomial horizontal curves in characteristic $0$ (`local conditional deduction`):**
   - For any polynomial horizontal curve $\gamma(Z) \in \mathrm{UT}_{s+1}(L[Z])$ over a characteristic-$0$ field $L$, horizontality in $Z$ ($\pi_{\ge 2}(\gamma^{-1} D_Z\gamma) = 0$) is the **exact necessary and sufficient condition** for the chain-rule shift-derivative term $\theta_Z(\gamma)(z)\cdot \partial z$ to vanish on all superdiagonals of distance $\ge 2$ under arbitrary nonconstant shifts $\partial z \ne 0$ (Proposition 2.1).
   - Although the naive Maurer–Cartan degree grows linearly with the nilpotency step $s$, reaching $\deg_Z \Phi_s = s(r+1)$ (or $(s-1)(r+1)$ when $\partial_c V = 0$), the **Zero-Curvature Weight-Cascade Theorem** (Theorems 2.2 and 3.2) proves that the governing root threshold $D_2(\gamma)$ is **completely independent of $s$**:
     $$D_2(\gamma) \le D_{\mathrm{eff}}(\gamma) \le \min\big(d,\; 2(r+1)\big),$$
     sharpening to $D_2(\gamma) \le r + 1$ whenever $\big[\int_0^Z \partial_c V(t)\,dt,\, V(Z)\big] = 0$ (in particular when $\partial_c V = 0$ or $V$ has non-adjacent simple-root support). Any $D_2(\gamma) + 1$ distinct horizontal nodes force $\Phi_2 \equiv 0$, which cascades inductively via $D_Z \Phi_w = [\Phi_{w-1}, V] = 0$ to $\Phi_3 \equiv \dots \equiv \Phi_s \equiv 0$.
   - Under the sharp admission floor $m_l > D_l$ on every active parallel block, the **Generalized Mass Recurrence** (Theorem 5.3) holds rigorously by induction with exact causal mismatch weighting:
     $$b_{\mathrm{final}} \le b_0 \prod_{l=1}^L \Lambda_l + \sum_{r=0}^L \varepsilon_r \prod_{l=r+1}^L \Lambda_l \le \left(b_0 + \sum_{r=0}^L \varepsilon_r\right) \prod_{l=1}^L \Lambda_l, \qquad \Lambda_l = (1 - \rho_l)^{-1},$$
     where $\rho_l = \max_{k \text{ active}} D_{l,k}/m_{l,k} < 1$, and preserves every transcendence-degree and formal-box conclusion of `rounds/080/Contact.md:21-29`.

3. **Denominator, valuation, and small-characteristic risks D1–D4 (`local conditional deduction`):**
   - **D1 (Chen integration denominators):** Constructing $\gamma$ from an integral velocity $V(Z)$ of degree $r$ introduces denominators dividing $\prod_{k=1}^w \operatorname{lcm}(1, \dots, k(r+1))$ at weight $w$, with exact denominator $(r+1)^w w!$ for $v_i(Z) = Z^r$ and exact LCM $s!$ for $\exp(ZV)$ (Section 6.1).
   - **D2 (Positive characteristic $p > 0$):** Both $D \ge p$ (via $Z^p - Z$) and Frobenius horizontal curves $\gamma(Z) = I + X(Z^{p^2} - Z^p)E_{13}$ (which satisfy $D_Z \gamma = 0$ identically!) break the obstruction for **all** $m \ge 1$ ($b_{\mathrm{in}} = 0 \to b_{\mathrm{out}} = 1$). The weight cascade itself breaks at $\deg_Z \Phi_w \ge p$ because $\ker(D_Z) = L[Z^p]$. Inside the safe regime $D < p$ and $\deg_Z \Phi_w < p$ ($2 \le w \le s$), the obstruction survives with the sharp zero bound $N_{\mathrm{zero}}(m, D, p) = D\lfloor m/p \rfloor + \min(D, m \bmod p) \le D\lceil m/p \rceil$ (Section 6.2).
   - **D3 (Prime-power rings $\mathbb{Z}/p^{a+1}\mathbb{Z}$):** Extending `formal/MaskBox.lean:56-63` (`MaskBox.contactUnit`) and `rounds/080/Split.md:50`, vanishing at $D+1$ nodes pairwise incongruent modulo $p$ forces identical vanishing modulo $p^{a+1}$ with **zero valuation loss** whenever $p > D$, because $\det V(z_0, \dots, z_D) = \prod_{r<s}(z_s - z_r)$ is a unit. For $p \le D$, the consecutive-node Vandermonde superfactorial $\det V(0, \dots, D) = \prod_{k=1}^D k!$ loses valuation $\sum_{k=1}^D v_p(k!) > 0$, witnessed explicitly by $2Z(Z-1) \equiv 0 \pmod 4$, $3Z(Z-1)(Z-2) \equiv 0 \pmod 9$, and $2Z(Z-1)(Z-2)(Z-3) \equiv 0 \pmod{16}$ (Section 6.3).
   - **D4 (IR54 §3 Hermite pullback):** Pulling back Carnot-weight-$M$ polynomials along a velocity-degree-$r$ horizontal curve multiplies $x$-degree by $r + 1$, raising Hermite node counts to $m_l \ge (r+1)L_0/\sigma_l^2$ and factorial denominators from $(b!)^{2\nu}$ to $(((r+1)b)!)^{2\nu}$ (`brox/6f2e1535/research/independent/56-polynomial-masks.md:96,102,106,233`). Crucially, the ratio $D_l / m_l \le 2\sigma_l^2/L_0$ remains bounded independently of $r$, so polynomial horizontal curves compatible with IR54 §3's Hermite leakage budget **do not** escape the characteristic-$0$ obstruction (Section 6.4).

---

## 1. Analysis of `rounds/080/Contact.md`

| Citation | Claim in `rounds/080/Contact.md` | Audit Verdict (`local conditional deduction`) | Exact Scope Notes / Verification Anchors |
|---|---|---|---|
| `rounds/080/Contact.md:1-3` | Scope: tests growing-variable extension of IR54 §§4–7 (`brox/6f2e1535/research/independent/56-polynomial-masks.md:118-242`), not fixed-variable statement; formal mask identities only. | **Verified** | Consistent with `rounds/080/Status.md:3,5` and `rounds/080/Lattice.md:50`. |
| `rounds/080/Contact.md:7` | $\operatorname{char}(L) = 0$ with derivation $\partial$; $g \in \mathrm{UT}_{s+1}(L)$ ($s \ge 2$); $\theta(g) = g^{-1}\partial g$; horizontal $\iff \pi_{\ge 2}\theta(g) = 0$; uniform list fraction $b$ invariant under reordering/uniform repetition; permutation with mismatch $\varepsilon$ gives $b' \le b + \varepsilon$. | **Verified** (with minor implicit nonemptiness condition $N \ge 1$) | $\partial(1) = \partial(0) = 0 \implies \partial g \in \mathfrak{n}$, $g^{-1} \in \mathrm{UT}_{s+1}(L) \implies \theta(g) \in \mathfrak{n}$. Uniform list must be nonempty ($N \ge 1$) for $b = \#\text{bad}/N$ to be defined. Mismatch at $\le \varepsilon N$ indices adds at most $\varepsilon N$ nonhorizontal entries. |
| `rounds/080/Contact.md:9-13` | For $E = E_{i,i+1}$, $\theta(g(I+zE)) = \theta(g) + z(\theta(g)E - E\theta(g)) + (\partial z)E$; $E\theta(g)E = 0$; high entries affine in $z$ even for $\partial z \ne 0$; block $u + jv \to u + (j+t)v$ ($0 \le j < m$, $m \ge 2$, multiplicity $\nu$) obeys $b_{\mathrm{out}} \le \frac{m}{m-1} b_{\mathrm{in}}$ in both directions. | **Verified** (exact for $E = E_{i,i+1}$ and char $0$; relies on right-multiplication) | $(E_{i,i+1}\theta(g)E_{i,i+1})_{a,c} = \delta_{a,i}\theta(g)_{i+1,i}\delta_{c,i+1} = 0$ since $\theta(g)$ is strictly upper triangular. $(\partial z)E \in \mathfrak{n}_1$ has zero projection under $\pi_{\ge 2}$. Matches `formal/MaskBox.lean:34-48` (`MaskBox.contact`, `MaskBox.block`). Left-multiplication $(I+zE)g$ fails (Prop. 2.1, NC3). Char $p > 0$ fails when $m > p$ because $j$ collapses mod $p$. |
| `rounds/080/Contact.md:15-19` | Parallel batching uses worst layer multiplier; induction yields $b_{\mathrm{final}} \le (b_{\mathrm{initial}} + \sum \varepsilon)\prod_l (1 - 1/m_l)^{-1}$ (1), with each mismatch multiplied only by subsequent factors; IR54 §3 Hermite $m_l \ge L_0/\sigma_l^2$ implies product $\le \exp(2\sum \sigma_l^2/L_0)$. | **Verified** (with two explicit scope conditions) | (i) Inert identity blocks ($m_k = 1$, $v = 0$ or $t = 0$) have multiplier $1 \le (1 - 1/m_l)^{-1}$ and must be excluded from $\min m_l$ (as explicitly stated in `rounds/080/Split.md:15`). (ii) From `brox/6f2e1535/research/independent/56-polynomial-masks.md:85-86,106`, $L_0 = 4s^2 \ge 16$, $W_0 = \binom{s+2}{3} \ge 4$, $\sigma \in [W_0/q, 1/4]$, so $\nu = \lfloor \sigma q \rfloor \ge W_0 \ge 4$ and $\nu \le \sigma q$, giving $m_l = b = \lceil L_0 q/(\sigma \nu) \rceil \ge L_0/\sigma^2 \ge 256$. For $0 \le x \le 1/2$, $(1-x)^{-1} \le e^{2x}$ holds rigorously (Section 5.3; fails at $x = 4/5$, NC6a). |
| `rounds/080/Contact.md:21-25` | $K = \mathbb{Q}(\text{input \& unshifted output entries})$; if RHS of (1) with $b_0 = 0$ is $< 1$ and path ends at output multiplied by $I + y E_{1,s+1}$, then $y$ is algebraic over $K$. Multi-path transcendence degree $\le \frac{s(s+1)}{2}(M_{\mathrm{in}} + M_{\mathrm{out}})$; shifts $A, AX_1, \dots, AX_u$ ($A \ne 0$) need $\ge \frac{2u}{s(s+1)}$ total symbols. | **Verified** | Let $L_0 \subset L$ be generated over $K$ by all finitely many entries along the path. If $y$ is transcendental over $K$, extend $\{y\}$ to a transcendence basis $T$ of $L_0/K$; in char $0$, $L_0/K(T)$ is separable algebraic, so the $K$-derivation $\partial(y)=1$, $\partial(T\setminus\{y\})=0$ extends uniquely to $L_0$. Centrality of $I + y E_{1,s+1}$ gives $\theta(g(I+yE_{1,s+1})) = \theta(g) + (\partial y)E_{1,s+1} = E_{1,s+1}$ for $g \in \mathrm{UT}_{s+1}(K)$, so $b_0 = 0$, $b_{\mathrm{final}} = 1$, contradicting RHS $< 1$. Since $X_i = (AX_i)/A \in \mathbb{Q}(A, AX_1, \dots, AX_u)$, $\operatorname{tr.deg}_{\mathbb{Q}} \ge u$, giving $M_{\mathrm{in}} + M_{\mathrm{out}} \ge 2u/(s(s+1))$. |
| `rounds/080/Contact.md:27-29` | Enlarged step-two box (`rounds/080/Hint.md:3-5`): fresh central coefficient of $X$ varying over $-R, \dots, R$ requires RHS of (1) $\ge \frac{2R}{2R+1}$. Formal polynomial box fiber test: fix all coefficients except the $X$-coefficient in the central entry; $(\theta(g))_{1,s+1}$ shifts by $+1$ per unit even when all other entries depend on $X$. | **Verified** (requires monomial $X$ to appear in the central box) | Writing $g(c) = g(0)(I + c X E_{1,s+1})$ with $c \in \mathbb{Z}$ gives $\theta(g(c)) = \theta(g(0)) + c E_{1,s+1}$, regardless of how other entries of $g(0)$ depend on $X$ or whether $\partial(X_j) \ne 0$ for $j \ne 1$. In char $0$, at most one $c \in \{-R, \dots, R\}$ makes $(\theta(g(c)))_{1,s+1} = 0$, yielding $b_{\mathrm{final}} \ge 2R/(2R+1)$ (tested in `ContactPath.py` Suite 1c). Requires central box degree $\ge 1$ in $X$ (satisfied in IR54 §5, `brox/6f2e1535/research/independent/56-polynomial-masks.md:132`, where $s M_i \ge 1$). If $\operatorname{tr.deg}_{\mathbb{Q}} K < u$, some $X_i$ is transcendental over $K$. |
| `rounds/080/Contact.md:31-33` | Limits: every $\mathbb{Q}$-derivation on a number field vanishes; formal vs evaluation matching; IR54 fixed-variable path does not violate (1). | **Verified** | For $F/\mathbb{Q}$ algebraic, minimal polynomial $f(\alpha)=0 \implies f'(\alpha)\partial\alpha = 0 \implies \partial\alpha = 0$ since $f'(\alpha) \ne 0$ in char $0$. IR54 (`brox/6f2e1535/research/independent/56-polynomial-masks.md:163-164`) fixes $u$ variables in the initial alphabets $\mu(\boldsymbol M_0, L_\pm)$, so $K = \mathbb{Q}(X_1,\dots,X_u)$ kills all $\partial$. |

**Audit Conclusion (`local conditional deduction`):** Within its stated scope (characteristic $0$, first-superdiagonal affine lines $g(I + z E_{i,i+1})$, nonempty uniform lists, active blocks $m_l \ge 2$), `rounds/080/Contact.md` has **no unsupported proof step**. Every step is verified directly and checked in `ContactPath.py` Suite 1 (`184` exact checks). Its rigidity depends critically on four structural features: (a) right-multiplication, (b) horizontality in the curve parameter, (c) entrywise degree $1$, and (d) characteristic $0$.

---

## 2. Polynomial Horizontal Curves and the Zero-Curvature Identity

Let $L$ be a field with a derivation $\partial : L \to L$, and fix $s \ge 2$. Let $\mathrm{UT}_{s+1}(L)$ be the group of $(s+1) \times (s+1)$ upper unitriangular matrices and $\mathfrak{n} = \bigoplus_{w=1}^s \mathfrak{n}_w$ its strictly upper triangular Lie algebra, graded by superdiagonal weight $w = c - a$:
$$\mathfrak{n}_w = \operatorname{span}_L\{E_{a, a+w} : 1 \le a \le s + 1 - w\}, \qquad [\mathfrak{n}_a, \mathfrak{n}_b] \subset \mathfrak{n}_{a+b}.$$
Let $\pi_{\ge 2} : \mathfrak{n} \to \bigoplus_{w=2}^s \mathfrak{n}_w$ be the projection onto superdiagonals of distance $\ge 2$. For $g \in \mathrm{UT}_{s+1}(L)$, the left-invariant Maurer–Cartan form is $\theta(g) = g^{-1}\partial g \in \mathfrak{n}$, and $g$ is **horizontal** (for $\partial$) if $\pi_{\ge 2}\theta(g) = 0$.

Let $Z$ be a formal indeterminate over $L$. On $L[Z]$, define two commuting derivations:
- the **curve-parameter derivation** $D_Z = \frac{d}{dZ}$ ($D_Z|_L = 0$, $D_Z(Z) = 1$), and
- the **coefficient derivation** $\partial_c$ ($\partial_c|_L = \partial$, $\partial_c(Z) = 0$).

Clearly $[D_Z, \partial_c] = 0$ on $L[Z]$ (check on monomials: $D_Z\partial_c(aZ^k) = k(\partial a)Z^{k-1} = \partial_c D_Z(aZ^k)$).

**Definition 2.0 (Polynomial horizontal curve).** A polynomial matrix $\gamma(Z) \in \mathrm{UT}_{s+1}(L[Z])$ is a **polynomial horizontal curve** (in $Z$) if its curve-parameter Maurer–Cartan form lies in $\mathfrak{n}_1[Z]$:
$$V(Z) := \gamma(Z)^{-1} D_Z\gamma(Z) = \sum_{i=1}^s v_i(Z) E_{i, i+1} \in \mathfrak{n}_1[Z] \qquad \Longleftrightarrow \qquad \pi_{\ge 2}\big(\gamma(Z)^{-1} D_Z\gamma(Z)\big) = 0.$$
We call $V(Z)$ the **horizontal velocity** of $\gamma$, $r := \deg_Z V(Z)$ its **velocity degree** (with $\deg_Z(0) = -\infty$), and $d := \deg_Z(\gamma) = \max_{1 \le a < c \le s+1} \deg_Z \gamma_{a,c}(Z)$ its **entrywise degree**.

Given a basepoint $g \in \mathrm{UT}_{s+1}(L)$ and a polynomial curve $\gamma(Z) \in \mathrm{UT}_{s+1}(L[Z])$, define the formal coefficient-variation Maurer–Cartan matrix:
$$\Phi(Z) := (g\gamma(Z))^{-1} \partial_c(g\gamma(Z)) = \gamma(Z)^{-1}\theta(g)\gamma(Z) + \gamma(Z)^{-1}(\partial_c\gamma)(Z) \in \mathfrak{n}[Z].$$
Since $\gamma(Z) \in \mathrm{UT}_{s+1}(L[Z])$ has determinant $1$, $\gamma(Z)^{-1} \in \mathrm{UT}_{s+1}(L[Z])$ has polynomial entries in $Z$ (no $Z$-denominators), so $\Phi(Z) \in \mathfrak{n}[Z]$ is a matrix of polynomials in $Z$ over $L$.

### Proposition 2.1 (Chain Rule, Term-3 Vanishing, and Left-vs-Right Asymmetry) (`local conditional deduction`)

1. For every $g \in \mathrm{UT}_{s+1}(L)$, every polynomial curve $\gamma(Z) \in \mathrm{UT}_{s+1}(L[Z])$, and every $z \in L$,
   $$\theta\big(g\cdot \gamma(z)\big) = \underbrace{\gamma(z)^{-1}\theta(g)\gamma(z)}_{\text{Term 1}} + \underbrace{\gamma(z)^{-1}(\partial_c\gamma)(z)}_{\text{Term 2}} + \underbrace{\big(\gamma(z)^{-1}(D_Z\gamma)(z)\big)\cdot \partial(z)}_{\text{Term 3}} = \Phi(z) + \theta_Z(\gamma)(z)\cdot \partial(z),$$
   where $\theta_Z(\gamma)(Z) := \gamma(Z)^{-1} D_Z\gamma(Z)$.
2. **Exact criterion for nonconstant shifts:** If $\gamma(Z)$ is horizontal in $Z$, then Term 3 lies in $\mathfrak{n}_1$ for every $z \in L$, so
   $$\pi_{\ge 2}\theta\big(g\cdot \gamma(z)\big) = \pi_{\ge 2}\Phi(z) \qquad \text{for every } z \in L,$$
   **independent of $\partial(z)$** (in particular for $z = u + (j+t)v$ with arbitrary nonconstant $u, v, t \in L$). Conversely, if $\pi_{\ge 2}\theta_Z(\gamma)(Z) \not\equiv 0$ (non-horizontal curve) over a field $L$ containing a transcendental element $X$ with $\partial X = 1$ (e.g. $\gamma(Z) = I + Z E_{13} \in \mathrm{UT}_3(\mathbb{Q}[Z])$, $g = I$, $u = 0$, $v = 1$, $t = X$), then $\pi_{\ge 2}\theta(g\gamma(j)) = 0$ at all $m$ integer inputs $j \in \{0, \dots, m-1\}$ ($b_{\mathrm{in}} = 0$) while $\pi_{\ge 2}\theta(g\gamma(j + X)) = \pi_{\ge 2}\theta_Z(\gamma)(j + X) \ne 0$ for all $j$ ($b_{\mathrm{out}} = 1$), breaking every block bound for all $m \ge 1$.
3. **Left-multiplication breaks left-horizontality:** For left-multiplied moves $\gamma(z)\cdot g$,
   $$\theta(\gamma(z)\cdot g) = g^{-1}\theta(\gamma(z))g + \theta(g) = g^{-1}\Phi_\gamma(z)g + g^{-1}V(z)g\cdot \partial(z) + \theta(g).$$
   Because $\mathfrak{n}_1$ is not $\operatorname{Ad}(\mathrm{UT}_{s+1})$-invariant, $g^{-1}V(z)g$ acquires high-weight entries. Explicitly, in $\mathrm{UT}_3(\mathbb{Q}(X))$ with $g = I + E_{23}$ (constant, $\theta(g) = 0$) and the degree-$1$ horizontal line $\gamma(Z) = I + Z E_{12}$, $\theta(\gamma(z)g) = (\partial z)(E_{12} + E_{13})$; hence at $z = j$ ($0 \le j < m$) all $m$ inputs are horizontal ($b_{\mathrm{in}} = 0$), while at $z = j + X$ all $m$ outputs have $\theta_{1,3} = 1 \ne 0$ ($b_{\mathrm{out}} = 1$).

*Proof.* For any polynomial $f(Z) = \sum c_k Z^k \in L[Z]$ and $z \in L$, the Leibniz rule gives $\partial(f(z)) = \sum (\partial c_k) z^k + \sum k c_k z^{k-1}\partial z = (\partial_c f)(z) + (D_Z f)(z)\cdot \partial z$. Applying this entrywise to $\gamma(Z)$ yields $\partial(\gamma(z)) = (\partial_c \gamma)(z) + (D_Z \gamma)(z)\cdot \partial z$. By the Maurer–Cartan cocycle identity $\theta(gh) = h^{-1}\theta(g)h + \theta(h)$, substituting $h = \gamma(z)$ gives (1). Projecting by $\pi_{\ge 2}$ gives $\pi_{\ge 2}\theta(g\gamma(z)) = \pi_{\ge 2}\Phi(z) + \pi_{\ge 2}(\theta_Z(\gamma)(z))\partial z$. If $\gamma$ is horizontal, $\pi_{\ge 2}(\theta_Z(\gamma)(Z)) \equiv 0$, proving the first half of (2). For the converse, take $\gamma(Z) = I + Z E_{13}$ and $g = I$: $\theta(\gamma(j)) = 0$ since $\partial j = 0$, whereas $\theta(\gamma(j+X)) = E_{13} \ne 0$ since $\partial(j+X) = 1$. For (3), the cocycle identity gives $\theta(\gamma(z)g) = g^{-1}\theta(\gamma(z))g + \theta(g)$; with $g = I + E_{23}$ and $\gamma(Z) = I + Z E_{12}$, $(I - E_{23})(\partial z)E_{12}(I + E_{23}) = (\partial z)(E_{12} + E_{13})$. $\square$

### Theorem 2.2 (Zero-Curvature Flat-Connection Identity) (`local conditional deduction`)

Let $\gamma(Z) \in \mathrm{UT}_{s+1}(L[Z])$ be a polynomial horizontal curve with velocity $V(Z) = \gamma(Z)^{-1} D_Z\gamma(Z) \in \mathfrak{n}_1[Z]$, and let $g \in \mathrm{UT}_{s+1}(L)$. Writing $\Phi(Z) = \sum_{w=1}^s \Phi_w(Z)$ with $\Phi_w(Z) \in \mathfrak{n}_w[Z]$, we have:
$$D_Z \Phi(Z) = \partial_c V(Z) + [\Phi(Z), V(Z)]. \tag{ZC}$$
Decomposing (ZC) by superdiagonal weight $w = 1, \dots, s$ yields the exact triangular ODE system:
$$D_Z \Phi_1(Z) = \partial_c V(Z), \qquad D_Z \Phi_w(Z) = [\Phi_{w-1}(Z), V(Z)] \quad (2 \le w \le s). \tag{ZC-w}$$

*Proof.* Put $U(Z) := g\cdot \gamma(Z) \in \mathrm{UT}_{s+1}(L[Z])$. Since $D_Z(g) = 0$, we have $U^{-1} D_Z U = \gamma^{-1} D_Z\gamma = V$ and $U^{-1}\partial_c U = \Phi$. Differentiating $U^{-1} U = I$ gives $D_Z(U^{-1}) = -V U^{-1}$ and $\partial_c(U^{-1}) = -\Phi U^{-1}$. Therefore:
$$D_Z \Phi = D_Z(U^{-1}\partial_c U) = -V\Phi + U^{-1} D_Z\partial_c U, \qquad \partial_c V = \partial_c(U^{-1} D_Z U) = -\Phi V + U^{-1}\partial_c D_Z U.$$
Since $[D_Z, \partial_c] = 0$, subtracting yields $D_Z\Phi - \partial_c V = \Phi V - V\Phi = [\Phi, V]$, proving (ZC). Since $V \in \mathfrak{n}_1[Z]$, $\partial_c V \in \mathfrak{n}_1[Z]$, and $[\mathfrak{n}_{w-1}, \mathfrak{n}_1] \subset \mathfrak{n}_w$ (with $[\mathfrak{n}_s, \mathfrak{n}_1] = 0$), equating weight-$w$ components gives (ZC-$w$). $\square$

---

## 3. Derivative Degree Growth, Exact Degree-1 Classification, and Weight-Cascade Collapse

Assume $\operatorname{char}(L) = 0$ throughout Section 3 (characteristic $p > 0$ is treated in Section 6.2). Factor $\gamma(Z) = \gamma_0 \tilde\gamma(Z)$ with $\gamma_0 = \gamma(0) \in \mathrm{UT}_{s+1}(L)$ and $\tilde\gamma(0) = I$. Replacing $g$ by $g\gamma_0$ preserves $g\cdot \gamma(Z) = (g\gamma_0)\cdot \tilde\gamma(Z)$, preserves $V(Z) = \tilde\gamma(Z)^{-1} D_Z\tilde\gamma(Z)$, and does not increase entrywise degree: since $\tilde\gamma_{a,c} = \sum_{k=a}^c (\gamma_0^{-1})_{a,k}\gamma_{k,c}$, we have $\deg_Z(\tilde\gamma) \le \deg_Z(\gamma) = d$.

Write $V(Z) = \sum_{i=1}^s v_i(Z) E_{i,i+1}$ and set $d_{1,i} := \deg_Z \tilde\gamma_{i,i+1}(Z)$ (so $d_{1,i} = \deg_Z v_i + 1 \ge 1$ if $v_i \not\equiv 0$, and $\tilde\gamma_{i,i+1} \equiv 0$ if $v_i \equiv 0$; put $d_{1,i}^* := d_{1,i}$ when $v_i \not\equiv 0$ and $0$ when $v_i \equiv 0$). Let $d_1 := \max_i d_{1,i}^* = r + 1$ (for nonconstant $\gamma$).

### Proposition 3.1 (Exact Entrywise, Inverse, and Naive Maurer–Cartan Degree Growth) (`local conditional deduction`)

Assume $\operatorname{char}(L) = 0$ and $\gamma(0) = I$ (i.e. $\gamma = \tilde\gamma$).

1. **Chen iterated integrals:** The ODE $D_Z \gamma = \gamma V$ with $\gamma(0) = I$ has the unique polynomial solution given inductively on $w = c - a \in \{1, \dots, s\}$ by $D_Z \gamma_{a, a+w} = \gamma_{a, a+w-1} v_{a+w-1}$, i.e.,
   $$\gamma_{a, a+w}(Z) = \int_0^Z \int_0^{t_w} \cdots \int_0^{t_2} v_a(t_1) v_{a+1}(t_2) \cdots v_{a+w-1}(t_w)\,dt_1 \cdots dt_w.$$
   Similarly $D_Z(\gamma^{-1}) = -V\gamma^{-1}$ gives $D_Z(\gamma^{-1})_{a, a+w} = -v_a(\gamma^{-1})_{a+1, a+w}$.
2. **Exact active-chain degrees:** For every $1 \le a < c \le s+1$, $\gamma_{a,c}(Z)$ (and likewise $(\gamma^{-1})_{a,c}(Z)$) is identically $0$ if $v_k \equiv 0$ for some $k \in \{a, \dots, c-1\}$, and otherwise has **exact** degree $\sum_{k=a}^{c-1} d_{1,k} \le (c - a)(r + 1)$. Consequently,
   $$\deg_Z(\gamma^{-1}) = \deg_Z(\gamma) = d = \max_{\substack{1 \le a < c \le s+1 \\ \forall k \in [a,c),\, v_k \ne 0}} \sum_{k=a}^{c-1} d_{1,k} \le s(r + 1).$$
3. **Naive Maurer–Cartan degree growth:** Without using the weight cascade, $\Phi(Z) = \gamma(Z)^{-1}\theta(g)\gamma(Z) + \gamma(Z)^{-1}\partial_c\gamma(Z)$ satisfies:
   - Weight $1$: $\deg_Z \Phi_1 \le r + 1$ (and $\deg_Z \Phi_1 \le 0$ if $\partial_c V = 0$).
   - Weight $w$ ($2 \le w \le s$): $\deg_Z \Phi_w \le w(r + 1)$ in general, and $\deg_Z \Phi_w \le (w - 1)(r + 1)$ if $\partial_c V = 0$.
   - Total degree in terms of entrywise degree $d$: $\deg_Z(\gamma^{-1}\theta(g)\gamma) \le 2d$ (Term 1 can multiply two disjoint active chains across $\theta(g)$) and $\deg_Z(\gamma^{-1}\partial_c\gamma) \le d$ (Term 2 concatenates adjacent active chains $[a, p)$ and $[p, c)$ into the single active chain $[a, c)$), giving $\deg_Z \Phi \le \min(2d, s(r+1))$.
   - **Sharpness of naive growth:** Both $\deg_Z \Phi_s = s(r+1)$ (e.g. $v_1 = Z^r$, $v_2 = X Z^r$, $v_i = (i+1)Z^r$ for $i \ge 3$, $g = I$) and $\deg_Z \Phi_3 = 2d$ (e.g. $s = 3$, $\gamma(Z) = I + Z^d(E_{12} + E_{34})$, $g = I + X E_{23}$, giving $(\Phi_3)_{1,4} = -Z^{2d}$) are attained sharply (verified across $s \in \{2,3,4,5\}$ and $r \in \{0,1\}$ in `ContactPath.py` Suite 2).

*Proof.* (1) Equating the $(a, a+w)$ entry of $D_Z\gamma = \gamma V$ with $V = \sum v_i E_{i,i+1}$ gives $D_Z\gamma_{a,a+w} = \gamma_{a,a+w-1}v_{a+w-1}$; induction on $w$ with $\gamma_{a,a} = 1$ and $\gamma_{a,c}(0) = 0$ ($a < c$) gives the iterated integral. The same applies to $D_Z(\gamma^{-1}) = -V\gamma^{-1}$. (2) In characteristic $0$, integrating a nonzero polynomial of degree $m$ gives exact degree $m + 1$, and multiplying two nonzero polynomials adds degrees; if any $v_k \equiv 0$, $D_Z\gamma_{a, k+1} = 0$ forces $\gamma_{a, k+1} \equiv 0$ and inductively $\gamma_{a,c} \equiv 0$. The symmetric recursion gives the exact same vanishing and degree for $(\gamma^{-1})_{a,c}$. (3) In Term 1, $(\gamma^{-1}\theta(g)\gamma)_{a,c} = \sum_{a \le p < q \le c} (\gamma^{-1})_{a,p}\theta(g)_{p,q}\gamma_{q,c}$ has $(p-a) + (c-q) = (c-a) - (q-p) \le w - 1$, bounding its degree by $(w-1)(r+1)$ and also by $\deg(\gamma^{-1}) + \deg(\gamma) = 2d$. In Term 2, $(\gamma^{-1}\partial_c\gamma)_{a,c} = \sum_{a \le p < c} (\gamma^{-1})_{a,p}(\partial_c\gamma)_{p,c}$; a summand is nonzero only if both $[a, p)$ and $[p, c)$ are active chains, hence $[a, c)$ is an active chain of sum $\sum_{k=a}^{c-1} d_{1,k} \le \min(d, w(r+1))$. $\square$

### Theorem 3.2 (Weight-Cascade Degree Collapse — Nilpotency-Step Independence) (`local conditional deduction`)

Assume $\operatorname{char}(L) = 0$ and let $\gamma(Z) \in \mathrm{UT}_{s+1}(L[Z])$ ($s \ge 2$) be any polynomial horizontal curve with velocity $V(Z) = \gamma(Z)^{-1} D_Z\gamma(Z) \in \mathfrak{n}_1[Z]$ of degree $r$, entrywise degree $d = \deg_Z(\gamma)$, and shifted first-superdiagonal degrees $d_{1,i}^*$. Define the **effective weight-2 degree**:
$$D_{\mathrm{eff}}(\gamma) := \max\left(\max_{1 \le i \le s} d_{1,i}^*,\;\; \max_{\substack{1 \le i \le s-1 \\ v_i \ne 0,\, v_{i+1} \ne 0}} (d_{1,i} + d_{1,i+1})\right),$$
and set
$$D_2(\gamma) := \begin{cases} \max_{1 \le i \le s} d_{1,i}^* \le r + 1 & \text{if } \left[\int_0^Z \partial_c V(t)\,dt,\; V(Z)\right] = 0, \\ D_{\mathrm{eff}}(\gamma) & \text{in general.} \end{cases}$$
Then:
1. $D_2(\gamma) \le D_{\mathrm{eff}}(\gamma) \le \min\big(d,\; 2(r + 1)\big)$ (completely independent of $s$).
2. For every $g \in \mathrm{UT}_{s+1}(L)$, $\deg_Z \Phi_2(Z) \le D_2(\gamma)$.
3. **Cascade vanishing:** If $g \cdot \gamma(z_k)$ is horizontal (for $\partial$) at $D_2(\gamma) + 1$ distinct points $z_0, z_1, \dots, z_{D_2(\gamma)} \in L$, then $\pi_{\ge 2}\Phi(Z) \equiv 0$, so **$g \cdot \gamma(z)$ is horizontal for every $z \in L$** (including every translated node $z = u + (j+t)v$ with arbitrary nonconstant $u, v, t \in L$).

*Proof.* Factor $\gamma(Z) = \gamma_0 \tilde\gamma(Z)$ with $\tilde\gamma(0) = I$, so $\deg_Z(\tilde\gamma) \le d$.
1. For each $i$, $d_{1,i}^* \le \deg_Z(\tilde\gamma) \le d$ and $d_{1,i}^* \le r + 1$. Whenever both $v_i \not\equiv 0$ and $v_{i+1} \not\equiv 0$, Proposition 3.1(2) gives $\deg_Z \tilde\gamma_{i, i+2} = d_{1,i} + d_{1,i+1}$, hence $d_{1,i} + d_{1,i+1} \le \deg_Z(\tilde\gamma) \le d$ and also $d_{1,i} + d_{1,i+1} \le 2(r + 1)$. Thus $D_2(\gamma) \le D_{\mathrm{eff}}(\gamma) \le \min(d, 2(r+1))$.
2. By (ZC-$1$), $D_Z \Phi_1 = \partial_c V$, so in characteristic $0$, $\Phi_1(Z) = \Phi_1(0) + \int_0^Z \partial_c V(t)\,dt$, where $(\int_0^Z \partial_c V)_{i, i+1} = \partial_c \tilde\gamma_{i,i+1}(Z)$ has degree $\le d_{1,i}^*$ (and is $0$ if $v_i \equiv 0$). Substituting into (ZC-$2$) gives:
   $$D_Z \Phi_2(Z) = [\Phi_1(0), V(Z)] + \left[\int_0^Z \partial_c V(t)\,dt,\; V(Z)\right].$$
   In the $(i, i+2)$ entry:
   - The first bracket is $(\Phi_1(0))_{i, i+1} v_{i+1}(Z) - v_i(Z)(\Phi_1(0))_{i+1, i+2}$, of degree $\le \max(d_{1,i}^*, d_{1,i+1}^*) - 1$.
   - The second bracket is $(\partial_c \tilde\gamma_{i,i+1}) v_{i+1} - v_i (\partial_c \tilde\gamma_{i+1, i+2})$, which vanishes identically if $v_i \equiv 0$ or $v_{i+1} \equiv 0$ (and also vanishes identically whenever $[\int_0^Z \partial_c V, V] = 0$, e.g. if $\partial_c V = 0$ or $V$ has non-adjacent support), and otherwise has degree $\le d_{1,i} + d_{1,i+1} - 1$.
   Integrating in characteristic $0$ yields $\deg_Z (\Phi_2)_{i, i+2} \le D_2(\gamma)$ for all $1 \le i \le s-1$, hence $\deg_Z \Phi_2 \le D_2(\gamma)$.
3. Suppose $\pi_{\ge 2}\theta(g\gamma(z_k)) = 0$ for $D_2(\gamma) + 1$ distinct points $z_0, \dots, z_{D_2(\gamma)} \in L$. By Proposition 2.1(2), $\Phi_w(z_k) = 0$ for all $2 \le w \le s$ and all $0 \le k \le D_2(\gamma)$. Since $\deg_Z \Phi_2 \le D_2(\gamma)$ over the field $L$, each entry of $\Phi_2(Z)$ has more distinct roots than its degree, forcing $\Phi_2(Z) \equiv 0$. Now induct on $w = 3, \dots, s$: assuming $\Phi_{w-1}(Z) \equiv 0$, (ZC-$w$) gives $D_Z \Phi_w(Z) = [\Phi_{w-1}(Z), V(Z)] = 0$. Since $\operatorname{char}(L) = 0$, $\ker(D_Z : L[Z] \to L[Z]) = L$, so $\Phi_w(Z)$ is a constant matrix in $\mathfrak{n}_w$. Evaluating at $z_0$ gives $\Phi_w(Z) \equiv \Phi_w(z_0) = 0$. Thus $\pi_{\ge 2}\Phi(Z) \equiv 0$, and Proposition 2.1(2) gives $\pi_{\ge 2}\theta(g\gamma(z)) = 0$ for every $z \in L$. $\square$

**Concrete separations between naive degree and cascade threshold (`experiment` in `ContactPath.py` Suite 2c):**
- At $s = 3, r = 0$ with $V = E_{12} + X E_{23} + Y E_{34}$ ($\partial = \partial_X$): $d = 3$ and $\deg_Z \Phi_3 = 3$ ($(\Phi_3)_{1,4} = -\frac{1}{3} Y Z^3$), yet $D_{\mathrm{eff}}(\gamma) = 2$, so **$3$ horizontal nodes** (not $4$) suffice.
- At $s = 4, r = 1$ with constant-coefficient $V = (1+Z)(E_{12} + E_{23} + E_{34} + E_{45})$ and $g = I + X E_{23}$: $d = 8$ and $\deg_Z \Phi_4 = (4-1)(1+1) = 6$, yet $D_2(\gamma) = r + 1 = 2$, so **$3$ horizontal nodes** (not $7$ or $9$) suffice.

### Corollary 3.3 (Exact Degree-1 Classification — Boundary of the Original Affine Law) (`local conditional deduction`)

Assume $\operatorname{char}(L) = 0$.
1. A polynomial curve $\gamma(Z) = \gamma_0(I + ZN)$ of entrywise degree $1$ in $\mathrm{UT}_{s+1}(L[Z])$ is horizontal in $Z$ if and only if $N \in \mathfrak{n}_1$ and $N^2 = 0$, i.e., $N = \sum_{i \in S} c_i E_{i, i+1}$ where $S \subset \{1, \dots, s\}$ contains no two consecutive integers ($i \in S \implies i + 1 \notin S$).
2. For **every** entrywise degree-$1$ horizontal curve (even with $|S| \ge 2$ and arbitrary nonconstant coefficients $\partial c_i \ne 0$), $D_2(\gamma) \le 1$, so **two distinct horizontal nodes force every node on $g\cdot \gamma(Z)$ to be horizontal**, and `rounds/080/Contact.md:13,17` holds verbatim with multiplier $(1 - 1/m)^{-1}$—even though for $s \ge 3$ and $|S| \ge 2$ the weight-$3$ entry $(\Phi_3)_{i, i+3}$ attains degree $2$.

*Proof.* (1) $(I + ZN)^{-1} D_Z(I + ZN) = \sum_{k=0}^{s-1} (-1)^k Z^k N^{k+1}$ lies in $\mathfrak{n}_1[Z]$ iff its $Z^0$-coefficient $N \in \mathfrak{n}_1$ and its $Z^1$-coefficient $-N^2 \in \mathfrak{n}_1$. Since $N \in \mathfrak{n}_1 \implies N^2 \in \mathfrak{n}_2$ and $\mathfrak{n}_1 \cap \mathfrak{n}_2 = \{0\}$, this holds iff $N \in \mathfrak{n}_1$ and $N^2 = \sum_{i=1}^{s-1} c_i c_{i+1} E_{i,i+2} = 0$, i.e., $S = \{i : c_i \ne 0\}$ has no consecutive indices. Conversely $N^2 = 0$ kills all $k \ge 1$ terms. (2) Since $V(Z) = N$ has non-adjacent support, $[\int_0^Z \partial_c V, V] = [Z \partial N, N] = 0$, and $r = 0$, so Theorem 3.2 gives $D_2(\gamma) \le r + 1 = 1$. (Directly, $N^2 = 0$ yields $N \theta_{w-2} N = [N, \theta_{w-2}]N$, so $[N, \theta_1] = 0$ kills the $Z^2$ term $-Z^2 N\theta_1 N$ in $\Phi_3$.) $\square$

**Remark 3.4 (Constant inputs vs. horizontal inputs at Layer 1).** If an input node is not merely horizontal ($\pi_{\ge 2}\Phi = 0$) but *constant* ($\Phi = 0$, including weight $1$ $\Phi_1 = 0$, as at Layer $1$ of `rounds/080/Contact.md:23`), then $\deg_Z \Phi_1 \le r + 1$ implies that **$r + 2$ constant input nodes** force $\Phi_1 \equiv 0$, hence $D_Z \Phi_2 = [\Phi_1, V] = 0 \implies \Phi_2 \equiv 0 \implies \dots \implies \Phi_s \equiv 0$. Thus for $r = 0$ (e.g. $\exp(ZV)$ of degree $d = 2$), Layer $1$ alone cannot jump from $2$ constant inputs to nonhorizontal outputs; however, once horizontal inputs with $\Phi_1 \ne 0$ are present (reachable from constant inputs in one degree-$1$ layer), $2$ horizontal inputs at degree $d = 2$ jump immediately to $b_{\mathrm{out}} = 1$.

---

## 4. Lowest-Degree ($d = 2$) Counterexamples and Sharp Universal Families

By Corollary 3.3, no counterexample to the original affine two-zero bound of `rounds/080/Contact.md:13` exists at entrywise degree $d = 1$. We now show that **entrywise degree $d = 2$ is the exact lowest-degree counterexample**, realized already in $\mathrm{UT}_3$ ($s = 2$).

### Theorem 4.1 (Lowest-Degree Counterexamples at $d = 2$ and Universal Sharp Integral Family $\gamma_D$) (`local conditional deduction`)

Over $L = \mathbb{Q}(X)$ with $\partial = \frac{d}{dX}$ and $s = 2$ ($\mathrm{UT}_3(L)$), the affine two-zero law and multiplier $(1 - 1/m)^{-1}$ of `rounds/080/Contact.md:13,17` fail at entrywise degree $d = 2$ in two geometrically distinct families:

1. **Type I (curved single-direction polynomial, $\partial_c \gamma = 0$, $r = 1$, $d = 2$, zero denominators):**
   Take $g = I + X E_{23}$ (horizontal, $\theta(g) = E_{23}$) and $\gamma(Z) = I + Z(Z-1)E_{12} \in \mathrm{UT}_3(\mathbb{Z}[Z])$. Then $\gamma^{-1} D_Z\gamma = (2Z-1)E_{12} \in \mathfrak{n}_1[Z]$ and
   $$\theta(g\cdot \gamma(Z)) = E_{23} + (2Z - 1)(\partial Z)E_{12} - Z(Z-1)E_{13}.$$
   With $u = 0$, $v = 1$, $t = 2$:
   - At $m = 2$ (inputs $j \in \{0, 1\}$, outputs $j + 2 \in \{2, 3\}$): $x = 0$ ($b_{\mathrm{in}} = 0$) and $y = 2$ ($b_{\mathrm{out}} = 1$), with $\theta_{1,3} = -2, -6$.
   - At $m = 3$ (inputs $\{0, 1, 2\}$, outputs $\{2, 3, 4\}$): $x = 1$, $y = 3$, violating $(m-1)y \le mx$ ($6 > 3$) and attaining equality $(m-2)y = mx$ ($3 = 3$).

2. **Type IIa (constant-velocity $1$-parameter horizontal subgroup, $r = 0$, $d = 2$, denominator $2$):**
   Take $V = E_{12} + X E_{23}$ (constant in $Z$, $r = 0$), $\gamma(Z) = \exp(ZV) = \begin{pmatrix} 1 & Z & \frac{1}{2} X Z^2 \\ 0 & 1 & X Z \\ 0 & 0 & 1 \end{pmatrix}$, and $g = I - \frac{1}{2} X E_{23}$ (horizontal). Then $\gamma^{-1} D_Z\gamma = V \in \mathfrak{n}_1$ and direct multiplication gives:
   $$g\cdot \gamma(Z) = \begin{pmatrix} 1 & Z & \frac{1}{2} X Z^2 \\ 0 & 1 & X(Z - \frac{1}{2}) \\ 0 & 0 & 1 \end{pmatrix}, \qquad \big(\theta(g\cdot \gamma(Z))\big)_{1,3} = \frac{1}{2} Z^2 - Z\Big(Z - \frac{1}{2}\Big) = -\frac{1}{2} Z(Z - 1).$$
   With $u = 0, v = 1, t = 2$: $x = 0, y = 2$ at $m = 2$, and $x = 1, y = 3$ at $m = 3$.

3. **Type IIb and Universal Zero-Denominator Family $\gamma_D(Z) \in \mathrm{UT}_3(\mathbb{Z}[X, Z])$ for every $D \ge 2$:**
   For any integer $D \ge 2$, put $q(Z) := \prod_{k=0}^{D-1}(Z - k) \in \mathbb{Z}[Z]$ and define
   $$\gamma_D(Z) := \begin{pmatrix} 1 & Z & X(q(Z) - Z q'(Z)) \\ 0 & 1 & -X q'(Z) \\ 0 & 0 & 1 \end{pmatrix} \in \mathrm{UT}_3(\mathbb{Z}[X, Z]).$$
   Then:
   - $\gamma_D(Z)$ has **zero denominators** (pure $\mathbb{Z}[X, Z]$) and exact entrywise degree $D$ (leading coefficient of $q - Zq'$ is $1 - D \ne 0$).
   - $\gamma_D(Z)$ is **identically horizontal in $Z$**: $D_Z\gamma_{1,3} - \gamma_{1,2} D_Z\gamma_{2,3} = X(q' - q' - Z q'') - Z(-X q'') = 0$.
   - With $g = I$, $(\theta(\gamma_D(Z)))_{1,3} = \partial_c\gamma_{1,3} - \gamma_{1,2}\partial_c\gamma_{2,3} = (q - Zq') - Z(-q') = q(Z) = \prod_{k=0}^{D-1}(Z-k)$.
   - For $u = 0, v = 1, t = D$: at $m = D$, $x = 0$ and $y = D$ ($b_{\mathrm{in}} = 0 \to b_{\mathrm{out}} = 1$); for every $m \ge D + 1$, $x = m - D$ and $y = m$, attaining **exact equality** $(m - D)y = mx$.

*Proof.* Every identity is an explicit polynomial computation verified above (and checked over exact $\mathbb{Q}[X,Z]$ in `ContactPath.py` Suite 3a–3c for $D \in \{2, 3, 4, 5\}$). At $m = D$, the roots of $q(Z)$ are precisely the input nodes $\{0, \dots, D-1\}$, while all output nodes $\{D, \dots, 2D-1\}$ exceed $D - 1$ so $q(j + D) > 0$. For $m \ge D + 1$, exactly $D$ inputs vanish and all $m$ outputs are strictly positive, giving $x = m - D$, $y = m$, and $(m - D)y = m(m - D) = mx$. $\square$

### Theorem 4.2 (End-to-End Transcendental Central-Shift Counterexample at $d = 2, m = 2, \varepsilon = 0$) (`local conditional deduction`)

Dropping the admission floor $m_l > D_l$ breaks not only the single-block inequality of `rounds/080/Contact.md:13` but also the **transcendence-degree obstruction** of `rounds/080/Contact.md:23` at the exact lowest non-affine degree $d = 2$ with $m = 2$, $\varepsilon = 0$, and **zero denominators**:

1. **Universal $2$-layer degree-$2$ right-translation gadget over $\mathbb{Z}[X, Z]$:** For any $M \in \mathrm{UT}_{s+1}(\mathbb{Z}[X])$, any $E = E_{i,i+1}$, and any $w \in \mathbb{Z}[X]$:
   - *Layer A* ($d = 2, m = 2, t = -1$, $p_1(Z) = w Z(Z-1) \in \mathbb{Z}[X, Z]$): inputs at $j \in \{0, 1\}$ are $(M, M)$ since $p_1(0) = p_1(1) = 0$; outputs at $j - 1 \in \{-1, 0\}$ are $(M(I + 2wE), M)$ since $p_1(-1) = 2w$, $p_1(0) = 0$. Reorder (free) to $(M, M(I + 2wE))$.
   - *Layer B* ($d = 2, m = 2, t = +1$, $p_2(Z) = w(-Z^2 + 3Z) \in \mathbb{Z}[X, Z]$): inputs at $j \in \{0, 1\}$ match $(M, M(I + 2wE))$ exactly since $p_2(0) = 0$, $p_2(1) = 2w$; outputs at $j + 1 \in \{1, 2\}$ are $(M(I + 2wE), M(I + 2wE))$ since $p_2(1) = p_2(2) = 2w$.
2. **Full $8$-layer path from $\mathrm{UT}_3(\mathbb{Z})$ to a transcendental central shift:** Composing this gadget four times along the commutator identity
   $$(I + 2X E_{12})(I + 2 E_{23})(I - 2X E_{12})(I - 2 E_{23}) = I + 4X E_{13}$$
   transforms the uniform list $(I, I) \in \mathrm{UT}_3(\mathbb{Z})^2$ ($K = \mathbb{Q}$, $b_0 = 0$) into $(I + 4X E_{13}, I + 4X E_{13})$ ($y = 4X$ transcendental over $K = \mathbb{Q}$, $\theta = 4E_{13}$, $b_{\mathrm{final}} = 1$) in $8$ layers using only degree-$2$ horizontal curves over $\mathbb{Z}[X, Z]$, $m = 2$, integer shifts $t = \pm 1$, and $\varepsilon = 0$.
3. **Variants:** Replacing $w$ by $w/2$ (denominator $2$ only) reaches $(I + X E_{13}, I + X E_{13})$ in $8$ layers at $d = 2, m = 2, \varepsilon = 0$. At degree $d = 3, m = 2, \varepsilon = 0$, the single integral cubic $p_3(Z) = Z(Z-1)(7 - 2Z) \in \mathbb{Z}[Z]$ ($p_3(0) = p_3(1) = 0$, $p_3(2) = p_3(3) = 6$) reaches $(I + 36X E_{13}, I + 36X E_{13})$ from $(I, I)$ in $4$ layers with $t = 2$ and zero denominators.

*Proof.* Every curve $\gamma(Z) = I + p(Z)E_{i,i+1}$ has $\gamma^{-1} D_Z\gamma = p'(Z)E_{i,i+1} \in \mathfrak{n}_1[Z]$ (horizontal) and $\deg_Z \gamma \le 2$ (resp. $3$). Direct substitution checks $p_1(0) = p_1(1) = 0$, $p_1(-1) = 2w$, $p_2(0) = 0$, $p_2(1) = p_2(2) = 2w$, and $(I + a E_{12})(I + b E_{23})(I - a E_{12})(I - b E_{23}) = I + ab E_{13}$, giving $ab = 4X$ (resp. $X$, $36X$). All $8$ layers (resp. $4$ layers) have exact mask equality at every handoff ($\varepsilon = 0$), verified symbolically in `ContactPath.py` Suite 3d–3f. $\square$

---

## 5. Rigorous Proof of the Generalized Mass Recurrence

We now prove the exact block inequality, parallel batching lemma, and full inductive mass recurrence for arbitrary paths of polynomial horizontal curves, in both characteristic $0$ and the safe positive-characteristic regime.

### Lemma 5.1 (Polynomial Horizontal Block Inequality and Reversibility) (`local conditional deduction`)

Consider a block $B$ of $m$ nodes ($0 \le j < m$), each repeated $\nu \ge 1$ times (block size $N_B = m\nu$), transporting input masks $g\cdot \gamma(u + jv)$ to output masks $g\cdot \gamma(u + (j+t)v)$, where $\gamma(Z) \in \mathrm{UT}_{s+1}(L[Z])$ is a polynomial horizontal curve and $g \in \mathrm{UT}_{s+1}(L)$, $u, v, t \in L$ are arbitrary. Let $x, y \in \{0, \dots, m\}$ be the numbers of nonhorizontal input and output nodes, respectively.

1. **(Characteristic $0$):** Let $D \ge D_2(\gamma)$ (Theorem 3.2; in particular one may take $D = D_{\mathrm{eff}}(\gamma)$ or $D = \min(d, 2(r+1))$). Require the **admission floor** $m > D$. Then
   $$(m - D) y \le m x, \qquad \text{equivalently} \qquad b_{\mathrm{out}}(B) \le \left(1 - \frac{D}{m}\right)^{-1} b_{\mathrm{in}}(B).$$
   The exact same inequality $(m - D)x \le my$ holds in reverse.
2. **(Characteristic $p > 0$, safe degree regime):** Suppose $\operatorname{char}(L) = p > 0$, $\deg_Z \Phi_w < p$ for all $2 \le w \le s$, $D_2(\gamma) \le D < p$, and $m > D$. Set
   $$N_{\mathrm{zero}}(m, D, p) := D \left\lfloor \frac{m}{p} \right\rfloor + \min(D,\; m \bmod p).$$
   Then $N_{\mathrm{zero}}(m, D, p) < m$ and
   $$\big(m - N_{\mathrm{zero}}(m, D, p)\big) y \le m x, \qquad \text{equivalently} \qquad b_{\mathrm{out}}(B) \le \left(1 - \frac{N_{\mathrm{zero}}(m, D, p)}{m}\right)^{-1} b_{\mathrm{in}}(B),$$
   and symmetrically in reverse. At $D = 1$, $N_{\mathrm{zero}}(m, 1, p) = \lceil m/p \rceil$, recovering `rounds/080/Split.md:15,31`. For $D \ge 2$ and $0 < (m \bmod p) < D$, $N_{\mathrm{zero}}(m, D, p)$ is strictly sharper than $D\lceil m/p \rceil$.

*Proof.* Multiplying by $\nu \ge 1$ cancels in $b_{\mathrm{in}}(B) = x\nu/(m\nu) = x/m$ and $b_{\mathrm{out}}(B) = y/m$.
- If $v = 0$, then $u + jv = u = u + (j+t)v$ for all $j$, so $y = x$, and $(m - N_0)y \le my = mx$ holds trivially for any $0 \le N_0 < m$.
- Suppose $v \ne 0$. If $y = 0$, the LHS is $0 \le mx$. Suppose $y > 0$: then at least one output node $z_* = u + (j_* + t)v$ is nonhorizontal, so $\pi_{\ge 2}\Phi(Z) \not\equiv 0$ by Proposition 2.1(2).
  - *In characteristic $0$:* By Theorem 3.2(3), at most $D_2(\gamma) \le D$ distinct elements of $L$ can be zeros of $\pi_{\ge 2}\Phi(Z)$. Since $v \ne 0$ and $\operatorname{char}(L) = 0$, the map $j \mapsto u + jv$ is injective on $\{0, \dots, m-1\}$. Hence at most $D$ input nodes are horizontal, i.e. $m - x \le D \implies x \ge m - D$. Since $y \le m$ and $m - D > 0$, $(m - D)y \le (m - D)m = m(m - D) \le mx$.
  - *In characteristic $p > 0$:* Since $\deg_Z \Phi_w < p$ for all $w \ge 2$, the weight cascade of Theorem 3.2 still operates because $\ker(D_Z : L[Z]_{< p} \to L[Z]) = L$; hence $\Phi_2(Z) \not\equiv 0$ (otherwise $\Phi_2 \equiv 0 \implies D_Z \Phi_3 = 0 \implies \Phi_3 \equiv \text{const}$, and if some node were horizontal $\Phi_3 \equiv 0$, inductively forcing $\pi_{\ge 2}\Phi \equiv 0$ whenever even $D+1$ distinct roots in $L$ exist!). More precisely, if $\pi_{\ge 2}\Phi(z) = 0$ at $D + 1$ distinct points $z_0, \dots, z_D \in L$, then $\Phi_2$ (degree $\le D$) vanishes identically, and inductively for $w = 3, \dots, s$, $D_Z \Phi_w = [\Phi_{w-1}, V] = 0$ with $\deg_Z \Phi_w < p$ forces $\Phi_w$ constant, hence $\Phi_w \equiv \Phi_w(z_0) = 0$. Therefore $\pi_{\ge 2}\Phi(u + jv) = 0$ for at most $D$ distinct values of $j \bmod p$ (since $v \ne 0$ makes $r \mapsto u + rv$ injective on $\mathbb{F}_p$). Write $m = q_0 p + r_0$ with $0 \le r_0 < p$: among $\{0, \dots, m-1\}$, exactly $r_0$ residue classes mod $p$ have size $q_0 + 1$ and $p - r_0$ have size $q_0$. The sum of the $D$ largest class sizes is $D q_0 + \min(D, r_0) = N_{\mathrm{zero}}(m, D, p)$. Note $m - N_{\mathrm{zero}} = (p - D)q_0 + (r_0 - \min(D, r_0)) > 0$ because either $q_0 \ge 1$ (giving $\ge p - D \ge 1$) or $q_0 = 0$ and $r_0 = m > D$ (giving $m - D \ge 1$). Thus $x \ge m - N_{\mathrm{zero}}$, so $(m - N_{\mathrm{zero}})y \le m(m - N_{\mathrm{zero}}) \le mx$.
- *Reversibility:* Write $u' := u + tv$ and $t' := -t$; then output nodes are $u' + jv$ and input nodes are $u' + (j + t')v$, so the identical proof gives the reverse inequality. $\square$

### Lemma 5.2 (Parallel Batching with Heterogeneous and Inert Blocks) (`local conditional deduction`)

Suppose a layer $l$ partitions a nonempty finite uniform list of $N \ge 1$ masks into $K \ge 1$ disjoint blocks $B_1, \dots, B_K$ of sizes $N_k = m_k \nu_k$ ($\sum_{k=1}^K N_k = N$), where each $B_k$ is either an inert identity block ($\lambda_k := 1$, $\rho_k := 0$) or an active polynomial-horizontal-curve block satisfying Lemma 5.1 with $\rho_k < 1$ and $\lambda_k := (1 - \rho_k)^{-1}$ ($\rho_k = D_k/m_k$ in char $0$, or $N_{\mathrm{zero}}(m_k, D_k, p)/m_k$ in the safe char-$p$ regime). Put $\rho_l := \max_{1 \le k \le K} \rho_k < 1$ and $\Lambda_l := \max_{1 \le k \le K} \lambda_k = (1 - \rho_l)^{-1} \ge 1$. Then
$$b_{\mathrm{out}} \le \Lambda_l \, b_{\mathrm{in}}.$$

*Proof.* Let $X_k = \nu_k x_k$ and $Y_k = \nu_k y_k$ be the nonhorizontal counts on $B_k$. By Lemma 5.1 (or $Y_k = X_k$ on inert blocks), $Y_k \le \lambda_k X_k \le \Lambda_l X_k$ for every $k = 1, \dots, K$. Summing over $k$ and dividing by $N \ge 1$ gives:
$$b_{\mathrm{out}} = \frac{1}{N}\sum_{k=1}^K Y_k \le \frac{1}{N}\sum_{k=1}^K \Lambda_l X_k = \Lambda_l \cdot \frac{1}{N}\sum_{k=1}^K X_k = \Lambda_l \, b_{\mathrm{in}}. \qquad \square$$

### Theorem 5.3 (Generalized Mass Recurrence and Analytic Exponential Bound) (`local conditional deduction`)

Consider any finite path starting from a nonempty uniform list $\mathcal{L}_0$ with nonhorizontal fraction $b_0 = b_{\mathrm{initial}}$, composed of an arbitrary interleaved sequence of uniform repetitions, exact reorderings, permutation matchings with mismatch fractions $\varepsilon_r \in [0, 1]$, and $L \ge 0$ parallel layers satisfying Lemma 5.2 with multipliers $\Lambda_l = (1 - \rho_l)^{-1} \ge 1$ ($1 \le l \le L$). Grouping consecutive reorderings/repetitions and summing consecutive permutation mismatches between layers puts the path into canonical form
$$\mathcal{L}_0 \xrightarrow{\text{perm } \varepsilon_0} \widetilde{\mathcal{L}}_0 \xrightarrow{\text{layer } 1} \mathcal{L}_1 \xrightarrow{\text{perm } \varepsilon_1} \cdots \xrightarrow{\text{layer } L} \mathcal{L}_L \xrightarrow{\text{perm } \varepsilon_L} \mathcal{L}_{\mathrm{final}}.$$
Then:
1. **Exact causal mass recurrence:** With the convention $\prod_{l=L+1}^L \Lambda_l := 1$,
   $$b_{\mathrm{final}} \le b_0 \prod_{l=1}^L \Lambda_l + \sum_{r=0}^L \varepsilon_r \prod_{l=r+1}^L \Lambda_l. \tag{MR-causal}$$
   Equality in (MR-causal) is attained sharply (strictly below (MR-coarse) whenever $L \ge 1$, $\Lambda_l > 1$, and $\varepsilon_L > 0$, witnessed explicitly in `ContactPath.py` Suite 4c with $b_{\mathrm{final}} = b_{\mathrm{causal}} = \frac{1}{3} < \frac{3}{8} = b_{\mathrm{coarse}}$).
2. **Coarse recurrence (generalizing `rounds/080/Contact.md:17`):** Since $\Lambda_l \ge 1$ for all $l$,
   $$b_{\mathrm{final}} \le \left(b_0 + \sum_{r=0}^L \varepsilon_r\right) \prod_{l=1}^L (1 - \rho_l)^{-1}. \tag{MR-coarse}$$
3. **Analytic exponential bound:** If $\rho_l \le c < 1$ for all $1 \le l \le L$, then $(1 - \rho_l)^{-1} \le \exp\big(\frac{-\ln(1-c)}{c}\rho_l\big) \le \exp\big(\frac{\rho_l}{1-c}\big)$. In particular, for $c = 1/2$ (i.e., $m_{l,k} \ge 2 D_{l,k}$ in char $0$),
   $$\prod_{l=1}^L (1 - \rho_l)^{-1} \le \exp\!\left(2 \sum_{l=1}^L \rho_l\right). \tag{MR-exp}$$
   Conversely, $(1 - x)^{-1} \le \exp(2x)$ fails once $x > x_* \approx 0.7968$ (specifically at $x = 4/5$: $(1 - 4/5)^{-1} = 5 > e^{8/5}$, verified with exact rational bounds in `ContactPath.py` NC6a).
4. **Consequences for transcendence degree and formal polynomial boxes:** In characteristic $0$, if every active block obeys $m_{l,k} > D_{l,k}$ and the RHS of (MR-causal) with $b_0 = 0$ is strictly less than $1$, then every exterior-alphabet conclusion of `rounds/080/Contact.md:21-29` holds verbatim: any final central shift $I + y E_{1,s+1}$ has $y$ algebraic over $K$; multi-path shifts have transcendence degree $\le \frac{s(s+1)}{2}(M_{\mathrm{in}} + M_{\mathrm{out}})$; shifts $A, AX_1, \dots, AX_u$ require $\ge \frac{2u}{s(s+1)}$ symbols; and reaching a formal polynomial box with fresh central $X$-coefficient over $\{-R, \dots, R\}$ requires the RHS of (MR-causal) to be at least $\frac{2R}{2R+1}$.

*Proof.*
1. Uniform repetition multiplies both numerator and denominator of $b$ by the same factor $R \ge 1$, leaving $b$ unchanged; exact reordering permutes terms in the sum, leaving $b$ unchanged; permutation matching with mismatch $\varepsilon_k$ yields $\tilde b_k \le b_k + \varepsilon_k$ (`rounds/080/Contact.md:7`); Lemma 5.2 yields $b_k \le \Lambda_k \tilde b_{k-1}$. We induct on $k \in \{0, \dots, L\}$ to prove $\tilde b_k \le b_0 \prod_{l=1}^k \Lambda_l + \sum_{r=0}^k \varepsilon_r \prod_{l=r+1}^k \Lambda_l$.
   - *Base case $k = 0$:* $\tilde b_0 \le b_0 + \varepsilon_0 = b_0 \cdot 1 + \varepsilon_0 \cdot 1$.
   - *Inductive step $k - 1 \to k$:* Since $\Lambda_k \ge 1 > 0$, multiplying the inductive hypothesis by $\Lambda_k$ gives
     $$b_k \le \Lambda_k \tilde b_{k-1} \le b_0 \prod_{l=1}^k \Lambda_l + \sum_{r=0}^{k-1} \varepsilon_r \prod_{l=r+1}^k \Lambda_l.$$
     Adding $\varepsilon_k = \varepsilon_k \prod_{l=k+1}^k \Lambda_l$ gives the bound for $\tilde b_k \le b_k + \varepsilon_k$. Setting $k = L$ proves (MR-causal).
2. Since $\Lambda_l \ge 1$, $\prod_{l=r+1}^L \Lambda_l \le \prod_{l=1}^L \Lambda_l$ for all $0 \le r \le L$, giving (MR-coarse).
3. For $0 \le x \le c < 1$, $-\ln(1 - x) = \sum_{n=1}^\infty \frac{x^n}{n} = x\sum_{n=0}^\infty \frac{x^n}{n+1}$. Because $\sum_{n=0}^\infty \frac{x^n}{n+1}$ is increasing in $x \in [0, c]$, we have $-\ln(1-x) \le \frac{-\ln(1-c)}{c} x \le x \sum_{n=0}^\infty c^n = \frac{x}{1-c}$. At $c = 1/2$, $\frac{1}{1-c} = 2$, so $(1 - \rho_l)^{-1} \le \exp(2\rho_l)$; multiplying over $l$ yields (MR-exp).
4. Identical to `rounds/080/Contact.md:23-29` using (MR-causal) in place of (1): the derivation $\partial$ killing $K$ with $\partial(y) = 1$ (resp. $\partial(X) = 1$) gives $b_0 = 0$ and $b_{\mathrm{final}} = 1$ (resp. $b_{\mathrm{final}} \ge 2R/(2R+1)$). $\square$

---

## 6. Denominator, Valuation, and Small-Characteristic Risks (D1–D4)

### 6.1 Risk D1: Chen Iterated-Integral Factorial Denominators (`local conditional deduction`)

Suppose $V(Z) = \sum_{i=1}^s v_i(Z) E_{i,i+1} \in \mathfrak{n}_1 \otimes R[Z]$ has integral coefficients over a characteristic-$0$ ring $R$ (e.g. $\mathbb{Z}$, $\mathcal{O}_F$, or $\mathbb{Z}[X_1, \dots, X_u]$) and velocity degree $\deg_Z V \le r$. Solving $D_Z \gamma = \gamma V$ with $\gamma(0) = I$ (Proposition 3.1(1)) integrates polynomials of degree $\le k(r+1) - 1$ at weight $k = 1, \dots, w$:
- **General LCM bound:** The denominator of $\gamma_{a, a+w}(Z)$ divides $Q_w(r) := \prod_{k=1}^w \operatorname{lcm}(1, 2, \dots, k(r+1))$.
- **Exact monomial denominator:** For $v_i(Z) = Z^r$, induction gives
  $$\gamma_{a, a+w}(Z) = \frac{Z^{w(r+1)}}{(r+1)^w w!}, \qquad v_p\big((r+1)^w w!\big) = w\, v_p(r+1) + \sum_{j \ge 1} \left\lfloor \frac{w}{p^j} \right\rfloor.$$
- **Constant-velocity exponential ($r = 0$, $\gamma(Z) = \exp(ZV)$):** The $(a, a+w)$ entry is $\frac{Z^w}{w!}(V^w)_{a, a+w}$, with exact global denominator LCM equal to $s!$, forcing every prime $p \le s$ to be inverted (already $p = 2$ at $s = 2, r = 0$, as in Type IIa).
- **Important nuance:** Denominators are **not** logically forced by horizontality alone—Theorem 4.1(3) exhibits the zero-denominator integral family $\gamma_D(Z) \in \mathrm{UT}_3(\mathbb{Z}[X, Z])$ for every $D \ge 2$ (obtained by matching factors of $k$ in $v_i$). However, integrating a generic integral velocity of degree $r$ fails modulo every prime $p \le s(r+1)$.

### 6.2 Risk D2: Positive Characteristic Breakdowns and Exact Safe Regime (`local conditional deduction`)

Over a field $L$ of characteristic $p > 0$, four distinct obstructions arise (all verified in `ContactPath.py` Suite 5b for $p \in \{2, 3, 5, 7\}$):

1. **Integration obstruction ($p \le s(r+1)$):** Whenever $Z^{kp-1}$ appears in $\gamma_{a, a+w-1}v_{a+w-1}$, $D_Z\gamma = \gamma V$ has no polynomial solution in $L[Z]$.
2. **Frobenius horizontal curves ($D_Z \gamma = 0$ identically):** Over $L = \mathbb{F}_p(X, Y)$ ($\partial = \partial_X$),
   $$\gamma_{\mathrm{Frob}}(Z) := I + X(Z^{p^2} - Z^p)E_{13} \in \mathrm{UT}_3(L[Z])$$
   satisfies $D_Z \gamma_{\mathrm{Frob}} = 0$ identically (hence is horizontal with $V(Z) \equiv 0$, velocity degree $-\infty$!). Yet $\theta(\gamma_{\mathrm{Frob}}(z)) = (z^{p^2} - z^p)E_{13}$ vanishes at **every integer $j \in \mathbb{Z}$** (since $j^p = j$ in $\mathbb{F}_p$), giving $x = 0$ for arbitrarily large $m$, while at $z = j + Y$, $(j+Y)^{p^2} - (j+Y)^p = Y^{p^2} - Y^p \ne 0$, giving $y = m$ ($b_{\mathrm{in}} = 0 \to b_{\mathrm{out}} = 1$ for all $m \ge 1$).
3. **Degree-$p$ integer-node collapse (even in $\mathfrak{n}_1$):** $\gamma(Z) = I + (Z^p - Z)E_{12}$ with $g = I + X E_{23}$ is horizontal in $Z$ without Frobenius powers, yet vanishes at all $j \in \mathbb{Z}$ ($x = 0$) while $y = m$ at $j + Y$.
4. **Weight-cascade failure at $\deg_Z \Phi_w \ge p$:** In $\mathrm{UT}_4(\mathbb{F}_p(X)[Z])$, $\gamma(Z) = I + X Z^p E_{14}$ has $V = 0$, $\Phi_2 = 0$, $D_Z \Phi_3 = 0$, yet $\Phi_3 = Z^p E_{14} \not\equiv 0$ because $\ker(D_Z) = L[Z^p] \supsetneq L$.
5. **Exact safe regime:** When $D_2(\gamma) \le D < p$, $\deg_Z \Phi_w < p$ for all $2 \le w \le s$, and $m > D$, Lemma 5.1(2) restores the block bound with sharp zero count $N_{\mathrm{zero}}(m, D, p) = D\lfloor m/p \rfloor + \min(D, m \bmod p)$, attained sharply by $\gamma_D \bmod p$ with roots $0, \dots, D-1$ (occupying the $D$ largest residue classes mod $p$ in $\{0, \dots, m-1\}$).

### 6.3 Risk D3: Prime-Power Rings $\mathbb{Z}/p^{a+1}\mathbb{Z}$ and Vandermonde Valuation Loss (`local conditional deduction`)

To extend `rounds/080/Split.md:50` and `formal/MaskBox.lean:56-63` (`MaskBox.contactUnit`) from affine ($D = 1$) to degree-$D$ polynomials $P(Z) = \sum_{r=0}^D c_r Z^r \in R[Z]$ over $R = \mathbb{Z}/p^{a+1}\mathbb{Z}$:

- **Proposition 6.1 (Unit-Vandermonde Theorem over $\mathbb{Z}/p^{a+1}\mathbb{Z}$):** If $P(z_0) = \dots = P(z_D) = 0$ in $R$, then $V(z_0, \dots, z_D)\,\mathbf{c} = 0$, so by Cramer's rule $\det V(z_0, \dots, z_D)\cdot c_r = 0$ in $R$ for all $0 \le r \le D$, where $\det V(z_0, \dots, z_D) = \prod_{0 \le i < j \le D}(z_j - z_i)$.
  - **Safe regime ($p > D$):** If $z_0, \dots, z_D$ are pairwise incongruent modulo $p$, every factor $z_j - z_i$ is a unit in $\mathbb{Z}/p^{a+1}\mathbb{Z}$, so $\det V$ is a unit and $c_0 \equiv \dots \equiv c_D \equiv 0 \pmod{p^{a+1}}$ with **zero valuation loss**. Hence over $\mathbb{Z}/p^{a+1}\mathbb{Z}$, if $m > D$ and $p > D$, a nonzero polynomial of degree $\le D$ vanishes on at most $D$ residue classes mod $p$, recovering the exact bound $N_{\mathrm{zero}}(m, D, p)$ of Lemma 5.1(2)!
  - **Valuation-loss regime ($p \le D$):** On consecutive integers $0, 1, \dots, D$,
    $$\det V(0, 1, \dots, D) = \prod_{k=1}^D k!, \qquad v_p\big(\det V(0, \dots, D)\big) = \sum_{k=1}^D v_p(k!) > 0 \quad (p \le D).$$
    Explicit nonzero polynomials vanishing at **every** integer $j \in \mathbb{Z}$ modulo $p^{a+1}$ (verified in `ContactPath.py` Suite 5c and NC5):
    - $(p=2, D=2, \bmod 4)$: $2Z(Z-1) \equiv 0 \pmod 4$ for all $j \in \mathbb{Z}$.
    - $(p=3, D=3, \bmod 9)$: $3Z(Z-1)(Z-2) \equiv 0 \pmod 9$ for all $j \in \mathbb{Z}$.
    - $(p=2, D=4, \bmod 16)$: $2Z(Z-1)(Z-2)(Z-3) \equiv 0 \pmod{16}$ for all $j \in \mathbb{Z}$.
- **Non-integral shift escape (`rounds/080/Split.md:43` extended to degree $d$):** With $v = p$ and $t = 1/p$ on $\gamma(Z) = I + Z^2 E_{23}$, $g = I + E_{12}$, every input parameter $z_{\mathrm{in}} = jp$ gives $z_{\mathrm{in}}^2 \equiv 0 \pmod p$ while every output parameter $z_{\mathrm{out}} = (j + 1/p)p = jp + 1$ gives $z_{\mathrm{out}}^2 \equiv 1 \pmod p$, collapsing all inputs modulo $p$ and escaping all outputs modulo $p$.

### 6.4 Risk D4: IR54 §3 Hermite Pullback Degree and Denominator Amplification (`local conditional deduction` / `Brox reconstruction`)

In `brox/6f2e1535/research/independent/56-polynomial-masks.md:96,102,106,109,233` (IR54 §3, `Brox reconstruction`):
- A superdiagonal-$w$ coordinate on $\mathrm{UT}_{s+1}$ has Carnot weight $w$ (slot $0$; $w p^a$ in slot $a$), and packets live in the dual of polynomials of Carnot degree $\le L_0 q P$ with $L_0 = 4s^2$, $\nu = \lfloor \sigma q \rfloor$, and $b = \lceil L_0 q / (\sigma \nu) \rceil \ge L_0/\sigma^2$.
- Along a polynomial horizontal curve $\gamma(x)$ of velocity degree $r$, Proposition 3.1(2) gives $\deg_x \gamma_{a, a+w}(x) \le w(r+1)$. Consequently, pulling back any monomial of Carnot weight $M = \sum w_k$ yields a univariate polynomial in $x$ of degree $\le M(r+1)$ (attained sharply, verified in `ContactPath.py` Suite 5d).
- Interpolating a pullback of degree $(r+1)L_0 q$ with Taylor multiplicity $\nu$ therefore requires Hermite node count
  $$m_l = b_l \ge \frac{(r+1) L_0 q}{\sigma_l \nu} \ge \frac{(r+1) L_0}{\sigma_l^2},$$
  which:
  1. **Amplifies Hermite denominators** from $(b!)^{2\nu}$ (`brox/6f2e1535/research/independent/56-polynomial-masks.md:102,233`) to $(((r+1)b)!)^{2\nu}$, increasing the simulation-prime integrality cutoff $\ell > b$ by factor $r + 1$; and
  2. **Preserves the characteristic-$0$ differential obstruction independently of $r$:** Because $D_l \le 2(r+1)$ (Theorem 3.2), the ratio satisfies
     $$\frac{D_l}{m_l} \le \frac{2(r+1)}{(r+1)L_0/\sigma_l^2} = \frac{2\sigma_l^2}{L_0} \le \frac{1}{128} < \frac{1}{2},$$
     so Theorem 5.3(3) yields $\prod_l (1 - D_l/m_l)^{-1} \le \exp\big(\frac{4}{L_0}\sum_l \sigma_l^2\big)$—with **zero growth in $r$**! Thus polynomial horizontal curves compatible with IR54 §3's Hermite leakage parameters cannot defeat `rounds/080/Contact.md` in characteristic $0$.

---

## 7. Summary of Exact Computations and Negative Controls (`experiment`)

All symbolic and combinatorial computations in `studies/ContactPath/ContactPath.py` use strictly Python stdlib exact arithmetic (`int`, `fractions.Fraction`, `math.lcm`, `math.factorial`, `math.comb`, `itertools.product`; zero floats, zero external packages). No general theorem above is inferred from finite samples; computations independently check exact algebraic identities, explicit counterexamples, exhaustive finite-field/prime-power tables, and mutated negative controls.

| Suite | Scope Verified in `ContactPath.py` | Count | Result |
|---|---|---|---|
| Suite 1 | `Contact.md` identities: $E\theta(g)E=0$, affine $\theta(g(I+zE))$, centrality of $I+yE_{1,s+1}$, formal-box fiber bounds (char $0$ & mod $p$), IR54 §3 Hermite $m_l \ge L_0/\sigma_l^2$ & rational $(1-1/m)^{-1} < e^{2/m}$ | `184` | `passed` |
| Suite 2 | Zero-curvature ODE (ZC), chain-rule Term-3 vanishing with nonconstant $z$, degree-$1$ non-adjacent classification ($s=3,4,5$ with $\deg\Phi_3 = 2$), naive degree $s(r+1)$ vs cascade collapse $D_2 < \deg\Phi_s$, forward & reverse checks | `64` | `passed` |
| Suite 3 | Type I, Type IIa, Type IIb & universal $\gamma_D \in \mathrm{UT}_3(\mathbb{Z}[X,Z])$ ($D=2..5$, $m=D..D+5$); end-to-end transcendental central-shift paths CE-E2E-1 ($8$ layers, pure $\mathbb{Z}[X,Z]$, $d=2,m=2$), CE-E2E-2 ($8$ layers, $\mathbb{Q}[X,Z]$, $d=2,m=2$), CE-E2E-3 ($4$ layers, pure $\mathbb{Z}[X,Z]$, $d=3,m=2$) | `49` | `passed` |
| Suite 4 | Exhaustive char-$p$ sharp $N_{\mathrm{zero}}(m,D,p)$ over all $\mathbb{F}_p^{D+1}$ and shifts $t \in \mathbb{F}_p$; strict sharpness vs $D\lceil m/p \rceil$; concrete multi-layer matrix mass-recurrence simulation & exact causal equality $b_{\mathrm{final}} = b_{\mathrm{causal}} < b_{\mathrm{coarse}}$; rational $(1-D/m)^{-1} < e^{2D/m}$ & $r$-independent pullback ratio | `198` | `passed` |
| Suite 5 | Risk D1 (exact $(r+1)^w w!$, $s!$, general $Q_w(r)$ LCM); Risk D2 (Frobenius $Z^{p^2}-Z^p$, $Z^p-Z$, weight-$3$ $Z^p$ cascade breakdown, char-$p$ safe sharpness); Risk D3 (superfactorial $\det V$, exhaustive Unit-Vandermonde mod $p^k$, valuation-loss examples mod $4, 9, 16$, non-integral $v=p, t=1/p$ escape); Risk D4 (Carnot pullback degree) | `267` | `passed` |
| Suite 6 | Deliberate mutated failing negative controls: NC1/NC1b (dropped horizontality / Term-3 escape), NC2a/NC2b (unadapted $D=1$ affine bound on $d=2$ at $m=3$ and $m=2$), NC3 (left-multiplication $\gamma(z)g$), NC4a/NC4b (Frobenius curve over $\mathbb{F}_3$ degree guard & numerical violation), NC5 (non-unit Vandermonde mod $4$), NC6a ($(1-x)^{-1} \le e^{2x}$ at $x=4/5$), NC6b (unamplified mismatch recurrence) | `10` | `passed` (all `10` rejected) |
