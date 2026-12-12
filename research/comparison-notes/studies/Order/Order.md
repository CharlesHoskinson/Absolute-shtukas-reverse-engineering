# Scaled and General Orders in the Field-Lattice Reduction and Next $p$-adic Digit Revival

**Status:** Local conditional deduction paired with exact standard-library verification (`studies/Order/Order.py`). No independent P0 review or unconditional P0 exit is claimed. Every claim traces explicitly to cited `the source notes` lines and classical algebraic number theory (explicitly marked where used).

---

## Main claim

Replacing the full integral-basis lattice $\mathcal O_F$ in `rounds/080/Lattice.md:7-48` by a uniform scaled order $\mathcal O_f = \mathbb Z + f\mathcal O_F$ ($f \in \mathbb Z_{>0}$) or a general suborder $\mathcal O \subset \mathcal O_F$ of conductor ideal $\mathfrak f(\mathcal O) = (\mathcal O : \mathcal O_F)$, rational conductor $f_0 = \min(\mathfrak f \cap \mathbb Z_{>0})$, and index $I = [\mathcal O_F : \mathcal O]$ yields the following sharp resolution of the order-substitution and next-$p$-adic-digit question posed in `rounds/080/Split.md:46-60`:

1. **Algebraic structure and `Lattice.md` cost transfer (§§2–4):**
   - For $d = [F:\mathbb Q] \ge 2$, $\mathcal O_f = \mathbb Z + f\mathcal O_F$ is always a unital order (unlike the non-unital ideal $f\mathcal O_F$, which breaks the $1$-padding in `rounds/080/Lattice.md:22`), with exact index $[\mathcal O_F:\mathcal O_f] = f^{d-1}$ and exact conductor ideal $\mathfrak f(\mathcal O_f) = f\mathcal O_F$ ($N(\mathfrak f) = f^d$). For a general order $\mathcal O$ with Smith invariants $1 = e_1 \mid e_2 \mid \dots \mid e_d$, the rational conductor is strictly $f_0(\mathcal O) = e_d = \operatorname{exp}(\mathcal O_F/\mathcal O)$, while the conductor ideal $\mathfrak f(\mathcal O)$ can be strictly larger than $f_0\mathcal O_F$ for $d \ge 3$ (e.g., $\mathcal O_{\rm part} = \mathbb Z + \mathfrak p_1\mathfrak p_2$ in a cubic field has $N(\mathfrak f) = p^2 < p^3 = N(p\mathcal O_F)$). Arbitrary non-uniform basis scalings $\mathbb Z \oplus \bigoplus_{i=2}^d f_i\mathbb Z\omega_i$ fail multiplicative closure unless $f_k \mid f_i f_j c_{ij}^{(k)}$ for all $2 \le i,j,k \le d$.
   - Scaling the `rounds/078/Basis.md:3-5` basis to $B_f = B\operatorname{diag}(1, f, \dots, f)$ satisfies $\kappa_2(B_f) \le f \kappa_2(B)$ (sharper than applying `rounds/078/Basis.md:5` directly to $\delta(\mathcal O_f)$), while **every** $\mathbb Z$-basis $B_{\mathcal O}$ of **any** order $\mathcal O$ of index $I$ obeys the universal sharp lower bound $\kappa_2(B_{\mathcal O}) \ge I^{1/(d-1)} d^{-d/(2(d-1))} e^{\frac{d}{2(d-1)}\delta_F}$ (Theorem 3.1). Binary multiplication in $\mathcal O_f$-coordinates satisfies $|xy|_{c,\mathcal O_f} \le f^2 e^{3cC}|x|_{c,\mathcal O_f}|y|_{c,\mathcal O_f}$, and the $f^2$ loss ($f^w$ for $w$-fold products) in the $u_1=1$ coordinate is **sharp** (Theorem 3.2). All `rounds/080/Lattice.md:14-48` expansion and budget estimates transfer with $C$ replaced by $C_f = C + \log f$ and central Witt multiplier $\tau = f$ (omitting certificate primes $p \mid f$ as in `brox/6f2e1535/research/independent/56-polynomial-masks.md:98`).
   - At any simulation prime $\ell$, the natural map $\pi_k : \mathcal O \to \mathcal O_F/\ell^k\mathcal O_F$ ($k \in \{s, b_{\rm sim}\}$) is surjective and exact coordinate division ($\mathcal O \cap \ell^k\mathcal O_F = \ell^k\mathcal O$) holds **if and only if** $\ell \nmid f_0(\mathcal O)$ (equivalently $\ell \nmid I$). When $\ell \mid f_0$, both fail with exact cokernel and kernel-index $\prod_{i=2}^d \ell^{\min(v_\ell(e_i),k)}$, and exact division by $\ell^{w-1}$ can exit $\mathcal O_f$ completely whenever $v_\ell(f) \ge 2$ (Theorem 4.1).

2. **Next $p$-adic digit revival — sharp dichotomy (§§5–6):**
   - **Uniform scaled order $\mathcal O_f = \mathbb Z + f\mathcal O_F$ ($v_p(f) = a \ge 0$):** Modulo $p^a$, the first-digit obstruction of `rounds/080/Split.md:7-34` collapses identically ($0\%$ bad). Lifting one $p$-adic digit to $\mathbb Z/p^{a+1}\mathbb Z$ **revives `(S)` completely** via `MaskBox.contactUnit` (`formal/MaskBox.lean:56-62`). Crucially, if the initial alphabet lies in $\mathcal O_{f_{\rm in}}$ with $v_p(f_{\rm in}) = a_{\rm in}$, the exact pigeonhole threshold is $d > p^{\max(0,\, a - a_{\rm in} + 1)eM}$ (Theorem 5.1):
     - **Pure $\mathcal O_f$ ($a_{\rm in} = a$):** threshold stays **$d > p^{eM}$, completely independent of $f$**, and for $a \ge 1$ the per-layer amplification factor **strictly tightens** from $\frac{m}{m-\lceil m/p\rceil}$ to $\frac{m-\lfloor m/p\rfloor}{m-\lceil m/p\rceil}$ ($= 1$ whenever $p \mid m$; Theorem 5.3). Working inside $\mathcal O_f$ throughout buys zero relief and actually strengthens the obstruction.
     - **Ascending paths ($a_{\rm in} > a$):** threshold collapses to $d \ge 2$ for every $M$.
     - **Hybrid descent ($a_{\rm in} = 0$, initial masks in $\mathcal O_{F,(p)}$, terminal box in $\mathcal O_f$):** recovers `rounds/080/Split.md:50`'s threshold $d > p^{(a+1)eM}$, forcing $(1 + v_p(f))eM\log p \ge \log d$.
   - **General order $\mathcal O \subset \mathcal O_F$:** Pairwise separation valuations $a_{\mathcal O}(r,t) = \min_{x \in \mathcal O} v_p(\sigma_t(x) - \sigma_r(x)) \le v_p(f_0)$ form an ultrametric on $\{1,\dots,d\}$ with equivalence-class counts $N_k(\mathcal O, p)$ (Theorem 6.1). Next-digit lifting revives `(S)` whenever $N_{k+1}(\mathcal O,p) > p^{(k+1)eM}$ (general initial alphabet) or any tree node splits into $> p^{eM}$ children (pure $\mathcal O$ alphabet; Theorem 6.2). While the non-uniform **ultrametric tree order** $\mathcal O_{\rm tree}$ ($d = q^h$, $q = p^{eM}$) genuinely evades the pure-$\mathcal O$ next-digit pigeonhole test (Theorem 6.4), **evading next-digit revival for any order $\mathcal O$ unconditionally forces BOTH**
     $$v_p(f_0(\mathcal O)) \ge \frac{\log d}{eM\log p} - 1, \qquad \frac{1}{d}v_p([\mathcal O_F:\mathcal O]) \ge \frac{1}{d}\sum_{m=1}^{\infty}\max(0, d - p^{meM}) \ge \max\!\left(0,\, \frac{\log d}{eM\log p} - \frac{p^{eM}}{p^{eM}-1}\right)$$
     (Theorem 6.3), attained with exact equality by $\mathcal O_{\rm tree}$. Thus non-uniform orders cannot cheat the index or rational-conductor lower bound.

3. **Global multi-prime cost: controlled single-prime descent vs global $S$-split blowup (§7):**
   - For the single-prime multiquadratic family of `rounds/080/Split.md:37`, $\log f_0 = \Theta(\log d) = o(C)$ (confirming `rounds/080/Split.md:59`), so a single split prime permits controlled hybrid descent within cost $C$.
   - Across all number fields simultaneously, however, combining elementary CRT with the classical Golod–Shafarevich / Shafarevich theorem yields an explicit family of $S$-split unramified $2$-tower fields $F_N$ ($|S|=N$, $\delta_{F_N} = O(N\log N)$, $\log d_N \asymp \sqrt{N\log N}$, $C(F_N) = O(N\log N)$) on which evading next-digit revival across $S$ for **any** suborder $\mathcal O \subset \mathcal O_{F_N}$ forces
     $$\log f_0(\mathcal O) \ge \frac{1}{d_N}\log[\mathcal O_{F_N}:\mathcal O] = \Omega\!\left(\frac{C(F_N)^{3/2}}{eM\log C(F_N)}\right) \gg C(F_N)$$
     (Theorem 7.1). Hence scaled or general orders cannot evade the `Split.md` obstruction globally within the `Lattice.md` field-cost budget $C = 1 + \delta_F + \log^2(2d)$.

---

## 1. Setup, the source notes Citations, and Problem Interface

Let $F/\mathbb Q$ be a number field of degree $d = [F:\mathbb Q] \ge 2$, ring of integers $\mathcal O_F$, logarithmic root discriminant $\delta_F = d^{-1}\log|\operatorname{disc}(\mathcal O_F)|$, and field cost
$$C = 1 + \delta_F + \log^2(2d)$$
as in `rounds/080/Lattice.md:7` (compare $\Lambda_F \ge 1 + \delta_F + \log(2d)$ in `brox/8eafcc4e/research/independent/55-uniform-obstruction.md:14-15` and $\mathcal L_F = 1 + \delta_F + \log(2d)$ in `brox/6f2e1535/research/independent/56-polynomial-masks.md:12`).

Under the Euclidean Minkowski embedding of `brox/438fe509/research/independent/54-field-interpolation.md:45-53` (IR52 §2) and `rounds/078/Basis.md:3-34`, there exists a $\mathbb Z$-basis $\omega_1 = 1, \omega_2, \dots, \omega_d$ of $\mathcal O_F$ (`rounds/080/Lattice.md:7`) whose embedding matrix $B \in \mathbb C^{d \times d}$ satisfies
$$\log(\|B\|_2 \|B^{-1}\|_2) \le 2\delta_F + O(\log^2(2d)) \qquad (\text{\texttt{rounds/078/Basis.md:5}}),$$
and, for $|x|_{c,\mathcal O_F} = \max_{1 \le i \le d}|a_i|$ ($x = \sum_{i=1}^d a_i\omega_i$) and house $|x|_\square = \max_\sigma |\sigma(x)|$,
$$|x|_\square \le e^{cC}|x|_{c,\mathcal O_F}, \qquad |x|_{c,\mathcal O_F} \le e^{cC}|x|_\square, \qquad |xy|_{c,\mathcal O_F} \le e^{3cC}|x|_{c,\mathcal O_F}|y|_{c,\mathcal O_F} \qquad (\text{\texttt{rounds/080/Lattice.md:9-10}})$$
for an absolute constant $c \ge 1$.

In `rounds/080/Lattice.md:14-48`, the large-scale mask construction of IR54 (`brox/6f2e1535/research/independent/56-polynomial-masks.md:120-267`) is moved from the polynomial ring $\mathbb Z[X_1,\dots,X_u]$ into uniform boxes $\mu_L$ of upper unitriangular $(s+1)\times(s+1)$ matrices ($s \ge 2$, $e = s(s+1)/2$) with step-$w$ entries in $\mathcal O_F$ satisfying $|x|_{c,\mathcal O_F} \le e^{wL}$. This eliminates the free-polynomial word-length obstruction of `rounds/080/Hint.md:7-11` and `formal/MaskBox.lean:12-16` and the formal differential obstruction of `rounds/080/Contact.md:7-33`, reducing the all-degree comparison to two small-alphabet comparisons at the single scale $L_A = A_{s,B}C$ (`rounds/080/Lattice.md:41, 50`).

However, `rounds/080/Split.md:7-34` proves that at any rational prime $p$ splitting completely in $F$, any path of $p$-integral Hermite line moves $g(I+(u+jv)E) \to g(I+(u+(j+t)v)E)$ ($0 \le j < m$, $m \ge 2$, $g,u,v,t \in \mathcal O_{F,(p)}$) and permutation layers with mismatch fractions $\varepsilon_l$ starting from $\le M$ masks and ending at $\mu_L$ (central box radius $R = \lfloor e^{sL}\rfloor$) must obey
$$1 - \frac{\lceil (2R+1)/p\rceil}{2R+1} \le \left(\sum_l \varepsilon_l\right)\prod_l (1-\rho_l)^{-1}, \qquad \rho_l = \max_{\text{blocks}}\frac{\lceil m/p\rceil}{m} \qquad (\text{S}, \text{\texttt{rounds/080/Split.md:15-17}})$$
whenever $d > p^{eM}$ (`rounds/080/Split.md:9`). As noted in `rounds/080/Split.md:46-60`, the natural escape attempt is to replace $\mathcal O_F$ by a scaled order $\mathcal O_f = \mathbb Z + f\mathcal O_F$ or a general suborder $\mathcal O \subset \mathcal O_F$, which forces an exact analysis of conductor, index, multiplication, coordinate division, congruences $\bmod \ell^s$ and $\bmod \ell^{b_{\rm sim}}$, and next-$p$-adic-digit lifting.

---

## 2. Conductor, Index, Discriminant, and Multiplicative Closure

Let $\mathcal O \subset \mathcal O_F$ be a full-rank additive subgroup containing $1$ (an *order* if it is also closed under multiplication). Its **index** is $I(\mathcal O) := [\mathcal O_F : \mathcal O] < \infty$, its **conductor ideal** is
$$\mathfrak f(\mathcal O) := (\mathcal O : \mathcal O_F) = \{x \in F : x\mathcal O_F \subseteq \mathcal O\} = \{x \in \mathcal O_F : x\mathcal O_F \subseteq \mathcal O\},$$
and its **rational conductor** is $f_0(\mathcal O) := \min(\mathfrak f(\mathcal O) \cap \mathbb Z_{>0})$.

### Theorem 2.1 (Structure of the uniform scaled order $\mathcal O_f = \mathbb Z + f\mathcal O_F$)
Let $d = [F:\mathbb Q] \ge 2$, $f \in \mathbb Z_{>0}$, and $\omega_1 = 1, \omega_2, \dots, \omega_d$ any $\mathbb Z$-basis of $\mathcal O_F$. Define $\mathcal O_f := \mathbb Z + f\mathcal O_F$. Then:
1. **Unital order (multiplicative closure):** $1 \in \mathcal O_f$, and for $x = a + f\alpha$, $y = b + f\beta$ ($a,b \in \mathbb Z$, $\alpha,\beta \in \mathcal O_F$),
   $$xy = ab + f(a\beta + b\alpha + f\alpha\beta) \in \mathbb Z + f\mathcal O_F = \mathcal O_f.$$
   By contrast, for $f > 1$ the scaled ideal $f\mathcal O_F$ (`rounds/080/Split.md:50`) does not contain $1$, so padding step-$w$ words by $1$ (`rounds/080/Lattice.md:22`) exits $f\mathcal O_F$.
2. **Basis, index, and discriminant:** The elements $u_1 = 1, u_2 = f\omega_2, \dots, u_d = f\omega_d$ form a $\mathbb Z$-basis of $\mathcal O_f$. Hence
   $$\mathcal O_F / \mathcal O_f \cong (\mathbb Z/f\mathbb Z)^{d-1}, \qquad [\mathcal O_F : \mathcal O_f] = f^{d-1}, \qquad \operatorname{disc}(\mathcal O_f) = f^{2(d-1)}\operatorname{disc}(\mathcal O_F),$$
   $$\delta(\mathcal O_f) := \frac{1}{d}\log|\operatorname{disc}(\mathcal O_f)| = \delta_F + 2\!\left(1 - \frac{1}{d}\right)\log f.$$
3. **Exact conductor ideal:** $\mathfrak f(\mathcal O_f) = f\mathcal O_F$, with $f_0(\mathcal O_f) = f$ and $N(\mathfrak f(\mathcal O_f)) = [\mathcal O_F : f\mathcal O_F] = f^d$. (For $d = 1$, $\mathcal O_f = \mathbb Z = \mathcal O_{\mathbb Q}$, so $I = 1$ and $\mathfrak f = \mathbb Z$.)

*Proof.*
(1) Immediate from the displayed identity.
(2) Writing $\mathcal O_F = \mathbb Z\cdot 1 \oplus \bigoplus_{i=2}^d \mathbb Z\omega_i$, we have $f\mathcal O_F = f\mathbb Z \oplus \bigoplus_{i=2}^d f\mathbb Z\omega_i$, and adding $\mathbb Z\cdot 1$ replaces $f\mathbb Z$ by $\mathbb Z$. The change-of-basis matrix from $(\omega_i)$ to $(u_i)$ is $D_f = \operatorname{diag}(1, f, \dots, f)$, whose determinant is $f^{d-1}$; discriminant scaling follows from $\det(\operatorname{Tr}(u_i u_j)) = (\det D_f)^2 \det(\operatorname{Tr}(\omega_i\omega_j))$.
(3) Clearly $f\mathcal O_F \cdot \mathcal O_F = f\mathcal O_F \subseteq \mathcal O_f$, so $f\mathcal O_F \subseteq \mathfrak f(\mathcal O_f)$. Conversely, let $x \in \mathfrak f(\mathcal O_f) \subseteq \mathcal O_f$. Since $x \in \mathcal O_f$, we may write $x = c + f\alpha$ with $c \in \mathbb Z$ and $\alpha \in \mathcal O_F$. Because $d \ge 2$, the basis element $\omega_2$ exists, and $x\omega_2 = c\omega_2 + f\alpha\omega_2 \in \mathcal O_f$. Projecting onto the $\omega_2$-coordinate in $\mathcal O_F = \mathbb Z \oplus \bigoplus_{i=2}^d \mathbb Z\omega_i$, the condition $x\omega_2 \in \mathcal O_f$ forces $f \mid c$, whence $x = c + f\alpha \in f\mathcal O_F$. $\square$

### Theorem 2.2 (General orders: Smith invariants, rational vs ideal conductor, and closure criterion)
Let $\mathcal O \subset \mathcal O_F$ be any full-rank sublattice containing $1$.
1. **Adapted Smith basis:** Since $\mathcal O_F / \mathbb Z$ is free abelian of rank $d-1$, there exists a $\mathbb Z$-basis $1 = \tilde\omega_1, \tilde\omega_2, \dots, \tilde\omega_d$ of $\mathcal O_F$ and unique positive integers $1 = e_1 \mid e_2 \mid \dots \mid e_d$ such that $\mathcal O = \mathbb Z\cdot 1 \oplus \bigoplus_{i=2}^d e_i\mathbb Z\tilde\omega_i$. Thus $\mathcal O_F/\mathcal O \cong \bigoplus_{i=2}^d \mathbb Z/e_i\mathbb Z$ and $I(\mathcal O) = \prod_{i=2}^d e_i$.
2. **Multiplicative closure criterion:** Let $\omega_i\omega_j = c_{ij}^{(1)}\cdot 1 + \sum_{k=2}^d c_{ij}^{(k)}\omega_k$ ($c_{ij}^{(k)} \in \mathbb Z$) be the multiplication tensor of any $\mathbb Z$-basis $(1, \omega_2, \dots, \omega_d)$ of $\mathcal O_F$. A diagonally scaled sublattice $\Lambda = \mathbb Z\cdot 1 \oplus \bigoplus_{i=2}^d f_i\mathbb Z\omega_i$ ($f_i \in \mathbb Z_{>0}$) is an order **if and only if**
   $$f_k \mid f_i f_j c_{ij}^{(k)} \qquad \text{for all } 2 \le i,j,k \le d.$$
3. **Rational conductor equals abelian exponent:** If $\mathcal O$ is an order, then
   $$f_0(\mathcal O) = \min(\mathfrak f(\mathcal O) \cap \mathbb Z_{>0}) = \operatorname{exp}(\mathcal O_F/\mathcal O) = e_d, \qquad \mathbb Z + f_0\mathcal O_F \subseteq \mathcal O \subseteq \mathcal O_F, \qquad f_0 \le I(\mathcal O) \le f_0^{d-1},$$
   and $f_0\mathcal O_F \subseteq \mathfrak f(\mathcal O) \subseteq \mathcal O$.
4. **Strict inclusion $f_0\mathcal O_F \subsetneq \mathfrak f(\mathcal O)$ for $d \ge 3$:** For $d = 2$, every order is $\mathcal O = \mathbb Z + f\mathcal O_F$ with $\mathfrak f(\mathcal O) = f\mathcal O_F$. For $d \ge 3$, $\mathfrak f(\mathcal O)$ can be strictly larger than $f_0\mathcal O_F$: if $p\mathcal O_F = \mathfrak p_1\mathfrak p_2\cdots\mathfrak p_d$ splits completely and $\mathfrak a = \mathfrak p_1\mathfrak p_2$, then $\mathcal O_{\rm part} = \mathbb Z + \mathfrak a$ is an order with $I(\mathcal O_{\rm part}) = p$, $f_0 = p$, and $\mathfrak f(\mathcal O_{\rm part}) = \mathfrak p_1\mathfrak p_2 \supsetneq p\mathcal O_F$ ($N(\mathfrak f) = p^2 < p^d$).

*Proof.*
(1) Apply the elementary divisor theorem to the subgroup $\mathcal O/\mathbb Z \subseteq \mathcal O_F/\mathbb Z \cong \mathbb Z^{d-1}$ and lift the resulting basis of $\mathcal O_F/\mathbb Z$ to $\tilde\omega_2,\dots,\tilde\omega_d \in \mathcal O_F$.
(2) Expand $(f_i\omega_i)(f_j\omega_j) = (f_i f_j c_{ij}^{(1)})\cdot 1 + \sum_{k=2}^d (f_i f_j c_{ij}^{(k)}/f_k)(f_k\omega_k)$; integrality of all coordinates in $\Lambda$ is equivalent to $f_k \mid f_i f_j c_{ij}^{(k)}$.
(3) For any $m \in \mathbb Z_{>0}$, $m \in \mathfrak f(\mathcal O) \iff m\mathcal O_F \subseteq \mathcal O \iff m(\mathcal O_F/\mathcal O) = 0 \iff \operatorname{exp}(\mathcal O_F/\mathcal O) \mid m$. Hence $f_0(\mathcal O) = \operatorname{exp}(\mathcal O_F/\mathcal O) = e_d$. The inclusions $\mathbb Z + f_0\mathcal O_F \subseteq \mathcal O \subseteq \mathcal O_F$ and $f_0\mathcal O_F \subseteq \mathfrak f(\mathcal O)$ follow immediately, and $e_d \le \prod_{i=2}^d e_i \le e_d^{d-1}$.
(4) For $d = 2$, $\mathcal O_F/\mathbb Z \cong \mathbb Z$, so every finite-index subgroup is $f\mathbb Z$ and $\mathcal O = \mathbb Z + f\mathcal O_F$. For $d \ge 3$ and $\mathfrak a = \mathfrak p_1\mathfrak p_2$, CRT gives $\mathcal O_F/\mathfrak a \cong \mathbb F_p \times \mathbb F_p$, in which the image of $\mathbb Z$ is the diagonal $\{(c,c)\}$ of index $p$. Thus $\mathcal O_{\rm part} = \mathbb Z + \mathfrak a$ is an order of index $p$, with $p \in \mathfrak a \implies f_0 = p$, and $\mathfrak a \subseteq \mathfrak f(\mathcal O_{\rm part})$. For any $x \in \mathfrak f(\mathcal O_{\rm part})$, multiplying by CRT lifts of $(1,0,\dots,0)$ and $(0,1,0,\dots,0)$ forces $\sigma_1(x) = \sigma_2(x) = 0$ in $\mathbb F_p$, so $x \in \mathfrak p_1\mathfrak p_2 = \mathfrak a$. Hence $\mathfrak f(\mathcal O_{\rm part}) = \mathfrak p_1\mathfrak p_2 \supsetneq p\mathcal O_F$. $\square$

*Concrete realizations verified in `studies/Order/Order.py` (Suite 2 and NC1):* In the cubic field $F = \mathbb Q(\alpha)$ with $\alpha^3 - 4\alpha + 5 = 0$ ($\operatorname{disc} = -419$ prime, so $\mathcal O_F = \mathbb Z[\alpha]$, and $p = 5$ splits into roots $0, 2, 3 \pmod 5$):
- The non-uniform lattice $\Lambda_{\rm bad} = \mathbb Z + \mathbb Z\alpha + 5\mathbb Z\alpha^2$ fails multiplicative closure because $c_{22}^{(3)} = 1$ and $5 \nmid 1\cdot 1\cdot 1$ ($\alpha\cdot\alpha = \alpha^2$ has $\Lambda_{\rm bad}$-coordinate $(0,0,1/5)$; NC1).
- The partial-split order $\mathcal O_{\rm part} = \mathbb Z + \mathfrak p_1\mathfrak p_2 = \mathbb Z \oplus \mathbb Z(\alpha^2 - 2\alpha) \oplus \mathbb Z(5\alpha)$ is closed, with $I = 5$, Smith invariants $(1, 1, 5)$, $f_0 = 5$, and $N(\mathfrak f) = 25 < 125 = N(5\mathcal O_F)$.
- The monogenic suborder $\mathcal O_{\rm mono} = \mathbb Z[5\alpha] = \mathbb Z \oplus 5\mathbb Z\alpha \oplus 25\mathbb Z\alpha^2$ is closed, with $I = 125$, Smith invariants $(1, 5, 25)$, $f_0 = 25$, and $\mathfrak f = 25\mathcal O_F$ ($N(\mathfrak f) = 15625$).

---

## 3. Basis Norms, Condition Numbers, Product Constants, and `Lattice.md` Cost Transfer

### Theorem 3.1 (Condition number: sharp upper bound for $B_f$ and universal lower bound for any order $\mathcal O$)
Let $B$ be the Euclidean Minkowski embedding matrix of the `rounds/078/Basis.md:3-5` integral basis $\omega_1 = 1, \omega_2, \dots, \omega_d$ of $\mathcal O_F$ (covolume $|\det B| = e^{d\delta_F/2}$ per `brox/438fe509/research/independent/54-field-interpolation.md:45`).
1. **Scaled basis upper bound for $\mathcal O_f$:** With $u_1 = 1, u_i = f\omega_i$ ($i \ge 2$) and $B_f = B D_f$ ($D_f = \operatorname{diag}(1, f, \dots, f)$):
   $$\|B_f\|_2 \le f\|B\|_2, \qquad \|B_f^{-1}\|_2 \le \|B^{-1}\|_2, \qquad \log\big(\|B_f\|_2\|B_f^{-1}\|_2\big) \le \log f + 2\delta_F + O(\log^2(2d)).$$
   (Note: applying `rounds/078/Basis.md:5` directly to $\mathcal O_f$ via $\delta(\mathcal O_f) = \delta_F + 2(1-1/d)\log f$ would pay $4(1-1/d)\log f$ instead of $\log f$.)
2. **Universal lower bound for every basis of every order $\mathcal O \subset \mathcal O_F$:** For **any** order $\mathcal O \subset \mathcal O_F$ of index $I = [\mathcal O_F:\mathcal O]$ and **any** $\mathbb Z$-basis of $\mathcal O$ with embedding matrix $B_{\mathcal O}$,
   $$\kappa_2(B_{\mathcal O}) := \|B_{\mathcal O}\|_2 \|B_{\mathcal O}^{-1}\|_2 \ge I^{\frac{1}{d-1}} \, d^{-\frac{d}{2(d-1)}} \, e^{\frac{d}{2(d-1)}\delta_F}.$$
   In particular, for $\mathcal O_f$ ($I = f^{d-1}$), $\kappa_2(B_{\mathcal O_f}) \ge f \, d^{-\frac{d}{2(d-1)}} e^{\frac{d}{2(d-1)}\delta_F}$, so the factor $f$ in (1) is optimal up to the $\delta_F, d$ factors; exact equality holds for $\mathbb Z + f\mathbb Z[i]$ ($\kappa_2 = f$) and $\mathbb Z + f\mathbb Z[\sqrt 2]$ ($\kappa_2 = \sqrt 2\, f$).

*Proof.*
(1) Since $\|D_f\|_2 = f$ and $\|D_f^{-1}\|_2 = 1$, submultiplicativity yields $\|B_f\|_2 \le f\|B\|_2$ and $\|B_f^{-1}\|_2 = \|D_f^{-1}B^{-1}\|_2 \le \|B^{-1}\|_2$; combine with `rounds/078/Basis.md:5`.
(2) Because $1 \in \mathcal O$, there exists a nonzero vector $v \in \mathbb Z^d$ (hence $\|v\|_2 \ge 1$) with $B_{\mathcal O} v = (1, \dots, 1)^T$, which has Euclidean length $\sqrt d$. Therefore the smallest singular value of $B_{\mathcal O}$ obeys $\sigma_{\min}(B_{\mathcal O}) \le \|B_{\mathcal O}v\|_2/\|v\|_2 \le \sqrt d$. Meanwhile, the covolume of $\mathcal O$ is $|\det B_{\mathcal O}| = I \cdot e^{d\delta_F/2} = \sigma_{\min}(B_{\mathcal O})\prod_{j=1}^{d-1}\sigma_j(B_{\mathcal O}) \le \sigma_{\min}(B_{\mathcal O})\,\sigma_{\max}(B_{\mathcal O})^{d-1}$. Hence
$$\sigma_{\max}(B_{\mathcal O}) \ge \left(\frac{I\,e^{d\delta_F/2}}{\sqrt d}\right)^{\frac{1}{d-1}}, \qquad \kappa_2(B_{\mathcal O}) = \frac{\sigma_{\max}(B_{\mathcal O})}{\sigma_{\min}(B_{\mathcal O})} \ge \frac{I^{\frac{1}{d-1}} e^{\frac{d}{2(d-1)}\delta_F}}{d^{\frac{1}{2(d-1)}} \cdot d^{1/2}} = I^{\frac{1}{d-1}} d^{-\frac{d}{2(d-1)}} e^{\frac{d}{2(d-1)}\delta_F}.$$
For $\mathbb Z + f\mathbb Z[i]$ ($d=2, |\operatorname{disc}|=4$) and $\mathbb Z + f\mathbb Z[\sqrt 2]$ ($d=2, |\operatorname{disc}|=8$), the Gram matrix $B_f^T B_f$ is $\operatorname{diag}(2, 2f^2)$ and $\operatorname{diag}(2, 4f^2)$ respectively, giving $\kappa_2^2 = f^2$ and $2f^2$, matching $I^2 d^{-2}|\operatorname{disc}| = f^2\cdot\frac{1}{4}\cdot 4$ and $f^2\cdot\frac{1}{4}\cdot 8$ identically (verified in `studies/Order/Order.py`, Suite 1C). $\square$

### Theorem 3.2 (Coordinate-house comparison and sharp $f^2$ / $f^w$ multiplication constants)
Write $|x|_{c,\mathcal O_f} := \max_{1 \le i \le d}|x_i|$ for $x = x_1\cdot 1 + \sum_{i=2}^d x_i (f\omega_i) \in \mathcal O_f$, and let $c \ge 1$ be the absolute constant of `rounds/080/Lattice.md:9-10`. Then for all $x, y, x^{(1)}, \dots, x^{(w)} \in \mathcal O_f$:
1. **Asymmetric coordinate-house bounds:**
   $$|x|_\square \le f e^{cC}|x|_{c,\mathcal O_f}, \qquad |x|_{c,\mathcal O_f} \le e^{cC}|x|_\square,$$
   with the sharper non-constant coordinate bound $\max_{i \ge 2}|x_i| \le f^{-1} e^{cC}|x|_\square$.
2. **Binary and $w$-fold product constants:**
   $$|xy|_{c,\mathcal O_f} \le f^2 e^{3cC}|x|_{c,\mathcal O_f}|y|_{c,\mathcal O_f}, \qquad \left|\prod_{r=1}^w x^{(r)}\right|_{c,\mathcal O_f} \le f^w e^{(w+1)cC}\prod_{r=1}^w |x^{(r)}|_{c,\mathcal O_f},$$
   while coordinates $k \ge 2$ of the $w$-fold product satisfy $|(\prod_{r=1}^w x^{(r)})_k| \le f^{w-1} e^{(w+1)cC}\prod_{r=1}^w |x^{(r)}|_{c,\mathcal O_f}$.
3. **Sharpness of $f^2$ and $f^w$:** The exponent $f^2$ on binary products and $f^w$ on $w$-fold products cannot be reduced: in $\mathcal O_f = \mathbb Z + f\mathbb Z[\sqrt 6]$, $|u_2|_{c,\mathcal O_f} = 1$ while $u_2^{2m} = 6^m f^{2m} u_1$ has $|u_2^{2m}|_{c,\mathcal O_f} = 6^m f^{2m}$; in $\mathcal O_f = \mathbb Z + f\mathbb Z[\frac{1+\sqrt 5}{2}]$, $u_2^w = f^w F_{w-1} u_1 + f^{w-1} F_w u_2$ ($F_n$ Fibonacci) attains $|u_2^w|_{c,\mathcal O_f} = f^w F_{w-1} = \Theta_w(f^w)$ for every $w \ge 2$ (`studies/Order/Order.py`, Suite 1A–1B).

*Proof.*
(1) Since $|x|_{c,\mathcal O_f} \le |x|_{c,\mathcal O_F} = \max(|x_1|, f|x_2|, \dots, f|x_d|) \le f|x|_{c,\mathcal O_f}$, `rounds/080/Lattice.md:9` immediately yields $|x|_\square \le e^{cC}|x|_{c,\mathcal O_F} \le f e^{cC}|x|_{c,\mathcal O_f}$ and $|x|_{c,\mathcal O_f} \le |x|_{c,\mathcal O_F} \le e^{cC}|x|_\square$, with $|f x_i| \le e^{cC}|x|_\square$ for $i \ge 2$.
(2) By submultiplicativity of the house, $|\prod_{r=1}^w x^{(r)}|_\square \le \prod_{r=1}^w |x^{(r)}|_\square \le f^w e^{wcC}\prod_{r=1}^w |x^{(r)}|_{c,\mathcal O_f}$. Applying (1) back to $\mathcal O_f$-coordinates adds $e^{cC}$ on coordinate $1$ and $f^{-1}e^{cC}$ on coordinates $k \ge 2$. For $w = 2$, $f^2 e^{3cC}$ follows (and directly from $(x_1 + f\alpha)(y_1 + f\beta) = x_1 y_1 + f^2(\alpha\beta)_1 + \dots$).
(3) Direct calculation in $\mathbb Z[\sqrt 6]$ ($\omega_2^2 = 6$) and $\mathbb Z[\frac{1+\sqrt 5}{2}]$ ($\omega_2^2 = 1 + \omega_2 \implies \omega_2^w = F_{w-1} + F_w\omega_2$). $\square$

### Theorem 3.3 (Transfer of `rounds/080/Lattice.md:14-48` to $\mathcal O_f$ with cost $C_f = C + \log f$ and multiplier $\tau = f$)
Put $C_f := C + \log f = 1 + \delta_F + \log^2(2d) + \log f$. Let $\mu_{L,\mathcal O_f}$ be the uniform box of masks in $\mathrm{UT}_{s+1}(\mathcal O_f)$ with step-$w$ entries satisfying $|x|_{c,\mathcal O_f} \le e^{wL}$. Then:
1. **Cardinality and dimension-independent word (`rounds/080/Lattice.md:14, 18-22`):** $\log\#\mu_{L,\mathcal O_f} = O_s(d(1+L))$, and the base-$b$ digit expansion $x = \sum_{j=0}^{w-1} b^j u_j$ ($b = \lceil e^L\rceil$, $|u_j|_{c,\mathcal O_f} \le b$) works verbatim inside $\mathcal O_f$ because $u_1 = 1 \in \mathcal O_f$ supports $1$-padding and integer scalars preserve $\mathcal O_f$ (verified in `studies/Order/Order.py`, Suite 6).
2. **Uniform expansion step (`rounds/080/Lattice.md:28-36`):** Replacing $C$ by $C_f$ absorbs the $f^w$ loss in $w$-fold conjugate products $P(I+jE)P^{-1}$, the $f^2$ loss in $gu - u$, and the $\log f$ term in $|t|_\square \le f e^{cC}|t|_{c,\mathcal O_f}$ inside the Hermite row height (`brox/6f2e1535/research/independent/56-polynomial-masks.md:111`), yielding
   $$\text{leakage} \le O_s\big(\sigma + e^{O_s(C_f)}(m e^{-7L/8} + e^{-L/(8s)})\big), \qquad h_{\rm row} \le O_s\big((q/\sigma)(L' + \log(2+m) + C_f)\big).$$
3. **Mandatory central multiplier $\tau = f$ (`rounds/080/Split.md:46`, `brox/6f2e1535/research/independent/56-polynomial-masks.md:58-63, 98`):** Arbitrary target centers $y_{ij} \in \mathcal O_F$ need not lie in $\mathcal O_f$. Multiplying all centers by $\tau = f \in \mathfrak f(\mathcal O_f)$ maps $\mathcal O_F \to f\mathcal O_F \subset \mathcal O_f$ with $|f y|_{c,\mathcal O_f} \le f|y|_{c,\mathcal O_F} \le f e^{cC}|y|_\square$ (so $\log^+|fy|_{c,\mathcal O_f} \le \log^+|y|_\square + C_f \le 3H/k$ once $H/C_f \to \infty$). In the decoder of `brox/6f2e1535/research/independent/56-polynomial-masks.md:98`, dividing by the Witt unit $\tau = f$ requires omitting the finitely many certificate primes dividing $N_{F/\mathbb Q}(f) = f^d$ (i.e. $p \mid f$), which is permissible for fixed $F, f$ since certificate primes are chosen arbitrarily large (`brox/8eafcc4e/research/independent/55-uniform-obstruction.md:64, 260`).
4. **Budget condition (`rounds/080/Lattice.md:41-48`):** Under $H/C_f \to \infty$, $T \ge Hd$, $L_A = A_{s,B} C_f$, and simulation primes $\ell \nmid f$ (see §4), the post-$L_A$ expansion, skeleton, buffer, and helper repair of `rounds/080/Lattice.md:43-48` go through with field cost $\Lambda_F = C_f = C + \log f$ (conditional on the external packet/interpolation/tensor inputs of IR53/IR54 and the two small-alphabet comparisons at scale $L_A$).

*Proof.*
(1)–(3) follow directly by substituting Theorem 3.2 into each step of `rounds/080/Lattice.md:14-36`: in a conjugate $P(I+jE)P^{-1}$ at step $w$, each term is a product of $j$ and $\le w-1$ first-step entries of $\mathcal O_f$-coordinate norm $\le b$, costing $\le |j| f^{w-1} e^{(w-1)L'+O_s(C)}$ by Theorem 3.2(2); multiplying by $g$ adds at most one more binary factor (total $\le f^w \le e^{w\log f}$); in $gu - u$, each term is a binary product $g_{ac}u_{cb}$ costing $\le f^2 e^{3cC} e^{wL'-(L'-L)}$. For $y = a_1 + \sum_{i=2}^d a_i\omega_i \in \mathcal O_F$, $fy = (fa_1)u_1 + \sum_{i=2}^d a_i u_i$, so $|fy|_{c,\mathcal O_f} = \max(|fa_1|, |a_2|, \dots, |a_d|) \le f|y|_{c,\mathcal O_F}$. (4) follows identically to `rounds/080/Lattice.md:45-48` once $C$ is replaced by $C_f$ and $\ell \nmid f$. $\square$

---

## 4. Exact Coordinate Division and Congruence Surjectivity ($\bmod \ell^s$ and $\bmod \ell^{b_{\rm sim}}$)

In `rounds/080/Lattice.md:24, 46`, helper repair and Taylor correction rely on three properties of the full integral basis at a simulation prime $\ell$ (`brox/8eafcc4e/research/independent/55-uniform-obstruction.md:218-247`; `brox/6f2e1535/research/independent/56-polynomial-masks.md:220-239`):
(i) exact coordinate division by $\ell^{w-1}$ for entries in $\ell^s\mathcal O_F$ keeping all factors in $\ell\mathcal O_F$;
(ii) reducing coordinates to $[0, \ell^s)$ yields complete ring congruence representatives $\bmod \ell^s\mathcal O_F$;
(iii) reducing coordinates to $[0, \ell^{b_{\rm sim}})$ yields Taylor correction coefficients $c_u \equiv (t_0 - t)^u \pmod{\ell^{b_{\rm sim}}\mathcal O_F}$.

### Theorem 4.1 (Exact equivalence for congruence surjectivity and coordinate division)
Let $\mathcal O \subset \mathcal O_F$ be any order with adapted Smith invariants $1 = e_1 \mid e_2 \mid \dots \mid e_d = f_0(\mathcal O)$, let $\ell$ be a rational prime, put $a_i := v_\ell(e_i)$ (so $0 = a_1 \le a_2 \le \dots \le a_d = v_\ell(f_0)$), and let $k \in \mathbb Z_{\ge 1}$ (in particular $k \in \{s, b_{\rm sim}\}$). Consider the natural ring homomorphism $\pi_k : \mathcal O \to \mathcal O_F / \ell^k\mathcal O_F$. Then:
1. **Exact cokernel and kernel index:**
   $$\operatorname{coker}(\pi_k) = \frac{\mathcal O_F}{\mathcal O + \ell^k\mathcal O_F} \cong \bigoplus_{i=2}^d \mathbb Z / \ell^{\min(a_i, k)}\mathbb Z, \qquad \frac{\mathcal O \cap \ell^k\mathcal O_F}{\ell^k\mathcal O} \cong \bigoplus_{i=2}^d \mathbb Z / \ell^{\min(a_i, k)}\mathbb Z.$$
   In particular, for $\mathcal O_f = \mathbb Z + f\mathcal O_F$ with $a = v_\ell(f)$,
   $$|\operatorname{coker}(\pi_k)| = [\mathcal O_f \cap \ell^k\mathcal O_F : \ell^k\mathcal O_f] = \ell^{\min(a,k)(d-1)}.$$
2. **Characterization of surjectivity and exact division:** The following are equivalent:
   - (a) $\gcd(\ell, f_0(\mathcal O)) = 1$ (equivalently $\ell \nmid [\mathcal O_F : \mathcal O]$);
   - (b) $\pi_k : \mathcal O \to \mathcal O_F/\ell^k\mathcal O_F$ is surjective (and induces $\mathcal O/\ell^k\mathcal O \xrightarrow{\sim} \mathcal O_F/\ell^k\mathcal O_F$) for some (equivalently all) $k \ge 1$;
   - (c) $\mathcal O \cap \ell^k\mathcal O_F = \ell^k\mathcal O$ for some (equivalently all) $k \ge 1$ (so divisibility by $\ell^k$ in $\mathcal O_F$ coincides with divisibility of every $\mathcal O$-coordinate by $\ell^k$).
3. **Failure of exact coordinate division when $\ell \mid f$:** For $\mathcal O_f = \mathbb Z + f\mathcal O_F$ with $a = v_\ell(f) \ge 1$ and $s \ge 2$, the element $x = \ell^{\max(0, s-a)} u_2 = \ell^{\max(0, s-a)} f\omega_2$ lies in $\mathcal O_f \cap \ell^s\mathcal O_F$, yet for step $w = s$:
   - if $a \ge 2$, then $x / \ell^{s-1} = \ell^{\max(1-s, 1-a)} f\omega_2 \notin \mathcal O_f$ (**exits $\mathcal O_f$ completely**, since its $u_2$-coordinate is $\ell^{\max(1-s, 1-a)} \notin \mathbb Z$; verified in `studies/Order/Order.py`, NC5);
   - if $a = 1$, then $x / \ell^{s-1} = u_2 \in (\mathcal O_f \cap \ell\mathcal O_F) \setminus \ell\mathcal O_f$ (stays in $\mathcal O_f$ and $\ell\mathcal O_F$, but fails $\in \ell\mathcal O_f$).

*Proof.*
(1) In the adapted Smith basis $1, \tilde\omega_2, \dots, \tilde\omega_d$ of $\mathcal O_F$ (Theorem 2.2(1)), $\mathcal O = \bigoplus_{i=1}^d e_i\mathbb Z\tilde\omega_i$, so $\mathcal O + \ell^k\mathcal O_F = \bigoplus_{i=1}^d \gcd(e_i, \ell^k)\mathbb Z\tilde\omega_i = \bigoplus_{i=1}^d \ell^{\min(a_i,k)}\mathbb Z\tilde\omega_i$, giving $\mathcal O_F / (\mathcal O + \ell^k\mathcal O_F) \cong \bigoplus_{i=2}^d \mathbb Z/\ell^{\min(a_i,k)}\mathbb Z$. Likewise,
$$\mathcal O \cap \ell^k\mathcal O_F = \bigoplus_{i=1}^d \operatorname{lcm}(e_i, \ell^k)\mathbb Z\tilde\omega_i = \bigoplus_{i=1}^d \ell^{\max(0, k - a_i)} e_i\mathbb Z\tilde\omega_i,$$
whose quotient by $\ell^k\mathcal O = \bigoplus_{i=1}^d \ell^k e_i\mathbb Z\tilde\omega_i$ is $\bigoplus_{i=2}^d \mathbb Z/\ell^{k - \max(0, k-a_i)}\mathbb Z = \bigoplus_{i=2}^d \mathbb Z/\ell^{\min(a_i,k)}\mathbb Z$.
(2) From (1), both quotients vanish iff $\min(a_i, k) = 0$ for all $i \ge 2$, iff $a_d = v_\ell(f_0) = 0$.
(3) For $x = \ell^{\max(0,s-a)} u_2$, $v_\ell(\ell^{\max(0,s-a)} f) = \max(0, s-a) + a = \max(a, s) \ge s$, so $x \in \mathcal O_f \cap \ell^s\mathcal O_F$. Dividing by $\ell^{s-1}$ gives $u_2$-coordinate $\ell^{\max(0,s-a)-(s-1)} = \ell^{\max(1-s, 1-a)}$, which is $< 1$ (non-integral!) whenever $s \ge 2$ and $a \ge 2$, and equals $1$ (not divisible by $\ell$) when $a = 1$. $\square$

### Corollary 4.2 (Interaction with simulation primes in IR53 §6 and IR54 §7)
1. **Automatic avoidance when $\log f_0 = o(H)$:** In `brox/8eafcc4e/research/independent/55-uniform-obstruction.md:216, 256, 323`, simulation primes $\ell$ satisfy $\log\ell \ge e^{-400X_0}H$. Consequently, whenever $\log f_0(\mathcal O) = o(H)$ (already needed for $H/C_f \to \infty$), every simulation prime satisfies $\ell > f_0(\mathcal O)$ for large $H$, so $\gcd(\ell, f_0) = 1$ holds automatically and Theorem 4.1(2) restores full congruence surjectivity and exact coordinate division at every simulation prime.
2. **Distinction if $\ell \mid f_0$:** If one forces $\ell \mid f$ in $\mathcal O_f$: (a) helper central shifts still satisfy $f y_\ell \equiv f y_* \pmod{\ell^s\mathcal O_f}$ because $z_\ell \equiv z_* \pmod{\ell^s\mathcal O_F} \implies f(y_\ell - y_*) \in f\ell^s\mathcal O_F \subseteq \ell^s\mathcal O_f$ (`studies/Order/Order.py`, Suite 6), and skeleton reductions strictly modulo $\ell^s\mathcal O_f$ keep exact division inside $\mathcal O_f$; (b) however, neither helper lifts $z_\ell \bmod \ell^s\mathcal O_F$ (`brox/8eafcc4e/research/independent/55-uniform-obstruction.md:218-230`) nor Taylor correction coefficients $c_u \bmod \ell^{b_{\rm sim}}\mathcal O_F$ (`brox/6f2e1535/research/independent/56-polynomial-masks.md:220`) can in general be lifted inside $\mathcal O_f$ (only in $\mathcal O_F$), and masks congruent merely $\bmod \ell^s\mathcal O_F$ fail exact division inside $\mathcal O_f$ (Theorem 4.1(3)).

---

## 5. Next $p$-adic Digit Revival for Uniform Scaled Orders $\mathcal O_f$

Let $p$ be a rational prime splitting completely in $F$, so $p\mathcal O_F = \mathfrak p_1\cdots\mathfrak p_d$ and for every $k \ge 1$ the $d$ local reductions give a CRT ring isomorphism
$$\Phi_k = (\sigma_1^{(k)}, \dots, \sigma_d^{(k)}) : \mathcal O_F / p^k\mathcal O_F \xrightarrow{\;\sim\;} (\mathbb Z/p^k\mathbb Z)^d,$$
extending canonically to the semilocal ring $\mathcal O_{F,(p)} = \mathcal O_F \otimes_{\mathbb Z} \mathbb Z_{(p)}$ (`rounds/080/Split.md:23, 50`). Let $\mathcal O_f = \mathbb Z + f\mathcal O_F$ with $a := v_p(f) \ge 0$ and write $f = p^a m$ with $\gcd(m, p) = 1$.

### Observation 5.0 (First-digit collapse modulo $p^a$)
If $a = v_p(f) \ge 1$, then for every $x = x_1 + f\alpha \in \mathcal O_f$ and all $r, t \in \{1, \dots, d\}$, $\sigma_r^{(a)}(x) = x_1 \bmod p^a = \sigma_t^{(a)}(x)$. Thus modulo $p^a$ (in particular modulo $p$, the original setting of `rounds/080/Split.md:7-34`), every mask $g \in \mathrm{UT}_{s+1}(\mathcal O_f)$ has $G = \sigma_r^{(a)}(g)^{-1}\sigma_t^{(a)}(g) = I$, so the bad fraction of $\mu_{L,\mathcal O_f}$ is identically $0$ (verified in `studies/Order/Order.py`, NC2).

### Theorem 5.1 (Exact next-digit revival modulo $p^{a+1}$ and unified pigeonhole threshold)
Keep the Hermite-line and permutation-layer model of `rounds/080/Split.md:7-18` ($s \ge 2$, $e = s(s+1)/2$, $p$-integral line parameters $g,u,v,t \in \mathcal O_{F,(p)}$, $m \ge 2$, $\rho_l = \max_{\rm blocks}\lceil m/p\rceil/m$, mismatch fractions $\varepsilon_l$). Suppose the initial alphabet $\mathcal A$ has at most $M$ distinct masks and lies in $\mathrm{UT}_{s+1}(\mathcal O_{f_{\rm in},(p)})$ where $\mathcal O_{f_{\rm in}} = \mathbb Z + f_{\rm in}\mathcal O_F$ has $a_{\rm in} := v_p(f_{\rm in}) \ge 0$ (taking $a_{\rm in} = 0$ for arbitrary $p$-integral initial masks in $\mathcal O_{F,(p)}$), and the terminal list is the uniform box $\mu_{L,\mathcal O_f}$ with central coordinate radius $R = \lfloor e^{sL}\rfloor$. If
$$d > p^{\max(0,\, a - a_{\rm in} + 1)\,eM},$$
then lifting the `Split.md` invariant one $p$-adic digit higher to $\mathbb Z/p^{a+1}\mathbb Z$ revives the exact obstruction `(S)`:
$$1 - \frac{\lceil (2R+1)/p\rceil}{2R+1} \le \left(\sum_l \varepsilon_l\right)\prod_l (1-\rho_l)^{-1}. \tag{S}$$
In particular:
1. **Pure $\mathcal O_f$-paths ($a_{\rm in} = a$):** `(S)` holds whenever **$d > p^{eM}$**, completely independent of $f$ and $a = v_p(f)$.
2. **Ascending paths ($a_{\rm in} > a$):** `(S)` holds for **every $d \ge 2$ and every $M \ge 1$**.
3. **Hybrid descent from $\mathcal O_{F,(p)}$ ($a_{\rm in} = 0$):** `(S)` holds whenever $d > p^{(a+1)eM}$, matching `rounds/080/Split.md:50`.

*Proof.*
**Step 1 (Sharp pigeonhole count modulo $p^{a+1}$).** Take any entry $x \in \mathcal O_{f_{\rm in},(p)}$. Write $x = c + p^{a_{\rm in}} y$ with $c \in \mathbb Z_{(p)}$ and $y \in \mathcal O_{F,(p)}$. For every $r \in \{1,\dots,d\}$,
$$\sigma_r^{(a+1)}(x) \equiv c + p^{a_{\rm in}} \sigma_r^{(a+1)}(y) \pmod{p^{a+1}}.$$
- If $a_{\rm in} \ge a + 1$, then $p^{a_{\rm in}} \equiv 0 \pmod{p^{a+1}}$, so $\sigma_r^{(a+1)}(x) \equiv c \pmod{p^{a+1}}$ is independent of $r$ ($1 = p^0$ possible value).
- If $0 \le a_{\rm in} \le a$, then $c \bmod p^{a+1}$ is fixed (independent of $r$) while $p^{a_{\rm in}}\sigma_r^{(a+1)}(y) \bmod p^{a+1}$ depends only on $\sigma_r^{(a - a_{\rm in} + 1)}(y) \in \mathbb Z/p^{a - a_{\rm in} + 1}\mathbb Z$, taking at most $p^{a - a_{\rm in} + 1}$ values as $r$ varies over $\{1,\dots,d\}$.

Across all $eM$ strictly upper triangular entries of the $M$ initial masks, the tuple $r \mapsto (\sigma_r^{(a+1)}(g))_{g \in \mathcal A}$ therefore assumes at most $p^{\max(0,\, a - a_{\rm in} + 1)\,eM}$ distinct values. Since $d$ strictly exceeds this bound, the pigeonhole principle gives two distinct split places $\sigma = \sigma_r^{(a+1)}$ and $\tau = \sigma_t^{(a+1)}$ ($r \ne t$) that agree on $\mathcal A$ modulo $p^{a+1}$.

**Step 2 (Line-layer and permutation-layer recurrence over $\mathbb Z/p^{a+1}\mathbb Z$).** For any mask $g \in \mathrm{UT}_{s+1}(\mathcal O_{F,(p)})$, define $G := \sigma(g)^{-1}\tau(g) \in \mathrm{UT}_{s+1}(\mathbb Z/p^{a+1}\mathbb Z)$, and call $g$ *bad* if some entry of $G$ at distance $\ge 2$ above the diagonal is nonzero in $\mathbb Z/p^{a+1}\mathbb Z$. Initially $G = I$ on $\mathcal A$, so $0$ masks are bad. Along a Hermite line $g(I + (u+jv)E) \to g(I + (u+(j+t)v)E)$ with $g, u, v, t \in \mathcal O_{F,(p)}$, the identity
$$(I - \sigma(z)E) G (I + \tau(z)E) = G + \tau(z)GE - \sigma(z)EG \qquad (EGE = 0)$$
holds over the commutative ring $\mathbb Z/p^{a+1}\mathbb Z$ (`rounds/080/Split.md:27, 50`). As in `rounds/080/Split.md:29`, $GE$ affects only column $i+1$ and $EG$ only row $i$, whose intersection $(i, i+1)$ has distance $1$. Thus every entry $H_{xy}(j)$ with $y - x \ge 2$ is affine in $j \in \mathbb Z/p^{a+1}\mathbb Z$:
$$H_{xy}(j) = \alpha_{xy} + j\beta_{xy},$$
and at output node $j$ it becomes $\alpha_{xy} + (j + \tau(t))\beta_{xy}$ (for $y = i+1$), $\alpha_{xy} + (j + \sigma(t))\beta_{xy}$ (for $x = i$), or remains constant. If two input nodes $j_1, j_2 \in \{0, \dots, m-1\}$ with $j_1 \not\equiv j_2 \pmod p$ are both good ($H_{xy}(j_1) = H_{xy}(j_2) = 0$ in $\mathbb Z/p^{a+1}\mathbb Z$ for all $y - x \ge 2$), then $j_1 - j_2 \in (\mathbb Z/p^{a+1}\mathbb Z)^\times$ is a unit; by `MaskBox.contactUnit` (`formal/MaskBox.lean:56-62`, zero axioms), $\alpha_{xy} = \beta_{xy} = 0$ in $\mathbb Z/p^{a+1}\mathbb Z$ for every high entry, so all $m$ output nodes are good. Contrapositively, if any output node is bad, all good input nodes lie in at most one residue class modulo $p$, so at most $\lceil m/p\rceil$ input nodes are good. Hence $(m - \lceil m/p\rceil)y \le mx$, so each line layer multiplies the bad fraction by at most $(1 - \rho_l)^{-1}$, repetition leaves it unchanged, and a permutation increases it by at most $\varepsilon_l$.

**Step 3 (Terminal box lower bound on $\mu_{L,\mathcal O_f}$).** Because $\Phi_1 : \mathcal O_F/p\mathcal O_F \xrightarrow{\sim} \mathbb F_p^d$ is an isomorphism and $r \ne t$, the mod-$p$ reductions $\bar\sigma_r, \bar\sigma_t$ are distinct and agree on $\omega_1 = 1$; hence there exists $i_* \in \{2,\dots,d\}$ with $\Delta := \bar\sigma_t(\omega_{i_*}) - \bar\sigma_r(\omega_{i_*}) \not\equiv 0 \pmod p$. For the $\mathcal O_f$-basis element $u_{i_*} = f\omega_{i_*} = p^a m \omega_{i_*}$,
$$\tau(u_{i_*}) - \sigma(u_{i_*}) \equiv p^a \cdot (m\Delta) \pmod{p^{a+1}}, \qquad m\Delta \in (\mathbb Z/p^{a+1}\mathbb Z)^\times.$$
In the central entry $g_{1,s+1} = x_1 u_1 + \sum_{i=2}^d x_i u_i$ of $g \in \mu_{L,\mathcal O_f}$, hold all other entries of $g$ and all $x_i$ ($i \ne i_*$) fixed, and vary $x_{i_*} \in \{-R,\dots,R\}$. By centrality of $E_{1,s+1}$ in $\mathrm{UT}_{s+1}$,
$$G_{1,s+1}(x_{i_*}) \equiv c_0 + x_{i_*} \cdot p^a (m\Delta) \pmod{p^{a+1}}.$$
If $p^a \nmid c_0$, this congruence has $0$ solutions; if $p^a \mid c_0$, writing $c_0 = p^a c_0'$ reduces it to $c_0' + x_{i_*} m\Delta \equiv 0 \pmod p$, which determines a unique residue class mod $p$ and hence at most $\lceil(2R+1)/p\rceil$ solutions in $\{-R,\dots,R\}$. Averaging over all remaining coordinates yields bad fraction $\ge 1 - \lceil(2R+1)/p\rceil/(2R+1)$, proving `(S)`. $\square$

### Theorem 5.2 (Sharpness of the `Split.md` line bound for general $t \in \mathcal O_{F,(p)}$)
For every prime $p \ge 2$, every $a \ge 0$, every $m \ge 2$, and $s = 3$, there exist $G \in \mathrm{UT}_4(\mathbb Z/p^{a+1}\mathbb Z)$ and $t \in \mathcal O_F$ attaining **exact equality** $(m - \lceil m/p\rceil)y = mx$ in Step 2 of Theorem 5.1.

*Proof.*
Take $i = 1$ ($E = E_{12}$ in $0$-indexed coordinates), $G = I + p^a E_{01} + p^a E_{23}$, $u = 0$, $v = 1$, and by CRT pick $t \in \mathcal O_F$ with $\tau(t) \equiv 0 \pmod p$ and $\sigma(t) \equiv 1 \pmod p$. The high entries on input are $H_{02}(j) = jp^a$, $H_{13}(j) = -jp^a$, $H_{03}(j) = 0 \pmod{p^{a+1}}$; thus $j \in \{0,\dots,m-1\}$ is good iff $j \equiv 0 \pmod p$, giving $x = m - \lceil m/p\rceil$ bad inputs. On output, $H_{02}^{\rm out}(j) \equiv jp^a$ and $H_{13}^{\rm out}(j) \equiv -(j+1)p^a \pmod{p^{a+1}}$ cannot both vanish mod $p^{a+1}$, so $y = m$ and $(m - \lceil m/p\rceil)y = mx$ holds identically (verified in `studies/Order/Order.py`, Suite 5A). $\square$

### Theorem 5.3 (Tightened amplification bound for pure $\mathcal O_f$-paths when $a = v_p(f) \ge 1$)
Suppose $a = v_p(f) \ge 1$, and on a line block $g(I+(u+jv)E) \to g(I+(u+(j+t)v)E)$ ($0 \le j < m$, $m \ge 2$) both the root mask $g \in \mathrm{UT}_{s+1}(\mathcal O_f)$ and the shift $t \in \mathcal O_f$ belong to $\mathcal O_f$ (even allowing arbitrary $u, v \in \mathcal O_{F,(p)}$). Then modulo $p^{a+1}$, the numbers $x, y$ of bad input and output nodes satisfy the **strictly stronger** inequality
$$\big(m - \lceil m/p\rceil\big)\,y \le \big(m - \lfloor m/p\rfloor\big)\,x,$$
i.e., the amplification factor is at most $\frac{m - \lfloor m/p\rfloor}{m - \lceil m/p\rceil} = 1 + \frac{\mathbf 1_{p \nmid m}}{m - \lceil m/p\rceil}$, which equals **$1$ (zero amplification!) whenever $p \mid m$**.

*Proof.*
Because $g \in \mathrm{UT}_{s+1}(\mathcal O_f)$ and $a \ge 1$, $\sigma^{(a)}(g) = \tau^{(a)}(g)$, so $G = \sigma^{(a+1)}(g)^{-1}\tau^{(a+1)}(g) \equiv I \pmod{p^a}$. Hence every off-diagonal entry $G_{xy}$ ($x < y$) is divisible by $p^a$, so every slope $\beta_{xy} \in \{\tau(v)G_{x,i}, -\sigma(v)G_{i+1,y}\}$ is divisible by $p^a$. Similarly, $t \in \mathcal O_f$ implies $\sigma(t) \equiv \tau(t) \pmod{p^a}$, so writing $t_0 \equiv \sigma(t) \equiv \tau(t) \pmod p$ we obtain
$$(\sigma(t) - \tau(t))\beta_{xy} \equiv 0 \pmod{p^{2a}} \implies (\sigma(t) - \tau(t))\beta_{xy} \equiv 0 \pmod{p^{a+1}} \qquad (\text{since } a \ge 1 \Rightarrow 2a \ge a+1).$$
Consequently, EVERY high entry $H_{xy}(j) = \alpha_{xy} + j\beta_{xy} \bmod p^{a+1}$ is $p$-periodic in $j$ ($p^a \mid \beta_{xy} \implies H_{xy}(j+p) \equiv H_{xy}(j) \pmod{p^{a+1}}$) AND shifts by the **same** residue $t_0 \bmod p$ on output: $H_{xy}^{\rm out}(j) \equiv H_{xy}(j + t_0) \pmod{p^{a+1}}$. Now split into three exhaustive cases on the number $g_{\rm in} = m - x$ of good input nodes:
- If $g_{\rm in} = 0$, then $x = m \ge y$, and $m - \lceil m/p\rceil \le m - \lfloor m/p\rfloor$, so the bound holds.
- If there are good inputs in two distinct residue classes mod $p$, then by `MaskBox.contactUnit` all high entries vanish identically, so $y = 0$ and the bound holds.
- Otherwise, all good inputs lie in a unique residue class $r \bmod p$. By $p$-periodicity, $j$ is a good input iff $j \equiv r \pmod p$, and $j$ is a good output iff $j + t_0 \equiv r \pmod p$. Over any interval of $m$ consecutive integers, any single residue class mod $p$ occurs at least $\lfloor m/p\rfloor$ and at most $\lceil m/p\rceil$ times. Thus $g_{\rm in} \le \lceil m/p\rceil$ (so $x \ge m - \lceil m/p\rceil$) and $g_{\rm out} \ge \lfloor m/p\rfloor$ (so $y \le m - \lfloor m/p\rfloor$), whence $(m - \lceil m/p\rceil)y \le (m - \lceil m/p\rceil)(m - \lfloor m/p\rfloor) \le (m - \lfloor m/p\rfloor)x$. When $p \mid m$, $g_{\rm in} = g_{\rm out} = m/p$, giving $y = x$. $\square$

*(Remark: `studies/Order/Order.py`, Suite 5B verifies Theorem 5.3 exhaustively over $78{,}000+$ pure-$\mathcal O_f$ line configurations, while NC6 confirms that allowing $t \in \mathcal O_F \setminus \mathcal O_2$ violates Theorem 5.3 with $8 > 4$ at $p=2, a=1, m=4$.)*

---

## 6. General Orders, Ultrametric Separation Tree, and Universal Index Lower Bound

We now remove the assumption $\mathcal O = \mathcal O_f$ and test **arbitrary** orders $\mathcal O \subset \mathcal O_F$ (including partial-split ideal-conductor orders, monogenic suborders, and hierarchical tree orders).

### Theorem 6.1 (Pairwise $p$-adic separation ultrametric and level filtration)
Let $\mathcal O \subset \mathcal O_F$ be any order with $\mathbb Z$-basis $u_1, \dots, u_d$, rational conductor $f_0 = f_0(\mathcal O)$, and let $p$ split completely in $F$ with embeddings $\sigma_1, \dots, \sigma_d : \mathcal O_F \hookrightarrow \mathbb Z_p$. For each pair $r \ne t$ in $\{1, \dots, d\}$, define the **$\mathcal O$-separation valuation**
$$a_{\mathcal O}(r, t) := \min\big\{v_p(\sigma_t(x) - \sigma_r(x)) : x \in \mathcal O\big\}.$$
Then:
1. **Basis attainment and finiteness:** $a_{\mathcal O}(r, t) = \min_{1 \le i \le d} v_p(\sigma_t(u_i) - \sigma_r(u_i)) \in [0,\, v_p(f_0)]$. In particular, no two distinct split places agree on $\mathcal O$ to all $p$-adic precisions.
2. **Strict gap $a_{\max} < v_p(f_0)$ is possible:** Setting $a_{\max}(\mathcal O, p) := \max_{r < t} a_{\mathcal O}(r, t) \le v_p(f_0)$, strict inequality occurs e.g. for $\mathcal O_{\rm mono} = \mathbb Z[5\alpha]$ in $\mathbb Q[x]/(x^3 - 4x + 5)$ at $p = 5$, where $a_{\max} = 1 < 2 = v_5(f_0)$ (`studies/Order/Order.py`, Suite 2).
3. **Ultrametric tree:** For all distinct $r, t, w$, $a_{\mathcal O}(r, w) \ge \min(a_{\mathcal O}(r, t), a_{\mathcal O}(t, w))$. Hence for each $k \ge 0$, the relation $r \sim_k t \iff (r = t \text{ or } a_{\mathcal O}(r,t) \ge k)$ is an equivalence relation on $\{1, \dots, d\}$ whose classes refine with $k$, defining a rooted tree $T_{\mathcal O, p}$ with $N_k(\mathcal O, p) := |\{1,\dots,d\}/{\sim_k}|$ classes ($N_0 = 1$, $N_{a_{\max}+1} = d$).

*Proof.*
(1) Since $\sigma_t(x) - \sigma_r(x) = \sum_{i=1}^d x_i(\sigma_t(u_i) - \sigma_r(u_i))$, the ultrametric inequality on $v_p$ gives $v_p(\sigma_t(x) - \sigma_r(x)) \ge \min_i v_p(\sigma_t(u_i) - \sigma_r(u_i))$, with equality at the minimizing basis vector $u_{i_*}$. Since $f_0\mathcal O_F \subseteq \mathcal O$ and $\bar\sigma_t \ne \bar\sigma_r$ on $\mathcal O_F/p\mathcal O_F$, choosing $\omega \in \mathcal O_F$ with $p \nmid (\sigma_t(\omega) - \sigma_r(\omega))$ yields $f_0\omega \in \mathcal O$ with $v_p(\sigma_t(f_0\omega) - \sigma_r(f_0\omega)) = v_p(f_0)$, so $a_{\mathcal O}(r,t) \le v_p(f_0)$.
(2) For $\mathcal O = \mathbb Z[5\alpha]$, $g(y) = y^3 - 100y + 625$ has roots $5r_i$ ($r_i \equiv 0, 2, 3 \pmod 5$), so $v_5(5r_t - 5r_r) = 1$ for all $r \ne t$, while $v_5(g'(5r_i)) = v_5(25(3r_i^2 - 4)) = 2$, giving $\mathfrak f = 25\mathcal O_F$ and $v_5(f_0) = 2$.
(3) For every $x \in \mathcal O$, $v_p(\sigma_r(x)-\sigma_w(x)) \ge \min(v_p(\sigma_r(x)-\sigma_t(x)), v_p(\sigma_t(x)-\sigma_w(x))) \ge \min(a_{\mathcal O}(r,t), a_{\mathcal O}(t,w))$; taking $\min_{x \in \mathcal O}$ proves the ultrametric property, which is equivalent to $\sim_k$ being an equivalence relation for every $k \ge 0$. $\square$

### Theorem 6.2 (Next-digit revival criterion for general orders $\mathcal O$)
Let $\mathcal O \subset \mathcal O_F$ be any order with terminal box $\mu_{L,\mathcal O}$ (independent uniform $\mathcal O$-coordinates in $[-R, R]$ on the central entry). Under the $p$-integral line-and-permutation model of `rounds/080/Split.md:7-18`:
1. **General $p$-integral initial alphabet $\mathcal A \subset \mathrm{UT}_{s+1}(\mathcal O_{F,(p)})$:** If there exists $k \ge 0$ such that
   $$N_{k+1}(\mathcal O, p) > p^{(k+1)eM},$$
   then `(S)` holds (at precision $p^{a_{\mathcal O}(r,t)+1}$ for some pair $r \ne t$ with $a_{\mathcal O}(r,t) \le k$).
2. **Pure $\mathcal O$-initial alphabet $\mathcal A \subset \mathrm{UT}_{s+1}(\mathcal O)$:** If there exists $k \ge 0$ and a $\sim_k$-class $C$ of $T_{\mathcal O, p}$ that splits into $r_C > p^{eM}$ sub-classes of $\sim_{k+1}$, then `(S)` holds (at precision $p^{k+1}$).

*Proof.*
(1) Pick one representative $r_c$ from each of the $N_{k+1}(\mathcal O, p)$ classes of $\sim_{k+1}$. Since $N_{k+1} > p^{(k+1)eM}$, by pigeonhole two distinct representatives $r_{c_1}, r_{c_2}$ agree on $\mathcal A$ modulo $p^{k+1}$. Because $r_{c_1} \not\sim_{k+1} r_{c_2}$, their exact separation valuation satisfies $a := a_{\mathcal O}(r_{c_1}, r_{c_2}) \le k$, so $a+1 \le k+1$, whence $\sigma_{r_{c_1}}^{(a+1)} = \sigma_{r_{c_2}}^{(a+1)}$ on $\mathcal A$. By Theorem 6.1(1), some basis vector $u_{i_*}$ of $\mathcal O$ satisfies $\sigma_{r_{c_2}}^{(a+1)}(u_{i_*}) - \sigma_{r_{c_1}}^{(a+1)}(u_{i_*}) = p^a u$ with $u \in (\mathbb Z/p^{a+1}\mathbb Z)^\times$. Repeating Steps 2–3 of Theorem 5.1 modulo $p^{a+1}$ proves `(S)`.
(2) Pick one representative $r_j \in C$ from each of the $r_C$ sub-classes of $\sim_{k+1}$ inside $C$. Because all $r_j$ belong to the same $\sim_k$-class $C$, every $x \in \mathcal O$ has the same residue $\sigma_{r_j}^{(k)}(x) \bmod p^k$ across all $j$, so $\sigma_{r_j}^{(k+1)}(x) \bmod p^{k+1}$ takes at most $p$ values as $j$ varies. Across the $eM$ entries of $\mathcal A \subset \mathrm{UT}_{s+1}(\mathcal O)$, there are at most $p^{eM} < r_C$ tuples, so two distinct representatives $r_{j_1}, r_{j_2}$ agree on $\mathcal A$ modulo $p^{k+1}$ while satisfying $a_{\mathcal O}(r_{j_1}, r_{j_2}) = k$. Steps 2–3 of Theorem 5.1 modulo $p^{k+1}$ prove `(S)`. $\square$

### Theorem 6.3 (Universal index and rational-conductor lower bound for all orders $\mathcal O$)
Let $\mathcal O \subset \mathcal O_F$ be **any** order and $p$ a completely split prime. Define $E_m := \operatorname{im}(\mathcal O \to \mathcal O_F/p^m\mathcal O_F)$ and $K_m := \ker(E_m \to E_{m-1}) \subseteq p^{m-1}\mathcal O_F/p^m\mathcal O_F \cong \mathbb F_p^d$ ($m \ge 1$, $E_0 = 0$). Then:
1. **Exact local index identity and tree bound:**
   $$\dim_{\mathbb F_p} K_m \le N_m(\mathcal O, p) \quad (\forall\, m \ge 1), \qquad v_p([\mathcal O_F : \mathcal O]) = \sum_{m=1}^{\infty}(d - \dim_{\mathbb F_p} K_m) \ge \sum_{m=1}^{\infty}\big(d - N_m(\mathcal O, p)\big).$$
2. **Universal evasion cost (general or pure-$\mathcal O$ alphabet):** If $\mathcal O$ evades Theorem 6.2(1) (i.e. $N_m(\mathcal O, p) \le p^{meM}$ for all $m \ge 1$, which is also implied by evading Theorem 6.2(2) since branching $\le p^{eM}$ at every level implies $N_m \le p^{meM}$ by induction), then BOTH
   $$v_p(f_0(\mathcal O)) \ge a_{\max}(\mathcal O, p) \ge \frac{\log d}{eM\log p} - 1,$$
   $$\frac{1}{d}v_p([\mathcal O_F : \mathcal O]) \ge \frac{1}{d}\sum_{m=1}^{\infty}\max(0, d - p^{meM}) \ge \max\!\left(0,\, \frac{\log d}{eM\log p} - \frac{p^{eM}}{p^{eM}-1}\right) \ge \max\!\left(0,\, \frac{\log d}{eM\log p} - \frac{8}{7}\right).$$
3. **Multi-prime global sum:** For any set $\mathcal S$ of completely split primes at which the path is $p$-integral and evades `(S)`,
   $$\log f_0(\mathcal O) \ge \sum_{p \in \mathcal S}\max\!\left(0,\, \frac{\log d}{eM} - \log p\right), \qquad \frac{1}{d}\log[\mathcal O_F : \mathcal O] \ge \sum_{p \in \mathcal S}\max\!\left(0,\, \frac{\log d}{eM} - \frac{p^{eM}}{p^{eM}-1}\log p\right).$$

*Proof.*
(1) For $k \ge v_p(f_0)$, $p^k\mathcal O_F \subseteq \mathcal O$, so $[\mathcal O_{F,(p)} : \mathcal O_{(p)}] = [\mathcal O_F/p^k\mathcal O_F : E_k] = \prod_{m=1}^k (p^d / |K_m|) = p^{\sum_{m=1}^k (d - \dim_{\mathbb F_p} K_m)}$ (and $\dim_{\mathbb F_p} K_m = d$ for $m > v_p(f_0)$). If $r \sim_m t$, then every $x \in \mathcal O$ has $\sigma_r^{(m)}(x) = \sigma_t^{(m)}(x)$; restricting to $x \in \mathcal O \cap p^{m-1}\mathcal O_F$ shows that every vector $v \in K_m \subseteq \mathbb F_p^d$ satisfies $v_r = v_t$. Thus $K_m$ is contained in the subspace of vectors constant on each $\sim_m$-class, whose dimension is $N_m(\mathcal O, p)$. Summing $d - \dim K_m \ge d - N_m$ proves (1).
(2) Since $N_{a_{\max}+1}(\mathcal O, p) = d$ and $N_{a_{\max}+1} \le p^{(a_{\max}+1)eM}$, taking logarithms gives $v_p(f_0) \ge a_{\max} \ge \frac{\log d}{eM\log p} - 1$. For the index sum, put $q := p^{eM} \ge 2^3 = 8$ (as $p \ge 2, s \ge 2 \Rightarrow e \ge 3, M \ge 1$), and write $\log_q d = K + t$ with $K = \lfloor \log_q d\rfloor \in \mathbb Z_{\ge 0}$ and $t \in [0, 1)$. If $K = 0$, then $\log_q d < 1 < \frac{q}{q-1}$, so the lower bound is $0$. If $K \ge 1$, then $N_m \le q^m$ for $1 \le m \le K$ gives
$$\frac{1}{d}\sum_{m=1}^{\infty}(d - N_m) \ge \frac{1}{d}\sum_{m=1}^K (d - q^m) = K - \frac{q^{K+1}-q}{d(q-1)} > K - \frac{q^{K+1}}{q^{K+t}(q-1)} = (K + t) - \left(t + \frac{q^{1-t}}{q-1}\right).$$
On $t \in [0, 1]$, $g(t) := t + \frac{q^{1-t}}{q-1}$ satisfies $g''(t) = \frac{(\log q)^2 q^{1-t}}{q-1} > 0$ (strictly convex), so $\max_{t \in [0,1]} g(t) = \max(g(0), g(1)) = \frac{q}{q-1} \le \frac{8}{7}$. Multiplying by $\log p$ and summing over $p \in \mathcal S$ gives (3). $\square$

### Theorem 6.4 (Sharpness via the Ultrametric Tree Order $\mathcal O_{\rm tree}$)
Let $p$ split completely in $F$ of degree $d = q^h$ where $q = p^r$ ($r \ge 1, h \ge 1$). Index the $d$ split places by $w = (w_0,\dots,w_{h-1}) \in \{0,\dots,q-1\}^h$ and define the subring
$$E_{\rm tree} := \Big\{(x_w) \in (\mathbb Z/p^h\mathbb Z)^d : x_w \equiv x_{w'} \pmod{p^m} \text{ whenever } (w_0,\dots,w_{m-1}) = (w'_0,\dots,w'_{m-1}),\ \forall\, 1 \le m \le h\Big\},$$
and $\mathcal O_{\rm tree} := \Phi_h^{-1}(E_{\rm tree}) \subseteq \mathcal O_F$. Then:
1. $\mathcal O_{\rm tree}$ is an order with exact conductor $\mathfrak f(\mathcal O_{\rm tree}) = p^{h-1}\mathcal O_F$ ($f_0 = p^{h-1}$).
2. $\dim_{\mathbb F_p} K_m = N_m(\mathcal O_{\rm tree}, p) = q^m$ for all $1 \le m \le h$, so
   $$v_p([\mathcal O_F : \mathcal O_{\rm tree}]) = \sum_{m=1}^{h-1}(d - q^m) = (h - 1)d - \frac{d - q}{q - 1},$$
   attaining **exact equality** in Theorem 6.3(1)–(2).
3. **Genuine evasion of the pure-$\mathcal O$ next-digit pigeonhole test when $r = eM$:** Writing $w_m = \sum_{t=1}^r w_{m,t} p^{t-1}$ ($w_{m,t} \in \{0,\dots,p-1\}$), the $r$ elements $g_1, \dots, g_r \in \mathcal O_{\rm tree}$ defined by $\sigma_w^{(h)}(g_t) \equiv \sum_{m=0}^{h-1} w_{m,t} p^m \pmod{p^h}$ lie in $\mathcal O_{\rm tree}$ and separate **every** distinct pair $(w, w')$ at its exact separation precision $p^{a_{\mathcal O_{\rm tree}}(w,w')+1}$. Thus an initial alphabet of $M$ masks in $\mathrm{UT}_{s+1}(\mathcal O_{\rm tree})$ packed with $g_1,\dots,g_{eM}$ has **zero** colliding pairs $(w, w')$ modulo $p^{a(w,w')+1}$.

*Proof.*
(1) $E_{\rm tree}$ contains $(1,\dots,1)$ and is closed under componentwise addition and multiplication since $x_w \equiv x_{w'}$ and $y_w \equiv y_{w'} \pmod{p^m}$ imply $x_w y_w \equiv x_{w'} y_{w'} \pmod{p^m}$; hence $\mathcal O_{\rm tree}$ is an order. Clearly $p^{h-1}\mathcal O_F \subseteq \mathcal O_{\rm tree}$ (all $m \le h-1$ conditions hold trivially, and $m = h$ is vacuous). Conversely, if $x \in \mathfrak f(\mathcal O_{\rm tree})$, multiplying by the CRT lift of the basis idempotent $e_w$ puts $x_w e_w \in E_{\rm tree}$; comparing $w$ with $w'$ differing only in $w_{h-1}$ forces $x_w \equiv 0 \pmod{p^{h-1}}$ for all $w$, so $\mathfrak f(\mathcal O_{\rm tree}) = p^{h-1}\mathcal O_F$.
(2) For $1 \le m \le h$, an element $x = p^{m-1}y \in E_{\rm tree} \cap p^{m-1}(\mathbb Z/p^h\mathbb Z)^d$ satisfies the condition at $m$ iff $y_w \equiv y_{w'} \pmod p$ whenever $(w_0,\dots,w_{m-1}) = (w'_0,\dots,w'_{m-1})$. Any function $y^{(0)}(w_0,\dots,w_{m-1}) \in \{0,\dots,p-1\}$ lifts to $y_w := y^{(0)}(w_0,\dots,w_{m-1})$ constant in $(w_m,\dots,w_{h-1})$, which automatically satisfies all conditions $j > m$. Hence $\dim_{\mathbb F_p} K_m = q^m = N_m$, giving $v_p([\mathcal O_F:\mathcal O_{\rm tree}]) = \sum_{m=1}^{h-1}(d - q^m)$.
(3) If $(w_0,\dots,w_{m-1}) = (w'_0,\dots,w'_{m-1})$, the first $m$ summands of $\sigma_w^{(h)}(g_t)$ and $\sigma_{w'}^{(h)}(g_t)$ agree, so $g_t \in \mathcal O_{\rm tree}$. For $w \ne w'$ with first differing coordinate $a = \min\{m : w_m \ne w'_m\}$, pick $t$ with $w_{a,t} \ne w'_{a,t}$; then $\sigma_w^{(a+1)}(g_t) - \sigma_{w'}^{(a+1)}(g_t) \equiv (w_{a,t} - w'_{a,t})p^a \not\equiv 0 \pmod{p^{a+1}}$, proving $a_{\mathcal O_{\rm tree}}(w,w') = a$ and that no pair agrees on $\{g_1,\dots,g_r\}$ modulo $p^{a(w,w')+1}$. $\square$

*(Constructive verification in `studies/Order/Order.py`, Suites 3B and 4: explicit $\mathbb Z$-bases of $\mathcal O_{\rm tree}$ are constructed in the quartic field $\mathbb Q(\sqrt{17},\sqrt{41})$ at $p=2, q=2, h=2, d=4$ with $I = 4, f_0 = 2$ and in the octic field $\mathbb Q(\sqrt{17},\sqrt{41},\sqrt{73})$ at $p=2, q=2, h=3, d=8$ with $I = 1024, f_0 = 4$, together with explicit single separating elements $g_1 \in \mathcal O_{\rm tree}$ separating all $6$ and all $28$ embedding pairs at $2^{a(r,t)+1}$ respectively.)*

---

## 7. Global Multi-Prime Cost Analysis: Controlled Descent vs $S$-Split Blowup

Does the universal evasion cost of Theorem 6.3(3) stay inside the `rounds/080/Lattice.md:7` field-cost budget $C = 1 + \delta_F + \log^2(2d)$, or can it exceed $C$? We resolve both regimes sharply.

### Proposition 7.0 (Single-prime regime: controlled hybrid descent fits inside $C$)
In the multiquadratic family of `rounds/080/Split.md:37` ($p$ an odd prime, $r = \lceil(\log p)^2\rceil$, $d = 2^r$, one guaranteed completely split prime $p$), Theorem 6.3(3) at $\mathcal S = \{p\}$ gives only $\log f_0(\mathcal O) \ge \frac{\log d}{eM} - \log p = \Theta(\log d)$, whereas $C = 1 + \delta_F + \log^2(2d) \ge \log^2(2d) = \Theta((\log p)^4) \gg \log f_0$. This confirms `rounds/080/Split.md:59`: a single split prime does not force $\log f_0$ above $C$, so hybrid descent $\mathcal O_{F,(p)} \to \mathcal O_f$ with $f = p^{\lceil \log d / (eM\log p)\rceil}$ has cost $C_f = C + O(\log d) = O(C)$.

### Theorem 7.1 (Multi-prime global obstruction: superlinear cost blowup over $S$-split class field towers)
*Conditional on the classical Golod–Shafarevich (Vinberg 1965) and Shafarevich $2$-tower theorems:* For any fixed $s \ge 2$ and $M \ge 1$ ($e = s(s+1)/2$), there exists an explicit infinite sequence of number fields $F_N/\mathbb Q$ ($N \to \infty$) with degrees $d_N \to \infty$ and finite sets $S_N$ of $N$ rational primes splitting completely in $F_N$ such that:
1. $C(F_N) = 1 + \delta_{F_N} + \log^2(2d_N) = O(N\log N)$;
2. Any suborder $\mathcal O \subset \mathcal O_{F_N}$ evading the next-digit `Split.md` obstruction (Theorem 6.2) simultaneously at all $p \in S_N$ (with $p$-integral paths) must satisfy
   $$\log f_0(\mathcal O) \ge \frac{1}{d_N}\log[\mathcal O_{F_N}:\mathcal O] = \Omega\!\left(\frac{N^{3/2}(\log N)^{1/2}}{eM}\right) = \Omega\!\left(\frac{C(F_N)^{3/2}}{eM\log C(F_N)}\right) \gg C(F_N).$$
   In particular, by Theorem 3.1(2) and Theorem 3.3, BOTH the minimal possible basis condition number $\log\kappa_2(B_{\mathcal O}) \ge \frac{1}{d_N-1}\log[\mathcal O_{F_N}:\mathcal O] + \frac{d_N}{2(d_N-1)}\delta_{F_N} - O(\log d_N)$ and the rational conductor cost $\log f_0(\mathcal O)$ exceed $C(F_N)$ by an unbounded factor $\Omega(\sqrt{C(F_N)}/(eM\log C(F_N))) \to \infty$.

*Proof.*
Let $S_N = \{p_1, \dots, p_N\}$ be the first $N$ rational primes ($p_1 = 2$, $p_N = \Theta(N\log N)$ by Chebyshev's elementary prime bounds). Set $t_0 := N + \lceil 4\sqrt N\rceil + 12$ and let $q_1 < \dots < q_{t_0}$ be the first $t_0$ primes exceeding $p_N$; put $D_0 := \prod_{i=1}^{t_0} q_i$. By Chebyshev's bounds, $q_{t_0} = O(N\log N)$ and $\log D_0 = O(N\log N)$.

**Step 1 (Elementary CRT construction of the $S_N$-split base $K_N$).** By the Chinese Remainder Theorem (noting $\gcd(D_0, 8\prod_{i=2}^N p_i) = 1$), choose the unique integer $m \in [1,\, 8 D_0 \prod_{i=2}^N p_i]$ satisfying
$$-D_0 m \equiv 1 \pmod 8, \qquad -D_0 m \equiv 1 \pmod{p_i} \ \ (2 \le i \le N), \qquad m \equiv 1 \pmod{q_j} \ \ (1 \le j \le t_0).$$
Write $m = m_{\rm sf} b^2$ with $m_{\rm sf} \ge 1$ squarefree and $b \ge 1$. Since $\gcd(m, 2 D_0\prod_{i=2}^N p_i) = 1$, $D := D_0 m_{\rm sf}$ is squarefree with $t \ge t_0$ distinct odd prime factors (containing $q_1, \dots, q_{t_0}$). Because $b$ is odd and coprime to every $p_i$, $b^2 \equiv 1 \pmod 8$ and $\left(\frac{b^2}{p_i}\right) = +1$, whence $-D \equiv 1 \pmod 8$ and $\left(\frac{-D}{p_i}\right) = +1$ for all $2 \le i \le N$. Thus every prime $p \in S_N$ splits completely in $K_N := \mathbb Q(\sqrt{-D})$, and $|\operatorname{disc}(K_N)| = D \le D_0 m \le 8 D_0^2 \prod_{i=2}^N p_i$, giving
$$\delta_{K_N} = \frac{1}{2}\log D \le \frac{1}{2}\left(\log 8 + 2\log D_0 + \sum_{i=2}^N \log p_i\right) = O(N\log N).$$

**Step 2 (Infinite unramified $S_N$-split $2$-tower via Golod–Shafarevich / Shafarevich).** Let $G_\emptyset$ be the Galois group of the maximal unramified $2$-extension of $K_N$, and let $G = G_\emptyset / \langle\!\langle \operatorname{Frob}_{\mathfrak p} : \mathfrak p \mid p \in S_N\rangle\!\rangle$ be the Galois group of the maximal unramified $2$-extension of $K_N$ in which every prime above $S_N$ splits completely. By Gauss genus theory, $d_2(G_\emptyset) = d_2(\mathrm{Cl}_2(K_N)) = t - 1$. By Shafarevich's inequality for the imaginary quadratic field $K_N$ ($r_1 = 0, r_2 = 1$), $r_2(G_\emptyset) \le d_2(G_\emptyset) + 1$. Since each $p \in S_N$ splits into conjugate primes $\mathfrak p, \bar{\mathfrak p}$ with $[\bar{\mathfrak p}] = [\mathfrak p]^{-1} \equiv [\mathfrak p] \pmod{2\mathrm{Cl}_2(K_N)}$, the $2N$ Frobenius elements span a subspace of $G_\emptyset^{\rm ab}/2G_\emptyset^{\rm ab}$ of dimension $a \le N$. By Burnside's basis theorem, eliminating $a$ redundant generators from a minimal presentation of $G_\emptyset$ yields a minimal presentation of $G$ with
$$d_2(G) = d_2(G_\emptyset) - a \ge t - 1 - N \ge 4\sqrt N + 11, \qquad r_2(G) \le r_2(G_\emptyset) + 2N - a \le d_2(G) + 2N + 1.$$
Checking the Vinberg/Golod–Shafarevich criterion $d_2(G)^2/4 \ge r_2(G)$: $(d_2(G) - 2)^2 \ge (4\sqrt N + 9)^2 = 16N + 72\sqrt N + 81 > 8N + 8$ for every $N \ge 1$, so $d_2(G)^2/4 > d_2(G) + 2N + 1 \ge r_2(G)$. Therefore $G$ is an infinite pro-$2$ group.

**Step 3 (Balancing degree $d_N$ against $\delta_{K_N}$).** Because every finite $2$-group is nilpotent and admits normal subgroups of every $2$-power index, for every $N$ there exists a subextension $F_N/K_N$ in this unramified $S_N$-split $2$-tower of exact degree $[F_N : \mathbb Q] = d_N = 2 \cdot 2^{\lceil\sqrt{N\log N}\rceil}$, so $\log d_N = \Theta(\sqrt{N\log N})$. Because $F_N/K_N$ is unramified everywhere, $\delta_{F_N} = \delta_{K_N} = O(N\log N)$, and hence
$$C(F_N) = 1 + \delta_{F_N} + \log^2(2d_N) = O(N\log N) + O(N\log N) = O(N\log N).$$
Meanwhile, $\log p_N = \log N + \log\log N + O(1) = o(\log d_N)$, so for all large $N$ and every $p \in S_N$ we have $\frac{\log d_N}{eM} - \frac{8}{7}\log p \ge \frac{\log d_N}{2eM}$. Applying Theorem 6.3(3) over $\mathcal S = S_N$ yields
$$\log f_0(\mathcal O) \ge \frac{1}{d_N}\log[\mathcal O_{F_N}:\mathcal O] \ge \frac{N \log d_N}{2eM} = \Omega\!\left(\frac{N^{3/2}(\log N)^{1/2}}{eM}\right) = \Omega\!\left(\frac{C(F_N)^{3/2}}{eM\log C(F_N)}\right). \quad \square$$

*(Exact integer/Fraction verification in `studies/Order/Order.py`, Suite 7B: for $eM = 3$, taking the exact integer parameters $t_0 = N + 4\lfloor\sqrt N\rfloor + 12$ — for which the Golod–Shafarevich inequality $(4\lfloor\sqrt N\rfloor + 9)^2 > 8N + 8$ holds strictly for all $N \ge 1$ — and $k_{\rm deg} = \lfloor\sqrt{\delta_{\rm ub,bits}}\rfloor$ ($d_N = 2^{k_{\rm deg}}$) with sound upper bound $C_{\rm ub} = 2 + \delta_{\rm ub,bits} + (k_{\rm deg} + 1)^2$ via $1 < 2\ln 2$, using exact bit-length upper bounds on $C(F_N)/\ln 2$ and lower bounds on $\sum_{p \in S_N}\max(0, \frac{\log d_N}{eM} - \frac{8}{7}\log p)/\ln 2$ with zero floats, the certified ratio grows strictly from $2978/42861$ ($N=50$) to $1195352/977109 > 1$ ($N=2000$) and $1853248/1032633 > 7/4$ ($N=4000$)).*

---

## 8. Scope Boundaries, Anti-Circularity Audit, and Computational Witness

### 8.1 Exact Scope Boundaries (What This Analysis Does and Does Not Exclude)
Consistent with `rounds/080/Split.md:3, 41-45, 60`, the next-digit obstruction in Theorems 5.1, 5.3, 6.2, 6.3, and 7.1 applies strictly to paths of **$p$-integral Hermite line moves with unit-separated consecutive integer nodes $j \in \{0,\dots,m-1\}$** and permutation matchings ending in a uniform coordinate box $\mu_{L,\mathcal O}$. It explicitly does **not** exclude:
1. **$p$-localized / non-integral shifts** ($v_p(t) < 0$): taking $v = p$, $t = 1/p$, $G = I + p^a E_{01}$, $s = 2$ converts $0$ bad inputs into $m$ bad outputs modulo $p^{a+1}$ (`rounds/080/Split.md:43`; verified in `studies/Order/Order.py`, NC3). A single denominator $p^{-1}$ defeats next-digit revival at any height $a$, at the cost of charging finite-place height at $p$ and excluding $p$ from simulation primes.
2. **Non-unit-separated node sets** (e.g. $j \in \{0, p, 2p, \dots\}$): modulo $p^{a+1}$ ($a \ge 1$), $H(j) = p^a j$ vanishes at $j = 0$ and $j = p$ without vanishing at $j = 1$ (`rounds/080/Split.md:60`; verified in NC4).
3. **Direct low-rank linear transport without line decomposition**, or **fixed-variable evaluated polynomial boxes** (`brox/6f2e1535/research/independent/56-polynomial-masks.md:51-75`; `rounds/080/Split.md:44`), where the terminal box need not be a full-rank coordinate box in an order.
4. **$\ell$-adic escalation at simulation primes $\ell$:** Because simulation primes satisfy $\log\ell \ge e^{-400X_0}H$ (`brox/8eafcc4e/research/independent/55-uniform-obstruction.md:216, 323`), either $\ell \nmid f_0$ (so $\mathcal O_{(\ell)} = \mathcal O_{F,(\ell)}$ locally and no new phenomenon occurs) or $\ell \mid f_0$ (which breaks congruence surjectivity and exact division $\bmod \ell^s, \ell^{b_{\rm sim}}$ by Theorem 4.1).

### 8.2 Anti-Circularity and Finite-Sample Audit
- **No target inequality assumed:** Neither the Vojta/Bombieri–Lang height inequality (`brox/8eafcc4e/research/independent/55-uniform-obstruction.md:26, 33`) nor IR54's Theorem IR54.1 (`brox/6f2e1535/research/independent/56-polynomial-masks.md:15-21`) is used anywhere in §§2–7. All proofs rely solely on exact ring/lattice algebra, `MaskBox.contactUnit` (`formal/MaskBox.lean:56-62`), Minkowski/operator bounds (`rounds/078/Basis.md:5`), and (in Theorem 7.1 only) the classical Golod–Shafarevich / Shafarevich $2$-tower theorems.
- **No inference from finite samples:** Every general theorem (§§2–7) is proved symbolically for arbitrary $d, p, \ell, f, \mathcal O, m, s, M$. The script `studies/Order/Order.py` serves strictly as an exact finite arithmetic witness, concrete counterexample verifier, and negative-control suite.

### 8.3 Summary of Exact Verification in `studies/Order/Order.py`

| Suite / Control | Scope Verified | Exact Outcome |
|---|---|---|
| Suite 1 (Quadratic) | $\mathbb Q(\sqrt 6)$ ($p=5$), $\mathbb Q(\sqrt 5)$ ($p=11$), $\mathbb Q(i)$, $\mathbb Q(\sqrt 2)$; $f \in \{1,5,11,15,22,25,121,125\}$; conductor, index, sharp $f^w$ products, exact $\kappa_2^2$ equality, terminal fiber bounds, congruences | 271 checks passed |
| Suite 2 (Cubic) | $\mathbb Q[x]/(x^3-4x+5)$ ($\operatorname{disc}=-419$, $p=5$); 6 orders ($\mathcal O_F, \mathcal O_5, \mathcal O_{25}, \mathcal O_{15}, \mathcal O_{\rm part}, \mathcal O_{\rm mono}$); $\mathfrak f \supsetneq f_0\mathcal O_F$ on $\mathcal O_{\rm part}$; $a_{\max}=1<2=v_5(f_0)$ and $\dim K_2 = 2 < 3 = N_2$ on $\mathcal O_{\rm mono}$ | 318 checks passed |
| Suite 3 (Quartic + Tree) | $\mathbb Q(\sqrt{17},\sqrt{41})$ ($d=4, p=2$); Theorem 5.1 image counts across $a, a_{\rm in} \in [0,4]$; explicit $\mathcal O_{\rm tree}$ ($I=4, f_0=2$) + single element $g_1$ separating all 6 pairs at $2^{a(r,t)+1}$ | 48 checks passed |
| Suite 4 (Octic Depth-3 Tree) | $\mathbb Q(\sqrt{17},\sqrt{41},\sqrt{73})$ ($d=8, p=2$); explicit depth-3 $\mathcal O_{\rm tree}^{(3)}$ ($I=1024, f_0=4$) + single element $g_1$ separating all 28 pairs vs $\mathcal O_4$ forcing $\ge 12$ collisions | 45 checks passed |
| Suite 5 (Line Recurrences) | Direct matrix verification of `Split.md:27` mod $p^{a+1}$; exact attainment of `(m-ceil(m/p))y = mx` at $s=3$; exhaustive check of Theorem 5.3 pure-$\mathcal O_f$ bound | 78,132 checks passed |
| Suite 6 (Division / Repair / $\tau=f$) | Exact coordinate division in $\mathcal O_5$ at $\ell=7$; base-$b$ digit words in $\mathcal O_5$; central multiplier $\tau = f$ and congruence $f y_\ell \equiv f y_* \pmod{\ell^s\mathcal O_f}$ even when $\ell \mid f$ | 1,163 checks passed |
| Suite 7 (Index Sum & GS CRT) | Exact `Fraction` check of Theorem 6.3(2) index sum; CRT base $K_N$ + GS inequality $(d_2-2)^2 > 8N+8$; exact bit-length ratio $2978/42861$ at $N=50$, $1195352/977109 > 1$ at $N=2000$, and $1853248/1032633 > 7/4$ at $N=4000$ | 122 checks passed |
| **NC1** (Non-closed scaling) | Cubic $\mathbb Z + \mathbb Z\alpha + 5\mathbb Z\alpha^2$: $\alpha^2$ has coordinate $1/5$ | Rejected as expected |
| **NC2** (Collapse mod $p^a$) | $\mathcal O_{25}$ in $\mathbb Q(\sqrt 6)$ at $p=5$: `bad_mod_25 = 0 < 500 <= bad_mod_125 = 500` | Rejected as expected |
| **NC3** (Non-integral shift) | $s=2, G = I + p^a E_{01}, v=p, t=1/p$: $x=0 \to y=m$ violates line bound mod $p^{a+1}$ | Rejected as expected |
| **NC4** (Non-unit nodes) | $j \in \{0, p\}$ mod $p^{a+1}$: $p^a j \equiv 0$ at $0, p$ yet $p^a\cdot 1 \not\equiv 0$ | Rejected as expected |
| **NC5** (Division/surj $\ell \mid f$) | Cubic $\mathcal O_{25}$ at $\ell=5$: $25\alpha/5 \notin \mathcal O_{25}$ (coord $1/5$); $|\operatorname{coker}(\pi_2)| = |\operatorname{coker}(\pi_5)| = 5^4$ | Rejected as expected |
| **NC6** (Cross-shift vs Thm 5.3) | $s=3, p=2, a=1, m=4, \tau(t)=0, \sigma(t)=1$: violates tight bound ($8 > 4$), obeys general bound ($8 \le 8$) | Rejected as expected |
