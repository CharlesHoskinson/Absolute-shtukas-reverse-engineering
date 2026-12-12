# Level-One Homogeneous Minimum on Nonreciprocal Quadratic Points, Structural Obstructions, Reverse IR65–IR64 Separation, and `Gap.md` Calibration

**Primary targets:** `rounds/094/Extraction.md:1-35`, `rounds/095/Gap.md:1-27`, `rounds/091/Separation.md:1-26`, `rounds/092/Barrier.md:1-32`, `brox/472f66f8/research/independent/67-qwitt-planes.md:251-340` (IR65 §9), `brox/2369d9ad/research/independent/66-qwitt-rank.md:183-225` (IR64 §5).

---

## Main claim

We attack the level-one homogeneous (rational-order) minimum $\lambda_1(x)$ of `rounds/094/Extraction.md:3-35` on genuine nonreciprocal quadratic points $x \in \mathbb{P}^1(F)\setminus\{0,1,\infty\}$, test whether an explicit infinite family refutes uniform sublinear signed cost $L(x) \le \varepsilon h(x) + O_\varepsilon(1)$, separate the IR65 homogeneous minimum cleanly from the IR64 ordinary scalar-extension minimum (`rounds/091/Separation.md:1-26`, `rounds/092/Barrier.md:1-32`), and calibrate the exact scope and failure modes of `rounds/095/Gap.md:1-27`.

1. **Honest negative result on unconditional refutation (`experiment` + `local conditional deduction`):** We found **no** unconditional infinite nonreciprocal quadratic family proving a linear lower bound $L(x) \ge c \cdot h(x) - O(1)$ with $c > 0$. Unlike the ordinary IR64 problem—which `rounds/092/Barrier.md:25-30` unconditionally refutes via $L \ge \frac{1}{9}h + \frac{1}{2}\log\rho - O(1)$—the level-one IR65 homogeneous minimum resists every naive polynomial and smooth-parameter construction for four precise structural reasons **(O1)–(O4)**.
2. **Exact zero-error Minkowski ceiling identity (`local conditional deduction`):** For every quadratic point with primitive minimal polynomial $V X^2 + B X + U = 0$ ($V > 0$, $W = V + B + U \neq 0$, $\Delta_{\mathrm{poly}} = B^2 - 4UV = \mathfrak{f}_{\mathrm{eq}}^2 \Delta$), the weighted-Minkowski upper bound of IR65 Theorem 3 (`brox/472f66f8/research/independent/67-qwitt-planes.md:278-283,299-306`) simplifies with zero approximation error to
   $$h - R - \delta \le L(x) \le h - R - \frac{1}{2}\delta = \underbrace{\frac{1}{2}\log\left(\frac{w_1 w_2}{|\sigma_1(x) - \sigma_2(x)|}\right)}_{\mathcal{A}(x)} + \underbrace{\frac{1}{2}\log \mathfrak{f}_{\mathrm{eq}}}_{\mathcal{F}(x)} - R$$
   (minus $\frac{1}{4}\log 3$ on the right when $\Delta < 0$), where $w_\sigma = \max(1, |\sigma(x)|)$.
3. **Four structural obstructions explaining why $L(x)$ stays negative even past the Minkowski ceiling (`local conditional deduction` + `experiment`):**
   - **(O1) Degree-2 marked Belyi / power pullback:** All six degree-2 marked Belyi loci reduce uniform sublinear $L(x)$ directly to rational $abc$ (`rounds/094/Power.md:25-32`, `rounds/094/Belyi.md:33-37`, `rounds/091/Equivalence.md:1-42`).
   - **(O2) Riemann–Hurwitz ceiling genus threshold (with $m_\infty$ shift):** On a 1-parameter hyperelliptic family $C_Y: y^2 = D_0(s)$ of genus $g$ with $d_0 = \deg D_0 \in \{2g+1, 2g+2\}$ and $m_\infty \in \{0, 1, 2\}$ points of $x^{-1}(\{0,1,\infty\})$ lying above $s = \infty$, Riemann–Hurwitz for the degree-$D$ map $x : C_Y \to \mathbb{P}^1$ gives $h - R - \frac{1}{2}\delta = \frac{g - 3 + m_\infty - \Delta_{\mathrm{extra}}}{2}\log|s| + O(1)$ (for $d_0 = 2g+2$, generic squarefree $s$; $+\frac{1}{4}\log|s|$ if $d_0 = 2g+1$). Thus $m_\infty = 0$ forces $g \ge 4 + \Delta_{\mathrm{extra}}$, whereas marking both infinite sheets ($m_\infty = 2$) lowers the threshold to $g \ge 2 + \Delta_{\mathrm{extra}}$—explicitly realized by the genus-$2$ non-Belyi family $V = 1, U = s^8, W = (s+1)^8$ ($h - R - \frac{1}{2}\delta \ge \frac{1}{2}\log s - O(1)$ for every $s \ge 12$), which nevertheless still drops back to $L(x) < 0$ at generic squarefree $(s, s+1)$ ($s \in \{14, 22, 29\}$).
   - **(O3) Equation-order short-vector cancellation:** Even explicit non-Belyi infinite families that **strictly breach the Minkowski ceiling** $h - R - \frac{1}{2}\delta \ge c\cdot h - O(1) \to +\infty$ while remaining Vojta-safe ($h - R - \delta < 0$)—**Family I** (real: $V=t^3, U=(t+1)^3, W=1$), **Family II** (imaginary: $V=t^4, U=4t^2, W=(t-1)^4$), and the genus-$2$ generic-ceiling family $V=1, U=s^8, W=(s+1)^8$—still satisfy $L(x) < 0$ generically because an algebraically built-in short vector in $\mathfrak{v}\Gamma^*$ cancels $|x - \bar{x}|$: in Family I via $z_1 = \frac{\sqrt{D_0}-(t+3)}{2}$ ($N(z_1)=-2t(t+1)$) giving $L(x) \to -\log 3$ on squarefree $t+1$ ($t=2^n$), and in Family II via $M_0 = 4t^2 + 4t - 2$ giving $L(x) \to -\log 4$ on $f_{\mathrm{eq}} = 1$. Feeding `rounds/092/Barrier.md:7-11`'s $t = G^3$ into Family I illustrates the finite-sample trap starkly: $s = 1, 3$ give $L = +1.5089, +3.0819 > 0$, but $s = 5, 7, 9$ drop back to $L = -0.6355, -1.6617, -1.2185 < 0$ once $\operatorname{rad}(G) > 12s^2 + 1$.
   - **(O4) Exact Vojta-safe positive-cost mechanism:** Strictly positive $L(x) > 0$ under $h - R - \delta < 0$ occurs precisely when a large **unmarked** equation-order conductor $\mathfrak{f}_{\mathrm{eq}}$ (primes not dividing $UVW$) boosts $\mathcal{F}(x)$ and scales $\mathfrak{d}_F^{-1} = \frac{f_0}{\sqrt{D_0}}\mathcal{O}_F$, paired with class-group minimum $M_0([\Gamma\mathfrak{v}^{-1}])$ (imaginary) or real unit/regulator imbalance (real). We certify **7** concrete Vojta-safe positive-$L(x)$ witnesses (`W1`–`W7`) in exact arithmetic.
4. **Exact reverse separation $L_{\mathrm{IR65}} - L_{\mathrm{IR64},1} = \frac{1}{2}\log(u/2) \to +\infty$ (`local conditional deduction` + `experiment`):** While `rounds/091/Separation.md:11-26` proved that IR65 can beat IR64 by $\frac{1}{2}\log n \to +\infty$ on reciprocal points, we prove the **exact opposite separation** on two nonreciprocal imaginary quadratic families—**Family A** ($D = 4u^3 - 1$, **36** verified points) and **Family B** inside `rounds/095/Gap.md`'s **own** quadratic field ($D = 4u^2 - 1$, **32** verified points)—where $\Gamma$ is principal ($M_0^{\mathrm{IR64}} = 1$) while $[\Gamma\mathfrak{v}^{-1}]$ has exact minimum norm $u$ ($M_0^{\mathrm{IR65}} = u$), yielding exact ratio $\lambda_1^{\mathrm{hom}}(x)^2 / \lambda_1^{\mathrm{IR64},1}(x)^2 = u/2 \to +\infty$. Together with our real quadratic **sign-flip witness** `W4` ($(V,U,W)=(729,384,1)$, $\Delta=73$), where $L_{\mathrm{IR64},1} \le -0.2946 < 0 < +0.3433 = L_{\mathrm{IR65}}$, this proves neither IR65 nor IR64 dominates the other on nonreciprocal quadratic points.
5. **Calibration and perturbation limits of `rounds/095/Gap.md` (`Brox reconstruction` + `experiment`):** We verify all **1,259** triples ($t \le 10000$, matching `rounds/095/check.txt:1`), full 2D HNF + exact Gauss reduction on all **126** triples with $t \le 1000$, exact biquadratic algebra for $E = \mathbb{Q}(\sqrt{t-1},\sqrt{-t-1})$ and $\beta = (\sqrt{t-1}+\sqrt{-t-1})/2$, and even Hom-line tensor cancellation. We show three sharp limitations: (i) $x = \sqrt{-D}$ lies on the trace-zero Belyi locus (`rounds/094/Power.md:30`), forcing $L(x) < 0$ and $\mathcal{A}+\mathcal{F}-R = -\frac{1}{2}\log(4u\sqrt{D}) < -h - \frac{1}{2}\log 2 < 0$ (with $\mathfrak{f}_{\mathrm{eq}} = 2$, $\mathcal{F}(x) = \frac{1}{2}\log 2$); (ii) perturbing $t \equiv 2 \pmod 4$ to $t \equiv 0 \pmod 4$ (**16** squarefree instances, $t < 100$) breaks unramifiedness at $2$ ($2$ splits instead of inert), reduces $M_0 < t/2$ everywhere, and collapses $M_0 = 1$ on all three squarefree powers of $2$ ($t = 4, 16, 32$); (iii) shifts $x = m + \sqrt{-D}$ (**15** checks) break trace-zero reciprocity, keep $L(x) < 0$, and collapse $M_0$ from $7$ to $1$ at $t=14, m \in \{3, 7\}$.

All computational assertions are verified in pure Python standard library with **zero floats** (`0` float literals, `0` `float()` calls, **179** static `assert` statements, **9 / 9** mutated negative controls caught with all setups strictly outside `try`) by `studies/Minimum/Minimum.py`.

---

## 1. Exact Quadratic Formulation of `Extraction.md` and Separation from IR64

### 1.1 Exact dictionary for `rounds/094/Extraction.md` (`Brox reconstruction` + `local conditional deduction`)

In `rounds/094/Extraction.md:3-9`, for a number field $F$ of degree $d = [F:\mathbb{Q}]$, Hermitian line $C$ over $\mathcal{O}_F$, reduced mark ideal $\Gamma \subseteq \mathcal{O}_F$, and ordinary trace dual $I = \Gamma^* = \Gamma^{-1}\mathfrak{d}_F^{-1}$ (using the unnormalized field trace as in `rounds/092/Dual.txt:25-36` and `brox/472f66f8/research/independent/67-qwitt-planes.md:253,289`), the level-one homogeneous minimum is
$$\lambda_1(C, I) := \min_{\substack{\phi \in \operatorname{Hom}_{\mathcal{O}_F}(C, \Gamma^*) \\ \phi \neq 0}} \max_{\sigma : F \hookrightarrow \mathbb{C}} \|\phi\|_\sigma.$$
By `rounds/094/Extraction.md:5-9,25-27` (extracted from `brox/472f66f8/research/independent/67-qwitt-planes.md:253-289`, IR65 §9), every nonzero rational-order-linear homogeneous comparison at arbitrary level $N \ge 1$ and weight $b \ge 1$ satisfies
$$L \ge \log \lambda_b(C, I) \ge \log \lambda_1(C, I) =: L(x),$$
with equality attained at level $1$, weight $1$ (using a divisor-minimal active conductor $m \mid N$, `rounds/094/Extraction.md:11-23`, `rounds/094/Status.md:5`). Thus uniform sublinear signed cost across all levels and weights for the three-marked line $(\mathbb{P}^1, \{0,1,\infty\})$ is **equivalent** to uniform sublinear growth of $L(x) = \log \lambda_1(x)$ (`rounds/094/Extraction.md:29-35`).

Specialize to a quadratic point $x \in \mathbb{P}^1(F)\setminus\{0,1,\infty\}$ ($d = 2$) with primitive minimal polynomial
$$P_x(X) = V X^2 + B X + U = 0, \qquad V > 0,\quad \gcd(V, B, U) = 1,\quad U \neq 0,\quad W := V + B + U \neq 0.$$
Let $\Delta_{\mathrm{poly}} := B^2 - 4UV = \mathfrak{f}_{\mathrm{eq}}^2 \Delta$, where $\Delta$ is the fundamental discriminant of $F = \mathbb{Q}(\sqrt{\Delta_{\mathrm{poly}}})$ and $\mathfrak{f}_{\mathrm{eq}} \ge 1$ is the equation-order conductor. Write the principal fractional ideals in coprime integral form as
$$(x) = \frac{\mathfrak{u}}{\mathfrak{v}}, \qquad (1 - x) = \frac{P}{\mathfrak{v}}, \qquad \gcd(\mathfrak{u}, \mathfrak{v}) = \gcd(P, \mathfrak{v}) = \gcd(\mathfrak{u}, P) = (1).$$
Because $P_x$ is primitive over $\mathbb{Z}$, Gauss's lemma for Dedekind domains gives exact norms
$$N(\mathfrak{v}) = V, \qquad N(\mathfrak{u}) = |U|, \qquad N(P) = |W| = |V + B + U|.$$
The reduced mark ideal is $\Gamma = \operatorname{rad}(\mathfrak{u}\mathfrak{v}P)$, and the moving Hermitian line $C = C^+ = \mathcal{O}_F \cdot X + \mathcal{O}_F \cdot Y$ pulled back along $[x:1]$ (`rounds/094/Extraction.md:3`, `rounds/095/Gap.md:9`, `brox/472f66f8/research/independent/67-qwitt-planes.md:338`) has:
- **In frame $Y$:** $Y([x:1]) = 1$ has zero divisor $\mathfrak{v}$ and archimedean norm $\|Y\|_\sigma = w_\sigma^{-1}$, where $w_\sigma := \max(1, |\sigma(x)|)$. Integral maps $C \to \Gamma^*$ correspond bijectively to elements $\alpha = \phi(Y) \in \mathfrak{v}\Gamma^*$, with local norm $\|\phi\|_\sigma = w_\sigma |\sigma(\alpha)|$.
- **In frame $f = X - Y$ (`rounds/095/Gap.md:9`):** $f([x:1]) = x - 1$ has zero divisor $P = \mathfrak{v}(x-1)$ and local norm $\|f\|_\sigma = |\sigma(x-1)| / w_\sigma$. Allowable images $\beta = \phi(f) \in P\Gamma^* = (x-1)\mathfrak{v}\Gamma^*$ satisfy $|\sigma(\beta)|/\|f\|_\sigma = w_\sigma |\sigma(\alpha)|$ under the exact isometry $\beta = (x-1)\alpha$.

Hence both presentations define the identical binary ideal-lattice minimum
$$\lambda_1(x) = \min_{\alpha \in \mathfrak{v}\Gamma^* \setminus \{0\}} \max_{\sigma \in \{\sigma_1, \sigma_2\}} \bigl(w_\sigma |\sigma(\alpha)|\bigr), \qquad L(x) = \log \lambda_1(x).$$
The normalized arithmetic invariants (dividing by $d = 2$, matching `rounds/091/Reciprocal.md:10-22`, `rounds/095/Gap.md:15-17`, and `brox/472f66f8/research/independent/67-qwitt-planes.md:253`) are:
$$h = \frac{1}{2}\log\bigl(V w_1 w_2\bigr), \qquad R = \frac{1}{2}\log N(\Gamma), \qquad \delta = \frac{1}{2}\log|\Delta|.$$

### 1.2 Exact zero-error Minkowski ceiling identity and imaginary closed form (`local conditional deduction`)

For any nonzero integral fractional ideal $\mathcal{M} = \mathfrak{v}\Gamma^*$ of $F$, its ideal norm is $N(\mathcal{M}) = \frac{V}{N(\Gamma)|\Delta|}$.

**Proposition 1 (Imaginary quadratic exact closed form).** *If $\Delta < 0$, then $w_1 = w_2 =: w = \max(1, |x|)$ and $|\sigma_1(\alpha)| = |\sigma_2(\alpha)| = \sqrt{N(\alpha)}$, so*
$$\lambda_1(x)^2 = \frac{V w^2}{N(\Gamma)|\Delta|} \cdot M_0\bigl([\Gamma\mathfrak{v}^{-1}]\bigr), \qquad L(x) = h - R - \delta + \frac{1}{2}\log M_0\bigl([\Gamma\mathfrak{v}^{-1}]\bigr),$$
*where $M_0(\mathcal{K}) := \min\{N(\mathfrak{b}) : \mathfrak{b} \subseteq \mathcal{O}_F,\ [\mathfrak{b}] = \mathcal{K}\} \in \bigl[1, \sqrt{|\Delta|/3}\bigr]$ is the smallest integral ideal norm in the ideal class $\mathcal{K} = [\Gamma\mathfrak{v}^{-1}] \in \operatorname{Cl}(\mathcal{O}_F)$ (since $[\mathfrak{d}_F] = [1]$ in a quadratic field).*

*Proof.* An element $\alpha \in \mathfrak{v}\Gamma^*\setminus\{0\}$ factors as $(\alpha) = \mathfrak{b}\mathfrak{v}\Gamma^*$ for an integral ideal $\mathfrak{b} \subseteq \mathcal{O}_F$ with $[\mathfrak{b}] = [\mathfrak{v}^{-1}(\Gamma^*)^{-1}] = [\Gamma\mathfrak{v}^{-1}]$, and $N(\alpha) = N(\mathfrak{b}) N(\mathfrak{v}\Gamma^*) = \frac{V N(\mathfrak{b})}{N(\Gamma)|\Delta|}$. Multiplying by $w^2$ and taking $\frac{1}{2}\log$ yields the claim; the upper bound $M_0 \le \sqrt{|\Delta|/3}$ is Minkowski's theorem for binary positive-definite quadratic forms. $\square$

**Proposition 2 (Exact zero-error weighted-Minkowski ceiling identity).** *For EVERY quadratic point $x$ (both $\Delta < 0$ and $\Delta > 0$),*
$$h - R - \delta \le L(x) \le h - R - \frac{1}{2}\delta = \underbrace{\frac{1}{2}\log\left(\frac{w_1 w_2}{|\sigma_1(x) - \sigma_2(x)|}\right)}_{\mathcal{A}(x)} + \underbrace{\frac{1}{2}\log \mathfrak{f}_{\mathrm{eq}}}_{\mathcal{F}(x)} - R$$
*(with an additional $-\frac{1}{4}\log 3$ on the upper bound when $\Delta < 0$).*

*Proof.* The lower bound is the product formula $w_1|\sigma_1(\alpha)| \cdot w_2|\sigma_2(\alpha)| = w_1 w_2 |N(\alpha)| \ge \frac{V w_1 w_2}{N(\Gamma)|\Delta|} = \exp(2(h - R - \delta))$ (`brox/472f66f8/research/independent/67-qwitt-planes.md:265,289`). The upper bound is weighted Minkowski on $\mathfrak{v}\Gamma^*$ (`brox/472f66f8/research/independent/67-qwitt-planes.md:281,299-300`), which gives $\lambda_1(x)^2 \le \sqrt{|\Delta|}\cdot \frac{V w_1 w_2}{N(\Gamma)|\Delta|} = \frac{V w_1 w_2}{N(\Gamma)\sqrt{|\Delta|}} = \exp(2(h - R - \frac{1}{2}\delta))$ (and $\frac{1}{\sqrt{3}}$ tighter for $\Delta < 0$ by Hermite's constant $\gamma_2 = 2/\sqrt{3}$). Substituting $|\sigma_1(x) - \sigma_2(x)| = \frac{\sqrt{|\Delta_{\mathrm{poly}}|}}{V} = \frac{\mathfrak{f}_{\mathrm{eq}}\sqrt{|\Delta|}}{V}$ gives the exact identity
$$\frac{V w_1 w_2}{\sqrt{|\Delta|}} = \frac{w_1 w_2}{|\sigma_1(x) - \sigma_2(x)|} \cdot \mathfrak{f}_{\mathrm{eq}},$$
and taking $\frac{1}{2}\log(\cdot) - R$ yields $h - R - \frac{1}{2}\delta = \mathcal{A}(x) + \mathcal{F}(x) - R$ identically. $\square$

Notice the striking diagnostic content of Proposition 2:
- **Archimedean closeness $\mathcal{A}(x)$:** Large ONLY when $\sigma_1(x)$ and $\sigma_2(x)$ are close relative to $w_1 w_2$ (e.g., $|\sigma_1(x) - \sigma_2(x)| \ll w_1 w_2$).
- **Equation-order conductor $\mathcal{F}(x) = \frac{1}{2}\log \mathfrak{f}_{\mathrm{eq}}$:** Large ONLY when $\Delta_{\mathrm{poly}} = B^2 - 4UV$ carries large square factors.
- **Radical penalty $-R$:** Subtracts $\frac{1}{2}\log N(\Gamma)$.

For any family to have $L(x) > 0$, it is **strictly necessary** that $\mathcal{A}(x) + \mathcal{F}(x) > R$ (the Minkowski ceiling must be strictly positive!).

### 1.3 Exact distinction between IR65 homogeneous (`Extraction.md`) and IR64 ordinary (`Separation.md` / `Barrier.md`) (`Brox reconstruction` + `local conditional deduction`)

The two comparison problems differ in **both** the lattice and the archimedean metric:

| Feature | IR64 ordinary scalar extension (`rounds/091/Separation.md:5`, `rounds/092/Barrier.md:15-28`, `brox/2369d9ad/research/independent/66-qwitt-rank.md:185-211`) | IR65 homogeneous / rational-order (`rounds/094/Extraction.md:3-9`, `brox/472f66f8/research/independent/67-qwitt-planes.md:253-289`) |
|---|---|---|
| Underlying lattice | Untwisted trace dual $\Gamma^* = \Gamma^{-1}\mathfrak{d}_F^{-1}$ (ignores $[\mathfrak{v}]$) | Twisted ideal lattice $\mathfrak{v}\Gamma^* = \mathfrak{v}\Gamma^{-1}\mathfrak{d}_F^{-1}$ (equivalently $P\Gamma^*$) |
| Archimedean metric | Unweighted sum-of-squares $\lambda_1^{\mathrm{sum}}(\Gamma^*) = \min_{\gamma\in\Gamma^*\setminus\{0\}}\sqrt{\sum_\sigma|\sigma(\gamma)|^2}$ | Weighted $L_\infty$ norm $\lambda_1^{\mathrm{hom}}(x) = \min_{\alpha\in\mathfrak{v}\Gamma^*\setminus\{0\}}\max_\sigma(w_\sigma|\sigma(\alpha)|)$ |
| Level-one cost | $L_{\mathrm{IR64},1} = h + \log\lambda_1^{\mathrm{sum}}(\Gamma^*)$ (with $-\frac{1}{2}\log(2/\sqrt{3})$ or $-\frac{1}{2}\log 2$ shift in `Barrier.md:27`) | $L_{\mathrm{IR65}}(x) = \log\lambda_1^{\mathrm{hom}}(x)$ |
| Imaginary class invariant | $M_0([\Gamma])$ (`rounds/091/Separation.md:15-21`) | $M_0([\Gamma\mathfrak{v}^{-1}])$ (Proposition 1) |
| Real embedding coupling | Decoupled from $(w_1, w_2)$ (`rounds/092/Barrier.md:17-20`) | Coupled to $(w_1, w_2)$ via $L_\infty$ box $\{w_\sigma|\sigma(\alpha)| \le \lambda\}$ |

On **reciprocal** quadratic points ($\bar{x} = 1/x$), $V = |U|$ and $P^2$ is essentially rational, so $[\mathfrak{v}\Gamma^{-1}]$ cancels up to a bounded power of $2$ (`rounds/091/Reciprocal.md:24-28`, giving $L_{\mathrm{IR65}} \le h - R - \delta + \frac{1}{2}\log 2$), whereas $[\Gamma]$ can be arbitrarily deep in $\operatorname{Cl}(\mathcal{O}_F)$ (`rounds/091/Separation.md:13-22`). On **nonreciprocal** quadratic points, $[\mathfrak{v}]$ is no longer coupled to cancellation of $[\Gamma]$, and $(w_1, w_2)$ need not be balanced—allowing the separation to run in **either direction** (Section 3).

---

## 2. Attack on `Extraction.md`: Four Structural Obstructions and Exact Positive-Cost Regime

### 2.1 Obstruction (O1): Degree-2 marked Belyi / power pullbacks (`Brox reconstruction`)

Every quadratic point $x$ satisfying a degree-2 marked Belyi relation $f(x) \in \mathbb{Q}$ (`rounds/094/Belyi.md:1-37`)—namely the 6 involutions $\bar{x} \in \{1/x, 1-x, x/(x-1), -x, 2-x, x/(2x-1)\}$ (the 3 reciprocal loci under $S_3$ and the 3 trace-zero / midpoint loci, including `rounds/095/Gap.md`'s $x = \sqrt{-D}$)—transfers rational $abc$ directly to uniform sublinear $L(x)$ at bounded additive cost (`rounds/094/Power.md:25-32`, `rounds/094/Belyi.md:33-37`, `rounds/091/Equivalence.md:1-42`). Any unconditional refutation of `Extraction.md` MUST therefore live strictly off all six degree-2 Belyi loci (`V, |U|, |W|` all distinct, $B \neq 0$, $B \neq -2V$, $B \neq -2U$).

### 2.2 Obstruction (O2): Riemann–Hurwitz ceiling genus threshold and genus-$2$ realization (`local conditional deduction` + `experiment`)

Consider a 1-parameter algebraic family of nonreciprocal quadratic points defined by primitive coprime polynomials $V(s), B(s), U(s) \in \mathbb{Z}[s]$ with $W(s) = V(s) + B(s) + U(s)$ and discriminant $\Delta_{\mathrm{poly}}(s) = B(s)^2 - 4U(s)V(s) = F(s)^2 D_0(s)$, where $D_0(s)$ is squarefree in $\mathbb{Q}[s]$ of degree $d_0 \in \{2g+1, 2g+2\}$ defining a smooth hyperelliptic curve $C_Y: y^2 = D_0(s)$ of genus $g$. Let $D := \deg(x : C_Y \to \mathbb{P}^1) = \max(\deg V, \deg U, \deg W)$ (note $\deg(x) = D$, **not** $2D$: at a root of $V(s)$ where $V \nmid B$, $x$ has a pole on only one sheet of $C_Y \to \mathbb{P}^1_s$). Let $r_{\mathrm{tot}} := |x^{-1}(0)| + |x^{-1}(1)| + |x^{-1}(\infty)|$ count the distinct points of $C_Y$ above $\{0, 1, \infty\}$, of which $m_\infty \in \{0, 1, 2\}$ lie above $s = \infty$ (at most $1$ when $d_0 = 2g+1$), leaving $r_{\mathrm{fin}} := r_{\mathrm{tot}} - m_\infty$ finite marked points on $C_Y$, and let $\Delta_{\mathrm{extra}} \ge 0$ be the ramification degree of $x$ away from $\{0, 1, \infty\}$.
- **Height:** $h(s) = \frac{D}{2}\log|s| + O(1)$.
- **Discriminant:** $\delta(s) \le \frac{d_0}{2}\log|s| + O(1)$, with equality at generic squarefree values of $D_0(s)$.
- **Marked radical:** At a finite prime $p \mid V(s)$ with $p \nmid B(s)$, $p$ splits in $F$ and $\mathfrak{v}$ contains only one prime ideal above $p$ (norm $p$, not $p^2$); each point of $x^{-1}(\{0,1,\infty\})$ at a finite $s$-coordinate contributes at most $\frac{1}{2}\log|s|$ to $R(s)$, so $R(s) \le \frac{r_{\mathrm{fin}}}{2}\log|s| + O(1)$ (with equality at generic squarefree parameters where all finite marked factors are squarefree and split).
- **Riemann–Hurwitz on $x : C_Y \to \mathbb{P}^1$:**
  $$2g - 2 = -2D + \sum_{P \in C_Y} (e_P(x) - 1) = -2D + (3D - r_{\mathrm{tot}}) + \Delta_{\mathrm{extra}} = D - r_{\mathrm{tot}} + \Delta_{\mathrm{extra}},$$
  so $D - r_{\mathrm{fin}} = 2g - 2 + m_\infty - \Delta_{\mathrm{extra}}$. Subtracting $\frac{1}{2}\delta(s) = \frac{d_0}{4}\log|s| + O(1)$ gives, at generic squarefree $s \in \mathbb{Z}$,
  $$h(s) - R(s) - \frac{1}{2}\delta(s) = \frac{g - 3 + m_\infty - \Delta_{\mathrm{extra}}}{2}\log|s| + O(1) \quad (d_0 = 2g + 2)$$
  (and $+\frac{1}{4}\log|s|$ higher when $d_0 = 2g + 1$, where $m_\infty \in \{0, 1\}$).

Thus the generic Minkowski-ceiling threshold depends sharply on $m_\infty$:
1. When **$m_\infty = 0$** (no point above $s = \infty$ is marked) and $d_0 = 2g + 2$, breaching the ceiling generically requires $g \ge 4 + \Delta_{\mathrm{extra}}$ (so genus $0, 1, 2, 3$ families must use sparse $S$-unit / power specializations such as $s = 2^n$ or $s = m^k$ to beat $R(s)$).
2. When **$m_\infty = 2$** (both points above $s = \infty$ lie in $x^{-1}(\{0,1,\infty\})$, removing $2$ from $r_{\mathrm{fin}}$), the threshold drops to **$g \ge 2 + \Delta_{\mathrm{extra}}$**!

**Explicit genus-$2$ generic-ceiling family ($m_\infty = 2$, `experiment` + `local conditional deduction`).** Take the non-Belyi polynomial family
$$V(s) = 1, \qquad U(s) = s^8, \qquad W(s) = (s+1)^8, \qquad B(s) = (s+1)^8 - s^8 - 1.$$
Its discriminant factors identically as $\Delta_{\mathrm{poly}}(s) = \bigl(4s(s+1)(s^2+s+1)\bigr)^2 D_0(s)$, where $D_0(s) = (2s^2+3s+2)(s^2+s+2)(2s^2+s+1)$ is squarefree of degree $d_0 = 6$ over $\mathbb{Q}[s]$, defining a smooth curve of **genus $g = 2$** with $D = 8$, $r_{\mathrm{tot}} = 6$, $m_\infty = 2$ (poles of orders $7$ and $1$ above $s = \infty$), $r_{\mathrm{fin}} = 4$, and $\Delta_{\mathrm{extra}} = 0$. For every integer $s \ge 12$, both conjugates exceed $1$ ($h(s) = 4\log s$), $N(\Gamma) \le 2s^2(s+1)^2$ ($R(s) \le 2\log s + O(1)$), and $|\Delta(s)| \le 4 D_0(s)$ ($\frac{1}{2}\delta(s) \le \frac{3}{2}\log s + O(1)$), giving
$$h(s) - R(s) - \frac{1}{2}\delta(s) \ge +\frac{1}{2}\log s - O(1) \longrightarrow +\infty \qquad (\text{every } s \ge 12).$$
Exact verification in `studies/Minimum/Minimum.py` checks **10** points $s \in \{12, 13, 14, 15, 16, 17, 20, 22, 23, 29\}$: all 10 strictly breach the Minkowski ceiling (e.g., at generic squarefree $(s, s+1) = (14, 15), (22, 23), (29, 30)$, ceiling $= +1.5415, +1.8127, +2.3165 > 0$). Remarkably, **all three** generic squarefree pairs $(s, s+1)$ STILL drop back to **$L(x) < 0$** (`s=14`: $L = -0.0375$; `s=22`: $L = -0.4754$; `s=29`: $L = -0.0528$; all Vojta-safe with $h-R-\delta \in [-2.86, -2.41]$)—demonstrating that breaching the Minkowski ceiling generically even at genus $2$ does not force $L(x) > 0$.

### 2.3 Obstruction (O3): Equation-order short-vector cancellation past the Minkowski ceiling (`local conditional deduction` + `experiment`)

We further analyze **two** explicit non-Belyi infinite families (one real quadratic, one imaginary quadratic) that **strictly breach the Minkowski ceiling** $h - R - \frac{1}{2}\delta \ge c\cdot h - O(1) \to +\infty$ while remaining **Vojta-safe** ($h - R - \delta < 0$), and exhibit the exact short vectors keeping both at $L(x) < 0$ generically.

#### Family I (Real quadratic non-Belyi): $V = t^3,\ U = (t+1)^3,\ W = 1$

Set $B = 1 - t^3 - (t+1)^3 = -t(2t^2 + 3t + 3)$. Then $\gcd(V, B, U) = 1$, all three of $V, U, W$ are distinct for $t \ge 1$ (strictly off all six Belyi loci), and
$$\Delta_{\mathrm{poly}} = B^2 - 4UV = t^2\bigl(9t^2 + 14t + 9\bigr) =: t^2 D_0(t).$$
Both conjugates $x_{1,2} = 1 + \frac{3t + 3 \pm \sqrt{D_0}}{2t^2}$ exceed $1$, with $w_1 = 1 + O(1/t)$ and $w_2 = 1 + O(1/t^2)$, so $h = \frac{3}{2}\log t + O(1)$, $\delta \le \log(3t)$, and $R \le \log(\operatorname{rad}(t)\operatorname{rad}(t+1))$. For $t = 2^n$ ($n \ge 3$), $R \le \frac{1}{2}\log(2(t+1)) \sim \frac{1}{2}\log t$ (or smaller when $t+1$ has powers), while $\delta \approx \log(3t)$, giving
$$h - R - \delta \lesssim -\frac{1}{2}\log 3 < 0 \quad (\text{Vojta-safe}), \qquad h - R - \frac{1}{2}\delta \ge \frac{1}{2}\log t - O(1) = \frac{1}{3}h - O(1) \to +\infty.$$
Similarly for $t = s^3$ ($s \ge 2$), $h - R - \frac{1}{2}\delta \ge \frac{1}{9}h - O(1) \to +\infty$ while $h - R - \delta < 0$.

**Proposition 3 (Universal short vector in Family I, `local conditional deduction`).** *Write $D_0 = 9t^2 + 14t + 9 = f_0^2 \Delta$ and set $z_1 := \frac{\sqrt{D_0} - (t+3)}{2} \in \mathcal{O}_F$. Then:*
1. *$N(z_1) = \frac{(t+3)^2 - (9t^2+14t+9)}{4} = -2t(t+1)$ identically.*
2. *For every even $t \ge 2$, $D_0 \equiv 1 \pmod 8$, $\Delta = D$, and the nonzero element*
   $$\alpha_1 := \frac{t}{\operatorname{rad}(t)\operatorname{rad}(t+1)} \cdot \frac{z_1}{\sqrt{\Delta}} = \frac{t f_0}{2\operatorname{rad}(t)\operatorname{rad}(t+1)}\left(1 - \frac{t+3}{\sqrt{D_0}}\right)$$
   *lies in $\mathfrak{v}\Gamma^*$ **if and only if** $3 \nmid \gcd(t, \Delta)$ (in particular, for every even $t \ge 2$ with $3 \nmid t$, and also when $9 \mid t$ with $3 \nmid \Delta$ such as $t = 18$; since $\bar{\theta} = \frac{2t^2+3t+3-\sqrt{D_0}}{2} = t^2 + t - z_1$ satisfies $v_{\bar{\mathfrak{p}}}(\bar{\theta}) = v_p(t)$ for every $p \mid t$, $p \neq 3$, so $v_{\bar{\mathfrak{p}}}(z_1) \ge v_p(t)$). Whenever $3 \mid \gcd(t, \Delta)$ ($3$ ramifies, e.g. $t = 6$ where $\Delta = 417 = 3\cdot 139$ and $v_{\mathfrak{p}_3}(\mathfrak{v}\Gamma^*) = 1 > 0 = v_{\mathfrak{p}_3}(\alpha_1)$), $\alpha_1 \notin \mathfrak{v}\Gamma^*$ while $3\alpha_1 \in \mathfrak{v}\Gamma^*$. Thus whenever $3 \nmid \gcd(t, \Delta)$,*
   $$\lambda_1(x) \le \max_{\sigma}(w_\sigma|\sigma(\alpha_1)|) = \frac{t f_0}{2\operatorname{rad}(t)\operatorname{rad}(t+1)} \cdot w_2\left(1 + \frac{t+3}{\sqrt{D_0}}\right) \sim \frac{2}{3} \cdot \frac{t f_0}{\operatorname{rad}(t)\operatorname{rad}(t+1)}$$
   *(and at most $3\times$ larger when $3 \mid \gcd(t, \Delta)$).*
3. *In particular, for $t = 2^n$ ($\operatorname{rad}(t) = 2$, $3 \nmid t$) whenever $t+1$ is squarefree and $f_0 = 1$,*
   $$\lambda_1(x) \le \frac{1}{3} + O(t^{-1}) < 1 \implies L(x) \le -\log 3 + O(t^{-1}) \approx -1.0986 < 0.$$

Exact Gauss/Lagrange reduction in `studies/Minimum/Minimum.py` confirms Proposition 3 on all **10** points $t = 2^n$ ($n \in [2,11]$), all **12** cube points $t = s^3$ ($s \in [2,13]$), the exact iff membership criterion across all **150** even integers $t \in [2, 300]$ plus $t = 2048$ (**113** pass with $\alpha_1 \in \mathfrak{v}\Gamma^*$, including non-powers-of-$2$ such as $t = 10, 14, 18, 20$; **38** ramified-$3$ cases with $3 \mid \gcd(t, \Delta)$, starting at $t = 6$, all satisfying $\alpha_1 \notin \mathfrak{v}\Gamma^*$ and $3\alpha_1 \in \mathfrak{v}\Gamma^*$), and all **5** parameters of `rounds/092/Barrier.md:7-9` ($t = G^3$, $G = (36s^3+9s+1)/2$, $4(G^3+1) = 3(G+1)(1+3s^2)(12s^2+1)^2$) for $s \in \{1, 3, 5, 7, 9\}$ (with all 6 large prime factors of $D_0$ unconditionally certified prime by Lucas's primality theorem):

| Family I parameter | $f_0$ | $h - R - \delta$ | $h - R - \frac{1}{2}\delta$ | Exact sign of $L(x)$ | Display $L(x)$ | Mechanism |
|---|---|---|---|---|---|---|
| $t = 2^4 = 16$ ($t+1 = 17$ sqf) | $1$ | $< 0$ | $> 0$ | **$L < 0$** | $-1.1256$ | $\alpha_1 \to 1/3$ ($-\log 3$) |
| $t = 2^8 = 256$ ($t+1 = 257$ sqf) | $1$ | $< 0$ | $> 0$ | **$L < 0$** | $-1.1003$ | $\alpha_1 \to 1/3$ ($-\log 3$) |
| $t = 2^9 = 512$ ($t+1 = 3^3\cdot 19$) | $1$ | $< 0$ | $> 0$ | **$L > 0$** | $+1.0977$ | $(t+1)/\operatorname{rad}(t+1) = 9 \implies \log 3$ |
| $t = 2^{10} = 1024$ ($t+1 = 5^2\cdot 41$) | $1$ | $< 0$ | $> 0$ | **$L > 0$** | $+0.5104$ | $(t+1)/\operatorname{rad}(t+1) = 5 \implies \log(5/3)$ |
| $t = 2^{11} = 2048$ ($t+1 = 2049$ sqf) | $1$ | $< 0$ | $> 0$ | **$L < 0$** | $-1.0988$ | Returns to $-\log 3$ (rejects finite extrapolation, NC5) |
| `Barrier` $s = 1$ ($G = 23$) | $2$ | $-1.3626$ | $+3.5434$ | **$L > 0$** | $+1.5089$ | $t/(r_t r_{t+1}) = 6.782$, $f_0 t/(2 r_t r_{t+1}) = 6.782$ (`W6`) |
| `Barrier` $s = 3$ ($G = 500 = 2^2 5^3$) | $1$ | $-0.5062$ | $+9.3650$ | **$L > 0$** | $+3.0819$ | $\operatorname{rad}(G) = 10 \ll 109$, $t/(r_t r_{t+1}) = 32.70$, $f_0 t/(2 r_t r_{t+1}) = 16.35$ (`W7`) |
| `Barrier` $s = 5$ ($G = 2273$ prime) | $2$ | $-4.7315$ | $+7.0646$ | **$L < 0$** | $-0.6355$ | $\operatorname{rad}(G) = 2273 > 301$, $t/(r_t r_{t+1}) = 0.397$, $f_0 t/(2 r_t r_{t+1}) = 0.397$ (NC9) |
| `Barrier` $s = 7$ ($G = 6206$ sqf) | $1$ | $-6.0934$ | $+7.5558$ | **$L < 0$** | $-1.6617$ | $\operatorname{rad}(G) = 6206 > 589$, $t/(r_t r_{t+1}) = 0.285$, $f_0 t/(2 r_t r_{t+1}) = 0.142$ |
| `Barrier` $s = 9$ ($G = 13163$ prime) | $2$ | $-5.9011$ | $+8.5293$ | **$L < 0$** | $-1.2185$ | $\operatorname{rad}(G) = 13163 > 973$, $t/(r_t r_{t+1}) = 0.444$, $f_0 t/(2 r_t r_{t+1}) = 0.444$ |

This explains the **exact asymptotic failure** of `Barrier.md`'s polynomial $G(s) = (36s^3 + 9s + 1)/2$ inside the homogeneous problem: $\deg_s(G) = 3 > 2 = \deg_s(12s^2+1)$, so whenever $G(s)$ is squarefree (positive density), $\frac{t}{\operatorname{rad}(t)\operatorname{rad}(t+1)} = O(s^{-1}) \to 0$ and $L(x) \to -\infty$, even while `Barrier.md`'s IR64 cost stays $\ge h/9 - O(1) \to +\infty$ (`rounds/092/Barrier.md:28`)!

#### Family II (Imaginary quadratic non-Belyi): $V = t^4,\ U = 4t^2,\ W = (t-1)^4$

Set $B = (t-1)^4 - 4t^2 - t^4 = -4t^3 + 2t^2 - 4t + 1$. Then $\gcd(V, B, U) = 1$, $V, U, W$ are distinct for $t \ge 4$, $w = 1$ (since $|x|^2 = U/V = 4/t^2 < 1$), and
$$\Delta_{\mathrm{poly}} = B^2 - 4UV = -16t^5 + 36t^4 - 24t^3 + 20t^2 - 8t + 1 < 0.$$
Here $h = 2\log t$, $\delta \le \frac{5}{2}\log t + 2\log 2$, and for $t = 2^n$, $R \le \frac{1}{2}\log(4(t-1)) \approx \frac{1}{2}\log t$. Thus
$$h - R - \delta \le -\log t + O(1) = -\frac{1}{2}h + O(1) \to -\infty \quad (\text{deeply Vojta-safe}),$$
$$h - R - \frac{1}{2}\delta \ge \frac{1}{4}\log t - O(1) = \frac{1}{8}h - O(1) \to +\infty \quad (\text{breaches Minkowski ceiling}).$$
Yet **all 11** tested points $t = 2^n$ ($n \in [2, 12]$) satisfy $L(x) < 0$! The reason is again an explicit equation-order short vector: taking $(p, q) = (2, -(t+1))$ in $\mathfrak{v}\Gamma^*$ produces an integral ideal in $[\Gamma\mathfrak{v}^{-1}]$ of exact norm $4t^2 + 4t - 2 \ll \sqrt{|\Delta|/3} \sim \frac{4}{\sqrt{3}} t^{5/2}$. Hence $M_0([\Gamma\mathfrak{v}^{-1}]) \le 4t^2 + 4t - 2$ (attained with exact equality at $n \in \{3, 5, 6, 7, 9, 11, 12\}$ in `Minimum.py`), and Proposition 1 yields
$$\lambda_1(x)^2 = \frac{V M_0}{N(\Gamma)|\Delta|} \sim \frac{t^4 \cdot 4t^2}{4(t-1) \cdot (16 t^5 / \mathfrak{f}_{\mathrm{eq}}^2)} = \left(\frac{\mathfrak{f}_{\mathrm{eq}}}{4}\right)^2 \implies L(x) \to \log\left(\frac{\mathfrak{f}_{\mathrm{eq}}}{4}\right).$$
When $\mathfrak{f}_{\mathrm{eq}} = 1$ ($n = 3, 5, 9, 11$), $L(x)$ converges cleanly to $-\log 4 = -1.3863$ (`-1.1135, -1.3196, -1.3821, -1.3853`); when $\mathfrak{f}_{\mathrm{eq}} = 3$ ($n = 6, 7, 12$), $L(x)$ rises to $\log(3/4) = -0.2877$ (`-0.2544, -0.2711, -0.2872`), still strictly negative.

### 2.4 Obstruction (O4) and the Exact Vojta-Safe Positive-Cost Regime (`local conditional deduction` + `experiment`)

Combining Propositions 1–3 reveals the **exact mechanism** separating positive and negative signed cost when $h - R - \delta < 0$ (Vojta-safe):
- **In the small imaginary box** $1 \le V, U \le 12$ ($W > 0$, $\Delta_{\mathrm{poly}} < 0$), exhaustive exact computation over all **2,765** primitive points finds **0** points with $\lambda_1(x) > 1$ (no small unmarked conductor $\mathfrak{f}_{\mathrm{eq}}$ is large enough to beat $R$).
- **To obtain $h - R - \delta < 0 < L(x)$** (strictly positive signed cost WITHOUT violating Vojta/abc), one needs **simultaneously**:
  1. A positive Minkowski ceiling $\mathcal{A}(x) + \mathcal{F}(x) > R$, driven by either (a) a large **unmarked** equation-order conductor $\mathfrak{f}_{\mathrm{eq}}$ (primes $q \nmid UVW$ with $q^2 \mid \Delta_{\mathrm{poly}}$, which boost $\mathcal{F}(x)$ and scale $\mathfrak{d}_F^{-1} = \frac{f_0}{\sqrt{D_0}}\mathcal{O}_F$ without increasing $R$) or (b) smooth power factors in $U, V, W$ keeping $R \ll h$; AND
  2. Absence of an unexpected short vector in $\mathfrak{v}\Gamma^*$—in the imaginary case a large class-group minimum $M_0([\Gamma\mathfrak{v}^{-1}])$ (approaching $\sqrt{|\Delta|/3}$), and in the real case a large regulator / unbalanced fundamental unit relative to the weights $(w_1, w_2)$.

We certify **7** concrete Vojta-safe positive-$L(x)$ witnesses in `studies/Minimum/Minimum.py` (all verified in exact arithmetic):

| ID | Type | $(V, B, U; W)$ | $\Delta$ | $\mathfrak{f}_{\mathrm{eq}}$ | Exact $M_0^{\mathrm{hom}}$ / $\lambda_1^2$ | $h - R - \delta$ | Display $L(x)$ | Note |
|---|---|---|---|---|---|---|---|---|
| `W1` | Imag | $(19683, -3555, 256; 16384)$ | $-767$ | $99$ | $M_0=12$, $\lambda_1^2 = 6561/767$ | $-0.1692$ | $+1.0732$ | Smooth $\{2,3\}$, $M_0^{\mathrm{ord}}=1$ (NC6) |
| `W2` | Imag | $(8192, -8053, 2048; 2187)$ | $-695$ | $57$ | $M_0=10$, $\lambda_1^2 = 4096/1251$ | $-0.5583$ | $+0.5930$ | Smooth $\{2,3\}$, $M_0^{\mathrm{ord}}=1$ |
| `W3` | Imag | Family IIb $(t,b)=(2^{11}, 3^4)$ | $-1821697801200527$ | $12393 = 17\cdot 729$ | $M_0=17{,}427{,}646$, $\lambda_1^2 \approx 2.3767$ | $-7.9039$ | $+0.4329$ | Unmarked $17^2$ flips $L<0$ at $2^{10}$ to $L>0$ |
| `W4` | Real | $(729, -1112, 384; 1)$ | $+73$ | $40$ | Exact $Q(\sqrt{73})$ Gauss min $>1$ | $-0.6412$ | $+0.3433$ | **Sign flip:** $L_{\mathrm{IR64},1} = -0.2946 < 0 < L_{\mathrm{IR65}}$ (NC2) |
| `W5` | Real | $(1944, -2941, 1024; 27)$ | $+73$ | $97$ | Exact $Q(\sqrt{73})$ Gauss min $>1$ | $-0.1507$ | $+0.7513$ | Smooth $\{2,3\}$, unmarked prime $97^2$ |
| `W6` | Real | Family I + `Barrier` $s=1$ ($G=23$) | $+333123337$ | $24334$ | Exact $Q(\sqrt{D})$ Gauss min $>1$ | $-1.3626$ | $+1.5089$ | Positive via $t+1 = 2^3 3^2 13^2$ |
| `W7` | Real | Family I + `Barrier` $s=3$ ($G=500$) | $+140625001750000009$ | $125000000$ | Exact $Q(\sqrt{D})$ Gauss min $>1$ | $-0.5062$ | $+3.0819$ | Positive via $\operatorname{rad}(G)=10 \ll 109$ |

The Family IIb pair $(t, b) = (2^{10}, 81)$ vs. $(2^{11}, 81)$ ($V=t^4, U=4b^2t^2, W=(t-b)^4$) isolates the unmarked-conductor switch cleanly: at $n=10$, $\mathfrak{f}_{\mathrm{eq}} = 729 = 3^6$ (all marked), $h - R - \delta = -9.9756$, $L = -2.3144 < 0$; at $n=11$, the polynomial cofactor picks up an **unmarked** square $17^2$ ($17 \nmid UVW$), multiplying $\mathfrak{f}_{\mathrm{eq}}$ by $17$ to $12393$ and flipping $L(x)$ from negative to $+0.4329 > 0$ even while $h - R - \delta = -7.9039 < 0$! Why this does not yield an unconditional linear refutation $L(x) \ge c\cdot h$ is transparent: forcing an unmarked square factor $q^2 \mid \Delta_{\mathrm{poly}}(t)$ of size $q \ge t^\eta$ in a degree-5 polynomial is itself a high-exponent $abc$/Hall-type Diophantine problem, so one cannot manufacture $\mathfrak{f}_{\mathrm{eq}} \gg t^\eta$ unconditionally along a parametric family without hitting an arithmetic bottleneck of the same order as $abc$.

---

## 3. Exact Reverse Separation Between IR65 and IR64 ($L_{\mathrm{IR65}} - L_{\mathrm{IR64},1} \to +\infty$)

In `rounds/091/Separation.md:11-26`, an imaginary reciprocal family ($a = -n, b = (n+1)/2, c = n+2$) established that the IR65 homogeneous minimum can be strictly **smaller** than the IR64 ordinary minimum by $\frac{1}{2}\log n \to +\infty$. We prove that on nonreciprocal quadratic points the **exact opposite separation** occurs—even inside `rounds/095/Gap.md`'s own quadratic fields—and with a genuine sign flip in the real quadratic case.

### 3.1 Imaginary class-group inversion mechanism (`local conditional deduction`)

In any imaginary quadratic field ($\Delta < 0$), $(x) = \mathfrak{u}/\mathfrak{v}$ and $(1-x) = P/\mathfrak{v}$ imply $[\mathfrak{u}] = [\mathfrak{v}] = [P] \in \operatorname{Cl}(\mathcal{O}_F)$. Comparing the exact squared minima:
$$\lambda_1^{\mathrm{hom}}(x)^2 = \frac{V w^2}{N(\Gamma)|\Delta|} \cdot M_0\bigl([\Gamma\mathfrak{v}^{-1}]\bigr), \qquad \lambda_1^{\mathrm{IR64},1}(x)^2 := M(P_x)\lambda_1^{\mathrm{sum}}(\Gamma^*)^2 = \frac{2 V w^2}{N(\Gamma)|\Delta|} \cdot M_0([\Gamma]),$$
where the factor $2$ comes from the sum-of-squares metric $\sum_{\sigma=1}^2 |\sigma(\gamma)|^2 = 2 N(\gamma)$ (`rounds/091/Separation.md:5,15-17`, `rounds/092/Barrier.md:17-19`). Therefore, for **every** imaginary quadratic point $x$,
$$\frac{\lambda_1^{\mathrm{hom}}(x)^2}{\lambda_1^{\mathrm{IR64},1}(x)^2} = \frac{M_0\bigl([\Gamma\mathfrak{v}^{-1}]\bigr)}{2\, M_0([\Gamma])}.$$
Whenever $\Gamma$ is **principal** ($M_0([\Gamma]) = 1$) while $[\mathfrak{v}^{-1}]$ has large minimum norm $M_0([\mathfrak{v}^{-1}]) = u \to \infty$, we obtain the exact reverse separation $\lambda_1^{\mathrm{hom}}(x)^2 / \lambda_1^{\mathrm{IR64},1}(x)^2 = u/2 \to +\infty$, i.e., $L_{\mathrm{IR65}}(x) - L_{\mathrm{IR64},1}(x) = \frac{1}{2}\log(u/2) \to +\infty$!

### 3.2 Two explicit nonreciprocal reverse-separation families (`local conditional deduction` + `experiment`)

**Family A (Yamamoto cubic class-group family, $D = 4u^3 - 1$).** For odd $u \ge 3$ with $u$, $D = 4u^3 - 1$, $n_u = u^2 + 4u + 2$, and $n_P = u^2 + u + 1$ squarefree and pairwise coprime, set $x_u := 2 + \frac{1 - \sqrt{-D}}{2u}$, with primitive minimal polynomial
$$u X^2 - (4u + 1) X + (u^2 + 4u + 2) = 0 \qquad (V = u,\ B = -(4u+1),\ U = u^2 + 4u + 2,\ W = u^2 + u + 1).$$
Since $\mathfrak{u}, \mathfrak{v}, P$ are all squarefree and $[\mathfrak{u}] = [\mathfrak{v}] = [P]$ has order $3$ in $\operatorname{Cl}(\mathcal{O}_F)$ (because $N(\frac{1-\sqrt{-D}}{2}) = u^3$), we have $[\Gamma] = [\mathfrak{u}\mathfrak{v}P] = [\mathfrak{v}]^3 = [1]$ (**principal**, $M_0^{\mathrm{ord}} = 1$), while $[\Gamma\mathfrak{v}^{-1}] = [\bar{\mathfrak{v}}]$ has exact minimum norm $M_0^{\mathrm{hom}} = u$ (since any non-rational element of $\bar{\mathfrak{v}}$ has norm $\ge \frac{1+D}{4} = u^3 > u$, and $N(\bar{\mathfrak{v}}) = u$!). Exact computation in `Minimum.py` verifies all **36** qualifying parameters $u \in [3, 119]$: every single one satisfies $M_0^{\mathrm{ord}} = 1$, $M_0^{\mathrm{hom}} = u$, and $\lambda_1^{\mathrm{hom}}(x_u)^2 / \lambda_1^{\mathrm{IR64},1}(x_u)^2 = u/2$ (up to $u = 113$, ratio $113/2$).

**Family B (Inside `rounds/095/Gap.md`'s OWN quadratic field, $D = 4u^2 - 1$).** Take any `Gap.md` triple $t = 2u \equiv 2 \pmod 4$ ($u$ odd) with $t-1, t, t+1$ squarefree, $D = t^2 - 1 = 4u^2 - 1 \equiv 3 \pmod 8$, $\omega_0 = \frac{1+\sqrt{-D}}{2}$, and $H = (u, \omega_0)$ ($N(H) = u$, $H\bar{H} = (u)$, $H^2 = (\omega_0)$, so $[H] = [\bar{H}]$ has order $2$). Set
$$x_u := -u - \frac{(u-1)\omega_0}{u} = -\frac{2u^2 + u - 1 + (u-1)\sqrt{-D}}{2u},$$
whose primitive minimal polynomial is
$$u X^2 + (2u^2 + u - 1) X + u^2(2u - 1) = 0 \qquad \bigl(V = u,\ B = 2u^2 + u - 1,\ U = u^2(2u-1),\ W = 2u^3 + u^2 + 2u - 1\bigr).$$
Using $u^2 = \omega_0\bar{\omega}_0$ and the exact principal factorization $(u - \omega_0) = H\mathfrak{R}_{2u-1}$ (where $\mathfrak{R}_{2u-1}$ is the unique squarefree ramified ideal of norm $2u-1$), we get $(x_u) = \frac{H^2 \mathfrak{R}_{2u-1}}{\bar{H}}$ with $\mathfrak{v} = \bar{H}$, $\mathfrak{u} = H^2\mathfrak{R}_{2u-1}$, and $\operatorname{rad}(\mathfrak{u})\operatorname{rad}(\mathfrak{v}) = H\bar{H}\mathfrak{R}_{2u-1} = (u)\mathfrak{R}_{2u-1}$, whose ideal class is $[\mathfrak{R}_{2u-1}] = [H^{-1}] = [H]$. Meanwhile, because $u$ is odd and $2$ is **inert** in $\mathcal{O}_F$, $W = 2u^3 + u^2 + 2u - 1 = 4 m_u$ with $m_u = \frac{u(u^2+1)}{2} + \frac{u^2-1}{4}$ always **odd**; thus $P = (2) P_{\mathrm{odd}}$ is squarefree in $\mathcal{O}_F$ whenever $m_u = W/4$ is squarefree! Whenever $W/4$ is squarefree, $\operatorname{rad}(P) = P$ has class $[P] = [\mathfrak{v}] = [H]$, hence
$$[\Gamma] = [\mathfrak{R}_{2u-1}][P] = [H]^2 = [1] \quad (\text{principal: } M_0^{\mathrm{ord}} = 1), \qquad [\Gamma\mathfrak{v}^{-1}] = [H] \quad (M_0^{\mathrm{hom}} = u)!$$
Exact computation in `Minimum.py` verifies all **32** qualifying triples $t \in [6, 246]$: every single one satisfies $M_0^{\mathrm{ord}} = 1$, $M_0^{\mathrm{hom}} = u$, and exact squared ratio $\lambda_1^{\mathrm{hom}}(x_u)^2 / \lambda_1^{\mathrm{IR64},1}(x_u)^2 = u/2$ (up to $t = 246, u = 123$, ratio $123/2$).

### 3.3 Real quadratic sign flip (`experiment` + `local conditional deduction`)

For `W4`, $(V, B, U; W) = (729, -1112, 384; 1)$ in $\mathbb{Q}(\sqrt{73})$ ($\Delta = 73, \mathfrak{f}_{\mathrm{eq}} = 40$, both roots inside $(0,1)$ so $w_1 = w_2 = 1$ and $M(P_x) = 729$), exact computation yields $\lambda_1^{\mathrm{sum}}(\Gamma^*)^2 = \frac{1}{1314}$:
- Raw IR64 ordinary bound: $M(P_x)\lambda_1^{\mathrm{sum}}(\Gamma^*)^2 = \frac{729}{1314} = \frac{81}{146} < 1 \implies L_{\mathrm{IR64},1} = \frac{1}{2}\log(81/146) \approx -0.2946 < 0$ (and with the $-\frac{1}{2}\log 2$ $L_2$-to-$L_\infty$ factor, $-0.6412 < 0$).
- Exact IR65 homogeneous minimum: $\lambda_1^{\mathrm{hom}}(x) > 1 \implies L_{\mathrm{IR65}}(x) \approx +0.3433 > 0$ (also verified as NC2).

Hence **neither** IR65 nor IR64 bounds the other above or below on nonreciprocal quadratic points: a bound or barrier established for IR64 (`rounds/092/Barrier.md:30`) cannot be transferred to IR65, nor vice versa.

---

## 4. Calibration, Range, and Limitations of `rounds/095/Gap.md`

### 4.1 Exact reproduction of `rounds/095/Gap.md` and `rounds/095/check.py` (`Brox reconstruction` + `experiment`)

For $t > 2$, $t \equiv 2 \pmod 4$, with $t-1, t, t+1$ squarefree, $u = t/2$, $D = t^2 - 1 \equiv 3 \pmod 8$, and $x = \sqrt{-D}$ (`rounds/095/Gap.md:5-19`):
1. **Triple enumeration (`rounds/095/check.py:1-26`, `rounds/095/check.txt:1`):** `Minimum.py` reproduces the exact count of **1,259** triples for $t \in [6, 10000]$ and verifies for all 1,259 that $D \equiv 3 \pmod 8$ is squarefree, $t-1 \equiv -(t+1) \equiv 1 \pmod 4$ are coprime fundamental quadratic discriminants (confirming $E = \mathbb{Q}(\sqrt{t-1}, \sqrt{-t-1})/F$ is unramified everywhere, including at $2$, `rounds/095/Gap.md:23`), and $\beta = \frac{\sqrt{t-1}+\sqrt{-t-1}}{2}$ satisfies exact biquadratic relations $\beta^2 = \frac{x-1}{2}$ and $\beta^4 + \beta^2 + u^2 = 0$, giving exact squared degree-cost $\frac{u}{Dt^2} = \frac{1}{4Du}$ over $E$ and $\frac{1}{(4Du)^2}$ on the second Hom-line tensor power (`rounds/095/Gap.md:25-27`).
2. **Full 2D HNF ideal lattice + exact Gauss reduction:** On all **126** triples with $t \le 1000$, `Minimum.py` constructs $\mathfrak{v} = (1)$, $P = (x-1) = (2)H^2$, $\Gamma = (x)(2)H$ ($N(\Gamma) = 4Du$), $H = \langle u, (x-1)/2 \rangle$ ($N(H) = u$), and verifies $\mathfrak{f}_{\mathrm{eq}} = 2$, exact Minkowski ceiling $\exp(4(h - R - \frac{1}{2}\delta)) = \frac{1}{16 u^2 D}$, $H^2 = ((x-1)/2)$, $P\Gamma^* = H/D$, exact shortest squared sum-norm $2u^2$ attained by both $u$ and $(x-1)/2$, exact $\lambda_1^{\mathrm{hom}}(x)^2 = \frac{1}{4D} < 1$ (so $L(x) = -\log(2\sqrt{D}) < 0$ and $L(x) - (h - R - \delta) = \frac{1}{2}\log u = \frac{1}{2}\delta - O(1)$), and exact consistency with the `rounds/094/Power.md:25-27` transfer bound $\lambda_1(\sqrt{-D})^2 \le \left(\frac{2M}{\operatorname{rad}|ABC|}\right)^2 = \left(\frac{2D}{Dt}\right)^2 = \frac{4}{t^2}$.

### 4.2 Sharp limitations and perturbation tests (`local conditional deduction` + `experiment`)

`rounds/095/Gap.md` is a sharp calibration showing that IR65's $\delta/2$ Minkowski gap (`brox/472f66f8/research/independent/67-qwitt-planes.md:281`) cannot be eliminated by an additive constant on the unmodified three-marked line—**not** a path to refuting uniform sublinear signed cost:

1. **Trace-zero Belyi lock-in:** Because $x^2 = -D \in \mathbb{Q}$, $x$ is a degree-2 power preimage of $-D \in \mathbb{Q}$, so `rounds/094/Power.md:25-32` forces uniform sublinear $L(x)$ here to follow from rational $abc$. Moreover, since $P_x(X) = X^2 + D$ has $\Delta_{\mathrm{poly}} = -4D = 2^2\Delta$ ($\mathfrak{f}_{\mathrm{eq}} = 2$, so $\mathcal{F}(x) = \frac{1}{2}\log 2$), Proposition 2 gives the exact Minkowski ceiling
   $$h - R - \frac{1}{2}\delta = \mathcal{A}(x) + \mathcal{F}(x) - R = \frac{1}{2}\log\left(\frac{D}{2\sqrt{D}}\right) + \frac{1}{2}\log 2 - \frac{1}{2}\log(4Du) = -\frac{1}{2}\log(4u\sqrt{D}) < -h - \frac{1}{2}\log 2 < 0,$$
   so even the Minkowski ceiling is strongly negative (verified via `res["mink_ceiling_4th"] == Q(1, 16 * u * u * D)` on all 126 full-lattice triples).
2. **Perturbation P1 — Congruence $t \equiv 0 \pmod 4$ (breaking unramifiedness at $2$):** Replacing $t \equiv 2 \pmod 4$ by $t \equiv 0 \pmod 4$ with $D = t^2 - 1$ squarefree makes $D \equiv 7 \pmod 8$, so $2$ **splits** in $\mathcal{O}_F$ instead of remaining inert, and both $t - 1 \equiv 3 \pmod 4$ and $-(t+1) \equiv 3 \pmod 4$ **ramify at $2$**, breaking the unramified base-change argument of `rounds/095/Gap.md:23`. Across all **16** squarefree instances in $t \in [4, 96]$ (`Minimum.py`), $L(x)$ stays strictly negative, $M_0([\Gamma\mathfrak{v}^{-1}])$ drops strictly below $t/2$ on every instance, and on all three squarefree powers of $2$ ($t = 4, 16, 32$; $D = 15, 255, 1023$) the height-scale gap **collapses completely** to $M_0 = 1$ (tested as NC4).
3. **Perturbation P2 — Nonreciprocal shifts $x = m + \sqrt{-D}$ (breaking trace-zero reciprocity):** Across **15** tested shifts ($t \in \{6, 10, 14\}$, $m \in \{0, 1, 2, 3, t/2\}$), every point remains strictly $L(x) < 0$; at $t = 14$ ($D = 195$, $u = 7$), the class-group gap stays $M_0 = 7$ for $m \in \{0, 1, 2\}$ but collapses completely to $M_0 = 1$ for $m \in \{3, 7\}$.
4. **Nonreciprocal reverse-separation contrast inside the SAME field:** While `Gap.md`'s $x = \sqrt{-D}$ has $\mathfrak{v} = (1)$ so $M_0^{\mathrm{hom}} = M_0^{\mathrm{ord}} = u$ (IR65 and IR64 see the identical class $[H]$), our Family B (Section 3.2) inside the **same** field $F = \mathbb{Q}(\sqrt{-(4u^2-1)})$ twists $\mathfrak{v} = \bar{H}$ so that IR64's gap **vanishes** ($M_0^{\mathrm{ord}} = 1$) while IR65 retains the full $M_0^{\mathrm{hom}} = u$ gap.

---

## 5. Exact Verification Summary & Negative Controls

All mathematical claims above are checked by `studies/Minimum/Minimum.py` (stdlib-only: `fractions.Fraction`, `functools.cache`, `math.{gcd, isqrt, prod}`; **0** float literals; **0** `float()` calls; **179** static `assert` statements). Real quadratic weighted-$L_\infty$ minima are computed without floats by using 192-bit integer `isqrt` strictly to select a candidate unimodular basis $U \in \mathrm{GL}_2(\mathbb{Z})$, then proving unimodularity, $L_2$-Gauss reducedness, and exact $L_\infty$ minimality over the provably exhaustive box $|i|, |j| \le 2$ purely in exact $\mathbb{Q}(\sqrt{D})$ arithmetic (`sign_quad`, `cmp_quad`).

The script includes **9** deliberate mutated failing negative controls (`NC1`–`NC9`), with **every** setup computation and setup assertion executed strictly outside `try:` and only the single mutated mathematical assertion inside `try: ... except AssertionError:`, all **9 / 9** caught with `AssertionError`:
- **NC1 (`conflate-ir64-ir65-imag`):** Asserts $\lambda_1^{\mathrm{hom}}(x)^2 \le \lambda_1^{\mathrm{IR64},1}(x)^2$ on Family A $u = 11$ (caught: exact ratio is $11/2 > 1$).
- **NC2 (`conflate-ir64-ir65-real-sign-flip`):** Asserts negative IR64 cost implies negative IR65 cost on `W4` ($(729, 384, 1)$, $\Delta = 73$) (caught: IR64 $< 0$ yet IR65 $> 0$).
- **NC3 (`drop-v-twist-in-Extraction`):** Drops the $\mathfrak{v}$ twist in $\mathfrak{v}\Gamma^*$ on Family B $t = 22, u = 11$ (caught: shortest vector of untwisted $\Gamma^*$ fails integrality $C \to \Gamma^*$).
- **NC4 (`drop-Gap-mod4-hypothesis`):** Asserts `Gap.md`'s $M_0 = t/2$ persists at $t = 16 \equiv 0 \pmod 4$ (caught: $M_0$ collapses from $8$ to $1$).
- **NC5 (`invalid-finite-extrapolation`):** Extrapolates $L(x) > 0$ from Family I $n = 9, 10$ to $n = 11$ (caught: $t+1 = 2049$ is squarefree, returning to $L(x) < 0$).
- **NC6 (`vojta-safe-does-not-force-neg-L`):** Asserts Vojta-safe ($h - R - \delta < 0$) forces $\lambda_1(x) \le 1$ on `W1` ($\Delta = -767$) (caught: $\lambda_1^2 = 6561/767 > 8$).
- **NC7 (`minkowski-ceiling-does-not-force-pos-L`):** Asserts breaching the Minkowski ceiling forces $\lambda_1(x) > 1$ on Family II $n = 10$ (caught: $\lambda_1^2 < 1$).
- **NC8 (`unreduced-hnf-overestimates-real-Linf`):** Asserts the raw HNF basis of $\mathfrak{v}\Gamma^*$ already attains the exact real $L_\infty$ minimum on `W4` (caught: Gauss reduction strictly improves on HNF).
- **NC9 (`invalid-barrier-s13-extrapolation`):** Extrapolates `Barrier.md` $t = G^3$ positivity in Family I from $s = 1, 3$ to $s = 5$ (caught: $G = 2273$ prime restores $L(x) < 0$).
