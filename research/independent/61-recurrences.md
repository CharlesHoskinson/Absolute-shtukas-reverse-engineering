# IR59 — Effective sign control from the marked determinant on a torus

**Conditional result.** Assume [Theorem A of the December Vojta manuscript](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L245-L295) with its promised algorithm, only for **rational points over a given number field**. Then the mathematical statements in the following list hold.

* For any linear recurrence with integer coefficients and integer initial data one can compute its zero set as a finite list together with finitely many arithmetic progressions. One can use the period in *SkolemProblem.lean*. In particular the Skolem problem is decidable.
* There is a computable threshold beyond which every nonzero progression class in *SkolemPositivity.lean* has the strict sign of its full dominant part, including polynomial coefficients. The effective dichotomies and the positivity and ultimate positivity algorithms there follow, including the tame promise with constant $7$.
* This gives the mathematical content of *SkolemPositivity.lean* and the algorithmic parts of *SkolemProblem.lean*. The latter file also prescribes **particular** bounds on the last exceptional index. The argument does not give those bounds. We make no claim of Lean verification.

The [checkpoint](../../checkpoints/CP-IR59-recurrences.md) specifies the source and the limits of this implication. None of the decision procedures below require an effective test of a conjecture on periods, a computable version of a qualitative finiteness theorem, or the all-degree estimate. The effective exceptional equations in Theorem A are essential. Two uses of that theorem are separated below. We bound visits to a given proper algebraic set, then visits very near the zero divisor of a Laurent polynomial. An ineffective avoidance result in the first step would defeat the second.

## 1. The input and the effectivity convention

Use absolute logarithmic heights and $n_v=[K_v:\mathbf Q_v]/[K:\mathbf Q]$. We may enlarge a **fixed** number field $K$ during a calculation. The required instance of the input on a smooth projective pair $(X,D)$, with $D$ a reduced simple normal crossings divisor, gives an effectively specified proper closed subset and a constant such that off it

$$
h_{K_X+D}(x)\le N^{(1)}_S(D,x)+\epsilon h_A(x)+C
                         \qquad (x\in X(K)).                       \tag{1}
$$

Here $A$ is ample, $\epsilon>0$ rational and $S$ contains the archimedean places and any prescribed finite list. We include the fixed log root discriminant in $C$. In terms of the [marked line](49-logarithmic-lines.md), (1) is the upper degree estimate on the actual line with the different and reduced mark removed.

We spell out the effectivity needed below.

**Geometric calculations.** Equations, components, rational maps, graph closures, open isomorphisms, the support of a pulled-back divisor and linear systems on projective varieties over number fields can be handled by ordinary polynomial ideal calculations. We use resolution and principalization in characteristic zero. Even without complexity bounds one can enumerate blowups with smooth centers and verify the resulting smoothness, normal crossings and open conditions by charts. In resolving a closed subvariety we retain a nonempty isomorphism open and put its complement in the exceptional set. All objects needed over the algebraic closure descend to a computable finite extension by factoring and elimination or by enumerating the equations and checking their identities.

**Metrics.** In (1) use the presentations allowed there. Express a line by a difference of globally generated lines after a very ample twist. If $s$ is an effective divisor section of the difference $L_1-L_2$, local functions can be taken as

$$
\lambda_{s,v}(x)=\log
                  \frac{\max_i|a_i(x)|_v}{\max_j|(s b_j)(x)|_v}
$$

for generating systems $a,b$ of the two lines, read in the same local trivialization. We can include every $s b_j$ in the system $a$, so these functions are nonnegative. They sum with weights $n_v$ to the indicated height by the product formula. They are bounded below by effective constants, zero outside a computable finite set. Indeed compare the sections $s b_j$ with the generating sections $a_i$ on projective coordinate charts. After clearing denominators the required identities are obtained by expressing sufficiently high powers of the chart coordinates in the ideal of a basepoint-free system, in homogeneous coordinates with the defining ideal included. Equivalently cover by finitely many principal opens trivializing the lines, clear denominators in the section formulas there, and use the homogeneous Nullstellensatz on the equations cutting out the complementary closed sets. On a chart of maximal projective coordinate a member of this cover has defining form bounded below after normalization, by the resulting identity. The coefficient sums and denominators give the bounds. Applying this comparison both ways to two generating systems gives computable changes of metric. At good finite primes these functions measure the order of the section times $\log Nv/[K_v:\mathbf Q_v]$. The same comparison works for products of sections, for pullbacks, and for systems generating only on a specified open when just the upper height of their rational map is required. All finite exceptional primes in these identities can be included in $S$ by spreading the finitely many equations and certificates of ideal membership.

**Maps.** For an explicitly given rational map on a projective variety, on an isomorphism chart where the formulas apply, the height of its value is at most $c h+C$ with computable $c,C$ by homogeneous substitution. The chart may be shrunk to any certified dense open. If a map is generically finite to its image the reverse inequality holds on such an open too. For each affine coordinate of the source take a nonzero polynomial relation over the image function field and clear denominators. Remove the vanishing of the leading coefficients and apply the height bound for a root in terms of the coefficient height, from the product formula. These procedures apply over every fixed field used in the proof. In particular every small tolerance used below can be chosen by upper bounds computed before invoking (1).

## 2. A determinant bound on subvarieties of tori

Let $Y\subset T=\mathbf G_m^a$ be geometrically irreducible, with finite translation stabilizer, and positive-dimensional. For the standard torus coordinates write $h_T(y)=\sum_i h(y_i)$ and

$$
N_T(y)=\frac{1}{[K:\mathbf Q]}\sum_{v\ {\rm finite}:
                    \exists i,\ |y_i|_v\ne1}\log Nv .
$$

**Lemma 2.1.** There is an effectively given proper closed subset of $Y$ off which

$$
h_T(y)\ll N_T(y)+1                       \tag{2}
$$

with a computable constant on $Y(K)$.

**Proof.** Write $b=\dim Y$. The logarithmic Gauss map sends a smooth point to its translated tangent $b$-plane in $\operatorname{Lie}T$. We recall why it is generically finite here. Otherwise over $\mathbf C$ a general fiber contains a positive-dimensional irreducible variety $V$ on which all these planes equal $W$. The connected algebraic subgroup generated by $VV^{-1}$ has Lie algebra contained in $W$. In fact the closures of products of $VV^{-1}$ stabilize by dimension, and the differential of each product has translated image in $W$. The generic rank in characteristic zero is the image dimension. Thus at each general smooth point of $Y$ its translated tangent contains the Lie algebra of some positive-dimensional subtorus. There are only countably many subtori, specified by integer matrices. Each incidence is closed on the smooth open. A complex irreducible variety is not covered on a nonempty open by countably many proper closed subsets, for instance by Baire's theorem on a small analytic closed ball in the smooth locus. One fixed positive-dimensional subtorus is therefore tangent everywhere. Its invariant derivations preserve the ideal of $Y$. On the finite support of a Laurent polynomial in the ideal, a generic such derivation separates all distinct weights for this subtorus. Polynomial projectors in that derivation recover every weight part in the ideal. Hence the subtorus stabilizes $Y$, a contradiction.

Take a smooth projective resolution of a compactification in $(\mathbf P^1)^a$, with reduced boundary $B$ over the toric boundary having normal crossings. It suffices to work on an isomorphism open over $Y$. The $b$-fold wedges of the $d\log y_i$ are regular sections of $K_X+B$, since each $y_i$ has zeros and poles only on $B$. Their ratios give the Plücker coordinates of the logarithmic Gauss map. Thus, for an embedding height $h_A$, on an effective dense open

$$
h_T\ll 1+h_A,\qquad h_A\le c(1+h_{\rm Gauss}),
          \qquad h_{\rm Gauss}\le h_{K_X+B}+O(1).
$$

For the last inequality, multiply the section list by generators of the auxiliary twist in §1 and include the products in the generating system of the twisted line. The height of the product list is bounded above by the height of the whole system. The height of the product list is the sum of the two heights. All estimates are computable. Good-prime contact with $B$ requires a nonunit torus coordinate since $B$ lies over the toric boundary. Apply (1) with $\epsilon<1/(2c)$ and absorb $c\epsilon h_A$. The image on the chosen open of any exceptional subset has proper closure. This proves (2). $\square$

## 3. Effective avoidance

Let $a_1,\ldots,a_r$ be nonzero algebraic numbers multiplicatively independent modulo roots of unity. Permit $r=0$. Consider, for positive integers $m$,

$$
z(m)=(a_1^m,\ldots,a_r^m,m)\in\mathbf G_m^{r+1}.
$$

**Lemma 3.1.** For any specified proper closed subvariety $Z$ of this torus over $\overline{\mathbf Q}$ there is a computable $M$ with $z(m)\notin Z$ for every $m\ge M$.

**Proof.** Induct on dimension and treat the geometric irreducible components separately. For a component $Y$ compute its connected translation stabilizer $H$ and a quotient map $\phi:T\to T/H$ in monomial coordinates. These computations use integer lattice arithmetic. For example compute the stabilizer by requiring that the translates of generators vanish modulo the ideal, and use irreducibility and dimension to get equality. For the identity component one can also enumerate primitive character lattices, testing invariance and equality of dimensions with the stabilizer. The quotient is split by completing a primitive lattice to a basis. In these coordinates the component is $Y'\times H$ with $Y'$ proper closed in the quotient and with finite stabilizer.

If the characters of the quotient use only the last coordinate, the quotient is one-dimensional and $Y'$ is finite. Testing its defining polynomials at $m$ or $m^{-1}$ gives the bound. Otherwise some coordinate on the quotient equals $b^m m^j$ with $b$ a non-root of unity. Its height is at least $m h(b)-|j|\log m$, with a positive computable lower bound for $h(b)$ by Kronecker's theorem and approximation. Outside a fixed list of places the only possible nonunits in $\phi(z(m))$ lie over divisors of $m$. Thus $N_{T/H}(\phi(z(m)))\le C+\log m$. If $Y'$ is zero-dimensional, bound its heights directly. Otherwise apply (2) to $Y'$. Off the resulting proper subset a linear lower bound and a logarithmic upper bound on the same height give an effective bound on $m$. The inverse image of the exceptional subset in $Y$ has strictly smaller dimension. Recurse on it, using the original sequence $z(m)$. This proves the lemma. $\square$

The proof avoids the issue that an exceptional polynomial in the original recurrence coordinates may vanish along the entire sequence. We first use independent coordinates, and then allow the union of **all** exceptional components produced by (1).

## 4. A lower bound at an archimedean place

For a nonzero Laurent polynomial $f=\sum_{u\in I}c_u X^u$ with distinct exponents and nonzero algebraic coefficients, fix an embedding of the data into $\mathbf C$.

**Theorem 4.1.** Given a positive rational $\eta$, one can compute $M$ such that, for $m\ge M$,

$$
|f(z(m))|\ \ge\ e^{-\eta m}
                              \max_{u\in I}|c_u z(m)^u| .          \tag{3}
$$

**Proof.** A monomial is immediate. Otherwise take a smooth projective toric compactification $Y$ of the parameter torus $T$ on which the monomial map $[c_u X^u]_{u\in I}$ extends to a morphism. For instance use a smooth projective refinement of the fan of $(\mathbf P^1)^{r+1}$ adapted to the Newton polytope, or resolve the toric graph of this map equivariantly. The construction is effective by subdivisions or a search for a suitable smooth projective fan. Let $B$ be the toric boundary and $L$ the pullback of the hyperplane with sum of coordinates zero, with its multiplicities. **No stratum of $B$ is contained in $L$**. On an orbit the surviving monomials, divided by one of them, are distinct characters with nonzero coefficients, since their exponent differences belong to the character lattice of this orbit.

Resolve $B+L$ by $\pi:X\to Y$, an isomorphism off its support, and let $D$ be the reduced total transform. For the invariant log volume form $\omega$ put $R=\operatorname{div}_X(\pi^*\omega)+D$. It represents $K_X+D$. Then

$$
R\ge0,\qquad bR\ge\pi^* L                         \tag{4}
$$

for a computable positive integer $b$. Indeed at the generic center of a divisor over $Y$, let $c$ be the codimension and let $k$ boundary components contain the center. Choose local parameters $u_1,\ldots,u_c$ for the center beginning with the $k$ boundary equations, at a smooth general point. If $v$ is the divisorial order, the wedge of their differentials has order at least $\sum_{i=1}^c v(u_i)-1$, since only one differential can use the uniformizer direction. The logarithmic poles subtract $\sum_{i\le k}v(u_i)$. Adding one for $D$ gives at least $c-k$ along divisors in $D$. Outside $D$ the form is regular. A center contained in $L$ has $c>k$ by the stratum property, proving (4).

Take $S$ to include all bad places for the morphisms, support containments and metrics, and all nonunits among the $a_i,c_u$. For good $v$ at which $z(m)$ is a tuple of units, a contact of its lift with $D$ lies over $L$, hence on $R$. This last implication uses containment of supports in (4), so such a contact contributes at least one full unit of count to the finite height of $R$, independently of $b$. The omitted nonunit contributions to the count cost at most $\log m$. At the chosen infinite place $v_0$, (4) gives

$$
\lambda_{R,v_0}\ge b^{-1}\log
             \frac{\max_{u\in I}|c_u z(m)^u|}{|f(z(m))|}-O(1).
$$

One can use the presentation of §1 with the section of $R$ times each twisting generator included. All other terms are then nonnegative. The constant at $v_0$ in the comparison with the pullback of a hyperplane can equally be found by real quantifier elimination on projective charts. The quotient of section norms for the effective divisor $bR-\pi^*L$ is bounded above by compactness, and one can search for an integer upper bound in these algebraic maximum metrics. It follows that

$$
\frac{n_{v_0}}{b}\log \frac{\max_u|c_u z(m)^u|}{|f(z(m))|}
       \le h_R-N^{(1)}_S(D)+\log m+O(1).                            \tag{5}
$$

On a dense open the height $h_A$ on $X$ is at most $C_1 m+C_2$ by the rational inverse map and the explicit sequence. Choose the tolerance of (1) with $b\epsilon C_1<n_{v_0}\eta/2$. All discarded sets, including the zeros of $f$, give a proper closed subset of the original torus after restriction to the isomorphism open and closure. Apply Lemma 3.1 to avoid it effectively. Equations (1) and (5) now prove (3), increasing $M$ by an effective amount to absorb $\log m+O(1)$. $\square$

The factor $b$ affects only the small tolerance and the archimedean comparison. Dividing the finite degree by $b$ first would generally lose the coefficient needed to cancel the truncated count.

## 5. Recurrence classes and a strict sign threshold

An integral recurrence of order $k>0$ has, after at most $k$ initial terms for a zero characteristic root, an effective expression $\sum_i P_i(n)\alpha_i^n$ with distinct nonzero algebraic roots. This follows by Jordan form or partial fractions. The polynomials have degrees strictly below the corresponding multiplicities. Such an expression with nonzero polynomials is unique up to reordering, even over $\mathbf C$. The shift minus a root lowers the polynomial degree for that root and is invertible on every other root's polynomial space of bounded degree. Applying suitable powers of these shifts isolates any proposed nonzero difference. This also proves uniqueness after an initial segment is removed.

Let $d=k!$, $L=((2d)^{d+1})!$, the requested period. In the splitting field, of degree $\le d$, a root of unity has order $a\le2d^2$, by $a\le2\varphi(a)^2$ prime power by prime power. Since $2a\le(2d)^{d+1}$, $L/2$ kills all these roots of unity. On each class $n=Lm+r_0$, $0\le r_0<L$, combine equal roots and remove zero polynomials. Write the result

$$
u(Lm+r_0)=\sum_{i=1}^s Q_i(m)\beta_i^m .      \tag{6}
$$

The remaining roots generate a torsion-free multiplicative group. Indeed a product of the original roots whose $L$-th power is torsion was already torsion. Every real $\beta_i$ is positive, since for $\alpha^L$ real, $\alpha/\bar\alpha$ is a root of unity, so $\alpha^L=|\alpha|^L$. The list is stable under conjugation by uniqueness. For nonzero constant coefficient in the characteristic polynomial (6) holds from $m=0$ and $\sum_i(1+\deg Q_i)\le k$. This verifies *ClassFormExists* and *ClassFormCount*, including the empty list.

A basis $a_1,\ldots,a_r$ of the root group and the exponent expressions $\beta_i=a^{e_i}$ can be computed. For clarity, for algebraic generators take all archimedean and all nonunit finite log absolute values in a common number field. Their integer span in this real space is discrete, since bounded vectors give bounded height and hence just finitely many algebraic numbers of the given field. The kernel consists of roots of unity. Enumerate unimodular changes of the generator list until the nontrivial part has a certified nonzero log minor and the remaining products are one. This search terminates by discreteness, the structure of finitely generated free groups and the ability to certify a nonzero real by interval approximation. With torsion present use roots of unity in the remaining positions and compute the finite kernel relations among them by their orders. This variant will be used to calculate orbit closures.

If (6) is nonempty its Laurent polynomial $\sum_i Q_i(X_{r+1})X^{e_i}$ is nonzero. Lemma 3.1 gives a computable bound on all its zeros. If empty the progression vanishes identically after the possible nilpotent prefix. Testing the finite segment and keeping the infinite zero progressions gives *SkolemDecidable* and *SkolemZeroSet*. The length-zero convention in *SkolemProblem.lean* is the identically zero sequence. Missing initial values in its list convention are filled with zeros. Reversal of the recurrence coefficients there merely changes the input companion matrix.

Suppose now that (6) is nonempty. Put $\rho=\max_i|\beta_i|$, $I=\{i:|\beta_i|=\rho\}$, and

$$
D(x,m)=\Re\sum_{i\in I} Q_i(x)\beta_i^m,\qquad
 A_0=\max_{i\in I}\deg Q_i .
$$

The sum is real for real $x$. If other roots occur, choose a rational $\eta>0$ with $\max_{i\notin I}|\beta_i|<\rho e^{-2\eta}$. Otherwise take any fixed positive rational $\eta$. Apply (3) to the Laurent polynomial on $I$ alone. For some effective $c>0$, eventually and effectively

$$
|D(m,m)|\ge c \rho^m e^{-\eta m},\qquad
 |u(Lm+r_0)-D(m,m)|\le C(1+m)^k \rho^m e^{-2\eta m}.
$$

The first bound uses just one nonzero monomial and $m\ge1$. The second can be made strictly smaller. Consequently

$$
u(Lm+r_0)\,D(m,m)>0                        \tag{7}
$$

for every sufficiently large $m$, with a computable threshold. All comparisons of algebraic moduli and vanishing coefficients are decidable. For fixed bounds $k,H$ the possible integer arrays of coefficients and initial values are finite and enumerable. Taking the maximum over these arrays and their finitely many classes gives the total computable function *SignThresholdEffective*. The vacuous order-zero case has no nonempty class.

## 6. The tame boundary in the sign problem

Define $\lambda_i=\beta_i/\rho$ on $I$. By Kronecker's approximation theorem the closure $T_0$ of $(\lambda_i^m)_i$ is the compact subgroup of the product of circles cut out by all integer character relations of the $\lambda_i$. Every tail has this closure. The relations are computable by the preceding group calculation. In real and imaginary coordinates these are finitely many polynomial conditions, using complex conjugation for inverse powers. Write

$$
B(x,z)=\Re\sum_{i\in I} Q_i(x) z_i,\qquad
                          B_a(z)=[x^{A_0}]B(x,z).
$$

Thus $D(x,m)=\rho^m B(x,\lambda^m)$. The *stable* property is $\exists X\ \forall x\ge X\ \forall z\in T_0,\ B(x,z)\ge0$. The *oscillating* property is $\exists z\in T_0,\ B_a(z)<0$. These equivalences follow by continuity, with strict negativity open. Real quantifier elimination decides them and an integer witness $X$ can be found for stability. Stability and (7) imply eventual strict positivity. In the oscillating case a whole relatively open set has leading coefficient bounded away from zero on the negative side. Uniform bounds on the lower coefficients and recurrence of the orbit give arbitrarily late negative terms. If $A_0=0$, the two tests exhaust all cases.

We verify the other classes specified as tame. Count

$$
b=\sum_{i\in I}(\deg Q_i+1).
$$

Suppose $b\le7,\ A_0>0$, and neither previous test holds. The leading trigonometric polynomial is nonnegative on $T_0$ and is not identically zero by uniqueness of the exponential expression. Its Haar integral is positive. Only the frequency $1$ contributes to that integral, so a positive real root of degree $A_0$ occurs with positive leading coefficient. If it were the only term of maximal degree, the expression would be stable by compactness. Every further maximal term occurs with a distinct conjugate, so $b\ge3(A_0+1)$. It follows that $A_0=1$. These three roots use six terms in the count. No other real frequency is possible and a new pair costs at least two. Thus $b=6$ exactly.

The nonreal phase $\lambda$ is not torsion, by the non-torsion ratio of the two conjugate roots. Its orbit is dense in the circle. Nonnegativity of the leading term and failure of stability force the minimum of the leading term to be zero. After a phase rotation $z$ of modulus one we have

$$
\rho^{-m}D(x,m)=
      A x(1-\Re w_m)+ C_0+C_1\Re w_m+B\Im w_m,\qquad
                    w_m=\lambda^m/z,\quad A>0.                    \tag{8}
$$

The coefficients are real algebraic, and both phases are algebraic numbers of modulus one. If $C_0+C_1>0$, compactness near and away from $w=1$ gives stability. If $C_0+C_1<0$, infinitely many large $m$ have $D(m,m)<0$ by the approximation below. In the remaining case (8) becomes

$$
(A x+C_0)(1-\Re w_m)+B\Im w_m.                 \tag{9}
$$

For $B=0$ this is stable. For $0<|B|<7A$ it gives exactly a witness to *IsCriticalClass 7*, excluded from the count-six promise. For $|B|\ge7A$ there are arbitrarily late negative values.

Here is the one-sided estimate proving both negativity claims. Write $\lambda=\exp(2\pi i\theta)$ with $\theta$ irrational, and write $z=\exp(2\pi i\phi)$. There are arbitrarily large denominators $q$ of reduced convergents $p/q$ with $|\theta-p/q|<1/q^2$. For the positive side, if the error is positive take the first grid point of $j/q$ strictly above $\phi$ modulo one. If negative take the second. Realize that grid point by $mp/q$ with $1\le m\le q$. Then $m\theta-\phi$ modulo one is strictly between zero and $2/q$. Reversing signs gives the other side. The selected $m$'s go to infinity since the distances are nonzero and tend to zero. Thus we can take either sign of the principal argument $\psi_m$ of $w_m$ with $0<|\psi_m|<4\pi/q,\ m\le q$. In (8) the term $m(1-\cos\psi_m)$ tends to zero. In (9) choose the negative sign of $B\sin\psi_m$. After division by $|\sin\psi_m|$, the first term at $x=m$ has upper limit at most $2\pi A<7A$ because $(1-\cos t)/|\sin t|=\tan(|t|/2)$. This proves strict negativity infinitely often, also at equality $|B|=7A$. Equation (7) transfers each conclusion to the recurrence.

## 7. Algorithms and uniform quantifiers

For a fixed $k,H$, compute the lists, thresholds and stable witnesses in §6 over all eligible arrays, ignoring empty classes. In the tame calculation one may skip any undecided class of count above seven and each remaining count-six class exhibiting the excluded witness in (9). The tests decide or give a proved infinite-negative alternative for every class under the specified promise. They may also decide some classes outside it. Let $N$ dominate (7) and the stable thresholds for these finitely many arrays. For each infinite-negative alternative, search the integer sequence for one negative term with class index $m\ge N$. The proof of infinitude guarantees termination. The maximum of these indices and $N$ gives a computable $N'$. This is the order of quantifiers in *ClassDichotomyEffective*, including for the stable-or-oscillating promise by itself.

For a given list, ignore empty classes on the tail, use the decisions on the others, and inspect the finite initial terms when positivity at **all** indices is requested. These procedures can return an arbitrary answer when an input fails the basic list conditions or is skipped, so they extend to total computable functions on lists. All classes with simple dominant part have $A_0=0$. Order at most five gives $b\le5$. For a separable characteristic polynomial with nonzero constant, all root polynomials before and after splitting classes are constant. These observations give the remaining implications in lines 155–211 of *SkolemPositivity.lean*.

The explicit arithmetic functions in *SkolemProblem.lean* are computable by finite recursion. The proof gives no comparison of our threshold with *skolemExplicit* or *signsExplicit*. In particular it leaves the three prescribed quantitative assertions *skolemBound_explicit*, *skolemZerosPeriodic_explicit* and *positivity_explicit* open. It also makes no assertion for unrestricted positivity of recurrences beyond the promises in the source.

## 8. A second consequence for four powers and rational pairing

There is a useful specialization of Lemma 2.1 to a projective equation

$$
Y_1+\cdots+Y_t=0,\quad Y_i\ne0,\quad
                       \sum_{i\in I}Y_i\ne0\quad
                    (\varnothing\ne I\subsetneq\{1,\ldots,t\}).
$$

On the torus of ratios to $Y_t$, every irreducible closed subvariety of the hyperplane meeting this open has finite stabilizer. Indeed a positive-dimensional stabilizing subtorus has at least two distinct weights among these coordinates, including the last constant one. Translating a point by this subtorus and grouping the distinct characters forces a proper vanishing subsum. Applying (2) and then repeating on the discarded components, with dimension dropping each time, gives a computable bound over any fixed $K$

$$
h(Y)\le C_{K,t}(1+N_T(Y)).                         \tag{10}
$$

Zero-dimensional pieces are bounded directly. This proves an effective near-unit estimate even when the supports of the nonunits vary.

Take $Y_i=c_i x_i^n$ with fixed $c_i\ne0$. For any reference coordinate the count is at most $N_T(c)+2(t-1)h(x)$, since the primes of zeros and poles of one ratio have reduced count bounded by twice its height. Also $n h(x)\le h(Y)+h((c_i^{-1})_i)$. Thus if $n>2(t-1)C_{K,t}$ we obtain

$$
\big(n-2(t-1)C_{K,t}\big)h(x)
             \le C_{K,t}(1+N_T(c))+h((c_i^{-1})_i).                 \tag{11}
$$

In particular for $K=\mathbf Q$ and fixed coefficients, $h(x)=0$ for all sufficiently large effective $n$, since a positive rational projective height is at least $\log 2$.

Apply this to $x_1^n+3x_2^n=x_3^n+3x_4^n$ over the rationals for odd $n$. Discard zero terms and partition the others into minimal nonempty vanishing subsums. Use (11) on each, taking the maximum threshold over the finitely many supports. Within each block the nonzero $x_i$ are a common rational number times signs. In the block the sum of the signed coefficients of size one has absolute value at most two and is divisible by three, hence is zero. The same cancellation holds separately for the coefficients of size three. Thus the two size-one positions, when present, occur in the same block with equal $x_i$, and likewise the two size-three positions. This proves injectivity of $(x,y)\mapsto x^n+3y^n$ for all odd $n$ above a computable threshold. It does not give the particular sixfold exponential in *FueterPolyaExplicit.lean*, classification of integer packing polynomials, or the uniform range beginning at exponent seven in *FourTermEquation.lean*.

[Source comparison across the 41 statements](../../checkpoints/CP-IR59/statement-map.md)
