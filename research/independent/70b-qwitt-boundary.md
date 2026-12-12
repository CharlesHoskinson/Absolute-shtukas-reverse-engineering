# IR68b — A primitive boundary quotient compatible with every trait extension and toroidal subdivision

**F0.7, F0.7a, BN-01, BN-02, BN-09.** We work on the good model traits of [IR58](60-residue-tensors.md) and with the q-Witt conormals of [the conormal note](70-qwitt-conormal.md). There are three results. First we construct the maximal quotient killed by $p$ in the primitive contact direction, annihilating ordinary differentials and commuting strictly with subdivisions. Its kernel commutes with arbitrary ramified extension even if the contact vector is recomputed. Second the quotient is realized by a finite flat multiplicative graph and its q-Witt conormal. Third one family of mixed graph ideals computes the actual modification on every tensor plane, with precision independent of the plane dimension. The algebra and local degree assertions below are proved on the indicated inputs, pending review. Any global height inference is stated separately.

## 1. The primitive direction

At a good model place of residue characteristic $p$, let $C$ be the integer ring of the point trait, with uniformizer $\pi$, maximal ideal $\mathfrak m$, absolute ramification index $e$ and residue degree $f$. Write $E$ for the original logarithmic cotangent lattice at the point. In a split branch chart the frame is $dz_i,d\log t_b$, and at contact write

$$
t_b(P)=\pi^{n_b}u_b,\qquad u_b\in C^\times,\qquad n_b>0 .
$$

Only branches through the reduction are listed. Define

$$
h=\gcd_b n_b,\qquad \lambda_b=n_b/h,\qquad k=\min(e,h),
       \qquad \rho^{\rm pr}:E\longrightarrow C/\mathfrak m^k,
       \quad \xi\longmapsto\sum_b\lambda_b\operatorname{res}_b(\xi).
                                                                    \tag{1}
$$

Off contact put $k=0$ and use the zero map. Write $E^{\rm pr}=\ker\rho^{\rm pr}$. A residue at the point in (1) is originally valued in $C/(t_b(P))$. The notation means its reduction to the indicated quotient, with the displayed multiplier.

**Theorem 1.** The map (1) is intrinsic and surjective and its kernel has the following properties.

* For any extension of traits of relative ramification index $a$, recomputation gives $k'=ak$ and $\lambda'_b=\lambda_b$. The kernel upstairs is exactly the scalar extension of the original kernel.
* Logarithmic pullback under a morphism monomial on the boundary carries the original kernel into the new one. Under a toroidal subdivision the quotient commutes strictly, with the usual log cotangent identification.
* Among the quotients in this primitive direction killed by $p$, annihilating ordinary differentials and commuting strictly with all smooth toroidal subdivisions, (1) has maximal length. Here being in this direction means that in a branch frame the coefficient list is $(\lambda_b)$ up to a common unit in the receiving cyclic module.
* It contains exactly the claimed local charge $k$ at full rank. One has $E^{\rm pr}\subseteq E^\rho$ for the first residue kernel of IR58, including when all orders are multiples of $p$.

**Proof.** Each $t_b(P)$ is divisible by $\pi^k$, so ordinary differentials are killed. Changes of branch equation by units add ordinary terms, and permutations transport the coefficients. The same description descends from any unramified chart splitting the branches, by finite étale descent. Since $\gcd_b\lambda_b=1$, some coefficient is a unit. The extension law follows from $n'_b=a n_b$ and $e'=a e$, hence $h'=ah$, and $\mathfrak m^k C'=\mathfrak m'^{ak}$. Flatness gives the kernel assertion.

Under a monomial map write $n_b=\sum_j A_{bj}n'_j$ with nonnegative integral entries, using primes here for upstairs boundary coordinates on the **same** trait. If both have contact then $h'$ divides $h$ and $k'\le k$. The upstairs evaluation on the pullback is

$$
(h/h')\rho^{\rm pr}\pmod{\mathfrak m^{k'}}.
$$

This uses the logarithmic product rule and annihilation of ordinary terms. If there is no contact downstairs, all pullbacks are ordinary and the assertion still holds. In a toroidal subdivision the contact lattice changes by a unimodular matrix, allowing omitted coordinates of order zero. Thus $h=h'$ and the quotient is identified. In particular for the blowup of a coordinate stratum one keeps a smallest order among its coordinates and subtracts it from the other orders in that stratum. These operations preserve the gcd.

For maximality subdivide repeatedly along the stratum of all positive coordinates at the point. With more than one such coordinate the sum of the orders strictly decreases by the preceding rule. Eventually a single branch remains, with order $h$. There the primitive coefficient is one. Annihilating the ordinary differential $dt=t\,d\log t$ forces the length to be at most $h$, and being killed by $p$ forces it to be at most $e$. Strict compatibility requires this bound already on the original chart. This proves maximality. Without the subdivision condition the largest length would be

$$
\min\left(e,\min_{p\nmid\lambda_b} n_b\right).
$$

Indeed $\lambda_b t_b(P)$ must vanish for each $b$ and coefficients divisible by $p$ impose no further condition. For example orders $2,3$ with $e\ge3$ at $p>3$ give length two on the initial chart and length one after subdivision to the primitive ray.

Finally the original first residue on the chart is $h\rho^{\rm pr}\bmod\mathfrak m$. This proves the containment and completes the proof. $\square$

The quotient in (1) can differ in both directions from the full logarithmic differential evaluation $\theta$ of IR47. For example take $p$ odd, $\pi^2=p$, $t(P)=\pi^2$, $z(P)=\pi$ in the chart with frame $d\log t,dz$. Here $k=2$, $\lambda=1$ and the marked differential target is $C/\pi^2$ in the generator $d\log\pi$. Then $dz\in E^{\rm pr}$ has nonzero full evaluation, while $\pi\,d\log t-2\,dz$ has zero full evaluation and nonzero primitive evaluation. Also at an unramified contact of a single branch with $n=p$, (1) sees one copy of the prime even though the ordinary first residue vanishes.

## 2. Absolute degree and the remaining different

For a point over a number field $F$, at every compatible model place use (1), with $k_v=0$ at omitted places. Put

$$
N^{\rm pr}(D,P)=\frac1{[F:\mathbf Q]}
                                \sum_v k_v\log Nv.
$$

This number is invariant under enlargement of the field of definition, using the same model places, by Theorem 1 and the local degree formula. It is also unchanged by smooth toroidal subdivision. It satisfies

$$
N^{(1)}(D,P;F)\le N^{\rm pr}(D,P)
                          \le N^{(1)}(D,P;F)+\delta_F              \tag{2}
$$

with identical omissions, since $1\le k_v\le e_v\le d_v+1$ at every contact, where $d_v$ is the different exponent. At all unramified contacts it is precisely the reduced count. Replacing the chosen good models or omitting finitely many more rational primes costs $O(1)$ in (2), using $k_v\le e_v$ for each normalized rational-prime contribution and spreading for the agreement away from them.

In the total logarithmic different the remaining nonnegative exponent at each place is $b_v=d_v+\epsilon_v-k_v$, with $\epsilon_v$ the contact mark. Under an extension of relative index $a$, with the same mark, it satisfies

$$
b_w-a b_v=d_{w/v}-(a-1)\epsilon_v\ge0.           \tag{3}
$$

At a contact with $h\ge e$ this exponent is exactly $d_v+1-e_v$, the wild excess, and it vanishes there in the tame case. Equations (2)–(3) give a splitting of the normalized **lengths** of the logarithmic budget into a field-independent contact term and a residual different. There is no assertion of a corresponding splitting of $\theta$.

## 3. Finite flat graph and q-Witt image

In a split chart adjoin variables $w_b$ with $w_b^p=t_b(P)$, a finite free algebra over $C$. The multiplicative group scheme $\mu_p$ with coordinate ring

$$
B=C[T]/(T^p-1)
$$

acts by $w_b\mapsto T^{\lambda_b}w_b$. These are simultaneous root transformations preserving the equations. No choice of a generic root or an embedding of a root field is needed. The ratio $T^{\lambda_b}$ is the multiplier in this formula, including where $w_b$ is a nonunit. For $I=(T-1)$ one has

$$
I/I^2=C/pC,\qquad
         I/(I^2+\mathfrak m^k I)=C/\mathfrak m^k,                  \tag{4}
$$

using the generator $T-1$, because $(1+X)^p-1\equiv pX\pmod{X^2}$. The linearization of each ratio is $\lambda_b$. This is the finite flat graph supplying (1). The ordinary specialization $T=1$ alone would give no such class.

Use $O_r$, $W_j$, $R_j$ and $J_j$ as in §§1–2 of the conormal note. The $V$-closed q-Witt conormal of (4) is

$$
\mathcal B_j(k)=
       \frac{J_j(I)}{J_j(I^2)+J_j(\mathfrak m^k I)}
       =\bigoplus_{r=0}^j(C/\mathfrak m^k)\otimes_{\mathbf Z_p} O_r.
                                                                    \tag{5}
$$

For $\xi=\sum_i a_i dz_i+\sum_b c_b d\log t_b$ use in this quotient

$$
\mathscr R_j(\xi)=\sum_b\tau_j(c_b)
                          \big(\tau_j(T^{\lambda_b})-1\big).
                                                                    \tag{6}
$$

At each layer $r$ its value is

$$
\rho^{\rm pr}(\xi)^{p^{j-r}}.              \tag{7}
$$

Indeed the subtraction polynomials at one have linear term one at every index, and $\tau_j(c_b)$ acts by the corresponding ghost. Equation (7) follows since $C/\mathfrak m^k$ has characteristic $p$. It proves independence of the class from all choices of branch lifts and units. It is additive in $\xi$. In particular the transformations in (6) are applied on the original trait with its full contact vector.

For any $C$-submodule $W\subseteq E$, put $A=\rho^{\rm pr}(W)$, an ideal in $C/\mathfrak m^k$ of length $i$. At one stage the group-ring span of (6) on $W$ has length $fi\varphi(p^j)$. In fact it projects onto $A\otimes O_j$ at the top and the lower components are determined by the top, by applying the indicated coefficient Frobenius to polynomials in $q$ and reducing to $O_r/p$. This is well-defined since $\Phi_{p^j}\equiv(q-1)^{\varphi(p^j)}\bmod p$ is a multiple of the corresponding lower polynomial. If one also uses all lower representatives, with extension by zero $V_d$ as in (10) of the conormal note, the actual span is

$$
\sum_{r=0}^j V_d^{j-r}
          \langle \mathscr R_r(\xi):\xi\in W\rangle_{R_r}
             =\bigoplus_{r=0}^j A\otimes O_r.                    \tag{8}
$$

Every term lies on the right since $A$ is an ideal. To generate it, lift the top and then descend one layer at a time. Thus the length is exactly $fi p^j$. The loss from using (6) at only the highest stage would be $fi p^{j-1}$ for $j>0$. This computation uses actual q-Witt representatives of the multiplicative graph. Independent unramified scalar extension in computing the chart preserves the underlying $C$-lengths.

## 4. Every tensor plane from one higher graph

Fix a positive tensor exponent $m$. Let $W$ be a vector subspace of the generic fiber of $E^{\otimes m}$, and write $W^0=W\cap E^{\otimes m}$ and $W^{\rm pr}=W\cap(E^{\rm pr})^{\otimes m}$. We may take the plane over a finite extension and work on that trait. Theorem 1 then uses exactly the pullback of the original modification. Assume $k>0$.

**Theorem 2.** Set

$$
H=\lceil mk/e\rceil\le m,\qquad
      B_H=C[T]/(T^{p^H}-1),\qquad I=(T-1).
$$

Use the single simultaneous root action $w_b\mapsto T^{\lambda_b}w_b$ with $w_b^{p^H}=t_b(P)$. For $1\le a\le m$ form the graph ideals

$$
K_a=I^{a+1}+\mathfrak m^{ak}I^a,\qquad
     \mathcal B_j^a=J_j(I^a)/J_j(K_a).
$$

Then $\mathcal B_j^a=\bigoplus_{r=0}^j(C/\mathfrak m^{ak})\otimes O_r$ in canonical coordinates from $T-1$. There is an explicit simultaneous evaluation of the graph products on $W^0$ using these quotients. The resulting image, including all lower $V$-lifts, is isomorphic to

$$
\bigoplus_{r=0}^j(W^0/W^{\rm pr})\otimes_{\mathbf Z_p} O_r.
                                                                    \tag{9}
$$

In particular its $\mathbf Z_p$-length divided by $fp^j$ is precisely the charge of that plane. No bound on the rank of the plane or its field of definition enters $H$. The precision $p^H$ is best possible in general for recovering the charge from the reduction of the input lattice modulo that power of $p$.

**Proof.** Write $X=T-1$ and $B_H=C[X]/(XQ(X))$ with $Q(0)=p^H$. For every $a\ge1$ multiplication by $X^a$ identifies $C[X]/Q(X)$ with $I^a$. Indeed $X^a$ is killed by $Q$, and if $X^a g$ is divisible by $XQ$ then $Q$ divides $g$ over the fraction field since $Q(0)\ne0$. It divides $g$ integrally by monic division. Consequently

$$
I^a/I^{a+1}=C/p^H C,\qquad I^a/K_a=C/\mathfrak m^{ak},
$$

where the last equality uses $eH\ge ak$. Since $(I^a)^2\subseteq K_a$, the q-Witt assertion follows by (10) of the conormal note. These divisions are in the associated graded of the original integral ring. Reducing the whole group ring modulo $p$ *before* taking the powers of $I$ can lose high powers.

To specify the evaluation choose a split chart. Write $\widehat\rho:E\to I$ for the $C$-linear assignment $dz_i\mapsto0$, $d\log t_b\mapsto T^{\lambda_b}-1$. Its leading coefficient has the lift $\widetilde\rho:E\to C$ with values $0,\lambda_b$ in that frame. For every nonempty subset $A\subseteq\{1,\ldots,m\}$, $a=|A|$, apply $\widehat\rho$ in the slots of $A$ and multiply their values in $B_H$, keeping the other tensor slots in their original order. This gives

$$
\widehat D_A:E^{\otimes m}\longrightarrow
                         E^{\otimes(m-a)}\otimes_C I^a .
$$

Modulo $K_a$ this is precisely

$$
D_A:E^{\otimes m}\longrightarrow
                       E^{\otimes(m-a)}/\mathfrak m^{ak},
                                                                    \tag{10}
$$

the contraction by $\widetilde\rho$ in the selected slots, reduced to that precision. Set $D=(D_A)_{A\ne\varnothing}$.

We claim

$$
\ker D=(E^{\rm pr})^{\otimes m}.               \tag{11}
$$

Choose a basis $e_1,\ldots,e_u$ in which $\widetilde\rho(e_1)=1$ and the other basis vectors are killed by $\widetilde\rho$. This is possible since it has a unit value. The modified basis replaces $e_1$ by $\pi^k e_1$. Thus a tensor coefficient on a word using label one in $b$ positions must be divisible by $\pi^{kb}$. These divisibilities imply vanishing in all the targets (10). Conversely, use for each word its precise set of positions with label one. Contraction in those positions reads exactly that coefficient on its complementary word, which gives the required divisibility. A word with no such position is unrestricted. This proves (11). The proof works with any lift of (1). Although the individual maps to the displayed targets can change with the lift, their joint kernel and their image as a quotient of the input are intrinsic.

Now evaluate on $x\in W^0$ and use a basis of the remaining tensor factors. For each fixed $r\le j$ take, simultaneously in every subset and output coordinate, the representative

$$
V^{j-r}\tau_r\big((\widehat D_A(x))_{\text{coordinate}}\big)
                       \pmod{J_j(K_a)}
$$

in the corresponding copy of $\mathcal B_j^a$. By the additive conormal identity these classes give exactly $D(x)$ at layer $r$ and zero elsewhere. Take their common $q$-spans and sum over $r$. This yields $\bigoplus_r D(W^0)\otimes O_r$, which is (9) by (11). It is important to use the **same** input at every subset before taking the span. Taking separate images at different subsets can overcount the length. Also the products of the ratios are formed in $B_H$ before the q-Witt lifts. The difference between products of $J_j$ and $V$-closed ideals of products is genuine, as in §5 of the [graph note](70a-qwitt-graphs.md).

To see sharpness of the input precision take rank at least two in the adapted basis above. For $h'\ge0$ with $e h'<mk$ the line lattices with generators

$$
e_2^{\otimes m},\qquad e_2^{\otimes m}+p^{h'}e_1^{\otimes m}
$$

have identical reductions modulo $p^{h'}$ and charges respectively $0$ and $mk-eh'$. This proves the assertion. It is an obstruction to using only the reduced input, without any restriction on methods retaining further coordinates. $\square$

The proof shows why one variable $T$ suffices for arbitrarily many tensor slots. The products are read in different degrees of the augmentation filtration of the *same* finite flat group. The bound $H$ is unchanged by any extension of the trait because both $e$ and $k$ scale by the relative ramification index. On a nonsplit chart the calculation may be made after a finite unramified extension and gives the original length over the valuation ring, by flatness. The quotient in (9) is defined intrinsically on the original trait.

Two variants are useful. To realize the first functional of IR58 use the exponents $n_b$ and $k=1$ wherever that functional is nonzero, and the zero image elsewhere. Recompute this particular variant only on the chosen original trait. For any cyclic quotient $E\twoheadrightarrow C/\mathfrak m^k$ the contraction calculation (10)–(11) also applies with a lift $\widetilde\rho$ of that quotient. One may use the regular functions $\widetilde\rho(x)(T-1)$ in place of multiplicative ratios and take $H=\lceil mk/e\rceil$. For the full differential kernel use its actual cyclic image of length $k$, allowing length zero. This last assertion is a linear graph calculation and does not assert that every such lift comes from the multiplicative root action of Theorem 2.

## 5. Relation to the all-field inequality

Define $\mathcal R^{\rm pr}_m(P,W)$ by (2) of IR58 with $E^{\rm pr}$ in place of $E^\rho$. Theorem 2 realizes every local term on the finite graphs above. For $V\subset E^{\otimes m}$ stable under $\mathrm{GL}(E)$ and a $t$-plane $W\subset V$, one has unconditionally

$$
\mathcal R_m(P,W;F)\le\mathcal R^{\rm pr}_m(P,W)
                          \le c_t(V) N^{\rm pr}(D,P).
                                                                    \tag{12}
$$

The lower inequality follows from Theorem 1. For the upper one choose the adapted basis and write the primitive Plücker coordinates $p_J$ in the tensor words of that basis. At a place of the defining field of $W$, recomputing $k$ there, the local length is

$$
\max_{J:p_J\ne0}\{k b_J-v(p_J)\},
$$

where $b_J$ counts all first labels in the selected $t$ words. Indeed the change of basis decreases the valuation of that coordinate by $k b_J$ and rescaling to a primitive exterior vector gives this maximum. For an occurring selection the coordinate functionals are independent on $V$. Thus $b_J$ is at most the sum $c_t(V)$ of the $t$ largest normal weights by the weight-space argument of IR58 §5. This proves (12).

Under the scalar hypothesis (S) of IR58, its short basis of the dual of $E^\rho$ is also integral for the dual of $E^{\rm pr}$. Its subspace and tensor conclusions hold with the primitive charges by (12), with identical constants and exceptional sets. Unlike the first-residue lattice, the primitive lattice can then be recomputed after arbitrary scalar extension at the same good model places. This is a consequence of the indicated scalar input. The graph calculations alone do not prove (S), nor do they identify the two supported cups in BN-04. The degree bound in (2) is a bound for the charge, leaving the independent height estimate for the modified line open.

## 6. Exact checks

Run `python3 -B computations/CP-IR68/check_boundary.py` at the repository root. [The verifier](../../computations/CP-IR68/check_boundary.py) uses the code of [IR55](../../computations/CP-IR55/check_qwitt.py), [IR65](../../computations/CP-IR65/check_planes.py) and [IR62](../../computations/CP-IR62/check_slopes.py). All calculations use integer arithmetic and Python 3.12.14.

For $p\in\{2,3,5,7\}$, $1\le e\le12$ and all triples of positive contact orders through 10, the program tests the primitive quotient, preservation of the gcd through the successive stratum blowups, and recomputation at relative indices $2,3,p^2$. All 48,000 cases passed.

A second test forms products of $T^b-1$ in the actual basis of $\mathbf Z[T]/(T^N-1)$ for $N=p^H$, $1\le H\le4$, $N\le200$, and products of lengths through 18. It solves the cyclic first-difference equation repeatedly to divide by $T-1$ while the quotient is required to have augmentation zero. The only ambiguity in that equation is a constant vector, uniquely fixed by this condition. It reads the final linear term modulo $N$ and compares with the product of the exponents. All 4,212 tests passed, including 1,764 in degree at least the group order.

Finally the program uses $\pi^e=p$ for $p\in\{2,3,5\}$, $1\le e\le5$, tensor ranks two and three before tensoring, exponents through four, and saturated planes of rank at most three. It computes the **joint** image of the contractions (10) in the original coordinates by embedding every target into the relevant copies of $C/p^H C$ by $\pi^{eH-ak}$ and eliminating over $\mathbf Z/p^H$. Separately it changes to the adapted tensor basis, computes every Plücker minor and maximizes the valuation formula in §5. All 840 pairs agreed, of which 636 gave a length strictly between zero and $kmt$. The deterministic seed is 20261212. These examples test the formulas on the stated inputs. The general claims use the proofs above.

## 7. The absolute modified lattice and the determinant comparison

There is a global version of the construction which separates the two field dependencies in [IR47](49-logarithmic-lines.md). Fix the models and the omitted set there. Use the same nonzero contact ideal $\Gamma$ and write $C^+=\det E$ for the original determinant line. Define

$$
\Gamma_{\rm pr}=\prod_v\mathfrak p_v^{k_v},\qquad
 J_F=\mathfrak D_F\operatorname{rad}(\Gamma)\Gamma_{\rm pr}^{-1}.
$$

With the original metrics at the infinite places one has **equalities of lattices in the same generic line**

$$
C^{\rm pr}:=\det E^{\rm pr}=C^+\Gamma_{\rm pr},
       \qquad C^-= C^{\rm pr} J_F .                              \tag{13}
$$

The first is the adapted basis calculation of (11) in tensor degree one, using the determinant of the full bundle. The second follows from the actual specialized Frobenius image in IR47 (4). In particular $C^-\subseteq C^{\rm pr}\subseteq C^+$, and

$$
\widehat{\deg} C^{\rm pr}=h_{K_X+D}(P)-N^{\rm pr}(D,P),
 \quad \widehat{\deg} C^{\rm pr}-\widehat{\deg} C^-
    =\frac{\log N J_F}{[F:\mathbf Q]}\in[0,\delta_F] .
$$

At omitted places the formula uses the unmarked different, as in IR47. The two inclusions are intrinsic on the trait. Locally they can also be presented by factoring the multiplier in IR47 (4) **after specialization**, through $\pi^{k_v}$ and the remaining integral factor. The uniformizer ambiguity changes those factors by reciprocal units. Divisibility by $T^{k_v}$ before specialization is neither needed nor generally true.

More explicitly, on a chart let $U_P$ be the submodule of the additive group $\mathbf Q$ generated by the rational numbers $n_b/e$, where $e$ is the absolute ramification index. Its positive generator is $h/e$ at contact. Thus $k/e$ is the smaller of one and this generator. This quantity is unchanged in the directed system of all point fields and the lattice at every finite stage is obtained from the first one by scalar extension. In particular $E^{\rm pr}\otimes_{\mathcal O_F}\overline{\mathbf Z}$ in $E_{\overline{\mathbf Q}}$ is independent of the field used to construct it. For each algebraic plane, intersections with its tensor powers commute with further finite extension by flatness, and hence with the direct limit. This gives one modified lattice for the point and every tensor test.

By contrast, for $L/F$ formula (3) gives the exact remaining ideal

$$
J_L=(J_F\mathcal O_L)\cdot
                 \mathfrak D_{L/F}
                 \prod_{w\mid v}\mathfrak p_w^{-(e_{w/v}-1)\epsilon_v}.
                                                                    \tag{14}
$$

The product with the relative different in (14) is integral. It is the unit ideal precisely for extensions unramified at every unmarked finite place and at worst tamely ramified at marked places, by the different criterion. This identifies the entire variation of the specialized minus line. No choice of a splitting of the differential module, or of a representation of a branch on a new field, is required.

[Checkpoint and tests](../../checkpoints/CP-IR68-qwitt-conormal.md)
