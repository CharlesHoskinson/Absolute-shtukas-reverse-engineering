# The first-bottom image on J exceeds the commutator image

Use the signed raw fourth moment of [AP34b](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/17-full-tate-moment-comparison.md) and the subgroup $J$ of [Infinite.md](../019/Infinite.md). For an endpoint write $t$ for the actual half-nome of depth $d$. The three depths are $1,5,2$ by [AP171](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/105-five-finite-gauge-and-exterior-defect.md). The following are **individual** image ideals in the $X^3 b$ monomial coordinate with a fixed Tate generator.

| channel | depth | on cyclotomic commutators | on all of $J$ |
|---|---:|---|---|
| root | 1 | $\mathbf Z_5$ | $\mathbf Z_5$ |
| power | 5 | $5^5\mathbf Z_5$ | $5^3\mathbf Z_5$ |
| second | 2 | $5\mathbf Z_5$ | $\mathbf Z_5$ |

The full-J calculation below uses a finite cyclotomic norm in addition to the commutator. The results concern generic Kummer realizations. Multiplication by the nominal AP34 factor $-1/96$ preserves the ideals. No assertion about the rank of the joint three-character image follows just from the three individual ideals.

## Commutator calculation

Let $\Gamma$ fix all 5-power roots of unity. Choose $g,h\in\Gamma$ dual to the Kummer characters of 5 and 6. Such lifts exist since 5 and 6 are independent modulo fifth powers over the cyclotomic tower by valuation, the first principal digit and the abelian-field argument in [Moment.md](../019/Moment.md). Compactness then gives surjectivity over $\mathbf Z_5$. All principal units have their compatible radicals in the field defining $J$ by [Rank.md](../019/Rank.md). Thus $[\Gamma,\Gamma]\subset J$ and the top coordinate vanishes on $J$.

Write $D_t=\prod_{l\text{ odd}>0}((1-t^l)/(1+t^l))^{l^4}$. The raw top cocycle is $32\kappa(D_t)$ by the monic norm, and the Tate shear is $2\kappa(t)$. Subtracting the cocycle formulas for $gh$ and $hg$ gives the first-bottom value on $ghg^{-1}h^{-1}$ as
$$
256\,d\,\log(D_t)/\log(6).
$$
For any other pair multiply by the determinant in these two Kummer coordinates. Since $D_t=1-2t+O(t^2)$, the exact valuation is $v_5(d)+d-1$. This settles depth one, but supplies only a subgroup at the other depths.

## A scalar descent of the first moment at a finite precision

Let $M=5^n$, $F=\mathbf Q_5(\zeta_M)$ and $\pi=\zeta_M-1$. Write $w=\epsilon t^l$, $m=v_5(w)$, $c^M=w$ with $c$ in the field fixed by $J$, and
$$
H(w)=\prod_{i=0}^{M-1}(1-c\zeta_M^i)^i.
$$
By the signed finite formula in [Signed.md](../019/Signed.md) the first-bottom character modulo $M$ is that of $\prod_{l\text{ odd}>0}(H(t^l)/H(-t^l))^{256 l^3}$. One can truncate at the AP34 bound. For the remaining computations $m\ge n+1$. Choose $D=(1-w)^{1/M}\in1+5\mathbf Z_5$ by the logarithm and put
$$
w_0=1,\qquad w_i=\prod_{j=1}^i(1-D\zeta_M^j)^{-1},\qquad W(T)=\sum_{i=0}^{M-1}w_iT^i.
$$
Then $D W(\zeta_M T)=(1-T)W(T)$ modulo $T^M-w$. The constant equation follows from $\prod_{j=1}^{M-1}(1-D\zeta_M^j)=w/(1-D)$. Write $N=\prod_i W(c\zeta_M^i)\in F$. Telescoping gives
$$
H(w)=D^{M(M-1)/2} W(c)^M/N.
$$
The first two factors are $M$th powers over the fixed field of $J$. All $W(c\zeta^i)$ are units by the following estimates. This argument uses polynomial identities even when $w$ already has a lower radical.

Normalize valuations by $v_5(5)=1$. Put $\delta_i=-v_5(w_i)$. Since $v_5(D-1)=m-n\ge1$,
$$
\delta_i=M^{-1}\tfrac54\sum_{j=1}^i 5^{v_5(j)}\le (\lfloor\log_5 i\rfloor+5/4)i/M,
$$
with equality at powers of 5. Expand $5^{v_5(j)}$ by summing the increments $4\cdot5^{a-1}$ over $5^a\mid j$ to obtain the bound. Thus $v_5(w_i c^i)\ge(m-n-1/4)i/M>0$.

## Exact norm precision

In the product for $N$, choose indices at the $M$ positions. Group tuples by cyclic translation. Only total degree $sM$ contributes, since all other orbit sums vanish by the geometric sum. For a tuple of least period $5^h$, one period sums to $s5^h$. Its orbit contributes valuation
$$
h+sm-5^{n-h}\sum_{\text{one period}}\delta_i.
$$
For $s=1$ the unique type with a single nonzero index per period has index $5^h$, $0\le h<n$. Its root-of-unity factor is 1 by summing positions, since $M$ is odd. Its contribution is $5^h w\,w_{5^h}^{5^{n-h}}$ of valuation $m-5/4$. Every other type has all indices below $5^h$, raising the lower bound by one.

For $m=5,n=3$ all $s\ge2$ contribute order at least $s(5-3-1/4)\ge3.5$. Hence $v_5(N-1)>3+1/4$, so $N$ is a $125$th power by logarithm and exponential. The same applies at higher $m$. For $m=2,n=1$ the $s\ge2$ terms have order at least $1.5$. Only the single $h=0$ term matters to order $1.25$.

For $m=5,n=4$ all $s\ge2$ contribute order strictly above $4.25$. Here are explicit bounds. If $s\ge6$ use $h+3s/4$. For $2\le s\le4$ and $h=0,1,2$ each index is at most $s5^h<5^{h+1}$, giving $h+s(5-h-5/4)\ge5.5$. For $s=5$ and $h=0,1,2$ the bound is $h+5(5-h-1-5/4)\ge5.75$. For $h\ge3$ use $h+3s/4$. Therefore
$$
N\equiv 1+w\sum_{h=0}^3 5^h w_{5^h}^{5^{4-h}}\qquad\text{through valuation }4.25.
$$
In this last sum replacing $D$ by 1 costs at least $1-1/4=3/4$ in relative precision. At both critical pairs $(m,n)=(2,1),(5,4)$ higher rows $l\ge2$ of the corresponding endpoint are $M$th powers in this test: for the single-period terms use $ld-5/4>n+1/4$, and for $s\ge2$ use $s(ld-n-1/4)>n+1/4$.

## Detecting the last digit over the infinite field

At depth two and $n=1$, $N-1$ has valuation $3/4$, or $\pi$-order 3. The signed quotient doubles its leading term up to sign. At depth five the following small truncated computation detects the residual fifth-power obstruction.

Take $n=4$ so $v_\pi(5)=500$. By the displayed norm estimate $N$ has a $125$th root $Y$ by logarithm, and $Y\equiv1+(N-1)/125$ through valuation $1.25$ since $v_5((N-1)/125)\ge3/4$. In $\mathbf F_5[P]/P^{250}$ put $P=\pi$ and $u=5/\pi^{500}$. Define
$$
B_h=\prod_{j=1}^{5^h}\frac{1-(1+P)^j}{P^{5^{v_5(j)}}}.
$$
Each factor means first reducing the numerator in characteristic five and shifting its coefficients down. The discarded lower powers over the integers have valuation at least $500-125>250$ in $\pi$ units. The coefficient calculation is
$$
u=4+2P^{125},\qquad
u^{h+2}/B_h^{5^{4-h}}=4+4P^{125}\quad(0\le h\le3).
$$
For reproducibility, this is finite arithmetic with the following pseudocode, using the truncated ring just specified.

    u = inverse(sum_{j=0}^{249} (−sum_{i=0}^4 binom(125i,j)/5) P^j)
    for h = 0,1,2,3:
        B = 1
        for j = 1,...,5^h:
            k = largest 5-power dividing j
            B *= sum_{i=0}^{249} −binom(j,i+k) P^i
        output u^(h+2) / B^(5^(4−h))

The first line follows from $\Phi_{625}(1+\pi)=0$ by separating its monic term. All denominators of the displayed inverses are units. I checked these four equalities by capped modular convolution. Since $5^{4-h}v_\pi(\prod_{j\le5^h}(1-\zeta^j))=500(h+5/4)$, the sum gives
$$
Y=1+\pi^{375}(w/5^5)(1+\pi^{125})\pmod {\pi^{625}}.
$$
For the signed product the scalar $w/5^5$ here becomes a nonzero residue times the difference of the two sign weights. For the raw signed pair that difference is a unit.

A fifth root of this last unit would have to be $1+\pi^{75}z$ by binomial orders. After removing the nonzero residue scalar, one needs
$$
z^5+P^{200}u z=1+P^{125}\pmod {P^{250}}.
$$
The higher binomial terms start at order 650 before division. Comparing coefficients forces $z_0=z_{25}=z_{40}=z_{45}=z_{48}=1$, all other needed coefficients below 48 being zero. The equality fails first at 248 from $P^{200}u z_{48}P^{48}$. Thus after removing a fifth power the unit has first nonzero $\pi$-digit at $375+248=623$. No fifth power can have that first digit: below $625$ the initial orders of fifth powers congruent to one are multiples of five. At $n=1$ the analogous cutoff is 5 and the detected digit is 3.

Finally these two tests persist on $J$. In either cyclotomic field a class with leading unit digit at $s=3$ or $623$ in this range gives a nonzero class in the $s$th unit-filtration quotient modulo fifth powers. The tame automorphism $\zeta\mapsto\zeta^a$ acts there by $a^s=a^3$ modulo five. In contrast, the kernel of restriction on $F^\times/(F^\times)^5$ to the field fixed by $J$ has only characters $1$ and $a$. Indeed the latter field is generated over $F$ by radical towers of rational numbers and by the cyclotomic tower. The Galois group embeds into the semidirect product of the radical translations $\mathbf Z_5^2$ and $1+5^n\mathbf Z_5$ using compatible roots of 5 and 6. The rational principal unit generator 6 can replace the unit towers by the principal logarithm argument in Rank.md. The translation kernel under projection to the cyclotomic factor is a closed submodule on which tame conjugation acts by $a$. The cyclotomic quotient has trivial tame action. Characters into $\mu_5$ factoring through this group therefore have only the two stated types by restriction to the kernel and then the quotient. Kummer classes killed on $J$ give exactly such characters. No quotient of a tame-stable subspace of these types can carry $a^3$, since the tame group has order four. This proves survival of the fifth-root obstruction. The $125$th power of $Y$ then has order five modulo $625$th powers over the field fixing $J$, which contains all roots of unity. Together with the calculation at $n=3$ this gives the asserted exact depth-five image. At depth two the mod-five test gives the full image.

## Reference changes

For an integral row combination $\sum w_{l,\epsilon} P_l^\epsilon$ in the conventions of [Reference.md](Reference.md), the first-bottom coefficient of each row uses $128 l^3$. At depths two and five only $w_{1,+}-w_{1,-}$ enters the detected leading digit, by the higher-row bound. At depth one the commutator calculation has exactly the same unit test, since higher rows have logarithm of order at least two. Thus a unit difference preserves each image ideal in the table. A zero difference modulo 5 kills the indicated leading digit at depths two and five. At depth one it kills the commutator digit, without ruling out an extra cyclotomic contribution on $J$ from the even rows.

For the AP42 normalization in Reference.md the augmentation connecting term restricts to zero, the cyclotomic term lies in the fourth bottom coordinate, and the sum reference has only even positive rows in coordinate one. The selected alternating class has first-row difference $1/2$ and the moving difference a unit up to its stated normalization. Thus these reference changes preserve the displayed first-bottom ideals wherever those same local formulas and labels are imposed. This last statement is conditional on that identification and does not assign new global labels to the deformed endpoints.
