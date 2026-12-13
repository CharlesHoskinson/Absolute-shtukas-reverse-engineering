# The secondary Hodge tensor detects the loss of pointed rank

Local deduction for review from [AHE16](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/08-actual-fw-residue-and-tate-curvature-tests.md), [AHE28](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/15-secondary-hodge-jet-and-conductor.md) and the [raw frame](../174/Comparison.md). Use the primitive high-dyadic Frey gaps L+R=H, actual modulus M=d(L)d(R)d(H) and an integral admissible u. In particular d(L)d(H) divides u and d(R)d(H) divides H−u. At an odd prime of a gap d includes that prime once. At the even gap d includes 4 for valuation 4 and 8 for valuation at least 5.

Write
$$
 P=u(u-L)(u-H),\quad J=P'=3u^2-2(L+H)u+LH,
 \quad B=3u-L-H,\quad C=L^2-LH+H^2.
$$
Set q=J/(2M). In AHE28 the coefficient of the secondary tensor in the single-conductor line is −q. In raw coordinates the enhanced residue is
$$
 Z=96(2Cu-(L+H)LH)=96(BJ-9P),\qquad B^2=C+3J.
$$
Both identities follow by expansion. The distinction between the derivative in u here and AHE28's derivative in the Legendre parameter matters.

## Nonvanishing on the whole grid

The three factors of P are divisible respectively by d(L)d(H), d(L)d(R), d(R)d(H). Thus M² divides P and M divides J. At the even gap reflect the roots if necessary to make L or H even. With r=v₂(M), the even gap is divisible by 2^{r+1} and u by 2^r. Thus 2M divides J, as in AHE28.

Suppose J=0. The roots of the derivative of the cubic lie strictly in (0,H), by Rolle's theorem. Write
$$
 H(L-2u)=-u(3u-2L).
$$
At every odd p dividing H, u vanishes modulo p and L is a unit. Both bracketed factors are units, so v_p(u)=v_p(H). If H is even, u is divisible by 4 and L is odd. The first bracket is odd and the second has valuation one, so v₂(u)=v₂(H)−1. Hence H divides 2u. The only interior possibility is u=H/2, where J=−H²/4. This proves q≠0.

## Exact agreement through the discriminant depth

Let p≥5 divide LRH with exponent e, so the raw discriminant has valuation 2e. The two colliding roots are r₁,r₂ and the third root r₃ is distinct modulo p. The lift u is congruent to both colliding roots. In particular B is a unit. Put s=min(v_p(u−r₁),v_p(u−r₂)), allowing v_p(0)=∞. Then 1≤s≤e. If s<e the two differences coincide modulo p^{s+1}, so J has valuation s by differentiating the product. The valuation of P is 2s. If s=e then P is divisible by p^{2e}. The identity for Z gives in both cases
$$
 \min(v_p(Z),2e)=\min(v_p(J),2e).
$$
In particular in the ordered AHE16 frame (μ,b) on S_{2e} the determinant is
$$
 -Z/p\equiv -192 (M/p)B q\pmod p .
$$
This equality is for raw frames. Unit rescalings do not change vanishing. The rank drops precisely when p divides q.

Consequently the product
$$
 D_* = \prod_{p^e\parallel LRH,\ p\ge5} p^{\min(v_p(Z)-1,2e-1)}
$$
divides |q|. For 0<u<H we have |J|<H² by the endpoint values and the minimum −C/3 of the quadratic. Hence D_* < H²/(2M). In particular, if all these primes lose rank, M² < 12H² since their product is at least M/24. This gives a restriction on simultaneous failure, with no height hypothesis.

## Recovering the missing coefficient at the original point

Let X be the integral torsor coordinate, replacing u by u+MX while keeping the curve fixed. Then
$$
 q(X)=q+BX+(3M/2)X^2,\qquad
 Z(X)=Z+192CMX .
$$
For the FW product rule over the polynomial chart, d_FW(pY)=Y^p μ modulo p. Thus the coefficient of the determinant on S_{2e} as a polynomial over the special fiber is
$$
 -\overline{Z(X)/p}^{\,p}
 =-192\overline{(M/p)B}\,\overline{q(X)}^{\,p}.
$$
Indeed D is constant with log coefficient one, so the second column has only a μ component. This computation uses the base and log components of the FW module, with no d_FW X term because of the factor p. The reduction of B is constant along this chart. The ordinary tangent of the displayed determinant vanishes. Its order-p Hasse coefficient at zero (coefficient of X^p) is
$$
 -192\overline{(M/p)B^2}=-192\overline{(M/p)C}\ne0 .
$$
Thus the ordinary derivative q'(0)=B records, after Frobenius and the displayed local unit conversion, the missing coefficient even at a rank-deficient minimum. This is a polynomial identity before evaluating on field elements. Restricting to dual numbers kills X^p. Taking the coefficient uses an order-p neighborhood and does not change the rank of the original two columns at the point.

## The actual real charge

Set a=A_raw/π=4K(t)K(1−t)/(π H), t=L/H. The vertical unit step X=1 has physical norm Ma by AHE12, while the primitive generator of the AHE28 target line has norm Ma². The family of secondary tensors has derivative −B in these frames. Its exact operator norm is therefore |B|a. For any interior lift this is at most 2Ha=O(1+log H) by the real period estimate. No second integral lift is required. The derivative's *value on the integral generator* still costs |B|Ma². As a section of the Hom line the finite divisor is log |B| and its degree is −log a. The local unit B need not be a global unit.

This controls a characteristic-zero linear map on the single-conductor line. It does not bound a p-fold tensor power by the same norm, give a global isometry for the local conversion factors, or put the tensor in the double-conductor line. In particular no positivity for the first Chern deviation, simultaneous marked cup homotopy or independent P0 review is inferred.

## Sharp cost of polarization

The difference between one and two conductor factors can be calculated on the whole integral tangent quotient Λ of [round 174](../174/Comparison.md). Take the primitive horizontal vector v of the chosen lift u and the constant vector E. Use v and −E as basis, so v−XE represents u+MX. Homogenizing the negative q polynomial gives the quadratic form with values in the AHE28 single-conductor line
$$
 Q(x,y)=-q x^2-Bxy-(3M/2)y^2.
$$
Changing u by jM simply translates the second coordinate by jx, so this definition is independent of the reference lift. Its polarization Q(z+z')−Q(z)−Q(z') has matrix
$$
 \begin{pmatrix}-2q&-B\\-B&-3M\end{pmatrix},
 \qquad \det=6Mq-B^2=-C.
$$
For every p dividing M, including 2 and 3 when present, B reduces to the difference of the coinciding root and the third root, a unit. In particular B is nonzero. The polarization is perfect locally there even if the horizontal diagonal loses rank. The formula for the vertical operator norm above is the norm on the displacement lattice, with no choice of norm on all of Λ.

The double-conductor line Hom(B_quot,U_Hodge) tensor Ω_ord sits inside the single-conductor line with index M by AHE28. Its generator has norm M²a². On two vertical inputs the polarization has coefficient −3M, hence −3 in the double line. Equivalently the mixed finite difference of the actual tensor polynomial for integral shifts i,j equals −3ij times that generator. With vertical norms Ma on both source generators the operator norm is exactly 3. This restriction only sees the leading quadratic term. On the full lattice the mixed entry −B forces every scalar integer clearing the double-line denominators to be divisible by M, and M suffices. This obstruction survives every change of integral basis.

In particular, centering the polynomial at the real Chern parameter does give a quadratic remainder of norm 3/2 times the squared physical error. The corresponding displacement need not be integral. The bounded polarization on two integral vertical inputs supplies no lower bound for that remainder. The double line here is the ordinary Hodge tensor product from AHE28, without an identification with the project's marked target.

## Full Hodge metric and the determinant charge

In fact Λ has a natural metric here. Take the actual Hodge extension U and its quotient B_quot in [AHE1–2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/arithmetic-hodge-extension/01-integral-weierstrass-lift-and-certified-size.md). Identify Λ with Hom(B_quot,U) by sending v to the splitting at u and −E to the displacement by M. This is an integral isomorphism since the former projects to 1 and the latter generates the kernel. It is unchanged by the shift of reference lift. Equip it with the induced Hodge metric. The orthogonal splitting at z=Hf has norm one, being an isometry from the quotient, and the vertical generator has norm Ma. These vectors are perpendicular. The physical difference of splittings is the metric on the vertical line, as required.

In the associated real orthonormal frame the full polarization, with the single-conductor target in its unit frame, has matrix
$$
 \begin{pmatrix}-a^2 J(z)&-a B(z)\\-a B(z)&-3\end{pmatrix},
 \qquad \det=-a^2 C.
$$
Here J and B are evaluated as polynomials. The operator norm is O((1+log H)²) since 0<z<H. The inverse has uniformly bounded operator norm by the two-by-two inverse formula, since C≥3H²/4 and aH≥π. These bounds refer to the induced linear map to the dual tensored by the target line S. At finite places the index is exactly C, coprime to M. Taking degrees gives
$$
 \widehat{\deg}(\Lambda^\vee\otimes S)-\widehat{\deg}(\Lambda)
 = \log C - \log(a^2 C)=-2\log a .
$$
Indeed the covolumes of Λ and S are Ma and Ma². The conductor cancels identically, explaining why this well-conditioned comparison alone gives no conductor-height inequality. Passing to the double line via the minimal scalar M leaves the same integral matrix in its new frame and multiplies the real norm by M. The vertical-vertical entry then has absolute value 3M, so this scalar repair cannot have subpower norm on families with M of positive power size.

## Non-scalar bound in the same two-dimensional model

Let h=Ma. For *any* integral bilinear form G on Λ with values in the double line, let d be its determinant in integral frames. Its determinant in orthonormal frames has absolute value |d|h², since the target generator has norm h² and the source covolume is h. Thus a nondegenerate G has operator norm at least h. This is independent of the choice of correction or symmetry. Even without nondegeneracy, a nonzero integral mixed entry with the minimizing lift forces norm at least h/sqrt(1+m²), where m is its physical error. Indeed the minimizing vector has length sqrt(1+m²), the vertical vector has length h, and their nonzero pairing has length at least h².

This excludes a uniform subpower nondegenerate correction on the entire high-dyadic family. Take L=16, R squarefree and congruent to 3 modulo 4, H=R+16 also squarefree (signed parameters R,16). Infinitely many such R exist by the union bound. Among R≤X congruent to 3 modulo 4 the forbidden fraction is at most twice the sum of 1/n² over odd n≥3 plus O(1/sqrt(X)), by counting the two residue classes modulo each odd prime square up to X+16. The main term is less than one. Here M=4RH and h≥4πR. This family need not be in the small-conductor region. The estimate does not exclude a restricted map there or a transfer through a different target.

Conversely when h≤1, any integral matrix with bounded entries in the minimizing basis gives a bounded double-line form. In the orthonormal basis the entries are the original entries scaled respectively by h²,h,h,1 and transformed by congruence with a shear of magnitude m≤h/2. Thus boundedness alone on this region does not detect the first error. Additional compatibility is indispensable.
