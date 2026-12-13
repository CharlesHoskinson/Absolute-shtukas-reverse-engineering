# A common integral tangent for the Frey connection and the thick residue

Local reconstruction based on Brox's [AHE8](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/04-reduced-residue-moduli-atiyah-and-family-obstruction.md), [AHE12](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/06-arithmetic-atiyah-blowups-and-pole-intersections.md), [AHE14](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md) and [AHE16](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/08-actual-fw-residue-and-tate-curvature-tests.md). Review pending.

## The relative chart

Let L+R=H be primitive with even gap of valuation k≥4. Assign d_p=p at odd primes of LRH and d₂=4 for k=4 or 8 for k>4. For each gap n let d(n) be the product over its primes and put (A,B,C)=(d(L),d(R),d(H)), M=ABC. Write e_p for the exponent in LRH.

Take one variable Y_p per prime at the section Y_p=d_p and an invertible variable q at 1. Replace each gap n by the monomial
$$
 X_n=q\prod_{p\mid n}(p^{e_p}/d_p)Y_p
$$
and impose X_L+X_R=X_H. This hypersurface is smooth along the section. For every residue characteristic there is a nonunit gap n coprime to it, and differentiation in a variable of n gives ±n/d_p, a unit there. Here and below a nonunit gap means an integer greater than one.

Let (α,β,γ) denote the three logarithmic velocities. The image of the integral relative tangent is exactly
$$
 \Lambda=\{Aα,Bβ,Cγ\in\mathbb Z,\quad Lα+Rβ=Hγ\}.
$$
Indeed the rate at n is q' plus the sum of Y'_p/d_p for its primes. These fractions span (1/d(n)) times the integers by coprimality. If one gap is 1 use its required integral rate as q'. The kernel consists of velocities invisible on all three gaps. This construction varies prime powers as independent parameters. It does not define a derivation of the integer base or replace the prime weights in [Pasten's problem](../173/PrimeNorm.md).

Let u₀ be any admissible lift, so AC divides u₀ and BC divides H−u₀. By the [integral rate calculation](../172/Differentials.md), a basis of Λ is
$$
 E=(1,1,1),\qquad V=(H-u₀,-u₀,L-u₀)/M .
$$
In particular there is no saturation multiplier in this relative realization.

## Integral duality and the real error

Use raw roots 0,L,H, shape t=L/H, and lift (x−u)w. By AHE12 the projected connection on the squared Hodge line in the normalized frame has form (u/H−t)dt/[t(t−1)]. The raw frame is H^{-1} times that frame. Since dt=t(1−t)(α−β), its raw form on the tangent is
$$
 F_u=(t-u/H)(α-β)-γ=-β-(u/H)(α-β).
$$
Thus F_u(E)=−1 and F_u(V)=(u₀−u)/M. Consequently actual admissible lifts correspond bijectively to integral functionals taking −1 on E. Horizontal primitive vectors for these lifts are V−jE for u=u₀+jM.

The raw Chern form at the real point is F_{Hf(t)} with f as in AHE14. Its value on V−jE is (u−Hf)/M. With A_t=4K(t)K(1−t), the full size of this lift is exactly
$$
 \frac{M A_t}{\pi H}|F_{Hf}(V-jE)|.
$$
The prefactor is fixed by the actual hyperbolic norm, including the dyadic lattice. This is a comparison on the quotient of a relative tangent space.

## Evaluation on the thick pointed chart

Fix p≥5 dividing LRH, with gap exponent e. For any representative of V the weight w=Y'_p mod p is forced. It equals p times the velocity of that gap reduced mod p, hence respectively H, −H or L divided by M/p modulo p according as p divides L,R or H. Each is nonzero. Integral translations by E leave it unchanged.

Write c₄=16(L²−LH+H²), c₆=64(L+H)³−288(L+H)LH, T=4(L+H)−12u and Z=c₆−Tc₄. The discriminant coordinate D=c₄³−c₆² has depth 2e. On AHE16's pointed chart S_e the log coefficient of the squared connection modulo the base FW direction is −Z/(3c₆), since the depth ratio is two. For any integral u,
$$
 p F_u(V)\bmod p = -w Z/(3c₆)\bmod p .
$$
Indeed Z=96[2u(L²−LH+H²)−(L+H)LH]. At p dividing L,H respectively, c₆ reduces to 64H³,64L³ respectively. At p dividing R it reduces to −64H³. Substitution gives (u₀−u)/(M/p) in all three cases. Thus the characteristic-zero evaluation gives the thick coefficient paired with a unit even if p divides e. The verification uses separate evaluations at the section. There is no claim that passing through the reduced chart recovers that coefficient or that the two full complexes are isomorphic.

## Simultaneous rank and its cost

For an admissible u, on S_{2e} the AHE16 determinant in the ordered basis (μ,b) is −Z/p mod p. On replacing u by u+jM its change is
$$
 -12c₄(M/p)j\pmod p .
$$
The slope is a unit. Hence two consecutive lifts collectively generate the second direction at every such p, even when either lift alone loses rank. In fact the difference of their second columns is a unit multiple of μ everywhere, while the first column has log coefficient one.

One can also choose two consecutive lifts each of full rank at all these primes. Let s count the primes p≥5 dividing LRH. For each p avoid two classes of j. In an interval of length B the allowed count differs from B times the product of (1−2/p) by at most 3^s by inclusion-exclusion and CRT. Taking B=6^s gives positive count since every p≥5. As M≥(s+1)!, this costs M^{o(1)} steps. Starting at the real minimizer, each selected size is at most the minimum plus 6^s M A_t/(πH). This is an additive bound. The charge may overwhelm a small minimum.

There is a matching obstruction for any construction that pays for two ordinary lifts separately. The vectors V−iE and V−jE generate Λ exactly when |i−j|=1, by their determinant. Write h=M A_t/(π H) for the spacing and m for the smallest physical size. Among all integral basis pairs of this form the minimum possible sum of sizes is h and the minimum possible maximum is h−m. Indeed the two nearest grid points bracketing the real target have distances m and h−m and form a basis, also when the target is itself a grid point. Every other choice of distinct points must pay at least the second smallest distance in maximum and at least the spacing in sum. Consequently joint generation alone cannot give a lower bound on m from a lower bound on the sum.

## Counterexample at the real minimum

Take signed Frey parameters a=243, b=21632. Then L=21632, R=243, H=21875=7·5⁵ and (A,B,C)=(104,3,35). All lifts are u=18200+j·10920. The [interval check](check.py) gives sizes in (3.835,3.836), (0.187,0.188), (3.460,3.461) for j=−1,0,1. The absolute value of an affine function grows beyond these neighbors, so the central lift is the unique minimizer.

At p=5 the depth is 10. The reduced log test vanishes identically. The thick log test detects admissibility, yet at the minimizer Z/5 vanishes mod 5. Even the chart S_{10} therefore has zero determinant there. At j=1 the digits Z/p at 5,7,13 are 2,6,3. This lift has full rank everywhere under consideration, but its size exceeds one. This refutes automatic simultaneous rank at the physical minimum. It does not disprove an asymptotic height bound.

For the low-dyadic family there is no rational minimum to which the above argument applies. A gap p^e of bounded exponent comparable in size to H already gives radical growth by H^{1/e} up to constants, so the fixed-exponent unit exceptions in the unweighted norm problem need no separate proof for AHE7. The small-radical cases and the independent lower bound on the Chern evaluation remain open.
