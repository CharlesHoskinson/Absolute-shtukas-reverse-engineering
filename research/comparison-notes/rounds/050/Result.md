# A sharp contact bound for polynomial Frey lifts at the symmetric shape

**Local deduction pending review.** Use the grid and normalization in [AHE14](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md) and [IR30](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/628bd329fae52d59274ebb1dc54757d0c7f721d0/research/independent/32-cubic-hodge-obstruction.md). Let L,R,H=L+R,u be fixed rational polynomials in x. At infinitely many integer x tending to infinity assume L,R,H are primitive positive integer gaps of the high-dyadic family and u is an integral admissible shadow numerator. In fact we need only

    rad(L) | u,   rad(R) | H−u,   rad(H) | u

at these specializations. Assume H grows, L/H tends to 1/2, and u/H tends to 1/2. The latter is necessary for physical size tending to zero on this shape. Let n=deg H. Then

1. Some fixed prime dividing n has depth proportional to log H along a subsequence. In particular this construction cannot keep every fixed prime at sublinear depth.
2. The specified lift has log size at least −(2/3) h_F − O(1). The cubic family in IR30 attains this rate. In degree three the polynomials have precisely that form up to scaling, affine reparametrization and reflection.
3. More exactly, let a,b,c be the orders of vanishing at infinity of L/H−1/2, u/H−1/2, (u−L)/H respectively. Then a+b+c ≤ n.

The same conclusion holds for a fixed rational function u over the rationals taking integral values along the sequence. Divide it into a polynomial plus a proper fraction. The polynomial values have bounded denominators on integers and the fraction tends to zero, so the latter must vanish identically.

This concerns one fixed polynomial lift. The minimizing integer on each grid could vary outside this class. It gives no bound on that minimum or on the independent degree inequality.

## Only one exceptional root

The gaps are pairwise coprime as polynomials. A shared nonconstant factor would have unbounded integer values after clearing denominators, dividing a fixed multiple of the specialized gcd. Each gap has degree n. None of 2L−H, 2u−H, u−L vanishes identically. The first conflicts with primitivity. The second would force every odd prime of LR to divide H, making L and R coprime powers of two. One would then be one, contrary to growth. The third forces rad(H) to divide L.

Call a root exceptional if it is a root of L, R, H respectively and fails to annihilate u, H−u, u respectively. The set is Galois stable. Let E be the primitive squarefree integer polynomial of those roots. Every prime factor of E(x) on the sequence belongs to a fixed finite set. Indeed for each irreducible factor the corresponding gap is divisible by it after clearing denominators. Outside the denominator primes the grid forces the corresponding numerator to vanish modulo that prime. Bézout then puts the prime in a fixed nonzero resultant.

If deg E≥2, homogenize E and multiply by the homogenizing variable. This gives a squarefree binary form of degree at least three taking values supported on a fixed finite set at infinitely many primitive pairs (x,1). This contradicts [Mahler's theorem, Evertse chapter 9, Theorem 9.4](https://pub.math.leidenuniv.nl/~evertsejh/dio17-9.pdf), allowing either sign. Thus there is at most one exceptional root.

## The differential identity

Consider the rational function

    P = (u/H) L′/L + ((H−u)/H) R′/R .

At a root of L or R the possible pole is simple and disappears at every nonexceptional root. At a root of H of multiplicity m, write P=R′/R+(u/H) W/(LR), with W=L′R−LR′=L′H−LH′. The order of W there is m−1, so again the possible pole is simple and disappears if u vanishes. At infinity P=n/x+O(x⁻²). Hence there must be exactly one exceptional root α, rational, and P=n/T where T=x−α. This proves

    LR J = T (u−L) W,       J=nH−TH′.

At every root of H, the product Tu vanishes. Consequently H divides TuH′ and also (2u−H)J. Neither W nor J is zero, since L/H is nonconstant and u differs from L. The degree of W is 2n−a−1 by differentiation of L/H. Taking degrees in the identity gives deg J=n−a−c. By divisibility n≤n−b+deg J. This proves the sum bound. The [Lean file](../../formal/ShadowOrder.lean) checks the elimination, divisibility transfer and degree argument given the polynomial inputs.

## Which prime gets deep

Let m be the multiplicity of α in its gap. The residue of P gives the following exact values at α, according to the exceptional gap.

| gap | value equal to n/m |
|---|---|
| L | u/H |
| R | (H−u)/H |
| H | u/L |

For H use W=L′H−LH′ and R(α)=−L(α). The primitive linear factor of α has size comparable to x with prime support in a fixed finite set. Along a subsequence one fixed p therefore divides its values to depth at least a positive multiple of log x. Then x converges p-adically to α and the exceptional gap has valuation m times that depth up to a constant. By primitivity the denominator of the indicated ratio is a p-adic unit at those specializations. Its numerator is in pℤ_p by the grid. Taking the limit gives v_p(n)>v_p(m). In particular p divides n.

## From contact to physical size

Use IR30's analytic functions f,w. The order of f(L/H)−u/H is min(a,b). Only a=b needs justification. By Legendre's relation and IR30's differentiation formula,

    f′(1/2)=1/2+2w(1/2)²,     w(1/2)=π/(4K(1/2)²).

For the parameter convention of IR30, K(1/2)=Γ(1/4)²/(4√π). Indeed substituting sin θ=√2 z/√(1+z²) gives √2 times the integral of (1−z⁴)^(−1/2) from zero to one, then use the beta integral and reflection. By [Chudnovsky's theorem, Waldschmidt Corollary 33](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/SurveyTrdceEllipt2006.pdf), π and Γ(1/4) are algebraically independent. Thus the derivative is transcendental and the rational leading terms cannot cancel. As c≥min(a,b), the sum bound gives 3 min(a,b)≤n. Since w stays positive and h_F=(n/2) log x+O(1), the asserted lift bound follows.

## Rigidity for cubics

If n=3 then a=b=c=1 and J is linear. In coordinate T the quadratic coefficient of H vanishes since deg J=1. Equality in the divisibility bound makes (2u−H)J a nonzero constant times H.

Suppose H(0)≠0 in this coordinate. The root of J is a nonzero repeated root of H. After a rational rescaling of T and all gaps we have H=(T−1)²(T+2). Reflect L and R, u and H−u if needed so L has the exceptional root zero. Every other root of LR annihilates the quadratic u−L. Thus either L=T³/2 or R has only one distinct root. In the first case R=T³/2−3T+2 has three distinct roots, impossible. In the second R=(T−d)³/2 with rational d, and d³=−4, impossible as well.

So H(0)=0. Both cubics L,R have all their roots among the two roots of u−L. They are relatively prime and have equal leading coefficient. Hence L=k(T+d)³, R=k(T−d)³ for nonzero rational k,d, using the vanishing quadratic coefficient of H. Now J is proportional to T, so u/H=1/2+b₀/T. At T=−d this must vanish, forcing b₀=d/2. This is the IR30 shape with D=T/d. This classification concerns the polynomials, with the integral specialization conditions still to be imposed.
