# One cubic controls the deep residues of three different quotients

Local deduction for H-004. Inputs are [AHE14](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md), [AHE16](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/08-actual-fw-residue-and-tate-curvature-tests.md), [AHE27](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/14-three-isogeny-dyadic-transport.md) and the [source calculation](../175/Secondary.md). Independent review pending.

Let the translated Frey roots be 0,L,H with R=H−L, primitive positive gaps, and even gap divisible by 16. Take any admissible u of grid step M=4N. Write y_i=u−r_i for the three roots r_i and set

    P=∏y_i,   J=P′,   B=Σy_i,   X=2BJ−3P,

where the derivative is in u. For p≥5 dividing a gap h with exponent e, take the degree-two quotient whose kernel root is the third root r, away from the colliding pair. Write Z′_p for c₆′−T′c₄′ of the transported lift in the raw quotient frame. The subscript matters because different primes can select different curves.

**Claim.** The target smoothing depth is 4e and

    min(v_p(Z′_p),4e) = min(v_p(X),4e).                           (1)

If 0<u<H then

    ∏_{p≥5, p|LRH} p^{min(v_p(Z′_p),4e)−1} ≤ |X|/(4M) < 5H³/(4M).  (2)

Among universal homogeneous polynomials in the three y_i of degree at most three, even one direction of (1) forces a scalar multiple of X or zero. This last assertion uses all admissible lifts, including exterior ones.

## Local calculation

Call the other roots x,y with h=y−x>0. Put b=2r−x−y, t=2u−x−y. In the kernel chart the source coefficients are b and (r−x)(r−y). The quotient has coefficients −2b and h². Its discriminant is 256(r−x)(r−y)h⁴. AHE27 sends the splitting coefficient to m′=2(r−u)−b. Thus T′=12m′+8b=8b−12t. Expanding gives

    W=Z′_p/192=t(4b²−3h²)−bh²,
    8X=W+15t²(t−b).                                             (3)

Indeed twice the three root differences are t+h,t−h,t−b. The grid forces p|t and primitivity gives p∤b. Each right side in (3) has the form ts−bh² with s a unit modulo p. If either vanishes modulo p^j for j≤4e then t² vanishes there by squaring ts≡bh². The two right sides therefore vanish together. All frame factors are units at p.

This compares the actual transported rational lift locally at p. AHE27 imposes an additional dyadic parity condition for the kernel away from the even collision. If that condition fails the corresponding lift is only locally integral at odd bad primes. Even when all three are integral, none is assumed to minimize on its target.

## Global bound

By the grid, M² divides P and 2M divides J. Thus 4M divides X. Each p in (2) occurs just once in M. For nonvanishing choose the largest odd gap G, at least H/2. In (3) with h=G, if X=0 then G² divides t. Indeed G divides t and the coefficient 4b²−3G²+15t(t−b) is prime to G. But |t|<2H<G² since H≥17. At t=0 equation (3) gives 8X=−bG²≠0, since an odd gap has no integral midpoint. Hence X≠0. On the interval |B|≤2H, |P|≤H³/4 and |J|<H² by its endpoint values and minimum −(L²−LH+H²)/3. This proves (2).

## Why there is no lower-degree substitute in this class

Let U be a homogeneous rational cubic such that p³|Z′_p implies p³|U whenever e=1, away from a fixed finite set of primes. Denominators can be cleared. Fix the kernel index k, and let i,j be the other two indices. Modulo p³ prescribe

    y_k=1,   y_i=p/2−p²/16,   y_j=−p/2−p²/16.

Here h=p, t=−p²/8 and b=t−2 modulo p³, so W vanishes modulo p³. These jets occur on genuine grids for every sufficiently large p. In root order (0,L,H), prescribe u=y₁, L=y₁−y₂, H=y₁−y₃ modulo p³. Take positive L divisible by 16 of exact valuation four, then H>L congruent to 3 modulo 4 and to 1 at every odd prime of L other than p. These choices are possible by CRT. The gaps are primitive and the signed model has a=H−L and even parameter L. The specified u meets the grid at p, so it extends by CRT at all remaining primes. If needed impose u=0 modulo 8 for simultaneous dyadic transport.

Consequently the constant, linear and quadratic coefficients in the displayed substitution with indeterminate p must all vanish. Otherwise the first nonzero coefficient is a unit at almost every prime, contradicting divisibility by p³. Doing this for every k eliminates pure cubes and equates the two coefficients of y_k²y_i and y_k²y_j. Write the remaining form as

    U=Σ_k A_k y_k²(y_i+y_j) + D y₁y₂y₃.

The quadratic condition is −A_k+2(A_i+A_j)−2D=0 for each k. Subtracting gives equal A_k, hence 2D=3A_k. This is precisely the line spanned by X. A lower-degree solution would give a cubic solution upon multiplication by a power of y₁. Since X is not divisible by y₁, the lower-degree solution must vanish.

## Sharpness and scope

At L=16,H=23,u=1195448 the kernel at 0 transports integrally. At 7 the source J has valuation two, X has valuation four and Z′ has valuation at least five. Thus (1) cannot universally be extended by one digit. This exterior example concerns residues only.

The [Lean lemmas](../../formal/QuotientResidue.lean) check (3) and divisibility transfer given a Bézout witness. The [exact replay](check.py) also tests the bound and the rational Taylor equations. The global proof and uniqueness argument are on paper. Equation (2) limits simultaneous deep vanishing. A small real Hodge error has not been shown to force any such vanishing. A universal lower bound on the minimum remains open.
