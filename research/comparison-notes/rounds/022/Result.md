# A depth and unit criterion for the boundary at five

Use the weight-four, three-active-channel hypotheses and integral-image conventions of [Round 21](../021/Index.md), including AP19, AP20, AP42a, AP70 and CB98. Work at the matching place 5. Write t=5^d s for the half-nome, with s a unit. Use the principal-unit coordinate

    L(s) = (1−s⁴)/5 mod 5.

This is additive under multiplication and L(6)=1. Write t₅ for the mixed order on the unscaled basis z, f(z)=1, allowing order +∞ for a zero local image, and a₅ for its global lattice exponent as in [CB98](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/91-compact-support-and-jet-determinants.md). Then the following table decides local primitivity.

| d | t₅=0 exactly when | Otherwise |
|---|---|---|
| 1 | always, by Round 21 | |
| 2 | always | |
| 3 | L(s) ≠ 3s² mod 5 | t₅≥1 |
| 4 | L(s) ≠ 0 mod 5 | t₅≥1 |

In every primitive case a₅=0. In the other cases one must still compute a₅ to infer the index a₅+t₅. Explicit examples below have a₅=0 and strict boundary index. The test concerns the original mixed coefficient. No comparison with a jet cone or assumption of the target degree inequality is used.

## From the marked line to a finite test

For the remaining proof let 2≤d≤4. Write (i,j,l) in cyclic order with i isolated, n=(a,b,−c). Use

    X=ξ_i,     Z=ξ_j+X/2+η,      v=Σ n_r g_r
    v=(n_j−n_l)X/2−n_i Z+n_i η.

The last identity follows directly from Z=3(g_j+g_l)/2. The marked plane is spanned by η and H=X−2n_i Z/(n_j−n_l). In its quotient Z represents (n_j+n_i/2)z, a unit multiple. By [AP70](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/43-mixed-coefficient-quotient.md) the relevant mixed lattice is the image of the entire integral pure cohomology lattice modulo the rational marked plane. Indeed projection of any integral lift to cohomology of the two trivial tops is rationally zero, hence zero integrally. This avoids any assumption about saturating the zero-valuation subspace.

Let T be the ordinary integral Sym⁴ Tate coefficient with final twist one. Both X and ξ_j are globally integral by the difference argument of [Index](../021/Index.md), independent of d. By [Dual](../021/Dual.md), the even combination Z is locally integral. Its cyclotomic term is −31 C/40 with C the modified moment at −1. Its remaining terms are integral positive moments, starting at (3/2) P₂ and continuing at even indices ≥4. Thus η=Z−ξ_j−X/2 is integral as well. The top Kummer valuation takes values d,0,0 on η,X,Z. In particular η can be removed by an integral projection. The divisibility of H modulo five is tested by X since n_i is divisible by five.

Put F=ℚ₅(ζ,u) with ζ a primitive fifth root and u⁵=t. Over ℚ₅(ζ) the extension is cyclic of degree five by the valuation of t. The action on T/5 is a unipotent Jordan block of size five on this cyclic subgroup. Indeed an element taking u to ζu shears the top by twice the bottom, and the iterated fourth difference on the fourth power is 4!·2⁴ times the bottom fourth power, nonzero. Hence T/5 is the regular module there, with zero first cohomology (the kernel of the norm is the image of the difference). Its invariants are the bottom, of tame twist five, so there are no invariants over ℚ₅. It follows that H¹(ℚ₅,T) has no torsion, reduction of its lattice modulo five injects into H¹(ℚ₅,T/5), and restriction from there to F is injective by degree-four transfer and inflation-restriction. This last argument is specific to this coefficient and does not require a large-prime truncation theorem.

## The finite grades

Use [CB27's split root formula](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/17-finite-moment-filtration.md) directly at M=5, without invoking its large-prime conclusion. A positive row P_m of sign plus has grade r given by the Kummer radicand

    D_r(w)=∏_{a=0}^4 (1−w ζ^a)^(a^r),       w=u^m,

with multiplier binom(4,r)(2m)^(4−r)4^r. Negation of w handles sign minus. The tail truncates by AP34. At r=0 the radicand is 1−t^m, a fifth power for d≥2. For 1≤r≤3 divide by the fifth power (1−w)^(Σ a^r). Write π=ζ−1 and h=4−r. The remaining product has leading deviation

    w π^h / h!       of order md/5+h/4.

Indeed in the factors 1−w(ζ^a−1)/(1−w) the linear term has the asserted coefficient by summing powers modulo five. For clarity, the coefficients of π^b for b<h in the product are divisible by five as polynomials in w/(1−w). Expand the log formally through degree three in π. The sums of a^r times any polynomial in a of degree ≤b<h vanish modulo five. At b=h higher powers of w/(1−w) have strictly larger valuation. Lower degrees with a factor five also have strictly larger valuation. No infinite logarithm estimate at a critical point is needed.

F has absolute ramification index 20. A deviation of order >5/4 is a fifth power by log and exp. At order <5/4 and integer depth prime to five it cannot be a fifth power by binomial expansion. Thus the first nonzero grade of X is d−1, with integer depth 25−d from the m=1 odd difference (the two signs add). The coefficient is a unit and larger m do not contribute there. At d=2 the first nonzero grade of Z is 3, with integer depth 21 from m=2 and coefficient a unit. For d≥3 all its grades below the bottom vanish. The bottom constant does not enter lower grades.

Consequently η,H are a primitive independent pair modulo five, and the mixed vector is primitive exactly when Z has nonzero reduction. Indeed Z is then independent of X by grade and of η by valuation. If Z vanishes the mixed image is divisible by five. This proves the depth-two row.

## The bottom calculation for d=3,4

At r=4 the a=0 factor is absent and the four other exponents are 1 modulo five. Thus D₄(w) represents (1−w⁵)/(1−w). All even m≥4 disappear by the fifth-power threshold. The m=2 term at d=4 disappears as well. At d=3 put y=u²/5, so y⁵=5s². In F,

    (1+y)⁵ ≡ (1+u²)(1+5s²)     modulo units of order >5/4,

since 5y=u² and the omitted binomial terms have order ≥7/5. Therefore D₄(u²) has the class of (1+5s²)⁻¹. Its multiplier (3/2)4⁴ is −1 modulo five. The net positive contribution is κ(1+5s²), with principal coordinate s².

By [Bottom](Bottom.md) the constant has class κ(5). A short second derivation uses the finite trace at +1 with the identity root omitted and weights (4a)⁴. At −1 replace 1+ζ_M^a by (1−ζ_M^(2a))/(1−ζ_M^a) for a≠0, the zero weight being zero. Reindex on the root scheme. This gives C=(2⁻⁴−1) times the positive trace at each precision. The positive traces are compatible by the norm identity and the zero weight above the omitted identity. At precision five the positive trace is κ(5) by Φ₅(1)=5. Dividing the scalar by five and multiplying by −31/8 yields 1 modulo five.

The kernel on rational fifth-power classes upon restriction to F is precisely the span of t, by degree-four transfer and Kummer theory over ℚ₅(ζ). Thus κ(5) restricts to −L(s)/d times κ(6), which remains nonzero. The total coefficient on κ(6) is s²−L(s)/3 for d=3 and −L(s)/4 for d=4. This proves the table, including its vanishing direction. The exact positive exponent in the vanishing cases is left open.

## Strict index examples

Use x=c/a, so i=c and by the inverse modular parameter t=x/16+O(x²) over ℤ₅. For c=5^d and d≥2 this gives s=(16a)⁻¹ modulo 25. All entries below have an active odd prime of depth prime to five in each channel.

| a | b | c | s mod 25 | L(s) | t₅ |
|---:|---:|---:|---:|---:|---:|
| 17 | 108 | 125 | 8 | 1 | 0 |
| 18 | 107 | 125 | 2 | 2 | ≥1 |
| 17 | 608 | 625 | 8 | 1 | 0 |
| 23 | 602 | 625 | 7 | 0 | ≥1 |

For each channel use [AP19's valuation row](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md) at such a prime. Passing to a split Tate field costs at most a factor two, a 5-unit. Thus every integral indexed class has all three coordinates integral at 5. By the CB41 formula with denominator three its f-value is integral. Conversely ξ_j/n_j gives an integral representative of z. AP70.3 now gives a₅=0 in each example. Without that extra residue hypothesis one still has a₅≤0 by the representative and a₅+t₅≥0 by integral localization. In particular t₅=0 always forces a₅=0. The two strict examples disprove a uniform unit boundary index at five. They alone give no asymptotic obstruction to sublinear error.
