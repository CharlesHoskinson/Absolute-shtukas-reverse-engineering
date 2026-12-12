# Round 5 — Two Frobenius lifts on the pure Tate connection

The answer depends on what must be preserved. A horizontal map of the pure bundles alone selects no arithmetic lift. If one also requires a compatible family of reduced complementary lines along the power orbit, that family is forced to be the flat line. A second obstruction appears for the other Frobenius lift on the unscaled disk.

## Classifying the maps

Use the [Round 4 normalization](../004/Result.md) at p≥5. Write q(X)=X²U(X)/256 with U in 1+X Z_p[[X]]. In the Tate frame (b,ω) the pure connection has ∇b=0 and ∇ω=b dlog q, using [AKS37](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/103-marked-pencil-and-tate-hodge-interface.md). Allow the constant unramified splitting extension. All our maps act linearly after pulling back by the displayed variable substitution, fixing constants. We classify horizontal maps Φ from the pullback connection to the original one over the characteristic-zero formal disk. This is a necessary local calculation for proposals using such maps. We do not assume these substitutions induce a given crystalline comparison.

Take either of the [RA194](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/7e6ff83ca03c718f100e364259b7736fd7bf13e4/research/relative-addition-geometry/82-hodge-residue-and-frobenius-jet-cost.md) substitutions

    φ₀=X^p,               k=p,    a=1,
    φ₁=1−(1−X)^p,         k=1,    a=p,

where aX^k is the leading term at zero in characteristic zero. Set

    Gφ = 2 log(φ/(aX^k)) + log U(φ) − k log U(X).

These are formal logarithms of series with constant term 1. Every generically invertible regular horizontal matrix in this frame is

    Φ = C [[1, g+Gφ], [0, k]]

for constants C≠0, g. Indeed a horizontal image of the pulled-back b has constant ω coefficient, which must vanish by the residue 2 of dlog q. Its remaining coefficient is constant C. The image of the pulled-back ω has constant ω coefficient by horizontality, and comparing residues forces that coefficient to be kC. The remaining differential is C(dlog q(φ)−k dlog q)=C dGφ. This proves both necessity and sufficiency. In particular with C a unit the determinant valuations are 1 and 0 respectively. A common scalar normalization cannot change their difference. Even allowing different scalar factors over an unramified base, the second determinant has even valuation, so cannot have valuation one.

## Sharp denominators on the original disk

For φ₀ the off-diagonal series G₀ belongs to pX Z_p[[X]]. Indeed U(X^p)/U(X)^p is 1 modulo p, and the logarithm preserves divisibility by p. For φ₁ the exact smallest exponent e such that p^e G₁ has integral coefficients through degree N is

    e(N) = max( {0} ∪ {m+v_p(m) : 1≤m≤floor(N/(p−1))} ).

To prove this write φ₁/(pX)=A+X^(p−1)/p where A is an integral polynomial with constant 1. Then

    G₁ = log W + 2 sum_{m≥1} (−1)^(m+1) X^(m(p−1)) A^(−m)/(m p^m),
    W = A² U(φ₁)/U(X).

The nth coefficient of log W has valuation at least −v_p(n), by the integrality of W'/W. For n≤N this loss is at most floor(N/(p−1)), since p^j≥j(p−1) for j≥1. The sum has loss at most e(N). For each strict new record m+v_p(m) take n=m(p−1). The leading coefficient from that summand has exactly the record loss, all earlier summands have smaller loss and log W loses at most v_p(m). This proves sharpness including plateaus.

Thus no nonzero constant multiple of any invertible horizontal matrix for φ₁ has bounded denominators over the full unscaled series ring. This conclusion persists under basis changes with both matrix and inverse bounded, since they would otherwise convert a bounded comparison back to one in this frame. The rank-one singular maps are outside this exclusion.

The radius distinction is sharp. Substitute X=tY with v_p(t)=s≥0, keeping the original frame and pulling both bundles back along this substitution. If s>1/(p−1), the nth coefficient of G₁(tY) has valuation tending to infinity by the bound above. If s≤1/(p−1), take m=p^j. This is a strict record and the valuation at n=m(p−1) equals m((p−1)s−1)−j, unbounded below even at equality. In particular X=pY gives coefficients in pZ_p, since n−e(n)≥1 for n≥1 by m+v_p(m)≤2m and p≥5. The substitution changes the integral chart. Control on it gives no bounded matrix on the original disk.

## Rescaling cannot retain both properties

There is an extra arithmetic cost to the radius remedy. Work over a finite extension, with source coordinate X=tY and target coordinate X'=t'Z, where the scalars have nonnegative valuations s,s'. Ask that Z=φ₁(tY)/t' be integral with reduction a nonzero multiple of Y^p. This necessary condition for the usual relative power map requires s'=ps by the leading coefficient. The linear term then has valuation 1−(p−1)s, which must be strictly positive. Hence s<1/(p−1), incompatible with bounded horizontal transport. At equality the reduction has a nonzero linear term too. For s>1/(p−1) the required scaling makes that term nonintegral. Taking t=t'=p instead makes the entire reduction zero. This calculation concerns the actual scaled coordinate maps, even though the connection alone can be restricted to a smaller radius. In contrast φ₀ permits t'=t^p and an integral normalized horizontal map. The exclusion covers these scalar disk charts and the stated frames. It gives no assertion about arbitrary new logarithmic models.

## Coordinate-independent obstruction for pointed disks

In fact the incompatibility does not require scalar changes. Let O be a complete discrete valuation ring of mixed characteristic (0,p), with fraction field K. Use two pointed pure Tate frames with parameters q_s=c_s Y² V_s(Y) and q_t=c_t Z² V_t(Z), nonzero constants in K and integral unit series V_s,V_t. Let Z=F(Y) be integral, F(0)=0, of order 1≤k≤p over K and order p over the residue field. If an invertible horizontal comparison has bounded denominators over O[[Y]], then **k=p**.

Indeed the residue calculation above gives an upper-right entry, after constant normalization, with derivative

    2 A'/A + F' V_t'(F)/V_t(F) − k V_s'/V_s,     A=F/Y^k.

Here prime on V means differentiation in its own variable. A bounded series has bounded derivative, and the last two terms are integral. Hence B=A'/A is bounded. Since A has nonzero reduction, B must even be integral. Otherwise multiply A'=AB by a minimal positive power of a uniformizer making B integral. Reduction gives zero on the left and a product of two nonzero power series on the right. If k<p, the reduction of A has order r=p−k between 1 and p−1. Its derivative has order r−1, whereas the reduction of AB has order at least r. This contradiction proves the claim.

For the standard power reduction F≡Y^p and V_s=V_t=V with coefficients in Z_p and V(0)=1, **k=p also suffices**. Indeed A≡1 and V(F)/V(Y)^p≡1 modulo the maximal ideal. For either unit W the series log W converges with bounded coefficients because the mth term has uniformizer order at least m−e v_p(m), tending to infinity for fixed ramification index e. Take 2 log A + log(V(F)/V(Y)^p) as the upper-right entry of the normalized comparison with diagonal 1,p. The derivative identity proves horizontality. This gives a bounded inverse after inverting p. For arbitrary unrelated units no converse is claimed.

Orders over K are unchanged by pointed coordinate isomorphisms, including nonlinear ones. Thus no reparametrization keeping characteristic-zero order one, special order p and the stated pure Tate frames with integral unit factors can rescue φ₁. The argument does not address models that change the boundary divisor, connection or rank.

## Three-cusp consequence

Consider a degree p self-map of the projective line in characteristic zero with integral good reduction equal to the power Frobenius, fixing the three marked points 0,1,∞ individually. At each mark use the same pointed parameter on source and target, respectively X, 1−X and 1/X. Suppose the pure connections there have the two Tate presentations just specified, with bounded invertible horizontal comparisons in all three charts. This is impossible. At every mark the characteristic-zero order must be p. Order p at infinity uses up the full pole divisor, hence the map is a polynomial. Order p at zero makes it a constant multiple of X^p. Fixing 1 forces that constant to be 1, and the derivative there is p≠0.

This corollary concerns a single global degree p map respecting all marks and the stated local frames. It permits separate local lifts, correspondences, and models with different boundary data as alternatives to investigate. In particular the original pair of substitutions is not assumed to be one map.

## Transporting a reduced splitting along the power orbit

At a point x in pZ_p other than zero a reduced line is generated by b+f(x)ω with f(x) in pO, where O is the unramified valuation ring. In the Legendre normalization f=(T−T_flat)/(12s_L), with s_L the unit denoted s in Round 4. This follows by dividing η_L+Tω_L/12 by r there. Thus the reduced condition and all congruence depths are preserved.

Suppose g is integral for φ₀. Write x_i=x^(p^i). Assume Φ carries each line at x_{i+1} to the preceding one, possibly only modulo p^M in the normalized affine coordinate. This means, after cancelling C,

    f_i ≡ p f_{i+1}/(1+(g+G₀(x_i)) f_{i+1})  mod p^M.

The denominator is a unit. After n steps from a reduced terminal line one gets v_p(f₀)≥min(M,n+1), by induction. This estimate is sharp for exact finite chains with terminal coefficient of valuation one. For an infinite exact chain f₀=0, with no continuity or analytic interpolation assumption. In particular an invariant reduced line family along the orbit is forced to coincide with the regular flat complement. The converse holds because the first column preserves b.

For d=v_p(x) it already suffices to take n=2d−1 steps with M≥2d to force the midpoint congruence. For one ordered high-dyadic grid lift satisfying this at each active p≥5, the [three-chart criterion](../../phase2/Report.md) gives J=1. The [finite exclusion](../001/Result.md) then rules out such a lift through H=2^256. No relation between different p-adic choices at the other orbit points is needed. For a single step at d>1, arbitrary reduced endpoint values only force depth two. That is insufficient for the midpoint test.

## Scope and checks

The two arguments concern distinct requirements. An individual integral map for φ₀ exists with C=1 and g=0. It does not make a given rational splitting invariant. The map for φ₁ with these constants works on X=pY but lacks bounded coefficients on X itself. Neither calculation rules out different source and target lattices with unbounded changes, maps into mixed objects, or the weaker requirement of separate splittings at the three original points. The arithmetic comparison plan still needs an independently justified map and real norm.

[Exact checker](check.py) computes coefficients by triangular division of logarithmic derivatives without expanding the proof's log sum. It tests both lifts for five different polynomial units at four primes, including plateaus and record degrees. [Run record source](check.py) contains 7,520 prefix comparisons and 4,352 checks of scalar rescaling over ramification indices through 32. The proof applies to all integral U as specified. The polynomial fixtures are diagnostic examples. The following section identifies the algebraic part checked in Lean.

## Extension to arbitrary orders and Lean verification

The simple argument in characteristic p only forces p to divide the excess order. A divided derivative argument gives equality for **every** special order m≥k, including m=p^a. Retain the mixed-characteristic hypotheses above. If a bounded horizontal comparison exists then again A=F/Y^k satisfies a cleared equation π^t A'=A D with D integral, π a uniformizer, and t≥0. Its reduction has order m−k. Since the quotient by π of the power series ring is a domain and A has nonzero reduction, one cancels π^t to get A'=A B with B integral.

By the product rule A divides every iterated derivative A^(n). The derivative is also divisible by n! coefficientwise, since the coefficient of degree j is n! times binomial(j+n,n) times the coefficient of degree j+n of A. Write A^(n)=A D_n. Because n! is a unit times a power of the prime π in this ring, n! divides D_n. Taking constant terms and cancelling n! shows that A(0) divides every coefficient of A. For m>k this contradicts the unit coefficient at degree m−k, because A(0) is then a nonunit. Therefore k=m. In particular the three-cusp impossibility above works unchanged for every power p^a with a positive, for maps of that degree reducing to the corresponding power map.

[Lean source](../../formal/Contact.lean) and build and axiom report. The theorem Shtuka.bounded_contact begins at the cleared equation, with the principal residue kernel, scalar uniformizer factorization and residual coefficient data explicit. It proves k=m. The shorter Shtuka.contact_eq starts after reduction for m=p. The other eight declarations supply power series and divisibility lemmas. The derivation from the connection, the analytic logarithm formulas, projective-line consequence and orbit application are written arguments outside the formalization. Independent review remains open.

Reproduce in formal/ with the [toolchain](../../formal/lean-toolchain) and [locked dependencies](../../formal/lake-manifest.json) using lake build Contact and lake env lean Contact.lean. The target imports only the needed mathlib modules. All ten declarations reported only propext, Classical.choice and Quot.sound.
