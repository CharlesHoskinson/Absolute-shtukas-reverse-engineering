# Good-prime and conjugation audit

I find the 14 independent constraints from [good.py](good.py) sufficient for all conjugation equations, conditional on the global existence, dimension and arithmetic inputs below. They leave three square tests for descent modulo global character ambiguity.

## Orientation and marked points

The Miller loop in [curve.py](curve.py) computes the tangent over vertical-line product for powers of two. The last doubling uses the vertical line itself. Each function has the same normalized leading coefficient at the origin on both arguments, by the doubling recurrence. For even n the quotient in the code is therefore the Weil pairing with numerator f_P(Q). In particular there is no extra negative sign from the usual factor (−1)^n.

One can check the convention at all powers, including 16, on the Tate model. Write P=ω_n and Q=q^(1/n). With θ(1/x)=−θ(x)/x and θ(qx)=−θ(x)/x the functions before leading normalization are

    f_P(x) = (θ(x/P)/θ(x))^n,
    f_Q(x) = x^(−1) (θ(x/Q)/θ(x))^n.

Both descend by periodicity. Cancel the leading factors at x=1. The ratio is P times the nth power of

    θ(Q/P) θ(1/Q) θ(P) / (θ(P/Q) θ(1/P) θ(Q)) = −1.

Thus the ordered toric-first pairing is ω_n. On marked columns it is ω_n^det B, exactly the root whose inverse orientation is used in [Phases](../030/Phases.md). This fixes the otherwise ambiguous ninth power at sixteen. The good reduction at 2857 gives pair exponent 1 at eight, signs −,+ for the two fourth-point ordinates and −,+ for the two tangent identities. Hence Z=pair(P,Q,32), Z² and Z⁴ use the required system.

Every selected good prime splits in F. The three chosen square roots specify an embedding of F, and the ordinates then specify both fourth points. All compatible lifts to order 32 occur by CB77 since the full kernel above level four is present. In particular taking arbitrary successful halves in the finite field causes no additional orbit restriction. The arithmetic Frobenius is raising to p. Its columns are recovered by removing successive binary multiples of the basis, with determinant p. For a flip a, replacing the chosen columns by their product with a⁻¹ corresponds to precomposing the embedding by that inverse. The new Frobenius is aga⁻¹. Both the embedding signs and this matrix equality are checked explicitly.

## Values used in the defect

For the switched norm branch, the sign of Frobenius on the chosen square root is α^((p+1)/2)/√b. For the fixed branch it is α^((p−1)/2). The quartic exponent uses re=1/c, since a square root of re is the chosen fourth root of e/2. The extra product reverses the first cup. The Kummer exponents for the eighth-root formulas use Z² and the powers (p−1)/2 of wλ,wμ. These give precisely the sixteenth-root exponents, even though explicit sixteenth roots of the radicands are unnecessary.

For b=aga⁻¹ the cocycle identity requires the conjugated value to be (1−ρ(b))ell(a)+ρ(a)w(g). This gives the sign and ordering in [defect.py](defect.py), with J(g)+J(b) added in characteristic two. The Kummer law gives det(a)k+(1−p)sec(a). The following cancellations justify the truncated inputs.

* Changing a lift of g by 32X adds identical high-bit corrections on g and b since a is the identity modulo two. The action on Q already factors through level 32.
* Changing k by steps (4,16,16,2,1,1) changes vee by at most a central 64-bit term. It changes the conjugated vee by the same term because det(a) is odd. The last two steps have zero effect. Thus χ₃ alone is required among the three extra prime coordinates.
* An actual lift of a may differ from its artificial radical section by steps (2,8,8,1,1,1). The change of ell is fixed by b, by the translation invariance in [Restriction](../030/Restriction.md). The corresponding radical change on b is a multiple of four steps because p≡1 modulo four, hence invisible in vee. This removes any need for arithmetic realization of the chosen artificial section.

## What the rank proves

By [quadratic descent](../030/descent-review.md) the 21 classes form a basis of the full allowed character space. By [Ambiguity](../030/Ambiguity.md) its invariant subspace has dimension seven. Global liftability of the corrected W gives at least one compatible restriction, so the affine system of **all** conjugation equations is nonempty with homogeneous dimension seven. Every sampled row is a necessary equation on this space. The sample already has rank 14, hence equality of the two affine solution sets. Without the existence and dimension inputs this rank argument would not suffice. The rank-14 representative 0x7310 need not pass the square tests. Adding [Squares](Squares.md) gives rank 17 and leaves exactly the four rational character dimensions. No assertion about a local trace follows from the sample alone.

## Replay

I used the requested offline uv environment with python-flint, NumPy and SymPy in a 2 GiB scope with bytecode disabled. good.py and a fresh-process defect.py matched their saved outputs exactly. I additionally checked the pairing power identities down to 16,8,4 at all 21 selected embeddings. For every embedding and all three flips I tested the six Frobenius radical truncation steps, four high matrix steps and six independent changes to the flip section. The defect was unchanged throughout.
