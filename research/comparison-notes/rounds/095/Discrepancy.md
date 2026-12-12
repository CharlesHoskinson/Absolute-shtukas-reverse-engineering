# What the release gives for a differential calculus

Conditional local deduction using the complex implementation, lines 67–78, not an assertion about Alpöge. The pinned OpenAI statement says that every additive f on ℂ can be realized by a ℚ-derivation ∂ of ℂ through

    ∂z − ∂(exp z)/exp z = f(z).

The comparator has placeholders. The distinct implementation contains proof terms. Its imports and axioms have not been independently checked here.

## Encoding finite valuations

Fix a number field F embedded in ℂ and a finite place v. On the ℚ-span of logarithms of nonzero elements a of F prescribe f_v(log a)=ord_v(a), on every branch. This is well defined. Clearing denominators in a rational relation and exponentiating gives a multiplicative relation among the a, so its valuation is zero. In particular periods go to zero. Extend to ℂ by a rational vector space basis. Conditional on the displayed statement a single derivation per v then satisfies

    ∂_v(log a)=ord_v(a)     for all a ∈ F×.

Indeed every ℚ-derivation kills each algebraic number by differentiating its separable minimal polynomial. This recovers multiplicities and gives ∂_v(log(a^p))=p ∂_v(log a). For a fixed x away from 0,1,∞ the finite contact indicator is one exactly when at least one of the two coordinates at x and 1−x is nonzero. Taking the indicator is an additional nonlinear operation. No additive functional can equal the truncated contact on all positive powers of a uniformizer.

## Why this stops short of the target

The valuation is supplied as input. The construction does not define a nonzero ordinary derivation on the integers, and it cannot estimate the reduced radical by linearity alone. There is a quantitative obstruction even on rational arguments. For a rational prime p use a_k=(kp+1)/(kp). Then log a_k tends to zero while |ord_p(a_k)|≥1. No uniform bound by a constant times |log a| can hold, even on that subset. This prevents reading a bounded archimedean comparison off the bare derivation.

The p-adic comparator uses the opposite sign and the open exponential disk. Its rank statement permits prescribing linear values on independent discrepancies there. For z in the disk, exp z is a unit, so the valuation at that same prime on such exponentials is zero. A separate uniformizer direction is needed to retain the local order. No such direction or global degree inequality is being attributed to that statement.
