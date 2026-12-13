# Two exact depths on the cubic image

Local deduction for H-004 using [AHE14](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md) and [AHE34–35](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/64cf0ca844a184b471d5ada12ae038b2b882880a/research/arithmetic-hodge-extension/20-ten-stable-fields-and-dyadic-cost.md). Independent review pending.

The exponent 2/3 in [round 204](../204/Cover.md) was sufficient. Here is an equivalent test for the low dyadic source bound that does not require a bound for the full cubic minimum.

Use a+b=c, b positive with 1≤v₂(b)≤3 and c odd, gcd(b,c)=1. Interchange c and b−c if necessary so c≤b/2. This just interchanges the absolute odd terms. Set

    H=max(|a|,b,|c|), D=rad(|ac|), B=rad_odd(b), R=DB,
    E=(3b−c)(4b−c), X=c(3b−c)², Y=X−4b³=−a²(4b−c).

Take the cubic image in **all three** cases. Its roots are 0,X,Y. Write H′ for the diameter and F for the real target in these coordinates, so the physical size at u is A′|F−u|/H′ with A′=4KKc/π on the image. For j≥3 retain only actual grid points u satisfying

    E divides u,      v₂(u−X)=j.

Let S_j denote the minimum on this restricted set. It is always nonempty. For s the source full log minimum in the bounded reference fields, uniformly in j and in the triple,

    max(S_j,S_{j+1}) ≍ 2^j exp(s).                                  (1)

Consequently s ≥ −δ h_F−O(1) for some 0≤δ<2 on the low family **if and only if** there is a fixed 0<η<1 such that for all sufficiently large H, with j=floor((1−η) log₂ H), at least one of these two sets has no lift of size below one. One can restrict the test to strict image deficits log N′<2h′. This is an open exclusion problem.

## Exact progression

The odd collisions with 0 force rad(|XY|) dividing u. The other collision forces 8B dividing u−X since the even gap has valuation 3v₂(b)+2≥5. These are exactly the AHE14 conditions after translating and sorting the roots. Put g=gcd(D,E). Then g is 1 or 3 by reduction of each linear factor modulo a and c. At u=Ev the first condition reduces to D/g dividing v. Dropping g would omit legitimate lifts. The second reduces to v≡c+b modulo 8B by

    Ev−X = E(v−c−b) + 4b²(3b−c),

since E is prime to 2B and 8B divides 4b². This last substitution cannot in general be used at arbitrary depth.

Choose u₀ divisible by E D/g with u₀≡X modulo 2^(j+2) B by CRT. Set d=2^j E R/g. The two restricted sets are exactly

    u₀ + d(2ℤ+1),      u₀ + 2d(2ℤ+1).

In fact the difference from u₀ must be divisible by E D/g and B, and its valuation at two must be j or j+1 respectively. These divisors are odd and E D/g is prime to B. Conversely every listed point satisfies all the conditions. Any two points from opposite sets differ by at least d. Rounding to each progression gives

    d/2 ≤ max(dist(F,first), dist(F,second)) ≤ 2d.

Both constants are attained for unrestricted real centers, at u₀+3d/2 and u₀ respectively. In particular the assertion works for every common real center. It cannot extract special cancellation from elliptic periods.

## Metric and quantifiers

The ordering gives |a|≥H/2 and 3b−c,4b−c ≍ H. Hence E ≍ H², |Y| ≍ H³, |X| ≍ |c|H² and H′ ≍ H³. The least gap divided by H′ is comparable to min(|c|/H,(b/H)³). Therefore A′ ≍ A by the logarithmic period estimate A ≍ 1+log(H/min(b,|c|,|a|)) on the source. AHE5 and AHE35 give exp(s) ≍ AR/H. Multiplying the distance bounds by A′/H′ proves (1).

For the forward implication take η<1−δ/2 and use h_F ≤ (log H)/2+O(1). The maximum then tends to infinity. Conversely a maximum ≥1 implies s ≥ −(1−η)log H−O(1), sufficient for any δ strictly between 2(1−η) and 2 since 2h_F=log H+O(log log H). Outside strict image deficits, H³/A′ ≪ N′ ≪ R E gives exp(s) ≫ 1 automatically. Any sequence with R=H^o(1) lies in strict deficit on both sides, including the bounded source field cost.

## A consequence for attempts at separation

On a hypothetical failure sequence with R=H^o(1), take any fixed η in (0,1). Both sets contain H^(η+o(1)) subunit lifts, by dividing the interval length 2H′/A′ by their respective steps. Even deleting the nearest lift in each set cannot repair the bound. One would have to rule out simultaneous occupancy. Neither unrestricted density nor separation of one specially selected lift achieves this.

[Lean](../../formal/CubicGrid.lean) checks the polynomial identity, divisibility, cancellation with a Bézout witness and the separation of opposite depths. [The integer replay](check.py) tests the CRT steps, including the overlap at three. The global comparison is a paper proof conditional on the cited inputs.
