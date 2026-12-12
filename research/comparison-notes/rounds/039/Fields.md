# Field costs and the low-dyadic family

Use [the three-edge count](Result.md). In this note R₀=rad(LRH), so the odd radical is R₀/2. The estimate

    #{L+R=H≤X primitive with R₀≤Y} ≤ E(X) Y^(2/3)

holds for all Y≥1. Take the two smallest individual radicals. Their product is ≤Y^(2/3) by pairwise coprimality. For each pair of radicals the two gap values have at most E(X) choices by the support bound. The number of ordered factor pairs of product ≤Y^(2/3) is O(Y^(2/3) log(2Y)), and Y may be truncated at X³.

## Fixed stable field

Use the actual stable cosets and metric in [AHE6–7](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/03-stable-frey-cosets-and-galois-dispersion.md) and [AHE14](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md). Take the fixed Galois stable field specified there. A nonrational lift has physical size at least c_K A_raw R₀, with A_raw=4K_ell(t)K_ell(1−t)/H≥π²/H. At dyadic valuation one, two or three every admissible lift is nonrational. At higher valuation the rational alternatives are exactly the rational grid, with the same metric.

Consequently at most E(X) X^(2/3) triples have a nonrational lift of size at most one, with constants depending on the fixed field. For rational high-dyadic lifts use the interior bound E(X) X^(6/7) directly. The union on the full fixed-field family is bounded by E(X) X^(6/7). At size T≥1 the nonrational term becomes E(X)(XT)^(2/3), at most E(X) X^(4/3) T^(1/3) for T≤X². The upper bound by a constant times H² log(2H) follows from rational rounding at high valuation and the upper half of AHE7 (5) at low valuation. Thus the typical exponent two transfers to this fixed-field domain.

## Explicit cost of varying the field

On the [AHE30](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/fe71dd9a85feb4555cd7dfcdb8b4047f8706126f/research/arithmetic-hodge-extension/17-base-change-discriminant-and-counterexample.md) hypotheses, a nonrational lift costs at least an absolute constant times R₀/(H rd(K)^e), where e=2 in general and e=1 for Galois fields. For the semistable high-dyadic family use the bound on each nonrational lift in (30.2), the minimal differential area comparable to A_raw by the fixed factor at two, and N comparable to R₀. For the low-dyadic family use only the stable fields covered at the end of AHE30. All statements retain the actual reduced residue lattice.

For triples admitting such a lift over **some** allowed K with rd(K)≤D, the count at size one is therefore at most E(X)(XD^e)^(2/3), without summing over fields. Even with the rational branch included the exponent 6/7 persists when D^e≤X^(2/7). A power saving below X persists for D^e≤X^(1/2−ε) with fixed ε>0. The nonrational branch must be separated first. Simply replacing the rational size cutoff one by D^e could admit an entire order-X family of rational vertex lifts. No assertion is made for uncharged arbitrary fields.

## Uniformity for most integer heights

Fix 0<η<1/6. Apart from at most

    E(X) X^(1−6η/7)

integer heights H≤X, **every** eligible triple at that height with L,R>1 has S>H^(1/6−η) on the fixed-field domain. Indeed no lift at a vertex is then possible on the rational grid. Take T=X^(1/6−η) in the first count, with no order-X vertex term. The nonrational bound has the smaller exponent (2/3)(7/6−η). Projecting the set of triples to the set of heights can only decrease its cardinality. At the size-one cutoff the restriction L,R>1 disappears by the exterior exclusion.

In particular the heights admitting even one size-one exception have convergent reciprocal sum, by summing the dyadic bounds divided by the lower height in each block. This leaves open individual exceptional heights of arbitrary size.
