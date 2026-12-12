# The entire signed theta trace on the split coefficient

**Local deduction pending independent review.** This is a calculation on the generic strict side of [IR40](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a25cb8e38f22be3390e948625abf2640f8cf6a3b/research/independent/42-strict-traces.md). Fix its compatible radical choices, M=5^n and an endpoint t=5^d u of [AP171](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/105-five-finite-gauge-and-exterior-defect.md). Use the completion of the union in IR40 (1). Use the same tower for all three marks at a given endpoint. The unit tests below are unaffected by adjoining roots of the single extra uniformizer as in IR40 §2. Identify twists with the compatible roots of unity. Write K for the Kummer map modulo M in this field, using additive notation.

Use [AP42a](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/23-higher-boundary-detector.md) and [RA192 §§1–2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/7e6ff83ca03c718f100e364259b7736fd7bf13e4/research/relative-addition-geometry/80-complete-theta-row-mixing-and-integral-reference.md). The isolated mark 0 has negative sign and even indices including zero. The moving marks + and − have their respective signs and odd indices. Put Y=t^(1/M) with the compatible choices, ζ=ζ_M. For 0≤j≤4 define

    w_j(l,b)=binom(4,j) (2l)^(4−j) (4b)^j,
    P_l^ε=Σ_{b mod M} w_j(l,b) K(1−ε Y^l ζ^b)       (l>0),
    C₋=Σ_b w_j(0,b) K(1+ζ^b),
    C₊=Σ_{b≠0} w_j(0,b) K(1−ζ^b).

The zeroth power is one. These are coordinates on X_d^(4−j) B^j with B the common bottom. Let O₊,O₋ sum P_l of the indicated sign over positive odd l. Let E₊,E₋ sum over positive even l and E₄ sum P_l^+ over positive multiples of four. Put h=2^(−4), s=13²−13^(−4), in the coefficient ring. The **full smoothed traces** on the three marks, before the common Kings scalar conversion, are

    Θ₊=2s O₊,     Θ₋=2s O₋,     Θ₀=s(2 E₋+C₋),
    Θ₀+Θ₊+Θ₋=s(h−1)(2 E₊+C₊).                              (1)

In particular s is a five-adic unit, while h−1=−15/16 has valuation exactly one.

## Proof including the zero row and both tails

Represent the initial row by Z=ε Y^a ζ^b with 0≤a<2M of the prescribed parity. Under AP171 the fourth-power coordinate is ζ^(4b). Every monomial correction in the theta expression is a product of powers of t, Z and signs and hence has an Mth root in the testing tower. This uses the enlarged field. We make no such deletion integrally on the original chart.

In the first product tail the index is a+2Mm for m≥0. In the inverse tail it is 2Mm−a for m≥1, with b negated. Both the top and bottom change sign in the inverse tail, preserving the fourth power. Each positive index occurs twice with its new exponent and the same fourth moment. The isolated zero index occurs only once. At fixed M the sufficiently deep factors have roots by logarithm and exponential, so these sums are finite in the Kummer group.

For the denominator g(q,Z^13), q=t², move 13a into the fundamental interval modulo 2M. The quasi-period factors are monomials already accounted for. The mark is unchanged and (a,b) maps bijectively to (13a mod 2M,13b mod M). Thus the old weight in these new indices is 13^(−4) times the new one. Together with the numerator exponent 13² this proves the first three identities. These equalities retain the ordinary sum over branches, with no division by the monic degree.

For each positive l multiply the two unit factors of opposite sign. Reindex b by 2b to get P_l^+ + P_l^−=h P_{2l}^+. Indeed the bottom factor gives 2^(−j) and replacing l by 2l gives 2^(j−4). Consequently

    O₊+O₋=h(E₊−E₄),       E₋=h E₄−E₊,       C₋=(h−1)C₊.

For the last equality only j=4 matters. The b=0 weight is zero there, and at b≠0 the ratio is (1−ζ^(2b))/(1−ζ^b). Thus no Kummer class of zero has been used. This proves (1).

## Reduction and normalization

Grouping b by its residue modulo five reduces each P_l to the M=5 expression, since the product on a fiber is 1−ε t^(l/5) ζ₅^b. For C₊ the only contributing fibers have b nonzero modulo five. At j=4 their reduced exponents equal one, and ∏_{b=1}^4(1−ζ₅^b)=5, a fifth power in the tower. Hence C₊ vanishes modulo five. At j=0 each P_l reduces to a multiple of the class of the rational unit 1−ε t^l, also zero. In fact rational units have compatible roots throughout the tower.

To pass from the three Θ columns to the individual AP42 Eisenstein normalization use the common factor −1/(4·4!·s), a unit at five. Thus the positive terms acquire coefficient −1/(2·4!) and the constant term −1/(4·4!). All [rank and order results](Marks.md) are insensitive to this common unit. This calculation does not import a rational cohomology equality into a finite integral group by division by five.
