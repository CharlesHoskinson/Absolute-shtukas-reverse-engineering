# How much can the fixed-plane index drop?

Local deduction pending review. Use [IR71 (1)–(3)](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/c0777599c9e5f6b68bff51d41717416fa0e3adf7/research/independent/73-absolute-planes.md) at two. The base may be ramified. Put Xⱼ=Eⱼ/(ef 2ʲ) with the absolute ramification index and residue degree of the field where Xⱼ is evaluated. For a fixed rank r plane of codimension m and an arbitrary finite extension write Δ for Xⱼ downstairs minus Xⱼ upstairs. Write E for the absolute ramification index upstairs and D for the relative different exponent. Then

    0 ≤ Δ ≤ min(r,m) Cⱼ,     Cⱼ = 2/3 − 2^(−j) + 4^(−j)/3.

The coefficient of r is sharp at each depth if the ambient dimension may grow. For a binary line the sharp bound is instead

    Δ ≤ Σ_(a≤j, a odd) (2^(−a)−4^(−a)) < 2/5.

The full degree therefore cannot increase at this place whenever D/E ≥ 2 min(r,m) Cⱼ/r for positive rank. For example, D/E ≥ 7/8 suffices at depth two, and 4/3 suffices simultaneously at all depths. For binary lines 4/5 suffices at all depths. These are sufficient conditions. The example attaining the index drop pays a separate different charge.

## Projection and partial sums

Let dₐ be the extension-invariant digits in IR71. The same digits give both sides of the following interval for any finite source:

    Σ_(a=1..j) 4^(−a) dₐ ≤ Xⱼ ≤ Σ_(a=1..j) 2^(−a) dₐ.            (1)

The lower bound is IR71 (3). For the upper bound use the [projected length identity](../104/Degree.md), which uses no unramifiedness in the subtraction of the baselines. More explicitly, project the order onto the quotient by the plane and filter by the highest nonzero projected ghost. At height j−a the resulting image contains 2ᵃ times the full quotient by Vᵃ. By IR71 (7) it lies in Qₐ tensored with the cyclotomic factor, by intersecting back from the algebraic closure. Its excess length over baseline divided by ef is at most φ(2^(j−a)) times

    Sₐ = length_C(Qₐ / 2ᵃ Cᵐ)/e = d₁+⋯+dₐ.

Indeed the last identity telescopes using 2Qₐ₋₁ ⊆ Qₐ. The total excess equals Eⱼ by the order colength and the kernel of projection. Sum over a, interchange sums and use Σ_(h=0..j−i) φ(2ʰ)=2^(j−i). This proves (1).

We have Sₐ≤am from the inclusion into Cᵐ. Also Sₐ≤ar. In IR71 (2) the product Bₐ(0) has determinant valuation aem and its image contains 2ᵃ Cⁿ since each factor contains twice the full lattice in its image. Thus the length above that baseline before projection is ae(n−m)=aer. Projection cannot increase it.

Subtract the bounds in (1). The weights wₐ=2^(−a)−4^(−a) are positive and decreasing for a≥1. Summation by parts with Sₐ≤a min(r,m) gives Δ≤min(r,m) Σ wₐ. The sum is Cⱼ. [Lean](../../formal/DyadicWindow.lean) checks this weighted inequality for arbitrary real digits subject to the prefix bounds. No individual bound dₐ≤r is required.

## Sharp examples

Over an unramified base equality holds on the right of (1) by IR71 (13) and IR70 (2). The left endpoint is attained after adjoining a 2ʲ-th root of a uniformizer by IR71 §3. In residue degree greater than j take a line on the powers 1,α,…,αʲ of a lift of a residue generator. Its first j+1 Frobenius translates are independent by the Vandermonde determinant. Thus all j digits are one. Direct sums give equality for arbitrary rank.

For binary lines IR71 (15) at every truncation makes the digit sequence a convex combination of two shifted alternating sequences beginning with a one after an initial string of zeros. The weights decrease, so no shift improves on the unshifted odd terms. The infinite sum is 2/3−4/15=2/5. An unramified line with slope of nonrational residue realizes this pattern.

[Checks](check.py) compare native projected indices and the two interval endpoints, including exact sharpness at small depths. At depth three the general example has Δ=35/64. Thus an unconditional cap of 1/2 on raw index gain would fail even though the full degree inequality holds there.
