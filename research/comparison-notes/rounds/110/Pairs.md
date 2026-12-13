# Pairing tame components at depth three

Local proof pending review. Use [the determinant note](Volume.md) and the [tame component splitting](../107/Tame.md). For any fixed plane of rank r and codimension m≤r, any tame extension at two and depth three, the normalized extra-index drop satisfies

    E Δ ≤ r(b−1)/2,

where b is the relative ramification index. There is no unramified-source condition. In particular the local degree cannot increase for binary lines in these extensions.

## Track all the lower ghosts together

After removing the unramified step put zᵇ=π as in round 107. At stage i and x=k/b, 0≤k<b, write lᵢ(x) for the top length gain of component k in residue units, so 0≤lᵢ(x)≤r φ(2ⁱ) for i≥1. Define

    H₀(x)=0,    Hᵢ(x)=lᵢ(x)+Hᵢ₋₁({2x}),
    Pᵢ(x)=Σ_(s=0..i) φ(2^(i−s)) floor(2^s x).

The braces mean fractional part. As doubling permutes the components, Σₖ Hⱼ(k/b)=E 2ʲ Δ by IR71 (6). We claim

    Hᵢ(x) ≤ m Pᵢ(x).                                               (1)

Divide the ghosts at distance s from the top by z^(2^s k). In these coordinates the component contains the base order by multiplication before division by τᵢ(zᵏ). Filtering by the first nonzero ghost, its ambient lattice has gained nPᵢ(x) units. Indeed, if the first s ghosts vanish the element is Vˢ of a lower order element by the top exact sequence. Its first possible value before division ranges over 2ˢ z^(2^s k mod b) times the full base lattice including the cyclotomic factor, by top surjectivity on that component. Division enlarges the base baseline by π^(−floor(2^s x)).

For the lattice lying in the plane on every ghost, the identical filtration gains rPᵢ(x)+Hᵢ(x). At distance s one has the same scaling and the admissible top in component 2^s k mod b of stage i−s. This follows because Vˢ preserves the lower plane equations and vanishing of upper ghosts imposes no others. The remaining top gain is lᵢ₋ₛ({2^s x}), with zero gain at stage zero. The induced map of plane quotients into ambient quotients is injective because intersection with the rational plane recovers the base plane lattice. Subtracting proves (1).

## Complementary positions

For 0<x<1/2 pair x with 1−x. All nonzero positions occur once since b is odd. The bounds below follow from (1) and the independent rank estimate Hᵢ(y)≤(2ⁱ−1)r.

| Interval | H₃(x) | H₃(1−x) |
|---|---:|---:|
| (0,1/4) | ≤m | ≤7r |
| (1/4,3/8) | ≤3m | ≤4r+m |
| (3/8,1/2) | ≤4m | ≤4r |

For the last two rows use H₃(1−x)≤4r+H₂(1−2x). The quantity P₂(1−2x) equals one and zero respectively. The low bounds use P₃(x)=floor(4x)+floor(8x) on this half. No endpoint occurs. Thus each sum is at most 8r. There are (b−1)/2 pairs and the zero component contributes zero. Divide by eight.

## Limitation

[The checker](check.py) recursively takes the smaller of the volume estimate and the top rank estimate plus the previous bound. At depth four, b=3 and r=m=1, the two bounds sum to 20 while the target is 16. This refutes sufficiency of that recursion alone. It is not a plane violating the degree inequality.
