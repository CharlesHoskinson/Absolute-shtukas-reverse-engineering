# A full mod-32 reference and its exact degree over rational radicals

**Local conditional deduction on the marked AT-1 fiber.** There is an explicit global cocycle V in L/32 reducing pointwise to the prescribed A244 reference y₈*. Its three pure projections through precision 32 agree with those of any integral lift normalized to this reference. Over the full elliptic division tower with all rational S-unit radicals, V cuts out an elementary abelian extension of degree four. Every such normalized integral lift cuts out the same extension at this precision. The construction leaves the integral liftability of V itself open.

Use the notation and marked input of [A243 and A244](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A45-next-b-digit-and-reference-boundary.md). Let S contain 2,3,5,7,17,43 and the real place. Put λ=96/215 and μ=119/215. Let D be the fourth symmetric dual and write e₀ through e₄ for coefficients. All reductions below concern cocycles in this frame. An integral class lifting y₈* can be put into pointwise form by subtracting an integral coboundary. Its existence here uses [Round 32](../032/Result.md). The construction and check of V do not need that existence.

## The fixed lower projections

Among the 512 necessary [IR1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/37858588decf6b442356d11251ab4ca09700bf19/computations/CP-IR01/check_a45.py) assignments the only one with last two entries 2,15 is

    (α₀,α₄,αΣ,δ₁,δ₃) = (1,25585,2,2,15).

Thus for p the A243 five-row reference the three pure values on an integral lift are p₀, p₄+16χ_μ and pΣ+16χ₂ modulo 32. The rows are respectively the zeroth coordinate, fourth coordinate and (1,4,6,4,1). Once the odd coordinates are fixed mod eight, these values fix the middle coordinate modulo sixteen by division of 6Y₂ by two followed by inversion of three. The [certificate](Certificate.md) constructs a reference with precisely these values.

## Exact field needed

Write E for the full 2-adic elliptic division field and K for E enlarged by all 2-power roots of rational S-units. Over G_K the formula in [full.py](full.py) has only two unknown signs u,w. There V₃=16u and V₂=16(u+w) mod 32, and the other three entries vanish. This is an upper bound of four on the extension degree.

For the lower bound take t in G_E with χ₁₅(t)=1. Such a t exists by [the radical independence argument](../030/Residual.md), or directly since the four independent binary elliptic characters are −1,2,λ,μ and 15 is outside their span. Take global elements g mapping to the exact lower and upper unipotents of step two, using the full marked elliptic image. Both have determinant one, hence commute with t on K, since their rational Kummer coordinates act by translations. Then [g,t] lies in G_K and the cocycle law gives

    V([g,t]) = (D(g)−1)V(t).

At t, V₀=V₄=0 mod 16, V₁=0 mod 8, V₂=8 mod 16 and V₃=4 mod 8. In the lower case the first odd row gives −6·8+12·4=0 mod 32, the middle row gives −4·4=16 and all other rows vanish. In the upper case the third row gives −6·8=16 with the other terms zero. Thus the two outputs are 16e₂ and 16e₃. Both signs are necessary. No independence assumption about the two norm fields is needed.

## Universality and the remaining choice

For any normalized integral lift Y, write Y−V=8Z modulo 32. The pointwise division gives a genuine L/4 cocycle. Equality of pure projections forces Z₀=Z₄=0 mod four and 6Z₂=0 mod four. Thus Z mod two is forced to be supported on e₁,e₃. Both columns transform by the determinant modulo four by binomial expansion. Hence if the residual characters are χ_a, χ_b, then

    Z = e₁κ₄(a) + e₃κ₄(b) + 2Σ_{i=1,2,3} e_i χ_{c_i} mod 4.

Indeed after subtraction the difference is even and the divided residual action is trivial. All five squareclasses can be represented by rational S-units. Consequently Z vanishes on G_K. The same description applies to all mod-32 cocycles satisfying these lower projections, and every displayed change preserves them. This yields 2^35 pointwise choices after fixing a root convention, with 2^14 possible reductions mod sixteen. These counts concern representatives before testing higher liftability or dividing by coboundaries.

If one integral lift exists, differences of two integral lifts with identical mod-eight representative are eight times integral cocycles. Thus the actual mod-sixteen choices form one translate of the stable binary image I∞ of dimension seven by A210/A244. At precision 32 there are 4⁷ integral reductions by [the rank calculation](shadow-review.md). The ambient 14-bit space leaves seven quotient bits to locate. Neither the two tests from Round 32 nor the new degree calculation identifies that translate. No next scalar digit, independent degree inequality or P0 exit follows.
