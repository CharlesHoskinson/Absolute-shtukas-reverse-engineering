# Audit of the depth-five fifth-power case

**Verdict.** [Fifth](Fifth.md) proves the exact order t₅=1. Its example also admits a global calculation giving a₅=0, hence exact boundary index five, by adding the local argument below to the two easy global residue tests.

## Critical digit and torsion

Choose the q-root frame with fifth root u². All shears are multiples of five. The only invariant mod-five grade is the monomial with three bottom factors, of twist four. An invariant lift modulo 25 is impossible, since an element with χ=6 modulo 25 contributes the nonzero digit (6⁴−1)/5 to grade three, and the remaining lift corrections cannot cancel it. Higher grades do not feed lower grades. There are no rational invariants. The torsion in integral H¹ therefore has order five and its reduction over F has nonzero grade-three inertia, detected by the totally ramified level-25 extension.

In grade three the discarded factor (1−w) has exponent 100, divisible by five. In the normalized product the linear coefficient is −Σa⁴≡1 and the other terms have π-order at least six when w=±u. With π=ζ₅−1 and u=5u₀, the digit wπ/π⁵ reduces to ∓u₀. The opposite signs in X add these terms with multiplier ±(4·2·4³)/2 per signed term. The resulting digit is nonzero. Substitution of 1+πY into the fifth-root equation gives the integral polynomial reducing to Y⁵−Y−B. Its roots form a single Frobenius orbit of length five. The corresponding unramified grade-three character cannot cancel the ramified torsion digit. All higher odd rows have zero character there by the fifth-power threshold.

Deep's augmentation calculation and vanishing of even rows leave η with the sole bottom digit κ(5) for the indicated integral representative. This survives over F since its valuation is four. Comparing first grade three and then bottom excludes every nontrivial combination of η,X in the reduction of torsion. Thus η,H span the saturated marked lattice in the free pure group. This comparison explicitly accounts for possible changes of integral representatives by torsion.

## Exact mixed order

In Z−(31/21)η the E₀ coefficient cancels and both moving coefficients are −36. The augmentation contributes −(31/21)R and each doubled odd row has coefficient 3/64. The divisibility supplied by Deep gives an integral V in the rational-image lattice after division by five. Its projected valuation −31/21 is a unit, whereas the two saturated generators have valuations 5 and 0. Consequently V is primitive modulo the marked plane. AP70 applies to this entire pure image because the cohomology of the two trivial tops is torsion-free in degree one. The quotient identification multiplies z by n_j+n_i/2, a unit. This proves the upper and lower orders agree.

## Extra global conclusion for the example

For (36,3089,3125) the isolated index is c. The two nonisolated channels have odd witnesses 3 and 3089 of depths two and one. Trial division through 55 confirms 3089 is prime, and 16·36≡1 modulo 25. By AP19 the a,b coordinates of every globally integral indexed class are 5-integral. The c-coordinate requires one further test.

In the local free pure lattice all three g coordinates are integral since η and the two cyclic differences are integral and their change of basis has determinant of absolute value three. More precisely, Z=3(g_a+g_b)/2 and therefore

    g_c = η−2Z/3 ≡ (1−(2/3)(31/21))η = η/63    modulo five.

The last coefficient is a unit. The saturation argument above shows that η is primitive, so g_c is primitive in the local free lattice. Subtracting the two integral a,b contributions locally from a globally integral indexed class now forces its c-coordinate to be integral too. As 3 is a unit, CB41's f-coordinate is integral on all such classes. The nonselected cyclic difference divided by its signed coordinate gives the reverse inclusion by Round 21. AP70.3 yields a₅=0. This does not require global integrality of any individual g. The same argument works whenever the two nonisolated channels have prime-to-five depth witnesses under the stated fifth-power hypotheses.
