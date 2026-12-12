# A quadratic comparison with the ramification charge put back

Local theorem pending independent review. Use the line C and reduced contact ideal Γ over F of [round 96](../096/Budget.md), and I=different_F⁻¹ Γ⁻¹. Write d=[F:ℚ], R=log NΓ/d, δ=log |disc F|/d and g=deg C−δ−R. Let E/F vary over quadratic extensions unramified at the dyadic and marked places. Recompute the trace dual I_E with the absolute different of E and the reduced marked ideal. Since no marked prime ramifies,

    I_E=I O_E · different_(E/F)⁻¹,
    χ=δ_E−δ=log N different_(E/F)/(2d).

The infimum over these E and nonzero integral comparisons C_E→I_E of log maximum archimedean operator norm **plus χ** is exactly g. More precisely, for any 0<η≤1/8 one can find such a map u with

    g ≤ log ‖u‖_max + χ ≤ g + 3η,
    χ ≤ ½ log(128·10⁸ d) + (5/2) log(4/η) + (3/2)δ + (5/2)R.        (1)

The map is an isomorphism of finite lattices and has zero relative trace. Its defining quadratic field is totally split at the real places. In contrast to keeping the original target, the degree of the extension need not grow with the requested precision. The price is the new different. No upper estimate for g is assumed or proved.

## Construction

Use a generic frame m of M=Hom(C,I), writing M=B m with B a fractional ideal and c_v=‖m‖_v. Then g=log NB/d+mean log c_v. Take L=B⁻² in [Sieve](Sieve.md), with w_v=c_v² exp(−2g), so the weighted product is NL. Use q=4Γ. Locally prescribe b congruent to the inverse square of a local generator of B modulo qL. The Chinese remainder theorem permits this choice in L/qL. The sieve produces b and a squarefree J=(b)B² prime to q, of norm greater than one. The signs of b are positive at real places.

Set E=F(√b). Locally, after absorbing the square of a generator of B, the radicand has order one at J and zero elsewhere. At odd primes of J the extension is tamely ramified quadratic and the relative different has order one. At other odd primes it is unramified or split. At dyadic places the scaled radicand c is 1 modulo 4, so (1+√c)/2 satisfies a monic integral quadratic with unit discriminant c. This gives an étale quadratic algebra there. Consequently the square of the relative different is J O_E, and χ=log NJ/(2d).

Take u=m/√b. Its coefficient generates B O_E times the inverse relative different, by squaring ideals. Thus u is a generator of the recomputed Hom lattice over E, and trace zero by conjugation. At each embedding

    log ‖u‖ = g − ½ log T − ½ log(|v(b)|/(w_v T)).

The last ratio lies in [1−2η,1+2η]. The average log norm is g−χ. Its maximum exceeds this by at most ½ log((1+2η)/(1−2η))≤3η, by integration of 1/(1−s²) from 0 to 2η. Also χ≤½ log(2T), yielding (1) upon inserting Q=4 exp R. The lower bound for every integral comparison is the product formula including the nonnegative normalized index.

## Meaning for P0

* Without χ the infimum is minus infinity. The sieve works with arbitrarily large T. A comparison can therefore appear arbitrarily cheap solely through introducing new ramification, even in degree two.
* Adding χ restores the exact degree problem. For any fixed η in range, existence of a family with corrected log cost ≤εh+O_ε(1) is equivalent to g≤εh+O_ε(1). Bounding the cost by feeding this latter inequality into (1) would be circular.
* The generated section is killed by trace. Any integral comparison with nonzero trace gives an original-field comparison at cost at most its own log maximum plus log 2, since trace takes the relative codifferent into the original integer ring. For nonzero trace the corrected cost is thus at least the old minimum minus log 2 plus χ. On [the sharp families](../096/Sharp.md) a bounded corrected gap for growing p must eventually use a trace-zero map.
* On those same families, squaring any trace-zero generator of the recomputed Hom lattice forces the class of J to be the square of the class of B. Since that class of B has order 2n, J has class order n. This does not give a uniform lower bound for its norm by class order alone.
