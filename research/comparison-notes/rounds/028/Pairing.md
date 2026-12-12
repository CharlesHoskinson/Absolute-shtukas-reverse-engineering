# A binary compact-support correction to the A43 computation

Use the actual cochains and frame of [A230](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A41-scalar-artin-and-joint-averaging.md), [A238](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A43-exact-prescribed-boundary-zero.md) and [A244](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A45-next-b-digit-and-reference-boundary.md). The following reduces the requested next bit to a single binary scalar three-cocycle with specified local primitives. It does **not** compute that bit. In particular, simply dividing the A43 Artin sum by eight is insufficient.

## Split the reference cochain

Let κ=κ(μ) be the integral Kummer cocycle for μ=119/215 with the prescribed quartic phase. Write e=e₃ in L(−1), ρ for the primal action, and θ=d e/4 as in A230. Products below are cochain cups with the indicated twists and contractions, except for an explicitly pointwise product. Lift the A244 representative in the form

    y = e κ + 4B,
    B mod 2 = (R₈−e κ₈)/4 + e₁χ₂ + e₃χ₁₅.

This quotient is pointwise well-defined since R₈ reduces to e κ₄. B is a cochain, generally not a cocycle. In particular dB≡θ∪κ modulo two. To place κ first without invoking graded commutativity on cochains, put

    R(g)=B(g)−θ(g)κ(g).

The pointwise product has differential −θ∪κ−κ∪θ. Thus the integral cocycle E representing Δ₈ satisfies

    2E = dy/4 = dR−κ∪θ.

There is a small binary model. Write A=χ_λ, C=χ_μ. Then θ modulo two is A(e₁+e₂) by expanding the third-index row of ρ modulo eight. Indeed for elliptic entries (a,b;c,d) the only nonidentity terms of that row modulo eight occur at indices 1,2, both 4(c/2 mod 2). The inverse transpose gives the same binary defect. A check verified this for all 32768 A243 matrices. Hence

    d R̄ = C∪A (e₁+e₂),        R̄₀=0,     R̄₄=C.

Only one noncharacter binary defining cochain is required in R̄. For example take R̄₂=(d_g−1)/4+χ₂+AC using A244's entry d_g. Then R̄₁+R̄₂ and R̄₃ are characters. Use the specified actual R₈ and κ₈ to recover them. Discarding the term (R₈−eκ₈)/4 would generally destroy the cocycle identity.

## Divide the A43 homotopy and retain its carry

Use the A210 strict representative x=2β modulo 32 of the order-sixteen class x₇₁₄. Choose an even integral cochain lift X and integral local lifts v_v of its actual trivializers. Let f lift A238's **same global** scalar primitive modulo eight. A230 gives d(4f)≡θ∪X modulo 32 since θ∪X=−t(g)X(h). Define integral carries

    X₁=dX/32,        A₁=(d(4f)−θ∪X)/32,
    z_v=(dv_v−X)/32, Q_v=(4f+θ∪v_v)/4.

Use the A230 choices making t(g)v_v divisible by four. Then Q_v reduces modulo eight to the local character q_v of A43, since θ∪v_v=−t(g)v_v. The differential identities are

    dX₁=0,    dA₁=θ∪X₁,    dz_v=−X₁,    dQ_v=8(A₁−θ∪z_v).

In particular Q_v need not be a character modulo sixteen. For the compact differential d(a,b)=(da,loc a−db), the pairing is the trace of (E∪X,E∪v_v) with coefficients μ₃₂. The integral global degree-two cochain

    U=(R∪X+κ∪4f)/2

exists since X is even. The cochain Leibniz rule gives exactly

    E∪X−dU = 16 (R∪X₁+κ∪A₁),
    E∪v_v−U = d(R∪v_v)/2 +16 R∪z_v −2 κ∪Q_v.

In the second identity the displayed half differential is integral. Its reduction modulo 32 is locally exact. Indeed R∪v_v modulo two is a μ₂ character since dv_v is even and θ∪v_v is divisible by four. Every such character lifts to a μ₆₄ cocycle by local Kummer theory, including over ℝ. Subtract a lift before halving. This does not require v_v itself to be even. The term 16 R∪z_v records the possible mismatch between a strict primitive modulo 32 and its chosen integral lift.

## One binary trace

Choose at each v a μ₁₆ two-cocycle J_v reducing **as a cochain** to −κ∪Q_v modulo eight. Prescribe the local invariant numerators at denominator 16 to be the A43 numerators at denominator eight, namely 5,6,4,1 at 5,7,17,43 respectively and zero elsewhere, up to one common reciprocity sign. Here −κ∪q_v has the class of q_v∪κ. At finite places the local invariant identifies the map on H² from precision 16 to 8 with reduction of numerators, so these lifts exist. At infinity the target class is zero because μ is positive, and one can start with the zero class. In each case correct the reduction by the coboundary of a lifted one-cochain to obtain the required cochain equality. These choices have sum of invariant numerators zero modulo sixteen since 5+6+4+1=16.

Define binary cochains with values in μ₂ by

    Ω = R̄∪X̄₁ + κ̄∪Ā₁,
    Λ_v = R̄∪z̄_v + (−κ∪Q_v−J_v)/8 mod 2.

Then dΩ=0 and dΛ_v=loc_v Ω by the identities above. The second summand in Λ_v uses the discrepancy at precision sixteen, not just a lift of a scalar Artin value. After removing the local half differentials the compact pairing equals the inclusion of (Ω,Λ_v) by multiplication by sixteen plus the local terms 2J_v. The latter have zero summed trace. Therefore the order-two identification of [A244.1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A45-next-b-digit-and-reference-boundary.md) gives

    d/2 mod 2 = Tr_c(Ω,(Λ_v)) in ℤ/2.

Equivalently find one global binary two-cochain F with dF=Ω and sum the binary local invariant numerators of Λ_v−F|_v. Existence follows from high-degree global duality over ℚ with S containing two and infinity, since Ω is locally exact at the real place. Alternatively the finite Poitou–Tate tail identifies the cokernel of the sum of local H² images in H³_c(μ₂) as zero, by surjectivity of the local invariant sum onto the dual of H⁰(G_S,ℤ/2). Global reciprocity makes the result independent of the chosen primitive. The compact formulation needs no choice of F.

## Remaining computation

The carries X̄₁ and Ā₁ require integral representatives evaluated one bit beyond modulus 32. Arbitrary cochain lifts suffice, with all carries computed together. In particular they do not require a global cocycle lift of x to modulus 64. The factor θ=d e/4 requires attention to the extra two bits of the action when forming divided expressions. A safe working precision is the action modulo 256 and θ modulo 64. The phase choices and simplifications verified only modulo eight in A43 cannot automatically be reused one bit higher.

For a finite procedure, use the actual joint quotient for the lifted cochains, A238’s norm signs and κ modulo sixteen extending the prescribed eight-root Kummer phase. Compute Ω on it. Search for a binary primitive on actual finite S-unramified refinements, and use the specified local corrections for all seven places. A primitive on the initial quotient is not guaranteed. Continuous cochains with finite target factor through some finite refinement, but this gives no small bound on that refinement. The new task is a **binary degree-three** compact trace rather than a division of the old degree-two Artin computation. Neither the local corrections at 2,3,∞ nor the carry in the global primitive can be dropped from the argument merely because the corresponding old Artin contributions were zero.
