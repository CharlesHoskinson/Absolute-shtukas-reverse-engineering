# Evaluation on the strict 119 class

This is a local conditional deduction. Use the actual A205 representative from [A239](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A43-exact-prescribed-boundary-zero.md) and the transfer of [IR2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/37858588decf6b442356d11251ab4ca09700bf19/research/independent/02-quadratic-transfer.md). Keep the modulus 128 throughout. In particular we do not need strictness before inclusion into T/128.

Write χ for the cyclotomic character, ρ for det times Sym⁴ and H for the subgroup fixing r=√λ, λ=96/215. Put μ=119/215. Write m_i for columns and e_i for rows with indices starting at zero. The strict representative is

    X = 16m₀κ₈(−119) + 32m₀κ₄(64715) + 32m₄κ₄(540) + 64m₂χ_λ.

Use the same local solution (ρ−1)v=X for every term over a rational place. Write t_i=e_i(ρ−1)/2 and t′=e₃(ρ−1)/8 on H. The row law gives d(tv)(g,h)=−t(g)X(h). Therefore the mapping fiber calculation of IR2.9 applies verbatim with any global primitives having these differentials at the new modulus. The corrections still use 30 and μ, with the same common sign. There is no division of a mod-128 answer by eight.

## Contractions and global primitives

For g=(a,b;c,d), b,c are even and d=1 mod 4. In row 3 the columns 0,2,4 of ρ are χ times 4ac³, 2cd(ad+bc), 4bd³. In row 4 they are χ times c⁴,c²d²,d⁴. Thus t₃X=0 and t₄(g)X(h)=16(χ(g)−1)κ₄(540)(h) mod 128. Here d⁴=1 mod 8. Use primitives 0 and 16κ₈(540), since the untwisted differential of a Kummer exponent gives exactly the negative factor χ−1. Their doubles equal X₃,X₄, so after subtracting t_i v both rational characters have exponent at most two.

On H, 4 divides c and χ_λ vanishes. Thus t′₀ is divisible by 32. By the marked M₈ identity in IR2b, t′₄=χ κ₄(μ) mod 4. It follows that

    t′(g)X(h) = 32 χ(g)κ₄(μ)(g)κ₄(540)(h) mod 128.

Take the [IR2c](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/37858588decf6b442356d11251ab4ca09700bf19/research/independent/03-quadratic-primitive.md) monomial lattice with 43 eliminated by u²=96/215. The function recipe in [second.py](second.py) verifies the following tensor certificate modulo eight. Subtract from 2μ⊗540 the sum of 2w times t⊗(1−t) for the following entries in order.

    t   1/3  1/5  2/5  1/7  2/7  3/7  1/17  5/17  1/43  3/43  8/43
    w    2    3    2    2    3    1     3     1     1     2     3

The remainder is symmetric with even diagonal. Subtract swaps, using half the diagonal coefficient for a diagonal swap. Every entry becomes zero. Each argument and its complement is an S-unit, so the same continuous Steinberg and swap primitives are available over H. Use multiplier 16 on this certificate, giving 32 times the desired cup with negative differential. Equivalently multiply the mod-32 primitive implementation by four. Its values are divisible by 16.

## Compatibility at the places

The monomial μ root is marked. If the 540 product root has offset s relative to the rational local root, [the ordered offset calculation](Offsets.md) gives correction −32χsκ₈(μ) to the primitive. A simultaneous shift n of the 540 root adds 32n m₄ to v since the untwisted m₄ is fixed mod 4. The change of the quadratic primitive is exactly t′ times that shift. The rational primitive changes by 16n(χ−1), equal to t₄ times the shift, and t₃ kills it. Similarly the first two roots can change v by multiples of 16m₀, killed by all three rows. This works with unrelated offsets at different places.

At the second split embedding use g↦a⁻¹ga with a=(1,0;2,1) and v↦ρ(a⁻¹)(v+X(a)). This follows by expanding the cocycle law. The shear flips r, so the middle shift is 64m₂. The other shifts are of the two types just handled. The shear has determinant one and fixes 16m₀ and 32m₄ mod 128. The 540 root may consequently be chosen with zero shear shift when the local primitive is aligned with the rational root.

At 2 and 3 a solution divisible by 16 exists by solving the reduced system modulo eight. Thus the quadratic character has exponent at most eight there and IR2.4 kills it. At infinity all three arguments are positive. Keep the rational characters at 2 and 3. Reducing matrices modulo 256 suffices there. For the six remaining quadratic terms use modulus 1024 before dividing by eight. For every combined row R of contractions and stacked generator matrix M, the check solves Mᵀc=Rᵀ mod 128 and substitutes. This proves independence of the summed value from invariant changes of v.

The [first calculation source](second.py) uses the marked leads in [Phases](Phases.md). The [frame check](frames.py) replays IR3 and takes all its retained large-place choices, reducing only to p, frame, orientation and μ offset mod four. The other offsets cancel as above. It reevaluates the tensor with the upstream residue arithmetic and converts both slots from provisional to actual roots. For offsets x,y and provisional exponents A,B the correction is 32(χy(A+(χ−1)x)−xB). All [40 distinct choices source](frames.py) give the same per-prime answers. The frame check shares the certificate and modular solver with the first calculation.
