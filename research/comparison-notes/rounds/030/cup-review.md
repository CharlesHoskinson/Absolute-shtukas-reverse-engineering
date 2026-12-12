# Restriction and cup audit

I find no group-law gap in [Restriction](Restriction.md) under the earlier image, signed-root and binary-lift inputs. The finite identity, the radical primitive on H and its possible descent are separate claims. The first two check out. Descent is still required.

## Group law and the finite check

The matrix reduction on H is the principal level-four group. Its radical multiplication law is k(gh)=k(g)+det(g)k(h) modulo 32. By the two A238 character constraints the λ inverse and μ steps of size four have determined parities once the matrix is known. The last three radical coordinates change the second constraint by exactly the required character, as in [Round 29](../029/result-review.md). Thus subtraction of the chosen section at the reduced matrix leaves increments of sizes 2,8,8,1,1,1. Nothing requires the section itself to occur in the arithmetic image.

Writing q=x+y+z, the translation (16q,32(q+t),8y) in coordinates 2,3,4 respects the orders 16,4,4,32,32,32 of these six increments. Its exponent divides four, hence det(g) acts trivially on the translated values for g in H. The three nonzero columns from x,y,z are fixed by the explicit matrix tests, and t maps to the central 32m₃. The unused coordinates map to zero. The term 32t is absent in cup.py's transw, correctly so for section products since every section has its last three coordinates zero. It must be retained on general elements to recover the χ₃ correction. At precision 64, the index-three increment forced by the fiber product is 32q before adding χ₃.

A matrix shift by 32X contributes just the linear high-bit correction. Indeed (g+32X)(h+32Y)=gh+32(X+Y) modulo 64 on H. Neither the action in Q nor the determinant modulo 32 changes. P is a two-cocycle since reduction of (g−1)/4 modulo two is additive. Thus after removing independent translations and high bits, the defect dv−64m₃P is a normalized two-cocycle whose vanishing on all right generator edges suffices by the cocycle identity.

I ran check.py in a capped Python process with bytecode disabled. It returned mask 30464, the stated 16384 edges, 12288 action checks and 256 tensor checks. In an additional vectorized check I used the same section and tree table but multiplied **all 16777216 ordered pairs** of mod-32 representatives directly modulo 64. For each pair I computed the six radical carries, checked the step divisibilities, subtracted the two noncentral entries and the central 32q term, and compared the remaining action defect with the three high bits and the ordered tensor P. All five coordinates agreed. A separate run checked all 24576 individual step increments on the uncorrected lift modulo 64. These are cross-checks of the finite identity using the existing arithmetic section, not independent derivations of that section.

## Radical primitive

In the marked basis the two columns of (g−1)/4 encode the translations of A₈ and B₈ by the basis two-torsion points. A210's tangent-function translation signs therefore give A from f₁(A₈), C from f₀(A₈), and B from f₁(B₈). The determinant acts on ζ₈ by 1+4(A+D), giving χ₂. Since −1 is square in F, the factor −i in 2=−i(1+i)² gives the indicated class of i. With U=χ_u, T=χ_t, E=χ_e and I=χ₂, direct expansion of P gives

    T∪U + (T+E)∪(E+I).

This equals the stated tensor because D=E+I. The first norm numerator has norm (1+iu)²−t=2iu, its denominator has norm 2i, and the second norm is 1−e/2=t/2. In the composition defining j, the extra sign appears when the second automorphism switches branches and the first acts on √b. Thus dj=χ_b∪χ_c in precisely that order. The pointwise product reverses the first cup, and the carry of the quartic exponent gives D∪D. The factors and their conjugates are integral away from S and the norms are units there, so the required radicals stay in the allowed ramification set.

Consequently v+64m₃J has zero differential and the difference from L gives the claimed restricted solution. Matching that solution globally requires the conjugation and quotient relations in Restriction. Neither this verification nor the independence of trial squareclasses establishes that the displayed character search is exhaustive.
