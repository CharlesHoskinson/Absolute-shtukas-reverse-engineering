# Local targets, transferred rows and the trace offset

Use [Result](Result.md) and the signed A210 coordinates k in the order 2,λ⁻¹,μ,3,5,7 of [Round 43](../043/Cocycles.md). Number slots starting at zero. Use κ for a Kummer logarithm at the indicated precision. The [reader](read.py) computes the local constants. The [checks](check.py) test the fourth row and calculate the product in the scalar extension.

## Actual target at two

At each original place solve (ρ−1)v=2z modulo 64, subtracting 8 times the oriented y⁴κ₈(2) on the right at two. Here y is the marked toric vector at two. The integral coboundary divided by two is a genuine integral torsion cocycle because the action is trivial modulo two. Away from two take T_v to be this cocycle. At two add 4 times an oriented lift of y⁴κ₈(2) through modulus 64. Thus T_v reduces pointwise to z modulo 32. For the lift through 64 one may start with κ₆₄(2) on the toric line of twist χ⁵. Its discrepancy divided by 16 is the cup of the character (χ⁴−1)/16 modulo four with κ₄(2) in twist one. That character factors through the cyclotomic extension, and local reciprocity at 2 sends the uniformizer 2 to the identity on 2-power roots of unity. The cup is zero in local H² by the invariant isomorphism. Subtract a cochain correction multiplied by 16. This suffices at modulus 256 after multiplying by four. No integral lift at all higher precisions is claimed.

For the prescribed integral Y use [IR17](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/8f6f5dc5fd1bfc4e36bb7bc3c8bb051b17fef6cd/research/independent/18-dyadic-next-digit.md). Its dyadic toric evaluation is divisible by 32 on cocycles. Pairing the new toric term with Y therefore uses only the binary Kummer class of 2. IR17 gives exactly the same bit for Z′(Y)/32. Torsion terms vanish in the integral pairing. Consequently the compact trace of (d z̃/32,(z̃−T_v)/32) against Y modulo eight equals 4δ. This follows by multiplying the trace by 32 as in [CB108](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/108-prescribed-digit-compact-support.md) with upper coefficient modulus 256. It is immaterial which odd orientation scales 4δ. When allowing the auxiliary prime, the unramified target and global classes there have zero local cup.

## Three contractions

By [IR2.1 and IR2.4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/37858588decf6b442356d11251ab4ca09700bf19/research/independent/02-quadratic-transfer.md) the reduction of Y is the transfer of (e₃+4e₄)κ₈(y′) from K, plus 4e₃χ₃₀ over ℚ. Indeed e₄ is invariant modulo two, and y′ has norm μ times a square. All three contractions use the same local target. The rational one reads (L−T₃)/32 modulo two on the Artin word of 30. Over K the third slot reads (L+64f−T₃)/32 modulo eight, with f as in Result. The fourth slot reads (L₄−T₄)/32 modulo two, where the following explicit lift suffices. The binary contractions each carry a factor four. These formulas follow by changing the relevant coordinate of z̃ to the displayed lift, making that component of the global differential zero. The local difference divided by 32 is then a character because the corresponding row is invariant at the divided precision. The choice of the common cup sign does not affect 4δ.

Put g=(a,b;c,d) on H. Set U=c/4 and D=(d−1)/4 modulo two and use Cz,R of Round 43. Define modulo 64

    2ν = k_λ + 12 k₂ + 8 k₅ + det(g)−1,
    L₄ = 2ν + 16 k₂ + 4(Cz Rk)₄ + 32 U D.

Here k_λ is the signed λ⁻¹ coordinate and the initial −1 column is omitted from Cz. In the first line the subscripts 2 and 5 are rational radicands. Before the product correction this is a twist-one cocycle. On H one has z₁,z₂,z₃ divisible by eight, z₃/8=D modulo two and z₄/2=U modulo two. Expansion of row four gives the extra action beyond the twist modulo 64 as 32(U(g)D(h)+D(g)U(h)), precisely the coboundary of the product correction. The matrix checks cover 16384 signed sections and the six translation steps. These suffice for the reduction of L₄ since the translations enter additively. The linear expression for 2ν retains the full k_λ modulo 64. Only the reduction of the matrix entry in det−1 through 64 is needed for that term.

## Embeddings

Use the [Round 34 orientations](../034/Local.md) and [IR2 local words](../032/Phases.md). The six independent translations of Result allow all higher offsets to be set to zero after fixing the three marked low residues. At the second split place conjugate by the lower shear A of step two, with k(A)=(0,1,0,0,0,0). For the first word h use g=A⁻¹hA, k(g)=k(h)+(det h−1)k(A) and v′=ρ(A)⁻¹(v+2z(A)). The plus sign is forced by the cocycle identity. Use the actual second Artin exponents before conjugating. The script recomputes the coboundary equation on every word. The displayed F and I are the Frobenius fixing half-nome roots and the corresponding tame generator before transport.

At two, [all 32 surviving choices source](variants.py) in the first frame give zero for the unadjusted binary evaluation on 30. The χ₇ correction adds one. The unadjusted values on −1 and 2 separately vary. No individual choice for those values is assumed. Higher offsets by steps (2,8,8,1,1,1) change z by a coboundary on the corresponding D column of Round 43. Its third component vanishes modulo 64 by the weighted divisibilities, and the carry change in L is even before multiplication by 32. Thus the reduced offsets suffice.

At infinity use the real continuation of the marked Tate chart at the μ cusp, with positive half-nome, toric A and top B. This sign choice is a separate arithmetic input to check in review. More explicitly take the complex eighth root exp(πi/4) in the toric parameter and the positive real top parameter. They give the ordered two-torsion of the branch x=0,1,λ with 0<λ<1. The whole sign of the uniformization can be chosen to match the bottom-right condition modulo four, and the remaining change is in the full marked image as in Round 34. The common oriented pairing identifies ζ₈ with that eighth root. At the cusp [the first split leading terms](../032/Phases.md) give Λ₈ with phase ζ₈⁻¹ and M₈ positive since √2 is positive. The sign of the chart is essential. IR2 imposes f₁(B₈)=X₁(B₈)/(2(1+s)). Negating B₈ changes only the left sign. In the top parameter t^(1/4) the right side leads with positive 2t^(1/4), so the marked chart has the same sign as the first split calculation. One cannot negate the marked columns after this normalization. Along the real interval the two ratios to the positive real radicals are continuous eighth roots of unity, so retain these phases. This uses continuation of the marked torsion sections, with the same choice of Weil pairing, from the near-cusp chart. In this frame conjugation is diag(−1,1) with offsets (0,7,0), giving k=(0,−14,0,0,0,0). Its unadjusted third character is zero. The reduced phase test by itself would also allow the opposite bit.

## Readout

| p | embedding | F exponent | I exponent | (L−T₃)/32 mod 8 | (L₄−T₄)/32 mod 2 |
|---|---|---:|---:|---:|---:|
| 5 | ramified | −41 | −164 | 1 | 1 |
| 7 | first | −9 | −27 | 4 | 1 |
| 7 | second | 10 | 30 | 6 | 0 |
| 17 | first | 11 | 82 | 5 | 0 |
| 17 | second | −10 | −90 | 6 | 0 |
| 43 | ramified | −1 | −68 | 4 | 0 |

For the fifth column use the least section L in 0 through 63 and the representative of v printed in [read.txt](read.txt). Only the sum after adding 2f has the local character interpretation. IR2.4 kills the transferred terms at 2,3 and infinity. The two rational contributions of one occur at 2 and 43, so cancel modulo two. Thus the constant is 26+4·2+4·2=42, equal to two modulo eight. [The ordered product source](check.py) has elliptic matrix (41,48,144,25) modulo 256 and radical coordinates (46,24,40,56,58,18) modulo 64. The sum of the five successive Ω carries is zero modulo four. This gives Result.

## Checking the proposed reduction

The suggestion correctly separates the four candidates by the sum of their valuations at 5 and 43. The proposed standalone 714 test depends on a choice of trivializer. In [read.txt](read.txt) the original A210 choices give totals 0,1,0 for μ,10,6 respectively. Adding 8m₄ to the trivializer at 5 preserves its defining equation modulo 32 and toggles both the μ and 10 outputs. Adding 16m₄ at 7 toggles μ alone. These changes allow either 10 output even with μ held fixed. Further, the scalar pure projection of Round 33 is not by itself a full dual cocycle modulo 64. A difference of full normalized lifts must retain the other coordinates. The proposed shortcut therefore does not supply the bit.
