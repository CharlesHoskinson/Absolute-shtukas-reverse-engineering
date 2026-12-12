# Phase audit at projected precision 64

The necessary equations in [projected.py](projected.py) force **R₅=R₄₃=32 modulo 64** under the stated normalization. I found no dependence of this conclusion on any permitted higher radical sign or common orientation refinement. The simultaneous B₀ frames and signed eighth roots are the inputs of [frame-review](frame-review.md) and [roots-review](roots-review.md). This checks the finite necessary conditions, not the existence of integral lifts of every finite assignment.

## Root changes

Fix √15 first. Write χ for the determinant. The omitted higher root changes of t,l,m,n are (χ−1) times (2x,8y,8z,2b), respectively. In full.py neither X nor L changes parity. All three pure projections are unchanged modulo 64. The odd entries change by 8(χ−1)(x+y) and 8(χ−1)(x+z+b), multiples of 16. The reconstructed middle entry is unchanged modulo 32. Thus the omitted changes lie in the local freedom used in projected.py. This includes the difference between 2 and −14 for the real inverse-λ coordinate.

Changing the sign of √15 simultaneously changes n by χ−1, u by E and w by A+B+E with A,B,E the binary λ,−1,μ characters. In particular the second pure projection can change by 32E. It would be unsafe simply to discard this sign at precision 64. I checked both choices in the local elimination below. The reported free entry itself uses the first projection at 3,5,43 and the second at 7,17, where E(F)=0. Thus the assignment to free[p] on each pass through the loop is independent of the last sign processed. At infinity the second representative n=2,w=1 uses the conjugate norm sign required by negative √15. Both real cases give the same eliminated equations.

## Common orientation and an adversarial test

The marked pairing fixes the product of the local orientation and det B₀ to one common unit, equal to 1 modulo eight in these conventions. Multiplying all orientations by 1+8j leaves the signed eighth roots and binary norm bits unchanged. It adds 8jA and 8jE to the two odd coordinates modulo 16 and leaves the three pure projections unchanged. This is exactly translation of the global correction mask by

    (j mod 2) · (pair_mask(1290,25585) << 21).

Indeed a change by eight in either odd coordinate gives the middle shift −11·16=−16 modulo 32, as in vec. The first two pure correction slots are untouched. Any further unit rescaling of an already normalized free value 32 modulo 64 fixes it.

I also allowed the two orientation parities separately at each of the five primes as a falsification test. The local right sides were sensitive at 3,7,43 and insensitive at 5,17 and the real place. Of the 32 mixed patterns, precisely 16 were consistent, namely those with matching orientation parity at 7 and 43. All consistent patterns still forced the two values. Mixed orientations need not represent global root choices. This test shows why indiscriminate mixing can produce a spurious inconsistency.

## Independent local elimination

I ran two capped replays. For a local relation matrix A at modulus 2¹⁸ I formed the single matrix

    A · diag(64,16,32,16,64, …),

repeating the five entries for each generator. This permits exactly the discarded digits in the projected data. If L reduces this matrix with pivots dᵢ, solvability requires the entries of L A on each proposed column to vanish modulo their respective pivots. I applied that test to the reference and the 35 binary correction columns. This directly eliminates the unknown higher digits without first saturating the relation matrix. Necessity alone suffices for a forced value.

For every place I varied both signs, all four orientation refinements and all four residue choices independently for each of the four omitted root offsets, for 12,288 local variants in total. The reduced reference residues depended only on orientation parity. The uncorrected free entries in prime order 3,5,7,17,43 were always (0,0,32,32,0). For either common parity the global binary matrix had rank 26 and 512 assignments. In the baseline orientation the possible first correction squareclasses were exactly 2,43,645,30. More directly the Frobenius evaluation masks for that slot, with low bit first in order −1,2,3,5,7,17,43, were 0x7e at 5 and 0x5f at 43. Reducing either mask by the augmented binary rows gave exactly 1 shifted left by 35, the constant bit. Both correction values are therefore 32. This conclusion is independent of the other three free entries.
