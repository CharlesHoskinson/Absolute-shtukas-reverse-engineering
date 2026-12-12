# Signed local roots and omitted offsets

I find the norm and Kummer choices in [places.py](places.py) consistent with the signed global realization in [Round 33](../033/root-review.md). The local row tests are unchanged by the higher root choices. I assume the marked frame and orientation as in [Round 30](../030/Phases.md) and [Round 32](../032/Phases.md). The independent frame and row-space questions are separate.

## Norms

Write A,B,C,E for the bits of λ,−1,2,μ. Set r=Λ₈⁻⁴, s=M₈⁴, D=√2, S=√15 and i=ζ₈². The three norm inputs are

    α₁=160+215s,    α₂=6/5+(215/20)irs,    α₃=1+i.

For R²=α the ordered sign compares gR with R when the quadratic argument is fixed and with gY/R otherwise. The triples of arguments and Y values are (E,A+B+E,B) and (S,SD,D). Thus the use of act(y) in bit is essential. The code then takes u=j₁ and w=j₂+j₃+EC as required. Either choice of R gives the same bit.

For a separate leading-term calculation write ω for the local eighth root, iₜ=ω² and τ for the half-nome. At 3 the signed λ root gives r leading with −4τ^(1/2), and s leads with 1. The sum defining α₁ cancels initially. Its norm gives 15/(160−215)=−3/11 as a leading representative. At 5 and 43 the leading product irs is −1/(16τ). Hence the second summand in α₂ leads with −24/5 using τ leading with 215/1536. In particular it must be added to 6/5 at both places. At 7,17 the leading terms of r,s are −1 and 4τ^(1/2).

The following independent results take S from the unshifted positive rational log convention. Each triple is ordered j₁,j₂,j₃. The last two columns are the combined (u,w) bits.

| p | α₁ lead | α₂ lead | F triple | I triple | F pair | I pair |
|---|---|---|---|---|---|---|
| 3 | −3/11 | 43 iₜ τ^(1/2) | 001 | 110 | 01 | 11 |
| 5 | (215/4)iₜ τ^(−1/2) | −18/5 | 100 | 110 | 10 | 11 |
| 7 | 160 | 6/5 | 101 | 100 | 11 | 10 |
| 17 | 160 | 6/5 | 101 | 100 | 11 | 10 |
| 43 | 160 | −18/5 | 111 | 100 | 11 | 10 |

I used the same residue generator H of order N=p²−1 and computed the sign by direct log subtraction. For α represented by τ^v H^h and Y by τ^q H^z set (d,k)=(p,0) on F and (1,1) on I. Start with d(h+kNv)/2, then subtract h/2 in the fixed case or add h/2−d(z+kNq) in the exchanged case. Twice this result divided by N is the binary sign modulo two. All ten generator pairs matched. The offsets of (D,Λ₈,M₈) are (0,1,0), (1,2,5), (1,7,5), (0,7,3), (0,4,3) in table order. Negating the offset of Λ₈⁻¹ relative to λ retains the unreduced inverse log convention.

## Real place

The marked representative is diag(−1,1), with D positive and positive λ,μ,15. The λ root has phase ω relative to the positive root and ζ₈=ω⁻¹, so conjugation gives l=2 modulo eight. The μ root is positive. The value l=2 modulo 32 used by the code differs from −14 by 16 and is allowed by a change of lift above the eighth root. The first norm input is positive even for the smaller choice 160−√25585. The other two are exchanged with their conjugates, and R times its conjugate is the positive square root of the norm. Thus j₁=j₃=0 and j₂ is the sign bit of S. An eighth root of 15 with fourth power negative can have phase ζ₈⁻¹ times the positive root, giving n=2. This explains the two real tuples.

## Independence of the remaining choices

Fix the sign of S. For χ=det(g) the remaining Kummer changes in the order t,l,m,n are

    (χ−1)(2x,8y,8z,2b),      reduced modulo (8,32,32,8).

The precise reason the low coordinates in [full.py](../033/full.py) are stable is that X and L depend only on the parities after the indicated divisions, and χ−1 is even. The two norm bits remain unchanged. Hence the only changes of V are

    ΔV₁=8(χ−1)(x+y),       ΔV₃=8(χ−1)(x+z+b) mod 32.

Indeed four times each change vanishes modulo 64, so the reconstructed middle coordinate is fixed. These changes are coboundaries of 8 times the corresponding basis vectors with these coefficients, because the odd dual columns act by χ modulo four. This also explains why the correction columns may use canonical rational logarithms independently. At infinity either choice of sign for the rational −1 Kummer generator gives the same local test by the same coboundary argument.

Flipping S instead changes n by χ−1 up to the previous freedom, u by E and w by A+B+E. This is the simultaneous change implemented by sign in configs. In particular it is insufficient to flip n alone. As a separate capped check I evaluated the differences from the full.py formulas for both signs and all four residue choices for each of x,y,z,b at the six places. All 3072 cases were killed modulo 32 by every corresponding local row B. This verifies local test independence, without identifying cochains for different signs pointwise or assuming that arbitrary independent local signs arise globally.
