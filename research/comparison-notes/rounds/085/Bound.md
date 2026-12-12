# A power saving for exceptional comparison norms

Local theorem pending review. This improves our [round 84 exponent](../084/Norm.md) on the exceptional side. No claim about the best known literature exponent. Use natural logarithms and count distinct projective points, in one field at a time.

Let F have degree d and normalized log discriminant δ. For nonzero triples a+b=c let h₂ be the Euclidean triple height and R the normalized log radical of the three primitive coordinate ideals. Define the normalized excess U=h₂−R−δ−½ log 3. Its interpretation as optimized comparison cost less the rank term uses [TN3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/manuscript/34-trace-norm-obstruction.md). The counting proof uses only this explicit expression. For H≥2, 0≤ε≤1, put E=1+H/log(H+2). Then the number with h₂≤H and U≥εh₂ is at most

    exp(d (min(2(1−ε)/3, (46−44ε)/71) H + O(E))).

Over Q the second coefficient improves to (68−65ε)/105. For ε=0 these are 46/71 over arbitrary fields and 68/105 over Q. Errors for these displayed choices are absolute. Neither exponent gives finiteness. This does not prove P0.

## Reduction to nine blocks

Use [Packing](Packing.md) and [Energy](Energy.md). For each coordinate split the primes of multiplicity ≥2 into four disjoint groups according to that multiplicity:

* Even goes into block 2.
* Of the rest, multiples of 3 go into block 3.
* Of the rest, multiples of 5 go into block 5.
* Every remaining multiplicity is at least 7.

Write x_{ik} for the normalized log radical of block k=2,3,5 on coordinate i and t for the total radical weight of all repeated factors, including the remainder. Each chosen block really is an ideal power and the residual ideal has disjoint support. In addition to h,h_i,r_i,t bin the nine x_{ik} at unit precision. Polynomially many bins cost O(E) in the normalized log count, even at d=1. All inequalities below absorb O(E) per fixed step. Use representative values from a point of the bin, so the linear inequalities on the parameters themselves are exact.

Let q be log bin size divided by d, M=max r_i. We have R+δ≤(1−ε)h₂≤(1−ε)H and R≤h, since h₂≤h+½log 3. Thus the constraints on H and δ in Energy hold. Fixing the three full repeated parts costs at most t+O(E) by the radical ideal count in Energy and binning their individual weights as well. By Packing the remaining cost is at most max(0,R−t−h)+O(E)=O(E). Consequently

    q ≤ t + O(E),      q ≤ R−M + O(E),      3q ≤ 2R + O(E).

For each of the nine blocks the row inequality (1) of Energy yields

    x_{ik} ≤ R+M+2δ−2q + O(E) ≤ 2R+2δ−3q + O(E).

## Elimination

Counting the excess of each multiplicity above 1 gives

    3H−R ≥ Σ_i (h_i−r_i) ≥ 6t − Σ_i (5x_{i2}+4x_{i3}+2x_{i5}).

The sum of the nine coefficients is 33. Hence

    105 q ≤ 3H+65R+66δ + O(E).

For Q use δ=0 and R≤(1−ε)H. For arbitrary F combine 65R+66δ≤66(1−ε)H−R with R≥3q/2−O(E). Rearranging gives the bounds above. The 3H term uses the full height, even when the radical is much smaller.

## Every fixed positive radical budget

Let A=αH with 0<α≤1 fixed and impose R+δ≤A and R≤h. Choose any fixed integer L≥2. Group by the smallest prime dividing the multiplicity, keeping every prime k≤L and putting everything else into the remainder. That remainder has excess at least L. The same argument has total weight W=3 Σ_{prime k≤L}(L+1−k), and yields

    (L+3W) q ≤ 3H+(2W−1)R+2Wδ+O_L(E),
    (L+3W+3/2) q ≤ 3H+2W A+O_L(E).

This is strictly better in the leading coefficient than 2A/3 whenever (2L/3+1)α>3. Taking L sufficiently large therefore saves a fixed positive power for every fixed ε<1 at α=1−ε. Constants depend on L in this version. No uniform gain as α tends to zero is claimed.

## Scope for trace charges

For rational triples, [Gap](../084/Gap.md) gives R−Z=O(√H). Thus the same rational estimate applies to the condition h₂−Z−½log 3≥εh₂ with the same error order. The packing step only needs R≤h+O(E), and the elimination tolerates R≤A+O(E). The numerical count in terms of R is independent of the q-Witt inputs. Its trace interpretation uses them.
