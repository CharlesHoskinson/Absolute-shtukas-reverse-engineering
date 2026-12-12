# Each contact-two block has zero trace on the joint chart

Local deduction under the [joint overlap](Joint.md) and [perfect-prism comparison](../067/Window.md) assumptions. At M=25 suppose at least five distinct factors W²⁵−a_i, all of contact at least two, occur in a single product over A. For any **one** weight-two degree-one syntomic class on the product with coefficients modulo 25, each block separately has zero unweighted trace over the test field. Contact ≥3 follows from [Round 67](../067/Window.md) by restriction. We prove the contact-two case without assuming that ordinary unit cups generate the source.

## Combining the low exponents

Evaluate T,H by the compatible Teichmüller systems for r₂,H₂. Thus d generates ker θ and F also belongs to (d). Use [the conventions of Round 68](../068/Trace.md) for y,ξ over the chosen contact-two parameter 25u. Write S_j=Σ_{i=0}^{24} ξ^(ij). The block trace of the representative h of [Joint](Joint.md) is represented by Σ h_j y^j S_j. The constant contributes 25h₀=0. For j prime to five,

    S_j=d φ⁻¹(d) E_j,   S_{5j}=φ(S_j)

by the same two cyclotomic factors. For any j not divisible by 25 one has at least S_j∈(d). At j=25, S₂₅ has weight at least two. Indeed ξ²⁵−1 belongs to (d), and in the expansion of the geometric sum the constant and linear coefficients are 25 and 300, both zero modulo 25.

For 1≤l≤31 write R_l=d A_l after evaluation, using representatives in I before reducing the coefficients. Then P(R_l) evaluates to φ(A_l) by functoriality. Errors from (25,I³) in the first equation of (1) evaluate into (25,d³), so are killed after multiplication by S_l for these indices not divisible by 25. By [Joint (4)](Joint.md), R₂₅ can be lifted in I²+5I since the quotient by I is five-torsion-free. Thus A₂₅ has weight at least one.

Pair k and 5k for k=1,2,3,4,6. In the following identities multiply the sum for these indices by k, a unit. First use k h_k=d A_k modulo the stated errors and replace d²b by φ(b) in the cokernel. This gives

    d y^(5k) φ(E_k) [φ(A_k)+φ(d) k h_{5k}].

Replace φ(d) by 5 in the bracket, since φ(d)−5=−T¹²⁵ has weight five. Now 5k h_{5k}=d A_{5k}−φ(A_k) modulo (25,d³). The bracket reduces to d A_{5k}. A second application of the divided map gives

    y^(25k) φ²(E_k) φ(A_{5k}).

For k≥2 the weight is at least 2k>7/2. For k=1 use 25h₂₅=0 in (1) to replace φ(A₅) by d A₂₅ modulo (25,d³). This gives weight at least 2+1+1=4. These terms all die by the strict cutoff of Round 67.

## Other indices

For remaining prime-to-five j from 7 through 31 use j h_j=d A_j and the first substitution alone, of weight at least 1+2j/5>7/2. The multiples of five up to 31 were paired above except for 25, which has weight at least 2+2. For 32≤j<50 use 1+2j/25>7/2. For j≥50 the y power alone has weight at least four. No coefficient beyond the known representative is required. This proves the claim.

## Application to the marked test

For the two Frobenius endpoints of [IR41 §2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/31134a40579252a4a70c6bebb61b771dc4203038/research/independent/43-marked-trace.md), all positive contacts are at least two. Thus a common class on five or more distinct such factors cannot match even the fivefold first residue under the stated scalar realization. Each block sum vanishes, so different scalar multipliers between these blocks do not help. This uses specialization to A, and covers classes descending from the original B. It is a stronger restriction on the source than allowing independent corrections on separate factors.

Suppose also the contact-one pair is permitted, together with four or more further complete sign pairs with distinct squared parameters. Restrict to those pairs and push via W=Z² using [AP164](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/100-finite-power-row-gauge-transfer.md). This is base change of the degree-two power map to the joint product in W. Each squared block now has contact at least two. The result above kills each sum over a complete pair individually when the two weights in that pair agree. Other contacts ≥2 can be tested on a subproduct of at least five such factors in Z. The Round 68 construction for the contact-one pair alone therefore cannot supply that value on this larger source. With unmatched signs or unequal weights on the contact-one blocks this last inference is unavailable. The result does not identify the actual supported coefficient diagram or transport either cup homotopy.
