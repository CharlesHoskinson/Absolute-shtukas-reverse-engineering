# A single sign can cancel the first marked projection at level 25

**Local conditional deduction pending independent review.** Consider the first projection of [IR41 §1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/31134a40579252a4a70c6bebb61b771dc4203038/research/independent/43-marked-trace.md), with three depth-two tops and one bottom. Allow a separate contact-one factor from the root endpoint to contribute to that same coefficient, with a unit scalar, ordinary monic trace and the constant-twist unit cups of [Norm](Norm.md). Reduce modulo five after summing at level M. Then

* At M=5 no such unit correction, or sum of these, cancels the projection, even over the IR40 test field.
* At every M≥25 one such correction matches the normalized D term over L_n modulo fifth powers and cancels the projection over the IR40 testing field. At M=25 multiplying that input by five also matches the fivefold projected class modulo 25, with sign chosen for matching. This includes the commonly cleared homogeneous projection up to its scalar unit under the normalization in [Marks](../061/Marks.md).

This identifies a real distinction between tests with and without cross-corrections. IR41 excludes arbitrary additional lower contacts. Its conclusion on the specified two endpoints is unchanged. The calculation neither supplies an integral comparison nor cancels an unscaled class modulo 25.

## Two directions

Call the strict j=1 Kummer products for positive index one at depths one and two R and D respectively. At every level the reduced products agree with their level-five representatives by the fiber norm in [Theta](../061/Theta.md). In the stated IR41 projection the residue is a nonzero multiple of D in the testing field. Over L_n the other positive terms of contact above two vanish by the strict coefficient estimate of IR40 for j=1, since 3/5+3/4>5/4. A sign swap at contact two changes the sign by the doubling identity. All monomial removals are understood in the same normalized realization as IR41. When only a tower equality is specified, the construction matches its D representative over L_n and the original equality holds in that tower.

In L₁ the gaps of R,D are 26,6 by [Depth](Depth.md). Both exceed the unit cutoff 5. Adding any unit correction of [Norm](Norm.md) preserves the leading gap of every nonzero combination. No such gap occurs among the three restriction-kernel generators or their products. Thus the exclusion survives the additional extension for n=1.

## The calculation in larger fields

Here is a field path entirely inside L_n. The numbers are gaps. Each step uses (1) of [Depth](Depth.md) on distinct gaps only.

| Field | R | D | Next adjoining root and gap of its radicand |
|---|---:|---:|---|
| L₁ | 26 | 6 | ζ₂ at 16 |
| L₁(ζ₂) | 66 | 6 | H₂ at 21 |
| L₁(ζ₂,H₂) | 246 | 6 | r₂ at 2621 |
| L₂ | 246 | 6 | ζ₃ at 1996 |

Indeed H₁ had gap 17 before adjoining ζ₂. The gap of r₁ goes from 121 to 541 to 2621. Thus at n=2 the cutoff 125 contains D and excludes R over L₂. This last exclusion concerns L₂ before further extension. In fact 246 is prime to five. The D class has optimal depth 15625−6=15619 in L₂, and the norm threshold is 15500. A representative z of that depth gives c=(z−1)/λ₂ of integer valuation 119. Its class is nonzero even after extending by IR40. For a fivefold match, a quotient which is a fifth power becomes a 25th power on raising it to five.

For n≥2 first adjoin r₂ through r_n to L₁. Each step preserves the two gaps. To see all the needed transitions, start over F(r_j), F=Q₅(ζ₁), where r_j has valuation four and e=4·5^j. Adjoining H₁ gives r_j gap 25·5^j−4 by the nonunit calculation. Adjoining ζ₂ then H₂ changes this successively to 5 times the preceding gap minus 64, then 5 times the preceding gap minus 84. All these numbers exceed the gaps of the next respective auxiliary extensions. Thus one can interchange each r_{j+1} step with the auxiliary steps. In detail, the gap of 6 is always one over F(r_j). The gap 16 for ζ₁ after H₁ persists on passing to j+1 because 25·5^j−4>16. The gap 21 for H₁ after ζ₂ likewise persists because the next value is ≥541. Over L₁(r_j) the r_{j+1} gap is at least 121, so R,D retain 26,6. After ζ₂,H₂ they have 246,6. In particular D already meets the cutoff in this subfield, whose ramification index is 4M·125.

For n≥3 we can improve the result for R by including ζ₃. To compute its input gap start over Q₅(ζ₂), where ζ₂ has depth one and gap 24. The gap of 6 here is one by (1) over F, while 5 becomes a unit class of depth 16 and gap 9. Adjoin H₁, then r₁, then H₂. The input gaps are 1,41,21, and the ζ₂ gaps become 116,416,1996. The r_{j+1} gaps after all three auxiliary steps H₁,ζ₂,H₂ are at least 2621 by the preceding paragraph. Hence the ζ₂ gap persists for every j, including j=2 as used in the table. Adjoining ζ₃ preserves 246 and 6. The resulting subfield F(r_n,H₂,ζ₃) has ramification index 4M·625, so both gaps now meet the cutoff 625. Inclusion into L_n preserves the resulting lower bound on normalized depth. Thus even any combination of R,D can be matched modulo five at n≥3 by a single unit on one factor.

## Limits

The correction depends on the precision and uses the larger coefficient field. It need not descend, respect both signs as a single Cartier product, preserve top labels, or come from the original input before evaluation. The paired vanishing in [Round 61](../061/Contact.md) requires a joint class and equal trace weights. There is no contradiction. A system compatible all the way to level five within this unit model cannot cancel at every level because the first test fails. The image of all syntomic classes at level five, a joint homotopy lift and an independent degree inequality remain open.
