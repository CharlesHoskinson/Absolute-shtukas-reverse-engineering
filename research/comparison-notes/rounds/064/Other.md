# The other two projected residues for contact-DVR inputs

Local deductions using local reciprocity and the same ordinary scalar realization as [Transfer](Transfer.md). Fix M=5^n and allow F₅ coefficients on the degree-M geometric factor. Corresponding last digits at level M are obtained by the coefficient inclusion. The assertions are about each projected coordinate with a freely chosen input. In particular the j=4 statement concerns the indicated depth-five contribution to the common bottom.

## Three bottom copies

At j=3 the twist is four. Its mod-five Galois module is constant. The [IR40 §4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a25cb8e38f22be3390e948625abf2640f8cf6a3b/research/independent/42-strict-traces.md) residue for contact five is the nonzero unramified class. Indeed after choosing ζ it is represented by 1+cλ⁵ through order 5/4 for a unit c. Substituting 1+λY as a fifth root and dividing by λ⁵ gives Y⁵−Y−c modulo the maximal ideal. This separable polynomial has a root over the degree-five residue extension and none over F₅. Hensel lifting identifies the unramified character. The identification uses the residue field of L_n before extension. Survival in the larger testing field follows from IR40.

Local reciprocity identifies H¹(P,F₅) with continuous F₅-valued characters of P×, and corestriction with restriction along Q₅× → P×. Choose a character nonzero on 5. It exists since 5 is not a fifth power in P. To see this, write a=5u_* and F_n=Q₅(ζ_n). Inside L_n the translation fixing y=a^(1/M) up to the chosen rational unit decomposition has coordinates (−α,1) modulo M, with u_* a Teichmüller unit times 6^α. This translation fixes y exactly and moves every fifth root of 5, since α is a unit by the actual residue ±23 modulo 25. Thus P×/P×⁵ contains the nonzero class of 5, and its finite vector space admits the required functional. Finiteness and continuity follow from the logarithm bound on deep units.

The corestriction is nonzero on 5. Its component supported on rational units factors through the cyclotomic extension Q₅(ζ₂) by local reciprocity, with 5 acting trivially there. It dies in K. The remaining unramified component restricts nontrivially since L_n is totally ramified. Thus the restriction supplies the IR41 line up to a scalar. Apply the same stable-degree comparison on O_P in weight four and pull back. This matches the reduced j=3 contribution.

## Four bottom copies

At j=4 the twist is five, which is isomorphic to μ₅ as a Galois module. Consequently every rational corestriction is represented by a rational element under Kummer theory. Every rational element has a fifth root in L₁, including 5, all principal units by the generator 6, and the Teichmüller factors. Hence all these corrections vanish already over L_n. But the [IR41](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/31134a40579252a4a70c6bebb61b771dc4203038/research/independent/43-marked-trace.md) j=4 contribution survives by IR40 §5 for the actual primitive unit. This excludes a match modulo five from any sum of these DVR inputs. It also excludes the last digit when using coefficient inclusions from F₅. For unrestricted Z/M inputs a vanishing residue alone does not give that last assertion.

The distinction between the two bottom counts uses the Galois action before splitting. No simultaneous lift, or theorem about every class on the singular raw ring, follows.

### A stronger exclusion for rational transfers

Let V=ω H₁^α be the actual unit root at depth five, with ω Teichmüller and α a five-adic unit. The [IR40 §5](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a25cb8e38f22be3390e948625abf2640f8cf6a3b/research/independent/42-strict-traces.md) representative for j=4 is (1−5V)^(−1) modulo fifth powers. Under the translation g moving H₁ by ζ, the ratio of its translate to itself is congruent to 1+5ωαλ through order 5/4. This is nontrivial by the critical unramified test of §4 there. Thus the target residue is not fixed on K. Discarding the twist does not affect this translation since it fixes the roots of unity.

Consequently no nonzero multiple by 5^s with s<n of a unit lift of this contribution can be a rational restriction modulo M. Indeed if the translated quotient raised to 5^s were an M-th power it would be a fifth power, contrary to the preceding computation. The unit-kernel argument of [Commutator](Commutator.md) again passes from L′ to K, where rational restrictions are fixed. Here and below the depth-five bottom term is compared on its own, before any cancellation with contributions from other endpoints.

## An alternative at 25 on the radical order

Allow the enlarged order A_n=Z₅[r_n,H_n,ζ_n] of [Round 63](../063/Order.md) and a separate contact-one input. This order includes the twist sections. We make no claim that they descend to B. For both j=3 and j=4, ordinary unit cups on this order can match the fivefold residue at 25, even though all their primitive residues vanish. More generally they match the last digit at n≥2 after the indicated additional powering.

Indeed modulo five every coefficient c of A_n can be replaced in the contact-one norm by a rational residue representative. Their difference has order ≥1/M. After M-th powers the difference has order ≥1 by successive binomial expansion, so the norms differ by a fifth power. Rational units die in L₁. The remaining polynomial factors vanish by [the norm calculation](../062/Norm.md).

Now take c=ζ_n−1 for j=3, or c=H_n−1 for j=4, and use 1+cZ with the corresponding constant twist. Write a=5u. For s=H₁−1 we have, through order 5/4,

    (ζ_n−1)^M ≡ λ⁵ ≡ −5λ,
    (H_n−1)^M ≡ s⁵ ≡ 5(1−s).

For the first step, (X−1)^(M/5) differs from X^(M/5)−1 by order at least one by reduction modulo five. Both have order at least 1/5. Raising to the fifth power raises the error above 5/4. The other congruences follow directly by binomial expansion. Multiplying by a makes all omitted errors strictly deeper than 9/4, invisible modulo 25th powers. Thus the norms 1+a c^M are represented by

    (1−5uλ)⁵,      (1+5u(1−s))⁵

respectively. The first inner unit is a nonzero critical residue. The second, after removing the rational unit 1+5u, is 1−5u s through order 5/4. This spans the same mod-five line as the depth-five j=4 target since (1−5V)/(1−5ω) ≡ 1−5ωαs through that order. All indicated leading coefficients are nonzero in F₅. Raising the raw units to suitable integer powers therefore matches the two desired fivefold contributions at 25. At n>2 raising also by 5^(n−2) gives the last digit.

Combining these coordinate tests with [Transfer](Transfer.md), each of the three fivefold projected values at 25 can be supplied separately after allowing this coefficient order and free cross-corrections on a single sign. This is not a simultaneous comparison on the original marked source.
