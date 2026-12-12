# Normalization on a single product of colliding factors

Local conditional deduction pending review. Use the one-generator regular Cartier Thom comparison, localization and integration assumptions of [IR36 §§2–3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/0045463cb6c0e5f84f68f6917c0ce4f5c1e6c260/research/independent/38-supported-map.md), including their naturality on the five-flat complete intersection bases below. The question in [IR41 §2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/31134a40579252a4a70c6bebb61b771dc4203038/research/independent/43-marked-trace.md) is what relative block weights the **unweighted** product trace has after localization. We obtain weight one on every generic root, without dividing by the number of roots.

## Interpolate over a test ring

Pass to a finite splitting DVR O for the given positive parameters and all their M-th roots. The test of a class starts over the original order. Only the degree-zero normalization is checked over a further unramified extension of O if necessary, since restriction on constant H⁰ is injective. Choose integral elements b_i with distinct residues there, one for each of the distinct generic roots z_i. Use paths a_i(t)=(1−t)z_i+t b_i. Put

    D(t)=∏_{i<j}(a_i(t)−a_j(t)),    c=D(0),
    S=O⟨t,Y⟩/(D(t)Y−c).

Here O includes the indicated extension. The constant c is nonzero and D(1) is a unit. Reduction of the equation modulo the uniformizer is a nonzero polynomial, so this hypersurface is flat over O and is a complete intersection after completion. The two endpoint maps exist, with Y=c/D(t). Over S take the single monic equation ∏(Z−a_i(t)). It is regular with finite free quotient, including after either endpoint change. Thus one can use the same proper Cartier Gysin and hyperplane integral, and apply generic localization only after the Thom identification. The generic quotient splits because D is invertible after inverting five. Its labeled idempotents give locally constant trace values in H⁰(S[1/5],Z/5^h), for any fixed coefficient level h under these inputs.

## Why the endpoint values agree

For each center 0 and 1 use the Gauss seminorm of radius ρ from 0 to 1 on the t line over the fraction field. On these two paths the norm of D is at least |D(center)|≥|c| by the constant coefficient in the translated polynomial. Substitute Y=c/D. The resulting multiplicative seminorms extend to the completed algebra since both coordinates have norm at most one. For a polynomial in t,Y this norm is continuous in ρ by clearing a power of D and using the finite maximum formula. Uniform approximation extends continuity to restricted series, also after a fixed scalar denominator. At radius one the two norms agree by integral translation and its inverse. Every idempotent has norm zero or one and hence the same value at both endpoints. Apply this to the clopen level sets of each finite locally constant trace. This proof needs only these two endpoints, with no connectedness assertion about the rest of the base.

At t=1 the divisor is a disjoint union of sections already over O. The projection to each summand agrees by excision with the graph of that section. The oriented first Chern class of a section integrates to one on the projective line by the projective bundle formula. Thus each generic idempotent at t=0 has trace one. This works even when the degree is divisible by five. The projection formula after localization gives the sum of restrictions for every twist and degree on the split field, since each summand is a copy of the base. The same conclusion holds after passage to the larger test field.

This argument uses no independent logification of separate components at t=0. It does not force arbitrary **external** row weights to be equal. It fixes the integration functional on a single scalar Cartier quotient once the prescribed supported comparison has been made.
