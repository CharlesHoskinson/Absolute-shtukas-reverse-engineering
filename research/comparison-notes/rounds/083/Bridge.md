# Trace degree versus the point-field residue charge

Local deduction pending review. Use [IR58 (1)–(3)](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3b5ce7ab0eca3781d19004a0b92bdab876ee5054/research/independent/60-residue-tensors.md) on the good log charts with the same omissions throughout. Take an F-rational subspace U of E, including E itself. Evaluate its saturated lattice in the [IR47 differential target](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d9acfe0d67e2711ce7b89da2e9d44a4420f169bf/research/independent/49-logarithmic-lines.md) using integral lifts of log forms, over an unramified chart base with the indicated log boundary. Require this evaluation on the point-field lattice to be defined. Use positive marks at contacts and ordinary targets elsewhere. For the trace construction extend the evaluated image by the differential tower injection. For the residue construction use the original point-field lattice.

Write b_v=1 if the residue functional is nonzero on the reduced saturated lattice of U and zero otherwise. Then b_v is the local charge in IR58. For full image length ℓ_v and absolute different exponent d_v,

    b_v ≤ ℓ_v ≤ d_v + b_v.

Indeed at a contact the target in a uniformizer frame is C/(π f′(π)) of length d_v+1. The log differential of a branch value π^n u has coefficient n+π u′/u, and ordinary differentials have coefficients divisible by π. Reduction is precisely (1), including when p divides a contact multiplicity. Thus b_v=1 gives the entire target. If b_v=0 the image lies in π times the target. Away from contacts the ordinary target already has length d_v. This proof also works after unramified chart splitting by faithful flatness. It applies to the full lattice image before trace comparison.

Let R be the IR58 charge R₁(P,U;F), δ the normalized logarithmic discriminant of F, D the weighted sum of full image lengths, and Z the [minimum trace degree](Global.md), using arbitrary k_v≥1 and the same omitted places. Then

    R ≤ D ≤ R+δ,       Z ≤ D,
    R − Σ_{b_v=1} log Nv / ((p_v−1)[F:Q]) ≤ Z.

For the last bound each active term has ℓ_v≥e_v by the different inequality. For x≥1, G(x)≥x−1/(p−1). To obtain a bound per unit of R one needs the following refinement. When e_v≥2 and p≥3, e_v G(1)≥2(p−2)/(p−1)≥1. For e_v=1 use G(1)≥1−1/(p−1), and for p=2 use nonnegativity. This proves the displayed estimate. In particular for any η>0,

    (1−η) R − Σ_{p<1+1/η} log p/(p−1) ≤ Z ≤ R+δ.

Indeed the normalized sum of log Nv over any subset above p is at most log p. The constants are independent of field degree, the subspace and the layers. This gives a two-sided comparison between two finite charges. It supplies no bound on the archimedean degree in IR58 (3) and uses none of its scalar hypothesis (S). It does not recompute the point-field functional over ramified extensions.
