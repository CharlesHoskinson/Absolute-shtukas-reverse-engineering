# Exact last-digit loss on the original positive contacts after normalization

Local deduction pending review. Fix the split projection, unweighted generic sum and twist conventions of [IR41](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/31134a40579252a4a70c6bebb61b771dc4203038/research/independent/43-marked-trace.md). Use ordinary units with a constant twist on the raw quotient with coefficients in O_{L_n}. Unlike [the original order](Order.md), this allows every element of the normalization on the base. A weighted prescribed input on the strict side is being matched only after evaluation and integration. On the raw side we allow a freely chosen unit in the indicated coefficient.

For d≥2, every such norm on Z^M=5^d u is a 5^(d−1)-th power. Its specified root, taken by log and exp, has modulo-five image precisely the contact-one norm image of [Fields](Fields.md) for parameter a=5u. Here we take the norm of a unit with constant coefficient one. Arbitrary constant coefficients contribute M-th powers and may be discarded before taking roots. When n≥d the root class modulo five is independent of this choice.

Indeed for 1+cZ the root is

    exp(5^(1−d) log(1+5^d u c^M)) ≡ 1+5u c^M

through order 5/4. Terms of logarithm degree k≥2 after division have order at least dk−v₅(k)−d+1>5/4 since 4v₅(k)≤k−1. Higher exponential terms have order at least two. For the k-th polynomial factor in [Norm](../062/Norm.md), k≥2 and g=gcd(k,M), the logarithm has order at least dk/g+v₅(g)≥d+1. Thus the other roots are trivial modulo fifth powers. This proves the image statement. For n<d the norm class itself vanishes at level M.

## Sharp instances

Let S denote a primitive strict projection, with residue as in IR41. Its order in the testing field modulo M-th powers is M by the nonzero residue and the presence of compatible roots of unity. Hence 5^s S with s<min(n,d−1) cannot be a norm on a contact d block, or a sum of such norms on contacts at least d. At n=d the matching of 5^(d−1) S needs just the residue. The same construction works for 5^(n−1) S at all n≥d by raising the chosen unit to the power 5^(n−d).

| Positive supports allowed | Projection | First sharp precision | Least loss there |
|---|---|---|---|
| Depth two and higher | IR41 depth two, j=1 | 25 | one factor of five |
| Depth five and higher | IR41 depth five, j=3 or 4 | 3125 | four factors of five |

For the first row D has gap 6 and [Fields](Fields.md) gives the required unit already over any one of the six degree-five fields. For the second row the two target residues are in the norm range even over E_n. By [IR40 §§4–5](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a25cb8e38f22be3390e948625abf2640f8cf6a3b/research/independent/42-strict-traces.md), at j=3 the surviving unit has order of difference 5/4. At j=4 remove the rational principal unit and use the ratio involving H₁, with integer depth 24 in Q₅(ζ₁,H₁) of index 20. This has gap one, preserved on adjoining r₁ at gap 21 and on every further E_n step. Both fit the cutoff five. The actual unit is primitive by the residue 23 modulo 25 in [IR35](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/0045463cb6c0e5f84f68f6917c0ce4f5c1e6c260/research/independent/37-branch-periods.md). The construction is coordinate by coordinate.

Thus even a depth-two block on its own can match the commonly cleared first projection at 25 after allowing normalized coefficients. With the original order the same match fails by [the symmetry test](Order.md). If arbitrary normalized depth-two cross-corrections are admitted for the other two coordinates too, one factor of five suffices at 25 for each of them by the same root formula. If their raw corrections are confined to depth five, the fivefold classes at 25 remain impossible in this unit model.

For n>d the interval between the necessary loss d−1 and the sufficient loss n−1 is open here. This does not prove exact losses for arbitrary syntomic classes, simultaneous transport, or a single correction compatible in n.
