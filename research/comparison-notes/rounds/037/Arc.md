# Testing the proposed arc substitution

One possible approach was using the full residue system of IR10 arcs as the cyclic group of IR13, with a correction prime separating the diagonal. The correction-prime idea works on a difference grid, as the [317 example](Result.md) shows. The proposed reindexing fails to preserve the width budget.

Indeed let p have |e_p|=A in [IR10](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/aa2f23d460efc4042f96de77baa8744197d6f342/research/independent/11-localized-height-bound.md). For original labels indexed by j≤Y, f_p(j)=±j exactly. Dividing by a reference monomial translates these exponents by a common amount. Reindex the labels by the residues i modulo m of the arc indices v_i while retaining z. On any coset of size d≥2 the extreme representatives differ by m(1−1/d). Consequently

    range(f_p(j_i) − i e_p/m) ≥ A(1−1/d) − Y.

This term survives the two-slot width test and costs at least (A/2−Y) log 2. In the failure regime A≥H/(2U), Y≤A^(1/4) and log Q≤5U with H/U² tending to infinity. The gain cannot pay that cost. Choosing a new z or regrouping terms would need a fresh common-residue and exponent argument.

The constant-correction submask in Result also shows why no distribution of auxiliary valuations follows from mere point counts in the arcs. Every occupied arc there contains only units for every auxiliary prime. This is a test of the proposed implication, not a counterexample to the IR10 height estimate.
