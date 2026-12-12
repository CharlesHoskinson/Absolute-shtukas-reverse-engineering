# Review of the joint rank on J

The ranks in [Rank.md](Rank.md) hold for the raw signed moments. Qualify the opening sentence about norm inputs. The depth-two test modulo five suffices for ranks 11, 9 and 8 and for integral surjectivity of the root and depth-two pair. The proof of rank seven for **every** pair also uses the depth-five calculation, as the later paragraph correctly explains.

## Upper bound and independence

AP34a–b give classes on the full local group with the ordinary symmetric convention. A change of top lift adds a cyclotomic coboundary to the shear and changes the first-bottom coordinate by a multiple of the top on J, hence by zero. A coboundary of a lifted pure-top vector adjusts the top cocycle by any desired coboundary and vanishes on J. Thus the two Kummer representatives can indeed be fixed simultaneously in every channel. This step uses the full local group before restriction.

Writing the defect as f(gh)−f(g)−χ(g)²f(h), the defect of b−2ua is

    2χ(g)(u(g)a(h)−a(g)u(h)).

The wedge kernel in the three coefficient variables has dimension at least two. Its restriction image has dimension at most one by local Euler characteristic, since the invariants in twists 2 and −1 both vanish. This gives the upper bound two. On the lower side, a commutator detects the root alone modulo five and the depth-two test supplies the second independent character. In fact the two give an integral basis for the simultaneous first-bottom projection onto these two coordinates.

The depth-five character is nonzero already on the commutator subgroup. For pairwise independence the ratios of the commutator ideals to the full ideals have valuations 0, 1, 2 in increasing depth order. These are invariant under rational rescaling. I checked the revised orbit bounds in [Commutator.md](Commutator.md) and independently verified all four truncated norm identities by modular convolution, multiplying across the denominators. The obstruction at digit 623 has tame weight 3 modulo 4, distinct from the two possible weights 0 and 1 killed by restriction. Individual image ideals alone would not establish the rank upper bound.

## Higher layers and quotient

For a putative linear dependence, take the largest bottom count j present. Applying j−1 conjugation differences gives the claimed leading multiplier, respectively 1, 3, 6, 6. In degree one of the translation variables the two basis coefficients in a relation would each express the same nonzero third W as a multiple of a different independent W. In degrees two and three one mixed coefficient suffices. The polynomial evaluations range over the whole translation lattice by the unit minors of AKS23 and the two independent Kummer generators. Modulo five all multipliers survive and polynomial functions of these degrees determine their coefficients. The pair test gives eight independent coordinates modulo five before bottom identification. The compact additive image contains the closed integral span of any eight lifts of a basis.

Over the rationals the eleven-dimensional image exhausts the direct product of its first-bottom plane and the nine higher coordinates by dimension. With nonzero weights the common bottom removes two dimensions. The AKS23 kernel is one line in the linear and bottom layers, both already full. This removes precisely one further dimension. For two channels the kernel meets their sum trivially since every relation coefficient is a unit. Their compressed image is primitive in the seven indicated directions for the integral unit-weight pair, by taking the two tops as basis. These statements concern J and do not extend the rank-seven assertion to the smaller commutator subgroup.
