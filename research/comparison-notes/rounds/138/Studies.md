# Where the comparison arguments stop

[Reader guide](../../README.md) · [Mathematical index](../../Index.md) · [Machine-readable claims](../../claims.jsonl)

Start with the [one-line correction and example](../137/Cutoff.md). The first three notes follow its consequences. For P0, read **Where supported Hodge transport is missing** before using any transfer argument. For a proposed matrix construction, test **When does small leakage imply matching?** first.

These are local deductions and counterexamples with internal review only. The cited geometric inputs remain assumptions. Run `python3 -B replay.py boundaries` from the comparison notes directory to test the finite examples. Each check is also runnable alone. Keep assertions enabled. A successful run does not certify a general proof.

Source references of the form `brox/<revision>/<path>` refer to the upstream repository at the named commit. Other round numbers are relative to this collection. See [sources](../../Sources.md) for the preprints.

## Transfer and effectivity

**[From one point to a moving target](Coefficients.md)** · [Check](Coefficients.py)

The first numerical test loses a factor of two. The stronger test keeps the downstream estimates conditional on the cited inputs. Can one check the geometric existence step separately?

**[What survives transfer and base change?](Transfer.md)** · [Check](Transfer.py)

Nonunit interpolation parameters and ramification have explicit costs. Normalized base change alone does not remove them. Which construction can reduce the combined cost?

**[Can the exceptional cut be found effectively?](Effective.md)** · [Check](Effective.py)

The printed cutoff fails in a diagonal model. Even with the correction, termination depends on the external certificates. Can all the required certificates be supplied uniformly?

## Hodge transport and matching

**[Where supported Hodge transport is missing](Cohomology.md)** · [Check](Cohomology.py)

The proposed operations do not furnish the integral supported map. Inverting a bad prime loses its torsion obstruction. Can a supported map satisfy M1 through M5 integrally?

**[When does small leakage imply matching?](Leakage.md)** · [Check](Leakage.py)

Permutation leakage counts unmatched indices exactly. Large Hermite blocks can have no matches and arbitrarily small leakage. Which support restrictions hold for actual transports?

**[Boundary budgets for matching](Projection.md)** · [Check](Projection.py)

The offset estimates hold with the stated budget. Evaluated packet control alone does not give the formal matches. How can the budget be proved for intermediate lists?

**[Offsets in higher degrees](Excursion.md)** · [Check](Excursion.py)

Higher degrees preserve the affine bounds. A nonzero offset can retain a shear and prevent pure translation. Which restricted subspaces remove the shear?

**[Why the initial leading matrix matters](Inverse.md)** · [Check](Inverse.py)

Allowing the leading matrix to vary admits quadratic spread in the Heisenberg example. What weaker restriction controls this spread?

## Evaluation

**[Reduction modulo a rational prime or one prime ideal](Residue.md)** · [Check](Residue.py)

Injectivity modulo the full rational-prime ideal can persist while injectivity at one residue field fails. Which test suffices at the selected local places?

**[Dimension lost under evaluation](Collisions.md)** · [Check](Collisions.py)

Dimension bounds limit linear collapse. Quadratic collapse is possible even without linear relations. How much collapse is possible for higher profiles?

## Arithmetic constraints

**[First exceptional polynomial shadows](Dyadic.md)** · [Check](Dyadic.py)

The first exceptional support occurs at six and fails the AHE14 divisibility test. Do larger supports satisfy that test?

**[Thresholds for the order and index cutoffs](Tail.md)** · [Check](Tail.py)

The support range can be enlarged. Primorial exponents exhibit limits of the index and order cutoffs. Can additional arithmetic information improve the tail bound?
