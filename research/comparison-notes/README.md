# Arithmetic comparison notes

[What does prime depth detect?](Depth.md) starts with a small minimum on four curves and ends with a conditional bound in strict deficit. The [doubling argument](rounds/222/Doubling.md) explains how often its hypothesis would suffice. For the different question of small lifts on a fixed algebraic set, see [the quintic calculation](rounds/217/Quintic.md).

[What counts for the radical?](Radical.md) explains why counting orders fails and what survives the removal of repeated prime factors. The [two-depth criterion](rounds/205/Grid.md) is an equivalence. The uniform lower bound remains open.

[The full Hodge minimum at the cusp](Cusp.md) starts with a small lift. What controls its competitors? The [transfer proof](rounds/201/Transfer.md) isolates the conductor deficit. The [paired Pell curves](rounds/202/Pair.md) keep that deficit even after the fixed field charge. The uniform lower bound remains open.

[A finite ray class for the cubic Hodge test](RayClass.md) asks how small the extension can be on one family. The [unit calculation](rounds/191/Unit.md) isolates the order to bound. The [ray calculation](rounds/193/Ray.md) shows how the largest cyclic factor can give the wrong answer. The discriminant estimate remains open.

[Counting triples with an interior lift](SevenNinths.md) gives a proposed upper bound of $X^{7/9+o(1)}$ for the exceptional count. The [proof](rounds/185/Grid.md) uses a congruence and a real interval for the same reduced fraction. The [Lean exponent lemma](formal/GridExponent.lean) checks the choice among the resulting bounds.

For issue #20, start with the [comparison at critical separation](rounds/182/Comparison.md) and the [optimal map to the transverse line](rounds/183/Marked.md). The [index](Index.md) separates the other claims and their dependencies. [Verification](Verification.md) gives replay commands. These proposals await independent review. The uniform comparison remains open.

[Cancellation of the four root offsets](rounds/170/Offsets.md) · The two isogeny chains leave the global Frobenius sum.

[Four Frobenius lifts and four offset bits](rounds/169/Reduction.md) · Character carry, the sign above seven and the remaining global sum.

[The two rational sums](rounds/168/Norms.md) · A proposed evaluation by local norm signs. The quadratic sum remains open.

[Assembling the strict pairing](rounds/167/Assembly.md) · The local formulas and the three sums still needed for the bit.

[The quartic term changes the second coordinate](rounds/166/Rational.md) · Why the adjusted argument is 2 and how the local test detects the omission.

[Six local words for the quadratic contribution](rounds/165/Words.md) · The correction at seventeen and the remaining binary sum.

[The three remaining carries](rounds/164/Signs.md) · Marked real and ternary signs give one formula modulo sixteen.

[Normalizing the strict primitive](rounds/163/Correction.md) · A modulo-four formula and a cyclic quartic correction.

[Strict contraction over the quadratic field](rounds/162/Contraction.md) · The two global tests for existence of a scalar primitive.

[A quadratic transfer for A255](rounds/161/Transfer.md) · Explicit corrections for the moving coefficient modulo sixteen.

[Why scalar transfers fail modulo sixteen](rounds/160/Mixed.md) · A single parity test covers sums with different fixed coefficients.

[A265 and the modified transfer](rounds/159/Norm.md) · Hilbert reciprocity forces even valuation at five.

[Moving odd offsets](rounds/159/Shifts.md) · A conductor test at the midpoint.

Chebyshev charts · [Exterior intervals](rounds/156/Exterior.md) and [the oscillating interval](rounds/158/Frame.md). The corrected affine frame gives simple crossings in every degree for rational marks.

[Testing for double zeros](rounds/155/Slopes.md) · Two totally ramified boundary fibers force simple crossings in every degree.

[From one seed to a family](rounds/154/Realization.md) · A way to test coefficient one on rational curves with a single incompatible point.

[Interior grid count](rounds/153/Count.md) · How prime multiplicities can improve the exceptional count without assuming an equation for the lift.

[Transfer, supported Hodge transport and matching](rounds/138/Studies.md) · Run `python3 -B replay.py boundaries` for the examples.

[Arithmetic surfaces, dyadic grids and ramification](rounds/131/Studies.md) · Run `python3 -B replay.py extensions` for the finite checks.

[Worked example and P0 review](rounds/030a/Guide.md) · [Topic index](Index.md) · [Claims](claims.jsonl) · [Verification](Verification.md)

Can a nonzero comparison carry the arithmetic relation through Frobenius and still have small norm at every place? This collection examines where the cost enters. It accompanies [the level-one lemma](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/pull/22) and the [CP-082 questions](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/issues/20).

**The main gap is a uniform upper bound on the cost of an actual relation-sensitive map.** Reducing a minimum to level one does not bound its value. In a reciprocal quadratic family the desired uniform estimate already implies rational abc. This is why the notes also look for families that obstruct proposed maps.

[Small lifts on a fixed algebraic set](rounds/053/Result.md) gives a proposed count at exponent 23/52. The proof uses [cubic transversality](rounds/052/Result.md). A [second check](rounds/148/Cubic.md) works directly in the parameter of CP-H07. [Image rigidity](rounds/149/Rigidity.md) makes this count uniform over bounded-degree rational charts with one incompatible point and a shared denominator, by reducing all their images to a finite union. [Moving rational charts](rounds/150/Moving.md) and [moving plane equations](rounds/151/Plane.md) admit subpower counts [in every genus](rounds/152/Positive.md) for bounded degree and subpower coefficient height. It remains open whether the minimizing lifts admit such relations.

[The two-root test](rounds/140/Rectangle.md) addresses CP-S06.2. Both orders of the same two matched offsets constrain the central coordinate, even after evaluation. This excludes a simple-root matching construction from integer masks under explicit loss budgets. [Horizontal curves](rounds/141/Horizontal.md) offer another route. Their exact central differences satisfy sharp field-degree bounds when the coefficients lie in the old field.

[The composed Fourier corner](rounds/142/Fourier.md) retains the leading multiplier height even after reversing the interpolation. The proof uses the counter permutation and gives a cancellation example when all nodes use the same permutation. [Fresh auxiliary indices](rounds/143/Fresh.md) let one follow these costs through a sequence of field changes. [Reusing a counter](rounds/144/Reuse.md) tests when the return path cancels that cost.

[Fixed-prime division and Kummer fields](rounds/139/Subfields.md) extends CP-S06 §2 to nonnormal subfields and finite composita. The field bound uses the degree and different of the point field itself. Its application to heights assumes IR60.

## A proposed correction to IR79a

[The jet cutoff in §4](rounds/137/Cutoff.md) needs a factor of two in the numerical hypothesis for the printed argument. Doubling A at fixed ω supplies the required order while preserving the earlier tests.

## Can the field cost in IR77 be reduced?

[The last column](rounds/128/Offsets.md) forces a lower bound on the starting list even if entries are correlated or repeated. With scalar offsets and affine moves, changing the word alone cannot reduce the exponent of the number of variables. The [IR78 correction](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/5dc7ad00d2122a9989ff25a9ff1aa8873395c042/checkpoints/CP-IR78-single-point.md) deals separately with probe construction.

[Several forward stages](rounds/129/Stages.md) incur the same exponent when the expected sum of missed fractions is at most one quarter per stage and the terminal coefficients satisfy the stated independence condition. [Changes of direction](rounds/130/Reverse.md) also preserve the exponent when the reverse runs have controlled left matching losses. [Exact evaluation in the field](rounds/131/Evaluation.md) preserves these formal comparisons in the initial profile for large degree. A conic gives a sharp boundary example for arbitrary spanning tuples. The [IR79 proposal](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/328e472550620b4750ca10b53ce7845e4556503f/checkpoints/CP-IR79-effective-degree.md) for effective proof search remains conditional.

[High-degree excursions](rounds/132/Excursions.md) allow arbitrary polynomial degrees in forward paths. [Mixed paths](rounds/133/Mixed.md) also permit direction changes by taking finite differences on the quotient. Both bounds assume an outside start, conditional independence in the terminal box and explicit loss bounds. Leaving some moves unmatched can invalidate the bound for purely variable offsets. [Changing the origin](rounds/134/Origin.md) allows all nonzero polynomial offsets when every nonzero move has a formal matching.

[When packet leakage forces matches](rounds/135/Pivots.md) gives a converse for rows with polynomial separators. For dense transports, the Hermite block defeats an unrestricted converse. A rank bound across distinct labels still follows from the shared packet estimate.

[Recovering the central shift](rounds/136/Readout.md) uses simultaneous congruences to bound the degree and number of independent monomials needed by a common rational formula. The prime count concerns shifts that actually differ. The packet decoder is allowed other inputs.

## What error must a Hodge size bound allow?

[Two simultaneous prime powers](rounds/121/Slack.md) sharpen the cubic obstruction in S03. Even with coefficient one on the positive conductor slack, a remainder of log h plus a bounded term fails. The proposed εh remainder remains open. On the [enlarged cubic family](rounds/122/Radical.md) it would be equivalent to requiring the repeated part of 3ᵐ−1 to have logarithm o(m).

The [odd-prime construction](rounds/123/Odd.md) gives a necessary radical estimate for every fixed odd base. For [powers of two](rounds/123/Even.md) the admissible lattice has a parity shift that changes the estimate.

[Polynomial rigidity](rounds/127/Rigidity.md) explains why changing the gaps can reproduce the same dyadic obstruction. The exceptional cases require a higher order of vanishing or repeated roots of the sum within the stated polynomial setup.

[What the surface inequality gives](rounds/124/Orders.md) goes in the other direction. Assuming IR44.2, exact powers give a bound on each prime multiplicity in aⁿ−bⁿ, uniformly in the coprime bases. The resulting radical bound still falls short of the Hodge test.

[Grouping high multiplicities](rounds/125/Tail.md) bounds their total contribution under the same hypothesis. Even for a fixed odd base, the repeated part below the threshold remains open, starting with multiplicity two.

[Which Wieferich primes matter?](rounds/126/Window.md) For a fixed base, small orders contribute negligibly by a divisor average. Under IR44.2 one can also remove small indices. The remaining primes must satisfy both restrictions.

## How large is the local term?

Start with [the fixed-rank formula](rounds/120/Maximum.md). It comes with a calculator and a proposed proof over every unramified local field. The key point for review is [how the rotation is cut into cycles](rounds/120/Five.md). A fixed plane is essential to this argument. [Alternating two planes](studies/Changing/Changing.md) can break the lattice inclusions.

For ramified fields see [all possible values at depth one](rounds/113/FixedRanks.md), [the proposed prime-square maximum for 2 ≤ e ≤ p](rounds/121/Square.md), [tame relative extensions](studies/Relative/Relative.md), [quadratic dyadic towers](studies/WildTower/WildTower.md), [the determinant bound under extension](rounds/110/Volume.md) and [binary lines over a dyadic source of ramification index two](rounds/111/Quadratic.md). The [index](Index.md#fixed-planes-and-field-extensions) lists supporting arguments and tests. The [claim records](claims.jsonl) link hypotheses to evidence and open questions. Start with `fixed-unramified` or `rotation-five`.

## Three paths through the mathematics

1. **Start with a scalar comparison.** [Extract an integral line map](rounds/094/Extraction.md) from a minimal active conductor. [Pull it back through a power map](rounds/094/Power.md) at cost at most log n. Then see [where rational abc enters](rounds/091/Equivalence.md) and [what a counting argument still proves](rounds/102/Progression.md).
2. **Start with a Hodge lift.** [Two Frobenius endpoints](phase2/Report.md) give competing precision demands. The [cost of a fixed frame](rounds/001/Result.md) depends on the transport law. The [three-edge argument](rounds/039/Result.md) bounds an exceptional set on the high-dyadic grid. Neither controls the entire critical family.
3. **Start with a plane and change fields.** [Moving planes](rounds/101/Moving.md) quantify the dependence on height. [The scalar Frobenius image](rounds/103/Orbit.md) computes a local obstruction. [The dyadic degree argument](rounds/104/Degree.md) allows overlapping translates and keeps the base unramified at two. This last argument is a proposed extension of IR71 and needs review.

## Other entry points

| Question | Read first | Limitation |
|---|---|---|
| Which differential data survive Frobenius? | [Local comparison](LocalComparison.md), [additive quotient](rounds/081/Quotient.md), [wild ramification](rounds/079/Wild.md) | A local construction does not supply an intrinsic global base. |
| What does the weight-four calculation at five detect? | [Three endpoint tests](rounds/020/Result.md), [proper source](rounds/075/Cover.md), [vertical residues](rounds/076/Residue.md) | The full simultaneous supported comparison remains open. |
| What is predicted at 96/215? | [Sign at 43](rounds/029/phase-review.md), [conditional bit](rounds/049/Result.md), [finite kernels](rounds/050/Kernels.md) | The normalized tuple (0,0,32) modulo 512 depends on the marked frames, global image and duality inputs. A separate cocycle witness is still needed. |
| What happens under field extension? | [Field budget](rounds/096/Budget.md), [recomputed different](rounds/097/Recompute.md), [odd-degree obstruction](rounds/098/Odd.md), [critical point](rounds/099/Critical.md), [trace recovery](rounds/100/Trace.md) | Each argument specifies what is held fixed and what is recomputed. |
| How does this relate to other work? | [Literature](Sources.md), [published calculations and formalizations](rounds/078/Labs.md), [Schanuel comparison](rounds/095/Discrepancy.md), [Goldbach test](Goldbach.md) | These are comparisons and research questions. No announced inequality is used to prove itself. |

## How to read the evidence

The [topic index](Index.md) leads to individual proofs, detailed studies and checks. Directory numbers preserve the order of discovery. When an old note calls a question open, that describes the information available at that step. Cross-references in prose may retain the original notebook paths and line numbers. The linked, pinned versions identify the actual mathematical inputs.

* Treat the written arguments as proposed deductions under their displayed assumptions. The upstream definitions are Brox's reconstruction. The notes make no identification with unpublished work.
* A review file is an internal mathematical check. No entry here promotes a master-plan criterion. In particular, the uniform Hodge lower bound, the independent global degree inequality and P0 exit remain open.
* The [verification guide](Verification.md) separates executable examples, Lean statements and informal arguments. The [claim records](claims.jsonl) summarize the main dependencies and gaps. [Catalog instructions](Verification.md#retrieval) explain how to recover the complete file graph locally.

### Corrections to read with the original arguments

* The [global sign](rounds/029/phase-review.md) needs a check at 43 as well as at 5.
* The [ramified congruence](rounds/103/SparseRepair.md) needs an extra digit at odd primes. At two the recurrence contains both square terms. This also clarifies the rational generator in the endpoint family.
* Use the [corrected construction at bad primes](rounds/101/Correction.md) in the polynomial transfer. The sign in the earlier local calculation was wrong. [An explicit example](rounds/101/counter.py) tests the proposed content factor.

The notes are contributed under the repository's CC BY 4.0 license. External papers and software retain their own licenses.
