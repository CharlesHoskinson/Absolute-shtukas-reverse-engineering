# Which conclusions survive a change of hypotheses?

[Back to the index](../../Index.md) · [Claim records](../../claims.jsonl) · [First-profile field matching](Evaluation.md)

For the arithmetic surface, start with the equality case in **Integral**. For a proposed Hodge lift, check the price of the shift in **OddGrid**. For local fields, compare **Ramified** with **Beyond** before extending a formula past the ramification boundary.

These are local deductions with internal review. The arithmetic Bogomolov–Gieseker input still needs independent review. No calculation here supplies the global degree inequality. Paths of the form `brox/<revision>/...` denote the upstream tree at that revision. Other paths start at the comparison notes directory.

Run `python3 -B replay.py extensions` from that directory with standard Python 3. Each script checks finite cases and includes deliberately false variants. A failed assertion stops the run. The scripts do not certify the general proofs.

## Arithmetic surfaces and height

**[Integral](Integral.md)** · [Check](Integral.py)

At rank two a common tail increment can preserve equality. The minimizing parameters need not be unique. Which intersection cost remains after optimization?

**[Semistable](Semistable.md)** · [Check](Semistable.py)

The subset tests reduce to prefix bounds on the cumulative weights. Which profiles occur for the arithmetic modifications?

**[Metric](Metric.md)** · [Check](Metric.py)

The split calculation cancels the secondary term. For several rows one must also control the quotient metric. Can the remainder be bounded uniformly for nonsplit modifications?

**[Height](Height.md)** · [Check](Height.py)

Restricting the modulus cost to high exponents gives a distribution-sensitive estimate. The simplex extremizers need not occur for coprime triples. Which distributions can an actual triple realize?

**[FieldCost](FieldCost.md)** · [Check](FieldCost.py)

Local uniformizers remove a principalization cost. Repeated primes on the other legs still enter the bound. Can one bound those contributions uniformly?

## Frey grids

**[Radical](Radical.md)** · [Check](Radical.py)

Keeping only exponents congruent to four modulo eight misses orders divisible by sixteen. Can the required radical estimate be proved on all multiples of four?

**[OddGrid](OddGrid.md)** · [Check](OddGrid.py)

Two shifted families admit lifts. One pays a variable half-gap and the other approaches a cusp. Can one control the metric and repeated factors simultaneously?

## Local fields and flags

**[Ramified](Ramified.md)** · [Check](Ramified.py)

The elimination still applies at e = p because πᵖ/p is integral there. Which tails survive for greater ramification?

**[Beyond](Beyond.md)** · [Check](Beyond.py)

Rank one has no double pole. Theorems B and C give maxima for rank one and for r ≥ pc. What is the exact maximum for 1 < r < pc?

**[Flag](Flag.md)** · [Check](Flag.py)

The trace counts flags with the prescribed Frobenius position. The side of the transposition matters for the construction. Does a similar construction cover other rotations?

**[Reflection](Reflection.md)** · [Check](Reflection.py)

Quotient descent gives the block costs for the fixed-rank maximum. How far does the recurrence extend to ramified fields?

**[HighSpace](HighSpace.md)** · [Check](HighSpace.py)

Feasibility expands with residue degree. Individual increments need not be monotone. Which increments remain monotone under extension?
## Source texts

- [IR42](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63189622796cde44a685e1d8b15aa982fa5b3d93/research/independent/44-two-modifications.md) at `63189622`
- [IR43](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63189622796cde44a685e1d8b15aa982fa5b3d93/research/independent/45-general-height.md) at `63189622`
- [IR44](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/1d7774d6b55f09e513425d81ee9520fd460ae668/research/independent/46-number-fields.md) at `1d7774d6`
- [S03](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/8967e6f0b6a98127edb47d05a755b91979e27466/checkpoints/CP-S03-independent-IR76-audit-and-strengthening.md) at `8967e6f0`
- [AHE14](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md) at `3185b14c`
- [IR70](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/2ab6dc6eb5b0e9c689363c0e5d5f3459f2826db5/research/independent/72-qwitt-filtered-planes.md) at `2ab6dc6e`

See also [the cubic test](../122/Radical.md), [the even grid](../123/Even.md), [the prime-square calculation](../121/Square.md) and [the fixed-plane maximum](../120/Maximum.md).
