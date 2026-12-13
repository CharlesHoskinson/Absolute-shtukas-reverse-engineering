# Reproducing and searching the comparison notes

## Prime depth and contact

Run `bash check-depth.sh` with Python 3.12, SymPy and PARI/GP (`gp`). Both quintic computations depend on the same classification. The Pell tests reuse the exact primality and interval checks in [the minimum calculation](rounds/214/check.py). Run `python3 -B catalog.py --check` to test links.

After the [Natural Lean setup](natural/README.md), run

```sh
for n in 213 214 215 216 217 219 220 221; do bash "rounds/$n/verify.sh" || exit 1; done
```

The [claim records](claims.jsonl) specify the local Lean lemmas. The global reductions, interval proofs, sieves, and applications of logarithmic forms and the Subspace Theorem require independent review.

## Radical estimates and their limits

Use Python 3.12 with SymPy for `bash check-radicals.sh`. The repeated-prime example in [the deletion test](rounds/211/check.py) rejects an unweighted bound on the sum of the logarithms of the divisors. The proof weights each contribution by its gap. Run `python3 -B catalog.py --check` to check the evidence links.

After the [Natural Lean setup](natural/README.md), run the modules in order because PrimeRemoval imports OrderGap.

```sh
for n in 204 205 206 207 208 209 210 211; do bash "rounds/$n/verify.sh" || exit 1; done
```

Lean covers the finite lemmas listed in [the claim records](claims.jsonl). The estimates using logarithmic forms and the limiting arguments require mathematical review.

## The full Hodge minimum at the cusp

Run `bash check-cusps.sh` with Python 3.12, SymPy, python-flint 0.9.0 and PARI/GP. Keep Python assertions enabled. The [Pell check](rounds/200/pell.py) certifies one lift. The [odd-prime example](rounds/200/check.py) certifies the unique minimum. The [polynomial test](rounds/199/check.py) checks the reduced polynomial independently of how the lattice basis was found. Its stronger inequality still requires ruling out a sixth power. The [paired test](rounds/202/check.py) checks the field charge by modular arithmetic and explicit upper bounds.

After the [Natural Lean setup](natural/README.md), run

```sh
for n in 195 200 201 202; do bash "rounds/$n/verify.sh" || exit 1; done
```

The formal checks cover local integer and rounding lemmas. The logarithm estimates, infinite constructions and global comparison require mathematical review. For the scope of each argument, see [the claim records](claims.jsonl).

## Cubic units and ray groups

Run `bash check-units.sh` from this directory with Python 3, SymPy and PARI/GP on the path. The ray checks compare the two explicit generators with the group orders. At exponent seven over 3 the two cyclic factors at level seven have orders $3^7$ and $3^6$. The smaller order belongs to the intersection of the two kernels. The stable torsion has the larger order.

The [PARI script](rounds/193/check.gp) certifies the ordinary class groups in `probe`. The separate `lowtest` at exponent 21 uses computed class data. The [subgroup argument](rounds/193/Ray.md) for that exponent uses direct ideal arithmetic and a residue modulo 79. It requires no full class group computation. Finite tests do not certify the asymptotic claims.

After the [Natural Lean setup](natural/README.md), run `bash rounds/191/verify.sh` to replay the integer trace lemmas and print their axioms. The global unit argument, local indices and Hodge interpretation remain on paper.

## Interior lifts and comparison costs

Run `bash check-comparisons.sh` here in the full topic branch checkout. The replay uses the two CP-IR02 helpers from [this revision](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/tree/37858588decf6b442356d11251ab4ca09700bf19/computations/CP-IR02). Tested with Python 3.12.15, SymPy 1.14.0, Z3 5.3.3 and cvc5 1.4.2. The individual scripts state the finite examples or ranges. These tests do not certify the asymptotic arguments.

For just the count run `bash rounds/185/verify.sh`. Both solvers should report `unsat` for the full exponent system and `sat` when either the joint square estimate or the interval improvements are removed. The latter witnesses live in the relaxed system. They need not come from triples.

The [Natural Lean instructions](natural/README.md) cover the pinned native and companion proofs. The [seven-ninths theorem](formal/GridExponent.lean) uses a smaller set of choices than the solver test. It needs the combined square and fourth-power block only with the cubic modulus. [GridInterval](formal/GridInterval.lean) and [EdgeBlock](formal/EdgeBlock.lean) give the width, spacing and cross determinant steps. The extraction of residue classes, the support bounds, the box summation and the Hodge interpretation remain on paper. The [Steinberg lemmas](formal/SteinbergLift.lean) concern algebraic identities only.

[Arithmetic surfaces, dyadic grids and ramification](rounds/131/Studies.md) · Run `python3 -B replay.py extensions` for the finite checks.

Run commands from this directory in a clean checkout. The calculations are separate experiments with different hypotheses. A successful replay tests the indicated identities and examples only.

## Python and arithmetic

Run `python3 -B replay.py boundaries` to reproduce the [transfer, matching and Hodge examples](rounds/138/Studies.md). No external inputs are needed.

Use Python 3.12 or later with assertions enabled. The core examples use the standard library.

```sh
python3 -B catalog.py --check
python3 -B replay.py core
python3 -B replay.py studies
```

The core run covers the starting differential, Frobenius and degree examples, selected two-chart calculations, the reciprocal and level-one controls and the bad-prime counterexample. The studies run executes the longer individual Python checks in the studies directory. Each source specifies its loops and input data. The historical search programs in rounds are also included for inspection. They are not all part of these two commands.

For the plane, dyadic and marked calculations, first restore the [pinned upstream inputs](pins.json). Use a full clone containing the specialist and experimental branch histories. The script reads local Git objects only and writes to an ignored directory called brox. Review those sources before executing them. If a pin is missing, fetch the corresponding public branch from the upstream repository.

```sh
python3 -B prepare.py
python3 -B replay.py planes
python3 -B replay.py dyadic
uv run --no-project --with numpy --with sympy --with python-flint python -B replay.py marked
```

An optional argument to prepare.py selects a separate full clone. The dyadic run checks the quadratic projection criterion, computes scalar ghost images and compares plane indices. For the quadratic residue orbit at depth three and ramification index three, the normalized indices are 5/8 and 5/12. Larger examples use the filtered recursion. The marked run checks the stored quartic factors, their product, the local characters and the comparison lines. The uncorrected and corrected characters are 1 and 3 modulo four. The resulting conditional bit is one. The inputs include earlier finite tables. This does not construct an independent global class.

For a quick check without Git inputs, run `python3 -B rounds/120/check.py`. The [worked example](rounds/120/Maximum.md) gives 650 with `python3 -B rounds/120/maximum.py 2 5 27 11 4`. The longer planes run includes the ramified examples, the signed Artin matrix calculation and the finite flag certificates. It uses the pinned arithmetic modules. The flag argument beyond the certificates needs mathematical review.

For the [cubic radical test](rounds/122/Radical.md), run `uv run --no-project --with sympy python -B rounds/122/check.py`. It checks the model, conductor factors and prime orders on finite examples. The sublinear estimate remains a conjectural input.

Run `uv run --no-project --with sympy python -B rounds/124/check.py` for the [order and residue calculations](rounds/124/Orders.md). The geometric input IR44.2 needs separate review.

Run `uv run --no-project --with sympy python -B rounds/125/check.py` for [simultaneous residues and real coordinates](rounds/125/check.py). The [Lean proof](formal/MultiplicityTail.lean) covers Euclidean division and natural weights.

Run `uv run --no-project --with sympy python -B rounds/126/check.py` for [order, index and lifting tests](rounds/126/check.py). The [Lean file](formal/OrderWindow.lean) proves the finite index count and weighted cutoff.

Run `uv run --no-project --with sympy python -B rounds/127/check.py` for [the polynomial examples](rounds/127/check.py). The [Lean proof](formal/DyadicShadow.lean) verifies the alternating quotient obstruction.

Run `uv run --no-project --with sympy python -B rounds/128/check.py` for [matrix and entropy controls](rounds/128/check.py). [Lean](formal/LastColumn.lean) checks subspace accumulation and recovery.

Run `uv run --no-project --with sympy python -B rounds/129/check.py` for [projected offsets and threshold examples](rounds/129/check.py). [Lean](formal/OffsetSlice.lean) checks the finite line and summation bounds.

Run `uv run --no-project --with sympy python -B rounds/130/check.py` for [affine concentration and reverse steps](rounds/130/check.py). [Lean](formal/ReverseMask.lean) checks double counting and the forward reset.

Run `uv run --no-project --with sympy python -B rounds/131/check.py` for [the conic and digit ranks](rounds/131/check.py). [Lean](formal/EvaluationBox.lean) checks the dimension inequality for the supplied maps.

Run `uv run --no-project --with sympy python -B rounds/132/check.py` for [the quotient and word identities](rounds/132/check.py). [Lean](formal/OffsetChain.lean) proves the root bound summed over chains.

Run `uv run --no-project --with sympy python -B rounds/133/check.py` for [the ordered differences and offset counterexample](rounds/133/check.py). [Lean](formal/OrbitDifference.lean) checks the subproduct implication and degree drift calculation.

Run `python3 -B rounds/134/check.py` for [the translated box and node averages](rounds/134/check.py).

Run `python3 -B rounds/135/check.py` for [the univariate jet examples](rounds/135/check.py). [Lean](formal/PacketPivot.lean) proves the dimension bounds under the stated kernel hypotheses.

Run `python3 -B rounds/136/check.py` for [the simultaneous determinant and sign examples](rounds/136/check.py). [Lean](formal/HelperSpan.lean) covers local divisibility and multiplication of separating tests.

Run `python3 -B rounds/137/check.py` for [the first discarded coefficient and doubling test](rounds/137/check.py). [Lean](formal/JetCutoff.lean) checks the exact integer threshold.

## Lean

The [toolchain](formal/lean-toolchain) and [Mathlib revision](formal/lakefile.toml) are pinned. Use an installation of elan with Lake and Git. The first build needs the pinned dependencies.

```sh
(cd formal && lake exe cache get && lake build)
bash natural/verify.sh
```

The optional second command obtains the pinned Natural Lean source from its public repository if missing. It compiles the native declarations, checks the English companions, compares statement types and audits the axioms. See [the companion guide](natural/README.md). The separate [kernel](formal/Examples/KernelDigit.lean), [delay](formal/Examples/Delay.lean) and [recovery](formal/Examples/Recovery.lean) modules are native Lean only.

For example, [MinimalLayer](formal/MinimalLayer.lean) treats the coefficient estimate, and [DyadicDegree](formal/DyadicDegree.lean) treats the inequalities after the lattice input. Neither formalizes the whole paper argument. In particular the analytic estimates and identification of arithmetic objects still require mathematical review.

### Applying the scalar lemmas

* In [MinimalLayer.transfer](formal/MinimalLayer.lean), the nonnegative input must be a lower bound for the **net** order of the multiplier. If the common valuation of the two sections is $a$, use $\operatorname{ord} H-a$. Scaling all three forms by the same factor leaves this difference unchanged. The [corrected local calculation](rounds/101/Correction.md) explains why the resultant supplies the required bound.
* [SparseSigns.squareStep](formal/SparseSigns.lean) expands a difference of squares with one added term. Subtracting consecutive dyadic recurrence equations instead contributes $D(b_{k+1}^2-b_k^2)$. Use [DyadicFrobenius.ramifiedStep](formal/DyadicFrobenius.lean) for that induction and see the [full recurrence](rounds/103/SparseRepair.md).

## Retrieval

```sh
python3 -B catalog.py '96/215'
python3 -B catalog.py 'DyadicDegree'
python3 -B catalog.py > comparison-index.jsonl
```

Each output line describes a file. The path is its identifier. Links are local reading references, sources are external references, and read_with points to a correction. The SHA-256 digest identifies the content. Lean records also expose declaration names where available. Follow the read_with reference before relying on the original statement. The catalog does not infer logical implication from a citation.

For a mathematical query start with [claims.jsonl](claims.jsonl). Each entry gives an identifier, master-plan area, assumptions, claim, evidence paths, status and an unresolved question. The entries are a curated route into the collection. A Python computation or supporting Lean lemma never changes the proof status of an entire claim.
