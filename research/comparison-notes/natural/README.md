# Reading the proofs in Natural Lean

Start with [the coefficient estimate](Reading/MinimalLayer.lean) and [the critical polynomial](Reading/CriticalRoot.lean). Each file corresponds to the file of the same name in [formal](../formal). The coefficient estimate proves the triangle inequality step of the proposed note. The full extraction argument remains a written proof.

These are checked companion declarations. Natural Lean reads the English quantifiers, conditions and proof commands. [Formula.lean](Formula.lean) uses its expression extension mechanism to let Lean read Mathlib formulas between ⟬ and ⟭. Dependent binders and type classes remain in mathematical notation. Selected short proofs use tactics directly. The other proofs cite the original Lean theorem by name. The native sources remain authoritative.

## Checking

Use the [Natural Lean revision for Lean 4.35](https://github.com/medovina/natural_lean/tree/14305b83fab2ae2681c63605af4af8312084c55c) with the existing packages of the formal project. From the project root run

```sh
bash natural/verify.sh
```

The script checks the pins, compiles the library and native proofs, and checks each companion against the original theorem. [Audit.lean](Audit.lean) compares complete types up to definitional equality and rejects axioms outside propositional extensionality, classical choice and quotient soundness. Inspect the logs in `.build/read` for diagnostics.

After verification, check one file from this directory with `bash run.sh Reading/MinimalLayer.lean`. To regenerate the companions after changing the native statements, use `python3 -B render.py` and rerun verification. The renderer handles this project's declaration conventions. It is not a general Lean parser.
