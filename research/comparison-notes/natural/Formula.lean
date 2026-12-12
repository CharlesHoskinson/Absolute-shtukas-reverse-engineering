import Natural

open Natural Lean Elab Term

/-- Preserve Mathlib notation while Natural Lean resolves English quantifiers. -/
elab "mathFormula% " text:str : term <= expected => do
  let .ok stx := Parser.runParserCategory (← getEnv) `term text.getString
    | throwError "invalid Lean formula {text}"
  elabTerm stx expected

syntax (name := formula) "⟬" term "⟭" : expr
@[natural_elab formula]
def elaborateFormula : NaturalElab
  | `(expr| ⟬ $e:term ⟭) => do
    let some start := e.raw.getPos? | throwError "missing formula start"
    let some stop := e.raw.getTailPos? | throwError "missing formula end"
    let source := (← getFileMap).source
    -- Keep the original UTF-8 offsets so editor and linter locations remain valid.
    let text := String.ofList (List.replicate start.byteIdx ' ') ++ start.extract source stop
    let t ← `(mathFormula% $(Syntax.mkStrLit text))
    pure (t, #[], t)
  | _ => Lean.Elab.throwUnsupportedSyntax
