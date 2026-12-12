import Formula

open Lean Elab Command

/-- Compare full declarations, including the parameters Lean added from sections. -/
elab "#same_statement " lhs:ident rhs:ident : command => liftTermElabM do
  let a ← getConstInfo (← resolveGlobalConstNoOverload lhs)
  let b ← getConstInfo (← resolveGlobalConstNoOverload rhs)
  unless a.levelParams.length == b.levelParams.length do
    throwError "universe mismatch for {a.name}"
  let t := b.type.instantiateLevelParams b.levelParams (a.levelParams.map Level.param)
  unless ← Meta.isDefEq a.type t do
    throwError "statement differs from {b.name}: {a.type} versus {t}"
  for ax in ← collectAxioms a.name do
    unless #[`propext, `Classical.choice, `Quot.sound].contains ax do
      throwError "unexpected axiom {ax} in {a.name}"
