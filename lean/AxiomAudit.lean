import SingularBlowup
open Lean Elab Command in
elab "#audit_axioms" : command => do
  let env ← getEnv
  let mut names : Array Name := #[]
  for (n, _) in env.constants.toList do
    match env.getModuleIdxFor? n with
    | some idx =>
      let m := env.header.moduleNames[idx.toNat]!
      if (`SingularBlowup).isPrefixOf m && !n.isInternal then names := names.push n
    | none => pure ()
  let mut all : NameSet := {}
  for n in names do
    let axs ← liftCoreM (Lean.collectAxioms n)
    for a in axs do all := all.insert a
  logInfo m!"declarations: {names.size}; axioms used: {all.toList}"
#audit_axioms
