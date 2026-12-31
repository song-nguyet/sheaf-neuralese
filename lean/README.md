# Lean 4 verification for `sheaf-neuralese`

Kernel-only Lean 4 model contribution (182-theorem suite snapshot) for the algebraic core of this repository.
Mirror/audit: https://github.com/song-nguyet/neuralese-lean-verify

## Run
```sh
cd lean
lake build
```

No `sorry`, no custom axiom, no native evaluation axiom; expected axioms are only `propext`, `Classical.choice`, `Quot.sound`.

## Key theorem names
cochain_complex, h0_iff_constant, exact_coexact_orthogonal, exact_coexact_factor, frustrated_holonomy_kills_H0, quarterTurn_iters, hodge_energy_split, hodge_cochain_identity, hodgeExact_is_exact, hodge_sum

## Scope
Reduced algebraic model; not a proof of equivalence to the full implementation or empirical claims. See AUDIT.md in neuralese-lean-verify.
