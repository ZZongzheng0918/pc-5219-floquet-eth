# Qubit companion

The [complete note](output/pdf/PC-5219-flow.pdf) concerns a different, two-layer circuit. Source order is [path separation](flow.md), [fixed-body exclusion](sparse.md), [mixed-state criteria](mixed.md). See the [research log](log.md). This is an analytical supplement. It is independent of the qutrit construction.

## Lean sublemmas

```sh
export LEAN_PATH=".:$LEAN_PATH"
lean -o Decode.olean Decode.lean
lean -o Transfer.olean Transfer.lean
lean -o Gram.olean Gram.lean
lean -o Sparse.olean Sparse.lean
```


Use the Lean 4.35.0 and matching Mathlib environment with the current directory on the import path. See [lean-audit.txt](lean-audit.txt). The first three modules prove the arithmetic separation and strict trace-overlap bound. Sparse uses explicit hypotheses for its scalar iteration and Hilbert-space estimates. None asserts the registered strong ETH target.
