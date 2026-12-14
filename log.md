# PC-5219 research and submission record

14 December 2026. Times here are in Beijing time. The [selected Codex tool events](trace/research.json) retain their original UTC timestamps. The trace contains intermediate scientific edits and selected tool outputs. It omits unrelated work, private data and infrastructure. It is an excerpt.

## Main argument

[Sector research log](submission/log.md) documents the controlled Weyl circuit, the shift registers, reduction to orbit sums, sector definitions, finite calculations and limitations. The proof includes an explicit eigenvector violating the stronger unrestricted property. The all-zero tape counterexample was retained as a control in the numerical tests.

## Independent companion

[Full-space research log](companion/log.md) documents the separate qubit construction, reduction modulo 13, moving strip, sparse support argument, finite tests and mixed-state conditions. The main argument does not rely on this investigation.

## Preflight and reproduction

At submission preparation we rechecked the [catalog](https://openrsi.foundation/openrsi-physics/data/commons_founding.json), the motivation in [Tsuji, section VI](https://arxiv.org/pdf/2611.22391#page=20), the registered package and the [participation guide](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/join.txt). The catalog specifies an exponentially large symmetry sector. The single Lean theorem requires a full-space result. We request partial written review. We do not claim a formal milestone, improvement to a published record or proof of the unrestricted conjecture.

With the separately obtained challenge package we ran its unmodified `tests/verifier/check.py` under isolated Python with the argument `submission` in this repository. [The output](check_output.txt) records the missing full-space proof. The preflight exited before running the comparator. We did not add a placeholder theorem.

We ran `python -I -B verify.py` with a single BLAS thread per script. All ten scientific checks agreed with the stored outputs and the four supplementary Lean files matched the previous compiler audit. [Replay log](replay.txt). The scripts verify finite calculations and identities. The asymptotic argument is in the two manuscripts.
