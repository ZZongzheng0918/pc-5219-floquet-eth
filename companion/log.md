# Research record · 14 December 2026

All times are approximate Beijing times. These notes date from the research stage.

## Starting point

The fixed ring rule and the [registered full-Hilbert-space task](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/main/tasks/PC-005219) were rechecked. Earlier work excluded some pure marginal limits and obtained a constant one-site bound. That argument left nonthermal mixed states possible.

## Methods and checks

- 16:24–16:27. Considered whether stationary-window estimates could be iterated. No implication from a finite dual bound to vanishing deviation was established. Turned to the transport mechanism for local conservation laws. [Holden-Dye, Masanes and Pal](https://arxiv.org/abs/2312.14148) give the finite-range background. Their setting motivated a study of operators moving with a front. The argument for disconnected weight in this note is given separately.
- 16:27–16:34. Derived the path test modulo 13, using the common divisor in the Gaussian fractions for the two singular layer choices. Cancelling before reduction distinguishes the first bits even when the layer itself has singular reduction. Derived a strip estimate from pairwise path overlaps. Checked the reordered circuit against direct brickwork and full bases of short strips.
- 16:34–16:39. Used an empty interval in front of a Pauli string. Isolating a trailing group in the output and pulling it backwards gives an induction in the number of nonidentity factors. Assigning each input to one gap avoids a bound proportional to the number of support placements. Summing phase-corrected translates gives the normalized Hilbert-Schmidt result.
- 16:39–16:44. Formalized the strict two-dimensional trace overlap, scalar induction and real Hilbert packing estimate. Corrected the coercion of exact Gaussian factors and the position of scalar normalization in the Lean proofs. Checked the rational examples in the recurrence. The general sufficient size for two-body exclusion was 326 sites.
- 16:44–16:49. For weight two, motion of isolated pairs gives an independent argument for all even rings from 14 sites. Computed exact modular ranks for the smaller sizes. Independently constructed full matrices through six sites, compared all entries and checked the wraparound conventions. Rebuilt the four Lean modules in dependency order without warnings. Five printed dependencies contain only standard axioms.
- 16:49–16:58. Wrote the mixed-state argument using locality of the site-dependent logarithm. Compared with the quantum Markov network setting of [Brown and Poulin](https://arxiv.org/abs/1206.0755). Differentiating entropy along a perturbation that preserves every proper marginal obtained by removing either prescribed site gives the quantitative conditional mutual information bound. Checked the inequality on commuting positive densities at three sizes. Compiled and visually reviewed the manuscript.

## Limits of the method

The estimates control transport and rule out fixed-body generators of nontrivial stationary Gibbs states. They do not give a vanishing uniform operator norm for the spectral pinching of local observables. No claim is made that a singular infinite-chain limit of exceptional eigenstates admits a uniformly local logarithm, or that the sufficient uniqueness condition for the stationary-window hierarchy is necessary.
