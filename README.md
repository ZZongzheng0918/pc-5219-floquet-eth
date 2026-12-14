# PC-5219 · Strong ETH in symmetry sectors of a fixed periodic circuit

**Zongzheng Zhang** · Tsinghua University · AI-assisted research

**Partial result for written review.** The [catalog question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5219) permits explicitly resolved symmetry sectors of exponential dimension. The [registered Lean milestone](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/main/tasks/PC-005219) requires the entire Hilbert space. We prove a sector result. Both the limitations of the symmetries and a counterexample to the full-space property of this construction are explicit.

## Main result

Read the [qutrit paper](submission/output/pdf/PC-5219.pdf) or its [source](submission/proof.md). The model on a ring of $3n$ qutrits has a fixed controlled Weyl gate and two swap layers. All three layers repeat in every cell for every size. Only the choice of sector varies. For a selected sector $S$, all its normalized eigenstates, and operators of norm at most one on any $k$ or fewer sites,
$$
\left|\langle\psi,O\psi\rangle-\frac{\operatorname{Tr}(P_S O)}{\dim S}\right|
=O_k((\log n)^{-1/2}).
$$
The support may vary with size and be disconnected. The bound applies to every vector in a degenerate eigenblock of the restriction. It also holds against full normalized trace for the same selected eigenvectors.

- **Explicit orbit resolution, §5.** Two cubic-character words specify conserved word-count labels. The dimension is $n^2 3^n$ for all sufficiently large $n$. This resolution encodes extensive classical information.
- **Full entropy density, §6.** Put $L=\lfloor n^{1/3}\rfloor$. For each of the $3^{2L}$ choices of quadratic tape charges, also impose one nonlocal diagonal involution. Each selected sector has dimension $(1+o(1))3^{3n-2L}$ uniformly in the charge vector. One may choose the all-zero charge vector. Their combined dimension fraction tends to one. The bound is sector by sector, with no claim for arbitrary superpositions across charge vectors. Sections 2–4 and 6 give the elementary route to this result. The involution is defined by a classical tape test independent of the data gate and its eigenvectors.
- **Typical orbits, §7.** A high-probability version uses logarithmic-length word counts. The faster bound here applies to a typical choice of sector.

The symmetry family is larger than a fixed list of on-site generators. We ask reviewers to assess this choice explicitly. The two zero tapes give a product eigenstate with one-site deviation one at every size (§8). This model therefore fails unrestricted strong ETH.

## Independent supplementary result

The [qubit note](companion/output/pdf/PC-5219-flow.pdf) studies a different fixed two-layer rule on $N=2m$ sites with no sector selection. It excludes nonscalar conserved sums of fixed-body terms at sufficiently large size, even at arbitrary separation. The two-body statement holds for every even $N\ge4$. It also gives a local convergence criterion for full-rank stationary states under equation (12). It does not establish strong ETH for the qubit circuit. None of these results is needed in the proof for qutrits.

## Verification and attribution

- [Official preflight](check_output.txt) returned invalid because this analytical submission contains no whole-space `Solution.lean`. No Lean comparator pass is claimed. To reproduce that preflight from this directory, run `python -I /path/to/PC-005219/tests/verifier/check.py submission` with a separately obtained challenge package. The displayed path separator is platform dependent.
- [Scientific replay](replay.txt) covers the ten included programs. Use Python 3.10 or newer with NumPy installed and run `python -I -B verify.py` from the repository root. Expected outputs accompany the scripts. The finite checks supplement the analytical arguments.
- [Qutrit checks](submission/README.md) and [qubit checks](companion/README.md) document the separate routines. The [Lean audit](companion/lean-audit.txt) is for five sublemmas of the qubit supplement. No gated verifier files are redistributed.
- [Research record](log.md) and [redacted trajectory excerpt](trace/research.json) document the investigation. Tools included OpenAI Codex (GPT-6), Python, NumPy, Lean 4.35.0 with Mathlib, and pdfLaTeX.
- [Tsuji, section VI](https://arxiv.org/pdf/2611.22391#page=20) gives the motivation. Section 5 uses [the prime number theorem for arithmetic progressions, Theorem 2.1](https://academic.csuohio.edu/soprunov-ivan/wp-content/uploads/sites/93/2023/02/primes.pdf) and [the multiplicative Weil bound, Theorem 5](https://page.mi.fu-berlin.de/szabo/PDF/SubgraphsPNG.pdf#page=35). The supplement discusses [Holden-Dye, Masanes and Pal](https://arxiv.org/abs/2312.14148) and [Brown and Poulin](https://arxiv.org/abs/1206.0755). The separate [PC-5220 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/839) uses an open chain with endpoint gates and a different construction.

Text and data are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is available under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
