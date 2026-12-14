# Qutrit sectors

See [the written argument](proof.md) for all hypotheses. The all-zero product eigenstate prevents a whole-space claim for this rule.

## Reproduce

Python 3 with NumPy is sufficient for all finite checks. The generator and symmetry tests also work without NumPy. Keep assertions enabled. From this directory run

```sh
python -I -B model.py
python -I -B model.py 128
python -I -B sectors.py
python -I -B dense_check.py
python -I -B probe_scan.py
python -I -B audit.py
```

The optional integer argument to `model.py` prints the prime, nonresidue, cube root, both words and layers as JSON. `probe_scan.py` takes optional cell counts. It checks the distance assumption at each size. Its default inputs include 11 through 256 at selected sizes. The five `*-output.txt` files record the default runs. To typeset the manuscript again, install pdfLaTeX, reportlab and pypdf and run `python -I -B typeset.py`. Typesetting is independent of the numerical checks.

| Check | What is checked |
|---|---|
| [model](model-output.txt) | All basis inputs on one, two and three cells, permutations and phases. Minimum distances at eight selected lengths through 1,024. |
| [sectors](sectors-output.txt) | Every ternary word for $3\le n\le10$ for the pair-charge counts, all nonzero quadratic frequencies and three linear perturbations. Also 15,620 individual charge-difference identities. |
| [dense](dense_check-output.txt) | 170 observable blocks on four explicit cycles, including even rings, zero winding and nonzero winding. Direct matrix construction checks both the compression formula and its squared singular values to absolute entrywise error below $10^{-11}$. |
| [scan](probe_scan-output.txt) | Exact maxima for all one- and two-qutrit Weyl products in the deterministic sector at the listed lengths. |
| [audit](audit-output.txt) | 69,582 signed endpoint and probe cases at $3\le n\le12$, including 21,728 cancelled edges. Direct scans at 11 and 12 cells, without symmetry reductions, match all five maxima. |

## Reading the finite scans

The table reports the maximum absolute expectation of a **nonidentity Weyl product** in an eigenstate of the indicated orbit sector. Its normalized trace on the whole space is zero. For a nonidentity data factor its sector trace is also zero. For tape-only factors the sector trace can differ. Finite scans do not maximize over all operator-norm-one linear combinations. The full operator result follows from the coefficient bound in §3, and convergence follows analytically.

| Cells $n$ | Qutrits $3n$ | Maximum for support at most two | Type |
|---:|---:|---:|:---|
| 11 | 33 | 1.0000000 | C |
| 16 | 48 | 0.8125000 | CC |
| 32 | 96 | 0.7699178 | CC |
| 64 | 192 | 0.5587986 | CC |
| 128 | 384 | 0.5106890 | C |
| 256 | 768 | 0.3362099 | C |

T denotes a tape site and C a data site. The five columns ending in 2 store integer squared magnitudes **before** division by $n^2$. The numerator for counts $u,v,w$ of the three phase residues is $u^2+v^2+w^2-uv-uw-vw$. At $n=11$ the witness is a single data $XZ$ with the second tape rotated by two. No monotonicity or small-size theorem is asserted.

For the reductions in the optimized scan use §3. A tape flip has zero compression. A data probe with nonzero winding has zero expectation. With zero winding, moving the time origin only cyclically shifts the phase list up to an overall phase. Thus one may rotate the first tape to origin zero, retaining all $n$ offsets of the other. Spatial translation puts a data site at the origin. Taking adjoints negates all exponents up to an overall phase. For tape-only pairs, same-tape probes depend on spacing and opposite-tape probes depend on the sum of offsets after a time shift. These are the only reductions. For winding zero the data Weyl commutes with the one-cycle data unitary. These two normal operators have a common eigenvector. Lifting it through the cycle as in §3 gives an eigenstate attaining the modulus of the mean. This proves the scan gives maxima for this basis, including in degenerate spaces.
