"""Direct finite-dimensional cross-checks. Uses explicit matrices, not phase recursion,
to compute the full compressed observable on a degenerate eigenvalue block.
"""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import model

w = np.exp(2j*np.pi/3)
X = np.roll(np.eye(3, dtype=complex), 1, axis=0)
Z = np.diag(w**np.arange(3))


def kron(items):
    tmp = np.array([[1.+0j]])
    for item in items:
        tmp = np.kron(tmp, item)
    return tmp


def weyl(a, b):
    return np.linalg.matrix_power(X, a) @ np.linalg.matrix_power(Z, b)


def cycle(n, A, B):
    assert model.separation(A) and model.separation(B)
    eye = np.eye(3**n, dtype=complex)
    # Directly assemble each controlled gate by its three columns.
    mats = []
    bases = []
    prod = [eye]
    for _ in range(n):
        bases.append((A, B))
        factors = []
        for x, y in zip(A, B):
            D = np.zeros((3, 3), complex)
            for c in range(3):
                D[(c+x*y) % 3, c] = w**((x*x*y*c) % 3)
            factors.append(D)
        mats.append(kron(factors))
        prod.append(mats[-1] @ prod[-1])
        A, B = A[-1:]+A[:-1], B[1:]+B[:1]

    H = prod[-1]
    H2 = H @ H
    assert np.allclose(H2 @ H, eye)
    err = 0.
    count = 0
    zero = 0
    max_rank = 0
    for b in range(3):
        mu = w**b
        P = (eye+H/mu+H2/mu**2)/3
        assert np.allclose(P @ P, P) and np.allclose(P.conj().T, P)
        rank = round(P.trace().real)
        if rank == 0:
            continue
        max_rank = max(rank, max_rank)
        # Build the lift for one root and its full degeneracy. All other
        # roots change each time block by a scalar of modulus one.
        lam = np.exp(2j*np.pi*(b/3+1)/n)
        lift = [prod[t] @ P / (np.sqrt(n)*lam**t) for t in range(n)]
        assert np.allclose(sum(L.conj().T @ L for L in lift), P)
        for t in range(n):
            assert np.allclose(mats[t] @ lift[t], lam*lift[(t+1) % n])
        probes = [([], [(0, 1)], [(n-1, 2)])]
        for a, z in [(1, 0), (0, 1), (1, 2), (2, 1)]:
            probes += [([(0, a, z)], [], []),
                       ([(0, a, z)], [(1, 1)], [(0, 1)]),
                       ([(0, a, z), (n//2, z, a)], [], []),
                       ([(0, a, z), (n//2, a, z)], [(1, 2)], [(2, 1)])]
        for data, ta, tb in probes:
            where = {i: (a, z) for i, a, z in data}
            W = kron(weyl(*where.get(i, (0, 0))) for i in range(n))
            block = np.zeros_like(eye)
            for L, (x, y) in zip(lift, bases):
                phase = sum(c*x[i] for i, c in ta)+sum(c*y[i] for i, c in tb)
                block += w**(phase % 3)*L.conj().T @ W @ L
            seq, wind = model.orbit_character(A, B, data, ta, tb)
            target = np.mean(w**np.array(seq))*(P @ W @ P)
            err = max(err, float(np.max(np.abs(block-target))))
            # Check all singular values on the eigenspace (including zero case).
            sq = 0 if wind else model.sum_norm_sq(seq)/n**2
            zero += int(bool(wind))
            err = max(err, float(np.max(np.abs(block.conj().T @ block-sq*P))))
            count += 1
    assert err < 1e-11 and max_rank >= 3
    print(f"n={n} seed tapes={''.join(map(str,A))},{''.join(map(str,B))} max_rank={max_rank} "
          f"block_tests={count} winding_exclusions={zero} max_error<1e-11")


if __name__ == "__main__":
    for a, b in [('012','102'), ('0012','2101'), ('1000','0001'), ('12102','11002')]:
        cycle(len(a), tuple(map(int, a)), tuple(map(int, b)))
    # Negative control for trivial symmetry resolution.
    for n in range(1, 7):
        tape = (0,)*n
        assert model.step(tape, tape, tape) == (tape, tape, tape, 0)
    print("PASS full-space counterexample: |000...> fixed, one-site Z expectation 1")
