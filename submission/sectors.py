"""Exact finite tests for the two symmetry resolutions of proof.md.
Direct evaluation of the bulk involution can be expensive for large n.
All comparisons, including the exponent 3/4 in the test, use integers.
"""
import sys
from itertools import product, combinations
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import model


def scales(n):
    if n <= 0:
        raise ValueError(n)
    lo, hi = 1, n+1
    while hi-lo > 1:
        mid = (hi+lo)//2
        if mid**3 <= n:
            lo = mid
        else:
            hi = mid
    m = 0
    while 81**(m+1) <= n:
        m += 1
    return lo, m


def in_orbit(T, A):
    return any(tuple(T) == model.rotate(tuple(A), i) for i in range(len(A)))


def selected_orbit(A, B):
    """On-basis membership. The data track is unrestricted."""
    if len(A) != len(B):
        return False
    a, b = model.words(len(A))[-2:]
    return in_orbit(A, a) and in_orbit(B, b)


def charges(T, L):
    n = len(T)
    return tuple(sum(x*T[(i+d) % n] for i, x in enumerate(T)) % 3
                 for d in range(1, L+1))


def good(A, B, L, M):
    """The positive eigenspace of J in (9)."""
    n = len(A)
    assert n == len(B) and 1 <= L <= n
    cols = [tuple(T[(r+d*t) % n] for t in range(L))
            for T in (A, B) for r in range(n) for d in (-1, 1)]
    for m in range(1, M+1):
        for subset in combinations(cols, m):
            # Global sign conjugates a character. Fix the first sign.
            for signs in product((1, 2), repeat=m-1):
                seq = [sum(s*x for s, x in zip((1,)+signs, col)) % 3
                       for col in zip(*subset)]
                if model.sum_norm_sq(seq)**2 > L**3:
                    return False
    return True


def bulk_label(A, B):
    L, M = scales(len(A))
    return charges(A, L), charges(B, L), (1 if good(A, B, L, M) else -1)


def zero_sector_test(A, B):
    """Membership for §6's zero label, before the finite empty-sector fallback."""
    L, M = scales(len(A))
    return not any(charges(A, L)+charges(B, L)) and good(A, B, L, M)


def column_rank(rows):
    a = [list(row) for row in rows]
    n = len(a)
    r = 0
    for j in range(n):
        pivot = next((i for i in range(r, n) if a[i][j] % 3), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        a[r] = [(x*a[r][j]) % 3 for x in a[r]]
        for i in range(r+1, n):
            c = a[i][j]
            a[i] = [(x-c*y) % 3 for x, y in zip(a[i], a[r])]
        r += 1
    return r


def exact_counts():
    # Test the Gauss sum argument using every pair-charge character and
    # each of three linear perturbations. n with 2L < n only.
    for n in range(3, 11):
        L, _ = scales(n)
        assert 2*L < n
        rows = list(product(range(3), repeat=n))
        rs = [charges(row, L) for row in rows]
        dist = {r: rs.count(r) for r in product(range(3), repeat=L)}
        minrank = n
        for coeff in product(range(3), repeat=L):
            if not any(coeff):
                continue
            K = [[0]*n for _ in range(n)]
            for i in range(n):
                for d, a in enumerate(coeff, 1):
                    for s in (d, -d):
                        K[i][(i+s) % n] += a
            rank = column_rank(K)
            minrank = min(rank, minrank)
            assert rank >= n-2*L
            q = [sum(a*b for a, b in zip(coeff, r)) for r in rs]
            for c in range(3):
                values = [(v+c*row[0]+c*c*row[-1]) % 3 for v, row in zip(q, rows)]
                sq = model.sum_norm_sq(values)
                assert sq in (0, 3**(2*n-rank))
                assert c or sq
        assert max((3**L*v-3**n)**2 for v in dist.values()) <= 3**(n+4*L)
        print(f"n={n} L={L} min_rank={minrank} rank_bound={n-2*L} "
              f"label_counts=[{min(dist.values())},{max(dist.values())}]")


def local_changes():
    n = 11
    L = 5
    a, b = model.words(n)[-2:]
    assert all(selected_orbit(model.rotate(a, i), model.rotate(b, j))
               for i in range(n) for j in range(n))
    assert not selected_orbit((0,)*n, b)
    tests = 0
    for T in (a, b):
        R = charges(T, L)
        for j in (1, 2, 3):
            for sites in combinations(range(n), j):
                for values in product((1, 2), repeat=j):
                    e = [0]*n
                    for i, val in zip(sites, values):
                        e[i] = val
                    T2 = [(x+y) % 3 for x, y in zip(T, e)]
                    v = charges(T2, L)
                    q = charges(e, L)
                    for d in range(1, L+1):
                        lin = sum(e[i]*(T[(i+d) % n]+T[(i-d) % n]) for i in sites)
                        assert (v[d-1]-R[d-1]-q[d-1]-lin) % 3 == 0
                        tests += 1
    print(f"PASS local charge-difference identities: {tests}")
    # Nonvacuous small M=1 positive and negative tests at the actual scales.
    n = 81
    assert scales(n) == (4, 1)
    a = (0, 1, 2)*27
    b = (0, 2, 1)*27
    assert zero_sector_test(a, b)
    assert bulk_label(a, b) == bulk_label(model.rotate(a, 1), model.rotate(b, 2))
    assert not zero_sector_test((0,)*n, (0,)*n)
    # At m=2 both directions must be sampled, even on one tape.
    assert not good(a, b, 4, 2)
    print("PASS membership, rotations and exact short-block comparisons")


if __name__ == '__main__':
    exact_counts()
    local_changes()
