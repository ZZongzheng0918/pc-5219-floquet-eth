"""Complete one/two-site Weyl scan, using integer arithmetic.
Usage: python probe_scan.py [n1 n2 ...]. Requires numpy.
A site means a single qutrit. See proof.md for the two orbit reductions.
"""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import model

def scan(n):
    _, _, _, A, B = model.words(n)
    assert min(model.separation(A), model.separation(B)) > 2
    # All words at all cyclic origins. The A index decreases with time.
    t = np.arange(n)
    U = np.array(A, np.int16)[(t[:, None]-t) % n]
    V = np.array(B, np.int16)[(t[:, None]+t) % n]
    basis = np.array([(x, z) for x in range(3) for z in range(3) if x or z], np.int16)
    half = [0, 2, 3, 4]  # (0,1), (1,0), (1,1), (1,2), up to overall sign
    assert {tuple(basis[i]*s % 3) for i in half for s in (1, -1)} == set(map(tuple, basis))
    best = {}
    def update(tag, values, config, allowed=None):
        # S squared = (3 sum counts^2 - n^2)/2
        ex = values % 3
        c0 = np.count_nonzero(ex == 0, axis=-1)
        c1 = np.count_nonzero(ex == 1, axis=-1)
        squares = (3*(c0*c0+c1*c1+(n-c0-c1)**2)-n*n)//2
        if allowed is not None:
            squares = np.where(allowed, squares, -1)
        idx = np.unravel_index(squares.argmax(), squares.shape)
        value = int(squares[idx])
        if value > best.get(tag, (-1,))[0]:
            b, data, aZ, bZ = config(*(int(j) for j in idx))
            check, res = model.orbit_character(A, model.rotate(B, b), data, aZ, bZ)
            assert res == 0 and model.sum_norm_sq(check) == value
            best[tag] = value, (b, data, aZ, bZ)

    # Pure tape characters. For AB the relative origin and spacing enter as one sum.
    for X, isA in ((U, True), (V, False)):
        def tape(lst):
            return (0, [], lst if isA else [], [] if isA else lst)
        update('T', X[:1], lambda j: tape([(0, 1)]))
        for d in (1, 2):
            update('TT', X[0]+d*X[1:], lambda j: tape([(0, 1), (j+1, d)]))
    for d in (1, 2):
        update('TT', U[0]+d*V, lambda j: (j, [], [(0, 1)], [(0, d)]))
    for b in range(n):
        Y = V[(t+b) % n]
        # Prefix for each data location and each Weyl character.
        uv = U*Y
        g = uv[:, None, :]*(basis[:, 1, None]-U[:, None, :]*basis[:, 0, None])
        prefix = (np.cumsum(g, axis=-1)-g) % 3
        prefix = prefix.astype(np.int16)
        winding = g.sum(axis=-1) % 3
        for a in half:
            pa = prefix[0, a]
            tag0 = (0, *map(int, basis[a]))
            if not winding[0, a]:
                update('C', pa[None, :], lambda j: (b, [tag0], [], []))
                for d in (1, 2):
                    update('CT', pa+d*U, lambda j: (b, [tag0], [(j, d)], []))
                    update('CT', pa+d*Y, lambda j: (b, [tag0], [], [(j, d)]))
            update('CC', pa+prefix[1:], lambda j, h:
                   (b, [tag0, (j+1, *map(int, basis[h]))], [], []),
                   (winding[1:]+winding[0, a]) % 3 == 0)
    assert len(best) == 5
    tags = ('T', 'C', 'TT', 'CT', 'CC')
    top = max(tags, key=lambda tag: best[tag][0])
    print(n, *(best[tag][0] for tag in tags), f"{best[top][0]**.5/n:.7f}", top, best[top][1], flush=True)
    return best

if __name__ == '__main__':
    print("n T2 C2 TT2 CT2 CC2 max_abs witness=(beta,data,A_Z,B_Z)")
    for n in (list(map(int, sys.argv[1:])) or [11, 16, 23, 32, 47, 64, 95, 128, 193, 256]):
        scan(n)
