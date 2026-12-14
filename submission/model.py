"""PC-5219: a fixed three-layer qutrit rule and a deterministic symmetry sector.

Indices run from 0 to n-1. The rule is independent of the words, n and p.
The prime p selects the sector, and never enters any gate.
"""
from math import isqrt
from itertools import product
from collections import Counter
import json
import sys


def prime(x):
    return x > 1 and all(x % d for d in range(2, isqrt(x) + 1))


def words(n):
    if n < 1:
        raise ValueError("positive cell count required")
    p = n + 1 + (-n) % 3
    while not prime(p):
        p += 3
    d = next(v for v in range(2, p) if pow(v, (p-1)//2, p) == p-1)
    w = next(v for v in range(2, p) if pow(v, 3, p) == 1)
    table = {0: 0, 1: 0, w: 1, w*w % p: 2}

    def symbol(x):
        return table[pow(x % p, (p-1)//3, p)]

    return p, d, w, tuple(symbol(i) for i in range(n)), tuple(symbol(i*i-d) for i in range(n))


def rotate(word, a):
    a %= len(word)
    return word[a:]+word[:a]


def separation(word):
    n = len(word)
    return min((sum(x != y for x, y in zip(word, rotate(word, a))) for a in range(1, n)), default=n)


def local_gate(x, y, z):
    """Return output basis triple and phase exponent in units of 2pi/3."""
    return (x, y, (z+x*y) % 3), (x*x*y*z) % 3


def step(A, B, C):
    """Updates all qutrits. The final two layers are explicit swaps."""
    if not len(A) == len(B) == len(C):
        raise ValueError("track size mismatch")
    n = len(A)
    out = [local_gate(x, y, z) for x, y, z in zip(A, B, C)]
    a, b, c = map(list, zip(*(g for g, e in out)))
    a, b = b, a
    for j in range(n):
        b[j], a[(j+1) % n] = a[(j+1) % n], b[j]
    return tuple(a), tuple(b), tuple(c), sum(e for g, e in out) % 3


def sum_norm_sq(terms):
    """Exact squared absolute value of a sum of cubic roots of unity."""
    z, w, v = (terms.count(t) for t in range(3))
    return z*z+w*w+v*v-z*w-w*v-v*z


def orbit_character(A, B, data, ta=(), tb=()):
    """Exponent list and winding residue for a Weyl probe.

    data contains (site, X exponent, Z exponent), ta and tb contain
    (site, Z exponent). Tape-flipping probes are handled by separation.
    """
    n = len(A)
    ph, out = 0, []
    for t in range(n):
        ell = sum(k*A[(i-t) % n] for i, k in ta)+sum(k*B[(i+t) % n] for i, k in tb)
        out.append((ph+ell) % 3)
        for i, a, b in data:
            u, v = A[(i-t) % n], B[(i+t) % n]
            ph = (ph+(b*u-a*u*u)*v) % 3
    return out, ph


def check_gate():
    assert len({local_gate(*c)[0] for c in product(range(3), repeat=3)}) == 27
    for n in range(1, 4):
        states = list(product(range(3), repeat=n))
        outputs = set()
        for A, B, C in product(states, repeat=3):
            a, b, c, e = step(A, B, C)
            assert a == rotate(A, -1) and b == rotate(B, 1)
            assert c == tuple((z+x*y) % 3 for x, y, z in zip(A, B, C))
            assert e == sum(x*x*y*z for x, y, z in zip(A, B, C)) % 3
            outputs.add((a, b, c))
        assert len(outputs) == 3**(3*n)
    print("PASS permutations and phases through 3 cells (all basis inputs)")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        check_gate()
        for n in (11, 16, 32, 64, 128, 257, 512, 1024):
            p, d, w, A, B = words(n)
            da, db = separation(A), separation(B)
            print(f"n={n} p={p} d={d} w={w} shift distances={da},{db}")
    else:
        n = int(sys.argv[1])
        p, d, w, A, B = words(n)
        print(json.dumps({"n": n, "p": p, "d": d, "w": w, "A": A, "B": B,
              "layers": ["controlled Weyl in every cell", "swap A[j] and B[j]", "swap B[j] and A[j+1]"]}))
