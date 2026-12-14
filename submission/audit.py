"""Independent checks of the exhaustive scan and the even-ring moment argument."""
import sys
from math import gcd
from itertools import product, combinations, combinations_with_replacement
from collections import Counter
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import model
import probe_scan


def merged_edges(n):
    # Enumerate endpoint multisets for +,+,-,-. Merge by dictionary without
    # using the expression (15). Coefficients are in (x, x^2) order.
    N = n//gcd(n, 2)
    examples = [{0:(2, 1)}, {0:(1, 0), 1:(0, 1)}]
    if n % 2 == 0:
        examples += [{0:(1, 0), N:v} for v in [(1, 0), (2, 0), (2, 1)]]
    tested = 0
    cancellations = 0
    positive = 0
    pairs = list(combinations_with_replacement(range(n), 2))
    for p, q in product(pairs, repeat=2):
        endpoints = p+q
        R = max(min(min((x-y) % N, (y-x) % N)
                    for l, y in enumerate(endpoints) if l != j)
                for j, x in enumerate(endpoints))
        weight = [sum(int(t < x)*s for x, s in zip(endpoints, (1, 1, -1, -1))) % 3
                  for t in range(n)]
        for P in examples:
            raw = {}
            for i, poly in P.items():
                for s, a in enumerate(weight):
                    if a:
                        key = (i-s) % n, (i+s) % n
                        previous = raw.get(key, (0, 0))
                        raw[key] = tuple((old+a*b) % 3 for old, b in zip(previous, poly))
            edges = {k for k, val in raw.items() if any(val)}
            cancellations += len(raw)-len(edges)
            assert len(set(y for x, y in edges)) >= R
            for side in (0, 1):
                assert max(Counter(t[side] for t in edges).values(), default=0) <= len(P)
            positive += bool(R)
            tested += 1
    return tested, cancellations, positive


def reference(n):
    # No translation, conjugation or time-origin reductions.
    _, _, _, A, B = model.words(n)
    assert min(model.separation(A), model.separation(B)) > 2
    # Every flip on the tapes is exactly excluded by distance.
    sites = [('T', i, 0, z) for i in range(2*n) for z in (1, 2)]
    sites += [('C', i, x, z) for i in range(n)
              for x, z in product(range(3), repeat=2) if x or z]
    clocks = [(model.rotate(A, a), model.rotate(B, b)) for a, b in product(range(n), repeat=2)]
    best = {}
    tested = 0
    for size in (1, 2):
        for probe in combinations(sites, size):
            if len({(t, i) for t, i, x, z in probe}) < size:
                continue
            tag = ''.join(sorted(t for t, i, x, z in probe))
            data = [(i, x, z) for t, i, x, z in probe if t == 'C']
            ta = [(i, z) for t, i, x, z in probe if t == 'T' and i < n]
            tb = [(i-n, z) for t, i, x, z in probe if t == 'T' and i >= n]
            for a, b in clocks:
                seq, wind = model.orbit_character(a, b, data, ta, tb)
                tested += 1
                sq = 0 if wind else model.sum_norm_sq(seq)
                best[tag] = max(best.get(tag, 0), sq)
    opt = probe_scan.scan(n)
    assert {t: o[0] for t, o in opt.items()} == best
    print(f"PASS no-reduction scan n={n} tested={tested} exact maxima={best}")


if __name__ == '__main__':
    check = [merged_edges(n) for n in range(3, 13)]
    tot, cancel, pos = (sum(row) for row in zip(*check))
    assert cancel and pos
    print(f"PASS endpoints n=3..12: {tot} cases, {pos} positive isolation, {cancel} cancelled edges")
    for n in (11, 12):
        reference(n)
