"""Exact support-direction count for a three-qubit receiver. Python 3.10+, stdlib.

Run python count_dirs.py to print JSON. Integer Pauli coefficients only.
See directions.md for the proof and conventions.
"""
from collections import Counter, defaultdict
from functools import reduce
from itertools import permutations, product
from operator import and_
import json


# I,X,Y,Z are 0,1,2,3. P_i P_j = i**PH[i][j] P_(i xor j).
PH = ((0, 0, 0, 0), (0, 0, 1, 3), (0, 3, 0, 1), (0, 1, 3, 0))
R = range(16)
PH2 = [[(PH[i >> 2][j >> 2] + PH[i & 3][j & 3]) % 4 for j in R] for i in R]
# Bit p is 1 iff the two-qubit Pauli p commutes with x.
COMM = [sum(1 << p for p in R if PH2[x][p] % 2 == 0) for x in R]
SIGNS = [tuple(1 if PH2[p][i % 16] % 2 == 0 else -1 for i in range(48))
         for p in R]


def leaves(q, s):
    """Three axes, 16 coefficients each. Return 2 * Pi_s L for 24 rotations."""
    reps = [x for x in range(1, 16) if x < (x ^ q) and PH2[x][q] % 2 == 0]
    assert len(reps) == 3
    for x, z in permutations(reps, 2):
        assert PH2[x][z] in (1, 3)
        for a, b in product((-1, 1), repeat=2):
            # Y = i X Z. Its representative need not be in reps.
            ysign = -a * b if PH2[x][z] == 1 else a * b
            v = [0] * 48
            for i, (p, sign) in enumerate(((x, a), (x ^ z, ysign), (z, b))):
                v[16 * i + p] = sign
                v[16 * i + (p ^ q)] = s * sign * (1 if PH2[p][q] == 0 else -1)
            yield tuple(v)


def branches():
    """Deduplicate all two-qubit decoder triples as integer coefficient vectors."""
    unique = set()
    for q in range(1, 16):
        for a, b in product(leaves(q, 1), leaves(q, -1)):
            unique.add(tuple(x + y for x, y in zip(a, b)))
    assert len(unique) == 7680
    for v in unique:
        assert all(sum(x*x for x in v[i:i+16]) == 4 for i in (0, 16, 32))
        centralizer = reduce(and_, (COMM[i % 16] for i, x in enumerate(v) if x))
        # Sign changes under simultaneous conjugation by a two-qubit Pauli.
        orbit = min(bytes(2 + x * s for x, s in zip(v, signs)) for signs in SIGNS)
        yield v, centralizer, orbit


def histograms(codes):
    """P=Z_B and P=Z_D Z_B, one representative of each local Clifford class."""
    for mixed in (False, True):
        # First variable is D for P=Z_B and B for P=Z_D Z_B.
        basis = (0, 3) if mixed else (0,)
        keep = [i for i in range(48) if (i % 16) >> 2 in basis]
        buckets = defaultdict(Counter)
        for v, centralizer, orbit in codes:
            key = tuple(v[i] for i in keep)
            if mixed or not any(key):
                buckets[key][centralizer, orbit] += 1
        hist = Counter()
        for key, plus in buckets.items():
            minus = buckets.get(tuple(-x for x in key), {})
            for (cp, op), np in plus.items():
                for (cm, om), nm in minus.items():
                    k = 2 * (cp & cm).bit_count() * (1 + (op == om)) - 1
                    hist[k] += np * nm
        yield dict(sorted(hist.items()))


def count():
    codes = list(branches())
    early, mixed = histograms(codes)
    ks = (1, 3, 7, 15)
    assert set(early) == set(mixed) == set(ks)
    totals = {}
    for k in ks:
        raw = 15 * early[k] + 45 * mixed[k]
        assert raw % k == 0
        totals[k] = raw // k
    mf = 3 * 2 * (16 + 15 * 8) * 4
    ma = sum(totals.values())
    assert totals[15] == mf == 3264
    assert ma == 57767424
    return dict(two_qubit_branches=len(codes), per_early_P=early,
                per_mixed_P=mixed, per_output_only_P=0, directions_by_k=totals,
                M_F=mf, M_A=ma, switch_limit=1 - mf / ma)


if __name__ == "__main__":
    print(json.dumps(count(), indent=2))
