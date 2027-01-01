"""Finite algebra checks for product_ja.md. No probabilistic simulation."""
from fractions import Fraction as F
from itertools import product


def check_pair_indices():
    # Averaging over g leaves k-l+u=0, with output k+l, in (4).
    count = 0
    for m in range(3, 40, 2):
        for u in range(m):
            terms = [(k, (k+u) % m) for k in range(m)]
            assert sorted((k+l) % m for k, l in terms) == list(range(m))
            # The (x,z) terms of (5) are supported on a permutation graph.
            for s, t in product([-1, 1], repeat=2):
                assert sorted((-t*(s*k+u)) % m for k in range(m)) == list(range(m))
            count += 1
    print(f"PASS index permutations in (4),(5): {count} cases.")


def check_shift_moments():
    # Represent 2*cos(j*x) by the sum of the characters at +/- j.
    count = 0
    for m in range(3, 42, 2):
        for r in range((m+1)//2):
            for j in range((m+1)//2):
                inner = sum((a*r+b*j) % m == 0 for a, b in product([-1, 1], repeat=2))
                assert inner == (4 if r == j == 0 else 2 if r == j else 0)
                count += 1
    print(f"PASS shift covariances including h=0: {count} cases.")


def check_far():
    # Exact Laurent expansions of (1-cos 2u), (2 cos u)(1-cos 2u),
    # and -(2 cos u)^2(1-cos 2u).
    row = {0: F(1), -2: -F(1, 2), 2: -F(1, 2)}
    expectations = [{0: 1, 2: -1}, {1: 1, 3: -1}, {0: -1, 4: 1}]
    for j, target in enumerate(expectations):
        folded = {}
        for k, value in row.items():
            folded[abs(k)] = folded.get(abs(k), 0) + (-1 if j == 2 else 1)*value
        assert {k: x for k, x in folded.items() if x} == target
        row = {k: row.get(k-1, 0) + row.get(k+1, 0) for k in range(-4, 5)}
    print("PASS all five real/imaginary coefficients in the far triple.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    check_pair_indices()
    check_shift_moments()
    check_far()
