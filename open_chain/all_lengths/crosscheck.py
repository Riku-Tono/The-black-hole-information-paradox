"""Independent checks of direction identities and the sparse sine-shift code.

Run with python -B crosscheck.py. No third-party dependencies. The universal
argument in README_ja.md does not infer an infinite result from this test.
"""
from fractions import Fraction
from certificate import EPS, direction, target_rows


def multiply_by_k(row):
    return [a-b for a, b in zip([0]+row, row[1:]+[0])]


def multiply(row, weights, n):
    """Use integer polynomial recurrence, no sine shifts or folding."""
    prev = [2*x for x in row]
    cur = multiply_by_k(row)
    out = [0]*len(row)
    for h in range(1, 2*n):
        if h % 2:
            c = weights.get((2*n + 1 - h)//2, 0)
            if c:
                out = [x+c*y for x, y in zip(out, cur)]
        prev, cur = cur, [x+y for x, y in zip(prev, multiply_by_k(cur))]
    return out


def check(n):
    base, e, f, alpha = direction(n)
    weights = {k: c*EPS for k, c in base.items()}
    weights.update({1: 2*EPS**2, 2: -3*EPS**2, n: 4*EPS**2})
    u, v, _ = target_rows(n, weights)
    for i, sparse in enumerate((u, v)):
        eye = [int(j == i) for j in range(2*n)]
        first = multiply(eye, base, n)
        second = multiply(first, base, n)
        assert -second[i]/2 == (e if i == 0 else f)
        if i == 0:
            assert second[-2]/2 == alpha
            assert first[1] == first[-1] == first[-3] == 0
        series = eye
        for k in range(9, 0, -1):
            series = [x + Fraction(y, k) for x, y in zip(eye, multiply(series, weights, n))]
        assert series == [sparse.get(j, 0) for j in range(2*n)]
    assert multiply_by_k([u.get(j, 0) for j in range(2*n)]) == [v.get(j, 0) for j in range(2*n)]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions are required. Run without -O.")
    for n in range(8, 10001):
        direction(n)
    print("Coefficient conditions, N=8..10000: PASS")
    for n in [*range(8, 40), 52]:
        check(n)
    print("Polynomial recurrence vs. sine shifts, N=8..39 and 52: PASS")
