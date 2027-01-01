"""Exact local checks for quadratic_ja.md. Run with python -B check_quadratic.py."""
from fractions import Fraction as F
from itertools import product

from check_synthesis import first_row


def check_ratios():
    n = 2600
    s = F(13, 5)
    assert (1 + F(2, n - 1))**2 < F("1.002")
    x = F("1.002") * s**2 / n
    z = s**2 / (n - 1)**2
    err = F(".0027")
    assert 0 < x < 1 and (x + 2*z + z*z)/(1 - x) < err
    lo, hi = F(".994"), F("1.006")
    assert (1 - err)/(1 + err) * (1 - F(1, n)) > lo
    assert (1 + err)/(1 - err) < hi
    assert lo - hi/2 > 0
    assert lo - hi/4 > 2*hi*s/(2*n)
    assert lo**2 - hi**2/2 > 0
    assert hi**3 - lo**3 > 0
    factor = F("1.58")
    assert (hi - lo/4)/(lo**2 - hi**2/2) < factor
    u, rem = first_row(s, 36)
    v = [a - b for a, b in zip([0] + u, u[1:] + [0, 0])]
    u.extend([F(0)] * 3)
    v.extend([F(0)] * 2)
    assert max(abs(a) + abs(2*b - v[j]) for i, a in enumerate(u)
               for j, b in enumerate(u) if i != j) + 5*rem < F("1.997")
    assert u[2] - v[2] - 3*rem > F("1.0064")
    assert F("1.0064") - 1 > 4*factor*s/n
    assert F(".999")**6 > lo
    assert lo * F("1.0064") - 1 > 4*factor*s/50000
    print("PASS rational bounds: h1 >= 2602 (R=1), 50002 (R>=.994).")


def check_projection():
    # Rational 2D arrays represent formal sums of zeta^(u*g + v*h).
    # Averaging over g retains exactly the terms with u = 0 (mod M).
    def terms(s):
        return [(d*s, d*s, 1) for d in (-1, 1)] + [
            (d*s, 0, -1) for d in (-1, 1)]

    count = 0
    for m in range(3, 52, 2):
        for r, s in product(range(1, m), range(m)):
            actual = [0] * m
            expected = [0] * m
            for (a, b, c), (d, e, f) in product(terms(r), terms(s)):
                if (a + d) % m == 0:
                    actual[(b + e) % m] += c*f
            if s in (r, m-r):
                expected[0] = 4
                expected[r] = expected[m-r] = -2
            assert actual == expected
            count += 1
    print(f"PASS {count} formal shift-pair identities, including nonunits.")


def check_rounding():
    # Small rational checks of the endpoint variance used in (3).
    for j in range(1, 50):
        for i in range(-120, 121):
            c = F(i, j)
            left = c // 1
            frac = c - left
            assert (1-frac)*left + frac*(left+1) == c
            variance = (1-frac)*(left-c)**2 + frac*(left+1-c)**2
            assert variance == frac*(1-frac) <= abs(c)
    print("PASS endpoint variance, including negative coefficients.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    check_ratios()
    check_projection()
    check_rounding()
