"""Endpoint advantage for every N >= 5. Standard library only.

README_ja.md proves the infinite family. Here we certify the finite cases
at physical times, check the uniform inequalities, and test sample targets
in the orbit closure. The latter are NOT times. No floating point is used.
"""
import argparse
from fractions import Fraction as F
from math import factorial, gcd

# N, exact time, i, j, outcome for Y, Y sign, Z sign, lower bound.
# Only the first three rows are needed in the all-length proof.
TIMES = [
    (5, "274631.2211", 1, 1, 1, 1, -1, "0.0001774233392714"),
    (6, "10095.24276", 2, 0, 1, 1, -1, "0.0000165254000726"),
    (7, "9772221.264", 1, 5, 1, 1, -1, "0.0000400216567804"),
    (8, "52322.3085", 2, 3, 1, -1, 1, "0.0001964453641445"),
    (9, "130789.539", 1, 4, -1, -1, 1, "0.0002467507143058"),
    (10, "1643231.15027", 1, 2, -1, 1, 1, "0.0000308593270480"),
]
EPS = F(1, 10**6)
LAM = F(1, 100)


def nearest(x, den):
    return (2*x + den) // (2*den)


def decimal(x, places):
    """Round down to a finite decimal."""
    integer = x * 10**places // 1
    sign = "-" if integer < 0 else ""
    s = str(abs(integer)).zfill(places + 1)
    return sign + s[:-places] + "." + s[-places:]


def actual_rows(n, t):
    """exp(t K), direct Taylor series and fixed-point matrix squaring."""
    d, order, unit = 2*n, 48, 1 << 224
    scale = (4*abs(t.numerator)//t.denominator).bit_length()
    delta = t / (1 << scale)
    p, q = delta.numerator, delta.denominator
    assert 2*abs(delta) <= F(1, 2)
    eye = [[int(i == j) for j in range(d)] for i in range(d)]
    matrix, den = eye, 1
    for k in range(order, 0, -1):
        den *= k*q
        rows = [[0]*d, *matrix, [0]*d]
        matrix = [[den*eye[i][j] + p*(rows[i+2][j] - rows[i][j])
                   for j in range(d)] for i in range(d)]
    matrix = [[nearest(x*unit, den) for x in row] for row in matrix]
    rounding = F(d, 2*unit)
    err = (2*abs(delta))**(order+1)/factorial(order+1) + rounding
    for _ in range(scale):
        assert err <= 1
        cols = list(zip(*matrix))
        matrix = [[nearest(sum(a*b for a, b in zip(row, col)), unit)
                   for col in cols] for row in matrix]
        err = 3*err + rounding
    assert err < F(1, 10**40)
    u, v = [[F(x, unit) for x in row] for row in matrix[:2]]
    assert u[-2] == v[-1] and u[1] == -v[0]
    return dict(enumerate(u)), dict(enumerate(v)), err


def scores(n, u, v, i, j, eta, sy, sz):
    """Four fixed competitors and the specified two-branch protocol."""
    m = 2*n - 2
    a, b, c = u.get(m, 0), u.get(m+1, 0), v.get(m, 0)
    det = a*a - b*c
    # Include 0 and 1 even if zero. Further zero columns cannot improve a pair.
    support = {k for k in u.keys() | v.keys() | {0, 1, j} if k < m}
    x = {k: a*u.get(k, 0) - b*v.get(k, 0) for k in support}
    y = {k: c*u.get(k, 0) - a*v.get(k, 0) for k in support}
    best_y = sorted(support, key=lambda k: abs(y[k]), reverse=True)[:2]
    pair = max(abs(x[k]) + abs(y[l]) for k in support for l in best_y if k != l)
    fixed = (2*abs(a)+det, abs(b-c)+det, abs(b+c)-det, pair)
    p, q = {1: (a, c), 2: (b, a)}[i]
    witness = (sy*(p+eta*x[j]) + sz*(q-eta*y[j]))*F(1, 2)
    return fixed, witness


def check_times():
    for n, t, i, j, eta, sy, sz, floor in TIMES:
        u, v, err = actual_rows(n, F(t))
        fixed, witness = scores(n, u, v, i, j, eta, sy, sz)
        lower = (witness - max(fixed))/4 - 6*err
        assert lower > F(floor) > F(1, 10**5)
        print(f"time N={n} t={t} L{i} V{j} gain > {decimal(lower, 16)}")


def check_constants():
    """Rational checks of the dimension-independent inequalities."""
    eps, lam = EPS, LAM
    a_min = F(1, 800)
    a_max = (2*F("3.5")/20 + F(1, 400))/2
    assert a_max == F(".17625")
    assert 5 + F(4, 20) + F(1, 400) < 6
    assert 2*F("3.55") + 48*eps < 8
    even = 48*(8 + F("7.1"))*eps/2 + 8**4*eps**2/24
    odd = 8**3*eps/6
    err = F(".0004")
    assert even < err and odd < F(".0001")
    assert a_min - err == F(".00085") and a_max + err < F(".177")
    assert max(F("6.6"), 2*F(".177")) + odd < 8 and 144*eps < 1
    witness = ((1-lam)*F(".6") - 2*lam*6 - (1+lam)*err)/2
    fixed = (1 + lam*(2-lam))*F(".177")
    pair = F("1.2") - 1 + 2*err
    assert witness > F(".236") and max(fixed, pair) < F(".201")
    assert 2 - lam + 6*8*eps < 2 and lam > 3*8*eps
    assert (a_min-err)*F(".035")*eps**4/4 > F(7, 10**30)
    assert 6 - F(13, 4) > 1
    # If 3 divides M and T <= 9, p-2 <= 9 implies p in {3,5,7,11}.
    small = set()
    for a in range(1, 4):
        for b in range(2):
            for c in range(2):
                for d in range(2):
                    m = 3**a * 5**b * 7**c * 11**d
                    if m >= 17 and 3**(a-1) * 3**b * 5**c * 9**d <= 9:
                        small.add(m)
    assert small == {21, 27, 33, 45}
    print("uniform inequalities and small CRT exceptions: PASS")


def direction(n):
    """Find the base coefficients and add 1/20 at ceil(N/2)."""
    assert n >= 8
    m = 2*n+1
    if n in (8, 9):
        t = {3: F(1), 5: F(2)}
    elif n == 10:
        t = {4: F(1), 5: F(1), 8: F(3, 2)}
    else:
        k = next(k for k in range(3, n-2)
                 if gcd(k*(k+1), m) == 1 and (2*k < n-3 or 2*k > n+2))
        t = {k: F(1), k+1: F(1)}
    assert all(3 <= k <= n-2 and gcd(k, m) == 1 for k in t)

    def coeff(r):
        return sum(v*t.get(r-k, 0) for k, v in t.items())

    def second():
        return (coeff(n+2) + coeff(n+1) - coeff(n) - coeff(n-1))/2

    assert second() == 0
    center = (n+1)//2
    assert gcd(center, m) == 1
    t[center] = t.get(center, 0) + F(1, 20)
    e = sum(v*(v+t.get(k+1, 0)) for k, v in t.items())
    f = sum(v*(v-t.get(k+2, 0)) for k, v in t.items())
    a = second()
    assert sum(t.values()) <= F("3.55") and e-f >= 1 and 0 <= f <= 6
    assert F(1, 800) <= abs(a) <= F(".17625")
    return t, e, f, a


def target_rows(n, weights, order=9):
    """Two exact Taylor rows via the two sine shifts for each generator.

    Weights are rationals with common denominator 10**60. Fold shifted
    sine indices into 1..M-1, applying the sign of the reflection.
    """
    m, unit = 2*n+1, 10**60
    coeff = {}
    for k, weight in weights.items():
        assert gcd(k, m) == 1 and unit % weight.denominator == 0
        coeff[m-2*k] = int(weight*unit)
    assert 2*sum(map(abs, coeff.values())) <= 8*EPS*unit

    def row(start):
        vec, den = {start: 1}, 1
        for p in range(order, 0, -1):
            den *= p*unit
            out = {start: den}
            for i, x in vec.items():
                for h, val in coeff.items():
                    for s in (i+1+h, i+1-h):
                        if s == 0 or s == m:
                            continue
                        j, sign = (s, 1) if 0 < s < m else (abs(s) if s < 0 else 2*m-s, -1)
                        j -= 1
                        if (h+i-j) % 4:
                            sign *= -1
                        out[j] = out.get(j, 0) + sign*x*val
            vec = {k: v for k, v in out.items() if v}
        return {k: F(v, den) for k, v in vec.items()}

    return row(0), row(1), (8*EPS)**(order+1)/factorial(order+1)


def check_target(n):
    """Verify a rational phase combination directly, without assuming convergence."""
    t, e, f, alpha = direction(n)
    weights = {k: EPS*v for k, v in t.items()}
    unit, m = 10**60, 2*n-2
    for _ in range(8):
        u, v, _ = target_rows(n, weights)
        a, b, c, r = u.get(m, 0), u.get(m+1, 0), v.get(m, 0), u.get(1, 0)
        for k, diff in ((n, -(f+F(".6"))*EPS**2-r), (1, -LAM*a-b), (2, (2-LAM)*a-c)):
            value = weights.get(k, F(0)) + diff
            weights[k] = F(nearest(unit*value.numerator, value.denominator), unit)
            assert abs(weights[k]) <= 8*EPS**2
    u, v, err = target_rows(n, weights)
    assert u[1] == -v[0] and u[m] == v[m+1]
    assert abs(u[m]/EPS**2-alpha) < F(".0004")
    assert abs((1-u[0])/EPS**2-e) < F(".0004")
    assert abs((1-v[1])/EPS**2-f) < F(".0004")
    s = 1 if alpha > 0 else -1
    fixed, witness = scores(n, u, v, 1, 1, 1, s, s)
    lower = (witness-max(fixed))/4 - 6*err
    assert lower > F(7, 10**30)
    print(f"target N={n} gain > {decimal(lower*10**30, 3)} x 10^(-30)")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions are required. Run without -O.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--targets", type=int, nargs="*", default=[8, 9, 10, 11, 13, 16, 22, 52, 577, 1000000])
    args = parser.parse_args()
    if any(n < 8 for n in args.targets):
        parser.error("--targets accepts lengths N >= 8")
    check_times()
    check_constants()
    for length in args.targets:
        check_target(length)
    print("PASS")
