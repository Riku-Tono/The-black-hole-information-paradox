"""Outward-rounded bounds for the integrals in shift_barrier_ja.md."""
from bisect import bisect_left
from fractions import Fraction as F
from math import isqrt

from check_coarse import Q, PI, NS, check_pi, sinpi, scale, mul, plus_one, ceildiv, grid


def icbrt(n):
    """Largest integer x with x^3 <= n, using integer Newton iteration."""
    if not n:
        return 0
    x = 1 << ((n.bit_length() + 2) // 3)
    while True:
        y = (2 * x + n // (x * x)) // 3
        if y >= x:
            assert x**3 <= n < (x + 1)**3
            return x
        x = y


def weight(f):
    """p = min(1, 1.083 * (F-1.287)_+^(1/3))."""
    lo, hi = (max(0, x - 1287 * Q // 1000) for x in f)
    lo = icbrt(lo * Q**2)
    hi = icbrt(hi * Q**2) + 1
    return min(Q, 1083 * lo // 1000), min(Q, ceildiv(1083 * hi, 1000))


def verify_sharp():
    """The sharp-distance variant only needs upper bounds at lambda=0.05755."""
    lower, _, means, _ = grid()
    envelope = []
    for i in range(NS + 1):
        x = ceildiv(i * Q, NS)
        e = x
        if 2 * i >= NS:
            e += ceildiv(sinpi(2 * (NS - i), NS)[1] * Q, 2 * PI)
        if 4 * i <= 3 * NS:
            e = max(e, x + ceildiv(Q**2, 3 * PI))
        envelope.append(min(Q, e))

    n = 1 << 15
    totals = [0] * 5
    for i in range(n):
        s = sinpi(2 * i + 1, 4 * n)
        c = sinpi(2 * n - 2 * i - 1, 4 * n)
        den = plus_one(scale(mul(c, c), 4))
        root = isqrt(Q * den[0]), isqrt(Q * den[1]) + 1
        f1 = mul(scale(mul(s, s), 2), root)
        f2 = scale(mul(f1, c), 2)[1]
        z = ceildiv(f2 * 5755, 100000)
        j = min(NS, 1 + bisect_left(lower, z))
        m, e = means[j][1], envelope[j]
        u = ceildiv(e**10, Q**9)
        totals[0] += m
        totals[1] += u
        totals[2] += max(0, f1[1] - 18 * Q // 10)
        totals[3] += ceildiv(f2 * m * e, Q**2)
        totals[4] += ceildiv(f2 * u, Q)

    bounds = [("m", 2, ".485"), ("E^10", 2, ".485"),
              ("excess", 5, ".125"), ("Fme", 5, ".988"), ("FE^10", 5, ".998")]
    for total, (name, var, limit) in zip(totals, bounds):
        upper = F(total, n * Q) + F(var, n)
        print(f"{name:7s}  <= {float(upper):.10f}")
        assert upper < F(limit)


def verify():
    check_pi()
    n = 1 << 17
    sums = {}

    def add(key, pair):
        lo, hi = sums.get(key, (0, 0))
        sums[key] = lo + pair[0], hi + pair[1]

    for i in range(n):
        s = sinpi(2 * i + 1, 4 * n)
        c = sinpi(2 * n - 2 * i - 1, 4 * n)
        c2 = mul(c, c)
        den = plus_one(scale(c2, 4))
        root = isqrt(Q * den[0]), isqrt(Q * den[1]) + 1
        a = scale(mul(s, s), 2)
        f1 = mul(a, root)
        f2 = scale(mul(f1, c), 2)
        p = weight(f2)
        p2 = mul(p, p)
        fp = mul(f2, p)
        r = mul(a, p2)
        add("B", fp)
        add("B1", mul(f1, p))
        add("P", (fp[0] * Q // den[1], ceildiv(fp[1] * Q, den[0])))
        add("R", r)
        add("S", mul(r, plus_one(c2)))
        add("U", p2)
        add("V", mul(p2, p2))
        # d(p) = (1-p)/12 + min(p,1-p)/(18 pi^2)
        lo = (Q - p[1]) // 12
        hi = ceildiv(Q - p[0], 12)
        lo += min(p[0], Q - p[1]) * Q**2 // (18 * (PI + 1)**2)
        hi += ceildiv(min(p[1], Q - p[0]) * Q**2, 18 * PI**2)
        add("D", (lo, hi))

    checks = {
        # name: (total variation upper bound, strict lower and upper bounds)
        "B": (5, "1.00005", "1.0002"),
        "B1": (10, ".81", ".82"),
        "P": (10, ".388", ".390"),
        "R": (6, ".484", ".486"),
        "S": (6, ".668", ".670"),
        "U": (2, ".439", ".441"),
        "V": (2, ".398", ".3988"),
        "D": (1, ".044003", ".04403"),
    }
    for name, (variation, lower, upper) in checks.items():
        a, b = sums[name]
        lo = F(a, n * Q) - F(variation, n)
        hi = F(b, n * Q) + F(variation, n)
        print(f"{name:2s}  [{float(lo):.10f}, {float(hi):.10f}]")
        assert F(lower) < lo <= hi < F(upper)
    assert F("2.5") * F(".399") < F(".999")**2
    assert F(".20976")**2 < F(".044")
    verify_sharp()
    print("PASS: strict rational bounds verified.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    verify()
