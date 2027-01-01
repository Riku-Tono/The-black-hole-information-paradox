"""Rigorous interval checks for coarse_ja.md. Standard Python, no floats in tests."""
from bisect import bisect_left, bisect_right
from fractions import Fraction as F
from math import factorial, isqrt

Q = 10**18
PI = 3141592653589793238
NQ = 32768
NS = 32768


def ceildiv(a, b):
    return -(-a // b)


def atan_partial(x, n):
    return sum((-1)**k * x**(2*k+1) / (2*k+1) for k in range(n))


def check_separation():
    # 4 log((1+t)/T_W) / M >= 1 - 128^2 R - o(1).
    for radius, j, exponent in [(F(1, 100000), 256, F(1, 8)),
                                  (F(2, 100000), 180, F(1, 100))]:
        r = F(1, j*j) + 2 * j*j * radius**2
        rate = (1 - 128**2 * r) / 4
        assert rate > exponent
        print(f"d={radius}, J={j}, rate >= {float(rate):.9f} > {exponent}")


def check_pi():
    # Machin's identity with alternating bounds.
    lo = 16*atan_partial(F(1,5), 16) - 4*atan_partial(F(1,239), 5)
    hi = 16*atan_partial(F(1,5), 17) - 4*atan_partial(F(1,239), 4)
    assert PI < Q*lo < Q*hi < PI+1
    assert F(4**41, factorial(41)) < F(1,Q)


def sinpi(i, n):
    """Enclose Q*sin(pi*i/n), 0 <= i <= n."""
    assert 0 <= i <= n
    if i == 0 or i == n:
        return 0, 0
    x = PI*i//n
    term, total = Q, 0
    for k in range(1, 41):
        term = term*x//(k*Q)
        if k % 2:
            total += term if k % 4 == 1 else -term
    # Argument error < 2/Q. Each downward rounding by <1 in the
    # scaled terms propagates by a sum <= exp(4) < 55. Tail < 1/Q.
    error = 3000
    return max(0, total-error), min(Q, total+error)


def mul(a, b):
    return a[0]*b[0]//Q, ceildiv(a[1]*b[1], Q)


def scale(a, n):
    return n*a[0], n*a[1]


def plus_one(a):
    return Q+a[0], Q+a[1]


def grid():
    # z(s) = s^2/(8 sin^2(pi s/2)), increasing in s.
    thresholds_lo, thresholds_hi = [], []
    means, values = [], []
    for i in range(NS+1):
        a, b = sinpi(i, NS)
        means.append((max(0, i*Q//NS-ceildiv(b*Q, PI)),
                      min(Q, ceildiv(i*Q, NS)-a*Q//(PI+1))))
        num, den = Q*(NS**3-i**3), 12*NS**3
        values.append((num//den, ceildiv(num, den)))
        if i:
            a, b = sinpi(i, 2*NS)
            thresholds_lo.append(i*i*Q**3//(8*NS**2*b*b))
            thresholds_hi.append(ceildiv(i*i*Q**3, 8*NS**2*a*a))
    # Monotonicity allows tightening lower bounds forward, upper backward.
    for j in range(1, NS):
        thresholds_lo[j] = max(thresholds_lo[j-1], thresholds_lo[j])
    for j in range(NS-2, -1, -1):
        thresholds_hi[j] = min(thresholds_hi[j+1], thresholds_hi[j])
    return thresholds_lo, thresholds_hi, means, values


def profile(tables, amp, lam):
    low, high, means, values = tables
    zlo, zhi = mul(amp, (lam, lam))
    assert 0 <= zlo <= zhi < Q//5
    i = bisect_right(high, zlo)
    j = min(NS, 1+bisect_left(low, zhi))
    assert 0 <= i <= j <= NS
    # The maximizer is between i/NS and j/NS. Interpolation error
    # <= 3*(j-i)^2/(8 NS^2), as |V''+z m''| <= 1/2+pi^2/5 < 3.
    lower = max(values[h][0]+zlo*means[h][0]//Q for h in (i,j))
    upper = max(values[h][1]+ceildiv(zhi*means[h][1], Q) for h in (i,j))
    upper += ceildiv(3*Q*(j-i)**2, 8*NS**2)
    return (means[i][0], means[j][1]), (lower, upper)


def integrate():
    check_pi()
    tables = grid()
    mid2, l, h, mid1 = (int(F(x)*Q) for x in (".057423", ".0573", ".05755", ".05445"))
    sums = {}

    def record(key, interval):
        a, b = sums.get(key, (0,0))
        sums[key] = a+interval[0], b+interval[1]

    for i in range(NQ):
        n = 4*NQ
        s = sinpi(2*i+1, n)
        c = sinpi(n//2-2*i-1, n)
        c2 = mul(c,c)
        den = plus_one(scale(c2, 4))
        root = isqrt(Q*den[0]), isqrt(Q*den[1])+1
        two_s2 = scale(mul(s,s), 2)
        f1 = mul(two_s2, root)
        f2 = scale(mul(f1, c), 2)
        w = f2[0]*Q//den[1], ceildiv(f2[1]*Q, den[0])
        record("G1", profile(tables, f1, mid1)[1])
        record("G2", profile(tables, f2, mid2)[1])
        for name, lam in (("lo", l), ("hi", h)):
            m, _ = profile(tables, f2, lam)
            record("B"+name, mul(f2, m))
            record("P"+name, mul(w, m))
            r = mul(two_s2, mul(m,m))
            record("R"+name, r)
            record("S"+name, mul(r, plus_one(c2)))

    def avg(name):
        a, b = sums[name]
        # For G use the variation bound on its derivative.
        err = F(50, NQ**2) if name.startswith("G") else F(16, NQ)
        shift = {"G1":mid1, "G2":mid2}.get(name, 0)
        return F(a, Q*NQ)-err-F(shift,Q), F(b, Q*NQ)+err-F(shift,Q)

    out = {key:avg(key) for key in sums}
    a, b = out["Blo"][0], out["Bhi"][1]
    assert F(".997") < a <= out["Blo"][1] < 1
    assert 1 < out["Bhi"][0] <= b < F("1.003")
    assert F(".389") < out["Plo"][0] < out["Phi"][1] < F(".393")
    assert out["Rhi"][1] < F(".47") and out["Shi"][1] < F(".65")
    assert out["G1"][1] < F(".0445")
    enclosing = out["G2"][0]-F(".003")*F(".000127"), out["G2"][1]
    assert F(".045223") < enclosing[0] < enclosing[1] < F(".045225")
    assert F(31,2)*(1-12*F(".042"))**4 < 1
    for key, (lo, hi) in sorted(out.items()):
        print(f"{key:4s}   [{float(lo):.10f}, {float(hi):.10f}]")
    print("D* enclosure (rounded for display):", tuple(float(v) for v in enclosing))
    print("PASS: all inequalities verified with rational bounds.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    check_separation()
    integrate()
