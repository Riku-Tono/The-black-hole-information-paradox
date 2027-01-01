"""Rational upper bounds for the three-coordinate constraint in thirds_ja.md."""
from bisect import bisect_right
from fractions import Fraction as F
from math import isqrt

from check_coarse import Q, ceildiv, check_pi, grid, mul, plus_one, profile, scale, sinpi

BLOCKS = 256
STEPS = 64


def weights(k, lam, i, n):
    """Upper bounds on Q*lambda*F_k at q, pi/3-q, pi/3+q, q = pi*(2i+1)/(12n)."""
    out = []
    t = 2*i + 1
    for j in (t, 4*n-t, 4*n+t):
        s = sinpi(j, 12*n)
        c = sinpi(6*n-j, 12*n)
        den = plus_one(scale(mul(c, c), 4))
        root = isqrt(Q*den[0]), isqrt(Q*den[1])+1
        amp = scale(mul(mul(s, sinpi(k*j, 12*n)), root), 2)
        out.append(ceildiv(lam*amp[1], Q))
    return out


def tangent(a, b, d):
    # a,b,d are integers in units of 1/Q. Round both added terms up.
    return (-a, -b, ceildiv(a*b, d)), ceildiv(a*a+b*b+d*d, 2*d)


def proposal(tables, weights_at_center):
    """Find a usable inequality. Its optimality is irrelevant to the proof."""
    low, _, means, values = tables
    order = sorted(range(3), key=weights_at_center.__getitem__, reverse=True)
    x, y, z = (weights_at_center[i] for i in order)

    def estimate(u):
        i = bisect_right(low, u)
        return values[i][0]+u*means[i][0]//Q

    best = estimate(x)+estimate(y)+estimate(z)
    choice = None

    def consider(a, b, d):
        nonlocal best, choice
        if min(a, b, d) <= 0:
            return
        (_, _, extra), cost = tangent(a, b, d)
        score = estimate(x-a)+estimate(y-b)+estimate(z+extra)+cost
        if score < best:
            best, choice = score, (a, b, d)

    step = Q//100
    for i in range(1, 14):
        a = i*step
        for j in range(1, i+1):
            b = j*step
            for h in (0, 1, 2):
                consider(a, b, isqrt(a*a+b*b+h*a*b//2))
    if choice is None:
        return (0, 0, 0), 0
    for _ in range(7):
        step //= 2
        for _ in range(2):
            a, b, d = choice
            for da in (-step, 0, step):
                for db in (-step, 0, step):
                    for dd in (-step, 0, step):
                        consider(a+da, b+db, d+dd)
    offsets, cost = tangent(*choice)
    return tuple(offsets[order.index(i)] for i in range(3)), cost


def g_upper(tables, z):
    if z <= 0:
        return ceildiv(Q, 12)
    if 8*z >= Q:
        return z
    return profile(tables, (Q, Q), z)[1][1]


def upper(tables, k, lam):
    n = BLOCKS*STEPS
    total = 0
    for j in range(BLOCKS):
        offsets, cost = proposal(tables, weights(k, lam, j, BLOCKS))
        for i in range(j*STEPS, (j+1)*STEPS):
            z = weights(k, lam, i, n)
            total += cost + sum(g_upper(tables, x+h) for x, h in zip(z, offsets))
    # Midpoint error for functions smooth on each block, using pi < 22/7.
    pi_hi = F(22, 7)
    error = F(lam, Q)*(40*pi_hi+84*BLOCKS)*pi_hi/(72*n*n)
    return F(total, 3*n*Q) - F(lam, Q) + error


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    check_pi()
    tables = grid()
    for k, lam in [(1, 81*Q//1000), (2, 91*Q//1000)]:
        bound = upper(tables, k, lam)
        print(f"k={k}: upper bound rounded up at 10^-9 = {ceildiv(bound.numerator*10**9, bound.denominator)}/10^9")
        assert bound < F(".041791")
    assert F(31, 2)*(1-12*F(".04134"))**4 < 1
    assert F(".041791") < F(".20443")**2
    print("PASS: all inequalities verified with rational bounds.")
