"""Constants and finite diagnostics for history_ja.md. Python standard library."""
from fractions import Fraction as F
from math import acos, cos, pi, sqrt
from itertools import product
import random


def constants():
    # Exact comparisons, including the radius in (3) and the rounding lemma.
    z = F("1.6e-7")
    assert F(13*9, 4)*z < F("5.4e-6")
    assert 16*(F(22, 7)**2)/2 < 9**2
    assert F(1, 4)+F(32, 100) < 1
    assert 44*F("3.6e-9") < z
    assert 24*F("6e-9") < z
    assert 3*F("5e-8") < z
    assert F("0.041791") < F("0.20443")**2
    # Late boundary estimates. Bounds on W and the gain integral are in check_coarse.py.
    assert 1-(F(".045223")-F(".0445"))/F(".05445") < F(".987")
    assert F(31, 2)*(1-12*F(".045223"))**4 < F(".938")**6
    print("PASS: exact inequalities (history and late boundary)")


def vector(alpha, beta, parity, sign):
    return [2*cos(y) for y in (alpha, 2*alpha, 4*alpha, beta,
                               beta+2*alpha, pi*parity+sign*alpha/2)]


def synthesis(values):
    # Each entry is a signed pair of shifts. Combine all five components.
    a, b, c, d, e = values
    p = []
    u, v = a/8, b/8
    w = sqrt(2+v-u*u)
    for x in ((u+w)/2, (u-w)/2):
        alpha = acos(max(-1, min(1, x)))/2
        for ang in (alpha, pi-alpha):
            p.extend([(1, ang, 0, 0), (1, ang, pi, 1)])
    beta = acos(c/4)
    alpha = ((acos(d/4)-beta) % (2*pi))/2
    p.extend([(1, alpha, beta, 0), (-1, alpha, beta+pi, 0)])
    alpha = 2*acos(e/4)
    p.extend([(1, alpha, 0, 0), (-1, alpha, 0, 1)])
    assert 2*len(p) == 24
    return p


def diagnostics():
    # Independent checks of the limiting formulas. These do not prove an onset.
    rng = random.Random(817)
    cases = list(product((-4, 0, 4), repeat=5))
    cases.extend([rng.uniform(-4, 4) for _ in range(5)] for _ in range(128))
    for sign in (-1, 1):
        for values in cases:
            p = synthesis(values)
            cols = [vector(a, b, j, sign) for _, a, b, j in p]
            got = [sum(t[0]*z for t, z in zip(p, col)) for col in zip(*cols)]
            assert max(abs(x-y) for x, y in zip(got, (0, *values))) < 1e-11
    print(f"PASS: {2*len(cases)} floating-point multiplier tests for (13)")
    # Raw cyclic cosines at finite odd M. Keep the arguments small by reduction.
    for m in (1000003, 1000033, 100000007, 100000037):
        k = 2*int(sqrt(m)/2)
        n = (m-1)//2
        r = [1, m-2, m-4, m-2*k, m-2*k-2, m-2*((n+1)//2)]
        sign = 2*r[-1]-m
        h0 = 2*round(m/8)
        mult = lambda a, h: 2*cos(2*pi*((a*h) % m)/m)
        assert abs(mult(1, h0)) <= 4*pi/m
        assert min(abs(mult(a, h0)) for a in r[1:]) >= 1
        worst = 0
        for _ in range(128):
            alpha, beta = rng.random()*2*pi, rng.random()*2*pi
            j = rng.randrange(2)
            h = alpha*m/(2*pi)
            h += ((beta-4*pi*k*h/m) % (2*pi))*m/(4*pi*k)
            h = 2*round((h-j)/2)+j
            want = vector(alpha, beta, j, sign)
            worst = max(worst, max(abs(mult(a, h)-b) for a, b in zip(r, want)))
        assert worst < 80*(1/k+k/m)
        print(f"M={m}: largest sampled multiplier error {worst:.7f}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    constants()
    diagnostics()
