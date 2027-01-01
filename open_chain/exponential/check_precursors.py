"""Constant checks and finite identities for precursors_ja.md and single_ja.md."""
from cmath import exp
from fractions import Fraction as F
from math import cos, pi, sin
from check_first_lower import atan_partial, exp_lower


def margins():
    pl = 16*atan_partial(F(1, 5), 8)-4*atan_partial(F(1, 239), 3)
    pu = 16*atan_partial(F(1, 5), 9)-4*atan_partial(F(1, 239), 4)
    assert 3 < pl < pu < F("3.2")
    r, a = F("2.236068"), F("1.443636")
    assert r*r > 5 and exp_lower(a) > 2+r
    w = F(".94153")
    assert (r+a/2)/pl < w
    assert F("2.916")**2 > F(17, 2)
    assert 1-w-2*F("2.916")*F(".1")**2/6 > F(".048")
    assert F(".048")**2-F(20, 720)**2 > F(".039")**2
    # arcsin(0.0002*b) <= 0.000201*b by sin x >= x-x^3/6.
    x = F(".000201")
    assert x-x**3/6 > F(".0002")
    assert 32*2*x/pl < F(".0042")
    assert (F(".039")-F(".02")-F(".0042"))/64 > F(1, 5000)
    assert F(".02")**2 > 1443*F(".0005")**2
    assert F(".952")**6 > F(".74")
    x = F(".00762628") / F(".3937")**2
    assert F(".952")*(1+x+x*x/2+x**3/6) > 1
    assert 2 < F("1.5")**2 and 3*F("1.5")/5 < 1
    assert pu/4 < F(".8")
    # Twice the sine matrix after dividing row 2 by sqrt(3).
    i, j, k = (1, 2, 1), (1, 0, -1), (2, -2, 2)
    det = sum(i[t]*(j[(t+1)%3]*k[(t+2)%3]-j[(t+2)%3]*k[(t+1)%3])
              for t in range(3))
    assert det == -12
    print("PASS rational overlap, bandwidth, count and attenuation inequalities")
    print("PASS three-shift Jacobian, scaled determinant", det)


def identities(m):
    # Floating-point regression only. Nothing here bounds the asymptotic onset.
    angles = [2*pi*x/m for x in range(m)]
    s = 2.375
    z = [exp(2j*s*cos(y)) for y in angles]
    half = (m+1)//2
    for j in range(1, m):
        for sign in (-1, 1):
            def w(y):
                return sin(y)+sign*1j*sin(2*y)
            spec = sum(w(y/2)*sin(j*y/2)*exp(2j*s*cos(y/2)) for y in angles)
            full = sum(w(y)*sin(j*y)*z[x] for x, y in enumerate(angles))
            amp = sum(w(y)*z[x]*exp(-1j*j*y) for x, y in enumerate(angles))
            c = 2*1j**(1-j)/m
            assert abs(c*spec-(c*full).real) < 5e-12
            assert abs(full-1j*amp) < 5e-12
    g0 = round(m/4)
    for u in range(-3, 4):
        for v in range(-3, 4):
            h, g = ((u+v)*half) % m, (g0+(u-v)*half) % m
            for x in range(m):
                p, q = (x+g0+u) % m, (x-g0+v) % m
                assert p == (x+h+g) % m and q == (x+h-g) % m
                assert abs(z[p]*z[q]-exp(4j*s*cos(angles[g])*cos(angles[(x+h)%m]))) < 1e-12
                for sign in (1, -1):
                    j = 1+m//3
                    carrier = j*(p+sign*q)
                    assert (carrier-2*j*(x+h if sign == 1 else g)) % m == 0
    print("PASS numerical row comparisons and cyclic shift centers for M =", m)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    margins()
    for m in (7, 9, 11, 15, 21, 47, 65):
        identities(m)
    angles = (pi/12, 3*pi/4, 7*pi/12)
    assert max(abs(sum(cos(j*y) for y in angles)) for j in (1, 2, 4, 6)) < 1e-13
    print("PASS numerical check of simultaneous zeros")
