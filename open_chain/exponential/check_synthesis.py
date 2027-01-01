"""Exact local comparisons and example error radii for synthesis_ja.md."""
from fractions import Fraction as F
from math import factorial

from check_coarse import check_pi, sinpi, PI


def first_row(s, n):
    """Taylor polynomial of the first row of the half-line propagator."""
    row = [F(1)]
    power = [F(1)]
    for k in range(1, n+1):
        old = [0] + power + [0, 0]
        power = [(old[j] - old[j+2])*s/k for j in range(len(power)+1)]
        row.append(F(0))
        row = [a+b for a, b in zip(row, power)]
    return row, (2*s)**(n+1)/factorial(n+1)


def check_three():
    """Bound both derivative ratios and the conditioning of the 2 by 2 system."""
    n = 10**6
    # For each of the three derivatives, the ratio of leading terms on
    # increasing the index by two is at most 7/(n-1)^2.
    step = F(7, (n-1)**2)
    tail = F(63, n-63)
    err = tail + (1+tail)*(2*step+step**2)
    assert err < F("1e-4")
    lo, hi = F(".999"), F("1.001")
    assert (1-err)/(1+err)*(1-F(1, n)) > lo
    assert (1+err)/(1-err) < hi
    assert lo**2-hi**2/2 > F(".49")
    s = F(13, 5)
    assert hi*(1+F(1, 4)+3*s/(2*n)) < 2
    small = F(".000011")
    assert 2*s/(F(".49")*n) < small
    assert F(".999")**6 > F(".994")
    assert F(".994")*F("1.0064")-1 > 4*small
    print("PASS: three observations, h1 >= 1000002, h2 >= 2*h1 (absolute values).")


def check():
    check_three()
    t = F(3, 5)
    assert 1 - t**2/2 + t**4/12 - t**6/144 + t - t**3/3 > F(50, 37)
    assert 1 - t**2 > t
    assert F(".964")**8 > F(".74")
    assert F(".976")**12 > F(".74")
    u, rem = first_row(F(13, 5), 36)
    v = [a-b for a, b in zip([0]+u, u[1:]+[0, 0])]
    u.append(F(0))
    u.extend([F(0), F(0)])
    v.extend([F(0), F(0)])
    pair = max(abs(x) + abs(2*y-v[j]) for i, x in enumerate(u)
               for j, y in enumerate(u) if i != j) + 5*rem
    m = u[2] - v[2] - 3*rem
    assert rem < F("1e-15")
    assert pair < F("1.997")
    assert m > F("1.0064")
    assert F(".994")*m > 1
    print("Rational bounds at s=13/5 (decimal diagnostics):")
    print(f"  pair <= {float(pair):.12f}, u2-v2 >= {float(m):.12f}")
    check_pi()
    # Move the central interval of length s to its midpoint.
    num, den = 982, 1000
    rad2 = (1-F(num, den)**3)/12
    mean_lo = F(num, den) - F(sinpi(num, den)[1], PI)
    assert mean_lo > F(".964")
    assert rad2 > F(".066")**2
    print(f"  m(.982) >= {float(mean_lo):.10f}, V(.982) = {float(rad2):.10f}")
    print("PASS: local tests, attenuation and coarse-error example.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    check()
