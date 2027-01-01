"""Certified gains for the seven-spin open chain. Run with python -B certificate.py.

Taylor polynomials, matrix squaring, maxima and outward bounds use integers
and fractions only. No other files, numerical solvers or packages are needed.
"""
from fractions import Fraction as F
from math import factorial
from typing import NamedTuple

Q = 1 << 384
ORDER = 80
PRIMARY = F("9772221.264")
REMOTE = F("382213647881978641499461105149142320102481.340128")


def nearest(num, den):
    return (2*num + den) // (2*den)


def first_rows(n, t):
    """Return dyadic approximations to two rows of exp(t K) and a norm error."""
    d = 2*n
    scale = max(0, (4*abs(t.numerator)//t.denominator).bit_length())
    step = t / (1 << scale)
    p, q = step.numerator, step.denominator
    assert n >= 2 and 2*abs(step) <= F(1, 2)
    # Horner recursion for the degree ORDER Taylor polynomial. K has its
    # upper diagonal +1, lower diagonal -1. M is scaled by denominator den.
    den = 1
    M = [[int(i == j) for j in range(d)] for i in range(d)]
    padding = [0]*d
    for k in range(ORDER, 0, -1):
        den *= q*k
        rows = [padding, *M, padding]
        M = [[p*(rows[i+2][j] - rows[i][j]) + (den if i == j else 0)
              for j in range(d)] for i in range(d)]
    M = [[nearest(Q*x, den) for x in row] for row in M]
    rounding = F(d, 2*Q)
    err = (2*abs(step))**(ORDER+1) / factorial(ORDER+1) + rounding
    for _ in range(scale):
        assert err <= 1
        columns = list(zip(*M))
        M = [[nearest(sum(x*y for x, y in zip(row, col)), Q) for col in columns]
             for row in M]
        err = 3*err + rounding
    assert err < F(1, 10**40)
    u, v = [[F(x, Q) for x in row] for row in M[:2]]
    assert u[-2] == v[-1] and u[1] == -v[0]
    return u, v, err


class Scores(NamedTuple):
    fixed: F
    adaptive: F
    witness: F
    error: F
    pair: tuple
    terms: tuple


def evaluate(t):
    u, v, err = first_rows(7, t)
    a, b, c = u[-2], u[-1], v[-2]
    D = a*a-b*c
    x = [a*r-b*s for r, s in zip(u[:-2], v[:-2])]
    y = [c*r-a*s for r, s in zip(u[:-2], v[:-2])]
    pair = max(abs(x[j])+abs(y[k]) for j in range(len(x)) for k in range(len(y)) if j != k)
    fixed_terms = (2*abs(a)+D, abs(b-c)+D, abs(b+c)-D, pair)
    h = max(fixed_terms)
    candidates = [((max(abs(p+r), abs(q+s)) + max(abs(p-r), abs(q-s)))/2, i, j)
                  for i, (p, q) in enumerate(((a, c), (b, a)), 1)
                  for j, (r, s) in enumerate(zip(x, y))]
    B, i, j = max(candidates)
    # A second evaluation using the two separable maxima.
    reduced = max((max(abs(a+s*c), abs(b+s*a)) +
                   max(abs(r-s*z) for r, z in zip(x, y)))/2 for s in (-1, 1))
    assert max(h, B) == max(h, reduced)
    # L1 V5 chooses +Y or -Z, with the signs then multiplied by the L1 outcome.
    W = (a+x[5]-c+y[5])/2
    if t == PRIMARY:
        # Strict gaps in the unscaled 4F-1 scores and in both branches.
        other = max(val for val, k, l in candidates if (k, l) != (1, 5))
        assert W-max(h, other) > 24*err
        assert (a+x[5])-abs(c+y[5]) > 24*err
        assert (y[5]-c)-abs(a-x[5]) > 24*err
    # Each minor errs by at most 6*err, and each fidelity by at most 3*err.
    return Scores((1+h)/4, (1+max(h, B))/4, (1+W)/4, 3*err, (i, j),
                  (a, b, c, D, x[5], y[5], *fixed_terms))


def decimal(integer, places):
    s = str(abs(integer)).zfill(places+1)
    return ("-" if integer < 0 else "") + s[:-places] + "." + s[-places:]


def lower(x, places=16):
    return decimal((x*10**places)//1, places)


def upper(x, places=16):
    return decimal(-((-x*10**places)//1), places)


def enclose(x, error):
    return "[" + lower(x-error) + ", " + upper(x+error) + "]"


def pi_bounds():
    """Machin's identity, bounding both arctangents by adjacent partial sums."""
    def atan_bounds(q):
        terms = [F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(49)]
        return sum(terms[:-1]), sum(terms)

    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    return 16*a-4*d, 16*b-4*c


def check_recurrence():
    """Isolate all four roots of the algebraic equation used in the proof."""
    def poly(x):
        return x**4+x**3-4*x**2-4*x+1

    for i in (-1828, -1339, 209, 1956):
        lo, hi = F(i, 1000), F(i+1, 1000)
        assert poly(lo)*poly(hi) < 0
        if i == 1956:
            assert lo*lo+lo-1 > 4
        else:
            # x^2+x-1 is monotone on each of these three intervals.
            assert (2*lo+1)*(2*hi+1) > 0
            assert max(abs(x*x+x-1) for x in (lo, hi)) < F(3, 4)
    # 4 * 12*pi * (3/4)^60 using pi < 22/7
    pi_lo, pi_hi = pi_bounds()
    assert 3 < pi_lo < pi_hi < F(22, 7)
    # Locate the exact finite decimal REMOTE relative to PRIMARY + T_60.
    lo, hi = F("1.956"), F("1.957")
    assert poly(lo) < 0 < poly(hi)
    for _ in range(210):
        mid = (lo+hi)/2
        if poly(mid) < 0:
            lo = mid
        else:
            hi = mid
    shift_lo = 2*pi_lo*(lo*lo+lo-1)**60
    shift_hi = 2*pi_hi*(hi*hi+hi-1)**60
    dl = REMOTE-PRIMARY-shift_hi
    dh = REMOTE-PRIMARY-shift_lo
    assert 0 < dl <= dh < F("0.000000104")
    print("remote time minus primary and T_60:", lower(dl), upper(dh))
    loss = 48*F(22, 7)*F(3, 4)**60
    print("recurrence loss for p >= 60 <=", upper(loss))
    return loss


def certify():
    for label in ("3559893.38397", "4944192.42805", "5651804.66261",
                  "6232745.86996", "8180615.68441", "9772221.26355",
                  PRIMARY, REMOTE):
        t = F(label)
        s = evaluate(t)
        e = s.error
        print(f"t={t} best pair={s.pair}")
        print("  F", enclose(s.fixed, e))
        print("  A", enclose(s.adaptive, e))
        print("  gain", enclose(s.adaptive-s.fixed, 2*e))
        assert s.adaptive-s.fixed-2*e > F("0.000005")
        if t in (PRIMARY, REMOTE):
            print("  explicit protocol", enclose(s.witness, e))
            threshold = F("0.00004002") if t == PRIMARY else F("0.00003998")
            assert s.witness-s.fixed-2*e > threshold
        if t == PRIMARY:
            assert s.pair == (1, 5) and s.witness == s.adaptive
            for name, value in zip(("a", "b", "c", "D", "x5", "y5", "h1", "h2", "h3", "h4"), s.terms):
                print(f"  {name}", enclose(value, 4*e))

    # For each fixed Clifford C, |(F_T-F_C)''| <= 4 ||H||^2 <= 169.
    step = F("0.0005")
    bounds = []
    for i in range(-2, 3):
        s = evaluate(PRIMARY + step*i)
        bounds.append(s.witness - s.fixed - 2*s.error)
    floor = min(bounds) - 169*step**2/8
    assert floor > F("0.00001251")
    print("N=7, [9772221.263, 9772221.265], 5 nodes")
    print("  min node lower bound", lower(min(bounds)))
    print("  continuous lower bound", lower(floor))
    repeated = floor - check_recurrence()
    assert repeated > F("0.00000769")
    print("  translated intervals lower bound", lower(repeated))
    print("PASS")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    certify()
