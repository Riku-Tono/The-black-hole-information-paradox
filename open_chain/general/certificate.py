"""Integer certificate for positive endpoint gains. Only Python's standard library.

No angles, floating-point arithmetic, or dense stabilizer solver are needed.
All bounds in the output are rounded outwards.
"""
from fractions import Fraction as F
from math import factorial
from typing import NamedTuple

Q = 1 << 160
SCALE = 22
ORDER = 40
PRIMARY = F("274631.2211")


def nearest(num, den):
    return (2*num + den) // (2*den)


def first_rows(n, t):
    """Return dyadic approximations to two rows of exp(t K) and a norm error."""
    d = 2*n
    step = t / (1 << SCALE)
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
    for _ in range(SCALE):
        assert err <= 1
        columns = list(zip(*M))
        M = [[nearest(sum(x*y for x, y in zip(row, col)), Q) for col in columns]
             for row in M]
        err = 3*err + rounding
    assert err < F(1, 10**35)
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


def evaluate(n, t):
    u, v, err = first_rows(n, t)
    a, b, c = u[-2], u[-1], v[-2]
    D = a*a-b*c
    x = [a*r-b*s for r, s in zip(u[:-2], v[:-2])]
    y = [c*r-a*s for r, s in zip(u[:-2], v[:-2])]
    pair = max(abs(x[j])+abs(y[k]) for j in range(len(x)) for k in range(len(y)) if j != k)
    fixed_terms = (2*abs(a)+D, abs(b-c)+D, abs(b+c)-D, pair)
    h = max(fixed_terms)
    B, i, j = max(((max(abs(p+r), abs(q+s)) + max(abs(p-r), abs(q-s)))/2, i, j)
                  for i, (p, q) in enumerate(((a, c), (b, a)), 1)
                  for j, (r, s) in enumerate(zip(x, y)))
    # A second evaluation using the two separable maxima.
    reduced = max((max(abs(a+s*c), abs(b+s*a)) +
                   max(abs(r-s*z) for r, z in zip(x, y)))/2 for s in (-1, 1))
    assert max(h, B) == max(h, reduced)
    # A fixed two-step protocol. Outcome of L1 V1 chooses +Y or -Z.
    W = (a+x[1]-c+y[1])/2
    # Each minor errs by at most 6*err, and each fidelity by at most 3*err.
    return Scores((1+h)/4, (1+max(h, B))/4, (1+W)/4, 3*err, (i, j),
                  (a, b, c, D, x[1], y[1], *fixed_terms))


def decimal(integer, places):
    s = str(abs(integer)).zfill(places+1)
    return ("-" if integer < 0 else "") + s[:-places] + "." + s[-places:]


def lower(x, places=16):
    return decimal((x*10**places)//1, places)


def upper(x, places=16):
    return decimal(-((-x*10**places)//1), places)


def enclose(x, error):
    return "[" + lower(x-error) + ", " + upper(x+error) + "]"


def certify():
    for n, t in [(5, PRIMARY), (6, F("10095.24276")), (8, F("52322.3085"))]:
        s = evaluate(n, t)
        e = s.error
        print(f"N={n} t={t} pair={s.pair}")
        print("  F", enclose(s.fixed, e))
        print("  A", enclose(s.adaptive, e))
        print("  gain", enclose(s.adaptive-s.fixed, 2*e))
        assert s.adaptive-s.fixed-2*e > F("0.00001")
        if n == 5:
            assert s.witness == s.adaptive and s.pair == (1, 1)
            assert s.witness-s.fixed-2*e > F("0.00017742")
            for name, value in zip(("a", "b", "c", "D", "x1", "y1", "h1", "h2", "h3", "h4"), s.terms):
                print(f"  {name}", enclose(value, 4*e))

    # For every fixed competitor C, the second derivative of F_W-F_C
    # is bounded in absolute value by 4*||H||^2 <= 81.
    start, step = F("274631.22"), F("0.0005")
    bounds = []
    for i in range(21):
        s = evaluate(5, start + step*i)
        bounds.append(s.witness - s.fixed - 2*s.error)
    floor = min(bounds) - 81*step**2/8
    assert start + 20*step == F("274631.23")
    assert floor > F("0.00000449")
    print("N=5, [274631.22, 274631.23], 21 nodes")
    print("  min node lower bound", lower(min(bounds)))
    print("  continuous lower bound", lower(floor))
    print("PASS")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    certify()
