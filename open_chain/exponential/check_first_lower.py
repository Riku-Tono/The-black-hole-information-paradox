"""Rational inequalities in first_lower_ja.md and refocusing_ja.md (Python 3)."""
from fractions import Fraction as F


def exp_lower(x, n=36):
    """Taylor polynomial for exp(x), x > 0."""
    assert x > 0
    term = total = F(1)
    for i in range(1, n + 1):
        term *= x / i
        total += term
    return total


def exp_upper(x, n=36):
    """Bound the positive Taylor tail by a geometric progression."""
    assert 0 < x < n + 2
    prev = exp_lower(x, n)
    return prev + (exp_lower(x, n + 1) - prev) / (1 - x / (n + 2))


def atan_partial(x, n):
    return sum((-1)**j * x**(2*j + 1) / (2*j + 1) for j in range(n))


def check_onset():
    A, B = F(".192"), F(".161")
    H, G, P = F("1.182"), F("1.249"), F("1.538")
    R, L, C = F("3.18"), F(".341"), F(".115")
    d, Z = 1 - A - B, G - H
    assert 1 < H < 1/(1-B) < 1/(1-A) < G < P < 1/d
    assert Z/G < F(1, 6) and 0 < L < F(1, 2) and R > 2
    I = (B*(G**2-H**2) - (1-(1-B)*H)**2/(1-B) - ((1-A)*G-1)**2/(1-A))/2
    D0 = (1-d*P)**2/(2*d)
    D1 = A*F(3, 8)*P**2/exp_lower(2*R-F(1, 2))
    D2 = B*(Z**2/2 + H*Z/exp_lower(L))
    den = 2*R*P**2*L*H*Z
    assert I > F(".01301823") and D0 < F(".00001867")
    assert D1 < F(".00048561") and D2 < F(".00942754")
    assert den < F(".406272")
    b = (I-D0-D1-D2)/den
    assert b > F(".00759")
    Q = 1/exp_lower(F(".00759")/C**2)
    assert Q < F(".5634")
    # Machin's identity and the alternating arctangent series.
    pi_lo = 16*atan_partial(F(1, 5), 8) - 4*atan_partial(F(1, 239), 3)
    assert pi_lo > F("3.14159")
    root_hi = F("2.23607")
    assert root_hi**2 > 5 and exp_lower(F("1.444")) > 2 + root_hi
    W = (root_hi + F("1.444")/2)/pi_lo
    assert W < F(".9416")
    edge, bulk = 2*Q**2, 2*W**2*Q
    assert edge < 1 and bulk < 1 and 2*F(".9416")**2*F(".5634") < 1
    print("Onset coefficient 23/200 verified. Rounded diagnostics:")
    print(f"  b lower = {float(b):.10f}, Q upper = {float(Q):.10f}")
    print(f"  squared amplitude upper limits: {float(edge):.10f}, {float(bulk):.10f}")


def check_refocusing():
    product = F(1)
    upper = ["1", "1.5", "1.875", "2.188", "2.407", "2.607", "2.770"]
    for p, limit in zip([3, 5, 7, 11, 13, 17, 19], upper):
        assert product <= F(limit) and exp_upper(F(limit)) < p
        product *= F(p, p-1)
    harmonic = sum(F(1, i) for i in range(1, 65))
    assert exp_upper(harmonic)/64 < F("1.8") and exp_upper(F(3)) < 23
    assert F("1.8")/2 * (1 + F(1, 9)) == 1
    numerators = [16393577, 129984, 690849, 22188120, 21611526, 10532503]
    assert sum(numerators) == 71546559
    assert F(13, 2)*F(1, 10**8) < F(49, 10**8)
    assert 3*F(4, 3)**4 < 2**4
    print("Refocusing: prime products, numerical margins and sign packing verified.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so that all inequalities are checked.")
    check_onset()
    check_refocusing()
