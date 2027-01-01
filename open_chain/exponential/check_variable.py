"""Rational comparisons for variable_ja.md. Standard library only."""
from fractions import Fraction as F

from check_first_lower import atan_partial, exp_lower


def verify():
    A, B = F(".192"), F(".161")
    H, G, P = F("1.182"), F("1.249"), F("1.538")
    R, L, theta = F("3.18"), F(".341"), F(".16")
    d, Z = 1 - A - B, G - H
    U = H + theta*Z
    assert 1 < H < 1/(1-B) < 1/(1-A) < G < P < 1/d
    assert H < U < G and 0 < L*H/U < L < F(1, 2)
    assert 1 - L*H/U > F(1, 2)  # exp(-L*H/U) > 1/2
    assert (8 - 1)/F(2) - F(1, 4) > R

    saving = (U*Z - theta**2*Z**2/2)*(1 - 1/exp_lower(L*H/U))
    I = (B*(G**2-H**2) - (1-(1-B)*H)**2/(1-B) - ((1-A)*G-1)**2/(1-A))/2
    D0 = (1-d*P)**2/(2*d)
    D1 = A*P**2/exp_lower(F(1, 2)+2*R)
    D2 = B*((G+H)*Z/2 - saving)
    b_lo = (I-D0-D1-D2)/(2*R*P**2*L*H*Z)
    b_star = F(".00762628")
    assert b_lo > b_star
    q_hi = 1/exp_lower(b_star/F(".11553")**2)
    assert q_hi < F(".564747") and 2*q_hi**2 < 1

    # Repeat the integral lower bound and compare the two sides directly.
    pi_lo = 16*atan_partial(F(1, 5), 8) - 4*atan_partial(F(1, 239), 3)
    pi_hi = 16*atan_partial(F(1, 5), 9) - 4*atan_partial(F(1, 239), 4)
    root_hi, log_hi = F("2.236068"), F("1.443636")
    assert 3 < pi_lo < pi_hi < 4
    assert root_hi**2 > 5 and exp_lower(log_hi) > 2 + root_hi
    w_hi = (root_hi + log_hi/2)/pi_lo
    c, a = F("1.1"), F(".42")
    assert c*(1-a**2/2) > 1
    clip_lo = 2/pi_hi*((c-1)**2*a - c*(c-1)*a**3/3 + c**2*a**5/20)
    q_required = c/w_hi - c**2/2 + clip_lo
    assert q_required > F(".564758") > q_hi
    print("Verified the onset coefficient 0.11553. Rounded diagnostics:")
    print(f"D1 upper {float(D1):.12f}, D2 upper {float(D2):.12f}")
    print(f"b lower {float(b_lo):.12f}, Q upper {float(q_hi):.12f}")
    print(f"Required Q lower {float(q_required):.12f}; incompatible.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so that all inequalities are checked.")
    verify()
