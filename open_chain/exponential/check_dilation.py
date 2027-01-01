"""Rational checks for dilation_ja.md. Requires only the standard library."""
from fractions import Fraction as F

from check_first_lower import atan_partial, exp_lower


def verify():
    A0, B0 = F(".12075"), F(".10178")
    scale = 1 + A0 + B0
    mesh = list(map(F, (".99999", "1.00004", "1.0002", "1.001", "1.005",
                        "1.02", "1.08", "1.22254")))
    assert mesh[0] < 1 < scale < mesh[-1]
    R, L, theta = F("3.427"), F(".31169"), F(".14742")
    assert (9 - 1)/F(2) - F(1, 4) > R
    b_min = F(".003612")
    print("Lower bounds on the scaled saving (rounded diagnostics):")
    for lo, hi in zip(mesh, mesh[1:]):
        A, B = A0/hi, B0/hi
        d = 1 - A - B
        H = 1/(1-B) - F(".00481")/hi
        G = 1/(1-A) + F(".00507")/hi
        P = 1/d - F(".002006")/hi
        Z, U = G-H, H+theta*(G-H)
        assert 0 < B < A and 1 < H < 1/(1-B) < 1/(1-A) < G < P < 1/d
        assert 0 < theta < 1 and 0 < L*H/U < L < F(1, 2)
        assert (A+B)*hi == scale-1
        S = (U*Z-theta**2*Z**2/2)*(1-1/exp_lower(L*H/U))
        # I-D2 = B*S - the two triangular losses.
        loss = ((1-(1-B)*H)**2/(1-B)+((1-A)*G-1)**2/(1-A))/2
        D0 = (1-d*P)**2/(2*d)
        D1 = A*P**2/exp_lower(F(1, 2)+2*R)
        scaled = (lo/scale)**3 * (B*S-loss-D0-D1)/(2*R*P**2*L*H*Z)
        print(f"  {float(lo):.5f} to {float(hi):.5f}  {float(scaled):.11f}")
        assert scaled > b_min

    C = F(".14128")
    Q = 1/exp_lower(F(".00762628")/C**2)
    Qd = 1/exp_lower(b_min/C**2)
    assert 2*Q**2 < 1
    pi_lo = 16*atan_partial(F(1, 5), 8) - 4*atan_partial(F(1, 239), 3)
    pi_hi = 16*atan_partial(F(1, 5), 9) - 4*atan_partial(F(1, 239), 4)
    assert 3 < pi_lo < pi_hi < 4
    root_hi, log_hi = F("2.236068"), F("1.443636")
    assert root_hi**2 > 5 and exp_lower(log_hi) > 2+root_hi
    w_hi = (root_hi+log_hi/2)/pi_lo
    a, y, r = F(".047"), F(".05"), F(".999")
    assert 1-y**2/6 > r and r*y > a
    F_hi = 2/pi_lo - a + a*a/(r*pi_lo)
    G_hi = a*a - 4*a**3/(3*pi_hi)
    rem = F(".99999")/(2*w_hi) - Qd*F_hi
    assert rem > 0 and rem**2 > Q*G_hi > 0
    print("Verified onset coefficient 0.14128; amplitude upper bound < 0.99999.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to keep assertions enabled.")
    verify()
