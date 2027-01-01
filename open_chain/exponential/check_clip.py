"""Exact rational checks for clip_ja.md. Requires only the standard library."""
from fractions import Fraction as F

from check_first_lower import atan_partial, exp_lower
from check_coarse import Q, check_pi, sinpi


def two_moments(q_hi, pi_hi):
    check_pi()
    q = F(".75147")
    assert q_hi < q**2
    a, b = F(".05511"), F(".000111")
    assert 2+4*pi_hi**2*(a+81*b) < 5

    def lower(i):
        j = (256+i) % 1024
        if j <= 512:
            return F(sinpi(j, 512)[0], Q)
        return -F(sinpi(j-512, 512)[1], Q)

    grid_min = min(F(i, 1024)**2+a*(lower(i)-q)+b*(lower(9*i)-q)
                   for i in range(513))
    assert grid_min-F(5, 8*1024**2) > F(".11477")**2


def verify():
    # Reuse the exact parameter choices, retaining the unrounded bound for b.
    A, B = F(".192"), F(".161")
    H, G, P = F("1.182"), F("1.249"), F("1.538")
    R, L = F("3.18"), F(".341")
    d, Z = 1 - A - B, G - H
    assert 1 < H < 1/(1-B) < 1/(1-A) < G < P < 1/d
    assert Z/G < F(1, 6) and 0 < L < F(1, 2) and R > 2
    I = (B*(G**2-H**2) - (1-(1-B)*H)**2/(1-B) - ((1-A)*G-1)**2/(1-A))/2
    D0 = (1-d*P)**2/(2*d)
    D1 = A*F(3, 8)*P**2/exp_lower(2*R-F(1, 2))
    D2 = B*(Z**2/2 + H*Z/exp_lower(L))
    b_lo = (I-D0-D1-D2)/(2*R*P**2*L*H*Z)
    b0 = F(".00759699")
    assert b_lo > b0
    q_hi = 1/exp_lower(b0/F(".1153")**2)
    assert q_hi < F(".564703") and 2*q_hi**2 < 1

    # Machin's identity and alternating series.
    pi_lo = 16*atan_partial(F(1, 5), 8) - 4*atan_partial(F(1, 239), 3)
    pi_hi = 16*atan_partial(F(1, 5), 9) - 4*atan_partial(F(1, 239), 4)
    assert F("3.14159") < pi_lo < pi_hi < F("3.14160")
    root_hi, log_hi = F("2.236068"), F("1.443636")
    assert root_hi**2 > 5 and exp_lower(log_hi) > 2 + root_hi
    w_hi = (root_hi + log_hi/2)/pi_lo
    assert w_hi < F(".94153")

    c, a = F("1.1"), F(".42")
    assert c*(1-a**2/2) > 1
    clip_lo = 2/pi_hi*((c-1)**2*a - c*(c-1)*a**3/3 + c**2*a**5/20)
    assert clip_lo > F(".0014477")
    q_required = c/w_hi - c**2/2 + clip_lo
    assert q_required > F(".564758") > q_hi

    # arccos(sqrt(Q_0))/(2 pi) > .11467, using the alternating cosine series.
    x = 2*pi_hi*F(".11467")
    cos_lo = 1-x**2/2+x**4/24-x**6/720
    assert 0 < x < 1 and cos_lo > 0 and cos_lo**2 > q_hi
    print("Verified rational bounds in clip_ja.md. Rounded diagnostics:")
    print(f"b >= {float(b_lo):.11f}, Q_0 <= {float(q_hi):.9f}")
    print(f"W <= {float(w_hi):.9f}, clip >= {float(clip_lo):.9f}")
    print(f"Required Q_0 >= {float(q_required):.9f}; incompatible.")
    two_moments(q_hi, pi_hi)
    print("RMS lower limit at log t <= 0.1153 (log M)^(3/2) exceeds 0.11477.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so that all inequalities are checked.")
    verify()
