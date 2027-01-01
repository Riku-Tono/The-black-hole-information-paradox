"""Rational comparisons in minor_numeric_ja.md."""
from fractions import Fraction as F

from check_first_lower import exp_lower, exp_upper


def verify():
    x_lo, x_hi = F(".561621"), F(".561622")
    assert 4*(1-x_lo) > exp_upper(x_lo)
    assert 4*(1-x_hi) < exp_lower(x_hi)
    a_hi = 4/x_lo
    b_lo, b_hi = 1/exp_upper(x_hi), 1/exp_lower(x_lo)
    assert F(".570") < b_lo < b_hi < F(".571")
    delta = F(".00022")
    assert F(".045")*a_hi < F(".322")
    assert F(".045")*a_hi - (b_lo - F(1, 4)) < delta
    assert F(".75")**2 < b_lo

    v, u = F(".65"), F(".23")
    p3 = 1-(1+v+v**2/2)/exp_lower(v)
    assert (3*u - F(".571"))**2/(6*u)*p3 > delta
    assert 1/(F(1, 4)-u) == 50
    for cutoff in (F(".14"), F(".023")):
        kappa = 2*u - F(1, 4) - v/4
        assert 0 < kappa < u
        assert delta*(50+2*(F(".571")+kappa)/kappa**2) < cutoff
        v = cutoff

    rho = F(".04")
    assert 1+1/(4*F(".32")) < F("1.8")
    assert 1+1/(4*rho) == F("7.25")
    assert F(".45")-F("1.8")*v > 0
    assert (F(".45")-F("1.8")*v)**2 > F("7.25")*v
    assert F(1, 4)+F(".322")*F(".45") < F(".63")**2
    assert rho*F(".322") < F(".12")**2
    assert F(".63")+F(".12") == F(".75")
    print("PASS: strict rational comparisons for liminf (log t) epsilon^2 >= 0.045.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so that all inequalities are checked.")
    verify()
