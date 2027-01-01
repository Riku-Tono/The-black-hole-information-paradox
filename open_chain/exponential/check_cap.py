"""Rational bounds for cap_ja.md, with no floating-point decisions."""
from fractions import Fraction as F
from check_first_lower import exp_lower, exp_upper


def verify():
    xl, xr = F(".561621"), F(".561622")
    assert 4*(1-xl) > exp_upper(xl)
    assert 4*(1-xr) < exp_lower(xr)
    bl, bu = 1/exp_upper(xr), 1/exp_lower(xl)
    assert F(".570") < bl < bu < F(".571")
    cap, u, delta = F(".0458"), F(".2267"), F(".00593")
    big = 4*cap/xl
    assert big < F(".327") and big/u < F("1.5")
    assert big - bl + F(1, 4) < delta
    assert 1+F(".25")/F(".32") < F("1.79")
    # 2V/(V+sqrt(b)) < 1.004 with V^2 < .577 and b > .570.
    assert F(".996")**2 * F(".577") < F("1.004")**2 * F(".570")
    assert (1-F(".863"))**2 * F(".32") > F("1.004")*delta
    feasible = 0
    for i in range(750):
        lo, hi = F(i, 500), F(i+1, 500)
        mass = F(1)
        num = den = F(0)
        for n in range(2, 11):
            if n > 2:
                mass *= lo/n
            y = max(n*u - (1+hi)/4, F(0))
            num += mass*y*y/(2*(F(".571")+2*y/3))
            den += mass*(n-1)
        c = min(F(".25")-u, num/den)
        assert c > 0
        prob = delta/c-lo
        if prob < 0:
            continue
        feasible += 1
        gap = F(".856")-F("1.79")*hi
        assert gap > 0 and gap**2 > F("2.79")*prob, (i, prob)
    assert F(".214009")**2 < cap
    print(f"PASS all 750 intervals ({feasible} retained), weighted trace < .856 vs > .863")
    print("PASS lower bound .0458 for liminf (log t)*epsilon^2")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    verify()
