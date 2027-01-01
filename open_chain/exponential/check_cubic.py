"""Rational margins and finite Fourier identity checks for cubic_ja.md."""
from cmath import exp
from fractions import Fraction as F
from itertools import product
from math import pi

from check_synthesis import first_row


def check_margins():
    four, three = F(".74"), F(".994")
    assert F(".964")**8 > four and F(".999")**6 > three
    for v, c in [(F(".35"), F(".964")), (F(".05"), F(".999"))]:
        assert 1-v*v/4 >= c and v/2-v*v/2 > 0
    rt2, rt10 = F("1.415"), F("3.163")
    assert rt2**2 > 2 and rt10**2 > 10
    assert rt10 * (1-four) + 1 < 2
    assert 1 + F(".6")*four + rt2*(1-four) < 2
    assert rt2 < 2
    table = [
        (".994", ".9955", "2.589", "1.00356", "1.99913"),
        (".9955", ".9972", "2.592", "1.00424", "1.99935"),
        (".9972", "1", "2.600", "1.00366", "1.99627"),
    ]
    covered = three
    for line in table:
        lo, hi, s, lower, upper = map(F, line)
        assert lo == covered and lo < hi and 0 < s <= F("2.6")
        covered = hi
        u, rem = first_row(s, 36)
        v = [a-b for a, b in zip([0]+u, u[1:]+[0, 0])]
        u.extend([F(0)]*3)
        v.extend([F(0)]*2)
        assert len(u) == len(v)
        assert max(abs(x) for x in u)+rem < F(".615")
        assert max(abs(2*x-y) for x, y in zip(u, v))+4*rem < F("1.401")
        pair = max(abs(x)+abs(2*y-v[j]) for i, x in enumerate(u)
                   for j, y in enumerate(u) if i != j)+5*rem
        assert hi*pair < upper < 2
        assert lo*(u[2]-v[2]-3*rem) > lower >= F("1.00356")
    assert covered == 1
    assert max(rt2*(1-three)+F("1.401"), F(".615")+rt10*(1-three),
               (rt2+rt10)*(1-three)) < F("1.42")
    assert 4*F("1.58")*F("2.6")/5000 < F(".00356")
    print("PASS rational bounds for all near and far column cases")


def check_identity(m):
    """Both sides of the paired second moment in section 2, all k."""
    g = range(m)
    root = [exp(2j*pi*a/m) for a in g]

    def transform(seq):
        return [sum(seq[x]*root[(-k*x) % m] for x in g)/m for k in g]

    factors = [[root[(x**(i+1)+i*x) % m] - (i+1)/4 for x in g]
               for i in range(3)]
    for count in (1, 2, 3):
        fs = factors[:count]
        lhs = [0.0]*m
        for shifts in product(g, repeat=count):
            arr = [1.0]*m
            for f, s in zip(fs, shifts):
                for x in g:
                    arr[x] *= f[(x+s) % m]*f[(x-s) % m]
            for k, a in enumerate(transform(arr)):
                lhs[k] += abs(a)**2 / m**count
        corr, bound = [], 0.0
        for h in g:
            diffs = [transform([f[(x+h) % m]*f[x].conjugate() for x in g])
                     for f in fs]
            total = 0j
            for head in product(g, repeat=count-1):
                freqs = head + ((-sum(head)) % m,)
                value = 1.0
                for spec, xi in zip(diffs, freqs):
                    value *= spec[xi]**2
                total += value
                bound += abs(value)/m
            corr.append(total)
        rhs = transform(corr)
        assert max(abs(x-y) for x, y in zip(lhs, rhs)) < 1e-10
        assert max(lhs) <= bound + 1e-10
    print(f"PASS paired Fourier identity, M={m}, one to three pairs, every k")


def check_kernel():
    """Exact orthogonality from the integer frequencies of each cosine."""
    for m in range(7, 106, 2):
        for n in range(3, m-2):
            for p in (1, 2):
                coeff = [0]*m
                for sign in (1, -1):
                    coeff[sign*(n-p) % m] += 1
                    coeff[sign*(n+p) % m] -= 1
                assert sum(x*x for x in coeff) == 4  # kernel scaled by 2
    print("PASS row kernel norms for odd M from 7 through 105")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    check_margins()
    check_kernel()
    for modulus in (5, 7, 9):
        check_identity(modulus)
