"""Exact certificate for four symbolic Taylor expansions in sharper_ja.md."""
from collections import defaultdict
from fractions import Fraction as F
from math import factorial, gcd
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "all_lengths"))
from certificate import scores

DEN, DEG = 10**8, 16


def check(n, k):
    m = 2*n+1
    assert k % 2 == 0 and k >= 200 and m > 200*k
    sign = 1 if n % 2 else -1
    weights = {n: -16393577, 1: sign*129984, 2: sign*690849,
               k: 22188120, k+1: 21611526, (n+1)//2: 10532503}
    shifts = {m-2*j: x for j, x in weights.items()}
    assert len(shifts) == 6 and all(gcd(r, m) == 1 for r in shifts)
    norm = F(2*sum(map(abs, shifts.values())), DEN)
    assert norm < F(3, 2)
    error = norm**(DEG+1) / factorial(DEG+1)
    assert error < F(1, 10**11)

    def taylor(start):
        # The sine with index a initially contributes i^(start-1) sin(a q).
        paths = {start: 1}
        denominator = factorial(DEG)*DEN**DEG
        mult = denominator
        result = defaultdict(int)
        for degree in range(DEG+1):
            for a, value in paths.items():
                j = a % (2*m)
                if j == 0 or j == m:
                    continue
                fold = 1 if j < m else -1
                if fold < 0:
                    j = 2*m-j
                assert (a-j) % 2 == 0
                result[j-1] += fold * (1 if (a-j)%4 == 0 else -1) * value * mult
            if degree == DEG:
                break
            nxt = defaultdict(int)
            for a, value in paths.items():
                for r, weight in shifts.items():
                    # i^r sin((a-r)q) = -i^(-r) sin((a-r)q), since r is odd.
                    nxt[a+r] += value*weight
                    nxt[a-r] -= value*weight
            paths = nxt
            mult, remainder = divmod(mult, (degree+1)*DEN)
            assert not remainder
        assert mult == 1
        return {j: F(x, denominator) for j, x in result.items() if x}

    u, v = taylor(1), taylor(2)
    assert u[1] == -v[0] and u[m-3] == v[m-2]
    for scale in (F(1), F(99, 100)):
        p, q = [{j: scale*x for j, x in row.items()} for row in (u, v)]
        fixed, witness = scores(n, p, q, 1, 1, 1, sign, sign)
        lower = (witness-max(fixed))/4 - 6*error
        assert lower > (F(54, 10**7) if scale == 1 else F(5, 10**7))
        print(f"N mod 4 = {n%4}, N={n}, k={k}, scale={scale}: "
              f"score difference / 4 > {lower*10**10//1} x 10^-10")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    for residue in range(4):
        length = next(n for n in range(24000+residue, 25000, 4)
                      if gcd(200*201, 2*n+1) == 1)
        check(length, 200)
    print("PASS: four residue classes")
