"""Continuous first-onset certification at N=5,...,10. Python >=3.10 + C++17."""
import sys
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
from math import log

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "waiting"))
import cover
import verify as onset

SIZES = tuple(range(5, 11))
START = {**onset.START, 9: "108011.37166615728873129198",
         10: "1539428.44435930430900171839"}


def scores(n, t):
    """Separate all signed pair competitors, including when a pair wins."""
    data = cover.matrix(n, t, 26)
    for _ in range(26):
        data = cover.square(*data)
    mat, err, q = data
    assert 32*err < onset.TINY
    u, v = mat[:2]
    a, b, c = u[-2], u[-1], v[-2]
    det = a*a-b*c
    x = [a*p-b*r for p, r in zip(u[:-2], v[:-2])]
    y = [c*p-a*r for p, r in zip(u[:-2], v[:-2])]
    signs = (-1, 1)
    fixed = [(sgn*val*q+offset, (name, sgn)) for sgn in signs
             for val, offset, name in ((2*a, det, "2a"), (b-c, det, "b-c"), (b+c, -det, "b+c"))]
    fixed.extend((s*x[j]+r*y[k], ("pair", j, k, s, r))
                 for j, k in product(range(len(x)), repeat=2) if j != k
                 for s, r in product(signs, repeat=2))
    mixed = [(xi*l*q+eta*(p-s*r), (i, j, s, xi, eta))
             for s, xi, eta in product(signs, repeat=3)
             for i, l in enumerate((a+s*c, b+s*a), 1)
             for j, (p, r) in enumerate(zip(x, y))]
    fixed.sort(reverse=True)
    mixed.sort(reverse=True)
    h, fc = fixed[0]
    g, gc = mixed[0]
    gap = min(h-fixed[1][0], g-mixed[1][0])
    return F(g-2*h, q*q), F(gap, q*q), fc, gc


def early_times(n):
    """For N=9,10 bound the parity imbalance for 1 <= t <= 2."""
    for i in range(17):
        data = cover.matrix(n, F(16+i, 8), 4)
        for _ in range(4):
            data = cover.square(*data)
        matrix, err, unit = data
        assert F(abs(matrix[0][0]), unit) + err < F(3, 16)


def first_cells():
    """Use the earlier interval checker with two extra template instantiations."""
    assert (cover.LOW, cover.HIGH, cover.Q) == (-30, 22, 1 << 58)
    assert max(SIZES) == 10
    d = 2 * max(SIZES)
    q = cover.Q
    bound = F(5)
    for _ in range(cover.HIGH - cover.LOW):
        bound = bound * (1 + F(d, q)) + d + 5
    assert bound < 1400 and 21*q*q < 2**127
    old = cover.SOURCE
    old_sizes = cover.SIZES
    source = old.read_text(encoding="utf-8")
    for n in (9, 10):
        early_times(n)
    for before, after in (
        ("l.u[i]=power[-bottom]", "l.u[i]=power[(D>=18)-bottom]"),
        ("for(int p=0;p<top;p++)", "for(int p=(D>=18);p<top;p++)")
    ):
        assert source.count(before) == 1
        source = source.replace(before, after)
    marker = 'else if(n==8) Run<16>().run();'
    assert source.count(marker) == 1
    extra = "".join(f"\n        else if(n=={n}) Run<{2*n}>().run();" for n in (9, 10))
    with TemporaryDirectory(prefix="onset_source_") as tmp:
        path = Path(tmp) / "extended.cpp"
        path.write_text(source.replace(marker, marker + extra), encoding="utf-8")
        cover.SOURCE, cover.SIZES = path, SIZES
        try:
            return cover.cover()
        finally:
            cover.SOURCE, cover.SIZES = old, old_sizes


def transition(n, left):
    t = F(START[n])
    w, err = onset.WIDTH, onset.TINY
    radius = F(1, 10**8)
    assert t-radius < left < t < t+w < left+F(1, 1 << -cover.LOW) < t+radius
    value, gap, fixed, mixed = scores(n, t)
    end = scores(n, t+w)[0]
    assert gap-2*err > 16*radius
    assert value < -err and end > err
    slope = (end-value-2*err)/w-64*radius
    assert slope > F(1, 100)
    # Floats below are for display only.
    print(f"N={n}  left={START[n]} width=1e-20  fixed={fixed} mixed={mixed}")
    print(f"  G-2h: {float(value):.6g}, {float(end):.6g}   slope > {int(1000*slope)/1000:g}")
    print(f"  log(tau)={log(t):.6f}  log(tau)/N={log(t)/n:.6f}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    cells = first_cells()
    for n in SIZES:
        transition(n, cells[n])
    print("PASS: all six first onsets enclosed")
