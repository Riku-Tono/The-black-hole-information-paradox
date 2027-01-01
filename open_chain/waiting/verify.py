"""Isolate the first strict advantage, including the transition on the final cell."""
from fractions import Fraction as F
from cover import cover, matrix, square, SIZES, LOW

# Endpoints of open enclosures of width 1e-20 (lower ends shown).
START = {
    5: "114174.18901066294988861913",
    6: "10095.24258803477843112332",
    7: "3559893.38359269081366060996",
    8: "52322.30406563975196897946",
}
WIDTH = F(1, 10**20)
TINY = F(1, 10**40)


def scores(n, t):
    """Exact rational centers of the two leading fixed and mixed candidates."""
    scale = 26
    data = matrix(n, t, scale)
    for _ in range(scale):
        data = square(*data)
    mat, error, unit = data
    assert 32*error < TINY
    u, v = [[F(x, unit) for x in row] for row in mat[:2]]
    a, b, c = u[-2], u[-1], v[-2]
    d = a*a-b*c
    x = [a*p-b*q for p, q in zip(u[:-2], v[:-2])]
    y = [c*p-a*q for p, q in zip(u[:-2], v[:-2])]
    fixed = [(2*a+d, "2a+D"), (-2*a+d, "-2a+D"), (b-c+d, "b-c+D"),
             (c-b+d, "c-b+D"), (b+c-d, "b+c-D"), (-b-c-d, "-b-c-D")]
    fixed.append((max(abs(p)+abs(q) for j, p in enumerate(x)
                      for k, q in enumerate(y) if j != k), "pair"))
    signs = (-1, 1)
    mixed = [(xi*l + eta*(p-s*q), (i, j, s, xi, eta))
             for s in signs for i, l in enumerate((a+s*c, b+s*a), 1)
             for j, (p, q) in enumerate(zip(x, y)) for xi in signs for eta in signs]
    fixed.sort(reverse=True)
    mixed.sort(reverse=True)
    h, fc = fixed[0]
    g, gc = mixed[0]
    assert fc != "pair"
    return g-2*h, min(h-fixed[1][0], g-mixed[1][0]), fc, gc


def transition(n, lower):
    t = F(START[n])
    assert t.denominator <= 10**20
    # One fixed and one mixed candidate stay strictly ahead of their own groups.
    radius = F(1, 10**8)
    assert t-radius <= lower < t < t+WIDTH < lower+F(1, 1 << -LOW)
    value, gap, fixed, mixed = scores(n, t)
    assert gap-2*TINY > 16*radius
    end = scores(n, t+WIDTH)[0]
    assert value < -TINY and end > TINY
    # Mean value theorem on the bracket, then the second derivative bound.
    slope = (end-value-2*TINY)/WIDTH - 64*radius
    assert slope > F(1, 10)
    end_ticks = (t+WIDTH)*10**20
    assert end_ticks.denominator == 1
    right = str(end_ticks.numerator)
    print(f"N={n}  {START[n]} < tau < {right[:-20]}.{right[-20:]}")
    print(f"  fixed={fixed} mixed=(i,j,s,xi,eta)={mixed} d(G-2h)/dt > 0.1")
    print(f"  value at lower, upper (display only): {float(value):.6g} {float(end):.6g}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    lower = cover()
    for n in SIZES:
        transition(n, lower[n])
    print("PASS: all four first onsets enclosed")
