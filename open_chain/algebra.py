"""Optional exact checks of signs and the small-angle proof in README_ja.md."""
import sympy as sp

# w = 2*cos(pi/9). All entries belong to Q[w]/(w^3-3*w-1).
w = sp.Symbol("w")


def reduce_cubic(x):
    return sp.rem(sp.expand(x), w**3 - 3*w - 1, w)


def cosine(n):
    """Twice the cosine of n*pi/9."""
    x, y = 2, w
    for _ in range(n):
        x, y = y, reduce_cubic(w*y-x)
    return x


def coefficient(k, j):
    return (-1)**(j//2)*(cosine(k*j)-cosine(k*(j+2)))/9


def inverse():
    M = sp.Matrix([[coefficient(k, 1), coefficient(k, 7),
                    coefficient(k, 5)-coefficient(k, 7)] for k in range(1, 5)]).T
    R = sp.Matrix([[1, 0, 1], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
    i, j, k = cosine(1), cosine(2), cosine(4)
    L = sp.Matrix([[i, j, -k], [j, -k, -i], [1, -1, 1], [k, i, j]])
    assert reduce_cubic(i-j-k) == 0
    assert (L*M*R-R).applyfunc(reduce_cubic) == sp.zeros(4, 3)
    print("PASS  Frequency identity and the inverse in (6)")


def signs():
    a, b, c, e, f, r, u, v = sp.symbols("a b c e f r u v")
    x, y = a*u-b*v, c*u-a*v
    x0, y0, x1, y1 = a*e+b*r, c*e+a*r, a*r-b*f, c*r-a*f
    D = a*a-b*c
    for s in (-1, 1):
        for t in (-1, 1):
            P, Q = t*u, t*v
            assert sp.expand(a+s*c+t*(x-s*y) - ((1+P+s*Q)*a-Q*b+s*(1-P)*c)) == 0
            assert sp.expand(b+s*a+t*(x-s*y) - ((s+P+s*Q)*a+(1-Q)*b-s*P*c)) == 0
            assert sp.expand(a+s*b+t*(-y+s*x)-s*(b+s*a+t*(x-s*y))) == 0
            A, B, C, R = t*a, t*s*b, t*s*c, s*r
            assert sp.expand(A*A-B*C-D) == 0
            assert sp.expand(A*e+B*R-t*x0) == 0
            assert sp.expand(C*e+A*R-t*s*y0) == 0
            assert sp.expand(A*R-B*f-t*s*x1) == 0
            assert sp.expand(C*R-A*f-t*y1) == 0
    print("PASS  Coefficients of (4), exchange and signs")
    T = a+c+x1-y1
    assert sp.expand((2*a+D)+(y0+x1)-T-(a*(1-f+r)+c*(e-1+r)+D)) == 0
    assert sp.expand(c+(x0-y1)-T-(a*(e-1-r)+b*(f+r))) == 0
    assert sp.expand(a*a+b*b-D*D-x0*x0-((a+x0)*(a-x0)+(b+D)*(b-D))) == 0
    print("PASS  Diagonal estimate identity and both differences after (7)")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    inverse()
    signs()
