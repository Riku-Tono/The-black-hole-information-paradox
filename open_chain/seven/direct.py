"""Certified endpoint witness for N=7, from the full 128-dimensional H.

Run with python -B direct.py. Receiver order is (output 6, E1, ..., E6).
Only Python integers and fractions enter the bounds. No Majorana or
free-fermion identity is used, including for the Pauli support.
"""
from fractions import Fraction
from itertools import product
from math import factorial

import numpy as np


N, TIME = 7, Fraction("9772221.264")
DIM = 1 << N
EARLY = 4**(N-1)
STEPS, ORDER, SCALE = 28, 40, 1 << 160
DEN = DIM * SCALE**2
WORDS = ["".join(w) for w in product("IXYZ", repeat=N)]


def times_b(matrix):
    """Left multiplication by B=2H=sum X_j + sum Z_j Z_{j+1}."""
    diag = [N-1 - 2*((j ^ (j >> 1)) & (DIM//2-1)).bit_count()
            for j in range(DIM)]
    result = np.array(diag, dtype=object)[:, None] * matrix
    for k in range(N):
        result += matrix[np.arange(DIM) ^ (1 << k)]
    return result


def rounded(a, d):
    return (2*a + d) // (2*d)


def evolution():
    eye = np.eye(DIM, dtype=int).astype(object)
    tau = TIME / (2 << STEPS)
    # Exact rational Horner evaluation of the Taylor polynomial of exp(-i*tau*B).
    re, im, d = eye, 0*eye, 1
    for k in range(ORDER, 0, -1):
        d *= tau.denominator * k
        re, im = (d*eye + tau.numerator*times_b(im),
                  -tau.numerator*times_b(re))
    # ||B|| <= 13. The integral remainder contains a unitary exponential.
    assert (13*tau)**(ORDER+1) / factorial(ORDER+1) <= Fraction(1, SCALE)
    re, im = rounded(re*SCALE, d), rounded(im*SCALE, d)
    # Rounding costs at most DIM/SCALE in Frobenius norm. Store an integer
    # upper bound for SCALE times the operator norm of the accumulated error.
    err = DIM + 1
    for _ in range(STEPS):
        assert np.array_equal(re, re.T) and np.array_equal(im, im.T)
        cross = re @ im
        re, im = (rounded(re @ re - im @ im, SCALE),
                  rounded(cross + cross.T, SCALE))
        # ||(U+E)^2 - U^2|| <= 2||E|| + ||E||^2 before rounding.
        err = 2*err + (err*err + SCALE-1)//SCALE + DIM
    return re, im, Fraction(err, SCALE)


def masks(word):
    # P|j> = i^nY (-1)^popcount(z & j) |j xor x>.
    x = sum(1 << k for k, s in enumerate(reversed(word)) if s in "XY")
    z = sum(1 << k for k, s in enumerate(reversed(word)) if s in "YZ")
    return x, z, word.count("Y")


MASKS = list(map(masks, WORDS))


def rotate(re, im, exponent):
    return ((re, im), (-im, re), (-re, -im), (im, -re))[exponent % 4]


def walsh(h):
    """Return sum_j (-1)^popcount(z & j) h[j, j xor x] for every x,z."""
    j = np.arange(DIM)
    result = h[j, j[:, None] ^ j].copy(order="C")
    for k in range(N):
        block = result.reshape(-1, 2, 1 << k)
        a, b = block[:, 0], block[:, 1]
        a[:], b[:] = a+b, a-b
    return result


def correlations(re, im):
    """All 4^8 real correlations, as integer numerators with denominator DEN."""
    out = [[0]*len(WORDS) for _ in range(4)]
    for axis in range(4):
        # Form U^dagger D_6 U, then the Pauli transform of each component.
        x, z, ny = MASKS[axis]
        r, s = np.empty_like(re), np.empty_like(im)
        for j in range(DIM):
            r[j ^ x], s[j ^ x] = rotate(re[j], im[j], ny + 2*(j & z))
        h = walsh(re.T @ r + im.T @ s)
        g = walsh(re.T @ s - im.T @ r)
        # The reference transpose cancels the input transpose. Only E is
        # transposed in Tr[(sigma_a tensor E^T) U^dagger D_6 U].
        for label, (x, z, ny) in enumerate(MASKS):
            a, early = divmod(label, EARLY)
            phase = ny + 2*WORDS[label][1:].count("Y")
            val, zero = rotate(h[x, z], g[x, z], phase)
            assert zero == 0 and type(val) is int
            out[a][axis*EARLY + early] = val
    return out


def pauli_product(p, q):
    """P_p P_q = i^power P_(p xor q). Odd power iff the pair anticommutes."""
    _, z, n = MASKS[p]
    u, _, m = MASKS[q]
    r = p ^ q
    return r, (n + m + 2*(z & u).bit_count() - MASKS[r][2]) % 4


def fixed_upper(c):
    """Bound the optimum for these integer coefficients, before evolution error."""
    # With at most one active coordinate a triple contributes at most the
    # largest magnitude plus twice the largest inactive magnitude. No small
    # coordinate is assumed zero.
    cutoff = DEN >> 90
    active = {a: [p for p, w in enumerate(c[a]) if abs(w) > cutoff]
              for a in (1, 2, 3)}
    magnitudes = [abs(w) for row in c[1:] for w in row]
    small = max(w for w in magnitudes if w <= cutoff)
    bound = max(magnitudes) + 2*small
    # Every triple with at least two active coordinates occurs below.
    # For cyclic a,b,d the third signed axis is -i times the first two.
    count = 0
    for a, b, d in ((1, 2, 3), (2, 3, 1), (3, 1, 2)):
        for p in active[a]:
            for q in active[b]:
                r, power = pauli_product(p, q)
                if power % 2 == 0:
                    continue
                count += 1
                for sp, sq in product((1, -1), repeat=2):
                    sr = sp*sq*(2-power)
                    score = sp*c[a][p] + sq*c[b][q] + sr*c[d][r]
                    bound = max(bound, score)
    print("active counts X,Y,Z", *(len(v) for v in active.values()),
          "anticommuting pairs", count)
    return Fraction(DEN + bound, 4*DEN)


def witness(c):
    # Measure LV and then L. Prepare Y=l on LV=+1 and Z=-l on LV=-1.
    l, v = WORDS.index("YXXXXXX"), WORDS.index("XXXXZII")
    assert pauli_product(l, v) == (WORDS.index("ZIIIYXX"), 2)
    # The pulled-back Y and Z are (L+V)/2 and (V-L)/2 respectively.
    gain = c[2][l] + c[2][v] + c[3][v] - c[3][l]
    return Fraction(2*DEN + gain, 8*DEN)


def decimal_bound(x, up=False, digits=18):
    scale = 10**digits
    num = x.numerator*scale
    n = -(-num // x.denominator) if up else num // x.denominator
    return f"{n//scale}.{n%scale:0{digits}d}"


def main():
    re, im, err = evolution()
    # Each normalized trace has error <= 2*err + err^2.
    delta = 2*err + err**2
    assert delta < Fraction(1, 10**37)
    c = correlations(re, im)
    assert abs(Fraction(c[0][0], DEN) - 1) <= delta
    print("t =", TIME, "Pauli correlations", 4*len(WORDS), "error < 1e-37 each")
    upper = fixed_upper(c) + 3*delta/4
    lower = witness(c) - delta/2
    print("fixed upper       ", decimal_bound(upper, up=True))
    print("witness lower     ", decimal_bound(lower))
    print("gain lower        ", decimal_bound(lower-upper))
    assert lower > upper


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    main()
