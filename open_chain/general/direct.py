"""Certified N=5 counterexample from the 32-dimensional spin Hamiltonian.

Run with python -B direct.py. All arithmetic used for bounds is integral or
rational. Pauli words on the receiver are ordered (output 4, E1, E2, E3, E4).
"""
from fractions import Fraction
from itertools import product
from math import factorial

import numpy as np


N = 5
DIM = 1 << N
TIME = Fraction(2746312211, 10000)
STEPS, ORDER, SCALE = 22, 40, 1 << 160
DEN = DIM * SCALE**2
WORDS = ["".join(w) for w in product("IXYZ", repeat=N)]


def rounded(a, d):
    """Nearest integer with half-integers rounded toward positive infinity."""
    return (2*a + d) // (2*d)


def evolution():
    # B = 2H = sum X_j + sum Z_j Z_{j+1} in the computational basis.
    eye = np.eye(DIM, dtype=int).astype(object)
    b = 0 * eye
    for j in range(DIM):
        for k in range(N):
            b[j ^ (1 << k), j] = 1
        b[j, j] = N - 1 - 2 * ((j ^ (j >> 1)) & (DIM//2 - 1)).bit_count()
    assert max(abs(b).sum(axis=1)) <= 9

    # Taylor polynomial for exp(-i*tau*B), exact Horner numerator and denominator.
    tau = TIME / (2 << STEPS)
    re, im, d = eye, 0*eye, 1
    for k in range(ORDER, 0, -1):
        d *= tau.denominator * k
        re, im = d*eye + tau.numerator*(b @ im), -tau.numerator*(b @ re)
    # The integral remainder involves only unitary propagators. Rounding adds
    # at most DIM/SCALE to the Frobenius norm, hence also to operator norm.
    tail = (9*tau)**(ORDER+1) / factorial(ORDER+1)
    assert tail <= Fraction(1, SCALE)
    re, im = rounded(re*SCALE, d), rounded(im*SCALE, d)
    err = DIM + 1  # operator norm error in units of 1/SCALE
    for _ in range(STEPS):
        re, im = (rounded(re @ re - im @ im, SCALE),
                  rounded(re @ im + im @ re, SCALE))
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


def correlations(re, im):
    """All 4^6 correlations, with common denominator DIM*SCALE^2."""
    out = [[0]*len(WORDS) for _ in range(4)]
    for axis in range(4):
        # Form U^dagger D_4 U, keeping real and imaginary numerators separate.
        x, z, ny = MASKS[axis]
        r, s = np.empty_like(re), np.empty_like(im)
        for j in range(DIM):
            r[j ^ x], s[j ^ x] = rotate(re[j], im[j], ny + 2*(j & z))
        h, g = re.T @ r + im.T @ s, re.T @ s - im.T @ r
        # The Bell transpose on R cancels the input transpose. Only the early
        # factors are transposed in Tr[(sigma_a tensor E^T) U^dagger D_4 U].
        for label, (x, z, ny) in enumerate(MASKS):
            a, early = divmod(label, 256)
            phase = ny + 2*WORDS[label][1:].count("Y")
            real = imag = 0
            for j in range(DIM):
                sign = 1 - 2*((j & z).bit_count() & 1)
                real += sign * h[j, j ^ x]
                imag += sign * g[j, j ^ x]
            val, zero = rotate(real, imag, phase)
            assert zero == 0 and type(val) is int
            out[a][256*axis + early] = val
    return out


def fixed_max(c):
    """Every ordered anticommuting X',Y' and signs, with Z' = -i X'Y'."""
    best, count = -4*DEN, 0
    for p, (x, z, n) in enumerate(MASKS):
        for q, (u, v, m) in enumerate(MASKS):
            if not ((x & v).bit_count() + (u & z).bit_count()) % 2:
                continue
            r = p ^ q
            power = (n + m + 2*(z & u).bit_count() - MASKS[r][2] - 1) % 4
            assert power in (0, 2)
            for sx, sy in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
                sz = sx * sy * (1 - power)
                score = sx*c[1][p] + sy*c[2][q] + sz*c[3][r]
                count += 1
                if score > best:
                    best, axes = score, ((sx, p), (sy, q), (sz, r))
    assert count == 4 * (4**N - 1) * (4**N // 2)
    print("signed triples", count, "maximizer",
          " ".join(("+" if sign > 0 else "-") + WORDS[p] for sign, p in axes))
    return Fraction(DEN + best, 4*DEN)


def witness(c):
    # Measure LV = -ZIIIY, then L. With L outcome l, prepare the eigenstate
    # Y=l when LV=+1, or Z=-l when LV=-1. No postselection.
    l, v = WORDS.index("YXXXX"), WORDS.index("XXXXZ")
    assert WORDS[l ^ v] == "ZIIIY"
    x, z, n = MASKS[l]
    u, w, m = MASKS[v]
    assert ((x & w).bit_count() + (u & z).bit_count()) % 2 == 0
    assert (n + m + 2*(z & u).bit_count() - MASKS[l ^ v][2]) % 4 == 2
    # Pulled-back Y and Z are (L+V)/2 and (V-L)/2, respectively.
    gain = c[2][l] + c[2][v] + c[3][v] - c[3][l]
    return Fraction(2*DEN + gain, 8*DEN)


def decimal_bound(x, up=False, digits=18):
    scale = 10**digits
    num = x.numerator*scale
    n = -(-num // x.denominator) if up else num // x.denominator
    return f"{n//scale}.{n%scale:0{digits}d}"


def main():
    re, im, err = evolution()
    # Each normalized Pauli trace has error <= 2*err + err^2.
    delta = 2*err + err**2
    c = correlations(re, im)
    assert abs(Fraction(c[0][0], DEN) - 1) <= delta
    assert delta < Fraction(1, 10**39)
    print("t =", TIME, "Pauli correlations", 4*len(WORDS), "error < 1e-39 each")
    upper = fixed_max(c) + 3*delta/4
    lower = witness(c) - delta/2
    print("fixed upper       ", decimal_bound(upper, up=True))
    print("witness lower     ", decimal_bound(lower))
    print("gain lower        ", decimal_bound(lower - upper))
    assert lower - upper > Fraction("0.00017742")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    main()
