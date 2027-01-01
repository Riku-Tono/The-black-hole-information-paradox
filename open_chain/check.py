"""Numerical checks for the open chain. Run with Python -B, optionally --engine."""
import argparse
import os
from pathlib import Path
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np

Q = np.arange(1, 5) * np.pi / 9
FREQ = 2 * np.cos(Q)
J = np.arange(8)
SINE = np.sqrt(2 / 9) * np.sin((J[:, None] + 1) * Q)
MODES = (1j ** J[:, None]) * SINE
K = np.eye(8, k=1) - np.eye(8, k=-1)
EIG, VEC = np.linalg.eigh(-1j * K)
INTERNAL = [86, 87, 88, 92, 96, 112]  # X XXY, X XXZ, ..., X ZII
END = [149, 213]  # Y XXX, Z XXX


def rows(phases):
    """First two rows of the Majorana rotation on the three-torus."""
    p, q, r = phases.T
    z = np.exp(1j * np.column_stack((p + r, p, q, r)))
    return 2 * ((MODES[:2] * z[:, None]) @ MODES.conj().T).real


def reduce_scores(uv):
    u, v = uv.transpose(1, 2, 0)
    a, b, c = u[6], u[7], v[6]
    np.testing.assert_allclose(v[7], a, atol=2e-14, rtol=0)
    d = a*a - b*c
    x, y = a*u[:6] - b*v[:6], c*u[:6] - a*v[:6]
    pair = np.maximum.reduce([abs(x[j]) + abs(y[k])
                              for j in range(6) for k in range(6) if j != k])
    fixed = np.maximum.reduce([2*abs(a) + d, abs(b-c) + d, abs(b+c) - d, pair])
    # Each pair has two outcomes of equal weight in the pulled-back Bell test.
    mix = np.maximum.reduce([
        (np.maximum(abs(x+s), abs(y+t)) + np.maximum(abs(x-s), abs(y-t))) / 2
        for s, t in ((a, c), (b, a))]).max(axis=0)
    scores = (1 + np.column_stack((fixed, np.maximum(fixed, mix)))) / 4
    return scores, (d, x, y, a, b, c)


def coefficients(parts):
    d, x, y, a, b, c = parts
    out = np.zeros((len(a), 3, 256))
    out[:, 0, 64] = d
    out[:, 1, INTERNAL], out[:, 2, INTERNAL] = x.T, y.T
    out[:, 1, END] = np.column_stack((a, b))
    out[:, 2, END] = np.column_stack((c, a))
    return out


def physical(seam):
    """Independent 16-dimensional evolution for the optional full solver."""
    from engine import I, X, Z, corr
    from functools import reduce

    def site(p, j):
        return reduce(np.kron, [p if i == j else I for i in range(4)])

    z = [site(Z, j) for j in range(4)]
    h = sum(site(X, j) for j in range(4)) + sum(z[j] @ z[j+1] for j in range(3))
    eig, vec = np.linalg.eigh((h + seam * z[3] @ z[0]) / 2)

    def at(t):
        unitary = (vec * np.exp(-1j * t[:, None, None] * eig)) @ vec.conj().T
        return corr(unitary, 4)[:, 3].copy()

    return at


def scan(name, times, solver, at):
    uv = rows(times[:, None] * FREQ[1:])
    direct = (VEC[:2] * np.exp(1j * times[:, None, None] * EIG)) @ VEC.conj().T
    rot_err = np.max(abs(direct - uv))
    scores, _ = reduce_scores(uv)
    print(f"{name}, n={len(times)}, rotation error={rot_err:.3g}, "
          f"reduced max gain={np.max(scores[:, 1]-scores[:, 0]):.3g}", flush=True)
    # Floating-point diagnostics only. Phase errors can grow with time.
    assert rot_err < 1e-13 * (1 + times.max())
    assert np.max(scores[:, 1] - scores[:, 0]) < 1e-12
    if solver is None:
        return
    opt_err = coeff_err = score_err = 0.
    gains = []
    for start in range(0, len(times), 64):
        sl = slice(start, start + 64)
        reduced, parts = reduce_scores(uv[sl])
        sparse, full = coefficients(parts), at(times[sl])
        both = solver.solve(np.concatenate((sparse, full)), workers=2)
        same, independent = np.split(both, 2)
        opt_err = max(opt_err, np.max(abs(reduced - same)))
        coeff_err = max(coeff_err, np.max(abs(sparse - full)))
        score_err = max(score_err, np.max(abs(reduced - independent)))
        gains.extend(independent[:, 1] - independent[:, 0])
    g = np.array(gains)
    print(f"  same coefficients: solver error={opt_err:.3g}")
    print(f"  independent evolution: coefficient error={coeff_err:.3g}, "
          f"score error={score_err:.3g}, gain=[{g.min():.3g},{g.max():.3g}], "
          f"gain > 1e-10: {np.sum(g > 1e-10)}", flush=True)
    assert opt_err < 1e-12 and np.max(abs(g)) < 1e-10
    assert max(coeff_err, score_err) < 1e-13 * (1 + times.max())


def main():
    if not __debug__:
        raise SystemExit("Assertions are required. Run without -O.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--engine", action="store_true", help="also use haar_scaling's compiled solver")
    args = parser.parse_args()
    np.testing.assert_allclose(FREQ[0], FREQ[1]+FREQ[3], atol=1e-15, rtol=0)
    rng = np.random.default_rng(20270101)
    long_times = 10**(1 + (np.arange(8192) + rng.random(8192)) / 2048)
    phases = rng.uniform(-np.pi, np.pi, (8192, 3))
    uv = rows(phases)
    np.testing.assert_allclose(uv @ uv.transpose(0, 2, 1),
                               np.broadcast_to(np.eye(2), (len(uv), 2, 2)), atol=1e-14, rtol=0)
    scores, _ = reduce_scores(uv)
    gain = np.max(scores[:, 1] - scores[:, 0])
    print(f"NumPy {np.__version__}, torus n={len(phases)}, reduced max gain={gain:.3g}")
    assert gain < 1e-12
    solver = at = None
    if args.engine:
        sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "haar_scaling"))
        from engine import Engine
        at = physical(0)
        solver = Engine(4)
    try:
        scan("0..10 step 0.001", np.arange(10001) / 1000, solver, at)
        scan("10..100000 log stratified", long_times, solver, at)
        if solver is not None:
            f, a = solver.solve(physical(.5)(np.array([4.])), fast=False)[0]
            print(f"control seam=0.5 t=4: F={f:.12g} A={a:.12g} gain={a-f:.12g}")
            assert a-f > .15
    finally:
        if solver is not None:
            solver.close()


if __name__ == "__main__":
    main()
