"""Direct matrix check of optimal fixed / adaptive recovery for 2 to 4 outputs.

solve(u) takes a single 2**n by 2**n unitary with the message as the
most significant input bit.  Its rows are the n outputs in wire order.
Each column of the result is a Bell fidelity (fixed, adaptive).
This implementation uses neither symplectic labels nor a subspace DP.
It visits all ordered physical measurement choices, including duplicates.
"""
from functools import lru_cache
from itertools import permutations, product
from math import log2
import numpy as np


I = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], complex)
Z = np.diag([1, -1]).astype(complex)
Y = 1j * X @ Z
H = (X + Z) / np.sqrt(2)
S = np.diag([1, 1j])
XYZI = np.stack((X, Y, Z, I))


def _kron(seq):
    m = np.ones((1, 1), complex)
    for p in seq:
        m = np.kron(m, p)
    return m


@lru_cache(None)
def _bases(n):
    """Eigenspace embeddings for every Pauli and both outcomes.

    Prepare the pivot in |s>, XOR the other measured bits into it, then
    rotate all the local Z bases to the desired Pauli eigenbases.  Each
    embedding therefore gives Clifford coordinates on the remaining wires.
    """
    d = 2**n
    bits = np.array(list(product((0, 1), repeat=n - 1)), dtype=int)
    v, p = [], []
    for word in product(range(4), repeat=n):
        active = np.flatnonzero(word)
        if not active.size:
            continue
        op = _kron((I, X, Y, Z)[k] for k in word)
        unitary = _kron((I, H, S @ H, I)[k] for k in word)
        pivot = active[0]
        labels = np.insert(bits, pivot, 0, axis=1)
        parity = labels[:, active].sum(axis=1) % 2
        for s in (0, 1):
            labels[:, pivot] = parity ^ s
            idx = labels @ (1 << np.arange(n - 1, -1, -1))
            w = unitary[:, idx]
            assert np.max(abs(w @ w.conj().T - (np.eye(d) + (-1)**s * op)/2)) < 1e-13
            v.append(w)
        p.append(op)
    return np.array(p), np.array(v)


def _fixed(t, paulis):
    # Enumerate every oriented choice (+/-P, +/-Q), with Y forced by iXZ.
    cx, _, cz = np.einsum("aij,kji->ak", t, paulis).real
    best = 0.
    for i, p in enumerate(paulis):
        y = 1j * p @ paulis
        anti = np.max(abs(y - y.conj().transpose(0, 2, 1)), axis=(1, 2)) < 1e-12
        cy = np.einsum("ij,kji->k", t[1], y[anti]).real
        for sx, sz in product((1., -1.), repeat=2):
            best = max(best, (sx*cx[i] + sz*cz[anti] + sx*sz*cy).max())
    return (1 + best)/4


def _rotations():
    mats = []
    for perm in permutations(range(3)):
        for signs in product((-1, 1), repeat=3):
            m = np.eye(3)[list(perm)] * np.array(signs)[:, None]
            if np.linalg.det(m) > 0:
                mats.append(m.ravel())
    assert len(mats) == 24
    return np.array(mats).T.copy()


ROTS = _rotations()


def _pack(a):
    # Isometry from Hermitian matrices with Tr(AB) to Euclidean vectors.
    i, j = np.triu_indices(a.shape[-1], 1)
    z = np.sqrt(2.) * a[..., i, j]
    return np.concatenate((a.diagonal(axis1=-2, axis2=-1).real, z.real, z.imag), -1)


@lru_cache(None)
def _observables(n):
    """Products of the remaining n-1 isometries, preserving tree order."""
    w = np.eye(2**n, dtype=complex)[None]
    for m in range(n, 1, -1):
        _, v = _bases(m)
        w = (w[:, None] @ v[None]).reshape(-1, 2**n, 2**(m-1))
    w = w[:, None]
    obs = w @ XYZI @ w.conj().swapaxes(-2, -1)
    return _pack(obs).reshape(-1, 4**n).T.copy()


def _adaptive(t, n, v):
    obs = _observables(n - 1)
    values = []
    for k in range(0, len(v), 24):
        b = v[k:k+24, None]
        projected = b.conj().swapaxes(-2, -1) @ t @ b
        a = (_pack(projected).reshape(-1, 4**(n-1)) @ obs)
        a = a.reshape(len(b), 3, -1, 4).transpose(0, 2, 1, 3)
        c, r = a[..., :3], a[..., 3:]
        coherent = (c.reshape(-1, 9) @ ROTS).max(axis=1)
        final_measure = (abs(r+c).max(axis=2) + abs(r-c).max(axis=2)).max(axis=2)/2
        scores = np.maximum(coherent, final_measure.ravel())
        # The unnormalized outcome weights are included in the projections.
        # Sum outcomes before maximizing over the measurement at each node.
        for m in range(2, n):
            scores = scores.reshape(-1, 4**m - 1, 2).sum(axis=2).max(axis=1)
        values.append(scores)
    best = np.concatenate(values).reshape(-1, 2).sum(axis=1).max()
    return (1 + best)/4


def solve(u):
    """Return the two independently optimized fidelities for each receiver."""
    u = np.asarray(u, dtype=complex)
    d = len(u)
    n = int(log2(d))
    if not (2 <= n <= 4 and d == 2**n and u.shape == (d, d)):
        raise ValueError("Expected a 4x4, 8x8, or 16x16 unitary")
    np.testing.assert_allclose(u @ u.conj().T, np.eye(d), rtol=0, atol=1e-12)
    p, v = _bases(n)
    scores = []
    for j in range(n):
        # Full Choi vector in order (reference, output j, early, discarded).
        order = [n, j, *range(n+1, 2*n), *(i for i in range(n) if i != j)]
        psi = u.reshape((2,)*(2*n)).transpose(order).reshape(2*d, d//2)
        rho = ((psi @ psi.conj().T)/d).reshape(2, d, 2, d)
        # Bell projector uses the transpose of the reference Pauli.
        t = np.einsum("aqr,qirj->aij", XYZI[:3], rho)
        scores.append((_fixed(t, p), _adaptive(t, n, v)))
    return np.array(scores)


if __name__ == "__main__":
    for n in (2, 3, 4):
        expected = np.full((n, 2), .25)
        expected[0] = 1.
        np.testing.assert_allclose(solve(np.eye(2**n)), expected, rtol=0, atol=1e-12)
        print(f"Identity check passed for n={n}", flush=True)
