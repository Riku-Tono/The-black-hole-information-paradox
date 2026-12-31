"""Hayden-Preskill scrambling comparison across circuit architectures.

Setup
  - N-qubit "black hole". Qubit 0 = Alice's qubit A, maximally entangled with reference R.
  - Remaining N-1 qubits are maximally entangled with early radiation E.
  - Apply a depth-t circuit U, then emit the last k qubits as late radiation D.
  - C = the N-k qubits that stay behind.

Because every input is half of an EPR pair, the global state is the Choi state of U,
so all quantities follow from the spectrum of rho_{RC}:
  I(R:ED)        = 1 + S(RC) - (N-k)                (bits, max 2)
  <OTOC>_avg     = 2^{N-1-k-S2(RC)}                 (average over Paulis on A and D)
  F_decode (YK)  = 1 / (4 <OTOC>_avg)               (Yoshida-Kitaev probabilistic decoder)
A single OTOC <Z_0(t) Z_{N-1} Z_0(t) Z_{N-1}> is also computed directly.
"""
import json
import sys
import time

import numpy as np

rng = np.random.default_rng(7)


def haar(n):
    z = (rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))) / np.sqrt(2)
    q, r = np.linalg.qr(z)
    d = np.diag(r)
    return q * (d / np.abs(d))


H = np.array([[1, 1], [1, -1]], dtype=complex) / np.sqrt(2)
S = np.diag([1, 1j]).astype(complex)
CZ = np.diag([1, 1, 1, -1]).astype(complex)


def clifford1_group():
    def key(u):
        v = u.flatten()
        i = int(np.argmax(np.abs(v) > 1e-9))
        u = u * (np.abs(v[i]) / v[i])
        return tuple(np.round(u.flatten(), 6) + 0.0)

    seen, frontier = {}, [np.eye(2, dtype=complex)]
    while frontier:
        u = frontier.pop()
        k = key(u)
        if k in seen:
            continue
        seen[k] = u
        frontier += [H @ u, S @ u]
    return list(seen.values())


C1 = clifford1_group()
assert len(C1) == 24, len(C1)


def rand_c1():
    return C1[rng.integers(24)]


def gate_haar():
    return haar(4)


def gate_clifford():
    return np.kron(rand_c1(), rand_c1()) @ CZ @ np.kron(rand_c1(), rand_c1())


def gate_matchgate():
    a, b = haar(2), haar(2)
    a = a / np.sqrt(np.linalg.det(a))
    b = b / np.sqrt(np.linalg.det(b))
    g = np.zeros((4, 4), dtype=complex)
    g[np.ix_([0, 3], [0, 3])] = a
    g[np.ix_([1, 2], [1, 2])] = b
    return g


def apply(T, g, i, j):
    g = g.reshape(2, 2, 2, 2)
    T = np.tensordot(g, T, axes=([2, 3], [i, j]))
    return np.moveaxis(T, [0, 1], [i, j])


def layer_pairs(arch, N, t):
    if arch in ("all_to_all", "clifford"):
        p = rng.permutation(N)
        return [(int(p[2 * m]), int(p[2 * m + 1])) for m in range(N // 2)]
    start = t % 2  # brickwork: alternate even / odd bonds
    return [(i, i + 1) for i in range(start, N - 1, 2)]


GATE = {
    "all_to_all": gate_haar,
    "local": gate_haar,
    "clifford": gate_clifford,
    "free_fermion": gate_matchgate,
}


def measure(T, N, k, otoc=True):
    d = 2 ** N
    M = T.reshape(2 ** (N - k), 2 ** k, 2, 2 ** (N - 1))  # [C, D, R, E]
    M = M.transpose(0, 2, 1, 3).reshape(2 ** (N - k + 1), -1) / np.sqrt(d)
    p = np.linalg.eigvalsh(M @ M.conj().T)
    p = p[p > 1e-12]
    s_vn = float(-(p * np.log2(p)).sum())
    s2 = float(-np.log2((p ** 2).sum()))
    mi = 1 + s_vn - (N - k)
    otoc_avg = 2.0 ** (N - 1 - k - s2)
    fid = min(1.0, 1.0 / (4 * otoc_avg))
    out = {"mi": mi, "otoc_avg": otoc_avg, "fid": fid}
    if otoc:
        U = T.reshape(d, d)
        idx = np.arange(d)
        v = 1 - 2 * (idx & 1)                # Z on last output qubit
        w = 1 - 2 * ((idx >> (N - 1)) & 1)   # Z on input qubit 0
        X = U.conj().T @ (v[:, None] * U)
        out["otoc_zz"] = float((w[:, None] * w[None, :] * np.abs(X) ** 2).sum() / d)
    return out


def run(arch, N, k, depth, samples, otoc=True):
    keys = ["mi", "otoc_avg", "fid"] + (["otoc_zz"] if otoc else [])
    acc = {q: np.zeros(depth + 1) for q in keys}
    for _ in range(samples):
        T = np.eye(2 ** N, dtype=complex).reshape((2,) * N + (2 ** N,))
        for t in range(depth + 1):
            m = measure(T, N, k, otoc)
            for q in keys:
                acc[q][t] += m[q]
            if t == depth:
                break
            for (i, j) in layer_pairs(arch, N, t):
                T = apply(T, GATE[arch](), i, j)
    return {q: (acc[q] / samples).round(4).tolist() for q in keys}


if __name__ == "__main__":
    out_path = sys.argv[1] if len(sys.argv) > 1 else "results.json"
    k = 3
    res = {"k": k, "main": {}, "scaling": {}}
    t0 = time.time()
    for arch in GATE:
        res["main"][arch] = run(arch, 10, k, 30, 12, otoc=False)
        print(arch, "N=10 done", round(time.time() - t0, 1), "s", flush=True)
    for N in (6, 8):
        res["scaling"][N] = {}
        for arch in GATE:
            res["scaling"][N][arch] = run(arch, N, k, 30, 40, otoc=True)
        print("N =", N, "done", round(time.time() - t0, 1), "s", flush=True)
    with open(out_path, "w") as f:
        json.dump(res, f)
