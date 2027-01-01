"""Numerical discovery for N=5. Use certificate.py for the proof."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np

N = 5
K = np.eye(2*N, k=1) - np.eye(2*N, k=-1)
FREQ, V = np.linalg.eigh(-1j*K)


def data(t):
    phase = np.exp(1j*FREQ[:, None]*t)
    u = (V.conj() @ (V[0, :, None]*phase)).real
    v = (V.conj() @ (V[1, :, None]*phase)).real
    a, b, c = u[-2], u[-1], v[-2]
    return u, v, a, b, c, a*a-b*c


def excess(t):
    """Best mixed two-branch fidelity minus the fixed optimum, before clipping."""
    u, v, a, b, c, d = data(t)
    x, y = u[:-2]*a-v[:-2]*b, u[:-2]*c-v[:-2]*a
    h = np.maximum.reduce([2*abs(a)+d, abs(b-c)+d, abs(b+c)-d])
    for j in range(len(x)):
        for k in range(len(y)):
            if j != k:
                h = np.maximum(h, abs(x[j])+abs(y[k]))
    B = np.maximum.reduce([
        (np.maximum(abs(p+x), abs(q+y)) + np.maximum(abs(p-x), abs(q-y)))/2
        for p, q in ((a, c), (b, a))]).max(axis=0)
    return (B-h)/4


def candidates(start):
    # Near the switching surfaces |b-c|+D = |b+c|-D, try both b=+/-D
    # and c=+/-D. Bracket approximately, then make three Newton updates.
    step = .35
    t = start + step*np.arange(int(np.ceil(100000/step))+1)
    _, _, _, b, c, d = data(t)
    for use_b in (True, False):
        for s in (-1, 1):
            f = (b if use_b else c) - s*d
            j = np.flatnonzero(np.signbit(f[:-1]) != np.signbit(f[1:]))
            z = t[j] - step*f[j]/(f[j+1]-f[j])
            for _ in range(3):
                u, _, a1, b1, c1, d1 = data(z)
                dc = u[-4]-2*a1  # c = u[-3] - u[-1]
                df = (a1 if use_b else dc) - s*(a1*c1-b1*dc)
                val = (b1 if use_b else c1) - s*d1
                z -= np.clip(val/(df+1e-22), -step, step)
            yield z


def search():
    for start in range(0, 300000, 100000):
        for z in candidates(start):
            g = excess(z)
            if g.max() > 1e-8:
                center = z[g.argmax()]
                grid = (round(center*10000)+np.arange(-200, 201))/10000
                values = excess(grid)
                best = values.argmax()
                print(f"seed={center:.9f} grid best={grid[best]:.4f} gain={values[best]:.12g}")
                return
    raise RuntimeError("No candidate found on this numerical run.")


if __name__ == "__main__":
    search()
