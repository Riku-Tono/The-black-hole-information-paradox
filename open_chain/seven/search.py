"""Floating-point search only. All rigorous claims are checked by certificate.py."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np

TAU = 2*np.pi
K = np.arange(1, 8)*np.pi/15
J = np.arange(14)
W = 2*np.cos(K)
W4 = W[[2, 3, 5, 6]]
COEFF = (4/15)*np.sin(K[:, None]*(J+1))*np.sin(K[:, None])*(-1)**(J//2)
# (theta_3, theta_4, theta_6, theta_7). Two seeds found in a search
# around |b| ~ |D| and 2|a|+D ~ |c| on the four-angle torus.
SEEDS = np.array([[.399804, -.5582026, 2.4529157, 2.0472645],
                  [2.1004952, 2.3518768, -1.5012381, -.3488073]])


def rows(z):
    r, s, t, l = z.T
    ph = np.array([s+t, r+l, r, s, r-t, t, l])
    u = np.empty((14, len(r)))
    u[::2] = COEFF.T[::2] @ np.cos(ph)
    u[1::2] = COEFF.T[1::2] @ np.sin(ph)
    v = np.zeros_like(u)
    v[1:] += u[:-1]
    v[:-1] -= u[1:]
    return u, v


def gain(z):
    u, v = rows(z)
    a, b, c = u[-2], u[-1], v[-2]
    D = a*a-b*c
    x, y = u[:-2]*a-v[:-2]*b, u[:-2]*c-v[:-2]*a
    h = np.maximum.reduce([2*abs(a)+D, abs(b-c)+D, abs(b+c)-D])
    # Distinct indices. If the two maxima coincide, use one runner-up.
    xi, yi = np.sort(abs(x), axis=0), np.sort(abs(y), axis=0)
    same = abs(x).argmax(0) == abs(y).argmax(0)
    pair = xi[-1]+yi[-1]-np.where(same, np.minimum(xi[-1]-xi[-2], yi[-1]-yi[-2]), 0)
    h = np.maximum(h, pair)
    B = np.maximum.reduce([(np.maximum(abs(a+s*c), abs(b+s*a)) +
                            abs(x-s*y).max(axis=0))/2 for s in (1, -1)])
    return np.maximum(0, B-h)/4


def refine(times, sign, mode):
    # Polish times near three crossings of the first three fixed candidates.
    t = times.copy()
    for _ in range(6):
        u, v = rows(t[:, None]*W4)
        a, b, c = u[-2], u[-1], v[-2]
        D = a*a-b*c
        dc = u[-4]-2*a  # c = u[11] - u[13], so c' = u[10] - 2*u[12].
        dD = a*c-b*dc
        if mode == 1:
            val = 2*abs(a)-sign*(c-b)
            der = 2*np.sign(a)*c-sign*(dc-a)
        elif mode == 2:
            val = 2*abs(a)+2*D-sign*(b+c)
            der = 2*np.sign(a)*c+2*dD-sign*(a+dc)
        else:
            val, der = b-sign*D, a-sign*dD
        t -= np.clip(val/(der+1e-20), -.2, .2)
    return t


def scan(cycles=3_000_000):
    good = {}
    retained = 0
    for start in range(1, cycles+1, 500_000):
        turns = np.arange(start, min(cycles+1, start+500_000))
        for seed in SEEDS:
            for sign in (1, -1):
                target = sign*seed
                t = (target[0]+TAU*turns)/W4[0]
                for k in range(1, 4):
                    diff = (t*W4[k]-target[k])/TAU
                    t = t[abs(diff-np.rint(diff)) < .5/TAU]
                retained += len(t)
                for offset in (0, -.22*sign):
                    for mode in (1, 2, 3):
                        polished = refine(t+offset, sign, mode)
                        val = gain(polished[:, None]*W4)
                        for center in polished[(val > 1e-7) & (polished > 0)]:
                            ticks = round(center*100000)+np.arange(-500, 501)
                            fine = gain(ticks[:, None]*W4/100000)
                            j = int(fine.argmax())
                            good[int(ticks[j])] = float(fine[j])
    print(f"turns per target={cycles} targets=4 retained={retained}")
    for tick in sorted(good):
        print(f"candidate t={tick/100000:.5f} approximate gain={good[tick]:.10g}")
    return good


if __name__ == "__main__":
    print("seed gains", gain(SEEDS))
    scan()
