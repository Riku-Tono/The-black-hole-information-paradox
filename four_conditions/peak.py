"""Control only. Pauli peak over ALL axes at two sites of the same Haar U.
No exponentially large F branch here. Traces, not normalized traces.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
from pathlib import Path
import argparse
import time
import numpy as np

ROOT = Path(__file__).resolve().parent
P = np.array([[[0,1],[1,0]], [[0,-1j],[1j,0]], [[1,0],[0,-1]]], complex)


def haar(d,rng):
    z = rng.standard_normal((d,d)) + 1j*rng.standard_normal((d,d))
    u,r = np.linalg.qr(z)
    ph = r.diagonal()
    u *= (ph/np.abs(ph))[None,:]
    return u


def peaks(u):
    d = len(u)
    m = d//2
    # |Tr(q diag-shift)| via Walsh characters of the diagonal.
    # Hermitian phases of the Pauli matrices disappear in the magnitude.
    k = np.arange(m)[None,:]
    shifts = k.T ^ k
    result = np.empty((2,3))
    q = np.zeros(2)
    for j in range(2):
        v = u.reshape(1<<j,2,-1,d)
        x = v[:,0].reshape(-1,d)
        y = v[:,1].reshape(-1,d)
        cross = x.conj().T @ y
        for i in range(3):
            if i == 2:
                h = 2*(x.conj().T@x)
                h.ravel()[::d+1] -= 1
            elif i == 0:
                h = cross + cross.conj().T
            else:
                h = 1j*(cross.conj().T-cross)
            xy = h[:m,m:]
            yx = h[m:,:m]
            msg = np.stack((xy+yx,1j*(xy-yx),h[:m,:m]-h[m:,m:]))
            q[j] += (np.vdot(msg, msg).real*m)/d**2
            wal = np.ascontiguousarray(msg[:,k,shifts])
            step = 1
            while step < m:
                a,b = np.moveaxis(wal.reshape(-1,2,step),1,0)
                tmp = a-b
                a += b
                b[:] = tmp
                step *= 2
            wal[:,0,0] = 0
            result[j,i] = np.abs(wal).max()
    return result,q


def check():
    from itertools import product
    for n in (2,3,4):
        u = haar(2**n,np.random.default_rng(1700+n))
        m,q = peaks(u)
        paulis = [np.eye(1)]
        for _ in range(n-1):
            paulis = [np.kron(a,b) for a,b in product(paulis,[np.eye(2),*P])]
        ops = np.array([[np.kron(a,b) for b in paulis] for a in P])
        for j in range(2):
            z=0
            for i,p in enumerate(P):
                h=u.conj().T @ np.kron(np.kron(np.eye(2**j),p),np.eye(2**(n-j-1))) @ u
                t=np.einsum('abkl,lk->ab',ops,h)
                z += (np.abs(t)**2).sum()/(2**(2*n))
                np.testing.assert_allclose(m[j,i], np.abs(t[:,1:]).max(), rtol=1.e-12)
            np.testing.assert_allclose(q[j],z,rtol=1.e-12)
    print('peak & Q direct matrix checks passed for N=2,3,4')


def run(n,count,bench):
    start=time.perf_counter()
    seed=[403123,n]
    rng=np.random.default_rng(seed)
    val=[peaks(haar(2**n,rng)) for _ in range(count)]
    M,Q=map(np.stack,zip(*val))
    print('N',n,'count',count,'seconds',round(time.perf_counter()-start,3),
          'mean Q',Q.mean(),'peak',M.mean(),flush=True)
    if not bench:
        np.savez_compressed(ROOT/f'peak_N{n}.npz',seed=seed,M=M,Q=Q)


if __name__ == '__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--bench',action='store_true')
    p.add_argument('--counts',type=int,nargs='+',default=[4000,2000,1000,400,120])
    args=p.parse_args()
    check()
    for n,k in enumerate(args.counts,6):
        if k:
            run(n,k,args.bench)
