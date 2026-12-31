"""Two-site Haar experiment for the restricted decoder, N=3..6.

Python >=3.10, NumPy >=2 and a C++17 compiler. No existing data is required.
Run e.g. python -B exact.py --sizes 3 4 5 6 --threads 3
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import ctypes as ct
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
import math
import os
from pathlib import Path
import subprocess
import tempfile
import time
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
DEFAULT = {3: 10000, 4: 10000, 5: 5000, 6: 512}
I,X,Y,Z = np.array([np.eye(2), [[0,1],[1,0]], [[0,-1j],[1j,0]], np.diag([1,-1])])


def compile_core(tmp):
    src = HERE / "exact_core.cpp"
    if os.name == "nt":
        dll = Path(tmp) / "exact_core.dll"
        vs = Path(os.environ["ProgramFiles"]) / "Microsoft Visual Studio"
        vc = os.environ.get("VCVARS64") or next(vs.glob("*/*/VC/Auxiliary/Build/vcvars64.bat"))
        cmd = (f'call "{vc}" && cl /nologo /O2 /EHsc /std:c++17 /LD /fp:precise '
               f'"{src}" /link /OUT:exact_core.dll')
        subprocess.run(cmd, shell=True, cwd=tmp, check=True,
                       creationflags=subprocess.CREATE_NO_WINDOW)
    else:
        dll = Path(tmp) / "exact_core.so"
        subprocess.run(["c++", "-std=c++17", "-O3", "-shared", "-fPIC", str(src),
                        "-o", str(dll)], cwd=tmp, check=True)
    lib = ct.CDLL(str(dll))
    pi, pp = ct.c_int, ct.c_void_p
    lib.score.argtypes = [pi, pi, pp, pi, pp, pp]
    lib.score.restype = None
    return lib


def lagrangians(k):
    """For each X-projection R in reduced echelon form, the kernel is R^perp.
    Z lifts modulo R^perp are parametrised by a symmetric matrix of pairings.
    Pauli convention: P(x,z)=i^popcount(x&z) X^x Z^z; index = m*x + z.
    """
    m = 1 << k
    tables = []
    for r in range(k+1):
        sym = list(combinations_with_replacement(range(r), 2))
        bits = np.arange(1 << len(sym), dtype=np.int32)
        for piv in combinations(range(k), r):
            free = [i for i in range(k) if i not in piv]
            pairs = [(i,j) for i,p in enumerate(piv) for j in free if p < j]
            lift = np.zeros((len(bits),k), np.int32)
            for t,(a,b) in enumerate(sym):
                flag = (bits>>t)&1
                lift[:,a] |= flag << piv[b]
                lift[:,b] |= flag << piv[a]
            for data in product((0,1), repeat=len(pairs)):
                x = [1 << p for p in piv] + [0]*(k-r)
                for value,(a,b) in zip(data,pairs):
                    x[a] |= value << b
                z = lift.copy()
                for i,j in enumerate(free,r):
                    z[:,i] = (1 << j) | sum(((x[a] >> j)&1)<<p for a,p in enumerate(piv))
                # Signed products of all subsets of the k commuting generators.
                code = np.ones((len(bits),m), np.int16)
                for i,gx in enumerate(x):
                    gz = z[:,i:i+1]
                    old = code[:,:1<<i]
                    idx = np.abs(old).astype(np.int32)-1
                    ax,az = idx//m,idx%m
                    bx,bz = ax^gx,az^gz
                    power = (np.bitwise_count(ax&az).astype(np.int32)
                             + np.bitwise_count(gx&gz) + 2*np.bitwise_count(az&gx)
                             - np.bitwise_count(bx&bz))
                    assert not (power&1).any()
                    code[:,1<<i:2<<i] = np.sign(old)*(1-(power&2))*(1+bx*m+bz)
                tables.append(code)
    tab = np.concatenate(tables)
    assert len(tab) == math.prod((1<<j)+1 for j in range(1,k+1))
    sorted_rows = np.sort(np.abs(tab), axis=1)
    assert (np.diff(sorted_rows,axis=1)>0).all() and len(np.unique(sorted_rows,axis=0))==len(tab)
    return tab


def haar(rng,count,d):
    a = rng.standard_normal((count,d,d))+1j*rng.standard_normal((count,d,d))
    q,r = np.linalg.qr(a)
    diag = np.diagonal(r,axis1=-2,axis2=-1)
    return q*(diag/np.abs(diag))[:,None,:]


@lru_cache(None)
def pauli_transform(m):
    u = np.arange(m)
    xor = u[:,None]^u
    n = np.bitwise_count(u[:,None]&u).astype(np.int16)
    return u,xor,(1-2*(n&1)).astype(complex),1j**n


def traces(u):
    """Return unnormalised real x with axes [sample, site, output, input, q]."""
    b,d,_ = u.shape
    m = d//2
    idx,xor,h,ph = pauli_transform(m)
    answers = []
    for j in range(2):
        w = u.reshape(b,1<<j,2,m>>j,d).swapaxes(1,2).reshape(b,2,m,d)
        a,t = w[:,0],w[:,1]
        ab = a.conj().swapaxes(1,2) @ t
        ba = ab.conj().swapaxes(1,2)
        zz = a.conj().swapaxes(1,2) @ a - t.conj().swapaxes(1,2) @ t
        y = np.stack([ab+ba, -1j*(ab-ba), zz], axis=1).reshape(b,3,2,m,2,m)
        off = y[:,:,0,:,1,:]
        adj = off.conj().swapaxes(-1,-2)
        v = np.stack([off+adj, 1j*(off-adj), y[:,:,0,:,0,:]-y[:,:,1,:,1,:]], axis=2)
        raw = ((v[...,idx,xor] @ h)*ph).reshape(b,3,3,m*m)
        assert np.max(abs(raw.imag))<1e-10
        answers.append(raw.real)
    return np.stack(answers,axis=1)


def fast(lib,tab,xx):
    x = np.array(xx,dtype=np.float64,order="C",copy=True)
    x[...,0] = 0
    out = np.empty(x.shape[:-1])
    lib.score(tab.shape[1],len(tab),tab.ctypes.data,out.size,x.ctypes.data,out.ctypes.data)
    return out


def pauli(m,idx):
    x,z = divmod(int(idx),m)
    cols = np.arange(m)
    p = np.zeros((m,m),complex)
    p[x^cols,cols] = 1j**((x&z).bit_count())*(-1.)**np.bitwise_count(z&cols)
    return p


def validate(lib):
    """Check matrix conventions and C++ via exhaustive sign enumeration."""
    for k in (2,3,4,5):
        m = 1<<k
        tab = lagrangians(k)
        rng = np.random.default_rng([3137,k])
        if k<=3:
            u = haar(rng,1,m*2)
            xx = traces(u)
            basis = np.array([pauli(m,q) for q in range(m*m)])
            for j in range(2):
                for i,p in enumerate((X,Y,Z)):
                    out = np.kron(np.kron(np.eye(1<<j),p),np.eye(m>>j))
                    mat = u[0].conj().T @ out @ u[0]
                    for a,s in enumerate((X,Y,Z)):
                        raw = np.array([np.trace(np.kron(s,q)@mat) for q in basis])
                        np.testing.assert_allclose(raw,xx[0,j,i,a],atol=1e-12,rtol=0)
            # Directly multiply commuting operators, then enumerate all paired signs.
            for row in tab:
                mats = np.sign(row)[:,None,None]*basis[np.abs(row)-1]
                for j in range(k):
                    np.testing.assert_array_equal(mats[:1<<j]@mats[1<<j],mats[1<<j:2<<j])
            rows = np.arange(m)
            signs = np.array([s for s in product((-1,1),repeat=m)
                              if any(all(s[t]==-s[t^a] for t in rows) for a in rows[1:])])
            coeff = signs @ pauli_transform(m)[2].real / m
            group = xx[...,np.abs(tab)-1]*np.sign(tab)
            ref = (group @ coeff.T).max(axis=(-2,-1))
            np.testing.assert_allclose(fast(lib,tab,xx),ref,atol=1e-12,rtol=0)
        else:
            xx = rng.standard_normal(m*m)
            xx[0] = 0
            y = ((xx[np.abs(tab)-1]*np.sign(tab)) @ pauli_transform(m)[2].real) / m
            ref = max(np.abs(y-y[:,np.arange(m)^a]).sum(axis=1).max()/2 for a in range(1,m))
            np.testing.assert_allclose(fast(lib,tab,xx),ref,atol=1e-12,rtol=0)
        print("Validated N =",k+1,"groups =",len(tab),flush=True)


def run(n,count,lib,threads):
    start = time.perf_counter()
    d = 1<<n
    batch = {3:128,4:64,5:16,6:4}[n]
    seed = 18471120 + n
    rng = np.random.default_rng(seed)
    tab = lagrangians(n-1)
    F = np.empty((count,2,3))
    M = np.empty_like(F)
    Q = np.empty((count,2))
    def block(ib):
        i,b = ib
        x = traces(b)
        sl = slice(i,i+len(b))
        F[sl] = fast(lib,tab,x).max(axis=3)
        M[sl] = np.abs(x[...,1:]).max(axis=(3,4))
        Q[sl] = np.square(x).sum(axis=(2,3,4))/d**2
    with ThreadPoolExecutor(max_workers=threads) as pool:
        for i in range(0,count,threads*batch):
            list(pool.map(block, [(j,haar(rng,min(batch,count-j),d))
                                  for j in range(i,min(count,i+threads*batch),batch)]))
            if n==6 and (i==0 or (i//(threads*batch))%5==0):
                print("N=6",min(count,i+threads*batch),"/",count,time.perf_counter()-start,flush=True)
    assert np.all(F>=M-1e-10) and np.all(F<=d+1e-10) and np.all(Q<=3+1e-10)
    if n==3:
        np.testing.assert_allclose(F,M,rtol=0,atol=1e-12)
    out = HERE / f"exact_N{n}.npz"
    np.savez_compressed(out,F=F,M=M,Q=Q,seed=seed,batch=batch)
    print(out.name, "count",count,"seconds",round(time.perf_counter()-start,2),flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sizes", nargs="*", type=int, choices=list(DEFAULT), default=list(DEFAULT))
    p.add_argument("--count", type=int, help="Override the default per-size count")
    p.add_argument("--threads", type=int, default=3)
    args = p.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        lib = compile_core(tmp)
        try:
            validate(lib)
            for n in args.sizes:
                run(n,args.count or DEFAULT[n],lib,args.threads)
        finally:
            if os.name=="nt":
                import _ctypes
                _ctypes.FreeLibrary(lib._handle)


if __name__=="__main__":
    main()
