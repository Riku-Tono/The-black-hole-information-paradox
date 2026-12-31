import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import ctypes as ct
from pathlib import Path
import numpy as np
import sys, time
root=Path(__file__).resolve().parent

from reference import haar, corr
lib=ct.CDLL(str(root/"compact.dll"))
lib.dp6.argtypes=[ct.c_int,ct.c_int,ct.c_float,ct.c_void_p,ct.c_void_p,ct.c_int]
lib.dp6.restype=ct.c_int
def solve(n,c,scale=16384,t=3):
    c=np.ascontiguousarray(c,np.float64).reshape(-1,3,4**n)
    out=np.empty(len(c),float)
    status=lib.dp6(n,t,scale,c.ctypes.data,out.ctypes.data,len(out))
    if status!=0: raise RuntimeError(status)
    return out
def bound(n,scale=16384):
    return (n/(8*scale)+3*2**(n-1)/4*((1+2**-24)**(n+4)-1))
def check():
    for n in (4,5):
        d=np.load(root/"reference45.npz")
        u=d[f"first{n}"][None]
        ref=d[f"adaptive{n}"]
        a=solve(n,corr(u,n))
        print("CHECK",n,ref,a,a-ref,bound(n),flush=True)
        assert (abs(a-ref)<=bound(n)).all()
def main(N,sites):
    seed=26617001
    rng=np.random.default_rng(seed)
    n=6
    for i in range(N):
        u=haar(rng,1,n)
        c=corr(u,n)[0]
        path=root/f"trial{i}.npz"
        if path.exists():
            d=np.load(path)
            np.testing.assert_allclose(d['u'],u[0],rtol=0,atol=1e-11)
            u=d['u'][None]
            c=corr(u,n)[0]
            scores=list(d['scores'])
        else: scores=[]
        for j in range(len(scores),sites):
            print("START",i,j,time.asctime(),flush=True)
            a=solve(n,c[j])[0]
            scores.append(a)
            tmp=root/f"tmp_trial{i}.npz"
            np.savez(tmp,seed=seed,u=u[0],scores=scores,bound=bound(n))
            tmp.replace(path)
            print("FINISH",i,j,scores,time.asctime(),flush=True)
if __name__=='__main__':
    if not sys.argv[1:]:check()
    else: main(*map(int,sys.argv[1:]))


