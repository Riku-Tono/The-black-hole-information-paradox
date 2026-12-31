"""Exact decoder optimization on Haar circuits. No postselection or shot noise."""
import ctypes as ct
import itertools
import time
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent
I,X,Y,Z = np.array([np.eye(2),[[0,1],[1,0]],[[0,-1j],[1j,0]],np.diag([1,-1])],complex)
def haar(rng,b,n):
    d=2**n
    z=rng.standard_normal((b,d,d))+1j*rng.standard_normal((b,d,d))
    q,r=np.linalg.qr(z)
    v=np.diagonal(r,axis1=-2,axis2=-1)
    return q*(v/np.abs(v))[:,None,:]

@lru_cache(None)
def transform(m):
    # Entries of A (x) E^T. For Hermitian operators, Frobenius product = Tr(h O).
    mat = np.array([X,Y,Z])
    for i in range(1,m):
        mat=np.einsum('aij,bkl->abikjl',mat,np.array([I,X,Y,Z]).transpose(0,2,1)).reshape(-1,2**(i+1),2**(i+1))
    return mat.reshape(len(mat),-1).conj().T.copy()

def corr(u,m):
    b,d,_=u.shape
    n=d.bit_length()-1
    assert d==2**n and 2<=m<=n
    # Keep input A and first m-1 early partners. Sum all other indices.
    a=2**m
    allc=np.zeros((b,n,3,4**m))
    op=transform(m)
    for j in range(n):
        f=u.reshape(b,*([2]*n),a,d//a)
        v=np.moveaxis(f,1+j,1).swapaxes(-1,-2).reshape(b,2,-1,a)
        va,vb=v[:,0],v[:,1]
        ab=va.conj().swapaxes(1,2)@vb
        ba=ab.conj().swapaxes(1,2)
        zz=va.conj().swapaxes(1,2)@va-vb.conj().swapaxes(1,2)@vb
        h=np.stack([ab+ba,-1j*(ab-ba),zz],axis=1)
        parts=(h.reshape(-1,a*a)@op).real.reshape(b,3,3,-1)/d
        allc[:,j,:,a*a//4:]=parts.transpose(0,2,1,3).reshape(b,3,-1)
    return allc

class Engine:
    def __init__(self,m):
        self.m=m
        file=next(p for p in [ROOT/'stabilizer.dll',ROOT/'stabilizer.so',ROOT/'stabilizer.dylib'] if p.exists())
        self.lib=ct.CDLL(str(file))
        p,i=ct.c_void_p,ct.c_int
        self.lib.make_solver.argtypes=[i,p]
        self.lib.make_solver.restype=p
        self.lib.solve.argtypes=[p,i,p,p,i]
        self.lib.solve.restype=None
        self.lib.free_solver.argtypes=[p]
        self.lib.free_solver.restype=None
        self.counts=np.zeros(m,dtype=np.uint32)
        self.ptr=self.lib.make_solver(m,self.counts.ctypes.data)
        if not self.ptr: raise RuntimeError("table construction failed")
    def close(self):
        if self.ptr: self.lib.free_solver(self.ptr)
        self.ptr=None
    def solve(self,c,fast=True,workers=1):
        assert self.ptr and c.shape[-2:]==(3,4**self.m)
        inp=np.ascontiguousarray(c,dtype=np.float64).reshape(-1,3,4**self.m)
        out=np.empty((len(inp),2))
        def process(x,y):
            self.lib.solve(self.ptr,len(x),x.ctypes.data,y.ctypes.data,int(fast))
        if workers==1:
            process(inp,out)
        else:
            with ThreadPoolExecutor(max_workers=workers) as pool:
                list(pool.map(process,np.array_split(inp,workers),np.array_split(out,workers)))
        return out.reshape(*c.shape[:-2],2)

if __name__=='__main__':
    for n,b in [(2,32),(3,32),(4,32),(5,4)]:
        t=time.perf_counter()
        solver=Engine(n)
        print(n,solver.counts,'build',time.perf_counter()-t,flush=True)
        u=haar(np.random.default_rng(789),b,n)
        c=corr(u,n)
        t=time.perf_counter()
        s=solver.solve(c,workers=3)
        print('ms/circuit',round(1000*(time.perf_counter()-t)/b,3),s[0],flush=True)
        other=solver.solve(c[:1,:1],fast=False)
        np.testing.assert_allclose(other,s[:1,:1],atol=1e-12,rtol=0)
        assert (s[:,:,0]<=s[:,:,1]+1.e-12).all()
        solver.close()

