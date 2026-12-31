"""Haar and Pauli transforms extracted verbatim from size_scan/engine.py."""
from functools import lru_cache
import numpy as np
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


