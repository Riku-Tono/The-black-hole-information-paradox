"""Recover the same Haar draws from the supplied seeds; check the exact moment for Q."""
import numpy as np
from pathlib import Path
from engine import haar,corr
ROOT=Path(__file__).resolve().parent
def pairQ(d):return 9*(d*d-4)*(d*d+12)/(4*d*d*(d*d-1)*(d*d-9))
def Q(u):
    b,d,_=u.shape;n=d.bit_length()-1
    result=[]
    for j in range(n):
        w=u.reshape(b,2**j,2,-1,2,d//2)
        a=w[:,:,0].transpose(0,3,1,2,4).reshape(b,-1,d//2)
        z=w[:,:,1].transpose(0,3,1,2,4).reshape(b,-1,d//2)
        p=a.conj().transpose(0,2,1)@z
        q=a.conj().transpose(0,2,1)@a-z.conj().transpose(0,2,1)@z
        result.append(3.-(4*(abs(p)**2).sum((1,2))+(abs(q)**2).sum((1,2)))/(2*d))
    return np.array(result).T
def compute(n):
    src=ROOT.parent/'size_scan'/'data'/f'n{n}_m{n}.npz'
    dest=ROOT/'data'/f'full_N{n}.npz'
    if not dest.exists():
        d=np.load(src);a=d['scores'][:,:,1];batch=int(d['batch'])
        rng=np.random.default_rng(d['seed'])
        result=[]
        for i in range(0,len(a),batch):
            u=haar(rng,min(len(a)-i,batch),n)
            q=Q(u)
            if i==0:
                np.testing.assert_allclose(d['first'],u[0],rtol=0,atol=1e-12)
                np.testing.assert_allclose((corr(u[:1],n)**2).sum((2,3)),q[:1],atol=2e-13,rtol=0)
            result.append(q)
        np.savez_compressed(dest,A=a,Q=np.concatenate(result),batch=batch,seed=d['seed'])
    x=np.load(dest);a=x['A'];q=x['Q']
    r=np.corrcoef((a-a.mean(1,keepdims=True)).ravel(),(q-q.mean(1,keepdims=True)).ravel())[0,1]
    d=2**n
    print(n,len(a),'mean Q',q.mean(),9*d*d/(4*(d*d-1)),'D^2',q.var(1).mean()*2*n/(n-1),pairQ(d),'rho',r,'scaled proj',d**1.5*r*np.sqrt(a.var(1).mean()),flush=True)
if __name__=='__main__':
    for n in range(2,6):compute(n)

