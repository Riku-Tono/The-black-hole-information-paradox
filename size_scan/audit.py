"""Independent checks of stored trials. Run from the size_scan directory."""
from pathlib import Path
from itertools import product
from functools import lru_cache
from io import BytesIO
import json
import argparse
import numpy as np
from engine import Engine, haar, corr
import validate_direct as direct

@lru_cache(None)
def labels(m):
    return np.array([direct._kron(w) for w in product((direct.I,direct.X,direct.Y,direct.Z),repeat=m)])

def receiver(u,j,m):
    n=len(u).bit_length()-1
    keep=[n,j,*range(n+1,n+m)]
    discard=[p for p in range(2*n) if p not in keep]
    psi=u.reshape((2,)*(2*n)).transpose(keep+discard).reshape(2**(m+1),-1)
    rho=((psi@psi.conj().T)/len(u)).reshape(2,2**m,2,2**m)
    return np.einsum('aqr,qirj->aij',direct.XYZI[:3],rho)

def fixed_dense(t):
    # Compute signs of iXZ by comparing one nonzero entry per matrix product.
    p=labels(5)
    x,y,z=np.einsum('aij,kji->ak',t,p).real
    shift=np.abs(p[:,0]).argmax(1)
    idx=np.arange(len(p))
    result=0.
    for a in idx[1:]:
        b=a^idx
        c=shift[b]
        sign=(1j*p[a,0,shift[a]]*p[idx,shift[a],c]*np.conj(p[b,0,c])).real
        mask=sign!=0
        yy=sign[mask]*y[b[mask]]
        zz=z[mask]
        for sx,sz in product((-1.,1.),repeat=2):
            result=max(result,(sx*x[a]+sx*sz*yy+sz*zz).max())
    return .25*(1+result)

def first_split(u,workers):
    # 1023 choices × both eigenvalues, followed by an independent 4-wire problem.
    # The projected correlations are unnormalized. Subtract the common 1/4.
    _,v=direct._bases(5)
    op=labels(4).reshape(256,256).conj().T.copy()
    solver=Engine(4)
    out=[]
    for j in range(5):
        t=receiver(u,j,5)
        f=fixed_dense(t)
        q=v[:,None]
        w=q.conj().swapaxes(-2,-1) @ t @ q
        c=(w.reshape(-1,256)@op).real.reshape(len(v),3,256)
        a=solver.solve(c,workers=workers)[:,1]
        a=.25+(a-.25).reshape(-1,2).sum(1).max()
        out.append([f,a])
        print('N5 split checked',j+1,f,a,flush=True)
    solver.close()
    return np.array(out)

def validate(data,out,sizes,workers):
    results={}
    def check(key,test,reference):
        err=float(np.max(np.abs(test-reference)))
        assert err<1.e-11,(key,err)
        results[key]=dict(candidates=int(test.size//2),max_abs_error=err)
        print(key,results[key],flush=True)
    prior=data/'prior80.npz'
    if prior.exists() and 3 in sizes:
        with np.load(prior) as old:
            s=Engine(3)
            check('previous_study',s.solve(corr(old['U'],3)),np.stack([old['fixed'],old['adaptive']],-1))
            s.close()
    for n in sizes:
        m=n if n<=5 else 3
        path=data/f'n{n}_m{m}.npz'
        if not path.exists():
            assert n==5
            path=data/'progress5.npz'
        # Keep one immutable copy while doing the dense-matrix calculation.
        with np.load(BytesIO(path.read_bytes())) as d:
            u,score=d['first'],d['scores'][0]
            if n<=4:
                check(f'direct_n{n}',direct.solve(u),score)
            if n==5:
                check('split_n5',first_split(u,workers),score)
            if n>3:
                p,v=direct._bases(3)
                t=[receiver(u,j,3) for j in range(n)]
                val=np.array([[direct._fixed(a,p),direct._adaptive(a,3,v)] for a in t])
                check(f'direct_m3_n{n}',val,d['restricted'][0] if n<=5 else score)
    out.write_text(json.dumps(results,indent=2)+'\n',encoding='utf8')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--data',type=Path,default=Path('data'))
    p.add_argument('--out',type=Path,default=Path('audit.json'))
    p.add_argument('--sizes',type=int,nargs='+',default=list(range(2,9)))
    p.add_argument('--workers',type=int,default=1)
    a=p.parse_args()
    validate(a.data,a.out,a.sizes,a.workers)

