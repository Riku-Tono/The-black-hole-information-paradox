"""Generate new Monte Carlo data. Batches and seeds are fixed, independent by size."""
import argparse
from pathlib import Path
import time
import numpy as np
from engine import Engine, haar, corr

SEED=27010581
# (system outputs, receiver qubits): (trials, batch)
PLAN={(2,2):(50000,500),(3,3):(50000,500),(4,4):(20000,100),(5,5):(1000,20),
      (6,3):(10000,100),(7,3):(5000,50),(8,3):(2000,10)}
def generate(n,m,count,batch,workers,out):
    out.mkdir(exist_ok=True,parents=True)
    seed=[SEED,n,m]
    rng=np.random.Generator(np.random.PCG64(np.random.SeedSequence(seed)))
    path=out/f'n{n}_m{m}.npz'
    if path.exists(): raise FileExistsError(path)
    t=time.perf_counter()
    solver=Engine(m)
    control=Engine(3) if m==n and n>3 else None
    scores=[]
    restricted=[]
    unitarity=0.
    print('start',n,m,count,'tables',solver.counts,flush=True)
    for i in range(0,count,batch):
        u=haar(rng,min(batch,count-i),n)
        err=np.max(abs(u@u.conj().swapaxes(-2,-1)-np.eye(2**n)))
        unitarity=max(unitarity,float(err))
        assert err<1e-11
        c=corr(u,m)
        s=solver.solve(c,workers=workers)
        if control:
            cr=c[...,::4**(n-3)].copy()
            sr=control.solve(cr,workers=workers)
            assert (sr<=s+1.e-11).all()
            restricted.append(sr)
            if i==0: np.testing.assert_allclose(cr,corr(u,3),atol=1e-12,rtol=0)
        if i==0:
            first=u[0].copy()
            np.testing.assert_allclose(s[:1,:1],solver.solve(c[:1,:1],fast=False),atol=1e-12,rtol=0)
        assert np.isfinite(s).all() and s.min()>=.25-1.e-12 and s.max()<=1+1.e-12
        assert (s[:,:,0]<=s[:,:,1]+1.e-12).all()
        scores.append(s)
        if (i//batch)%max(1,count//(batch*10))==0 or i+len(u)==count:
            print('progress',n,i+len(u),round(time.perf_counter()-t,2),'s',flush=True)
        if n==5:
            # Publish complete checkpoints so readers never open a partially written zip.
            tmp=out/'progress5.tmp.npz'
            np.savez(tmp,scores=np.concatenate(scores),first=first,restricted=np.concatenate(restricted))
            tmp.replace(out/'progress5.npz')
    data=dict(scores=np.concatenate(scores),first=first,max_unitarity_error=unitarity,
              seed=seed,batch=batch,n=n,m=m,counts=solver.counts,numpy=np.__version__)
    if control: data['restricted']=np.concatenate(restricted)
    np.savez_compressed(path,**data)
    solver.close()
    if control: control.close()
    print('done',path,round(time.perf_counter()-t,2),'s',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--sizes',type=int,nargs='+',default=list(range(2,9)))
    p.add_argument('--workers',type=int,default=3)
    p.add_argument('--out',type=Path,default=Path('data'))
    p.add_argument('--smoke',action='store_true')
    args=p.parse_args()
    for (n,m),(count,b) in PLAN.items():
        if n in args.sizes:
            generate(n,m,min(count,2) if args.smoke else count,b,args.workers,args.out)

