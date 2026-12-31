"""Independent, exact Haar draws with 3 receiver qubits. Not a full-receiver experiment."""
import sys,time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent))
from engine import Engine,haar,corr
def one(i,n,engine):
    rng=np.random.Generator(np.random.PCG64(np.random.SeedSequence([457901,n,i])))
    u=haar(rng,1,n)
    if i==0:
        err=np.max(abs(u[0]@u[0].conj().T-np.eye(2**n)))
        assert err<1.e-11
        print('unitarity check',n,err,flush=True)
    c=corr(u,3)
    s=engine.solve(c)[0]
    assert np.isfinite(s).all() and np.all(s[:,0]>=.25) and np.all(s[:,1]>=s[:,0]-1e-12) and s.max()<=1
    return s
if __name__=="__main__":
    e=Engine(3)
    (ROOT/'data').mkdir(exist_ok=True)
    for n,trials in [(9,1200),(10,1000)]:
        dest=ROOT/'data'/f'n{n}_m3.npz'
        if dest.exists(): raise FileExistsError(dest)
        t=time.perf_counter()
        scores=[]
        with ThreadPoolExecutor(max_workers=2) as pool:
            for j,v in enumerate(pool.map(lambda i:one(i,n,e),range(trials)),1):
                scores.append(v)
                if j%100==0:
                    print(n,j,round(time.perf_counter()-t,1),flush=True)
        np.savez_compressed(dest,scores=np.stack(scores),n=n,m=3,seed=457901,numpy=np.__version__)
    e.close()

