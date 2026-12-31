"""Additional fully optimized circuits, independent of the original 1000."""
from projection import *
from engine import Engine
import time
def run():
    dest=ROOT/'data'/'extra_N5.npz'
    rng=np.random.default_rng([680933,5])
    engine=Engine(5)
    a=[];q=[];t=time.perf_counter()
    for i in range(25):
        u=haar(rng,10,5)
        q.append(Q(u))
        if dest.exists() and len(np.load(dest)['A'])>i*10:
            a.append(np.load(dest)['A'][i*10:i*10+10]);continue
        a.append(engine.solve(corr(u,5),workers=1)[:,:,1])
        tmp=dest.with_suffix('.tmp.npz')
        np.savez(tmp,A=np.concatenate(a),Q=np.concatenate(q),seed=[680933,5],batch=10)
        tmp.replace(dest)
        print(i+1,round(time.perf_counter()-t,2),flush=True)
    engine.close()
if __name__=='__main__':run()

