"""Gaussian support-function reference, independent of all Haar experiments."""
from run_haar import *
def generate(k,count=250000):
    dest=ROOT/'data'/f'normal_k{k}.npy'
    if dest.exists():return
    rng=np.random.default_rng([248871,k])
    t=time.perf_counter()
    e=Engine(k) if k>1 else None
    out=[]
    for i in range(count//1000):
        b=4**k
        c=np.zeros((1000,3,b))
        c[:,:,b//4:]=rng.standard_normal((len(c),3,3*b//4))
        if k==1:
            y=(c[:,:,1:].reshape(-1,9)@ROT.T).max(1)*.25
        else:
            y=e.solve(c)[:,1]-.25
        out.append(y)
    vals=np.concatenate(out)
    print(k,len(vals),vals.mean(),vals.std(),time.perf_counter()-t,flush=True)
    np.save(dest,vals)
    if e:e.close()
if __name__=='__main__':
    for k in (1,2,3):generate(k)

