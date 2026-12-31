"""Use all E. Fix Z measurements on N-k E, optimize residual k."""
from pathlib import Path
import numpy as np, time, sys, ctypes as ct
from engine import Engine,transform
from itertools import permutations,product
ROOT=Path(__file__).resolve().parent
SEED=63499127
def haar(n,i,check=False):
    d=2**n
    rng=np.random.default_rng([SEED,n,i])
    x=rng.standard_normal((d,d,2),dtype=np.float32 if n>=10 else np.float64).view('F' if n>=10 else 'D')[:,:,0].T
    if n<10 or check:
        q,r=np.linalg.qr(x.astype('D'))
        t=r.diagonal()
    else:
        lib=next((Path(np.__file__).parents[1]/'numpy.libs').glob('libscipy_openblas64*.dll'),None)
        if lib is None:
            q,r=np.linalg.qr(x)
            t=r.diagonal()
        else:
            blas=ct.CDLL(str(lib))
            q=x
            tau=np.empty(d,dtype='F')
            p=ct.c_void_p
            a=ct.c_int64
            for func,args in [('cgeqrf',(102,a(d),a(d))),('cungqr',(102,a(d),a(d),a(d)))]:
                fun=getattr(blas,'scipy_LAPACKE_'+func+'64_')
                fun.restype=a
                info=fun(*args,p(q.ctypes.data),a(d),p(tau.ctypes.data))
                if info!=0:raise ValueError(info)
                if func=='cgeqrf':t=q.diagonal().copy()
    q*=t/abs(t)
    return q
def rotations():
    for idx in permutations(range(3)):
        for signs in product([-1.,1.],repeat=3):
            m=np.eye(3)[list(idx)]*np.array(signs)[:,None]
            if np.linalg.det(m)>0:yield m
ROT=np.array(list(rotations())).reshape(24,9)
def coeff(h,k):
    b=1<<k
    r=(h.reshape(-1,b*b)@transform(k)).real.reshape(-1,3,3,b*b//4)/b
    c=np.zeros((len(r),3,b*b))
    c[:,:,b*b//4:]=r.transpose(0,2,1,3).reshape(len(r),3,-1)
    return c
def reduceblock(h):
    b=h.shape[-1]//2
    return np.stack([h[:,:,:b,:b],h[:,:,b:,b:]],axis=1).reshape(-1,3,b,b)
def measure(q,eng,workers=1,keep=False):
    d=len(q);n=d.bit_length()-1;b=8
    # Haar-invariant column order (measured E, residual E, A); put A before residual E.
    v=np.ascontiguousarray(q.reshape(d,-1,4,2).transpose(1,0,3,2)).reshape(-1,d,b)
    out=np.zeros((n,3))
    trace=[]
    for j in range(n):
        x=v.reshape(d//b,1<<j,2,-1,b)
        a=x[:,:,0].reshape(d//b,-1,b)
        z=x[:,:,1].reshape(d//b,-1,b)
        ac=a.conj().transpose(0,2,1)
        zc=z.conj().transpose(0,2,1)
        ab=ac@z
        ba=ab.conj().transpose(0,2,1)
        h=np.stack([ab+ba,-1j*(ab-ba),ac@a-zc@z],axis=1).astype('D',copy=False)
        if keep:trace.append(h)
        for k in [3,2,1]:
            c=coeff(h,k)
            if k==1:
                sc=.25*(1+(c[:,:,1:].reshape(-1,9)@ROT.T).max(1))
            else:sc=eng[k].solve(c,workers=workers if k==3 and n>=10 else 1)[:,1]
            out[j,k-1]=sc.mean()
            if k>1:
                m=1<<(k-2)
                h=h.reshape(-1,3,2,2,m,2,2,m).transpose(0,1,3,2,4,6,5,7).reshape(-1,3,m*4,m*4)
                h=reduceblock(h)
    assert out.min()>=.25 and out.max()<=1 and (np.diff(out,axis=1)>-1e-10).all()
    return (out,np.array(trace)) if keep else out
def run(n,start,end,workers=2):
    eng={k:Engine(k) for k in [2,3]}
    dest=ROOT/'data'/f'k123_N{n}_{start}.npy'
    dest.parent.mkdir(exist_ok=True)
    data=list(np.load(dest)) if dest.exists() else []
    t=time.perf_counter()
    for i in range(start+len(data),end):
        u=haar(n,i)
        t1=time.perf_counter()
        if i==start:
            print('QR',n,round(t1-t,3),'orthog. sample',np.max(abs(u[:12]@u[:12].conj().T-np.eye(12))),flush=True)
        s=measure(u,eng,workers)
        del u
        if i==start:print('evaluation',n,round(time.perf_counter()-t1,3),s[:2].tolist(),flush=True)
        data.append(s)
        if i%max(1,{6:50,8:20,10:5,12:1}.get(n,1))==0 or i==end-1:
            tmp=dest.with_suffix('.tmp.npy')
            np.save(tmp,np.array(data))
            tmp.replace(dest)
            print(n,i+1,round(time.perf_counter()-t,2),flush=True)
    for e in eng.values():e.close()
if __name__=='__main__':
    for arg in sys.argv[1:]:run(*map(int,arg.split(',')))

