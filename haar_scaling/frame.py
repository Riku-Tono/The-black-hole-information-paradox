"""Independent Haar frames for a rigorous bound on each restricted decoder's variance.
No assumption that distinct blocks of a Haar matrix are independent.
"""
from run_haar import *
from engine import I,X,Y,Z
OPS=np.array([np.kron(p,I) for p in (X,Y,Z)]+[np.kron(I,p) for p in (X,Y,Z)])
def field(w):
    n=len(w);b=8
    # w = G^*G for G of size (d/4,4b), stack 4 groups vertically, whiten the columns.
    y=w.reshape(n,4,b,4,b).transpose(0,1,3,2,4)
    t=np.linalg.inv(np.linalg.cholesky(y[:,range(4),range(4)].sum(1)))
    x=(OPS.reshape(6,16)@y.reshape(n,16,b*b)).reshape(n,6,b,b)
    return (t[:,None]@x@t[:,None].conj().swapaxes(-1,-2)).reshape(n,2,3,b,b)
def sample(rng,d,n):
    # Complex Bartlett decomposition; for d/4 < 4b use the rectangular Gram matrix.
    p=32;r=d//4
    if r<p:
        z=rng.standard_normal((n,r,p,2)).view(complex)[:,:,:,0]/np.sqrt(2)
        return z.conj().swapaxes(-1,-2)@z
    z=np.zeros((n,p,p),complex)
    i,j=np.triu_indices(p,1)
    z[:,i,j]=rng.standard_normal((n,len(i),2)).view(complex)[:,:,0]/np.sqrt(2)
    z[:,range(p),range(p)]=np.sqrt(rng.gamma(r-np.arange(p),size=(n,p)))
    return z.conj().transpose(0,2,1)@z
def rotated(rng,x):
    b=x.shape[-1]
    z=rng.standard_normal((len(x),b,b,2)).view(complex)[:,:,:,0]
    q,r=np.linalg.qr(z)
    a=r.diagonal(axis1=-2,axis2=-1)
    q*=(a/abs(a))[:,None,:]
    return q.conj().transpose(0,2,1)[:,None,None]@x@q[:,None,None]
def contrasts(rng,e,x):
    # Within each trial the two sites have the SAME input frame and basis change.
    contrasts=[]
    for k in (3,2,1):
        if k!=3:
            m=2**(k-1)
            x=x.reshape(-1,2,3,2,2,m,2,2,m).transpose(0,1,2,4,3,5,7,6,8).reshape(-1,2,3,4*m,4*m)
            b=2*m
            x=x[:,:,:,:b,:b]
        pair=np.stack([x,rotated(rng,x)],axis=1)
        c=coeff(pair,k)
        if k==1:
            a=.25*(1+(c[:,:,1:].reshape(-1,9)@ROT.T).max(1))
        else:a=e[k].solve(c,workers=1)[:,1]
        a=a.reshape(len(x),2,2)
        contrasts.append(a[:,:,0]-a[:,:,1])
    return np.array(contrasts)[::-1].transpose(1,0,2)
def run(n,blocks):
    dest=ROOT/'data'/f'frames_N{n}.npy'
    e={k:Engine(k) for k in [2,3]}
    if dest.exists():raw=list(np.load(dest).reshape(-1,250,3,2))
    else:raw=[]
    t=time.perf_counter()
    for i in range(len(raw),blocks):
        rng=np.random.default_rng([8374211,n,i])
        x=field(sample(rng,2**n,250))
        raw.append(contrasts(rng,e,x))
        if (i+1)%40==0 or i+1==blocks:
            a=np.concatenate(raw)
            tmp=dest.with_suffix('.tmp.npy')
            np.save(tmp,a);tmp.replace(dest)
            print(n,len(a),round(time.perf_counter()-t,2),'dS',np.sqrt((a**2).mean((0,2))/2*2**n*np.array([2,4,8])*(1-1/n)), 'ratio',np.mean(a.prod(2),0)/(a**2).mean((0,2)),flush=True)
    for y in e.values():y.close()
def check():
    rng=np.random.default_rng(726)
    z=rng.standard_normal((17,16,32,2)).view(complex)[:,:,:,0]
    a=field(z.conj().swapaxes(-1,-2)@z)
    z=z.reshape(17,16,4,8).transpose(0,2,1,3).reshape(17,64,8)
    v=z@np.linalg.inv(np.linalg.cholesky(z.conj().swapaxes(-1,-2)@z)).conj().swapaxes(-1,-2)
    b=np.stack([v.conj().transpose(0,2,1)@np.kron(p,np.eye(16))@v for p in OPS],axis=1)
    np.testing.assert_allclose(a.reshape(b.shape),b,atol=1e-13,rtol=0)
    print('direct frame comparison',np.max(abs(a.reshape(b.shape)-b)),flush=True)
if __name__=='__main__':
    check()
    for n in [6,8,10,12]:run(n,int(sys.argv[1]))

