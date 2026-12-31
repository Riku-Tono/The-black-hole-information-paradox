"""Consistency checks including the actual full-precision re-evaluation of a Haar draw."""
from run_haar import *
from engine import corr
def verify():
    e={k:Engine(k) for k in [2,3,4]}
    v={}
    for n in [3,4,6]:
        q=haar(n,0)
        s,h=measure(q,e,keep=True)
        r=q.reshape(len(q),-1,2).transpose(0,2,1).reshape(1,len(q),-1)
        if n==3:
            c=corr(r,n)
            v['k3_vs_engine']=float(abs(s[:,2]-e[3].solve(c)[0,:,1]).max())
        if n==4:
            assert (e[4].solve(corr(r,n))[0,:,1]>=s[:,2]-1.e-12).all()
        # Direct rectangular blocks, with explicit joint-output Pauli matrices
        for k in (1,2,3):
            b=2**k
            ans=[]
            for j in range(n):
                w=q.reshape(len(q),-1,b//2,2).transpose(1,0,3,2).reshape(-1,len(q),b)
                mat=np.stack([np.kron(np.eye(2**j),np.kron(p,np.eye(2**(n-1-j)))) for p in transform(1).T.conj().reshape(3,2,2)])
                a=coeff(w[:,None].conj().swapaxes(-1,-2)@mat[None]@w[:,None],k)
                if k>1:ans.append(e[k].solve(a)[:,1].mean())
                else:ans.append(.25*(1+(a[:,:,1:].reshape(-1,9)@ROT.T).max(1).mean()))
            v[f'block_{n}_{k}']=float(np.max(abs(s[:,k-1]-np.array(ans))))
    assert max(v.values())<1e-12
    for n in (10,12):
        s=np.load(ROOT/'data'/f'k123_N{n}_0.npy')[0]
        q=haar(n,0,True)
        v[f'orthog_FP64_{n}']=float(abs(q[:32]@q[:32].conj().T-np.eye(32)).max())
        a=measure(q,e)
        v[f'max_error_{n}']=float(abs(a-s).max())
        v[f'max_sd_error_{n}']=float(abs(a.std(0)-s.std(0)).max())
        print(v,flush=True)
        assert np.max(abs(a-s))<1.e-6
        del q
    for z in e.values():z.close()
    import json
    (ROOT/'data'/'audit.json').write_text(json.dumps(v,indent=2))
if __name__=='__main__':verify()

