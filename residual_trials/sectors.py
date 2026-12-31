"""Check the bidegree-(2,2) moments and quantify the remaining quadratic projection."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
from pathlib import Path
import sys,csv
import numpy as np
out=Path(__file__).resolve().parent
root=out.parent
sys.path.insert(0,str(root/"haar_scaling"))
from projection import haar,Q,pairQ
from engine import corr,X,Y,Z

def symbolic():
    from moments import m,pi,d,e,s
    q=m(1/(16*d**2),pi)
    x=m(-1/(4*d**3),(1,0,2,3))
    r=m(1/d**4,e)
    assert s.simplify(q-9*(d**2-4)*(d**2+12)/(4*d**2*(d**2-1)*(d**2-9)))==0
    assert s.simplify(x/q-28/(d**2+12))==0
    assert s.simplify(r/q-16/d**2)==0
    v=s.factor(r-x*x/q)
    assert s.simplify(v-36*(d**2-16)*(d**2-4)/(d**4*(d**2-1)*(d**2+12)))==0
    print('D2=',q,'DJ=',x,'J2=',r,'B2=',v,flush=True)

def read_small(n):
    paths=[root/"haar_scaling"/"data"/f"full_N{n}.npz"]
    if n==5:paths.append(root/"haar_scaling"/"data"/"extra_N5.npz")
    for path in paths:
        with np.load(path) as z:
            a,q=z['A'],z['Q']
            rng=np.random.default_rng(z["seed"])
            b=int(z['batch'])
        for i in range(0,len(a),b):
            u=haar(rng,min(b,len(a)-i),n)
            np.testing.assert_allclose(Q(u),q[i:i+b],rtol=0,atol=1e-12)
            yield u,a[i:i+b],q[i:i+b]

def read_pilot():
    paths=[root/"N6exact"/f"trial{i}.npz" for i in range(2)]
    paths.extend([out/f"trial{i}.npz" for i in range(2,4)])
    for p in paths:
        if not p.exists():continue
        with np.load(p) as z:
            if len(z["scores"])!=6: continue
            u=z["u"][None]
            yield u,z["scores"][None],Q(u)

def direct(u,n):
    d=2**n
    r=np.zeros((len(u),n))
    for j in range(n):
        v=np.moveaxis(u.reshape(len(u),*([2]*n),2,d//2),j+1,1)
        v=v.reshape(len(u),2,-1,2,d//2).transpose(0,1,3,2,4).reshape(len(u),2,2,-1)
        gram=np.einsum("biax,bkcx->biakc",v.conj(),v)
        for p in [X,Y,Z]:
            for x in [X,Y,Z]:
                r[:,j]+=(np.einsum("biakc,ik,ca->b",gram,p,x).real/d)**2
    return r

def projections(n):
    d=2**n
    blocks=[]
    for u,a,q in (read_small(n) if n<6 else read_pilot()):
        r=direct(u,n)
        if not blocks and n<=5:
            c=corr(u[:1],n)
            np.testing.assert_allclose((c*c).sum((2,3)),q[:1],rtol=0,atol=1e-12)
            np.testing.assert_allclose((c[:,:,:,d*d//4::d*d//4]**2).sum((2,3)),r[:1],rtol=0,atol=1e-12)
        blocks.append(np.stack([4*a,q,r],axis=-1))
    x=np.concatenate(blocks)
    x-=x.mean(axis=1,keepdims=True)
    mat=2*np.einsum('bja,bjc->bac',x,x)/(n-1)
    g=mat.mean(axis=0)
    def stats(g):
        s=g[...,0,0]-g[...,0,1]**2/g[...,1,1]
        if n==2:return s,0*s,0*s,0*s
        t=g[...,2,2]-g[...,1,2]**2/g[...,1,1]
        z=g[...,0,2]-g[...,0,1]*g[...,1,2]/g[...,1,1]
        return s,z/t,z*z/t,t
    s,b,z,t=stats(g)
    l,h='',''
    if 2<n<6:
        # Delete-one-circuit jackknife standard error.
        influence=(len(mat)-1)*(b-stats((len(mat)*g-mat)/(len(mat)-1))[1])
        se=influence.std(ddof=1)/np.sqrt(len(mat))
        l,h=b-1.96*se,b+1.96*se
    return dict(N=n,circuits=len(x),d3_resid=d**3*s,d3_quadratic=d**3*z,
                d3_remainder=d**3*(s-z),quadratic_fraction=z/s,b=b if n>2 else '',b_lo=l,b_hi=h,
                b_over_sqrtd=b/np.sqrt(d) if n>2 else '',D2=g[1,1],D2_exact=pairQ(d),DJ=g[1,2],
                DJ_exact=pairQ(d)*28/(d*d+12),J2=g[2,2],J2_exact=pairQ(d)*16/d**2,
                B2_empirical=t,B2_exact=36*(d*d-16)*(d*d-4)/(d**4*(d*d-1)*(d*d+12)))

if __name__=='__main__':
    symbolic()
    rows=[]
    for n in range(2,7):
        row=projections(n)
        rows.append(row)
        print(row,flush=True)
    with (out/'quadratic.csv').open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
