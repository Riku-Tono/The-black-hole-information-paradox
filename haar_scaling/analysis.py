"""Regenerate all tables using only saved arrays, NumPy and Python."""
import csv,sys,math,json
from pathlib import Path
import numpy as np
from projection import Q,pairQ
ROOT=Path(__file__).resolve().parent
D=ROOT/'data'
R=ROOT/'results'
R.mkdir(exist_ok=True)
B=10000
def save(name,rows):
    with (R/name).open('w',encoding='utf-8',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=rows[0].keys())
        wr.writeheader();wr.writerows(rows)
def sample(n,kind,x):
    v=x.var(1)
    rng=np.random.default_rng([159379,n,1 if kind=='global' else 2])
    if kind=='global' and n==6:
        return np.full((B,1),np.nan)
    dest=ROOT/'cache'
    dest.mkdir(exist_ok=True)
    p=dest/f'{kind}{n}_{len(v)}_{B}.npy'
    if p.exists():return np.load(p)
    block=max(1,min(1000,1000000//len(v)))
    ys=[]
    for i in range(0,B,block):
        tab=rng.integers(len(v),size=(min(block,B-i),len(v)),dtype=np.int32)
        ys.append(v[tab].mean(1)**.5)
    y=np.concatenate(ys);np.save(p,y)
    return y
def fetch(preview):
    for n in range(2,6):
        f=np.load(D/f'full_N{n}.npz')
        a,q=f['A'],f['Q']
        if n==5:
            g=np.load(D/'extra_N5.npz')
            if not preview:assert len(g['A'])==250
            a=np.concatenate((a,g['A']))
            q=np.concatenate((q,g['Q']))
        yield 'global',n,a[:,:,None],q
    paths=sorted((ROOT/'N6exact').glob('trial*.npz')) or sorted((ROOT.parent/'N6exact').glob('trial*.npz'))
    trials=[np.load(p) for p in paths if len(np.load(p)['scores'])==6]
    if not preview:assert len(trials)==2
    score=np.stack([x['scores'] for x in trials])
    q=Q(np.stack([x['u'] for x in trials]))
    yield 'global',6,score[:,:,None],q
    for n,tot in zip((6,8,10,12),(3000,600,240,64)):
        a=np.concatenate([np.load(p) for p in sorted(D.glob(f'k123_N{n}_*.npy')) if 'tmp' not in p.name])
        if not preview:assert len(a)==tot
        yield 'restricted',n,a,None
def run(preview):
    rows=[];fits=[];proj=[];bounds=[];refs=[];draws={}
    gauss={}
    for k in [1,2,3]:
        a=np.load(D/f'normal_k{k}.npy')
        gauss[k]=a.std()
        refs.append(dict(k=k,count=len(a),mean=a.mean(),sigma=a.std(),sigma_se=((a-a.mean())**2).std(ddof=1)/(2*a.std()*np.sqrt(len(a)))))
    for kind,n,a,q in fetch(preview):
        d=2**n
        sd=a.std(1)
        S=np.sqrt((sd**2).mean(0))
        sims=sample(n,kind,a)
        for j,y in enumerate(S):
            model=kind if kind=='global' else f'k{j+1}'
            lo,hi=np.quantile(sims[:,j],[.025,.975]) if not (model=='global' and n==6) else ('','')
            rows.append(dict(model=model,N=n,circuits=len(a),S=y,lo95=lo,hi95=hi,mean_sd=sd[:,j].mean(),mean_score=a[:,:,j].mean(),dS=d*y,d32S=d**1.5*y,sd_numeric_bound=4.11e-5 if model=='global' and n==6 else '',control_asymptotic=gauss[j+1]*np.sqrt(1-1/n)/d if model!='global' else '',conjecture_060=0.60/d**1.5 if model=='global' else ''))
            draws.setdefault(model,[]).append((n,y,sims[:,j]))
            print(model,n,len(a),'S',y,'95%',lo,hi,'d^1.5 S',d**1.5*y,'d S',d*y,flush=True)
        if kind=='global':
            x=a[:,:,0];xc=x-x.mean(1,keepdims=True);qc=q-q.mean(1,keepdims=True)
            rho=(xc*qc).mean()/np.sqrt((xc*xc).mean()*(qc*qc).mean())
            proj.append(dict(N=n,circuits=len(x),meanQ=q.mean(),meanQ_theory=9*d*d/(4*(d*d-1)),meanD2=2*n*q.var(1).mean()/(n-1),meanD2_theory=pairQ(d),rho=rho,rho2=rho*rho,scaled_total=d**1.5*S[0],scaled_projection=d**1.5*S[0]*abs(rho),scaled_residual=d**1.5*S[0]*np.sqrt(1-rho*rho)))
            if n==6:
                save('pilot6.csv',[dict(trial=i,**{f'A{p+1}':v for p,v in enumerate(xi)},s=xi.std(),scaled_s=xi.std()*512) for i,xi in enumerate(x)])
                if len(x)==2:
                    lower=0.05**.25*np.sqrt(np.prod(np.maximum(0,x.std(1)-4.11e-5)))
                    upper=1/(2*np.sqrt(d*(d-1)))
                    save('pilot_interval.csv',[dict(N=6,S=S[0],conservative95_lower=lower,deterministic_upper=upper)])
        else:
            y=np.load(D/f'frames_N{n}.npy')
            for k in [1,2,3]:
                b=2**k
                r=y[:,k-1]
                v=(r*r).sum(1)/4
                u=r.prod(1)/2
                e=(b+1)/(d-b+1)
                ends=np.stack([v-e*u,v+e*u])
                scale=(1-1/n)*b/d
                lo,hi=np.sqrt(np.maximum(0,scale*(ends.mean(1)+np.array([-1,1])*1.95996398454*ends.std(1,ddof=1)/len(v)**.5)))
                bounds.append(dict(N=n,k=k,frames=len(v),single_block_v=v.mean(),same_span_u=u.mean(),eps=e,lo_with_SE=lo,hi_with_SE=hi,S_direct=S[k-1],gaussian_limit_at_N=gauss[k]*np.sqrt(1-1/n)/d))
    for kind,arr in draws.items():
        def regression(subset,label,uncertain=True):
            ns=np.array([x[0] for x in subset])
            y=np.array([x[1] for x in subset])
            w=(ns-ns.mean())/np.sum((ns-ns.mean())**2)
            slope=np.log(y)@w
            lo,hi=np.quantile(w@np.log(np.stack([x[2] for x in subset])),[.025,.975]) if uncertain else (np.nan,np.nan)
            fits.append(dict(model=kind,points=label,ln_slope=slope,lo95=lo,hi95=hi,log2_slope=slope/math.log(2),lo95_log2=lo/math.log(2),hi95_log2=hi/math.log(2),ln_intercept=np.log(y).mean()-slope*ns.mean()))
            print(fits[-1])
        if kind=='global':
            regression(arr[:-1],'2-5')
            regression(arr,'2-6_pilot',False)
            regression(arr[1:-1],'3-5')
            delta=arr[1][2]*8**1.5-arr[0][2]*4**1.5
            print('C3-C2 95%',np.quantile(delta,[.025,.975]))
            (R/'C3_minus_C2.json').write_text(json.dumps(np.quantile(delta,[.025,.975]).tolist()))
        else:
            regression(arr,'6,8,10,12')
            regression(arr[1:],'8,10,12')
    for n in (6,8,10,12):
        d=2**n
        print('forecast',n,.6/d**1.5)
    save('SD.csv',rows);save('slopes.csv',fits);save('projection.csv',proj);save('frame_band.csv',bounds);save('gaussian.csv',refs)
if __name__=='__main__':run('--preview' in sys.argv)

