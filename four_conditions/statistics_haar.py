"""Paired, circuit-level bootstrap for the TWO-site experiment. Uses only NPZ files."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
from pathlib import Path
import csv
import numpy as np

ROOT=Path(__file__).resolve().parent
REPS=5000
def save(name,data):
    with (ROOT/name).open('w',encoding='utf-8',newline='') as out:
        writer=csv.DictWriter(out,fieldnames=list(data[0]))
        writer.writeheader()
        writer.writerows(data)

def diff(a):
    return a[:,0]-a[:,1]

def moments(H,D):
    return np.column_stack([D*D,H*D[:,None],H*H])

def evaluate(avg):
    half=(avg.shape[-1]-1)//2
    return avg[...,1+half:] - avg[...,1:half+1]**2/avg[...,:1]

def analyze():
    rows,parts,curves,fits=[],[],{},[]
    for kind,sizes in (('exact',range(3,7)),('peak',range(6,11))):
        for n in sizes:
            d=2**n
            with np.load(ROOT/f'{kind}_N{n}.npz') as rec:
                Q,M=rec['Q'],rec['M']
                assert M.shape==(len(Q),2,3) and Q.shape==(len(M),2)
                assert np.all(M>=0) and np.all(Q<=3+1e-11)
                D=diff(Q)
                if kind=='exact':
                    F=rec['F']
                    assert np.all(F>=M-1e-10)
                    G=F.max(2)
                    S=(F+M).max(2)
                    L=S-G
                    assert np.all(L<=M.max(2)+1e-10) and np.all(L>=M.min(2)-1e-10)
                    scores={'paired': S/(2*d),'both_F': G/d,'increment':L/d}
                else:
                    scores={'peak_only':M.max(2)/d}
            assert all(np.all((0<=v)&(v<=1+1e-12)) for v in scores.values())
            H=np.column_stack([diff(val) for val in scores.values()])
            mom=moments(H,D)
            avg=mom.mean(axis=0)
            V=evaluate(avg)
            beta=(H.T@D)/(D@D)
            r=H-D[:,None]*beta
            np.testing.assert_allclose(V,(r*r).mean(0),rtol=1e-11)
            # Compare the in-sample projection with leave-one-circuit-out residuals.
            leave=(H.T@D-H*D[:,None]) / (D@D-D[:,None]**2)
            Vloo=np.mean((H-D[:,None]*leave)**2,axis=0)
            rng=np.random.default_rng([70437,n,int(kind=='peak')])
            bs=np.empty((REPS,len(scores)))
            for k in range(0,REPS,64):
                ids=rng.integers(0,len(D),size=(min(64,REPS-k),len(D)))
                bs[k:k+len(ids)]=evaluate(mom[ids].mean(1))
            assert np.all(bs>0)
            ci=np.quantile(bs,[.025,.975],axis=0)
            if kind=='exact':
                # 4 V_paired = V_G + V_L + 2 <r_G,r_L>.
                cov=np.mean(r[:,1]*r[:,2])
                np.testing.assert_allclose(V[0],(V[1]+V[2]+2*cov)/4,rtol=1e-11)
                parts.append(dict(N=n,circuits=len(D),d3V=d**3*V[0],d3G_part=d**3*V[1]/4,
                    d3L_part=d**3*V[2]/4,d3cross=d**3*cov/2,
                    axis_changed=np.mean(np.argmax(F,2)!=np.argmax(F+M,2)),
                    V_paired_minus_both_F=V[0]-V[1],
                    paired_diff_ci_low=np.quantile(bs[:,0]-bs[:,1],.025),
                    paired_diff_ci_high=np.quantile(bs[:,0]-bs[:,1],.975)))
            for p,(model,sc) in enumerate(scores.items()):
                if model=="increment":
                    continue
                y=V[p]
                lo,hi=ci[:,p]
                rows.append(dict(model=model,N=n,d=d,circuits=len(D),V=y,lo95=lo,hi95=hi,
                    d3V=d**3*y,d3lo95=d**3*lo,d3hi95=d**3*hi,d2ln_d_V=d**2*np.log(d)*y,
                    alpha=beta[p],Vloo=Vloo[p],mean_h=sc.mean(),D2=np.mean(D**2),
                    D2_reference=9*(d*d-4)*(d*d+12)/(4*d*d*(d*d-1)*(d*d-9))))
                curves.setdefault(model,[]).append((n,np.r_[y,bs[:,p]]))
                print(model,n,len(D),'V %.8g  d^3 V %.4f (%.4f,%.4f) d^2 ln(d) V %.5f'%
                      (y,d**3*y,d**3*lo,d**3*hi,d**2*np.log(d)*y))
    for model,xys in curves.items():
        for offset in range(2):
            sub=xys[offset:]
            ns=np.array([n for n,_ in sub])
            slope=(ns-ns.mean())@np.log2(np.array([x[1] for x in sub]))/np.sum((ns-ns.mean())**2)
            lo,hi=np.quantile(slope[1:],[.025,.975])
            reference=np.polyfit(ns,-2*ns-np.log2(ns*np.log(2)),1)[0]
            row=dict(model=model,N_min=ns[0],N_max=ns[-1],log2_slope=slope[0],lo95=lo,hi95=hi,
                     d2_log_reference_slope=reference,log_e_slope=slope[0]*np.log(2))
            fits.append(row)
            print(model,ns,'log2 slope %.4f (%.4f,%.4f) ref %.4f'%(slope[0],lo,hi,reference))
    save('residual.csv',rows)
    save('decomposition.csv',parts)
    save('slopes.csv',fits)
    return rows,parts,fits

if __name__=='__main__':
    analyze()
