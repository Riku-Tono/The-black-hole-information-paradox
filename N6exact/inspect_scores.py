"""Recompute the RMS, deterministic rounding allowance and DP state counts.
Requires Python >=3.10 and NumPy. No DLL, compiler, or other files needed
besides the trial*.npz records. The experiment used two Haar circuits.
"""
from pathlib import Path
from math import prod
import csv, json, os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
root=Path(__file__).resolve().parent
SCALE=16384
def count(n,r):
    v=prod(4**(n-i)-1 for i in range(r))
    q=prod(2**(r-i)-1 for i in range(r))
    assert v%q==0
    return v//q
def counts():
    with (root/"state_counts.csv").open("w",encoding="utf-8",newline="") as f:
        w=csv.writer(f)
        w.writerow(["N","rank","isotropic_groups","signed_states","signed_last_rank"])
        for n in range(2,13):
            for r in range(n):
                num=count(n,r)
                w.writerow([n,r,num,num*2**r,int(r==n-1)])
    assert [count(6,r) for r in range(6)]==[1,4095,1396395,50868675,213648435,103378275]
def correlation_max(u):
    # Independent Pauli transform. For shift t, all phase characters are
    # Walsh rows. Their absolute values are unaffected by factors +/-i or
    # by transposing E. The message Pauli is never the identity.
    d=len(u)
    n=d.bit_length()-1
    half=d//2
    pauli=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex)
    r=np.arange(half)[None,:]
    H=np.array([[1-2*((i&j).bit_count()%2) for j in range(half)] for i in range(half)])
    largest=0.
    for j in range(n):
        g=u.reshape(2**j,2,-1,d)
        for p in pauli:
            y=np.einsum("ab,xbyi->xayi",p,g).reshape(d,d)
            h=(u.conj().T@y).reshape(2,half,2,half)
            m=np.einsum("aij,jkil->akl",pauli,h)
            diag=m[:,r,r^r.T]
            largest=max(largest,float(np.max(abs(diag@H))/d))
    return largest
def inspect():
    n=6
    rows=[]
    for p in sorted(root.glob("trial*.npz")):
        with np.load(p) as f:
            a=f["scores"];u=f["u"]
            assert u.shape==(64,64) and np.isfinite(a).all()
            assert ((a>=.25)&(a<=1)).all()
            diff=float(np.max(abs(u.conj().T@u-np.eye(len(u)))))
            assert diff<1e-11
            assert np.all((a*4-1)*SCALE==np.rint((a*4-1)*SCALE))
            if len(a)!=n:
                print(p.name,"incomplete",len(a),"sites; omitted")
                continue
            cm=correlation_max(u)
            coeff_upper=cm+1e-10
            delta=3*2**(n-1)/4*coeff_upper*((1+2**-24)**(n+4)-1)
            shift=(n-1)/(16*SCALE)
            err=(n+1)/(16*SCALE)+delta
            s=float(a.std(ddof=0))
            rows.append(dict(file=p.name,seed=int(f["seed"]),unitarity_max=diff,corr_max=cm,
                             stored_scores=a.tolist(),common_midpoint_shift=shift,
                             sd=s,sd_error_bound=err,d_three_halves_sd=2**(1.5*n)*s))
    out=dict(trials=rows)
    if rows:
        S=float(np.mean([r["sd"]**2 for r in rows])**.5)
        b=float(np.mean([r["sd_error_bound"]**2 for r in rows])**.5)
        out.update(rms_site_sd=S,rms_error_bound=b,d_three_halves_rms=2**(1.5*n)*S,
                   d_three_halves_rms_error_bound=2**(1.5*n)*b)
    print(json.dumps(out,indent=2))
    (root/"summary.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8")
if __name__=="__main__":
    counts()
    inspect()
