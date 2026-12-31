"""Recheck all numerical tables and the main score conventions without compilation."""
import csv
import os
from pathlib import Path
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
import exact,peak

root=Path(__file__).resolve().parent
def rows(name):
    with (root/name).open(encoding="utf-8") as file:
        return list(csv.DictReader(file))
def match(a,b):
    np.testing.assert_allclose(a,b,rtol=1.e-10,atol=1.e-13)

def check():
    for row in rows("residual.csv"):
        n=int(row['N'])
        model=row['model']
        ispeak=model=='peak_only'
        with np.load(root/(('peak_' if ispeak else 'exact_')+f'N{n}.npz')) as z:
            d=2**n
            M=z['M']
            Q=z['Q']
            if ispeak:
                h=M.max(2)/d
            else:
                F=z['F']
                h=F.max(2)/d if model=='both_F' else (F+M).max(2)/(2*d)
                rng=np.random.default_rng(int(z['seed']))
                u=exact.haar(rng,int(z['batch']),d)[0]
                a,b=peak.peaks(u)
                match(M[0],a)
                match(Q[0],b)
            D=Q[:,0]-Q[:,1]
            H=h[:,0]-h[:,1]
            alpha=np.linalg.lstsq(D[:,None],H,rcond=None)[0][0]
            r=H-alpha*D
            v=np.mean(r**2)
            match(alpha,float(row['alpha']))
            match(v,float(row['V']))
            match(d**3*v,float(row['d3V']))
            match(np.mean((r/(1-D**2/(D@D)))**2),float(row['Vloo']))
            assert float(row['lo95'])<v<float(row['hi95'])
    for row in rows('decomposition.csv'):
        match(float(row['d3V']),sum(float(row[k]) for k in ['d3G_part','d3L_part','d3cross']))
    for row in rows('probe.csv'):
        j=['paired','both_F','full'].index(row['model'])
        with np.load(root/('probe_N'+row['N']+'.npz')) as p:
            a,b=p['low'][:,j],p['high'][:,j]
            assert np.min(b-a)>-2.e-7
            match(np.mean((a+b)/2),float(row['mean']))
            match(np.std((a+b)/2,ddof=1)/len(a)**0.5,float(row['SE']))
    print("PASS: independent projection, leave-one-out, two-site M and Q, decomposition, directional tests")
if __name__=='__main__':check()
