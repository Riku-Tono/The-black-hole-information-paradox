"""Circuit-level summaries and pointwise 95% intervals; NumPy only."""
from pathlib import Path
import argparse
import csv
from itertools import combinations
import numpy as np

Z=1.959963984540054
TOL=1e-10
def wilson(k,n):
    p=k/n
    c=(p+Z**2/(2*n))/(1+Z**2/n)
    w=Z*np.sqrt(p*(1-p)/n+Z**2/(4*n**2))/(1+Z**2/n)
    return (0. if k==0 else max(0.,c-w)),(1. if k==n else min(1.,c+w))
def mean_ci(values):
    # 1 observation per independent unitary, even for overlapping subsets.
    avg=values.mean()
    w=Z*values.std(ddof=1)/np.sqrt(len(values))
    return avg,avg-w,avg+w

def events(s,tol=TOL):
    f,a=s[...,0],s[...,1]
    fs=np.sort(f,axis=1)
    ad=np.sort(a,axis=1)
    gaps=np.minimum(fs[:,-1]-fs[:,-2],ad[:,-1]-ad[:,-2])
    unique=gaps>tol
    switch=unique & (f.argmax(1)!=a.argmax(1))
    rise=((fs[:,1]-fs[:,0]>tol)&(ad[:,-1]-ad[:,-2]>tol)&(f.argmin(1)==a.argmax(1)))
    i,j=np.triu_indices(f.shape[1],1)
    df,da=f[:,i]-f[:,j],a[:,i]-a[:,j]
    inv=((df>tol)&(da<-tol))|((df<-tol)&(da>tol))
    regret=ad[:,-1]-a[np.arange(len(f)),f.argmax(1)]
    return dict(unique=unique,switch=switch,rise=rise,any_pair=inv.any(1),pair=inv.mean(1),
                gaps=gaps,regret=regret,both_gaps_gt_001=switch&(gaps>.01),
                loss_gt_001=switch&(regret>.01),max_fixed=fs[:,-1],max_adapt=ad[:,-1])

def summary(s,group,n,m,sensitivity):
    trials=len(s)
    ev=events(s)
    sw=ev['switch']
    row=dict(group=group,N=n,total_qubits=n*2,receiver=m,trials=trials,
             unique=int(ev['unique'].sum()))
    def binary(key,vals):
        k=int(vals.sum())
        lo,hi=wilson(k,len(vals))
        row.update({key+'_count':k,key:k/len(vals),key+'_lo':lo,key+'_hi':hi})
    def cluster(key,vals):
        avg,lo,hi=mean_ci(vals)
        row.update({key:avg,key+'_lo':lo,key+'_hi':hi})
    for key in ('switch','any_pair','rise','both_gaps_gt_001','loss_gt_001'):
        binary(key,ev[key])
    cluster('random_pair',ev['pair'])
    if n>=3:
        binary('first3',events(s[:,:3])['switch'])
        triples=np.column_stack([events(s[:,idx])['switch'] for idx in combinations(range(n),3)])
        rates=triples.mean(1)
        cluster('random_three',rates)
        cluster('all_minus_three',sw.astype(float)-rates)
    row['median_switch_loss']=float(np.median(ev['regret'][sw]))
    row['median_switch_gap']=float(np.median(ev['gaps'][sw]))
    row['mean_fixed_best']=ev['max_fixed'].mean()
    row['mean_adapt_best']=ev['max_adapt'].mean()
    row['mean_reselect_gain']=ev['regret'][ev['unique']].mean()
    row['min_gap']=ev['gaps'].min()
    for threshold in (1e-12,1e-10,1e-8,1e-6,1e-4,1e-3,.005,.01,.02):
        sensitivity.append(dict(group=group,N=n,receiver=m,trials=trials,threshold=threshold,
          switch_both_gaps=int((sw&(ev['gaps']>threshold)).sum()) if threshold>=TOL else int(events(s,threshold)['switch'].sum()),
          switch_loss=int((sw&(ev['regret']>threshold)).sum())))
    return row

def save_csv(path,rows):
    with path.open('w',newline='',encoding='utf8') as fp:
        fields=list(dict.fromkeys(k for r in rows for k in r))
        writer=csv.DictWriter(fp,fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)

def compare(x,y,metric):
    # Newcombe's hybrid score interval (two independent binomial samples).
    a,b=x[metric],y[metric]
    lo=b-a-np.hypot(b-y[metric+'_lo'],x[metric+'_hi']-a)
    hi=b-a+np.hypot(y[metric+'_hi']-b,a-x[metric+'_lo'])
    return dict(group=x['group'],N1=x['N'],N2=y['N'],metric=metric,difference=b-a,lo=lo,hi=hi)

def summarize(data,out,pilot=False):
    out.mkdir(exist_ok=True,parents=True)
    rows=[]
    sensitivity=[]
    raw={}
    for n in range(2,9):
        m=min(n,3) if n>5 else n
        path=data/f'n{n}_m{m}.npz'
        if pilot and not path.exists():
            if n!=5:continue
            path=data/'progress5.npz'
        with np.load(path) as d:
            s=d['scores']
            assert s.shape[1:]==(n,2)
            raw[(n,m)]=s
            if m>3:raw[(n,3)]=d['restricted']
    for group in ('full','receiver3'):
        for n in range(2,9):
            m=n if group=='full' else 3
            if group=='full' and n>5:continue
            if (n,m) not in raw:continue
            row=summary(raw[(n,m)],group,n,m,sensitivity)
            rows.append(row)
            print(group,n,row['trials'],row['switch_count'],' '.join(f'{row[k]:.5f}' for k in
                  ('switch','any_pair','random_pair','both_gaps_gt_001','loss_gt_001','median_switch_loss','mean_fixed_best','mean_adapt_best')),
                  'three',round(row.get('random_three',0),4),flush=True)
    differences=[]
    for x,y in combinations(rows,2):
        if x['group']!=y['group']:continue
        for key in ('switch','any_pair','both_gaps_gt_001','first3'):
            if key in x:differences.append(compare(x,y,key))
    for n in (4,5):
        if (n,n) in raw:
            delta=events(raw[n,n])['switch'].astype(float)-events(raw[n,3])['switch']
            d,lo,hi=mean_ci(delta)
            differences.append(dict(group='full_minus_receiver3_paired',N1=n,N2=n,metric='switch',difference=d,lo=lo,hi=hi))
    save_csv(out/'HP_size_summary.csv',rows)
    save_csv(out/'HP_size_intervals.csv',differences)
    save_csv(out/'HP_size_thresholds.csv',sensitivity)
    return rows

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--data',type=Path,default=Path('data'))
    p.add_argument('--out',type=Path,default=Path('output'))
    p.add_argument('--pilot',action='store_true')
    args=p.parse_args()
    summarize(args.data,args.out,args.pilot)

