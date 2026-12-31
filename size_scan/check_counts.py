"""Quick verification from per-output fidelities and CSV, without a C++ compiler."""
import csv
import itertools
from pathlib import Path
import numpy as np

def check(out=Path('output'),data=Path('data')):
    with (out/'HP_size_summary.csv').open(encoding='utf8') as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==10
    total=0
    for r in rows:
        n,m=int(r['N']),int(r['receiver'])
        base=n if n<=5 else 3
        with np.load(data/f'n{n}_m{base}.npz') as src:
            v=src['scores' if m==base else 'restricted']
            assert v.shape==(int(r['trials']),n,2)
            if m==base and not (n==3 and r['group']=='receiver3'):
                total+=len(v)
            assert np.isfinite(v).all() and np.min(v[:,:,1]-v[:,:,0])>=-1.e-12
        # All measured pairs in this experiment are separated at 1e-10.
        z=np.sort(v,axis=1)
        min_pair=float(np.diff(z,axis=1).min())
        assert min_pair>1.e-10,(n,m,min_pair)
        ranking=np.argsort(v,axis=1)
        fixed=ranking[:,:,0]
        adapt=ranking[:,:,1]
        switched=fixed[:,-1]!=adapt[:,-1]
        changed=(fixed!=adapt).any(1)
        rose=fixed[:,0]==adapt[:,-1]
        gain=v[np.arange(len(v)),adapt[:,-1],1]-v[np.arange(len(v)),fixed[:,-1],1]
        large=((z[:,-1]-z[:,-2])>.01).all(1)
        for key,val in dict(switch=switched,any_pair=changed,rise=rose,
                            both_gaps_gt_001=switched&large,loss_gt_001=switched&(gain>.01)).items():
            assert int(val.sum())==int(r[key+'_count'])
            assert abs(val.mean()-float(r[key]))<1e-13
        assert np.isclose(np.median(gain[switched]),float(r['median_switch_loss']),rtol=0,atol=1.e-13)
        # From the two rank permutations, evaluate every subset in parallel.
        ranks=np.argsort(ranking,axis=1)
        for k,key in [(2,'random_pair'),(3,'random_three')]:
            if k>n:continue
            groups=list(itertools.combinations(range(n),k))
            s=0
            for j in groups:
                top=np.argmax(ranks[:,j,:],axis=1)
                s+=np.sum(top[:,0]!=top[:,1])
            assert abs(s/len(groups)/len(v)-float(r[key]))<1.e-13
        print(r['group'],n,len(v),int(switched.sum()),'min pair difference',f'{min_pair:.3g}')
    print('Checked',total,'independent draws, 10 summary rows')
    assert total==138000
if __name__=='__main__':
    check()

