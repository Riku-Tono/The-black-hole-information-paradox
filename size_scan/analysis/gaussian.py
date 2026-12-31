"""Gaussian input to the exact 3-qubit optimization. NOT simulated Haar draws.
Rows are independent. Same rows are regrouped across N for efficient checks.
"""
import sys
import numpy as np
from measure import ROOT,save,wilson
sys.path.insert(0,str(ROOT.parent))
from engine import Engine

def main():
    e=Engine(3)
    rng=np.random.default_rng(932100)
    scores=[]
    for i in range(256):
        c=np.zeros((2000,3,64))
        c[:,:,16:]=rng.normal(size=(len(c),3,48))
        y=e.solve(c,workers=2)-.25
        scores.append(y)
        if (i+1)%64==0: print(i+1,flush=True)
    e.close()
    s=np.concatenate(scores)
    print('SD of d(F-1/4) in Gaussian model',s.std(0),'rho',np.corrcoef(s.T)[0,1])
    out=[]
    for n in [3,4,5,6,7,8,9,10,16,32,64,128,256,512]:
        b=len(s)//n
        a=s[:n*b].reshape(b,n,2)
        i,j=a.argmax(axis=1).T
        sw=i!=j
        loss=a[np.arange(b),j,1]-a[np.arange(b),i,1]
        lo,hi=wilson(sw)
        out.append(dict(N=n,groups=b,p=sw.mean(),lo=lo,hi=hi,sd_F=s[:,0].std(),sd_A=s[:,1].std(),
               d_median_loss_switch=np.median(loss[sw]),d_median_in_shape_sd=np.median(loss[sw]/a[sw,:,1].std(1)),
               d_mean_loss=loss.mean(),r=np.corrcoef(s.T)[0,1]))
        print(n,b,sw.mean(),np.median(loss[sw]))
    save('gaussian_control.csv',out)
if __name__=='__main__':main()

