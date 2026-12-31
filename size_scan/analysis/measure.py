"""Paired analysis of real Haar trials. Python 3.13 and NumPy, no DLL needed."""
from pathlib import Path
import csv, math
import numpy as np
ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results'
OUT.mkdir(exist_ok=True)
z=1.95996398454
def wilson(s):
    n=len(s); p=float(s.mean()); t=z*z/n
    h=z*math.sqrt((p*(1-p)+t/4)/n)
    return (p+t/2-h)/(1+t),(p+t/2+h)/(1+t)
def save(name,rows):
    with (OUT/name).open('w',encoding='utf-8',newline='') as fp:
        wr=csv.DictWriter(fp,fieldnames=list(rows[0]))
        wr.writeheader();wr.writerows(rows)
def datasets():
    for n in range(2,11):
        src=(ROOT.parent if n<9 else ROOT)/'data'/f'n{n}_m{n if n<=5 else 3}.npz'
        if not src.exists():continue
        with np.load(src) as d:
            if n<=5:yield 'full',n,d['scores']
            if n>=3:yield 'm3',n,d['scores' if n==3 or n>=6 else 'restricted']
def proxy(n,r,order=64):
    # Independent bivariate normal scores, correlated within the site.
    nodes,w=np.polynomial.hermite.hermgauss(order)
    x=np.sqrt(2)*nodes[:,None]; y=r*x+np.sqrt(1-r*r)*np.sqrt(2)*nodes[None,:]
    cdf=lambda t:.5+.5*np.vectorize(math.erf)(t/np.sqrt(2))
    h=cdf(x)*cdf(y)
    t,g=np.polynomial.legendre.leggauss(36)
    for l,wt in zip(t,g):
        s=(l+1)*r/2
        h+=r/2*wt*np.exp(-(x*x-2*s*x*y+y*y)/(2*(1-s*s)))/(2*np.pi*np.sqrt(1-s*s))
    return 1-n*np.sum(w[:,None]*w[None,:]*h**(n-1))/np.pi

def describe(group,n,x):
    b=len(x)
    f,a=x.transpose(2,0,1)
    row=np.arange(b)
    i=f.argmax(1);j=a.argmax(1)
    sw=i!=j
    loss=a[row,j]-a[row,i]
    delta=a-f
    gain=(delta-delta[row,i,None])-(f[row,i,None]-f)
    np.testing.assert_allclose(loss,gain.max(1),atol=1.e-14,rtol=0)
    assert (sw==(gain.max(1)>1e-10)).all()
    xc=x-x.mean(axis=1,keepdims=True)
    s=(xc**2).mean(axis=1)**.5
    S=((s*s).mean(0))**.5
    se=(s*s).std(0,ddof=1)/(2*np.sqrt(b)*S)
    r=(xc[:,:,0]*xc[:,:,1]).mean()/S.prod()
    sd_delta=np.sqrt(np.mean(np.var(delta,axis=1)))
    u,v=np.triu_indices(n,k=1)
    inv=((f[:,u]-f[:,v])*(a[:,u]-a[:,v])<0)
    q=inv.mean()
    if n>=3:
        both_below=(f[:,None,:]<f[:,:,None]) & (a[:,None,:]<a[:,:,None])
        k=both_below.sum(2)
        triple=1-(k*(k-1)/2).sum(1)/math.comb(n,3)
    gap=np.diff(np.sort(x,axis=1)[:,-2:,:],axis=1)[:,0].min(axis=1)
    assert gap.min()>1e-10
    Z=xc/s[:,None,:]
    assert np.array_equal(Z.argmax(1),x.argmax(1))
    np.testing.assert_allclose(loss/s[:,1],Z[row,j,1]-Z[row,i,1],atol=1.e-13,rtol=1.e-13)
    L=loss[sw]
    sl=np.sort(L)
    left=max(0,math.floor(len(sl)/2-z*math.sqrt(len(sl))/2)-1)
    right=min(len(sl)-1,len(sl)-1-left)
    approx=proxy(n,r)
    assert abs(approx-proxy(n,r,100))<1.e-6
    lo,hi=wilson(sw)
    out=dict(group=group,N=n,trials=b,switched=int(sw.sum()),p=sw.mean(),p_lo=lo,p_hi=hi,
            rms_sd_fixed=S[0],rms_sd_adapt=S[1],rms_se_fixed=se[0],rms_se_adapt=se[1],
            mean_sd_fixed=s[:,0].mean(),mean_sd_adapt=s[:,1].mean(),d_rms_fixed=S[0]*2**n,d_rms_adapt=S[1]*2**n,
            centered_r=r,kendall_tau=1-2*q,pair_reversal=q,random_3=triple.mean() if n>=3 else '',
            random_3_se=triple.std(ddof=1)/np.sqrt(b) if n>=3 else '',
            gaussian_pair=math.acos(r)/math.pi,gaussian_p=approx,independent_p=1-1/n,
            gain_sd=sd_delta,mean_decoder_gain=delta.mean(),mean_best_difference=(a.max(1)-f.max(1)).mean(),
            mean_reselect=loss.mean(),conditional_mean=L.mean(),conditional_median=np.median(L),
            median_lo=sl[left],median_hi=sl[right],conditional_median_over_rms=np.median(L)/S[1],
            conditional_mean_over_rms=L.mean()/S[1],conditional_median_in_site_sd=np.median(L/s[sw,1]),
            mean_range_fixed=np.ptp(f,axis=1).mean(),mean_range_adapt=np.ptp(a,axis=1).mean(),
            min_lead=gap.min(),tolerance_1e8=int((sw&(gap>1e-8)).sum()),
            gap_gt_1e4=int((sw&(gap>1e-4)).sum()),gap_gt_1e3=int((sw&(gap>1e-3)).sum()),
            gain_gt_1e3=int((loss>1e-3).sum()),gain_gt_1e2=int((loss>1e-2).sum()),
            switch_half1=sw[:b//2].mean(),switch_half2=sw[b//2:].mean())
    np.testing.assert_allclose(out['mean_reselect'],out['p']*S[1]*out['conditional_mean_over_rms'])
    print(group,n,b,*(f'{out[k]:.6g}' for k in ['p','rms_sd_fixed','rms_sd_adapt','d_rms_adapt','centered_r',
          'gaussian_p','conditional_median','conditional_median_over_rms','conditional_median_in_site_sd','mean_reselect','mean_decoder_gain']),flush=True)
    return out
def main():
    rows=[describe(*t) for t in datasets()]
    save("measurements.csv",rows)
    differences=[]
    for g in ('full','m3'):
        rs=[r for r in rows if r['group']==g]
        for a,b in zip(rs,rs[1:]):
            diff=b['p']-a['p']
            lo=diff-math.hypot(b['p']-b['p_lo'],a['p_hi']-a['p'])
            hi=diff+math.hypot(b['p_hi']-b['p'],a['p']-a['p_lo'])
            differences.append(dict(group=g,from_N=a['N'],to_N=b['N'],p_diff=diff,lo=lo,hi=hi,
                 ratio_sd=b['rms_sd_adapt']/a['rms_sd_adapt'],
                 ratio_median=b['conditional_median']/a['conditional_median'],
                 ratio_shape=b['conditional_median_over_rms']/a['conditional_median_over_rms']))
    save('differences.csv',differences)
    save('bounds.csv',[dict(N=n,rms_upper=math.sqrt(2)/2**n,expected_range_upper=4*math.sqrt(math.log(n))/2**n,
             range_upper_95=4*math.sqrt(math.log(40*n))/2**n,
             clifford_rms=math.sqrt((n-1)/n*(279+261*4**(2-n))/(4096*(1-4**(-n))))) for n in range(2,31)])
if __name__=='__main__':main()

