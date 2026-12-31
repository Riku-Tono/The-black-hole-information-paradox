"""Test (10) on the very same circuits for the original and the restricted decoders.
No external or saved DLL is needed. Builds the existing decoder in a temporary directory.
"""
from pathlib import Path
import argparse,csv,sys,time
import os,shutil,subprocess,tempfile
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
import exact

ROOT=Path(__file__).resolve().parent
HAAR=ROOT.parent/'haar_scaling'
O=2*np.ones((3,3))/3-np.eye(3)
STEP=1e-5
L=10.
COUNTS={3:2048,4:1024,5:256}

def build_dp(folder,simd):
    src=HAAR/'stabilizer.cpp'
    shutil.copy2(HAAR/'engine.py',folder)
    if os.name=='nt':
        vs=Path(os.environ['ProgramFiles'])/'Microsoft Visual Studio'
        vc=os.environ.get('VCVARS64') or next(vs.glob('*/*/VC/Auxiliary/Build/vcvars64.bat'))
        flags='/arch:AVX512 /DVECTOR512' if simd else ''
        cmd=(f'call "{vc}" && cl /O2 /nologo /EHsc /std:c++17 /LD /fp:precise {flags} '
             f'"{src}" /link /OUT:stabilizer.dll')
        subprocess.run(cmd,shell=True,cwd=folder,check=True,creationflags=subprocess.CREATE_NO_WINDOW)
    else:
        subprocess.run(['c++','-O3','-std=c++17','-shared','-fPIC',str(src),'-o','stabilizer.so'],cwd=folder,check=True)
    sys.path.insert(0,folder)
    import engine
    assert Path(engine.__file__).parent==Path(folder)
    return engine

def rotate(a):
    return np.einsum('ba,niaq->nibq',O,a)

def direction(x,d):
    def w(a):
        peaks=a[:,:,:,1:]
        top=np.max(np.abs(peaks),axis=(2,3),keepdims=True)
        beta=L*np.sqrt(np.log(d))
        pos=np.exp(beta*(peaks-top))
        neg=np.exp(beta*(-peaks-top))
        out=np.zeros_like(a)
        out[:,:,:,1:]=(pos-neg)/(pos+neg).sum((2,3),keepdims=True)
        return out
    return w(x)-rotate(w(rotate(x)))

def encoding(n):
    m=2**(n-1)
    def ix(p):
        a,b=divmod(p,m)
        r=0
        for i in reversed(range(n-1)):
            r=r*4+(0,3,1,2)[2*((a>>i)&1)+((b>>i)&1)]
        return r
    order=np.argsort([ix(p) for p in range(m*m)])
    sign=np.array([(-1)**((int(p)//m&int(p)%m).bit_count()) for p in order])
    def apply(x):
        z=np.zeros((len(x),3,4,m*m))
        z[:,:,1:,:]=x.transpose(0,2,1,3)[...,order]*sign
        return z.reshape(len(x),3,-1)
    return apply

def run(n,count,core,engine):
    start=time.perf_counter()
    d=2**n
    apply=encoding(n)
    tab=exact.lagrangians(n-1)
    solver=engine.Engine(n)
    chunks=[]
    try:
        with np.load(ROOT/f'exact_N{n}.npz') as z:
            F,M=z['F'],z['M']
            seed,batch=int(z['seed']),int(z['batch'])
        rng=np.random.default_rng(seed)
        assert count%batch==0
        for k in range(0,count,batch):
            u=exact.haar(rng,batch,d)
            x=exact.traces(u)[:,0]
            direction_x=direction(x,d)
            np.testing.assert_allclose(apply(x)/d,engine.corr(u,n)[:,0],atol=1e-12,rtol=0)
            tests=np.concatenate((x-STEP*direction_x,x,x+STEP*direction_x))
            basis=exact.fast(core,tab,tests).max(2)
            peaks=np.abs(tests[...,1:]).max((2,3))
            np.testing.assert_allclose(basis[batch:2*batch],F[k:k+batch,0],atol=1e-12)
            np.testing.assert_allclose(peaks[batch:2*batch],M[k:k+batch,0],atol=1e-12)
            pair=(basis+peaks).max(1)/2
            raw=solver.solve(apply(tests)/d,workers=3)[:,1]
            full=d*(4*raw-1)
            assert np.min(full-basis.max(1))>=-1.e-9
            if k==0:
                np.testing.assert_allclose(solver.solve(apply(tests[:1])/d,fast=False)[:,1],raw[:1],atol=1e-12)
            block=np.column_stack([pair,basis.max(1),full]).reshape(3,batch,3)
            chunks.append(np.diff(block,axis=0)/STEP)
    finally:
        solver.close()
        if os.name=='nt':
            import _ctypes
            _ctypes.FreeLibrary(solver.lib._handle)
    low,high=np.concatenate(chunks,axis=1)
    assert np.min(high-low)>-2e-7
    result=[]
    for name,a,b in zip(('paired','both_F','full'),low.T,high.T):
        mid=(a+b)/2
        err=np.std(mid,ddof=1)/np.sqrt(count)
        row=dict(N=n,d=d,circuits=count,model=name,L=L,step=STEP,mean=mid.mean(),
                 SE=err,secant_low=a.mean(),secant_high=b.mean(),max_gap=max(abs(a-b)))
        print(row,flush=True)
        result.append(row)
    np.savez_compressed(ROOT/f'probe_N{n}.npz',low=low,high=high)
    print('N',n,'elapsed',time.perf_counter()-start,flush=True)
    return result

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--avx512',action='store_true',help='For compatible CPUs and MSVC only.')
    args=parser.parse_args()
    if args.avx512:
        from numpy._core._multiarray_umath import __cpu_features__
        args.avx512=all(__cpu_features__.get(s) for s in ('AVX512F','AVX512DQ','AVX512BW','AVX512VL'))
    with tempfile.TemporaryDirectory() as folder:
        core=exact.compile_core(folder)
        engine=build_dp(folder,args.avx512)
        out=[]
        try:
            for n,count in COUNTS.items():out.extend(run(n,count,core,engine))
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(core._handle)
    with (ROOT/'probe.csv').open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)

if __name__=='__main__': main()
