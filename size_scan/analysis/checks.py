"""Independent matrix checks and the same-magic family. Run after larger.py."""
from pathlib import Path
import sys
import numpy as np
from measure import ROOT,save
sys.path.insert(0,str(ROOT.parent))
from engine import haar,Engine,corr,I,X,Y,Z
import validate_direct as direct

def reduced(u,j,m=3):
    n=len(u).bit_length()-1
    keep=[n,j,*range(n+1,n+m)]
    cols=[i for i in range(2*n) if i not in keep]
    psi=u.reshape((2,)*(2*n)).transpose(keep+cols).reshape(2**(m+1),-1)
    rho=((psi@psi.conj().T)/len(u)).reshape(2,2**m,2,2**m)
    return np.einsum('aqr,qirj->aij',direct.XYZI[:3],rho)
def matrix_scores(u):
    p,v=direct._bases(3)
    t=[reduced(u,j) for j in range(len(u).bit_length()-1)]
    return np.array([[direct._fixed(a,p),direct._adaptive(a,3,v)] for a in t])
def matched():
    q=np.arange(8)
    def cx(i,j):
        return np.eye(8)[:,q ^ (((q>>(3-i))&1)<<(3-j))]
    W=cx(3,1)@cx(2,1)@cx(1,3)@cx(1,2)
    rot=lambda p,t: np.cos(t)*np.eye(4)+1j*np.sin(t)*p
    t,h=np.pi/8,np.pi/12
    V=rot(np.kron(X,Z),t)@rot(np.kron(Z,X),h)
    ref=np.kron(I,V)
    a=matrix_scores(ref)
    b=matrix_scores(W@ref)
    u,v=np.cos(2*t),np.cos(2*h)
    expected=np.array([[(1+u*v)/2,np.cos(t-h)**2],[(1+u)/2]*2,[(1+v)/2]*2])
    np.testing.assert_allclose(a,[[1,1],[.25,.25],[.25,.25]],atol=1.e-12,rtol=0)
    np.testing.assert_allclose(b,expected,atol=1.e-12,rtol=0)
    print('same magic, N=3',a,b,flush=True)
    rows=[]
    for n in (3,4,5):
        solver=Engine(n)
        for name,core,target in [('V',ref,a),('W_V',W@ref,b)]:
            U=np.kron(core,np.eye(2**(n-3)))
            scores=solver.solve(corr(U[None],n),workers=2)[0]
            padded=np.vstack([target,np.full((n-3,2),.25)])
            np.testing.assert_allclose(scores,padded,atol=1.e-12,rtol=0)
            for j,(f,g) in enumerate(scores,1):
                rows.append(dict(model=name,N=n,site=j,fixed=f,adapt=g))
        solver.close()
    save('magic_examples.csv',rows)
def larger():
    rows=[]
    for n in (9,10):
        trial=0
        u=haar(np.random.Generator(np.random.PCG64(np.random.SeedSequence([457901,n,trial]))),1,n)[0]
        actual=matrix_scores(u)
        target=np.load(ROOT/'data'/f'n{n}_m3.npz')['scores'][trial]
        np.testing.assert_allclose(actual,target,atol=1.e-12,rtol=0)
        print('dense verification',n,np.max(abs(actual-target)),flush=True)
        rows.append(dict(N=n,trial=trial,sites=n,max_abs_error=np.max(abs(actual-target))))
    save('matrix_check.csv',rows)
if __name__=='__main__':
    if 'larger' in sys.argv:larger()
    else:matched()

