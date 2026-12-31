#!/usr/bin/env python3
"""Hayden–Preskill 型回路で非 Clifford 回転を E だけへ移せない場合を検査。
Python 3.9+ と NumPy。添付 hp_three_outputs.py の回路規約と上界を一般化。
単独実行  python hp_nonmovable.py
CSV 出力  python hp_nonmovable.py --csv hp_sweep.csv
角度は exp(+i θ P) の θ を度で指定。添字は回路では 1 始まり。
出力ごとに同じ状態を別々に用意。事後選択せず全測定枝の寄与を合計。
"""
import argparse
import csv
import math
from functools import lru_cache
from itertools import product
import numpy as np

TOL = 2e-10
I = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], complex)
Z = np.diag([1., -1.]).astype(complex)
Y = 1j*X@Z
P = dict(zip("IXYZ", (I, X, Y, Z)))
BELL = np.array([1, 0, 0, 1], complex) / math.sqrt(2)
PHI = np.outer(BELL, BELL.conj())

def check(x,y):
    np.testing.assert_allclose(x,y,atol=TOL,rtol=0)

def kron(*ops):
    t=1.
    for op in ops:
        t=np.kron(t,op)
    return t

@lru_cache(None)
def word(label):
    return kron(*(P[a] for a in label))

def zset(n,sites):
    return word(''.join('Z' if j in sites else 'I' for j in range(1,n+1)))

def rotation(axis,degrees):
    t=math.radians(degrees)
    return math.cos(t)*np.eye(len(axis)) + 1j*math.sin(t)*axis

def cnot_circuit(n,operations):
    # operations はゲートを適用する時系列順
    index=np.arange(2**n)
    for c,t in operations:
        index ^= ((index >> (n-c)) & 1) << (n-t)
    return np.eye(2**n)[:,index]

def W(n):
    # n=4 のみ４番を内部に残す。n=3,5 では全出力が候補。
    return cnot_circuit(n,[(1,k) for k in range(2,n+1)] +
                          [(k,1) for k in range(2,n+1) if not(n==4 and k==4)])

@lru_cache(None)
def base(n,j):
    # レジスターの順は j,E2,...,En。最初の線を残す。
    others=set(range(2,n+1))
    ops=[]
    if j==1:
        pairs=[(2,3)] if n<5 else [(2,3),(4,5)]
        ops.extend(pairs)
        z={t for _,t in pairs}
        x=others-z
    else:
        x,z=others-{j},{j}
    ops.extend((1,t) for t in sorted(x))
    ops.extend((c,1) for c in sorted(z))
    return cnot_circuit(n,ops)

def pair_state(U,n):
    # n 個のベル対の片側に U。並びは Q,出力1,...,出力n,E2,...,En
    order=[n]+list(range(n))+list(range(n+1,2*n))
    return U.reshape((2,)*(2*n)).transpose(order)/math.sqrt(2**n)

def reduce_to(psi,keep):
    order=keep+[k for k in range(psi.ndim) if k not in keep]
    a=psi.transpose(order).reshape(2**len(keep),-1)
    return a@a.conj().T

def entropy(rho):
    w=np.linalg.eigvalsh(rho)
    w=w[w>1e-13]
    return -np.dot(w,np.log2(w))

def bell_prob(rho,gate):
    # = Tr[(Φ_Q,out ⊗ I)(I⊗gate)ρ(I⊗gate)†]。gate は未正規化の Kraus 演算子でもよい。
    n=len(gate)//2
    a=gate.reshape(2,n,2*n).transpose(1,0,2).reshape(n,4*n)/math.sqrt(2)
    return float(np.einsum("ki,ij,kj->",a,rho,a.conj(),optimize=True).real)

def pauli_coeffs(O,n):
    # O = Σ coeff[Pauli] Pauli。1サイトずつ基底変換する。
    transform=np.stack(list(P.values())).reshape(4,4).conj()/2
    a=O.reshape((2,)*(2*n)).transpose([b for i in range(n) for b in (i,i+n)])
    a=a.reshape((4,)*n)
    for _ in range(n):
        a=np.tensordot(a,transform,axes=(0,1))
    return a

def anticommutes(a,b):
    return sum(i*j!=0 and i!=j for i,j in zip(a,b))%2

def bounds(rho,n):
    # Tr ρ(σ_a^T ⊗ p)。転置の符号は絶対値の上界には影響しない。
    vals=np.abs(pauli_coeffs(rho,n+1)[1:])*(2**(n+1))
    fixed=(1+vals.reshape(3,-1).max(axis=1).sum())/4
    # Choi 状態が純スタビライザーの混合なら、各成分で非ゼロの項は互いに可換。
    # 転置や因子の並べ替えは可換性を保つ。重み付き可換集合の最大値を求める。
    terms=[((int(idx[0])+1,)+tuple(map(int,idx[1:])),float(vals[tuple(idx)]))
           for idx in np.argwhere(vals>1e-12)]
    if len(terms)>24:
        raise ValueError("この全探索は小さい例に限定")
    links=[sum(1<<j for j,(b,_) in enumerate(terms)
               if j!=i and not anticommutes(a,b)) for i,(a,_) in enumerate(terms)]
    @lru_cache(None)
    def best(mask):
        if not mask:
            return 0.
        bit=mask & -mask
        i=bit.bit_length()-1
        return max(best(mask-bit),terms[i][1]+best(mask & links[i]))
    return float(fixed),min(1.,(1+best((1<<len(terms))-1))/4),len(terms)

def diagnostics(U,n,j):
    gd=[]
    otocs=[]
    subset=[]
    for d in "IXYZ":
        h=U.conj().T@word("I"*(j-1)+d+"I"*(n-j))@U
        f=np.mean([np.trace(h@a@h@a).real/2**n for a in
                   (word(c+"I"*(n-1)) for c in "IXYZ")])
        otocs.append(f)
        if np.abs(pauli_coeffs(h,n)).max()>1-TOL:
            gd.append(d)
            subset.append(f)
    return ''.join(gd),float(np.mean(otocs)),float(np.mean(subset))

def schmidt(U,n,logical,cut):
    # U σ_A U† を指定した出力分割に沿って行列化。特異値二乗和を 1 に規格化。
    op=U@word(logical+"I"*(n-1))@U.conj().T
    sites=[i-1 for i in cut]+[i for i in range(n) if i+1 not in cut]
    perm=[b for i in sites for b in (i,n+i)]
    mat=op.reshape((2,)*(2*n)).transpose(perm).reshape(4**len(cut),-1)
    s=np.linalg.svd(mat,compute_uv=False)/math.sqrt(2**n)
    return s[s>TOL]

def data(U,n,j):
    psi=pair_state(U,n)
    keep=[j]+list(range(n+1,2*n))
    rho=reduce_to(psi,[0]+keep)
    mi=1+entropy(reduce_to(psi,keep))-entropy(rho)
    return rho,float(mi)

def certify(rho,n,j,ops,gauge_bound=1.):
    # 全ての枝を使い、Kraus の完備性を検査する。
    check(sum(k.conj().T@k for k in ops),np.eye(2**n))
    fixed=bell_prob(rho,base(n,j))
    adaptive=sum(bell_prob(rho,k) for k in ops)
    uf,ua,count=bounds(rho,n)
    check(fixed,uf)
    check(adaptive,min(ua,gauge_bound))
    return fixed,adaptive,uf,ua,count

def original():
    # 添付の θ=22.5°, φ=15° を同じ上界計算で再現。手元の別ファイルは不要。
    w=W(3)
    U=w@rotation(word("IXZ"),22.5)@rotation(word("IZX"),15)
    V=rotation(word("XZ"),22.5)@rotation(word("ZX"),15)
    check(U,w@kron(I,V))
    check(len(schmidt(U,3,"Z",[1])),1)
    scores=[]
    for j in range(1,4):
        rho,mi=data(U,3,j)
        check(mi,2)
        check(bell_prob(rho,base(3,j)@kron(I,V.conj())),1)
        ops=[base(3,j)]
        if j==1:
            ops=[base(3,j)@kron(I,rotation(word("XZ"),-22.5*(1+s))@
                                 ((np.eye(4)+s*word("YY"))/2)) for s in (1,-1)]
        scores.append(certify(rho,3,j,ops)[:2])
    return np.array(scores)

def six(phi=15.,verbose=False):
    if not 0<=phi<=15:
        raise ValueError("6量子ビットの検算範囲は φ=0〜15°")

    # 行列積の右端から作用。元の W と元の3受信器を変えず、回転層を置き換える。
    n=3
    axes=[("XIZ",22.5),("XXZ",phi),("XZY",22.5)]
    U=W(n)
    for a,t in axes:
        U=U@rotation(word(a),t)
    sv=schmidt(U,n,"Z",[1])
    if verbose:
        print("6 qubits | normalized Schmidt values",sv)
        check(len(sv),4)
    scores=[]
    for j in range(1,4):
        rho,mi=data(U,n,j)
        ops=[base(n,j)]
        if j==3:
            ops=[]
            for x,z in product((1,-1),repeat=2):
                proj=kron(I,(I+x*X)/2,(I+z*Z)/2)
                k=kron(rotation(X,-z*(1+x)*22.5),I,I)@base(n,j)@proj
                ops.append(k)
                check(np.trace(kron(I,proj)@rho).real,.25)
        fixed,ad,_,ua,m=certify(rho,n,j,ops)
        scores.append([fixed,ad])
        if verbose:
            print(f" j={j} fixed={fixed:.10f} adaptive={ad:.10f} I={mi:.9f} terms={m}",
                  diagnostics(U,n,j))
    return np.array(scores)

def g(t):
    # パウリ固有状態の凸包と、片側を回転したベル対との最大重なり。
    return math.cos(math.radians(t-45*round(t/45)))**2

def z_circuit(n,phi=15.,extra=9.,remove_A=False):
    if n==4:
        layers=[({1,2,4},22.5),({1,3,4},phi)]
        fan={2,3}
    elif n==5:
        layers=[({1,2,4},22.5),({1,3,5},phi),({1,4,5},extra)]
        fan={2,3,4,5}
    else:
        raise ValueError("n must be 4 or 5")
    w=W(n)
    U=w.copy()
    out=w.copy()
    axes=[]
    for support,t in layers:
        old=fan ^ (support-{1})
        check(w.T@zset(n,support)@w,zset(n,{1}|old))
        assert old and len(support)==3
        axis=zset(n,old if remove_A else {1}|old)
        U=U@rotation(axis,t)
        out=rotation(zset(n,support),t)@out
        axes.append((support,old,t))
    if not remove_A:
        check(U,out)
    return U,axes,fan

def z_receivers(n=4,phi=15.,extra=9.,remove_A=False,verbose=False):
    # n は回路の本数、全系は参照と E を合わせて 2n 量子ビット。
    U,axes,fan=z_circuit(n,phi,extra,remove_A)
    cut=[1,2] if n==4 else [2,3]
    sv=schmidt(U,n,"X",cut)
    if verbose:
        print(f"{2*n} qubits | remove_A={remove_A} | normalized Schmidt values",sv)
    if remove_A:
        check(len(sv),1)
    elif phi>1e-6:
        check(len(sv),4)
    if verbose and not remove_A:
        for support,old,t in axes:
            # 各回転単独でも X_A の像が W 単独とは異なる。
            A=word("X"+"I"*(n-1))
            R=rotation(zset(n,{1}|old),t)
            check(np.linalg.norm(R@A@R.conj().T-A)/math.sqrt(2**n),
                  2*abs(math.sin(math.radians(t))))
    scores=[]
    for j in range(1,len(fan)+2):
        rho,mi=data(U,n,j)
        check(mi,2)
        V=base(n,j)
        ops=[V]
        inv=np.eye(2**n)
        if remove_A:
            # 対照。投入情報への Z を消すと E 上の逆回転だけで戻る。
            for _,old,t in axes:
                inv=inv@rotation(zset(n,old),-t)
            cap=1.
        else:
            # 標準復号 V の後、活性な層は Z_L ⊗ G_i の回転になる。
            # G_i は残った補助系にしか作用しない可換パウリ。
            active=[(old,t) for support,old,t in axes if j in support]
            gauges=[]
            logical_z=zset(n,{1}|(fan if j==1 else {j}))
            check(V@logical_z@V.T,zset(n,{1}))
            for old,t in active:
                h=V@zset(n,old)@V.T
                G=h[:2**(n-1),:2**(n-1)]
                check(h,kron(I,G))
                gauges.append((G,t))
                inv=inv@rotation(logical_z@zset(n,old),-t)
            # 直接得た縮約状態を、符号付き角度のベル対と補助系に分けて別途照合。
            pred=np.zeros_like(rho)
            ops=[]
            cap=0.
            dim=2**(n-1)
            for signs in product((1,-1),repeat=len(gauges)):
                proj=np.eye(dim)
                angle=0.
                for s,(G,t) in zip(signs,gauges):
                    proj=proj@((np.eye(dim)+s*G)/2)
                    angle+=s*t
                p=float(np.trace(proj).real/dim)
                check(p,2.**(-len(gauges)))
                correction=rotation(Z,-45*round(angle/45))
                ops.append(kron(correction,proj)@V)
                cap+=p*g(angle)
                b=kron(I,rotation(Z,angle))@BELL
                pred+=kron(np.outer(b,b.conj()),proj/dim)
            check(kron(I,V)@rho@kron(I,V.T),pred)
        free=bell_prob(rho,V@inv)
        check(free,1.)
        f,a,_,ua,count=certify(rho,n,j,ops,cap)
        if not remove_A:
            check(f,(1+math.prod(math.cos(math.radians(2*t)) for _,t in active))/2)
            check(a,cap)
        if n==4 and not remove_A and j==1:
            # 1回の測定だけで同じ値。S=Z_E2 Z_E3 の積のみを測り、個別には測らない。
            S=zset(n,{2,3})
            L=zset(n,{1,2,4})
            total=0.
            for s in (1,-1):
                proj=(np.eye(2**n)+s*S)/2
                check(np.trace(kron(I,proj)@rho).real,.5)
                k=V@rotation(L,-45*round((22.5+s*phi)/45))@proj
                p=bell_prob(rho,k)
                check(p*2,a)
                total+=p
            check(total,a)
        gd,ot,sub=diagnostics(U,n,j)
        check(ot,.25)
        if not remove_A and phi>1e-6:
            assert gd=='IZ'
            check(sub,.5)
        if verbose:
            print(f" j={j} fixed={f:.10f} adaptive={a:.10f} I={mi:.6f} free={free:.6f}"
                  f" G={gd} OTOC={ot:.4f} restricted={sub:.4f} Choi_cap={ua:.10f} terms={count}")
        scores.append([f,a])
    return np.array(scores)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--csv',help="角度走査の値を保存する")
    args=parser.parse_args()
    baseline=original()
    print('Attached model at (22.5,15) deg',baseline)
    a=six(verbose=True)
    b=z_receivers(verbose=True)
    check(b,baseline)
    c=z_receivers(remove_A=True,verbose=True)
    d=z_receivers(5,verbose=True)
    for scores,winner in ((a,2),(b,0),(d,0)):
        assert scores[:,0].argmin()==scores[:,1].argmax()==winner
        assert np.min(np.diff(np.sort(scores,axis=0),axis=0))>TOL
    check(c[:,0],c[:,1])
    check(c[0],1.)
    rows=[]
    for label,func,steps in [("6q",six,120),("8q",lambda t:z_receivers(4,t),180)]:
        for k in range(steps+1):
            phi=k/8
            scores=func(phi)
            u,ad=scores.T
            champion=2 if label=="6q" else 0
            diff=ad[champion]-np.max(np.delete(ad,champion))
            if phi==11.25:
                check(diff,0)
            else:
                assert (phi-11.25)*diff>0
            if label=="8q":
                r=math.radians(phi)
                check(u,[(1+math.cos(2*r)/math.sqrt(2))/2,math.cos(math.pi/8)**2,
                         math.cos(r)**2])
                check(ad,[g(22.5-phi),u[1],u[2]])
            for j,(f,a) in enumerate(scores,1):
                rows.append((label,phi,j,f,a))
        print(f"{label}: {steps+1} points checked, crossing at phi=11.25 deg")
    if args.csv:
        with open(args.csv,'w',encoding='utf-8',newline='') as out:
            writer=csv.writer(out)
            writer.writerow(['model','phi_deg','output','fixed','adaptive'])
            writer.writerows(rows)
    print("All checks passed.")

if __name__=='__main__':
    main()
