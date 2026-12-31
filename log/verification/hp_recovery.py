#!/usr/bin/env python3
"""Hayden–Preskill 回収で、途中測定により最適な出力が入れ替わる例。
実行方法  python hp_recovery.py  （Python 3 と NumPy のみ）
オプション  --csv angles.csv  で等角度の掃引データも保存する。

Q はメッセージ A の参照。B2,B3 は古いブラックホール、E2,E3 は早期放射。
W の後は A,B2,B3 を出力 1,2,3 と呼ぶ。
忠実度は回収した量子ビットと Q に関する Bell 射影の確率。
途中測定ありの上界は補助系の固有値を与えた各分岐でのスタビライザー
忠実度から得る。全プロトコルの数値探索ではない。
"""
from itertools import combinations, product
import argparse
import csv
import math
from collections import Counter
import numpy as np

I = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Z = np.diag([1, -1]).astype(complex)
Y = 1j * X @ Z
PAULIS = dict(zip("IXYZ", (I, X, Y, Z)))
PI = math.pi
TOL = 2e-11

def kron(*args):
    out = np.array([[1.0+0j]])
    for a in args:
        out = np.kron(out, a)
    return out

def pauli(label):
    return kron(*(PAULIS[x] for x in label))

def rot(axis, angle):
    """exp(+i angle axis), axis^2=I."""
    return math.cos(angle)*np.eye(len(axis)) + 1j*math.sin(angle)*axis

def cx(ctrl, target):
    """3本のレジスター上の CNOT。番号は1始まり。"""
    i = np.arange(8)
    j = i ^ (((i >> (3-ctrl)) & 1) << (3-target))
    return np.eye(8, dtype=complex)[:, j]

def circuit(*gates):
    out = np.eye(8, dtype=complex)
    for g in gates:
        out = g @ out
    return out

def check(value, expected):
    np.testing.assert_allclose(value, expected, atol=TOL, rtol=0)

W = circuit(cx(1,2), cx(1,3), cx(2,1), cx(3,1))
P, R = pauli("XZ"), pauli("ZX")
S = P @ R
check(S, pauli("YY"))
check(W @ kron(I, P) @ W.T, -pauli("YYI"))
check(W @ kron(I, R) @ W.T, -pauli("YIY"))
# 補正前の復号回路。入力の順序は j,E2,E3。先頭の量子ビットを残す。
BASE = {1: circuit(cx(2,3), cx(1,2), cx(3,1)),
        3: circuit(cx(1,2), cx(3,1))}
bell = np.array([1,0,0,1], dtype=complex)/np.sqrt(2)
projector = np.outer(bell, bell.conj())
p3 = np.stack([pauli("".join(s)) for s in product("IXYZ", repeat=3)])
p3flat = p3.reshape(64,-1).conj()
correlation_ops = np.stack([np.array([kron(a.T,p) for p in p3])
                            for a in (X,Y,Z)]).reshape(3,64,-1).conj()

def encoder(theta, phi):
    return W @ kron(I, rot(P,theta) @ rot(R,phi))

def state(U):
    # テンソル順を (出力1,2,3,Q,E2,E3) から (Q,1,2,3,E2,E3) に。
    return U.reshape((2,)*6).transpose(3,0,1,2,4,5)/np.sqrt(8)

def marginal(psi, keep):
    order = list(keep) + [i for i in range(psi.ndim) if i not in keep]
    a = psi.transpose(order).reshape(2**len(keep),-1)
    return a @ a.conj().T

def entropy(rho):
    p = np.linalg.eigvalsh(rho)
    p = p[p>1e-13]
    return -np.dot(p, np.log2(p))

def fidelity(rho, gate):
    # rho は Q,j,E2,E3 の密度行列。gate は分岐の Kraus 演算子でもよい。
    op = kron(I,gate)
    return np.trace(kron(projector, np.eye(4)) @ op @ rho @ op.conj().T).real

def unitary_bound(rho):
    # ユニタリー Clifford の出力 X,Y,Z は各1本の Pauli 文字列へ戻る。
    # 3本の相関の個別上界。下の実装で同時達成できるか別途チェック。
    vals = np.einsum("ijk,k->ij",correlation_ops,rho.ravel())
    return (1+np.max(np.abs(vals),axis=1).sum())/4

def diagnostics(U,j):
    # G_D と平均 OTOC。1/8 はトレースの次元規格化。集合の平均には I を含む。
    gd, f = [], {}
    for char in "IXYZ":
        d = pauli("I"*(j-1)+char+"I"*(3-j))
        h = U.conj().T @ d @ U
        coeff = np.einsum("ij,j->i", p3flat, h.ravel())/8
        if np.max(np.abs(coeff)) > 1-TOL:
            gd.append(char)
        f[char] = [np.trace(h @ a @ h @ a).real/8
                   for a in (pauli(c+"II") for c in "IXYZ")]
    return "".join(gd), np.mean(list(f.values())), np.mean([f[t] for t in gd])

def adaptive_protocol(rho, j, theta, phi):
    if j == 3:
        return fidelity(rho, BASE[j]), []
    # Y⊗Y の積だけを測る。Yを個別に2回測る実験とは異なる。
    terms = []
    for s in (1,-1):
        proj = (np.eye(4)+s*S)/2
        prob = np.trace(kron(I,I,proj) @ rho).real
        angle = theta + s*phi
        nearest = round(angle/(PI/4))*(PI/4)
        correction = rot(P,-nearest)
        k = BASE[j] @ kron(I,correction @ proj)
        terms.append((prob, fidelity(rho,k)/prob))
    return sum(p*f for p,f in terms), terms

def stab_cap(t):
    return (1+max(abs(math.cos(2*t)),abs(math.sin(2*t))))/2

def verify(theta, phi, verbose=False, en=False):
    # 設定範囲 0 <= theta,phi <= π/8
    U = encoder(theta, phi)
    psi = state(U)
    check(np.linalg.norm(psi), 1)
    u = math.cos(2*theta)
    v = math.cos(2*phi)
    scores = []
    for j in (1,3):
        rho = marginal(psi,[0,j,4,5])
        ent = 1+entropy(marginal(psi,[j,4,5]))-entropy(rho)
        f_cl = fidelity(rho, BASE[j])
        f_ad, branches = adaptive_protocol(rho,j,theta,phi)
        # Bell 転置で E 上へ移した回転を逆にかけ、無制限回収を検算。
        inverse = (rot(P,theta) @ rot(R,phi)).conj()
        f_all = fidelity(rho, BASE[j] @ kron(I,inverse))
        check(ent,2)
        check(f_all,1)
        check(f_cl,unitary_bound(rho))
        check(f_cl,(1+(u*v if j==1 else v))/2)
        cap = (stab_cap(theta+phi)+stab_cap(theta-phi))/2 if j==1 else stab_cap(phi)
        check(f_ad,cap)
        scores += [f_cl, f_ad]
        if verbose:
            check(adaptive_bound(rho),f_ad)
            gd,avg,sub = diagnostics(U,j)
            assert gd=="IY"
            check([avg,sub],[0.25,0.5])
            print(f"Output {j}   I={ent:.6f} bits   G={gd}   OTOC={avg:.4f}   restricted mean={sub:.4f}" if en else
                  f"出力{j}   I={ent:.6f} bit   G={gd}   OTOC={avg:.4f}   制限平均={sub:.4f}")
            print(f"  fixed={f_cl:.10f}   adaptive={f_ad:.10f}   unrestricted={f_all:.10f}" if en else
                  f"  測定なし={f_cl:.10f}   測定あり={f_ad:.10f}   無制限={f_all:.10f}")
            for sign,(prob,val) in zip(("+","-"),branches):
                print(f"  YY={sign}1   probability={prob:.6f}   conditional fidelity={val:.10f}" if en else
                      f"  YY={sign}1   確率={prob:.6f}   条件付き忠実度={val:.10f}")
    return scores

def anticommutes(a,b):
    return int(sum(x!=y and x!="I" and y!="I" for x,y in zip(a,b))%2)

def adaptive_bound(rho):
    """正規化された Choi 状態がスタビライザーの混合であることからの上界。
    各純スタビライザーで期待値が非ゼロの項は、互いに可換でなければならない。
    係数絶対値の和が最大となる可換部分集合を再帰で全探索する。
    """
    coeff = np.einsum("ijk,k->ij",correlation_ops,rho.ravel())
    strings = ["".join(t) for t in product("IXYZ", repeat=3)]
    terms = [(strings[k]+"XYZ"[a],abs(coeff[a,k]))
             for a,k in zip(*np.where(abs(coeff)>1e-12))]
    assert len(terms)<=9
    def best(rest):
        if not rest:
            return 0.
        (word,w), *others = rest
        compat = [item for item in others if not anticommutes(word,item[0])]
        return max(best(others),w+best(compat))
    return (1+best(terms))/4

def enumerate_pairs(en=False):
    """符号・順序を除いた全45組で、両方式の達成値と上界を突き合わせる。"""
    all_axes = ["".join(s) for s in product("IXYZ",repeat=2) if s!=("I","I")]
    totals, types = Counter(), Counter()
    for a,b in combinations(all_axes,2):
        if anticommutes(a,b):
            continue
        totals["all"]+=1
        v = rot(pauli(a),PI/8) @ rot(pauli(b),PI/8)
        psi = state(W @ kron(I,v))
        scores = []
        for j,x,z in [(1,"XX","ZZ"),(3,"XI","IZ")]:
            tags = [(anticommutes(axis,x),anticommutes(axis,z)) for axis in (a,b)]
            hits = [t for t in tags if t!=(0,0)]
            rho = marginal(psi,[0,j,4,5])
            check(fidelity(rho,BASE[j] @ kron(I,v.conj())),1)
            unit = fidelity(rho,BASE[j])
            check(unit,unitary_bound(rho))
            adaptive = unit
            if len(hits)==2 and hits[0]==hits[1]:
                # E に移動した転置演算子。Y が奇数個なら符号も反転する。
                p,q = pauli(a).T,pauli(b).T
                adaptive = 0
                for s in (1,-1):
                    proj = (np.eye(4)+s*p@q)/2
                    k = BASE[j] @ kron(I,rot(p,-(1+s)*PI/8) @ proj)
                    adaptive += fidelity(rho,k)
            check(adaptive,adaptive_bound(rho))
            types[(round(float(unit),7),round(float(adaptive),7))]+=1
            scores.append([unit,adaptive])
        u,d = np.array(scores[0])-scores[1]
        if u*d < -TOL:
            totals["reversed"]+=1
            if d>0:
                totals["to_1"]+=1
            else:
                totals["to_3"]+=1
        elif abs(u)<TOL or abs(d)<TOL:
            totals["tie"]+=1
        else:
            totals["same"]+=1
    assert totals["all"]==45
    print("Counts by (fixed, adaptive) over 90 receivers" if en else "全90通りの受け取り方 (測定なし, 測定あり) 別件数",dict(types))
    return totals

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv",help="Write equal-angle results to CSV / 角度ごとの検算結果をCSVに保存")
    parser.add_argument("--en",action="store_true",help="Print the verification results in English")
    args = parser.parse_args()
    verify(PI/8,PI/8,True,args.en)
    rows = []
    for i in range(101):
        t = PI*i/800
        rows.append([math.degrees(t), *verify(t,t)])
    for theta, phi in product(np.linspace(0,PI/8,11),repeat=2):
        verify(theta,phi)
    print("Bounds attained at 101 equal angles and on an 11 x 11 grid of independent angles." if args.en else
          "等角101点と独立角11×11点の上界・達成値の照合に成功")
    lo, hi = PI/16, PI/8
    for _ in range(54):
        t = (hi+lo)/2
        if math.sin(4*t) > 2*math.cos(2*t)-1:
            hi = t
        else:
            lo = t
    print(f"Equal-angle crossing at theta={math.degrees(hi):.8f} degrees in the exponent" if args.en else
          f"等角で順位が逆転する境界 θ={math.degrees(hi):.8f} 度（指数の係数）")
    counts = enumerate_pairs(args.en)
    print("All pairs, strict reversals, to 1, to 3, ties in either ranking, unchanged" if args.en else
          "全組、厳密な逆転、出力1への逆転、出力3への逆転、少なくとも片方で同点、順位維持")
    print([counts[k] for k in ("all","reversed","to_1","to_3","tie","same")])
    if args.csv:
        with open(args.csv,"w",encoding="utf-8",newline="") as fout:
            writer = csv.writer(fout)
            writer.writerow(["theta_deg","unitary_1","adaptive_1","unitary_3","adaptive_3"])
            writer.writerows(rows)
if __name__=="__main__":
    main()
