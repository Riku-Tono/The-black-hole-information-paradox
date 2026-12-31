"""Exact fourth moment for a pair of distinct sites, using S4 and unitary Weingarten integration."""
import sympy as s
from itertools import permutations
d=s.symbols('d',positive=True)
per=list(permutations(range(4)))
e=per[0]; pi=(1,0,3,2)
def mul(x,y):return tuple(x[k] for k in y)
def inv(x):return tuple(x.index(k) for k in range(4))
def cycles(x):
    left=set(range(4)); c=[]
    while left:
        j=min(left);t=[]
        while j in left:
            left.remove(j);t.append(j);j=x[j]
        c.append(t)
    return c
def tr(x,same=True):
    # sum_{a,b=1}^3 Tr_x(P_a,P_a,Q_b,Q_b)
    c=cycles(x)
    if min(map(len,c))==1:return 0
    if len(c)==2:return (9 if x==pi else (3 if same else 0))*d**2
    alt=(c[0][1]>=2 and c[0][2]<2)
    return (-3 if alt and same else 9)*d
def typ(x):return tuple(sorted(map(len,cycles(x))))
types=sorted(set(map(typ,per)))
reps=[next(p for p in per if typ(p)==t) for t in types]
a=s.Matrix([[sum(d**len(cycles(mul(inv(x),y))) for y in per if typ(y)==z) for z in types] for x in reps])
v=a.inv()[:,types.index(typ(e))]
wg={p:s.factor(v[types.index(typ(p))]) for p in per}
def m(x,y):return s.factor(2*sum(wg[mul(inv(i),j)]*(tr(i)-tr(i,False))*tr(mul(j,y)) for i in per for j in per)*x)
if __name__=='__main__':
    q=m(1/(16*d**2),pi)
    r=m(1/d**4,e)
    print("E(Q1-Q2)^2",q,"E(R1-R2)^2",r,flush=True)
    assert s.simplify(q-d**2*r/16)==0
    assert s.limit(d**2*q,d,s.oo)==s.Rational(9,4)
    for n in range(2,13):print(n,float(q.subs(d,2**n)))

