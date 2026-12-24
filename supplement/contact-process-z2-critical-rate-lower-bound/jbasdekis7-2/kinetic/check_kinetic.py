"""Exact finite-graph checks for the walk-and-set generator identities."""
from fractions import Fraction as F
from itertools import permutations
from collections import defaultdict

def add(row, k, a):
    row[k] = row.get(k,0) + a
    if row[k]==0: del row[k]

def transition(row,i,j,r):
    add(row,i,-r)
    if j is not None: add(row,j,r)

def multiply(row,A):
    out={}
    for i,r in row.items():
        for j,s in A[i].items(): add(out,j,r*s)
    return out

def iterate(A,f):
    return {i:sum(r*f[j] for j,r in row.items()) for i,row in A.items()}

def check(n,hetero,mode):
    E=tuple(range(n))
    lam={(x,y):(F(2+(3*x+y)%5,7) if hetero else F(2,5))
         for x in E for y in {(x-1)%n,(x+1)%n}}
    death={x:(F(4+x,5) if hetero else F(1)) for x in E}
    def p(x,w,y):
        if mode=='state':
            if hetero:
                return F((3*x+2*y+sum(w))%7,6)
            return F((sum((v-x)%n for v in w)+(y-x)%n)%7,6)
        return mode
    sets=[frozenset(x for x in E if mask>>x&1) for mask in range(1<<n)]
    pairs=[(x,w) for w in sets for x in E if x not in w]
    lists=[L for m in range(n+1) for L in permutations(E,m)]
    G={}
    for w in sets:
        row={}
        for x in w: transition(row,w,w-{x},death[x])
        for (x,y),a in lam.items():
            if x in w: transition(row,w,w|{y},a)
        G[w]=row
    Qg={};D={}
    for (x,w) in pairs:
        i=x,w
        D[i]={w|{x}:1,w:-1}
        row={}
        for v,a in G[w].items():
            if x not in v: add(row,(x,v),a)
        add(row,i,sum(a for (z,_),a in lam.items() if z==x)-death[x])
        for (z,y),a in lam.items():
            if x!=z: continue
            b=p(x,w,y)
            transition(row,i,(y,w|{x}) if y not in w else None,a*b)
            transition(row,i,(y,w) if y not in w else None,a*(1-b))
            transition(row,i,(x,w|{y}),a*(1-b))
        Qg[i]=row
    Lgen={};C={}
    for L in lists:
        C[L]={(x,frozenset(L[:j])):1 for j,x in enumerate(L)}
        row={}
        for j,x in enumerate(L):
            transition(row,L,L[:j]+L[j+1:],death[x])
            W=frozenset(L[:j])
            for (z,y),a in lam.items():
                if x!=z or y in W: continue
                tail=tuple(v for v in L[j+1:] if v!=y)
                b=p(x,W,y)
                transition(row,L,L[:j]+(x,y)+tail,a*b)
                transition(row,L,L[:j]+(y,x)+tail,a*(1-b))
        Lgen[L]=row
    for i in pairs: assert multiply(D[i],G)==multiply(Qg[i],D)
    for L in lists: assert multiply(Lgen[L],C)==multiply(C[L],Qg)
    if not hetero:
        # Power-series coefficients for theta'=-theta+J*theta and M'=-M+B+J*M
        singleton=frozenset({0})
        Jinit={}
        for (x,y),a in lam.items():
            if x!=0: continue
            b=p(x,frozenset(),y)
            add(Jinit,(y,singleton),a*b)
            add(Jinit,(0,frozenset({y})),a*(1-b))
        interior={i:{j:a for j,a in row.items() if j[1]} for i,row in Qg.items() if i[1]}
        Jf={i:int(len(i[1])==1) for i in interior}
        Bf={i:1 for i in interior}
        th={w:int(bool(w)) for w in sets};m={w:len(w) for w in sets}
        J=[];B=[];Th=[];M=[]
        for k in range(16):
            J.append(sum(a*Jf[i] for i,a in Jinit.items()))
            B.append(sum(a*Bf[i] for i,a in Jinit.items()))
            Th.append(th[singleton]);M.append(m[singleton])
            Jf=iterate(interior,Jf); Bf=iterate(interior,Bf)
            th=iterate(G,th);m=iterate(G,m)
            assert th[singleton]==-Th[k]+sum(J[j]*Th[k-1-j] for j in range(k))
            assert m[singleton]==-M[k]+B[k]+sum(J[j]*M[k-1-j] for j in range(k))
    print('PASS',n, 'heterogeneous' if hetero else 'homogeneous',mode,len(pairs),len(lists))

if __name__=='__main__':
    for n in (3,4,5):
        for h in (False,True):
            for mode in (F(0),F(1),F(1,2),'state'):
                check(n,h,mode)
