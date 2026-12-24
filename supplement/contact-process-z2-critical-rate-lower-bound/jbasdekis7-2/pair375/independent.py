"""Audit the signed moment part via monomial orbits on the actual square lattice.

This file deliberately does not import the discovery code or the compact verifier.
"""
from itertools import product
from fractions import Fraction as F
from collections import defaultdict
from pathlib import Path
import json
if not __debug__: raise SystemError('Assertions required')
D=10**9
W=json.loads((Path(__file__).parent/'witness.json').read_text())
def adj(z):
    x,y=z
    return {(x+1,y),(x-1,y),(x,y+1),(x,y-1)}
def orbit(S):
    if not S:return ()
    def translated(T):
        a,b=min(T)
        return tuple(sorted((x-a,y-b) for x,y in T))
    return min(translated([(i*(z[a]),j*(z[1-a])) for z in S]) for i,j,a in product([-1,1],[-1,1],[0,1]))
def check(record):
    k=record['k']
    rates=[F(i,1000) for i in record['rates']]
    b=singleton=full=count=0
    residual=defaultdict(F)
    for context,offset in [('edge',(1,0)),('pair',[(6,0),(2,0),(1,1)][k])]:
        x=(0,0);y=offset
        a=adj(x)-adj(y)-{y};u=adj(y)-adj(x)-{x};c=adj(x)&adj(y)
        sites=[x,y]+sorted(a|u|c)
        S=[{v for i,v in enumerate(sites) if z>>i&1} for z in range(2**len(sites))]
        def canon(s):
            i,j,A,U,C=map(lambda A:len(A&s),[{x},{y},a,u,c])
            return min((i,j,A,U,C),(j,i,U,A,C))
        f=dict(zip(sorted({canon(s) for s in S}),record[context][9:],strict=True))
        values=[f[canon(s)] for s in S]
        assert values[0]==0
        singleton-=sum(v for s,v in zip(S,values) if len(s)==1)
        full-=values[-1]
        beta,cm,shared,*cond=record[context][:9]
        b+=beta
        Z=[]
        for index,s in enumerate(S):
            p=int(x in s);q=int(y in s)
            ctr=F(p+q,2);total=F(len(s),len(sites))
            moment=cm*(ctr-F(len((a|u)&s),len(a|u)))
            if c: moment+=shared*(ctr-F(len(c&s),len(c)))
            links=record['links']
            for v,w in [(x,y),(y,x)]:
                i=int(v in s);j=len(adj(v)&s)
                if i+j:
                    moment+=F(links[5*i+j],2)*(1 if context=='pair' else -1)
                if 1<=j<=3 and (w in adj(v) or c):
                    mark=F(len(c&s),len(c)) if c else int(w in s)
                    moment+=F(cond[3*i+j-1],2)*(mark-F(j,4))
            own=F(p*len(a&s)+q*len(u&s),2*len(a))
            if context=='edge':
                moment+=links[0]*(own-p*q)-sum(links[10:])*p*q
            else:
                moment+=links[10]*own
                if c:moment+=links[11]*ctr*F(len(c&s),len(c))
            Z.append(moment+beta*(total-p))
            death=activation=0
            for j,v in enumerate(sites):
                jump=values[index^(1<<j)]-values[index]
                if v in s:death+=jump
                else:
                    present=adj(v)&(set(sites) if v in (x,y) else {x,y})
                    assert len(present)==(4 if v in (x,y) else 2 if v in c else 1)
                    activation+=len(present&s)*jump+(4-len(present))*min(0,jump)
            for lam in rates:
                assert death+lam*activation+moment+beta*total>=(D*p*q if context=='pair' else 0)
                count+=1
        # Coefficients of all Boolean monomials, then quotient by lattice isometries.
        for j in range(len(sites)):
            for mask in range(len(Z)):
                if (mask>>j)&1: Z[mask]-=Z[mask^(1<<j)]
        for s,amount in zip(S,Z):
            if amount:residual[orbit(s)]+=amount
    assert all(value==0 for value in residual.values()), residual
    assert b<=373330000 and singleton<=625000000 and full<=625000000
    print(record['rates'],'k',k,'coefficients',b,singleton,full,'moment orbits',len(residual),'endpoint tests',count)
    return count
print('Passed',sum(map(check,W)),'labeled-state generator endpoint tests, all residual polynomial orbits zero')
