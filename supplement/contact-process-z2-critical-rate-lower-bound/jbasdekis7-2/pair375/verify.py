"""Exact pointwise certificate on two square-lattice neighborhoods. Python 3.10+."""
from itertools import product
from pathlib import Path
import json

if not __debug__: raise RuntimeError("Run with assertions enabled")
D = 10**9                  # coefficient denominator
L = 360                    # clears counts, neighborhood averages and moments
Q = 1000                   # rate denominator
B = 373330000              # nonadjacent bound in units of 1/D
G = 625000000              # additive bound in units of 1/D

def rep(s):
    x,y,a,b,c = s
    return min(s,(y,x,b,a,c))

def check(row,edge):
    k = row['k']
    m,e = (0,1) if edge else (k,0)
    n = 4-m-e
    N = 2*n + m + 2
    states = list(product(range(2),range(2),range(n+1),range(n+1),range(m+1)))
    orbits = sorted({rep(s) for s in states})
    data = row['edge' if edge else 'pair']
    assert len(data)==9+len(orbits) and all(type(v)==int for v in data)
    beta,cm,shared = data[:3]
    cond = data[3:9]
    if not m: assert not shared
    if not (m or e): assert not any(cond)
    f = dict(zip(orbits,data[9:],strict=True))
    assert f[(0,)*5]==0
    F = lambda *s:f[rep(s)]
    single = 2*F(1,0,0,0,0)+2*n*F(0,0,1,0,0)+(m*F(0,0,0,0,1) if m else 0)
    full = F(1,1,n,n,m)
    links = row['links']
    assert len(links)==11+bool(k) and all(type(v)==int for v in links)
    p = [0]+links[1:10]
    nearest = [links[0]]+links[10:]+([0] if not k else [])
    for s in states:
        x,y,a,b,c = s
        X,Y = a+c+e*y,b+c+e*x
        C = (x+y)*(L//2)
        # Non-generator terms in units of 1/(D*L).
        v = beta*sum(s)*(L//N) + cm*(C-(a+b)*(L//(2*n)))
        if m: v += shared*(C-c*(L//m))
        for i,j,z in ((x,X,y),(y,Y,x)):
            v += (-1 if edge else 1)*p[5*i+j]*(L//2)
            if (e or m) and 1<=j<=3:
                observed = z*(L//2) if e else c*(L//(2*m))
                v += cond[3*i+j-1]*(observed-j*(L//8))
        r = (x*a+y*b)*(L//(2*n))
        if edge:
            v += nearest[0]*r-sum(nearest)*L*x*y
        else:
            v += nearest[1]*r-D*L*x*y
            if m: v += nearest[2]*(x+y)*c*(L//(2*m))
        # Split the generator lower bound into recovery and activation.
        def delta(j,d):
            t=list(s)
            t[j]+=d
            return F(*t)-F(*s)
        death = birth = 0
        for j,h in enumerate((X,Y)):
            if s[j]: death += delta(j,-1)
            else: birth += h*delta(j,1)
        for j,size,h,d in ((2,n,x,3),(3,n,y,3),(4,m,x+y,2)):
            if s[j]: death += s[j]*delta(j,-1)
            if s[j]<size:
                u = delta(j,1)
                birth += (size-s[j])*(h*u+d*min(0,u))
        for rate in row['rates']:
            assert Q*(v+L*death)+rate*L*birth>=0,(k,edge,s,rate)
    return beta,-single,-full,len(states)

def verify():
    rows = json.loads(Path(__file__).with_name("witness.json").read_text())
    assert type(rows)==list and all(type(r["k"])==int and 0<=r["k"]<=2 for r in rows)
    total = 0
    for k in range(3):
        previous = 0
        for row in rows:
            if row['k']!=k: continue
            a,b = row['rates']
            assert type(a)==type(b)==int and previous==a<b<=400
            previous=b
            pair,edge = check(row,False),check(row,True)
            beta,single,full,size = [i+j for i,j in zip(pair,edge)]
            assert beta<=B and single<=G and full<=G
            print(k,(a,b),'beta',beta,'single',single,'full',full,'denominator',D)
            total += 2*size
        assert previous==400
    assert 8*G==5*D and 8*B<=3*D
    assert 4*7979*(D-B)>=20000*D
    print("Verified",total,"pointwise endpoint inequalities")

if __name__=='__main__': verify()
