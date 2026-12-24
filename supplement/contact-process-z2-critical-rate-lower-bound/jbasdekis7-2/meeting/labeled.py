"""Independent check of the diamond witness. Use only Python integers.
The spin generator is evaluated directly on all labeled configurations.
"""
from fractions import Fraction
from pathlib import Path
import json
import lzma
import sys

if not __debug__:
    raise SystemExit("Enable assertions")

def act(s):
    for _ in range(4):
        yield s
        yield frozenset((-x,y) for x,y in s)
        s=frozenset((y,-x) for x,y in s)

def run(path):
    w=json.loads(lzma.decompress(Path(path).read_bytes()))
    assert w['radius']==w['observed']==3
    D=w['scale']
    U=w['units']
    assert type(U)==type(D)==int and min(U,D)>0
    rates=[Fraction(w[k]) for k in ['lo','hi']]
    assert 0<rates[0]<rates[1]
    sites=[(0,0)]+[(x,y) for x in range(-2,3) for y in range(-2,3) if 0<abs(x)+abs(y)<=2]
    indices={p:i for i,p in enumerate(sites)}
    n=len(sites)
    assert n==13
    left=[(x,y) for x,y in sites if (x+1,y) in indices]
    right=[(x+1,y) for x,y in left]
    assert len(left)==8
    def patch(P,S):
        return sum((1<<i) for i,p in enumerate(P) if p in S)
    states=[frozenset(p for i,p in enumerate(sites) if j&(1<<i)) for j in range(1<<n)]
    orbits=[list(act(S)) for S in states]
    canonical=[min(patch(sites,T) for T in orb) for orb in orbits]
    reps=sorted(set(canonical)-{0})
    targets=[j for j in reps if j%2]
    count=len(reps)
    assert count==1235 and len(targets)==618 and len(w['rows'])==619
    key={j:i for i,j in enumerate(reps)}
    key[0]=count+256
    base=[key[a] for a in canonical]
    data=[]
    for j,S in enumerate(states):
        rec=[]
        inc=[]
        shifts=[(count+patch(left,T),count+patch(right,T)) for T in orbits[j]]
        for i,p in enumerate(sites):
            if p in S:
                rec.append(base[j-2**i])
            else:
                x,y=p
                B={(x+1,y),(x-1,y),(x,y+1),(x,y-1)}
                low=len(B&S)
                high=low+len(B-set(sites))
                inc.append((base[j+2**i],low,high))
        data.append((j,base[j],rec,inc,shifts))
    caps={}
    evaluated=0
    endpoints=[(r.numerator,r.denominator) for r in rates]
    for row,mask in zip(w['rows'],targets+[None],strict=True):
        assert len(row)==count+256 and all(type(x) is int for x in row)
        f=row+[0]
        variants=[] if mask is None else [patch(sites,S) for S in orbits[mask]]
        best=0
        for j,i,rec,inc,shifts in data:
            event=0
            if j%2:
                if mask is None:event=8*caps[canonical[j]]
                else:event=U*sum(1 for k in variants if j&k==1)
            val=f[i]
            losses=sum(f[k]-val for k in rec)
            births=0
            for k,low,high in inc:
                delta=f[k]-val
                births+=min(low*delta,high*delta)
            shift=sum(f[a]-f[b] for a,b in shifts)
            rhs=D*event-U*(8*losses+shift)
            for p,q in endpoints:
                v=n*(q*rhs-8*U*p*births)
                if j:
                    size=8*D*q*len(rec)
                    required=-((-v)//size)
                    if required>best:best=required
                else:assert v<=0
                evaluated+=1
        if mask is not None:caps[mask]=min(U,best)
    offset=-sum(f[base[1<<j]] for j in range(n))
    print('Labeled endpoint checks',evaluated,'states',len(states),'rows',len(w['rows']))
    print('Rates',*rates,'bound',Fraction(best,U),'source',Fraction(offset,D))
    return Fraction(best,U),Fraction(offset,D)

if __name__=='__main__':
    run(sys.argv[1])
