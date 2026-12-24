"""Small finite-window comparisons for finite or stationary contact measures."""
from itertools import product

def maps():
    for k,a,b in product((0,1),(-1,1),(-1,1)):
        yield lambda x,y,k=k,a=a,b=b: (a*y,b*x) if k else (a*x,b*y)

def transform(mask,perm):
    out=0
    while mask:
        bit=mask&-mask
        mask-=bit
        out |= 1<<perm[bit.bit_length()-1]
    return out

class Grid:
    def __init__(self,r):
        # 1, 2, 3 denote the cross, the 3 by 3 square, and the second diamond
        self.r=r
        self.points=pts=[(0,0)]+sorted((x,y) for x,y in product(range(-2,3),repeat=2)
            if 0<x*x+y*y<=[0,1,2,4][r])
        self.n=n=len(pts)
        self.index=idx={p:i for i,p in enumerate(pts)}
        self.nb=[sum(1<<j for j,(u,v) in enumerate(pts) if abs(u-x)+abs(v-y)==1) for x,y in pts]
        self.out=[4-w.bit_count() for w in self.nb]
        self.maps=[tuple(idx[f(x,y)] for x,y in pts) for f in maps()]
        self.canon={}
        self.orbits={}
        for s in range(1<<n):
            if s in self.canon:continue
            orb=sorted({transform(s,p) for p in self.maps})
            for m in orb:self.canon[m]=s
            self.orbits[s]=orb
        self.states=list(self.orbits)[1:]
        self.ii={s:i for i,s in enumerate(self.states)}
        self.shift=[(i,idx[x+1,y]) for i,(x,y) in enumerate(pts) if (x+1,y) in idx]
        self.labels=[s for s in self.states if s&1]
    def project(self,s):
        a=b=0
        for i,j in reversed(self.shift):
            a=2*a+bool(s&1<<i)
            b=2*b+bool(s&1<<j)
        return a,b
    def trans(self,s):
        for m in self.orbits[s]:
            yield self.project(m)
    def event(self,s,t):
        return sum(1 for m in self.orbits[s] if m&t==1)/len(self.orbits[s])
    def rr(self,s,i):
        return self.canon[s^(1<<i)]
    def inner(self,t,inner):
        return sum(1<<inner.index[p] for j,p in enumerate(self.points) if p in inner.index and t&1<<j)
