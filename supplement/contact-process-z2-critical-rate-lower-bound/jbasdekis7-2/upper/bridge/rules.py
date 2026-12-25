"""All 51 edge orbits of a pair of rows on the four-color quotient."""
from functools import cache
from itertools import product

types=range(6)
height=(0,1,2,3,4,2)

def basic(w,a,b):
    return 0 if a==w else max(2*(b-a),int(a==b>0))

def symbol(x):
    return 5 if x in (5,10) else x.bit_count()

def surplus(u,v,r):
    if 5 not in (u,v):return r
    a,b=height[u],height[v]
    return int(0<a<4 and 0<b<4)

def edge(x,y):
    u,v=symbol(x),symbol(y)
    d=(3,9,12,6)
    a,b=height[u],height[v]
    hits=sum((d[i]&y).bit_count() for i in range(4) if not x>>i&1)
    m=hits-basic(4,a,b)
    z=m
    if 5 in (u,v):
        z=0
        if {u,v}=={2,5}:
            adj,opp=(x,y) if u==2 else (y,x)
            z=int(any((d[i]&adj)==adj and opp>>i&1 for i in range(4)))
    assert m==surplus(u,v,z)
    return u,v,z

@cache
def graph(w,scheme='linear'):
    assert w==4 and scheme=='linear'
    masks=range(16)
    slots=[[((m>>((-i)%w))&1)+((m>>((1-i)%w))&1) for i in range(w)] for m in masks]
    e={(x,y):edge(x,y) for x,y in product(masks,repeat=2)}
    # The index (2,2,1) holds the coefficient interpolating surplus.
    # The corresponding physical edge has only surpluses 0 and 2.
    labels=sorted(set(e.values())|{(2,2,1)},key=lambda t:(t[2],t[0],t[1]))
    assert labels[:36]==[(a,b,0) for a,b in product(types,repeat=2)]
    assert len(labels)==52
    idx={word:labels.index(t) for word,t in e.items()}
    cases=set()
    for x,y,z in product(masks,repeat=3):
        moves={}
        for i in range(w):
            t=y^(1<<i)
            up=1 if y>>i&1 else slots[x][i]+slots[z][i]
            if up:
                target=idx[x,t],idx[t,z]
                moves.setdefault(target,[0,0])[(y>>i)&1]+=up
        route=tuple((k,l,b,d) for (k,l),(b,d) in sorted(moves.items()))
        cases.add((idx[x,y],idx[y,z],route))
    return labels,sorted(cases)

if __name__=='__main__':
    labels,cases=graph(4)
    print('physical labels',len(labels)-1,'adjacent labels',len({(a,b) for a,b,_ in cases}),'cases',len(cases))
    def op(x,s,t):return sum(1<<((s*i+t)%4) for i in range(4) if x>>i&1)
    def orbit(x,y):return min((op(x,1-2*r,t),op(y,1-2*r,r-t)) for r in range(2) for t in range(4))
    orbits={(edge(x,y),orbit(x,y)) for x,y in product(range(16),repeat=2)}
    assert len(orbits)==len({z for e,z in orbits})==51
    print('orbits',len(orbits))
