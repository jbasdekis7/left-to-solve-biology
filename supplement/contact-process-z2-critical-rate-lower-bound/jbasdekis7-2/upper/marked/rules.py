"""Count-preserving thinning with guaranteed crossing deficits.

A marked ordered edge joining heights 1 and 2 certifies that there is at most
one crossing pair. The mark therefore contributes one extra possible arrival
in either direction. A jump erases both incident marks, then applies the
rules below. Rates below are doubled to allow half-probability choices.
"""
from itertools import product

cap=4
alphabet=range(cap+1)

def birth(a,b):
    if a==cap:return 0
    return max(2*(b-a),int(a==b>0))

def edges(count=1):
    assert count in (1,2)
    return [(a,b,0) for a,b in product(alphabet,repeat=2)]+[(1,2,1),(2,1,1)][:count]

def transitions(a,b,c,left,right,count=1):
    # (new center, new left mark, new right mark, twice base arrivals,
    # twice optional arrivals, twice removals)
    ret=[]
    for down in (True,False):
        d=b-1 if down else b+1
        base=b if down else birth(b,a)+birth(b,c)
        bonus=0 if down else left+right
        if not (base+bonus):continue
        L=(a==1 and d==2) or (count==2 and a==2 and d==1)
        R=(c==2 and d==1) or (count==2 and c==1 and d==2)
        double=oneleft=oneright=0
        if L and R:
            if d==1 and down:
                oneleft=oneright=1
            elif d==1:
                double=4;oneleft=oneright=2
            elif d==2 and down:
                double=2;oneleft=oneright=1
        elif L or R:
            other=c if L else a
            if d==1:
                amount=1 if down else 2+2*other-min(other,2)
            else:
                amount=2 if down else birth(2,other)
            if L:oneleft=2*amount
            else:oneright=2*amount
        generic=2*base-double-oneleft-oneright
        assert 0<=generic<=2*base and 0<=d<=4
        for l,r,weight in ((1,1,double),(1,0,oneleft),(0,1,oneright),(0,0,generic)):
            add=2*bonus if l==r==0 else 0
            if weight or add:
                ret.append((d,l,r,0 if down else weight,add,weight if down else 0))
    return ret
