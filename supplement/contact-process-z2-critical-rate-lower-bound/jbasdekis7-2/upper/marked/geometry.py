"""Exhaustive audit of local marking rules by a finite Hall test.

For each neighbor, label a site by the smaller of its two target coordinates.
The middle sites use their own coordinates. Place the leftmost occupied
coordinate at zero and reduce each gap between occupied coordinates to 1 or 2.
This preserves every equality, adjacency and target coincidence. Test all
such triples only for jumps generating marks. Other jumps use the basic
count and the guaranteed crossing deficit directly.
"""
from itertools import product
from functools import cache
import rules
import sys

@cache
def moves(a,b,c):
    return [(i,j,k,a-i,b-j,c-k) for i,j,k in product(range(2),repeat=3)
            if (i or j or k) and i<=a and j<=b and k<=c]

def layouts(a,b,c):
    for i,j,k,u,v,w in moves(a,b,c):
        if u+v+w==0:yield i,j,k
        else:
            for x,y,z in layouts(u,v,w):
                yield i|(x<<1),j|(y<<1),k|(z<<1)
                yield i|(x<<2),j|(y<<2),k|(z<<2)

def crossing(x,y):
    return (x&y).bit_count()+((x<<1)&y).bit_count()

def categories(x,y,z):
    two=y.bit_count()==2
    def flag(t):
        u=t.bit_count()
        return int(1<=u<=2 and (u==1 or not two) and crossing(t,y)<=int(two or u==2))
    return 2*flag(x)+flag(z)

def audit(count=2):
    labels=rules.edges(count)
    tested=0
    for (a,b,r),(u,c,s) in product(labels,repeat=2):
        if b!=u:continue
        channels=rules.transitions(a,b,c,r,s,count)
        for d in (1,2):
            need=[0]*4
            for new,left,right,base,extra,death in channels:
                if new==d:need[2*left+right]+=base+extra+death
            if not any(need[1:]):continue
            def supports(mask,kind):
                return any(mask&(1<<t) and kind&t==t for t in range(4))
            # Hall test for two copies of every physical arrow or clock.
            requirements=[(sum(n for t,n in enumerate(need) if mask&(1<<t)),
                           tuple(k for k in range(4) if supports(mask,k))) for mask in range(1,16)]
            requirements=[(n,available) for n,available in requirements if n]
            for x,y,z in layouts(a,b,c):
                if r and crossing(x,y)>int(a+b==3):continue
                if s and crossing(z,y)>int(c+b==3):continue
                got=[0]*4
                if d<b:
                    pool=y
                    while pool:
                        bit=pool&-pool
                        got[categories(x,y^bit,z)]+=2
                        pool^=bit
                else:
                    for pool in (x&~y,(x<<1)&~y,z&~y,(z<<1)&~y):
                        while pool:
                            bit=pool&-pool
                            got[categories(x,y|bit,z)]+=2
                            pool^=bit
                for n,available in requirements:
                    if n>sum(got[t] for t in available):
                        raise ValueError('insufficient arrows',a,b,c,r,s,d,x,y,z,need,got,n,available)
                tested+=1
    return tested

if __name__=='__main__':
    print('local cases',audit(int(sys.argv[1]) if len(sys.argv)>1 else 2))
