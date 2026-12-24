"""Exact diagonal quotient by (3,-3), retaining all three colors.

A site (x,y) on row i=x+y has color (x+i) mod 3. Its two neighbors
in each adjacent row have precisely the two other colors. Masks label
subsets of {0,1,2}. Transfer labels use row counts and overlap surplus.
"""
from itertools import product

cap=3
alphabet=range(4)

def birth(a,b):
    return 0 if a==cap else max(2*(b-a),int(a==b>0))

def label(x,y):
    a,b=x.bit_count(),y.bit_count()
    eligible=2*b-a*b+(x&y).bit_count()
    return a,b,eligible-birth(a,b)

def edges():
    return [(a,b,0) for a,b in product(alphabet,repeat=2)]+[(1,2,1),(2,1,1),(1,1,1),(2,2,1)]

def table():
    labels=edges()
    rows=set()
    for x,y,z in product(range(8),repeat=3):
        k,l=labels.index(label(x,y)),labels.index(label(y,z))
        moves={}
        for bit in (1,2,4):
            dest=(labels.index(label(x,y^bit)),labels.index(label(y^bit,z)))
            row=moves.setdefault(dest,[0,0])
            if y&bit:row[1]+=1
            else:row[0]+=(x&~bit).bit_count()+(z&~bit).bit_count()
        route=tuple((i,j,b,d) for (i,j),(b,d) in sorted(moves.items()) if b+d)
        rows.add((k,l,route))
    return sorted(rows)

def split(row):
    k,l,route=row
    labels=edges()
    a,b,r=labels[k];_,c,s=labels[l]
    extra=r+s
    items=[]
    for i,j,up,down in route:
        reserve=min(extra,up)
        extra-=reserve
        items.append((i,j,up-reserve,down,reserve))
    assert not extra
    assert sum(n for i,j,n,d,r in items)==birth(b,a)+birth(b,c)
    return items

if __name__=='__main__':
    rows=table()
    pairs=sorted(set((i,j) for i,j,route in rows))
    print('triple orbits after grouping',len(rows),'edge patterns',len(pairs))
    print('routes',sum(len(split(row)) for row in rows))
