"""Exact enclosures of b_1 for the algebraic kinetic expansion.

Uses integer elimination in the dihedral quotient. The resulting positive
vectors are verified on the full 256-state matrix. No external dependencies.
"""
from fractions import Fraction as F

sites = [(x,y) for x in (-1,0,1) for y in (-1,0,1) if x or y]
bit = {z:1 << i for i,z in enumerate(sites)}
neighbors = [(1,0),(-1,0),(0,1),(0,-1)]
maps = [[bit[(i*x,j*y) if not swap else (i*y,j*x)] for x,y in sites]
        for i in (-1,1) for j in (-1,1) for swap in (False,True)]
orbit = [min(sum(b for i,b in enumerate(a) if w >> i & 1) for a in maps)
         for w in range(256)]
reps = sorted(set(orbit))
idx = {v:j for j,v in enumerate(reps)}


def matrices(p):
    """Return sparse integer rows of A, B, where A + rate*B = den(p)*L."""
    u,d = p.numerator,p.denominator
    A,B = [],[]
    for w in range(256):
        occ = [(x,y) for i,(x,y) in enumerate(sites) if w >> i & 1]
        a,b = {w:-d},{w:4*d}
        def transition(row,z,weight):
            row[w] -= weight
            if z is not None:
                row[z] = row.get(z,0) + weight
        for x,y in occ:
            transition(a,w ^ bit[(x,y)],d)
            for dx,dy in neighbors:
                z = x+dx,y+dy
                if z == (0,0):
                    transition(b,None,d)
                elif z in bit:
                    transition(b,w | bit[z],d)
        for dx,dy in neighbors:
            if w & bit[(dx,dy)]:
                transition(b,None,d)
            else:
                shifted = sum(bit.get((x-dx,y-dy),0) for x,y in occ)
                transition(b,shifted | bit[(-dx,-dy)],u)
                transition(b,shifted,d-u)
            transition(b,w | bit[(dx,dy)],d-u)
        A.append(a)
        B.append(b)
    return A,B


def solve(A,B,t):
    m,n = t.numerator,t.denominator
    N = len(reps)
    rows = []
    for w in reps:
        r = [0]*N+[1]
        for matrix,q in ((A,n),(B,m)):
            for j,b in matrix[w].items():
                r[idx[orbit[j]]] -= q*b
        rows.append(r)
    last = 1
    for i,r in enumerate(rows):
        pivot = r[i]
        assert pivot
        for s in rows[i+1:]:
            for k in range(i+1,N+1):
                s[k],rem = divmod(pivot*s[k]-s[i]*r[k],last)
                assert not rem
            s[i] = 0
        last = pivot
    v = [F(0)]*N
    for i in reversed(range(N)):
        r = rows[i]
        v[i] = F(r[-1]-sum(r[k]*v[k] for k in range(i+1,N)),r[i])
    return [v[idx[orbit[w]]] for w in range(256)]


def action(A,B,t,v):
    return [sum(c*v[j] for j,c in a.items()) + t*sum(c*v[j] for j,c in b.items())
            for a,b in zip(A,B)]


def pencil(A,B,t):
    n = len(reps)
    first = [[0]*n for _ in reps]
    second = [[0]*n for _ in reps]
    for w in reps:
        i = idx[w]
        for j,c in A[w].items():
            first[i][idx[orbit[j]]] -= c
            second[i][idx[orbit[j]]] -= c*t.denominator
        for j,c in B[w].items():
            second[i][idx[orbit[j]]] -= c*t.numerator
    return first,second


def determinant(rows):
    n = len(rows)
    last=1
    for i,r in enumerate(rows):
        pivot = r[i]
        assert pivot
        for s in rows[i+1:]:
            for k in range(i+1,n):
                s[k],rem=divmod(pivot*s[k]-s[i]*r[k],last)
                assert not rem
            s[i]=0
        last=pivot
    return last


def determinant_coefficients(first,second):
    """Interpolate n! det(first + x second) via integer forward differences."""
    from math import factorial
    n=len(first)
    vals = [determinant([[a+x*b for a,b in zip(f,g)] for f,g in zip(first,second)])
            for x in range(n+1)]
    powers = [1]
    coeffs = [0]*(n+1)
    for j in range(n+1):
        scale = factorial(n)//factorial(j)*vals[0]
        for k,c in enumerate(powers):
            coeffs[k] += c*scale
        vals = [b-a for a,b in zip(vals,vals[1:])]
        powers = [a-j*b for a,b in zip([0]+powers,powers+[0])]
    return coeffs


def verify(p,lower,upper):
    lo,hi=F(lower),F(upper)
    A,B=matrices(p)
    for matrix in (A,B):
        grouped=[]
        for row in matrix:
            counts=[0]*len(reps)
            for j,c in row.items():
                counts[idx[orbit[j]]] += c
            grouped.append(counts)
        assert all(grouped[w]==grouped[orbit[w]] for w in range(256))
    for x,sign in ((lo,1),(hi,-1)):
        v = solve(A,B,x)
        assert min(sign*u for u in v)>0
        assert set(action(A,B,x,v)) == {F(-1,x.denominator)}
    coeffs = determinant_coefficients(*pencil(A,B,lo))
    assert len(coeffs)==52 and min(coeffs)>0
    assert determinant(pencil(A,B,hi)[1])<0
    print(f"p={p}, {lower} < b_1 < {upper}, all {len(coeffs)} coefficients positive")


if __name__ == "__main__":
    print(f"{len(reps)} orbits of {len(orbit)} states")
    verify(F(0),"0.351353912691","0.351353912692")
    verify(F(1,2),"0.354563042096","0.354563042097")
    verify(F(1),"0.359026597301","0.359026597302")
