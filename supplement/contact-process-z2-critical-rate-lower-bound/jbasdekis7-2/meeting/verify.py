"""Pointwise checks for the conditional intersection estimate. No optimizer."""
from fractions import Fraction as Q
from pathlib import Path
import json
from grids import Grid

if not __debug__: raise RuntimeError("Require Python assertions")
HERE=Path(__file__).resolve().parent

def upper(g,row,scale,lo,hi,obj,units):
    # Return a coefficient rounded up to units, and exact singleton cost.
    assert scale>0 and units>0 and 0<lo<=hi
    n=len(g.states)
    assert len(row)==n+(1<<len(g.shift)) and all(type(x) is int for x in row)
    f={0:0,**dict(zip(g.states,row[:n],strict=True))}
    for i,z in enumerate(g.out):
        if z:assert f[g.canon[1<<i]]>=0
    cost=-sum(f[g.canon[1<<i]] for i in range(g.n))
    z=row[n:]
    maximum=0
    for j,s in enumerate(g.states):
        a=sum(z[x]-z[y] for x,y in g.trans(s))
        mult=len(g.orbits[s])
        need=obj[j]*scale-Q(a,mult)
        recovery=arrows=0
        for i,b in enumerate(g.out):
            diff=f[g.rr(s,i)]-f[s]
            if s&1<<i:
                recovery+=diff
            else:
                arrows+=(s&g.nb[i]).bit_count()*diff+b*min(0,diff)
        for rate in (lo,hi):
            req=(need-recovery-rate*arrows)*g.n*units/(s.bit_count()*scale)
            maximum=max(maximum,-((-req)//1))
    return maximum,Q(cost,scale)

def check(w,verbose=True):
    g=Grid(w['radius'])
    local=Grid(w['observed'])
    D=w['scale']; units=w['units']
    assert all(type(v) is int for v in (D,units)) and D>0 and units>0
    lo=Q(w['lo']); hi=Q(w['hi'])
    coeff={}
    assert len(local.labels)+1==len(w['rows'])
    for mask,row in zip(local.labels,w['rows'][:-1],strict=True):
        target=sum(1<<g.index[p] for j,p in enumerate(local.points) if mask&1<<j)
        obj=[Q(sum(int(m&target==1) for m in g.orbits[s]),len(g.orbits[s])) for s in g.states]
        value,_=upper(g,row,D,lo,hi,obj,units)
        coeff[mask]=min(units,value)
    obj=[Q(coeff[local.canon[g.inner(s,local)]],units) if s&1 else Q(0) for s in g.states]
    value,cost=upper(g,w['rows'][-1],D,lo,hi,obj,units)
    if verbose:
        print("Range",lo,hi,"window",g.n,"orbits",len(g.states),"inner masks",len(coeff))
        print("Two-stage intersection bound",Q(value,units),"source",cost)
    return Q(value,units),cost

if __name__=="__main__":
    import sys
    for arg in sys.argv[1:] or ['square.json']:
        report=check(json.loads((HERE/arg).read_text()))
        assert report[0]<Q(1,2)
