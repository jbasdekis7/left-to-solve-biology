"""Independent integer check on every binary pattern in a three-by-three box."""
from fractions import Fraction as Q
from pathlib import Path
from itertools import product
import json

if not __debug__:raise ValueError("Assertions required")
xy=[(0,0)]+[z for z in product(range(-1,2),repeat=2) if z!=(0,0)]
def rot(s):
    return frozenset((y,-x) for x,y in s)
def mirror(s):
    return frozenset((x,-y) for x,y in s)
def sym(s):
    result=[]
    for _ in range(4):
        result.extend((s,mirror(s)))
        s=rot(s)
    return result
def mask(s):
    return sum(2**xy.index(z) for z in s)
def rep(s):
    return min(mask(a) for a in sym(s))

def run(path="square.json"):
    w=json.loads(Path(__file__).with_name(path).read_text())
    assert w["radius"]==w["observed"]==2
    units=w["units"]; scale=w["scale"]
    assert type(units)==type(scale)==int and min(units,scale)>0
    rates=tuple(map(Q,(w["lo"],w["hi"])))
    assert 0<rates[0]<=rates[1]
    configurations=[frozenset(xy[j] for j in range(9) if k>>j&1) for k in range(512)]
    canonical={s:rep(s) for s in configurations}
    reps=sorted(set(canonical.values())-{0})
    masks=[k for k in reps if k%2]
    assert len(reps)==101 and len(masks)==51 and len(w["rows"])==52
    left=[p for p in xy if p[0]<1]
    right=[(x+1,y) for x,y in left]
    def index(patch,s):
        return sum(2**j for j,p in enumerate(patch) if p in s)
    indices={s:[(index(left,a),index(right,a)) for a in sym(s)] for s in configurations}
    targets={k:[mask(a) for a in sym(configurations[k])] for k in masks}
    step={}
    for j,s in enumerate(configurations):
        line=[]
        for p in xy:
            if p in s:
                line.append((canonical[s-{p}],True,0,0))
            else:
                x,y=p
                nb={(x-1,y),(x+1,y),(x,y-1),(x,y+1)}
                line.append((canonical[s|{p}],False,len(nb&s),len(nb-set(xy))))
        step[j]=line
    table={}
    checked=0
    for target,row in zip(masks+[None],w["rows"],strict=True):
        assert len(row)==165 and all(type(x) is int for x in row)
        f=dict(zip(reps,row[:101],strict=True))
        f[0]=0
        z=row[101:]
        best=0
        for j,s in enumerate(configurations):
            now=canonical[s]
            # Eight times the objective in units of 1 / units.
            if target is None: obj=8*table[now] if j%2 else 0
            else: obj=units*sum((j&t)==1 for t in targets[target])
            for p,q in [r.as_integer_ratio() for r in rates]:
                generator=0
                for new,recovery,inside,outside in step[j]:
                    change=f[new]-f[now]
                    if recovery:generator+=q*change
                    else:generator+=min(p*inside*change,p*(inside+outside)*change)
                translation=sum(z[i]-z[k] for i,k in indices[s])
                deficiency=q*scale*obj-units*(8*generator+q*translation)
                if j==0:assert deficiency<=0
                else:
                    den=8*q*scale*len(s)
                    best=max(best,(9*deficiency+den-1)//den)
                checked+=1
        if target is not None:table[target]=min(units,best)
    offset=-sum(f[canonical[frozenset([p])]] for p in xy)
    print(checked,"labeled-state endpoint checks on",len(configurations),"patterns")
    print("Rates",*rates,"bound",Q(best,units),"source",Q(offset,scale))
    return Q(best,units),Q(offset,scale)

if __name__=="__main__":
    import sys
    for arg in sys.argv[1:] or ['square.json']:
        b,offset=run(arg)
        assert b<Q(1,2)
