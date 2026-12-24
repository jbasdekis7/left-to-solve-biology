"""Independent small-family fixture with full point-set arithmetic."""
from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from pathlib import Path
import re
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory

from large_verify import parameters

K,SPAN,CUT = 5,4,44
RATE = Fraction(1,5)
SCALE = 1<<16
ROOT = Path(__file__).resolve().parent
NEIGHBORS = ((1,0),(-1,0),(0,1),(0,-1))


def adjacent(site):
    return {(site[0]+dx,site[1]+dy) for dx,dy in NEIGHBORS}


def dist(a,b):
    return (a[0]-b[0])**2+(a[1]-b[1])**2


@cache
def canonical(s):
    if not s:
        return 0
    options=[]
    for transpose,a,b in product((False,True),(-1,1),(-1,1)):
        t=[(a*y,b*x) if transpose else (a*x,b*y) for x,y in s]
        l=min(x for x,y in t)
        u=min(y for x,y in t)
        w=max(x for x,y in t)-l+1
        options.append((w<<56)+sum(1<<(x-l+w*(y-u)) for x,y in t))
    return min(options)


def points(key):
    w=key>>56
    return tuple((i%w,i//w) for i in range(56) if key & (1<<i))


def family(site, diameter, budget):
    # Grow connected sets, then enumerate all subsets separately.
    keys={0}
    layer={canonical(frozenset([(0,0)]))}
    for n in range(1,K+1):
        nxt=set()
        for key in layer:
            pts=points(key)
            for a in range(1,n+1):
                keys.update(canonical(frozenset(s)) for s in combinations(pts,a))
            for z in set().union(*(adjacent(a) for a in pts))-set(pts):
                t=frozenset(pts+(z,))
                span=sum(max(v)-min(v) for v in zip(*t))
                remaining=budget-site*len(t)
                diam2=max(dist(x,y) for x,y in combinations(t,2))
                if span<=SPAN and remaining>=0 and diam2*diameter**2<=remaining**2:
                    nxt.add(canonical(t))
        layer=nxt
    return sorted(keys,key=lambda z:(len(points(z)),z))


@cache
def constants(d,m,flags):
    return parameters(RATE,d,m,flags)


@cache
def raw_system(d,m):
    from large_entry import system
    return system(RATE,d,m)


@cache
def flow_data():
    from flow import prices
    return prices(RATE,4*(K-1))


@cache
def memory_data():
    from memory import table
    return table(RATE,4*(K-1))


def extra_coefficients(d,m,single,n,v,t,flow=False,width=1,memory=False):
    # Direct substitution into the two original flux inequalities, before
    # clearing any denominators or expanding in the geometry parameters.
    base=raw_system(d,m)
    c=base.corrected if single else base.c
    beta=base.beta if single else Fraction(1)
    ep=base.e+base.du*max(0,m-4)/(3+RATE*(d+(6 if single else 10)))
    T=1-RATE*(1-2*base.theta)*base.b
    B=(base.b+base.dg*max(0,m-4)/(4+RATE*(d+2)))/T
    back=base.b/T
    saved=RATE*max(0,v-d+m)/(3+RATE*(d+2))
    a=2+RATE*v-saved
    chi=saved/(4+RATE*(d+6))
    lost=RATE*t/(3+RATE*(d+4))
    eps=lost/(4+RATE*(d+8))
    tau=RATE*t-lost
    if flow and width<=3:
        item=flow_data().get((d,m,0 if single else 2))
        if item:
            H,F0=item
            if H*c<beta and F0*beta>=ep*H:
                beta,c,ep=H,Fraction(1),F0
    if memory and width<=3:
        history=memory_data().get((d,m,0 if single else 2))
        if history:
            assert tuple(history[:2])==item
            if history.returns>=B:
                back=B=history.returns
            av=max(1/(3+RATE*(d+2)),history.near)
            cov=max(1/(4+RATE*(d+6)),history.after_near)
            out=max(1/(3+RATE*(d+4)),history.free)
            post=max(1/(4+RATE*(d+8)),history.after_free)
            a=2+RATE*(v-max(0,v-d+m)*av)
            chi=RATE*max(0,v-d+m)*av*cov
            eps=RATE*t*out*post
            tau=RATE*t*(1-out)
    g=B if beta>c*a and B*(1+chi+eps)<1 else Fraction(0)
    # With denominator coefficient 1 on G, eliminating R introduces the
    # ratio (1-g(1+chi+eps))/(c+ep*eps).
    r=(1-g*(1+chi+eps))/(c+ep*eps)
    den=n+g*(a+tau)+r*(beta+ep*tau)
    return tuple(int(SCALE*x/den) for x in (1,RATE*(g+r*ep),RATE*back))


def build(path,flags,negative=False,geometry=None):
    site, diameter, budget=geometry or (4,6,CUT)
    header=int(f'{site:02d}{diameter:02d}{budget:04d}') if geometry else CUT
    keys=family(site,diameter,budget)
    ids={key:i for i,key in enumerate(keys)}
    h=[((i*i*19+i*23)%11)-5 for i in range(len(keys))]
    h[0]=0
    h[1]=-10**8 if negative else 10**8
    p,q=RATE.as_integer_ratio()
    output=bytearray(struct.pack('<8i',K,SPAN,header,len(keys),p,q,16,flags))
    output.extend(struct.pack(f'<{len(keys)}q',*h))
    net=[0]*len(keys)
    pos_rows=pos_arrows=tested=tested_sites=group_direct=empty_direct=0
    charge=discount=row_mass=ext_mass=arrows=exterior=relaxations=activations=indirects=doubled=0
    for k in range(1,K+1):
        out=defaultdict(int)
        for j,key in enumerate(keys):
            x=frozenset(points(key))
            if len(x)!=k:
                continue
            row_mass+=k*abs(h[j])
            pos_rows+=k*max(0,h[j])
            for site in x:
                net[j]-=q*SCALE*h[j]
                net[ids[canonical(x-{site})]]+=q*SCALE*h[j]
                for a in adjacent(site)-x:
                    arrows+=1
                    pos_arrows+=max(0,h[j])
                    net[j]-=p*SCALE*h[j]
                    y=canonical(x|{a})
                    if y in ids:
                        net[ids[y]]+=p*SCALE*h[j]
                    else:
                        out[y]+=h[j]
        pairs,tri,mono=[],[],[]
        for pos,key in enumerate(sorted(out)):
            z=out[key]
            ext_mass+=abs(z)
            exterior+=1
            pts=points(key)
            x=frozenset(pts)
            valid=[i for i,s in enumerate(pts) if canonical(x-{s}) in ids]
            def bits(group):
                return sum(1<<pts.index(s) for s in group)
            def ix(shape):
                return ids[canonical(shape)]
            mode=None
            if len(valid)>=3 and pos%7==0:
                groups=[frozenset({pts[i]}) for i in valid[:3]]
                tri.append((pos,*map(bits,groups)))
            elif pos%11==0:
                mono.append((pos,valid[-1]))
                groups=[frozenset({pts[valid[-1]]})]
            else:
                if len(valid)==1:
                    i=valid[0]
                    order=sorted(pts,key=lambda y:dist(pts[i],y))
                    keep=max((frozenset(order[:s]) for s in range(1,len(x))
                              if canonical(frozenset(order[:s])) in ids),key=len)
                    other=x-keep
                else:
                    i,j=max(combinations(valid,2),key=lambda ij:dist(pts[ij[0]],pts[ij[1]]))
                    other=frozenset({pts[j]})
                if pos%4:
                    if len(valid)>1:
                        i=valid[-1]
                        other=frozenset({pts[valid[0]]})
                        if pos%5==0:
                            more=x-other-{pts[i]}
                            if more:
                                other=other|{min(more)}
                    mode=(pos//4)%4
                    joint=[(a,b) for a,b in combinations(valid,2)
                           if any(w not in valid and pts[w] in adjacent(pts[a]) & adjacent(pts[b])
                                  for w in range(len(pts)))]
                    if joint and pos%3:
                        i,j=joint[-1]
                        other=frozenset({pts[j]})
                        mode|=2
                    if flags in (30,62,126) and len(x)==3:
                        other=x-{pts[i]}
                        mode=3
                    pairs.append((pos,i,bits(other),mode))
                groups=[frozenset({pts[i]}),other]
            r=len(groups)
            w=x.difference(*groups)
            residual=(-1)**(r+1)*z
            if residual>0:
                charge+=residual
                if sum(len(g)==1 for g in groups)>=2:
                    discount+=residual
            for length in range(1,r+1):
                for removed in combinations(groups,length):
                    net[ix(x.difference(*removed))]+=(-1)**(length+1)*SCALE*p*z
            if mode is None or (not w and flags not in (30,62,126)):
                continue
            free=frozenset(pts[i] for i in valid)&w
            edges=[(a,b) for a in w for b in adjacent(a)-w]
            d=len(edges)
            m=sum(b not in x for a,b in edges)
            v=sum(a in free for a,b in edges)
            extra=[]
            if mode&1:
                targets=groups if len(other)==1 else (
                    [other] if flags in (30,62,126) and len(other)==2 else [])
                for g in targets:
                    for j in g:
                        for y in adjacent(j)-x:
                            if canonical((x-g)|{y}) in ids:
                                extra.append((g,y))
                                group_direct+=len(g)>1
                                empty_direct+=not w
            links=[]
            multiplicity=0
            if mode&2:
                for y in w-free:
                    incident=[g for g in groups if len(g)==1 and g<=adjacent(y)]
                    links.extend((g,y) for g in incident)
                    multiplicity=max(multiplicity,len(incident))
            doubled+=multiplicity==2
            if not (free or extra or links):
                continue
            if z>0:
                tested+=z
                tested_sites+=z*len(w)
            if flags in (30,62,126):
                recovery,direct,indirect=extra_coefficients(
                    d,m,len(other)==1,len(free),v,len(extra),flags&32,len(other),flags&64)
            else:
                e,b,c,beta,cs=constants(d,m,flags)
                if flags&8:
                    eta=1/(4+RATE*(d+10)) if (flags&3)==2 else 0
                    b=b/(1-RATE*(1-2*eta)*b)
                else:
                    b=b/(1+RATE*multiplicity*b)
                b0=b
                if len(groups[1])>1:
                    beta=Fraction(1)
                else:
                    c=cs
                a=2+RATE*v
                if beta<=c*a:
                    b=0
                alpha=(1-b)*e+b*c
                bottom=(1-b)*beta + c*len(free) + c*b*a + alpha*RATE*len(extra)
                recovery=int(SCALE*c/bottom)
                direct=int(SCALE*alpha*RATE/bottom)
                indirect=int(SCALE*c*b0*RATE/bottom)
            for site in free:
                relaxations+=1
                base=x-{site}
                for take in range(3):
                    for subset in combinations(groups,take):
                        net[ix(base.difference(*subset))]+=(-1)**take*p*z*recovery
            for g,y in extra:
                activations+=1
                net[ix(w)]+=p*z*direct
                net[ix((x-g)|{y})]+=p*z*direct
                net[ix(w|{y})]-=p*z*direct
                net[ix(x-g)]-=p*z*direct
            for g,y in links:
                indirects+=1
                net[ix(w)]-=p*z*indirect
                net[ix((x-g)-{y})]-=p*z*indirect
                net[ix(x-g)]+=p*z*indirect
                net[ix(w-{y})]+=p*z*indirect
        output.extend(struct.pack('<3i',len(pairs),len(tri),len(mono)))
        for row in pairs+tri+mono:
            output.extend(struct.pack(f'<{len(row)}i',*row))
    path.write_bytes(output)
    upper=p*SCALE*charge+sum(max(t,t*len(points(key))) for t,key in zip(net[1:],keys[1:]))
    assert (upper>0)==negative
    if flags in (30,62,126):
        assert group_direct>0 and empty_direct>0, (group_direct,empty_direct)
    return dict(A=pos_rows,D=pos_arrows,B=tested,W=tested_sites,upper=upper,charge=charge,arrows=arrows,exterior=exterior,
                relaxations=relaxations,activations=activations,row_mass=row_mass,
                ext_mass=ext_mass,discount=discount,via=indirects,twice=doubled)


def check(path,checker,flags,negative=False,geometry=None):
    expected=build(path,flags,negative,geometry)
    cmd=[sys.executable,'-B',str(ROOT/'large_verify.py'),'--snapshot',str(path),
         '--rate',str(RATE),'--checker',str(checker)]
    proc=subprocess.run(cmd,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    if (proc.returncode!=0)!=negative:
        raise ValueError(proc.stdout)
    probes={'A':'positive row mass','D':'positive boundary mass','B':'tested exterior mass',
            'W':'tested vacancy mass','upper':'upper','charge':'charge','arrows':'arrows','exterior':'exterior',
            'relaxations':'relaxations','activations':'direct arrows','row_mass':'row mass',
            'ext_mass':'exterior mass','discount':'two singleton hits','via':'indirect arrows','twice':'twice'}
    for key,value in expected.items():
        match=re.search(r'\b'+probes[key]+r' (-?\d+)',proc.stdout.split('deletions ')[-1])
        assert match and int(match.group(1))==value,(key,value,proc.stdout)
    assert expected['activations']>0 and expected['relaxations']>0 and expected['via']>0
    print('flags',flags,'reject' if negative else 'accept',expected)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions must be enabled')
    checker=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else ROOT/'large_audit'
    with TemporaryDirectory() as where:
        path=Path(where)/'example.bin'
        for flags in (0,1,2,4,5,6,8,9,10,12,13,14,30,62,126):
            check(path,checker,flags)
        for flags in (6,30,62,126):
            check(path,checker,flags,negative=True)
        for negative in (False,True):
            check(path,checker,30,negative,geometry=(16,40,211))
