"""Second exact verifier with expanded jump kernel, sparse actions and
optional finite-word checks directly against the three-color row generator.

Run python3 -IS cross.py --stress 4 witness.json
"""
from functools import cache,lru_cache
from fractions import Fraction
from itertools import product
from pathlib import Path
from math import prod
import json,argparse


def check(test,*context):
    if not test:raise ValueError(*context)


def unique(pairs):
    check(len(dict(pairs))==len(pairs),"duplicate key")
    return dict(pairs)


def table(values,*sizes):
    if not sizes:
        check(type(values) is int,"integer required")
    else:
        check(type(values) is list and len(values)==sizes[0],"array dimensions")
        for sub in values:table(sub,*sizes[1:])


def verify(data,depth=2,stress=0):
    check(type(depth) is int and depth>=0,"depth")
    check(type(data) is dict and set(data)=={
        "rate","scale","capacity","head","band","K","K_tail","Y","Y_tail","conductance",
        "C","F","basis","R","S","full"},"unexpected keys")
    d,cap,h,bw=(data[k] for k in ("scale","capacity","head","band"))
    check(all(type(x) is int for x in (d,cap,h,bw)) and d>0 and (cap,h,bw)==(3,5,2),
          "invalid dimensions")
    check(type(data["rate"]) is str,"rational required")
    rate=Fraction(data["rate"])
    check(rate>0,"rate")
    p,q=rate.numerator,rate.denominator
    w=bw+1
    alphabet=range(cap+1)
    weights=data["basis"]
    table(weights,2,cap+1,3)
    for orient in weights:
        check(min(min(vals) for vals in orient)>=0,"negative basis")
        check(orient[0][0]==0,"vacuum basis")
    table(data["conductance"],h)
    check(min(data["conductance"])>0,"nonpositive conductance")
    for name in ("K","Y"):
        table(data[name],cap+1,h,w)
        table(data[name+"_tail"],w)
        check(not any(data[name][0][0]),"vacuum row",name)
    size=len(data["C"][0][0])
    count=len(data['R'])
    check(0<size<=h and count==4,"corner width or marks")
    for name in ("C","F"):table(data[name],cap+1,cap+1,size,size)
    for name in ("R","S"):table(data[name],count,size,size)

    full=data["full"]
    check(type(full) is int and full in (0,1),"gauge type")
    colors=frozenset(range(3))
    states=tuple(frozenset(i for i in colors if mask&(1<<i)) for mask in range(8))

    def edge(x,y):
        a,b=len(x),len(y)
        return a,b,int(0<a<3 and 0<b<3 and (x<=y or y<=x))

    def births(a,b):
        if a==cap:return 0
        if b>a:return 2*(b-a)
        return int(b==a and a>0)

    edges=sorted({edge(x,y) for x,y in product(states,repeat=2)})
    contexts=sorted({(edge(x,y),edge(y,z)) for x,y,z in product(states,repeat=3)})
    for x,y in product(states,repeat=2):
        a,b,r0=edge(x,y)
        total=sum(i!=j for i in y for j in colors-x)
        check(total==births(a,b)+r0,"wrong available count",x,y)

    @cache
    def events(x,y,z):
        transitions=[]
        for i in colors:
            nxt=y^{i}
            if i in y:transitions.append((nxt,0,1))
            else:
                arrivals=sum(i!=j for side in (x,z) for j in side)
                if arrivals:transitions.append((nxt,arrivals,0))
        return transitions

    @cache
    def key(x,y,z):
        by_target={}
        for v,up,dn in events(x,y,z):
            target=(edge(x,v),edge(v,z))
            last=by_target.get(target,(0,0))
            by_target[target]=(up+last[0],dn+last[1])
        return edge(x,y),edge(y,z),tuple((i,j,b,t) for (i,j),(b,t) in sorted(by_target.items()))
    cases={key(x,y,z) for x,y,z in product(states,repeat=3)}
    vacuum=(0,0,0)

    def corner(primary,marked,e,i,j):
        if min(i,j)<0 or max(i,j)>=size:return 0
        a,b,r=e
        block=data[marked][{(1,2):0,(2,1):1,(1,1):2,(2,2):3}[a,b]] if r else data[primary][a][b]
        return block[i][j]
    def C(e,i,j):return corner("C","R",e,i,j)
    def F(e,i,j):return corner("F","S",e,i,j)
    for e in edges:
        for i,j in product(range(size),repeat=2):
            if abs(i-j)>bw:check(C(e,i,j)==0,"off-band correction")
            if abs(i-j)>w:check(F(e,i,j)==0,"off-band gauge")
            if e==vacuum:
                check(C(e,i,j)==0,"C_00")
                if min(i,j)==0:check(F(e,i,j)==0,"F_00")

    def r(i):
        return data["conductance"][i] if i<h else d

    @cache
    def K(a,i,j):
        lo=min(i,j); offset=abs(i-j)
        if lo<0 or offset>w-1:return 0
        row=data["K"][a][lo] if lo<h else data["K_tail"]
        return row[offset]

    def Y(a,i,j):
        lo=min(i,j); offset=abs(i-j)
        if lo<0 or offset==0 or offset>w:return 0
        row=data["Y"][a][lo] if lo<h else data["Y_tail"]
        return row[offset-1] if i<j else -row[offset-1]

    def J(e,i,j):return K(e[0],i,j)+C(e,i,j)

    @cache
    def P(e,i,j,left=False):
        def V(k):return J(e,j,k) if left else J(e,k,j)
        return d*d*(i==j)+r(i)*(V(i-1)-V(i))+r(i+1)*(V(i+1)-V(i))

    @cache
    def column(e,j,left=False):
        return tuple((i,P(e,i,j,left)) for i in range(max(0,j-w),j+w+1) if P(e,i,j,left))

    for e in edges:
        for j in range(h+w+2):
            col=column(e,j)
            dual=column(e,j,True)
            mass=sum(pv for i,pv in col)
            check(mass==d*d-r(0)*J(e,0,j),"wrong mass",e,j)
            if e==vacuum:
                check(dual==col,"inconsistent vacuum")
                check(mass==d*d,"vacuum mass")
                if j==0:check(col==((0,d*d),),"vacuum action")

    @lru_cache(maxsize=14000)
    def act(e,v,left=False):
        out=[0]*(len(v)+w)
        for j,x in enumerate(v):
            if x:
                for i,pv in column(e,j,left):out[i]+=pv*x
        return tuple(out)

    for k,l in contexts:
        for j in range(h+2*w+2):
            v=(0,)*j+(1,)
            right=act(k,act(l,v))
            left=act(l,act(k,v,True),True)
            for vec,theta in [(right,weights[0][k[0]]),(left,weights[1][l[1]])]:
                vec=vec+(0,)*4
                check(all(1000*vec[i+1]>=t*vec[i] for i,t in enumerate(theta)),
                      "product outside cone",k,l,j)
            check(min(right)>=0,"negative right product",k,l,j)
            check(min(left)>=0,"negative left product",k,l,j)
    survival=1-Fraction(sum(act((0,1,0),act((1,0,0),(1,)))),d**4)
    check(0<survival<=1,"singleton")

    @cache
    def Q(a,b,m,i,j):
        x=K(a,i,j)
        z=2*q*Y(a,i,j)
        if a:z+=q*a*(K(a-1,i,j)-x)
        n=births(a,b)+full*m
        if n:z+=2*p*n*(K(a+1,i,j)-x)
        return z

    def entry(k,l,route,i,j):
        # Expand W increments and cancel the middle K term against the
        # shifted gauge. A basic-count gauge leaves the overlap surplus.
        a,b,r0=k
        _,c,s0=l
        v=0
        for z in range(max(0,i-w,j-w),min(i+w,j+w)+1):
            left=P(k,z,i,True)
            right=P(l,z,j)
            v+=(Q(a,b,r0,i,z)+2*q*F(k,i,z))*right+left*(Q(b,a,r0,j,z)-2*q*F(l,z,j))
            for k1,l1,up,dn in route:
                v+=2*(p*up+q*dn)*((C(k1,i,z)-C(k,i,z))*P(l1,z,j)+left*(C(l1,z,j)-C(l,z,j)))
            if not full and r0+s0:
                v+=2*p*(r0+s0)*left*(K(b+1,z,j)-K(b,z,j))
        return v

    threshold=h+w+1
    n=threshold+2*w
    kernels={}
    for k,l,route in cases:
        coeffs={}
        for lo in range(threshold+1):
            for shift in range(-2*w,2*w+1):
                i,j=lo+max(shift,0),lo+max(-shift,0)
                v=entry(k,l,route,i,j)
                if lo==threshold:check(v==0,"bulk mismatch",k,l,i,j)
                if v:coeffs[i,j]=v
        kernels[k,l,route]=coeffs

    @cache
    def rays(endpoint,left,layers,width):
        if not layers:
            theta=weights[int(left)][endpoint]
            def value(i,j):
                if i==j:return 10**9
                if j<i<=3:return 1000**(3-(i-j))*prod(theta[j:i])
                return 0
            return tuple(tuple(value(i,j) for i in range(width)) for j in range(width))
        cols=set()
        for e in edges:
            end,adj=(e[1],e[0]) if left else (e[0],e[1])
            if end!=endpoint:continue
            for u in rays(adj,left,layers-1,width+w):cols.add(act(e,u,left)[:width])
        return tuple(sorted(cols))

    L={a:rays(a,True,depth,n) for a in alphabet}
    R={a:rays(a,False,depth,n) for a in alphabet}
    pairs=0
    least=None
    for (k,l,route),coeffs in kernels.items():
        ul=[[(i,pv) for i,pv in enumerate(v) if pv] for v in L[k[0]]]
        for v in R[l[1]]:
            y=[0]*n
            for (i,j),z in coeffs.items():
                if v[j]:y[i]+=z*v[j]
            for row in ul:
                value=sum(y[i]*x for i,x in row)
                check(value>=0,"negative pairing",k,l,value)
                if value and (least is None or value<least):least=value
                pairs+=1

    @lru_cache(maxsize=10000)
    def mass(word):
        v=(1,)
        for e in reversed(word):v=act(e,v)
        return sum(v)

    def drift(inner):
        values=(states[0],)*3+inner+(states[0],)*3
        word=tuple(edge(a,b) for a,b in zip(values,values[1:]))
        base=mass(word)
        direct=0; local=0
        for t,(a,b,c) in enumerate(zip(values,values[1:],values[2:])):
            for target,up,dn in events(a,b,c):
                changed=word[:t]+(edge(a,target),edge(target,c))+word[t+2:]
                direct+=(p*up+q*dn)*(base-mass(changed))
            x=y=(1,)
            for e in word[:t]:x=act(e,x,True)
            for e in reversed(word[t+2:]):y=act(e,y)
            z=sum(x[i]*v*y[j] for (i,j),v in kernels[key(a,b,c)].items() if i<len(x) and j<len(y))
            check(z>=0,"negative local drift",word,t)
            local+=z
        check(2*direct==r(0)*local>=0,"generator mismatch",word,direct,local)

    examples=0
    if stress:
        for inner in product(states,repeat=stress):
            drift(inner);examples+=1
    return dict(rate=str(rate),survival=str(survival),depth=depth,
                contexts=8**(3+2*depth),triples=len(cases),pairings=pairs,examples=examples,
                smallest_positive=str(Fraction(least,2*q*d**(3+4*depth)*10**18)) if least else None)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--depth",type=int,default=2)
    parser.add_argument("--stress",type=int,default=0)
    parser.add_argument("certificate",type=Path)
    args=parser.parse_args()
    data=json.loads(args.certificate.read_text(),object_pairs_hook=unique)
    print(args.certificate.name,json.dumps(verify(data,args.depth,args.stress),sort_keys=True))
