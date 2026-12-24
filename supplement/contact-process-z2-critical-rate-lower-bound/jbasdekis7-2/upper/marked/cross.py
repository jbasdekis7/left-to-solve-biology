"""Second exact verifier with expanded jump kernel, sparse actions and
optional finite-word checks directly against the height generator.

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
        "C","F","basis","R","S","gain"},"unexpected keys")
    d,cap,h,bw=(data[k] for k in ("scale","capacity","head","band"))
    check(all(type(x) is int for x in (d,cap,h,bw)) and d>0 and (cap,h,bw)==(4,5,2),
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
    check(0<size<=h and count in (1,2),"corner width or marks")
    for name in ("C","F"):table(data[name],cap+1,cap+1,size,size)
    for name in ("R","S"):table(data[name],count,size,size)

    def marks(a,b):
        return range(1+int(a+b==3 and a in range(1,count+1) and b>0))

    edges=sorted(((a,b,r) for a in alphabet for b in alphabet for r in marks(a,b)),
                 key=lambda k:(k[2],k[0],k[1]))
    contexts=[(k,l) for k in edges for l in edges if k[1]==l[0]]
    extras=[(k,l) for k,l in contexts if k[2]+l[2]]
    table(data['gain'],len(extras))
    check(all(0<=g<=d for g in data['gain']),'gain range')
    gain=dict(zip(extras,data['gain'],strict=True))
    vacuum=(0,0,0)

    def corner(primary,marked,e,i,j):
        if min(i,j)<0 or max(i,j)>=size:return 0
        a,b,r=e
        block=data[marked][a-1] if r else data[primary][a][b]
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

    def births(a,b):
        if a==cap:return 0
        if b>a:return 2*(b-a)
        return int(b==a and a>0)

    @cache
    def Q(a,b,i,j):
        x=K(a,i,j)
        z=2*q*Y(a,i,j)
        if a:z+=q*a*(K(a-1,i,j)-x)
        m=births(a,b)
        if m:z+=2*p*m*(K(a+1,i,j)-x)
        return z

    @cache
    def jumps(k,l):
        # Independent table for the two incident marks. The scale of a rate
        # is 2 q d. Values listed below are twice the number of designated
        # arrows or removals.
        a,b,r0=k
        _,c,s0=l
        result={}
        for u in (b+1,b-1):
            up=u>b
            total=births(b,a)+births(b,c) if up else b
            bonus=(r0+s0)*gain.get((k,l),0) if up else 0
            if not total and not bonus:continue
            value=p if up else q
            x=1 in marks(a,u)
            y=1 in marks(u,c)
            if x and y:
                L,R,B={(0,1):(2,2,4),(1,2):(0,0,0),(2,1):(1,1,0),(3,2):(1,1,2)}[b,u]
            elif x or y:
                t=c if x else a
                n2={0:2+t+max(0,t-2),1:births(2,t),2:1,3:2}[b]*2
                L,R,B=x*n2,y*n2,0
            else:L=R=B=0
            unmarked=(2*total-L-R-B)*d+2*bonus
            check(min(L,R,B,unmarked)>=0,'negative rate')
            for i,j,amount in [(0,0,unmarked),(1,1,B*d),(1,0,L*d),(0,1,R*d)]:
                if amount:
                    pair=((a,u,i),(u,c,j))
                    check(pair in contexts,'invalid transition',k,l,pair)
                    result[pair]=value*amount
        return result

    def entry(k,l,i,j):
        # Expand each W(new)-W(old) as a difference of the first C times
        # the new P, plus A(old)^T times the difference of the second J.
        # The term involving K(new)-K(old) cancels against the shifted
        # gauge except for the extra marked arrivals.
        a,b,r0=k
        _,c,s0=l
        v=0
        for z in range(max(0,i-w,j-w),min(i+w,j+w)+1):
            left=P(k,z,i,True)
            right=P(l,z,j)
            v+=d*((Q(a,b,i,z)+2*q*F(k,i,z))*right+left*(Q(b,a,j,z)-2*q*F(l,z,j)))
            for (k1,l1),weight in jumps(k,l).items():
                v+=weight*((C(k1,i,z)-C(k,i,z))*P(l1,z,j)+left*(C(l1,z,j)-C(l,z,j)))
            if r0+s0:
                v+=2*p*gain[k,l]*(r0+s0)*left*(K(b+1,z,j)-K(b,z,j))
        return v

    threshold=h+w+1
    n=threshold+2*w
    kernels={}
    for k,l in contexts:
        coeffs={}
        for lo in range(threshold+1):
            for shift in range(-2*w,2*w+1):
                i,j=lo+max(shift,0),lo+max(-shift,0)
                v=entry(k,l,i,j)
                if lo==threshold:check(v==0,"bulk mismatch",k,l,i,j)
                if v:coeffs[i,j]=v
        kernels[k,l]=coeffs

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
    for (k,l),coeffs in kernels.items():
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

    def drift(word):
        base=mass(word)
        direct=0; local=0
        for t,(k,l) in enumerate(zip(word,word[1:])):
            for change,weight in jumps(k,l).items():
                changed=word[:t]+change+word[t+2:]
                direct+=weight*(base-mass(changed))
            x=y=(1,)
            for e in word[:t]:x=act(e,x,True)
            for e in reversed(word[t+2:]):y=act(e,y)
            z=sum(x[i]*v*y[j] for (i,j),v in kernels[k,l].items() if i<len(x) and j<len(y))
            check(z>=0,"negative local drift",word,t)
            local+=z
        check(direct==r(0)*local>=0,"generator mismatch",word,direct,local)

    examples=0
    if stress:
        for inner in product(alphabet,repeat=stress):
            word=(0,0,0)+inner+(0,0,0)
            choices=[[(a,b,r) for r in marks(a,b)] for a,b in zip(word,word[1:])]
            for edges1 in product(*choices):
                drift(edges1);examples+=1
    counts=[1]*5
    for _ in range(2+2*depth):
        counts=[sum(counts[b]*len(marks(a,b)) for b in alphabet) for a in alphabet]
    return dict(rate=str(rate),survival=str(survival),depth=depth,
                contexts=sum(counts),triples=len(contexts),pairings=pairs,examples=examples,
                smallest_positive=str(Fraction(least,2*q*d**(4+4*depth)*10**18)) if least else None)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--depth",type=int,default=2)
    parser.add_argument("--stress",type=int,default=0)
    parser.add_argument("certificate",type=Path)
    args=parser.parse_args()
    data=json.loads(args.certificate.read_text(),object_pairs_hook=unique)
    print(args.certificate.name,json.dumps(verify(data,args.depth,args.stress),sort_keys=True))
