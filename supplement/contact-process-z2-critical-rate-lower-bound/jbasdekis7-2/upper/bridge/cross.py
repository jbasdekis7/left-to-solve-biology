"""Second exact verifier with expanded jump kernel, sparse actions and
optional finite-word checks directly against the four-color row generator.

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
    check(type(depth) is int and depth==2,"depth")
    check(type(data) is dict and set(data)=={
        "rate","scale","capacity","head","band","K","K_tail","Y","Y_tail","conductance",
        "C","F","basis","R","S","D","terms","U","quads","six"},"unexpected keys")
    d,cap,h,bw=(data[k] for k in ("scale","capacity","head","band"))
    check(all(type(x) is int for x in (d,cap,h,bw)) and d>0 and (cap,h,bw)==(4,5,2),
          "invalid dimensions")
    check(type(data["rate"]) is str,"rational required")
    rate=Fraction(data["rate"])
    check(rate>0,"rate")
    p,q=rate.numerator,rate.denominator
    w=bw+1
    alphabet=range(6)
    weights=data["basis"]
    table(weights,2,6,3)
    unit=10**9 if any(x for side in weights for row in side for x in row) else 1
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
    check(0<size<=h and count==5,"corner width or marks")
    for name in ("C","F"):table(data[name],6,6,size,size)
    for name in ("R","S"):table(data[name],count,count,size,size)

    terms=data['terms']
    check(type(terms)==list,'shift terms')
    table(data['D'],len(terms),6,6,3,6,2)
    for code in terms:
        check(len(code)==3 and code[0] in ('L','R') and all(j in '0123' for j in code[1:]),'shift position')
    @cache
    def shift_kernel(x,y,way=None):
        out=[]
        for code,table0 in zip(terms,data['D'],strict=True):
            if way is not None and code[0]!=way:continue
            if code[0]=='R':a,b,r,c,s=x[0],x[1],x[2],y[1],y[2]
            else:a,b,r,c,s=y[1],y[0],y[2],x[0],x[2]
            first,second=table0[a][b][r][c]
            out.append((int(code[1]),int(code[2]),(first+s*second)*2*q*d*d))
        return tuple(out)
    check(all(z==0 for i,j,z in shift_kernel((0,0,0),(0,0,0))),'vacuum bias')
    quadruples=data["quads"]
    table(data["U"],len(quadruples),6,6,3,6,2,6,2)
    for code in quadruples:
        check(len(code)==3 and code[0] in ('H','W') and all(i in '0123' for i in code[1:]),'quad position')
    @cache
    def lag(x,y,z,way):
        out=[]
        for code,values in zip(quadruples,data['U'],strict=True):
            if code[0]!=way:continue
            if way=='H':a,b,c,f,s,t,h=x[0],y[0],z[0],z[1],x[2],y[2],z[2]
            else:a,b,c,f,s,t,h=z[1],y[1],x[1],x[0],z[2],y[2],x[2]
            total=sum(values[a][b][s][c][u][f][v]*(t**u)*(h**v) for u,v in product(range(2),repeat=2))
            out.append((int(code[1]),int(code[2]),total*2*q*d**4))
        return tuple(out)
    zero=(0,0,0)
    for way in ('H','W'):
        check(all(t==0 for i,j,t in lag(zero,zero,zero,way)),'vacuum lag')
    check([z[1] for z in quadruples if z[0]=='W'][0]=='0','left index')
    check([z[2] for z in quadruples if z[0]=='H'][0]=='0','right index')
    six=data['six']
    table(six,len(six),12)
    polynomials={}
    centers=set()
    for row in six:
        types=(row[0],*row[1:10:2])
        check(len(types)==6 and all(u in alphabet for u in types) and any(types),'six-row types')
        a,b,t,c,e=row[2:11:2]
        check(t in range(3) and all(z in (0,1) for z in (a,b,c,e)),'six-row exponents')
        polynomials.setdefault((types,t),[]).append(((a,b,c,e),row[-1]))
        centers.add((types[2],types[3],t))

    @lru_cache(maxsize=40000)
    def bridge(m,d0,k,l,e):
        digits=(m[0],m[1],d0[1],k[1],l[1],e[1])
        key=digits,k[2]
        if key not in polynomials:return 0
        tags=m[2],d0[2],l[2],e[2]
        return 2*q*d**8*sum(coef*prod(tag**ex for tag,ex in zip(tags,powers))
                           for powers,coef in polynomials[key])

    colors=frozenset(range(4))
    states=tuple(frozenset(i for i in colors if mask&(1<<i)) for mask in range(16))
    targets={i:frozenset({-i%4,(1-i)%4}) for i in colors}
    H=(0,1,2,3,4,2)
    def kind(x):
        return 5 if len(x)==2 and all((i+2)%4 in x for i in x) else len(x)
    def edge(x,y):
        a,b=kind(x),kind(y)
        available=sum(len(targets[j]-x) for j in y)
        r=available-births(len(x),len(y))
        if a==5 or b==5:
            r=0
            if {a,b}=={2,5}:
                run,alt=(x,y) if a==2 else (y,x)
                r=int(any(run==targets[j] for j in alt))
        return a,b,r

    def arrivals(a,b,r):
        u,v=H[a],H[b]
        return births(u,v)+(int(0<u<4 and 0<v<4) if 5 in (a,b) else r)

    def births(a,b):
        if a==cap:return 0
        if b>a:return 2*(b-a)
        return int(b==a and a>0)

    edges=sorted({edge(x,y) for x,y in product(states,repeat=2)})
    contexts=[(e,f) for e in edges for f in edges if e[1]==f[0]]
    extrema={(a,b,r) for a,b,r in edges if r in (0,max(m for u,v,m in edges if (u,v)==(a,b)))}
    check(all(0<=m<=2 and (u,v,0) in edges for u,v,m in edges),'surplus bounds')
    for x,y in product(states,repeat=2):
        a,b,r0=edge(x,y)
        total=sum(i in targets[j] for i in y for j in colors-x)
        check(total==arrivals(a,b,r0),"wrong available count",x,y)

    @cache
    def events(x,y,z):
        transitions=[]
        for i in colors:
            nxt=y^{i}
            if i in y:transitions.append((nxt,0,1))
            else:
                arrivals=sum(i in targets[j] for side in (x,z) for j in side)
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
        v=data[primary][a][b][i][j]
        if not r:return v
        check(a>0 and b>0,'invalid tag')
        z=data[marked][a-1][b-1][i][j]
        return v+r*(z-v)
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

    def J(e,i,j):return K(H[e[0]],i,j)+C(e,i,j)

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
        u=H[a]
        x=K(u,i,j)
        z=2*q*Y(u,i,j)
        if u:z+=q*u*(K(u-1,i,j)-x)
        n=arrivals(a,b,m)
        if n:z+=2*p*n*(K(u+1,i,j)-x)
        return z

    def entry(k,l,route,i,j):
        # Expand W increments and cancel the middle K term against the
        # shifted gauge, including the full surplus for the current row pair.
        a,b,r0=k
        _,c,s0=l
        v=0
        for z in range(max(0,i-w,j-w),min(i+w,j+w)+1):
            left=P(k,z,i,True)
            right=P(l,z,j)
            v+=(Q(a,b,r0,i,z)+2*q*F(k,i,z))*right+left*(Q(b,a,r0,j,z)-2*q*F(l,z,j))
            for k1,l1,up,dn in route:
                v+=2*(p*up+q*dn)*((C(k1,i,z)-C(k,i,z))*P(l1,z,j)+left*(C(l1,z,j)-C(l,z,j)))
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
                if i==j:return unit
                if j<i<=3:return 1000**(3-(i-j))*prod(theta[j:i])
                return 0
            return tuple(tuple(value(i,j) for i in range(width)) for j in range(width))
        cols=set()
        for e in extrema:
            end,adj=(e[1],e[0]) if left else (e[0],e[1])
            if end!=endpoint:continue
            for u in rays(adj,left,layers-1,width+w):cols.add(act(e,u,left)[:width])
        return tuple(sorted(cols))

    def columns(left):
        result={a:set() for a in alphabet}
        indices=[int(t[1 if left else 2]) for t in terms if t[0]==('L' if left else 'R')]
        direct=[int(t[1 if left else 2]) for t in quadruples if t[0]==('W' if left else 'H')]
        for e in extrema:
            a,c=(e[1],e[0]) if left else e[:2]
            for f in extrema:
                mid,z=(f[1],f[0]) if left else f[:2]
                if c!=mid:continue
                for r0 in rays(z,left,0,n+2*w):
                    v=act(f,r0,left)[:n+w]
                    y=act(e,v,left)[:n]
                    row=tuple(v[i] for i in indices)
                    side=tuple(v[i] for i in direct)
                    tail=tuple(r0[i] for i in direct)
                    result[a].add((y,e if any(row+side+tail) else None,row,side,f if any(tail) else None,tail))
        return result
    L,R=columns(True),columns(False)
    pairs=0
    least=None
    for (k,l,route),coeffs in kernels.items():
        ul=[]
        # Use a separate coordinate for each possible exterior label.
        # This avoids factoring the monomials as in the dense check.
        E={e:i for i,e in enumerate(z for z in extrema if z[0]==l[1])} if k in centers else {}
        D0={e:i for i,e in enumerate(z for z in extrema if z[1]==k[0])} if l in centers else {}
        first=n+2*(w+1)
        second=first+len(E)
        for v,t0,tail,side,outer,last in L[k[0]]:
            row=[(i,pv) for i,pv in enumerate(v) if pv]
            if t0:
                for pv,(_,j,theta) in zip(tail,shift_kernel(t0,k,'L'),strict=True):
                    if pv and theta:row.append((n+j,-pv*theta))
                for pv,(_,j,theta) in zip(side,lag(t0,k,l,'W'),strict=True):
                    if pv and theta:row.append((n+w+1+j,pv*theta))
            if outer:
                for pv,(_,j,theta) in zip(last,lag(outer,t0,k,'W'),strict=True):
                    if pv and theta:row.append((n+j,-pv*theta))
            if last[0]:
                for h0,ix in E.items():
                    amount=last[0]*bridge(outer,t0,k,l,h0)
                    if amount:row.append((first+ix,amount))
            if side[0] and D0:
                row.append((second+D0[t0],-side[0]))
            ul.append(row)
        for v,t0,tail,side,outer,last in R[l[1]]:
            y=[0]*n+list(act(l,v)[:w+1])+list(v[:w+1])
            for i,j,theta in shift_kernel(k,l):y[i]+=theta*v[j]
            if t0:
                for pv,(a,_,theta) in zip(tail,shift_kernel(l,t0,'R'),strict=True):
                    for i in range(a+w+1):y[i]-=P(k,a,i,True)*pv*theta
                for pv,(a,_,theta) in zip(side,lag(k,l,t0,'H'),strict=True):
                    y[a]+=pv*theta
            if outer:
                for pv,(a,_,theta) in zip(last,lag(l,t0,outer,'H'),strict=True):
                    for i in range(a+w+1):y[i]-=P(k,a,i,True)*pv*theta
            y.extend([0]*(len(E)+len(D0)))
            if side[0] and E:y[first+E[t0]]=side[0]
            if last[0]:
                for h0,ix in D0.items():
                    y[second+ix]=last[0]*bridge(h0,k,l,t0,outer)
            for (i,j),z in coeffs.items():
                if v[j]:y[i]+=z*v[j]
            for row in ul:
                value=0
                for i,x in row:value+=y[i]*x
                check(value>=0,"negative pairing",k,l,value)
                if value and (least is None or value<least):least=value
                pairs+=1

    @lru_cache(maxsize=10000)
    def mass(word):
        v=(1,)
        for e in reversed(word):v=act(e,v)
        return sum(v)

    def drift(inner):
        values=(states[0],)*4+inner+(states[0],)*4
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
            def extra(a,b,left,right,way=None):
                return sum(coef*left[i]*right[j] for i,j,coef in shift_kernel(a,b,way)
                           if i<len(left) and j<len(right))
            z+=extra(word[t],word[t+1],x,y)
            if t+2<len(word):
                u=act(word[t],x,True)
                v=(1,)
                for e in reversed(word[t+3:]):v=act(e,v)
                z-=extra(word[t+1],word[t+2],u,v,'R')
            if t:
                u=(1,)
                for e in word[:t-1]:u=act(e,u,True)
                v=act(word[t+1],y)
                z-=extra(word[t-1],word[t],u,v,'L')
            def quad_at(start,way):
                if start<0 or start+2>=len(word):return 0
                left=right=(1,)
                for e in word[:start]:left=act(e,left,True)
                for e in reversed(word[start+3:]):right=act(e,right)
                return sum(theta*left[i]*right[j] for i,j,theta in lag(*word[start:start+3],way)
                           if i<len(left) and j<len(right))
            z+=quad_at(t,'H')-quad_at(t+1,'H')+quad_at(t-1,'W')-quad_at(t-2,'W')
            def six_at(start):
                if start<0 or start+4>=len(word):return 0
                coef=bridge(*word[start:start+5])
                if not coef:return 0
                left=right=(1,)
                for e in word[:start]:left=act(e,left,True)
                for e in reversed(word[start+5:]):right=act(e,right)
                return left[0]*right[0]*coef
            z+=six_at(t-2)-six_at(t-1)
            check(z>=0,"negative local drift",word,t)
            local+=z
        check(2*direct==r(0)*local>=0,"generator mismatch",word,direct,local)

    examples=0
    if stress:
        for inner in product(states,repeat=stress):
            drift(inner);examples+=1
    return dict(rate=str(rate),survival=str(survival),depth=depth,
                contexts=16**(3+2*depth),triples=len(cases),pairings=pairs,examples=examples,
                smallest_positive=str(Fraction(least,2*q*d**(3+4*depth)*unit**2)) if least else None)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--depth",type=int,default=2)
    parser.add_argument("--stress",type=int,default=0)
    parser.add_argument("certificate",type=Path)
    args=parser.parse_args()
    data=json.loads(args.certificate.read_text(),object_pairs_hook=unique)
    print(args.certificate.name,json.dumps(verify(data,args.depth,args.stress),sort_keys=True))
