"""Dense exact replay for two-factor transfers on the four-color cylinder.

Usage: python3 -BS check.py witness.json
"""
import json,sys
from fractions import Fraction
from itertools import product
from pathlib import Path
import rules
from exact_min import Batch

def require(ok,*context):
    if not ok:raise ValueError(*context)

def fields(pairs):
    require(len(dict(pairs))==len(pairs),"duplicate key")
    return dict(pairs)

def table(arr,*shape):
    if not shape:require(type(arr)==int,"not an integer")
    else:
        require(type(arr)==list and len(arr)==shape[0],"shape",shape)
        for sub in arr:table(sub,*shape[1:])

def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))

def mul(X,Y):
    columns=list(zip(*Y,strict=True))
    return [[dot(row,col) for col in columns] for row in X]


def flags(batch,y):
    if min(y)>=0:return 0
    shift=max(0,max(map(abs,y)).bit_length()-29)
    total=batch.H*batch.ones
    return total&~(total+sum(block[t<0]*(t>>shift) for block,t in zip(batch.data,y,strict=True)))

def verify(w,depth=2,affine=False):
    require(depth==2,'depth')
    require(set(w)=={'capacity','head','band','scale','rate','K','K_tail','Y','Y_tail',
                'C','F','R','S','D','terms','U','quads','six','basis','conductance'},"fields")
    for k,n in (('capacity',4),('head',5),('band',2)):
        require(type(w[k])==int and w[k]==n,k)
    D=w['scale']
    require(type(D)==int and D>0,"scale")
    require(type(w['rate'])==str,"rate")
    rate=Fraction(w['rate'])
    p,q=rate.numerator,rate.denominator
    require(rate>0,"rate")
    for name in ('K','Y'):
        table(w[name],5,5,3);table(w[name+'_tail'],3)
        require(not any(w[name][0][0]),"vacuum",name)
    table(w['conductance'],5)
    require(min(w['conductance'])>0,'conductance')
    basis=w['basis']
    table(basis,2,6,3)
    unit=10**9 if any(x for side in basis for row in side for x in row) else 1
    for side in basis:
        require(side[0][0]==0 and min(map(min,side))>=0,"basis")
    corner=len(w['C'][0][0])
    require(corner in (4,5),'corner')
    for name in ('C','F'):table(w[name],6,6,corner,corner)
    for name in ('R','S'):table(w[name],5,5,corner,corner)
    codes=w["terms"]
    table(w['D'],len(codes),6,6,3,6,2)
    terms=[]
    def bias(term,k,l):
        a,b,r=k
        _,c,s=l
        if term[0]=='L':a,c,r,s=c,a,s,r
        x,z=term[3][a][b][r][c]
        return x+s*z
    for code,array in zip(codes,w['D'],strict=True):
        side,i,j=code
        require(side in ('L','R') and i in '0123' and j in '0123','shift position')
        term=(side,int(i),int(j),array)
        require(bias(term,(0,0,0),(0,0,0))==0,'vacuum shift')
        terms.append(term)
    pre=[z for z in terms if z[0]=='L']
    post=[z for z in terms if z[0]=='R']
    require(len(pre)<=1000,'shift count')
    quads=[]
    table(w['U'],len(w['quads']),6,6,3,6,2,6,2)
    def quad(term,k,l,m):
        a,b,r=k
        _,c,s=l
        _,g,t=m
        if term[0]=='W':a,b,r,c,s,g,t=g,c,t,b,s,a,r
        low,high=term[3][a][b][r][c]
        return low[g][0]+t*low[g][1]+s*high[g][0]+s*t*high[g][1]
    for code,array in zip(w['quads'],w['U'],strict=True):
        way,i,j=code
        require(way in ('H','W') and i in '0123' and j in '0123','quad position')
        term=(way,int(i),int(j),array)
        require(quad(term,*[(0,0,0)]*3)==0,'vacuum quad')
        quads.append(term)
    before=[z for z in quads if z[0]=='W']
    after=[z for z in quads if z[0]=='H']
    require(len(before)<1000,'quad count')
    six=w['six']
    table(six,len(six),12)
    require(len(six)<100000,'six-row count')
    require(before[0][1]==after[0][2]==0,'leading coordinate')
    for A0,B0,i,C0,j,D0,t,E0,h,F0,r0,v0 in six:
        require(all(0<=a<6 for a in (A0,B0,C0,D0,E0,F0)) and
              any((A0,B0,C0,D0,E0,F0)) and 0<=t<3 and
              all(b in (0,1) for b in (i,j,h,r0)), 'six-row shift')

    def components(k,l):
        # Positive copy of each matching coefficient followed by its
        # negative translate. Suppress factors with a zero central tag.
        for a,b,i,c,j,d,t,e,h,f,r,g in six:
            if k==(c,d,t) and l[1]==e and l[2]**h:
                yield True,a,b,i,j,f,r,g*l[2]**h
            if l==(c,d,t) and k[0]==b and k[2]**j:
                yield False,a,e,i,h,f,r,-g*k[2]**j

    def left_side(active,near,far,w,u):
        for plus,a,b,i,j,f,r,g in active:
            z=0
            if plus:
                if u and far[:2]==(a,b):
                    z=D**3*g*u*(far[2]**i)*(near[2]**j)
            elif w and near[0]==a:
                z=D*g*w*(near[2]**i)
            yield max(z,0)
            yield max(-z,0)

    def right_side(active,near,far,z,v):
        for plus,a,e,i,h,f,r,g in active:
            value=0
            if plus:
                if z and near[1]==f:
                    value=2*q*D**5*z*(near[2]**r)
            elif v and far[:2]==(e,f):
                value=2*q*D**7*v*(near[2]**h)*(far[2]**r)
            yield value
            yield -value

    labels,variants=rules.graph(4)
    H=rules.height
    def incoming(a,b,r):
        return rules.basic(4,H[a],H[b])+rules.surplus(a,b,r)
    extremes={(a,b,v) for a,b,v in labels if v==0 or (a,b,v+1) not in labels}
    require(all(0<=r<=2 and (r!=2 or (a,b,0) in labels) for a,b,r in labels),'surplus')
    pairs=sorted({(labels[i],labels[j]) for i,j,_ in variants})
    size=29
    B=range(size)
    n=15
    letters=range(5)
    r=w['conductance']+[D]*(size+1-5)
    L=[[r[i]+r[i+1] if i==j else -r[max(i,j)] if abs(i-j)==1 else 0
        for j in B] for i in B]
    def family(name,a):
        M=[[0]*size for i in B]
        for i in B:
            row=w[name][a][i] if i<5 else w[name+'_tail']
            for j,x in enumerate(row,i+int(name=='Y')):
                if j<size:
                    M[i][j]=x
                    M[j][i]=x if name=='K' else -x
        return M
    K=[family('K',a) for a in letters]
    Y=[family('Y',a) for a in letters]
    letters=range(6)
    J={};P={};A={};G={};dG={}
    vacuum=(0,0,0)
    for edge in labels:
        a,b,m=edge
        def corner_block(Z,H):
            block=Z[a][b]
            if not m:return block
            require(0<a and 0<b,'bad label')
            marked=H[a-1][b-1]
            return [[(1-m)*v+m*x for v,x in zip(row,tagged,strict=True)]
                    for row,tagged in zip(block,marked,strict=True)]
        C=corner_block(w['C'],w['R'])
        F=corner_block(w['F'],w['S'])
        h=H[a]
        Q=[row[:] for row in K[h]]
        V=[[2*q*Y[h][i][j]+q*h*(K[max(0,h-1)][i][j]-K[h][i][j])
           +2*p*incoming(a,b,m)*(K[min(4,h+1)][i][j]-K[h][i][j])
           for j in B] for i in B]
        for i,j in product(range(corner),repeat=2):
            require(C[i][j]==0 or (edge!=vacuum and abs(i-j)<=2),'corner')
            require(F[i][j]==0 or abs(i-j)<=3,'gauge')
            Q[i][j]+=C[i][j]
            V[i][j]+=2*q*F[i][j]
        if affine:
            dG[edge]=[[2*q*incoming(a,b,m)*(K[min(4,h+1)][i][j]-K[h][i][j])
                       for j in B] for i in B]
        G[edge]=V
        J[edge]=Q
        for family,mat in ((P,Q),(A,list(zip(*Q,strict=True)))):
            prod=mul(L,mat)
            family[edge]=[[D*D*(i==j)-prod[i][j] for j in B] for i in B]
    require(not any(G[vacuum][0]) and not any(row[0] for row in G[vacuum]),'vacuum gauge')
    singleton=mul(P[0,1,0],P[1,0,0])
    survival=1-Fraction(sum(row[0] for row in singleton),D**4)
    require(0<survival<=1,'singleton')

    def rays(left,letter,width):
        out=[[unit*(i==j) for j in range(width)] for i in range(width)]
        for i,t in enumerate(basis[int(left)][letter],1):
            for j in range(i):
                num=t*out[i-1][j]
                require(num%1000==0,'basis scaling')
                out[i][j]=num//1000
        return out

    W={}
    left=[set() for _ in letters]
    right=[set() for _ in letters]
    for k,l in pairs:
        a,b,c=k[0],k[1],l[1]
        for orient,first,last,out,outer,near in ((0,P[k],P[l],a,c,b),(1,A[l],A[k],c,a,b)):
            M=mul(first,last)
            require(all(min(row[:13])>=0 for row in M),"product",k,l)
            for i,t in enumerate(basis[orient][out],1):
                require(all(1000*M[i][j]>=t*M[i-1][j] for j in range(13)),"row ratio",k,l)
            if k not in extremes or l not in extremes:continue
            width=n+3*depth
            source=M if depth==2 else first
            coord=outer if depth==2 else near
            R=rays(orient,coord,width)
            projected=mul([row[:width] for row in source[:n]],R)
            if orient:
                side,tag,far=left,l,k
                direct=[z[1] for z in before]
                pos=[z[1] for z in pre]+direct
            else:
                side,tag,far=right,k,l
                direct=[z[2] for z in after]
                pos=[z[2] for z in post]+direct
            tails=mul([last[i][:width] for i in pos],R) if depth==2 else [R[i] for i in pos]
            for j,column in enumerate(zip(*projected,strict=True)):
                tail=tuple(row[j] for row in tails)
                raw=tuple(R[i][j] for i in direct)
                side[out].add((column,tag if any(tail) or any(raw) else None,tail,
                               far if any(raw) else None,raw))
        T=mul(J[k],P[l])
        W[k,l]=[[T[i][j]+D*D*J[l][i][j] for j in B] for i in B]
    def enlarged(k,l,active):
        rows=[]
        for v,tag,tail,far,raw in left[k[0]]:
            x=list(v)
            for term,w0 in zip(pre,tail[:len(pre)],strict=True):
                a0=D*w0*bias(term,tag,k) if w0 else 0
                x.extend((max(0,a0),max(0,-a0)))
            for term,w0,w1 in zip(before,tail[len(pre):],raw,strict=True):
                a0=D*w0*quad(term,tag,k,l) if w0 else 0
                a1=D**3*w1*quad(term,far,tag,k) if w1 else 0
                x.extend((max(0,a0),max(0,-a0),max(0,a1),max(0,-a1)))
            x.extend(left_side(active,tag,far,tail[len(pre)],raw[0]))
            rows.append(x)
        return rows
    previous=None
    least=None
    lower=[p,q];upper=None
    checks=0
    for pos,other,route in variants:
        k,l=labels[pos],labels[other]
        if previous!=(k,l):
            active=list(components(k,l))
            augmented=enlarged(k,l,active)
            previous=(k,l)
            batch=Batch(augmented)
        a,b,r=k
        _,c,s=l
        add=mul(G[k],P[l])
        sub=mul(list(zip(*A[k],strict=True)),G[l])
        target=W[k,l]
        require(sum(um for _,_,um,_ in route)==incoming(b,a,r)+incoming(b,c,s),
                'arrival count')
        require(sum(dm for _,_,_,dm in route)==H[b],'recovery count')
        moves=[];derivs=[]
        for t,v,up,down in route:
            destination=W[labels[t],labels[v]]
            moves.append((destination,2*(p*up+q*down)))
            if affine:derivs.append((destination,2*q*up))
        probe=range(22)
        T=[[(add[i][j]-sub[i][j])+sum(weight*(z[i][j]-target[i][j]) for z,weight in moves)
            for j in probe] for i in probe]
        require(all(T[i][j]==0 for i in probe for j in probe if min(i,j)>=9 or abs(i-j)>6),'support')
        T=[row[:n] for row in T[:n]]
        if affine:
            plus=mul(dG[k],P[l])
            minus=mul(list(zip(*A[k],strict=True)),dG[l])
            dT=[[(plus[i][j]-minus[i][j])+sum(t*(z[i][j]-target[i][j]) for z,t in derivs)
                 for j in range(n)] for i in range(n)]
        for term in terms:T[term[1]][term[2]]+=2*q*D*D*bias(term,k,l)
        for v,t0,tail,far,raw in right[c]:
            y=[dot(row,v) for row in T]
            for term,h0 in zip(post,tail[:len(post)],strict=True):
                if h0:
                    ratio=2*q*D*D*h0*bias(term,l,t0)
                    y=[value-ratio*b for value,b in zip(y,A[k][term[1]])]
            for term,h0,h1 in zip(after,tail[len(post):],raw,strict=True):
                if h0:y[term[1]]+=2*q*D**4*h0*quad(term,k,l,t0)
                if h1:
                    ratio=2*q*D**4*h1*quad(term,l,t0,far)
                    y=[value-ratio*b for value,b in zip(y,A[k][term[1]])]
            for term in pre:
                coeff=2*q*D*dot(P[l][term[2]][:n],v)
                y.extend((-coeff,coeff))
            for term in before:
                u=term[2]
                coeff0=2*q*D**3*v[u]
                coeff1=2*q*D*dot(P[l][u][:n],v)
                y.extend((coeff0,-coeff0,-coeff1,coeff1))
            y.extend(right_side(active,t0,far,tail[len(post)],raw[0]))
            if not affine:
                least=batch.update(y,least)
                checks+=len(left[a])
                continue

            if affine:
                least=batch.update(y,least)
                checks+=len(batch.X)
                dy=[dot(row,v) for row in dT]+[0]*(2*len(pre)+4*len(before)+2*len(active))
                low=[lower[1]*a0-lower[0]*b0 for a0,b0 in zip(y,dy)]
                high=(dy if upper is None else [upper[1]*a0+upper[0]*b0 for a0,b0 in zip(y,dy)])
                # Every skipped pairing is nonnegative at both current
                # endpoints. If unbounded above, its slope is nonnegative.
                # Affineness keeps it valid on any future subinterval.
                mask=flags(batch,low)|flags(batch,high)
                while mask:
                    index=(mask.bit_length()-1)//64
                    x=batch.X[index]
                    value=dot(x,y)
                    require(value>=0,'negative intercept')
                    slope=dot(x,dy)
                    if slope>0 and value*lower[1]<lower[0]*slope:
                        lower=[value,slope]
                    if slope<0 and (upper is None or value*upper[1]<upper[0]*(-slope)):
                        upper=[value,-slope]
                    mask^=batch.H<<(64*index)
    result=dict(rate=str(rate),survival=str(survival),contexts=16**(3+2*depth),triples=len(variants),
                pairings=checks,corner=corner,
                smallest_positive=str(Fraction(least,2*q*D**(3+4*depth)*unit**2)) if least else None)
    if affine:
        result["lower"]=str(rate-Fraction(*lower))
        result["upper"]=str(rate+Fraction(*upper)) if upper else None
    return result


if __name__=='__main__':
    for file in (file for file in sys.argv[1:] if file!="--affine"):
        data=json.loads(Path(file).read_text(),object_pairs_hook=fields)
        print(file,json.dumps(verify(data,affine=True),sort_keys=True),flush=True)
