"""Dense exact replay for two-factor transfers with an edge mark.

Usage: python3 -BS check.py witness.json
"""
import json,sys
from fractions import Fraction
from itertools import product
from pathlib import Path
import rules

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

def verify(w,depth=2,affine=False):
    require(depth in (1,2),'depth')
    require(set(w)=={'capacity','head','band','scale','rate','K','K_tail','Y','Y_tail',
                'C','F','R','S','basis','conductance','gain'},"fields")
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
    table(basis,2,5,3)
    for side in basis:
        require(side[0][0]==0 and min(map(min,side))>=0,"basis")
    marks=len(w['R'])
    require(marks in (1,2),'marks')
    corner=len(w['C'][0][0])
    require(corner in (4,5),'corner')
    for name in ('C','F'):table(w[name],5,5,corner,corner)
    for name in ('R','S'):table(w[name],marks,corner,corner)
    labels=rules.edges(marks)
    pairs=[(i,j) for i,j in product(labels,repeat=2) if i[1]==j[0]]
    marked=[key for key in pairs if key[0][2] or key[1][2]]
    table(w['gain'],len(marked))
    require(all(0<=x<=D for x in w['gain']),"thinning range")
    gain=dict(zip(marked,w['gain'],strict=True))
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
    J={};P={};A={};G={};dG={}
    vacuum=(0,0,0)
    for edge in labels:
        a,b,m=edge
        C=w['R'][a-1] if m else w['C'][a][b]
        F=w['S'][a-1] if m else w['F'][a][b]
        Q=[row[:] for row in K[a]]
        V=[[2*q*Y[a][i][j]+q*a*(K[max(0,a-1)][i][j]-K[a][i][j])
           +2*p*rules.birth(a,b)*(K[min(4,a+1)][i][j]-K[a][i][j])
           for j in B] for i in B]
        for i,j in product(range(corner),repeat=2):
            require(C[i][j]==0 or (edge!=vacuum and abs(i-j)<=2),'corner')
            require(F[i][j]==0 or abs(i-j)<=3,'gauge')
            Q[i][j]+=C[i][j]
            V[i][j]+=2*q*F[i][j]
        if affine:
            dG[edge]=[[2*q*rules.birth(a,b)*(K[min(4,a+1)][i][j]-K[a][i][j])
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
        out=[[10**9*(i==j) for j in range(width)] for i in range(width)]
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
            width=n+3*depth
            source=M if depth==2 else first
            coord=outer if depth==2 else near
            projected=mul([row[:width] for row in source[:n]],rays(orient,coord,width))
            (left if orient else right)[out].update(zip(*projected,strict=True))
        T=mul(J[k],P[l])
        W[k,l]=[[T[i][j]+D*D*J[l][i][j] for j in B] for i in B]
    least=None
    lower=[p,q];upper=None
    checks=0
    for k,l in pairs:
        a,b,r=k
        _,c,s=l
        add=mul(G[k],P[l])
        sub=mul(list(zip(*A[k],strict=True)),G[l])
        target=W[k,l]
        jumps=rules.transitions(a,b,c,r,s,marks)
        require(sum(v for _,_,_,v,_,_ in jumps)==2*(rules.birth(b,a)+rules.birth(b,c)),'basic count')
        require(sum(v for _,_,_,_,v,_ in jumps)==2*(r+s),'extra count')
        require(sum(v for _,_,_,_,_,v in jumps)==2*b,'recovery count')
        moves=[];derivs=[]
        for d,r1,s1,base,extra,death in jumps:
            require(min(base,extra,death)>=0,"negative transition rate")
            weight=D*(q*death+p*base)+p*extra*gain.get((k,l),0)
            destination=W[(a,d,r1),(d,c,s1)]
            moves.append((destination,weight))
            if affine:derivs.append((destination,q*(D*base+extra*gain.get((k,l),0))))
        probe=range(22)
        T=[[D*(add[i][j]-sub[i][j])+sum(weight*(z[i][j]-target[i][j]) for z,weight in moves)
            for j in probe] for i in probe]
        require(all(T[i][j]==0 for i in probe for j in probe if min(i,j)>=9 or abs(i-j)>6),'support')
        T=[row[:n] for row in T[:n]]
        if affine:
            plus=mul(dG[k],P[l])
            minus=mul(list(zip(*A[k],strict=True)),dG[l])
            dT=[[D*(plus[i][j]-minus[i][j])+sum(t*(z[i][j]-target[i][j]) for z,t in derivs)
                 for j in range(n)] for i in range(n)]
        for v in right[c]:
            y=[dot(row,v) for row in T]
            if affine:dy=[dot(row,v) for row in dT]
            for x in left[a]:
                value=dot(x,y)
                require(value>=0,"central pairing",k,l,value)
                if value and (least is None or value<least):least=value
                if affine:
                    slope=dot(x,dy)
                    if slope>0 and value*lower[1]<lower[0]*slope:
                        lower=[value,slope]
                    if slope<0 and (upper is None or value*upper[1]<upper[0]*(-slope)):
                        upper=[value,-slope]
                checks+=1
    counts=[1]*5
    for _ in range(2+2*depth):
        counts=[sum(counts[i] for i,j,m in labels if j==c) for c in letters]
    result=dict(rate=str(rate),survival=str(survival),contexts=sum(counts),triples=len(pairs),
                pairings=checks,marks=marks,corner=corner,
                smallest_positive=str(Fraction(least,2*q*D**(4+4*depth)*10**18)) if least else None)
    if affine:
        result["lower"]=str(rate-Fraction(*lower))
        result["upper"]=str(rate+Fraction(*upper)) if upper else None
    return result


if __name__=='__main__':
    for file in (file for file in sys.argv[1:] if file!="--affine"):
        data=json.loads(Path(file).read_text(),object_pairs_hook=fields)
        print(file,json.dumps(verify(data,affine="--affine" in sys.argv),sort_keys=True),flush=True)
