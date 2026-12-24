from blocks import transitions,certify
import numpy as np
from scipy.sparse import coo_matrix
from scipy.optimize import brentq
from fractions import Fraction as Q
import math,json
import sys

def find(d,m,k):
    mat=transitions(d,m,k)
    n=len(mat)
    print('matrix',d,m,k,n,flush=True)
    def entries(i):
        l=[(z,y,r) for z,x in enumerate(mat) for y,r in x[i]]
        return coo_matrix(([w for _,_,w in l],([a for a,_,_ in l],[b for _,b,_ in l])),(n,n)).tocsr().astype(float)
    D,B=entries(0),entries(1)
    C=np.array([z[2] for z in mat])
    q=(d-1)**k
    def target(x):
        A=D+x*B
        T=np.array(A.sum(axis=1)).ravel()+x*C
        T[0]=1.
        a=x*C
        v=np.zeros(n)
        for j in range(800):
            w=(a+A@v)/T
            if w[1]*q>1.00002 and j>20:return q*w[1]-1
            if j>50 and abs(w[1]-v[1])<1e-12:break
            v=w
        return q*w[1]-1
    l=brentq(target,0.5/(d+m-2),1.15/(d-2),xtol=1e-9)
    rate=Q(math.ceil(l*10**5),10**5)
    j,r=certify(mat,d,k,rate)
    print(d,m,k,round(l,8),rate,j,r,flush=True)
    return [d,m,k,str(rate)]
out=[]
for d,m,k in [(3,2,3),(3,3,2),(3,4,2),(4,2,2),(4,3,2),(5,2,2),(6,2,2),(9,2,2)]:
    out.append(find(d,m,k))
with open('upper.json','w') as f:json.dump(out,f);f.write('\n')
