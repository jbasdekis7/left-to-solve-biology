"""Search only. The exact proof uses the separate integer verifier."""
import itertools as it
from collections import Counter
from fractions import Fraction as Q
import sys
import json
import numpy as np
from scipy.sparse import coo_matrix
from scipy.optimize import linprog

def fit(d, m, trials=19):
    def keys(a, b, c):
        if a > b:
            a, b = b, a
        return (a,b,c)
    variables = []
    def col(term):
        if term not in variables:
            variables.append(term)
        return variables.index(term)
    deltas = []
    pos = []
    def compose(x, neigh):
        k = x.bit_count()
        counts = Counter()
        if k:
            counts[col(("F",k))] = 1
            for y in neigh:
                if y:
                    counts[col(("G",)+keys(k,y.bit_count(),(x&y).bit_count()))] += 1
        return counts
    col(("F",1))
    for k in range(m+1):
        x = 2**k-1
        for neigh in it.combinations_with_replacement(range(1<<m), d):
            if not (x or any(neigh)):
                continue
            before = compose(x,neigh)
            death, birth, moves = Counter(),Counter(),Counter()
            for i in range(m):
                bit = 1<<i
                loss = bool(x&bit)
                f = 1 if loss else k+sum(bool(y&bit) for y in neigh)
                if not f: continue
                diff = compose(x^bit,neigh)
                diff.subtract(before)
                for key,val in diff.items():
                    (death if loss else birth)[key] += f*val
            for y in neigh:
                j = y.bit_count()
                if k!=j:
                    moves[col(("T",)+keys(k,j,(x&y).bit_count()))] += 1 if k<j else -1
            death.update(moves)
            deltas.append((death, birth))
            if k:
                pos.append((before,k))
    D = col(("slack",))
    def matrix(rows):
        i,j,v = [],[],[]
        for r,z in enumerate(rows):
            for k,x in z.items():
                if x:
                    i.append(r); j.append(k); v.append(x)
        return coo_matrix((v,(i,j)),shape=(len(rows),len(variables))).tocsr()
    for z,_ in deltas:
        z[D] = 1
    P=matrix([z for z,_ in pos])
    C=matrix([z for z,_ in deltas])
    B=matrix([y for _,y in deltas])
    from scipy.sparse import vstack
    target=[0]*len(deltas) + [-0.002*k for _,k in pos]
    cost = np.zeros(len(variables))
    cost[-1] = -1
    bounds=[(1,1)] + [(-100,100)]*(len(variables)-1)
    print("matrix", d,m,len(deltas),len(variables),flush=True)
    low,high = Q(0), Q(2,d+m-2)
    best=None
    for _ in range(trials):
        rate=(low+high)/2
        res=linprog(cost, A_ub=vstack([C+float(rate)*B,-P]),b_ub=target,bounds=bounds,
                    method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
        if res.success and res.x[-1]>1e-8:
            low=rate
            best=[list(t)+[round(v*10**12)] for t,v in zip(variables[:-1],res.x[:-1])]
        else:
            high=rate
    assert best
    print("bounded",d,m,low,float(low),float(high),flush=True)
    return dict(d=d,m=m,rate=str(low),weights=best)

if __name__=="__main__":
    for s in sys.argv[1:]:
        d,m=map(int,s.split(","))
        data=fit(d,m)
        with open("lower%d_%d.json"%(d,m),"w") as f:
            json.dump(data,f,indent=1)
            f.write("\n")
