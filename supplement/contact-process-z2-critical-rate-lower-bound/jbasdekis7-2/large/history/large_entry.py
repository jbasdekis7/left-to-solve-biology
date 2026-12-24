"""Independent large-family table with both predecessor and indirect entries.

At fixed boundary d,m and singleton choice, the normalized denominator is
affine in the direct count t. Build both branches coefficient by coefficient
and clear their denominators once before enumerating geometries.
"""
from array import array
from fractions import Fraction as F
from hashlib import sha256
from math import ceil, lcm
from pathlib import Path
from typing import NamedTuple
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent.parent / 'verification'))
from blocksolve import block_solve
from verify import check_tail, kinetic_beta, nonnegative_increasing_convex, recovery_gain, tridiagonal


class Basis(NamedTuple):
    e: F
    b: F
    c: F
    beta: F
    corrected: F
    du: F
    dg: F
    theta: F
    u_last: F
    g_error: F


def system(rate,d,m):
    """Solve both potentials and verify the full original equations."""
    theta=1/(4+rate*(d+10))
    u,v,C,T=block_solve(rate,2,d,m,theta=2*theta)
    g,Z=tridiagonal(*rate.as_integer_ratio(),3,d+4,m,3,theta=theta)
    assert all(nonnegative_increasing_convex(z) for z in (u,v,g))
    assert v[0]==0 and all(x>=y for x,y in zip(u,v))
    check_tail(rate,2,d,m,v,2*theta,2)
    check_tail(rate,2,d,m,g,theta,1)
    assert 2*u[-1]<=T and 6*v[-1]<=T and 3*g[-1]<=Z
    e,b,c=F(u[0],T),F(g[0],Z),F(C,T)
    beta=kinetic_beta(rate,d,m,u,T)
    corrected=c+recovery_gain(rate,d,m,u,T)
    du=F(u[1]-u[0],T) if m else F(0)
    dg=F(g[1]-g[0],Z) if m else F(0)
    terminal=max(F(g[-1],Z),rate*m*F(g[-1]-g[-2],Z) if m else F(0))
    assert 0<e<=c<=corrected and 0<beta<=1 and 0<b<=F(1,3)
    return Basis(e,b,c,beta,corrected,du,dg,theta,F(u[-1],T),terminal)


class Constants(NamedTuple):
    K: F
    F0: F
    gB: F
    gI: F
    e_prime: F
    error: F


def entries(rate,d,m,basis,single):
    """Combine the tested boundary slack with the two entry bonuses."""
    T=1-rate*(1-2*basis.theta)*basis.b
    bb=basis.b+max(0,m-4)*basis.dg/(4+rate*(d+2))
    ep=basis.e+max(0,m-4)*basis.du/(3+rate*(d+(6 if single else 10)))
    err=(basis.g_error+rate*d*(bb-basis.b))/T
    assert 0<3*basis.b<=3*bb<=T
    beta,c=(basis.beta,basis.corrected) if single else (F(1),basis.c)
    return Constants(beta/c,ep/c,bb/T,basis.b/T,ep,err)


def integrated(rate,d,m):
    """Check the uniform 5/8 local loss, including the empty vacancy set."""
    assert 0<rate<=F(2,5)
    basis=system(rate,d,m)
    xi=F(5,8)
    a0=1/(3+rate*(d+2))
    a1=1/(4+rate*(d+6))
    b0=1/(3+rate*(d+4))
    b1=1/(4+rate*(d+8))
    eps=8*rate*b0*b1
    assert a0*(1+a1)<=xi*(1-a0)
    for single in (False,True):
        v=entries(rate,d,m,basis,single)
        beta,c=(basis.beta,basis.corrected) if single else (F(1),basis.c)
        L=3*rate*m*basis.du if single else 0
        f=max(F(1,3),basis.u_last)+F(8,15)*L
        ep=v.e_prime
        assert f<=xi*beta
        assert ep-basis.e+ep*b0*(1+b1)<=xi*ep*(1-b0)
        if d==0:
            # W empty. No unavailable-site test or indirect arrow is used.
            assert m==0 and v.K==2 and basis.e==ep
            continue
        assert v.error<=xi
        for g in (0,v.gB):
            lower=1-g*(1+eps)
            assert lower>0
            assert lower*(xi*beta-f)+(2*xi-1)*c*g>=(c+ep*eps)*v.error


def branch(rate,d,m,constants,history=None):
    """Return a selector for fixed (d,m) and a fixed target group size."""
    K,E,B,I,_,_=constants
    a0=1/(3+rate*(d+2))
    a1=1/(4+rate*(d+6))
    b0=1/(3+rate*(d+4))
    b1=1/(4+rate*(d+8))
    if history is not None:
        a0,a1,b0,b1=map(max,(a0,a1,b0,b1),history[3:])
        if history.returns >= B:
            B=I=history.returns
    tau=rate*(1-b0)
    eps=rate*b0*b1
    # g(1+chi+epsilon)<1 for every geometry and direct count.
    assert B*(1+rate*d*a0*a1+8*eps)<1
    crossing=(K-2)/rate
    if crossing>d-m:
        crossing=(crossing-a0*(d-m))/(1-a0)
    threshold=ceil(crossing)

    def terms(g):
        # D = D0 + t D1. Both D0 and D1 are affine in n, v and
        # j=(v-d+m)_+. The quadratic t terms cancel on expansion.
        w=(1-g)*E+g
        delta=rate*a0
        parts=(F(1),E*eps,rate*I,rate*I*E*eps,
               rate*w,-rate*g*E*delta*a1,
               (1-g)*K+2*g,g*rate,-g*delta*(1+K*a1),
               tau*w+g*eps*(2*E-K),g*eps*E*rate,-g*delta*E*(eps+tau*a1))
        common=lcm(*(x.denominator for x in parts))
        return tuple(x.numerator*(common//x.denominator) for x in parts)

    upper,lower=terms(F(0)),terms(B)

    def select(v):
        j=max(0,v-d+m)
        (u,du,z,dz,y,dy,x,xv,xj,w,wv,wj)=lower if v<threshold else upper
        y+=j*dy
        x+=v*xv+j*xj
        w+=v*wv+j*wj
        assert x>0 and w>=0 and u>0 and du>=0 and z>0 and dz>=0 and y>0
        return u,du,z,dz,y,x,w
    return select


def append_entries(data,param,n,scale):
    u,du,z,dz,y,x,w=param
    den=x+n*u
    step=w+n*du
    rec=scale*u
    inc=scale*du
    ind=scale*z
    carry=scale*dz
    direct=scale*y
    for t in range(9):
        data.extend((rec//den,direct//den,ind//den))
        den+=step
        rec+=inc
        ind+=carry


def send_entries(pipe,rate,k,scale,flow=False,memory=False):
    """Send grouped, then singleton, for every geometry on this lattice."""
    digest=sha256()
    if memory:
        assert flow
        from memory import table as prices
    elif flow:
        from flow import prices
    if flow:
        extra=prices(rate,4*(k-1))
    for d in (0,*range(4,4*(k-1)+1,2)):
        for m in range(d+1):
            basis=system(rate,d,m)
            data=array('i')
            grouped=entries(rate,d,m,basis,False)
            single=entries(rate,d,m,basis,True)
            options=[grouped,single]
            histories=[None,None,None]
            if flow:
                # Rows 0,1,2 correspond to widths >=4, 1, and 2 or 3.
                options.append(grouped)
                for j,h in ((1,0),(2,2)):
                    if (d,m,h) not in extra:
                        continue
                    old=options[j]
                    K,W=extra[d,m,h][:2]
                    if memory:
                        histories[j]=extra[d,m,h]
                    if 1/K>1/old.K and W/K>=old.F0/old.K:
                        options[j]=old._replace(K=K,F0=W)
            selectors=[branch(rate,d,m,c,h) for c,h in zip(options,histories)]
            for v in range(d+1):
                params=[select(v) for select in selectors]
                for n in range((v+3)//4,k+1):
                    for item in params:
                        append_entries(data,item,n,scale)
            digest.update(data)
            pipe.write(data)
    print('Independent coefficient table SHA-256',digest.hexdigest(),flush=True)
