"""Check (1) in ANGULAR.md at small degrees. Python 3.10+, standard library."""
from fractions import Fraction
from math import comb, gcd, lcm


def distribution(n):
    # The common denominator after step j is denom * (1+4*lambda)**j.
    rows = {((0,0),): [1]}
    denom = 1
    for k in range(1,n+1):
        m = lcm(*range(1,k+1))
        denom *= m
        nxt = {}
        def add(state, shift):
            row = nxt.get(state)
            if row is None:
                row = nxt[state] = [0]*(k+1)
            for j, coeff in enumerate(current):
                row[j+shift] += coeff
        for state, weights in rows.items():
            assert 1 <= len(state) <= k and m % len(state) == 0
            current = [(m//len(state))*v for v in weights]
            for x,y in state:
                if len(state)>1:
                    add(tuple(p for p in state if p!=(x,y)),0)
                for q in ((x-1,y),(x+1,y),(x,y-1),(x,y+1)):
                    add(state if q in state else tuple(sorted((*state,q))),1)
        rows = nxt
        yield k, rows, denom


def polynomial(k,rows,denom,z):
    p,q = z.numerator, z.denominator
    f = [-denom*(p*q)**k*comb(k,j)*4**j for j in range(k+1)]
    for state, weights in rows.items():
        s = sum(p**(k+x)*q**(k-x) for x,y in state)
        for j,v in enumerate(weights):
            f[j] += v*s
    d = gcd(*f)
    return [a//d for a in f]


def bracket(f, digits=12):
    # Exactly one positive root by the signs of the nonzero coefficients.
    assert f[0]<0 and f[-1]>0
    signs = [a>0 for a in f if a]
    assert signs == sorted(signs)
    def sign(a,b):
        return sum(v*a**i*b**(len(f)-1-i) for i,v in enumerate(f))
    d = 10**digits
    lo, hi = 0, d
    assert sign(lo,d)<0<sign(hi,d)
    while hi-lo>1:
        mid = (lo+hi)//2
        if sign(mid,d) < 0:
            lo = mid
        else:
            hi = mid
    assert sign(lo,d)<0<=sign(hi,d)
    return f'({lo}/{d},{hi}/{d}]'


def main():
    for k, rows, denom in distribution(6):
        print(f'n={k} states={len(rows)}')
        for z in (Fraction(9,8),Fraction(3,2),Fraction(2)):
            f = polynomial(k,rows,denom,z)
            if k==1:
                assert Fraction(-f[0],f[1]) == 1/(2+z+1/z)
            print(f'z={z} f={f} b in {bracket(f)}')


if __name__=='__main__':
    main()
