"""Exact star drift and finite export checks for T_d times K_m."""
from fractions import Fraction
from itertools import combinations_with_replacement, product
from pathlib import Path
import json
from blocks import transitions, certify

HERE = Path(__file__).resolve().parent


def drift(d, m, data, exhaustive=False):
    assert d >= 3 and m > 0 and (data["d"],data["m"]) == (d,m)
    rate = Fraction(data["rate"])
    p,q = rate.numerator,rate.denominator
    assert p > 0
    table = {tuple(row[:-1]):row[-1] for row in data["weights"]}
    assert all(type(v) is int for v in table.values())
    labels = range(1<<m)
    H = [[0]*(1<<m) for _ in labels]
    T = [[0]*(1<<m) for _ in labels]
    F = [0]+[table["F",i.bit_count()] for i in range(1,1<<m)]
    for x,y in product(labels,repeat=2):
        a,b = x.bit_count(),y.bit_count()
        k = (min(a,b),max(a,b),(x&y).bit_count())
        if a and b:
            H[x][y] = table[("G",)+k]
        if a != b:
            T[x][y] = table[("T",)+k] * (1 if a<b else -1)
    assert all(H[x][y]==H[y][x] and T[x][y]==-T[y][x]
               for x,y in product(labels,repeat=2))
    stars = 0
    strict = None
    for Y in (product(labels,repeat=d) if exhaustive else combinations_with_replacement(labels,d)):
        u = [sum(H[x][y] for y in Y) for x in labels]
        for x in labels:
            assert 2*F[x]+u[x] >= x.bit_count()
            total = q * sum(T[x][y] for y in Y)
            for i in range(m):
                b = 1<<i
                a = x^b
                w = q if x&b else p*(x.bit_count()+sum(bool(y&b) for y in Y))
                total += w*(F[a]+u[a]-F[x]-u[x])
            assert total <= 0
            if x:
                assert total < 0
                strict = -total if strict is None else min(strict, -total)
            stars += 1
    return rate,stars,Fraction(strict,q)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for d,m,depth,upper in json.loads((HERE/"upper.json").read_text()):
        data = json.loads((HERE/("lower%d_%d.json"%(d,m))).read_text())
        lower,n,margin = drift(d,m,data)
        rate = Fraction(upper)
        assert lower < rate
        mat = transitions(d,m,depth)
        sweeps,offspring = certify(mat,d,depth,rate)
        assert offspring > 1
        print("T",d,"K",m, "bounds",lower, rate, "stars",n,"margin",margin,
              "depth",depth,"states",len(mat),"sweeps",sweeps,"mean at least",offspring,
              flush=True)


if __name__ == "__main__":
    main()
