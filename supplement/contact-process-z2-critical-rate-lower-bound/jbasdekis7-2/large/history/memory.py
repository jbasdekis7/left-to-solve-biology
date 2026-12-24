"""Extra entry bounds from the vacancy count after a site changes state.

All exports are for the search program only. The independent verifier
constructs the rational values from the rate. See MEMORY.md.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path
from typing import NamedTuple

from flow import Flow, Q, OUTPUT, price

if not __debug__:
    raise RuntimeError("The entry checks require assertions.")


class Data(NamedTuple):
    K: F
    weight: F
    returns: F
    near: F
    after_near: F
    free: F
    after_free: F


def floor(x):
    return F(x*OUTPUT//1,OUTPUT)


def additional(flow,rate,d,m,h,depth):
    """Return the new constants for one pair of hit groups."""
    u = d-m if h == 0 else 0
    assert 0 <= u <= min(8,d-m)
    assert 0 <= m <= d and 0 <= d-m <= 5
    K,w = price(flow,rate,d,m,h,depth)

    def cost(r,d0,m0,u0,n):
        # Use only retained contacts, making all other edges unresolved.
        assert d0 >= m0+u0 >= 0 and m0 >= 0 and u0 >= 0
        lower = flow.mean(n,r,h,d0,m0,d0-m0-u0,u0)
        assert 0 <= lower <= Q*m0
        return d0-F(lower,Q)

    # Occupied sites in the previously vacant region. One has a neighbor
    # outside the region. From t occupied sites a birth has rate at most
    # rate*(d+4*t-2). The tail ratios approach a valid bound from below.
    eta = F(0)
    for _ in range(3):
        eta = 1/(4+rate*(1-eta)*(d+6))
    assert 0 < eta <= F(1,4)
    assert 1/eta >= 4+rate*(1-eta)*(d+6)
    assert 1/eta >= 1+4*rate*(1-eta)
    bound = 0
    for t in range(1,5):
        D = d+4-2*t
        for v in range(0,min(m,t)+1):
            U = max(0,u-t+v)+4-t
            if D < m-v+U:
                continue
            s = min(2 if not h else 1,t-v,d-m)
            z = cost(3,D,m-v,U,depth-1)
            bound = max(bound,3+rate*(s+(1-eta)*z))
    assert bound >= 3
    back = floor(1/bound)

    def fresh(t0):
        # Force one additional vacancy. At most t incidences cease to be
        # selected when the outside endpoint becomes part of W.
        bounds = []
        for t in range(t0,min(4,m)+1):
            D = d+4-2*t
            z = cost(2,D,m-t,u,depth-1)
            # One more old vacancy is now occupied, detaching at most
            # four of the remaining selected edges.
            y = cost(3,D+4,max(0,m-t-4),0,min(3,depth-1))
            bounds.append((1/(3+rate*z),1/(4+rate*y)))
        return tuple(floor(min(a)) for a in zip(*bounds))

    base = fresh(0)
    near = fresh(1) if m else base
    item = Data(-floor(-K), floor(w), back,*near,*base)
    assert item.K >= K > 0 and 0 <= item.weight <= w
    assert 0 < back <= F(1,3)
    assert all(0 < x <= F(1,3) for x in item[3:])
    return item


def table(rate,maximum=44):
    flow = Flow(rate)
    out = {}
    for h,depth in ((0,6),(2,4)):
        flow.mean.cache_clear()
        for d in range(4,min(44,maximum)+1,2):
            for m in range(max(0,d-5),d+1):
                out[d,m,h] = additional(flow,rate,d,m,h,depth)
    flow.mean.cache_clear()
    return out


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("rate",type=F)
    ap.add_argument("output",type=Path)
    args = ap.parse_args()
    data = table(args.rate)
    with args.output.open("w") as fp:
        print(args.rate.numerator,args.rate.denominator,len(data),OUTPUT,file=fp)
        for key,row in sorted(data.items()):
            print(*key,*(int(x*OUTPUT) for x in row),file=fp)
