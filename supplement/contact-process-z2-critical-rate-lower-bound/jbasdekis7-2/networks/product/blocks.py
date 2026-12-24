"""Early export from a finite tree of complete graphs. Integer verifier."""
from collections import Counter
from fractions import Fraction
from itertools import product


def transitions(d, m, depth):
    """All states reachable before export to one fixed child at tree depth 'depth'."""
    assert d >= 3 and m >= 1 and depth >= 1
    q = d - 1
    tree = [v for j in range(depth) for v in product(range(q), repeat=j)]
    index = {v:i for i,v in enumerate(tree)}
    children = [[index[v+(i,)] for i in range(q)] if len(v)+1 < depth else []
                for v in tree]
    target = index[(0,)*(depth-1)]
    parents = [None]+[index[v[:-1]] for v in tree[1:]]
    cells = [(i,a) for i in range(len(tree)) for a in range(m)]
    links = []
    for i,a in cells:
        b = sum(1 << (m*i+j) for j in range(m) if j != a)
        if i:
            b |= 1 << (m*parents[i]+a)
        for j in children[i]:
            b |= 1 << (m*j+a)
        links.append(b)
    full = (1<<m)-1

    def orbit(state):
        # Only permute sibling subtrees, keeping the designated path fixed.
        def order(i, fixed):
            row = (state >> (m*i)) & full
            if not children[i]:
                return row,
            a = int(fixed)
            designated = order(children[i][0], True) if fixed else ()
            rest = sorted(order(c, False) for c in children[i][a:])
            return (row, designated, tuple(rest))
        return order(0, True)
    start = 1
    states = [0,start]
    loc = {orbit(x):i for i,x in enumerate(states)}
    matrix = []
    for state in states:
        deaths, births = Counter(), Counter()
        exports = ((state >> (m*target)) & full).bit_count()
        for i,b in enumerate(links):
            mask = 1<<i
            count = 1 if state&mask else (state&b).bit_count()
            if not count:
                continue
            change = state ^ mask
            key = orbit(change)
            if key not in loc:
                loc[key] = len(states)
                states.append(change)
            row = deaths if state&mask else births
            row[loc[key]] += count
        assert sum(deaths.values()) == state.bit_count()
        matrix.append((tuple(deaths.items()),tuple(births.items()),exports))
    return matrix


def certify(mat, d, depth, rate, limit=4096):
    scale = 10**15
    p,q = rate.numerator,rate.denominator
    kernel = []
    for deaths,births,a in mat[1:]:
        row = [(i,q*c) for i,c in deaths]+[(i,p*c) for i,c in births]
        total = p*a + sum(c for _,c in row)
        kernel.append((p*a*scale,row,total))
    values = [0] * len(mat)
    children = (d-1)**depth
    for j in range(1,limit+1):
        for i,(rhs,row,den) in enumerate(kernel,1):
            x = rhs
            for t,w in row:
                x += w * values[t]
            new = x // den
            assert values[i] <= new <= scale
            values[i] = new
        if children*values[1] > scale:
            return j,Fraction(children*values[1],scale)
    raise ValueError("export test did not certify the proposed rate")
