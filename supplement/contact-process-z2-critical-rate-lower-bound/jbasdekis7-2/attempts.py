"""Finite exact tests by occupied-source event count. Python 3.10+, standard library."""
from collections import Counter
from functools import cache
from fractions import Fraction as Q
from math import lcm


def canonical(a):
    if not a:
        return ()
    # Normalize at the first occupied point in each square symmetry.
    def centered(b):
        b = sorted(b)
        x0, y0 = b[0]
        return tuple((x - x0, y - y0) for x, y in b)
    return min(centered((i*x, j*y) if not s else (i*y, j*x) for x, y in a)
               for i in (-1, 1) for j in (-1, 1) for s in (False, True))


@cache
def weight(x, y):
    """Lower bound D(x,y)/D(1,0), using c >= 1/3."""
    if x+y == 1:
        return Q(1)
    m = (x != 0) + (y != 0)
    z = (weight(x-1,y) if x else 0) + (weight(x,y-1) if y else 0)
    return z/(3+m)


def tree(a):
    if not a:
        return Q(0)
    # Maximum weight spanning tree by Prim's algorithm.
    key = {v:Q(0) for v in a}
    total = Q(0)
    while key:
        p = max(key, key=key.get)
        total += key.pop(p)
        for v in key:
            dx, dy = abs(p[0]-v[0]), abs(p[1]-v[1])
            key[v] = max(key[v], weight(dx, dy))
    assert total <= len(a)-1
    return total


@cache
def terminal(a, scale):
    """All subset cardinalities, with minimum tree weight per cardinality."""
    if not a:
        return ()
    w = tree(a)*scale
    assert w.denominator == 1
    z = [w.numerator]
    if len(a) > 1:
        sub = [terminal(canonical(a[:i]+a[i+1:]), scale) for i in range(len(a))]
        z[:0] = map(min,zip(*sub))
    return tuple(z)


class Attempts:
    def __init__(self, n):
        assert n >= 1
        self.n = n
        self.states = [((0,0),), ()]
        index = {v:i for i,v in enumerate(self.states)}
        def add(a):
            t = canonical(a)
            if t not in index:
                index[t] = len(index)
                self.states.append(t)
            return index[t]
        self.levels = [1]
        self.rows = []
        for k in range(n):
            for a in self.states[len(self.rows):self.levels[k]]:
                if not a:
                    self.rows.append(((), ()))
                    continue
                recover, arrows = Counter(), Counter()
                for x,y in a:
                    recover[add([p for p in a if p != (x,y)])] += 1
                    for t in ((x+1,y),(x-1,y),(x,y+1),(x,y-1)):
                        arrows[add(a if t in a else (*a,t))] += 1
                assert recover.total() == len(a) and arrows.total() == 4*len(a)
                self.rows.append((tuple(recover.items()), tuple(arrows.items())))
            self.levels.append(len(self.states))
        assert len(self.states[2])==2 and self.states[2][1] in ((0,1),(1,0))
        self.pop = list(map(len, self.states))
        self.scale = 20**(n-1)
        self.forest = [terminal(v,self.scale) for v in self.states]
        self.closure = terminal.cache_info().currsize
        terminal.cache_clear()
        self.mult = [lcm(*range(1,k+2)) for k in range(n)]

    def evaluate(self, a, b, kind, n=None):
        """Rate a/b. For 'lower', compare the Bellman value to 1."""
        n = self.n if n is None else n
        assert 1 <= n <= self.n
        assert a>0 and b>0
        stop = kind == 'lower'
        if stop:
            assert n>=2 and 3*a>=b
            base = [max((4*a*i*self.scale-(4*a-b)*w for i,w in enumerate(z)), default=0)
                    for z in self.forest]
            den = b*self.scale
        elif kind == 'surv':
            base = [int(t>0) for t in self.pop]
            den = 1
        elif kind == 'mean':
            base = self.pop
            den = 1
        else:
            raise ValueError(kind)
        values = base
        fac = 1
        for k in reversed(range(int(stop),n)):
            nxt = []
            m = self.mult[k]
            fac *= m*(b+4*a)
            for i in range(self.levels[k]):
                t = self.pop[i]
                if not t:
                    nxt.append(0)
                    continue
                r, s = self.rows[i]
                assert m%t == 0
                q = b*sum(l*values[j] for j,l in r)+a*sum(l*values[j] for j,l in s)
                q *= m//t
                nxt.append(min(fac*base[i],q) if stop else q)
            values = nxt
        return Q(values[2 if stop else 0],den*fac)


def main():
    test = Attempts(8)
    print("states by depth",test.levels,"subset closure",test.closure)
    assert test.evaluate(2,5,'surv',1) == Q(8,13)
    assert test.evaluate(2,5,'mean',1) == Q(16,13)
    assert test.evaluate(2,5,'surv',2) == Q(8,13)
    assert test.evaluate(1,3,'lower',2) == 1
    assert weight(2,0)==Q(1,4) and weight(1,1)==Q(2,5)
    for n in range(1,test.n+1):
        s = test.evaluate(2,5,'surv',n)
        m = test.evaluate(2,5,'mean',n)
        print(f"n={n} S_n(2/5)={s} E N_n={m}")
        if n>=3:
            lo, hi, den = 333334000000, 425000000000, 10**12
            assert test.evaluate(lo,den,'lower',n)<1
            assert test.evaluate(hi,den,'lower',n)==1
            while hi-lo>1:
                mid = (lo+hi)//2
                if test.evaluate(mid,den,'lower',n)<1:
                    lo = mid
                else:
                    hi = mid
            print(f"d_{n} in ({lo}/{den},{hi}/{den}]")
            assert test.evaluate(lo,den,'lower',n)<1
            assert test.evaluate(hi,den,'lower',n)==1


if __name__ == '__main__':
    main()
