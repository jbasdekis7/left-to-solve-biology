"""Small paired intervals for e^(t.x)=z**x1. Python 3.10+, standard library."""
from fractions import Fraction as Q
from math import comb, gcd, lcm


def stopped_chain(n):
    # At positive steps, a singleton is absorbing. Empty outcomes are omitted.
    rows = {((0, 0),): [1]}
    denom = 1
    for k in range(1, n + 1):
        m = lcm(*range(1, k + 1))
        denom *= m
        nxt = {}

        def add(state, shift, factor=1):
            row = nxt.get(state)
            if row is None:
                row = nxt[state] = [0] * (k + 1)
            for j, coeff in enumerate(current):
                row[j + shift] += coeff * factor

        for state, weights in rows.items():
            assert 1 <= len(state) <= k and m % len(state) == 0
            current = [(m // len(state)) * v for v in weights]
            if k > 1 and len(state) == 1:
                add(state, 0)
                add(state, 1, 4)
                continue
            for x, y in state:
                if len(state) > 1:
                    add(tuple(p for p in state if p != (x, y)), 0)
                for q in ((x-1, y), (x+1, y), (x, y-1), (x, y+1)):
                    add(state if q in state else tuple(sorted((*state, q))), 1)
        rows = nxt
        # The only discarded mass is the first-step recovery.
        for j in range(k + 1):
            assert sum(row[j] for row in rows.values()) == (
                denom * comb(k - 1, j - 1) * 4**j if j else 0
            )
        yield k, rows, denom


def paired_polynomials(k, rows, denom, z):
    assert z > 1
    p, q = z.numerator, z.denominator
    upper = [-denom * (p*q)**k * comb(k, j) * 4**j for j in range(k + 1)]
    lower = upper.copy()
    for state, weights in rows.items():
        w = [p**(k+x)*q**(k-x) for x, y in state]
        s, m = sum(w), max(w)
        for j, v in enumerate(weights):
            upper[j] += v * s
            lower[j] += v * m
    a, b = gcd(*upper), gcd(*lower)
    return [v//a for v in upper], [v//b for v in lower]


def bracket(f, digits=14):
    # Exactly one positive root for these examples by Descartes' rule.
    assert f[0] < 0 and f[-1] > 0
    signs = [a > 0 for a in f if a]
    assert signs == sorted(signs)

    def sign(a):
        return sum(v * a**i * d**(len(f)-1-i) for i, v in enumerate(f))

    d = 10**digits
    lo, hi = 0, d
    while sign(hi) < 0:
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi)//2
        if sign(mid) < 0:
            lo = mid
        else:
            hi = mid
    assert sign(lo) < 0 <= sign(hi)
    return lo, hi, d


def main():
    for k, rows, denom in stopped_chain(6):
        print(f"n={k} states={len(rows)}")
        for z in (Q(3, 2), Q(2), Q(4), Q(16), Q(64)):
            u, l = paired_polynomials(k, rows, denom, z)
            if k == 1:
                assert Q(-u[0], u[1]) == 1/(2+z+1/z)
                assert Q(-l[0], l[1]) == 1/(z-1)
            lo, _, d = bracket(u)
            _, hi, d2 = bracket(l)
            assert lo < hi and d == d2
            print(f"z={z} interval=({lo}/{d},{hi}/{d}] width={(hi-lo)/d:.6g}")


if __name__ == "__main__":
    main()
