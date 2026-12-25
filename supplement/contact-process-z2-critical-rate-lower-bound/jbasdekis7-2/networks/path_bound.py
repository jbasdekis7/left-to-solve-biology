"""Checks for PATH-BOUND.md. Standard library only, a few seconds.

1. The constant kappa_d from its definition, compared with log(2d-1).
2. The bound (4) for 21 <= d <= 400.
3. Statement (3): the neighbours of x take every residue other than h(x) exactly once.
4. The parent map x -> x + e_{k+1} + e_{k+2} - e_{2k+3} of Step 2.
"""
from itertools import product
from math import exp, log


def halvings(n):
    j = 0
    while 2 ** j < n:
        j += 1
    return j


def small_terms(d):
    n = 2 * d + 1
    k = (d - 1) // 2
    alpha = d * (1 + log(n)) / (2 ** (d - 1) - 1)
    beta = (d - k) * (1 + log(n)) / (2 ** k * n)
    return alpha, beta


def kappa(d):
    n = 2 * d + 1
    j = halvings(n)
    size = [-(-n // 2 ** i) for i in range(j + 1)]
    assert size[0] == n and size[j] == 1
    total = sum(small_terms(d)) + (6 + 3 * log(n)) / n
    for i in range(1, j + 1):
        assert size[i] < size[i - 1] <= 2 * size[i]
        a = size[i] / (2 * d)
        p = a / (1 + a) * (1 - exp(-(1 + a)))
        total += (size[i] + (size[i - 1] - size[i]) * log(1 / p)) / n
    return total


def general_bound(d):
    n = 2 * d + 1
    return 3.1233 + (halvings(n) + 6 + 3 * log(n)) / n + sum(small_terms(d))


constant = 1 - log(1 - exp(-1)) + sum(2.0 ** -i * log(1 + 2.0 ** i) for i in range(1, 200))
print('1 + b + sum 2^-i log(1+2^i) = %.6f' % constant)
assert constant < 3.1233
print('  d   kappa_d   log(2d-1)')
for d in range(12, 22):
    print('%3d   %.4f    %.4f   %s' % (d, kappa(d), log(2 * d - 1), 'smaller' if kappa(d) < log(2 * d - 1) else 'not smaller'))
assert all(kappa(d) < log(2 * d - 1) - 0.04 for d in range(15, 401))
assert all(kappa(d) <= general_bound(d) < log(2 * d - 1) for d in range(21, 401))
print('kappa_d < log(2d-1) for 15 <= d <= 400, and by the bound (4) for 21 <= d <= 400')

for d in (3, 4, 5, 6):
    n = 2 * d + 1

    def h(x):
        return sum((i + 1) * c for i, c in enumerate(x)) % n

    tested = 0
    for x in product(range(4), repeat=d):
        near = sorted((h(x) + s * (i + 1)) % n for i in range(d) for s in (1, -1))
        assert near == [r for r in range(n) if r != h(x)]
        if h(x):
            continue
        for k in range((d - 1) // 2):
            if x[k] % 2 and not any(c % 2 for c in x[:k]):
                y = list(x)
                y[k] += 1
                y[k + 1] += 1
                y[2 * k + 2] -= 1
                assert h(y) == 0 and not any(c % 2 for c in y[:k + 1])
                assert sum(abs(a - b) for a, b in zip(x, y)) == 3
                tested += 1
    print('d = %d: residues of neighbours correct on 4^%d sites, parent map correct in %d cases' % (d, d, tested))
