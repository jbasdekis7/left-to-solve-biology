"""Arithmetic checks for EXACT.md. Run with standard Python 3, no dependencies.

This checks the modulus symbolically and solves tiny instances of the
absorbing-chain equations. It does not try to build the prescribed R_n.
"""
from fractions import Fraction


def check_modulus():
    K = 60
    a = 4 * (2 * K + 1) ** 2
    e = 10 * a + 7
    L = 2**19
    N = 448 * L * L * (e + 1)
    C0 = 2000 * (4 * N + 100)
    assert 70 < 2**7 and 8 * 4 * 8002 < L
    assert a == 58564 and e == 585647
    assert (2 * C0 - 1).bit_length() == 80
    assert e * L + 3 == 307047694339
    print(f"M = 80 * 2^{e * L + 3}, 2*C0 = {2 * C0}")


def solve_bareiss(rows):
    """Solve an augmented integer matrix with nonzero leading principal minors."""
    n = len(rows)
    last = 1
    for j, row in enumerate(rows):
        pivot = row[j]
        assert pivot > 0
        for other in rows[j + 1:]:
            factor = other[j]
            for k in range(j + 1, n + 1):
                other[k], remainder = divmod(pivot * other[k] - factor * row[k], last)
                assert not remainder
            other[j] = 0
        last = pivot
    out = [Fraction(0) for _ in range(n)]
    for j in reversed(range(n)):
        row = rows[j]
        rhs = row[n] - sum(row[k] * out[k] for k in range(j + 1, n))
        out[j] = Fraction(rhs, row[j])
    return out


def spatial_hit(R, rate):
    """Exact verification for R = 1 or 2 using the eight square symmetries."""
    if R not in (1, 2) or rate < 0:
        raise ValueError("This demonstration supports R = 1 or 2 and nonnegative rates")
    rate = Fraction(rate)
    num, den = rate.numerator, rate.denominator
    inner = range(1 - R, R)
    sites = [(x, y) for x in inner for y in inner]
    bit = {site: 1 << j for j, site in enumerate(sites)}
    full = (1 << len(sites)) - 1
    neighbors = [(1, 0), (-1, 0), (0, 1), (0, -1)]
    adjacency = {s: [bit.get((s[0]+dx, s[1]+dy), 0) for dx, dy in neighbors]
                 for s in sites}
    actions = [[bit[(i*x, j*y) if not swap else (i*y, j*x)] for x, y in sites]
               for i in (-1, 1) for j in (-1, 1) for swap in (False, True)]
    orbit = [min(sum(b for k, b in enumerate(action) if A & (1 << k))
                 for action in actions) for A in range(full + 1)]
    reps = sorted(set(orbit[1:]))
    index = {A: i for i, A in enumerate(reps)}
    rows = []
    for A in reps:
        row = [0] * (len(reps) + 1)
        for x, b in bit.items():
            if not A & b:
                continue
            row[index[A]] += den
            if A != b:
                row[index[orbit[A ^ b]]] -= den
            for nbr in adjacency[x]:
                if not nbr:
                    row[-1] += num
                else:
                    row[index[orbit[A | nbr]]] -= num
                row[index[A]] += num
        rows.append(row)
    values = solve_bareiss(rows)
    h = [Fraction(0)] + [values[index[orbit[A]]] for A in range(1, full + 1)]
    # Check every unreduced state. Rebuild births directly from lattice coordinates.
    for A in range(1, full + 1):
        assert 0 <= h[A] <= 1
        residual = Fraction(0)
        for (x, y), b in bit.items():
            if not A & b:
                continue
            residual += den * (h[A ^ b] - h[A])
            for dx, dy in neighbors:
                target = (x+dx, y+dy)
                val = h[A | bit[target]] if target in bit else 1
                residual += num * (val - h[A])
        assert not residual
    return h[bit[(0, 0)]]


if __name__ == "__main__":
    check_modulus()
    prev = None
    for z in (Fraction(0), Fraction(2, 5), Fraction(1, 2), Fraction(1)):
        p1 = spatial_hit(1, z)
        p2 = spatial_hit(2, z)
        assert p1 == 4*z / (1 + 4*z) and p2 <= p1
        assert prev is None or prev < p2
        prev = p2
        print(f"lambda={z}, pi(1)={p1}, pi(2)={float(p2):.14f}, "
              f"pi(2) denominator bits={p2.denominator.bit_length()}")
    print("All 511 nonempty states for R=2 checked exactly at each rate.")
