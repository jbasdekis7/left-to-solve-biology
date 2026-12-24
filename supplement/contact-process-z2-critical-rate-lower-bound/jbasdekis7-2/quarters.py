"""Check the rational margins in QUARTERS.md using the standard library."""
from fractions import Fraction as Q

if not __debug__:
    raise SystemExit("Enable assertions")

eta = Q(1, 2**18)
kappa = eta**4 / 2
D = 2**26
bands = 18 * 7168
assert D // 100 >= 4 * bands
assert 28 * 16**2 == 7168
assert (1 + Q(1, 7168)) * (1 - Q(1, 7168)) <= 1
# (1+1/7168)^7168 >= 2 by Bernoulli, so 18 batches suffice.
margin = Q(1, 100)
assert 2 * (1 + margin)**2 <= Q(3, 2)**2
assert (Q(1, 2) - 2 * margin)**2 >= Q(2, 9)
# For L >= 18 it suffices to check the linear remainder at 18.
assert 2 * Q(18, 3) - Q(31, 4) >= Q(18, 5) - Q(1, 100)
assert 18 + 8 + Q(3, 2) - 95 * Q(1, 10) <= 18
assert Q(55, 2) + 2 < 30
assert 60 < 64 and 124 < 128
q = (2 * 96 * 8 + 2) * eta
assert 81 * q < Q(45, 64)**2
x = Q(45, 64)
assert x / (9 * (1 - x)**2) == Q(2880, 3249) < 1
assert (1 + (1 - kappa)**2)/2 <= (1 - kappa/4)**2
assert 4 / kappa == 2**75
M = 27 * 2**75
assert M < 2**80
print("Bands", bands, "failure bound", q, "contour bound", x/(9*(1-x)**2))
print("Spatial contraction parameter M =", M)
