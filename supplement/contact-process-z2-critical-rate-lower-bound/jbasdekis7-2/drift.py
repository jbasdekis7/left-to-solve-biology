"""Rational checks for the margins in DRIFT.md. Needs Python 3.9+."""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError("Run without optimization")


def lower_exp(x, n):
    assert x > 0
    return sum(x**j / factorial(j) for j in range(n+1))


def upper_exp(x, n):
    assert n+2 > x > 0
    return lower_exp(x,n) + x**(n+1)/factorial(n+1)/(1-x/F(n+2))


eta = F(1, 2**42)
assert 4*42*28672 <= 2**30//200 and 28672 == 28*32**2
assert lower_exp(F(42),42) > 1/eta
lo,hi = F(14142,10000), F(14143,10000)
assert lo**2 < 2 < hi**2
assert (1+lo)*F(99,100)*(1-2*eta)/4 > F(597,1000)
assert (F(597,1000)-F(198,1000))/2 > F(198,1000)
eps = F(7,10**7)
assert eps-2*eta > 0 and (eps-2*eta)**2 > 2*eta
assert hi*(1+F(1,200)) < F(3,2)
assert (1-2*eta)*F(198,1000)/hi-hi/200 > F(13,100)
assert F(13,100) - F(9,320) > F(1,10)
s = F(3,40)
assert upper_exp(3*s/2,6) < F(9,8)
assert 1 - s/10 + F(9,16)*s**2*F(9,4) < 1
assert 10*(120-40+F(3,2)) == 815
failure = 6*(815*eps+1/lower_exp(s*110,28))
assert failure < F(5,1000)
assert failure+F(1,1000) < F(6,1000) < F(25,4096)
assert 230+2+F(1,200) < 233 and 480 > 2*233 and 960 > 713+233
assert 4/(eta/2) == 2**45 and 31*2**45 < 2**50
print("Upper bound for one directed failure before truncation", failure)
print("Spatial exponent denominator", 31*2**45)
