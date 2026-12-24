"""Exact checks for the margins in MATCHING.md. Requires Python 3.9+."""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError("Run without optimization")


def lower_exp(x, n=52):
    assert x > 0
    return sum(x**j / factorial(j) for j in range(n+1))


def upper_exp(x, n=52):
    assert n+2 > x > 0
    return lower_exp(x,n) + x**(n+1)/factorial(n+1)/(1-x/F(n+2))


eta = F(1, 10**7)
kappa = eta * F(9,10)
z = eta + F(1,10**9)
h = F(1,40)
prep = F(1,1000)
b = 1+prep
bands = 23*921600
assert 36*160**2 == 921600
assert (6*bands+4)*1000 <= 2**38
assert (6*23*44*160**2+4)*1000 <= 2**38
assert lower_exp(F(23)) > 10**9
assert (1-kappa/eta)/2/4 == F(1,80)
assert F(14143,10000)**2 > 2
muA = F(165,10000)
muB = F(236,1000)
assert (1-z)*h/F(14143,10000)-prep > muA
assert (1-z)*(F(999,1000)*(1-z)/2-h)/2-prep > muB
failA = F(21,10**8)
failB = F(318,10**6)
assert 2*z < failA
assert failB > z and (failB-z)**2 > z


def check(name, mu, fail, radius, outer, spacing, steps, s, half):
    assert outer+2+prep < spacing/2
    gap = outer-radius-spacing/steps
    delta = b**2/(2*radius)
    drift = mu-delta
    top = prep+delta if half else b
    assert drift>0 and gap>0 and top>0
    p = (b-drift)/(b+top)
    moment = p*upper_exp(s*top) + (1-p)/lower_exp(s*b)
    assert moment < 1
    error = steps*((spacing/steps+b)/drift*fail + 1/lower_exp(s*gap))
    assert error < F(77,1000)
    print(name, "mgf <=", float(moment), "edge failure <=", float(error))


check("unrestricted",muA,failA,F(160),F(5979,10),F(1200),10,F(1,40),False)
check("half-plane",muB,failB,F(8),F(1449,100),F(33),8,F(189,50),True)
x = F(7,25)
assert x*x>F(77,1000)
assert 3*x + 2*x*x < 1
assert (1+31*(1-kappa)**2)/32 <= (1-F(96,100)*kappa)**2
assert lower_exp(8100000*F(96,100)*kappa) > 2
assert 43*8100000 == 348300000
print("contraction exponent denominator",43*8100000)
