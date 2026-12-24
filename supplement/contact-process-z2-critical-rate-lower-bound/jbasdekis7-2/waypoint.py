"""Exact checks for WAYPOINT.md. Run with unoptimized Python 3.9+."""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial

if not __debug__:
    raise RuntimeError("Run without optimization")


def lower_exp(x, n=48):
    assert x>0
    return sum(x**i/factorial(i) for i in range(n+1))


def upper_exp(x, n=48):
    assert n+2>x>0
    return lower_exp(x,n)+x**(n+1)/factorial(n+1)/(1-x/(n+2))


eta = F(12,10**7)
loss = F(114,10**8)
z = eta+F(1,10**10)
eps = F(1,1000)
b = 1+eps
h = F(27,1000)
scale = 2**35
gamma = F(10001,10000)
assert 1-loss/eta == F(1,20)
band_inverse = 240000
assert (F(999,1000)/160)**2 * band_inverse > 9*gamma**2
bands = 24*band_inverse
assert 5*bands+4 < eps*scale and lower_exp(F(24)) > 10**10
assert F(14143,10000)**2 > 2


def check(mode,r,H,L,s):
    assert H*scale==int(H*scale)
    assert 1<r<L<H/2-1-2*eps
    if mode=='A':
        m = (1-z)*h/F(14143,10000)
        p = 2*z
    else:
        m = (1-z)*((1-eps)*(1-z)/4-h/2)
        p = F(10967,10**7)
        assert p>z and (p-z)**2>z
    d0 = m-eps-b*b/(2*r)
    assert 0<d0<b
    if mode=='A':
        moment = ((1-d0/b)*upper_exp(s*b)+(1+d0/b)/lower_exp(s*b))/2
        excursion = (1+s*H)/lower_exp(s*(L-r))
    else:
        moment = upper_exp(s*(b*b+2*L*eps))*(1-m+m/lower_exp(2*r*s))
        excursion = (1+2*r*s*H)/lower_exp(s*(L*L-r*r))
    assert moment<1
    total = excursion + p*(H+b)/d0
    assert total<F(1495,10000)
    print("Mode",mode,"moment <=",float(moment),"edge failure <=",float(total))


check('A',F(142),F(828),F(41299,100),F(285,10000))
check('B',F(67,10),F(20375,1000),F(9185,1000),F(2535,10000))


# A directed contour edge is (start_x,start_y,direction_x,direction_y).
def offset(edge,i,j,k):
    """Translate by i steps ahead and j to the left, then turn left k times."""
    x,y,u,v = edge
    a,c = [(u,v),(-v,u),(-u,-v),(v,-u)][k%4]
    return x+i*u-j*v,y+i*v+j*u,a,c


def labels(edge):
    """Coordinates of left and right cell centers multiplied by 2."""
    x,y,u,v = edge
    return (2*x+u-v,2*y+v+u),(2*x+u+v,2*y+v-u)


def possibilities(e):
    """Last edge sharing a cell of e and its successor."""
    yield e,offset(e,1,0,0)
    for j in (1,-1):
        near = offset(e,1,0,j)
        far = offset(e,1,j,2)
        yield near,offset(e,1,j,j)
        yield near,offset(e,1,j,0)
        yield far,offset(e,0,j,2)
        yield far,offset(e,0,j,j)


@lru_cache(None)
def choices(e):
    return [(labels(g),f,labels(f)) for g,f in possibilities(e)]


def extensions(edge,matched,left,right,word,depth):
    if not depth:
        yield word
        return
    for i,((a,b0),f,(c,d)) in enumerate(choices(edge)):
        if c in matched or d in matched:
            continue
        next_left = left | {a,c}
        next_right = right | {b0,d}
        if next_left.isdisjoint(next_right):
            yield from extensions(f,matched|{c,d},next_left,next_right,
                                  9*word+i,depth-1)


edge = (0,0,1,0)
a,c = labels(edge)
size = 9**4
words = list(extensions(edge,{a,c},{a},{c},0,5))
assert len(words)==len(set(words))==20643
arcs = [(w//9,w%size) for w in words]


def multiply(x):
    y = [0]*size
    for i,j in arcs:
        y[i] += x[j]
    return y


v = [1]*size
for _ in range(6):
    v = multiply(v)
u = multiply(v)
assert all(3*y<=20*x for x,y in zip(v,u))
print("Valid local words",len(words),"largest ratio",
      max(y/x for x,y in zip(v,u) if x))

K = F(100001,100000)
a = 1-loss
assert K < gamma*a
assert (K**2+scale-1)/scale <= (K*a)**2
n = 608100
assert lower_exp(n*loss)>2*K
assert 35*n==21283500
print("Contraction exponent denominator",35*n)

projection_inverse = 285000
assert (F(999,1000)/160)**2 * projection_inverse > 11*gamma**2
assert 5*24*projection_inverse+4 < eps*scale
assert (1+2)*F(14143,10000) < 5
for H in (F(828),F(20375,1000)):
    assert (H*scale) % 2 == 0
print("Projection checks passed")
