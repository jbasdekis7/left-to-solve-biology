"""Backward vacancy estimates. See FLOW.md for definitions and proof.

The only numerical inputs are a rational rate and two depth bounds. Every
potential, supporting line, and rounded coefficient is checked in integers
or fractions. The optional text export is for the search program only.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

if not __debug__:
    raise RuntimeError("The backward checks require assertions.")

Q = 1 << 20
OUTPUT = 10**9


def lower_line(values, b, strict):
    """Find and certify values[y] >= slope * (x/Q-y), slope > strict."""
    if values[0] <= 0:
        return 0
    hull = []
    for j, v in enumerate(values):
        while len(hull) > 1:
            a, i = hull[-2:]
            if (values[i]-values[a])*(j-i) < (v-values[i])*(i-a):
                break
            hull.pop()
        hull.append(j)
    for i, j in zip(hull, hull[1:]):
        if values[j] <= 0:
            break
    else:
        return 0
    top, bottom = values[i]-values[j], j-i
    assert top > 0 and bottom > 0
    x = Q*(i*top + values[i]*bottom)//top
    if x < b or top <= strict*bottom:
        return 0
    assert b <= x <= Q*(len(values)-1)
    # Checking all integers makes the choice of interpolation immaterial.
    assert all(v*bottom*Q >= top*(x-Q*j) for j, v in enumerate(values))
    return x


def convex_test(p, q, r, h, d, m, g, u, b, curvature):
    # f(y) = y-b/Q + curvature*Q/H*(y-b/Q)^2.
    A, C = r*q+p*d, min(r, h)*q+p*g
    H = (A+2*(q+3*p))*Q + 2*p*b
    t = curvature
    assert m > 0 and 0 <= b <= m*Q and H > 2*t*b and A >= C+p*m and C >= 0
    a, c = A+q+2*p, A+q+4*p
    contacts = max(0, 3*m-4*(r+h)+u)
    bonus = p*Q*(H+t*(Q-2*b))*contacts*q*q*(a+c)//(a*c*(c+q))
    values = []
    for j in range(m+1):
        w = j*Q-b
        f = w*(H+t*w)
        up = Q*(H+t*(2*w+Q))
        down = Q*(H+t*(2*w-Q))
        drift = q*(m-j)*up - 3*p*j*down
        values.append(drift-(A-p*j)*f+C*min(0,f)+bonus)
    return lower_line(values, b, (A-C-p*m)*H*Q)


class Flow:
    """A finite recursion on predecessor events, with a bounded memo table."""

    def __init__(self, rate):
        self.p, self.q = F(rate).as_integer_ratio()
        assert 0 < rate <= F(1,2)
        self.mean = lru_cache(maxsize=170000)(self._mean)

    def _mean(self, depth, r, h, d, m, g, u):
        p, q = self.p, self.q
        assert 0 <= u <= min(4*r, d-m) and m >= 0 and g >= 0
        if m == 0:
            return 0
        elementary = m*q*Q//((r+1)*q+p*(d+2))
        if depth == 0:
            return elementary
        assert depth > 0
        g = min(g,d-m-u)
        b = min(self.predecessors(depth,r,h,d,m,g,u))
        # A supporting line is allowed to fail, in which case zero is safe.
        curved = convex_test(p,q,r,h,d,m,g,u,b,p)
        linear = convex_test(p,q,r,h,d,m,g,u,b,0)
        return max(elementary, curved, linear)

    def predecessors(self, depth, r, h, d, m, g, u):
        """Separate lower bounds on the old count at recovery and activation."""
        assert depth > 0
        p, q = self.p, self.q
        recovery = activation = m*Q
        n = depth-1
        # Remove one required vacancy and require this site occupied.
        for t in range(5):
            D = d+4-2*t
            for v in range(min(t,m)+1):
                U = max(0,u-t+v)+4-t
                G = min(g,D-(m-v)-U)
                if G < 0:
                    continue
                kept = self.mean(n,r+1,h,D,m-v,G,U)
                free = v*q*Q//((r+2)*q+p*(D+4))
                recovery = min(recovery, kept+free)
        # The old singleton becomes vacant, and the source is occupied.
        for t in range(max(0,u-4*(r-1)),4):
            D = d+4-2*t
            for v in range(min(m,3)+1):
                U = max(0,u-t)+1+v
                G = min(g+3-t,D-(m-v)-U)
                if G < 0 or U > 4*r:
                    continue
                activation = min(activation,self.mean(n,r,h,D,m-v,G,U))
        # A group of size at least two now has no occupied site.
        if u <= 4*(r-1):
            for size in range(2,h+2):
                D = d+4*size
                for v in range(min(3,m)+1):
                    U = u+1+v
                    G = min(g+4*size-1,D-(m-v)-U)
                    if G < 0:
                        continue
                    activation = min(activation,self.mean(n,r,h-size+1,D,m-v,G,U))
        return recovery, activation


def potential(rate,d,m):
    """Positive, increasing, convex root test from an exact tridiagonal solve."""
    p,q = rate.as_integer_ratio()
    # Eliminate the last equation first. Each tail gives
    # f(j)=(free + coef*f(j-1))/den in unscaled units.
    free,coef,den = 0,0,1
    for j in range(m,-1,-1):
        up,down = (m-j)*q, 3*p*j
        diag = 2*q+p*(d-j)+up+down
        free,coef,den = q*den+up*free, down*den, diag*den-up*coef
        assert den > coef
    f = [free]
    for j in range(m):
        up,down = (m-j)*q, 3*p*j
        diag = 2*q+p*(d-j)+up+down
        next_value = diag*f[j]-down*f[j-1]-q*den
        assert next_value % up == 0
        f.append(next_value//up)
    assert f[0] > 0 and all(a <= b for a,b in zip(f,f[1:]))
    assert all(a+c >= 2*b for a,b,c in zip(f,f[1:],f[2:]))
    for j in range(m+1):
        drift = 3*p*j*(f[j-1]-f[j])
        if j < m:
            drift += q*(m-j)*(f[j+1]-f[j])
        assert (2*q+p*(d-j))*f[j]-drift == q*den
    return f,den


def price(flow,rate,d,m,h,depth):
    """Return exact rational K,F satisfying R + F B <= K H."""
    if not m:
        return 2+rate*d,F(1)
    u = d-m if h == 0 else 0
    R,B = flow.predecessors(depth,2,h,d,m,d-m-u,u)
    f,den = potential(rate,d,m)

    def entry(y):
        assert 0 <= y <= m*Q
        j,tail = divmod(y,Q)
        value = f[j]*Q
        if tail:
            value += tail*(f[j+1]-f[j])
        return F(value,Q*den)

    def joint(s):
        a = 1/(3+s+rate*(d+2+4*s))
        b = 1/(3+s+rate*(d+4+4*s))
        c = 4+s+rate*(d+4+4*s)
        return a,b,c,(a+b)/c

    a,b,c,L = joint(0)
    aa,bb,_,LL = joint(1)
    eta = min(a*aa/2,(a*aa+b*bb+LL)/c)
    bonus = rate*F(f[1]-f[0],den)*max(0,3*m-4*(2+h)+u)
    assert a >= 2*L and 0 <= bonus*L < 1
    common = entry(R)+bonus*eta
    return (1-bonus*L)/common,entry(B)/common


def prices(rate, maximum=44):
    table = {}
    flow = Flow(rate)
    for h,depth in ((0,6),(2,4)):
        flow.mean.cache_clear()
        for d in range(4,min(maximum,44)+1,2):
            for m in range(max(d-5,0),d+1):
                k,w = price(flow,rate,d,m,h,depth)
                # Weaken by increasing K and decreasing F.
                K = F(-(-k*OUTPUT//1),OUTPUT)
                W = F(w*OUTPUT//1,OUTPUT)
                assert K >= k > 0 and 0 <= W <= w
                table[d,m,h] = K,W
    flow.mean.cache_clear()
    return table


if __name__ == '__main__':
    ap = ArgumentParser(description=__doc__)
    ap.add_argument('rate',type=F)
    ap.add_argument('out',type=Path)
    args = ap.parse_args()
    table = prices(args.rate)
    with args.out.open("w") as fp:
        print(args.rate.numerator,args.rate.denominator,len(table),OUTPUT,file=fp)
        for (d,m,h),(K,W) in sorted(table.items()):
            print(d,m,h,int(K*OUTPUT),int(W*OUTPUT),file=fp)
