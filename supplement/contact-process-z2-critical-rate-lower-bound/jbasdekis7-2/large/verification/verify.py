"""Exact coefficient checks used by large_verify and large_entry."""
from fractions import Fraction
F_ONE = Fraction(1)


def tridiagonal(p, q, r, d, m, fanout, rhs=None, theta=0):
    """Solve with a forward determinant recurrence, returning a common denominator.

    Solve ((r+lambda*(1-theta)*(d-j))-Q_{fanout+theta}) u(j) = rhs[j].
    """
    assert 0 <= theta < 1
    kill = p*(theta.denominator-theta.numerator)
    down = p*(fanout*theta.denominator+theta.numerator)
    q *= theta.denominator
    if rhs is None:
        rhs = [1]*(m+1)
    rec = []
    prev_c, prev_b = 0, 0
    c, b, den = 1, 0, 1
    for j in range(m+1):
        rec.append((c,b,den))
        diag = q*(r+m-j) + kill*(d-j) + down*j
        sub = down*j*q*(m-j+1)
        prev_c, c = c, diag*c - sub*prev_c
        prev_b, b = b, diag*b - sub*prev_b + q*den*rhs[j]
        den *= q*(m-j)
    assert c > 0 and b > 0 and den == 0
    ans = []
    for left, right, prod in rec:
        u, remainder = divmod(left*b-right*c,prod)
        assert remainder == 0
        ans.append(u)
    # Check every row against the unsimplified operator.
    for j, u in enumerate(ans):
        entry = (q*r+kill*(d-j))*u
        if j > 0:
            entry += down*j*(u-ans[j-1])
        if j < m:
            entry += q*(m-j)*(u-ans[j+1])
        assert entry == q*c*rhs[j]
    return ans, c


def nonnegative_increasing_convex(values):
    diffs = [b-a for a,b in zip(values, values[1:])]
    return min(values) >= 0 and all(x >= 0 for x in diffs) and diffs == sorted(diffs)


def kinetic_beta(rate, d, m, u, denom):
    """Improvement from joint vacancies adjacent to an exterior source."""
    if not m:
        return F_ONE
    delta = Fraction(u[1] - u[0], denom)
    near = 1 / (3 + rate * (d + 2))
    other = 1 / (3 + rate * (d + 4))
    joint = (near + other) / (4 + rate * (d + 4))
    assert delta >= 0 and near >= 2 * joint
    beta = 1 - rate * delta * joint * max(0, 2 * m + d - 8)
    assert 0 < beta <= 1
    return beta


def recovery_gain(rate,d,m,u,denom):
    """Vacancy contribution from recovered entries in the coupled comparison."""
    if not m:
        return Fraction(0)
    delta = Fraction(u[1]-u[0], denom)
    near = 1 / (3 + rate*(d+2))
    other = 1 / (3 + rate*(d+4))
    before_near = 1 / (4 + rate*(d+6))
    before_other = 1 / (4 + rate*(d+8))
    before_both = (before_near + before_other) / (5 + rate*(d+8))
    both = (near*before_near + other*before_other + before_both) / (4 + rate*(d+4))
    lower = min(near*before_near / 2, both)
    return rate * delta * max(0,2*m+d-8) * lower


def check_tail(rate,r,d,m,values,theta,recoveries):
    """The on-support generator must be nonnegative at t=2 and beyond."""
    assert 0 < theta and theta*(1+4*rate) <= 1
    p,q = rate.as_integer_ratio()
    for j, f in enumerate(values):
        lower = -(q*(r+2)+p*(d+8-j))*f
        if j < m:
            lower += q*(m-j)*(values[j+1]-f)
        if j:
            lower += 3*p*j*(values[j-1]-f)
        assert theta.numerator*lower + theta.denominator*q*recoveries*f >= 0
