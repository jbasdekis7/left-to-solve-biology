"""Independent backward block elimination for coupled E and J_w potentials."""
import math


def block_solve(rate, r, d, m, fan=3, feedback=True, theta=0):
    """Return integer u, v, c over a common positive denominator.

    Eliminate the unknown 2-vector X_j=(u_j,v_j) from j=m to j=0.
    Represent z X_{j+1}=M X_j + R + c S, then choose c by v_0=0.
    """
    p, q = rate.as_integer_ratio()
    assert 0 <= m <= d and r > 0 and fan in (3, 4) and 0 <= theta < 1
    # The tail operator changes the killing and activation slopes on v only.
    loss = p * theta.numerator
    p *= theta.denominator
    q *= theta.denominator
    kill, down = p-loss, fan*p+loss
    z = 1
    m00 = m01 = m10 = m11 = 0
    r0 = r1 = s0 = s1 = 0
    for j in reversed(range(m + 1)):
        a = q * (m-j)
        b = 3*p*j
        bb = down*j
        # K=z times the block diagonal minus the next block's substitution.
        k00 = (q*r+p*(d-j)+a+b)*z - a*m00
        k01 = -(p*(d-j)*z if feedback else 0) - a*m01
        k10 = -q*z - a*m10
        k11 = (q*(r+1)+kill*(d+4-j)+a+bb)*z - a*m11
        det = k00*k11 - k01*k10
        assert det > 0
        # Multiply the right-hand sides by adj(K).
        def adj(x,y):
            return k11*x-k01*y, k00*y-k10*x
        m00,m10 = adj(b*z,0)
        m01,m11 = adj(0,bb*z)
        r0,r1 = adj(q*z+a*r0,a*r1)
        s0,s1 = adj(a*s0,a*s1-q*z)
        factors = (det,m00,m01,m10,m11,r0,r1,s0,s1)
        gcd = math.gcd(*factors)
        z,m00,m01,m10,m11,r0,r1,s0,s1 = (v//gcd for v in factors)
    assert s1 < 0 and r1 > 0
    # Recover the vectors by forward substitution. Multiplying by q^m m!
    # guarantees integer division by the successive upper off-diagonals.
    scale = q**m * math.factorial(m)
    T = -s1*z*scale
    C = r1*z*scale
    U = [(-s1*r0+s0*r1)*scale]
    V = [0]
    for j in range(m):
        a = q*(m-j)
        b = 3*p*j
        bb = down*j
        ku = (q*r+p*(d-j)+a+b)*U[j]-b*U[j-1]
        kv = (q*(r+1)+kill*(d+4-j)+a+bb)*V[j]-bb*V[j-1]
        ui, rem_u = divmod(ku-q*T-(p*(d-j)*V[j] if feedback else 0),a)
        vi, rem_v = divmod(kv-q*(U[j]-C),a)
        assert rem_u == rem_v == 0
        U.append(ui)
        V.append(vi)
    common = math.gcd(T,C,*U,*V)
    U = [x//common for x in U]
    V = [x//common for x in V]
    C //= common
    T //= common

    def action(y, j, base, perimeter, slope, speed):
        a = (q*base+slope*(perimeter-j))*y[j]
        if j:
            a += speed*j*(y[j]-y[j-1])
        if j < m:
            a += q*(m-j)*(y[j]-y[j+1])
        return a
    for i in range(m+1):
        assert action(U,i,r,d,p,3*p) == q*T+(p*(d-i)*V[i] if feedback else 0)
        assert action(V,i,r+1,d+4,kill,down) == q*(U[i]-C)
    assert T > 0 and C > 0 and V[0] == 0
    return U,V,C,T
