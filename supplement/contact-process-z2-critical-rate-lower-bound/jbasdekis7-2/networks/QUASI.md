# Finite certificates and critical estimates on nonunimodular graphs

Take the symmetric unit-recovery process on a connected bounded-degree graph with a nonunimodular group of symmetries having finitely many vertex orbits, with the notation of [the tilted estimate](TILT.md). We combine that estimate with the [connection operator](OPERATOR.md). Three facts follow.

* The [linear comparison of the critical function with population](GROWTH.md) specified below holds on this whole class.
* Critical survival to time $t\ge1$ is between positive multiples of $1/t$, uniformly over the starting vertex. The estimates for both sides of the transition and an external field in [the near-critical proof](FIELD.md) hold uniformly as well.
* With effective finite graph balls, orbit labels and rational adjacent stabilizer ratios, these statements have computable constants. There is a terminating search for two rates $u<v$ certifying $c<u<v<c_{\rm loc}$ and a bound on the required exit radius of order $1/\epsilon$ for relative precision of order $\epsilon$ in $c$.

The last statement refers to global survival $c$ and repeated returns $c_{\rm loc}$. The constants can be very large. See [the literature discussion](NETWORKS-PRIOR.md) for the underlying distinction.

## 1. Two finite strict inequalities

At rate $v$ write
$$
 B_v(t)=\max_i\sum_y\Delta(o_i,y)^{1/2}\tau_t^v(o_i,y).
$$
By [the tilted bound](TILT.md), some $v>c$ and positive integer $T$ have $B_v(T)<1$. This strict inequality alone certifies $v<c_{\rm loc}$ since it persists above $v$ by continuity, implies exponential decay by submultiplicativity and hence precludes repeated returns as in Section 5 there.

With the stated data, search rational $u<v$, positive integers $T$ and rational $b<1$ in parallel. Require a strict four-test survival certificate at $u$ from [the height proof](HEIGHT.md) and $B_v(T)<b$. To check the latter, truncate at graph radius $L$. Each ordered arrow step multiplies the weight by at most $\sqrt D$, where $D$ is the maximum degree. Thus the lost contribution is at most
$$
 \sum_{j>L}(vD^{3/2}T)^j/j!
$$
by counting ordered walks, including walks leaving the ball and returning. Compute the finite matrix contributions with rational enclosures. Existence follows from continuity, the tilted bound and completeness of the height tests.

For $P_t=(\tau_t^c(x,y))_{x,y}$ the Schur test gives $\|P_T\|_{2\to2}\le b$, with weights $w(x)=\Delta(o_1,x)^{1/2}$. Up to time $T$ use ordinary row sums and symmetry to bound the norm by $e^{DvT}$. Consequently we can use
$$
 I=\frac{T4^{\lceil2DvT\rceil}}{1-b^2}
 \ge\int_0^\infty\|P_t\|_{2\to2}^2\,dt.
$$

## 2. The comparison and expansion

Let $k$ be the number of orbits. For $\lambda<c$ use single-site integrated mean populations $X_x$ and put $X_*=\max_x X_x$. The proof of [the critical function](GROWTH.md) gives $X_*\to\infty$ as $\lambda\uparrow c$ and a subsequence along which $X_x/X_*\to h(\{x\})\ge a_0=(D+1)^{1-k}$. On this same subsequence, for every finite $A$,
$$
 \boxed{\displaystyle h(A)\ge\alpha |A|,\qquad
 \alpha=\frac{a_0^2}{(1+Dv)I}.}
$$
Indeed the space-time sum of first moments of $Z_x(t)=|\xi_t^{\{x\}}\cap A|$ in [the operator proof](OPERATOR.md) is now $\sum_{y\in A}X_y$ by symmetry. In the integrated second-moment estimate the occupation factor $M(s)$ can be integrated **at each site separately**, giving at most $X_*$ per recovery site or arrow source. Explicitly, for the recovery contribution at $y$ the integrated sum is bounded by
$$
 X_y\int_0^\infty \big(P_t^\lambda 1_A(y)\big)^2\,dt ,
$$
where $P_t^\lambda$ denotes the connection operator at $\lambda$. Each incoming arrow has the same bound with $X_y$ replaced by its source integral and a multiplier $\lambda$. The resulting upper bound on the full second-moment integral is $|A|I(1+(1+Dv)X_*)$. The integrated sum of probabilities of positive $Z_x(t)$ equals $X_\lambda(A)$ by duality. Cauchy–Schwarz, division by $X_*^2$ and the subsequential limit prove the comparison.

To get expansion, for each type $i$ find a vertex $y_i$ in its own orbit with $\Delta(o_i,y_i)\le1/2$. Such vertices exist by iterating an automorphism with negative height shift. Put $s=\max_i\operatorname{dist}(o_i,y_i)$. On type $i$ consider the relation consisting of the orbit of the ordered pair $(o_i,y_i)$. Each starting vertex has the same outdegree $|\Gamma_{o_i}y_i|$, and each target the same indegree $|\Gamma_{y_i}o_i|$, at most half the outdegree. Thus the image of any finite set in this type has at least twice as many vertices. All images stay in their own types and move at most $s$. Adding over types gives $|N_s(A)|\ge2|A|$. Iterate to get $|N_\ell(A)|\ge(2/\alpha)|A|$ at an effectively chosen radius $\ell$.

## 3. Consequences and constants

Use $U=v$, and the preceding $\ell,\alpha$ in [the stopped variance calculation](TREE.md). Its recovery variance lower bound applies to any finite starting configuration with exactly the same proof. Singletons have $h$ between $a_0$ and one. For $t>0$ put $\theta_x(t)=\Pr_c^{\{x\}}(\xi_t\ne\varnothing)$. We obtain
$$
 a_0\le \mathbb E_c^{\{x\}}|\xi_t|\le\alpha^{-1},
 \qquad
 \frac{a_0^2}{1+(1+Dv)t/\alpha}\le\theta_x(t)\le\frac{8K}{t}.
$$
For the lower bound the expected martingale value is at least $a_0$, with second moment at most $1+(1+Dv)t/\alpha$. For the upper bound, stopping at $S=L\wedge\tau_z$ in the notation of Section 3 there now gives an expected variance integral up to $S$ of at most
$$
 (z+1)h(\{x\})-h(\{x\})^2\le z \qquad(z\ge2).
$$
The inequality follows by monotonicity in the initial value on $[0,1]$. Take the maximum over types in the survival recursion. The constant $K$ is unchanged. Use Section 4 there with the maximum exit probability over the finitely many types, as in [Section 5 of the growth proof](GROWTH.md), to get the stated radius bound.

For $r=\lambda/c-1$ and $|r|\le 1/8$ the [near-critical calculation](FIELD.md) applies with the following details. All upper bounds on stopped moments use only the upper singleton value one. For the lower susceptibility bound use $a_0/|r|$ when $r<0$. The survival lower bound when $r>0$ is $1-(1+r)^{-a_0}\ge a_0 r/(1+r)$ by the convex chord. In Section 4 there the lower field estimate changes from $1-e^{-s}$ to $1-e^{-a_0s}\ge a_0s/2$. For survival to a fixed time take the maximum over types in the last inequality of Section 2. These are the only modifications. In particular for every singleton $x$ and field intensity $0<a\le1$,
$$
 \chi_\lambda(x)\asymp\frac1{|r|}\quad(r<0),\qquad
 \rho_\lambda(x)\asymp r\quad(r>0),\qquad
 Q_\lambda^x(a)\asymp r+\sqrt{r^2+a}.
$$
All factors can be chosen uniformly over the finitely many types.
