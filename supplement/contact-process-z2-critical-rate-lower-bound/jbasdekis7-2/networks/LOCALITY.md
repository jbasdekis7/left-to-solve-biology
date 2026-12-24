# Exponential locality of a critical rate with explicit constants

Take the directed, strongly connected, finite-orbit setting of [the growth theorem](EIGEN.md). Ordered edges have rates $\lambda w_e$ and vertices have recovery rates $d_x$. Both are preserved by the group. We study the **global** survival threshold $c$. The connection matrix is $P_t^\lambda(x,y)=\Pr_\lambda^{\{x\}}(y\in\xi_t)$ on counting $\ell^2$. Use the following common bounds for a class of networks.

* The underlying undirected maximum degree is at most $D$, with at most $k$ vertex orbits.
* $0<w_-\le w_e\le w_+$, $0<d_-\le d_x\le d_+$ and $0<L\le c\le U<\infty$.
* For a fixed $T>0$ and $\rho<1$ we have $\|P_T^c\|\le\rho$.

**Theorem.** There are explicit $C,\zeta>0$ such that if two such networks have a common rooted ball of radius $R$, with all the indicated rates and directions preserved inside it, then
$$
 |c_1-c_2|\le C e^{-\zeta R}. \tag{1}
$$
Only **one** root in each network needs to match. No orbit labels or information about how the exterior is attached is used. With computable common data and finite balls, a rational bracket with exponentially small width can be computed on one ball using $O(R)$ trial multipliers. Each trial uses two finite-state means. The state count can still be very large.

The lower bound on $1-\rho$ is essential to this proof. It is a uniform input at the respective critical rates. A bound at the common upper endpoint suffices by monotonicity. The argument provides no such bound for the square lattice.

## 1. Uniform parameters around the threshold

Write $B=DU w_+$, $C_0=B+d_+$, $b_0=L w_-$, $b_*=U w_+$. Use only $\lambda\in[L,U]$. At $c$ the growth exponent $r$ of the mean population is zero by [the strict sign criterion](SQUEEZE.md) and continuity. For $c-\Delta\le\lambda\le c$ we have $r\ge-d_+\Delta/L$ by slowing all clocks by $\lambda/c$ then restoring the recoveries. In the other direction $r\ge0$. In both directions, if $|\lambda-c|\le\Delta$, then
$$
 \|P_T^\lambda\|\le\rho+D w_+\Delta T e^{BT} .
$$
For an increase in rates, use a union bound on paths through an extra arrow and split at its time. The two connection matrices have norms at most $e^{Bs}$ on intervals of length $s$ by counting ordered walks in both directions. Decreasing rates costs nothing here.

Choose small positive $\Delta,H,\kappa$ with
$$
 d_+\Delta/L < H,\qquad
 \rho+D w_+\Delta T e^{BT}<e^{-(H/2+\kappa)T}.
$$
For $|\lambda-c|\le\Delta$ this gives $-H\le r\le B$ and, by submultiplication,
$$
 \|P_t\|\le P e^{-(H/2+\kappa)t},\qquad P=e^{(B+H/2+\kappa)T}.
$$
In particular the growth theorem applies. Normalize its eigenfunction $h$ to maximum singleton value one and put
$$
 \begin{split}
 a&=e^{-B-kd_+}\left(\frac{b_0}{k+b_0}\right)^{k-1},\\
 K_*&=C_0P^2/(2\kappa),\qquad \alpha=\min(1,a^2/K_*).
 \end{split}
$$
By [the singleton path estimate](SQUEEZE.md) and [the pair estimate](EIGEN.md) Section 2,
$$
 h_x\ge a,\quad \alpha |A|\le h(A)\le|A|,\quad
 \|K\|\le K_*,\qquad K(x,y)=h_x+h_y-h(\{x,y\}).
$$
Indeed $\int_0^\infty e^{-rt}\|P_t\|^2dt\le P^2/(2\kappa)$. Writing $m_x(t)=\mathbb E_\lambda^{\{x\}}|\xi_t|$ we have
$$
 a e^{rt}\le m_x(t)\le\alpha^{-1} e^{rt}.
$$

## 2. A uniform conversion between growth and rate error

Here and in the next section choose $u\ge1$ sufficiently large, subject to explicit inequalities. Set
$$
 q=e^{-(2kB+kd_+)u}
 \min(1,b_0/(2k),1-e^{-d_-/2})^{2k},\qquad
 \delta=e^{-ru}q,\qquad \delta_*=e^{-Bu}q .
$$
Thus $\delta_*\le\delta\le1$, using $r\ge-d_+$. Choose $u$ with $K_*P e^{-\kappa u}<a/2$.

For any nonempty start $A$, force a given $x\in A$ to stay occupied with no incident arrows or recovery up to time $u$. Thin to probability $q$. Conditional on this event the remaining configuration is dominated by the unrestricted process. For
$$
 f(A)=\sum_{x\in A} d_x[h(A)-h(A\setminus\{x\})],
$$
the contribution of an isolated $x$ in $Z=\xi_u^A$ is at least $d_-(a-\sum_{y\in Z\setminus\{x\}}K(x,y))$, by the hitting representation of $h$ and nonnegativity of its increments. Sum the individual lower bounds, using $\langle1_A,K P_u^\top 1_A\rangle\le K_*\|P_u\||A|$. For $S_t$ the expectation semigroup this gives
$$
 e^{-ru}S_u f(A)\ge\delta d_-(a-K_*\|P_u\|)|A|
 \ge \gamma h(A),\qquad \gamma=\delta_*d_- a/2 .
$$
Propagate by the semigroup and use the derivative formula of [the growth theorem](EIGEN.md) Section 4. By homogeneity in all rates,
$$
 \lambda r'(\lambda)-r(\lambda)
 =-\sum_j d_j\partial_{d_j}r\ge\gamma ,
$$
where the sum counts each recovery parameter once. Integrate the derivative of $r(\lambda)/\lambda$ between $c$ and $\lambda$. We obtain
$$
 \boxed{\displaystyle |r(\lambda)|\ge\gamma|\lambda/c-1|}\qquad
 (|\lambda-c|\le\Delta). \tag{2}
$$
The signs are strict on either side. This step avoids assuming any uniform lower bound on a derivative as additional data.

## 3. Explicit convergence for the two-time estimate

Use $U_t=e^{-rt}S_t$, $N(A)=|A|$ and let $D_t$ be the range width of $U_tN/h$ over finite nonempty sets. These intervals are nested in $[1,1/\alpha]$. Here we give the constants in [the exponential averaging argument](EXPONENTIAL.md) for this particular test. With $a_N$ any number in their intersection, put $g_t=U_t(N-a_Nh)$.

For the interaction of $g_t$ between one extra site and a disjoint set, equation (7) there holds with
$$
 \begin{split}
 \|Q_t\|&\le F e^{-2\kappa t}
 +J\int_0^t e^{-\kappa s}D_{t-s}\,ds,\\
 F&=P^2K_*/\alpha,\\
 J&=4 b_*D\big[(1+\alpha^{-1})P^2+C_0\alpha^{-1}P^3/\kappa\big].
 \end{split}
$$
Indeed the interaction of $N$ vanishes on disjoint sets and the interaction of $a_Nh$ is bounded by $K/\alpha$. In equation (5) of the averaging argument one can use $d_+ I+b_*\mathcal A$ in place of the matrix with an unspecified constant, where $\mathcal A$ is undirected adjacency. Thus
$$
 e^{-rs}\|L_s\|\|P_s\|\le
 [(1+\alpha^{-1})P^2+C_0\alpha^{-1}P^3s]e^{-2\kappa s}.
$$
Use $\max(r,0)-r\le H$ here. Suppressed births or removals by the priority process have rate at most $2b_*\langle1_X,\mathcal A 1_B\rangle$ for extra and original sets $X,B$. Each costs at most $2D_{t-s}(1+|X|)$ before discounting. Since $s e^{-\kappa s}\le1/\kappa$, these are the displayed constants.

Put $c_0=(D+1)^{-k}$ and $c_*=a c_0$. Choose a target orbit. Each start can reach it in at most $k-1$ directed steps, so a set $A$ supplies at least $c_0|A|$ distinct target sites. For each path of length $j\le k-1$ require one specified arrow in each consecutive slot of length $1/(2k)$ in the first half-unit and no other incident arrows through $u$. The probability is at least $e^{-2kBu}(b_0/(2k))^j$. Protect all path sites until time $1/2$, its endpoint through $u$, and require each other path site to recover between $1/2$ and one. The product is at least $q$, so the isolation construction works with this common probability.

After subtracting the appropriate endpoint times the equation for $h$, the isolation error in each endpoint of the range is at most
$\delta P e^{-\kappa u}(\|Q_t\|+K_*D_t)/\alpha$ by the conditional domination and Cauchy–Schwarz of [the averaging argument](EXPONENTIAL.md) Section 3. The two gains sum to at least $\delta c_* D_t$. Thus
$$
 D_{t+u}\le (1-\delta c_*)D_t+
 \delta(2P/\alpha)e^{-\kappa u}
 \left(K_*D_t+F e^{-2\kappa t}
 +J\int_0^t e^{-\kappa s}D_{t-s}\,ds\right).
$$
In addition to the requirement in Section 2 choose $u$ so that
$$
 (2P/\alpha)e^{-\kappa u}(K_*+F+2J/\kappa)<c_*/2.
$$
Use that same $u$ to define $q,\gamma$. Take
$$
 \eta=\min(\kappa/2,\delta_* c_*/(2u)),\qquad A_0=e^{\eta u}/\alpha .
$$
Then $D_t\le A_0 e^{-\eta t}$ by induction over intervals of length $u$. The initial bound holds through time $u$, the integral of $e^{-(\kappa-\eta)s}$ costs at most $2/\kappa$, and $1-\delta c_*/2\le e^{-\eta u}$. Finally the logarithm is 1-Lipschitz on $[1,\infty)$. At times $n,2n$ the two normalized means divided by the same $h_x$ lie in the first interval, hence
$$
 \left|\frac1n\log\frac{m_x(2n)}{m_x(n)}-r\right|
 \le A_0 e^{-\eta n}/n . \tag{3}
$$

## 4. One ball, two times and bisection

Fix any root $x$. Take an integer $V$ strictly greater than
$$
 2H+2eB+\eta+\log(2/a),
$$
where $e$ is Euler's number. For positive integers $n$ and $R\ge Vn$, use $\widehat m_x(t)$ for the mean in the induced radius-$R$ ball. For $t=n,2n$ the omitted mean is at most
$$
 \sum_{j>R}\frac{(2Bn)^j}{j!}\le e^{2eBn-R}
$$
by counting ordered walks that exit, including those returning to an inside endpoint. For $|\lambda-c|\le\Delta$ this is at most $\frac12e^{-\eta n}m_x(t)$. With $\widehat r=n^{-1}\log(\widehat m_x(2n)/\widehat m_x(n))$ we have
$$
 |\widehat r-r|\le E_n,\qquad E_n=(A_0+2)e^{-\eta n}/n . \tag{4}
$$
Here $-\log(1-y)\le2y$ for $0\le y\le1/2$.

Take an integer $n_0$ large enough that for $n\ge n_0$,
$$
 \alpha^{-1}e^{-n\gamma\Delta/U}<a/8,\qquad
 (a/2)e^{n\gamma\Delta/U}>4/\alpha .
$$
For $n\ge n_0$ start with a bracket $[L,U]$ and test its midpoint $\lambda$. The following decisions in the stated order use only the rooted ball and the common constants.

1. Choose any one certified strict alternative among
$$
 \widehat m_x(n)<a/2,\qquad \widehat m_x(n)>1/\alpha,\qquad
 a/8<\widehat m_x(n)<4/\alpha.
$$
In the first case $\lambda<c$, in the second $\lambda>c$, by monotonicity and the bounds at $c$. In the third case $|\lambda-c|<\Delta$, by monotonicity and (2) at the relevant $c\pm\Delta$ whenever it belongs to $[L,U]$. If that endpoint is outside $[L,U]$ there is nothing to test on that side.
2. In the third case choose any one certified strict alternative among
$$
 \widehat r<-E_n,\qquad \widehat r>E_n,\qquad |\widehat r|<2E_n.
$$
The first two give $\lambda<c$ and $\lambda>c$ respectively by (4). The last gives $|\lambda-c|<3UE_n/\gamma$ by (2).
3. In a sign case keep the corresponding half of the bracket. Stop at width at most $8UE_n/\gamma$ or on the last alternative of step 2, where a bracket of that width suffices.

There are strict overlaps in both lists, so increasing the precision certifies some decision, including in an exact equality case. For effective inputs use rational common bounds with positive slack and evaluate the finite means by a matrix exponential, for example with a Poisson remainder. One can take $L,U$ rational from the start, and use a rational target width strictly between $7UE_n/\gamma$ and $8UE_n/\gamma$ in the stopping test and around a midpoint in the last alternative. Thus $O(n)$ trials suffice. No monotonicity of the ratio of the two means is assumed.

For $R\ge V n_0$ take $n=\lfloor R/V\rfloor$. Every decision can be shared by any two networks with the same ball. Thus (1) holds, for example with
$$
 \zeta=\eta/V,\qquad
 C=\max\{U e^{\eta n_0},\ 8U(A_0+2)e^\eta/\gamma\}.
$$
The first term handles smaller radii trivially. This proves the result.
