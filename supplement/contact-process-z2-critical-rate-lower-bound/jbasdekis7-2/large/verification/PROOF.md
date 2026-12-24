# Why a negative sum excludes a positive density

## Stationary cylinder probabilities

The contact process uses independent rate-one recovery marks and rate-$\lambda$ arrows on each oriented nearest-neighbor edge of $\mathbb Z^2$. It suffices to rule out positive density for the upper invariant law. In the graphical coupling, starting fully occupied further in the past can only decrease the configuration at time zero. The limit is stationary, invariant under translations and square symmetries, and dominates any invariant law. For fixed time $t$, the expected number of backward arrow chains of length $l$ from $s$ sites is at most $s(4\lambda t)^l/l!$. This gives finite dependence almost surely and justifies passing to the limit in the semigroup on cylinder functions. A nontrivial invariant law has a positive marginal somewhere by countability. The upper law would then have positive density $\rho$. Monotonicity under addition of arrows makes exclusion at the test rate sufficient for a lower bound on the critical rate.

The finite LP takes nonnegative masses of total one on configurations in $[-3,14]^2$, identifies marginals of congruent patterns, imposes zero expected generator on the local functions below, and maximizes the singleton probability. All terms are rational at the chosen rational rate. Assuming $\rho>0$, divide all probabilities by $\rho$ and write $f(A)=P(A\text{ hit})/\rho$. A hit means at least one occupied site. Then $f(\varnothing)=0$ and $1\le f(A)\le |A|$ for nonempty $A$. Stationarity of the event that $A$ is vacant gives
$$
0=\sum_{x\in A}[f(A-x)-f(A)]
+\lambda\sum_{x\in A,\ y\sim x,\ y\notin A}[f(A+y)-f(A)].
$$
Here $A-x$ and $A+y$ remove or adjoin one site. Each ordered boundary edge contributes separately.

The checker grows connected sets up to size 14, requiring the two coordinate spans to sum to at most 10 and $4|A|+6\operatorname{diam}_2(A)\le84$. It closes the family under deletion. Generated shapes fit $[0,10]^2$ after translation. Every one-site extension fits $[0,11]^2$, leaving three layers for the generator. For canonical codes, translate to a tight bounding box, use the shorter dimension as width, and minimize the row-major bit mask over the corresponding reflections and axis choices. The width is stored above bit 55. The largest rectangle area is 42. A code reconstructs the shape, and hash collisions are checked by comparing full codes.

## Exterior substitutions

For an exterior creation target $X$, choose $r$ disjoint nonempty hit groups $G_i$ inside it with at least one singleton. Put $W=X\setminus\bigcup_iG_i$. Let $E$ require all groups hit and $W$ vacant and set $H=P(E)/\rho$. Inclusion-exclusion gives
$$
f(X)=T(X)+(-1)^{r+1}H,\qquad
T(X)=\sum_{\varnothing\ne I\subseteq [r]}(-1)^{|I|+1}
f\left(X\setminus\bigcup_{i\in I}G_i\right).
$$
Each required term belongs to the internal family. For a chosen set $V$ of $n$ sites of $W$, let $H_w$ be the corresponding normalized probability leaving $w$ unrestricted. It has the analogous expansion on $X-w$. Write $J_w$ for that event with $w$ occupied, so $P(J_w)/\rho=H_w-H$.

The default pair is the first most distant pair among sites with legal singleton deletions, ordered by position. If there is only one such site, take it as the first singleton and take the complement of the largest admissible prefix of its nearest sites as the second group. A prefix starts at the singleton, and ties use position order. Listed choices override these defaults. The program then uses the legal singleton relaxations outside the groups. A one-group column may instead use the second deletion of its base pair when this is another singleton yielding a distinct shape. This last case uses the elementary coefficient $1/(2+\lambda d(W))$ from the entry and exit rates of $E$.

## Vacancy comparison

Let $d$ count the edges out of $W$. From edges leading outside $X$, select $m$ distinct edges. The code takes the number of available such edges minus the number of edges internal to individual groups, truncated at zero. This is a valid lower estimate and equals the degree expression used by the solver, by $d(G_i)=4|G_i|-2e(G_i)$ where $e(G_i)$ counts internal edges.

Let $D$ count selected edges with vacant outside endpoints, counting common endpoints with multiplicity. On $E$, the total exit rate is at most $q_0(D)=r+\lambda(d-D)$. Each hit group has at most one pivotal recovery. The selected vacant endpoints each have an activation rate at most $3\lambda$ since at least one neighbor is in $W$. Write
$$
Q_a h(j)=(m-j)[h(j+1)-h(j)]+a\lambda j[h(j-1)-h(j)]
$$
on $0\le j\le m$, omitting zero terms at endpoints. The checker solves $(q_0-Q_3)u=1$ and verifies that $u$ is nonnegative, increasing and discretely convex. When an outside endpoint shared by $b$ selected edges recovers, $u(j+b)-u(j)\ge b[u(j+1)-u(j)]$. Activation gives the analogous lower bound $b[u(j-1)-u(j)]$, which is nonpositive. Multiplying this latter bound by the upper rate is safe. Thus
$$
L(1_E u(D))\ge-1\quad\text{on }E.
$$
Off $E$ the generator is nonnegative. Each $J_w$ enters $E$ via a recovery at rate one without changing $D$. Thus $H\ge \sum_{w\in W} E[1_{J_w}u(D)]/\rho$. The one-stage option uses $u(0)$ as a uniform lower bound on $u(D)$ and obtains $H\ge u(0)\sum_{w\in V}H_w/(1+n u(0))$.

## Optional joint-vacancy correction

This step is restricted to two singleton hit groups. All $m$ edges from $W$ to the exterior of $X$ are then counted. If $m=0$, set $\beta=1$ and skip it. Otherwise put $\delta=u(1)-u(0)$. At an exterior source $z$, write $\ell$ for its number of neighbors in $W$ and $g_z$ for its number of neighbors among the two hits. Here $\ell\ge1$ and $g_z\le2$. The activation bound $3\lambda$ used in $Q_3$ can be decreased by $\lambda$ for each of the other $\ell-1$ neighbors in $W$, and for each vacant exterior neighbor. Since each backward increment of $u$ has magnitude at least $\delta$, each such rate saving improves the generator bound on $E$ by at least $\lambda\ell\delta$ whenever $z$ is vacant.

Let $H_z$ denote the normalized mass of $E$ with $z$ vacant. The new vacant region has at most $d+2$ boundary edges, and a recovery at $z$ enters at normalized rate $H-H_z$. Hence $H_z\ge b_0 H$, where $b_0=1/(3+\lambda(d+2))$. For any exterior neighbor $z'$ of $z$ the same argument gives $H_{z'}\ge b_1 H$ with $b_1=1/(3+\lambda(d+4))$. Adding both sites gives at most $d+4$ outgoing edges because $z$ touches $W$ and $z'$ touches $z$. The two recoveries therefore yield a joint vacancy mass of at least
$$
b_2 H=\frac{b_0+b_1}{4+\lambda(d+4)}H.
$$

In units of $\lambda\delta H$, the gain from $z$ is at least
$$
\ell[(\ell-1)b_0+(4-\ell-g_z)b_2]\ge(3\ell-g_z)b_2.
$$
Indeed $b_0\ge2b_2$, and when $\ell\ge2$ one has $g_z\le\ell$. Summing gives $\sum_z\ell=m$ and $\sum_z g_z\le 8-(d-m)$ because $d-m$ edges from the two hits already lead to $W$. Consequently the strengthened stationary inequality uses
$$
\beta=1-\lambda\delta b_2\max(0,2m+d-8).
$$
The Python code computes $\delta$ directly from the reconstructed vector and checks $0<\beta\le1$. All other columns, or all columns when the option is disabled, use $\beta=1$.

## Second comparison and direct arrows

On $J_w$ the exit rate is bounded by $q_1(D)=r+1+\lambda(d+4-D)$. Removing $w$ from the vacant region discards some incoming edges and adds at most four arrows from $w$. The selected endpoints can now activate at rate at most $4\lambda$. Write $K=q_1-Q_4$. Let $Kg=1$, $Kh=u$, $c=h(0)/g(0)$ and $v=h-cg$. The checker verifies the required nonnegativity, monotonicity and convexity of $g,v$, as well as $v(0)=0$ and $0<g(0)\le1$. Applying the same generator argument to $1_{J_w}v(D)$ gives $E[1_{J_w}u(D)]/\rho\ge c P(J_w)/\rho$.

Put $R=\sum_{w\in W}P(J_w)/\rho$, and let $R_*$ be the contribution from $W\setminus V$. Let $B$ be the normalized incoming flux into $E$ from the direct arrows described below, and $B_*$ the normalized exit flux from $E$ caused by activation of a site in $W\setminus V$. Applying the generator bound for $g$ to these latter $J_w$ gives $R_*\ge bB_*$ with $b=g(0)$. The same bound holds with $b=0$. With $a=r+4\lambda n$ and $e=u(0)$,
$$
\beta H\ge cR+eB,\qquad R+B\le aH+B_*,
\qquad R=\sum_{w\in V}H_w-nH+R_*.
$$
The middle inequality uses equality of stationary entry and exit flux. All these inequalities hold with the normalization by $\rho$.

For two singleton groups $x,y$ and chosen parent levels the checker collects arrows $z\to x$ from outside $X$ for which $X-x+z$ belongs to the family, and likewise for $z\to y$. The normalized probability of $W$ vacant and $z,y$ occupied, leaving $x$ unrestricted, is
$$
Z_z=f(W+z)+f(W+y)-f(W)-f(W+y+z).
$$
Its contribution with $x$ already occupied is at most $H$. Thus for $t$ selected arrows and the sum $Z$ of the associated probabilities, $B\ge\lambda(Z-tH)$. The arrows are counted separately and are disjoint as transitions from the recoveries used in $R$.

Combining these bounds and writing $\alpha=(1-b)e+cb$ gives
$$
H\ge \frac{c\sum_{w\in V}H_w+\alpha\lambda Z}
{\beta(1-b)+cn+cba+\alpha\lambda t}.
$$
Use $b=g(0)$ when $\beta>ca$, and zero otherwise. The formula with $t=0$ has recovery coefficient $1/[n+\beta/c-g(0)(\beta/c-a)_+]$. The two coefficients are rounded down separately in units of $2^{-18}$. Every probability they multiply is nonnegative.

## Exact arithmetic and sign charge

Python solves each tridiagonal equation from index zero toward the terminal row. For the integer-scaled equation $D_j u_j-a_j u_{j+1}-b_j u_{j-1}=q h_j$, put $P_j=\prod_{i<j}a_i$ and $P_j u_j=c_j u_0-e_j$. Then
$$
c_{j+1}=D_jc_j-b_j a_{j-1}c_{j-1},\qquad
e_{j+1}=D_je_j-b_j a_{j-1}e_{j-1}+qP_jh_j.
$$
Start with $c_0=1,e_0=0$ and omit the previous terms at zero. Since $a_m=0$, the terminal equation gives $u_0=e_{m+1}/c_{m+1}$. The checker recovers the whole vector and verifies the equations directly with integers.

Combine the stationary rows with signed numerators $h_A$ and aggregate birth terms by target to obtain $z_X$ before the rate factor. The residual coefficient after substituting $T(X)$ is $(-1)^{r+1}z_X$. When it is nonpositive the lower estimate on $H$ gives an upper bound. A positive residual coefficient incurs a charge equal to its magnitude because $H\le1$. For pairs, subtracting the nonnegative lower estimate leaves a residual in $[0,H]$, so the same charge is valid in either sign.

Two singleton hits permit a smaller charge. The singleton equation gives $f(\{x,y\})=1+1/(4\lambda)$ for neighbors. For distinct non-neighbors every extension in the pair equation contains a neighboring pair. Consequently
$$
2(f(A)-1)\ge8\lambda\big(1+1/(4\lambda)-f(A)\big).
$$
All distinct pairs therefore satisfy $f(A)\ge1+q/(q+4p)$. Their joint occupation probability divided by $\rho$ is $2-f(A)\le4p/(q+4p)$. Sum the unfavorable charges with at least two singleton groups and subtract the floor of $q/(q+4p)$ times this sum. This yields the final charge $C$.

With $S=2^{18}$ the checker scales recovery terms by $Sq$, births by $Sp$, and corrections by $p$ times the floored weights. Write $t_A$ for the resulting signed coefficients. The upper estimate is
$$
U=Sp C+\sum_{A\ne\varnothing}\max(t_A,|A|t_A).
$$
Positive density implies $0\le U$ because $1\le f(A)\le |A|$. A strictly negative integer $U$ therefore proves the claimed lower bound.

The checker requires $\sum_A |h_A|\le2^{57}$ and $0<p<q<2^{31}$. Thus aggregate birth weights fit in signed 64 bits since $56\cdot2^{57}<2^{63}$. All signed objective sums, including partial sums, are bounded in absolute value by
$$
2^{57}2^{31}2^{18}\,[28+56(2+15+14\cdot16+8\cdot4)]\,14<2^{125}.
$$
This covers 28 recovery contributions per row, the birth diagonal and charge, up to 15 deletion terms per exterior column, 14 relaxations with 16 terms each, and eight direct arrows with four terms each. The last factor bounds the final cardinality multiplier. The C++ accumulator uses signed 128-bit integers. Python uses arbitrary-precision integers and exact fractions.
