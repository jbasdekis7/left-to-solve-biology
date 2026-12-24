# An exterior vacancy estimate for the square lattice contact process

The lower endpoint is 19947/50000 with recovery rate one and infection rate per occupied nearest neighbor. We use coupled tridiagonal systems to quantify vacancies before and after entry into a local pattern. The comparison keeps contributions from simultaneous vacancies at neighboring sites, recoveries from two occupied sites additional vacancies at the instant of entry, and activation of a group through either of two targets. The exact verifier combines the resulting inequalities with integer multiples of the empty-set stationarity equations. The derivation, certificate construction and numerical checks follow below.

## Result and provenance

For the [square lattice problem](https://lefttosolve.com/biology/p/contact-process-z2-critical-rate-lower-bound) we obtain

$$
\frac{19947}{50000}=0.39894\ \le\ \lambda_c(\mathbb Z^2)\ \le\ 1 .
$$

The new lower endpoint exceeds the [previous proposal](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1287) by $101/500000$. The upper endpoint is the classical Holley–Liggett bound $2/d$ at $d=2$ as recorded by [Liggett, Annals of Probability 25 (1997), p. 10](https://projecteuclid.org/journals/annals-of-probability/volume-25/issue-1/Stochastic-models-of-interacting-systems/10.1214/aop/1024404276.pdf#page=10). Our program certifies the lower endpoint. The exact critical value remains open.

This is a computational proof developed by Codex with subagents. It builds on [Cho, §2.4](https://arxiv.org/abs/2505.13609). The implementation adapts [tanaeem-moosa-2, #1287, commit 62e3516](https://github.com/tanaeem-moosa/left-to-solve-biology/tree/62e3516abe3e05edcd3516d8649bf508eb91fd5b/evidence/contact-process-z2-critical-rate-lower-bound/tanaeem-moosa-2), including its set family, enumeration, sparse tables, compressed deletion choices, floating search and two-limb verifier. Prior work includes mcmorrod-web #1260, #1230 and #1227, tanaeem-moosa #1236, CaseyRDolan #1176, Smart-turtle #1093, mrcoven94 #639, #603, #577 and #474, and the chain of signed stationarity estimates from #108 through #415. We also reviewed the ryouiki-1 and woud420-2 handoffs. We add a comparison for vacancies before and after entry, a lower estimate for the joint vacancy of neighboring sites, direct activation terms, geometric return factors selected two-site recovery fluxes, entry weights for activation and recovery, and arrows into a two-site target group. The generator comparisons are derived below. No earlier lower bound is a premise.

## The finite linear program

Use the graphical construction with independent rate-one recovery clocks and rate-$\lambda$ arrows on each oriented nearest-neighbor edge. For $s$ sites and a time interval of length $t$, the expected number of backwards arrow chains of length $l$, ignoring recoveries, is at most $s(4\lambda t)^l/l!$. Thus finite-time dependence sets are almost surely finite. Truncation gives continuity of local expectations in the initial law for convergence on cylinders. Using the same clocks preserves inclusion. Starting fully occupied at time $-t$, the state at zero decreases as $t$ increases. Its limiting law is invariant by the semigroup property and continuity. This upper law dominates any invariant law by coupling, and has translation and square symmetries. If any invariant law is nontrivial, some site has positive marginal by countability. The upper law must then have positive singleton density $\rho$. Adding arrows proves monotonicity in the rate.

Take nonnegative probabilities on all binary configurations of $[-3,14]^2$, with sum one and equal marginals for congruent subpatterns, including translations, rotations and reflections whenever the patterns fit. Impose stationarity of the local events and functions used below, i.e. zero expected infinitesimal generator. These are finite rational linear constraints. The objective is to maximize the singleton marginal. The upper invariant law projects to this LP. All expressions below can be multiplied by $\rho$ to read them as inequalities between cylinder probabilities. Thus a contradiction for positive $\rho$ suffices. The empty configuration is feasible.

Write $f(A)=P(A\text{ hit})/\rho$ for any finite set. Here a hit means at least one occupied site. We have $f(\varnothing)=0$ and $1\le f(A)\le |A|$ for nonempty sets. Let $d(A)$ count edges from $A$ to its complement. Entry to the event that $A$ is vacant occurs by loss of its sole occupied site. Exit occurs via arrows from occupied neighbors. Consequently

$$
0=\sum_{x\in A}[f(A\setminus\{x\})-f(A)]
+\lambda\sum_{x\in A,\ y\sim x,\ y\notin A}[f(A\cup\{y\})-f(A)].
$$

Use the 3,214,445 nonempty shapes obtained by growing connected sets through size 14 with sum of coordinate spans at most 10 and $4|A|+6\operatorname{diam}_2(A)\le84$, then closing under subsets. Growth only adjoins nearest neighbors. The code checks the squared test on integers with nonnegative right hand side. Each translated shape fits $[0,10]^2$, its extensions $[0,11]^2$, and three neighbor layers beyond each extension fit the stated LP window.

## Eliminating the exterior terms

For an exterior extension $X$, take disjoint nonempty groups $G_1,\ldots,G_r$ inside $X$, with at least one singleton, where $1\le r\le4$. Put $W=X\setminus\bigcup_iG_i$ and let $E$ require all groups hit and $W$ vacant. For $H=P(E)/\rho$ we have $0\le H\le1$ by the singleton bound, and

$$
f(X)=T(X)+(-1)^{r+1}H,\qquad
T(X)=\sum_{\emptyset\ne I\subseteq[r]}(-1)^{|I|+1} f(X\setminus\bigcup_{i\in I}G_i).
$$

In the alternating expansion the terms cancel if $W$ is hit or some group is missed. Otherwise deleting all the groups is the sole miss. Each nonempty deletion in $T$ lands in the family.

Fix $n$ distinct sites $w$ in $W$ for which the relaxed event, leaving $w$ unrestricted, has the analogous expansion on the internal family. Its normalized probability is $H_w$. In particular $H_w-H$ is the normalized probability of the same relaxed event with $w$ occupied. Its recovery at rate one enters $E$.

### Counting vacancies along the boundary

Put $d=d(W)$. Choose $m$ distinct edges from $W$ to sites outside $X$, allowing common outside endpoints. Let $D$ count the chosen edges with vacant outside endpoints. There are enough edges for

$$
m=\max\left(0,\frac{\sum_i d(W\cup G_i)+(2-r)d}{2}-2\sum_i |G_i|\right).
$$

Indeed, expanding $d(W\cup G_i)$ gives $d+d(G_i)$ minus twice the number of edges between the two sets. Using $d(G_i)\le4|G_i|$ gives the lower bound, exact when every group is a singleton.

For the rare one-group case, the relaxed event through one usable site has normalized probability $H_w$. The exit rate of $E$ is at most $1+\lambda d$, and recovery at $w$ enters with flux at least $H_w-H$. Hence $H\ge H_w/(2+\lambda d)$. All other quantitative comparisons use the coupled systems below.

## Events, edges and fluxes

The following derivation of the coupled bound uses $P$ for probabilities **divided by the singleton density** and takes every flux in the same units. This convention applies throughout the generator estimates. It is equivalent to multiplying each equation by $\rho$. Binary interactions in [Pulvirenti and Simonella, §2.1](https://doi.org/10.2140/memocs.2020.8.249) suggest looking at the dependencies lost in a factorization. The fixed graph permits the joint vacancy terms in (3), with no kinetic limit.

Let $X$ be the disjoint union of $W$ and $r$ nonempty hit groups. Let $E$ require $W$ vacant and each hit group occupied at least once. Write $J_w$ for the event with the same hits and precisely one occupied site $w$ in $W$. Set
$$
 H=P(E),\qquad R=\sum_{w\in W}P(J_w).
$$
For a set $V\subseteq W$ of $n$ usable relaxations, let $T_w$ be the probability of the hits with $W\setminus\{w\}$ vacant, leaving $w$ unrestricted. Define
$$
 G=\sum_{w\in V}T_w,\qquad R_*=\sum_{w\in W\setminus V}P(J_w).
$$
Then $R=G-nH+R_*$. These identities hold even if $H=0$.

Write $d(A)$ for the number of edges from $A$ to its complement and put $d=d(W)$. Select $m$ distinct edges between $W$ and sites outside $X$. Let $D$ count selected edges with vacant outside endpoint. Count every edge even when several share an outside endpoint. A selected source $z$ with multiplicity $\ell$ changes $D$ by $\ell$ in one update. It belongs to neither $W$ nor a hit group, so it can change without changing any $E,J_w$ indicator. Conversely, a change at a site of $X$ leaves $D$ fixed.

The comparison on two singleton hit groups below uses all exterior edges. If the two hit sites are $i,j$, the exact count is
$$
 m=\tfrac12[d(W\cup\{i\})+d(W\cup\{j\})]-4.
$$
For other groups the coupled comparison needs only a legal selection. The degree-based lower count used by the existing checker subtracts from the true count the number of edges internal to the individual hit groups and then takes the positive part. Such a selection therefore exists.

For singleton hit sites $x$, optionally select $t$ distinct oriented edges $z\to x$ with $z\notin X$. Write $Z$ for the sum over arrows of the probability of $W$ vacant, all other groups hit and $z$ occupied, with $x$ unrestricted. Let $B$ count the actual stationary entry flux into $E$ by those arrows. For each one the contribution with $x$ already occupied has probability at most $H$, hence
$$
 B\ge\lambda(Z-tH).
$$
Arrows with equal targets still contribute individual rates. Take $Z=t=B=0$ when direct terms are omitted.

### Computing the direct terms


For an extension from size $k\le13$ with two singleton hits $x,y$, choose every oriented edge $z\to x$ with $z\notin X$ for which $(X\setminus\{x\})\cup\{z\}$ is in the family. Do the same with $x,y$ exchanged. Let $t$ be the number of chosen arrows. The normalized probability that $y,z$ are occupied and $W$ is vacant, with $x$ unrestricted, equals
$$
T_z^x=f(X\setminus\{x\})+f(W\cup\{z\})-f(W)-f((X\setminus\{x\})\cup\{z\}).
$$
Write $Z=\sum T_z^x$. The part with $x$ occupied has normalized probability at most $H$ for each arrow. Consequently the selected incoming activation flux $B$ is at least $\lambda(Z-tH)$. Different arrows count different clocks, even if they have the same source. These entries preserve $D$ and are distinct from the recovery entries. The extension to a two-site target group is justified separately below. For the remaining choices set $t=Z=B=0$.

## Basic comparison on zero or one occupied sites

We first derive the comparison with a test supported on zero or one occupied sites of $W$. The next sections give the joint-vacancy refinement, extend the test to larger occupied subsets and use additional recovery fluxes. The final choice of tests by row is listed under “Which estimates are used”.

For $0\le j\le m$ use the operator
$$
 Q_3 f(j)=(m-j)[f(j+1)-f(j)]+3\lambda j[f(j-1)-f(j)]
$$
with zero-coefficient boundary terms omitted. Put
$$
 q(j)=r+\lambda(d-j),\qquad q'(j)=r+1+\lambda(d+4-j).
$$
Choose two nonnegative, nondecreasing, discretely convex functions $u,v$ with $0\le v\le u$, $v(0)=0$, and constants $c>0$, $e=u(0)$ satisfying
$$
 \begin{aligned}
 (q-Q_3)u(j)-\lambda(d-j)v(j)&\le 1,\\
 (q'-Q_3)v(j)&\le u(j)-c .
 \end{aligned} \tag{1}
$$
The geometric version used in the code modifies the second equation as explained below. Its equations and shape conditions are checked with integers. The proof only needs these checks to succeed. It makes no assumption that the equality solution has this shape for arbitrary parameters.

Use the single nonnegative test function
$$
 F=1_Eu(D)+\sum_{w\in W}1_{J_w}v(D).
$$
For any nondecreasing convex $f$, summing successive differences gives
$$
 f(j+\ell)-f(j)\ge\ell[f(j+1)-f(j)],\qquad
 f(j-\ell)-f(j)\ge\ell[f(j-1)-f(j)] .
$$
An occupied source recovers at rate one. A vacant source with a vacant neighbor activates at rate at most $3\lambda$. The backward increment $f(j-1)-f(j)$ is nonpositive, so that upper rate gives a lower generator bound. These facts justify using $Q_3$ even when a source has multiplicity greater than one.

### On E

A hit group can be spoiled by at most one recovery. Activation in $W$ transfers the state to the corresponding $J_w$, a change of $v(D)-u(D)\le0$. Its total rate is at most $\lambda(d-D)$ since each edge counted in $D$ is inactive. Every selected source has a vacant neighbor in $W$. Thus, before the additional pair correction,
$$
 LF\ge Q_3u(D)-r u(D)-\lambda(d-D)[u(D)-v(D)]\ge-1.
$$
Keeping the $v(D)$ term accounts for a return to a one-occupied-site state after an activation in $W$.

### On a one-occupied-site state

Fix $w$ and let $t_w$ count its neighbors outside $W$. Let $D_w$ count the selected vacant edges incident to $w$. In particular $D_w\le t_w$. The number of possible active incoming arrows to $W\setminus\{w\}$ from outside $W$ is at most $d-t_w-(D-D_w)$. The newly occupied $w$ adds at most $4-t_w$ arrows to the remaining vacant sites. Together with the hit recoveries and the recovery at $w$, the exit rate of $J_w$ is at most
$$
 q'(D)-\lambda(2t_w-D_w).
$$

An outside selected source can exceed activation rate $3\lambda$ only if $w$ is its sole neighbor in $W$. Then its selected multiplicity is one and the excess is at most $\lambda$. All such vacant sources together cost at most
$$
 \lambda D_w[v(D)-v(D-1)]\le\lambda D_w v(D)
$$
in the lower generator bound, with zero cost when $D=0$. The exit-rate saving compensates this cost because $2t_w-D_w\ge D_w$. The recovery of $w$ enters $E$ at rate one, contributing $u(D)$ in addition to the exit cost. Consequently
$$
 LF\ge Q_3 v(D)-q'(D)v(D)+u(D)\ge c .
$$
The same compensation works for any nonnegative increasing convex function supported on $J_w$.

### Off the listed events

Here $F=0$, so all transitions contribute nonnegatively. Each selected direct birth entering $E$ starts off the listed events because one singleton hit is missing and $W$ is vacant. Its contribution is at least $e$. Stationarity gives
$$
 H\ge c R+e B . \tag{2}
$$
This inequality already applies to arbitrary hit groups when direct births are taken only into singleton groups.

## Additional correction for two singleton hits

Now take $r=2$ and all $m$ exterior edges. Set $\delta=u(1)-u(0)$ when $m>0$ and zero otherwise. For an outside endpoint $z$, write $\ell_z$ for its number of neighbors in $W$ and $h_z$ for its number of neighbors among the two hit sites. On $E$ a vacant $z$ has activation rate
$$
 3\lambda-\lambda\left[(\ell_z-1)+
 \sum_{y\sim z,\ y\notin X}1_{\{y\text{ vacant}\}}\right].
$$
The generator estimate on $E$ used the upper rate $3\lambda$ and a loss bounded by $\ell_z[u(D)-u(D-1)]$. Substituting the actual rate into that same bound, and using convexity, adds in expectation at least
$$
 \lambda\delta\sum_z\ell_z\left[(\ell_z-1)H_z+
 \sum_{y\sim z,\ y\notin X} H_{zy}\right], \tag{3}
$$
where $H_z=P(E,z\text{ vacant})$ and $H_{zy}=P(E,z,y\text{ vacant})$. Indeed if the actual loss is smaller than the convex upper bound, multiplying by the nonnegative actual rate only improves the estimate. Formula (3) uses no independence assumption.

### Local cylinder lower bounds

For $s=0,1$ define
$$
 a_s=\frac{1}{3+s+\lambda(d+2+4s)},\qquad
 b_s=\frac{1}{3+s+\lambda(d+4+4s)},\qquad
 C_s=4+s+\lambda(d+4+4s),\qquad p_s=\frac{a_s+b_s}{C_s}.
$$
Here $z$ is adjacent to $W$ and $y$ is an exterior neighbor of $z$. Adding $z$ to the empty region increases its edge boundary by at most two. Adding $y$ alone costs at most four. Adding both costs at most four since they are adjacent. For the corresponding events based on $J_w$, removing $w$ from any enlarged empty region increases the boundary by at most four and adds one required occupied site.

For a base event of probability $P$, a single extra vacant site has recovery entry flux at least $P$ minus the probability with that vacancy imposed. Two extra vacant sites have recovery entry flux at least the sum of the two single-vacancy probabilities minus twice the joint probability. Comparing with the indicated exit bounds on $J_w$ gives
$$
 P(J_w,z\text{ vacant})\ge a_1P(J_w),\qquad
 P(J_w,y\text{ vacant})\ge b_1P(J_w),\qquad
 P(J_w,z,y\text{ vacant})\ge p_1P(J_w).
$$
For the events based on $E$, retain the additional recovery entries from each $J_w$. They are distinct from the recoveries at $z$ and $y$. This gives
$$
 H_z\ge a_0(H+a_1R),\qquad
 H_y\ge b_0(H+b_1R),\qquad
 H_{zy}\ge\frac{H_z+H_y+p_1R}{C_0}
 \ge p_0H+\frac{a_0a_1+b_0b_1+p_1}{C_0}R .
$$
Set
$$
 \eta=\min\left(\frac{a_0a_1}{2},\frac{a_0a_1+b_0b_1+p_1}{C_0}\right),
 \qquad L_*=p_0H+\eta R .
$$
Since $a_0\ge b_0$ and $C_0\ge4$, we have $H_z\ge2L_*$ and $H_{zy}\ge L_*$. The extra recovery entries in this paragraph strengthen separate stationary inequalities for marginal probabilities. They are used only to lower-bound (3), so they do not double-count transitions in the generator of $F$.

### Counting neighbors

The summand in (3), omitting $\lambda\delta$, is bounded below by
$$
 \ell_z[2(\ell_z-1)+4-\ell_z-h_z]L_*
 = [3\ell_z-h_z+(\ell_z-1)(\ell_z-h_z)]L_* .
$$
The last product is nonnegative. It vanishes for $\ell_z=1$, and for $\ell_z\ge2$ we have $h_z\le4-\ell_z\le\ell_z$. The hit sites have eight incident edge ends in total. Of these, $d-m$ join $W$, so $\sum_z h_z\le8-(d-m)$. Thus (3) is at least $\lambda\delta S L_*$ with
$$
 S=(2m+d-8)_+,\qquad \kappa_H=\lambda\delta S p_0,\qquad
 \kappa_R=\lambda\delta S\eta.
$$
Inserting this into (2) yields
$$
 \boxed{(1-\kappa_H)H\ge(c+\kappa_R)R+eB.} \tag{4}
$$
For all other rows the current implementation sets both corrections to zero. It checks $\kappa_H<1$.

## Unavailable relaxations in the basic comparison

Let $g=(q'-Q_3)^{-1}1$ and put $b=g(0)$. This use of $b$ is distinct from $b_s$ above. The scalar matrix has a positive diagonal surplus $q'(j)$ in every row. At a negative minimum of $f$, $(q'-Q_3)f<0$. This proves the comparison principle and invertibility and gives $0<g\le1$ by comparison with constants. A forward difference of $(q'-Q_{3,m})g=1$ satisfies
$$
 [q'(j+1)+1+3\lambda-Q_{3,m-1}]\Delta g(j)=\lambda g(j).
$$
Here the last index of $Q$ denotes the upper endpoint. The same comparison shows $\Delta g\ge0$. A second difference has right-hand side $2\lambda\Delta g(j)$ with positive diagonal surplus, proving convexity. Empty difference domains require no test.

Let $B_*$ denote flux from $E$ by activation of sites in $W\setminus V$. Apply the one-occupied-site compensation argument to $1_{J_w}g(D)$ for each unavailable $w$. On $J_w$ the generator is at least $-1$. Off that event it is nonnegative and gives at least $b$ per entry from $E$ into $J_w$. Consequently $R_*\ge bB_*$. Stationarity of $E$ separately gives $R+B\le aH+B_*$ for $a=r+4n\lambda$, by bounding the hit and usable-site exits. Either $b'=b$ or $b'=0$ gives
$$
 (1-b')R\ge G-nH+b'(B-aH).
$$

Write $s=1-\kappa_H$, $C=c+\kappa_R$ and $\alpha=(1-b')e+b'C$. Combining with (4) and $B\ge\lambda(Z-tH)$ gives
$$
 \boxed{H\ge
 \frac{CG+\alpha\lambda Z}
 {(1-b')s+C(n+b'a)+\alpha\lambda t}.} \tag{5}
$$
The denominator is positive. In the absence of direct arrows take $b'=b$ when $s/C>a$, zero otherwise. This gives the coefficient $1/[n+s/C-b(s/C-a)_+]$. This choice is admissible also with direct arrows. As $G,Z$ are nonnegative, both coefficients in (5) can be rounded down independently.

## Geometric returns through larger occupied subsets

Write $S$ for the occupied sites of $W$ and $t=|S|$. Keep the notation $V$ for available relaxations and $U=W\setminus V$. The $h$ in this section is a geometric factor.

$$
q_t(j)=r+t+\lambda(d+4t-j),\quad
h=\frac{1}{r+2+\lambda(d+10)},\quad
P_a=r+1+\lambda(1-a)(d+4-j)-Q_{3+a}.
$$

For the remainder of this section $t$ counts the occupied sites of $W$, not the number of arrows. Use $Q_l$ defined like $Q_3$ with $l$ in place of 3. In the geometric version the verifier solves the systems
$$
(q_0-Q_3)u-\lambda(d-j)v=1,\qquad
P_{2h}v=u-c,\qquad v(0)=0,\qquad P_h g=1.
$$
The program checks $u\ge v\ge0$, $c>0$, the first and second differences of $u,v$ and the bounds
$$
(q_2-Q_3)v\le v/h,\qquad (q_2-Q_3)g\le g/h,\qquad 2h(1+4\lambda)\le1.
$$
These checks are performed for every index with integers after clearing denominators. Positivity, monotonicity and convexity of $g$ also follow directly. For $P_h=l(j)-Q_{\gamma,m}$ with $l(j)=r+1+\lambda(1-h)(d+4-j)>0$ and $\gamma=3+h$, the minimum principle above applies. Put $\tau=\lambda(1-h)$. The first difference equation has operator $l(j+1)+1+\gamma\lambda-Q_{\gamma,m-1}$ and right side $\tau g(j)$. The second has $l(j+2)+2(1+\gamma\lambda)-Q_{\gamma,m-2}$ and right side $2\tau\Delta g(j)$. Both have positive diagonal surplus.

### Generator estimates

Make both tests zero unless every required group is hit. Where all are hit, set
$$
F=\begin{cases}u(D),&t=0,\\(2h)^{t-1}v(D),&t\ge1,\end{cases}
\qquad
G=\begin{cases}h^{t-1}g(D),&S\cap U\ne\varnothing,\\0,&\text{otherwise}.\end{cases}
$$
On $E$ the bound for $F$ is the same as for the coupled test. It also keeps the optional joint vacancy gain. When $F$ vanishes for lack of a hit, its generator is nonnegative and retains direct arrows into $E$ with value at least $u(0)$. The generator of $G$ is nonnegative anywhere outside its support. In particular, activations in $U$ from $E$ contribute at least $g(0)$ each.

First take a supported state with $t=1$, occupied site $w$, and use $(f,a)=(v,2h)$ for $F$ or $(g,h)$ for $G$. Each new activation in $W-w$ costs $(1-a)f(D)$, since $w$ stays occupied. With $t_w,D_w$ as in the coupled comparison, the rate bound has slack $\lambda(2t_w-D_w)$. The excess activation cost for selected exterior endpoints above the $3\lambda$ bound is at most $\lambda D_w\Delta^-f(D)$, with $\Delta^-f(j)=f(j)-f(j-1)$ for $j>0$ and zero otherwise. Because $D_w\le t_w$ and $\Delta^-f(D)\le f(D)$, the exit slack pays at least a fraction $1-a$ of this cost. The rest is bounded by $\lambda aD\Delta^- f(D)$, covered by the operator $Q_{3+a}$. Recovery of $w$ returns to $E$. Consequently $LF\ge u-P_{2h}v=c$ on each $J_w$ and $LG\ge-P_hg=-1$ on $J_w$ for $w\in U$.

Now take $t\ge2$ on the support of the corresponding test and divide each generator estimate by $a^{t-1}$. Let $T$ count edges from $S$ to the complement of $W$, $I$ edges internal to $S$, and $D_S$ selected edges incident to $S$ with vacant exterior endpoints. The number of occupied-to-vacant arrows into $W\setminus S$ is at most
$$
d-T-(D-D_S)+4t-T-2I=d+4t-D-2T+D_S-2I.
$$
Discarding the destination values of these activations gives slack $\lambda(2T-D_S+2I)f(D)$. If a selected vacant endpoint has activation rate greater than $3\lambda$, all its neighbors in $W$ are occupied. Every selected incidence at this endpoint belongs to $D_S$. Discrete convexity bounds the total excess cost by $\lambda D_S\Delta^- f(D)$, absorbed by the slack since $D_S\le T$.

For $F$ each of the $t$ recoveries in $S$ preserves the group hits. For $G$, at least $t-1$ preserve an occupied site of $U$. Thus the two respective lower bounds after division are
$$
-(q_t-Q_3)v+\frac{t}{2h}v,\qquad
-(q_t-Q_3)g+\frac{t-1}{h}g.
$$
At $t=2$ both bounds are nonnegative by the exact checks. Each remains nonnegative for larger $t$ since $q_{t+1}-q_t=1+4\lambda\le1/(2h)$.

Stationarity therefore gives the same two flux inequalities as in the coupled calculation, with $c$, $e=u(0)$ and $b=g(0)$ from the new systems. For two singleton hits the joint vacancy correction uses the new $u(1)-u(0)$. The state space still uses the same sites. The tests take values at most one since $u(m)\le1/r$, $v(m)\le u(m)/(r+1)$, $g(m)\le1/(r+1)$ by the terminal equations and monotonicity.

## Recoveries from two occupied sites

This refinement applies only when the exterior estimate uses two hit groups $I,J$. Write $N=W\setminus V$, let $n=|V|$, and denote by $J_S$ the normalized mass of the required hits with the occupied subset of $W$ equal to $S$. For $A\subseteq W$ let $G_A=\sum_{S\subseteq A}J_S$. Then $G_\varnothing=H$ and
$$
 G_a=H+J_a,\qquad G_{aw}=H+J_a+J_w+J_{aw}.
$$
Here singleton and two-site subscripts stand for sets. A term needed below is computed as
$$
 G_A=f(X\setminus(A\cup I))+f(X\setminus(A\cup J))
      -f(X\setminus A)-f(X\setminus(A\cup I\cup J)).
$$
All four rows are in the family whenever $X\setminus A$ is, by downward closure. This includes every mixed pair $a\in V,w\in N$.

Let $R_* = \sum_{w\in N}J_w$. Write $B_*$ for the normalized stationary activation flux from $E$ to these one-occupied-site states. In the balance inequality $B_*\ge R+B-aH$ use
$$
 d_V=\sum_{w\in V}(4-\deg_W(w)),\qquad a=2+\lambda d_V.
$$
This follows since on $E$ no neighbor in $W$ is occupied. The summand equals $(4+d(W)-d(W-w))/2$ using the edge boundary, so the checker sums integer degrees of existing rows.

On selected columns take all mixed pairs, all unordered pairs of distinct $w,z\in N$ with $X\setminus\{w,z\}$ in the family, or both. Let $u=|N|$ if mixed pairs are used, zero otherwise. If $s_w$ is the number of selected unordered pairs in $N$ incident to $w$, put
$$
 M=\sum_{w\in N}s_w,\qquad \ell_w=n1_{\{u>0\}}+2s_w.
$$
Write $P$ for the sum of $G_{aw}$ over selected mixed pairs and $Q$ for the sum of $G_{wz}$ over selected unordered pairs in $N$.

If at least one pair is used, keep the geometric first test but take $g=(q'-Q_3)^{-1}1$ and $b=g(0)$ for a second test supported on exactly one occupied site of $W$. Fix $w\in N$, put $t_w=4-\deg_W(w)$ and let $h_w$ count its neighbors in $I\cup J$. The selected vacant exterior incidences at $w$ number $D_w\le t_w-h_w$. On $J_w$ the generator of $1_{J_w}g(D)$ is bounded below by $-1$ plus
$$
 \lambda[(2t_w-D_w)g(D)-D_w\{g(D)-g(D-1)\}].
$$
The first term uses the reduced exit rate. The second bounds the cost of exterior activations above $3\lambda$. Terms carrying $D_w$ vanish at $D=0$. The bracket is at least $(2t_w-D_w)b\ge\sigma_w b$, where $\sigma_w=t_w+h_w$, by writing it as $2(t_w-D_w)g(D)+D_wg(D-1)$.

Off $J_w$ the test is zero and each entry gains at least $b$. Besides activations from $E$, count the recovery of $a$ from each selected $J_{aw}$ and the recovery of $z$ from each selected $J_{wz}$. These are distinct clock transitions. Summing over $w\in N$ counts both possible recoveries for each selected edge within $N$. Substitute $J_{aw}=G_{aw}-G_a-J_w$ and $J_{wz}=G_{wz}-H-J_w-J_z$. This gives
$$
 \sum_{w\in N}[1+b(\ell_w-\lambda\sigma_w)]J_w
 \ge b\left(B_*+P+2Q-u\sum_{a\in V}G_a-MH\right).
$$
Set
$$
 b'=\min\left\{\frac1{1+u},\frac b{1+b\max_{w\in N}(\ell_w-\lambda\sigma_w)}\right\}.
$$
The denominator is checked positive. The maximum bounds the left side using $R_*$. Decreasing the resulting factor on the right is allowed by $R_*\ge0$ if the bracket is negative. If no pairs are selected, set $P=Q=M=u=0$ and use the geometric-return estimate $R_*\ge b'B_*$ from the preceding argument.

Write (4) as $R\le K H-FB$, with $K=(1-\kappa_H)/(c+\kappa_R)$ and $F=e/(c+\kappa_R)$. Here $F$ denotes a scalar. Let $g'=b'$ if $K>a$ and zero otherwise, and $\beta=(1-g')F+g'$. When $g'=0$ use $B_*\ge0$. Otherwise use $B_*\ge R+B-aH$. Using $R=\sum_{a\in V}G_a-nH+R_*$, $B_*\ge0$, $B_*\ge R+B-aH$ and $B\ge\lambda(Z-tH)$ gives
$$
 H\ge
 \frac{(1-b'u)\sum_{a\in V}G_a+\beta\lambda Z+b'P+2b'Q}
 {n+b'M+(1-g')K+g'a+\beta\lambda t}.
$$
All four terms multiply nonnegative probabilities. Their four coefficients are independently rounded down after scaling by $2^{18}$, including a separate floor for the doubled coefficient on $Q$.

The last formula explains the basic two-site correction. The next refinement gives the coefficients actually used.

The two-bit selection is an offline hint. For a size-$(k+1)$ shape let $d_X$ be its edge boundary, $\mu$ the count of incoming oriented extensions from family rows, $s$ its number of isolated sites, and $D_X$ its squared diameter. The lookup key is $2^{23}k+2^{17}d_X+2^{11}\mu+2^7s+D_X$. A stored word is four times this key plus the action. Bit value one selects pairs within $N$ and bit value two selects mixed pairs. An absent key selects neither. The final marked groups and the family membership tests determine the actual edges. The proof allows any choices of these two bits on each column.

### Which estimates are used

For $r=2,3,4$ the first test uses the geometric tail on all states with at least one occupied site in $W$. For $r=3,4$ the second test uses the geometric tail as well, with the exit bound $a=r+4n\lambda$. For $r=2$ the exit bound starts from $a=2+\lambda d_V$ and subtracts the inactive arrows counted below. The second test uses its geometric tail when no additional recovery pair is used, and the one-site $Q_3$ test when at least one additional recovery pair is used. This distinction depends on finding an actual edge. A lookup action with no eligible edges leaves both geometric tests in force. The recovered edge events would overlap the support of the second geometric test, which is why the one-site test is used on these columns.

Direct activation terms use both orientations of the two-singleton case through source level $k=13$. They can also target a two-site hit group through level eight as specified below. Every distinct eligible orientation is used. The joint-vacancy correction for two singleton groups is used at every level. Larger hit groups still admit the recovery terms.

## Entry weights and predecessor events for two hit groups

The implementation uses this strengthening on all two-group columns, in place of the preliminary coefficients above. For extra clarity, the $P$ in $P(A)$ denotes normalized probability while the standalone letter $P$ in the sum $P+2Q$ denotes a sum over mixed pairs. The following notation distinguishes true normalized fluxes $B,B_*$ from sums $Z$ of relaxed probabilities.

### Weights at entry

Let $A$ require $r_A$ disjoint nonempty groups hit and a disjoint set $W_A$ vacant. For $y$ outside these sets, stationarity on the event with the additional vacancy at $y$ gives
$$
 P(A,y\text{ vacant})\ge
 \frac{P(A)}{r_A+1+\lambda d(W_A\cup\{y\})}.
$$
Indeed, recovery at $y$ gives entry flux $P(A)-P(A,y\text{ vacant})$, and the exit rate is at most $r_A+\lambda d(W_A\cup\{y\})$. Other entry transitions have nonnegative flux. The same argument applies to the normalized probabilities.

For a nondecreasing discretely convex entry function $f$ one has $f(D)\ge f(0)+D\Delta f(0)$, with the slope defined to be zero if $m=0$. Each eligible selected exterior incidence thus gives its own vacancy contribution. Repeated endpoints are counted with multiplicity. All entry clocks below act inside $X$, so the exterior vacancy count at entry equals its pre-entry value.

For an exterior arrow into a singleton mark $x$ the true predecessor event requires the source $z$ and the other mark hit, with $W$ and $x$ vacant. At most four incidences have endpoint $z$. Each other endpoint $y$ is adjacent to $W$, so $d(W\cup\{x,y\})\le d+6$. Applying the vacancy estimate and summing over the selected arrows improves the lower bound on the direct contributions of the first test from $eB$ to $e'B$, where
$$
 e'=e+\frac{(m-4)_+\Delta u(0)}{3+\lambda(d+6)}.
$$
The first comparison therefore reads
$$
 R\le KH-FB,\qquad K=\frac{1-\kappa_H}{c+\kappa_R},\qquad F=\frac{e'}{c+\kappa_R}.
$$
The two $\kappa$ values remain zero if either mark is a nonsingleton group. In the extension to two-site targets below, $B$ can be positive even when both $\kappa$ values vanish. Replace the $d+6$ in the denominator for $e'$ by $d+10$ when the target is a two-site group. In this section $t$ again counts selected direct arrows.

Write $b=g(0)$ for the second test. If an additional recovery pair is used then $g$ is the one-occupied-site comparison with $\theta=0$. Otherwise use the geometric comparison with $\theta=1/(4+\lambda(d+10))$. At $m>0$ its slope follows from row zero,
$$
 \Delta g(0)=\frac{(3+\lambda(1-\theta)(d+4))b-1}{m}.
$$
For an activation out of $E$ into $J_w$ the predecessor event forces at most three disjoint groups hit, since a source in a hit group can replace that group by its own singleton. Its vacancy region is $W$. At most four exterior incidences have the required source as endpoint, and $d(W\cup\{y\})\le d+2$ for all other selected endpoints. Therefore the weight on activations in $B_*$ is at least
$$
 b_B=b+\frac{(m-4)_+\Delta g(0)}{4+\lambda(d+2)}.
$$

For a selected recovery from a state with occupied subset $\{a,w\}$ in $W$, each of $a,w$ is a further singleton requirement on the predecessor event. Every exterior incidence is eligible. Adding $y$ to $W$ first and then erasing $a,w$ shows the enlarged vacancy region has boundary at most $d+10$. Thus the recovery weight can be taken as
$$
 b_C=\min\left(b+\frac{m\Delta g(0)}{5+\lambda(d+10)},\frac{299}{100}\lambda b\right).
$$
This conservative cap makes the exact geometric comparison below simpler. If no recovery pair is used, set $b_C=b$.

### Exit adjustment of the second test

Let $S=\sum_{a\in V}G_a$, $C=P+2Q-uS$, where $P,Q,u,M,\ell_w,\sigma_w$ have the meanings in the two-site recovery estimate. If at least one additional pair is used, the proof there with the two new entry weights gives
$$
 \sum_{w\in N}[1+b_C\ell_w-\lambda b\sigma_w]J_w
 \ \ge\ b_B B_*+b_C(C-MH).
$$
The exit saving still uses $b$, since the increase in weights is justified for entries alone. Choose a site maximizing $\ell_w-\lambda\sigma_w$, and put $\ell=\ell_w,\ \sigma=\sigma_w$. Both $\lambda$ and $\lambda b/b_C$ lie strictly between $1/3$ and $2/5$, as checked exactly. For any slope in this interval the ordering is the same. Load differences are even and $0\le\sigma_w\le8$. Indeed $\ell_w-\ell_z=2(s_w-s_z)$. A load advantage at least four suffices, a load advantage of two wins precisely when the difference in $\sigma$ is at most five, and equal loads are ordered by the smaller $\sigma$. Hence the same site maximizes $b_C\ell_w-\lambda b\sigma_w$. Define $T_0=1+b_C\ell-\lambda b\sigma$.

If no additional pair is used, restrict the second geometric test to configurations with an occupied site in $N'=\{w\in N:t_w\ge1\}$, where $t_w=4-\deg_W(w)$. Any activation from $E$ counted by $B_*$ lands in this set, as the activating neighbor must lie outside $W$. For $s\ge2$ occupied sites in $W$, at most one recovery can erase the last occupied member of $N'$. This gives the same nonnegative generator bound on the supported multi-site states. Outside support the generator is nonnegative.

On a supported one-site state, let $D_w$ count selected vacant incidences at $w$. Relative to the geometric equation, the slack on top of $-1$ is at least
$$
 \lambda\left[(1-\theta)(2t_w-D_w)g(D)
           -D_w\Delta^-g(D)+\theta D\Delta^-g(D)\right].
$$
The three terms are, respectively, the saving in transitions to two occupied sites, the potential cost of exterior activations above $3\lambda$, and the compensation in $Q_{3+\theta}$. Since $D\ge D_w$ and $g$ is increasing, this is at least
$$
 \lambda(1-\theta)\big[2(t_w-D_w)g(D)+D_w g(D-1)\big]
 \ \ge\ \lambda(1-\theta)t_w b
 \ \ge\ \lambda(1-\theta)b.
$$
Terms carrying $D_w$ or $D$ vanish at $D=0$. Put $T_0=1-\lambda(1-\theta)b>0$. Stationarity gives $T_0 R_*\ge b_B B_*$ since $R_*$ dominates the one-site mass on $N'$.

In either case set
$$
 T=\max\{T_0,b_C(1+u)\},\qquad b'_B=b_B/T,\qquad b'_C=b_C/T .
$$
Replacing $T_0$ by the larger $T$ is permitted since $R_*\ge0$. Consequently
$$
 R_*\ge b'_B B_*+b'_C(C-MH),\qquad 1-b'_C u>0.
$$

### Predecessor inequalities and elimination

Let
$$
 a_0=\frac1{3+\lambda(d+2)},\quad a_1=\frac1{4+\lambda(d+6)},\quad
 b_0=\frac1{3+\lambda(d+4)},\quad b_1=\frac1{4+\lambda(d+8)}.
$$
For an exterior $z$, let $H_z=P(E,z\text{ vacant})$. The joint-vacancy argument gives $H_z\ge a_0(H+a_1R)$ if $z$ is adjacent to $W$ and $H_z\ge b_0(H+b_1R)$ for any exterior $z$. These single-vacancy estimates work for two arbitrary hit groups. To see this directly, condition $J_w$ on vacancy of $z$ using the first estimate of this section, with the vacancy region $W\setminus\{w\}$ and three hit groups. Then for the event with mass $H_z$, retain recovery entries from each $J_w$ with $z$ vacant as well as recoveries at $z$. This yields the two displayed lower bounds since deleting $w$ increases the boundary by at most four.

There are at least $m_V=(d_V-d+m)_+$ selected exterior incidences from $V$, as the other sites of $W$ have boundary $d-d_V$. Each such incidence has inactive-source mass at least $a_0(H+a_1 R)$. Subtracting these inactive arrows from the upper bound on usable exits in the stationary balance of $E$ gives
$$
 B_*\ge (1+\chi)R+B-aH,\qquad
 a=2+\lambda d_V-\lambda a_0m_V,\qquad
 \chi=\lambda a_0a_1m_V .
$$
For a selected direct activation from $z$ the part of its contribution to $Z$ with the target group already hit is exactly $H-H_z$. Hence
$$
 B\ge\lambda Z-\tau H+\varepsilon R,\qquad
 \tau=\lambda t(1-b_0),\qquad \varepsilon=\lambda t b_0b_1.
$$
These balances hold simultaneously with the two generator comparisons, with no assumption of independence.

Choose $g_*=b'_B$ if $K>a$ and $b'_B(1+\chi+\varepsilon)<1$, and zero otherwise. The choice zero is allowed since $B_*\ge0$. Set
$$
 p_0=1-g_*(1+\chi),\qquad L=n+b'_C M+g_* a,\qquad T_1=1+F\varepsilon.
$$
The identity $R=S-nH+R_*$ and the comparisons imply
$$
 (p_0-g_*\varepsilon)R\ge S+b'_C C+g_*\lambda Z-(L+g_*\tau)H,\qquad
 T_1R\le(K+F\tau)H-F\lambda Z.
$$
Eliminating $R$ with positive multipliers gives
$$
 H\ge
 \frac{T_1\left[(1-b'_C u)S+b'_C P+2b'_C Q\right]+(p_0F+g_*)\lambda Z}
 {(p_0-g_*\varepsilon)(K+F\tau)+T_1(L+g_*\tau)}.
$$
The four probability sums are nonnegative. Their coefficients are independently rounded down after scaling by $2^{18}$. The largest conditioning window remains unchanged. A new vacancy can be an exterior neighbor of $W$ or the source of an arrow into a marked site.

### Exact coefficient calculation

The code uses three positive common denominators $U,V_0,L_0$. It represents $K=X/U$ and $F=J/U$, and scales the five constants
$$
 (\lambda,\lambda a_0,\lambda a_0a_1,\lambda(1-b_0),\lambda b_0b_1)
$$
by $V_0$. Thus $L_\lambda=V_0\lambda$, $A=V_0 a$, $H_0=V_0\chi$, $R_0=V_0\tau$, and $E_0=V_0\varepsilon$ are integers obtained by multiplication and addition. The last common scale is for the entry and exit coefficients, with $G_B=L_0b_B,\ G_C=L_0 b_C,\ T'=L_0T,\ g'=T'g_*$. Put
$$
 A_1=XV_0+JR_0,\qquad B_1=UV_0+JE_0,
$$
$$
 D'=[T'V_0-g'(V_0+H_0+E_0)] A_1+
     [T'nV_0+G_CMV_0+g'(A+R_0)]B_1 .
$$
This is the displayed denominator of the bound on $H$ scaled by $T' U V_0^2$. The corresponding four numerators, in order $S,Z,P,Q$, are
$$
 \begin{aligned}
 &(T'-G_Cu)V_0 B_1,\\
 &[J(T'V_0-g'(V_0+H_0))+g'UV_0]L_\lambda,\\
 &G_C V_0 B_1,\qquad 2G_C V_0 B_1.
 \end{aligned}
$$
In the code, row index zero in cross_scalar selects the two-singleton version. Row two selects the general two-hit-group version. The two-group weights use the same packing and geometric selection rules. A changed pair of marks is simply another offered deletion, and every row and group condition is checked after the change.

## Direct entries with a two-site target group

The following comparison extends the two-group entry estimate. One marked group $I$ is a singleton. Write $J$ for the other marked group. Denote the exterior shape by $X=W\sqcup I\sqcup J$ and let $E$ require $W$ vacant and both groups hit.

For a target group $A\in\{I,J\}$ let $C$ be the other group. Take any chosen ordered nearest-neighbor arrow $z\to x$ with $z\notin X$ and $x\in A$. The relaxed predecessor event is that $W$ is vacant, $C$ hit and $z$ occupied. Its normalized probability is
$$
 T^A_z=f(W\cup C)+f(W\cup\{z\})-f(W)-f(W\cup C\cup\{z\}).
$$
The term is used only if all four sets are in the family. In fact membership of $W\cup C\cup\{z\}$ implies that of the other three by downward closure.

The exact predecessor requires the entire group $A$ vacant. A transition then hits $A$, hence enters $E$. The part of the relaxed predecessor where $A$ is already hit is precisely $E$ with $z$ occupied. Its normalized probability is $H-H_z$. Thus
$$
 B=\lambda\sum_{z\to x}(T_z^A-H+H_z)
 \ge \lambda Z-\tau H+\varepsilon R
$$
with $Z=\sum T_z^A$, $\tau=\lambda t(1-b_0)$, $\varepsilon=\lambda t b_0b_1$ and $t$ the number of selected arrows. If several arrows have the same outside source or target, each represents a separate rate. The sum is of transition fluxes with multiplicity. No exclusion of another occupied member of $A$ is counted twice.

For the entry bonus in the first test, the exact predecessor requires two hit groups, $C$ and $\{z\}$, and vacancy on $W\cup A$. Its exterior vacancy count $D$ remains unchanged when $x$ activates. For any selected exterior incidence with endpoint $y\ne z$,
$$
 d(W\cup A\cup\{y\})\le d+2+4|A|
$$
since $y$ is adjacent to $W$ and adding each member of $A$ increases the boundary by at most four. At most four incidences have endpoint $z$. The same vacant-site comparison and convexity as in the two-group estimate therefore allow
$$
 e'=e+\frac{(m-4)_+\Delta u(0)}{3+\lambda(d+2+4|A|)} .
$$
Use $|A|=1$ on two-singleton rows. Use $|A|=2$ for arrows into a two-site group. The coupled equations, joint predecessor adjustment, recovery selection, exit savings, denominator clearing and directed rounding all stay unchanged. The two-site target does not require the joint singleton correction, so both $\kappa$ values remain zero on these rows. Every additional conditioned site is within one lattice step of $X$.

### Geometry and storage

For two singleton groups the extension uses both target choices through source cardinality $k=13$. For a singleton $I$ and two-site $J$ it uses target $J$ alone on $3\le k\le8$. The source row has size $k$ and $|X|=k+1$. In either case select every oriented arrow meeting the preceding tests, so $t\le8$. There is no selection of direct arrows on other group types.

The direct records are partitioned by which of the two groups is targeted. Each record stores its exterior position, the two row indices involving $z$ and the downward-rounded coefficient. The two indices independent of $z$ are already stored with its exterior position. They are $W$ and $W\cup C$, respectively. The orientation partition determines the latter without an additional bit. The exact verifier expands each record as the four-term expression above.

For an extension of size $j=k+2-|A|$, the optional fast filter checks that the source $z$ and the singleton of $C$ have squared separation at most $\lfloor(84-4j)^2/36\rfloor$ and the bounding box has total coordinate span at most ten. Every legal family row is a subset of a connected ancestor at least as large. The ancestor obeys the same span bound and the diameter ceiling decreases with its size through fourteen. Thus the filter preserves all legal extensions. Explicit family lookups verify every retained row.

### Segmented row offsets

For each sparse list let $a_0=0<a_1<\cdots<a_{n-1}<N$ be its row starts, with $N$ the number of source indices. The checker stores the low sixteen bits of every start. It finds the maximal runs of rows with equal quotient $\lfloor a_i/65536\rfloor$ using the insertion points of successive multiples of 65,536. Repeated insertion points are dropped, so a block with no row starts contributes no run. The verifier checks the first and last starts of each run have the same quotient. Strict increase gives the same quotient at all intermediate starts.

For a run from row $i$ through row $j-1$, put $B=65536\lfloor a_i/65536\rfloor$ and $a_n=N$. Fetch the source indices in $[B,a_j)$. For each row $r$ in the run the low bits of its start equal $a_r-B$. Applying the segmented sum to these relative indices therefore sums precisely the original interval $[a_r,a_{r+1})$. Any fetched entries before $a_i$ do not participate in a sum. The stored source indices retain all twenty-four bits, and the integer range checks are unchanged.

## Finite window and exact checks

Each exterior shape fits in a translate of $[0,11]^2$. The furthest extra conditioned site $y$ is at graph distance two from $W$. Stationarity for this cylinder requires its neighbors through distance three. Thus the window $[-3,14]^2$ suffices for all uses of stationarity above.

The function coupled_states in run.py propagates the two coupled equations of the geometric version as affine expressions in $e,c,1$. The first row has $u(0)=e$, $v(0)=0$. With $\lambda=p/q$ and $L=q(r+2)+p(d+10)$ the common multiplier through row $j$ is $P_j=\prod_{i=0}^{j-1}qL(m-i)$. Two terminal equations determine $e,c$. The code checks the determinant, row equations, signs and discrete convexity of $u,v$ exactly, including $m=0$. A separate backward scalar elimination yields $g(0)$. For the one-site version the operator is strictly diagonally dominant with positive diagonal, so backward elimination is valid. For the geometric version the code also reconstructs all entries and checks the equations after clearing denominators. For $r=3,4$ there are no direct arrows. Formula (5) with $t=0$ gives the ordinary correction using the geometric constants.

### Bounding a term with an unfavorable sign

When at least two groups are singletons, $H$ is bounded by the normalized probability of two specified sites $x,y$ both occupied. Write $P_{xy}$ for this latter probability before normalization. The indicator of both occupied has two rate-one exits. Each incoming site has at most four occupied neighbors. Its stationary balance yields
$$
2P_{xy}\le 8\lambda(\rho-P_{xy}),\qquad H\le4p/(4p+q).
$$
The LP includes these two-site equations. When a sign requires an upper bound on $H$ or on its nonnegative remainder, the verifier uses this improved bound for two singleton deletions, triples with at least two singletons and all quadruples. It subtracts $\lfloor q C_2/(4p+q)\rfloor$ from the original charge, where $C_2$ is the absolute coefficient mass of such wrong-sign columns. Rounding down the saving preserves the upper bound.

## Replaying the certificate

Run the script in Python 3.12 with NumPy 2.2.6. The script constructs a rational witness in memory. The optional callback in main receives all signed numerators with common denominator $2^{47}$, ordered by cardinality then canonical code with the empty row first. Its SHA-256 is printed for reference. Floating arithmetic only proposes a witness and policies. The final verifier uses exact integer arithmetic, so a different search path must still pass the strict sign test.

Each translated set has a tight rectangle. With the smaller dimension as width $w$, store $w$ above a row-major mask at bit 56. Minimize over reflections, also testing swapped axes for a square. Codes are injective on orbits since a mask and width reconstruct the set. Extensions have width plus height at most 13 and area at most 42. The birth sort uses disjoint intervals for widths 1 to 6, each large enough for its mask. The hash index resolves collisions by equality. Each site deletion contributes once. Each outside neighbor contributes once per adjacent site, including multiplicities. There are 30,417,875 deletions, 83,557,626 arrows and 17,781,955 distinct exterior columns. Default pairs use distant eligible sites or one site and a complementary group. With exactly two eligible singleton deletions we sometimes replace the second by a block of two sites. If the dropped singleton is isolated, try the two noneligible sites furthest from the retained singleton, subject to validity of the deletion. The squared distances break ties. This only selects a bound to use. The resulting masks are checked in exactly the same way as the other policies.

### Compressed data and reconstruction

The main hint stream is raw LZMA1 encoded in base 93. It contains increasing position lists as positive gaps from a starting position of $-1$, followed by deletion choices. Integers use low seven-bit groups first, with the high bit indicating continuation. Within each batch of 16,000 exterior shapes, a stable sort by $16s+v$ determines the stored positions. Here $v$ is the number of eligible singleton deletions and $s$ is the largest squared separation of an eligible pair, or zero if there is no such pair. The first hit site can be specified by its rank among eligible sites in decreasing eccentricity. Other sites use decreasing distance from that site. An unordered singleton pair may instead use its rank by decreasing squared separation. Four-site masks use a permutation that puts the default pair first, the remaining eligible sites next, and all other sites last. Within each class, larger squared distance to the nearer default endpoint comes first. Ties retain increasing site order. These are lossless index permutations. Omitted choices from the two-eligible-site rule are regenerated by the same geometric tests. The program checks every resulting deletion against the family.

The separate recovery-action stream is LZMA-compressed and encoded in Base85. On expansion it consists of 6,031 little-endian unsigned 32-bit words in increasing key order. It determines which classes of pairs to try. Neither stream contains a dual multiplier or an inequality coefficient.

For stored two-site recovery corrections the two 64-bit words each hold two global row indices in their low 44 bits, 22 bits per index. A 24-bit exterior position occupies the upper 20 bits of the first word and upper four bits of the second. The other 16 bits of the second word hold the rounded weight. A temporary one-bit edge type in this field is replaced before use. Extracting the fields by shifts and masks before the numerical search gives the same integer arrays used by the final verifier. For ordinary same-level corrections the corresponding packed arrays use 20-bit within-level offsets. Sparse growth and deletion source indices are stored as 16 low and eight high bits after checking each index is below $2^{24}$.

The run uses 25,533,052 ordinary two-group relaxations, 13,476,002 direct activations and 11,780,619 additional recovery pairs. The additional pairs occur in 1,663,924 exterior columns. The printed “Available cuts” count covers the ordinary two-group relaxations alone.

### Integer sign test

Combine the stationary rows with signed numerators $h_A$. Aggregate births by destination to get $z_X$ before the factor $\lambda$. Substitute $T$ on external columns and the quantitative lower estimate on $H$ when its sign gives an upper bound. If the sign is unfavorable charge $|z_X|$ to the singleton using $H\le 1$. For pairs the combined quantitative estimate can be used in either sign with the charge because the remainder after subtracting the estimate lies in $[0,1]$. Denote the total charge by $C$, the recovery coefficients by $R$, birth coefficients by $B$, and the scaled corrections by $J$. With $D_0=2^{18}$, the integer to test is

$$
U=D_0 p C + \sum_{A\ne\varnothing}\max(t_A,|A|t_A),\qquad t_A=D_0 q R_A+p(D_0B_A+J_A).
$$

The bound on $f(A)$ gives $0\le U$ under the positive-density hypothesis. The verifier requires $U<0$.

The coefficient arrays use signed 64-bit integers. The verifier first bounds the absolute multiplier mass using Python integers. It checks the absolute sums of each layer before applying deletions and expansions, using up to 15 terms per expansion. Direct and recovery corrections for pairs each update four entries. Even for two-site targets, all indices are verified by exact family lookup. The direct records reuse existing table entries as explained above. Scaled products split each signed argument into its arithmetic high part and a low part in $[0,2^{20})$. Products are bounded before multiplication. For each limb, the maximum earlier magnitude plus the absolute sum of all possible updates bounds every partial sum. These sums use groups of 256 after checking the maximum times 256, then unbounded Python sums. Carries are bounded before recombination. Geometry indices use 20 bits per level or 22 bits globally, with range checks. Tridiagonal elimination and the final signed sum use arbitrary-precision integers. The last JSON line is printed only after the strict inequality passes.
