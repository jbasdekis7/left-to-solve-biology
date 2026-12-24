# A critical harmonic function and finite tests on networks

Use an infinite, connected, undirected simple graph of maximum degree $D<\infty$. Suppose a group of graph symmetries has finitely many vertex orbits. Write $B_R(x)$ for the closed ball in graph distance and fix orbit representatives $o_1,\ldots,o_k$. Take unit recovery and infection rate $\lambda$ along each ordered edge. The threshold $c$ concerns global survival from a singleton. This distinction matters on trees.

Here are three conclusions.

1. If the process dies out at criticality, then $c$ is the unique rate that admits the increasing harmonic function with growing values on balls specified below. A computable lower bound on this growth gives convergent finite linear programs.
2. A finite-set expansion inequality supplies such growth for unimodular expanding networks. It also gives critical extinction directly. With an effective expansion bound, a separate formula uses absorbing-chain probabilities with a prescribed error at each step.
3. On graphs where a bound on the critical probability of reaching distance $R$ is available instead, the same linear programs work. This includes applications in polynomial volume growth. The expansion hypothesis in the second part is unnecessary for the first and third parts.

## 1. The potential at criticality

For finite $A$ write $\xi^A_t$ for the process, $G_\lambda$ for its generator, and
$$
 X_\lambda(A)=\int_0^\infty \mathbb E|\xi^A_t|\,dt,\qquad
 X_*=\max_i X_\lambda(\{o_i\}).
$$
All singletons have the same global threshold since any fixed finite path can be followed with positive probability. We have $1/D\le c<\infty$ by comparison with branching for the lower bound and the classical finite threshold on an embedded infinite ray for the upper bound.

Put $c_0=\sup\{\lambda:X_*<\infty\}$. Then $1/D\le c_0\le c$. For $\lambda<c_0$, additivity and a first-jump calculation give
$$
 h_\lambda(A)=X_\lambda(A)/X_*,\qquad
 G_\lambda h_\lambda(A)=-|A|/X_* .
$$
The function is zero at the empty set, monotone in $A$, and increases by at most one when adding any one site. This follows by taking the union of descendants in the same diagram. Its maximum on singletons is one.

As $\lambda$ increases to $c_0$, $X_*$ tends to infinity. Otherwise monotone convergence gives finite $X_*$ there. Continuity of finite-time expectations follows by thinning arrows and linear pure birth domination on bounded time intervals. The maximum $m(t)$ of the one-seed mean sizes over the finitely many types would be integrable at $c_0$, so $m(T)<1$ for some $T$. This strict inequality persists for a larger rate. The Markov property and additivity give $m(t+s)\le m(t)m(s)$, implying finite $X_*$ there, a contradiction.

Take a subsequential limit $h$ on all finite sets. It inherits the one-site bounds and symmetries, attains one on a singleton, and satisfies
$$
 G_{c_0}h=0. \tag{1}
$$
For any two types one can follow a path of length at most $J=k-1$ from any vertex of the first type to a vertex of the second. Indeed follow a shortest path of orbit types and translate at each step. At rate $c_0$, the probability of crossing any specified next edge before recovery of the current site is $c_0/(1+c_0)\ge1/(D+1)$. Stop (1) when the selected path succeeds or fails, aiming for a type of value one. A time cutoff and nonnegativity give
$$
 h(\{x\})\ge a=(D+1)^{-J}
$$
at every vertex. Throughout, $h(\xi_t)$ is a true martingale at bounded times by pure birth domination and $0\le h(A)\le |A|$.

For $\lambda>c_0$, set $z=c_0/\lambda$. If the total loss of $h$ by recoveries in state $A$ is $L$, the sum of the increments along all active ordered birth edges is $L/c_0$. For $0\le v\le1$, convexity gives $z^v-1\le -(1-z)v$ and $z^{-v}-1\le (z^{-1}-1)v$. Thus
$$
 G_\lambda(z^h)(A)\ \le\
 z^{h(A)}\big[(z^{-1}-1)L-\lambda(1-z)L/c_0\big]=0 .
$$
At extinction $z^h=1$. Bounded stopping, followed by a limit in time, proves that survival from $A$ has probability at least $1-z^{h(A)}$. In particular $c=c_0$ and, writing $\rho_\lambda(x)$ for survival from $x$,
$$
 \max_{i}\rho_\lambda(o_i)\ge 1-c/\lambda,\qquad
 \inf_x\rho_\lambda(x)\ge1-(c/\lambda)^a. \tag{2}
$$
The maximum in the first inequality is important when singletons have different types.

## 2. What singles out the critical rate

For a candidate rate $u>0$ consider a function $f$ on finite vertex sets with
$$
 f(\varnothing)=0,\qquad
 a\le f(\{x\})\le1,\qquad 0\le f(A\cup\{x\})-f(A)\le1,
 \qquad G_u f=0. \tag{3}
$$
Add the growth requirement
$$
 \inf_x f(B_R(x))\longrightarrow\infty . \tag{4}
$$
Existence implies $u=c$ and critical extinction. Conversely if the process dies out at $c$, then the function constructed above satisfies (3) and (4) at $u=c$.

For $u<c$ the one-seed mean tends to zero by the submultiplication argument in Section 1. Equations (3) would give a mean of at least $a$ at every time. For any $u>0$, on survival the process eventually contains a full ball of radius $R$ somewhere, almost surely. At the beginning of a unit interval, if alive, pick an occupied vertex. Prescribe no recoveries in its ball and one arrow on each edge of a rooted spanning tree in successive time slots in parent-before-child order. At fixed $u,R$ this has a uniform positive chance of success conditional on the past. The probability of being alive after $n$ intervals with no success is at most a geometric tail. Optional stopping of (3) on first containing such a ball shows that from one seed the probability of ever doing so is at most $1/\inf_x f(B_R(x))$. Now (4) forces extinction.

Conversely at criticality, stop the process started at $x$ when it first hits the sphere of radius $R$ about $x$ or dies out. Before and at the stop it stays within $B_R(x)$. The stop is finite since the process confined to a finite set dies out almost surely. Write $\pi_u(x,R)$ for the probability of hitting the sphere first. Bounded stopping gives
$$
 a\le h(\{x\})\le \pi_c(x,R)\, h(B_R(x)). \tag{5}
$$
At critical extinction the probabilities decrease to zero uniformly in the starting vertex by the finite number of types and nonexplosion. This proves (4). In particular any certified upper bound on the critical probability of reaching distance $R$ yields a lower bound on the function in (4).

For a concrete instance on the square lattice, take $R_n$ from [the spatial expansion](../EXACT.md). Reaching graph distance $2R_n$ forces a visit to the boundary of the square of radius $R_n$. By the bound proved there and $a=1$,
$$
 h(B_{2R_n}(x))\ge 2^{n+1}.
$$
These constraints suffice for convergence in Section 4 even on this graph without volume expansion. The radii in this example are very large.

## 3. Volume expansion gives a quantitative certificate

Assume a unimodular random root supported on the vertex types. Concretely suppose there are weights $w_i\ge0$ summing to one such that for every nonnegative, diagonally invariant transport $T(x,y)$,
$$
 \sum_i w_i\sum_y T(o_i,y)=\sum_i w_i\sum_y T(y,o_i).
$$
This includes a transitive unimodular graph with one weight. Suppose that for every finite nonempty set $F$ the expansion estimate
$$
 |N_R(F)|\ge b_R |F|,\qquad N_R(F)=\bigcup_{x\in F} B_R(x) \tag{6}
$$
holds. In particular one can use $b_R=\kappa^R$ if $|N_1(F)|\ge\kappa |F|$ with $\kappa>1$.

For the critical potential from Section 1,
$$
 \boxed{ \inf_x h(B_{R+J}(x))\ \ge\ a b_R. } \tag{7}
$$
To see this, start below $c$, at a fixed time $t$, and transport from $x$ to $y$ the probability that the process from $x$ hits **at time $t$** the ball of radius $R$ about $y$. The outgoing sum at $x$ is the expected size of $N_R(\xi_t^{\{x\}})$. The incoming sum at $y$ is the expected population from $B_R(y)$ by reversal of the arrows and equality of the two ordered rates on each edge. Integrate, use (6), divide by $X_*$ and pass to the same subsequence as in Section 1. This gives
$$
 \sum_i w_i h(B_R(o_i))\ \ge\
 b_R\sum_i w_i h(\{o_i\})\ \ge\ a b_R .
$$
Some type attains at least this large a value for its ball. Every vertex is within $J$ steps of that type. Use symmetry and inclusion to get (7).

Thus diverging $b_R$ proves critical extinction, and (3) with the explicit constraints (7) singles out $c$. The argument uses the mass transport assumption exactly in passing between the two sums. Mere growth of the size of a ball does not imply (6) with diverging $b_R$.

**Examples.** On the regular tree of degree $d\ge3$ take $\kappa=d-1$. For a set of $n$ vertices in $m$ connected components there are $dn-2(n-m)$ edges to its exterior. The forest on the set and its exterior neighbors has at most the number of vertices minus one edges. Counting also the $n-m$ interior edges shows that the exterior has size at least $(d-2)n+m+1$. The same $\kappa$ works on a Cartesian product with that tree as a factor, by applying the inequality inside the individual tree fibers and adding. For example a product with an integer lattice is transitive unimodular and has cycles. The same argument works if the graph has a spanning collection of disjoint regular trees and satisfies the stated symmetry and transport assumptions.

A short numerical consequence works on any transitive graph satisfying the transport assumption. The susceptibility potential has diminishing increments by additivity. In a fixed diagram a new seed adds only the descendants missed by the old set, so its expected gain decreases when the set grows. This property survives integration and the limit. Using (1) at a singleton gives
$$
 b_1\le h(B_1(x))\le 1+\sum_{y\sim x}\big(h(\{x,y\})-1\big)=1+1/c.
$$
Thus $c\le1/(b_1-1)$ if $b_1>1$. For a degree-$d$ regular tree the resulting bound $1/(d-2)$ also follows by allowing each vertex to infect its children only during its first occupation. Extra cycles need not cause a problem for the volume argument.

## 4. A hierarchy of finite linear programs

Assume given rational lower bounds $g_j$ on $\inf_x h(B_{r_j}(x))$ at positive integer radii $r_j$, with $g_j\to\infty$. They can come from (5) or (7). The following recipe needs only finite graph balls, $a$, and those bounds.

Take all subsets of $B_n(o)$ for a single fixed vertex $o$. Impose the value and increment constraints in (3) there. For each $j\le n$ impose $f(B_{r_j}(x))\ge g_j$ whenever the ball lies wholly inside. For $A\subseteq B_{n-1}(o)$ form the nonnegative expressions
$$
 L=\sum_{x\in A}(f(A)-f(A\setminus\{x\})),\qquad
 P=\sum_{x\in A}\sum_{y\sim x,\ y\notin A}(f(A\cup\{y\})-f(A)).
$$
Use the compact parameter $v=u/(1+u)$. In each closed cell $[l,r]$ of the mesh of width $2^{-n}$ in $[0,1]$ impose
$$
 l(L+P)\le L\le r(L+P).
$$
These are necessary for $(1-v)L=vP$. All coefficients are rational. Discard cells with an infeasible linear program. Keep the smallest closed interval containing all remaining cells, and transform back by $v\mapsto v/(1-v)$, allowing infinity at the right endpoint.

The intervals contain $c$ and are nested by restriction to the preceding ball and mesh. For convergence, take any limiting parameter from feasible cells of arbitrarily large levels. All coordinates of $f$ lie between zero and $|A|$. A diagonal subsequence gives an infinite solution at the limiting parameter. At $v=0$, $L=0$ is impossible on a singleton. At $v=1$, $P=0$ on every finite set forces $f$ to stay constant as one grows any ball by connected additions, contradicting the diverging bounds. For other limits Section 2 forces $u=c$. This proves convergence without requiring symmetry reduction or linear dependence of the exact unknowns on the rate.

One may also impose the stronger inequalities from a measure on occupied sets. For $A$ in the finite box, write $f(A)$ as the sum of nonnegative weights of nonempty configurations that intersect $A$. This holds for the critical potential constructed in Section 1. Indeed the time integral below $c$ of the reversed one-seed laws, summed over all starting sites, supplies the weights after division by $X_*$. In each box they are bounded in total by the number of its vertices. Pass to a subsequence. Imposing this option preserves the convergence argument.

## 5. A prescribed error from expansion

Here is a direct approximation using only rational finite linear systems, with an explicit size rule. It can be enormous. Assume effective access to finite neighborhoods of the $k$ types and rational $b_R$ from (6) tending to infinity. For $n\ge1$ let $\epsilon=2^{-n}$. Choose a positive integer $R$ with $a b_R\ge4/\epsilon$. Set
$$
 s=R+J,\qquad V=\sum_{j=0}^{s}D^j,\qquad
 p=4^{-DV}(1+V)^{-V},\qquad
 T=\left\lceil4/(p\epsilon)\right\rceil,\qquad
 K=6DT+n+4.
$$

At the critical rate change time units so each ordered edge rings at rate one and recoveries have rate $1/c\le D$. The ball-filling trial of Section 2 then succeeds with conditional probability at least $p$. No recovery in the ball for one unit has probability at least $e^{-DV}\ge4^{-DV}$. Each of at most $V-1$ required arrows in a separate slot of length $1/V$ has probability $1-e^{-1/V}\ge 1/(1+V)$. By (7) the chance the process from a singleton ever fills any radius-$s$ ball is at most $1/(a b_R)$. Thus
$$
 \Pr_c^{\{x\}}(\xi_T\ne\varnothing)
 \le (a b_R)^{-1}+(1-p)^T
 \le \epsilon/4+1/(1+pT)<\epsilon/2
$$
in these time units. Reaching graph distance $K$ by time $T$ requires an ordered arrow walk of length $K$, after discarding any later jumps. Its probability is bounded by $(DT)^K/K!\le (eDT/K)^K\le2^{-K}$, also when the walk uses a directed edge repeatedly, by Poisson factorial moments. Hence $\max_i\pi_c(o_i,K)<\epsilon$.

Let $u_n$ be the unique positive solution of
$$
 \max_i\pi_{u_n}(o_i,K)=\epsilon.
$$
For each type the exit probability is obtained by stopping at extinction or a first hit on the sphere. The interior has finitely many configurations. The linear system uses diagonal entry $|A|+u\,|\partial_E A|$ and negative off-diagonal transition rates, with the rates of all transitions to the sphere summed on the right. Here $\partial_E A$ consists of the ordered edges leaving $A$. The value at the empty state is zero. Absorption is almost sure at every finite rate, so the system on the nonempty transient states is invertible.

The exit probabilities are rational functions of $u$, continuous and nondecreasing by the common arrow construction. They start at zero and tend to one by following a fixed length-$K$ path, so rationality excludes any flat interval. Their maximum is strictly increasing as well. Survival requires exit from the finite ball. By (2), the solution is algebraic and satisfies
$$
 \boxed{(1-2^{-n})u_n\le c<u_n.} \tag{8}
$$
To use rationals only, double an upper trial rate until its finite probability exceeds the target, then bisect using integer linear algebra at each rational argument. For a bracket $l_n\le u_n\le r_n$ retain $[(1-2^{-n})l_n,r_n]$. The proof establishes computability with the indicated graph data. It makes no practicality claim for large $n$.

## 6. Context

* [Swart, The contact process seen from a typical infected site](https://arxiv.org/abs/math/0507578), Theorem 1.2 and Lemma 3.7, proves qualitative growth and survival statements for groups and eventual occurrence of finite patterns. See also [Swart, A simple proof of exponential decay of subcritical contact processes](https://arxiv.org/abs/1603.09142) on the susceptibility criterion and exponential tests. We included the short argument needed here and used symmetry of the arrow rates in the transport step.
* The linear programs share the invariant-measure viewpoint of [Cho](https://arxiv.org/abs/2505.13609) and the local inequalities described in the [main supplement](../README.md). The extra growth constraints are what rule out survival rates in the limiting feasibility problem.
* The expansion argument gives a rate for the global threshold only. Local survival, or infinitely many returns to a particular vertex, may have a different threshold on the same network.
