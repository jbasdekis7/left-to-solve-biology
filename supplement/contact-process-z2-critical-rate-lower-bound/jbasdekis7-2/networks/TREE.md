# A quantitative critical test on a tree with finite fibers

Let $T_d$ be the regular tree of degree $d\ge3$ and $H$ any finite connected vertex-transitive graph, including a point. Write $m=|H|$ and $D=d+\deg(H)$. Work on the Cartesian product $G=T_d\square H$ with rate one for recovery and rate $\lambda$ on every ordered edge. Let $c$ be the global survival threshold. From one site let $M(t)$ be the critical mean population and $\theta(t)$ the critical probability of survival to time $t$. We give explicit constants with
$$
 1\le M(t)\le 1/\alpha,\qquad
 \frac{\alpha}{\alpha+t(1+DU)}\le\theta(t)\le\frac{C}{t}
 \quad(t>0),\qquad
 \alpha=\frac{d-2}{dm},\quad U=\frac1{d-2}.
 \tag{1}
$$
In particular a finite exit calculation with radius proportional to the inverse target error is sufficient for a two-sided critical interval. Section 4 gives this calculation with a size rule. The constants are deliberately generous.

The proof uses the [critical function](GROWTH.md) and has two parts. A disjoint allocation of tree directions bounds that function below by a constant times the size of any occupied set. Variance accumulated by recoveries then controls survival. The second step works more generally whenever such a lower bound is available on a transitive graph with volume expansion.

## 1. A comparison on every finite set

Use the function $h$ from Section 1 of [the general proof](GROWTH.md), normalized to one on singletons. It is monotone, harmonic at $c$, vanishes at the empty set and has increments in $[0,1]$. These increments decrease when the base set grows. In a common graphical construction the gain from adding one site counts its descendants that are missed by the other sites. This inequality survives integration and the normalized limit.

We claim
$$
 \alpha |A|\le h(A)\le |A|. \tag{2}
$$
Project a nonempty finite set $A$ onto its tree coordinates $P$, choosing one point of $A$ above each $x\in P$. Span $P$ by its minimal finite subtree. Let $k_x$ count directions at $x$ leading outside the subtree. The sum of the degrees in this subtree over $P$ is at most $2|P|-2$, since every vertex outside $P$ has degree at least two there. Thus
$$
 \sum_{x\in P} k_x\ge (d-2)|P|+2.
$$
Give $x$ its own tree coordinate and the full infinite components in those $k_x$ directions, including the whole $H$ fiber at each coordinate. These regions are pairwise disjoint. For any fixed time and rate, the mean number of descendants from the chosen point above $x$ that lie in its region is at least $k_x/d$ times the full singleton mean. Indeed the means in all $d$ directions are equal and any mass remaining in the starting fiber counts in full. Paths to the allocated endpoints may travel anywhere. Starting from $A$ dominates each of these contributions simultaneously. Add, use $|P|\ge |A|/m$, integrate below criticality and pass to the normalized limit to obtain (2).

Consequently $1=\mathbb E h(\xi_t)$ implies the two bounds on $M(t)$ in (1). Here and below $\xi_t$ without a superscript starts at a fixed singleton. Also $1/D\le c\le U$. For the upper bound one may follow the first lifetime at each vertex in a single forward tree, allowing infection only to children. Its mean offspring is $(d-1)\lambda/(1+\lambda)$.

Write
$$
 \Gamma(A)=\sum_B q(A,B)(h(B)-h(A))^2\le(1+DU)|A|
$$
with $q$ the critical jump rates. For the martingale $h(\xi_t)$ the second moment is $1+\int_0^t\mathbb E\Gamma(\xi_s)\,ds$. The identities also hold at bounded stopping times by localization and the pure birth bound on population moments. Cauchy–Schwarz now gives the lower bound on $\theta$ in (1).

## 2. Lower bounding the accumulated variance

Take a positive integer $r$ with $\alpha(d-1)^r\ge2$, and define
$$
 V=\sum_{i=0}^r D^i,\qquad
 p=4^{-\lceil 2(r+1)(1+2DU)\rceil}\,(1+2Dr)^{-r}3^{-r}.
$$
For every finite starting set $A$ and $1\le s\le2$ we prove
$$
 \mathbb E\Gamma(\xi_s^A)\ge (p/V)|A| . \tag{3}
$$
Suppose $A$ is nonempty. Write $\Delta_y h(B)=h(B\cup\{y\})-h(B)$ and $g_y=\mathbb E\Delta_y h(\xi_s^A)$. Over the distance-$r$ neighborhood $F=N_r(A)$, diminishing increments and harmonicity give
$$
 \sum_{y\in F}g_y
 \ \ge\ \mathbb E \big[h(\xi_s^A\cup F)-h(\xi_s^A)\big]
 \ \ge\ h(F)-h(A)\ \ge\ |A|.
$$
Here (2) applies and $|F|\ge(d-1)^r |A|$ by applying tree expansion in each layer, as in [Section 3](GROWTH.md).

For each $y\in F$ fix a simple path from $A$ to $y$ of length $\ell\le r$, and let $P_y$ contain all its vertices. The following event on clocks meeting $P_y$ has probability at least $p$.

* Suppress all directed edges with an endpoint in $P_y$ throughout $[0,s]$, except for the specified forward path arrows in their assigned slots. Require at least one such arrow per slot. Use $\ell$ successive slots of length $1/(2r)$ starting at zero.
* Suppress recoveries on the path up to time $1/2$ and at $y$ through $s$. Require every other path vertex to recover at least once between $1/2$ and $s$.

The suppressed rates summed over their time windows cost at most $2(r+1)(1+2DU)$ in the negative logarithm. Each arrow slot succeeds with probability at least $1/(1+2Dr)$, using $c\ge1/D$ and $1-e^{-x}\ge x/(1+x)$. Each required recovery has probability at least $1/3$. The conditions involve disjoint Poisson increments and include the case $\ell=0$.

On this event the final configuration is exactly $B\cup\{y\}$, where $B$ is the process in the complement of $P_y$ started from $A\setminus P_y$ at time zero and observed at $s$. Its law is unaffected by the event and is stochastically dominated by the ordinary unconditioned law of $\xi_s^A$. Therefore $\mathbb E\Delta_y h(B)\ge g_y$. The expected contribution of a recovery at $y$ to $\Gamma(\xi_s^A)$ is at least $p g_y^2$ by Jensen's inequality. Sum over $y\in F$ and use $|F|\le V|A|$ and Cauchy–Schwarz. This proves (3). The different path events need never occur together.

## 3. A survival estimate by stopping

Let $Z_t=h(\xi_t)$, $B=(1+DU)/\alpha$ and $\tau=\inf\{t:Z_t\ge z\}$ for $z\ge2$. The martingale gives $\Pr(\tau<\infty)\le1/z$, and the overshoot is at most one. For $L>0$ use the bounded stopping time $S=L\wedge\tau$. Integrating (3) conditional on the state at $u$ gives
$$
 \frac pV \mathbb E\int_0^S|\xi_u|\,du
 \ \le\ \mathbb E\int_0^S\int_{u+1}^{u+2}\Gamma(\xi_v)\,dv\,du
 \ \le\ \mathbb E\int_0^{S+2}\Gamma(\xi_v)\,dv
 \ \le\ z+2B.
 \tag{4}
$$
The first inequality uses that $\{u<S\}$ is known at $u$. The second holds because each $v$ receives weight at most one. Up to $S$ the expected integral is $\mathbb E Z_S^2-1\le(z+1)\mathbb E Z_S-1=z$. In the two extra units $\Gamma\le B h$ and the expected value of $h$ remains one.

For $u<t/2$, survival to $t$ without hitting $z$ by time $t/2$ requires $\tau>u$ and survival from at least one site present at $u$. By a union bound and transitivity its probability is at most $\theta(t/2)\mathbb E[1_{\{\tau>u\}}|\xi_u|]$. Average over $0<u<t/2$ and use (4) with $L=t/2$ to obtain
$$
 \theta(t)\le \frac1z + K\,\frac zt\theta(t/2),\qquad
 K=2(1+B)V/p.
$$
When $t\ge8K$ use $z=t/(4K)$, giving $t\theta(t)\le 4K+\tfrac12 (t/2)\theta(t/2)$. For smaller times $t\theta(t)\le 8K$ directly. Iteration gives (1) with $C=8K$.

## 4. An explicit size for the exit calculation

Given $\epsilon=2^{-n}$ for an integer $n\ge1$, take
$$
 T=\lceil 2C/\epsilon\rceil,\qquad
 R=\lceil6DUT\rceil+n+2 .
$$
At rate $c$ the chance of reaching graph distance $R$ is at most $\theta(T)+(DU T)^R/R!\le\epsilon/2+2^{-R}<\epsilon$. Here the second term counts ordered arrow walks of length $R$ up to time $T$. Thus for the unique rate $u_n$ at which reaching distance $R$ has probability $\epsilon$,
$$
 (1-\epsilon)u_n\le c<u_n.
$$
This is the finite rational system of [Section 5](GROWTH.md), with a smaller prescribed radius. For each fixed graph the radius is $O(1/\epsilon)$. The number of subsets of the ball is still very large.

## 5. Context

For a homogeneous tree, bounded critical mean and extinction were proved by [Morrow, Schinazi and Zhang (1994)](https://doi.org/10.2307/3215251). See also [Wu (1995)](https://doi.org/10.1016/0304-4149(94)00080-D) on near-critical behavior, [Schonmann (1998)](https://doi.org/10.1023/A:1023247932037) on the triangle condition for homogeneous trees and [Barsky and Wu (1998)](https://doi.org/10.1023/A:1023036020125) on mean-field exponents. The estimate here concerns survival **until time $t$ at criticality**. The allocation and stopped variance proof gives explicit constants for the indicated Cartesian products, including products with cycles. No priority claim is needed for the estimates.
