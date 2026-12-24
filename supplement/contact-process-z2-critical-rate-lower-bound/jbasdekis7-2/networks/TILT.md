# Finite tilted susceptibility at the global contact threshold

Let $G$ be a connected graph of maximum degree $D<\infty$. Let $\Gamma$ be a group of automorphisms with $k$ vertex orbits and representatives $o_1,\ldots,o_k$. Define
$$
 \Delta(x,y)=\frac{|\Gamma_y x|}{|\Gamma_x y|},\qquad
 h_x(y)=\log\Delta(x,y),
$$
where $\Gamma_x$ is the stabilizer of $x$. Assume that some pair in the same orbit has $\Delta(x,y)\ne1$. Use the contact process with unit recovery rate and arrow rate $\lambda$ in each direction along every edge. Write $c$ for the global survival threshold and $\tau_t^\lambda(x,y)$ for the probability of a path from $(x,0)$ to $(y,t)$.

**Theorem.** For every $0<a<1$,
$$
 \sup_x\int_0^\infty\sum_y\Delta(x,y)^a\,\tau_t^c(x,y)\,dt<\infty .\tag{1}
$$
In particular the time-integrated two-point kernel is a bounded operator on $\ell^2$ of counting measure, by the Schur test at $a=1/2$. The bounds remain finite for $\lambda$ in an open interval about $c$ depending on $a$.

The inspiration is [Hutchcroft, *Non-uniqueness and mean-field criticality for percolation on nonunimodular transitive graphs*, Sections 5–6](https://arxiv.org/pdf/1711.02590v3). Here paths are directed in continuous time. We use an independent upper region to send trial paths upwards from a lower cluster. Tilted transport bounds the number of other trials they can meet. This gives a fractional moment bound near the upper boundary. Interpolation with a second moment estimate and splitting paths at their highest layer closes an estimate on the ordinary first moments.

## 1. Upward excursions

Stabilizer orbits are finite since they lie on finite spheres. For any common finite-index subgroup $K$ of the two stabilizers the ratio in $\Delta(x,y)$ equals $[\Gamma_y:K]/[\Gamma_x:K]$. Taking the intersection of three stabilizers gives the cocycle identity. In particular, in coordinates $H(z)=h_o(z)$ at any fixed $o$, one has $h_x(y)=H(y)-H(x)$. Each group element shifts heights by a constant. Some shift is nonzero by assumption. Height increments across any edge have absolute value bounded by a fixed integer $r\ge1$.

For each diagonally invariant nonnegative kernel $P$,
$$
 \sum_i\sum_y \Delta(o_i,y)P(o_i,y)
   =\sum_i\sum_y P(y,o_i).\tag{2}
$$
Indeed an ordered-pair orbit represented by $(x,y)$ occurs $|\Gamma_x y|$ times on the left and $|\Gamma_y x|$ times on the right. This is tilted mass transport with equal representative weights, which accounts for our normalization in the case of multiple orbits.

Write
$$
 p_x(l)=\Pr_c^{\{x\}}\big(\exists t,\ y\in\xi_t : h_x(y)\ge l\big),
 \qquad p(l)=\min_x p_x(l)\quad(l>0).
$$
The functions depend on the start only through its orbit. We claim that for some $1\le\alpha<\infty$,
$$
 p(l)\le e^{-\alpha l},\qquad
 \max_x p_x(l)\le C e^{-\alpha l},\qquad
 \alpha=\inf_{l>0}\frac{-\log p(l)}l .\tag{3}
$$
Throughout, positive constants denoted by $C$ may change from line to line.

For $\lambda<c$ the singleton expected integrated populations are finite by [the critical potential argument, Section 1](GROWTH.md). Applying (2) to the symmetric kernel $\tau_t^\lambda$ and integrating shows finiteness also after weighting occupation at $y$ by $\Delta(x,y)$. If the minimum probability of an upward hit of height $l$ were greater than $e^{-l}$, restart at the first hit and repeat relative to the new starting height. By the strong Markov property the probability of $n$ successive hits is at least the $n$th power of that minimum. On success the final site contributes at least $e^{nl}$ in expected weighted occupation up to its next recovery. Letting $n$ increase contradicts finiteness. This upper bound on the minimum passes to $c$ by increasing rates, using finite boxes and finite times first. Thus $\alpha\ge1$. It is finite since every fixed height can be reached with positive probability from each orbit. A path of length at most $k-1$ can reach any specified orbit from any site. It costs a uniformly positive probability and loses at most $(k-1)r$ in height. Concatenating with the best starting type gives the second bound of (3). Finally $p(l+l')\ge p(l)p(l')$ by restarting at first hits. Hence the infimum in (3) can be approached at arbitrarily large $l$, by taking multiples.

## 2. A fractional moment near an upper boundary

In this section work at $c$, from an arbitrary singleton $o$, with $H=h_o$. For every $A>0$ and $0<\delta<1$ we show, uniformly for $h\ge0$,
$$
 \mathbb E Z_h^{\,1-\delta}\le C_{A,\delta} e^{-\alpha h}.\tag{4}
$$
Here $Z_h$ is total occupation time summed over sites of heights in $[h-A,h]$ by paths from $o$ confined to $\{H\le h\}$. No bound on the number of sites at any height is assumed.

### Upward trials

Fix $\varepsilon>0$ tending neither with $h$ nor with trial number, small enough that $\varepsilon<\delta(\alpha+\varepsilon)$. By (3) choose $L$ so large that, with $b=e^{-(\alpha+\varepsilon)L}$,
$$
 p(L)>b,\qquad
 e^{L+r} b^{L/(L+r)}<1 .\tag{5}
$$
In a ball of fixed radius $R$ and before a fixed time $T$, the probability of reaching relative height $L$ is still greater than $b$ for every starting type. This follows by increasing $R,T$, by nonexplosion and the finite number of orbits. Start a trial from one site. Explore in this ball up to the first such hit or the time limit. Thin successes, with an independent random decision depending only on starting type, so that the probability of a retained hit equals $b$. Its position is unique almost surely since a first crossing uses one arrow. It has height increment in $[L,L+r]$. A subsequent trial starts from the selected site at the stopping time, with fresh clocks and fresh thinning randomness.

Let $P(x,y)$ be the subprobability kernel of a retained hit at $y$ from $x$, integrating over delays. The row sums of $P^j$ equal $b^j$. The kernel is diagonally invariant. By (2),
$$
 \sup_y\sum_x P^j(x,y)\le k e^{j(L+r)} b^j .\tag{6}
$$
Indeed every endpoint lies at relative height at most $j(L+r)$.

### Keeping the test clocks fresh

Let $U$ consist of sites from which there is a path of at most $R$ edges, staying strictly above $h$, to a site of height greater than $h+rR$. Include zero-length paths. Every radius-$R$ ball about a site of height greater than $h+rR$ lies entirely in $U$, since one can follow a shortest path back to its center. For each $y\in U$ choose a witnessing path to a high site $y_*$ as above. Its vertices all lie in $U$ by taking suffixes.

Run the lower process $\eta_t$ from $o$ in the complement of $U$. Let $\partial$ consist of sites of this complement with a neighbor in $U$. For each $x\in\partial$ select one such neighbor $y(x)$. Then
$$
 h-r < H(x)\le h+rR,\qquad h<H(y(x))\le h+rR+r .
$$
Put $B=\int_0^\infty |\eta_t\cap\partial|\,dt$. Conditional on the lower clocks, the arrows from occupied $x\in\partial$ to $y(x)$ form a Poisson process of attempts with intensity $c$ on this occupied space-time set. The internal clocks of $U$ are independent of them and of the lower process.

An attempt at $(x,t)$ starts at $(y(x),t)$. First take a unit of time to force a path to $y(x)_*$ along the chosen witnessing path, forbidding recoveries there and scheduling the required arrows in order. This succeeds with probability bounded below by a fixed positive constant because the number of edges is bounded. Then run $n$ successive upward trials, requiring all to succeed. They use only internal clocks of $U$. The chance of success of an individual attempt is between $c_1 b^n$ and $b^n$, and success implies a path from $o$ to height at least $h+nL$.

### A pair estimate for attempts

The following estimate accounts for the shared diagram inside $U$. Let $Q_n$ count successful attempts, using independent thinnings for every attempt and trial. Conditionally on the lower process,
$$
 \mathbb E[Q_n\mid\eta]\ge c_2 B b^n,\qquad
 \mathbb E[Q_n^2\mid\eta]\le C\big[B b^n+(B b^n)^2\big].\tag{7}
$$
One may first restrict entry arrows to a finite time interval, with the corresponding truncated $B$. All sums and integrals over pairs of distinct attempts then use the second factorial moment formula for independent Poisson entry clocks.

Here are the details of the interaction term. For each attempt regard the initial unit as stage $0$, centered at $y(x)$, followed by stages $1,\ldots,n$ centered at the respective starts of the trials. Each uses clocks inside its radius-$R$ ball for at most $T_*=\max(1,T)$. A stage is active only from its launch to the stopping time that decides it. A launch at stage $i$ has probability at most $C b^i$ and its center $z$ satisfies
$$
 h+iL-C\le H(z)\le h+i(L+r)+C .\tag{8}
$$
Constants here and below may depend on $L,R,T,b$ but never on $n,h$.

For a fixed site $z$ and time $s$, sum over all possible second starting sites $x'\in\partial$ and integrate over starting times $t'\ge0$ the probability of launching stage $j$ within distance $2R$ of $z$ and within $T_*$ of $s$. The result is at most
$$
 C e^{j(L+r)} b^j .\tag{9}
$$
To see the time factor, translate a single attempt's launch delay by $t'$. Its distribution relative to $t'$ is independent of $t'$, so integration contributes at most $2T_*$ times the probability with no time requirement. The stage-zero centers and the selected high sites each have bounded multiplicity as functions of $x'$, by the bounded radii. Stage $j\ge1$ then uses $j-1$ completed upward trials. Apply (6) to each site in the radius-$2R$ ball, absorbing the missing step in the fixed constant. For $j=0$ bounded multiplicity alone suffices.

For two fixed possible attempts, couple them to independent explorations up to the first time that two simultaneously active stages have intersecting balls. This time is the later of the two launches. Indeed until then the active clock sets at every instant are disjoint. Reveal clocks chronologically only during active stages, stopping each at its actual decision time. Independent increments give the same joint law up to that encounter in the independent and common diagrams. This argument does not require disjointness between an active ball and a previously completed ball. It uses only finitely many launches and finite balls. Simultaneous launches can be put in a fixed order.

With no encounter the contribution to joint success is bounded by the independent product $b^{2n}$. At a first encounter of stages $i,j$, condition on the histories up to the later launch, before revealing its new clocks or thinning decisions. Both succeeding requires at least that the newly launched attempt completes its remaining stages. The conditional probability is at most $b^{n-\max(i,j)}$ by fresh future clocks. The probability of the encounter itself is bounded by the probability in the independent diagrams that those two stages launch with centers within $2R$ and launch times within $T_*$. We can drop the condition about earlier stages for this last upper bound.

Fix the first input $(x,t)$ and sum and integrate over second inputs, enlarging to all sites in $\partial$ and all nonnegative times for the encounter term. By independence, (9) and the launch probability of stage $i$, the contribution for stages $i,j$ is at most
$$
 C b^{n-\max(i,j)}b^i e^{j(L+r)} b^j
 = C b^n e^{j(L+r)} b^{\min(i,j)}.
$$
By (8), intersecting balls require
$$
 jL/(L+r)-C\le i\le j(L+r)/L+C .
$$
Thus the sum over all $i,j$ is at most
$$
 C b^n\sum_{j\ge0}(j+1)\big(e^{L+r} b^{L/(L+r)}\big)^j
 \le C' b^n
$$
by (5). Integrate over first inputs, add the independent product term and the diagonal contribution, and (7) follows.

### Removing the boundary restriction

By conditional Cauchy–Schwarz, (7) gives a lower bound $c_3\min(B b^n,1)$ on the chance of at least one success, first with finite entry horizon and then by increasing it. Since success gives the upward hit, (3) together with the trivial bound one for $h=n=0$ implies
$$
 \mathbb E \min(B,b^{-n})
 \le C e^{-\alpha h+\varepsilon n L} \qquad(n\ge0). \tag{10}
$$

Let $Y$ be the time-integrated occupancy of heights $[h-A,h]$ in the lower process $\eta$. It dominates $Z_h$ since $U\subseteq\{H>h\}$. Every vertex $z$ in these heights can reach some $x_z\in\partial$ through the complement of $U$ by a path of bounded length. Indeed choose, for each orbit, a finite path gaining more than $A+rR$ in height, translate it to $z$, and stop immediately before first entering $U$. The map $z\mapsto x_z$ has bounded multiplicity. If $z\in\eta_t$, the conditional probability given the past that $x_z\in\eta_{t+1}$ is uniformly positive, by scheduling arrows and forbidding recoveries on this bounded path.

Stop counting the sites contributing to $Y$ when their cumulative occupation reaches a fixed $M>0$. Count among these only the site-times $(z,t)$ for which $x_z\in\eta_{t+1}$. The expectation of this last integral is at least $c_4\mathbb E(Y\wedge M)$, since the cutoff indicator at $t$ is known at $t$. The integral is bounded by $M$ and by $C B$ by bounded multiplicity. Hence (10) also holds for $Z_h$ in place of $B$, up to a constant. Moreover $\Pr(Z_h>0)\le C_A e^{-\alpha h}$ by the upward hit estimate. Splitting at $1,b^{-1},b^{-2},\ldots$, we obtain
$$
 \mathbb E Z_h^{\,1-\delta}
 \le \Pr(Z_h>0)+\sum_{n\ge0} b^{n\delta}\mathbb E (Z_h\wedge b^{-n-1})
 \le C_{A,\delta}e^{-\alpha h}
$$
by $\delta(\alpha+\varepsilon)>\varepsilon$. This proves (4).

## 3. A first-moment estimate

Fix $0<\eta<1/3$ and work at $\lambda<c$. Constants below are independent of $\lambda$. For $l\in\mathbb Z$ let
$$
 a_l=\max_x\int_0^\infty\sum_{y:\ |h_x(y)-l|\le1}
                  \tau_t^\lambda(x,y)\,dt,\qquad
 F=\sup_{l\ge0} e^{-\eta l} a_{-l}.
$$
We have $1\le F<\infty$ by the initial lifetime and subcritical integrability. By (2) and time reversal, $a_l\le k e^{1-l}a_{-l}$ for $l\ge0$. Thus for any fixed width $w$ and any real $l$ the mean occupation of $[l-w,l+w]$ in relative height from any singleton is bounded by
$$
 C_w F f(l),\qquad
 f(l)=\exp\{-\max(l,0)+\eta |l|\} .\tag{11}
$$
Indeed cover by a bounded number of the unit layers.

Take an integer $w>r+3$ and let $b_j$ be the maximum mean occupation of $[j-w,j+w]$ from a singleton by paths confined below or at relative height $j+w$, for $j\ge0$ integral. Write $X_j$ for the corresponding random occupation for an arbitrary starting vertex. By monotonicity, (4) with $A=2w$ gives
$$
 \mathbb E X_j^{\,1-\delta}\le C e^{-j}\qquad(0<\delta<1).
$$
We claim also
$$
 \mathbb E X_j^2 \le C F^3 e^{-(1-\eta)j}.\tag{12}
$$

To prove (12), it suffices to use the unrestricted process and its occupation of the same layer through a fixed time $t$. Take the martingale predicting this occupation given the history through each time $s\le t$. Its value is the already accumulated integral plus the expected remaining integral from the current set. At a recovery of a site $z$ of height in $[l,l+1)$ its jump has absolute value at most $C F f(j-l)$ by additivity and (11), since all lost sites are among the descendants of $z$. The same bound holds at an arrow out of $z$ since the destination's height differs from that of $z$ by at most $r$. The variance is the expected integrated rate of squared jumps. This identity follows first in finite boxes by the jump martingale formula and then the variance bound passes to the limit by pure birth domination at fixed $t$. The total event rate per occupied site is at most $1+cD$. Integrating the expected population in each unit layer by (11) and adding the squared mean, the second moment is at most
$$
 C F^2 f(j)^2+C F^3\sum_{l\in\mathbb Z} f(l) f(j-l)^2
 \le C' F^3 e^{-(1-\eta)j}.
$$
The last sum splits into geometric series on $l<0$, $0\le l\le j$ and $l>j$. On the last range the ratio is $e^{-(1-3\eta)}<1$. Let $t$ tend to infinity to obtain (12).

By Hölder interpolation between the moments of orders $1-\delta$ and $2$,
$$
 b_j\le C F^{3\delta/(1+\delta)}
       e^{-(1-\eta')j},\qquad
 \eta'=\frac{\eta\delta}{1+\delta}. \tag{13}
$$

## 4. Splitting at the highest layer

For $m\ge0$ integral let $R_m(z,y)$ be the integrated two-point kernel from $z$ to $y$ restricted to paths staying below or at height $H(z)+1$, with the additional endpoint requirement $|h_z(y)+m|\le2$. The column sums are at most $b_m$. Indeed reverse the paths: from $y$, the endpoint $z$ is at relative height in $[m-2,m+2]$ and the cap is at most $m+3$. Equation (2) gives
$$
 \sup_z\sum_y R_m(z,y)\le k e^{m+2} b_m .\tag{14}
$$

For a path from $x$ to a target at relative height $-m\pm1$, let $j$ be the integer part of the highest height reached, measured from $x$. If $j=0$, the path is counted by $R_m$. If $j\ge1$, consider its first arrow crossing relative height $j$. The tail has relative height in $[j-r,j]$ and all previous heights are at most $j$. The head $z$ has height in $[j,j+1)$, so the remaining path lies below $H(z)+1$ and its endpoint satisfies the restriction for $R_{j+m}$. Summing over all candidate crossing arrows, integrating over their times and the remaining durations, and using independence of the past and future at an inserted arrow yields
$$
 a_{-m}\le C e^m b_m+C\sum_{j\ge1} b_j e^{j+m} b_{j+m}. \tag{15}
$$
This is an upper bound by counting all witnesses satisfying the two separate path conditions. The rate sum over arrow heads at each candidate tail is at most $cD$, and (14) controls every such head. No independence conditioned on the highest layer is used.

Choose $0<\delta<1/5$. By (13), (15) and $2\eta'<1$,
$$
 a_{-m}\le C F^{6\delta/(1+\delta)} e^{\eta'm}
        \left(1+\sum_{j\ge1} e^{-(1-2\eta')j}\right).
$$
Since $\eta'<\eta$, taking the weighted supremum gives $F\le C' F^{6\delta/(1+\delta)}$. The exponent is strictly less than one. Hence $F$ is uniformly bounded as $\lambda\uparrow c$. By monotone convergence (11) holds also at $c$ with a fixed constant. Given $0<a<1$ take $\eta<\min(a,1-a,1/3)$ and sum (11) over layers with weights $e^{al}$. This proves (1).

Finally, define $M_a^\lambda(t)=\sup_x\sum_y\Delta(x,y)^a\tau_t^\lambda(x,y)$. This is submultiplicative by the cocycle identity and the Markov property. It is integrable at $c$ since there are finitely many starting types. At some fixed time it is therefore strictly less than one. That inequality persists at a slightly larger rate by continuity, using the ordered-walk bound with an extra factor $e^{ar}$ per arrow. This proves exponential decay of $M_a^\lambda(t)$ uniformly for $\lambda$ up to some rate above $c$, and completes the proof.

## 5. Consequences for global and local survival

Write $c_{\mathrm{loc}}$ for the infimum of rates with a positive probability of occupation of the starting site at arbitrarily late times. For any fixed target site $y$, the probability of occupation at time $t$ from a fixed seed $x$ is bounded by $\Delta(x,y)^{-a}M_a^\lambda(t)$. For some $\lambda>c$ the exponential estimate above therefore gives a finite integral for each neighbor of the starting site. The expected number of arrows back into that site from occupied neighbors is finite. Almost surely there are only finitely many such arrivals, and every occupation eventually ends at a recovery. By monotonicity this proves
$$
 c<c_{\mathrm{loc}} .
$$
In the intervening range survival is possible even though any particular finite set is eventually vacant.

With $w(x)=\Delta(o,x)^{1/2}$, symmetry and the weighted Schur bound give $\|\tau_t^\lambda\|_{2\to2}\le M_{1/2}^\lambda(t)$. The integral of the **squared** operator norm at $c$ is finite as well. In the transitive case the [operator proof](OPERATOR.md) turns this fact into a comparison of the critical potential to the number of occupied sites.
