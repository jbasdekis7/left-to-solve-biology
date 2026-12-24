# Effective intervals and finite cluster tails with directed rates

Consider an infinite bounded-degree strongly connected directed graph without loops and with at most one edge per ordered pair. Let a unimodular group of symmetries have finitely many vertex and edge orbits. The rate on an edge of type $i$ is $\lambda b_i$ and the recovery rate at type $j$ is $d_j$, with $b_i,d_j>0$. The underlying undirected graph has maximum degree $D$. Write $c$ for the global survival threshold, $c^\dagger$ for the corresponding threshold of the reversed arrows, and $K$ for the number of updates from occupied sources, including blocked arrows, up to extinction. We consider nonempty finite starts.

* The two thresholds are equal.
* If $|N_1(A)|\ge b |A|$ for all nonempty finite $A$, with $b>1$ and $N$ the undirected neighborhood, extinction holds at $c$. We give an explicit modulus for computing $c$ from finite labeled balls, rates, vertex types and the expansion bound. With rational data the algorithm uses only exact rational finite systems. This needs no operator test.
* In this expanding case the survival probability is real analytic away from the critical surface, also under simultaneous changes of all the positive rates. The finite part of $K$ has an exponential moment at every $\lambda\ne c$ and has none at $c$. On an amenable graph it has an exponential moment precisely at $\lambda<c$.

Here unimodularity is used through the type weights $w_i>0$ summing to one and the mass-transport identity of [the expansion argument](GROWTH.md). Our directed calculation pairs forward and dual processes. We use the [finite cluster argument](../AMENABLE.md) for the homogeneous symmetric case.


## 1. The critical value and the two potentials

The thresholds are positive by branching comparison, with
$$
 c\ge c_-=\min_j d_j/(D\max_i b_i).
$$
They are finite as well. Each directed graph has a simple infinite directed ray by local finiteness and strong connectivity. On its consecutive vertices $x_j$, mark a test at $(j,n)$ successful when there are no recoveries at $x_j,x_{j+1}$ during $[n\Delta,(n+1)\Delta]$ and at least one forward arrow on that edge. From an occupied $x_j$ this gives both children at the next time. The failure probability can be made arbitrarily small by taking $\Delta$ small and then $\lambda$ large. For a fixed family of $l$ tests a single parity of $j$ supplies at least $l/2$ independent tests. Identifying $(j,n)$ with $(j,n-j)$, the oriented square contour argument of [the four-sector construction](../QUARTERS.md) applies. Indeed for a finite reached set a surrounding simple contour of length $m$ has $m/2$ outgoing sides from at least $m/4$ distinct failed tests. Each prescribed contour thus costs at most the failure probability to power $m/8$, and summing over at most $m3^m$ possibilities gives less than one for small enough failure probability. Infinite reach implies survival.

Let $X_\lambda(A)$ be the expected integrated population from $A$, and $X_*$ its maximum over singleton starts. For $\lambda$ below the threshold for finite susceptibility, normalize $X_\lambda$ by $X_*$. The construction of [Section 1 of the expansion argument](GROWTH.md) applies with the given rates. Indeed finite $X_*$ implies the maximum singleton mean is integrable by the finite number of orbits, and hence less than one at some time. This strict condition is open by finite-time continuity and implies exponential decay by submultiplication. Thus $X_*$ diverges on approaching the finiteness threshold $c_0$ from below. A subsequential limit $h$ of the normalized functions is harmonic at $c_0$, increasing with increments in $[0,1]$ and maximum singleton value one.

Write $k$ for the number of vertex orbits and $J=k-1$. For a common lower bound for singleton values use
$$
 a=\left(\frac{c_-\min_i b_i}{c_-\min_i b_i+\max_j d_j}\right)^J .
$$
One can reach a vertex in the maximizing orbit along a directed path of length at most $J$ by lifting a shortest path on types. Stop the harmonic function at success or first failure, requesting the next arrow before recovery of the current vertex. This yields $h(\{x\})\ge a$ by nonnegativity. Harmonicity also gives, for $z=c_0/\lambda<1$, that $z^{h}$ is superharmonic at $\lambda$. Apply the chord bound of [that argument](GROWTH.md) to each increment and use the balance of the total recovery loss and the total arrow gain at $c_0$. Consequently
$$
 \rho_\lambda(A)\ge 1-(c_0/\lambda)^{h(A)},\qquad
 \max_x\rho_\lambda(\{x\})\ge 1-c_0/\lambda .
$$
Hence $c_0=c$. The same statements hold separately for the dual process.


Apply mass transport to $P_t(x,y)=\Pr_\lambda^{\{x\}}(y\in\xi_t)$, and use $P_t^\dagger(y,x)=P_t(x,y)$. The weighted averages of the singleton means are equal. Their time integrals are finite simultaneously by positivity of all type weights. Thus $c=c^\dagger$, including on amenable graphs.

## 2. A finite enclosure under expansion

Assume the expansion bound with $b>1$. At $\lambda<c$ transport from $x$ to $y$ the probability that the **dual** process from $x$ at time $t$ meets the undirected ball $B_R(y)$. The incoming sum is the forward mean from the ball and the outgoing sum is the expected size of the $R$-neighborhood of the dual state from $x$. Its lower bound is $b^R$ times the dual mean. Integrate, equate the weighted dual and forward integrated singleton means as above and divide by the forward $X_*$. Passing to the limit gives
$$
 \sum_i w_i h(B_R(o_i))\ \ge\ b^R\sum_i w_i h(\{o_i\})\ \ge\ a b^R .
$$
Every ball of radius $R+J$ includes a radius-$R$ ball of a maximizing type for the left side. Therefore the probability of ever filling **any** such larger ball from one site at $c$ is at most $1/(a b^R)$ by the nonnegative martingale inequality.

Here is a size rule using only finite data. Let $n\ge1$, $\epsilon=2^{-n}$, take $R$ with $a b^R\ge4/\epsilon$, and put $s=R+J$. For each representative $x$ find a finite outward directed tree rooted at $x$ containing $B_s(x)$, with additional vertices allowed. Strong connectivity ensures termination of breadth-first search. Take $V$ to be the largest tree size. With time rescaled to give arrow rates $b_i$, set
$$
 d^*=\max_j d_j/c_-,\quad B=D\max_i b_i,\quad
 p=4^{-\lceil Vd^*\rceil}
 \left(\frac{\min_i b_i}{V+\min_i b_i}\right)^V .
$$
From a nonempty start a unit interval fills a radius-$s$ ball with probability at least $p$ at criticality. Suppress all recoveries on a chosen tree from an occupied vertex and require one edge arrow per consecutive slot of length $1/V$ in an order from root to leaves. Hence with
$$
 T=\lceil4/(p\epsilon)\rceil,\qquad l=\lceil 6 B T\rceil+n+3
$$
the chance of nonextinction at $T$ from one site is at most $1/(ab^R)+(1-p)^T<\epsilon/2$. This proves critical extinction. Ever reaching undirected distance $l$ has probability less than $\epsilon$ at criticality, since reaching by $T$ needs $l$ chronologically ordered arrows from the seed and $(BT)^l/l!\le 2^{-l}$.

Let $u_n$ solve the equation that the maximum over singleton representatives of the probability of reaching undirected distance $l$ is $\epsilon$ at rate $u_n$. The linear system stopped on reaching that distance or extinction is finite and transient at every finite rate. Its entries use the directed arrows and the actual recovery rates. The distance is reachable because some directed path reaches it. The probability goes from zero to one as the common arrow multiplier goes from zero to infinity, by following such a path for the latter limit. It is nondecreasing by coupling and rational as a function of the multiplier, so strictly increasing. The maximum has the same strict monotonicity and continuity. The result is the finite bracket
$$
 \boxed{(1-2^{-n})u_n\le c<u_n}.
$$
Indeed survival requires exit, so the maximum survival bound of Section 1 supplies the lower endpoint. Bisection and rational linear algebra suffice to enclose $u_n$ at any precision for rational data. Neither the type weights nor a global bound on the lengths of the directed detours are needed as numerical inputs.


## 3. Update tails and analyticity

Below criticality use exponential decay of the maximum singleton mean and the finite-time exponential moment for the number of updates, obtained from a pure birth process with rate at most $\max_j d_j+\lambda B$ per particle, where $B=D\max_i b_i$. As in [the finite cluster proof, Section 3](../AMENABLE.md), choose $T$ with every singleton mean below $1/4$. Use independent singleton copies to dominate the counts and population, keeping one source owner when several copies occupy a site. For sufficiently small $\eta>0$ followed by sufficiently small $\gamma>0$ this gives
$$
 \mathbb E^A[e^{\gamma K_T+\eta |\xi_T|}]\le e^{\eta |A|/2}.
$$
Iteration gives $\mathbb E^A e^{\gamma K}\le e^{\eta|A|}$.

Above criticality on an expanding graph the dual has positive survival from every type by Section 1. At a sufficiently large time $T$ a dual singleton process has probability at least half the minimum dual singleton survival $\rho_*^\dagger$ of containing a full undirected ball of radius $R+J$. Indeed on survival the size tends to infinity at integer times by the uniform extinction chance from bounded populations. At $T-1$ a large population supplies many disjoint finite filling trees as in Section 2 for the reversed edges. They have independent filling trials with a fixed positive probability at the chosen rate. This gives the stated bound by first taking the size cutoff large and then $T$ large.

On this event, select uniformly a full radius-$R$ center in each orbit, separately, using the finite set of possible centers. The selection kernels transport at least $\rho_*^\dagger/2$ in each row for each target type $i$, so their incoming mass on that type is at least $\rho_*^\dagger/(2 w_i)$. A selected center in $N_R(A)$ witnesses a dual hit on $A$. Counting each start at most $k$ times and using reversal,
$$
 \mathbb E^A|\xi_T|\ \ge\ (\rho_*^\dagger/(2k)) b^R|A|.
$$
Choose $R$ first with coefficient at least four. Section 2 of [the finite cluster proof](../AMENABLE.md) now gives
$$
 \mathbb E^A[e^{\gamma K};K<\infty]\le e^{-\eta |A|}
$$
for some $\gamma,\eta>0$. The omitted mean for paths longer than $l$ arrows is bounded using $\sum_{i>l}(\lambda BT)^i/i!$ per source. All the required independence and coloring arguments use undirected balls.

If the finite part of $K$ has an exponential moment, summing over extinct update histories proves local analyticity as in Section 5 of that proof. A complex relative perturbation at most $\delta$ of every positive rate multiplies the absolute weight of a length-$n$ history by at most $[(1+\delta)/(1-\delta)]^n$. This gives normal convergence for small enough $\delta$, also when several rate classes vary together. At $c$ analyticity even in $\lambda$ is impossible because survival vanishes below and is positive above. This rules out the exponential moment there regardless of critical extinction.

Finally on an amenable graph above $c$ use Section 4 of [the finite cluster proof](../AMENABLE.md) with the minimum **dual** survival in the interior occupancy estimate and the tail of ordered reverse walks bounded using $\lambda B$. Each interior site has at least one outgoing arrow at rate at least $\lambda\min_i b_i$, so the internal count has expectation at least $\lambda\min_i b_i\,\rho_*^\dagger |F|T/4$. Boundary recovery costs at most $\max_j d_j$ per site per unit time, and suppressing outward arrows costs at most $\lambda B$ per boundary site per unit time, both in negative log probability. The same full-to-full block estimate follows. An arbitrary prescribed finite nonempty state $F$ can be reached with positive probability from $A$ by finitely many directed paths followed by prescribed recoveries. Thus the block obstruction applies to every such $A$.
