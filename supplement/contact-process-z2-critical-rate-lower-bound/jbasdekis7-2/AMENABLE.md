# Finite cluster tails detect amenability in the supercritical process

Let $G$ be an infinite connected undirected simple graph of finite maximum degree $D$, with finitely many vertex orbits. Use the symmetric contact process with arrow rate $\lambda>0$ in each direction on every edge and recovery rate one. Write $c$ for the threshold for global survival and $A$ for a finite nonempty start. Let $K_s$ count all recovery and outgoing arrow rings on occupied sources up to time $s$, including blocked arrows. Write $K=K_\infty$, finite on extinction and infinite on survival.

**Theorem.** For some $\gamma>0$ we have
$$
 \mathbb E_\lambda^A[e^{\gamma K};\,K<\infty]<\infty \tag{1}
$$
if and only if either $\lambda<c$, or $\lambda>c$ and $G$ is nonamenable. In the latter case there are $\gamma,\eta>0$ independent of the finite start such that
$$
 \mathbb E_\lambda^A[e^{\gamma K};\,K<\infty]\le e^{-\eta |A|}. \tag{2}
$$
In particular on every nonamenable graph here the survival probability is real analytic throughout the supercritical interval. On an amenable graph the exponential moment obstruction above the threshold concerns this particular count. It need not obstruct analyticity in the rates.

We call $G$ nonamenable when there exists $b>1$ with $|N_1(A)|\ge b|A|$ for every finite nonempty $A$, where $N_l(A)$ is its closed distance-$l$ neighborhood. Then $|N_l(A)|\ge b^l |A|$. In the amenable case, given any fixed radius $l$ one can take finite nonempty sets with the fraction of sites whose radius-$l$ ball is not contained in the set arbitrarily small. Indeed such sites lie within distance $l$ of a vertex of $N_1(A)\setminus A$, and degrees are bounded.

## 1. A finite-time growth test

We first prove that at $\lambda>c$ on a nonamenable graph as above there exists $T<\infty$ such that
$$
 \mathbb E_\lambda^A|\xi_T|\ge 4 |A|\quad\text{for every finite }A. \tag{3}
$$
The distinction between uniform growth from arbitrary finite sets and growth of the mean from a single vertex matters in this test.

### Unimodular case

Suppose a quasi-transitive symmetry group is unimodular. Use its finite-orbit mass transport weights $w_i>0$, normalized to sum to one, so that
$$
 \sum_i w_i\sum_y P(o_i,y)=\sum_i w_i\sum_y P(y,o_i)
$$
for every nonnegative diagonally invariant kernel $P$, with representatives $o_i$ of the $k$ orbits. See [Hutchcroft, Section 3.6](https://arxiv.org/pdf/1804.10191v3). Write $\rho_*>0$ for the minimum singleton survival probability.

For any fixed $l$, a singleton process at a sufficiently large deterministic time $T$ contains a full ball of radius $l+k$ somewhere with probability at least $\rho_*/2$, uniformly over singleton starts. Indeed on survival the population at integer times tends to infinity. For each fixed size bound, whenever at most that many sites remain there is a uniform chance of extinction by the next integer time. At time $T-1$ a large population supplies arbitrarily many sites whose radius-$(l+k)$ balls are disjoint, by bounded degree. In the next unit, within each ball one can suppress recoveries and force a sequence of arrows filling the ball, independently across disjoint balls with common positive lower probability. This proves the assertion by taking $T$ large and using the finite number of types.

For each orbit $i$, on finding such a ball select uniformly among all type-$i$ vertices whose radius-$l$ ball is full. This selection is possible since the distance to any orbit is at most $k-1$. Let $P_i(z,y)$ be the probability of success with selected center $y$ for the process started from $z$. The kernel is invariant and has row sums at least $\rho_*/2$. Mass transport gives, for $y$ of type $i$,
$$
 \sum_z P_i(z,y)\ge \rho_* /(2 w_i).
$$
By path reversal,
$$
 \mathbb E_\lambda^A |\xi_T|
 =\sum_z\Pr_\lambda^{\{z\}}(\xi_T\cap A\ne\varnothing)
 \ge \frac1k\sum_i\sum_{y\in N_l(A)}\sum_z P_i(z,y)
 \ge \frac{\rho_*}{2k}|N_l(A)|.
$$
Here each successful center in $N_l(A)$ witnesses a hit and at most $k$ centers are selected for one start. Taking $l$ large proves (3).

### Nonunimodular case

Use the [linear comparison for nonunimodular graphs](networks/QUASI.md), a consequence of [the tilted susceptibility bound](networks/TILT.md). At $c$ the increasing harmonic function $h$ constructed from the normalized integrated means has diminishing increments and
$$
 \alpha|A|\le h(A)\le |A|,\qquad
 L(A):=\sum_{y\in A}[h(A)-h(A\setminus\{y\})]
 = c\sum_{x\in A,\,z\sim x}[h(A\cup\{z\})-h(A)]
$$
for some $\alpha>0$. In particular $G_\lambda h=(\lambda/c-1)L$, so $f(u)=\mathbb E_\lambda^A h(\xi_u)$ is nondecreasing with derivative $(\lambda/c-1)\mathbb E_\lambda^A L(\xi_u)$. The generator calculation is justified by linear population domination on finite intervals.

Take $l$ with $\alpha b^l\ge 3$. For $1\le u\le2$ use the local isolation events in [the stopped variance proof, Section 2](networks/TREE.md). For each $y\in N_l(A)$ take a path of length at most $l$ from $A$ to $y$. Suppress arrows incident to this path except for the prescribed steps in consecutive slots of the first half-unit. Protect all path vertices up to the half-unit, protect $y$ through $u$, and require all other path vertices to recover in the second half-unit. These individual events have probabilities at least a common $p>0$. On the event for $y$, the occupied set at $u$ is $B\cup\{y\}$, where $B$ is the independent process in the exterior from the exterior part of $A$. It is dominated by the unconditioned process from $A$.

Thus the expected contribution of the recovery term at $y$ to $L(\xi_u)$ is at least $p\mathbb E_\lambda^A[h(\xi_u\cup\{y\})-h(\xi_u)]$ by diminishing increments. Summing gives
$$
 \mathbb E_\lambda^A L(\xi_u)\ge p[h(N_l(A))-f(u)]\ge p[3|A|-f(u)].
$$
If $f(2)<2h(A)$ this lower bound is at least $p h(A)$ throughout $[1,2]$. Hence
$$
 f(2)\ge (1+\min(1,p(\lambda/c-1)))h(A).
$$
Iteration and the linear comparison give (3).

## 2. An exponential tail from uniform growth

Suppose (3) holds. For an integer $l$ restrict attention to the endpoints at time $T$ reached from $A$ by paths using at most $l$ arrows. Denote their number by $Y$. The expected number omitted is at most $|A|\sum_{j>l} (D\lambda T)^j/j!$ by ordered walks. Fix $l$ such that $\mathbb E Y\ge3|A|$.

Each indicator in $Y$ uses only clocks internal to the radius-$l$ ball about its endpoint, and there are at most $V|A|$ indicators, with $V=\sup_x |B_l(x)|$. Color the endpoints with $J=\sup_x|B_{2l}(x)|$ colors so same-color balls are disjoint. Hoeffding's bound for each independent color class and Hölder across colors give
$$
 \mathbb E e^{-u|\xi_T|}\le\mathbb E e^{-uY}
 \le \exp\{-3u|A|+Ju^2 V |A|/8\},\qquad u\ge0. \tag{4}
$$
For the update count we have
$$
 \mathbb E e^{u K_T}\le e^{C u|A|}\qquad(0\le u\le u_0) . \tag{5}
$$
Indeed the process counting every update as an additional particle, at rate $1+D\lambda$ per particle, dominates the update count by its number of births. Its time-$T$ size is a sum of $|A|$ independent geometric variables, giving (5) with some $C<\infty$, $u_0>0$.

Take $\eta>0$ small and then $\gamma>0$ sufficiently small. Cauchy–Schwarz with (4)–(5) gives
$$
 \mathbb E_\lambda^A e^{\gamma K_T-\eta|\xi_T|}\le e^{-\eta|A|}.
$$
Iterate by the Markov property, count only configurations extinct by time $nT$, and let $n\to\infty$. This proves (2).

## 3. Subcriticality and the critical point

If $\lambda<c$, choose $T$ so that the ordinary expected size from each singleton at time $T$ is below $1/4$, using [the susceptibility criterion](networks/GROWTH.md). For small $\eta>0$ and then small $\gamma>0$, $\mathbb E e^{\gamma K_T+\eta|\xi_T|}\le e^{\eta/2}$ from each singleton, by (5) and differentiation in $\eta$ at zero. The independent-copy domination of [the regeneration proof, Section 2](RENEWAL.md) works for all the vertex types, giving an upper bound $e^{\eta|A|/2}$ for this expectation from $A$. Iteration proves $\mathbb E e^{\gamma K}\le e^{\eta|A|}$.

If the process dies out at $c$, the expected total update count is infinite. Indeed the integral of the singleton expected population diverges by [the susceptibility criterion](networks/GROWTH.md), for at least one type and hence all types by fixed-time reachability. The recovery count alone has expectation equal to the integrated population. This rules out (1).

On a nonamenable graph as here the process dies out at $c$. In the unimodular case use $|N_l(A)|\ge b^l |A|$ in [the mass-transport expansion proof, Section 3](networks/GROWTH.md). In the nonunimodular case use [the linear comparison](networks/QUASI.md). The remaining case, possible survival at $c$ on an amenable graph, is covered by the following argument.

## 4. The obstruction on amenable graphs

Suppose $G$ is amenable and the minimum singleton survival probability $\rho_*$ is positive. We show that (1) fails by constructing repeated excursions with many updates at small exponential cost per update.

Fix an arbitrarily large time $T\ge2$. Choose $l\ge1$ such that $\sum_{j>l}(D\lambda T)^j/j!\le\rho_*/2$. Choose a finite nonempty set $F$ in which at most $|F|/T$ sites have a radius-$l$ ball not contained in $F$. Call these sites boundary sites and the rest interior sites. Use the process on $F$ with only its internal clocks, started full. For every interior $x$ and $s\in[0,T]$,
$$
 \Pr_\lambda^F(x\in\xi_s^{\mathrm{internal}})\ge\rho_*/2.
$$
Indeed reverse the paths and use survival from $x$ through $s$, subtracting the chance of reaching outside the ball by $T$. For boundary sites no recovery gives a lower bound $e^{-T}$ at time $T$. By positive association of the diagram,
$$
 \Pr_\lambda^F(\xi_T^{\mathrm{internal}}=F)
 \ge(\rho_*/2)^{|F|} e^{-|F|}.
$$

Let $J_T$ count internal arrows from occupied sources during this block, including blocked arrows. Each interior site has at least one internal neighbor, so
$$
 \mathbb E J_T\ge \lambda \rho_* |F| T/4,\qquad
 \mathbb E J_T^2\le (D\lambda |F| T)^2+D\lambda |F| T
$$
by compensation and domination by the total Poisson arrow count. By the second moment bound, $\Pr(J_T\ge a |F|T)\ge q$ with $a=\lambda\rho_*/8$ and $q>0$ independent of $T,F$. This event and ending full are increasing in arrows and decreasing in recoveries. In particular an extra arrow cannot remove a previous counted arrow. Positive association therefore gives a joint lower bound by the product. Positive association here follows, for example, by approximating the finitely many clocks by independent presence bits in short time slices, with error bounded by the probability of any multiple-mark slice.

Also suppress all outward arrows from $F$ during the block, independently of the internal evolution. This costs at most $D\lambda |F|$ in negative log probability, since only boundary sites have outward edges. Thus in the full process from $F$ a block ends with exactly $F$ and makes at least $a|F|T$ updates with probability at least $e^{-C |F|}$, with $C$ independent of $T,F$.

From any specified finite nonempty start $A$ one can force the state $F$ in one unit with positive probability, using paths in a finite connected set and final recoveries. After any number $m$ of successful blocks one can force extinction in one further unit with positive probability depending only on $F$. Hence for some $p(A,F)>0$ independent of $m$,
$$
 \Pr_\lambda^A(K\ge ma |F|T,\ K<\infty)
 \ge p(A,F)e^{-Cm|F|}.
$$
For any proposed $\gamma>0$ choose $T>C/(\gamma a)$ first and then send $m$ to infinity. This rules out (1) and finishes the theorem.

## 5. Analyticity and finite-update approximation

Whenever (1) holds, the extinction probability from $A$ is analytic in the rates. Sum over all update histories ending for the first time at the empty set. At state $B$ the probability of one specified event is its rate divided by
$$
 |B|+\lambda\sum_{x\in B}\deg(x).
$$
If the rates are allowed to vary individually, the denominator becomes the sum of all recovery rates and outgoing arrow rates over $B$. Under a complex perturbation of each positive base rate by relative magnitude at most $\epsilon<1$, the modulus of the history weight for $n$ events is at most $[(1+\epsilon)/(1-\epsilon)]^n$ times its base value. Choose $\epsilon$ so this base is less than $e^\gamma$. The series is then normally convergent, proving analyticity for any finite-dimensional choice of rate classes. The same conclusion holds for the survival probability by subtraction.

For the homogeneous rate $\lambda$ the survival probability on any nonamenable graph considered here is therefore real analytic on $(c,\infty)$, with the unique failure of analyticity on $(0,\infty)$ at $c$, since it vanishes below $c$ and is positive above it. In either regime admitting (1), approximating survival by $\Pr(K>n)$ has exponentially small error. The finite calculation uses only balls of radius $n$ about the starting sites. The result is qualitative in $\lambda$ and does not give uniform exponential convergence up to $c$.

## 6. Consequence for singleton returns on transitive graphs

On transitive graphs use the radius $R(\lambda)$ of the [first singleton return series](RENEWAL.md). A finite positive singleton return on update $n$ followed immediately by recovery gives extinction on update $n+1$ with conditional probability $1/(1+D\lambda)$. Thus (1) implies $R(\lambda)>1$. At $c$ we have $R(c)=1$ by the renewal argument.

On amenable graphs with survival, the blocks of Section 4 can end by forcing a singleton instead of extinction. Therefore the generating function for the probabilities of a singleton at step $n$ has radius one. To see this directly, the event of a singleton after the blocks gives some step $n\ge ma|F|T$ at which the state is a singleton, with probability at least $p(A,F)e^{-Cm|F|}$. The sum of the singleton probabilities over such steps is at least this value. Starting from a singleton, their generating function including step zero is $1/(1-\sum_{n\ge1}f_n(\lambda)z^n)$ by the first return decomposition. If $R(\lambda)>1$, the denominator remains positive for some real $z>1$ since the return probability at one is strictly below one. This contradicts the block bound by taking $aT\log z>C$. Consequently
$$
 \{\lambda>0:R(\lambda)=1\}=
 \begin{cases}
 \{c\}, & G\text{ nonamenable},\\
 [c,\infty), & G\text{ amenable}.
 \end{cases}
$$
