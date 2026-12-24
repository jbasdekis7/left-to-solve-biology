# Regeneration, exponential moments and an exact critical series

Take the contact process on any infinite connected transitive simple graph of finite degree $D$, with unit recoveries and rate $\lambda>0$ on each ordered edge. Write $c$ for the global survival threshold, start at a fixed vertex $o$ and use natural logarithms. Count **updates** on occupied sources only. A recovery deletes its source, and an arrow adds its target, counting the update even if the target was already occupied. Put $A_j$ for the set just after update $j$, taking it empty after extinction. Write
$$
 K=\inf\{j\ge1:|A_j|=1\},\qquad f_n(\lambda)=\Pr_\lambda(K=n).
$$
An empty infimum is infinite. Each $f_n$ is a rational function determined by the radius-$n$ ball. At a nonempty state an update chooses a uniform source, then recovery with probability $1/(1+D\lambda)$ or one of the $D$ arrows with probability $\lambda/(1+D\lambda)$ each.

Define $R(\lambda)$ as the radius of convergence in $z$ of $\sum_{n\ge1}f_n(\lambda)z^n$. The series at one always sums to at most $D\lambda/(1+D\lambda)$ since the first site may recover immediately. Nonetheless,
$$
 \boxed{\displaystyle c=\min\{\lambda>0:R(\lambda)=1\}.} \tag{1}
$$
On any graph here of subexponential volume growth, $R(\lambda)=1$ for **every** $\lambda\ge c$. At any $\lambda>0$, writing $p=D\lambda/(1+D\lambda)$ and $p_c=Dc/(1+Dc)$ gives
$$
 0\le \log R(\lambda)
 \le p_c\log(p_c/p)+(1-p_c)\log[(1-p_c)/(1-p)]. \tag{2}
$$
Thus the exponential rate of this return tail goes to zero at least quadratically in the distance to $c$.

A second conclusion is analyticity of the exponentially weighted population growth throughout the ordinary subcritical interval, including spatial weights that make the weighted mean grow. On the integer lattices this gives [exponentially accurate paired polynomials at fixed nonzero tilt](RETURNS.md).

## 1. Directional growth and an eigenfunction

The unweighted case below needs no extra assumptions. To include spatial weights, let $\Phi:V\to\mathbb R^d$ with $\Phi(o)=0$, and assume a transitive group of automorphisms acts by translations in $\Phi$. Thus $\Phi(gx)-\Phi(x)$ is constant in $x$ for every group element $g$. Single-edge increments take only finitely many values. For the unweighted case take $\Phi=0$. For $t\in\mathbb R^d$ put
$$
 w(x)=e^{t\cdot\Phi(x)},\qquad S(A)=\sum_{x\in A}w(x),\quad
 M_{\lambda,t}(s)=\mathbb E_\lambda^{\{o\}} S(\xi_s),\quad
 r(\lambda,t)=\lim_{s\to\infty}s^{-1}\log M_{\lambda,t}(s).
$$
The limit exists by submultiplication from additivity and spatial covariance. It is finite by branching domination and at least $-1$ by the vertical path. It is convex in $t$ by Hölder and continuous jointly in $(\lambda,t)$ for positive $\lambda$. For the latter, changing recovery rate by $u>0$ decreases $r$ by at most $u$. For each endpoint select a witnessing path before adding recoveries. Its probability of avoiding the new marks is $e^{-us}$. Scaling all rates scales $r$ by the same factor. Together these observations bound changes in $\lambda$ uniformly on compact sets, as in [the growth derivative argument](networks/EIGEN.md). In particular
$$
 r(\lambda,0)<0\ \text{ for }\lambda<c,\qquad r(c,0)=0
$$
by the [susceptibility criterion](networks/GROWTH.md), since finite integrated mean is equivalent to a mean smaller than one at some time.

Write $r=r(\lambda,t)$. There exists an increasing function $h$ on finite configurations, with diminishing increments, satisfying
$$
 h(\varnothing)=0,\qquad
 \max_{x\in A}w(x)\le h(A)\le S(A),\qquad
 \mathbb E_\lambda^A h(\xi_s)=e^{rs}h(A). \tag{3}
$$
Use the maximum zero for the empty set. Moreover $h(gA)=w(go)h(A)$. To construct it, take the integrals of $\mathbb E^A S(\xi_s)$ against $e^{-us}ds$ for $u>r$, divided by the corresponding integral from $\{o\}$. They are finite by the definition of $r$. The denominator diverges as $u\downarrow r$ because $M_{\lambda,t}(s)\ge e^{rs}$. Monotonicity, the two bounds and diminishing increments follow by taking unions of descendants on a common diagram. Pass to a subsequential limit on all finite sets. The Markov property shifts the integral by $s$, giving (3) since the removed bounded interval has negligible mass and $S$ is an integrable majorant at fixed time. All finite-time weighted moments needed here are finite. The population and the number of updates on bounded intervals have an exponential moment by domination by a linear pure birth process that counts every update as a birth. The largest number of arrows on a path by time $s$ from a given vertex has upper tail at $l$ bounded by $(D\lambda s)^l/l!$ by ordered walks.

## 2. A path law and the return estimate

Use the Doob transform on paths up to time $s$ from a nonempty finite set $A$,
$$
 \frac{d\widehat{\Pr}^{\,A}}{d\Pr_\lambda^A}
 =e^{-rs}h(\xi_s)/h(A). \tag{4}
$$
This is consistent by (3). It never visits the empty set and is nonexplosive on bounded intervals by absolute continuity. At state $B$ each occupied-source event $b$, producing $B^b$, has transformed rate $q_b h(B^b)/h(B)$, where $q_b=1$ or $\lambda$. This includes blocked arrows. The total is $(1+D\lambda)|B|+r>0$ by the generator identity $G_\lambda h=rh$. The rates also follow by applying (4) to the first waiting time and event, so the transform is a Markov process with the usual exponential holding clocks.

**Return estimate.** If $\lambda<c$, for every $t$ the first positive singleton return from $o$ under (4) is almost surely finite and
$$
 \widehat{\mathbb E}^{\,\{o\}}\exp\{\delta(K+\tau)\}<\infty \tag{5}
$$
for some $\delta>0$, where $\tau$ is the physical time of update $K$.

Choose a fixed time $T>0$ with $M_{\lambda,0}(T)<1/4$. From a singleton at $o$ in the ordinary process let $Y=|\xi_T|$ and $Z=1+$ the number of updates during $[0,T]$. For sufficiently small $\eta>0$ and then sufficiently small $\gamma>0$,
$$
 b=\mathbb E e^{\eta Y+\gamma Z}\le e^{\eta/2},\qquad
 b'=\mathbb E[e^{\eta Y+\gamma Z}S(\xi_T)]<\infty .
$$
Use the moments in Section 1 and the derivative at zero in $\eta$ for the first inequality.

From $A$ of size $m$, run $m$ independent ordinary copies, one per starting site. Couple the process from $A$ so its final set lies in their union and its update count is at most the sum of theirs. Indeed keep one owner copy containing each occupied site of the coupled process. Use only that owner's clocks at the site for its updates. On a successful addition assign the source owner to the new site. On a recovery following the owner delete the site. Arrows to an already occupied site leave ownership unchanged. This preserves containment, and conditional on the joint past gives the required update rates.

With $Z$ now defined for the block from $A$, (3)–(4) therefore give
$$
 \widehat{\mathbb E}^{\,A}[e^{\gamma Z}e^{\eta|\xi_T|}]
 \le e^{-rT} b'b^{m-1}S(A)/h(A)
 \le C m e^{\eta m/2}. \tag{6}
$$
The first bound uses independence and spatial covariance for the weighted sum in each copy. This estimate needs only $S(A)/h(A)\le m$.

Choose $L\ge2$ so the last bound is below $e^{\eta m}$ for $m>L$. Sample at multiples of $T$. Until reaching size at most $L$, the exponential of $\gamma$ times the cumulative block cost $Z$, multiplied by the current $e^{\eta|\xi|}$, is a supermartingale. Hence the time to this region is finite and the exponential moment of the accumulated cost is at most $e^{\eta m}$, by bounded stopping and $Z\ge1$.

From any configuration of size at most $L$, take one block and then wait on this grid for size at most $L$ again. For its total cost $W$ we have $\widehat{\mathbb E}e^{\gamma W}\le C_L$ by (6) and the preceding stop. There is a uniform probability $p_0>0$ of ending this excursion at size one. In the first block keep a vertex of maximum weight alive, suppress all arrows out of the initial sites and require all other initial sites to recover. This has uniform positive probability, and on this event the density (4) is at least $e^{-rT}/L$. Thus the expectation of $e^{\gamma'W}$ on failure is at most
$$
 C_L^{\gamma'/\gamma}(1-p_0)^{1-\gamma'/\gamma}<1
$$
for small enough $\gamma'>0$, by Hölder. Summing the resulting geometric bound gives an exponential moment for the accumulated cost to a singleton. To ensure a positive update has occurred, start these blocks just after the first update from $\{o\}$ under (4). This is an arrow to a neighbor after an exponential wait of positive rate $1+D\lambda+r$. The resulting size is two. The first return in updates is no later than the successful grid observation. Each block cost controls the number of updates and the elapsed time divided by $T$. This proves (5).

## 3. An analytic renewal identity

A return history $b_1,\ldots,b_n$ specifies an update from an occupied source at each step. It starts at $\{o\}$, avoids singletons strictly between steps zero and $n$, and ends at $\{x\}$, with $X=\Phi(x)$. Let $m_{j-1}$ be the size just before step $j$. Define
$$
 \mathcal F(\lambda,t,u)=
 \sum_{\text{return histories}} e^{t\cdot X}
 \prod_{j=1}^n\frac{q_{b_j}}{(1+D\lambda)m_{j-1}+u}. \tag{7}
$$
For $\lambda<c$ it obeys
$$
 \mathcal F(\lambda,t,r(\lambda,t))=1. \tag{8}
$$
Indeed each term at $u=r$ is the corresponding transformed update probability, by telescoping the factors $h(B^b)/h(B)$. Now use (5).

This sum is analytic in a complex neighborhood of every such real triple. The denominators are bounded below there in absolute value by a constant times $m_{j-1}$ since $r\ge-1$. At a perturbation of norm at most $\epsilon$, each product with the tilt factor changes in absolute value by a multiplicative factor at most $e^{C\epsilon n}$ relative to the positive central term. Here $\|X\|\le Cn$. The exponential moment in (5) gives normal convergence. In particular $\partial_u\mathcal F=-\widehat{\mathbb E}\tau<0$ at the triple by the exponential waiting times. Continuity of $r$ and the analytic implicit function theorem give
$$
 \boxed{\displaystyle r(\lambda,t)\text{ is real analytic on }(0,c)\times\mathbb R^d.}
$$
Differentiation of (8) gives
$$
 v=\nabla_t r=\frac{\widehat{\mathbb E}X}{\widehat{\mathbb E}\tau},\qquad
 \nabla_t^2 r=\frac{\widehat{\mathbb E}[(X-v\tau)(X-v\tau)^\top]}
                      {\widehat{\mathbb E}\tau}. \tag{9}
$$
For instance at fixed $\lambda$ the perturbed sum equals the transformed expectation of $\exp\{(t'-t)\cdot X-(u'-r)\tau\}$. The Hessian is positive definite if the single-edge increments span $\mathbb R^d$. Two updates can go to a neighbor and recover either endpoint, so both displacement zero and every possible edge increment occur with positive probability.

## 4. The update series at criticality

If $\lambda<c$, take $t=0$. We have $r<0$ and each ordinary return probability in (7) at $u=0$ is bounded by its transformed value at $u=r$. Thus (5) gives $R(\lambda)>1$.

If $R(c)>1$, the normal convergence argument after (8) gives continuity of $\mathcal F$ in a neighborhood of $(c,0,0)$, now using the presumed exponential moment for the **ordinary finite-return** probabilities at $c$. As $\lambda\uparrow c$, $r(\lambda,0)\to0$. Equation (8) would give $\mathcal F(c,0,0)=1$, contradicted by the chance of immediate recovery. This proves (1) without any critical extinction assumption.

To get (2), take a sequence along which $f_n(c)^{1/n}\to1$. Until extinction the choice arrow versus recovery is a sequence of independent Bernoulli trials with arrow probability $p_c$. Complete it independently after extinction. Conditional on these choices the remaining randomness of the updates has no rate dependence. Histories with arrow fraction differing from $p_c$ by more than a fixed $\epsilon>0$ carry exponentially small total probability by the binomial tail bound. On the others the likelihood ratio for replacing $c$ by $\lambda$ is at least
$$
 \exp\{-n[p_c\log(p_c/p)+(1-p_c)\log((1-p_c)/(1-p))
       +\epsilon|\log(p(1-p_c)/(p_c(1-p)))|]\}.
$$
Take $n$th roots on the sequence and let $\epsilon$ decrease to zero. This proves (2).

## 5. Above criticality under subexponential volume growth

Suppose $\lambda>c$ and the graph balls satisfy $\log|B_l(o)|=o(l)$. There is positive probability of survival with no positive singleton return. Indeed survival with a finite return has probability $\Pr(K<\infty)$ times the singleton survival probability by the Markov property and transitivity. The former factor is strictly less than one.

On survival almost surely $\liminf_{j\to\infty}|A_j|/j=0$. Otherwise, on the event that $|A_j|\ge\epsilon j$ eventually for some fixed rational $\epsilon>0$, the physical time of the $n$th update is $O(\log n)$ almost surely. This follows by writing each wait as an independent mean-one exponential divided by $(1+D\lambda)|A_j|$ and summing, using the strong law and partial summation. On the other hand the ordered-walk bound and Borel–Cantelli on integer times show that by time $s$ all visits are within graph distance $O(s+1)$ almost surely. Hence $|A_n|\le n^{o(1)}$, a contradiction.

For each $\epsilon>0$ it follows that
$$
 \Pr_\lambda(K>n,\ 2\le |A_n|\le \epsilon n)\ \ge n^{-2}
$$
for infinitely many $n$, since otherwise the sum would be finite. From any such size, recover all but one site in the next consecutive updates, with probability at least $(1+D\lambda)^{-\epsilon n}$. Thus the sum of the return probabilities between $n+1$ and $n+\lceil\epsilon n\rceil$ is at least $n^{-2}(1+D\lambda)^{-\epsilon n}$ along this sequence. Sending $\epsilon$ to zero gives $R(\lambda)=1$.

All assertions here concern the specified update count, including arrows to already occupied sites. No conclusion about exponential moments of physical return times above $c$ is needed.
