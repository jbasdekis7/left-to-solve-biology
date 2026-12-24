# Computing the threshold on networks with a height

Let an infinite connected locally finite graph have a group $\Gamma$ of automorphisms with finitely many vertex orbits. A **height** is a function $H$ on the vertices such that
$$
 H(gy)-H(gx)=H(y)-H(x)\qquad(g\in\Gamma)
$$
and some $g$ shifts all heights by a nonzero constant. Equivalently, $g\mapsto H(gx)-H(x)$ is a nonzero real character of this action vanishing on vertex stabilizers. There is no restriction on how many sites can have a given height. The finitely many edge orbits give a uniform bound $r\ge1$ on the absolute height difference across an edge.

Use site recovery rates $\delta_x>0$ and ordered neighbor arrow rates $\lambda b(x,y)$, invariant under $\Gamma$. Permit zero arrow coefficients, assuming that the positive arrows form a strongly connected directed graph. Orbit representatives are $o_1,\ldots,o_k$.

**Theorem.** For these networks the contact process dies out at its global survival threshold $c$. The four finite tests of [the periodic proof](PERIODIC.md) in the single coordinate $H$ are complete for positive survival. If the graph balls about the representatives, orbit labels and rational rate coefficients can be computed, and the height differences on edges are uniformly computable reals, then $c$ is a computable real. Furthermore the survival probabilities of all singletons through time $t$ tend uniformly to zero for $\lambda\le c$ with a computable modulus.

The proof splits according to whether survival is possible within a band of bounded width moving at constant velocity. If it is, the process within the band supplies repeated opportunities to reach either of two distant heights. If every band dies out, varying the velocity balances the two faces of a wide band as in the periodic proof. The transverse directions may have arbitrary geometry.

## 1. The tests

Fix the origin $o=o_1$ and subtract $H(o)$ so that $H(o)=0$. A seed is a full graph ball of a fixed integer radius centered at a vertex of the orbit of $o$. Balls have finite size by local finiteness. In the four tests in Section 2 of [the periodic proof](PERIODIC.md), take displacement from $x$ to $y$ to mean $H(y)-H(x)$. Use the same substitution for the intermediate sites of witnessing paths. For each output seed site one such path from the input seed must stay within the required strip. A seed anywhere in the orbit can be used as the next input, since any automorphism sending $o$ there preserves height differences, balls and the process law.

Keep the rational parameters, steering tolerances, four probability requirements and time windows unchanged. The proof of sufficiency is then identical. Each used space-time strip is deterministic in the height coordinate. Disjoint strips still have disjoint clock restrictions. In verifying each test one can enumerate arbitrary finite vertex masks on the successive time intervals and lists of allowed output centers at the inspection times. Require strict spatial margins for each allowed vertex at the two endpoints of its interval and for each allowed center at its inspection time. The allowed sets need only be subsets of the permitted ones. This permits verification by rational enclosures of heights. The conditions in time are rational. These are finite Markov computations. A successful certificate implies survival at the tested rate and at every sufficiently close positive rate by strictness and finite-time continuity.

Let $d_0=\inf_x\delta_x>0$ and $b_0=\sup_x\sum_y b(x,y)<\infty$. We use the ordered-walk bound $\sum_{j\ge L}(\lambda b_0 t)^j/j!$ for paths from a fixed singleton that take at least $L$ jumps by time $t$. It bounds both the probability of any such path and the expected number of endpoints reachable only by such paths. All paths from any finite seed through a fixed horizon are contained in a random finite ball almost surely.

We record two elementary facts used below.

1. If a singleton has probability $p>0$ of survival, then a sufficiently large seed has probability arbitrarily close to one of survival. This holds also for survival in a band $|H(y)-vt|\le W$ if we allow the band width to increase. Choose $l$ with $(1-p/2)^l$ as small as desired. Choose a fixed time $t$ so that survival to $t$ followed by extinction has probability as small as desired compared to $1/l$, and then a fixed radius so that confinement also to that graph ball through $t$ costs less than $p/2$. Take $l$ widely separated translates of the starting site and its trial so that the graph balls are disjoint. Such translates exist since every orbit is infinite by the height shifts. These bounded trials are independent. The chance none succeeds is at most $(1-p/2)^l$, and a union bound covers the later losses. Enlarge the seed to contain the translates. In the band case each translated trial uses its own shifted band. All of these bands lie in one band of finite width about $vt$ since only finitely many shifts were used.
2. From any occupied site we can force a seed with center at any prescribed approximate height offset $u$ in one time unit. The center's actual offset differs from $u$ by a bounded constant. The forcing paths have heights, relative to the start, in
$$
 [\min(0,u)-C,\max(0,u)+C].
$$
Here $C$ depends on the seed and graph but not on $u$. On every bounded range of offsets the success probability has a uniform positive lower bound. Indeed first use fixed finite directed paths to reach type $o$ from each representative, translating the paths for other starts. Choose $g$ shifting heights by $a>0$. From $o$ fix directed paths to $go$ and $g^{-1}o$. Concatenate translates of the appropriate path until the center height is within $a$ of the target. Complete the ball using fixed directed paths from $o$ to all its sites, translated to that center. The finite path patterns give the asserted margin. Forbid recoveries on the used vertices and schedule the arrows in order in disjoint subintervals. The number of vertices and arrows used is uniformly bounded for bounded offsets, and there are only finitely many positive edge rates and site rates.

## 2. Survival in a moving band

Suppose from some singleton the process can survive with positive probability within $|H(y)-vt|\le W$ for some finite $W$ and real $v$. Use the first fact to obtain a seed and an enlarged width $W_1$ giving such survival with probability greater than $1-\epsilon/4$, where $\epsilon$ is the four-test tolerance. Fix the seed, $W_1$ and $v$. Let $D$ be a large positive integer, the distance unit of the tests.

At any integer time $s$ with a live site in this band choose one such site $x$ deterministically. For a specified sign $\sigma=\pm1$, apply the second fact at this site with
$$
 u=v(s+1)+\sigma D-H(x).
$$
The offsets are bounded by $D+W_1+|v|$. The probability of success given the past is at least some $p_D>0$, uniformly in $s$. For large $D$ the output center $y$ satisfies
$$
 |H(y)-v(s+1)-\sigma D|<0.01D
$$
and all witnessing paths, including the earlier confined portion, lie within $2D$ of the line of height $vt$ throughout. Indeed the error beyond the interval between the current and target heights is bounded independently of $D$.

Choose $N$ with $(1-p_D)^N<\epsilon/4$, and then an integer $H_0>200(N+1)$. Attempt the specified sign at each time $H_0-N,\ldots,H_0-1$. The chance that a confined site is present at all attempts but all fail is at most $(1-p_D)^N$ by chronological conditioning. Thus for either sign separately the corresponding output occurs with probability above $1-\epsilon/2$. Take $b_*=0$ and a rational $w$ with $|w-v|H_0<0.01D$. The positive outputs satisfy both the right-side and upper-choice conditions, and the negative outputs satisfy both the left-side and lower-choice conditions, in all cases with strict spatial margins. Their output times are integers. A sufficiently large finite graph ball and sufficiently fine rational partition including the integers retain success at probability above $1-\epsilon$ in each test. Indeed the paths lie in a random finite ball and their height margins allow the use of whole-interval masks. This proves completeness in the band-survival case.

## 3. Extinction in every moving band

Suppose the unrestricted process survives but the process confined to $|H(y)-vt|\le W$ dies out for every real $v$, finite $W$ and singleton start. The same holds for every finite starting set by additivity. Use Sections 3–4 of [the periodic proof](PERIODIC.md) in dimension one. We specify the changes to justify each use when height levels can be dense and bands infinite.

* Choose the seed with the required high survival probability by the first fact above. In the one-unit expansion use the second fact with $u=0$, using one fixed output center for each starting site. Include the bounded height difference to that center in the fixed margin for the trial. Choose the velocity bound $V>2e\lambda b_0r$.
* For each large integer $D$ use $W\in(D,D+1)$ avoiding all values $|H(y)|$ in place of $D+1/2$. This prevents degeneracies at zero velocity. For a fixed horizon, only a random finite ball need be considered, simultaneously at every velocity, by the ordered-walk bound. On that ball the continuity proof via single intervals of admission, left limits and occupied segments applies without change. In particular no clock almost surely coincides with a deterministic boundary change for the velocity at which continuity is tested. The averaged survival over a unit interval is continuous in its starting time and the velocity. It decreases to zero for every velocity by hypothesis. On the compact velocity interval this decrease is uniform by monotonicity and continuity. Wherever positive it decreases strictly since the current finite population can die in any positive additional interval. Thus the horizon solving equation (3) there is unique and continuous. It tends uniformly to infinity as $D$ increases by the same fixed-time ordered-walk bound.
* The two smoothed extremes have continuous expectations by the same finite-ball argument. The extreme-velocity estimate uses the ordered-walk bound with $\lambda b_0$ and the height jump bound $r$. The balancing step is just the intermediate value theorem. Use the product inequality with these two sides only. Any exit requires a path at height within $r+1$ of one of the two moving boundaries immediately before exit. The first encounters of the separated levels and the deterministic disjoint bands of the trials work in the real height coordinate. Their overshoot is at most $r$. Finite-time association follows from the finite-ball version by truncation.
* For the top choices take the $1-2\eta$ quantile of the smallest available displacement, setting that random variable to $+\infty$ on failure. It is finite except on the event of no output, of probability at most $2\eta^2$. Almost surely only finitely many sites are reached through the horizon. Thus the minimum exists on success even if possible displacement values are dense. For this quantile $a$ the probability of failure to find an output strictly below $a$ is at least $2\eta$. The same positive association proof gives the other choice. The frame adjustment, deterministic margins and rational approximations are unchanged. In taking finite tests, first choose a sufficiently large graph ball to retain all four success probabilities above the required threshold, then use sufficiently fine partitions. Every successful witness is in some finite ball almost surely. The strict path and displacement margins justify these limits exactly as in the periodic proof.

Thus the same four finite tests are complete in this case as well.

## 4. Extinction, halting and the uniform modulus

All singleton thresholds agree by strong connectivity. Branching comparison gives $c\ge d_0/b_0>0$. Also $c<\infty$. Indeed from $o$ use the two paths to $g^{\pm1}o$ from the second fact in Section 1, now in a time interval $\lambda^{-1/2}$. The probability of the required arrows and no recoveries tends to one. Place the coarse vertices at $g^j o$ at successive time levels as in the last paragraph of Section 2 of the periodic proof. Sites far enough apart in $j$ use disjoint clock sets since their heights are separated. The same contour argument gives survival at large rate. Since positive survival forces a successful finite test and each such test persists at a smaller positive rate, the process dies out at $c$.

For clarity, the lower search needs no polynomial volume assumption. Let $M(t)$ be the maximum singleton mean population and $c_0$ the supremum of rates where its integral is finite. Then $0<c_0\le c$. Below $c_0$ integrate the mean population from each finite set $A$ over all time and divide by the largest singleton integral $K$. This function $h_\lambda$ vanishes at the empty set and its single-site increments lie in $[0,1]$ by additivity. Its generator satisfies $G_\lambda h_\lambda(A)=-|A|/K$ by the first jump. As $\lambda\uparrow c_0$, $K\to\infty$. Otherwise monotone convergence and the finite number of types give integrability of $M$ at $c_0$, hence $M(t)<1$ for some $t$ there. This persists at a larger rate by finite-time continuity and implies integrability by submultiplicativity, a contradiction.

Take a diagonal limit $h$ on all finite sets. It is harmonic at $c_0$, has the same increment bounds and maximum singleton value one. For any $\mu>c_0$, convexity on $[0,1]$ implies
$$
 G_\mu(c_0/\mu)^h\le0
$$
as in Section 1 of the periodic proof, with each recovery loss weighted by its own $\delta_x$. Starting from a maximizing singleton gives survival probability at least $1-c_0/\mu$. Thus $c=c_0$. Searching for an integer time with $M(t)<1$ is a complete lower test by submultiplicativity. The ordered-walk bound makes it effective. Running the lower and upper searches on rational rates in parallel gives arbitrarily small certified intervals containing $c$. Given any positive rational tolerance, search among certified upper rates and integer times for a pair at which every singleton survival probability through that time is below the tolerance. Existence follows from critical extinction, the finite number of types and finite-time continuity. Monotonicity gives the claimed modulus.

## 5. Examples

* A Cayley graph with an infinite cyclic quotient admits a height by the quotient homomorphism. This includes the usual lamplighter group with the lamplighter's position as height. More generally take a finite-index subgroup admitting a nonzero real character. Use its action by left translation and extend the character to each of the finitely many right cosets by choosing an arbitrary height for a representative. No ordering of the levels beyond their real heights is needed.
* For a nonunimodular quasi-transitive action, put
$$
 H(y)-H(x)=\log\frac{|\Gamma_y x|}{|\Gamma_x y|}
$$
where $\Gamma_x$ is the stabilizer of $x$. Stabilizer orbits are finite since they lie in finite spheres. The ratio is $[\Gamma_y:K]/[\Gamma_x:K]$ for any common finite-index subgroup $K$ of those stabilizers. Taking the intersection of three stabilizers proves that the ratios multiply along successive pairs. They are also invariant under the diagonal action. Nonunimodularity here means that the ratio differs from one for some pair in the same orbit, exactly the required nonzero shift. Specifying adjacent ratios as rational data makes height differences computable. Compare [Hutchcroft, Section 2.1](https://arxiv.org/pdf/1711.02590v3), which includes a factor depending on orbit weights in its normalization of the modular function.

In these examples the algorithm assumes access to the indicated finite labeled balls. It does not solve the word problem from arbitrary group presentations.
