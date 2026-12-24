# Two kinds of displacement and an undirected contour

Use the nearest-neighbor process on $\mathbb Z^2$ with the notation of [the spatial extinction proof](polynomial.md). At the global threshold write $\pi(l)$ for the probability from one site of ever reaching maximum norm $l$, with $\pi(0)=1$, and
$$
 F(R)^2=\frac1R\sum_{j=0}^{R-1}\pi(j)^2.
$$
Then for every positive integer $R$,
$$
 \boxed{\displaystyle F(2^{348300000} R)\le \tfrac12 F(R).} \tag{1}
$$
This replaces $31\cdot 2^{45}$ in [the drift bound](DRIFT.md), so the same change applies in the [exact expansion](EXACT.md), [finite-update polynomials](ATTEMPTS.md) and [moving-window calculation](KINETIC-RATE.md). Even this improved rigorous size bound is still impractical for accurate decimals.

Two changes matter. We separate a displacement with an intrinsic drift from one selected by restriction to a half-plane. The larger failure probability of the second kind is paired with much smaller adverse motion. We also use all four coarse directions and count disjoint edge tests by a matching of the cells along the contour.

## 1. Producing the required seeds in circular bands

Set
$$
 D=2^{38}R,\quad \eta=10^{-7},\quad \kappa=9\eta/10,\quad
 z_0=\eta+10^{-9}.
$$
Suppose $F(R)\le 2\pi(R)$ but $\pi(D)>(1-\kappa)\pi(R)$. As in [the drift proof](DRIFT.md), call $B\subseteq Q_R=[-R,R]^2\cap\mathbb Z^2$ a seed if the probability of reaching $\partial Q_D$ from $B$ by paths inside $Q_D$ is at least $1-\eta$. On first hitting $\partial Q_R$ from zero, the chance of a finite hit giving a seed is at least $\pi(R)/10$, by the conditional failure estimate $\kappa$ and Markov's inequality.


Suppose a subclass of seeds is obtained on such a first hit with probability at least $\pi(R)/80$. A candidate at $y$ means full occupation of a translate by $y$ of **some** member of the subclass. Consider the process from any seed at zero using paths in $Q_{2D}$. The probability of ever having a candidate at an allowed center is at least $1-z_0$, separately for the following two regions in Euclidean length.
$$
 |y|\le D/1000,\qquad .999D\le |y|\le D .\tag{2}
$$

Here are the details using [the chronological construction, Section 2](polynomial.md). In the process confined to $Q_D$, use first contacts with $\{|y|\ge j\}$ for successive integer levels $j$. The first site has norm in $[j,j+1)$ since a step has length one. On reaching $\partial Q_D$ all levels in use have been reached. From a first contact run the singleton test in the translated square of radius $R$ using future internal clocks. Success means first reaching that square boundary with a member of the subclass. This produces a candidate within the process confined to $Q_{2D}$.

Take $N_0=23\cdot921600$ bands of $R$ consecutive levels with starting levels separated by $6R$. Start at $2R$ for the inner region or $\lceil.999D\rceil$ for the outer. All centers lie in the respective region since $1000(6N_0+4)\le 2^{38}$. The possible test squares in each band are contained in disjoint deterministic annuli across the bands, using radial enlargement $\sqrt2 R$ on either side of the range of contact norms.

In one band, conditional on all previous disclosures, if all contacts have probability at least $1/2$, then for the number $X$ of successes
$$
 \mathbb E X\ge R\pi(R)/160,\qquad
 \mathbb E X^2\le36 R^2\pi(R)^2.
$$
For the first inequality each contact has probability at least $1/2$ and its local future is fresh. For contacts separated by $s$ levels, both tests must reach square radius $\lfloor s/4\rfloor$. When this is positive the corresponding deterministic radial annuli are disjoint since $2\sqrt2\lfloor s/4\rfloor<s-1$. Expose the smaller test at the earlier contact and then continue to the later one. The joint probability is at most $\pi(\lfloor s/4\rfloor)^2$, also true when that radius is zero. Thus the second moment is at most $R+8R^2F(R)^2$, giving the claim since $RF(R)^2\ge1$.

By Cauchy–Schwarz, all contacts and no successes have conditional probability at most $1-1/921600$, also true when the probability of all contacts is below $1/2$. After completing the contacts in a band expose its test clocks, leaving the future in subsequent annuli fresh. This gives total cost at most $e^{-23}<10^{-9}$. Add at most $\eta$ for failure to reach $\partial Q_D$. In actual use the first candidate in (2) is taken at an ordinary stopping time, with no future disclosures from this analysis.

## 2. Two alternative families of rules

From here on divide lengths by $D$. Given a seed, let $Y$ be the center of the first candidate in the outer region of (2) for the full seed class, using a fixed total order of centers to resolve ties and putting zero on failure. Include the four rotations of tie rules so the available laws rotate with the seed. Call the seed biased if one of these rules gives $|\mathbb E Y|\ge1/40$.


Either biased seeds account for at least $\pi(R)/20$ of the initial hit probability or the remaining seeds do. Use one such alternative throughout. For each unit vector $q$ we construct a subclass occurring with probability at least $\pi(R)/80$, with a rule on that subclass for producing a full seed. Denote the output center by $U$, zero on failure.

**A. Biased seeds.** By a right-angle rotation or its powers we may arrange $q\cdot\mathbb E Y\ge 1/(40\sqrt2)$. Use the subclass where this is attained by an available rule, and take that rule, with failure probability at most $z_0$.

**B. Remaining seeds.** Fix any rule for $Y$. One of $v=q$ and its perpendicular satisfies
$$
 \mathbb E|v\cdot Y|\ge .999(1-z_0)/2,
$$
since the sum of the absolute projections is at least $|Y|$. For each sign the expected positive part of the signed projection is at least
$$
 m_0=\tfrac12\big(.999(1-z_0)/2-1/40\big).
$$
Use the two closed half-planes with these normals through zero. The failure events for finding any full candidate in the respective parts of the outer region are positively associated, since each decreases in arrows and increases in recoveries. Existence of a candidate refers to containment and is monotone. Their intersection is failure on the entire region. Hence one sign has failure probability at most $\sqrt{z_0}$. The first candidate in this half-plane, with the restriction of the same order, has signed projection at least the positive part for $Y$ pointwise. By rotating we can arrange the chosen normal to be $q$. Use the subclass on which such a rule exists, with $q\cdot U\ge0$ and $q\cdot\mathbb E U\ge m_0$.

In each alternative the four rotations of the subclass cover the corresponding seeds. Invariance of the first-hit law gives the asserted probability. The selected subclass need not be increasing, since we test containment of a member.


**Making one step.** From a full-class seed first prepare a candidate of the chosen subclass in the inner region. From that seed alone apply the selected rule to make the outer step. Successful terminal times are ordinary stopping times. Write $W$ for the total displacement, zero if either part fails. Put $b=1.001$. In both alternatives $|W|\le b$, and all paths used stay within maximum norm $2.001$ of the start. The following table gives a lower bound $\mu$ for $q\cdot\mathbb E W$ and an upper bound $p$ on failure. The other columns specify the subsequent geometry.

| Rule | $\mu$ | $p$ | $r$ | $L$ | $H$ | $k$ | $s$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| A | .0165 | $2.1\cdot10^{-7}$ | 160 | 597.9 | 1200 | 10 | .025 |
| B | .236 | .000318 | 8 | 14.49 | 33 | 8 | 3.78 |

Indeed the gains are at least $(1-z_0)/(40\sqrt2)-.001$ or $(1-z_0)m_0-.001$. The failure bounds use $2z_0$ or $z_0+\sqrt{z_0}$. Importantly in case B the projection $q\cdot W$ is at least $-.001$ pointwise.

## 3. Crossings inside two adjacent cells

Take the whole square grid of centers $H(i,j)$ with $i,j\in\mathbb Z$. A cell is reached if a full-class seed occurs with center within Euclidean distance $r$ of its grid center. For each of the four neighboring cells use $k$ equally spaced waypoints along the segment ending at that neighbor, starting with the point at distance $H/k$.

One stage starts within $r+H/k$ of its waypoint. Take steps toward the waypoint until the distance falls to at most $r$, rises to at least $L$, or a step fails. In the latter case freeze at the current point. At distance $d>r$ the change $X$ in distance satisfies
$$
 -b\le X\le -q\cdot W+b^2/(2r),\qquad
 \mathbb E X\le -d_0,\quad d_0=\mu-b^2/(2r)>0
$$
using the direction $q$ to the waypoint and concavity of the square root. Use the upper endpoint $a=b$ in case A or $a=.001+b^2/(2r)$ in case B. By convexity
$$
 \mathbb E e^{sX}\le
 \frac{b-d_0}{a+b}e^{sa}+\frac{a+d_0}{a+b}e^{-sb}<1 .
$$
All inequalities are conditional on the previous successful stops. We may also regard each step as a probability kernel with a failure symbol, so an infinite wait for an unsuccessful test requires no further decision.

The stopped distance is at least $r-b$ if any step was needed. Summing the drift inequality up to a bounded number of steps and then passing to the limit gives expected number of steps at most $(H/k+b)/d_0$, including a failed step. The exponential supermartingale bounds the chance to reach $L$ by $e^{-s(L-r-H/k)}$. Hence the failure probability to reach one prescribed neighbor is bounded by
$$
 k\left(\frac{H/k+b}{d_0}p+e^{-s(L-r-H/k)}\right)<.077 .
$$
The [exact checks](matching.py) verify both table rows. Since $L+2.001<H/2$, all the successful paths lie in the two adjacent cells, strictly inside their outer rectangle. This includes initial and final seeds. Different tests whose two-cell vertex sets are disjoint therefore use disjoint spatial clocks. Grid centers represent actual lattice sites since $HD$ is integral. Waypoints can be arbitrary real points.


For the edge test use simply the existence of a seed in the next window by paths confined to the stated open rectangle, starting from the specified seed. There are finitely many possible starting configurations and positions up to translation for this fixed $R$. Taking a sufficiently large finite time horizon and then a slightly smaller rate than $c$, the failure bound for each prescribed neighbor stays below
$$
 q_0=x^2,\qquad x=7/25 .
$$
Use continuity in the rates on finite graphs and keep the seed definitions fixed. At this smaller rate the [chronological exposure argument](polynomial.md) gives probability at most $q_0^j$ that a fixed matching of $j$ edges, with specified directions, goes from reached to unreached cells. Test each from the first observed seed of the reached cell. At its reaching time the clocks in its test rectangle have fresh future increments, even with earlier tests revealed, by disjointness. This argument does not require independence of the events that the tails are reached.

## 4. Counting contours by matchings

Start with a large finite square of coarse cells already reached, using full seeds in their central windows. Such a finite start exists by Section 1. On extinction the reached set is finite. Orient the unit cell boundaries counterclockwise in coarse coordinates and cancel shared edges. The remaining edges split into simple directed cycles by following edges and cutting at repeated vertices. At least one has positive winding about the origin, since the sum of the windings is one. Every edge has a reached cell on its left and an unreached one on its right. Its length $m$ must grow without bound as the initial filled square grows. Indeed it avoids that square's interior and surrounds the origin.

For a fixed such simple cycle of length $m>4$, consider the bipartite graph of pairs of cells across its edges. Its degree is at most three, since four sides of one square would exhaust the simple cycle. Each vertex of degree three gives a run of two consecutive identical turns along the cycle. The three sides must be consecutive since the contour is simple. Distinct such cells give distinct runs. Let $t$ be the total count of two consecutive left turns or two consecutive right turns, counted cyclically.

There is a matching of size at least $(m-t)/2$. Assign weight $1/2$ to each edge and for each degree-three vertex set the weight of one incident edge to zero. At most $t$ edges lose weight. In the remaining graph the degree is at most two. Its components are paths or even cycles, and alternating edges give a matching of at least half the remaining edges. Thus the probability bound for this contour is $x^{m-t}$.

To sum these bounds, represent the walk by its successive turns, allowing straight steps. Three consecutive identical nonstraight turns would close a four-step square, impossible here. Use states 0, 1, 2 for a straight step or a current run of one or two like turns. A transition weighs $x$ except for extension of a run from one to two, which weighs one. Accounting for both choices of turn, the matrix of weights is
$$
 M=\begin{pmatrix}x&2x&0\\x&x&1\\x&x&0\end{pmatrix}.
$$
We have $Mv<v$ componentwise for $v=(1,1.28,.64)^\top$. Thus the sum of weights of the length-$m$ turn strings is at most $C\theta^m$ for some $\theta<1$. Indeed start with the actual run state just before the first turn and sum over its at most five possibilities including signs. The cyclic weight of each valid contour is counted and relaxing closure only enlarges the sum. There are at most $O(m^2)$ possible initial directed sides for a contour winding around the origin. The sum over all sufficiently long contours is less than one. This gives survival at the smaller rate from a finite start, contrary to additivity and the definition of $c$.


## 5. The rate of contraction

We have shown that $F(R)\le 2\pi(R)$ implies $\pi(D)\le(1-\kappa)\pi(R)$. In the other case $\pi(D)<F(R)/2$ by monotonicity. Therefore
$$
 F(32D)^2\le\frac{1+31(1-\kappa)^2}{32}F(R)^2
 \le (1-.96\kappa)^2 F(R)^2 .
$$
Here the first $D$ summands have average at most $F(R)^2$. Iterate this estimate $8100000$ times, using $32D=2^{43}R$ and $e^{-8100000\cdot .96\kappa}<1/2$. This proves (1).


## 6. Two-coordinate projections

The same denominator $348300000$ applies throughout [the projection theorem](PROJECTION.md). Use its finite restriction to seeds in a graph ball of radius $K$ with the new initial probability requirement $\pi(R)/10$. This is possible because the full probability is strictly greater under the strict plateau hypothesis in Section 1. Use projected translations and lifted seeds as there. For the rules defining bias and the directional subclasses, order the distinct **projected** centers first and rotate this order with the rule. Choosing one of the available lifts and input seeds at the selected center does not change its projected displacement. The full candidate event and these classifications respect changes of lift.

A projected step can have Euclidean length up to $\sqrt2$. Use the same bands of integer levels, allowing coincident first contacts when levels are consecutive. The overshoot is less than $\sqrt2$. In the pair estimate use square radius $\lfloor s/5\rfloor$ for the separation $s$. The test annuli are disjoint for $s\ge5$ since $\sqrt2+2\sqrt2\lfloor s/5\rfloor<s$. For smaller separations the trivial probability bound one suffices. Different bands still have disjoint expanded annuli, and the new second moment bound is $44R^2\pi(R)^2$. Use $23\cdot44\cdot160^2$ bands, which still fit both regions by the same margin. All other numerical estimates are unchanged. The final test uses projected cells, and successful finite confined paths can be cut off in time and graph distance before decreasing the rate, as in Section 1 of the projection proof. This only needs finitely many cases up to a projected translation. The matching argument uses disjointness in projection and hence disjoint clocks on the original graph.
