# Steering in expectation improves the square-lattice exponents

Use the notation of [the polynomial critical extinction proof](polynomial.md). In dimension two,
$$
 F(2^M R)\le F(R)/2\qquad (R\ge1),\qquad M=31\cdot 2^{45}<2^{50}.
$$
Thus $M$ can be replaced by this value in [the radius expansion](EXACT.md), [the directional moment bounds](ANGULAR.md), [the finite-degree update expansion](ATTEMPTS.md) and [the killed-walk estimates](KINETIC-RATE.md). This improves the explicit exponent, though it remains far from a numerical method for the threshold.

The [four-arc proof](QUARTERS.md) uses high-probability steps whose direction is confined to a prescribed arc. Here an intermediate set is allowed to produce its next copy anywhere in a semicircle. Directional progress is required only in conditional expectation. We use a short preliminary step to choose an appropriate orientation and a stopped exponential estimate to keep the resulting path in a narrow strip.

## 1. A common seed class

Take
$$
 D=2^{30}R,\quad \eta=2^{-42},\quad \kappa=\eta/2.
$$
Suppose $F(R)\le2\pi(R)$ but $\pi(D)>(1-\kappa)\pi(R)$. Call $B\subseteq Q_R$ a seed if the probability of reaching $\partial Q_D$ by paths inside $Q_D$ from $B$ is at least $1-\eta$. The class is increasing and invariant under all square symmetries. From zero consider the first hit $\tau$ of $\partial Q_R$. At a finite hit the conditional expected failure probability for the next radius $D$ is less than $\kappa$. Thus
$$
 \Pr(\tau<\infty,\ \xi_\tau\text{ is a seed})\ge\pi(R)/2. \tag{1}
$$

For a subclass of seeds $\mathcal C$ say a candidate occurs at $z$ when all sites of $z+C$ are occupied for some $C\in\mathcal C$. From a seed at zero using paths confined to $Q_{2D}$, we need two versions of the following assertion. When $\mathcal C$ satisfies
$$
 \Pr(\tau<\infty,\ \xi_\tau\in\mathcal C)\ge\pi(R)/16,
$$
the probability of ever seeing a candidate in either specified region is at least $1-2\eta$, separately for each region. The two regions are
$$
 \|z\|_\infty\le D/200,\qquad
 0.99 D\le\|z\|_\infty\le D. \tag{2}
$$

Use [the chronological band argument](polynomial.md) on first visits to increasing maximum-norm levels by the process confined to $Q_D$. On reaching $\partial Q_D$ it makes all required visits, since the seed starts inside $Q_R$. Each singleton test starts at its actual first contact and uses its own radius-$R$ square thereafter. Use $N=42\cdot28672$ bands of $R$ consecutive levels, their starting levels spaced by $4R$. The first band starts at $2R$ or $\lceil0.99D\rceil$ respectively. These fit since $4NR\le\lfloor D/200\rfloor$. The radius-$R$ square around any test center lies inside $Q_{2D}$.

In a band, conditional on prior exposures, either the probability of all contacts is below $1/2$ or the count $X$ of successful tests has
$$
 \mathbb E X\ge R\pi(R)/32,\qquad
 \mathbb E X^2\le28R^2\pi(R)^2 .
$$
Indeed two trials separated by $s$ levels must each reach distance $\lfloor s/3\rfloor$ to succeed. The smaller squares used to check this lie in disjoint deterministic annuli, so the joint probability is at most $\pi(\lfloor s/3\rfloor)^2$ by the chronological argument. The bands themselves have disjoint enlargements by $R$ levels. Consequently all contacts and no success cost at most $(1-1/28672)^N\le\eta$. This and the cost at most $\eta$ of missing the outer boundary prove the assertion. The extra clock exposures are used only to bound probabilities. The first candidate in either region can be selected at an ordinary stopping time.

## 2. A choice of orientation

From here on rescale distances by $D$. From a seed $B$ consider the set of all candidate centers of the **full seed class** in the outer region of (2), using paths in $Q_{2D}$ as before. Let $Y$ be its first center in time, set equal to zero on failure, with deterministic tie breaking. By (1)–(2),
$$
 \mathbb E\|Y\|_\infty\ge0.99(1-2\eta).
$$
We claim that one of finitely many stopping rules, always taking the first candidate in a specified part of the outer region, has output $U$ satisfying
$$
 \|\mathbb E U\|_2\ge0.198,\qquad
 \Pr(\text{failure})\le\sqrt{2\eta},\qquad
 \|U\|_2\le\sqrt2, \tag{3}
$$
again taking the zero vector on failure.

If $\|\mathbb E Y\|_2\ge0.198$, use $Y$. Otherwise take the four unit vectors $e_1,e_2,(e_1+e_2)/\sqrt2,(e_1-e_2)/\sqrt2$. The sum of absolute projections of any vector $y$ on these directions is $\|y\|_1+\sqrt2\|y\|_\infty$. Thus some direction $v$ has $\mathbb E |v\cdot Y|>0.597$. Each of the two signs then satisfies
$$
 \mathbb E(\pm v\cdot Y)_+>(0.597-0.198)/2>0.198.
$$
Restrict candidate centers to either of the two closed halves $\pm v\cdot y\ge0$. Both failure events are increasing in recoveries and decreasing in arrows, since existence of a candidate is increasing under adding occupied sites. Their intersection is failure on the entire outer region. Positive association, by finite horizons and then a limit, gives a sign for which failure has probability at most $\sqrt{2\eta}$. Take the first candidate there with the original tie rule. Its signed projection is at least the positive part of the signed projection of $Y$ pointwise, proving (3).

For any prescribed unit vector $q$, let $\mathcal C_q$ be the class of seeds for which one of the preceding rules, allowing all square symmetries of the rules including tie breaking, satisfies the failure bound of (3) and
$$
 q\cdot\mathbb E U\ge 0.198/\sqrt2 .
$$
Every seed can be transformed by some square symmetry into a member of this class, since the best of four right-angle rotations gives a projection at least the norm divided by $\sqrt2$. The law of the first hit from zero is invariant under these symmetries. The union bound over the eight transformations, together with (1), yields
$$
 \Pr(\tau<\infty,\ \xi_\tau\in\mathcal C_q)\ge\pi(R)/16 .
$$
The subclass need not be increasing. A candidate for that subclass means containment of a translate of one of its members.

## 3. A step toward a waypoint

From any given seed and for any desired direction $q$, first produce a candidate for $\mathcal C_q$ in the inner region of (2). Select the first, and from the selected seed alone apply the corresponding rule from Section 2. On success this gives another seed of the full class. On failure of either part terminate the construction. Each successful step can be restarted using fresh clocks by the strong Markov property. No test asks at a finite time whether an attempted path would succeed later.

Write $u$ for the total displacement of the step, set to zero on failure. Uniformly over the starting seed and direction,
$$
 \Pr(\text{failure})\le 2\eta+\sqrt{2\eta}<7\cdot10^{-7},\qquad
 \|u\|_2\le3/2,\qquad q\cdot\mathbb E u\ge0.13. \tag{4}
$$
Indeed on successful preparation the conditional expected forward component of the second displacement, with failure counted as zero, is at least $0.198/\sqrt2$. Including the preparatory displacement only when both parts succeed costs at most $\sqrt2/200$. Thus $(1-2\eta)0.198/\sqrt2-\sqrt2/200$ suffices. All paths stay within maximum-norm distance $2+1/200$ of the starting center.

Fix a waypoint and let $L$ be the current Euclidean distance to it. For $L>40$ choose $q$ pointing at the waypoint. The distance change $X$ of this step has absolute value at most $3/2$ and satisfies
$$
 X\le-q\cdot u+\frac{\|u\|_2^2}{2L},\qquad
 \mathbb E X\le -0.13+\frac{9}{320}< -0.1 .
$$
This uses concavity of the square root. Taking $s=3/40$, we also have
$$
 \mathbb E e^{sX}\le 1-s/10+\tfrac{9}{16}s^2\cdot9/4\le1
$$
by Taylor's bound and $e^{3s/2}<9/8$.

Start within distance $120$ of the waypoint. Stop when the distance first falls to at most $40$, rises to at least $230$, or a step fails. Let $J$ be the number of steps including a failed step, if any. If initially within $40$ there are no steps. Otherwise the final distance or any stopped intermediate distance is at least $40-3/2$. Summing the conditional drift up to $J\wedge n$ and letting $n$ increase gives $\mathbb E J\le815$. The conditional failure bound of (4) costs at most $815\cdot7\cdot10^{-7}$ in total. The exponential supermartingale for the stopped distances gives chance at most $\exp(-110s)$ of reaching $230$. These discrete estimates can also be read purely as iteration of transition kernels from one seed to the next, with a cemetery outcome for no success. Only finite successful stopping times need to be restarted.

## 4. Directed crossings

Use the nonnegative quadrant as coarse lattice, with rescaled centers $480(i,j)$ and windows of Euclidean radius $40$. A coarse vertex is reached if the unrestricted process ever contains a seed in its window. From the first such seed, for an east successor take six waypoints with offsets $(80l,0)$ for $1\le l\le6$. Transpose for a north successor. Each waypoint stage starts within $120$ on success of the preceding stages. Thus the failure probability for a specified successor is at most
$$
 6\big(815\cdot7\cdot10^{-7}+e^{-8.25}\big)<0.005.
$$
Every attempted step in a stage starts within $230$ of its waypoint. Hence the successful paths for an east successor can be confined to the box
$$
 [-233,713]\times[-233,233]
$$
relative to the initial coarse center, and the transposed box works for a north successor.

As in [the directional contour proof](QUARTERS.md), use as edge test simply the existence of the desired seed in the next window by paths inside this box. Fix a finite time horizon first and then a rate slightly below $c$, each at a uniform cost at most $0.0005$ because the spatial boxes and input sets are finite. The failure probability is then below $0.006<25/4096$.

On a positive winding cycle of length $m$, choose the more numerous of the east and north outgoing directions, giving at least $m/4$ failures in that direction. Their boxes are disjoint. For east edges different rows have transverse separation at least $480>466$, and same-row tails are separated by at least $960>946$ since their immediate east neighbors are unreached. Transpose for north. Thus the chronological exposure and contour count of [Section 4](QUARTERS.md) apply unchanged. They give positive survival below $c$, a contradiction.

Consequently $F(R)\le2\pi(R)$ implies $\pi(2^{30}R)\le(1-\kappa)\pi(R)$. In the opposite case monotonicity already gives $\pi(2^{30}R)\le(1-\kappa)F(R)$. Averaging as in [Section 5](QUARTERS.md) gives $F(2^{31}R)\le(1-\kappa/4)F(R)$. Iterating $4/\kappa=2^{45}$ times proves the announced constant.

Run `python3 -IS drift.py` for [rational checks](drift.py) of the numerical margins.
