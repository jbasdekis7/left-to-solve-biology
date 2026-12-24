# Computing the contact threshold on periodic graphs

Let the sites be $\mathbb Z^d\times F$, with $d\ge1$ and $F$ finite and nonempty. Site $(z,i)$ recovers at rate $\delta_i>0$. An arrow from $(z,i)$ to $(z+a,j)$ has rate $\lambda b(i,a,j)$ where $b$ is nonnegative with finite support, no self-arrows and a strongly connected directed graph of positive edges. Assume rational input data $b,\delta$. This includes connected undirected periodic graphs specified by a finite cell and a finite list of translated edges. On the square lattice with unit recovery, take $b=1$ for each of the four neighbors.

**Theorem.** The global survival threshold $c$ is a computable real uniformly in these data. For a positive rational rate $\lambda$, one search halts exactly when $\lambda<c$ and another exactly when $\lambda>c$. Singleton survival probabilities through time $t$ tend to zero with a computable modulus uniform on $0\le\lambda\le c$.

We use the block idea of [Bezuidenhout and Grimmett (1990)](https://doi.org/10.1214/aop/1176990627). To handle periodic geometry we move the confinement box, balance opposite faces by varying its velocity, and steer in one coordinate. No reflection symmetry or shape theorem is assumed. The algorithm makes no efficiency claim.

## 1. Basic estimates and the lower search

Write $\xi^A$ for the process from a finite set $A$. In a common graphical diagram this process is the union of the individual singleton processes. At every positive rate the process can travel any prescribed finite directed path with positive probability, so all singleton survival thresholds agree. There are only $|F|$ singleton laws up to translation.

Let $r\ge1$ bound the maximum-norm displacement per arrow, $b_0=\max_i\sum_{a,j} b(i,a,j)$ and $\delta_0=\min_i\delta_i$. Put
$$
 M(t)=\max_{i\in F}\mathbb E|\xi_t^{\{(0,i)\}}|.
$$
Branching domination gives $M(t)\le e^{(\lambda b_0-\delta_0)t}$, so $c>0$. Finiteness follows below. All finite-seed processes are nonexplosive by linear pure birth domination. Deleting all paths from a single seed site in the origin cell that leave a cell box of radius $L$ changes the expected population at time $t$ by at most
$$
 \sum_{n\ge L/r}(\lambda b_0t)^n/n! . \tag{1}
$$
Indeed count all ordered arrow walks up to $t$ with at least that many jumps, including repetitions of edges at distinct ordered times. This covers paths that leave and later return. Taking $L$ a large multiple of $1+t$ gives $M(t)\le C(1+t)^d$. Equation (1) gives effective finite-box approximations for $M(t)$ and singleton survival at rational times and rates, as well as continuity in the rate. Finite transition matrices at rational times can be enclosed to arbitrary precision by rational intervals, for instance by uniformization and an explicit Poisson tail bound.

The Markov property and additivity give $M(s+t)\le M(s)M(t)$. If $M(t)<1$ once there is exponential decay and this strict test persists at a slightly larger rate. Conversely suppose $\lambda>0$ and $M(t)\ge1$ everywhere. Put
$$
 H_s(A)=\int_0^\infty e^{-st}\mathbb E|\xi_t^A|\,dt,\quad
 K_s=\max_i H_s(\{(0,i)\}),\quad V_s=H_s/K_s\quad(s>0).
$$
The integrals are finite and $|F|K_s\ge1/s$. Single-site increments of $V_s$ lie in $[0,1]$. First-step decomposition gives $G_\lambda V_s(A)=sV_s(A)-|A|/K_s$. A diagonal limit as $s\downarrow0$ on the countable finite sets gives $G_\lambda V=0$, $V(\varnothing)=0$ and maximum singleton value one, since a fixed state has finitely many transitions and there are finitely many types.

At $\mu>\lambda$ put $a=\log(\mu/\lambda)$. The weighted birth gain of $V$ equals $(\mu/\lambda)$ times its weighted recovery loss $D$ by harmonicity at $\lambda$. The convex chords for $e^{\pm a x}$ on $[0,1]$ give
$$
 G_\mu e^{-aV}\le e^{-aV}D\big[e^a-1+(\mu/\lambda)(e^{-a}-1)\big]=0 .
$$
The test starts at $e^{-a}$ from a maximizing singleton and equals one on extinction. Bounded stopping and nonexplosion therefore give survival at rate $\mu$ with probability at least $1-\lambda/\mu$ from that singleton. Thus $c\le\lambda$. This argument is related to [Swart, Theorems 1 and 2](https://arxiv.org/pdf/1603.09142v2).

Consequently searching for $M(t)<1$ over positive rational times with increasing precision halts exactly below $c$. One can even use integer times by submultiplicativity.

## 2. Four finite tests that suffice for survival

Choose one coordinate $x(z)$ of $z\in\mathbb Z^d$, a nonempty finite seed $S$, and rational parameters
$$
 D,H_0>0,\qquad w,b_*\in\mathbb Q,\qquad |b_*|\le 3D/5.
$$
Here $w$ is a velocity and $b_*$ a displacement per coarse time step. A seed at center $z$ means that all sites of $z+S$ are occupied, translating cell coordinates and keeping types unchanged. Start each test from $S$ at zero. Require a seed at some permitted positive time $t$ with center $z$ and displacement $u=x(z)-wt$ in the indicated ranges.

| Test | Time | Displacement |
|---|---|---|
| Right side | $0<t\le H_0$ | $2D/5\le u-b_*\le2D$ |
| Left side | $0<t\le H_0$ | $-2D\le u-b_*\le-2D/5$ |
| Upper choice | $0.99H_0\le t\le H_0$ | $-0.01D\le u\le3D$ |
| Lower choice | $0.99H_0\le t\le H_0$ | $-3D\le u\le0.01D$ |

For each site in the output seed, require a path from the input seed staying in $|x(z')-ws|\le4D$ at intermediate sites and times $(z',s)$. For the finite tests specify a finite cell box and a finite rational partition of $[0,H_0]$. Inspect outputs only at positive partition times. On each partition interval keep only sites in the box satisfying the strip bound throughout that interval. At the end inspect for success, then intersect the reached set with the next allowed set. At zero start with the allowed part of $S$. This is a finite Markov calculation on successive constant masks, absorbing on the first success. All data can be enumerated. Require **each of the four probabilities to exceed $1-\epsilon$**, where $\epsilon=2^{-2000000}/10$.

To prove sufficiency, set $B=3H_0$. Use coarse vertices $(j,k)$, $k\ge0$, $j+k$ even, with successors $(j\pm1,k+1)$. A vertex is reached if the unrestricted process from $S$ produces a seed at a time $t$ in $[kB,kB+H_0]$ and a center $z$ with
$$
 |x(z)-wt-kb_*-jD/4|\le4D.
$$
Use only times on a common rational time grid containing all partition times and $H_0$. Choose the first occurrence and break ties deterministically. The chosen time is a stopping time and the origin is reached.

From that seed try to reach either specified successor. Let $e$ be the signed deviation inside the preceding absolute value. Use the right side if $e\le0$ and the left otherwise. For a successor sign $\sigma=\pm1$, the new deviation relative to that successor is $e+u-b_*-\sigma D/4$. Its absolute value is at most $3.85D$ since the step toward zero is at least $0.15D$ and an overshoot at most $2.25D$. The new time is at most $kB+2H_0$. Until reaching time $(k+1)B$ use the upper choice for nonpositive deviation and the lower choice otherwise, always relative to the next center. Each step increases absolute deviation by at most $0.01D$ or overshoots by at most $3D$. At most four are needed since each takes at least $0.99H_0$. The first time at or beyond $(k+1)B$ is in the next window with deviation less than $4D$.

Call the reached vertex bad if the local attempts do not produce both successors from the chosen seed. Use the first successful output times in each attempt. The conditional probability of badness at the chosen time is at most $10\epsilon$ by the strong Markov property and a union bound. Run the two attempts separately in the same diagram, without assuming independence. All clocks needed after the chosen time can be restricted to
$$
 |x(z')-ws-kb_*-jD/4|\le10D,\qquad
 kB\le s\le(k+1)B+H_0. \tag{2}
$$
Indeed each test needs at most $4D$ extra width, and a next center shifts by at most $0.85D$. Only recovery clocks and arrows with both endpoints in the strip are needed.

For any fixed collection of $l$ vertices with disjoint strips (2), the probability that all are reached and bad is at most $(10\epsilon)^l$. Reveal clocks chronologically up to the first chosen seed time among those vertices, with a fixed tie rule. If none occurs the event is impossible. Reveal the remaining clocks of that vertex's strip to decide its badness. Continue chronologically, retaining the advance disclosures. At a grid stopping time, condition on the time and chosen vertex. Future increments in the selected part of space-time and its complement are independent given the past. After disclosing that part, the remaining clocks are still revealed chronologically outside it. The other strips' future increments are unaffected since the strips are deterministic and disjoint. Induction gives the bound. The argument applies to countably many clocks by the product law. Paths deciding reachability need not stay inside the strips.

On extinction the reached set is finite by nonexplosion. Map $(j,k)$ to $((k+j)/2,(k-j)/2)$ so successors are east and north neighbors. Sum the counterclockwise boundaries of unit squares centered at reached vertices and cancel shared edges. The remaining directed cycles have total winding number one about zero. Take a cycle of length $m$ with nonzero winding. Exactly $m/2$ edges have outward normal east or north by closure, taking outward to the right of the oriented edge. Each has a reached square on the left whose corresponding successor is unreached. At least $m/4$ distinct bad vertices are specified. Choose greedily a subset separated by more than $100$ in maximum norm in the original $(j,k)$ coordinates. At least $m/(4\cdot201^2)$ remain. Their strips are disjoint since layers two or more apart have disjoint time windows in (2), while in adjacent or equal layers the spatial center separation exceeds $20D$.

At most $(2m+2)^2 4^m$ directed cycles of length $m$ can have nonzero winding about zero. Thus extinction probability from $S$ is at most
$$
 \sum_{m\ge4}(2m+2)^2 4^m(10\epsilon)^{m/(4\cdot201^2)}<1 .
$$
For instance $(10\epsilon)^{1/(4\cdot201^2)}<2^{-12}$. This proves survival. Strict success of all four finite tests persists at a slightly smaller positive rate by continuity. A successful certificate therefore proves $\lambda>c$.

For completeness, $c<\infty$ follows by the same contour argument without the four tests. Fix a type and two finite directed paths from its origin to translates by $\pm e_1$ of the same type. During time $\lambda^{-1/2}$ forbid recoveries along these paths and require their successive arrows in prescribed disjoint subintervals. The chance of success tends to one as $\lambda\to\infty$. Use the same coarse lattice with these singleton outputs at exact times. The separation needed for disjoint tests is a fixed integer from the two paths. The contour sum with that separation is less than one for sufficiently large $\lambda$.

## 3. Finding a balanced moving box

Suppose survival has positive probability at the rate under consideration. Constants in this existence argument need not be known to the search.

Fix $\eta=\epsilon/100$, $\gamma=\eta^2$ and $\zeta=\gamma\eta^{2d}/2$. Take a finite seed $S$ with survival probability greater than $1-\zeta$. To justify this, take many singleton translates of a fixed type. For a large fixed time $t$, survival through $t$ followed by eventual extinction has arbitrarily small probability per singleton. Confine each process through $t$ to a sufficiently large box so that the loss is arbitrarily small by (1). Taking the translates far apart gives independent trials to reach $t$ in their boxes. Choose the number first using the positive singleton survival probability, then the error per trial, time and separation. A union bound for the losses gives the claim.

From one occupied site in cell $z$, a seed at $z$ after one unit of time can be forced with probability at least $p_0>0$ using only clocks in a fixed radius $r_0$ about $z$. Choose finite directed paths from each possible initial type to every site of the translated seed, schedule their arrows in order and forbid recoveries in the finite region. Use the minimum over the finitely many types. Choose an integer $N\ge1$ with $(1-p_0)^N<\eta^2$.

Take an integer $D$ sufficiently large and $v\in[-V,V]^d$, where $V>2e\lambda b_0r$ is fixed. Confine paths from $S$ to $\|z-vt\|_\infty\le D+1/2$. When a cell exits delete it, giving newly admitted sites no occupation until reached. At deterministic changes of allowed sites take the post-change convention. There are only finitely many changes over every bounded horizon at fixed velocity.

Let $p_v(t)$ be the probability this confined process is nonempty at $t$. Choose $H=H(v)$ by
$$
 \int_H^{H+1} p_v(t)\,dt=1-\gamma . \tag{3}
$$
On any fixed horizon the confined process agrees with the unrestricted one with probability tending to one uniformly over these velocities as $D\to\infty$, by (1). Hence the left side at any fixed starting time exceeds $1-\gamma$ for large $D$, and $\inf_v H(v)$ tends to infinity. For fixed $D$, the population is bounded. Each unit of time has a uniform positive conditional chance of extinction by forbidding outgoing arrows from the current population and requiring its recoveries. Thus the left side tends to zero uniformly in $v$. It is strictly decreasing wherever positive since conditional on nonextinction there is positive probability of extinction in any further positive interval by the same event.

For continuity in velocity and time, couple the processes on a common deterministic finite box up to the uniform time bound just obtained. At each fixed velocity, almost surely no Poisson event coincides with a mask change. Every cell has a single interval of admission, possibly empty. Away from change times its status converges under velocity perturbations. A zero velocity component causes no degeneracy since the half-width is a half-integer. By convexity of admission intervals a cell cannot be deleted between two times when it is allowed. Thus the reached sites at every observation time off the finite list of clock and boundary times stabilize almost surely. One checks paths successively at clock times and the observation time, requiring membership at both endpoints of each constant-site segment. This also handles simultaneous changes of several cells. Bounded convergence gives continuity of the integral in (3). Uniqueness and the uniform bound on $H$ imply continuity of $H(v)$.

For coordinate $i$ and sign $\sigma=\pm1$, let $M_{i,\sigma}(v)$ be the supremum of $\sigma(z_i-v_i t)$ over occupied cells of the confined process through time $H(v)+1$, including left limits. Use a continuous nondecreasing function $\psi$ equal to zero up to $D-2r-2$ and one from $D-r-1$ onwards. Put
$$
 S_{i,\sigma}(v)=\mathbb E\psi(M_{i,\sigma}(v)).
$$
These functions are continuous. Occupations start only at zero or an arrow time and persist until a recovery, boundary departure or the horizon. Occurrence of each start through the horizon stabilizes almost surely under perturbation since the horizon is deterministic at the fixed velocity and almost surely there is no arrow there or at a mask change. For every occupied segment the clipped end time varies continuously by taking the finite minimum of the applicable exit times and horizon. Its maximum signed displacement is the maximum at its two endpoints, using left limits. Bounded convergence proves the claim.

At $v_i=V$ the positive-side probability is at most $\eta$ for large $D$, uniformly in other velocities. Indeed a path reaching $z_i-Vt>D-2r-2$ must use $n\ge(D-O(1))/r$ arrows with $t\le rn/V$ for large $D$. Summing $|S|(\lambda b_0rn/V)^n/n!$ gives a vanishing geometric tail by the choice of $V$. The negative side has the same bound at $v_i=-V$. The vector with components
$$
 S_{i,+}(v)-S_{i,-}(v)-2\eta v_i/V
$$
therefore points strictly inward on the corresponding opposite faces. It has a zero. Indeed add this vector to $v$, project coordinatewise back to the cube and use Brouwer's fixed point theorem. The strict inward conditions exclude boundary fixed points. Fix such a zero. Each pair of opposite side probabilities now differs by at most $2\eta$.

The probability of confined extinction by $H+1$ is at least $\gamma$ by (3). If this occurs but the unrestricted process survives, a path must have left the moving box by $H+1$. At its first exit, by an arrow of displacement at most $r$ or loss of its current cell, a confined occupied site just before exit has signed displacement at least $D-r-1$ on some side. On that side $\psi(M)=1$. Thus
$$
 \gamma\prod_{i,\sigma}(1-S_{i,\sigma}(v))\le\zeta. \tag{4}
$$
Indeed use Harris's product inequality on the confined extinction indicator and all functions $1-\psi(M)$, decreasing in arrows and increasing in recoveries. Their product can be nonzero only on unrestricted extinction. The inequality follows by independent Poisson association, or finite time discretization and passage to the limit. All masks are deterministic. By the choice of $\zeta$ one side has $S_{i,\sigma}>1-\eta$. Both sides in that coordinate then have $S_{i,\pm}>1-3\eta$. Use this coordinate as $x$ and write $v_x$ for its velocity.

## 4. From encounters to seeds

Keep $S,N,V,r,r_0$ fixed and take $D$ arbitrarily large in the preceding construction. In particular $H$ is large compared with $N$ uniformly over the selected velocities.

**Side choices.** For either chosen sign, with probability greater than $1-3\eta$ the confined process reaches signed displacement greater than $D-2r-2$ by $H+1$. Take $N$ successive increasing deterministic levels below this value, all within a fixed distance of $D$, with spacing greater than $2(r+r_0+V+2)$. For large $D$ the seed starts below all levels. At each level take the first time a confined occupied cell attains or exceeds it by $H+1$, breaking spatial ties deterministically. If the stated outer displacement is reached, all levels are reached. The overshoot is at most $r$ since between arrows the relative coordinate changes continuously, with deterministic deletions only. These are stopping times by the finite succession of clocks and deterministic boundary and level crossings.

At each such time from the chosen cell attempt the one-unit trial to produce $S$ centered there, allowing trial paths to leave the original box. Each trial uses only clocks in a deterministic space-time band where the signed moving coordinate differs from its level by at most $r+r_0+V+1$. The bands are disjoint. The probability all $N$ levels are reached but every trial fails is at most $(1-p_0)^N$. Indeed explore chronologically to the first encounter, then reveal the trial in its own band. Continue chronologically to the next encounter in the original confined process, retaining earlier disclosures even where they concern later times. At a stopping time independent increments after that time remain independent upon restriction to the disjoint deterministic bands. Previously disclosed clocks can be treated as known in advance while computing subsequent encounters, leaving independent Poisson clocks in all other bands. Induction proves the bound. This exploration only estimates an existence event.

For either sign separately, except with probability at most $4\eta$ there is therefore a seed at some time $0<t\le H+2$ with
$$
 |x(z)-v_x t-\sigma D|\le0.01D
$$
for sufficiently large $D$. Its paths stay within $1.01D$ of $v_x s$ in the chosen coordinate throughout their duration, since all additive margins above are fixed independently of $D$.

**Top choices.** By (3) the confined process survives to $H$ with probability at least $1-\gamma$. At the $N$ successive times $H-N,\ldots,H-1$ choose an occupied confined cell if one exists and try the same one-unit expansion. The probability of survival to $H$ and failure of all attempts is at most $(1-p_0)^N$ by chronological conditioning. With probability at least $1-2\eta^2$ some seed produced this way is present at one of the deterministic output times $H-N+1,\ldots,H$. Now consider the increasing existence event of *any* such seed via confined paths up to the trial time and then paths within the fixed radius $r_0$ of the occupied cell used. All possible displacements $x(z)-v_x t$ lie in $[-1.01D,1.01D]$ for large $D$.

Among these finitely many possible displacement values take the smallest $a$ for which the probability of an output at displacement at most $a$ is at least $1-2\eta$. An output at displacement at least $a$ also has probability at least $1-2\eta$. Indeed failure to find one strictly below $a$ has probability greater than $2\eta$. Its intersection with failure to find one at or above $a$ has probability at most $2\eta^2$, and the two failures are positively associated.

Set
$$
 H_*=H+2,\qquad w=v_x+a/H_*,\qquad b_*=-a/2 .
$$
For a side output $x(z)-wt-b_*$ differs from $\sigma D+a(1/2-t/H_*)$ by at most $0.01D$. Since $|a|\le1.01D$, both side bounds have strict margins. For a top output the difference between $x(z)-wt$ and $x(z)-v_x t-a$ is at most $1.01D(N+2)/H_*$, which we take below $0.002D$. Both top bounds have strict margins and their times exceed $0.995H_*$. All four constructions stay within $2.1D$ of $ws$ in the chosen coordinate. Other coordinates remain in a fixed finite box since the time horizon and moving box are bounded.

Finally take rational approximations to $w,b_*$ and rational $H_0$ just above $H_*$. The displacement and strip margins persist uniformly over the horizon. Use a sufficiently large finite spatial box including all the trial paths described above. A realized output seed persists for a positive time almost surely by local finiteness of the clocks. It can therefore be inspected at a nearby later partition time without losing any required path, extending paths vertically for the short delay. The strip margins ensure every site on every path remains allowed by the whole-interval masks for sufficiently fine partitions since the variation of $ws$ on each interval tends to zero. Thus each successful realization is detected for all sufficiently fine rational partitions, for example consecutive equal subdivisions of $[0,H_0]$. Fatou's lemma gives finite tests with all four probabilities greater than $1-\epsilon$. This proves completeness.

## 5. Halting and the uniform survival modulus

Enumerate the rates and finite tests in parallel, increasing precision at every stage. For requested accuracy $2^{-n}$ stop once a certified lower rate and a certified upper rate differ by less than $2^{-n}$. Existence and termination follow from Sections 1–4, without a test for equality. Positive survival at $c$ would itself imply passage of the upper test and hence survival below $c$, a contradiction.

Given a rational tolerance $a>0$, enumerate certified rational upper rates $u>c$ and integer times $t$ until for every type the singleton survival probability at rate $u$ through $t$ is certified less than $a$. Such a pair exists by critical extinction, the finite number of types, finite-time continuity and availability of certified rates arbitrarily close above $c$. This gives a computable uniform modulus for all rates at or below $c$. It also controls eternal survival at every rate up to the selected upper rate. The proof does not require an a priori estimate on the distance from that rate to the transition.
