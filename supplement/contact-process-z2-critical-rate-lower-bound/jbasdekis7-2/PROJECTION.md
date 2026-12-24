# Uniform critical intervals from a two-coordinate projection

Let $G$ be an infinite connected simple graph of finite degree $D$. Take unit recoveries and rate $\lambda$ on each ordered edge. Write $c=c(G)$ for global survival from one site. We assume a map $\Phi:V(G)\to\mathbb Z^2$ with the following properties, taking $\Phi(o)=0$ at a chosen origin.

1. Along each edge the maximum-norm change in $\Phi$ is at most one. From each vertex there is a neighbor with first-coordinate increase one.
2. A transitive group of automorphisms acts by translations in these two coordinates. That is, for each group element $g$, $\Phi(gx)-\Phi(x)$ does not depend on $x$.
3. For every symmetry $s$ of the coordinate square fixing zero there is an automorphism $g_s$ fixing $o$ with $\Phi(g_s x)=s\Phi(x)$ for all $x$.

**The fibers can be infinite.** For example $G=\mathbb Z^2\square H$ works for any connected vertex-transitive $H$ of finite degree. No assumption of polynomial growth, amenability or unimodularity is needed.

Write $\pi(R)$ for the probability at $c$ that the process from $o$ ever reaches projected maximum norm $R$. Put $F(R)^2=R^{-1}\sum_{l=0}^{R-1}\pi(l)^2$, with $\pi(0)=1$, and
$$
 M=31\cdot2^{45}.
$$
Then
$$
 F(2^M R)\le F(R)/2,\qquad \pi(R)\le 2 R^{-1/M}. \tag{1}
$$
Sections 2–3 convert this into a uniform convergence theorem for $c$. The threshold is computable from finite rooted graph balls alone, uniformly on this class even when the projection is not given. Agreement on balls of radius $n$ gives relative error $O_D((\log n)^{-1/M})$. Section 4 improves this to a polynomial rate for the integer lattices in every dimension $d\ge2$ and their finite transitive Cartesian factors. The exponents in the estimates are small.

## 1. Steering with unbounded fibers

Apply the [expected displacement proof](DRIFT.md), taking every square and every direction in the two projected coordinates. We give the details needed for this change. Nonexplosion holds by domination by linear pure birth. A first projected hit of a positive level uses a single arrow and occurs at a finite site whenever it occurs at all. A path to the boundary can be stopped on its first visit.

Take the parameters $R,D_0=2^{30}R,\eta=2^{-42},\kappa=\eta/2$ there, writing $D_0$ for the large distance to distinguish it from the degree. Assume $F(R)\le 2\pi(R)$ and $\pi(D_0)>(1-\kappa)\pi(R)$. Call a finite set of sites in the projected radius-$R$ square good if the probability from it to reach the projected boundary at $D_0$ is at least $1-\eta$. The success paths may be required to stay in the projected square of radius $D_0$. As in the cited proof, at the first projected hit of $R$ from $o$ the probability of a good set, counting only finite hits, is **strictly greater** than $\pi(R)/2$.

Fix a finite graph distance $K$ large enough that the same probability is at least $\pi(R)/2$ when the good set is also required to lie in the graph ball of radius $K$ about $o$. Such $K$ exists by nonexplosion at the finite hit. Use only good sets satisfying this extra constraint as seeds. There are finitely many, and they are invariant as a class under automorphisms fixing $o$ and inducing a square symmetry or the identity in projection.

For each actual vertex $x$ choose an automorphism $g_x$ taking $o$ to $x$ and acting by a projected translation. A candidate at $x$ means containment of $g_x B$ for one of the seeds $B$ under consideration. For the full seed class this is independent of the chosen lift since any two choices differ on the right by an automorphism preserving the origin and projected coordinates. Thus the full-class candidate relation respects all the translations and square symmetries above. The directional subclasses defined below are also invariant under changing the translation lift. Their definition uses the full-class stopping rule and only the projected center when computing the displacement. At a fixed finite time only finitely many centers can qualify, since any qualifying center is within graph distance $K$ of a live site. First appearances use the ordinary filtration, as the occupied set makes only finitely many changes on bounded intervals.

The tests of Section 1 of the expected displacement proof use the first visits to levels of projected maximum norm. All levels are visited before the approach reaches $D_0$, since jumps of the level have size at most one. At a contact site $x$ the future singleton test in the projected square of radius $R$ around $\Phi(x)$ is the image under $g_x$ of the original test. Its success criterion includes the distance-$K$ restriction on the output set. In the second moment bound, success of a test still forces a projected hit of every smaller level. The required annuli are disjoint in projection and therefore their sets of internal clocks are disjoint in $G$. The fresh-clock argument is valid for these countable sets by the product law for the independent Poisson clocks. Infinite future disclosures concern only clocks in previously specified disjoint annuli. The first-contact process itself still uses its original restriction to the projected square of radius $D_0$.

For the rule in Section 2 there, break ties first among projected center coordinates. The random displacement depends only on the chosen projection, so any further choice of the actual vertex in that fiber is immaterial to (3) of that proof. The failures in the two halves are decreasing events for the ordinary contact diagram. For infinite fibers use finite spatial and temporal truncations and increase them to the full strip. Every finite success has a finite witness almost surely. Positive association and the half-selection argument therefore apply. Rotating a rule for a seed uses an available lift $g_s$ and the equivariance of full-class candidates. Consequently for each requested direction the subclass satisfying the conditional drift estimate still has first-hit probability at least $\pi(R)/16$, by the same union bound over eight symmetries.

Restart each step from the chosen seed alone by its lift at the chosen center. The projected distance estimates and the expected count of steps to each waypoint are unchanged. A successful path is confined only in projection. For the passage to a smaller rate first bound the duration and, if desired, also the graph radius of all witnessing paths from the input center. Indeed every success occurs by a finite time via finite paths. Uniform choices are possible since the input seed, projected offset and one of the two directions have only finitely many possibilities after translation. The event used here is simply existence of a full-class seed in the next window by the confined paths. It is invariant under change of lift. The resulting probabilities persist at a slightly smaller rate by finite-space finite-time continuity.

Finally use reached vertices, strips and the directional contour count exactly as in Section 4 of that proof. Disjointness of the projected strips implies disjointness of internal clocks, even if paths deciding reachability use the full graph. Survival at a smaller rate is impossible. This proves the same contraction, giving (1) by iteration.

## 2. Uniform finite update estimates

We use $1/D\le c\le U=2^{25}$. The lower bound is branching comparison. For completeness the projection gives a doubly infinite path by extending from $o$ in increasing and decreasing first coordinate. Negative steps are available by symmetry and transitivity. On this path at rate $U$, use time steps of length $2^{-20}$. On the usual oriented lattice with vertices $(i,k)$, $k\ge0$, $i+k$ even, call a site reached if vertex $i$ of the path is occupied at time $k2^{-20}$. Both neighbors at the next time are then reached unless the test forbidding recoveries on the three sites and requiring both outward arrows fails. The probability of failure is at most $3\cdot2^{-20}+2e^{-32}<2^{-16}$. Tests in disjoint time steps are independent. In one step the triples are disjoint within either of the two possible residue classes of $i$ modulo four.

Map $(i,k)$ to $((k+i)/2,(k-i)/2)$, taking successors to east and north. A finite reached set containing the origin has a positive winding cycle of length $m$ forcing at least $m/4$ distinct failed tests, by [the directional contour count](QUARTERS.md). At least $m/8$ have disjoint clock restrictions, by taking the larger residue class separately in each step. The probability for that cycle is at most $4^{-m}$. Summing the bound $(m/2)3^{m-2}4^{-m}$ over even $m\ge4$ gives less than one, proving the upper bound.

At $c$, start at $o$. Let $N_s=|\xi_s|$, and let $K_*$ be the total number of recovery and outgoing arrow rings on occupied sources up to extinction, including blocked arrows and taken infinite on survival. Put
$$
 L_R=[8(D+1)^3]^{-2R}.
$$
For integers $R,n\ge1$ and times $t>0$,
$$
 \begin{aligned}
 \Pr_c(K_*>n)&\le\left(2+\frac{4R(1+DU)}{nL_R}\right)\pi(R),\\
 \Pr_c(N_t>0)&\le\left(2+\frac{4R}{tL_R}\right)\pi(R).
 \end{aligned} \tag{2}
$$

Before the first projected exit, each occupied site gives a path of $2R$ steps increasing the first coordinate by one each time. Force this path during the next $2R$ units. In each successive unit forbid recoveries at the two endpoints of the corresponding edge and require its arrow. The probability is at least $[8(D+1)]^{-2R}$ since $e^{-2}(1-e^{-c})\ge1/(8(D+1))$. Greedy selection gives at least $N_s/(D+1)^{4R}$ sites at pairwise distances greater than $4R$, using the upper bound on the size of a graph ball. Their trial paths are disjoint. Thus the conditional probability of exit in the next $2R$ units is at least
$$
 1-e^{-L_R N_s}\ \ge\ \tfrac12\min(1,L_R N_s). \tag{3}
$$

Stop at $\tau$, the first extinction, projected exit, or population at least $1/L_R$. This stop is finite almost surely, since indefinitely avoiding it has conditional probability of failure bounded away from zero on successive intervals of length $2R$ by (3). At a nonempty stop the probability of eventual exit, counting any exit already made, is at least $1/2$. Hence the chance of a nonempty stop is at most $2\pi(R)$. Also if $\sigma$ is the first projected exit time, possibly infinite, then
$$
 \tfrac12 L_R\,\mathbb E_c\int_0^\tau N_s\,ds
 \le \int_0^\infty\Pr_c(s<\sigma\le s+2R)\,ds\le2R\pi(R).
$$
For the first inequality restrict (3) to $\{s<\tau\}$. The expected number of updates through this stop is $(1+Dc)\mathbb E_c\int_0^\tau N_s\,ds$ by compensation. Markov's inequality, also using $N_s\ge1$ before stopping, proves (2).

## 3. Polynomial intervals and locality

Use the same update chain as in [the occupied-site construction](ATTEMPTS.md), with $D$ directions instead of four. For each $\lambda$ write $s_n(\lambda)=\Pr_\lambda(K_*>n)$. As in Section 4 there, $(1+D\lambda)^n s_n(\lambda)$ is a rational-coefficient polynomial of degree at most $n$, and $s_n$ is continuous and strictly increasing from zero to one. Its coefficients are determined by the rooted ball of graph radius $n$. Before the last step every occupied site is within distance $n-1$, so all its neighbors are visible.

For an explicit sequence take integers $j\ge1$ and set
$$
 R_j=2^{M(j+2)},\qquad
 n_j=4R_j(1+DU)[8(D+1)^3]^{2R_j},\qquad
 s_{n_j}(u_j)=2^{-j}. \tag{4}
$$
Equations (1)–(2) give $s_{n_j}(c)\le 3\cdot2^{-j-2}$. Thus the unique positive root $u_j$ satisfies
$$
 (1-2^{-j})u_j\le c<u_j. \tag{5}
$$
The first inequality follows by the [general survival chord](networks/GROWTH.md), since survival at $u_j$ forces infinitely many updates.

In particular two graphs satisfying the hypotheses and having the same rooted ball of radius $n_j$ satisfy $\max(c_1,c_2)/\min(c_1,c_2)\le(1-2^{-j})^{-1}$. Using the largest available $j$ in (4) gives a uniform relative error $O_D((\log n)^{-1/M})$ for radius $n$. Indeed $\log n_{j+1}\le C_D R_{j+1}=C_D 2^M R_j$, and $2^{-j}=4R_j^{-1/M}$. This is a locality statement as well as a computation from finite polynomial data. The projection is used in the proof of the error, never in the finite calculation. The estimates also give a computable uniform extinction modulus in ordinary time from (2).

## 4. A polynomial modulus for integer lattices with finite fibers

Take $G=\mathbb Z^d\square H$ with $d\ge2$ and $H$ a finite connected vertex-transitive graph of order $b$, possibly a point. Each pair of coordinate projections satisfies the hypotheses, with the remaining $d-2$ coordinates part of its fiber. Write $\pi_d(l)$ for critical exit from the radius-$l$ coordinate cube, with no restriction on the $H$ coordinate. Taking at most $d$ pairs covering the coordinates and using (1) gives
$$
 \pi_d(2^{Mi})\le d\,2^{-i},\qquad
 \pi_d(l)\le2d\,l^{-1/M}. \tag{6}
$$
In particular the spatial exponent is independent of dimension and of $H$.

Let $p(t)$ be critical survival through time $t$. The [translation comparison in Section 6](polynomial.md) with the entire fiber in each target gives
$$
 p(t)\le4\pi_d(l)+
 72D\,3^d b\,\frac{l^{d+2}}{t}p(t/4)^2.
$$
Indeed translation by $e_1$ is an automorphism moving every vertex to a neighbor, so both the telescoping and the martingale jump estimate there apply. The number of sites in the target is at most $3^d b l^d$, and the independent half-time arms are bounded by transitivity and reversal. Set
$$
 l_i=2^{Mi},\qquad
 A=7200D\,3^d b\,d^2,\qquad
 t_i=A\,2^{((d+2)M-1)i}\qquad(i\ge0).
$$
Then $p(t_i)\le 5d\,2^{-i}$ by induction. This holds at zero, and for $i\ge1$ use $t_i/4\ge t_{i-1}$ and (6). Therefore $p(t)=O_{D,d,b}(t^{-1/((d+2)M-1)})$.

For a smaller degree than (4), given $j\ge1$ take
$$
 i=j+\lceil\log_2(8d+4)\rceil,\qquad
 n=4(1+DU)b\,3^d l_i^d t_i.
$$
The expected number of all rings with sources in the projected $d$-dimensional cube up to $t_i$ is at most $n/4$. Its Poisson upper tail at $n$ is smaller than $e^{-n/4}$. Therefore
$$
 s_n(c)\le\pi_d(l_i)+p(t_i)+e^{-n/4}<(6d+1)2^{-i}<2^{-j}.
$$
The same root at level $2^{-j}$ gives (5), now with degree $O_{D,d,b}(2^{((2d+2)M-1)j})$. In particular a polynomial rate holds in finite graph radius as well. This computation uses the connection only to the ordinary update law.

## 5. A faster rate using directional weights

For the same Cartesian products the first positive root method gives a smaller power of the requested inverse error. Here are details and constants. Use [the directional moment construction](ANGULAR.md) with $w(x)=z^{x_1}$, $1<z\le2$, $\theta=\log z$, and the first $d$-dimensional coordinate $x_1$. Its proofs of the harmonic shift inequality and of the lower exit estimate extend to
$$
 B(A)\ge(z-1)h(A),\qquad
 \pi_{d,a_\theta}(l)\ge z^{-l}/[b(2l+1)^d].
$$
The subscript on $\pi$ now specifies the rate. Indeed the product translations give the required eigenvalue, the kernel is symmetric under reversal and coordinate reflection, and the generator includes each arrow in direction $e_1$ at the indicated rate. In the revealment proof, the $d$-dimensional layers now include every vertex of the fiber. The chance of querying a bit is bounded by four times the quadratic-mean exit probability in (6), with a vanishing discretization error. By the union bound over coordinate pairs and the triangle inequality in the quadratic mean this quadratic mean is at most $2d(l+1)^{-1/M}$ when the chosen layer ranges from zero to $l$. The odds of reaching the boundary are at most $DU$ because of the possible initial recovery. Thus
$$
 \log(c/a_\theta)
 \le 16d(l+1)^{-1/M}\big[\theta l+\log(DU b(2l+1)^d)\big].
$$

Put $r=\lfloor n^{1/(d+1)}\rfloor$, $C=16(1+DU)b\,3^d$. For the ordinary update chain from $o$ let $b_n(z)$ be the first positive root of $\mathbb E_\lambda S(A_n)=1$ where $S(A)=\sum_{x\in A}w(x)$. The equation becomes a polynomial of degree at most $n$ on clearing $(1+D\lambda)^n$. If
$$
 2(n+1)2^{-r}+(n+1)e^{r-n/4}\le1/2,
$$
then
$$
 0\le a_\theta-b_n(z)
 \le\frac{C\log(2(n+1))}{(z-1)r}.
$$
Indeed at time $r/C$ the ordered-walk estimate uses $DU$ in place of the per-site arrow rate bound four, so the weighted contribution of walks of length at least $r$ is bounded by the first term in the condition. Within shorter range the Poisson mean of all rings is at most $(1+DU)b(3r)^d r/C\le n/16$, giving the second term as before. The supermartingale argument is unchanged.

Take $l=\lfloor r^{M/(M+1)}\rfloor$ and $z=1+1/l$ in these last two estimates. Since $c-a_\theta\le U\log(c/a_\theta)$, both bounds together give
$$
 0\le c-b_n(z)\le
 O_{D,d,b}\left((\log n)n^{-1/((d+1)(M+1))}\right).
$$
The one-coordinate weighted equation uses the coordinate label on the ball. For an unlabelled rooted-ball test replace $b_n(z)$ by the first positive root $b_n(1)$ of $\mathbb E_\lambda|A_n|=1$. This exists at or below $c$ by applying the ordinary critical harmonic function at the update times. Since reflection gives $\mathbb E_\lambda S(A_n)\ge\mathbb E_\lambda |A_n|$ at every rate, $b_n(z)\le b_n(1)\le c$. The same error thus holds without using any labels in the polynomial.

## 6. Other examples and scope

Any group with a finite symmetric generating set and a homomorphism onto $\mathbb Z^2$ meets the hypotheses for its Cayley graph if the generators project into the unit square, at least one has first projection one, and every square symmetry lifts to a generating-set preserving automorphism. Left multiplication gives the required translations when the edges multiply by generators on the right. For instance the standard Cayley graph of the discrete Heisenberg group with two generators and their inverses satisfies these assumptions. The projection is abelianization, and swapping or inverting the generators preserves the defining condition that their commutator is central. This gives (1)–(5) with infinite fibers even for a nonabelian example of polynomial volume growth. Those estimates concern exit in projection and uniform logarithmic approximation. The faster estimates of Sections 4–5 use the additional Cartesian structure.
