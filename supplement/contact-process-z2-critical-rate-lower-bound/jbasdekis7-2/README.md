# Unique intersections and susceptibility in the square-lattice contact process

Supplement to [Left to Solve candidate 20469](https://github.com/jbasdekis7/left-to-solve-biology/commit/352018633b33f707c38cec4254a51794c4520b95) by jbasdekis7, developed with Codex GPT-6 and subagents. This is a separate branch of the fork for mathematical verification. The [three files of the candidate](../../../evidence/contact-process-z2-critical-rate-lower-bound/jbasdekis7-2) and their interval $[7979/20000,5517/10000]$ are unchanged. The supplement does not indicate independent desk sign-off or acceptance.

Use recovery rate one and per-neighbor rate $\lambda$. From a singleton let $\chi_\lambda$ be the expected integral of the number of occupied sites over time. Put $c=\lambda_c(\mathbb Z^2)$.

## Survival below one half

[Corrections over six consecutive diagonals](upper/bridge/README.md) in the four-color comparison give
$$
 c\le\frac{2499999}{5000000}=0.4999998 .
$$
From a singleton the probability of survival at this rate is at least $3105996594721157467156305952809/12500000000000000000000000000000>0.24847$. Three exact integer programs accept the certificate directly at this rate, over 108,244,735 pairings representing all $16^7$ words of seven rows. Run `python3 -IS upper/bridge/endpoint.py` or `bash upper/bridge/check.sh`. The table is valid on a [rational interval of rates](upper/bridge/bridge500-interval.log) containing both $0.4999998$ and $1/2$. The certificate was found with Codex GPT-6. The direct check below one half and later additions to this folder were prepared with Claude Code (Claude Opus 5.6).

## A proposed path bound fails in high dimension

[This note](networks/PATH-BOUND.md) concerns $\mathbb Z^d$ for all $d\ge2$. For every infection rate above the survival threshold, all sites of a large cube $B$ survive with probability at least
$$
 \rho\,\exp\big(-(\kappa_d+o(1))|B|\big),
$$
where $\rho$ is the survival probability of one site. The constant $\kappa_d$ is explicit, does not depend on the rate and stays bounded as $d$ grows. For $d\ge15$ this contradicts the path bound H2 in a public reduction of a question of Fernley and Jacob, namely whether the infection can survive while the infected set does not percolate. The question itself stays open.

## One long-lived box proves survival

[One long-lived finite box](LIFETIME.md). Let $\sigma_n$ be the extinction time of the process inside a cube of side $n$ in $\mathbb Z^d$, started from full occupation. Let $\beta=\max(2d,d+2)$. If
$$
 \mathbb E_\lambda\sigma_n\ge\frac{2^{59}d^44^dn^\beta}{\lambda}
$$
for one $n\ge2$, then $\lambda>c(\mathbb Z^d)$. The rate is not increased and nothing is assumed about other boxes. At the critical rate therefore $n/(125\cdot4^d)\le\mathbb E_c\sigma_n<2^{59}d^44^dn^\beta/c$. On the square lattice the upper power is $4$. The file also gives a finite test below $c$, and for $d\ge2$ a sequence of algebraic numbers above $c$ which converges to $c$.

## Finite tests: how large the box must be, and what they cannot do

[The lifetime test above the threshold](LIFETIME-WINDOW.md). For $d\ge2$ there are constants $C,M$ that depend only on $d$ with $\mathbb E_{c+\delta}\sigma_n\ge e^{\sqrt n}$ for all $0<\delta\le1$ and $n\ge C\delta^{-M}$. So the test of [LIFETIME.md](LIFETIME.md) succeeds in a box of polynomial size, and its rates $\lambda_n$ satisfy $c<\lambda_n\le c+C'n^{-1/M}$. The exponent $M$ is astronomically large, so this is not a practical method.

[A population cap below the threshold](POPULATION-CAP.md). On an infinite connected transitive graph, if $K$ times the probability that the population from one site reaches $K$ is less than one for one $K$, then $\lambda<c$. Such a $K$ exists at every rate below $c$. The file also gives a sequential statistical test with a rigorous error probability.

[Finite lower certificates](LOWER-CERTIFICATES.md). The stationarity equations for the subsets of a box of radius $r-1$ prove $\lambda<c$ at every rate $\lambda<c(1-\pi_c(r))$ on the square lattice. Conversely, equations of range $R$ leave a gap of at least $e^{-8CR^2}$.

[Finite matrix products](MATRIX-PRODUCTS.md). A matrix product with finite matrices which clusters is never a certificate for survival on $\mathbb Z\times S$, $S$ finite, at any rate.

## Surviving infections merge, and one gap for many groups

[Coalescence](networks/COALESCENCE.md). On a finite graph, at every infection rate, two infections that both live long are joined, except with exponentially small probability in the number of time windows. On a transitive graph one finite set with a long enough lifetime forces local survival at the same rate.

[One gap for all groups with $d$ generators and a nonabelian free quotient](networks/UNIFORM-GAP.md). One $\varepsilon>0$ and one decay rate serve all these groups, and their thresholds depend on the generators only through a ball, up to an exponentially small error in its radius. The proof uses a theorem of N. Ozawa (2026).

## Strict monotonicity under covers, products and new edges

[Strict monotonicity](networks/STRICT.md). A finite critical rate strictly decreases, with an explicit factor, if a network is replaced by a cover or a product or gets new arrows, and the change is felt within a bounded distance of every site. For example $c(S\square H)\le(1-1/(72\Delta+36))c(S)$ for every infinite connected graph $S$ of maximal degree $\Delta$ and every connected graph $H$ of bounded degree with at least two vertices. For Cayley graphs $c(\Gamma)<c(\Gamma/N)$ for every normal subgroup $N\ne1$ of infinite index. Nothing is assumed about growth or amenability. A consequence is a finitely presented group whose critical rate is not a computable number.

[A second proof for quotients](networks/STRICT-QUOTIENT.md) uses a harmonic function on the quotient and a bound for the critical mean population.

## Comparing nearby infection rates

Three short files, each with a complete proof, compare the process at two rates or in two graphs. They need no planar geometry.

[Conditioning on failure](CONDITIONING.md). Condition the process at rate $\lambda$ on not travelling distance $n+m$. It still dominates, up to distance $n$, a process at a slightly smaller rate. On every infinite connected graph of bounded degree, if $\pi_c(m)\le\delta/(4c)$ for one $m$, then
$$
 \pi_{c-\delta}\big((i+1)m\big)\le2^{-i}\frac{\delta}{3c}\qquad(i\ge0),
$$
and the same holds in time with the factor $16/9$. On the square lattice this turns [the critical decay](WAYPOINT.md) into an explicit power law for the correlation length below $c$.

[Relative entropy](RELATIVE-ENTROPY.md). For an infinite connected transitive graph and $\lambda<c$ the survival probability satisfies
$$
 \rho_{\lambda'}\le\frac12\Big(\frac{\lambda'-\lambda}{\lambda}\Big)^2\big(\chi(\lambda)-1\big)\qquad(\lambda'>\lambda).
$$
So a bound $\chi(c-\varepsilon)\le C\varepsilon^{-g}$ with $1\le g<2$ would give critical extinction with an explicit rate, $p_c(t)=O\big(((\log t)/t)^{(2-g)/g}\big)$. The same inequality shows that a finite test which succeeds at $c+\varepsilon$ must use at least a constant times $\varepsilon^{-2}$ units of space-time.

[Exponential growth](networks/EXPONENTIAL-GROWTH.md). On every infinite quasi-transitive graph of exponential growth the critical process does not survive locally. For transitive graphs $G_n\to G$ with uniform exponential growth, $c(G)\le\liminf c(G_n)\le\limsup c(G_n)\le c_{\rm loc}(G)$.

## Finite tests that prove survival

[Two tests with independent boxes](SURVIVAL-TESTS.md). Each test asks for the probability of one event in two independent finite space-time boxes. If this probability is less than $1/8$, then $\lambda>c(\mathbb Z^2)$. The file also gives versions for strips and cylinders, and the protocol for a statistical bound with a rigorous error probability. It contains no numerical bound.

[The tests succeed at every rate above the threshold](SURVIVAL-TESTS-COMPLETE.md). For $\lambda>c$ the failure probability in boxes of side $2n$ is at most $n^{-B}$ for all large $n$ and all times between $n^{1+\varepsilon}$ and $n^B$. The proof quotes a theorem of T. S. Mountford (1999) on lifetimes. Its main step is a coupling lemma that holds at every rate.

## The same gap from the mean population alone

[The population criterion](networks/CAPACITY.md) proves an equivalence
at zero growth for strongly connected directed networks with nonamenable
underlying graph and finitely many orbits under a unimodular action.
The operator gap holds exactly when expected population is bounded above
and below by positive constants times the number of starting sites,
uniformly over times and finite starting sets. The proof gives a finite
horizon implication and uses a dispersed choice of the site forced to be
occupied. The lower bound for **all** starts matters.

## A square-summability criterion without a quotient

[The Hilbert space proof](networks/HILBERT-GAP.md) characterizes
exponential operator decay around the global threshold on nonamenable,
unimodular networks with finitely many vertex types. It is equivalent
to square summability of the rows of both integrated pair matrices
$\int P_tP_t^\top\,dt$ and $\int P_t^\top P_t\,dt$ at criticality.
This works for directed rates. The proof detects spatial variation of
a vector-valued harmonic function using recoveries at isolated sites.

## Exponential accuracy from one finite neighborhood

[An explicit locality estimate](networks/LOCALITY.md) bounds the difference
of two global survival thresholds by $C e^{-\zeta R}$ whenever they share
one rooted radius-$R$ ball with the same rates and directions. This requires
common bounds on the rates, degree and number of orbits, and a uniform
strict operator bound at the respective critical rates. The test uses
$O(R)$ trial rates and two population means at each trial. State counts
can be very large. The operator hypothesis excludes the square lattice.

## Arbitrary fibers over an acylindrically hyperbolic quotient

[The operator estimate survives arbitrary fibers](networks/ACYL-QUOTIENT.md)
when a unimodular symmetry group with finitely many vertex orbits
maps onto a finitely generated acylindrically hyperbolic group and
the kernel contains all vertex stabilizers. The network may be directed,
provided it is strongly connected. The proof uses a time average of
the second moment in each fiber to control the contribution from
directions with no long marked segment.

## Survival on acylindrically hyperbolic groups

[The global and local thresholds are separated](networks/ACYLINDRICAL.md)
on every finitely generated acylindrically hyperbolic group with a finite
positive system of arrow rates generating the group as a semigroup.
The connection matrix decays exponentially in operator norm through
the survival threshold. The argument uses long marked segments in
a hyperbolic space and allows nonproper actions. It builds on
Choi and Seo's work on Bernoulli percolation.

At all positive rates the exponential population growth rate has
continuous first derivatives with strict signs.
[The intersection argument](networks/ACYL-PALM.md) establishes the
two formulas for these derivatives, even when both sampled configurations
are infinite.

## A smooth threshold from two population means

Under the one-time norm test at zero growth, [the critical surface](networks/SMOOTH.md) has derivatives of every order with a Gevrey-two bound. Equating expected population sizes at times $n$ and $2n$ gives local roots converging exponentially fast in every fixed derivative. The first root of a finite polynomial of degree $O(n^3)$ in the trial rate works as well. The number of states can still be large and the exponential constants here depend on the parameter patch.

## Directed networks with a hyperbolic quotient

The [gap proof for hyperbolic quotients](networks/HYPER-QUOTIENT.md) and its [directed extension](networks/DIRECTED-QUOTIENT.md) allow infinite fibers and unequal edge and recovery rates under the stated invariance assumptions. This includes a finite-index subgroup mapping onto a non-elementary hyperbolic group. With computable labeled balls and a certified thin-triangle constant in the quotient, [the finite search](networks/QUOTIENT-TEST.md) produces a rigorous interval of any prescribed width without needing a numerical estimate of the gap in advance.

## Exponential convergence for directed populations

[An extra-site coupling](networks/EXPONENTIAL.md) proves exponential convergence of normalized expectations in a neighborhood of zero growth satisfying the one-time norm test. The old population keeps its own clocks, and corrections involve only the size of descendants of the added site. This applies to the means from every finite starting set with a common relative error bound. It also gives a Poisson equation with an exponential estimate averaged over updates.

The [sharper remainder](CUBIC.md) improves the error in the exponential moment boundary to $O(|r_p|^3)$ and in the scaled logarithmic transform to $O(\epsilon)$, using the moving variance and reward coefficients.

## The exponential tail rate near zero growth

On directed networks satisfying the connection norm assumption, the [quadratic tail calculation](QUADRATIC.md) gives the exponential moment boundary of finite total occupied time, update count, or any fixed nonnegative combination of the two. As growth $r_p$ approaches zero the boundary is $r_p^2/(2v_p M_p)+O(|r_p|^{2+\zeta})$ with $\zeta>0$, using the normalized variance and reward coefficients defined there. At zero growth the probability of exceeding $n$ has order $n^{-1/2}$ with an explicit leading coefficient. The proof uses a time average in the exponent and a bounded oscillating test to certify divergence.

## Directed finite intervals and quotients onto free groups

[Directed expansion and duality](networks/DIRECTED.md) give the same survival threshold for the forward and reversed processes under a unimodular group with finitely many vertex orbits. A supplied expansion bound yields a finite calculation with relative enclosure width $2^{-n}$. We also obtain analyticity away from the threshold on the expanding graphs.

For [a free quotient](networks/FREE-QUOTIENT.md) and [the finite-orbit version](networks/LARGE.md), we prove a strict gap between survival and repeated returns on every Cayley graph of a finitely generated large group, with symmetric positive rates. The proof counts occupation over fibers of the quotient. It allows infinite fibers, for example on $F_2\times H$ with arbitrary finitely generated $H$.

## Finite-cluster tails and population paths

[The exponential moment of the finite update count](AMENABLE.md) detects nonamenability above the survival threshold on undirected, quasi-transitive networks. A consequence is real analyticity of survival throughout the supercritical interval on these nonamenable networks. The obstruction on amenable graphs uses confined blocks and concerns the update count.

[The moving-parameter theorem](networks/WINDOW.md) gives population trajectories at and near zero growth on directed networks whenever a finite-time operator norm is below one at zero growth. Under conditioning on survival to a fixed rescaled time, the limiting type counts are multiples of one branching diffusion excursion. The argument also determines the leading order of survival, susceptibility and an external-field transform for simultaneous variation of the rates.

## Growth at all positive rates on two classes of networks

For [unimodular hyperbolic networks with a nonamenable underlying graph](networks/HYPER-EIGEN.md) and [Cayley graphs of groups with infinitely many ends](networks/ENDS.md), we obtain uniqueness and convergence for the normalized dual eigenmeasure and continuous, strictly signed growth derivatives throughout positive rate space. The second result covers free products of two infinite finitely generated groups with arbitrary finite generating set. In both cases we allow directed rates under the stated irreducibility assumptions. At zero growth the connection matrix has exponentially decaying operator norm. The proofs use a geometric separation argument and control intersections of two independent configurations.

## Enclosing the growth rate and differentiating the threshold

The [finite-time upper and lower tests](networks/SQUEEZE.md) use mean populations at times $0,T,\ldots,nT$ and one upper bound on the connection operator norm at time $T$. Under the stated strict condition, both converge to the exponential growth rate with error $O(1/n)$. A certified norm below one over a bracket allows a terminating search for the survival threshold. The same condition at criticality gives the partial derivatives of the threshold with respect to arrow weights and recovery rates.

## Global and local survival on hyperbolic graphs

The [hyperbolic graph argument](networks/HYPERBOLIC.md) separates the two thresholds on every connected, locally finite, quasi-transitive, nonamenable Gromov hyperbolic graph. It uses Hutchcroft's geometry of finite sets and bounds the mass of the connection kernel in a distant direction by counting initial segments of geodesics. A strict operator bound persists above the global threshold. In particular the population and growth results below apply on this class. The proof is qualitative and leaves the full nonamenable case open.

## Derivatives of the growth rate

On a directed graph with finitely many vertex types, write $r$ for the exponential growth rate of the expected population. If the squared operator norm of the time-$T$ connection matrix is less than $e^{rT}$ for some $T>0$, the [growth theorem](networks/EIGEN.md) gives a unique invariant dual eigenmeasure up to scale, convergence from counting measure on singletons, and continuous derivatives of $r$. Every arrow-rate derivative is strictly positive and each recovery-rate derivative strictly negative. On Cayley graphs it gives a formula in terms of intersections. These results address parts of Swart's first two questions under the displayed condition, including an open neighborhood of criticality on the nonunimodular examples.

## Effective approximation of the amplitudes

A [quantitative averaging argument](networks/RATES.md) makes the constants of the population theorem computable from finite graph balls, a computable threshold, the number of vertex types and a strict one-time operator estimate. It gives a power bound on the error of three finite-time averages, uniformly over all nonempty finite starting sets.

## Critical population and near-critical amplitudes

Under a [square-integrable operator norm condition](networks/YAGLOM.md), which holds for the nonunimodular examples, the critical survival probability from $x$ is asymptotic to $2h_x/(vt)$. Given survival to time $t$, the population divided by $t$ approaches an exponential distribution with mean $mv/2$. The same three population averages $m,l,v$ and harmonic function $h$ give the leading constants for survival just above the threshold and susceptibility just below it. The argument allows finitely many vertex types. This hypothesis has not been established here for the square lattice.

## Effective bounds from a nonunimodular action

The [finite tests and estimates](networks/QUASI.md) give a terminating search for a pair of rational rates strictly between global and local survival thresholds. With the stated effective graph data one also obtains computable constants in the $1/t$ critical survival bound and the two-sided near-critical estimates. The [literature discussion](networks/NETWORKS-PRIOR.md) describes earlier results for trees, sufficiently expanding graphs and independent percolation, and identifies the part of the more general question left open.

## Survival without repeated returns

For a symmetric contact process on a graph with a nonunimodular finite-orbit action, the [tilted susceptibility proof](networks/TILT.md) gives a strict separation $c<c_{\rm loc}$ between global survival and repeated returns to the starting site. Weighting the connection probabilities by any strictly intermediate power of the modular function makes their integral finite even slightly above $c$. The proof uses the upward reach of the process, controls collisions between attempts and then splits paths at the highest level visited. It adapts ideas from Hutchcroft's work on independent percolation.

## One coordinate is enough on a wider class of graphs

The [height proof](networks/HEIGHT.md) extends the four finite survival tests to finite-orbit networks with a real height shifted by their symmetries. A transverse section can be infinite. If a bounded moving band supports survival, repeated trials within it supply the needed seeds. Otherwise the balancing proof works in the single height coordinate. This covers nonunimodular actions and groups such as the lamplighter group, with the finite data and rate assumptions specified in the proof.

## Periodic networks with directed edges

A [moving-box construction](networks/PERIODIC.md) gives converging two-sided tests for any strongly connected finite-range periodic network on $\mathbb Z^d$ with a finite cell, rational positive recovery rates and rational nonnegative arrow weights. It includes asymmetric arrows and different types of sites. The proof balances opposite sides by changing the velocity of the box. It gives a procedure for certifying any requested precision in the global threshold, along with a computable time after which critical survival falls below any prescribed tolerance. No estimate of running time is claimed.

## Changes near the critical point

Under a linear lower bound on the critical function and volume expansion, [the field estimate](networks/FIELD.md) gives two-sided bounds on susceptibility below $c$, on survival above $c$, and on the chance of seeing a mark on an occupied site. With $r=\lambda/c-1$ and mark intensity $a$, that chance is within constant factors of $r+\sqrt{r^2+a}$, uniformly for $|r|\le1/8$ and $0<a\le1$.

## A test using connection probabilities

A [second-moment inequality](networks/OPERATOR.md) converts decay of the norm of the connection matrix into a pointwise comparison between the critical function and population size. Together with expansion it gives upper and lower bounds of order $1/t$ for critical survival until time $t$. The worked example is $T_9\square\mathbb Z$, a regular tree times an infinite line. There one obtains $h(A)\ge25|A|/4608$ from a correction counting adjacent occupied pairs.

## Eight products of a regular tree and a complete graph

The [product calculations](networks/product/README.md) give two-sided intervals for eight networks with cycles. For example
$$
 \frac{273431}{786432}<\lambda_c(T_3\square K_2)<\frac{46249}{100000}.
$$
On the lower side a potential depending on adjacent fibers has strictly negative drift. On the upper side the calculation checks the number of distinct new branches reached by a finite internal process. A separate test at a fixed time is complete on products of a regular tree and a transitive unimodular graph of subexponential volume growth.

## A quantitative calculation on trees with finite fibers

For the Cartesian product of a regular tree of degree $d\ge3$ and any finite connected transitive graph, [a stopped variance estimate](networks/TREE.md) gives explicit positive constants $a,C$ such that the probability of remaining alive at criticality until time $t\ge1$ lies between $a/t$ and $C/t$. The proof assigns disjoint regions in the tree to starting points and bounds the variance contributed by recoveries. For each fixed product the radius needed for an exit calculation with relative error of order $\epsilon$ is at most a constant times $1/\epsilon$. The finite state space can still be enormous.

## Critical values on other networks

The [harmonic function and finite tests](networks/GROWTH.md) apply to infinite connected graphs of bounded degree with finitely many vertex types under symmetries. A normalized time integral gives a critical harmonic function. Requiring its values on balls to grow rules out every other rate. Quantitative lower bounds on this growth give nested rational linear programs that converge from both sides.

The paper gives two sources of these bounds. For the square lattice one can use decay of the probability of reaching a distant boundary. On unimodular graphs with a uniform volume expansion bound, transport of the expected number of occupied sites gives the growth directly. This yields critical extinction and finite rational tests with a prescribed relative error, for instance on products of a regular tree and an integer lattice. The threshold is for global survival.

## The probability of reaching a distant point or plane

[Renewal at integer times](ORNSTEIN.md) gives asymptotic formulas for the occupation integral and probability of ever reaching a site at large distance, uniformly in direction on $\mathbb Z^d$. For a fixed subcritical rate, the probability of leaving the open square of radius $l$ from its center is $4C_\lambda e^{-\theta l}(1+O(e^{-\epsilon l}))$, where $a(\theta e_1)=\lambda$. This identifies the decay parameter of the square-exit test with the root found by the paired polynomials. No uniformity in the distance to criticality is assumed.

## The first rate with a nonexponential return tail

Start from one site and count updates on occupied sources, including blocked arrows. Let $f_n(\lambda)$ be the probability that the first positive return to a singleton occurs at update $n$. On any infinite connected transitive graph of bounded degree, the [radius of convergence](RENEWAL.md) of $\sum_n f_n(\lambda)z^n$ first reaches one at the critical rate. On the square lattice it stays one thereafter.

The same proof gives analyticity below criticality for the growth rate with directional weights $e^{t\cdot x}$. At fixed $t\ne0$, two [degree-$n$ polynomial tests](RETURNS.md) enclose the rate where that growth vanishes, with an exponentially decreasing interval length. These directional rates approach the ordinary threshold as $t\to0$. The exponential estimate is uniform only away from zero. See [the exact computation](returns.py) and [30 small intervals](returns.log).

## When the critical rate is determined by a finite neighborhood

Suppose a transitive graph has the [two-coordinate projection and symmetries](PROJECTION.md) specified in the proof. The fibers can be infinite. Agreement of unlabelled rooted balls through radius $n$ controls the relative error of the two thresholds by $O_D((\log n)^{-1/M})$, with $M=31\cdot 2^{45}$. This applies to the standard discrete Heisenberg graph and to products of the square lattice with any bounded-degree transitive graph. For $\mathbb Z^d$ times a finite transitive graph of order $b$, $d\ge2$, the error improves to $O_{D,d,b}((\log n)n^{-1/((d+1)(M+1))})$ using an ordinary degree-$n$ update polynomial.

## Moving the target reduces the required radius

[The moving waypoint proof](WAYPOINT.md) and [the rational checks](waypoint.py)
reduce the denominator in the square-lattice spatial bound from
$348300000$ to $21283500$. This gives the same improvement in the
rigorous error estimates for the exact expansion and for the two-coordinate
projection method. The count uses 20,643 admissible sequences of five
transitions in a matching along a contour. The required radii are still
too large for practical computation.

## A smaller exponent in the exact square-lattice expansion

The [two displacement rules and contour matching](MATCHING.md) give
$$
 F(2^{348300000}R)\le F(R)/2
$$
for the critical root-mean-square exit probability. This reduces the previous exponent denominator $31\cdot2^{45}$ by a factor of over three million in the square-lattice expansion and the two-coordinate projection estimates. The [rational check](matching.py) verifies the margins. The resulting radius bound is still very large, so this result controls convergence without providing a new decimal enclosure on its own.

## Steering toward a target in expectation

The [expected displacement proof](DRIFT.md) reduces the constant in the three square-lattice expansions to $M=31\cdot2^{45}$. It only requires an average drift toward the next waypoint. The [rational checks](drift.py) verify, in particular, that the total failure bound before truncating in time is below $1/200$. Even this sharper exponent is far too small to yield useful decimal places by direct truncation.

## Algebraic approximations of degree at most $n$

Count $n$ updates whose sources are occupied, including unsuccessful arrows into already occupied sites. The [update construction](ATTEMPTS.md) gives nondecreasing algebraic numbers $d_n$ of degree at most $n$ with limit $c$ and an explicit error estimate. Pair overlaps and a spanning-tree calculation strengthen the finite tests. At $n=8$ the [integer example](attempts.log) gives $0.348571413067<d_8\le0.348571413068$. Section 4 gives upper approximations using the same update process. The numerical interval for $d_8$ encloses that term alone.

The [directional proof](ANGULAR.md) uses weights $z^{x_1}$ for $1<z\le2$. It identifies a separate threshold $a_{\log z}<c$ for the weighted moment. For fixed $z$ a sequence of polynomial roots gives error at most $C_z/(n+1)$. The much slower step is passing from $a_{\log z}$ to $c$ as $z$ decreases to one. The [polynomial examples](angular.log) are checked by `python3 -IS angular.py`. Run `python3 -IS attempts.py` for the monotone construction.

## Four arcs for spatial contraction

In the [square-specific argument](QUARTERS.md), the contraction constant $M$ used in both threshold series can be reduced to $27\cdot 2^{75}<2^{80}$. The proof uses four arcs of the boundary, steers a seed from one arc to the next and counts failures along disjoint strips in a fixed direction. The [arithmetic script](quarters.py) checks the numerical margins. The new radius prescription remains impractical for direct computation.

## An exact expansion with a prescribed error

The [boundary calculation](EXACT.md) specifies finite algebraic numbers $a_n$ independently of the unknown threshold. For every $n\ge1$ it gives
$$
 (1-2^{-n})a_n\le c<a_n .
$$
Here $a_n$ is the unique positive rate at which the chance of reaching the boundary of a prescribed square is $2^{-n}$. A linear system over integer polynomials determines that probability. Section 4 converts the result to an absolutely convergent series with dyadic terms and a computable tail bound. The prescribed squares are extremely large. This gives an exact representation of $c$ with a proof of convergence, while the numerical certificates below give far better values for practical computation.

The [arithmetic script](exact_radius.py) checks the constants and the small-radius linear systems. Run `python3 -IS exact_radius.py` and compare the [output](exact_radius.log).

## Survival below 101/200

In the [four-color comparison](upper/rich/rich505_packet.md), the two telescoping corrections now each distinguish triples involving opposite colors. Keeping all 51 adjacent labels in both corrections yields
$$
 c\le
 \frac{27082802293063583657626199629121592817886595108986337040449344260289519}
 {53629342497206323571766782897155085515946717951885073041195866941064456}
 <0.50499970784603.
$$
Run `python3 -IS upper/rich/endpoint.py` for this rational rate and `python3 -IS upper/rich/rich505_compact.py` for $101/200$. In both cases the integer tests give survival probability greater than $0.25575341$ from a singleton. The [source archive](upper/rich/rich505_source.zip) includes separate dense and sparse implementations and the [interval calculation](upper/rich/rich505-interval.log) at 82,908,808 pairings over 603 central cases.

## Survival below 203/400

The [refined four-color proof](upper/shape/shape507_packet.md) distinguishes opposite and adjacent pairs. It gives survival probability at least
$$
 \frac{3227221512296853336766224517999}{12500000000000000000000000000000}>0.25817
$$
at $203/400$. The same proof and table give this bound at the exact rational rate
$$
 \frac{216351038881735312844335117785076950463750000000000000}
      {426307639092730812274376673148170887020126460000078483}
 <0.50749979367524 .
$$
Only the rate input changes. Run `python3 -IS upper/shape/shape507_compact.py` and `python3 -IS upper/shape/endpoint.py`. The [second check](upper/shape/endpoint.py) invokes the [full verifier](upper/shape/shape507_compact.py) again at the displayed rational, testing all 82,908,808 pairings over 603 transition cases. Three pairs need direct integer dot products at this endpoint. Compare [the output](upper/shape/endpoint.log). The [source archive](upper/shape/shape507_source.zip) contains the table, alternative checks, invalid controls and a calculation of the [feasible rate interval](upper/shape/shape507-interval.log). Neither endpoint check relies on the search for this interval.

## Survival at 51/100

The [two corrections in opposite directions](upper/both/both51_packet.md) give **$c\le51/100=0.51$** and a lower bound for survival from a singleton at this rate of
$$
 \frac{26388237133807085534984316007713}{10^{32}}>0.26388 .
$$
The two sums of correction terms vanish separately by cancellation along the rows. The [integer script](upper/both/both51_compact.py) checks 47,287,440 pairings covering all $16^7$ contexts, including six pairings requiring full precision after the packed check. Run `python3 -IS upper/both/both51_compact.py`. The [source archive](upper/both/both51_source.zip) includes the table construction, two independent implementations and eleven invalid controls.

## Survival at 64/125

With unit recovery and rate per occupied neighbor, **$c\le64/125=0.512$**. At this rate the [three-row correction to the four-color argument](upper/scalar/scalar512_packet.md) gives the following lower bound on survival from a single site,
$$
 \frac{2089360775708577334334208777373161}{7812500000000000000000000000000000}>0.2674 .
$$
The correction adds a difference between successive terms whose total is zero. It allows the local inequalities to depend on the colors of an additional row. The [standalone integer check](upper/scalar/scalar512_compact.py) handles 47,287,440 pairings representing all $16^7$ row contexts. Run `python3 -IS upper/scalar/scalar512_compact.py`. The [source archive](upper/scalar/scalar512_source.zip) includes two more checks, nine negative controls and the witness construction. The earlier four-color bound below uses a different certificate.

## A second exact expansion from below

For each box radius $R$, take the first positive zero $b_R$ of the determinant of the finite matrix in [the moving-box proof](KINETIC-RATE.md). Then $b_R$ increases to $c$ and
$$
 c=b_1+\sum_{R\ge1}(b_{R+1}-b_R).
$$
The proof gives an explicit error using a decision tree on time slices and the spatial contraction below. It also gives a direct subcritical survival estimate. The [integer calculation](kinetic_first.py) for the first radius verifies 52 polynomial coefficients and all 256 states for each of three choices of the walk rule. For instance, leaving the old site occupied at every jump gives $0.359026597301<b_1<0.359026597302$. The upper endpoint in this calculation bounds the first term alone. Run `python3 -IS kinetic_first.py` and compare [the log](kinetic_first.log).

## A return process at criticality

The [change of measure](kinetic/RETURN.md) turns the weighted excursions below into ordinary regeneration cycles. At the threshold the mean return time is infinite. Above the threshold the stationary probability of an empty auxiliary set equals the survival probability. A separate discrete-time proof gives nonnegative renewal coefficients for the survival sequence of any translation-invariant additive process driven by independent copies of a random map on a countable group.

## A branching factor and an exact collision correction

In dimension $d$, let $M(t)$ be the expected population from one seed and let $q=2d\lambda$. In the [walk representation](kinetic/KINETIC.md) an auxiliary set $W$ evolves alongside a walk $X$ until their first collision at time $\tau$. Then
$$
 M(t)=e^{(q-1)t}\Pr(\tau>t),\qquad
 \Pr(|\xi_t|>k)=e^{(q-1)t}\Pr(|W_t|=k,\ \tau>t).
$$
The identities hold for a family of couplings. A weighted return law to the empty auxiliary set distinguishes all three regimes. At criticality its total mass is one and its mean is infinite. The [finite checks](kinetic/check_kinetic.py) exercise the generator and renewal formulas. This argument supplies a convergent finite-matrix test for subcriticality.

## Strengthening the two-rate estimate

The [new table on the 13-site diamond](meeting/ORBIT.md) gives a coefficient $0.4375512$ in place of $0.4556171$, with an improved additive term as well. The proof covers $2/5\le\lambda<\mu\le1601/4000$ under the finite susceptibility and survival hypotheses in the article.

## A 13-site comparison

For $2/5\le\lambda<\mu\le1601/4000$, if $\chi_\lambda$ is finite and the process survives at $\mu$, the [diamond calculation](meeting/DIAMOND.md) gives
$$
 \frac{\mu}{\mu-\lambda}\le 0.4556171\,\chi_\lambda-0.6288871348 .
$$
Two integer or rational checks agree, including 10,141,696 labeled endpoint inequalities. The implication can be used with any certified upper bound on susceptibility in this rate interval.

## A square-root logarithm in dimension two

Let $h=1-\lambda/c$ and let $\mathcal L_k(x)$ be the product of iterated natural logarithms from the second through the $k$th. For every fixed $k\ge2$, the [proof using families of paths](CLASSES.md) gives
$$
 \lim_{h\downarrow0}
 \frac{h\chi_\lambda}
 {(\log(1/h))^{1/2}\mathcal L_k(1/h)^{3/4}}=\infty.
$$
It also gives the derivative estimate stated at the end of that proof. The earlier [thinning argument](interior.md) kept or discarded sites independently. The new proof groups sites whose continuations all meet at a common site before a prescribed time. Deleting one group can leave many times where all remaining paths pass through a single site. The probability of success is bounded below uniformly in the number of sites at the split.

These are analytic proofs for review. The powers are successive lower estimates on growth. Determining whether the power of $1/h$ itself exceeds one in dimension two remains a separate question.

## Applying the vacancy calculation after a site changes state

The [additional comparison](large/history/MEMORY.md) uses the conditional number of vacant boundary incidences after one activation or one extra vacancy. The [extended checker and small examples](large/history/README.md) verify these coefficients in the same binary format. This method is available for future searches. The lower bounds below retain the version of the calculation used for each witness.

## Extinction at two fifths

The [large signed calculation and all inputs](large/rate400/README.md) give
$$
 c\ \ge\ \frac{8713996352659603077318951321762}{21779234387058253488372378304405}
 > 0.40010572446190 .
$$
The independent integer checker obtains a strictly negative sum at $2/5$ on 29,330,255 nonempty shape classes. At that rate the expected time to extinction from one site is less than 799, and the expected integral of the population is less than 8,651. The [two-rate estimate](meeting/ORBIT.md) gives the larger endpoint. The [full replay](large/replay400.sh) includes four compressed parts, invalid controls and the labeled 13-site verification. This exceeds the ordinary time allowance for a desk packet. The public candidate files are unchanged.

## A reproducible larger lower bound on the square lattice

The [large certificate and its replay instructions](large/README.md) give **$c\ge0.39930092684597$**. The compressed witness contains the multipliers and choices for 9,621,809 nonempty shapes. Run `bash large/replay.sh` to recompute the dual sign and the endpoint obtained from the occupation integral. A fresh local run took 12 minutes 30 seconds including compilation and tests. This is a larger calculation outside the time and language limits of the formal three-file submission.

## Survival at 13/25

The [four-color quotient](upper/four/four_packet.md) improves the upper bound to **$c\le13/25=0.52$**. From one site the probability of survival at this rate is at least
$$
 \frac{8627600754261082004691}{31250000000000000000000}>0.276.
$$
The proof keeps one representative of each color on each diagonal and uses the number of available arrows to distinguish pairs of adjacent rows. A convexity argument reduces the number of exterior tests. Run `python3 -IS upper/four/four_compact.py` for the [integer proof](upper/four/four_compact.py). The [source archive](upper/four/four_source.zip) includes two further implementations, seven negative controls and instructions for regenerating the certificate. The three verifiers agree over 44,291,088 pairings representing $16^7$ contexts.

In a separate application of the [one-dimensional proof below](EDGE-1D.md), the [discrete-time argument](EDGE-OP.md) gives a critical width of at least $a n^{(1+\epsilon)/2}$ for planar oriented bond percolation.

## Survival at 21/40

The [three-color quotient](upper/colors/colors_packet.md) gives **$c\le 21/40=0.525$**, improving the marked-pair bound below. A row is one diagonal of the square lattice. Keeping one representative of each of three colors gives a process on a cylinder whose transitions have explicit rates. The retained process stays inside the original one. From a singleton its survival probability at this rate is at least
$$
 \frac{13906907198441536527639344137}{50000000000000000000000000000}>0.2781.
$$
Run `python3 -IS upper/colors/colors_compact.py` for a [standalone integer replay](upper/colors/colors_compact.py) or `bash upper/colors/check.sh` for the other two checks and seven invalid inputs as well. This uses the transfer arguments and precedents cited below.

## A quantitative bound near the transition

The [unique-cut proof](quantitative.md) gives a further estimate that uses no numerical input. With $h=1-\lambda/c$ tending to zero from above, it gives
$$
 \chi_\lambda\ge C_2 h^{-1}(\log(1/h))^{1/8}
 \quad\text{on }\mathbb Z^2,
 \qquad
 \chi_\lambda\ge C_1 h^{-9/8}
 \quad\text{on }\mathbb Z.
$$
Here $C_1,C_2>0$ are constants independent of $h$. In particular $h\chi_\lambda$ diverges. The [explicit bound below](meeting/critical.md) continues to apply throughout its specified interval. This new argument uses the same two-rate identity, then pairs of unique cuts in a common graphical construction. It is an analytic argument for review. The local programs below concern the preceding finite-window calculations only.

The [one-dimensional refinement](tubes.md) raises the power $9/8$ by some strictly positive amount. The proof uses a sublinear bound on spatial displacement. At the critical rate itself, the [finite-time argument](critical-time.md) gives
$$
 \frac1t\int_0^t\mathbb E_c^{\{0\}}|\xi_s|\,ds\ \ge \begin{cases}
 b_1\log t & (d=1),\\
 b_2\log\log t & (d=2)
 \end{cases}
$$
for positive constants and large $t$. This is an average over time and makes no pointwise growth claim.

In two dimensions, [keeping track of crossing mass](crossing.md) improves the lower bound on $\chi_\lambda$ by another factor of $(\log\log(1/h))^{5/8}$. A [two-subcritical-rate identity](differential.md) also gives upper bounds on the derivative of susceptibility and on the first time moment of expected population.

The [variance and spatial block argument](blocks.md) strengthens both growth estimates. For $d=1,2$ put $R_1(t)=\log t$ and $R_2(t)=\log\log t$. Then
$$
 \lim_{t\to\infty}
 \frac{\int_0^t\mathbb E_c^{\{0\}}|\xi_s|\,ds}{tR_d(t)}=\infty,
 \qquad
 \lim_{h\downarrow0}\frac{h\chi_\lambda}
 {(\log(1/h))^{1/8}(\log\log(1/h))^{5/8}}=\infty
 \quad(d=2\text{ in the second limit}).
$$
The proof of these limits uses critical extinction. It needs no estimate of the speed of critical extinction.

## A smaller upper endpoint and estimates on the square lattice

For the [marked-pair proof](upper/marked/markwin_packet.md) we keep track of whether a retained pair on one diagonal has at most one site adjacent to a retained singleton on the next. The resulting transition counts prove
$$
 c\le\frac{8}{15},\qquad
 \Pr_{8/15}^{\{0\}}(\text{survival forever})\ge
 \frac{27991152717305968726148437863}{10^{29}}>0.2799.
$$
Run `python3 -IS upper/marked/markwin_compact.py` for the [standalone integer check](upper/marked/markwin_compact.py) or `bash upper/marked/check.sh` for two additional implementations, the checks of the marking rules and negative controls. The proof adapts the diagonal method in [candidate 20482](https://github.com/jbasdekis7/left-to-solve-biology/commit/8500e7ad786ee7b2de96b6aa077579cfcef89479) and its cited matrix precedents. The candidate itself remains unchanged.

A separate [analytic argument](plateau.md) gives the following upper bounds at and just above the survival threshold, in every spatial dimension $d\ge2$. For some $C,a>0$ depending on the dimension,
$$
 \Pr_c^{\{0\}}(\text{ever reach distance }R)\le C e^{-a\sqrt{\log R}},\quad
 \Pr_c^{\{0\}}(\xi_t\ne\varnothing)\le C e^{-a(\log t)^{1/3}},\quad
 \Pr_{c+u}^{\{0\}}(\text{survival forever})\le C e^{-a(\log(1/u))^{1/3}}
$$
for maximum-norm distance, large $R,t$ and small $u>0$. It uses the block-construction idea of [Bezuidenhout and Grimmett](https://doi.org/10.1214/aop/1176990627). Applying it to the square lattice [strengthens the two limits above](consecutive.md). The factor $\log\log t$ can be replaced by the product of the second through the $k$-th iterated logarithms of $t$ for every fixed $k\ge2$, and likewise with $t=1/h$ in the second limit. These proofs and the numerical arguments are open for independent review.

## Polynomial estimates in every dimension $d\ge2$

A [stronger proof](polynomial.md) upgrades the preceding spatial and temporal estimates to powers. At the critical per-neighbor rate in dimension $d$, with $\pi(R)$ the probability of ever reaching maximum-norm distance $R$ from the origin and $\theta(t)$ the survival probability to time $t$, we obtain for some $\beta\in(0,1/2)$
$$
 \pi(R)\le C R^{-\beta},\qquad
 \theta(t)\le C t^{-\beta/(d+2-\beta)},\qquad
 \rho(c+u)\le C u^{\beta/(d+1-\beta)} .
$$
Here $\rho$ denotes survival forever from one site. A second moment bound allows trials starting at consecutive distances. Translating the target of a hitting probability martingale converts the spatial bound into a time bound. The [last two sections](polynomial.md#7-a-comparison-above-the-survival-threshold) compare rates and give power bounds for total occupied time and response to spontaneous arrivals. No existence of critical exponents is assumed.

## Growth on the line

Here $c=\lambda_c(\mathbb Z)$ and $h=1-\lambda/c$. For the critical process from one site, write $M(t)$ for its expected population at time $t$ and $\theta(t)$ for the probability that it is still alive at $t$. For some positive $\varepsilon,\delta,\beta,\kappa$ we obtain
$$
 M(t)\gtrsim t^\varepsilon,\qquad
 t^{-1/2+(\varepsilon+\delta)/2}\lesssim\theta(t)\lesssim t^{-\beta},
 \qquad
 \chi_\lambda\gtrsim h^{-4/3-\kappa}.
$$
The population estimate holds at each sufficiently large time. The susceptibility estimate concerns the limit $h\downarrow0$. Neither requires existence of critical exponents.

1. [Crossing scales and survival](EXTINCTION-1D.md) and [edge displacement](tubes.md) give the geometric inputs. These adapt prior work on oriented percolation attributed in each proof.
2. [A lower bound on population](POWER-1D.md) compares paths in a large strip with paths over a shorter interval. It combines variance from resampling spatial columns with the cost of bottlenecks in a time martingale.
3. [Relative entropy](ENTROPY-1D.md) compares the trajectories at two rates, paying for changes in the birth rate only when an occupied site has a vacant neighbor. This gives the displayed susceptibility estimate.
4. An alternative [interval comparison](TRANSFER-1D.md) and [fixed-target martingale](LOCAL-HIT-1D.md) also control the derivative of susceptibility. They give $\chi_\lambda+\lambda\chi'_\lambda\lesssim\chi_\lambda^{9/5-\kappa'}$ for some $\kappa'>0$.

These are research proofs for review. The one-dimensional arguments are independent of the numerical claim in [square-lattice candidate 20482](https://github.com/jbasdekis7/left-to-solve-biology/commit/8500e7ad786ee7b2de96b6aa077579cfcef89479).

## Predicting the location of a crossing

The [prediction estimate](prediction.md) allows one to use the lower history to predict a label assigned using the upper history. The two histories are independent before conditioning on a crossing. A label can, for example, specify the location of a path at a later time, rounded to a spatial block. Applying the estimate to ordinary block locations on the square lattice gives, for each fixed $k\ge2$,
$$
 \lim_{h\downarrow0}
 \frac{h\chi_\lambda}{(\log(1/h))^{1/8}\mathcal L_k(1/h)^{7/8}}=\infty,\qquad
 \mathcal L_k(t)=\prod_{j=2}^{k}\log_j(t).
$$
This increases the power of the iterated logarithm product from $5/8$ to $7/8$. The argument does not yet establish an exponent strictly above one for square-lattice susceptibility.

## Lengths, moments and the external field on the line

In one spatial dimension, [a moment estimate](MOMENTS-1D.md) gives $\chi_\lambda+\lambda\chi'_\lambda\lesssim\chi_\lambda^{7/4-\kappa}$ for some $\kappa>0$. The [spatial and temporal correlation lengths](SCALING-1D.md) defined by inverse exponential decay rates satisfy $\xi_\perp\gtrsim h^{-4/7-\kappa_1}$ and $\xi_\parallel\gtrsim h^{-1-\kappa_2}$ for some $\kappa_1,\kappa_2>0$. The [cluster volume argument](FIELD-1D.md) gives bounds for all positive integer moments below the transition. At criticality, with spontaneous occupation rate $f$ per site, it also gives a stationary density at least $a f^{1/3-\kappa_3}$ at small $f$ for some $a,\kappa_3>0$. These statements refer to the nearest-neighbor process on the line.

## Linear prediction on the square lattice and fluctuations on the line

The [dyadic argument](dyadic.md) strengthens the square-lattice conclusion above to
$$
 \lim_{h\downarrow0}
 \frac{h\chi_\lambda}{(\log(1/h))^{1/4}\mathcal L_k(1/h)^{7/8}}=\infty .
$$
Between two times when every crossing must pass through a single site, we try to predict the later position by continuing a past displacement. Squared deviations of a smoothed path from its chords have a bounded sum across scales. On intervals with many pairs of such times we can afford larger errors.

In one dimension, let $R_t$ be the rightmost occupied site at time $t$ from an initially full left half-line. The [edge argument](EDGE-1D.md) gives $\operatorname{Var}(R_t)\ge a t^{1+\epsilon}$ for some $a,\epsilon>0$ at criticality and all sufficiently large $t$. It uses mutually orthogonal tests at different distances behind the moving edge. The expected time to extinction on $N$ sites is at most $C N^{2/(1+\epsilon)}$. These statements address questions discussed on p. 1305 of [Durrett, Schonmann and Tanaka (1989)](https://sites.math.duke.edu/~rtd/reprints/paper50.pdf). The same proof strengthens the [spatial length estimates](SCALING-1D.md) on both sides of the transition to powers strictly above $2/3$ in the conventions specified there. These analytic arguments are offered for external review.

## A stronger two-sided estimate on the square lattice

The [mixed martingale proof](mixed.md) improves the leading power once more. Using the notation of the dyadic argument, for each fixed $k\ge2$,
$$
 \lim_{h\downarrow0}
 \frac{h\chi_\lambda}{(\log(1/h))^{1/3}\mathcal L_k(1/h)^{5/6}}=\infty.
$$
The test records a pair of times and sites through which all successful paths pass, one on each side of an interval. Its mixed change upon deleting two potential crossing sites can have either sign. A negative contribution forces an interval without any unique cut. Accounting for those intervals across groups of scales improves the bound. A power strictly above one in $1/h$ remains open.

## Counting when two sites intercept every path

A [density tail bound](tail.md) yields the following stronger version for every fixed $k\ge2$, where $\rho=(3-\sqrt5)/2$,
$$
 \lim_{h\downarrow0}
 \frac{h\chi_\lambda}{(\log(1/h))^\rho\mathcal L_k(1/h)^{1-\rho}}
 =\infty .
$$
On any admissible diagram the mass of crossings with at least a fraction $d$ of unique times is at most $C / ((\log T)d^{1/\rho})$. The proof uses two facts about the negative terms in the mixed estimate. The pairs of times that can produce them have restricted geometry. Randomly retaining half the sites at one end can turn a two-site interception into a unique cut on a shorter interval, where the same estimate applies by induction.

## A sharper estimate using both ends of the time interval

For $k\ge2$ and $\rho=(5-\sqrt{17})/2\approx0.438447$, the [two exterior density tests](density.md) give
$$
 \lim_{h\downarrow0}
 \frac{h\chi_\lambda}{(\log(1/h))^\rho\mathcal L_k(1/h)^{1-\rho/2}}
 =\infty .
$$
Here $\mathcal L_k(x)$ is the product of iterated natural logarithms from the second through the $k$th. The proof selects pairs in the middle half of the unique times. It requires evidence of such times in distant parts of the diagram as well as in neighboring intervals. This allows an induction on density within the induction on length. An entropy estimate bounds the loss at uneven divisions.

## A local calculation at 0.39896

The [updated lower proof](local960/README.md) gives $c\ge 4987/12500$ on the square lattice. The [standalone calculation](local960/run.py) and a [separate integer replay](local960/replay.log) gave $U=-50217619338542454115$. This local trial used a file-backed working array. We have not certified its resource use in the official sandbox. It is separate from both the formal candidate and the quick checks below.

The deduction in the last section also applies here, with $p=4987$, $q=12500$, $D_0=2^{18}$, $C_2=84873616546$, $s=48972076747=\lfloor577C_2/1000\rfloor$ and $\sum_X |X|h_X=4465648510874852$. Undo the original saving before applying the adjacent-pair identity. The [arithmetic](reference.py) using [these totals](local960/consequence.log) gives $c\ge0.39896313965275$. To check the implication one needs only the raw charge, the eligibility criterion, the signed array and the two local inequalities. The auxiliary intermediate estimates in the log are unnecessary.

## Results

1. [Counting unique intersections](meeting/README.md) of an evolving set and an independent stationary set gives an exact comparison between two rates. The chance of no other intersection when two distinguished occupied sites are identified is $\mu/((\mu-\lambda)\chi_\lambda)$. The first law comes from the population integral at $\lambda$ and the second from a nontrivial symmetric stationary law at $\mu>\lambda$.
2. [Two local inequalities](meeting/critical.md) give
   $$
   \chi_\lambda\ge\frac{5000000}{2439651}
   \left(\frac{c}{c-\lambda}+\frac{86847}{200000}\right)
   \qquad (7979/20000\le\lambda<c).
   $$
   In particular the lower limit of $(1-\lambda/c)\chi_\lambda$ is greater than $2.04947$ as $\lambda$ approaches $c$ from below. The proof uses survival at $5517/10000$ from the candidate.
3. [The two-neighborhood inequality](pair375/README.md) shows that an adjacent pair maximizes the joint occupation among all distinct pairs on $[7979/20000,2/5]$. It applies to the symmetric stationary law and to both occupation integrals specified there. We also give bounds for smaller rates.
4. [A signed transfer certificate](upper/README.md) gives **$c\le5499/10000=0.5499$**. The improvement uses ordered pairs of diagonal counts. Individual matrices may have negative entries. Products of two consecutive matrices have to be nonnegative in both orientations. The integer verifier checks 2,839,125 distinct pairings, covering all 78,125 seven-letter contexts.
5. [Changing the bases at the endpoints](upper/conewin_packet.md) improves this bound to **$c\le2743/5000=0.5486$**. The two bases depend on the letter and the direction. The [integer verifier](upper/conewin_compact.py) checks 3,140,625 pairings and gives a lower bound greater than $0.286$ on survival from one site at this rate.

Run `bash check.sh` in this folder with Python 3.10 or newer. The [output](check.log) includes the pointwise signs, tests on labeled states, the exact source costs and the arithmetic application below. No optimizer is needed. The local proofs can be checked without the large set enumeration. The numerical application to the published sign also needs the base certificate and its signed sums.

## Finite susceptibility at the base rate

The [candidate proof](../../../evidence/contact-process-z2-critical-rate-lower-bound/jbasdekis7-2/README.md) excludes positive singleton mass under finitely many exact symmetry and generator constraints on a fixed window at $\lambda=7979/20000$. Here is the short argument that it also proves $\chi_\lambda<\infty$. On the nonempty patterns normalize the singleton mass to one. All the constraints can use local functions vanishing on the empty pattern. The remaining nonnegative symmetric weights have total mass bounded by the size of the window. Their compact set has a strictly positive minimum for the maximum absolute generator residual, since otherwise normalization back to probabilities would give the excluded case.

From full occupancy let $d(t)$ be the decreasing singleton density. Normalize the time integral on $[s,T]$ by $\int_s^T d(t)\,dt$, dropping the empty atom. Each generator integral before normalization is bounded in absolute value by a constant times $d(s)$ by the endpoint identity and a union bound on the support. Consequently $\int_s^\infty d(t)\,dt\le C d(s)$ for some finite $C$. Differentiating the tail integral and using monotonicity gives exponential decay of $d(t)$. Duality identifies it with the chance of survival until time $t$ from one seed. The expected number within distance $12t$ is at most $(2\lceil12t\rceil+1)^2 d(t)$. Outside this range it is at most $\sum_{j>12t}(4\lambda t)^j/j!$ by counting paths. This too decays exponentially. Hence $\chi_\lambda<\infty$. If $c=\lambda$, the left side of the [identity](meeting/README.md) would diverge as $\mu$ decreased to $c$, whereas the right side would be at most $\chi_\lambda$. Thus $c>\lambda$.

## Application to the reference signed array

Write $\nu$ for the singleton-source integral in the pair proof. For every bounded local function $F$ vanishing on the empty configuration, $\nu(LF)=-\sum_z F(\{z\})$. For a hit row $F_X$, this is $-|X|$. Let $h_X$ be the signed integer multiplier of that row. All rows are evaluated as equalities before multiplying by a signed number.

The exterior replacements in the candidate use lower bounds on generator values and the inequality $\nu(LF)\le0$ on their tests. Nonnegative event indicators and nonnegative potentials satisfy this requirement. For a signed predecessor comparison the test is supported on an event requiring hits. If a singleton can meet it then the only occupied site meets a hit requirement. All free endpoints are vacant. Thus the count attains its maximum $m$ and the affine or convex centered test is nonnegative there. Equivalently one can apply the generator directly to the product of the event indicator with the signed test. This avoids subtracting two one-sided inequalities. The upper bounds on unfavorable residuals use only positivity, the hit identities and the indicated joint-occupation estimate. These steps hold with singleton mass $\chi_\lambda$ in place of stationary density.

Let $p=7979$, $q=20000$, $D_0=2^{18}$. Use the [reference run](../../../evidence/contact-process-z2-critical-rate-lower-bound/jbasdekis7-2/README.md#reference-calculation) with signed-array digest `66b7f1252cb5ec9555a83feaf3b6a4a489bc7886853f044557df5407ca609301`. Its values are

| Quantity | Value |
| --- | ---: |
| Integer upper sum $U$ | $-90132850447483676427$ |
| Undiscounted charge | $52711909104$ |
| Part $C_2$ requiring two singleton hits | $51825213725$ |
| Charge used by the candidate | $32746883400$ |
| $\sum_X \lvert X\rvert h_X$ | $4463204315755448$ |

The sign verifier reports the charges before and after the saving. To obtain the signed sum directly, take the integer vector `h` in `verify(tables,h)` and sum `int(a)*int(b)` over `zip(h,tables[2])`. Floating search proposals can differ between systems. The digest identifies the particular vector used here.

Undo the original saving $s=\lfloor qC_2/(4p+q)\rfloor$ so that $U_{\rm raw}=U+pD_0s$. For a term requiring two distinct singleton hits the nearest-neighbor estimate saves $(\chi_\lambda-1)/(4\lambda)$ per unit of charge. Thus with $B=qD_0 C_2/4$,
$$
 -qD_0\sum_X |X|h_X\le U_{\rm raw}\chi_\lambda-B(\chi_\lambda-1),
 \qquad
 \chi_\lambda\le X=\frac{qD_0\sum_X |X|h_X+B}{B-U_{\rm raw}}.
$$
The [narrow comparison](meeting/README.md) at a hypothetical survival rate $\lambda<\mu\le2/5$ then gives
$$
 \frac{\mu}{\mu-\lambda}\le J=
 \frac{4839059}{10000000}X-\frac{9979731}{20000000}.
$$
The [scalar check](reference.py) finds $J>1$ and $\min(2/5,\lambda J/(J-1))\ge0.39895409761610$. This corollary uses the reference totals. The formal candidate continues to claim 0.39895.

The original LP, enumeration and matrix-product precedents, including Cho, tanaeem-moosa-2 in [#1287](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1287) and mrcoven94-6 in [#845](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/845), are credited in the [base proof](../../../evidence/contact-process-z2-critical-rate-lower-bound/jbasdekis7-2/README.md#result-and-provenance).
