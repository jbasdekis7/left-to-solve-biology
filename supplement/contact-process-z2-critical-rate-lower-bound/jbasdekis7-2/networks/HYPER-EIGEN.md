# Eigenmeasures and growth derivatives at all positive rates on hyperbolic groups

Use the directed, strongly connected finite-orbit setting and notation of [the growth derivative theorem](EIGEN.md). Assume the underlying graph is nonamenable and Gromov hyperbolic, and the chosen quasi-transitive group of symmetries is unimodular. The group preserves the directed graph and rate classes. All the conclusions of that theorem hold **for every positive rate vector** $p$, without the operator test.

In particular take any non-elementary hyperbolic group with a finite set of directed generators generating it as a semigroup, positive translation-invariant rates on those directed edges, and a common positive recovery rate. Then at every such parameter the growth rate is continuously differentiable with strict derivative signs, the homogeneous eigenmeasure at that growth rate is unique up to scale, and the rescaled sum of all singleton laws converges to its stated multiple. The formulas for both kinds of derivatives use two independent configurations conditioned to contain the identity. Their intersection is almost surely finite even when both configurations are infinite. This gives a class of groups where the questions about uniqueness, convergence and derivatives in [Swart, Section 1.5, questions 1–2](https://arxiv.org/pdf/math/0507578v5) hold throughout the positive parameter range. For the subcritical regime, see [Sturm and Swart, Theorems 1–2 and Section 1.6](https://arxiv.org/pdf/1110.4777v3).

We give the changes needed in the proof of the growth derivative theorem. We do not assert its operator test at every rate. Uniform bounds below are on arbitrary compact subsets of the positive parameter space. For geometric notation and inputs use [the hyperbolic proof, Section 1](HYPERBOLIC.md), with the chosen symmetry group in [Hutchcroft, Proposition 3.4](https://arxiv.org/pdf/1804.10191v3). Graph distance is always undirected. For any fixed distance bound there is a uniform bound on the directed path length required to connect any ordered pair within that distance, since there are only finitely many such pair orbits.

## 1. A geometric isolation estimate for measures

Use locally finite, spatially invariant measures $\omega$ on nonempty configurations $S$. Say such a measure is approximable if it is a vague limit of spatially invariant measures supported on nonempty finite sets. Suppose
$$
 \sup_x\omega\{x\in S\}\le B.
$$
For every $\epsilon>0$ and depth $L$, the mass of configurations containing $x$ in which $x$ is bad for the two-direction covering is at most
$$
 C_0 B\epsilon,\qquad C_0=1/\min_i w_i . \tag{1}
$$
Here $w_i$ are the mass-transport weights and we take the exceptional count $N=N(\epsilon,L)$ of [the finite-set lemma](HYPERBOLIC.md). For a measure supported on finite sets, let each $x\in S$ send mass $1/|S|$ to each bad vertex of $S$, integrating over the measure. The outgoing mass is at most $B\epsilon$ and the incoming mass is the indicated bad mass. This proves (1) there. For limits, the approximating singleton bounds converge since there are finitely many types. Failure of the covering property has a finite witness, by compactness of the space of labelings of vertices by two directions and an exception label, with the pair constraints and at most $N$ exceptions. Thus bad mass on $\{x\in S\}$ is the increasing limit of masses of finite-coordinate tests. This proves (1).

Fix an orbit with representative $o$. We claim the following estimate. Given $\eta>0$ and $B<\infty$, there is a radius $R$ such that, for every nonempty finite $A$ and every approximable measure as above, at least half the $x\in A$ admit a $y$ in the orbit of $o$ with $d(x,y)\le R$ satisfying
$$
 \int 1_{\{y\in S\}}\Pr_p^A(\xi_u\cap S\ne\varnothing)\,\omega(dS)
 \le\eta\qquad (1\le u\le 2). \tag{2}
$$
A single $y$ works for the entire time interval. A finite sum of measures can be used as $\omega$.

To prove (2), take $\epsilon<1/2$ small. Take an integer $m$ large. In the Gromov compactification choose $2m$ disjoint closed neighborhoods of distinct boundary points, paired into $m$ forward and backward neighborhoods. Each has infinitely many boundary points in its interior. Indeed the infinite compact boundary has no isolated points, since otherwise its nonempty proper compact set of accumulation points would be invariant, contrary to [Hutchcroft, Proposition 3.4](https://arxiv.org/pdf/1804.10191v3).

Choose $L$ so large that each direction of depth $L$ from any orbit representative meets at most one of these neighborhoods, by the visual metric. Fix $N=N(\epsilon,L)$. Now take an integer $k$ much larger than $N$. Inside each of the $2m$ neighborhoods choose $k$ pairwise disjoint smaller closed neighborhoods of boundary points, lying in its interior. Pair these smaller neighborhoods according to the original pairing. This gives $mk$ pairs. The second choice of neighborhoods, made after fixing $N$, allows us to handle even very distant exceptional points.

For each small pair there is an automorphism $g$ bringing the complement of the small backward neighborhood into a compact subset of the interior of the small forward neighborhood, at distance at least $J$ from $o$ on vertices. Use a high power as in [the separation proof](HYPERBOLIC.md), with the attracting point in the interior of the small forward neighborhood and the repelling point in the interior of its partner. The images and the complement of the small forward neighborhood have a uniform positive visual separation independent of $J$, by first fixing the smaller target for the power and then avoiding the finite ball $B_J(o)$. Thus for all the pairs, if $A$ avoids the corresponding small backward neighborhood and $S$ avoids the small forward one,
$$
 (a|z)_o\le H,\quad d(a,o)\ge J\qquad(a\in gA,\ z\in S)
$$
with $H$ finite independent of $J$. By the ordered-walk sum in [the hyperbolic proof, Section 2](HYPERBOLIC.md), restricted to first radius at least $J$ and with twice the uniform maximum arrow rate, this gives
$$
 \sup_{1\le u\le2}\Pr_p^{gA}(\xi_u\cap S\ne\varnothing)\le e_J,
 \qquad e_J\to0 .
$$

Use a good $x$ for $A$ with the chosen $\epsilon,L$, and translate it to its representative, translating $A$ as well. Since $A$ is covered by two directions except for $N$ points, it meets at most $2k+N$ of the small backward neighborhoods. Similarly if $o\in S$ is good for $S$, then $S$ meets at most $2k+N$ small forward neighborhoods. Set $b=2/m+N/(mk)$. Averaging over the at least $(1-b)mk$ pairs eligible for $A$, the $\omega$-mass of $S$ containing $o$ that meet the corresponding small forward neighborhood is at most
$$
 C_0 B\epsilon + \frac{Bb}{1-b}
$$
on average, by (1). Choose a pair with at most this mass. For the other sets containing $o$ use the bound $e_J$. By taking first $\epsilon$ small, then $m$ large, then $k$ large after $L,N$ are known, and finally $J$ large, the sum of the displayed bound and $Be_J$ is at most $\eta$. By invariance this proves (2) with $y=g^{-1}o$ in the translated coordinates. The displacement bound is finite since the list is fixed and there are finitely many representatives.

## 2. Linear comparison without an operator test

For fixed $p$ use the construction of $h_p$ as a normalized Laplace transform limit and $\nu_p$ as its representing dual eigenmeasure in [the growth derivative proof, Section 1](EIGEN.md). Those steps need no operator test. In particular $\nu_p$ is approximable, $a\le h_p(\{x\})\le1$ for a common $a>0$, and $S_t^p h_p=e^{r_pt}h_p$.

Use (2) with $\omega=\nu_p$ and $\eta=a/2$. Keep distinct chosen sites $y$, in number $n\ge c_1|A|$ for some $c_1>0$ by the bounded displacement. For each selected site force isolation in the time interval $[0,u]$, $1\le u\le2$. Use a bounded directed path from the associated $x$ to $y$.

As in [the population proof, Section 3](YAGLOM.md), suppress all arrows incident to the path vertices except for the prescribed path steps in successive slots of the first half-unit. Protect the path from recovery for that half-unit and protect $y$ throughout. Require all other path vertices to recover during the next half-unit. Thin to a common probability $q_*>0$ uniformly in $p,u$ and the selected sites. Write $Z=\xi_u^A$ and $I$ for the successful sites. Given the individual event for $y$, the set $Z\setminus\{y\}$ is dominated by the unconditioned process from $A$, since the path vertices are isolated from the exterior.

For a measure $\omega$ write $F_\omega(C)=\omega\{S:S\cap C\ne\varnothing\}$. For any $\omega$ used to choose the sites in (2), the expected sum of interaction errors
$$
 \mathbb E_p\sum_{y\in I}
 \big[F_\omega(\{y\})+F_\omega(Z\setminus\{y\})-F_\omega(Z)\big]
 \le n q_*\eta \tag{3}
$$
follows by conditioning on each individual event and applying (2). Indeed the summand counts exactly the mass containing $y$ and meeting $Z\setminus\{y\}$. With $\omega=\nu_p$ this gives
$$
 e^{r_p u}h_p(A)=\mathbb E_p h_p(Z)
 \ge\mathbb E_p\sum_{y\in I}[h_p(Z)-h_p(Z\setminus\{y\})]
 \ge n q_* a/2.
$$
The first inequality holds since these increments count disjoint subsets of the hitting event. Consequently
$$
 \alpha|A|\le h_p(A)\le |A|,\qquad M_p(t)\le e^{r_pt}/\alpha \tag{4}
$$
for a uniform $\alpha>0$. Also if $r_p=0$, the martingale variance rate $\Gamma_p$ of $h_p(\xi_t)$ satisfies
$$
 \mathbb E_p^A\Gamma_p(\xi_u)\ge c_2|A|\qquad(1\le u\le2). \tag{5}
$$

Indeed use the recovery terms at $I$ with rates bounded below, and apply Cauchy–Schwarz to the expected sum of increments above with $\mathbb E|I|=n q_*$. In this case (4)–(5) give
$$
 \sup_x\Pr_p^{\{x\}}(\xi_t\ne\varnothing)\le C/(1+t)
$$
by [the stopped variance calculation, Section 3](TREE.md). Its only additional inputs are jumps bounded by one, the bound $\Gamma_p\le C h_p$ from (4), and the maximum over types as in [the finite-orbit calculation](QUASI.md).

## 3. Uniform convergence and strict signs

Use the tests $f=N,h_q,L_{q,j},D_{q,i}$ from [the growth derivative proof, Section 3](EIGEN.md), where the parameter $q$ is independent of $p$. Define the error of additivity by
$$
 E_f(A,C)=f(A)+f(C)-f(A\cup C).
$$
For each test, there is an approximable hitting function $F$ such that
$$
 0\le E_f(A,C)\le C_3 E_F(A,C) \tag{6}
$$
even for overlapping sets. For $N$ take $F=N$, represented by counting measure on singletons. For the other tests take $F=h_q$. The integrand of $L_{q,j}$ indicates a unique hit of type $j$. Its error is nonnegative and at most twice the indicator that both sets are hit. The $D_{q,i}$ are subadditive by diminishing increments of $h_q$. Moreover the generator identity gives
$$
 \sum_i b_i(q) E_{D_{q,i}}=r_q E_{h_q}+\sum_j d_j(q) E_{L_{q,j}} .
$$
The rates are bounded away from zero, proving (6).

Put $g_t=e^{-r_pt} S_t^p f$ and $F_t=e^{-r_pt} S_t^p F$. Using the same graphical diagram for starts in $A,C$, (6) carries over to $g_t,F_t$ by additivity of the process. By duality $F_t$ is represented by the measure for $F$ evolved under the dual at $p$ and multiplied by $e^{-r_pt}$.

This measure is approximable. Indeed for each fixed finite time one may evolve the finite-configuration approximants. Testing against $[A]$ gives convergence by duality and domination by a constant times the integrable finite-time population, using the uniform singleton bounds of the approximants. The singleton masses for $F_t$ are at most $1/\alpha$ by (4), uniformly in time.

Take $\omega$ to be the sum of this measure and $\nu_p$ and apply (2)–(3) at $u=1$ with arbitrary $\eta>0$. The displacement and the thinned probability may depend on $\eta$, but are uniform in $p,q,t$. Remove the successful $I$ one by one and use (6), with (3) to bound the accumulated error. For each removal the interaction for a hitting function can only decrease when the remaining set gets smaller. Thus
$$
 \begin{split}
 e^{r_p}g_{t+1}(A)&=\mathbb E_p g_t(Z\setminus I)+n q_* g_t(\{o\})-\delta_1,\\
 e^{r_p}h_p(A)&=\mathbb E_p h_p(Z\setminus I)+n q_* h_p(\{o\})-\delta_2 ,
 \end{split}
$$
where $0\le\delta_1\le C_3nq_*\eta$ and $0\le\delta_2\le nq_*\eta$.

Write $U_t,d_t'$ for the upper and lower endpoints of the ratio range $g_t/h_p$ on nonempty finite sets. They are bounded between zero and a common $C_4$ by (4) and linear growth of the tests. The intervals are nested by the eigenfunction identity. Since $e^{-r_p} n q_*/h_p(A)\ge c_\eta>0$ uniformly in $A,p,q,t$, subtracting the above identities after multiplying the second by the endpoint gives
$$
 \begin{split}
 U_t-U_{t+1}&\ge c_\eta[U_t h_p(\{o\})-g_t(\{o\})-C_4\eta]_+,\\
 d_{t+1}'-d_t'&\ge c_\eta[g_t(\{o\})-d_t'h_p(\{o\})-C_3\eta]_+ .
 \end{split}
$$

The positive parts use nesting if the original differences in brackets are negative. Thus while the width exceeds $2(C_3+C_4)\eta/a$, it decreases by at least $c_\eta(C_3+C_4)\eta$ per unit of time. This proves uniform convergence of $g_t/h_p$ to a constant $a_p(f)$ as in (5) of the growth derivative proof.

For any other homogeneous nonnegative subadditive eigenfunction at $r_p$, vanishing at the empty set and with bounded singleton values, use it in place of $g_t$ in the upper inequality only. Subadditivity suffices for that direction, and only $h_p$ is needed in (3). Since $U_t$ is then constant, the upper endpoint is attained at $\{o\}$ by sending $\eta$ to zero. The uniqueness argument in [the growth derivative proof, Section 3](EIGEN.md) applies. The same section gives continuity and vague convergence, and its Section 4 gives the growth derivative formula by the same parameter difference identity.

For strictness, the argument of Section 2 above applied to the orbit $j$ directly gives $\mathbb E_p^A L_{p,j}(\xi_1)\ge c_j |A|$ for a positive constant $c_j$. For an edge orbit $i$, select tails $y$ in its tail orbit and one edge $(y,w_y)$ of that orbit at each tail. Use (2)–(3) with the image of $\nu_p$ under $S\mapsto N_1(S)$, the closed one-neighborhood. This is approximable by taking the same image of the approximants, since each finite-coordinate test then depends on finitely many coordinates. Singleton masses are bounded by $1+D$. The positive base increment
$$
 h_p(\{y,w_y\})-h_p(\{y\})>0
$$
is constant in the orbit by symmetry. Positivity follows by killing $y$ while protecting $w_y$ in a common diagram, as in Section 4 of the growth derivative proof. Its loss upon adding $Z\setminus\{y\}$ is bounded by the $\nu_p$-mass containing $w_y$ and meeting that added set.

This is bounded by the interaction for the image measure at $y$ and $Z\setminus\{y\}$. Thus taking $\eta$ smaller than half the base increment proves $\mathbb E_p^A D_{p,i}(\xi_1)\ge c_i|A|$ for some $c_i>0$. Apply the semigroup and the uniform limit to obtain both strict derivative signs.

## 4. Boundary limits of the eigenmeasures on groups

For the rest take a Cayley graph with left translations. Let $\mu,\nu$ denote the original and dual eigenmeasures normalized at the identity $o$. They share the same $r$ by equality of the row and column sums. If $r<0$, the operator test applies by [the growth derivative theorem](EIGEN.md), including the intersection formulas. Assume $r\ge0$.

We show under either measure, restricted to configurations containing any specified vertex, that almost surely $S$ has at most two accumulation points in the Gromov boundary and no specified boundary point is an accumulation point with positive probability.

For the first assertion use (1) with $\epsilon=2^{-n}$ and $L=n$ and Borel–Cantelli. Almost surely for all sufficiently large $n$ all but finitely many points are covered by two directions of depth $n$. The diameters of these directions tend to zero in the visual metric, giving the claim.

For the second assertion fix $\xi$ on the boundary, use one eigenmeasure $\omega$ and write
$$
 b_\xi(y)=\omega\{S:y\in S,\ \xi\in\overline S\}
$$
with closure in the compactification. We claim the linear bound
$$
 \sum_{y\in B_R(o)} b_\xi(y)\le C(R+1). \tag{7}
$$
Here and below the estimates work equally with $\mu$ and $\nu$. To prove (7), let $w$ be on a geodesic ray from $o$ to $\xi$ at distance $R+4\delta+6$, with $\delta$ as in [the hyperbolic proof, Section 3](HYPERBOLIC.md). Use integers $R\ge1$.

For each $y\in S$, send one unit to each vertex $v$ within $2R+8\delta+10$ of $y$ such that there are arbitrarily distant $z\in S$ with a geodesic from $y$ to $z$ meeting $B_{2\delta}(v)$. This is an invariant measurable rule. The outgoing mass is at most $C(R+1)$ whenever $S$ has at most two boundary accumulation points. Indeed by taking subsequences of the geodesics in the locally finite graph, every such $v$ lies within $2\delta$ of a ray to one of these points. Rays from the same vertex to the same limit stay within a fixed distance at equal times. This follows from thin triangles by taking endpoints with arbitrarily large Gromov product, so the opposite side is far from any fixed initial segment. Consequently the possible vertices lie in a bounded-width neighborhood of initial segments of length $2R+O(1)$ of two fixed rays.

If $y\in S\cap B_R(o)$ and $\xi\in\overline S$, the vertex $w$ receives a unit from $y$. For $z\in S$ tending to $\xi$, the geodesic from $o$ to $z$ comes within $\delta$ of $w$ for all sufficiently distant terms. To see this, take a far point on the fixed ray with Gromov product with $z$ at $o$ larger than $d(o,w)+\delta$ and use thin triangles. A second triangle with $y$ gives the visit to $B_{2\delta}(w)$, as in the proof of (7) of the hyperbolic argument. Integrate this transport over $\omega$. The outgoing bound and unit singleton masses give (7) by mass transport.

Evolving a fixed $S$ for a fixed finite time cannot create $\xi$ as an accumulation point if it was absent. Indeed in that case choose a neighborhood of $\xi$ whose closure is a positive visual distance from $\overline S$. Gromov products between $S$ and the neighborhood are bounded. The expected number of occupied sites in it is finite by the same ordered-walk sum as in Section 1 with the given time. Thus if $P_t^\omega$ denotes the connection matrix for the dynamics of $\omega$,
$$
 e^{rt}b_\xi(o)\le\sum_y P_t^\omega(y,o)b_\xi(y).
$$

Outside $B_{\lceil C't\rceil}(o)$ the sum is exponentially small for large enough $C'$ by counting walks backwards. Inside, (7) and the trivial bound on connection probabilities give $O(1+t)$, enough for $r>0$. If $r=0$, the survival bound in Section 2 applies to both processes. A connection requires forward and backward survival in independent half-intervals, hence each probability is at most $C/(1+t)^2$. In either case $b_\xi(o)=0$. Translating gives the result at any site.

## 5. Passage to the intersection formulas

For the fixed measure $\nu$ and any fixed $w$ define
$$
 \delta(L)=\sup_{U}\nu\{S:w\in S,\ S\cap U\ne\varnothing\},
$$
over all directions of depth $L$ from $o$. Then $\delta(L)\to0$. Otherwise choose directions with depths increasing to infinity and uniformly positive mass in the display. They leave every bounded set and their visual diameters tend to zero. By compactness a subsequence approaches a single boundary point. A positive measure of configurations would meet infinitely many of them, since the measure restricted to $w\in S$ is finite. This contradicts Section 4.

Write $\mu_t=e^{-rt}\sum_x\mathcal L_p^{\{x\}}(\xi_t)$ on nonempty configurations. It converges vaguely to $m\mu$ as in [the growth derivative proof, Section 5](EIGEN.md). The measures $\mu_t$ and $m\mu$ have uniformly bounded singleton masses by (4). For each such measure $\omega$, consider $\omega(dF)\nu(dS)$ restricted to $o\in F,w\in S$. We have
$$
 \lim_{R\to\infty}\sup_\omega
 (\omega\otimes\nu)\{o\in F,w\in S,\ (F\cap S)\setminus B_R(o)\ne\varnothing\}=0. \tag{8}
$$
Indeed first fix $\epsilon,L$. The mass with $o$ bad for $F$ costs at most $C\epsilon$ by (1). For every other $F$, its two covering directions cost at most $2\delta(L)$ in the second measure.

The at most $N(\epsilon,L)$ exceptional points beyond radius $R$ cost at most $N(\epsilon,L)\delta(R)$ there, since each singleton is itself a direction of depth $R$. Take $R\to\infty$, then $L\to\infty$, then $\epsilon\downarrow0$. This proves (8).

Thus the independent configurations at the common site have almost surely finite intersection. For $w=o$ and each directed neighbor $w$, the bounded intersection tests in Section 5 of the growth derivative proof can be truncated to a finite ball by (8). This replaces the operator argument in that section. The translation identities and their limits there now give both derivative formulas without change. The same section's transport showing that each eigenmeasure charges only infinite configurations for $r\ge0$ requires no operator hypothesis.

## 6. Directed connection matrices

Return to the full unimodular setting of this note. For $r=r_p\ge0$ there are $C,\kappa>0$ such that
$$
 \|e^{-rt}P_t^p\|_{2\to2}\le C e^{-\kappa t}.
$$
In particular the unscaled operator test holds at zero growth. To see this, apply mass transport to $P_t^p$ with the positive type weights. The weighted average row and column sums are equal, so the maximum row and column sums are comparable up to constants independent of $t$. They therefore give the same growth rate for the process and the dual. Both admit (4), and at $r=0$ both admit the survival estimate after (5).

Set $Q_t=e^{-rt}P_t^p$. This nonnegative matrix satisfies $Q_{t+s}\le Q_tQ_s$ entrywise. Its row and column sums are bounded uniformly. Its entries are $O((1+t)^{-2})$, by independent forward and backward survival in half-intervals when $r=0$, and by $e^{-rt}$ when $r>0$. Its row tails beyond distance $C't$ are exponentially small for large $C'$ by ordered walks. These are precisely the bounds used for (6) and (7) of [the hyperbolic argument](HYPERBOLIC.md). Both steps work without symmetry, since the transports count ordered endpoints and submultiplication bounds the connection through the intermediate time. Hence the finite-set quantity $\eta_t$ there tends to zero for $Q_t$.

For nonnegative finitely supported unit vectors $f,g$, the level-set integral of $\min(f(x),g(y))^2$ against $Q_t(x,y)$ is bounded by $2\eta_t$. Indeed at each level apply the definition to the union of the two level sets, whose size is at most the sum of their sizes. The integral of $\max(f(x),g(y))^2$ is uniformly bounded by the row and column estimates. Cauchy–Schwarz thus bounds $\langle f,Q_tg\rangle$ by $O(\sqrt{\eta_t})$ uniformly. Positivity handles arbitrary vectors and submultiplication gives the exponential estimate.
