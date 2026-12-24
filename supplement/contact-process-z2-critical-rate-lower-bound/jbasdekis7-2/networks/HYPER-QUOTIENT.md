# The operator gap from a non-elementary hyperbolic quotient

Use the [finite-orbit setting](LARGE.md), allowing the target of the homomorphism to be any finitely generated non-elementary hyperbolic group $H$. Thus a unimodular symmetry group $\Gamma$ acts on a connected locally finite graph with finitely many vertex orbits, and the surjective homomorphism $\psi:\Gamma\to H$ kills all vertex stabilizers. Use arrow rates $\lambda a(x,y)$ with $a$ positive, invariant and symmetric on edges, and unit recoveries.

**Theorem.** For some $v>c$ and $C,\kappa>0$,
$$
 \|P_t^\lambda\|_{2\to2}\le Ce^{-\kappa t}\qquad (0\le\lambda\le v,\ t\ge0). \tag{1}
$$
Here $P_t^\lambda(x,y)$ is the probability of a connection from $(x,0)$ to $(y,t)$ and $c$ is the global survival threshold. In particular the local survival threshold exceeds $c$. This applies to every Cayley graph of a finitely generated group with a finite-index subgroup mapping onto a non-elementary hyperbolic group, with arbitrary symmetric positive translation-invariant weights. Examples include $H\times K$ with $K$ any finitely generated group. The original graph may have very large fibers and need not be hyperbolic.

We use the [free quotient argument](FREE-QUOTIENT.md), abbreviated F, and its [finite-orbit extension](LARGE.md), abbreviated L. The main changes are a family of disjoint shadows for the launching argument, then a susceptibility estimate and a bound on the normalized occupation operator. The last steps avoid assuming that paths must pass near a geodesic. We use the geometry of [the hyperbolic proof](HYPERBOLIC.md), abbreviated G, including the two-direction lemma from [Hutchcroft](https://arxiv.org/pdf/1804.10191v3). All geometry here refers to a fixed finite generating set of $H$, with basepoint $1$, length $|z|$ and Gromov product $(x|y)$ at $1$.

Use the labels and the transfer identity L (1), writing $\pi(x)$ for the first label and $l\ge1$ for a bound on its step lengths. Write $o_i$ for the representatives labeled $(1,i)$, $i=1,\ldots,k$.

## 1. Shadows and a code

Let $d\ge1$ be a hyperbolicity constant large enough that geodesic triangles are $d$-thin and $(x|z)\ge\min((x|y),(y|z))-d$. Choose three hyperbolic elements with six distinct attracting and repelling points. For sufficiently large powers $\tau_j$ of the three, the products of any two different members of the list of six powers and inverses are at most $A-4d$, with fixed $A$ independent of further increases in powers. This follows by visual separation of the six boundary points, as in G §1. Put
$$
 R=A+3d,\qquad L_0=R+4d,\qquad
 S(g)=\{x\in H:(x|g)\ge |g|-R\}.
$$
Take the powers sufficiently large that $|\tau_j|>10(L_0+A)$.

Split all elements $g$ with $|g|>10(L_0+A)$ into three classes by choosing $\tau=\tau_j$ with
$$
 (g^{-1}|\tau)\le A,\qquad (g|\tau^{-1})\le A .
$$
Each constraint excludes at most one index. For one fixed class write
$$
 D=\{x\in H:(x|\tau^{-1})\le L_0\}.
$$
Each extended letter $u=g\tau$ has
$$
 uD\subset S(g)\cap D,\qquad |ux|\ge |x|+1\quad(x\in D). \tag{2}
$$
Indeed $(\tau|\tau x)=|\tau|-(\tau^{-1}|x)\ge|\tau|-L_0$, so $(g^{-1}|\tau x)\le A+d$. Therefore $(g|ux)\ge |g|-A-d$ and $(ux|\tau^{-1})\le A+d$. The length formula gives (2).

For $\lambda\in[c/2,c]$ let $q_\lambda(z)$ be the maximum probability over the $k$ singleton starts of ever hitting the fiber over $z$, and put $q=q_c$. The comparisons in L §2 give
$$
 q_\lambda(zu)\ge a q_\lambda(z)q_\lambda(u)
$$
for fixed $a>0$, and probabilities starting and ending with specified types are at least $a q_\lambda(z)$, decreasing $a$ as necessary.

Define $d_*$ as in F §1 using sets of elements $g$ with pairwise disjoint $S(g)$ in place of prefix-free sets. Then $0<d_*\le1$. Indeed distinct strings of $n$ extended letters from one such class represent distinct elements by (2), disjointness and $1\in D$. The sum of $q_\lambda$ over them is bounded by $\sum_H q_\lambda<\infty$ for $\lambda<c$, and below by
$$
 \left[a^2 q_\lambda(\tau)\sum_{g\text{ in class}}q_\lambda(g)\right]^n.
$$
The bracket cannot exceed one. Increase $\lambda$ to $c$, sum over the three classes and include the bounded-length exceptions. This gives the bound at exponent one. For the lower bound on $d_*$ use exponential group growth, $q(g)\ge b^{|g|}$ for some $b>0$ and the fact that on each sphere a fixed positive fraction of points can be chosen with their shadows disjoint. Indeed intersecting shadows on one sphere have centers at distance at most $2(R+d)$ by the product inequality. Exponential growth of balls implies exponential growth along at least a subsequence of spheres.

Choose the exponents in F (3) with the stronger condition
$$
 (1+\delta)d_+<8/7,\qquad \delta=1/10 .
$$
The divergent supremum at $d_-$ gives a single class with a finite family $g_i$ of disjoint shadows for which the extended letters $u_i=g_i\tau$ admit fixed-type trials as in L §2. Specifically use start and end type one, success probabilities $0<b_i<1$ after thinning, and $\sum_i b_i^{d_-}>1$. The fixed losses from appending $\tau$ and requiring those types are absorbed by divergence. Fix finite common radius $R_*$ and duration $T_*$ of the trials. The stopped strings $w$ from F §1 obey F (5). Their sets $wD$ are pairwise disjoint by (2), since no stopped index string is a proper prefix of another. This includes the convention of just the empty string at $M=1$.

## 2. Reserving disjoint regions

From each $o_i$ at criticality let $X_{z,p,i}$ be the total occupation time over $z$ using paths whose every projected vertex $y$ satisfies
$$
 d_H(p,y)\le d_H(p,z)+l,\qquad p\in H. \tag{3}
$$
If the start violates this constraint set the variable equal to zero. We prove the following. For any finite $E\subset H$ and any assigned $p_z,i_z$ there is an $E'\subset E$ with $|E'|\ge c_0 |E|$ and buffers $v_z$ from a fixed finite list such that the targets $zv_z w$ for all $z\in E'$ and all stopped strings $w$ have pairwise disjoint shadows, and
$$
 q(zv_z w)\ge c_1 b(w)\,\mathbb E(X_{z,p_z,i_z}\wedge M). \tag{4}
$$

**Geometry.** Take five disjoint closed neighborhoods of boundary points in the visual compactification, each having infinitely many boundary points in its interior as in [the geometric isolation argument](HYPER-EIGEN.md). Choose a common depth so large that each direction at $1$ of that depth meets at most one neighborhood. By G §1 at least half of $z\in E$ have $z^{-1} E$ contained in two such directions with at most $N$ exceptions. For each good $z$, the directions and two points $z^{-1}, z^{-1}p_z$ together miss one neighborhood. Inside each of the five neighborhoods choose $N+1$ disjoint smaller closed neighborhoods with boundary points in their interiors. Thus there is a member $W$ of this fixed list missing all of $z^{-1}E, z^{-1}, z^{-1}p_z$.

For each such $W$ take a closed neighborhood $V$ of a boundary point inside its interior. There is a fixed $B$ such that $(x|y)\le B$ whenever $x\in V$ and $y\notin W$, by positive visual separation. Set
$$
 U=\{x\in V\cap H: |x|\ge J\},\qquad J>2B+l .
$$
Then $zU$ avoids the region (3) with $p=p_z$. Also any common point $u$ of two chosen regions $zU,z'U'$ would imply
$$
 d_H(z,z')=(z^{-1}z'|z^{-1}u)+((z')^{-1}z|(z')^{-1}u)\le 2B.
$$
Take a maximal subset $E'$ of good centers with pairwise distances exceeding $2B$. This has the required size by bounded ball volume. Their chosen regions are disjoint.

**Buffers.** For each $W$ choose a long element $\beta$ with $\beta$ deep inside $V$ and $(\beta^{-1}|\tau)\le A$. More precisely, take a high power of a hyperbolic element whose attracting point is in the interior of $V$ and whose repelling point is near the attracting point of another one of the initial three elements, different from the one used for $\tau$. Such distinct attracting and repelling points can be chosen in the prescribed open sets by [Hutchcroft, Proposition 3.4](https://arxiv.org/pdf/1804.10191v3). To see the product bound, take the initial powers so large that the attracting point of this other element has a neighborhood all of whose vertices have product at most $A$ with $\tau$, possible by the same positive visual separation used to choose $A$.

Set $v_z=\beta\tau$. By increasing $|\beta|$ with the same attracting and repelling points, all of $v_zD$ and its $lR_*$ neighborhood lie in $U$. Indeed $(\beta|\beta\tau x)\ge |\beta|-A-d$ for $x\in D$, so the whole indicated neighborhood converges uniformly to the attracting point. Also
$$
 ((z\beta)^{-1}|\beta^{-1})=|\beta|-(z^{-1}|\beta)\ge |\beta|-B.
$$
Hence $((z\beta)^{-1}|\tau)\le A+d$. In particular, for $a=zv_z$ we have
$$
 (a^{-1}|\tau^{-1})\ge|\tau|-A-d. \tag{5}
$$

Property (5) passes from $a$ to $au_i$, since $(a^{-1}|g_i)\le A+d$ follows from (5) and $(g_i|\tau^{-1})\le A$. For any $a$ satisfying (5), $S(a)\subset aD$, because $(a^{-1}|a^{-1}x)=|a|-(a|x)\le R$ for $x\in S(a)$ and (5) gives $(\tau^{-1}|a^{-1}x)\le R+d$. Thus
$$
 S(zv_z w)\subset zv_z wD\subset zv_z D\subset zU .
$$
The disjointness of the outer regions for different centers and of the $wD$ for one center proves the claimed shadow property.

**Trials.** Apply F §2 with the finite-type version L §2 inside the reserved labels projecting to $zU$. The hypotheses needed there hold as follows.

* The component containing $(zv_z,1)$ contains the projections with types of every trial ball in the construction. In fact the centers project to $zv_z w'$ with $w'$ a codeword prefix, hence to $zv_zD$. Their $lR_*$ neighborhoods lie in $zU$. The balls themselves are connected and each codeword has a successful realization. After translating by $z^{-1}$ the component depends only on the choice from a fixed finite list.
* Each type over $z$ has a bounded label path to the buffer. Cut it on first entering that component, using the outside process up to the crossing and an internal bounded path thereafter. All paths counted by (3) are available before entering. If (3) excludes the start, (4) is trivial.
* Stage centers with intersecting trial balls have bounded index difference. Indeed the distance between two successive-prefix positions is the length of the intervening product, at least the number of intervening letters by (2). The initial path has bounded length. The transfer L (1) therefore gives exactly the launch estimates of L §2, including integration over the second launch time in F (7).

The independent-clock comparison up to first encounter and the stopped occupation comparison in F §2 now give (4), uniformly in the choices.

## 3. Summability of projected occupation

Define
$$
 u_M(z)=\sup_{p,i}\mathbb E(X_{z,p,i}\wedge M),
 \qquad a(z)=\sup_{p,i}\mathbb E X_{z,p,i}^{1-\delta}.
$$
On an arbitrary finite subset of $\{u_M>x\}$ pick witnesses $p,i$ exceeding $x$. By (4), the shadow bound at $d_+$ and F (5),
$$
 \#\{u_M>x\}\le C M^{d_+-d_-}x^{-d_+}.
$$
The part of the fractional moment from $X_{z,p,i}<1$ is at most $C u_1(z)$. Indeed on first hitting the restricted target one site there lasts until its next recovery, giving $\mathbb E(X_{z,p,i}\wedge1)\ge(1-e^{-1})\Pr(X_{z,p,i}>0)$. Dyadic summation as in F §3 gives $a\in\ell^r(H)$ for every $r>d_+$.

Let
$$
 G_\lambda(z)=\max_i\int_0^\infty\sum_{\pi(y)=z}P_t^\lambda(o_i,y)\,dt,\qquad
 B_\lambda(z)=\sup_{p,i}\mathbb E_\lambda X_{z,p,i},
$$
where $X$ in the last formula uses the current rate. For $c/2\le\lambda<c$, use $L=\|G_\lambda\|_2$. As in F (8) and L §3, the martingale predicting unrestricted occupation in one fiber has expected squared jump sum at most $CL^3$. Hence
$$
 B_\lambda(z)\le C a(z)^{1/(1+\delta)} L^{3\delta/(1+\delta)},\qquad
 \|B_\lambda\|_{8/7}\le C L^{3\delta/(1+\delta)}. \tag{6}
$$

Split each path to a site over $g$ at its first arrival at a projected vertex $h$ of maximal length, using the arrow from its predecessor with label $k'$. Before that arrow the path obeys (3) with $p=1,z=k'$, since $|h|\le|k'|+l$.
After the arrow, reverse and translate the target to its representative. This path obeys (3) with $p=g^{-1},z=g^{-1}h$. Thus by L (1), summing the constrained suffix probabilities over the target fiber and integrating the duration costs at most $C B_\lambda(g^{-1}h)$. As in F §4, counting the possible arrows gives
$$
 G_\lambda(g)\le B_\lambda(1)1_{\{g=1\}}+
 C\sum_h\sum_{|s|\le l}B_\lambda(hs)B_\lambda(g^{-1}h).
$$
Young's inequality with both factors in $\ell^{8/7}$ gives
$$
 L\le\|G_\lambda\|_{4/3}\le C L^{6\delta/(1+\delta)} .
$$
The exponent is below one. Hence by monotone convergence
$$
 G_c\in\ell^{4/3}(H). \tag{7}
$$

## 4. A susceptibility bound from two independent configurations

Write $\mathcal G_\lambda(x,y)=\int_0^\infty P_t^\lambda(x,y)\,dt$ on the original graph and $X_\lambda=\max_x\sum_y \mathcal G_\lambda(x,y)$ for $\lambda<c$. We claim
$$
 X_\lambda\le C/(c-\lambda)\qquad(c/2\le\lambda<c). \tag{8}
$$

Use the spatially invariant measure
$$
 \nu_\lambda=X_\lambda^{-1}\int_0^\infty
     \sum_x\mathcal L_\lambda^{\{x\}}(\xi_t)\,dt
$$
discarding the empty set, and let $\nu_c$ be any vague subsequential limit off the empty set. Such limits exist by the singleton bounds and inclusion-exclusion as in [the eigenmeasure proof](EIGEN.md) §1. By path reversal the singleton masses are normalized expected integrated populations. They are in $[b,1]$ for a common $b>0$ by bounded-time reachability of every type. Also
$$
 h(A)=\nu_c\{B:B\cap A\ne\varnothing\}
$$
is harmonic at $c$ by [the critical potential construction](GROWTH.md).

Let $K_\lambda(x,y)=\nu_\lambda\{A:x,y\in A\}$, also at $c$. Then
$$
 K_\lambda\le C\int_0^\infty P_t^c(P_t^c)^\top\,dt
   \le C\mathcal G_c^2 \tag{9}
$$
entrywise. Indeed use the product of the two prediction martingales as in [the eigenmeasure proof](EIGEN.md) §2. At time $s$, the sum over all starts of expected jump rates affecting a vertex $u$ is bounded by the sum of the singleton mean populations from $u$ and from its neighbors weighted by the incoming rates. Its time integral is at most $CX_\lambda$. The two absolute jump sizes of predictions for occupation at $x,y$ are bounded by $P_{t-s}^\lambda(x,u)$ and $P_{t-s}^\lambda(y,u)$. Integrate the initial term and the jump term, divide by $X_\lambda\ge1$, and pass to the limit for $\nu_c$. For the second inequality use $P_t^c(x,u)\le\mathcal G_c(x,u)$ by retaining the site until its next recovery.

The rows of $\mathcal G_c^2$ have uniformly bounded $\ell^2$ norms. Indeed for starts over $1$ the row sum over a fiber $z$ is at most $(G_c*G_c)(z)$, which belongs to $\ell^2$ by (7). By invariance and the finite number of types, these row norms outside graph distance $r$ tend uniformly to zero as $r\to\infty$.

We infer that for independent copies under the two measures,
$$
 (\nu_\lambda\otimes\nu_c)\{(A,B):A\cap B=\{x\}\}\ge b_0>0 \tag{10}
$$
uniformly over sites and subcritical rates under consideration. To prove this, evolve the first measure one unit at $\lambda$, obtaining a measure dominated by $\nu_\lambda$ by shifting the time integral. Start with $x$ in both sets and in the first process suppress every arrow incident to $B_r(x)$, keep $x$ free of recoveries and require a recovery at every other site of the ball.
The forcing has a uniform positive lower probability for fixed $r$. Conditional on it, the exterior is dominated by the unrestricted evolution. Thus before multiplying by that forcing probability, the loss from additional common sites is at most
$$
 \sum_{y:\,d(x,y)>r}(K_\lambda P_1^c)(x,y)K_c(x,y)=o(1)
$$
by (9), Cauchy–Schwarz and boundedness of the single-time operator. Take $r$ large enough for this to be below $b^2/2$. This proves (10).

Put $L_c(A)=\sum_{x\in A}[h(A)-h(A\setminus\{x\})]$. Harmonicity at $c$ gives the generator at $\lambda$ applied to $h$ as $-(1-\lambda/c)L_c$. Integrating from a singleton $o_i$ to extinction in mean gives
$$
 h(\{o_i\})=(1-\lambda/c)\int_0^\infty
   \mathbb E_\lambda^{\{o_i\}}L_c(\xi_t)\,dt .
$$
Indeed the drift is integrable and the subcritical mean tends to zero. Each increment in $L_c(A)$ equals the $\nu_c$-mass of $B$ with $A\cap B=\{x\}$. Send that increment from the initial site to $x$, averaged over the process and integrated in time. By mass transport with the weights $w_i$ of L (1),
$$
 \sum_i w_i h(\{o_i\})
 =(1-\lambda/c) X_\lambda
 \sum_i w_i (\nu_\lambda\otimes\nu_c)\{A\cap B=\{o_i\}\}.
$$
Now (10) proves (8).

## 5. The integrated operator is small compared to susceptibility

We prove
$$
 \lim_{\lambda\uparrow c}\|\mathcal G_\lambda\|_{2\to2}/X_\lambda=0 .\tag{11}
$$
For $s\ge0$ put $p_s(y)=\max_i\sum_{\pi(u)=y} P_s^\lambda(o_i,u)$, so $\int_0^\infty p_s(y)\,ds\le k G_\lambda(y)$. For any $s\le T$,
$$
 G_\lambda(z)\le \int_0^T p_v(z)\,dv+\sum_y p_s(y)G_\lambda(y^{-1}z)
$$
by splitting at $s$. Both $\sum_y G_\lambda(y)$ and $\sum_y G_\lambda(y^{-1})$ are at most $k X_\lambda$. Fix $T\ge1$ and $r=\lceil C_2 T\rceil$ large enough that $\sum_{|y|>r}p_s(y)\le C_3 e^{-T}$ uniformly in $s\le T$. This follows by ordered arrow walks, since step lengths are at most $l$.

Take a nonempty direction $S$ of depth $r+8d+12$ at $1$. As in G §3, there is a vertex $w$ such that for every $|y|\le r$ and $z\in S$, every geodesic from $y$ to $z$ meets $B_{2d}(w)$ within the first $m=2r+8d+10$ steps. In particular, for each fixed $u\in H$ the number of $y$ satisfying $|y|\le r$ and $yu\in S$ is at most
$$
 (m+1)|B_{2d}(1)|.
$$
Indeed translate a single geodesic from $1$ to $u$ by $y$ and use the intersection condition. Each prefix vertex and each possible visited point determine $y$ uniquely.

Average the splitting inequality over $0\le s\le T$ and sum over $z\in S$. In the part with $|y|\le r$ sum first over $u=y^{-1}z$. By the last count,
$$
 \sum_{\substack{|y|\le r\\yu\in S}} \int_0^T p_s(y)\,ds
 \le C\sqrt T \,\|G_c\|_2 .
$$
Consequently
$$
 \sum_{z\in S}G_\lambda(z)\le C_T+C X_\lambda(T^{-1/2}+e^{-T}), \tag{12}
$$
with $C_T$ finite by the ordinary finite-time branching bound. No pointwise time decay is assumed.

Now let $F\subset H$ be finite nonempty. Apply G §1 to $F$ with exceptional fraction $\epsilon$ and the depth in (12). At the good points of $F$ the contribution from the two directions is bounded by (12). The at most $N=N(\epsilon,T)$ exceptions cost at most $N\|G_c\|_2$ per good point. The other points cost at most $k X_\lambda$ each. As $X_\lambda\to\infty$, taking successively $\lambda\uparrow c$, $T\to\infty$ and $\epsilon\downarrow0$ proves
$$
 \sup_F\frac{\sum_{x,y\in F}G_\lambda(x^{-1}y)}{|F|X_\lambda}\longrightarrow0 .
$$
This also holds for the symmetric kernel $G_\lambda(x^{-1}y)+G_\lambda(y^{-1}x)$, whose row sums are at most $2kX_\lambda$. The squared level set argument in G §4 therefore gives operator norm $o(X_\lambda)$ for this kernel on $\ell^2(H)$.

The block of $\mathcal G_\lambda$ from the fiber of $x$ to that of $y$ has row and column sums bounded by $G_\lambda(x^{-1}y)$ and $G_\lambda(y^{-1}x)$ respectively, by symmetry. Applying the row and column sum bound to each block and using the vector of input norms over fibers proves (11).

## 6. Increasing the rate

Let $\mathcal A$ be the weighted adjacency matrix $(a(x,y))$. By (8) and (11) there are $\lambda<c<v$ such that
$$
 (v-\lambda)\|\mathcal A\|\,\|\mathcal G_\lambda\|<1 .
$$
Insert independent extra arrows of rates $(v-\lambda)a(x,y)$. Counting all ordered sequences of these arrows on witnessing paths gives
$$
 \mathcal G_v\le \sum_{n\ge0}\mathcal G_\lambda
      [(v-\lambda)\mathcal A\mathcal G_\lambda]^n
$$
entrywise. This follows by the factorial moment formula and independence of the intervening time intervals of the original diagram, integrating their durations. The series converges in operator norm, so $\|\mathcal G_v\|<\infty$.

Finally for $f\ge0$,
$$
 \int_0^\infty\|P_s^v f\|_2^2\,ds\le\|\mathcal G_v f\|_2^2
$$
by $P_s^v\le\mathcal G_v$ entrywise from the recovery bound. For $t>0$, $f,g\ge0$, splitting at $s$ and using symmetry gives
$$
 t\langle f,P_t^v g\rangle\le \int_0^t\langle P_s^v f,P_{t-s}^v g\rangle ds
 \le \|\mathcal G_v\|^2\|f\|_2\|g\|_2 .
$$
Thus at some fixed time the norm is below one. Submultiplication and monotonicity give (1).
