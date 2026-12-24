# A strict survival gap on Gromov hyperbolic graphs

Let $G$ be a connected, locally finite, quasi-transitive, nonamenable Gromov hyperbolic graph. Use the contact process with unit recovery and rate $\lambda$ on each ordered edge. Write $c$ for the threshold for global survival from a singleton, $c_{\rm loc}$ for the threshold for repeated returns to a fixed vertex, and
$$
 P_t^\lambda(x,y)=\Pr_\lambda^{\{x\}}(y\in\xi_t).
$$

**Theorem.** There are constants $v>c$, $C<\infty$ and $\kappa>0$ such that, for $0\le\lambda\le v$,
$$
 \|P_t^\lambda\|_{2\to 2}\le C e^{-\kappa t}\qquad(t\ge0) .\tag{1}
$$
In particular $c<c_{\rm loc}$. The [critical population limits and near-critical amplitudes](YAGLOM.md) and [growth derivatives in a neighborhood of criticality](EIGEN.md) apply on this class.

[Lyons, Section 8, p. 34](https://arxiv.org/pdf/math/9908177) asks the strict-gap question for all nonamenable transitive graphs. We address the hyperbolic subclass. Our main geometric input is [Hutchcroft, *Percolation on Hyperbolic Graphs*](https://arxiv.org/pdf/1804.10191v3), referred to below as [H]. The paper proves the analogous operator gap for Bernoulli percolation. We use its geometric results about finite sets and its idea of bounding the mass of a two-point kernel toward distant half-spaces. Here the first probabilistic step is to separate two occupied sets by a symmetry and use a unit of evolution to restore a marked occupation. A second step counts initial portions of geodesics to bound the critical connection kernel.

If the automorphism group is nonunimodular, (1) follows from [the tilted estimate](TILT.md). Henceforth assume it is unimodular. Use orbit representatives $o_i$ and the strictly positive mass-transport weights $w_i$ summing to one from [H, Section 3.6]. Let $D$ denote the maximal degree.

## 1. Geometry of a typical point

Write
$$
 (u|v)_x=\tfrac12[d(u,x)+d(v,x)-d(u,v)]
$$
for the Gromov product. Call a set $S$ a direction of depth $L$ from $x$ when $(u|v)_x\ge L$ for all $u,v\in S$, including equal points. We use two geometric facts.

**Finite sets.** For any $\epsilon>0$ and $L>0$ there is a finite $N$ such that every finite set $A$ has at least $(1-\epsilon)|A|$ points $x\in A$ for which all but at most $N$ points of $A$ are covered by two directions of depth $L$ from $x$. Call these points good for $A$. This property is intrinsic and invariant under all graph symmetries.

Indeed [H, Lemma 3.10 and Proposition 4.1] give a rough similarity $\Phi$ into hyperbolic space with
$$
 |d(\Phi u,\Phi v)-a\,d(u,v)|\le b,\qquad a>0 ,
$$
and the asserted covering by preimages of two hyperbolic half-spaces arbitrarily far from $\Phi x$, using a sufficiently small error parameter in that proposition. For a closed half-space with nearest point $p$ to $\Phi x$, any point $z$ of it satisfies
$$
 d(\Phi x,z)\ge d(\Phi x,p)+d(p,z)-\log 4 .
$$
This follows from the hyperbolic cosine law and the angle of at least $\pi/2$ at $p$. Hence the Gromov product of two such points based at $\Phi x$ is at least $d(\Phi x,p)-\log 4$. Transferring back costs at most $3b/2$ before dividing by $a$. This gives the stated result.

**Separating directions.** There are fixed finite $L_0,H,R$ such that, for every $x$, there is a list of five automorphisms $g$ with $d(x,gx)\le R$ having the following property. Given two unions $U,V$ of at most two directions of depth $L_0$ from $x$ each, one list member satisfies
$$
 (u|gv)_x\le H\qquad(u\in U,\ v\in V). \tag{2}
$$

To see this, work at a representative $x$ and use a visual metric on the compactification by the Gromov boundary, as in [H, Sections 3.4–3.6]. The distance of distinct points is comparable to $\exp(-a'(u|v)_x)$ for some $a'>0$. By [H, Proposition 3.4] there are five hyperbolic automorphisms with ten distinct forward and backward boundary points. Choose disjoint closed neighborhoods of the ten points at positive pairwise distances. For $L_0$ sufficiently large each direction has diameter too small to meet two neighborhoods. Thus for at least one of the five automorphisms, $U$ misses the forward neighborhood and $V$ misses the backward neighborhood. By uniform convergence off the repelling neighborhood, a sufficiently high fixed positive power sends the complement of the backward neighborhood into a smaller closed neighborhood in the interior of the forward one. This gives positive separation from $U$, proving (2) for this power. Use the five powers for the list, take common bounds over the finitely many representatives, and translate the lists.

## 2. Linear lower bound for the critical potential

Let $X_\lambda(A)$ be the expected integrated population from finite $A$ at $\lambda<c$, with $X_*=\max_i X_\lambda(\{o_i\})$. By [the critical function construction](GROWTH.md), $h(A)$ can be taken to be a subsequential limit of $X_\lambda(A)/X_*$ as $\lambda\uparrow c$, normalized by $\max_i h(\{o_i\})=1$. Set $a_0=\min_i h(\{o_i\})>0$. We prove
$$
 \alpha |A|\le h(A)\le |A|\qquad\text{for some }\alpha>0 .\tag{3}
$$

Use the measure on nonempty finite configurations
$$
 \nu_\lambda=\frac{1}{X_*}\int_0^\infty\sum_z\mathcal L_\lambda^{\{z\}}(\xi_t)\,dt
$$
with empty outcomes discarded. By path reversal $\nu_\lambda\{B:B\cap A\ne\varnothing\}=X_\lambda(A)/X_*$. This measure is spatially invariant, and evolving it for one unit of time with the same rate gives a measure dominated by $\nu_\lambda$, by shifting the time integral.

Fix $\epsilon<\min(1/2,a_0\min_i w_i/4)$ and use goodness with $L_0$ and the associated $N$. On the chosen subsequence sufficiently near $c$, for every $x$,
$$
 \nu_\lambda\{B:x\in B,\ x\text{ good for }B\}\ge a_0/4. \tag{4}
$$
Indeed the mass of sets containing $x$ is at least $a_0/2$. Transport from each start $z$ to each bad occupied site at time $t$, integrated and divided by $X_*$. The weighted mean outgoing mass is at most $\epsilon$ by Section 1, hence the incoming mass at type $i$ is at most $\epsilon/w_i$.

Now fix $A$ and a good $x$ in it. For any $B$ counted in (4), choose a list member $g$ as in (2) for covers of $A$ and $B$. The expected number of points of $A$ occupied after one unit from $gB$ is bounded by a uniform constant $C_1$. To check this, use the upper bound
$$
 \sum_{u\in A,v\in B}P_1^\lambda(gv,u).
$$
The at most $N$ exceptions on either side contribute at most $2Ne^{Dc}$ by the row and column sums. For the remaining pairs, (2) gives
$$
 d(u,gv)\ge d(u,x)+d(gv,x)-2H.
$$
The sum over those pairs is bounded by
$$
 \sum_{i,j\ge0} D^{i+j}
   \sum_{\substack{n\ge0\\ n\ge i+j-2H}}\frac{(Dc)^n}{n!}<\infty ,
$$
using ordered arrow walks.

Since $gx\in gB$ lies within distance $R$ of $x$, the probability that $x$ is occupied at time one is at least a uniform $p>0$ by following a fixed path, with $\lambda\ge c/2$. Choose $K$ with $C_1/K\le p/2$. For
$$
 E_x=\{F:x\in F,\ |F\cap A|\le K\}
$$
the probability of $E_x$ from $gB$ at time one is at least $p/2$.

Sum over all five automorphisms for this $x$, so no measurable choice is required. Invariance, domination under evolution and (4) imply
$$
 5\nu_\lambda(E_x)\ \ge\
 \sum_g \int \Pr_\lambda^{gB}(\xi_1\in E_x)\,\nu_\lambda(dB)
 \ \ge\ pa_0/8 .
$$
Summing over the good points of $A$ counts each configuration at most $K$ times and only when it meets $A$. Thus
$$
 K X_\lambda(A)/X_*\ge (1-\epsilon)|A| pa_0/40.
$$
Passing to the subsequential limit proves (3).

## 3. Small mass in any distant direction

Write $P_t=P_t^c$. We first have
$$
 \sup_{t,x}\sum_y P_t(x,y)\le 1/\alpha,\qquad
 \sup_{x,y}P_t(x,y)\le C_2/(1+t)^2 .\tag{5}
$$
The row bound follows from (3) and harmonicity of $h$. Nonamenability and bounded degree give some $\ell$ with $|N_\ell(A)|\ge (2/\alpha)|A|$ for all finite nonempty $A$, by iteration of vertex expansion. The [stopped variance argument, Sections 2–3](TREE.md), with [the finite-orbit adjustment, Section 3](QUASI.md), yields
$$
 \sup_x\Pr_c^{\{x\}}(\xi_t\ne\varnothing)\le C_3/(1+t).
$$
To connect $x$ to $y$ at time $t$ one must survive forward from $x$ to $t/2$ and backward from $y$ down to $t/2$. The slabs are independent and reversal preserves the process rates, proving (5).

For each ordered pair $y,z$, let $\pi_{yz}$ be a uniformly chosen shortest path from $y$ to $z$. Its distribution is spatially equivariant. For a vertex $w$ and an integer $m\ge0$,
$$
 \sum_{y,z}P_u(y,z)\Pr(w\text{ lies in the first }m+1
          \text{ vertices of }\pi_{yz})\le C_4(m+1)
 \qquad(u\ge0). \tag{6}
$$

Indeed, send the weight $P_u(y,z)$ from $y$ to each of these vertices, stopping earlier at $z$ if necessary, averaged over path choice. Total outgoing mass is at most $(m+1)/\alpha$. Mass transport and the positive type weights give (6).

Choose an integer $\delta\ge1$ such that geodesic triangles are $\delta$-thin, increasing it if necessary to work with vertices. Fix an integer $s\ge1$, let $r=\lceil C_5 s\rceil$ for $C_5$ sufficiently large that the ordered-walk bound gives
$$
 \sup_x\sum_{y:\,d(x,y)>r}P_s(x,y)\le C_6 e^{-s}.
$$
We claim that for every direction $S$ of depth $L=r+8\delta+12$ from $x$,
$$
 \sum_{z\in S} P_t(x,z)\le C_7/s\qquad(t\ge s). \tag{7}
$$
There is nothing to show if $S$ is empty. Choose $z_0\in S$ and a point $w$ on a geodesic from $x$ to $z_0$ with $d(x,w)=r+4\delta+6$. For each $z\in S$, every point of a geodesic between $z_0$ and $z$ has distance at least $(z_0|z)_x\ge L$ from $x$, by the triangle inequality. Thus $w$ is within $\delta$ of a geodesic from $x$ to $z$. When $d(x,y)\le r$, a second use of thin triangles shows that **every** shortest path from $y$ to $z$ visits $B_{2\delta}(w)$ within its first $m=2r+8\delta+10$ steps. Indeed the chosen point on the geodesic from $x$ to $z$ is farther than $\delta$ from any geodesic from $x$ to $y$. The step bound follows by distance from $y$.

Split at time $s$. From $P_t\le P_sP_{t-s}$, the part through $y$ outside $B_r(x)$ costs at most $C_6 e^{-s}/\alpha$. For the remaining part, use (5), the visit to the bounded ball and then (6) to get
$$
 \sum_{d(x,y)\le r,\ z\in S} P_s(x,y)P_{t-s}(y,z)
 \le\frac{C_2}{(1+s)^2}
       |B_{2\delta}(w)| C_4(m+1).
$$
This proves (7). The paths in (6) are used only for counting ordered pairs of endpoints. Occupation paths need not follow geodesics.

## 4. From finite sets to the operator gap

Let
$$
 \eta_t=\sup_{0<|A|<\infty}
   \frac{1}{|A|}\sum_{x,z\in A}P_t(x,z).
$$
For any $\epsilon>0$ and fixed $s$ use Section 1 with that $\epsilon$ and the depth in (7). Bad points cost at most $\epsilon/\alpha$ by (5). At each good point there are two directions and at most $N=N(\epsilon,s)$ exceptions. Hence for $t\ge s$,
$$
 \eta_t\le\epsilon/\alpha + 2C_7/s + N C_2/(1+t)^2 .
$$
Take $t\to\infty$, then $s\to\infty$, then $\epsilon\downarrow0$, to obtain $\eta_t\to0$.

For a finitely supported nonnegative $f$, integrate over its squared level sets to get
$$
 \sum_{x,y}P_t(x,y)\min(f(x),f(y))^2\le\eta_t\|f\|_2^2 .
$$
The corresponding sum for the squared maximum is at most $2\|f\|_2^2/\alpha$ by (5) and symmetry. Cauchy–Schwarz for the product of the minimum and maximum gives
$$
 \|P_t\|_{2\to2}\le (2\eta_t/\alpha)^{1/2}\longrightarrow0,
$$
since $P_t$ is symmetric with nonnegative entries and absolute inputs bound the absolute quadratic forms.

Choose a single time at which this norm is strictly below one. At fixed time the connection matrix is continuous in the rate in operator norm by the uniform row and column tails from ordered walks and finite-ball approximation. Thus the strict bound persists at some $v>c$. Monotonicity and submultiplication give (1). In particular for every $\lambda\le v$ the expected total occupation time at any fixed vertex from any singleton is finite, excluding repeated returns by the independent exponential recovery lifetimes. This proves the strict gap.

The constants in this argument are existential. No effective hyperbolicity data, growth bounds for the covering number $N$, or explicit estimate of $v-c$ are assumed.
