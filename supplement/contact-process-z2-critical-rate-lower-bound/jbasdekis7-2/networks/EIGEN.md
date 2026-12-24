# Growth derivatives and eigenmeasures across the survival threshold

Consider the contact process on an infinite, strongly connected loopless directed graph whose underlying graph has finite maximum degree $D$. A group $\mathcal G$ acts by symmetries with finitely many vertex orbits. There are finitely many ordered edge orbits as well. Give each ordered edge orbit $i$ a positive arrow rate $b_i$ and each vertex orbit $j$ a positive recovery rate $d_j$. Write $p=(b,d)$, and use counting measure for operator norms. The dual process has all arrows reversed with their rates retained, and the same recovery rates. We use
$$
 \begin{split}
 P_t^p(x,y)&=\Pr_p^{\{x\}}(y\in\xi_t),\qquad
 M_p(t)=\max_x\mathbb E_p^{\{x\}}|\xi_t|,\\
 r_p&=\lim_{t\to\infty}t^{-1}\log M_p(t),\\
 \mathcal D&=\{p:\text{ for some }T>0,\ \|P_T^p\|_{2\to2}^2< e^{r_pT}\}.
 \end{split}
$$
The growth rate exists by submultiplication of $M_p$. It agrees with the rate from any fixed nonempty finite set since one can reach any specified vertex orbit from a singleton with a uniformly positive probability in unit time.

**Theorem.** On the open set $\mathcal D$, the following statements hold.

1. The dual has a unique $\mathcal G$-invariant eigenmeasure of eigenvalue $r_p$, up to a constant factor. Writing $\nu_p$ for the normalization with maximum singleton mass one, we have vague convergence off the empty set
$$
 e^{-r_pt}\sum_x \mathcal L_{p,\mathrm{dual}}^{\{x\}}(\xi_t)
 \longrightarrow m_p\nu_p,\qquad 0<m_p<\infty. \tag{1}
$$
Both $\nu_p$ in the vague topology and $m_p$ are continuous in $p$.
2. The function $p\mapsto r_p$ is continuously differentiable. Each $\partial r_p/\partial b_i$ is strictly positive and each $\partial r_p/\partial d_j$ is strictly negative.
3. On a Cayley graph with left translations, the original process satisfies the same eigenmeasure assertions at $r_p$. Independent original and dual eigenmeasures at $r_p$ conditioned to contain the identity have almost surely finite intersection, even when $r_p\ge0$ and both configurations are infinite. The intersection formula of Sturm and Swart holds, as specified in Section 5.

In the symmetric case the original and dual processes agree. On a general directed graph we do not presume that their counting-measure growth rates coincide.

For symmetric rates with $r_p<0$, the operator condition always holds since $\|P_t^p\|\le M_p(t)$. The same is true on any Cayley graph with left-invariant rates, where all row and column sums coincide. At the usual survival threshold with unit recovery and symmetric homogeneous arrows, $r_p=0$ by [the susceptibility criterion](GROWTH.md) and continuity. Thus the theorem holds on a whole neighborhood of criticality whenever the [critical operator bound](YAGLOM.md) holds, for instance on the [nonunimodular examples](TILT.md).

[Swart, Proposition 1.4, Section 1.5 questions 1–2, and Corollary 3.4](https://arxiv.org/pdf/math/0507578v5) gives the existence result on groups, asks about uniqueness, convergence and the derivative, and obtains convergence along subsequences with Laplace averaging. [Sturm and Swart, Theorems 1–2](https://arxiv.org/pdf/1110.4777v3) settle these issues in the subcritical group setting, with stronger conclusions there. Their Section 1.6 discusses finite intersections, (1.25) beyond subcriticality, and infection-rate derivatives. The conclusions here in other regimes are under the displayed operator condition only. Our argument uses their covariance and duality framework and the isolation method from [the population proof](YAGLOM.md).

## 1. Continuity and the eigenfunction

Changing only the recovery rates changes $r$ by at most their maximum absolute change. Indeed suppressing a path by an additional recovery intensity at most $u$ costs a factor at worst $e^{-ut}$, by selecting one realizing path for each fixed endpoint before adding recoveries. Compare through the componentwise minimum. Simultaneously scaling all rates by $a>0$ scales $r$ by $a$. By monotonicity, a change of arrow rates by relative error at most $u<1$ is bracketed by the common multipliers $1\pm u$ on the arrow rates. Combine scaling with the recovery estimate to get local Lipschitz continuity of $r$.

The matrix $P_t^p$ is continuous in operator norm at fixed $t$. Its far row and column sums tend to zero uniformly on bounded parameter and time sets by counting ordered arrow walks. For maximum arrow rate $b_*$ the tail beyond graph distance $R$ is at most $\sum_{j>R}(Db_*t)^j/j!$, and the same estimate controls restricting to a ball of radius $R$ about a start. Near entries are continuous by finite-state approximation and there are finitely many pair orbits at bounded distance. This proves openness of $\mathcal D$. Since $P_{t+s}^p\le P_t^pP_s^p$ entrywise, on any compact subset of $\mathcal D$ we have uniformly
$$
 \|e^{-r_pt/2}P_t^p\|\le C e^{-\epsilon t} \tag{2}
$$
for some $\epsilon>0$, using finitely many neighborhoods with strict tests. All uniform statements below refer to such compact subsets.

For fixed $p$ suppress the index and put $N(A)=|A|$, $S_tf(A)=\mathbb E^A f(\xi_t)$ on finite sets. For $\sigma>r$ let
$$
 H_\sigma(A)=\int_0^\infty e^{-\sigma t} S_t N(A)\,dt,
 \qquad C_\sigma=\max_x H_\sigma(\{x\}).
$$
The transform is finite. As $\sigma\downarrow r$, $C_\sigma\to\infty$ because the sum over singleton representatives dominates the transform of $M(t)\ge e^{rt}$. Take a diagonal subsequential limit $h(A)$ of $H_\sigma(A)/C_\sigma$. It is invariant, increasing and subadditive, vanishes at $\varnothing$, and has maximum singleton value one. Write $h_x=h(\{x\})$. The identity
$$
 S_t H_\sigma=e^{\sigma t}\left[H_\sigma-\int_0^t e^{-\sigma s}S_s N\,ds\right]
$$
gives $S_t h=e^{rt}h$ by domination by $N$ after normalization. In particular $Gh=rh$ for the generator $G$. The same fixed-time reachability between orbits gives $h_x\ge a>0$ uniformly on compact parameter sets.

An eigenmeasure here is a nonzero locally finite measure on the space of nonempty configurations, with the product topology restricted to that space, which evolves under the process, discarding the empty state, to $e^{rt}$ times itself. Write $[A]$ for the configurations intersecting a finite set $A$. Each $[A]$ is compact and open. Their indicators span all finite-coordinate functions vanishing on configurations that are empty in the specified coordinates, by inclusion-exclusion. The values on these tests determine locally finite measures and convergence on them implies vague convergence by uniform approximation on compact sets.

By reversing paths, $S_t N(A)$ is the mass of $[A]$ under the sum of singleton laws for the dual at time $t$. Consequently $h(A)=\nu([A])$ for a locally finite invariant-in-space measure $\nu$. To see existence, take the same normalized transforms of those laws. Their masses on $[A]$ are bounded by $|A|$. On each compact $[A]$ inclusion-exclusion gives all finite-coordinate limits, which define consistent measures on an increasing exhaustion. Duality gives the eigenmeasure property since $S_t h=e^{rt}h$. Conversely every homogeneous dual eigenmeasure at $r$ yields a subadditive eigenfunction with bounded singleton values by the same tests.

## 2. Linear lower bound and controlled interactions

Put
$$
 K(x,y)=h_x+h_y-h(\{x,y\}),\quad
 B=\int_0^\infty e^{-rs}P_sP_s^\top ds,\quad
 J_t(x,y)=\mathbb E|\xi_t^{\{x\}}\cap\xi_t^{\{y\}}|,
$$
with a common diagram for the intersection. Thus $K$ is the $\nu$-mass containing both points. If $d_*$ is the maximum recovery rate and $C_*=d_*+Db_*$, then
$$
 K\le C_* B,\qquad
 \alpha |A|\le h(A)\le |A|,\qquad
 e^{-rt}J_t\le e^{-rt}P_tP_t^\top+C_*B/\alpha \tag{3}
$$
for some uniform $\alpha>0$. Matrix inequalities in (3) are entrywise.

Indeed $J_t$ sums over dual starts $z$ the joint probabilities of occupying $x,y$. As in [the population proof, Section 1](YAGLOM.md), use the product of the two martingales predicting those events. A jump at $u$ at time $s$ changes each prediction in absolute value by at most $P_{t-s}(x,u)$ and $P_{t-s}(y,u)$ respectively, by reversal and additivity. On summing over dual starts, the expected rate of jumps at $u$ is at most
$$
 d_* S_s N(\{u\}) + b_*\sum_{w:\,u\to w} S_s N(\{w\}).
$$
This uses sums of dual occupation probabilities over all starts, which are original-process row sums. The initial product term is $(P_tP_t^\top)(x,y)$. Integrating the covariance estimate against $e^{-\sigma t}$, the rate term has transform at most $C_* C_\sigma$. Thus
$$
 \int_0^\infty e^{-\sigma t}J_t\,dt\le(1+C_* C_\sigma) B .
$$
The martingale bound holds first on finite boxes and passes to the full graph by monotone convergence of the joint probabilities and use of the full upper bounds. The normalized left side tends to $K$ along the defining subsequence. By Cauchy–Schwarz for $|A\cap S|$ under $\nu(dS)$,
$$
 a^2|A|^2\le h(A)\langle 1_A,K 1_A\rangle .
$$
The uniform norm bound on $B$ from (2) now gives $\alpha$. Therefore $M(t)\le e^{rt}/\alpha$. Returning to the covariance estimate at fixed $t$ and using this last bound proves the third inequality in (3).

All the matrices $K,B,e^{-rt}J_t,e^{-rt/2}P_t$ have uniformly bounded norms, and their parts at distance greater than $R$ have norms tending uniformly to zero. This follows from (2), the ordered-walk bounds on finite time intervals and the product and integration observations in [the population proof, Section 1](YAGLOM.md). In particular the assertion holds also for any fixed number of products of such matrices.

## 3. Uniform convergence and uniqueness

Restore the parameter $p$ for the dynamics and allow an independent test parameter $q\in\mathcal D$. Use the functions $f=N,h_q$ and
$$
 \begin{split}
 L_{q,j}(A)&=\sum_{x\in A\cap j}\big[h_q(A)-h_q(A\setminus\{x\})\big],\\
 D_{q,i}(A)&=\sum_{x\in A,\,(x,y)\in i}\big[h_q(A\cup\{y\})-h_q(A)\big].
 \end{split}
$$
They have uniformly bounded absolute one-site changes and satisfy
$$
 |f(A\cup C)-f(A)-f(C)|\le\sum_{x\in A,y\in C}Q(x,y) \tag{4}
$$
with nonnegative symmetric $Q$ having the two uniform operator properties above.

For detail, each increment of $h_q$ at $y$ is the $\nu_q$-mass containing $y$ and avoiding the old set. Adjoining $C$ decreases it by at most $\sum_{x\in C}K_q(x,y)$. For disjoint sets this proves (4) as in Section 2 of the population proof, with $Q$ a common large multiple of $\mathrm{Id}+K_q+\mathcal A K_q+K_q\mathcal A$ for underlying adjacency $\mathcal A$. Adding one site decreases old summands in the $L_{q,j}$ by a total at most one, since a lost contribution contains the new site and exactly one old site. For the $D_{q,i}$ all old summands decrease weakly, the new ones have total at most $D$, and
$$
 \sum_i b_i(q)D_{q,i}=r_q h_q+\sum_j d_j(q)L_{q,j}.
$$
Thus their total decrease is uniformly bounded as well, since the rates stay in a compact positive range. One-site bounds handle overlaps in (4) by enlarging the coefficient of the identity.

For $g_t=e^{-r_pt}S_t^p f$ the disjoint-label coupling of [the population proof, Section 2](YAGLOM.md) gives (4) with
$$
 Q_t=e^{-r_pt}\left(P_t^p Q (P_t^p)^\top+C J_t^p\right).
$$
Indeed the loss from omissions in the two independent copies is bounded by the one-site change times the common-diagram overlap in expectation. The remaining interaction is bounded using the independent copies. By (3), $Q_t$ has the two uniform properties.

We claim that
$$
 \frac{g_t(A)}{h_p(A)}\longrightarrow a_p(f) \tag{5}
$$
uniformly over nonempty finite $A$ and the two parameters in compact subsets. Let $U_t$ and $d_t'$ denote the supremum and infimum of this ratio for fixed parameters. These are bounded by (3) and linear growth, and are nonincreasing and nondecreasing respectively by the eigenfunction identity. Fix an orbit with representative $o$. From each $A$ select $n\ge|A|/C_0$ distinct sites $y$ of that orbit within bounded directed distance of designated starts in $A$. This is possible by lifting a shortest directed orbit path. In the first unit of time force each $y$ individually to be the only occupied site in its radius-$R$ ball, with equal probability $p_R>0$ after thinning, for all sufficiently large fixed $R$. Use the path, arrow suppressions and recoveries of [the population proof, Section 3](YAGLOM.md). The probabilities can be chosen uniformly in the parameters. Given each individual event the exterior law is dominated by the unconditioned process.

Write $Z=\xi_1^A$ and $I$ for the subset of successful $y$. For $Q_t$ and likewise for $K_p$ we have
$$
 \mathbb E_p\sum_{y\in I,z\in Z\setminus\{y\}} Q_t(y,z)
 \le p_R\|Q_t^{>R}\|\|P_1^p\|\sqrt{n|A|}=O(p_R e_R |A|),
$$
where $e_R\to0$ uniformly and the superscript keeps only the distant entries. Indeed the exterior occupation probabilities are bounded by $((P_1^p)^\top 1_A)(z)$, and Cauchy–Schwarz applies.

Removing $I$ in (4) therefore gives
$$
 g_{t+1}(A)=e^{-r_p}\left(\mathbb E_p g_t(Z\setminus I)+n p_R g_t(\{o\})+O(p_R e_R|A|)\right),
$$
and likewise for $h_p$ in place of both $g$'s. Subtract $U_t$ times the latter identity and divide by $h_p(A)$ to obtain
$$
 U_{t+1}\le U_t-e^{-r_p}(p_R/C_0)\big[U_t h_{p,o}-g_t(\{o\})\big]+C p_R e_R .
$$
The reversed inequality with the error subtracted holds for $d_t'$. Thus the width contracts in each unit by a factor at most $1-c_1p_R$ up to an additive $C' p_R e_R$, with $c_1>0$ independent of $R$. First take time large at fixed $R$, then $R$ large to obtain (5).

With $f=N$ we have $a_p(N)\ge1$ because $N\ge h_p$, and
$$
 m_p=a_p(N)=\lim_{t\to\infty}e^{-r_pt}M_p(t),
 \qquad h_p(A)=\lim_{t\to\infty}\frac{S_t^p N(A)}{M_p(t)} .
$$
These limits are locally uniform, hence continuous. In particular the choice of subsequence in Section 1 is immaterial. Reversal and the tests $[A]$ give (1) and continuity of $\nu_p$. The coefficients $a_p(f)$ in (5) are now jointly continuous in $p,q$ by evaluating at a fixed singleton and using finite-time continuity and linear growth of the tests. For the latter, truncate to a finite ball using bounded one-site changes and the uniform ordered-walk bound.

For uniqueness let $F$ be any nonzero homogeneous nonnegative subadditive eigenfunction on finite sets, vanishing at the empty set, with eigenvalue $r_p$ and bounded singleton values. Put $U=\sup F(A)/h_p(A)<\infty$ over nonempty finite sets.

In the upper comparison just proved, use $F$ for $g_t$ at every time. Its expansion on removing $I$ holds as an upper bound with zero error by subadditivity, and the estimate for $h_p$ is unchanged. Thus
$$
 U\le U-e^{-r_p}(p_R/C_0)\big[U h_{p,o}-F(\{o\})\big]+C p_R e_R .
$$
Divide by $p_R$ and let $R$ grow. The nonnegative eigenfunction $U h_p-F$ vanishes at $\{o\}$, hence at every finite set since each can be reached from that singleton with positive probability in unit time. This proves uniqueness, in particular for dual eigenmeasures by Section 1.

## 4. Strict derivatives

Apply the $p$ generator to $h_q$. For a singleton start the derivative of $\log \mathbb E_p h_q(\xi_t)$ is
$$
 r_q+\sum_i(b_i(p)-b_i(q))\frac{\mathbb E_p D_{q,i}(\xi_t)}{\mathbb E_p h_q(\xi_t)}
 -\sum_j(d_j(p)-d_j(q))\frac{\mathbb E_p L_{q,j}(\xi_t)}{\mathbb E_p h_q(\xi_t)}.
$$
All generator identities on bounded intervals follow by linear pure birth domination. Average over time and take the limit using (5) and $h_q\ge\alpha h_p$. This gives the exact difference formula
$$
 r_p-r_q=
 \frac{\sum_i(b_i(p)-b_i(q))a_p(D_{q,i})-
       \sum_j(d_j(p)-d_j(q))a_p(L_{q,j})}{a_p(h_q)} . \tag{6}
$$
Joint continuity and $a_q(h_q)=1$ give continuous derivatives
$$
 \partial_{b_i} r_q=a_q(D_{q,i}),\qquad
 \partial_{d_j} r_q=-a_q(L_{q,j}).
$$

To prove strictness, fix $p=q$. For a vertex orbit $j$ choose isolated sites in it as in Section 3. Their contributions to $L_{p,j}(Z)$ are bounded below by
$$
 \sum_{y\in I}\left(h_{p,y}-\sum_{z\in Z\setminus\{y\}}K_p(y,z)\right).
$$

The expectation is at least $p_R |A|(a/C_0-O(e_R))$. For an edge orbit $i$ choose the orbit of tails for isolation and one edge $(y,w_y)\in i$ per selected tail. In isolation the base increment $h_p(\{y,w_y\})-h_{p,y}$ is strictly positive. Indeed use the eigenfunction identity in a shared diagram for these two starts. With positive probability the descendants of $y$ are empty at time one while $w_y$ remains occupied, and the difference in $h_p$ is always nonnegative. By symmetry the base increment is constant in this orbit. The reduction by other occupied sites is at most $\sum_{z\in Z\setminus\{y\}}K_p(w_y,z)$, handled by the same estimate with $\mathcal A K_p$. Thus for each test $f=L_{p,j}, D_{p,i}$, fixing $R$ sufficiently large gives $S_1^p f\ge c_f h_p$ with $c_f>0$. Applying the semigroup and (5) gives $a_p(f)>0$.

## 5. The intersection formula on groups

Assume the graph is a Cayley graph of a countable group with identity $o$, with left-invariant rates. Take the symmetry group here to consist of the left translations. If several edge rates are tied together, add their individual derivatives. There is one vertex orbit and one recovery rate $d$. By reversal, the dual connection matrix is the transpose. All row and column sums coincide by translations, so growth rates and the gap condition agree for the two dynamics. Denote by $\mu$ the original eigenmeasure and by $\nu$ the dual one, each normalized at $o$. Let $A,B$ be drawn independently from $\mu,\nu$ conditioned respectively to contain $o$. Then
$$
 \boxed{\displaystyle -\partial_d r=
 \frac{\Pr(A\cap B=\{o\})}{\mathbb E[1/|A\cap B|]}} . \tag{7}
$$
In particular the derivative in the homogeneous recovery rate is strictly negative. This is the expression in [Sturm and Swart (1.25)](https://arxiv.org/pdf/1110.4777v3).

Write $\mu_t=e^{-rt}\sum_x \mathcal L^{\{x\}}(\xi_t)$ restricted to nonempty configurations. By (1) for the dual dynamics, $\mu_t\to m\mu$ vaguely, with the same $m$ by equality of mean populations. For a finite $F$,
$$
 h(F)=\int\sum_{y\in F\cap S}|F\cap S|^{-1}\,\nu(dS),\qquad
 L(F)=\int\sum_{y\in F\cap S}1_{\{|F\cap S|=1\}}\,\nu(dS).
$$
An empty sum is zero. For each of these identities, average at $F=\xi_t^{\{o\}}$ and multiply by $e^{-rt}$. Translate the term at $y$ by $y^{-1}$, shifting the starting point to $y^{-1}$. Summing gives respectively
$$
 \iint 1_{\{o\in F\cap S\}}\phi(|F\cap S|)\,\mu_t(dF)\nu(dS)
 \quad\text{with }\phi(n)=1/n,\quad 1_{\{n=1\}} .
$$
The two displayed functionals pass to the limit. Indeed under the measures restricted to $o\in F\cap S$, the expected number of common points outside $B_R(o)$ is
$$
 \sum_{y\notin B_R(o)} e^{-rt}J_t^{\mathrm{dual}}(o,y) K(o,y),
$$
using reversal. It tends to zero uniformly in $t$ by Cauchy–Schwarz and the operator tail bounds of Section 2. The limiting measures have the same property by the two pair kernel bounds on the eigenmeasures. In particular their intersection is almost surely finite after restriction to the common site. Thus truncate to the ball, use finite-coordinate convergence, and increase $R$. The two limits are $1=m\,\mathbb E[1/|A\cap B|]$ and $a_p(L)=m\,\Pr(A\cap B=\{o\})$, proving (7).

Likewise if the orbit $i$ has edge $(o,w_i)$ from the identity, translating the contribution of each occupied tail to $o$ gives
$$
 \partial_{b_i}r=
 \frac{\Pr(A\cap (w_i B)=\varnothing)}
      {\mathbb E[1/|A\cap B|]} .
$$
Here $w_i B$ is left translation by $w_i$. Indeed the increment for adding the head counts configurations containing that head and avoiding the old set. Use the same truncation with $K(w_i,y)$ in place of $K(o,y)$.

Finally for $r\ge0$ neither eigenmeasure charges finite configurations. An infinite configuration stays infinite at each fixed time by the independent recovery clocks. Thus the restriction $\mu_{\rm fin}$ to nonempty finite sets would itself evolve by $e^{rt}$ if nonzero. Put
$$
 H=\int 1_{\{o\in F\}}|F|^{-1}\,\mu_{\rm fin}(dF).
$$
This is finite, and positive if the restriction is nonzero. Translate the terms of the transport from $x\in F$ to $y\in\xi_t^F$ with weight $1/(|F|\,|\xi_t^F|)$. Equality of the outgoing and incoming sums at $o$ gives
$$
 e^{rt} H=\int 1_{\{o\in F\}}|F|^{-1}\Pr^F(\xi_t\ne\varnothing)\,\mu_{\rm fin}(dF)< H
$$
for $t>0$ if $H>0$, since every finite set can die in positive time. This is impossible. Apply the same argument to $\nu$.
