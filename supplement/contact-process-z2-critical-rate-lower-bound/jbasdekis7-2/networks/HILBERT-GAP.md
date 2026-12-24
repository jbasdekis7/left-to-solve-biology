# From a critical square diagram to a strict operator gap

Consider the directed, strongly connected, finite-orbit setting of [the growth theorem](EIGEN.md) with arrow rates $\lambda a(x,y)$ and positive recovery rates $d(x)$. Assume the underlying undirected graph is nonamenable and the symmetry group unimodular. We use a closed group of automorphisms, or equivalently take the closure of an action satisfying the weighted mass transport identity. The closure preserves the orbits of finite tuples and the rates. Denote the global survival threshold by $c$, connection matrices by $P_t^\lambda$ and the critical matrices by $P_t$. Write
$$
 B_+=\int_0^\infty P_t P_t^\top\,dt,\qquad
 B_-=\int_0^\infty P_t^\top P_t\,dt.
$$

**Theorem.** The following are equivalent.

1. All rows of both $B_+,B_-$ are square summable.
2. There is a $T>0$ with $\|P_T\|_{2\to2}<1$.
3. For some $v>c$ and $C,\kappa>0$,
$$
 \|P_t^\lambda\|_{2\to2}\le C e^{-\kappa t}
 \qquad(0\le\lambda\le v,\ t\ge0).
$$

Thus the square diagram in 1 gives a strict gap between global and local survival, as well as the hypotheses of the directed scaling and growth results as in [the directed quotient proof](DIRECTED-QUOTIENT.md). There is no quotient assumption here. Conditions 2 and 3 imply each other by finite-time continuity and submultiplication, and 3 implies 1 by integration in operator norm.

We prove the converse using an energy for Hilbert-valued harmonic functions on finite configurations. Nonamenability would force a spatial variation in an appropriate such function if the normalized occupation operators failed to become small. We show that repeatedly detecting that variation at an isolated site would spend an infinite amount of a finite energy.

## 1. Uniform first moments and a pair estimate

Use $o_i$ for orbit representatives and $w_i>0$ for the unimodular root weights with sum one. Every edge has a directed return path of uniformly bounded length by strong connectivity and finitely many ordered edge orbits. Therefore some fixed directed neighborhood expands the size of every finite set by a factor $\kappa_0>1$. This holds also in reverse. The argument of [the directed quotient proof](DIRECTED-QUOTIENT.md) §1 from this expansion onward gives $0<c<\infty$ with the same threshold for the reversed process. Both susceptibilities are finite below $c$ and diverge there.

Write
$$
 \mathcal G_\lambda=\int_0^\infty P_t^\lambda\,dt,\qquad
 X_\lambda=\max_x\sum_y \mathcal G_\lambda(x,y),\qquad
 h_\lambda(A)=X_\lambda^{-1}\int_0^\infty\mathbb E_\lambda^A|\xi_t|\,dt
 \qquad(\lambda<c).
$$
For any sequence $\lambda\uparrow c$ take a subsequential limit $h$ of $h_\lambda$ on finite sets. Then $h$ is harmonic at $c$, increasing, subadditive and represented by the hitting functional of a dual measure, as in [the critical potential proof](GROWTH.md) §1 and [the hyperbolic quotient proof](HYPER-QUOTIENT.md) §4. Write $h_x=h(\{x\})$. Uniformly for these limits
$$
 a\le h_x\le1,\qquad K(x,y)=h_x+h_y-h(\{x,y\})\le C B_+(x,y)
 \tag{1}
$$
for constants $a>0,C<\infty$. Here and below, upper bounds on kernels without norm signs are entrywise.

Under condition 1 above,
$$
 X_\lambda\le C/(c-\lambda)\qquad(c/2\le\lambda<c). \tag{2}
$$
Indeed use the same §4 with the changes of [the directed quotient proof](DIRECTED-QUOTIENT.md) §3. To spell out why those estimates apply, $h_\lambda$ is the hit functional of the integrated dual singleton laws divided by $X_\lambda$. The singleton lower bound uses fixed-time paths between all types. The two-point mass of that measure is bounded by $C B_+$ by the prediction martingale product estimate there, giving (1) on passage to the limit. For the forward measure, integrated forward singleton laws divided by the reverse susceptibility, the analogous two-point bound is $C B_-$. The proof of the one-common-site lower bound uses just these bounds, square-summable rows, bounded single-time operators, isolation at one site, and shifting the initial time of the integrated laws. It then gives (2) by mass transport and harmonicity. Forward and reversed susceptibilities are comparable by the same transport. All the row tails outside distance $R$ tend uniformly to zero by finite orbit count.

We next obtain the critical estimates
$$
 h(A)\ge b\sqrt{|A|},\qquad
 M(t)=\max_i \mathbb E^{\{o_i\}}_c|\xi_t|\le C,\qquad
 \max_i\mathbb E^{\{o_i\}}_c|\xi_t|^2\le C(1+t). \tag{3}
$$
For the first, Cauchy–Schwarz in the hitting representation gives
$$
 a^2 |A|^2\le h(A)\sum_{x,y\in A}K(x,y)
 \le C h(A) |A|^{3/2}.
$$
Hence the process from a singleton dies at criticality, since $h(\xi_t)$ is a nonnegative martingale converging to a finite limit and a bounded population has uniformly positive probability of extinction within one unit.

For $T\ge2$, slow the critical process by $1-1/T$ and add independent deaths to restore the original recovery rates. For every specified target at each original time $s\le T$, a chosen witnessing path avoids the extra recoveries with probability at least $e^{-2\max_x d(x)}$ at the corresponding slowed time. By (2) and summing over types, $\int_0^T M(s)ds\le CT$. Choose $s$ with both $M(s),M(T-s)\le4C$, possible since each condition fails on at most a quarter of the interval. Then $M(T)\le M(s)M(T-s)$, proving the second bound in (3). Predict the population at time $t$ by its conditional expectation up to that time. Each jump has size at most $\sup_s M(s)$ by additivity and the expected total jump rate is bounded by a constant times that same supremum. This proves the second moment bound. All finite-time martingale computations follow by linear pure birth domination.

Let $\mathbb E$ without a start denote critical evolution from a singleton at $o_i$ sampled with weights $w_i$. For every nonnegative invariant kernel $L$ we have
$$
 \mathbb E\sum_{x,y\in\xi_t}L(x,y)
 =\sum_i w_i\sum_y L(o_i,y) J_t(o_i,y),
 \qquad
 J_t(x,y)=\sum_z\Pr_c^{\{z\}}(x,y\in\xi_t).
$$
This is mass transport from the starting vertex to $x$. In particular
$$
 J_t\le P_t^\top P_t+C\int_0^t P_s^\top P_s\,ds\le C' B_- .\tag{4}
$$
Use the same product of prediction martingales as for (1), now with bounded reversed mean from (3) in reverse. For the last inequality use $P_{t+u}\ge e^{-u\max d}P_t$ for $0\le u\le1$.

For any fixed $l$ let
$$
 L_R(x,y)=\sum_{z\in B_l(x)}\sum_{w\notin B_R(x)} K(z,w)P_1(y,w).
$$
Its row norms in $\ell^2$ tend uniformly to zero by (1), bounded degree and boundedness of the operator $P_1$. Applying (4) gives
$$
 \sup_t\mathbb E\sum_{x,y\in\xi_t}L_R(x,y)\longrightarrow0\qquad(R\to\infty). \tag{5}
$$

## 2. The vector potential

We claim
$$
 \|\mathcal G_\lambda\|/X_\lambda\longrightarrow0\qquad(\lambda\uparrow c). \tag{6}
$$
Suppose otherwise. Along a sequence approaching $c$ take real unit vectors $f_\lambda$ on the vertices with
$\|\mathcal G_\lambda f_\lambda\|_2\ge\epsilon X_\lambda$.
Use Haar measure on the closed symmetry group $\Gamma$. To recall why weighted mass transport implies unimodularity, apply it to the orbit of $(x,gx)$, whose two sites have the same type. The forward and backward multiplicities are the indices of the common stabilizer in the two site stabilizers. Their equality implies that conjugation by $g$ preserves stabilizer mass and hence preserves Haar measure. Stabilizers are compact and open by local finiteness, so their measures $s_i$ for the representative types are finite and positive. By unimodularity they are constant in each orbit. Put
$$
 F_x^\lambda(g)=f_\lambda(gx),\qquad
 H_\lambda(A)=X_\lambda^{-1}\int_0^\infty
        \mathbb E_\lambda^A\sum_{x\in\xi_t} F_x^\lambda\,dt
        \quad\text{in }L^2(\Gamma).
$$
The norm of $F_x^\lambda$ is at most $C=\max_i\sqrt{s_i}$ by integrating on the cosets sending $x$ to any given vertex. Translation of all starting sites acts by right translation on the functions, an isometry. By additivity in one diagram
$$
 \|H_\lambda(A)\|\le C h_\lambda(A),\qquad
 G_\lambda H_\lambda(A)=-\sum_{x\in A}F_x^\lambda/X_\lambda ,
$$
where $G_\lambda$ denotes the contact generator.

Take a diagonal subsequence on which $h_\lambda\to h$ and all pairwise inner products of the countably many vectors $H_\lambda(A)$ converge. Realize the limiting Gram matrix by vectors $H(A)$ in a real Hilbert space, quotienting formal linear combinations by the zero-norm vectors and completing. Their joint inner products are invariant under simultaneous translation and
$$
 G_c H=0,\qquad \|H(A)\|\le C h(A).
$$
Indeed each generator at a fixed finite set uses only a fixed finite list of possible transitions. For $x\in A$ write $\Delta_x H(A)=H(A)-H(A\setminus\{x\})$ and likewise for $h$. Write $H_x=H(\{x\})$. Then
$$
 \|\Delta_x H(A)-H_x\|\le C\sum_{y\in A\setminus\{x\}}K(x,y),\qquad
 |\Delta_x h(A)-h_x|\le\sum_{y\in A\setminus\{x\}}K(x,y).
 \tag{7}
$$
Also $\|\Delta_x H(A)\|\le C\Delta_x h(A)\le C$. Before passage to the limit the difference in (7) counts only descendants of $x$ reached also from another starting site in the same diagram. For each pair the integrated expected number of those shared descendants after normalization is exactly $h_\lambda(\{x\})+h_\lambda(\{y\})-h_\lambda(\{x,y\})$.

Put $p(A)=H(A)/h(A)$ on nonempty sets, $p(\varnothing)=0$, and $p_x=p(\{x\})$. There exists an edge orbit whose endpoints $z_1,z_2$ satisfy
$$
 \|p_{z_1}-p_{z_2}\|\ge e_0>0. \tag{8}
$$
Indeed the vectors $H_\lambda(\{x\})/h_\lambda(\{x\})$ are the functions $g\mapsto u_\lambda(gx)$ with
$$
 u_\lambda(y)=\frac{(\mathcal G_\lambda f_\lambda)(y)}
                    {X_\lambda h_\lambda(\{y\})}.
$$
The functions $u_\lambda$ belong to $\ell^2$ since the rows and columns of $\mathcal G_\lambda$ are bounded in sum for fixed $\lambda<c$. Their norms are at least $\epsilon$. Nonamenability gives
$\sum_{x\sim y}|u_\lambda(x)-u_\lambda(y)|^2\ge b\epsilon^2$
for a fixed $b>0$, with the sum over both orderings of underlying edges. For example integrate the edge boundary inequality on the level sets of $|u_\lambda|^2$ and apply Cauchy–Schwarz to the difference of squares. Some edge orbit among finitely many has a uniformly positive sum on a subsequence. Integrating the squared difference along translates of a representative edge multiplies its orbit sum by the Haar mass of the pair stabilizer, a positive constant. This gives (8).

## 3. A finite energy

Define $\Phi(\varnothing)=0$, $\Phi(A)=\|H(A)\|^2/h(A)$ for nonempty $A$. Thus $0\le\Phi\le C^2 h$. Harmonicity of $H,h$ gives
$$
 G_c\Phi(A)=
 \sum_{B\ne\varnothing} q(A,B) h(B)\|p(B)-p(A)\|^2
$$
with $q$ the transition rates. This follows by expanding the square and using that the terms in $H(B),h(B)$ vanish at the empty set.

Define
$$
 D_x(A)=\|\Delta_x H(A)-p(A)\Delta_x h(A)\|^2,\qquad
 D(A)=\sum_{x\in A}D_x(A).
$$
For a singleton its only term is zero. For all other nonempty sets the transition deleting $x$ contributes $d(x)D_x(A)/h(A\setminus\{x\})$. Thus $G_c\Phi(A)\ge(\min d)D(A)/|A|$, with $0/0=0$. Dynkin's formula, $\Phi\le C^2 h$ and conservation of the mean of $h$ imply
$$
 \int_0^\infty\mathbb E\frac{D(\xi_t)}{|\xi_t|}\,dt<\infty .\tag{9}
$$

## 4. Detection by isolation

We show that $\mathbb E D(\xi_t)$ is bounded below by a strictly positive constant for all large $t$. For each site $x$ choose a translate of the pair in (8), denoted $z_1,z_2$ with the dependence on $x$ understood, and directed paths from $x$ to each of them of length at most a fixed $l$. This is possible by reaching the first endpoint orbit in a bounded number of steps and crossing the edge or using a bounded directed return. Fix $R>l$.

From an arbitrary finite start $A$ over one time unit, for each $x\in A$ and each $j=1,2$ use an event forcing $z_j$ to be the sole occupant of $B_R(x)$ at the end. Suppress all arrows incident to the ball except prescribed steps in the first half-unit. Protect the path sites until the half-unit and the endpoint throughout. Require recoveries of every other site of the ball during the second half. Thin to a common probability $p_R>0$. Conditional on either event the exterior $W$ has exactly the same law, that of the process from $A\setminus B_R(x)$ on the induced exterior graph. No joint realization of the two events is needed.

Put $Z_j=W\cup\{z_j\}$. By (7), boundedness of $p$, and
$$
 \|p(Z_j)-p(W)\|\le C'/(1+h(W))
$$
from the bounded one-site changes and $h(Z_j)\ge\max(a,h(W))$, we have
$$
 \begin{split}
 D_{z_j}(Z_j)
 &\ge h_{z_j}^2\|p_{z_j}-p(W)\|^2\\
 &\quad-C'\left((1+h(W))^{-1}+\sum_{w\in W}K(z_j,w)\right).
 \end{split}
$$
Here all vectors whose squared norms are compared are bounded. Sum over $j$ using (8). Since the two squared distances to any one vector sum to at least $e_0^2/2$, the leading terms sum to at least $b_0=a^2 e_0^2/2$.

For each fixed $R$, the conditional exterior satisfies
$$
 \mathbb E(1+h(W))^{-1}\le\epsilon_R(|A|),\qquad
 \epsilon_R(n)\to0\quad(n\to\infty),\quad 0\le\epsilon_R(n)\le1 .
$$
Indeed all but a bounded number of the starting sites lie outside the ball, and each of these independently has probability at least $e^{-\max d}$ to have no recovery. Use (3). The conditional expectation of the sum of the two pair errors is at most $\sum_{y\in A}L_R(x,y)$, by additivity and comparison with unrestricted evolution.

A site can be selected as an endpoint at most $C_l$ times, by bounded degree. Bounding its contribution below by the sum on the forcing events divided by this multiplicity bound, then conditioning on the events individually, gives
$$
 C_l\mathbb E_c^A D(\xi_1)
 \ge p_R\left(b_0|A|-C'|A|\epsilon_R(|A|)
              -C'\sum_{x,y\in A}L_R(x,y)\right). \tag{10}
$$
The constants inside the parentheses are independent of $R$. Take $A=\xi_t$ with our random starting type. Then $\mathbb E |A|\ge \mathbb E h(A)\ge a$. By (5), choose $R$ so the last error in expectation is at most $b_0a/4$. At this fixed $R$, $\mathbb E(|A|\epsilon_R(|A|))\to0$ by (3) and extinction. Indeed for large sizes use small $\epsilon_R$ and bounded first moments, and on bounded sizes use vanishing survival probability. The Markov property in (10) proves the asserted positive lower bound on $\mathbb E D(\xi_{t+1})$.

Finally $D(A)\le C |A|$, so by Cauchy–Schwarz and (3), for all large $t$,
$$
 \mathbb E\frac{D(\xi_t)}{|\xi_t|}
 \ \ge\ \frac{(\mathbb E D(\xi_t))^2}
                {\mathbb E[D(\xi_t)|\xi_t|]}
 \ \ge\ \frac{b_1}{1+t}
$$
for some $b_1>0$. This contradicts (9), proving (6). By (2) and (6), the extra-arrow expansion and integrated operator estimate of [the hyperbolic quotient proof](HYPER-QUOTIENT.md) §6 with the transpose in the first Cauchy–Schwarz factor give condition 3, as claimed.
