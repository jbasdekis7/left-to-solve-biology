# Exact critical and near-critical population limits from an operator bound

Let $G$ be an infinite connected undirected graph of finite maximum degree $D$, with finitely many vertex orbits under a group of symmetries. Use unit recoveries and arrow rate $\lambda$ on each ordered edge. Write $c$ for the global survival threshold. For the kernel $P_t(x,y)=\Pr_c^{\{x\}}(y\in\xi_t)$ suppose
$$
 \int_0^\infty \|P_t\|_{2\to2}^2\,dt<\infty .\tag{1}
$$
The norm uses counting measure. Examples include the [nonunimodular networks](TILT.md). Let $h$ be the [critical harmonic function](GROWTH.md) normalized by maximum singleton value one. Write $h_x=h(\{x\})$.

For a finite set $A$ put
$$
 N(A)=|A|,\qquad L(A)=\sum_{y\in A}[h(A)-h(A\setminus\{y\})],\qquad
 \Gamma(A)=\sum_B q_c(A,B)[h(B)-h(A)]^2 ,
$$
where $q_c$ are the critical transition rates. We prove existence of constants $m,l,v>0$ with
$$
 \mathbb E_c^A (N,L,\Gamma)(\xi_t)=h(A)\big((m,l,v)+o(1)\big)\qquad(t\to\infty)
 \tag{2}
$$
uniformly over finite nonempty $A$. From a singleton $x$, write $\theta_\lambda^x(t)=\Pr_\lambda^{\{x\}}(\xi_t\ne\varnothing)$, $\rho_\lambda^x=\theta_\lambda^x(\infty)$ and $B=\int_0^\infty |\xi_t|\,dt$. In particular
$$
 \begin{aligned}
 t\theta_c^x(t)&\longrightarrow 2h_x/v,\\
 \mathcal L_c^x\big(|\xi_t|/t\mid\xi_t\ne\varnothing\big)
 &\Longrightarrow \mathrm{Exponential}(\text{mean }mv/2),\\
 r\,\mathbb E_{c(1-r)}^x B&\longrightarrow h_x m/l,\qquad
 \rho_{c(1+r)}^x/r\longrightarrow 2h_x l/v\qquad(r\downarrow0).
 \end{aligned}\tag{3}
$$
For fixed $\beta\in\mathbb R$ and $q>0$, also
$$
 T\,\mathbb E_{c(1+\beta/T)}^x[1-e^{-qB/T^2}]
 \longrightarrow \frac{h_x}{v}
       \left(l\beta+\sqrt{l^2\beta^2+2vmq}\right).\tag{4}
$$
On survival the exponential of the negative field integral is zero. We give the finite-time crossover below.

For related results on high-dimensional spread-out models see [van der Hofstad and Holmes, Theorem 1.4 and pp. 4–5](https://arxiv.org/pdf/1110.0796v1). The proof here uses (1) to control interactions far from a chosen site, then a local isolation event to prove the uniform limits (2).

## 1. Interaction kernels

We record the estimates needed for finitely many orbits. Write $X_\lambda(A)$ for the subcritical expected integrated population from $A$ and $X_*=\max_x X_\lambda(\{x\})$. We use that $X_*\to\infty$ as $\lambda\uparrow c$ and that $h$ is a subsequential limit of $X_\lambda/X_*$. It vanishes at the empty set, is harmonic for the critical generator, is invariant, has one-site increments in $[0,1]$, and $a=\inf_x h_x>0$. On every finite box there are nonnegative weights on subsets $S$ such that $h(A)$ is the weight of $S$ intersecting $A$, for all $A$ in the box. Indeed reverse the paths from $A$ to each endpoint in the integral for $X_\lambda(A)$. Restrict the reversed processes to the box at the observation time, retaining nonempty restrictions. Their integrated weights after division by $X_*$ have total at most the box size. Pass to a subsequence on that box.

By (1) there is a time at which $\|P_t\|<1$. The kernel inequality $P_{t+s}\le P_tP_s$ implies exponential norm decay. Let
$$
 B_0=\int_0^\infty P_s^2\,ds,\qquad
 K(x,y)=h_x+h_y-h(\{x,y\}).
$$
Products here are matrix products. $K(x,y)$ is the weight of subsets containing both points. We have
$$
 \alpha |A|\le h(A)\le |A|,\qquad
 0\le K\le (1+cD)B_0 \quad\text{entrywise} \tag{5}
$$
for some $\alpha>0$.

To see this let $P_t^\lambda$ denote the connection kernel at $\lambda\le c$. In the same graphical diagram put
$$
 J_t^\lambda(x,y)=\mathbb E_\lambda|\xi_t^{\{x\}}\cap\xi_t^{\{y\}}|
   =\sum_z \Pr_\lambda^{\{z\}}(x,y\in \xi_t),
$$
by reversal. The product of the two martingales predicting occupation of $x$ and $y$ at time $t$ from $z$ gives a bound on $J$. A change at a site $u$ at time $s$ changes each prediction in absolute value by at most $P_{t-s}^\lambda(u,x)$ and $P_{t-s}^\lambda(u,y)$ respectively. Thus on summing over starts $z$ the initial product contributes $((P_t^\lambda)^2)(x,y)$. The covariance is bounded above by
$$
 \int_0^t\sum_u
 \left[M_u^\lambda(s)+\lambda\sum_{w\sim u}M_w^\lambda(s)\right]
 P_{t-s}^\lambda(u,x)P_{t-s}^\lambda(u,y)\,ds
$$
where $M_w^\lambda(s)=\mathbb E_\lambda^{\{w\}}N(\xi_s)$. We used symmetry for the sums of occupation probabilities over starts. This is the mixed version of [the operator estimate](OPERATOR.md). It follows first in finite boxes from the squared-jump formula by polarization, then by increasing boxes with infinite-space upper bounds.

Below $c$, integration in $t$ bounds $\int J_t^\lambda\,dt$ by $[1+(1+cD)X_*] B_0$. Dividing by $X_*$ and taking the defining limit for $h$ gives the bound on $K$ by additivity. For the finite-box weights above, the mean of $|S\cap A|$ is at least $a|A|$ and its second moment is $\langle1_A,K1_A\rangle$. Cauchy–Schwarz gives (5) with $\alpha=a^2/[(1+cD)\|B_0\|]$. In particular $M_x^c(t)\le1/\alpha$ by harmonicity. Martingale identities on bounded intervals are justified by linear pure birth domination and $h\le N$. The previous mixed bound at $c$ now gives
$$
 J_t^c\le P_t^2+(1+cD)B_0/\alpha . \tag{6}
$$

We will use nonnegative matrices whose operator norms are bounded and whose norms after zeroing entries at distances $\le R$ tend to zero as $R\to\infty$. We need both properties uniformly for a family of matrices. They hold for $\{P_t:t\ge0\}$ and for $B_0$. Indeed on bounded time intervals the tails of $P_t$ have uniformly small row and column sums by counting ordered arrow walks, with bound $\sum_{j>R}(cDt)^j/j!$. At large times use exponential norm decay. A nonnegative matrix dominated entrywise by another has no larger norm on $\ell^2$, by considering absolute inputs. Products preserve both properties, since at distance greater than $R$ at least one factor is traversed at distance greater than $R/2$. For the integral defining $B_0$ use the same estimates and (1). This proves the two properties also for $K$ and the family $J_t^c$.

## 2. Additivity up to a controlled error

For $f=N,L,\Gamma$ and also for $h$, the absolute change upon adding one site is bounded by a constant. These functions satisfy
$$
 |f(A\cup B)-f(A)-f(B)|
   \le \sum_{x\in A,\,y\in B} Q(x,y)\tag{7}
$$
for a common nonnegative symmetric $Q$ with both operator properties above.

Here are details. Write $d_y(A)=h(A\cup\{y\})-h(A)$. In the finite-box representation this is the weight of subsets containing $y$ and avoiding $A$. Consequently
$$
 0\le d_y(A)-d_y(A\cup B)\le\sum_{x\in B}K(x,y).
$$
For disjoint $A,B$ the loss of additivity for $h$ is at most the sum of pair weights between them. In $L$ and the recovery contribution to $\Gamma$, compare the terms $d_y(A\setminus\{y\})$ and their squares before and after adjoining $B$, and similarly with the roles exchanged. Squaring costs at most a factor two on $[0,1]$. The same estimate for each birth term $c\,d_z(A)^2$ from $y\in A$ to $z\sim y$ uses $K(x,z)$ for $x\in B$. Thus for disjoint sets $Q$ can be taken as a sufficiently large multiple of $K+\mathcal A K+K\mathcal A$ with $\mathcal A$ adjacency.

To check the bounded one-site changes, adding $x$ reduces the old summands in $L(A)$ by a total at most one. Indeed the contributing subsets contain $x$ and meet $A$ in exactly one point, counted once. The new term is at most one. This also bounds changes of the sum of the squares up to a factor two. For the birth terms use harmonicity in the form
$$
 c\sum_{y\in A}\sum_{z\sim y}d_z(A)=L(A).
$$
The old terms on the left all decrease, and the new terms have total at most $cD$. Hence the total decrease of the old terms is at most $cD+2$, and their squared version with the same rate weights costs at most twice this. This proves the bounded changes. For overlapping sets apply the disjoint estimate to $A,B\setminus A$ and add a multiple of the identity to $Q$. Adjacency has finite range and bounded norm, as required.

Now set $g_t(A)=\mathbb E_c^A f(\xi_t)$. We claim that $g_t$ satisfies (7) with a matrix $Q_t$ having the two operator properties uniformly in $t$. For this step take two independent processes $X,Y$ from $A,B$. Construct disjoint labeled subpopulations $X'\subseteq X,Y'\subseteq Y$ whose union has the ordinary process law from $A\cup B$. Initially assign common points to one label. Use each label's own independent clocks at its currently retained sites, removing on recovery and copying the label at an outgoing arrow only if the target is vacant in the retained union. This rule maintains inclusion even if the target already belongs to the full process of the same label. The retained union has ordinary transition rates because each occupied source uses just one set of fresh clocks.

The expected number of omitted copies at time $t$ is therefore
$$
 \mathbb E N(X_t)+\mathbb E N(Y_t)-\mathbb E N(X'_t\cup Y'_t)
 =\mathbb E_c|\xi_t^A\cap\xi_t^B|
 \le\sum_{x\in A,\,y\in B} J_t^c(x,y),
$$
where the intersection on the right uses a common ordinary graphical diagram. The bounded-change estimate controls the effect of these omissions on $f(X_t)$ and $f(Y_t)$. Apply (7) to $X'_t,Y'_t$ and dominate its right side by that for the independent full sets. Thus $Q_t=P_t Q P_t+C J_t^c$ suffices, by symmetry of $P_t$. This proves the claim.

## 3. Uniform convergence of the ratios

For each of $f=N,L,\Gamma$, put
$$
 U_t=\sup_{A\ne\varnothing} g_t(A)/h(A),\qquad
 d_t=\inf_{A\ne\varnothing} g_t(A)/h(A).
$$
The sets are finite. Both ratios are bounded by (5), $L\le h$ and $\Gamma\le2L$, the last two following from the weight representation and harmonicity. The semigroup identity and harmonicity show that $U_t$ decreases and $d_t$ increases, in the weak sense.

Fix an orbit with representative $o$. If there are $k$ orbits, each vertex can reach this orbit by a path of length at most $k-1$ by lifting a shortest path of orbit types. From a given $A$ choose distinct sites $y$ in this orbit, each with a specified starting site in $A$ within $k-1$ steps, in number $n$ satisfying
$$
 |A|/C_0\le n\le |A|.
$$
Indeed map every site in $A$ to one such $y$ and keep one preimage per distinct image. $C_0$ bounds the size of a radius-$(k-1)$ ball.

Fix $R\ge k$. In the first unit of time, for each chosen $y$ define an event $E_y$ forcing $y$ to be the sole occupied site in its radius-$R$ ball at time one. Suppress all arrows incident to the ball except for scheduled arrows along a shortest path from the specified starting site to $y$ during the first half. Protect the path from recovery during this half, protect $y$ throughout and require all other ball vertices to recover during the last half. All events have a uniform positive lower probability for this fixed radius. Thin each with an extra random mark to a common probability $p_R>0$. They need not be independent or simultaneously possible.

Write $Z=\xi_1^A$ and $I=\{y:E_y\text{ occurs}\}$. Then $I\subseteq Z$ and $\mathbb E|I|=np_R$. Given $E_y$, occupation outside its ball is governed by the process restricted to the exterior from the original exterior start. In particular its marginal probabilities are bounded by those of the unconditioned process. If $Q_t^{>R}$ denotes the matrix restricted to distances greater than $R$, then
$$
 \mathbb E\sum_{y\in I}\sum_{z\in Z\setminus\{y\}}Q_t(y,z)
 \le p_R\,\|Q_t^{>R}\|\|P_1\|\sqrt{n|A|}.
$$
Indeed after conditioning on each individual event, sum only over distant $z$, use $(P_1 1_A)(z)$ for its probability bound and apply Cauchy–Schwarz over the chosen $y$. The same bound holds with $K$ in place of $Q_t$. Consequently, removing $I$ one point at a time in (7),
$$
 \begin{aligned}
 g_{t+1}(A)&=\mathbb E g_t(Z\setminus I)+np_R g_t(\{o\})
                   +O(p_R e_R |A|),\\
 h(A)&=\mathbb E h(Z\setminus I)+np_R h_o+O(p_R e_R |A|)
 \end{aligned}
$$
where $e_R\to0$ uniformly in $A,t$. The factor $p_R$ in the error is important.

Subtract the second identity multiplied by $U_t$ from the first and divide by $h(A)$. Using (5) and the lower bound on $n$ gives
$$
 U_{t+1}\le U_t-\frac{p_R}{C_0}\big(U_t h_o-g_t(\{o\})\big)+C p_R e_R.
$$
The reverse inequality holds for $d_t$. Fix $R$ and let $t$ tend to infinity. The successive differences vanish, so both $U_t h_o-g_t(\{o\})$ and $g_t(\{o\})-d_t h_o$ have upper limits at most $C C_0 e_R$. Let $R$ increase. Since $h_o>0$, the limits of $U_t$ and $d_t$ agree. This proves (2), so far with nonnegative constants.

To verify positivity and record a survival estimate, first note that (1) implies uniform volume expansion of the form
$$
 |N_j(A)|\ge(2/\alpha)|A|
$$
for some $j$, with $N_j$ the closed graph neighborhood. Choose $t_0$ with $\|P_{t_0}\|< a\sqrt{\alpha/2}/2$. For every start the row sum at $t_0$ is at least $a$ by harmonicity. Take $j$ sufficiently large that the sum at distances greater than $j$ is below $a/2$ by the ordered-walk bound. On $A$ we have $P_{t_0}1_{N_j(A)}\ge a/2$, so the norm implies the assertion. Hence [the stopped variance argument, Sections 2–3](TREE.md), with the maximum over singleton types as in [the finite-orbit calculation, Section 3](QUASI.md), gives
$$
 \max_x\theta_c^x(t)\le C/(1+t).
$$
In particular $\mathbb E_c^{\{x\}} h(\xi_t)^2\ge h_x^2/\theta_c^x(t)$. The left side equals $h_x^2+\int_0^t\mathbb E_c^{\{x\}}\Gamma(\xi_s)\,ds$. By (2) this forces $v>0$. Also $l\ge v/2$ and $m\ge1$.

## 4. Averaging in the critical time window

Fix $\beta\in\mathbb R$, $\lambda_T=c(1+\beta/T)$ and a finite $S>0$. Write $H_t=h(\xi_t)$ and $N_t=N(\xi_t)$. The critical harmonicity gives
$$
 G_{\lambda_T}h=(\beta/T)L,\qquad
 |\Gamma_{\lambda_T}-\Gamma|\le (|\beta|/T)h,
$$
where $\Gamma_\lambda$ uses jump rates at $\lambda$. For $0\le t\le ST$ the expected population from any finite $A$ is at most $C_S h(A)$ by (5), $L\le h$ and Gronwall's inequality. Constants here may also depend on $\beta$.

For singleton starts,
$$
 \theta_{\lambda_T}^x(t)\le C_S/(1+t)\qquad(0\le t\le ST). \tag{8}
$$
For details compare the process paths through time $t$ at rates $c$ and $\lambda_T$. Their relative entropy in this order is at most
$$
 [c\log(c/\lambda_T)+\lambda_T-c]\,D
       \int_0^t \mathbb E_c^{\{x\}} N_s\,ds\le C t/T^2.
$$
Indeed each birth has rate ratio $c/\lambda_T$ and the number of active ordered edges is at most $DN_s$. The jump likelihood and compensator formula thus gives the bound first in finite boxes, uniformly using critical expectations on the whole graph. The probability of any event under the second law is at most twice its probability under the first plus twice this entropy, by the squared Hellinger bound $(\sqrt{p}-\sqrt{q})^2\le D_{\rm KL}(\mathrm{Ber}(p)\Vert\mathrm{Ber}(q))$ and data processing. Increase boxes and apply the critical survival estimate to obtain (8).

For $f=N,L,\Gamma$ and $a_f=m,l,v$ respectively, we now claim for each $s\in(0,S]$ that
$$
 \mathbb E_{\lambda_T}^{\{x\}} |f(\xi_{sT})-a_f H_{sT}|\longrightarrow0 .\tag{9}
$$
Put $F=f-a_f h$. Its one-site changes are bounded. For each fixed $u>0$,
$$
 \sup_{A\ne\varnothing}
 \frac{|\mathbb E_{\lambda_T}^A F(\xi_u)|}{h(A)}
 \le e(u)+O_u(T^{-1}),\qquad e(u)\to0\quad(u\to\infty).
$$
Indeed (2) gives the first term. In a common coupling, every difference from the critical process requires an extra arrow in the larger process. Its descendants are dominated in mean by branching over the remaining time. Integrating the extra rate times the expected larger population gives $O_u(|A|/T)$ for the expected number of disagreements. Also
$$
 \operatorname{Var}_{\lambda_T}^A F(\xi_u)\le C_u |A|.
$$
Predict the terminal $F$ by the conditional expectation martingale. Each jump is bounded by the one-site change constant times the largest singleton mean over the remaining horizon by additivity. The expected integrated jump rate is at most $C_u |A|$. Localization uses the same pure birth bound.

Condition at $sT-u$. The expected absolute conditional mean is at most $C_S(e(u)+O_u(T^{-1}))$. The centered part is bounded in mean absolute value by
$$
 C_u \mathbb E_{\lambda_T}^{\{x\}}\sqrt{N_{sT-u}}
 \le C_u \sqrt{\theta_{\lambda_T}^x(sT-u)\,
                   \mathbb E_{\lambda_T}^{\{x\}} N_{sT-u}} .
$$
For fixed $u$ this tends to zero by (8). Let $u$ grow to prove (9). The errors in (9) are uniformly bounded for $0\le s\le S$ by the mean population bound, so they also vanish after integration in $s$.

## 5. Laplace limits

For $q,z\ge0$ let $u_q(s;z)$ solve
$$
 u'=l\beta u-\tfrac12 v u^2+qm,\qquad u(0)=z .
$$
It is nonnegative and bounded on bounded intervals. From one site $x$, for $s>0$,
$$
 T\,\mathbb E_{\lambda_T}^{\{x\}}\left[
 1-\exp\left(-zH_{sT}/T-\frac q{T^2}\int_0^{sT}N_t\,dt\right)
 \right]\longrightarrow h_x u_q(s;z). \tag{10}
$$
To check this take $U(t)=u_q(s-t/T;z)$ for $0\le t\le sT$. Apply the generator and time derivative to
$$
 Y_t=\exp\left(-U(t)H_t/T-\frac q{T^2}\int_0^t N_r\,dr\right).
$$
The drift at state $A$, divided by $Y_t/T^2$, is
$$
 u_q'(s-t/T;z)h(A)-\beta U(t)L(A)
   +\tfrac12 U(t)^2\Gamma(A)-qN(A)+O(N(A)/T).
$$
Indeed every jump in $h$ is bounded by one, the total jump rate is at most a constant times $N(A)$ and the rate correction in $\Gamma$ is bounded as above. Replace $L,\Gamma,N$ by $lh,vh,mh$ respectively. The leading drift cancels by the differential equation. Since $0\le Y_t\le1$, after taking expectations, integrating and multiplying by $T$ the replacement error tends to zero by (9). The initial value gives (10).

For $q=0$, write
$$
 W(s)=\tfrac12 v\int_0^s e^{l\beta r}\,dr,\qquad
 u_0(s;z)=\frac{z e^{l\beta s}}{1+z W(s)} .
$$
We have
$$
 T\theta_{\lambda_T}^x(sT)\longrightarrow \frac{h_x e^{l\beta s}}{W(s)} .\tag{11}
$$
The lower bound follows from (10) by sending $z$ to infinity.

For the upper bound choose $0<d<s$ and condition at time $t=(s-d)T$. Survival for a further $dT$ is bounded by $C_d H_t/T$ by (5), (8) and additivity. Therefore
$$
 T\theta_{\lambda_T}^x(sT)
 \le T\mathbb E_{\lambda_T}^{\{x\}}[1-e^{-zH_t/T}]
   + C_d\mathbb E_{\lambda_T}^{\{x\}}[H_t e^{-zH_t/T}].
$$
The second term is at most $C_d T\theta_{\lambda_T}^x(t)/(ez)$. Take $T\to\infty$, then $z\to\infty$, then $d\downarrow0$ to obtain (11).

Dividing (10) at $q=0$ by (11) identifies the conditional limit of $H_{sT}/T$ given survival to $sT$ as exponential of mean $W(s)$. By (9) the conditional limit for $N_{sT}/T$ is exponential of mean $mW(s)$. Setting $\beta=0,s=1$ gives the first two limits in (3).

## 6. Infinite time and amplitudes

Take $\beta=1$. The upper bound on $T\rho_{\lambda_T}^x$ follows by taking $s\to\infty$ after (11). For the lower bound apply the [exponential chord](GROWTH.md) at time $sT$. From that state the probability of survival is at least
$$
 1-(1+1/T)^{-H_{sT}}\ge1-e^{-H_{sT}/(2T)}
$$
for $T\ge1$. Use (10) with $q=0,z=1/2$ and let $s$ tend to infinity to get the same limit $2h_x l/v$.

Take $\beta=-1$. The identity $G_{\lambda_T}h=-L/T$ and (9) imply
$$
 \mathbb E_{\lambda_T}^{\{x\}}H_{sT}\longrightarrow h_x e^{-ls}
$$
by integrating the drift with the factor $e^{lt/T}$. Hence the corresponding mean population tends to $mh_x e^{-ls}$ for $s>0$. To justify integration over all $s$, choose a fixed $u$ so large that $\mathbb E_c^A L(\xi_w)\ge (3l/4) h(A)$ for all $u\le w\le u+1$, by (2). The bounded-horizon rate comparison of Section 4 is uniform on this interval by the same branching bound, so for large $T$ this lower bound holds with $l/2$ at $\lambda_T$. Integrating the drift gives
$$
 \mathbb E_{\lambda_T}^A H_{u+1}\le (1-l/(2T))h(A).
$$
Iteration and nonpositive drift give an integrable exponential bound in $s$ on the mean at $sT$, also for the population by (5). This proves the susceptibility limit in (3).

Finally take any fixed $\beta$ and $q>0$. Restrict the field integral to $[0,sT]$ to get the lower bound $h_x u_q(s;0)$ on the lower limit in (4). For an upper bound, count survival to $sT$ as automatic success. For finite $z$ the excess of this upper bound over the left side of (10) is at most
$$
 T\mathbb E_{\lambda_T}^{\{x\}}[e^{-zH_{sT}/T};\,H_{sT}>0] .
$$
Its limit is $h_x(e^{l\beta s}/W(s)-u_0(s;z))$, tending to zero as $z\to\infty$. Thus the upper limit is at most $h_x u_q(s;\infty)$, using the increasing limit in $z$. The scalar equation has one positive equilibrium and one negative equilibrium. For each $s>0$ the upper solution from infinity is finite by the quadratic negative drift at large values. Both the lower and upper solutions tend to the positive equilibrium as $s\to\infty$, proving (4).
