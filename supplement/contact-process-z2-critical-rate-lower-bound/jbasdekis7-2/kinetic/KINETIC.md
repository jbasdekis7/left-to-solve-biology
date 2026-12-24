# An exact random-walk representation for the contact process

Consider the continuous-time contact process on $\mathbb Z^d$, with unit recovery rate and rate $\lambda$ on each ordered nearest-neighbor edge. Write $q=2d\lambda$, $g=q-1$, and start the contact process $\xi$ at the origin. Put
$$
 N_t=|\xi_t|,\qquad M(t)=\mathbb E N_t,\qquad
 \theta(t)=\Pr(N_t>0),\qquad \rho=\lim_{t\to\infty}\theta(t).
$$
Let $c$ denote the survival threshold.

The first moment of unrestricted branching with these birth and death rates is $e^{gt}$. For the contact process the exact correction is the probability that a random walk has avoided a second, explicitly specified set process. The distribution of the size of this set also gives every population tail. The walk and set are coupled, even though their driving clocks can be independent.

## 1. Walk and set dynamics

Run a walk $X$ with rate $\lambda$ to each neighbor. Run a contact process $W$ with the same rates, supplemented by immigration at rate $\lambda$ at each current neighbor of $X$. The walk, the ordinary contact clocks, and the additional immigration clocks are driven by independent Poisson processes. Start at $(X_0,W_0)=(0,\varnothing)$ and kill the pair at
$$
 \tau=\inf\{t:X_t\in W_t\}.
$$
In particular a jump of the walk into $W$ and an arrow from $W$ into the walk both cause killing. We have
$$
 \begin{aligned}
 \Pr(x\in\xi_t)&=e^{gt}\Pr(X_t=x,\ \tau>t),\\
 M(t)&=e^{gt}\Pr(\tau>t),\\
 \Pr(N_t>k)&=e^{gt}\Pr(|W_t|=k,\ \tau>t),\qquad k=0,1,\ldots . \tag{1}
 \end{aligned}
$$

There is freedom in the coupling. For each state $(x,W)$ with $x\notin W$ and each $y\sim x$, choose $p=p(x,W,y)\in[0,1]$. Keep the ordinary contact dynamics of $W$ and use the following additional transitions, killing whenever the new walk site belongs to the new set.

| New state | Rate for this $y$ |
|---|---:|
| $(y,W\cup\{x\})$ | $\lambda p$ |
| $(y,W)$ | $\lambda(1-p)$ |
| $(x,W\cup\{y\})$ | $\lambda(1-p)$ |

Unchanged states can be ignored. The walk always attempts a jump to each neighbor at rate $\lambda$. At $p=0$ these are the independent clocks just described. At $p=1$ every jump leaves the old walk site in $W$ and there is no separate immigration. Equations (1) hold for **every** such choice, even if it depends on the state and direction.

Let $n_W(x)$ count the neighbors of $x$ in $W$. For every choice in the table the instantaneous killing rate is $2\lambda n_W(x)$. Consequently
$$
 \frac{d}{dt}\log M(t)
   =g-2\lambda\,\mathbb E[n_{W_t}(X_t)\mid \tau>t]. \tag{2}
$$
This is a time-dependent correction to the unrestricted branching rate. It uses a conditional distribution. Replacing that distribution by independent site occupations would be a further approximation. The killing rate is bounded, and continuity of the expectation follows from nonexplosion and absence of fixed-time jumps. This justifies differentiation at all positive times. The right derivative at zero gives $g$.

## 2. Proof by adding one site

For a finite set $W$ define $D_x f(W)=f(W\cup\{x\})-f(W)$, with value zero if $x\in W$. Write $G$ for the contact generator, $P_t$ for its semigroup, and $Q$ for the killed generator of Section 1 acting on pairs, with value zero at the cemetery. For $x\notin W$,
$$
 D_x Gf(W)=G_W D_x f(W)-D_x f(W)+\lambda\sum_{y\sim x}D_y f(W\cup\{x\}), \tag{3}
$$
where $G_W$ acts on the set coordinate keeping $x$ fixed. Indeed recoveries and arrows from $W$ occur in both generators of the difference. The remaining terms are the recovery and outgoing arrows of the added site. The identity
$$
 D_y f(W\cup\{x\})=D_y f(W)+D_x f(W\cup\{y\})-D_x f(W)
$$
allows either expression on the right of (3) for each neighbor. Weight the original expression by $p$ and this expansion by $1-p$. The table gives exactly
$$
 D G f=(Q+g)D f. \tag{4}
$$
Here $D f$ denotes the function of the pair $(x,W)$. This proves the more general identity
$$
 D_x P_t f(W)
  =e^{gt}\mathbb E_{x,W}[D_{X_t}f(W_t)\,1_{\{\tau>t\}}]. \tag{5}
$$

For details, first take bounded $f$. The backward equation for $P_t f$ follows by the finite-rate first jump decomposition from each finite state. Apply the time-dependent generator of the pair to $e^{gs}D_{X_s}P_{t-s}f(W_s)$ for $0\le s\le t$, using (4). The drift vanishes. Both processes are nonexplosive by comparison of their event counts with linear pure birth processes with immigration. One may stop after a fixed number of events, then remove the stop by bounded convergence. This proves (5).

From $W=\varnothing$ take $f(A)=1_{\{x\in A\}}$ and then sum over $x$ to get the first two assertions of (1). Taking $f(A)=1_{\{|A|>k\}}$ gives the third. The proof of (4)–(5) also works on any countable regular graph of finite degree $b$ with $q=b\lambda$. More generally on a loop-free graph of bounded degree with bounded nonnegative ordered arrow rates $a(x,y)$ and bounded recovery rates $\delta(x)$, replace the three occurrences of $\lambda$ in the table by $a(x,y)$, use the corresponding ordinary dynamics of $W$, and replace $e^{gt}$ in (5) by
$$
 \exp\left\{\int_0^t\Big(\sum_y a(X_s,y)-\delta(X_s)\Big)\,ds\right\}.
$$
The proof is identical with the indicated state-dependent potential. The killing rate then is $\sum_{y\in W}(a(x,y)+a(y,x))$. The remaining sections return to the uniform rates on $\mathbb Z^d$.

## 3. Ordered ancestors and joint observables

An ordered version gives an interpretation for tests beyond set differences. Keep the occupied sites in a list, with earlier sites having higher priority. A recovery removes a site. At an arrow from a listed site $x$ to $y$, let $W$ be the set preceding $x$.

* If $y\in W$, leave the list unchanged.
* Otherwise remove any existing later occurrence of $y$ and insert $y$ immediately after $x$ with probability $p(x,W,y)$ or immediately before $x$ with probability $1-p(x,W,y)$.

The underlying set is exactly a contact process. For an entry $x$ let $W(x)$ denote its set of predecessors. From the singleton list, every nonnegative test $u$ satisfies
$$
 \mathbb E\sum_{x\text{ listed at }t}u(x,W_t(x))
   =e^{gt}\mathbb E_{0,\varnothing}[u(X_t,W_t)\,1_{\{\tau>t\}}]. \tag{6}
$$

To check (6), act on the list sum with the list generator. For each entry, all earlier recoveries and arrows act on its preceding set by the ordinary contact generator, killing the entry if an earlier arrow hits it. Later events have no effect. Its own recovery removes the term. At its own arrow it accounts for itself and the newly inserted entry, counting any overwritten later entry's loss separately under that later entry's preceding-set dynamics. The two new terms are
$$
 u(x,W)+u(y,W\cup\{x\})\quad\text{or}\quad
 u(y,W)+u(x,W\cup\{y\}),
$$
where $u(y,B)=0$ when $y\in B$. These formulas also hold for $y\in W$. Thus the generator of the sum equals the sum of $(Q+g)u$ over the old entries. Apply the same backward-equation argument as for (5), first with bounded $u$. To remove stopping, the list size through a fixed time is bounded by a linear pure birth population with finite mean. Truncation and monotone convergence give the nonnegative case.

In particular the spatial law $e^{gt}\Pr(X_t=x,W_t=\varnothing,\tau>t)$ counts the first listed site. Its sum over $x$ is $\theta(t)$. This joint law can depend on the ordering convention. In contrast, both the walk marginal and the set-size marginal on survival of the killed pair are fixed by (1). For example,
$$
 \mathbb E[|W_t|\mid\tau>t]=\frac{\mathbb E[N_t(N_t-1)]}{2 M(t)}.
$$
No conditional independence between $X_t$ and $W_t$ is asserted.

## 4. Excursions away from the empty set

Assume $p$ is translation covariant, meaning $p(x+v,W+v,y+v)=p(x,W,y)$. Assume also $\lambda>0$. When $W$ is empty the total rate of departure from emptiness is $q$, since for each $y$ the rates of the first and third rows in the table sum to $\lambda$. The remaining moves can change $X$ while keeping $W$ empty. Translation covariance makes the law of the excursion in coordinates centered at the walk independent of the location of departure.

Write $\mathbb P_\star$ for the following initial law just after departure, in coordinates where the walk was zero just before departure. For each $e\sim0$ it gives mass $p(0,\varnothing,e)/(2d)$ to $(e,\{0\})$ and mass $(1-p(0,\varnothing,e))/(2d)$ to $(0,\{e\})$. Put $\sigma=\inf\{t\ge0:W_t=\varnothing\}$ under this law, with $\sigma=\infty$ if killed before return. Define a nonnegative measure $J$ on positive times and a nonnegative function $B$ by
$$
 J(dt)=q e^{gt}\mathbb P_\star(\sigma\in dt,\ \sigma<\tau),
 \qquad B(t)=q e^{gt}\mathbb P_\star(t<\sigma\wedge\tau).
$$
Return requires recovery of the last site of $W$, at rate one. Equivalently $J$ has density $q e^{gt}\mathbb P_\star(t<\sigma\wedge\tau, |W_t|=1)$. An infinite excursion contributes to $B$ for as long as it stays alive.

With $H(t)=e^{-t}$ and convolution on the time half-line,
$$
 \theta=H+H*J*\theta,\qquad
 M=H+H*B+H*J*M. \tag{7}
$$
Indeed remaining in the empty state through time $t$ gives weighted probability $e^{gt}e^{-qt}=H(t)$. First departure at time $s$ gives density $qH(s)$ after weighting. A completed excursion restarts independently at the empty state by the strong Markov property and translation invariance. For $\theta$ one must be empty at the final time. For $M$ one can still be in the first excursion, giving the extra term.

Write hats for Laplace transforms. For every $s>0$,
$$
 \widehat J(s)=1+s-1/\widehat\theta(s),\qquad
 \widehat M(s)=\widehat\theta(s)(1+\widehat B(s)). \tag{8}
$$
In particular both scalar excursion laws $J$ and $B$ are independent of the translation-covariant choice of $p$. For finiteness, $\theta\le1$ and $\theta(t)\ge e^{-t}$. On $\mathbb Z^d$, $M(t)\le C(1+t)^d$ by counting the volume of a ball of radius $C_0(1+t)$ and bounding the exterior population by $\sum_{n>C_0(1+t)}(qt)^n/n!$ via ordered arrow walks. Take $C_0$ large. Tonelli in (7) now first proves finiteness of the other transforms and then the identities. Uniqueness of Laplace transforms gives the stated independence, with continuity of $B$ following from the finite-rate construction.

At $\lambda=0$, (1), (7) and (8) hold with $J=B=0$ and $M(t)=\theta(t)=e^{-t}$.

## 5. Threshold and return criteria

Define $j=\int J(dt)$ and $j_1=\int t J(dt)$, allowing infinite first moment. Then
$$
 \begin{array}{c|c|c}
 \text{regime}& j & j_1\\ \hline
 \lambda<c & 1-1/\int_0^\infty\theta(t)\,dt<1 & \text{finite}\\
 \lambda=c & 1 & \infty\\
 \lambda>c & 1 & 1/\rho-1
 \end{array} \tag{9}
$$
In the first line the survival-time integral is in the denominator. In particular $j\le1$ at all rates. The test at criticality distinguishes null recurrence from a finite mean return after weighting.

Here are details of the threshold inputs. Below $c$, $M$ decays exponentially by [Swart, Theorem 1](https://arxiv.org/pdf/1603.09142v2), and $\theta\le M$. Thus (8) extends to $s=0$ and gives the first line, including $j_1<\infty$ by the finite right derivative. Equivalently, at subcritical rates the susceptibility satisfies
$$
 \chi=\int_0^\infty M(t)\,dt
     =\frac{1+\int_0^\infty B(t)\,dt}{1-j}.
$$
Above $c$ the integral of $\theta$ diverges. At $c$ it diverges as well. One short proof is to work at arrow rate $c$ and recovery rate $1-1/t$ for $t>1$. By [Swart, Theorem 2, (1.9)–(1.10)](https://arxiv.org/pdf/1603.09142v2), survival has probability at least a constant times $1/t$ for large $t$. Here the critical recovery rate at arrow rate $c$ is one by time scaling. Conditional on this diagram having a path from zero to time $t$, choose one such path before adding independent recovery marks of rate $1/t$. The choice can use a fixed order of the finitely many paths. It avoids the new marks with probability $e^{-1}$. Hence $\theta_c(t)\ge C/t$ for large $t$.

Taking $s\downarrow0$ in (8) now gives $j=1$ for $\lambda\ge c$. In this case
$$
 \frac{1}{s\widehat\theta(s)}
 =1+\int\frac{1-e^{-st}}s\,J(dt).
$$
By monotone convergence the right side tends to $1+j_1$. On the left $s\widehat\theta(s)\to\rho$ by bounded convergence after scaling time. At $c$ we use [Bezuidenhout and Grimmett, The critical contact process dies out](https://doi.org/10.1214/aop/1176990627), giving $\rho=0$. This proves (9).

The actual weighted renewal law for a complete cycle is the convolution of an exponential holding time of rate one with $J$, as in (7). When $j=1$ it is a probability distribution with mean $1+j_1$. These statements concern the exponentially weighted law. In the unweighted killed process the departure rate is $q$.

## 6. Finite upper bounds on the killed-walk survival

Fix $p$ constant, for instance zero or one. Keep only the portion of $W$ in a finite box centered at $X$. Discard attempted births or immigration outside it, and after each move of the walk discard sites outside the new box. Check collision before discarding sites. Write $Q_R$ for the resulting killed generator in coordinates centered on the walk, using boxes of radius $R\ge1$. This is a finite matrix indexed by subsets of the box excluding the center. Put
$$
 M_R(t)=\big(e^{t(Q_R+gI)}\mathbf 1\big)(\varnothing).
$$
Under common walk jumps, ordinary contact clocks, and additional immigration clocks, the smaller box retains a subset of the larger set until killing. Thus
$$
 M_R(t)\downarrow M(t)\quad\text{as }R\to\infty.
$$
For each fixed horizon the full process has only finitely many events and eventually no deletion in a sufficiently large box before the horizon or killing. This proves convergence. Starting with extra sites can only decrease the chance of avoiding collision, so the empty state maximizes it and $M_R(t+u)\le M_R(t)M_R(u)$.

Consequently $\lambda<c$ if and only if some finite $R$ and strictly positive vector $v$ satisfy
$$
 (Q_R+gI)v<0\quad\text{componentwise}. \tag{10}
$$
Indeed a strict inequality gives $(Q_R+gI)v\le-\epsilon v$ for some $\epsilon>0$, hence exponential decay of $M_R$ by positivity of the matrix semigroup. Conversely, for $\lambda<c$ there is a time $t$ with $M(t)<1$. A sufficiently large box then has $M_R(t)<1$. Submultiplicativity gives exponential decay and one may take $v=\int_0^\infty e^{s(Q_R+gI)}\mathbf1\,ds$, for which the product in (10) equals $-\mathbf1$. For rational $\lambda$ and rational constant $p$, all entries in the finite matrix are rational and any strictly feasible vector can be approximated by a rational one. No rate for the required box size is claimed.

## 7. Relation to previous methods

Ordered ancestors and regeneration of the distinguished ancestor for supercritical multitype contact processes are classical. See [Neuhauser (1992)](https://doi.org/10.1007/BF01192067) and [Valesin, Section 2, especially pp. 6–9 and Proposition 2.2](https://arxiv.org/pdf/1004.1958v1). The convention $p=1$ keeps the continuing parent ahead of the new destination, as in the time-reversed ordered ancestry description. The renewal times there are defined using survival of an ancestor. The scalar renewal equation here follows from the first return of the auxiliary set to emptiness under an explicit exponential weight. [Swart, The contact process seen from a typical infected site](https://arxiv.org/pdf/math/0507578v5) gives related size-biased and Campbell-law constructions. Equations (1)–(10) are derived above without assuming any of those ancestry or renewal results.

The set $W$ keeps track of correlations discarded in unrestricted branching. The comparison with kinetic descriptions of transport and collisions is a motivation. No molecular-independence assumption, dilute limit or closure of a hierarchy is needed. The exact formulas and the box limit alone give no new numerical critical value or critical exponent.

## 8. Checks on small graphs

Run `python3 -IS check_kinetic.py` in this directory with Python 3.10 or later. The [independent construction of the matrices](check_kinetic.py) checks the two generator identities over the rationals on the 3-, 4- and 5-cycles. It tries both constant and varying rates, and four choices of the interpolation, including a state-dependent one. At uniform rates it also compares the coefficients of the two renewal equations through sixteen successive derivatives. These are finite examples accompanying the proofs.

The motivating kinetic analogy was suggested by [Pulvirenti and Simonella (2020)](https://doi.org/10.2140/memocs.2020.8.249). The collision here is a transition in a graphical process on a lattice. The calculation does not transfer a continuum approximation or parameters from a gas model.
