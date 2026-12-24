# Empty-set returns as ordinary Markov renewals

We give two consequences of the [walk and set calculation](KINETIC.md). At and above the transition the exponentially weighted excursion measure there is an ordinary first-return law under a change of measure. A discrete-time calculation works for any transitive random additive system and also gives a direct test for its survival sequence.

## 1. A recurrent process at criticality

Use the continuous-time notation of [the walk and set representation](KINETIC.md), including the general translation-covariant choice of $p$, and suppose $\lambda\ge c$. There exists a translation-invariant function $h(x,W)$, strictly positive on $x\notin W$, such that
$$
 h(x,\varnothing)=1,\qquad h\le1,\qquad (Q+g)h=0 .
$$
To see this, for $\mu>c$ write
$$
 V_\mu(A)=\frac{\Pr_\mu^A(\text{survival})}
                    {\Pr_\mu^{\{0\}}(\text{survival})}.
$$
By the Markov property $G_\mu V_\mu=0$. The event in the numerator is the union of the singleton survival events in a common diagram, so $V_\mu(A)\le|A|$ and $0\le D_x V_\mu(W)\le1$. The last quantity is the probability that the process from $x$ survives while all starts in $W$ die, divided by singleton survival. It is uniformly positive for each fixed finite $W$ and $x\notin W$ as $\mu$ ranges over a bounded supercritical interval. For instance forbid all arrows out of $W$, require every site there to recover, and forbid recovery at $x$ during the first unit of time. Then require survival from $(x,1)$ using fresh clocks. The cost of the first three restrictions is bounded below by a positive constant depending on $W$ and the rate bound.

For $\lambda>c$ take $V=V_\lambda$. For $\lambda=c$ take a subsequential pointwise limit of $V_\mu$ as $\mu\downarrow c$, possible because there are countably many finite sets. The generator on each fixed finite state is a finite sum, giving $G_\lambda V=0$. The bounds above and the generator identity (4) in the walk and set proof give the claim with $h=D V$.

For the killed pair $(X_t,W_t)$ started at $(x,W)$ change measure on histories through time $t$ by the density
$$
 e^{gt}\frac{h(X_t,W_t)}{h(x,W)}1_{\{\tau>t\}}. \tag{1}
$$
It is a mean-one martingale, by the generator identity and boundedness on each fixed time interval. This is the Doob transform by $h$. It gives a conservative process with the Markov property. In coordinates centered at the walker, $U_t=W_t-X_t$ is itself Markov by translation covariance. From the empty state
$$
 \Pr^h_\varnothing(U_t=\varnothing)
 = e^{gt}\Pr_{0,\varnothing}(W_t=\varnothing,\tau>t)=\theta(t). \tag{2}
$$

Under this law the initial holding time in $\varnothing$ has survival function $e^{gt}e^{-qt}=e^{-t}$. The first complete excursion after departure has duration law $J$ of the walk and set proof. Indeed up to a finite return the factor $h$ cancels in (1). At an original holding time $s$ followed by an excursion of duration $t$, the weighted joint law is
$$
 q e^{-qs}\,ds\;\mathbb P_\star(\sigma\in dt,\sigma<\tau)\,e^{g(s+t)}
 =e^{-s}\,ds\;J(dt).
$$
One can first stop at a return before a bounded time and then increase the cutoff. By (9) in the walk and set proof, $J$ has mass one. Thus these holding times and excursion durations are independent and regenerate at each return. The communicating class of $\varnothing$ is null recurrent at $c$ and positive recurrent above $c$, with mean cycle length $1/\rho$ in the latter case. Indeed the holding time has mean one and the mean excursion length is $1/\rho-1$, interpreted as infinite at $c$. All states reachable from the empty state can return by a finite string of recoveries before other events, which also has positive probability after the change of measure. In the positive recurrent case the stationary mass at $\varnothing$ is $\rho$ by the cycle occupation formula.

This gives a probabilistic meaning to the scalar renewal kernel even at criticality, where conditioning an ordinary singleton on perpetual survival has probability zero.

## 2. Discrete time and random additive maps

Let the sites form a countable group with identity $o$, and let $(F_n)_{n\ge1}$ be independent identically distributed random maps on finite sets of sites. Assume $F_n(\varnothing)=\varnothing$ and
$$
 F_n(A)=\bigcup_{x\in A}F_n(\{x\}).
$$
Write $F(x)$ for $F(\{x\})$. Assume the law is invariant under left translations, and $b=\mathbb E|F(o)|$ is finite and positive. The maps can have dependencies between different parent sites in one generation. The process is $A_{n+1}=F_{n+1}(A_n)$ with $A_0=\{o\}$. Examples include independent oriented percolation and sampling the graphical contact process at a fixed positive time spacing. In the latter example each map uses all the paths in one time slab.

For a pair $(x,W)$ with $x\notin W$ use a translation-covariant ordering of $F(x)$, for example by independent continuous marks. In one step sample the map and a marked child $y$ with probability measure
$$
 \frac{1}{b}\Pr(dF)\sum_{y\in F(x)}\delta_y .
$$
Independent marks may be included in the map. Equivalently the map is biased by $|F(x)|$, then a child is chosen uniformly. Kill if $y\in F(W)$. Otherwise move to
$$
 \left(y,\ F(W)\cup\{z\in F(x):z\text{ precedes }y\}\right).
$$
The walk uses the ordinary one-step marginal $\Pr(y\in F(x))/b$ before killing. On surviving paths we retain the entire preceding set. Let $Q$ denote this substochastic transition matrix and $P$ the original one-step transition on sets.

For each realization of $F$, telescope $f(F(W)\cup F(x))-f(F(W))$ by adding $F(x)$ in order. A child already in $F(W)$ contributes zero. This gives
$$
 D P=b Q D,\qquad
 D_x P^n f(W)=b^n\mathbb E_{x,W}[D_{X_n} f(W_n)1_{\{\tau>n\}}]. \tag{3}
$$
The conditional identities of (1) in the walk and set proof now hold at time $n$ with $b^n$ replacing the exponential factor. In particular, writing $\theta_n=\Pr(A_n\ne\varnothing)$ and starting the pair at $(o,\varnothing)$,
$$
 \theta_n=b^n\Pr(W_n=\varnothing,\tau>n).
$$

Let $\sigma$ be the first positive step at which $W$ is empty, with value $\infty$ if killed first. Here an immediate return at step one counts. Set $f_k=b^k\Pr(\sigma=k<\tau)$ for $k\ge1$. Translation covariance and the Markov property give
$$
 \theta_0=1,\qquad
 \theta_n=\sum_{k=1}^n f_k\theta_{n-k}\quad(n\ge1). \tag{4}
$$
Thus $f_k$ are nonnegative and uniquely determined by the survival sequence, independently of the ordering. For $0<z<1$ their generating function satisfies
$$
 \sum_{k\ge1}f_k z^k=1-\frac{1}{\sum_{n\ge0}\theta_n z^n}.
$$
Taking $z\uparrow1$ gives total mass at most one, equal to one precisely when $\sum_n\theta_n=\infty$. In that case division by $1-z$ and monotone convergence give
$$
 \sum_{k\ge1} k f_k=\frac{1}{\lim_n\theta_n}
$$
with the usual infinite convention. There is no assertion here that an arbitrary additive system has sharpness or critical extinction. The identities apply in each case according to the indicated limits.

One can see the renewal probabilities without changing measure. Keep an ordered list of the sites in $A_n$. Form the next list by concatenating the ordered children of all entries in their current order, keeping only the first occurrence of each site. Record its parent at that occurrence. On survival to generation $n$, trace back the first entry at generation $n$. Its ancestor at a generation $k\le n$ is first in the list there exactly when that first entry has a descendant at generation $n$. This follows by induction because descendants of a higher-priority parent always precede those reachable only from lower-priority parents. Let $k$ be the first **positive** generation where this happens. Then the ancestral path up to $k$ is the path of the first entry at $k$, and it used no first entries in generations $1,\ldots,k-1$. Conversely this prefix property and survival of the first entry at $k$ to generation $n$ force $k$ to be the first such generation. The prefix property is measurable through generation $k$ and the survival probability in fresh maps is $\theta_{n-k}$. This gives (4) directly, with $f_k$ the probability of the prefix property, including survival to $k$.

## 3. Context

For general additive processes, see [Campailla and Swart, Equivalence of finite and infinite survival and sharpness of the phase transition for additive particle systems](https://arxiv.org/abs/2611.11441). For the ordered ancestor construction and earlier uses of regeneration see the references in [the walk and set proof](KINETIC.md). Section 2 uses only additivity, independence between generations, and transitivity. The elementary renewal implications are included to make clear which properties come from the contact process and which hold more generally.
