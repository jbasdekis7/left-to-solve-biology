# Two correlation lengths and a susceptibility relation on the line

We use the one-dimensional notation of [the moment bounds](MOMENTS-1D.md), and set $h=1-\lambda/c$ below the critical rate. Define
$$
 \sigma_\lambda(n)=\Pr_\lambda^{\{0\}}(n\text{ is ever occupied}),\qquad
 \xi_\parallel^{-1}=-\lim_{t\to\infty}t^{-1}\log\theta_\lambda(t),\qquad
 \xi_\perp^{-1}=-\lim_{n\to\infty} n^{-1}\log\sigma_\lambda(n).
$$
The last limit uses positive integers. The functions inside the logarithms are supermultiplicative by restarting from one occupied site at a deterministic time or at a first hit, respectively. This gives both limits by subadditivity of the negative logarithms, using $\theta_\lambda(t)\ge e^{-t}$ on bounded time intervals.

## 1. Concatenation and correlation lengths

Suppose at any positive integer width $l$ and real time $s>0$ we have
$$
 H_\lambda(2l,s),\ V_\lambda(l,2s)\ge q>0.
$$
Then
$$
 \xi_\parallel\ge c_q s,\qquad \xi_\perp\ge c_q l. \tag{1}
$$
Indeed for $i=0,\ldots,k-1$ require a vertical crossing of $[il,(i+1)l]\times[is,(i+2)s]$ and a rightward crossing of $[il,(i+2)l]\times[(i+1)s,(i+2)s]$. These hold with probability at least $q^{2k}$ by association. The horizontal path meets the current and next vertical paths in order, by considering its first arrival at their common boundary. It follows that some site in $[0,l]$ has a path surviving for at least $ks$ and reaching at least $kl$. A union bound on the possible starting sites gives
$$
 (l+1)\theta_\lambda(ks),\ (l+1)\sigma_\lambda((k-1)l)\ge q^{2k}.
$$
First let $k$ tend to infinity with $l,s$ fixed to prove (1).

In the moment proof let $S$ be a quarter of the selected first bad scale and $l=m_\lambda(S)$. By (1) and the upper tails (4) in that proof,
$$
 \xi_\parallel\asymp S,\qquad \xi_\perp\asymp m_\lambda(S). \tag{2}
$$
Equivalently one may use $M_\lambda(t)$ instead of $\theta_\lambda(t)$ for the temporal rate. Indeed $M_\lambda(t)\ge\theta_\lambda(t)$, and the sum over $|x|\le Kt$ in $M_\lambda$ is at most $(2Kt+1)\theta_\lambda(t)$. The remaining sum is at most $Ce^{-2t}$ for fixed sufficiently large $K$ by counting ordered arrows. This is negligible since $\theta_\lambda(t)\ge e^{-t}$.

The same scales give the temporal and spatial moments
$$
 \frac{\int_0^\infty t M_\lambda(t)\,dt}{\chi_\lambda}
 \asymp \xi_\parallel,\qquad
 \frac{\int_0^\infty\sum_x x^2\Pr_\lambda^{\{0\}}(x\in\xi_t)\,dt}{\chi_\lambda}
 \asymp \xi_\perp^2 . \tag{3}
$$
The first is (10) of the moment proof. The upper bound in the second follows from (5) there after multiplying by $x^2$ and summing the geometric tail. For the lower bound use [the two-wall proof of (E) in the population argument](POWER-1D.md) on $[S/2,S]$. For all $|x|\le c_1 m_\lambda(S)$ the connection probability is at least $c_2\theta_\lambda(S)^2$, by the comparison of widths at fixed scale ratios. Summing the squared distances gives the lower estimate.

Thus, writing $\chi=\chi_\lambda$ and $Z=\int_0^\infty|\xi_t^{\{0\}}|\,dt$,
$$
 \chi\asymp \xi_\parallel\xi_\perp\theta_\lambda(S)^2,\qquad
 \mathbb E Z^2\asymp\chi^2/\theta_\lambda(S). \tag{4}
$$
For the matching second moment lower bound, restrict the time integral to $[S/2,S]$. Its expectation is at least $c_3\chi$ and it vanishes unless the process survives to $S/2$. Cauchy and bounded survival doubling prove the result. The survival probability in (4) is a finite-time quantity at the subcritical rate.

As another consequence,
$$
 \chi'_\lambda\lesssim\chi^{5/4}(\xi_\parallel\xi_\perp)^{1/4}. \tag{5}
$$
This follows immediately from the compensated birth estimate and (4). If exponents $\gamma,\nu_\parallel,\nu_\perp$ exist as logarithmic growth rates in $1/h$, then
$$
 \gamma+\nu_\parallel+\nu_\perp\ge4,\qquad
 \gamma>\nu_\parallel>\nu_\perp .
$$
Indeed if $\nu_\parallel+\nu_\perp<4$, integrate (5) divided by $\chi^{5/4}$ up to $c$, using any arbitrarily small slack in the two length exponents. The first relation follows, and otherwise it is immediate. For the strict comparisons use $\chi\gtrsim S^{1+\varepsilon}$ and $\xi_\perp\lesssim S^{1-\delta}$ from (1) of the moment proof, (2) above and the positive lower exponent for $S$ established next.

## 2. Strict gains on the two length exponents

Here $m(t),\theta(t),D(t)$ without a rate subscript refer to $c$. By [the half-line edge argument, (10)](EDGE-1D.md) and [critical survival blocking](EXTINCTION-1D.md), after reducing the exponents if needed,
$$
 t^\alpha\lesssim m(t)\lesssim t^{1-\delta},\qquad
 \theta(t)\lesssim t^{-b},\qquad
 \alpha>1/2,\quad \delta,b>0 . \tag{6}
$$
The edge argument also gives $\xi_\perp\gtrsim\xi_\parallel^\alpha$ by its uniform subcritical version and (2).

Let $T$ be the largest sufficiently large dyadic time with
$$
 h^2 z(T)\le a_0,\qquad z(T)=T m(T)\theta(T)
$$
for a fixed small constant $a_0>0$. This exists for sufficiently small $h$, tends to infinity, and satisfies $h^{-2}\asymp z(T)$ since $z(2T)\le C z(T)$ and $z(T)\to\infty$. This is [the entropy comparison](ENTROPY-1D.md) without its logarithm, since (6) of the moment proof at criticality gives $X(T)\lesssim T D(T)$, the only place the logarithm was used. The transferred crossings there, with $t=T$, give $H_\lambda(4m(T/64),T/2),V_\lambda(m(T/64),T)$ bounded below. Apply (1) at width $m(T/64)\asymp m(T)$, time $T/2$. Consequently
$$
 \xi_\parallel\gtrsim T,\qquad \xi_\perp\gtrsim m(T).
$$
Since $h^{-2}\lesssim T^{1-b}m(T)$, (6) implies
$$
 \xi_\parallel\gtrsim h^{-2/(2-\delta-b)},\qquad
 \xi_\perp\gtrsim h^{-2\alpha/(1+\alpha-b)}. \tag{7}
$$
The first exponent is strictly above one and the second strictly above $2/3$.

## 3. Supercritical spatial length and a critical-field comparison

At $\mu=c(1+h)$, let $g_\mu(N)$ be the probability of eventual extinction on the **whole line** starting from $[1,N]$. Define
$$
 (\xi_\perp^+)^{-1}=-\lim_{N\to\infty}N^{-1}\log g_\mu(N)
$$
as in [Durrett, Schonmann and Tanaka, p. 1304, (1.5)](https://sites.math.duke.edu/~rtd/reprints/paper50.pdf). The limit exists since extinction from a union is the intersection of the extinction events and association gives $g_\mu(N+M)\ge g_\mu(N)g_\mu(M)$. In particular a bound $g_\mu(N)\ge q_0>0$ implies $\xi_\perp^+\ge N/|\log q_0|$.

With $T$ as above and $m=m(T)$, run the process from the full interval $[-m,m]$ confined to $[-3m,3m]$. Consider the event that neither boundary site is ever occupied through $2T$ and the process is extinct by $2T$. At criticality this event has probability bounded below by a fixed constant. Indeed use the [three blocking rectangles](EXTINCTION-1D.md) at scale $T$ to prevent either side escape from $[-2m,2m]$ through $2T$ and any vertical crossing of the central rectangle in $[T,2T]$. This works for every starting site of $[-m,m]$ simultaneously. At time $s$, the expected critical population of the confined process is at most $(6m+1)\theta(s)$ by domination from the full line and reversal. Therefore (3) of the entropy comparison, with the same Taylor estimate above $c$, bounds the relative entropy from the critical trajectory law to the supercritical one by
$$
 C h^2 m\int_0^{2T}\theta(s)\,ds\le C' h^2 z(T).
$$
Choose $a_0$ small enough so the event retains at least half its critical probability. On this event the confined and full processes coincide through extinction under the natural coupling. This proves $g_\mu(2m+1)\ge q_0$ for a fixed $q_0>0$. Thus
$$
 \xi_\perp^+\gtrsim m(T)\gtrsim h^{-2\alpha/(1+\alpha-b)} . \tag{8}
$$

For the singleton, run the comparison through $T$ in arbitrary finite intervals about zero. The critical expected space-time volume is at most $X(T)\le C T D(T)$. Thus relative entropy is at most $C h^2 z(T)\theta(T)\le C a_0\theta(T)$. If an event has critical probability $p$ and supercritical probability $p'\ge2p$, Bernoulli relative entropy is at least $(1-\log 2)p'/2$, by the same two-outcome calculation as [the lattice comparison, §7](polynomial.md). For survival to $T$, $p\le\theta(T)$, hence $p'\le C\theta(T)$. Letting intervals tend to the whole line gives $\rho(\mu)\le C\theta(T)$ for infinite survival. The subcritical susceptibility satisfies $\chi_{c(1-h)}\gtrsim T D(T)$ by (7) of the entropy comparison with its improved threshold above. By [the field comparison (3)](FIELD-1D.md), $R_c(h^2)\asymp\theta(T)$, so
$$
 \rho(c(1+h))\lesssim R_c(h^2)
 \lesssim h^2\chi_{c(1-h)}. \tag{9}
$$

## Prior comparisons

For comparison [Durrett, Schonmann and Tanaka, *The contact process on a finite set. III*, pp. 1305–1306, (1.12)–(1.14)](https://sites.math.duke.edu/~rtd/reprints/paper50.pdf) discuss several definitions of correlation length and distinguish the subcritical and supercritical spatial rates. Formula (7) here refers to the subcritical lengths defined above, and (8) uses the distinct supercritical length. It uses neither an identification with a supercritical spatial rate nor a numerical estimate of $c$.

Related rigorous results for discrete oriented percolation include [Durrett, Schonmann and Tanaka, *Correlation lengths for oriented percolation* (1989), pp. 965–970](https://sites.math.duke.edu/~rtd/reprints/paper51.pdf) and [Durrett and Tanaka, *Scaling inequalities for oriented percolation* (1989), pp. 985–986, (1.5)–(1.6), (1.15)](https://sites.math.duke.edu/~rtd/reprints/paper52.pdf). For critical hyperscaling and the proposed extension of a planar crossing argument to the contact process, see [Sakai, Theorem 1.1 and Remarks 4–6](https://arxiv.org/pdf/1709.08291v4). For the continuous-time contact process in general dimension see [Sakai, Theorem 4.1 and Corollary 4.2, p. 5](https://eprints.lib.hokudai.ac.jp/repo/huscap/all/57818/JSP_106_201-.pdf). We do not assume the existence of exponents in (1)–(9), except in the explicitly conditional exponent comparison after (5).
