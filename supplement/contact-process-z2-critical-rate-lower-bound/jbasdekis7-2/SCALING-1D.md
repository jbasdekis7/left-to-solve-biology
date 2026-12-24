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

Here all $m(t),\theta(t),D(t)$ without a rate subscript refer to $c$. In addition to the [crossing](EXTINCTION-1D.md) and [population](POWER-1D.md) bounds we invoke [Durrett, Schonmann and Tanaka, 1989, p. 1305, equation (1.8)](https://sites.math.duke.edu/~rtd/reprints/paper50.pdf) at this single rate, which gives
$$
 \operatorname{Var}_c(R_t)\ge c_4\lfloor t\rfloor\theta(t),
$$
for the right edge at time $t$ starting with the occupied left half-line. On the other hand $\operatorname{Var}_c(R_t)\le C m(t)^2$. The upper tail of $R_t$ follows from alternate independent horizontal crossings as in the population proof. For the lower tail, an interval of length $j m(t)$ immediately to the left of zero contains order $j$ disjoint strips of width $m(t)$. Each has probability at least $q$ of a vertical crossing through time $t$. If any such crossing occurs, $R_t\ge-jm(t)$. Both tails are therefore exponential on the indicated length scale. Now $D(t)=m(t)\theta(t)^2\ge c_5t^\varepsilon$ gives
$$
 m(t)^2\ge c_6 t\sqrt{D(t)/m(t)},\qquad
 m(t)\gtrsim t^{a},\qquad a=(2+\varepsilon)/5>2/5. \tag{6}
$$

Let $T$ be the largest admissible dyadic time of [the entropy comparison](ENTROPY-1D.md). The logarithm in its threshold can be omitted since (6) of the moment proof at criticality yields $X(T)\lesssim T D(T)$. Thus $h^{-2}\lesssim T m(T)\theta(T)$. The transferred crossing lower bounds there, with $t=T$, give $H_\lambda(4m(T/64),T/2),V_\lambda(m(T/64),T)$ bounded below. Apply (1) at width $m(T/64)\asymp m(T)$, time $T/2$. Consequently
$$
 \xi_\parallel\gtrsim T,\qquad \xi_\perp\gtrsim m(T).
$$
Since $\theta(T)\le 1$, $m(T)\lesssim T^{1-\delta}$ and (6) holds, we obtain
$$
 \xi_\parallel\gtrsim h^{-2/(2-\delta)},\qquad
 \xi_\perp\gtrsim h^{-2a/(1+a)}. \tag{7}
$$
The first exponent is strictly above one and the second strictly above $4/7$. Keeping the logarithm in the entropy comparison still gives both strict gains after reducing the exponents slightly.

For comparison [Durrett, Schonmann and Tanaka, *The contact process on a finite set. III*, pp. 1305–1306, (1.12)–(1.14)](https://sites.math.duke.edu/~rtd/reprints/paper50.pdf) discuss several definitions of correlation length and distinguish the subcritical and supercritical spatial rates. Formula (7) here refers to the subcritical lengths defined above. It uses neither an identification with a supercritical spatial rate nor a numerical estimate of $c$.

Related rigorous results for discrete oriented percolation include [Durrett, Schonmann and Tanaka, *Correlation lengths for oriented percolation* (1989), pp. 965–970](https://sites.math.duke.edu/~rtd/reprints/paper51.pdf) and [Durrett and Tanaka, *Scaling inequalities for oriented percolation* (1989), pp. 985–986, (1.5)–(1.6), (1.15)](https://sites.math.duke.edu/~rtd/reprints/paper52.pdf). For critical hyperscaling and the proposed extension of a planar crossing argument to the contact process, see [Sakai, Theorem 1.1 and Remarks 4–6](https://arxiv.org/pdf/1709.08291v4). For the continuous-time contact process in general dimension see [Sakai, Theorem 4.1 and Corollary 4.2, p. 5](https://eprints.lib.hokudai.ac.jp/repo/huscap/all/57818/JSP_106_201-.pdf). We do not assume the existence of exponents in (1)–(7), except in the explicitly conditional exponent comparison after (5).
