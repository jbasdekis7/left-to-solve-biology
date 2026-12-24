# Relative entropy gives a susceptibility exponent above 4/3 on the line

Let $c$ be the critical per-neighbor rate of the nearest-neighbor contact process on $\mathbb Z$ with unit recovery. Write $h=1-\lambda/c$. For some $\kappa>0$,
$$
 \chi_\lambda\gtrsim h^{-4/3-\kappa}\qquad(h\downarrow0).
$$
Here $\chi_\lambda=\int_0^\infty\mathbb E_\lambda^{\{0\}}|\xi_t|\,dt$. We use the critical [population estimate](POWER-1D.md) and the box-crossing proof on the line. The relative entropy of the two rates is charged only while sites are occupied. We compare both crossings from a full interval and survival from a singleton.

## Critical estimates

Write $m(t),\theta(t),M(t),D(t)=m(t)\theta(t)^2$ for the critical quantities in the population proof. We use the following estimates for sufficiently large $t\ge s$,
$$
 \theta(t)\le\theta(s),\quad \theta(2t)\ge c_0\theta(t),\quad
 m(s)\le m(t)\le C(t/s)^{1-\delta}m(s),\quad
 D(t)\ge c_0t^\varepsilon,\quad D(s)\le C D(t). \tag{1}
$$
Here $\delta,\varepsilon>0$. The last inequality follows from Section 6 of the population proof. For $t/s$ large take $N=\lceil t/s\rceil$, use $D(Ns)\ge c_1\log(N)D(s)$ and $D(Ns)\le C D(t)$ by the scale comparison and decreasing survival probability. For bounded ratios use doubling of survival and monotonicity of $m$.

These estimates imply
$$
 \int_0^T\theta(s)\,ds\le C T\theta(T),\qquad
 X(T)=\int_0^T M(s)\,ds\le C T D(T)\log(2T). \tag{2}
$$
For the first, $\theta(s)/\theta(T)\le C(T/s)^{(1-\delta)/2}$ for sufficiently large $s$. The fixed initial interval causes no problem since $T\theta(T)$ tends to infinity by (1). For the second, the probability that zero reaches $(x,s)$ is at most $\theta(s/2)^2\le C\theta(s)^2$ by splitting into two independent survival events in opposite directions. This accounts for $O(m(s)\log(2s))$ central sites. The remaining sum is at most $C m(s)e^{-c_2J}$ beyond distance $Jm(s)$ by the upper bound on $H(m(s),2s)$ and use of alternate disjoint strips. Take $J$ a sufficiently large multiple of $\log(2s)$. We get $M(s)\le C D(s)\log(2s)$ and (1) implies (2). In fact Section 7 of the population proof removes this logarithm. We give the estimate with the logarithm here to keep the entropy argument independent of that refinement.

## Comparing two path laws

On a finite interval with all exterior arrows suppressed, start from any deterministic subset. Denote the laws of the occupied-set trajectory up to time $b$ by $P_c,P_\lambda$ and let $L(A)$ count oriented nearest-neighbor edges from $A$ to a vacant site in the interval. Then
$$
 {\rm KL}(P_c\|P_\lambda)
 = [c\log(c/\lambda)-c+\lambda]\int_0^b\mathbb E_c L(\xi_s)\,ds
 \le C h^2\int_0^b\mathbb E_c|\xi_s|\,ds,\qquad 0<h<1/2. \tag{3}
$$
Indeed every successful birth has likelihood ratio $c/\lambda$ since the number of occupied neighbors is the same in the two path densities. Recoveries contribute ratio one. The holding factors supply $-(c-\lambda)\int L(\xi_s)ds$ to the log likelihood ratio, while the expected count of births is $c\int\mathbb E_c L(\xi_s)ds$. The inequality follows by Taylor's formula and $L(A)\le 2|A|$.

For an event of probabilities $p$ and $p'$ under $P_c$ and $P_\lambda$, respectively, $p'\le p/2$ implies
$$
 {\rm KL}(P_c\|P_\lambda)\ge p\log(p/p')+(1-p)\log((1-p)/(1-p'))
 \ge(\log 2-1/2)p. \tag{4}
$$
The first step follows by Jensen on the event and its complement. For the second use $(1-p)\log((1-p)/(1-p'))\ge p'-p$ and minimize over $p'/p\le1/2$. In particular an entropy cost bounded by a small multiple of $p$ suffices for a multiplicative comparison of the probabilities.

## Uniform lower bounds up to a time scale

Let $T$ be sufficiently large with
$$
 h^2 T\sqrt{m(T) D(T)}\log(2T)\le \eta \tag{5}
$$
for a sufficiently small fixed $\eta>0$. For every $t\in[T,2T]$, put $R=t/2$, $r=R/32$ and $m=m(r)$. We show that
$$
 M_\lambda(t)\ge c_3 D(T). \tag{6}
$$

First, $\theta_\lambda(R)\ge \theta(R)/2$. To see this, approximate survival by survival from the singleton in increasing finite intervals. The entropy cost through time $R\le T$ is bounded uniformly by
$$
 C h^2 X(T)\le C h^2 T D(T)\log(2T)
 \le C\eta\,\theta(T)\le C\eta\,\theta(R)
$$
using $D(T)=m(T)\theta(T)^2$. For sufficiently large approximants the critical probability is at least $\theta(R)/2$. Apply (4), then increase the approximants to the full line using monotone convergence.

Next, a process in any interval with at most $6m+1$ sites starting from any subset has
$$
 \int_0^t\mathbb E_c |\xi_s|\,ds
 \le (6m+1)\int_0^{2T}\theta(s)\,ds
 \le C m(T) T\theta(T)
$$
by reversal from each possible endpoint, (1) and (2). Thus all such trajectory laws have entropy cost at most $C\eta$ by (3) and (5).

We need vertical crossings of width $m$ and height $2R$, and horizontal crossings of width $4m$ and height $R$. Both have probability bounded below by a positive constant at rate $\lambda$. Here are details to ensure that we compare events measurable from the indicated trajectories.

* The vertical event is survival in a strip started full, and at $c$ its probability $V(m,64r)$ is bounded below by increasing the fixed integer $j$ in (2) of the crossing proof, exactly as for (B) in the population proof. The entropy estimate and (4) transfer this bound.
* For the horizontal event consider the interval $[-3m,2m]$ with just $[-3m,-2m]$ occupied initially. At rate $c$ there is a uniformly positive probability to reach the site $2m$ by time $R$. Indeed, require a vertical crossing of the initial subinterval and a rightward crossing of the whole interval, which must meet. The horizontal input $H(5m,32r)\ge q$ follows by one more application of (1) of the crossing proof after (B) of the population proof. More precisely the latter construction gives $H(625m/128,16r)\ge q'$ before rounding down to width $4m$. Apply (1) at $k=3125m/512\ge5m$, a multiple of 10 by the choice of the mesh $20\cdot4^4$. The vertical bound there follows from $V(m,64r)$. The event of reaching $2m$ from the indicated initial interval is measurable from the occupied-set trajectory. Transfer it using (3)–(4). On this event a subpath crosses $[-2m,2m]$ from left to right by time $R$, after its last departure from $-2m$. Reflection handles the other direction.

Using these crossings at rate $\lambda$, repeat the two-wall construction of Section 2 of the population proof. Require a forward arm from zero through time $R$ and a reversed arm from $(y,2R)$ down to time $R$ for $|y|\le m$. Association and the transferred bounds give
$$
 \Pr_\lambda^{\{0\}}(y\in\xi_t)\ge c_4\theta_\lambda(R)^2\ge c_5\theta(T)^2.
$$
Summing over these $y$ and using $m(r)\ge c_6 m(T)$ by (1) gives (6). Thus
$$
 \chi_\lambda\ge c_3 T D(T). \tag{7}
$$

## Eliminating the scale

Take $T$ the largest sufficiently large dyadic time satisfying (5). It exists for all small $h$, tends to infinity, and is finite by (1). At $2T$ the condition fails. By bounded doubling of $m,D$ in (1), this implies
$$
 h^{-2}\le C T\sqrt{m(T)D(T)}\log(2T)
 \le C [T D(T)]^{1/2} T^{1-\delta/2}\log(2T).
$$
Since $T^{1+\varepsilon}\lesssim T D(T)\lesssim\chi_\lambda$, we obtain
$$
 h^{-2}\le C\chi_\lambda^{1/2+(1-\delta/2)/(1+\varepsilon)}\log(2+\chi_\lambda).
$$
The exponent on the right is strictly below $3/2$. Absorb the logarithm into a sufficiently small positive power. This proves the claimed strict gain above $4/3$ without assuming existence of any critical exponent.
