# A positive power for the critical population on the line

Consider the critical nearest-neighbor contact process on $\mathbb Z$, with unit recovery and per-neighbor rate $c$. Put
$$
 \theta(t)=\Pr_c^{\{0\}}(\xi_t\ne\varnothing),\qquad
 M(t)=\mathbb E_c^{\{0\}}|\xi_t|,\qquad X(t)=\int_0^t M(s)\,ds.
$$
We claim that there are constants $a,\varepsilon>0$ such that
$$
 M(t)\ge a t^\varepsilon,\qquad X(t)\ge a t^{1+\varepsilon}\quad(t\ge1).
$$
The proof works with paths between the full bottom and full top of a finite strip. We bound the chance that all such paths at a given time are concentrated in a narrow interval. An upper estimate comes from martingale variance and independent blocking events. A lower estimate comes from resampling spatial columns in a short slab. We then compare at two different scales.

## 1. Scale and path estimates

Write $m(t)$, $H$ and $V$ as in [the crossing proof](EXTINCTION-1D.md). All statements below hold for $t$ sufficiently large. With $m=m(t)$ and a constant $q>0$ independent of $t$, that proof gives
$$
 H(2m,t),\ V(m,2t)\ge q,\qquad
 H(m,2t),\ V(4m,t)\le1-q. \tag{A}
$$
For the vertical lower bound, the proof of (5) there applies (3) at $m$ or $m-M_0$, with $M_0$ the fixed mesh size of that proof. Either width gives the asserted lower bound at $m$ by monotonicity. The same reasoning with (2) of that proof, increasing the fixed integer $j$ as necessary, gives $V(m,8t)\ge q$ after possibly reducing $q$. Applying (1) of that proof at the two widths $5m/2$ and $25m/8$ gives
$$
 H(25m/8,4t)\ge q .
$$
To obtain a crossing of width $4m$ at a fixed multiple of $t$, apply (1) twice more at $125m/32$ and $625m/128$. These are still multiples of 10 since $m$ is a multiple of $20\cdot 4^4$. Thus with $R=16t$, and using the bound $V(m,32t)\ge q$ obtained by the same increase of $j$, we have
$$
 H(4m,R)\ge q,\qquad V(m,2R)\ge q. \tag{B}
$$
We decrease $q$ to accommodate finitely many bounds.

Two relative scale bounds will be useful. For some fixed $K>2$ and $\delta>0$,
$$
 m(Kt)>2m(t),\qquad m(bt)\le C b^{1-\delta}m(t)\quad(b\ge1). \tag{C}
$$
The first follows by independent trials in time as in the crossing proof. For the second recall $w(t)$, the expected maximum up to time $t$ of the right edge from an occupied left half-line, from [the tube proof](tubes.md). One has $q^2m(t)\le w(t)\le C m(t)$. Indeed, a vertical crossing of $[-m,0]\times[0,t]$ meets a rightward crossing of $[-m,m]\times[0,t]$, giving the lower bound by association. Reaching distance $jm$ from the left half-line requires rightward crossings of $j$ strips of width $m$ in time $t$. Taking alternate strips gives a bound $(1-q)^{\lceil j/2\rceil}$ by (A) and independence in disjoint intervals. Summing gives the upper estimate. Now iterate the constant-factor contraction (B) of the tube proof, starting at any $t$, and use monotonicity of $w$ to interpolate. This proves (C). The scale $m(t)$ is nondecreasing by its definition.

Finally, there is a decreasing event supported in $[-2m,2m]\times[0,2t]$ of probability at least $q^3$ that kills **every** path from $[-m,m]$ by time $2t$. Prohibit both outward crossings of the two side strips of width $m$ during $[0,2t]$ and the vertical crossing of the full strip during $[t,2t]$. This uses (A) and association. Here and below the order increases with arrows and with the removal of recovery marks.

## 2. Gluing a finite interval to a singleton

For $m=m(r)$ and $R=16r$, require vertical crossings of the two strips $[-2m,-m]$ and $[m,2m]$ between times $0$ and $2R$. Call these two paths walls. Also require horizontal crossings in both directions of $[-2m,2m]$ during $[0,R]$ and a rightward crossing during $[R,2R]$. Their joint probability is at least a positive constant by (B) and association.

Suppose the origin survives to time $R$. There is then a path from it until time $R$ staying between the walls. If an initial choice meets either wall, follow that wall from the first contact. The rightward crossing in the first time interval meets this path and subsequently the right wall, so the origin can reach that wall by $R$. By reflection it can likewise reach the left wall by $R$. These assertions follow by the order of nearest-neighbor paths, and continue to hold if the meetings coincide. In particular
$$
 \theta(2R)\ge c_0\theta(R)
$$
by association, with a uniform $c_0>0$. This doubling inequality holds at all sufficiently large real $R$.

Consider now any path starting in $[-m,m]$ at time $R$ and surviving at least until $2R$. If it meets either wall in this interval, the origin reaches it. If it stays between them then the rightward crossing in this interval joins it to the left wall in the required order. Thus for $u\ge R$, association gives
$$
 \theta(u+R)\ge c_0\theta(R)\Pr_c^{[-m,m]}(\xi_u\ne\varnothing). \tag{D}
$$
One can also use any path ending at $(y,2R)$ with $|y|\le m$ and extending backward to $R$. Either it meets a wall, or it remains between the walls and is joined by the same horizontal crossing. Association and reversal give
$$
 \Pr_c^{\{0\}}(y\in\xi_{2R})\ge c_0\theta(R)^2.
$$
Writing $D(t)=m(t)\theta(t)^2$, summing over $y$ and using (C) yields
$$
 M(t)\ge c_1 D(t) \tag{E}
$$
for every sufficiently large $t$, by taking $t=2R$.

## 3. A strip and its narrow cuts

Fix a sufficiently large $r$ and let $T=Nr$ for a large integer $N\ge 48$. Use a Harris diagram confined to $I=[0,m(T)]\cap\mathbb Z$ over $[0,T]$, with both the bottom and top fully occupied. Write $A_s$ for the descendants of the bottom and $B_s$ for the ancestors of the top. Thus $Z_s=A_s\cap B_s$ consists of all possible positions of paths crossing the diagram at time $s$. Write $Y$ for the indicator that the diagram has a crossing, with $a=\mathbb E Y\ge q$ by (A).

Divide $I$ into intervals $I_i=[im,(i+1)m-1]\cap I$, $m=m(r)$, retaining the nonempty ones. Their number satisfies
$$
 W\le C N^{1-\delta} \tag{F}
$$
by (C). Let $K_s$ be the number of these blocks meeting $Z_s$. For $T/3\le s\le 2T/3$, independence of past and future gives
$$
 \mathbb E K_s\le C W\,\frac{\theta(T)^2}{\theta(r)^2}
             \le C'\frac{D(T)}{D(r)}. \tag{G}
$$
In fact the probability that the bottom reaches a given block is at most the unrestricted survival probability from that block through time $s$, by reversal. Use (D), monotonicity and the fixed number of doublings comparing $\theta(16r)$ to $\theta(r)$ and $\theta(T/3)$ to $\theta(T)$. The same bound holds independently for the top. For the last inequality use $W\le 3m(T)/m(r)$.

Choose $J=\lceil C_*\log N\rceil$ for a sufficiently large fixed constant $C_*$. Let
$$
 G_i=\{x\in I: |x-im|\le (J+3)m\},\qquad
 U_{s,i}=\Pr(\varnothing\ne Z_s\subseteq G_i).
$$
The next two estimates compare $\sum_i U_{s,i}$ to $\mathbb E K_s$ and to the total variance of $Y$.

## 4. Lower bound by resampling columns

Condition on $A=A_s$ and $B=B_{s+2r}$ for $T/3\le s\le 2T/3$. Write $G$ for the conditional probability of a path from $A$ to $B$ through this slab of duration $2r$. Write $q_i$ for that probability when the starting set is restricted to $A\cap I_i$. The killing event below (C) gives $q_i\le1-q^3$ uniformly, by enlarging to the unrestricted diagram if necessary. The block failure events are positively associated, so
$$
 1-G\ge\prod_i(1-q_i)\ge\exp(-C\sum_i q_i).
$$
Here $\log(1-x)\ge x\log(q^3)/(1-q^3)$ on the indicated range. Since $\mathbb E G=a$ and $\mathbb E\sum_i q_i=\mathbb E K_s$, Jensen's inequality with weight $G/a$ gives
$$
 \mathbb E[G(1-G)]\ge a\exp(-C\mathbb E K_s/a). \tag{H}
$$

Group the slab clocks into independent columns indexed by $i$, assigning recovery marks at sites of $I_i$ and arrows whose tails are there to column $i$. Let $Y^{(i)}$ use an independent replacement of this column alone. Conditional variance tensorization gives
$$
 \mathbb E[G(1-G)]\le\tfrac12\sum_i\mathbb E (Y-Y^{(i)})^2
                   =\sum_i\Pr(Y=1,Y^{(i)}=0).
$$
The inequality follows by revealing columns in order, summing variances of the martingale increments and applying conditional Jensen to each independent replacement. The equality uses exchangeability.

If $Y=1$ and $Y^{(i)}=0$, every successful path in the original slab must visit $I_i$ or a neighboring site. Otherwise it would survive the replacement. Let $E$ be the event that every path in the slab has spatial range at most $Jm$, including paths defined on shorter intervals. If this fails, a path must have crossed at least $J-1$ consecutive full blocks in one direction during the slab. Alternate full strips of width $m$ have disjoint clocks, so by (A) and a union bound
$$
 \Pr(E^c)\le C W e^{-c_2 J}.
$$
On $E$, destruction by resampling column $i$ implies that every successful path at time $s$ lies in $G_i$. Thus
$$
 \sum_i U_{s,i}\ge a\exp(-C\mathbb E K_s/a)-C W^2e^{-c_2J}. \tag{I}
$$
The error can be made at most $N^{-2}$ by increasing $C_*$. This argument bounds the sum directly and needs no further factor for the number of pivotal columns.

## 5. Upper bound by blocking and martingale variance

Let $\ell$ be the least integer with $2^\ell\ge J+3$, put $r'=K^\ell r$ with $K$ from (C), and let $m'=m(r')$. Then $m'\ge(J+3)m$ and
$$
 r'/r,\ m'/m\le C(\log N)^{C_3}
$$
for a fixed $C_3$, by (C). Take times $s$ in $[T/3,2T/3]$ spaced $2r'$ apart with disjoint forward slabs $[s,s+2r']$ in $[0,T]$. There are $k\ge c_3 N/(\log N)^{C_3}$ such times for sufficiently large $N$.

Write $Y_s=\mathbb E[Y\mid\mathcal F_s]$ for the martingale revealing the diagram chronologically. We may add independent clocks on the rest of the line. For fixed $s,i$ let $E_i$ be the decreasing blocking event below (C), translated to center $im$ and scale $r'$ in the forward slab. Its probability is at least $q^3$, and it kills paths from all of $G_i$ by time $s+2r'$. The supports are in strips $[im-2m',im+2m']$. Color the indices by residue modulo $d_0=2+\lceil 4m'/m\rceil$. Within each color these events are independent conditionally on $\mathcal F_s$.

For a fixed starting set $A_s$, let $u_i$ denote the conditional probability of $\varnothing\ne Z_s\subseteq G_i$ given $\mathcal F_s$. This is exactly the difference between the probabilities of reaching the top from $A_s$ and from $A_s\setminus G_i$, by additivity. On $E_i$ the two descendant sets agree at $s+2r'$. The probability of subsequently reaching the top is increasing in the set at that time. Applying association between this increasing function of the slab from $A_s\setminus G_i$ and the decreasing event $E_i$ gives
$$
 \mathbb E[Y_{s+2r'}\mid\mathcal F_s,E_i]\le Y_s-u_i.
$$
Use the centered, variance-normalized indicators of $E_i$ in one color as an orthonormal family under the conditional law. The absolute projection of $Y_{s+2r'}-Y_s$ onto each such indicator is at least $\sqrt{q^3}\,u_i$, since the probability of $E_i$ is at least $q^3$. If a blocking event has probability one, $u_i=0$ and the term can be omitted. Bessel's inequality, summation over colors and Jensen give
$$
 \sum_i U_{s,i}^2\le C d_0\,\mathbb E(Y_{s+2r'}-Y_s)^2.
$$
The increments over disjoint slabs are orthogonal. Consequently
$$
 \frac1k\sum_s\sum_i U_{s,i}
 \le C\sqrt{W d_0/k}
 \le C N^{-\delta/2}(\log N)^{C_4}. \tag{J}
$$
This uses (F) and the deterministic upper bounds on $d_0$ and $r'/r$.

## 6. Iteration

By (G) and (I), the left side of (J) is at least
$$
 q\exp\left(-C_5\frac{D(T)}{D(r)}\right)-N^{-2}.
$$
Thus $D(Nr)\ge c_4\log(N)D(r)$ uniformly in large $r$ for all sufficiently large integers $N$. Choose one such $N$ with $c_4\log N\ge2$ and iterate. The function $D$ has a strictly positive lower bound on the initial compact interval $[r_0,Nr_0]$ by $m\ge1$ and $\theta(u)\ge e^{-u}$. Hence $D(t)\ge c_5 t^{\log 2/\log N}$ for every sufficiently large real $t$. Now (E) and integration prove the claim, adjusting constants on bounded intervals.

## 7. Consequences and a matching estimate in terms of the crossing scale

From (C) and the bound on $D$ we have
$$
 \theta(t)\ge c_6 t^{-(1-\delta-\varepsilon)/2}.
$$
The [upper survival bound](EXTINCTION-1D.md) supplies the reverse inequality $\theta(t)\le C t^{-\beta}$ for some $\beta>0$. If $\rho(c+v)$ denotes the probability of survival forever at rate $c+v$, then $\rho(c+v)\le C v^{\min(\beta,1)/3}$ for $0<v<1$. Indeed take $t=v^{-1/3}$. Up to time $t$ the critical process from zero stays in $[-Kt,Kt]$ with failure probability at most $Ce^{-t}$ for a sufficiently large fixed $K$, by the ordered-arrow estimate in the tube proof. The probability of any additional arrow from this region before $t$ is at most $Cvt^2$. If neither type of failure occurs the two processes agree up to $t$.

In fact $M(t)\asymp D(t)$. To see the upper bound, the two halves of a path from zero to $(x,t)$ imply independent forward and reversed survival for time $t/2$, so the probability is at most $C\theta(t)^2$. This suffices for $|x|\le4m$ with $m=m(t)$. For $x>4m$, let $P$ be the event that a path from zero first exits the interior of $[-m,m]$ through either endpoint by time $t$. Its probability is at most $C\theta(t)$. Indeed either directional hitting event, with no restriction on the opposite exit, combined with a vertical crossing of the intervening strip of width $m$ over $[0,t]$ implies survival until $t$. Use (A), positive association and a union bound over the two directions. The event $P$ itself depends only on marks in the specified interval. Use the analogous reversed event about $x$. These events are independent and both are necessary. In the space between the two intervals a connecting path must also traverse a family of at least $x/(2m)-3$ disjoint strips of width $m$ strictly between the two intervals. For example take every other strip starting at $2m$, stopping strictly before $x-m$. The required horizontal events are independent of each other and of the two endpoint events. Thus
$$
 \Pr_c^{\{0\}}(x\in\xi_t)\le C\theta(t)^2(1-q)^{x/(2m)-3}.
$$
Reflection covers negative $x$. Summing gives the upper estimate. The same wall argument shows $\Pr_c^{\{0\}}(\text{ever hit } |x|=m(t))\le C\theta(t)$ since a later hit requires survival to $t$. Conversely the horizontal and vertical requirements in Section 2 at scale $r=t$ force a hit on survival through $16t$, with probability at least $c_0\theta(16t)\ge c_7\theta(t)$ by association and doubling.
