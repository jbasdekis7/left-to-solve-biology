# Sharp-scale moment estimates and a susceptibility derivative on the line

Use the one-dimensional contact process with unit recovery and rate $\lambda$ per occupied neighbor. Denote its critical value by $c$. For some $\kappa>0$ and all $\lambda<c$ sufficiently close to $c$,
$$
 \chi+\lambda\chi'_\lambda\lesssim \chi^{7/4-\kappa},\qquad
 \chi=\chi_\lambda.
$$
The proof also gives two-sided estimates at a correlation time without logarithmic losses. We use the crossing, tube and population estimates on the line. All constants can be chosen independently of $\lambda$ near $c$. In this note $m(t)$, $H$, $V$, $\theta(t)$, $M(t)$ and $D(t)=m(t)\theta(t)^2$ are always at the rate in use, which may be subcritical.

The comparison $M(t)\asymp m(t)\theta(t)^2$ is closely related to [Sakai, Theorem 1.1 and Remarks 4–6, pp. 3–5](https://arxiv.org/pdf/1709.08291v4), which uses the box-crossing theorem of [Duminil-Copin, Tassion and Teixeira](https://arxiv.org/pdf/1610.10018v1) for one-dimensional discrete oriented percolation. Sakai explicitly discusses a transfer to the contact process. We use the continuous-time argument with uniformity up to the first subcritical scale.

## 1. The first scale with small crossing probabilities

At any rate in $[c/2,c]$ define $m(t)$ by the same crossing comparison as in [the crossing proof](EXTINCTION-1D.md). It tends to infinity uniformly as $t$ increases, since fixed-width horizontal trials work at $c/2$ and fixed-width vertical crossings die out at $c$. On bounded time ranges it is bounded above uniformly. Indeed the ordered-arrow bound for a horizontal crossing of width $17m/20$ in time $t/32$ tends to zero as $m$ increases, while one recovery-free site gives vertical probability at least $e^{-t/64}$.

Fix a sufficiently small $\eta>0$ so that $9\eta+4\eta/(1-\eta)<1/2$, and such that the second critical finite-size test in the crossing proof holds with $2\eta$. Let $t_0$ be a sufficiently large uniform starting scale. Call $t\ge t_0$ bad if, for $L=m(t)$,
$$
 H(L,t)<\eta,\qquad V(3L,t)<\eta .
$$
For $\lambda$ approaching $c$ from below, the infimum of bad scales tends to infinity. For each fixed bounded range, all relevant widths are bounded, and a coupling by the extra arrows gives uniform convergence of both finite-box probabilities to their critical values. The finite-size test at $c$ excludes the two strict bounds with margin $\eta$ for every width.

On any interval $[t_0,S]$ without bad scales, the estimates in the [crossing](EXTINCTION-1D.md), [tube](tubes.md) and [population](POWER-1D.md) proofs apply uniformly. We give details to specify the role of criticality.

* The high-probability finite-size test holds by domination by rate $c$. The low-probability test at the comparison width holds by assumption. These are the only phase inputs in the crossing argument. Thus at each scale in the range we have (A), (B) of the population proof with uniform positive constants.
* The contraction for the expected half-line maximum in the tube proof is uniform, since its first moments at time one are bounded below by the value at rate $c/2$. A forbidden high-probability tube configuration at a lower rate would hold also at $c$ with the same fixed boxes. Comparison with $m$ at the two endpoint scales and independent time trials give (C) of the population proof whenever the endpoint scales are in the range.
* The gluing, two variances and fixed-ratio iteration in the population proof use only these estimates. In that iteration the blocking scale $K^{\lceil\log_2(J+3)\rceil}r$ lies between $r$ and $Nr$ for large fixed $N$. Doubling of survival at $v$ uses crossings at $v/16$. Consequently, after increasing the fixed lower cutoff to $t_1\ge 32t_0$, for all $t_1\le s\le t\le S$ we have
$$
 \begin{aligned}
 &m(s)\le m(t)\le C(t/s)^{1-\delta}m(s),\qquad
 \theta(t/2)\le C\theta(t)\quad(t\ge 2t_1),\\
 &M(t)\ge c_0 D(t),\qquad
 D(s)\le C (s/t)^\varepsilon D(t),\qquad D(t)\ge c_0 t^\varepsilon . \tag{1}
 \end{aligned}
$$
For the comparison of $D$ take fixed $N$ large enough that $D(Nr)\ge2D(r)$ and iterate up to the last $N^j s\le t$. For the remaining bounded ratio use survival doubling and monotonicity of $m$. Set $\varepsilon=\log 2/\log N$, reducing it if necessary. Uniform constants on initial bounded ranges follow from $\theta(v)\ge e^{-v}$. We take $0<\varepsilon,\delta<1$.

For $\lambda<c$ some scale is bad, since otherwise (1) would contradict [subcritical finiteness of $\chi$, Aizenman–Jung, (6) and Theorem 1.2](https://arxiv.org/pdf/math/0603227v2). Choose a bad scale $T$ less than twice the infimum of such scales, and put $S=T/4$. All scales through $S$ are good. Let $l=m(S)$ and $L=m(T)$. Then
$$
 l\le L\le C l. \tag{2}
$$
For the upper bound test the defining comparison at a large fixed integral multiple $C l$ of the mesh width $l$. The horizontal probability at width $17Cl/20$ in time $T/32$ is arbitrarily small for large $C$ by independent crossings of alternate strips of width $l$, since $T/32\le2S$ and $H(l,2S)\le1-q$. The vertical probability at width $Cl$ in time $T/64$ is bounded below by $V(l,2S)\ge q$. This proves (2).

## 2. Tails in distance and time

At a good scale $v\in[t_1,S]$ the probability of reaching either endpoint of $[-m(v),m(v)]$ by time $v$ from zero is at most $C\theta(v)$. For the right endpoint, intersect the event of reaching it with a vertical crossing of $[0,m(v)]\times[0,v]$. A horizontal subpath from zero to $m(v)$, taken after the last visit to zero, meets that crossing. Thus the intersection implies survival to $v$. Association and the lower vertical bound give the assertion, and reflection handles the other side.

Reaching distance $j m(v)$ by time $v$ also requires traversing alternate disjoint strips of width $m(v)$ beyond the initial interval. The first hit of its boundary is determined by clocks internal to that initial interval, and the later required crossings can be chosen spatially disjoint from it. By $H(m(v),2v)\le 1-q$,
$$
 \Pr(\text{reach distance }j m(v)\text{ by }v)\le C\theta(v)e^{-c_1j}\quad(j\ge1). \tag{3}
$$

At times beyond $S$ we use the bad scale. Partition space into strips $[iL,(i+1)L]$, allowing the displayed endpoint overlap. For a full strip $i$ at the beginning of a slab of length $T$, the probability of reaching strip $i+k$ at the **end** is bounded by $3\eta$ for $|k|\le1$ and $\eta^{\lceil(|k|-1)/2\rceil}$ otherwise, by the low-probability strip calculation in the crossing proof. Write $p_k$ for those bounds. Then $\sum_k p_k<1/2$, so $\sum_k e^{b|k|}p_k<1$ for a small fixed $b>0$. For reaching a strip **at any time** in the slab the same sum is finite after changing the central three bounds to one.

Weight every occupied strip $i$ by $e^{b|i|}$. Additivity, independence of slabs and $e^{b|i+k|}\le e^{b|i|}e^{b|k|}$ give contraction of the expected total weight by a fixed factor less than one for each full slab, and a bounded factor for all strips ever visited during the slab. At time $S$ the expected total is at most $C\theta(S)$ by (3), $L\ge l$ and the survival bound on the central strips, decreasing $b$ if necessary. Iterate from $S$ and sum the geometric series of expected visited weights. Together with (2) and (3) this gives
$$
 \theta(t)\le C\theta(S)e^{-c_2t/S}\quad(t\ge S),\qquad
 \Pr(\text{ever reach distance }j l)\le C\theta(S)e^{-c_2j}\quad(j\ge1). \tag{4}
$$
For the last assertion use (3) up to $S$, then the weighted sum from $S$ onward. Distances less than a fixed multiple of $L$ are covered by the same estimate after increasing $C$.

## 3. First and second population moments

Put $v=\min(t,S)$ and $m=m(v)$ for $t\ge 2t_1$. Partition space into disjoint intervals $B_j=[jm,(j+1)m-1]$ and write $N_j=|\xi_t^{\{0\}}\cap B_j|$. For $x\in B_j$ we have
$$
 \Pr(x\in\xi_t^{\{0\}})\le C\theta(v)^2 e^{-c_3(|j|+t/v)}. \tag{5}
$$
Indeed, splitting at time $t/2$ gives an upper bound $\theta(t/2)^2$, which is at most $C\theta(v)^2 e^{-c_4t/v}$ by (1) and (4). For distant $x$ both the forward and the reversed arms must travel distance $\lfloor |x|/3\rfloor$ in disjoint spatial regions. Their first exits are independent and (3) or (4) gives $C\theta(v)^2 e^{-c_4|j|}$. Take the geometric mean of the two bounds. For bounded $|j|$ the time bound alone suffices. Summing (5) yields
$$
 M(t)\le C D(v)e^{-c_3t/v}. \tag{6}
$$
In particular $M(t)\asymp D(t)$ at all good scales before the cutoff. The same argument for $t\le S$ is valid at criticality with arbitrary $S$.

For $x,y\in B_j$, put $k=1+|x-y|\le m$. We claim
$$
 \Pr(x,y\in\xi_t^{\{0\}})\le
 C\theta(v)^3 (m/k)^{1-\varepsilon} e^{-c_5(|j|+t/v)}. \tag{7}
$$
We first obtain two reverse-arm requirements near $x,y$ with joint probability at most
$$
 C\theta(v)^2 (m/k)^{1-\varepsilon}. \tag{8}
$$
If $k$ is larger than a sufficiently large fixed constant, take the largest scale $u$ in the list $v/2,v/4,\ldots$ above $t_1$ with $m(u)\le (k-1)/3$. Such a scale exists by the uniform boundedness of $m$ on $[t_1,2t_1]$. By (1) and the preceding dyadic scale, $m(u)\ge c_6 k$. This holds also for $u=v/2$ since $k\le m(v)$. Each reverse arm must survive for time $u$ in the neighborhood of radius $m(u)$ or exit it by then. Stop at the first boundary hit so the two requirements use disjoint internal clocks. By (3) they have joint probability at most $C\theta(u)^2$. Now
$$
 \frac{\theta(u)^2}{\theta(v)^2}
 =\frac{D(u)}{D(v)}\frac{m}{m(u)}
 \le C(u/v)^\varepsilon(m/k)\le C(m/k)^{1-\varepsilon}.
$$
The last step uses $u/v\le C m(u)/m\le Ck/m$ by (1). If $k$ is bounded, including $x=y$, the right side of (8) is bounded below by a fixed positive constant since $D(v)\ge c_0v^\varepsilon$ and $m\le Cv$. Use an empty requirement in this case.

For the remaining factor in (7) the source must survive to $t/2$, independently of these reverse requirements in the last $u\le t/2$ time units. This gives the needed exponential in $t/v$ by (1) and (4). For large $|j|$ the source must also travel at least $\lfloor |j|m/2\rfloor$ before time $t$. Requiring just this first hit instead of the temporal survival uses clocks spatially disjoint from the reverse requirements. It gives the factor $C\theta(v)e^{-c_7|j|}$ by (3) or (4). Combining by the geometric mean proves (7).

For each $x$, summing $(m/k)^{1-\varepsilon}$ over $y$ in the block costs at most $Cm$, with no logarithm. Thus
$$
 \mathbb E N_j^2\le C m^2\theta(v)^3e^{-c_5(|j|+t/v)}.
$$
The triangle inequality in $L^2$ over the blocks gives
$$
 \|\,|\xi_t^{\{0\}}|\,\|_2
 \le C m\theta(v)^{3/2}e^{-c_8t/v}
 = C D(v)\theta(v)^{-1/2}e^{-c_8t/v}. \tag{9}
$$

## 4. Integration and the derivative

Let $Z=\int_0^\infty |\xi_t^{\{0\}}|\,dt$. Integrating (6), using (1) for the lower bound on $[S/2,S]$, and using (9) with the triangle inequality in $L^2$ yields
$$
 \chi\asymp S D(S),\qquad
 \int_0^\infty tM(t)\,dt\asymp S^2D(S),\qquad
 \mathbb E Z^2\le C\frac{[S D(S)]^2}{\theta(S)}. \tag{10}
$$
Indeed for $t\le S$ use $D(t)\le C D(S)$ and $\theta(t)\ge\theta(S)$ on the relevant range, and for $t>S$ use the exponential factor. A fixed initial interval has bounded second moments by linear pure birth domination. The lower bounds use $D(t)\ge c_9D(S)$ for $S/2\le t\le S$ by bounded doubling of the width.

For an elementary derivative comparison, confine to a finite interval and finite time, and denote the corresponding space-time population by $Z_0$. Write $B$ for the count of successful births during this time and $L(A)$ for the number of directed edges from occupied to vacant sites in the interval. The derivative of the log density of the occupied-set trajectory with respect to $\lambda$ is
$$
 U=B/\lambda-\int L(\xi_s)\,ds.
$$
In a finite interval with bounded rates and a finite horizon this formula and differentiation under expectation follow from the product of jump rates and exponential holding factors, dominated locally in $\lambda$ by a variable with finite exponential moments by Poisson domination of the number of jumps. The compensated birth count has variance equal to the expected compensator. Thus
$$
 \frac{d}{d\lambda}\mathbb E Z_0=\mathbb E[Z_0 U],
 \qquad \mathbb E U^2\le (2/\lambda)\mathbb E Z_0 .
$$
By Cauchy, monotone coupling and (10),
$$
 \frac{d}{d\lambda}\mathbb E Z_0
 \le C\chi^{3/2}\theta(S)^{-1/2}
 \le C\chi^{3/2} S^{(1-\delta-\varepsilon)/4}
 \le C\chi^{3/2+(1-\delta-\varepsilon)/(4(1+\varepsilon))}.
$$
Here $\theta(S)^2=D(S)/m(S)$, $m(S)\lesssim S^{1-\delta}$, $D(S)\gtrsim S^\varepsilon$ and $\chi\gtrsim S^{1+\varepsilon}$. Choose $\delta,\varepsilon$ small enough that $1-\delta-\varepsilon\ge0$. The last exponent is strictly below $7/4$.

To transfer the derivative inequality, integrate on any compact subinterval of the near-critical subcritical range, increase intervals and horizons to infinity and use monotone convergence of the expectations. Divide by the parameter increment and use continuity and differentiability of $\chi$ from [the two-subcritical-rate identity (11)–(12)](differential.md). This proves the announced bound. Integration up to $c$, using $\chi\to\infty$, gives the same strict gain above $4/3$ as the relative entropy proof.
