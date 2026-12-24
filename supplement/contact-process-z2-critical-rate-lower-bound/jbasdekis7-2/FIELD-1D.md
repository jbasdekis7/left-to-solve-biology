# Cluster volume, all moments and the external field on the line

Use the one-dimensional contact process, conventions and good scales of [the moment proof](MOMENTS-1D.md). We work at $c$ with $S=\infty$ or at a sufficiently close subcritical rate with first bad scale $T=4S$ as there. Put
$$
 N_t=|\xi_t^{\{0\}}|,\qquad Z_t=\int_0^tN_r\,dr,\qquad Z=Z_\infty,\qquad
 n(t)=m(t)\theta(t)=D(t)/\theta(t),\qquad z(t)=t n(t).
$$
All constants below, except those marked by a subscript, are uniform in the rate in this range. On good scales $t$ above a fixed cutoff we prove
$$
 \begin{aligned}
 &\Pr(N_t\ge a n(t)),\ \Pr(Z_t\ge a z(t))\ge a\theta(t),\\
 &\mathbb E[e^{a N_t/n(t)}-1],\
 \mathbb E[e^{a Z_t/z(t)}-1]\le C\theta(t) . \tag{1}
 \end{aligned}
$$
At a subcritical rate the same conclusions hold for $Z$ at scale $z(S)$. In particular for all integers $k\ge1$,
$$
 C^{-k}\theta(S)z(S)^k\le\mathbb E Z^k
 \le C^k k!\,\theta(S)z(S)^k,\qquad
 z(S)\asymp\chi_\lambda/\theta(S). \tag{2}
$$
At $c$ we obtain the critical cluster tail and field law
$$
 \Pr(Z\ge z(t))\asymp \theta(t),\qquad
 R_c(f):=\mathbb E_c[1-e^{-fZ}]\asymp\theta(t)
 \quad\text{when }fz(t)\asymp1. \tag{3}
$$
The constants in a comparison involving $fz(t)$ may depend on fixed upper and strictly positive lower bounds for that product. As in [Aizenman–Jung, Lemma 1.3 and formulas (13)–(14), p. 7](https://arxiv.org/pdf/math/0603227v2), tracing ancestors backwards to independent Poisson marks of intensity $f$ per site and time identifies $R_c(f)$ with the stationary one-site density in the presence of spontaneous occupations. For a finite past this formula follows by conditioning on the ancestor cluster. Critical extinction and bounded convergence give the infinite-past limit, independently of the starting configuration.

## 1. A joint connection bound

First consider the singleton source with $t$ sufficiently large and $t\le S$. Write $v=t$, $m=m(v)$ and $w=m$. We will also use a full interval $I=[0,L]$ as source in the subcritical case, where $L=m(T)\asymp m(S)$, with $t$ sufficiently large and $t\le T$. In this second case put $v=\min(t,S)$, $m=m(v)$, $w=L$. In the first case let $I=\{0\}$. In both cases $m\le w$.

Sort a $k$-tuple of target sites as $x_1\le\cdots\le x_k$. Repetitions are allowed. Let $g_i=1+x_{i+1}-x_i$ for $1\le i<k$, $g_0=g_k=m$ and $d_i=\min(m,g_{i-1},g_i)$. Put $J=\max_i |x_i|/w$ and $\vartheta=\theta(v)$ for the singleton source or $\vartheta=1$ for the full interval. We claim
$$
 \Pr(\{x_1,\ldots,x_k\}\subseteq\xi^I_t)
 \le C^k\vartheta\theta(v)^k e^{-a J}
 \prod_{i=1}^{k-1}\max(1,m/g_i)^{1-\varepsilon}. \tag{4}
$$
Here $\varepsilon>0$ is from (1) of the moment proof.

For each $i$ with $d_i$ greater than a fixed large constant, take the largest scale $u$ among $v/2,v/4,\ldots$ above the lower cutoff with $m(u)\le(d_i-1)/3$. The earlier dyadic scale and (1) of the moment proof give $m(u)\asymp d_i$, also when $u=v/2$. Trace from $x_i$ in reverse until time $u$ or the first hit of the boundary of its radius-$m(u)$ interval. Require either survival to that time or the boundary hit. These events use disjoint spatial intervals and clocks in the last $v/2$ time units. Their individual probabilities are at most
$$
 C\theta(u)\le C\theta(v)(m/d_i)^{(1-\varepsilon)/2}
$$
by (3) and the calculation for (8) in the moment proof. If $d_i$ is bounded, impose no requirement. The same displayed bound holds after increasing $C$, since $\theta(v)^2m^{1-\varepsilon}=D(v)m^{-\varepsilon}$ is bounded below. The product of the $k$ bounds is at most the right side of (4) without $\vartheta e^{-aJ}$, because each gap appears at most twice.

For a singleton the source must also survive to $t-v/2$ at cost at most $C\theta(v)$, independently of the reverse requirements. For a full interval discard this requirement. This proves (4) for bounded $J$.

For $J\ge8$, first consider the event that the singleton source reaches distance $\lfloor Jw/2\rfloor$ by time $t-v/2$. Its probability is at most $C\theta(v)e^{-aJ}$ by (3) of the moment proof. In the full-interval case a path reaching such distance by that time must cross a linear number in $J$, up to a fixed additive constant, of alternate disjoint width-$L$ strips during the time interval $[0,t-v/2]$. Each crossing has probability at most $H(L,T)<\eta$, also for reflected crossings. Hence the probability is at most $Ce^{-aJ}$. These events are independent of the reverse requirements.

In the remaining case, a path to a target at distance $Jw$ must cross the gap from distance $\lfloor Jw/2\rfloor$ to $Jw$ during the last $v/2$ time units. Require crossings in the appropriate direction of alternate disjoint width-$m$ strips in this gap. There are at least $c_0J-C$ of them. Delete every strip touching one of the reverse intervals. This deletes at most $Ck$ strips because each interval has diameter at most $2m$. The remaining events are independent of one another, of the reverse requirements and of the early survival from the source. Each costs at most $H(m,2v)\le1-q$. The total extra factor is at most $C^k e^{-aJ}$, yielding (4).

## 2. Summation and integration

The sum of the right side of (4) over sorted positions is at most $C^k\vartheta[w\theta(v)]^k$. Indeed
$$
 |x_1|+\sum_{i=1}^{k-1}(g_i-1)=|x_1|+x_k-x_1\le3Jw .
$$
So one can sum a factor $e^{-a|x_1|/(3w)}$ over $x_1$ at cost $Cw$ and each gap independently at cost
$$
 \sum_{g\ge1} e^{-a(g-1)/(3w)}\max(1,m/g)^{1-\varepsilon}\le Cw .
$$
The strict gain $\varepsilon>0$ is used at the origin in this sum. Counting permutations gives
$$
 \mathbb E|\xi_t^I|^k\le C^k k!\,\vartheta[w\theta(v)]^k. \tag{5}
$$
On a fixed bounded initial time range the same moment form holds with $\vartheta=\theta(v)=1$ and $w=1$ for a singleton or $w=L$ for the full interval. Dominate by independent linear pure birth processes started from each site, having a uniform geometric tail, and use the triangle inequality in $L^k$.

For the singleton and $r\le t\le S$ in the good range,
$$
 \theta(r)^{1/k}n(r)=D(r)\theta(r)^{-(1-1/k)}
 \le C D(t)\theta(t)^{-(1-1/k)}
 = C\theta(t)^{1/k}n(t).
$$
Thus integrating (5) by the triangle inequality in $L^k$ gives
$\mathbb E Z_t^k\le C^k k!\,\theta(t)z(t)^k$, absorbing bounded initial times using $D(t)\gtrsim1$. Summing the exponential series gives the upper half of (1).

For the lower half, $\mathbb E N_t\gtrsim D(t)$ and $N_t$ vanishes off survival to $t$. For $Y_t=\int_{t/2}^tN_s\,ds$ we have $\mathbb E Y_t\gtrsim tD(t)$ and the support has probability at most $\theta(t/2)\lesssim\theta(t)$. For either variable, discarding its values below a sufficiently small constant times the respective scale $n(t)$ or $z(t)$ costs at most half the mean. Cauchy–Schwarz and the second moment upper bounds give probabilities at least $a\theta(t)$.

For the full interval in one bad-scale slab write $V=\int_0^T|\xi_t^I|\,dt$. From the width and $D$ comparisons in (1) of the moment proof, with $a_0=(1-\delta-\varepsilon)/2<1$,
$$
 \theta(r)/\theta(S)\le C(S/r)^{a_0}
$$
for good $r\le S$. Therefore $\int_0^T\theta(\min(t,S))\,dt\lesssim S\theta(S)$, including bounded initial times since $\theta(S)\gtrsim S^{-a_0}$. Integrating (5) and using $L\asymp m(S)$ shows
$$
 \mathbb E[e^{a V/z(S)}]\le C \tag{6}
$$
for some uniform $a>0$.

## 3. An exponential moment of the full subcritical cluster

Let $K$ count the strips $[iL,(i+1)L]$ occupied at the end of the preceding slab started from one full strip. By the bad-scale bounds in §2 of the moment proof, $\mathbb E K<1/2$ and $\Pr(K\ge j)\le Ce^{-a j}$, since to occupy $j$ strips one must reach an index of absolute value at least $(j-1)/2$. Thus for some fixed small $b>0$ and then for some small $a'>0$,
$$
 \mathbb E[e^{a' V/z(S)+bK}]\le e^b . \tag{7}
$$
Indeed $\mathbb E e^{bK}\le1+b/2+O(b^2)$ uniformly. The extra contribution when inserting $a'$ tends uniformly to zero by (6) and Cauchy–Schwarz.

At each generation replace each touched strip by a fresh independent copy of the full-strip process on the next slab. Their total volume dominates the original volume. For a direct coupling let the copies evolve independently. At each site the union of their configurations has birth rate, when vacant, at least $\lambda$ times the number of occupied neighbors of the original process provided it lies inside the union. Thin the births to give the original process its prescribed rate at such a site. At vacant original sites already occupied in the union give the original process its own birth clocks. When a site occupied in the original process has exactly one copy present, use its recovery in both. When at least two copies are present use a separate recovery clock in the original process. This preserves inclusion and the marginal transition rates. At the next slab boundary filling and duplicating strips preserves inclusion. All populations at finite times and all finite generations are finite almost surely.

By induction on the number of slabs, (7) bounds the expected exponential of $a'$ times the total normalized volume of a tree started from one strip by $e^b$. The induction conditions on the first generation and uses independence of daughter trees only after that generation. Monotone convergence gives the bound for all future slabs.

Start the singleton process up to time $S$ and let $K_0$ count its strips occupied then. The spatial bound (3) of the moment proof, $L\ge m(S)$ and survival to $S$ give
$\Pr(K_0\ge j)\le C\theta(S)e^{-c_1j}$ for $j\ge1$. Consequently
$$
 \mathbb E[e^{a'Z/z(S)}-1]
 \le \mathbb E[e^{a' Z_S/z(S)+bK_0}-1]\le C\theta(S).
$$
For the last inequality choose $b$ small enough at the outset and decrease $a'$ if necessary. Apply (1) and the tail of $K_0$ to the separate exponential increments, and Cauchy–Schwarz to their product using $(e^u-1)^2\le e^{2u}-1$ for $u\ge0$. The lower bound follows from $Z\ge Z_S$. This proves (2).

## 4. Critical tails and response

At criticality $\Pr(Z\ge z(t))\le\theta(t)+\mathbb E Z_t/z(t)\lesssim\theta(t)$. For the lower bound from (1), take a fixed sufficiently large multiple $A t$ of the original time. We have $z(At)/z(t)\ge c_2 A^{1+\varepsilon}$ by the $D$ comparison and monotonicity of survival, while $\theta(At)\gtrsim_A\theta(t)$ by doubling. This gives the first relation of (3). The upper bound for $R_c$ follows from $\theta(t)+f\mathbb E Z_t$, and the lower from (1). Dyadic times suffice to find $t$ with $fz(t)\asymp1$ as $f\downarrow0$, because $z$ tends to infinity and its increases over a doubling are uniformly bounded in ratio.

One can localize the critical lower mass to a finite interval of sizes. By (1) and the spatial tail (3) of the moment proof, for fixed sufficiently large $J$,
$$
 \Pr(Z_t\ge a z(t),\ \xi_t\subseteq[-Jm(t),Jm(t)])\ge c_3\theta(t).
$$
Choose fixed $A$ with $m(At)\ge J m(t)$ using the width growth $m(Kt)>2m(t)$ from the crossing proof. Starting at $t$, the three independent-of-the-past blocking requirements of that proof at scale $At$ kill all paths from this interval by $(1+2A)t$ with probability at least $q^3$. Since $\mathbb E Z_{(1+2A)t}\le C_A \theta(t)z(t)$, Markov's inequality at a large fixed multiple $Bz(t)$ yields
$$
 \Pr(a z(t)\le Z\le B z(t))\ge c_4\theta(t).
$$
In particular every fixed integer $k\ge1$ satisfies
$$
 f^k\mathbb E[Z^k e^{-fZ}]\asymp_k R_c(f).
$$
The upper estimate uses $x^ke^{-x}\le C_k(1-e^{-x})$ and the lower uses this localized mass.

Finally take $0<b_0\le a_0$ with $\theta(t)\lesssim t^{-b_0}$ from [critical blocking](EXTINCTION-1D.md). Since
$$
 \theta(t)\gtrsim \max\{t^{-a_0},t^{1+\varepsilon}/z(t)\},\qquad
 z(t)\lesssim t^{2-\delta-b_0},
$$
(3) implies
$$
 f^{(1-\delta-\varepsilon)/(3-\delta+\varepsilon)}
 \lesssim R_c(f)\lesssim f^{b_0/(2-\delta-b_0)}.
$$
The left exponent is strictly smaller than $1/3$. Thus the usual field exponent, if it exists, is strictly greater than 3. The same bounds hold for $\Pr(Z\ge1/f)$ by the preceding scale argument. More precisely, if $\theta(t)=t^{-\rho+o(1)}$ and $M(t)=t^{\eta+o(1)}$, then $z(t)=t^{1+\eta+\rho+o(1)}$ and
$$
 R_c(f)=f^{\rho/(1+\eta+\rho)+o(1)},\qquad
 \Pr(Z\ge v)=v^{-\rho/(1+\eta+\rho)+o(1)} .
$$

For comparison, the general lower bound is $R_c(f)\gtrsim\sqrt f$ by [Aizenman–Jung, Theorem 1.4, formula (16)](https://arxiv.org/pdf/math/0603227v2). In the sufficiently high-dimensional nearest-neighbor process [Sakai, Theorem 2.1](https://eprints.lib.hokudai.ac.jp/repo/huscap/all/57819/JSP_104_111-.pdf) gives comparison in both directions with $\sqrt f$. The single-dimensional conclusions here use the [planar crossing argument](EXTINCTION-1D.md), the [population estimate](POWER-1D.md) and their uniform extension in [the moment proof](MOMENTS-1D.md).
