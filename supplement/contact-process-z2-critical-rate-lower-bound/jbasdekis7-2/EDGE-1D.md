# Superdiffusive fluctuations of the critical half-line edge

Consider the nearest-neighbor contact process on $\mathbb Z$ at its critical rate $c$, with unit recoveries. Start from $(-\infty,0]\cap\mathbb Z$ and let $R_t$ be the rightmost occupied site at time $t$. Use the critical width $m(t)$ in [the crossing argument](EXTINCTION-1D.md). There are constants $a,\epsilon>0$ such that for all sufficiently large real $t$,
$$
 \operatorname{Var}(R_t)\ge a t^{1+\epsilon},
 \qquad m(t)\ge a t^{1/2+\epsilon/2}. \tag{1}
$$
This addresses the prediction following (1.9) in [Durrett, Schonmann and Tanaka, *The contact process on a finite set. III*, p. 1305](https://sites.math.duke.edu/~rtd/reprints/paper50.pdf). The second moment divided by $t^{1+\epsilon'}$ tends to infinity for every $0<\epsilon'<\epsilon$.

The proof uses an occupied branch behind the current leader. A short horizontal crossing can make this branch decisive for the location of the terminal right edge, even when the leader stays well ahead throughout the short interval. Different scales can then be tested with mutually orthogonal functions of the diagram.

## 1. Crossing inputs and edge motion

We use (A), (C) of the [population argument](POWER-1D.md), derived from the [crossing](EXTINCTION-1D.md) and [tube](tubes.md) arguments. For all sufficiently large $u$, write $k=m(u)$. With fixed constants $q,\delta>0$, $K>2$,
$$
 \begin{gathered}
 H(2k,u),\ V(k,2u)\ge q,\qquad H(k,2u),\ V(4k,u)\le1-q,\\
 m(Ku)>2m(u),\qquad m(bu)\le C b^{1-\delta}m(u)\quad (b\ge1).
 \tag{2}
 \end{gathered}
$$
Here $H(w,s)$ is the probability of crossing the width-$w$, duration-$s$ space-time rectangle from left to right, with start and end times free. $V(w,s)$ is the probability of a crossing from bottom to top. All paths stay in the indicated rectangle. Reflection and reversal of time and arrows are available. Unless specified, a spatial interval means its lattice sites, and a crossing uses only internal marks.

We record four consequences, for every fixed positive integer $B$, with strictly positive bounds which may depend on $B$. Increase the lower cutoff for $u$ as needed.

* $V(k,Bu)$ is bounded below. Request vertical crossings in successive intervals of length $2u$ starting at multiples of $u$, all in the same width-$k$ strip. Require horizontal crossings in **both** directions during every overlap of length $u$. A horizontal path must meet both vertical ones. If the vertical paths are disjoint, choose the horizontal direction going from the earlier vertical path to the later one. If they intersect, change directly from one to the other. The costs are bounded by (2) and association.
* $H(Bk,u)$ is bounded below. Choose a fixed large integer $n$ and put $s=u/n$, $l=m(s)$. By (2), $nl\ge c_0 n^\delta k$, hence $nl\ge Bk$ for $n$ sufficiently large. In slot $j=0,\ldots,n-1$ of length $s$, require a rightward crossing of $[jl,(j+2)l]$. In each overlap strip $[(j+1)l,(j+2)l]$ require a vertical crossing lasting both neighboring slots. The first horizontal path reaches that vertical crossing before the second horizontal path meets it. Concatenation and association give the assertion.
* The probability of **no** vertical crossing of $[0,Bk]\times[0,u]$ is bounded below for $B\ge4$. Prohibit vertical crossings of each internal width-$4k$ strip with left end on the $k$-mesh, and both horizontal directions across every internal width-$k$ strip on this mesh. A path whose spatial range is at most $3k$ fits in one of the first strips. A larger range forces one of the second crossings. These prohibitions have joint probability bounded below by association and (2).
* The probability of **no** horizontal crossing of $[0,4k]\times[0,Bu]$, in either direction, is bounded below. Prohibit vertical crossings on each aligned duration-$u$ slot, and both horizontal directions across each of the four width-$k$ strips during every pair of consecutive slots, including any single slot if $B=1$. A path of duration at least $2u$ contains a full aligned slot. A shorter path crossing width $4k$ has a piece of duration at most $u$ with displacement at least $2k$, forcing one of the prohibited crossings. Again use (2) and association.

Let $S_u=\sup_{0\le v\le u}R_v$. Its positive tail at $jk$ is bounded by $C e^{-c_1 j}$, since a path from the left half-line to $jk$ must cross alternate disjoint width-$k$ strips by time $u$. Also $\Pr(R_u<-jk)\le C e^{-c_1 j}$ by independent vertical crossing trials in disjoint width-$k$ strips immediately to the left of zero. Thus
$$
 \mathbb E S_u\le Ck,\qquad \operatorname{Var}(R_u)\le C k^2. \tag{3}
$$
For bounded times the edge has finite second moments by recovery-free sites on the left and ordered arrow counts on the right. Filling the half-line through the current edge can only increase future right edges. Therefore $\mathbb E R_t$ is subadditive. It is nonnegative for all $t$, since a negative value iterated over multiples would contradict $(\mathbb E|R_t|)/t\to0$ from (2)–(3) and the two tails.

## 2. An arm near the edge on most time intervals

Fix large $u$ and integer $J\ge8$ even. For $s\ge0$ call the forward arm successful when some path from the occupied set at $s$ lasts through $s+u$ in the interval $R_s+[-Jk,Jk]$. Let its unconditional probability be $f(s)$. Then
$$
 1-f(s)\le \frac{2}{Jk}\mathbb E(R_s-R_{s+u})_+ + C e^{-c_2 J}. \tag{4}
$$
If $R_{s+u}\ge R_s-Jk/2$, trace a path to it. Leaving the interval on the left entails a rightward crossing from $R_s-Jk$ to $R_s-Jk/2$. Leaving on the right entails reaching $R_s+Jk$ from the filled half-line. The two probabilities are bounded by independent-strip estimates conditional on the past. Markov's inequality covers the remaining case.

By filling the half-line and (3), $\mathbb E(R_{s+u}-R_s)_+\le Ck$. Consequently the negative increments in (4) have total expectation at most $CNk+Ck$ over any mesh $s=\alpha,\alpha+u,\ldots,\alpha+(N-1)u$ with $0\le\alpha<u$. Indeed the difference telescopes to $\mathbb E R_\alpha-\mathbb E R_{\alpha+Nu}\le\mathbb E S_u$. Choose $J$ so large that on every such mesh the average of $f$ is at least $9/10$. Fix this even $J$ and an even integer $P>10J+100$ henceforth. All geometric constants are independent of $u,t$.

## 3. A test inside a seven-slot interval

Fix $t\ge14u$, and start a test at deterministic time $s=iu$, $0\le i\le\lfloor t/u\rfloor-7$. At time $s$ write $x=R_s$ and let $A$ be the occupied set. For a terminal integer $z$, trace ancestors of $[z,\infty)$ at time $t$ back to time $s+7u$, calling the resulting set $B_z$ and its left edge $y_z$. Both edge variables are finite almost surely. In this section display space in units of $k$ measured from $x$ and time in units of $u$ measured from $s$. Thus the forward edge starts at coordinate 0 and the backward edge has coordinate $y=(y_z-x)/k$.

The test event $D$ is a rightward horizontal crossing of
$$
 I\times[3,4],\qquad I=[-P/2-1,-P/2].
$$
It uses internal clocks only, and $\Pr(D)\le1-q$ in a fresh rectangle. With the initial history fixed this probability is constant by translation. Call these clocks interior and everything else exterior. All conditions below other than the indicated connecting crossing will be exterior.

Suppose $2J\le y\le2J+1$. Require the following increasing events.

1. There is an arm from $A$ through $[0,1]$ confined to $[-J,J]$, and a backward arm from $B_z$ through $[6,7]$ confined to $[y-J,y+J]$.
2. Both horizontal directions cross $[-P-1,P+1]$ in $[0,1]$. Vertical paths in $[-P-1,-P]$ and $[P,P+1]$ persist throughout $[0,4]$.
3. In reversed time a leftward crossing of $[0,4J+2]$ occurs during $[6,7]$. A vertical path in $[0,1]$ persists throughout $[3,7]$.

Require also the following decreasing events, where a prohibition on horizontal crossings means both directions.

4. Prohibit horizontal crossings of $[P+3,P+7]$ during $[0,4]$ and of $[-5,-1]$ during $[4,7]$.
5. In $[1,3]$ prohibit a vertical crossing of $[-P+1,P-1]$ and horizontal crossings of $[-P+1,-P+5]$ and $[P-5,P-1]$.
6. In $[4,6]$ prohibit a vertical crossing of $[2,P+14]$ and horizontal crossings of $[2,6]$ and $[P+10,P+14]$.
7. In $[3,4]$ prohibit a horizontal crossing of $[P-10,P-6]$.

Call the conjunction of the edge condition and 1–7 the exterior event $E_z$. One additional increasing requirement $G$ is a rightward horizontal crossing of $[-P-1,1]$ during $[3,4]$. This may use interior clocks.

We verify three deterministic implications of $E_z$.

* Throughout $[3,4]$ the forward edge stays in $[P,P+7]$, regardless of the interior clocks. The initial confined path meets the two outgoing horizontal paths, which reach the respective vertical channels. The primary channel $[P,P+1]$ is occupied through time 4. The first prohibition in 4 prevents travel above $P+7$.
* If $G$ occurs there is a path from $A$ to $B_z$. The backup channel $[-P-1,-P]$ is reached from $A$ during $[0,1]$. The terminal channel $[0,1]$ connects backwards from $B_z$ during $[6,7]$. The rightward crossing in $G$ meets those two channels in the required order.
* Every path from $A$ to $B_z$ requires $D$. At time 3, each forward path is at a coordinate at most $-P+5$ or at least $P-5$. Otherwise its segment during $[1,3]$ stayed in the central strip or entered across one of the two prohibited side strips. At time 4 every ancestor of $B_z$ lies in $[-5,6]$ or to the right of $P+10$, by 4 and 6. The latter alternative is unavailable to a connecting path since the forward edge is at most $P+7$. A forward path on the right at time 3 cannot enter $[-5,6]$ by prohibition 7. Any remaining connecting path must cross $I$ rightwards during $[3,4]$.

These statements use the ordering of nearest-neighbor paths, which cannot pass through one another without meeting. The rectangle conditions only concern internal clocks. Apart from time boundaries of zero mark probability, the clocks used by the decreasing conditions are disjoint from those of **all** increasing conditions, including $G$. For example the central prohibitions are separated from the two vertical channels by one spatial unit, and the reverse prohibitions start to the right of the target channel. Conditional on $A,B_z$, if $y$ is in the required range, association within each group and the fixed-aspect bounds of §1 give
$$
 \Pr(E_z\cap G\mid A,B_z)
 \ge c_3\,1_{\{2J\le y\le2J+1\}} p(A)p^*(B_z), \tag{5}
$$
where $p(A),p^*(B_z)$ are the conditional probabilities of the two confined arms in 1 from their starting sets. Here and below the right side is taken to be zero outside the specified range.

## 4. Orthogonal tests

Use finitely many scales $u$ at a time. Form a single deterministic time partition containing every test start and end and the endpoints of all seven slots of each test. For the test beginning at $s$ define
$$
 U_{u,s}=\sum_{[v,w]\subseteq[s+3u,s+4u]}
 1_{\{R_v-x\in[Pk,(P+7)k]\}}
 \left(\mathbb E[1_D\mid\mathcal F_w]-\mathbb E[1_D\mid\mathcal F_v]\right), \tag{6}
$$
summing over consecutive partition points. The filtration $\mathcal F_v$ contains the diagram up to time $v$. After time $s$ the location $x$ is known. During the test slot the conditional expectations in (6) use only the revealed interior clocks and the deterministic rule for $D$ translated by $x$.

The terms in (6) have conditional mean zero at their left endpoints. Orthogonality of martingale differences and the bound on the multipliers give $\mathbb E U_{u,s}^2\le1$. At fixed $u$ the test slots do not overlap. Choose the scales so that consecutive widths grow by a factor greater than two. Whenever a multiplier in (6) is nonzero, the internal spatial strip lies at distances between $(3P/2)k$ and $(3P/2+8)k$ behind $R_v$. Thus two active tests at different scales use disjoint internal clocks in that partition interval. Conditional on $\mathcal F_v$ their increments are independent and centered. This proves pairwise orthogonality of all $U_{u,s}$.

For any terminal integer $z$ let $Y_z=1_{\{R_t\ge z\}}$. We claim
$$
 \mathbb E[Y_z U_{u,s}]\ge q\,\Pr(E_z\cap G). \tag{7}
$$
Condition on the exterior clocks, first fixing the history through $s$ so that the strip is determined. The remaining interior clocks are independent Poisson processes on the test slot. Each difference in (6) is the same conditional-expectation increment using just this interior filtration. Given the exterior and the interior through the left endpoint of a partition interval, the multiplier is fixed. The two conditional expectations of $Y_z$ and $1_D$ after revealing this interval are increasing functions of its marks, ordered by adding arrows and deleting recoveries. Hence their covariance is nonnegative by association. This proves that the conditional expectation of $Y_z U_{u,s}$ given the exterior is nonnegative. On the exterior event $E_z$ all multipliers are one for every interior realization. Then $U_{u,s}=1_D-\Pr(D)$, and $G$ implies $Y_z=1$ while $Y_z=1$ implies $D$. This gives the stronger lower bound $q\Pr(G\mid\text{exterior})$ on $E_z$, proving (7).

Since $R_t=\sum_z(Y_z-1_{\{z\le0\}})$ with absolute sum $|R_t|$, the integrability from (3) and Cauchy–Schwarz justify summing (7). For fixed $A$, translation invariance and independence of the future give
$$
 \sum_z\mathbb E[1_{\{2Jk\le y_z-x\le(2J+1)k\}}\,p^*(B_z)\mid A]
 =(k+1) f(t-s-7u).
$$
Indeed the joint law of $(y_z-z,p^*(B_z))$ does not depend on $z$. Translate its first coordinate under the sum. The remaining mean is $f$ by time reversal and reflection. There is no claim that the realized edges for different $z$ are equally spaced. Equations (5) and (7) now yield
$$
 \mathbb E[R_t U_{u,s}]
 \ge c_4 k f(s)f(t-s-7u). \tag{8}
$$

## 5. Accumulation over scales

For all tests at any fixed $u\le t/14$, the mean of $f(s)f(t-s-7u)$ over $s$ is at least $4/5$ by §2 applied to the two meshes, one of which has starting offset $t-\lfloor t/u\rfloor u$. There are at least $t/(2u)$ tests. By (8), Cauchy and Bessel's inequality for the orthogonal centered variables (6),
$$
 \operatorname{Var}(R_t)\ge c_5 t\sum_{u\le t/14} \frac{m(u)^2}{u}, \tag{9}
$$
where the sum is over any chosen scales above the fixed cutoff with consecutive widths increasing by a factor greater than two.

Choose fixed $L\ge\max\{14,K\}$, $u_j=u_0 L^j$, and $b_j=m(u_j)^2/u_j$. By (2) and monotonicity of $m$, this sequence of times is admissible. Taking $t=u_n$ in (9) and using (3) gives
$$
 b_n\ge c_6\sum_{j=0}^{n-1} b_j.
$$
Hence the partial sums through $n$ are at least $b_0(1+c_6)^n$. Equation (9) for arbitrary large $t$ proves the variance bound in (1) with $\epsilon=\log(1+c_6)/\log L$, decreasing $\epsilon$ if needed. The width bound follows from (3).

Starting the geometric sequence at any sufficiently large $s$ gives the uniform relative bound
$$
 m(t)\ge c_7(t/s)^\alpha m(s),\qquad \alpha=(1+\epsilon)/2>1/2,\qquad t\ge s. \tag{10}
$$
For $t\ge14s$ apply (9) up to the last $sL^j\le t/14$ and use (3). For smaller ratios use monotonicity.

There is a useful subcritical version. Suppose all scales through $S$ satisfy the good-scale conditions in [the moment proof](MOMENTS-1D.md). Then (10) holds uniformly up to $S$, with the width at the rate in use. Indeed (2) holds with uniform constants whenever both scales involved lie in the good range, by the opening section of that proof. Use $u$ above a fixed enlarged cutoff so that the smaller scales involved in the fixed-aspect crossings are also in this range. The only use of nonnegativity of the mean in §2 was to control the endpoint in a telescoping sum. For times at most $S$, the two tails in §1 give $\mathbb E R_{\beta+Nu}\ge -C m(\beta+Nu)\ge-C(N+1)m(u)$ for $0\le\beta<u$, which suffices in (4). No subsequent step uses an infinite-time or critical input. One may decrease $\epsilon$ to cover both versions uniformly.

## 6. Finite intervals

Start the critical process fully occupied in an interval of $N$ sites and suppress exterior arrows. Let $\tau_N$ be its extinction time. For a sufficiently large fixed $C$, $t=C N^{1/\alpha}$ satisfies $4m(t)\ge N$. The probability of survival to $t$ is at most $V(4m(t),t)\le1-q$. Independent fresh time slabs and domination by the full initial interval give
$$
 \Pr(\tau_N>jt)\le (1-q)^j,\qquad \mathbb E\tau_N\le C' N^{1/\alpha}.
$$
In particular the time power $1/\alpha$ is strictly less than two. This proves the strict finite-interval upper improvement sought in the discussion on p. 1305 of Durrett, Schonmann and Tanaka.


For a comparison in both directions, let $s_N$ be the largest sufficiently large dyadic time with $m(s_N)\le N/2$. Then $m(s_N)\asymp N$ by (2), and $m(2s_N)>N/2$. A single vertical crossing at $s_N$ gives $\mathbb E\tau_N\ge q s_N$. The preceding argument at $2s_N$ gives $\mathbb E\tau_N\le C s_N$ and $\Pr(\tau_N>j s_N)\le Ce^{-a_1 j}$ for $j\ge1$. For $s_N/j$ above the lower cutoff, use disjoint vertical trials and (10) to get
$$
 \Pr(\tau_N\le s_N/j)\le C e^{-a_1 j^\alpha}.
$$
In particular $N^{1/(1-\delta)}\lesssim\mathbb E\tau_N\lesssim N^{1/\alpha}$, with both powers strictly between one and two. For every $1<b<1/(1-\delta)$, survival beyond $N^b$ has probability tending to one.

As another consequence, at criticality
$$
 \Pr^{\{0\}}(\text{ever reach }N)\asymp\theta(s_N). \tag{11}
$$
For the upper bound, reaching distance $m(s_N)$ by time $s_N$ has probability at most $C\theta(s_N)$. Indeed intersect the rightward hit with a vertical crossing of the intervening strip, using positive association. The two paths must meet and yield survival to $s_N$. Since $N\ge m(s_N)$, a hit of $N$ by $s_N$ entails the first event. A hit after $s_N$ costs at most the additional $\theta(s_N)$ by survival to that time. The lower bound follows by intersecting survival to $s_N$ with a horizontal crossing of $[-N,N]$ in this time. The latter has probability at least a fixed positive constant by §1. Either the surviving path already reaches distance $N$ or it meets the crossing. In either case some path reaches distance $N$, and reflection symmetry gives at least half that probability of reaching $+N$. This gives a direct comparison for the spatial arm considered in (1.11) of Durrett, Schonmann and Tanaka.
