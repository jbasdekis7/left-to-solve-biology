# Polynomial approximations by exponential weights in a lattice direction

Use the square-lattice contact process with unit recovery and rate $\lambda$ per ordered nearest-neighbor edge. Write $c$ for its global survival threshold and $\pi_\lambda(R)$ for the probability from zero of ever reaching the boundary of $Q_R=[-R,R]^2\cap\mathbb Z^2$. We use the elementary bounds $1/4\le c\le1$, for example by branching domination and [the two-particle upper bound](upper/README.md).

Take $1<z\le2$, write $\theta=\log z$ and define
$$
 w(x)=z^{x_1},\qquad S(A)=\sum_{x\in A}w(x),\qquad
 M_\lambda^\theta(t)=\mathbb E_\lambda^{\{0\}} S(\xi_t),\qquad
 a_\theta=\sup\{\lambda:\textstyle\int_0^\infty M_\lambda^\theta(t)\,dt<\infty\}.
$$
We prove $0<a_\theta<c$, with $a_\theta\uparrow c$ as $\theta\downarrow0$. The parameter $a_\theta$ is a directional moment threshold.

Here is a polynomial of degree at most $n$ determining a lower approximation to $a_\theta$. Start at $A_0=\{0\}$. At each step from a nonempty set choose a uniformly random occupied site. With probability $1/(1+4\lambda)$ delete it. With probability $\lambda/(1+4\lambda)$ for each of the four directions add its neighbor in that direction, counting the step even when the neighbor is already occupied. The empty set stays empty. Define
$$
 b_n(z)=\min\{\lambda>0:\ (1+4\lambda)^n(\mathbb E_\lambda S(A_n)-1)=0\},\qquad n\ge1. \tag{1}
$$
For rational $z$ the coefficients are rational. The minimum exists, with no need for a monotonicity assumption on this polynomial in $\lambda$. With $r=\lfloor n^{1/3}\rfloor\ge32$,
$$
 0\le a_\theta-b_n(z)
 \le\frac{64\log(2(n+1))}{(z-1)r}. \tag{2}
$$
For fixed $z$ the estimate improves to $O_z(1/n)$ by a weighted second moment argument in Sections 5–6.

There is an explicit passage to $c$. Put $M=27\cdot2^{75}$ as in [the four-arc proof](QUARTERS.md). For every integer $R\ge1$,
$$
 0\le\log(c/a_\theta)\le
 16(R+1)^{-1/M}\big(\theta R+\log(4(2R+1)^2)\big). \tag{3}
$$
In particular choose $z=1+1/R$ and $n=R^6$ in (1)–(3) for $R\ge6$. Each such $b_n(z)$ is a lower bound on $c$ and the upper bound is obtained by adding the right side of (2) and multiplying by the exponential of the right side of (3). The first error is $O((\log R)/R)$, the second $O((\log R)R^{-1/M})$ in the limit. The latter bound is much too slow for numerical use. The fixed-direction estimate (2) is independent of critical decay.

## 1. A harmonic function with a shift identity

The weighted mean is submultiplicative, by additivity and $w(x+y)=w(x)w(y)$. It is continuous in the rate for each fixed time by coupling on a common diagram, with integrable domination by weighted path counting at the largest rate. Branching domination gives
$$
 M_\lambda^\theta(t)\le \exp\big((\lambda(2+z+z^{-1})-1)t\big).
$$
Thus $a_\theta>0$. By reflection symmetry $M^\theta_\lambda(t)$ is the same as the mean with weight $\cosh(\theta x_1)$, so $a_\theta\le c$ and $a_\theta$ is nonincreasing in $\theta$. Finite integral is equivalent to $M^\theta_\lambda(t)<1$ for some $t$. By continuity and monotone convergence the integral diverges as $\lambda\uparrow a_\theta$.

For $\mu<a_\theta$ normalize the weighted integrals from general finite sets by the one from zero. A subsequential diagonal limit as $\mu\uparrow a_\theta$ gives a function $h$ with
$$
 h(\varnothing)=0,\qquad h(\{x\})=w(x),\qquad
 h(A+x)=w(x)h(A),\qquad G_{a_\theta}h=0.
$$
Indeed first-step decomposition gives generator $-S(A)$ before normalization and each state has finitely many transitions. Additivity gives monotonicity and diminishing increments, since an added site contributes just the weight of its descendants missed from the original set. In particular $\max_{x\in A} w(x)\le h(A)\le S(A)$ for nonempty $A$.

Define
$$
 B(A)=\sum_{x\in A}\sum_{y\sim x}(h(A\cup\{y\})-h(A)).
$$
The terms for $y=x+e_1$ alone dominate the gain from adjoining $A+e_1$ to $A$ by diminishing increments. Consequently
$$
 B(A)\ge (z-1)h(A),\qquad G_\lambda h(A)=(\lambda-a_\theta)B(A). \tag{4}
$$
At any fixed rate the martingale formulas at bounded stopping times are justified by localization. For instance the maximum number of arrows on a path from zero up to time $t$ has factorial tail by counting ordered arrow walks. Thus the supremum of the weighted population up to $t$ has finite moments, even after multiplication by powers of the population.

## 2. Directional and ordinary exit probabilities

At rate $a_\theta$ stop $h$ at extinction or the first visit to $\partial Q_R$. This occurs almost surely, since there is a uniform positive chance of absorption in bounded time from any state in the finite interior. Until this stop $h$ is bounded by $(2R+1)^2 z^R$. Its mean at the stop is one. At an exit on the positive first face it is at least $z^R$. Rotating the weight for the other faces gives
$$
 \frac{z^{-R}}{(2R+1)^2}\le\pi_{a_\theta}(R)\le4z^{-R}. \tag{5}
$$
For $\theta=0$ use [the normalized susceptibility at $c$](EXACT.md) to get $\pi_c(R)\ge(2R+1)^{-2}$. Comparing these bounds at large $R$ proves strict decrease of $a_\theta$ for $0\le\theta\le\log2$, with $a_0=c$. To see continuity at zero qualitatively, fix any $\lambda<c$ and a time when the ordinary mean population is less than one. By weighted path domination this remains true at all sufficiently small $\theta$. Then $\lambda<a_\theta$.

## 3. Finite-degree approximations

At $\lambda=a_\theta$ the function $h$ is harmonic for the occupied-site update as well, since the conditional drift is the generator divided by $(1+4\lambda)|A|$ at nonempty states. Therefore $\mathbb E S(A_n)\ge1$. At $\lambda=0$ it is zero. This proves existence of (1) and $b_n(z)\le a_\theta$. The degree bound follows by multiplying each transition probability by $1+4\lambda$. For each fixed $n$ the state space is finite.

At rate $\lambda\le a_\theta$ put $\delta=(a_\theta-\lambda)(z-1)$. By (4) the process $e^{\delta t}h(\xi_t)$ is a nonnegative supermartingale. Realize the updates as chronological recovery and arrow rings from occupied sources, including blocked arrows. Let $T_n$ denote the time of the $n$th such ring, setting $T_n=\infty$ if fewer occur. Stopping and Fatou give
$$
 \mathbb E[e^{\delta T_n}h(A_n);\,T_n<\infty]\le1.
$$
Since $|A_n|\le n+1$, the contribution to $\mathbb E S(A_n)$ from $T_n\ge t$ is at most $(n+1)e^{-\delta t}$.

Take $t=r/64$ with $r=\lfloor n^{1/3}\rfloor\ge32$. Let $L$ be the maximum length of an ordered arrow walk from zero by $t$, ignoring recoveries. It satisfies $\Pr(L\ge l)\le(4t)^l/l!$ since $\lambda\le1$. On $T_n<t$ we have $S(A_n)\le(n+1)e^L$. The contribution from $L\ge r$ is at most
$$
 (n+1)\sum_{l\ge r}e^l(4t)^l/l!\le 2(n+1)2^{-r}
$$
by $e^2/16<1/2$. On $L<r$, the rings come from the sites of $Q_{r-1}$. Their total, including all rings from inactive sources, is Poisson of mean at most $5(2r-1)^2t\le 5n/16$ before imposing the event $L<r$. The probability this count is at least $n$ is at most $e^{-n/4}$ by its exponential moment at $\log 2$. The resulting contribution is at most $(n+1)e^{r-n/4}$. The two early contributions sum to less than $1/2$, using $n+1\le(r+1)^3$. Apply the bounds at $\lambda=b_n(z)$ to obtain (2).

There is also a direct rational exit construction. Put $V=(2R+1)^2$ and let $x_R(z)$ solve $\pi_\lambda(R)=z^{-R}/V$ using [the finite absorbing system](EXACT.md). For $R\ge16$,
$$
 0\le a_\theta-x_R(z)\le\frac{64\log(8V)}{(z-1)R}. \tag{6}
$$
Indeed (5) gives the first inequality. At rate $\lambda=x_R(z)$, stop the same supermartingale on extinction or the boundary. The probability of exiting before $t=R/64$ is at most $(4t)^R/R!\le 4^{-R}$. By summing over the four oriented weights, the probability of exiting later is at most $4z^{-R}e^{-\delta t}$. Since $V(z/4)^R\le1/2$, the defining equality implies (6).

## 4. A spatial revealment inequality

For $0<\lambda\le c$ write $s=\frac12\log(c/\lambda)$, and let
$$
 F(R+1)^2=\frac{1}{R+1}\sum_{k=0}^R\pi_c(k)^2,\qquad \pi_c(0)=1.
$$
We claim
$$
 \pi_\lambda(R)\le4\exp\left(-\frac{\log(c/\lambda)}{8F(R+1)}\right). \tag{7}
$$
Use the clocks inside $Q_R$ through a fixed finite horizon $T$. For $0\le v\le s$ take arrow rate $\lambda e^v$ and recovery rate $e^{-v}$. The time-rescaled rate is at most $c$. Write $f(v)$ for the chance of reaching the boundary from zero by $T$.

Use independent presence bits on equal small time slices, applying each present clock once in a fixed order within its slice. The probability of any slice with multiple clock rings goes to zero uniformly in $v$. For the resulting probability $f_N$ on $N$ slices, the decision-tree argument in [Section 2 of the time revealment proof](KINETIC-RATE.md) gives
$$
 f_N(v)(1-f_N(v))\le(\max_i\delta_i) f_N'(v),
$$
where $\delta_i$ is the probability of querying bit $i$. Here we keep the factor two on the left in the resampling inequality proved there. The independent original and final hybrid outputs disagree with probability $2f_N(1-f_N)$, while the resampling influence of a bit is $2p_i(1-p_i)$ times its pivotal probability, and $p_i(1-p_i)\le |p_i'|$.

Choose $k$ uniformly in $\{0,\ldots,R\}$. At **all** stages of the ordered diagram, including individual clock stages, use every vertex of maximum norm $k$ as an intermediate point. Explore backwards from all these points to time zero, and forwards from all of them to the end. In the backward exploration query a recovery only at a currently marked site and an arrow only into a marked site. The forward rule uses the sources of arrows. Start a new mark at each intermediate point and carry sets of names of such points, merging on an arrow and deleting on recovery. A point which is both reachable from zero and can reach the outer boundary witnesses the event. Conversely, every successful path meets such a point by the nearest-neighbor property. Bits already queried are reused.

For an arrow $x\to y$, a backward query requires a path from $y$ to the layer, a forward query a path from the layer to $x$. The same rule with $x=y$ applies to a recovery. By reversal for the second path, time rescaling and the triangle inequality, these probabilities are bounded respectively by
$$
 \pi_c\big(|\|y\|_\infty-k|\big),\qquad
 \pi_c\big(|\|x\|_\infty-k|\big)
$$
up to a uniform $o(1)$ for the finite box and horizon. Indeed, apart from slices with multiple rings, the discrete stages represent the same paths as the clocks. Using the adjacent slice endpoint for the queried stage can cost at most the probability of any ring on that slice. Averaging in $k$ and applying Cauchy–Schwarz gives $\max_i\delta_i\le4F(R+1)+o(1)$.

Integrate the log-odds derivative and take $N\to\infty$, then $T\to\infty$. Both time-rescaled horizons tend to infinity. The odds at $c$ are at most $4c\le4$ since the initial recovery may precede every outgoing arrow. This proves (7). Now use the lower bound in (5) at $a_\theta$. The contraction in [the four-arc proof](QUARTERS.md) yields $F(m)\le 2m^{-1/M}$ by iteration and monotonicity. This gives (3).

## 5. A weighted operator estimate

Write $a=a_\theta$, $A_\theta=2^{57}\theta^{-8}$. We prove
$$
 S(B)/A_\theta\le h(B)\le S(B),\qquad
 \sup_t M_a^\theta(t)\le A_\theta . \tag{8}
$$
This is a weighted form of the [connection operator estimate](networks/OPERATOR.md). We give the proof to specify the constants. First, with $I_\theta=\int_0^\infty (M_a^{\theta/2}(t))^2\,dt$ and $\chi_a=\int_0^\infty M_a^0(t)\,dt$, we have
$$
 I_\theta\le 2^{54}\theta^{-8},\qquad \chi_a\le 2^{43}\theta^{-6}. \tag{9}
$$
Both integrals are finite already by $a<a_{\theta/2}<c$ and submultiplication. For the quantitative estimates let $p(t)$ denote survival until $t$ at rate $a$. The translation argument of [Section 6](polynomial.md), valid at any positive rate, gives for every integer $l\ge1$
$$
 p(t)\le4\pi_a(l)+\frac{648}{a}\frac{l^4}{t}p(t/4)^2
 \le16e^{-\theta l}+2916\frac{l^4}{t}p(t/4)^2 .
$$
Here $(2l+1)^2\le9l^2$ and $a\ge1/(2+z+z^{-1})\ge2/9$ were used. Put $u=t\theta^4/2^{32}$. For $u\ge1$ take $l=\lceil24u^{1/16}/\theta\rceil\le25u^{1/16}/\theta$. Since $24x-36\log x\ge(24-36/e)x>\log32$ for $x\ge1$, we get
$$
 p(t)\le\tfrac12 u^{-9/4}+\tfrac12 u^{-3/4}p(t/4)^2 .
$$
It follows first that $p(t)\le u^{-3/4}$ for all $u>0$, and then that $p(t)\le5u^{-9/4}$. Consequently $\int_0^\infty p(t)^{1/2}\,dt\le19\cdot 2^{32}\theta^{-4}$.

The probability of occupying $x$ at time $t$ is at most $\min(p(t),4e^{-\theta\|x\|_\infty})$. Using powers $1/4,3/4$ of the two bounds respectively gives
$$
 M_a^{\theta/2}(t)\le 385\theta^{-2}p(t)^{1/4}.
$$
Indeed the number of sites in the $l$th shell is $8l$ for $l>0$ and $\sum_{l\ge1}l e^{-v l}\le v^{-2}$. Using powers $1/2,1/2$ instead gives $M_a^0(t)\le65\theta^{-2}p(t)^{1/2}$. This proves (9).

Fix $\mu<a$ and write $P_t(x,y)$ for the probability at this rate of occupation at $y$ from $x$. The norm of $P_t$ on $\ell^2(w)$ is at most $M_\mu^{\theta/2}(t)$ by the row and column sums of its conjugate $w^{1/2}P_t w^{-1/2}$. This uses reflection symmetry. For a finite nonempty set $B$ let $Z_x(t)=|\xi_t^{\{x\}}\cap B|$. The conditional prediction martingale for $Z_x(t)$ has jumps bounded by $(P_{t-s}1_B)(y)$ when the state changes at $y$ at time $s$. The expected squared value is bounded by its squared initial prediction plus the expected integrated rate of squared jumps. Sum over $x$ with weights $w(x)$. The weighted sum of probabilities of occupancy of a fixed site $y$ at time $s$ is $w(y)M_\mu^\theta(s)$ by symmetry, and $\sum_{v\sim y}w(v)=(2+z+z^{-1})w(y)$. Thus
$$
 \sum_x w(x)\mathbb E Z_x(t)^2
 \le \|P_t1_B\|_{\ell^2(w)}^2+
 8\int_0^t M_\mu^\theta(s)\|P_{t-s}1_B\|_{\ell^2(w)}^2\,ds,
$$
since $1+\mu(2+z+z^{-1})<8$. This holds first with paths restricted to a finite box and upper bounds from the infinite system on the right, then by monotone convergence.

Write $X=\int M_\mu^\theta(t)\,dt$ and $X_B=\int\mathbb E_\mu^B S(\xi_t)\,dt$. The integrated weighted first moment of $Z_x(t)$ equals $X S(B)$, and that of $1_{\{Z_x(t)>0\}}$ equals $X_B$ by reversal. Cauchy–Schwarz in $x,t$ and the probability space gives
$$
 X^2 S(B)^2\le X_B S(B) I_\theta(1+8X).
$$
Divide and pass to the subsequence defining $h$. This proves $h(B)\ge S(B)/(8I_\theta)\ge S(B)/A_\theta$. The remaining assertion in (8) follows from $\mathbb E_a h(\xi_t)=1$ starting at zero.

## 6. An inverse-degree error at fixed direction

For all $n\ge1$,
$$
 0\le a_\theta-b_n(z)
 \le \frac{15 A_\theta \chi_a}{(z-1)(n+1)}
 \le \frac{2^{104}}{(z-1)\theta^{14}(n+1)}. \tag{10}
$$
The coefficient is large. One may minimize this error and (2) whenever both apply.

Take $\lambda=b_n(z)<a$ and $\delta=(a-\lambda)(z-1)>0$. Under this rate $h(A_j)$ is a nonnegative supermartingale by (4). Its mean at $n$ is at least $1/A_\theta$ by (1) and (8), so this bound holds through step $n$. Conditional on the successive states, the waiting time to the next update from any nonempty state $B$ is exponential of rate $(1+4\lambda)|B|$. Counting each nonempty visit, including self-transitions, gives
$$
 (n+1)/A_\theta
 \le\mathbb E_\lambda\sum_{j\ge0}h(A_j)
 =(1+4\lambda)\int_0^\infty\mathbb E_\lambda[|\xi_t|h(\xi_t)]\,dt. \tag{11}
$$

For fixed $t$ take the product of $h(\xi_s)$ and the conditional prediction martingale of $|\xi_t|$ through time $s$. The first factor has nonpositive drift and the second is nonnegative. Each jump of the second has absolute value at most $M_\lambda^0(t-s)$ by additivity. The sum of rates times absolute jumps of the first is at most $2h(\xi_s)$. Indeed the recovery loss is at most $h$ by diminishing increments, and the birth gain is at most the recovery loss by (4). Thus the product formula, with the same localization as in Section 1, gives
$$
 \mathbb E_\lambda[|\xi_t|h(\xi_t)]
 \le M_\lambda^0(t)+
 2\int_0^t M_\lambda^0(t-s)\mathbb E_\lambda h(\xi_s)\,ds .
$$
Using $\mathbb E_\lambda h(\xi_s)\le e^{-\delta s}$, integration bounds (11) by $5\chi_a(1+2/\delta)$. Since $\delta\le1$, this proves (10).

## 7. State count and first terms

There are fewer than $19\cdot8^{n+1}$ possible nonempty states through step $n$ before any symmetry reductions. Indeed the $k$ distinct sites visited so far form a connected set containing zero. The number of such rooted sets is at most $\binom{3k+1}{k-1}\le(27/4)^k$. To encode one set, process its vertices in breadth-first order starting at zero. Test membership of each neighbor not previously classified, in a fixed directional order, and record a bit for each test. There are at most $4+3(k-1)$ tests, since a noninitial vertex already knows one neighbor. Pad with zeros. Exactly $k-1$ bits are positive, and decoding just runs the same exploration. The binomial bound follows by using the term of order $k-1$ in $(1+1/2)^{3k+1}$.

If $j$ visited sites are now vacant, at least $k-1+j$ steps were used. The number of states is therefore at most
$$
 \sum_{k+j\le n+1,\ k\ge1}\left(\frac{27}4\right)^k\binom{k}{j}
 \le 8^{n+1}\sum_{k\ge1}\left(\frac{243}{256}\right)^k
 <19\cdot8^{n+1}.
$$
The transition polynomials can be formed one depth at a time using integer arithmetic. In addition to the common factor $1+4\lambda$ in each denominator, clear the uniform-choice divisor on step $l$ by the least common multiple of $1,\ldots,l$. Each polynomial then has coefficients of polynomial bit length in $n$ and the bit length of $z$. The first positive root can be isolated by ordinary univariate polynomial methods.

The [companion check](angular.py) enumerates all nonempty states without symmetry reductions through degree six, checks the single sign change of each example polynomial and encloses its root by rational bisection. The first term is $b_1(z)=(2+z+z^{-1})^{-1}$. The [output](angular.log) includes these sixth terms.

| $z$ | Strict lower | Upper |
|---|---:|---:|
| $9/8$ | $0.295937525816$ | $0.295937525817$ |
| $3/2$ | $0.282638112687$ | $0.282638112688$ |
| $2$ | $0.257476952333$ | $0.257476952334$ |

These are bounds for the individual polynomial roots. The upper endpoints in this table do not bound $c$.
