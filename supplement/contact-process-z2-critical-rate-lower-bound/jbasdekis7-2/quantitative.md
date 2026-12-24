# Unique cuts and a susceptibility bound beyond mean field

**24 December 2026. Research note for Left to Solve by jbasdekis7, developed with OpenAI Codex GPT-6 and subagents. Submitted for mathematical scrutiny.**

Consider the continuous-time nearest-neighbor contact process on $\mathbb Z^d$, with recovery rate one and rate $\lambda$ per occupied neighbor. Let $c$ denote its survival threshold. Write
$$
 \chi_\lambda=\int_0^\infty\mathbb E_\lambda^{\{0\}}|\xi_t|\,dt,
 \qquad h=1-\lambda/c .
$$
**Theorem.** There are constants $C_d>0$ such that, for all sufficiently small $h>0$,
$$
 \chi_\lambda\ \ge\
 \begin{cases}
 C_1 h^{-9/8},&d=1,\\
 C_2 h^{-1}\big(\log(1/h)\big)^{1/8},&d=2.
 \end{cases}
$$
Thus in both dimensions $h\chi_\lambda\to\infty$. No critical exponent is assumed to exist.

The proof looks at paths across a time interval. At each time the paths that go all the way through must use certain sites. A cut is unique if every such path goes through the same site and there is at least one path. Two martingale estimates limit the frequency of pairs of unique cuts. We use them on a sequence of time scales.

### Relation to earlier work

[Aizenman and Jung](https://arxiv.org/abs/math/0603227), equations (18)–(19), give the reciprocal-distance lower estimate for susceptibility. [Sturm and Swart](https://arxiv.org/abs/1110.4777), Theorem 2, equation (1.25) and the discussion in Section 1, use the event of a single common site for an intersection of eigenmeasures in the derivative of the exponential growth rate. [Swart](https://arxiv.org/abs/1603.09142) uses normalized harmonic hit functions in a sharpness argument. Our starting point is the [two-rate identity](meeting/README.md) for the population integral and an independent stationary sample. Here the measures at intermediate times evolve. The proof bounds the integral of a pair of unique cuts by two martingale estimates with opposite time directions. No numerical input from a finite-dimensional computation is used.

The claim in dimension two is a logarithmic improvement. It leaves open whether a strictly larger power of the reciprocal distance holds. In dimension one this proof gives a power improvement. We do not claim to determine the optimal bounds or establish priority over all earlier work.

## 1. Two initial measures

Assume $\chi_\lambda<\infty$, as otherwise the estimate is immediate. Put $\mu=2c-\lambda$, $\epsilon=1-\lambda/\mu$ and $T=(2\epsilon)^{-1}$. Constants below may depend on $d,c$ but are uniform for $\lambda$ approaching $c$ from below. The classical fact $0<c<\infty$ suffices. Use independent Poisson recovery marks at each vertex and arrows on each ordered nearest-neighbor edge. The probability of a backward arrow chain of length at least $k$ in time $t$ ending at a given site is at most $\sum_{i\ge k}(2d\lambda t)^i/i!$. This gives finite searches on bounded time intervals, including for sets of ancestors, and nonexplosion from finite initial conditions. Denote the semigroup at rate $\lambda$ by $P_t$.

Let $m,n$ be the translation-invariant measures on nonempty sets given by
$$
 m(f)=\chi_\lambda^{-1}\int_0^\infty\sum_x \mathbb E_\lambda^{\{x\}} f(\xi_t)\,dt,
 \qquad n(f)=\rho_\mu^{-1}\mathbb E f(S).
$$
Here $S$ has the upper invariant law at $\mu$ and $\rho_\mu=\Pr(0\in S)>0$. By time reversal $\rho_\mu$ equals the probability of survival forever from the origin. It is positive since $\mu>c$. Functions on sets are understood to vanish at the empty set. Both measures assign mass one to sets containing any specified site. In particular they are $\sigma$-finite. The measure $m$ is supported on finite sets and satisfies $mP_s\le m$. When taking an image measure we always discard the empty set. Every event we count below requires nonempty sets at both ends.

For a finite set $A$ define
$$
 V(A)=n(B:B\cap A\ne\varnothing),\qquad
 D(A)=n(B:|B\cap A|=1).
$$
Graphical time reversal and stationarity imply $G_\mu V=0$ for the finite-set generator $G_\mu$. Its recovery part is $-D(A)$, so $G_\lambda V=-\epsilon D$. Since $V\le 1/\rho_\mu$, stopping at a population cutoff and then sending the cutoff and time to infinity gives
$$
 \int_0^\infty \mathbb E_\lambda^{\{0\}}D(\xi_t)\,dt=1/\epsilon,
 \qquad \mathbb E_\lambda^{\{0\}}D(\xi_s)\le \mathbb E_\lambda^{\{0\}}V(\xi_s)\le1.
$$
We used nonexplosion from finite sets, extinction from finite susceptibility, bounded convergence of the terminal term and monotone convergence of the drift. By translation, summing over singleton starts with a fixed intersection point is equivalent to summing over intersection points with a fixed start. More explicitly, the measure $mP_s$ is given by the integral defining $m$ with times $[0,s)$ removed. Thus the loss in the unique intersection at a fixed site is $\chi_\lambda^{-1}\int_0^s\mathbb E_\lambda^{\{0\}} D(\xi_v)\,dv$. We obtain
$$
 p=(m\times n)(A\cap B=\{0\})=\frac1{\epsilon\chi_\lambda},\qquad
 ((mP_s)\times n)(A\cap B=\{0\})\ge p-s/\chi_\lambda. \tag{1}
$$

Draw a rate-$\lambda$ Harris diagram on $[0,T]$. Use $m$ at the bottom and $n$ at the top, independently of each other and of the diagram. Denote the resulting product measure by $M$. At time $s$ write $A_s$ for the descendants from the bottom and $B_s$ for the ancestors from the top. Put $Z_s=A_s\cap B_s$. At a deterministic $s$ the two sets are independent in the sense that their joint measure restricted to two nonempty sets is the product of
$$
 m_s=mP_s,\qquad n_s=nP_{T-s}.
$$
The past, future and any intervening slab at deterministic times factor in the same way. Use the usual right-continuous convention for forward sets and the reverse convention for backward sets. Only Lebesgue integrals or deterministic cut times are used.

Multiply all rates of the process at $\mu$ by $\lambda/\mu$ to obtain arrows at rate $\lambda$ and recovery at rate $1-\epsilon$. This preserves $n$. Adding independent recovery marks at rate $\epsilon$ gives the desired process. Thus the one-site masses of $n_s$ are at most one. For any finite $A$, if the process without the added marks intersects $A$ only at $j$ at time $T-s$, choose a witnessing path to $j$ measurably before adding marks. The path survives them with probability $e^{-\epsilon(T-s)}$ and other intersections cannot be created. A finite backward search determines such a path almost surely. From (1),
$$
 M(Z_s=\{j\})\ge e^{-\epsilon(T-s)}(p-s/\chi_\lambda)
 \ge e^{-1/2}p/2. \tag{2}
$$

## 2. Pairs of cuts

For $0\le s<u\le T$ write $t=u-s$. Define
$$
 K(s,u)=\sum_i M(Z_s=\{i\},\,Z_u=\{0\})\le1
$$
and set $K(u,s)=K(s,u)$ and $K(s,s)=0$. For every time interval $I\subset[0,T]$,
$$
 \int_{I\times I}K(s,u)\,ds\,du\ \ge\ c_0 p^2 |I|^2 . \tag{3}
$$
To prove this, write $J_s$ for the event that $Z_s$ consists of a single site in the cube of radius $R$, of volume $W$. Let $E$ mean that $Z_0$ meets the concentric cube of radius $2R$. Then $M(E)\le2^d W$. Uniformly in $s$, $M(J_s\setminus E)=o(W)$ as $R$ tends to infinity with $T$ fixed. Indeed a path must run from outside the larger cube to some $j$ in the smaller one, with $j\in B_s$. The two endpoint restrictions have masses at most one and are independent of the intervening diagram. Summing over paths of length at least $R$ backwards from $j$ gives at most $W\sum_{k\ge R}(2d\lambda T)^k/k!$. Apply Cauchy to $1_E\int_I 1_{J_s}\,ds$ and use (2). Since $M(J_s\cap J_u)\le W K(s,u)$, dividing by $W$ and letting $R$ increase proves (3).

For fixed $s<u$ define
$$
 a_{j,u}(A)=n_u(B:B\cap A=\{j\}),\qquad
 e(s,u)=\int (P_{u-s}a_{0,u}(A))^2\,m_s(dA).
$$
The next estimates use only the one-site mass bounds and the evolution of the measures.

## 3. A martingale estimate

Let $f$ be bounded, local, nonnegative, and zero at the empty state. Write $F_t=P_t f$. For a fixed horizon $b$ and deterministic initial state, $F_{b-v}(\xi_v)$ for $0\le v\le b$ is a bounded martingale. Let $\Phi$ be convex, continuously differentiable and nonnegative with $\Phi(0)=0$. Put $R_\Phi(y,x)=\Phi(y)-\Phi(x)-\Phi'(x)(y-x)$. Then
$$
 \int_0^b\mathbb E\sum_{i\in \xi_v}
 R_\Phi\big(F_{b-v}(\xi_v-i),F_{b-v}(\xi_v)\big)\,dv
 \le\mathbb E\Phi(f(\xi_b)). \tag{4}
$$
Here $A-i$ denotes deletion of $i$ from $A$. Indeed summing the expected nonnegative remainders along deterministic dyadic partitions telescopes to the difference of convex expectations. In the limit the sum dominates the costs of every finite collection of jumps, by existence of left and right limits. Fatou and monotone convergence allow all recovery jumps. Their rate-one Poisson compensation gives (4). The martingale has the prescribed jumps because the semigroup applied to a local function is jointly continuous in time and configuration, by finite backward searches with uniformly small long-path tails on bounded time intervals. For the compensation use the pre-jump values. They agree with the deterministic-time values for Lebesgue-almost every time. In detail, on a deterministic partition the terms linear in the martingale increment have expectation zero by conditioning on the left endpoint. Almost surely there are no simultaneous marks and no marks at a dyadic endpoint. The subintervals containing any fixed finite list of recovery jumps eventually separate them, and the costs on these subintervals converge to the costs for the individual jumps. This argument can be applied first with deterministic initial states and then integrated against either initial measure.

For each fixed $s$,
$$
 \int_s^T e(s,u)\,du\le1. \tag{5}
$$
Use (4) on the backward process from $n$ with horizon $T-s$, $\Phi(x)=x^2$ and $f(B)=1_{\{A\cap B\ne\varnothing\}}$ for a fixed finite set $A$. For a site $j$ at time $u$, the decrease in $P_{u-s}f$ on deleting $j$ from $B$ equals the probability that the rate-$\lambda$ descendants of $A$ at elapsed time $u-s$ meet $B$ exactly at $j$, by reversal. It vanishes unless $j\in B$. Its integral against $n_u$ equals $P_{u-s}a_{j,u}(A)$. The restricted measure has mass at most one. Cauchy and (4) give
$$
 \int_s^T \sum_j (P_{u-s}a_{j,u}(A))^2\,du
 \le n_s(B:A\cap B\ne\varnothing)\le |A|.
$$
Replace $A$ by $A\cap Q$ for growing cubes $Q$, integrate over $m_s$, sum on the left just over $j\in Q$ and divide by $|Q|$. By translation invariance the average is over the same expression at zero with $A$ restricted to $Q-j$. The measure $m_s$ is supported on finite sets. For each such set all but a vanishing fraction of these translates eventually contain it, so Fatou yields (5).

## 4. Localizing the two cuts

Fix $1\le r\le T$. Let $\mathcal D_r=\{(s,u):0\le s<u\le T,\ r\le u-s<2r\}$ and $E_r=\int_{\mathcal D_r}e(s,u)\,ds\,du$. Choose a cube $Q$ of radius $\lceil Lr\rceil$, volume $W$, with $L$ a sufficiently large constant. Write $N(A)=|A\cap Q|$ and $F_t=P_tN$. For $i,j\in Q$ define
$$
 H_{ij}(A;s,u)=\int n_u(dB)\Pr\big(A\cap B^*_0=\{i\},\ A_t\cap B=\{j\}\big).
$$
Here $A_t$ and $B^*_0$ use the same diagram on the intervening slab of length $t$. Put $H=\sum_{i,j\in Q}H_{ij}$. For a site $j$ in the concentric half-size cube, the cost of $i$ outside $Q$ is at most $C e^{-ar}$ by the same path count as in (3), using $t\le2r$. The central cube has volume at least a constant times $W$. Therefore
$$
 K(s,u)\le C W^{-1}\int H\,dm_s + C e^{-ar}. \tag{6}
$$

The last cut alone gives $H\le\sum_{j\in Q}P_t a_{j,u}(A)$. By Cauchy,
$$
 \int H^2\,dm_s\le W^2 e(s,u).
$$
On the two-cut event a path from $i$ to $j$ exists, and no other occupied site of $A$ reaches $j$. Indeed any such starting site would also belong to $B^*_0$. Dropping all restrictions on $B$ except $j\in B$, of mass at most one, gives
$$
 \sum_{j\in Q}H_{ij}\le 1_{\{i\in A\}}[F_t(A)-F_t(A-i)],\qquad
 H^2\le N\sum_{i\in A\cap Q}[F_t(A)-F_t(A-i)]^2. \tag{7}
$$

For $k>0$, choose in (4) the function equal to $x^2$ for $0\le x\le k$ and $2kx-k^2$ thereafter. With terminal time $u$, the forward process from $m$ and $f=N$, the right side is at most $2kW$. On $F_{u-s}(A)\le k$ the cost of each deletion is its squared decrement by monotonicity. Integrate over $u$, restrict to $\mathcal D_r$, and use (7). Writing $d\sigma=dm_s\,ds\,du$ on this region,
$$
 \int_{\{F_t\le k\}}\frac{H^2}{N}\,d\sigma\le 2 k W T,\qquad
 \int N\,d\sigma\le WTr,\qquad
 \int F_t\,d\sigma\le WTr.
$$
Set the first integrand to zero for $N=0$. The last integral uses $m_sP_t=m_u$. Cauchy on the low part and Cauchy with Markov's inequality on the high part give
$$
 \int H\,d\sigma\le (2kWT\cdot WTr)^{1/2}
       +(W^2E_r\cdot WTr/k)^{1/2}.
$$
After division by $WTr$ the two terms are $\sqrt{2k/r}$ and $\sqrt{W E_r/(T r k)}$. Choosing $k=\sqrt{WE_r/(2T)}$ when $E_r>0$, using (6) and $W\le C r^d$, yields
$$
 \frac1{Tr}\int_{\mathcal D_r} K\,ds\,du
 \le C\left(r^{d-2}\frac{E_r}{T}\right)^{1/4}+C e^{-ar}. \tag{8}
$$
If $E_r=0$, use the squared bound on $H$ directly.

## 5. Summing the scales

For dyadic $r=1,2,4,\ldots\le T$ put $q_r=E_r/T$. By (5), $\sum q_r\le1$. For any dyadic $b\le T$ partition into $\lfloor T/b\rfloor$ disjoint full intervals of length $b$. Apply (3) in each. The full intervals have total length at least $T/2$. Bound lags less than one by $K\le1$ and the others by (8). This gives
$$
 p^2\le C/b+C\sum_{r<b}\frac r b (r^{d-2}q_r)^{1/4}, \tag{9}
$$
where the exponential terms sum into the first constant. In dimension one take $b$ the largest dyadic not exceeding $T$. Using $q_r\le1$ and summing the geometric series gives $p^2\le C T^{-1/4}$. In dimension two sum (9) over all $b$. For each $r$, $\sum_{b>r} r/b\le1$. Hölder gives $p^2\log T\le C(1+(\log T)^{3/4})$. Since $p=1/(\epsilon\chi_\lambda)$ and $T=(2\epsilon)^{-1}$ with $\epsilon=2h/(1+h)$, both claimed estimates follow.
