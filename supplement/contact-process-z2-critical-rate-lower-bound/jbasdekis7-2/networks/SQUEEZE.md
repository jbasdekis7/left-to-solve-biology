# Two finite-time bounds converging to the growth rate

Consider the directed finite-orbit setting and notation of [the growth theorem](EIGEN.md), with positive recovery and arrow rates. Put
$$
 m(t)=\min_x \mathbb E^{\{x\}}|\xi_t|,\quad
 M(t)=\max_x \mathbb E^{\{x\}}|\xi_t|,\quad
 r=\lim_{t\to\infty}\log M(t)/t .
$$
Use $B=D\max_i b_i$, $C=B+\max_j d_j$, where $D$ is the largest degree in the underlying undirected graph. Suppose one has a certified bound $\|P_T\|_{2\to2}\le b$ for some $T>0$ and $b>0$. The following test uses only the means from orbit representatives at multiples of $T$.

For positive integers $n$ define
$$
 H_n=b^{2n}+CT e^{3BT}\sum_{i=0}^{n-1} M(iT)b^{2(n-1-i)}.
$$
Then
$$
 \boxed{\displaystyle
 L_n=\frac1{nT}\log\frac{m(nT)^2}{H_n}
 \ \le\ r\ \le\
 U_n=\frac1{nT}\log M(nT).} \tag{1}
$$
There is no sign assumption on $r$ in this assertion. If $b^2<e^{rT}$, the two bounds converge to $r$ with error $O(1/n)$ and explicit constants below. For testing whether $r>0$ there is no need to know $r$ in advance. It suffices that $b<1$.

## 1. A finite-duration test on arbitrary finite sets

For a finite set $A$, couple all the singleton processes from $x\in A$ in one graphical construction. Let $Z_y$ count how many of these reach $y$ by a path ending at time $t$. Then
$$
 |A|^2 m(t)^2\le\Big(\sum_y\mathbb E Z_y\Big)^2
 \le \mathbb E^A|\xi_t|\sum_y\mathbb E Z_y^2
 =\mathbb E^A|\xi_t|\langle1_A,J_t 1_A\rangle ,
$$
where $J_t(x,z)$ is the expected number of common occupied sites from starts $x,z$. This is Cauchy–Schwarz on counting measure times probability, using additivity. By the mixed martingale bound in [Section 2 of the growth proof](EIGEN.md), before using any large-time bound,
$$
 \|J_t\|\le \|P_t\|^2+C\int_0^t M(s)\|P_{t-s}\|^2\,ds .
$$
Indeed the initial product of the prediction martingales contributes $P_tP_t^\top$. The rate of dual jumps at any site summed over all dual starts is at most $CM(s)$. The coordinate changes of the predictions are bounded by the entries of $P_{t-s}$. The entrywise bounds imply the norm bound by positivity.

Use $t=nT$. For $iT\le s\le(i+1)T$ the integrand without $C$ is at most $M(iT)e^{3BT}b^{2(n-1-i)}$ by submultiplication and $\|P_u\|,M(u)\le e^{Bu}$. The norm estimate on short intervals follows from the same row and column bounds, or from the ordered-walk series. Hence $\|J_{nT}\|\le H_n$. The inequality
$$
 \mathbb E^A|\xi_{nT}|\ge |A|\, m(nT)^2/H_n
$$
iterates by the Markov property, proving the lower bound of (1). Submultiplication of $M$ gives the upper bound.

## 2. Rates and numerical certificates

Suppose $r\ge R$ and $\gamma=b^2e^{-RT}<1$. The following constants suffice. Write $k$ for the number of vertex types, $b_0$ for the minimum positive arrow rate, $d_*$ for the maximum recovery rate and
$$
 a=e^{-B-kd_*}\left(\frac{b_0}{k+b_0}\right)^{k-1},\quad
 I=\frac{T e^{(2B+(-R)_+)T}}{1-\gamma},\quad
 \alpha=\min(1,a^2/(CI)).
$$
Indeed $I$ bounds $\int_0^\infty e^{-rt}\|P_t\|^2dt$ by splitting into the same time intervals. For the normalized eigenfunction $h$ with maximum singleton value one, follow a directed path of length at most $k-1$ to a vertex of a maximizing type. Require no recovery along it for one unit and one prescribed arrow in each of consecutive slots of length $1/k$. Since $1-e^{-z}\ge z/(1+z)$ and $r\le B$, the identity $S_1 h=e^r h$ gives $h_x\ge a$. The proof of (3) in [the growth theorem](EIGEN.md) now gives $\alpha|A|\le h(A)\le |A|$. Thus
$$
 a e^{rt}\le m(t)\le M(t)\le e^{rt}/\alpha .
$$
Inserting this into the finite sum yields
$$
 H_n\le e^{rnT} H_*,\qquad H_*=1+\frac{CT e^{(3B-R)T}}{\alpha(1-\gamma)} .
$$
Consequently
$$
 0\le U_n-r\le\frac{\log(1/\alpha)}{nT},
 \qquad 0\le r-L_n\le\frac{\log(H_*/a^2)}{nT}. \tag{2}
$$
If only the strict inequality $b^2< e^{rT}$ is known, choose $R$ nonconstructively to see convergence first. Then (1) eventually supplies a certified lower bound $R$ with the required margin by interval arithmetic.

Given computable data and finite labeled balls about all representatives, the individual terms in (1) can be enclosed with arbitrary rational precision. Run on a finite ball of radius $l$ about a representative for time $s$ and add $\sum_{j>l}(Bs)^j/j!$ for the omitted mean. Every omitted occupied site requires an ordered walk of more than $l$ arrows. The finite mean is computable by a matrix exponential, for example by a Poisson sum of powers of the one-step transition matrix at an upper bound for the total rate. Strict signs can be detected by increasing both radius and precision.

## 3. The survival threshold and its derivatives

In a rate region with $\|P_T\|\le b<1$, negative $r$ implies extinction by the mean bound. For $r\ge0$ we are in the open set of [the growth theorem](EIGEN.md). If $r=0$, then $h(\xi_t)$ is a nonnegative martingale, so it converges almost surely to a finite limit. The lower bound by $\alpha|\xi_t|$ forces population size to stay bounded almost surely. Extinction follows because each nonempty set of at most $l$ sites has uniformly positive probability of dying within a unit of time, for every fixed $l$.

For $r>0$, $e^{-rt}h(\xi_t)$ is a martingale with jumps in absolute value at most $e^{-rt}$. Its expected integrated squared jumps are at most
$$
 C\int_0^\infty e^{-2rt}\mathbb E^A|\xi_t|dt
 \le \frac{C h(A)}{\alpha r}.
$$
It is bounded in second moment, so its limit has positive mean from each nonempty start. This forces positive probability of survival.

Thus in this region $L_n>0$ for some $n$ certifies survival and $U_n<0$ for some $n$ certifies exponential decay. Every surviving parameter is detected, using (2) with $R=0$. Every exponentially decaying parameter is detected by the definition of $r$.

In particular take a bracket of strictly positive scalar arrow multipliers $\lambda$ with a common bound $b<1$ at the upper endpoint and with the global threshold $c$ in its interior. If $\lambda<c$ then $r<0$, since at a zero of $r$ the strict derivative in [the growth theorem](EIGEN.md) implies survival immediately above it. By continuity $r(c)=0$. Running the two strict tests over rational pairs gives a terminating search for any prescribed interval length containing $c$, even when an individual test happens to use $c$ itself. Such a bracket can also be confirmed by strict tests at the endpoints. With $R=0$ in (2), any positive $r$ larger than $\log(H_*/a^2)/(nT)$ guarantees $L_n>0$. On the other side of $c$ the same argument works locally with a small negative $R$.

For a vector of positive arrow weights $w_i$ and recovery rates $d_j$, write $b_i=c(w,d)w_i$ at the threshold. A strict norm bound at criticality persists under small changes of all rates by finite-time continuity. The implicit function theorem therefore gives a continuously differentiable critical surface there, with
$$
 \frac{\partial c}{\partial w_i}=
  -\frac{c\,\partial_{b_i}r}{\sum_k w_k\partial_{b_k}r},
 \qquad
 \frac{\partial c}{\partial d_j}=
  -\frac{\partial_{d_j}r}{\sum_k w_k\partial_{b_k}r}.
$$
All the derivatives on the right are evaluated at the critical rates. They are given by [the uniform limits and intersection formulas](EIGEN.md). The signs on the left are strictly negative and strictly positive respectively. The local zero is the global survival threshold by monotonicity in the common multiplier and the sign test just proved.

The one-time norm bound is a separate input. The [tilted estimate](TILT.md) and the [hyperbolic theorem](HYPERBOLIC.md) give classes with a strict inequality at criticality. A qualitative existence statement by itself need not provide a numerical certificate for use in (1).
