# An explicit convergent expansion for the square-lattice threshold

Use unit recovery and infection rate $\lambda$ per ordered nearest-neighbor edge on $\mathbb Z^2$. Let $c$ denote the survival threshold from one site. This gives an exact real-number representation by finite integer linear systems and an explicit error after every term. It is primarily a convergence result. The prescribed radii are far too large for numerical use. It does not identify $c$ as a familiar constant or settle its algebraic nature.

Write $\pi_\lambda(R)$ for the probability that the process from zero ever hits the inner vertex boundary of $Q_R=[-R,R]^2\cap\mathbb Z^2$. The integers below are independent of $c$. Put
$$
 M=80\cdot 2^{307047694339},\qquad R_n=2^{M(n+1)},\qquad u_n=2^{-n}\quad(n\ge1).
$$
Let $a_n$ be the unique positive real root of the following finite rational equation in $\lambda$,
$$
 \pi_\lambda(R_n)=u_n . \tag{1}
$$
Then
$$
 (1-u_n)a_n\le c<a_n . \tag{2}
$$
In particular the relative error of $a_n$ is at most $u_n/(1-u_n)$. Section 4 gives a convergent series with nonnegative dyadic terms and a rigorous tail bound, using rational comparisons alone.

Two inputs yield (2). The susceptibility potential below gives the survival lower bound $\rho_\lambda\ge1-c/\lambda$ for $\lambda>c$. The other input is the quantitative extinction proof [on spatial scales](polynomial.md), with constants made explicit here. As in that proof, we use $0<c<\infty$ for the nearest-neighbor process.

## 1. A survival bound from the susceptibility potential

Write $M_\lambda(t)=\mathbb E_\lambda^{\{0\}}|\xi_t|$ and $\chi_\lambda=\int_0^\infty M_\lambda(t)\,dt$. First let
$$
 c_*=\sup\{\lambda:\chi_\lambda<\infty\}.
$$
Branching domination gives $c_*\ge1/4$, and $c_*\le c$ because positive survival implies infinite susceptibility. The Markov property and additivity give $M_\lambda(s+t)\le M_\lambda(s)M_\lambda(t)$. Thus $M_\lambda(t_0)<1$ at one positive time implies finite susceptibility by splitting the integral into intervals of length $t_0$. For fixed $t$, $M_\lambda(t)$ is continuous in the rate on any bounded range. Use a common diagram at the largest rate and independent uniform arrow marks. There are only finitely many relevant events up to $t$ from a singleton almost surely, and a pure birth process gives integrable domination. If $\chi_{c_*}$ were finite there would be such a $t_0$ at $c_*$ and hence also immediately above it, a contradiction. Monotone convergence therefore gives $\chi_\mu\uparrow\infty$ as $\mu\uparrow c_*$.

For finite $A$ use the normalized susceptibility potential
$$
 V_\mu(A)=\frac1{\chi_\mu}\int_0^\infty \mathbb E_\mu^A|\xi_t|\,dt
 \qquad(\mu<c_*).
$$
By additivity and monotonicity each single-site increment belongs to $[0,1]$, $V_\mu(\varnothing)=0$ and $V_\mu(\{x\})=1$. First-jump decomposition gives $G_\mu V_\mu(A)=-|A|/\chi_\mu$, where $G_\mu$ is the contact generator. Along a sequence increasing to $c_*$ take a diagonal limit on the countable family of finite sets. The limit $V$ retains these increment bounds and normalizations and satisfies $G_{c_*}V(A)=0$, since there are only finitely many effective transitions at each finite $A$.

Put $D(A)=\sum_{x\in A}(V(A)-V(A\setminus\{x\}))$. The total birth gain weighted by transition rates at $\lambda$ is $(\lambda/c_*)D(A)$ by harmonicity. For $\lambda>c_*$ let $b=\log(\lambda/c_*)$. By the convex chords of $e^{b s}$ and $e^{-b s}$ on $0\le s\le1$,
$$
 \frac{G_\lambda e^{-bV}(A)}{e^{-bV(A)}}
 \le \big[e^b-1+(\lambda/c_*)(e^{-b}-1)\big]D(A)=0 .
$$
The test is bounded, so stopping at population cutoffs and using nonexplosion gives $\mathbb E_\lambda^{\{0\}}e^{-b V(\xi_t)}\le e^{-b}$. The test equals one on extinction. Letting $t$ increase gives survival probability at least $1-c_*/\lambda$, hence $c_*=c$ and
$$
 \rho_\lambda\ge1-c/\lambda\qquad(\lambda>c). \tag{3}
$$
This is a direct potential argument for the mean-field survival lower bound. Related general results are given by [Swart, Theorems 1 and 2](https://arxiv.org/abs/1603.09142).

## 2. The finite linear systems

The first hit of $\partial Q_R$ can be tested using only the clocks in $Q_R$. For each nonempty $A\subseteq Q_{R-1}$ introduce one unknown $f(A)$. Set $f(\varnothing)=0$. Let $b(A)$ count ordered edges from $A$ to $\partial Q_R$ and $e(A)$ all ordered edges from $A$ to sites outside $A$. First-step analysis gives
$$
 (|A|+\lambda e(A)) f(A)
 =\sum_{x\in A} f(A\setminus\{x\})
 +\lambda\!\!\sum_{\substack{x\in A,\ y\in Q_{R-1}\setminus A\\y\sim x}}\!\!
       f(A\cup\{y\})
 +\lambda b(A). \tag{4}
$$
There are $2^{(2R-1)^2}-1$ unknowns before symmetry reductions. The chain is absorbed at extinction or the boundary almost surely. From every nonempty state there is a positive probability of a run of at most $(2R-1)^2$ consecutive recoveries until extinction, uniformly over the finite state space for fixed finite $\lambda$. The transient transition matrix thus has a power with row sums strictly below one. This proves invertibility of (4) for $\lambda\ge0$. In particular $\pi_\lambda(R)=f(\{0\})$ is a rational function with integer polynomial numerator and denominator, and evaluation at any rational rate needs just integer arithmetic.

The function is continuous and strictly increasing from zero to one as the rate ranges from zero to infinity. Strict increase follows by coupling any two rates with extra arrows in a fixed time interval. With positive probability there are no original arrows in $Q_R$ during the interval, an origin recovery near its end, and a prescribed successive chain of extra arrows to the boundary before any relevant recovery. The limit at infinity follows by taking a fixed chain of length $R$ and requiring its successive arrows before the corresponding source recoveries, with probability at least $(\lambda/(1+\lambda))^R$. Thus (1) is well-defined and $a_n$ is real algebraic.

Survival from zero forces a boundary visit almost surely by extinction in every finite box. Consequently (3) implies the following lower certificate for every finite $R$ and every $\lambda\ge0$,
$$
 c\ge \lambda\big(1-\pi_\lambda(R)\big). \tag{5}
$$

## 3. Explicit critical spatial decay

We detail the constants used from [Sections 1–5 of the polynomial extinction proof](polynomial.md). Write $\pi=\pi_c$, $\pi(0)=1$ and
$$
 F(R)^2=R^{-1}\sum_{s=0}^{R-1}\pi(s)^2 .
$$
In dimension two that proof uses $K=60$ for the separation of coarse vertices and $\alpha=1/2000$ for the relative patch radius. Choose
$$
 a=4(2K+1)^2=58564,\qquad e=10a+7=585647,\qquad
 \eta=2^{-e},\qquad L=2^{19}.
$$
Its failure bound is $q=70\eta$, so $q^{1/a}\le2^{-10}$. The required contour sum is at most $\sum_{m\ge4}(2m+2)^2 (4/1024)^m<1$. At distances $D\ge4000$ the patch radius $\lfloor D/2000\rfloor$ is at least $D/4000$. A grid of that mesh on each of four faces, adding the endpoints, uses at most $4\cdot8002$ centers. Including all eight signed coordinate permutations still uses fewer than $L$.

Choose
$$
 N=448L^2(e+1),\qquad C_0=2000(4N+100).
$$
The band success parameter is $1/(448L^2)$, so the failure estimate is at most $\exp(-(e+1))\le\eta$. These constants give every size requirement in the cited proof for $D\ge C_0 R$ with $R\ge1$, including $\alpha D\ge(4N+100)R$. The resulting contraction is
$$
 F(2C_0R)^2\le \frac{1+(1-\kappa)^2}{2}F(R)^2,
 \qquad \kappa=\eta^L/2=2^{-(eL+1)} .
$$
Thus $F(2C_0R)\le(1-\kappa/4)F(R)$. Iterating $4/\kappa=2^{eL+3}$ times reduces $F$ by a factor at most $\exp(-1)<1/2$. Since $2C_0\le 2^{80}$, $eL+3=307047694339$ and $F$ is nonincreasing, the integer $M$ above gives
$$
 F(2^M R)\le F(R)/2,\qquad \pi_c(R_n)\le F(R_n)\le 2^{-(n+1)} .
$$
The last inequality uses $F(1)=1$. The strict monotonicity in Section 2 now gives $c<a_n$, and (5) at $a_n$ proves the other side of (2).

## 4. An expansion using dyadic rational comparisons

To avoid algebraic root isolation define
$$
 d_n=2^{-n}\min\{j\in\mathbb Z_{\ge0}:\pi_{j2^{-n}}(R_n)\ge 2^{-n}\},
 \qquad b_n=\min_{1\le i\le n}d_i .
$$
The search always terminates by Section 2. Each comparison is exact by (4). Since $a_n\le d_n<a_n+2^{-n}$, (2) yields
$$
 (1-2^{-n})(d_n-2^{-n})\le c<b_n,\qquad
 0<b_n-c\le (1+d_n)2^{-n}.
$$
Also $d_n<2c+1\le 2d_1+1$. Therefore
$$
 \boxed{\displaystyle c=b_1-\sum_{n=1}^\infty (b_n-b_{n+1})},
 \qquad
 \sum_{n=N}^\infty(b_n-b_{n+1})\le (1+d_N)2^{-N}. \tag{6}
$$
In particular the series converges absolutely and the displayed tail estimate is computable from its finite inputs. No unknown transition point occurs in any coefficient or error bound. The very large modulus of convergence comes from the quantitative block argument. The smaller certificates elsewhere in this project are much better for numerical bounds.

The companion [arithmetic check](exact_radius.py) verifies the constants without constructing $M$ and solves (4) for $R=1,2$. It checks the equations in every unreduced state by exact arithmetic at four rates. For example $\pi_{2/5}(2)$ is about $0.40743892126206$. This is a check of the finite equations at small radii, not a numerical evaluation of (1) or (6).
