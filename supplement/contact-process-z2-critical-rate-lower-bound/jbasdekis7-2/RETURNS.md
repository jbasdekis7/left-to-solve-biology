# A critical surface and exponentially accurate paired polynomials

Use the nearest-neighbor contact process on $\mathbb Z^d$, $d\ge1$, with unit recovery and rate $\lambda$ per ordered edge. Set $D=2d$ and denote the ordinary survival threshold by $c$. Use the [regeneration proof](RENEWAL.md) with $\Phi(x)=x$. Thus
$$
 S_t(A)=\sum_{x\in A}e^{t\cdot x},\quad
 r(\lambda,t)=\lim_{s\to\infty}s^{-1}\log\mathbb E_\lambda^{\{0\}} S_t(\xi_s),
 \qquad t\in\mathbb R^d .
$$
A nonzero direction and magnitude $t$ determine a rate
$$
 a(t)=\sup\{\lambda>0:\int_0^\infty\mathbb E_\lambda^{\{0\}}S_t(\xi_s)\,ds<\infty\}.
$$
This is the threshold of [the directional moment method](ANGULAR.md), now with vector weights. Put $a(0)=c$. We prove the following.

* For $t\ne0$, $0<a(t)<c$, the function $a$ is real analytic, and it decreases strictly along rays. Its level surfaces are smooth with strictly positive curvature when $d\ge2$.
* With each $e^{t_i}$ rational, we give two explicit rational-coefficient polynomials of degree at most $n$ whose specified roots enclose $a(t)$. At fixed $t\ne0$ their separation decays exponentially in $n$. The separation itself is available from the roots, without a preliminary estimate of the exponential rate.
* In particular $c$ is a limit of these shrinking intervals as $t\to0$. The exponential estimate is at fixed nonzero $t$. The further error to $c$ is governed on the square lattice by the spatial estimate in [Section 4 of the directional moment proof](ANGULAR.md).

## 1. Characterization of the surface

The integrated mean is finite exactly when $r(\lambda,t)<0$ by submultiplication. For $b(t)=\sum_{i=1}^d(e^{|t_i|}-1)$ we have
$$
 r(\mu,t)\ge r(\lambda,t)+(\mu-\lambda)b(t)\qquad(\mu\ge\lambda>0). \tag{1}
$$
Indeed let $h$ be the eigenfunction (3) of [the regeneration proof](RENEWAL.md) at $(\lambda,t)$. For a finite set $A$ put
$$
 B(A)=\sum_{x\in A,y\sim x}\big[h(A\cup\{y\})-h(A)\big].
$$
In each coordinate select the sign increasing $t\cdot x$. The sum of increments along those edges dominates the gain from adding the entire corresponding translate of $A$ by diminishing increments. By covariance and monotonicity that gain is at least $(e^{|t_i|}-1)h(A)$. Hence $B\ge b(t)h$ and $G_\mu h=r(\lambda,t)h+(\mu-\lambda)B$. Integrating this generator inequality from the singleton gives (1), since $S_t\ge h$. Localization on bounded time intervals follows from the population and walk bounds in the regeneration proof.

For $t\ne0$ we therefore have a unique rate $a(t)$ with $r(a(t),t)=0$ and
$$
 \frac{1}{2\sum_i\cosh(t_i)}\le a(t)\le \frac1{b(t)}.
$$
The lower bound follows from weighted branching domination and the upper bound from (1) and $r\ge-1$. By symmetry the tilted mean dominates the ordinary one. To see strictness of $a(t)<c$ first take $t=\theta e_1$, $\theta>0$. At $a(t)$ the function $h$ is harmonic. Stop it on extinction or the first visit to the boundary of the radius-$R$ maximum-norm cube. This stop is almost surely finite since the interior is finite. The stopped function is bounded and its value on exit through the positive first face is at least $e^{\theta R}$. By symmetry the total exit probability is at most $2d e^{-\theta R}$. At $c$ the same stop applied to the ordinary harmonic function gives exit probability at least $(2R+1)^{-d}$. Thus $a(t)<c$. By coordinate sign symmetry the mean with general $t$ dominates that with any single component of $t$ retained, proving strictness in general. Also $a(t)\to c$ at zero by continuity of $r$ and $r(\lambda,0)<0$ at every $\lambda<c$.

The [analyticity and Hessian formula](RENEWAL.md) now apply at $(a(t),t)$. Equation (1) gives $\partial_\lambda r\ge b(t)>0$, so the implicit function theorem gives
$$
 \nabla a(t)=-\nabla_t r(a(t),t)/\partial_\lambda r(a(t),t). \tag{2}
$$
At fixed $\lambda<c$, the Hessian in $t$ is positive definite, $r(\lambda,\cdot)$ is even with minimum at zero, and it goes to infinity at infinity by (1). Thus its zero surface is the boundary of a compact strictly convex neighborhood of zero. The gradient is nonzero there, and the second fundamental form is the restricted Hessian divided by the norm of the gradient, taking the outward sign. This proves the curvature and strict radial assertions.

For the first positive singleton return law of [Section 3](RENEWAL.md), the defining equation can equivalently be written
$$
 \mathbb E_\lambda^{\{0\}}\left[e^{t\cdot X}\,;\ K<\infty\right]=1,
 \qquad 0<\lambda<c, \tag{3}
$$
where $X$ is the position of the returning singleton. Indeed (7) there at $u=0$ is the left side. As a function of $u$ the return sum is strictly decreasing where finite on the interval with positive denominators, and its value at $u=r$ is one. Equation (3) is locally analytic about every solution by that proof.

## 2. A pair of finite tests

Run the ordinary update chain from $\{0\}$, with the convention on blocked arrows and extinction in [the regeneration proof](RENEWAL.md). Stop at $J=K\wedge n$, $n\ge1$. Define
$$
 L_n(\lambda,t)=\mathbb E_\lambda\max_{x\in A_J}e^{t\cdot x},
 \qquad U_n(\lambda,t)=\mathbb E_\lambda S_t(A_J)
$$
where both payoffs are zero on the empty set. For fixed $t\ne0$ put
$$
 \begin{aligned}
 \ell_n(t)&=\max\{\lambda>0:U_n(\lambda,t)=1\},\\
 u_n(t)&=\min\{\lambda>0:L_n(\lambda,t)=1\}.
 \end{aligned}
$$
The choice of the **largest** root for $U_n$ and **smallest** root for $L_n$ does not assume monotonicity of either expression. If the $e^{t_i}$ are rational then the equations have rational coefficients on multiplying by $(1+D\lambda)^n$. A stopped state can be copied forward at each unused step with numerator $1+D\lambda$, preserving the common denominator. The coefficients use only the radius-$n$ ball.

Take $a=a(t)$ and use the harmonic $h$ at $(a,t)$. In any nonempty state $A$ the conditional drift per update is $(\lambda-a)B(A)/[(1+D\lambda)|A|]$. Since at least the first update is made, (1) and the bounds on $h$ give
$$
 \begin{array}{ll}
 L_n(\lambda,t)\le\mathbb E_\lambda h(A_J)\le
 1-(a-\lambda)b(t)/(1+D\lambda) & (0<\lambda\le a),\\[2mm]
 U_n(\lambda,t)\ge\mathbb E_\lambda h(A_J)\ge
 1+(\lambda-a)b(t)/(1+D\lambda) & (\lambda\ge a).
 \end{array} \tag{4}
$$
At $\lambda=0$ both expectations vanish. As $\lambda\to\infty$ the limiting chain has only arrow updates and the maximum weight never decreases. Its mean already after one update is $1+b(t)/D>1$. Thus the roots exist with
$$
 \ell_n(t)\le a(t)\le u_n(t). \tag{5}
$$
For example the first pair is $(1/(2\sum_i\cosh t_i),1/b(t))$.

## 3. Exponential convergence

At $\lambda=a$, the transformed law of [Section 2](RENEWAL.md) gives
$$
 \begin{aligned}
 U_n-L_n
 &\le \mathbb E_a[S_t(A_n)\,;\ K>n]\\
 &=\widehat{\mathbb E}\left[\frac{S_t(A_n)}{h(A_n)}\,;\ K>n\right]
 \le (n+1)\widehat{\Pr}(K>n).
 \end{aligned} \tag{6}
$$
Indeed the transformed probability of each nonempty history through update $n$ is its original probability times $h(A_n)$ by telescoping since $r=0$. Empty histories contribute zero. The first two payoffs agree if a singleton has been reached. The last bound uses $S_t(A_n)\le |A_n|h(A_n)$ and $|A_n|\le n+1$.

By (5) of the regeneration proof the final expression is at most $C e^{-2\epsilon n}$ for suitable $C,\epsilon>0$. For $\lambda$ close to $a$, the likelihood ratio on each history of length $n$ is at most $e^{C'|\lambda-a|n}$ by the update probabilities. Since the difference of the payoffs is nonnegative, on a fixed neighborhood of $a$ we have
$$
 0\le U_n(\lambda,t)-L_n(\lambda,t)\le C e^{-\epsilon n}. \tag{7}
$$
Combine this with (4). At $a-C''e^{-\epsilon n}$ the upper test is below one, and at $a+C''e^{-\epsilon n}$ the lower test is above one, for sufficiently large $C''$ and $n$. Consequently
$$
 \boxed{\displaystyle 0\le u_n(t)-\ell_n(t)\le C_t e^{-\epsilon_t n}.} \tag{8}
$$
The constants can be uniform for $t$ in any compact subset excluding zero. Indeed there $a$ stays in a compact subinterval of $(0,c)$ and $b$ is bounded away from zero. In the proof of the return estimate choose one block time for the largest such $a$ by ordinary monotonicity. The exponential moments of the ordinary block costs and all finite-time weighted bounds are uniform by the same domination. The transform bounds use only those moments, $r=0$, $S_t(A)/h(A)\le |A|$ and a uniformly positive singleton isolation probability. The likelihood ratios are uniform as well.

For the square lattice, $t=(\log z,0)$, $1<z\le2$, the paired tests and the [spatial error estimate](ANGULAR.md) give, for every integer $R\ge1$,
$$
 \ell_n(t)\le c\le
 u_n(t)\exp\left(16(R+1)^{-1/M}
              [R\log z+\log(4(2R+1)^2)]\right)
$$
with $M=31\cdot2^{45}$ from [expected displacement steering](DRIFT.md). Thus taking $z=1+1/R$, increasing $R$ and then computing the paired polynomials to any prescribed positive separation at each such $R$ gives a convergent sequence of certified intervals. The spatial error exponent is very small. The estimate (8) does not give uniform exponential convergence as $z$ approaches one.

## 4. Small checks

[The companion calculation](returns.py) forms the two polynomials by summing integer update weights on the square lattice. A separate coefficient check uses that the only discarded mass in the stopped law is the first recovery. The script checks a single sign change for each example and encloses each root by rational bisection. Here are [the resulting enclosures](returns.log) at degree six for $t=(\log z,0)$.

| $z$ | Lower endpoint for $a(t)$ | Upper endpoint for $a(t)$ |
|---:|---:|---:|
| $3/2$ | 0.28662340220853 | 0.83332735615244 |
| $2$ | 0.26079094603101 | 0.49936329243505 |
| $4$ | 0.17755125133044 | 0.22146815476538 |
| $16$ | 0.05699510804413 | 0.05865872210020 |
| $64$ | 0.01525681498840 | 0.01533480411492 |

These are directional thresholds. Only the lower endpoints automatically bound the ordinary survival threshold.
