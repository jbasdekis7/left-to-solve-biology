# Subcritical point and plane asymptotics by singleton returns

Use the nearest-neighbor contact process on $\mathbb Z^d$ in the notation of [the paired polynomial proof](RETURNS.md). Fix $0<\lambda<c$. From a singleton at zero put
$$
 p_s(x)=\Pr_\lambda(x\in\xi_s),\quad
 G(x)=\int_0^\infty p_s(x)\,ds,\quad
 H(x)=\Pr_\lambda(\exists s\ge0:\ x\in\xi_s).
$$
Write $r(t)=r(\lambda,t)$ for the growth exponent with weight $e^{t\cdot x}$, $v(t)=\nabla r(t)$, $V(t)=\nabla^2 r(t)$. The compact convex set
$$
 \mathcal C=\{t:r(t)\le0\}
$$
has zero in its interior and a real analytic strictly convex boundary, with $V(t)$ positive definite. These facts follow from [regeneration](RENEWAL.md) and [the shift inequality](RETURNS.md).

For $x\ne0$, take the unique $t=t(x)\in\partial\mathcal C$ maximizing $t\cdot x$, and $s_*=|x|/|v(t)|$. We use Euclidean length. Then $x=s_*v(t)$. Our conclusions include the Ornstein–Zernike asymptotics
$$
 \boxed{\displaystyle
 B(x)=\frac{m_B(t)\,e^{-t\cdot x}}{
 (2\pi s_*)^{(d-1)/2}\sqrt{\det V(t)\ v(t)^\top V(t)^{-1}v(t)}}
 (1+o(1)),\qquad B=G,\ H.} \tag{1}
$$
The error is uniform in direction as $|x|\to\infty$. Both amplitudes are strictly positive. Section 3 gives a space-time local limit. For the first coordinate plane at distance $l$, and also for the maximum-norm cube, we obtain a pure exponential with exponentially small relative error. In particular
$$
 \boxed{\displaystyle
 \pi_\lambda(l)=2d\,C_\lambda e^{-\theta l}(1+O(e^{-\epsilon l})),\qquad
 a(\theta e_1)=\lambda,\quad C_\lambda,\epsilon>0,} \tag{2}
$$
where $\pi_\lambda(l)$ is the probability of ever reaching maximum norm $l$. All rates of convergence here are at fixed subcritical $\lambda$.

## 1. Renewal at integer times

For real $t$, let the hat denote the transformed process in [Section 2 of the regeneration proof](RENEWAL.md) at $(\lambda,t)$. Write
$$
 L=\inf\{j\in\mathbb N:j\ge1,\ |\xi_j|=1\},\quad \xi_L=\{Y\}\ \text{when }L<\infty.
$$
Under the transformed law the number $N_L$ of updates through $L$ and $L$ itself have an exponential moment, uniformly for $t$ in any fixed compact set. Indeed choose the block time $T$ of that proof to be an integer with ordinary mean below $1/4$. Start the block argument at zero and count a singleton at the first block end as success even if there was no update. The exponential cost bound to a singleton on this coarser grid bounds the cost through $L$. Uniformity follows as in [the paired tests, Section 3](RETURNS.md), using also bounded $r(t)$ on compact sets.

Define the probability kernel
$$
 F_j^t(y)=\widehat{\Pr}(L=j,Y=y)
 = e^{-r(t)j+t\cdot y}\Pr_\lambda(L=j,Y=y).
$$
It has exponential tails in both arguments, since $|Y|\le N_L$. Its support contains $(1,0)$ and $(1,\pm e_i)$ for every $i$ by prescribing either no events, or one arrow and recovery of its source, in the unit interval.

For $0\le b\le1$ take
$$
 \begin{split}
 q_{n,b}^t(x)&=e^{-r(t)(n+b)+t\cdot x}p_{n+b}(x),\\
 g_{n,b}^t(x)&=e^{-r(t)(n+b)+t\cdot x}
 \Pr_\lambda(x\in\xi_{n+b},L>n).
 \end{split}
$$
Decomposition at the first singleton observed through $n$ gives
$$
 q_{n,b}^t=g_{n,b}^t+\sum_{j=1}^n F_j^t*q_{n-j,b}^t, \tag{3}
$$
with spatial convolution. For some $\delta>0$ and $C<\infty$ uniform in $b$ and $t$ in compact sets,
$$
 \sum_x e^{\delta|x|}g_{n,b}^t(x)
 \le\widehat{\mathbb E}\left[1_{\{L>n\}}(1+N_L)e^{\delta N_L}\right]
 \le C e^{-\delta n}. \tag{4}
$$
Indeed change measure at $n+b$. The ratio of the sum of the weights on a nonempty set to its eigenfunction is at most its size. On $L>n$, $n+b\le L$, so all positions and the size are bounded by $N_L$ and $1+N_L$ respectively.

## 2. Fourier estimate for (3)

We record the estimate for any forcing $g_n(x)$ satisfying the uniform absolute bound (4), allowing an extra parameter such as $b$. For complex $z$ and a Fourier variable $\phi$ in the torus $[-\pi,\pi]^d$ modulo its periods, write
$$
 F(z,\phi)=\sum_{j,y} z^j e^{i\phi\cdot y}F_j^t(y),\qquad
 G_0(z,\phi)=\sum_{n,x}z^n e^{i\phi\cdot x}g_n(x).
$$
Both are analytic for $|z|<1+\delta'$ and $\phi$ in a complex neighborhood of the real torus, with uniform bounds on smaller domains, by the exponential tails. The corresponding transform of the renewal solution for $|z|<1$ is $G_0/(1-F)$ by (3) and an absolutely summable geometric series.

For real $\phi$, the only solution of $F(z,\phi)=1$ with $|z|\le1$ is $(z,\phi)=(1,0)$, by the support in Section 1. This root in $z$ is simple with $\partial_zF(1,0)=\widehat{\mathbb E}L$. Near $\phi=0$ it continues to
$$
 z(\phi)=\exp\{r(t)-r(t+i\phi)\}. \tag{5}
$$
Indeed for a real small $u$ the identity at $\phi=-iu$ follows by summing the return probabilities at tilt $t+u$. Continue analytically using the real analyticity of $r$.

For $|\phi|\le\eta$ small, use a circle $|z|=1+\delta_1$ enclosing only this simple root of $1-F$, which stays a positive distance from the circle. For $|\phi|\ge\eta$ use a possibly smaller circle $|z|=1+\delta_2$ with no roots on or inside. Such choices hold uniformly for $t$ in a compact set by simplicity, continuity, compactness and the common exponential tails. Cauchy's formula and the residue at (5) yield for $|\phi|\le\eta$
$$
 \sum_x e^{i\phi\cdot x}q_n(x)
 =
 \frac{G_0(z(\phi),\phi)}{z(\phi)\partial_zF(z(\phi),\phi)}
 \exp\{n[r(t+i\phi)-r(t)]\}+O(e^{-\epsilon n}). \tag{6}
$$
For $|\phi|\ge\eta$ the whole transform is $O(e^{-\epsilon n})$. The prefactor in (6) equals $m+O(|\phi|)$ where
$$
 m=G_0(1,0)/\widehat{\mathbb E} L.
$$
All bounds here use only the common tail bound on the forcing.

Expand the exponent as $i v\cdot\phi-\phi^\top V\phi/2+O(|\phi|^3)$ before multiplying by $n$. Shrinking $\eta$ if needed, both the exact exponent and this quadratic approximation have real part at most $-c_1|\phi|^2$ with $c_1>0$. Fourier inversion and the Gaussian integral give
$$
 q_n(x)=
 \frac{m}{(2\pi n)^{d/2}\sqrt{\det V}}
 \exp\left(-\frac{(x-nv)^\top V^{-1}(x-nv)}{2n}\right)
 +O(n^{-(d+1)/2}). \tag{7}
$$
Indeed the integrated error is bounded by a constant times the integral of $(|\phi|+n|\phi|^3)e^{-c_1n|\phi|^2}$ and an exponentially small remainder. This is uniform in $x$. The displayed main term may use $n+b$ in place of $n$ for any $0\le b\le1$, as is seen in the same calculation by absorbing the additional bounded time into the prefactor.

## 3. Real-time local limit and the Green function

Take $g=g_{n,b}^t$ in (6). At $\phi=0$ it shows that $e^{-r(t)(n+b)}M_{\lambda,t}(n+b)$ converges exponentially to a continuous function $m(t,b)$, uniformly in $b\in[0,1]$. Continuity follows by the uniform limit and the finite-time bounds. The values at zero and one agree. In fact this function is constant in $b$. Repeat the argument sampling at integer multiples of $\sqrt2$ instead, using a sufficiently large integer multiple of $\sqrt2$ as block length in Section 1. The same renewal estimate at frequency zero gives convergence of $e^{-r(t)n\sqrt2} M_{\lambda,t}(n\sqrt2)$. As the fractional parts of $n\sqrt2$ are dense, this proves the claim.

Write $m_G(t)=m(t,0)$. It is at least one by submultiplication and continuous in $t$ by uniformity on compact sets. By (7),
$$
 e^{-r(t)s+t\cdot x}p_s(x)
 =
 \frac{m_G(t)}{(2\pi s)^{d/2}\sqrt{\det V}}
 \exp\left(-\frac{(x-sv)^\top V^{-1}(x-sv)}{2s}\right)
 +O(s^{-(d+1)/2}). \tag{8}
$$
In particular the left side is bounded above by $C(1+s)^{-d/2}$ for $s\ge0$, uniformly in $x,t$ with $t$ in a compact set. Apply that bound at $t+u$ for small $u$. Taylor's estimate for $r(t+u)$ gives the additional factor $\exp(-u\cdot(x-sv)+C_2s|u|^2)$ in the bound at $t$. Choose $u$ parallel to $x-sv$ with length a sufficiently small constant times $\min(1,|x-sv|/(1+s))$. We get
$$
 e^{-r(t)s+t\cdot x}p_s(x)
 \le \frac{C}{(1+s)^{d/2}}
 \exp\left[-c_2\min\left(|x-sv|,\frac{|x-sv|^2}{1+s}\right)\right]. \tag{9}
$$

Take $t=t(x)$ and integrate over $s$. The velocity is bounded above and bounded away from zero on the compact boundary, so $s_*\asymp|x|$. Outside $[s_*/2,2s_*]$ the integrand in (9) is exponentially small in $s+s_*$. Inside this interval put $u=(s-s_*)/\sqrt{s_*}$. The rescaled integrand after multiplication by $s_*^{d/2}$ is bounded by $C e^{-c_3u^2}$. On bounded ranges of $u$, (8) identifies it up to uniform $o(1)$ as
$$
 \frac{m_G(t)}{(2\pi)^{d/2}\sqrt{\det V}}
 e^{-u^2 v^\top V^{-1}v/2}.
$$
This gives (1) for $G$.

## 4. Ever hitting a specified site

Define the last-visit contribution
$$
 D(x)=\Pr_\lambda(\exists s<L:\ x\in\xi_s,\ \ x\notin\xi_u\text{ for every }u\ge L).
$$
When $L=\infty$ the last requirement is vacuous. Split according to whether the site is visited on or after $L$. By the Markov property,
$$
 H(x)=D(x)+\sum_{j,y}\Pr_\lambda(L=j,Y=y)H(x-y). \tag{10}
$$
The ordinary return kernel has mass less than one because of possible extinction before time one. Hence the bounded function $H$ is given by iterating this identity and summing the contributions of $D$.

At $t\in\partial\mathcal C$, uniformly over this boundary, for some $\delta>0$ we have
$$
 \sum_x e^{t\cdot x+\delta|x|}D(x)<C. \tag{11}
$$
Indeed a visit before $L$ is either at zero initially or uses an arrow into the site before $L$ from an occupied source. The expected number of these arrows to $x$ is
$$
 \lambda\sum_{y\sim x}\sum_{n\ge0}\int_0^1
 \Pr_\lambda(y\in\xi_{n+b},L>n)\,db .
$$
This uses that $L>n$ is known at time $n$ and clock marks at integer times have probability zero. Neighbor weights differ by bounded factors and $r(t)=0$, so (4) gives (11).

Use (3) with forcing $g_0(x)=e^{t\cdot x}D(x)$ and $g_n=0$ for $n\ge1$. The solution $q_n^t$ then satisfies $\sum_{n\ge0}q_n^t(x)=e^{t\cdot x}H(x)$ by (10), summing the nonnegative terms by total integer return time. Its amplitude in (7) is
$$
 m_H(t)=\frac{\sum_x e^{t\cdot x}D(x)}{\widehat{\mathbb E}L}>0,
$$
since $D(0)>0$ from immediate extinction before time one. This amplitude is continuous by (11) and the uniform bounds on return moments.

To sum (7) we also need (9) with $n$ in place of $s$ and $q_n^t$ on the left. Use the same renewal solution at nearby tilt $t+u$, with initial forcing $e^{(t+u)\cdot x}D(x)$, which still has a uniform exponential bound by (11). Each term in its expansion differs from that for $q_n^t$ by the same factor $\exp(u\cdot x-n[r(t+u)-r(t)])$. The uniform bound from (7) at these nearby tilts therefore gives (9) exactly as in Section 3. The same Gaussian summation now applies using the mesh $1/\sqrt{s_*}$ instead of the integral. This proves (1) for $H$.

## 5. First coordinate planes

Set $t=\theta e_1$ with $r(t)=0$ and $\theta>0$. Let $H_1(l)$ be the probability of ever reaching the plane $x_1=l$, for $l\in\mathbb Z$. Define $D_1(l)$ as in Section 4, using visits to the plane instead of the site. Then (10) holds with positions projected onto the first coordinate, and (11) holds with weights $e^{\theta l+\delta|l|}$ by the same arrow count. Set
$$
 A(z)=\widehat{\mathbb E}z^{Y_1},\qquad B(z)=\sum_{l\in\mathbb Z}e^{\theta l}D_1(l)z^l.
$$
Both are analytic in an annulus around the unit circle by the exponential tails. We have $A(1)=1$ and
$$
 A'(1)=\widehat{\mathbb E}Y_1=\widehat{\mathbb E} L\, v_1(t)>0
$$
by differentiating (5) in the return identity and using strict convexity. The support includes zero and one, so $1-A(z)$ has no other zero on the unit circle. For real $z<1$ sufficiently close to one, $A(z)<1$. Iteration of (10) and summation of nonnegative terms gives
$$
 \sum_{l\in\mathbb Z}e^{\theta l}H_1(l)z^l=\frac{B(z)}{1-A(z)}.
$$
The equality also holds on the corresponding open annulus by absolute convergence. Subtract $C_\lambda/(1-z)$ with $C_\lambda=B(1)/A'(1)>0$. The difference is analytic across the entire unit circle. Taking Laurent coefficients on a slightly larger circle yields
$$
 H_1(l)=e^{-\theta l}(C_\lambda+O(e^{-\epsilon l}))\qquad(l\to+\infty). \tag{12}
$$

## 6. Intersections of plane visits

For a real weight vector $t$ with $r(t)<0$, define $W_t$ as one plus the sum of $e^{t\cdot y}$ over all arrow updates $x\to y$ in the process from zero. This includes blocked arrows. Its mean is finite since the expectation of the sum is
$$
 \lambda\left(2\sum_i\cosh t_i\right)\int_0^\infty M_{\lambda,t}(s)\,ds .
$$
If $r(t),r(u),r(t+u)<0$, we have
$$
 \mathbb E(W_t W_u)<\infty . \tag{13}
$$
Here are details. First stop both counts at a deterministic finite time $T$. Use the martingales of conditional expectations of their final values. A transition changing the configuration at $y$ changes the expected future weighted sum in absolute value by at most $C_t e^{t\cdot y}$ by additivity and the finite mean estimate from a singleton. In fact the extra occupied sources in a shared diagram are all descendants of the added site. Including the possible immediate addition to the count, any update at target $y$, including recovery at $y$, gives a jump bounded by $(1+C_t)e^{t\cdot y}$. The analogous bound holds for $u$. The product formula bounds the expectation of the product at time $T$ by the product of the initial means plus
$$
 (1+C_t)(1+C_u)
 \left(1+2\lambda\sum_i\cosh(t_i+u_i)\right)
 \int_0^T M_{\lambda,t+u}(s)\,ds.
$$
Bounded-horizon moments for the martingales follow from the update and ordered-walk bounds in [the regeneration proof](RENEWAL.md). The expression is bounded uniformly in $T$. Pass to the limit by monotone convergence.

Take two distinct outward unit normals $n_1,n_2$ among the $2d$ coordinate directions. By strict convexity their two boundary weights $\theta n_i$ have midpoint in the interior. Thus for some $\alpha>1/2$ sufficiently close to $1/2$, the three weights $t=\alpha\theta n_1$, $u=\alpha\theta n_2$, $t+u$ satisfy the hypotheses of (13). Visiting both planes at distance $l\ge1$ requires $W_t W_u\ge e^{2\alpha\theta l}$, giving probability $O(e^{-2\alpha\theta l})$. Exit from the cube is exactly the union of the $2d$ plane events. Use (12), symmetry and the intersection bound to conclude (2).
