# A monotone algebraic expansion from the killed walk

Consider the square-lattice contact process with recovery rate one and ordered nearest-neighbor arrow rate $\lambda$. Fix any rational constant $p\in[0,1]$ in the [killed-walk construction](kinetic/KINETIC.md). For integral $R\ge1$ let $Q_R(\lambda)$ be its killed generator after retaining only sites at maximum-norm distance at most $R$ from the walk, with collision checked before cropping. In particular the box here moves with the walk. Define
$$
 L_R(\lambda)=Q_R(\lambda)+(4\lambda-1)I,\qquad
 b_R=\min\{x>0:\det L_R(x)=0\}. \tag{1}
$$
Each matrix is explicitly given by the transitions in Sections 1 and 6 there and has $2^{(2R+1)^2-1}$ states. Each determinant is a rational-coefficient polynomial. We prove that these positive real roots exist and
$$
 b_R\uparrow c,\qquad
 c=b_1+\sum_{R=1}^\infty (b_{R+1}-b_R).
$$
There is an explicit two-sided bound. With $M=80\cdot 2^{307047694339}$ as in [the spatial expansion](EXACT.md), put
$$
 \sigma=\frac{1}{4M+1},\qquad
 E_R=640\log\!\big(4(2R+1)^2\big)
                \left(\frac{64(1+4b_R)}R\right)^\sigma .
$$
For every $R\ge64$ with $E_R\le1$,
$$
 \boxed{\displaystyle 0\le c-b_R<b_R\big(\exp(E_R)-1\big).} \tag{2}
$$
The condition holds eventually, so this is an explicit polynomial rate up to a logarithm. The exponent is extremely small. Neither the matrix sizes nor the constants make this error estimate a competitive numerical method. The role of the spatial proof is to supply a power upper bound for critical survival. Better constants in that bound can be substituted directly in the argument below.

## 1. The first positive determinant root

Write
$$
 M_R(t)=\big(e^{tL_R}\mathbf1\big)(\varnothing),
 \qquad M_\lambda(t)=\mathbb E_\lambda^{\{0\}}|\xi_t|.
$$
We suppress $\lambda$ in $M_R$ when the radius is indicated. The finite matrix semigroup is entrywise nonnegative. By [the finite comparison](kinetic/KINETIC.md), for each $\lambda,t$,
$$
 M_R(t)=\|e^{tL_R}\|_{\infty\to\infty},\qquad
 M_R(t)\downarrow M_\lambda(t).
$$
Indeed the empty initial set maximizes survival of the killed pair. Let $s_R(\lambda)$ be the largest real part of any eigenvalue of $L_R(\lambda)$. It is real as an eigenvalue by the Perron theorem applied after adding a sufficiently large scalar matrix. It varies continuously with $\lambda$ by continuity of the roots of the characteristic polynomial. At $\lambda=0$ it is $-1$ by the norm identity. At $\lambda=c$ it is nonnegative since $M_c(t)\ge1$ for all $t$, as proved in [Section 1 of the spatial expansion](EXACT.md). Therefore (1) exists, $0<b_R\le c$, and
$$
 s_R(\lambda)<0\quad(0\le\lambda<b_R),\qquad
 s_R(b_R)=0,\qquad M_R(t)\big|_{\lambda=b_R}\ge1. \tag{3}
$$
Indeed the first zero of the spectral abscissa is itself a determinant root, and no determinant root can have negative spectral abscissa. The last assertion uses the eigenvalue one of $e^{tL_R(b_R)}$.

By the norm comparison, stability at any fixed rate persists upon increasing $R$. Thus $b_R$ is nondecreasing. This uses no monotonicity in $\lambda$ of the finite approximation. To see convergence without the error estimate, suppose its limit were $b<c$. At rate $b$, choose $t$ with $M_b(t)<1$, then a radius with $M_R(t)<1$. For that fixed radius the same strict inequality persists in a neighborhood of $b$. It persists at larger radii there and contradicts (3) at their roots.

## 2. A time-slice revealment estimate

We give the details of the decision-tree bound so its constants are explicit. This is an application of the OSSS inequality of O'Donnell, Saks, Schramm and Servedio to independent clocks. Suppose
$$
 0<s\le1/2,\qquad \lambda e^{2s}\le c .
$$
For $0\le v\le s$ use birth rate $\lambda e^v$ on each ordered edge and recovery rate $e^{-v}$. On a fixed finite box with exterior births suppressed, let $f(v)$ be the probability to survive to time $T$ from zero. Write $\theta_c(t)$ for the infinite-lattice survival probability at rate $c$ and unit recovery. Time scaling and monotonicity bound survival throughout the interpolation over a period $u$ by $\theta_c(e^{-s}u)$.

We will prove
$$
 \log\frac{f(s)}{1-f(s)}-\log\frac{f(0)}{1-f(0)}
 \ge \frac{sT}{4\int_0^T\theta_c(e^{-s}u)\,du}. \tag{4}
$$
Subdivide time into $N$ equal slices of width $\Delta=T/N$. Each clock in each slice contributes an independent bit indicating at least one event, with probability $p_i(v)=1-\exp(-a_i(v)\Delta)$. Here $a_i$ is the corresponding rate. Apply all present events once each in a fixed order within each slice. The survival indicator $F$ is increasing in arrow bits and decreasing in recovery bits. Its expectation $f_N(v)$ differs from $f(v)$ by $O(\Delta)$ uniformly in $v$ for fixed box and $T$, since on slices with at most one event altogether the two processes agree at boundaries. A union bound on multiple events gives the stated error. Both probabilities are strictly between zero and one.

For clarity, for independent bits determining a Boolean $F$ by any adaptive algorithm with independent auxiliary randomness, let $\delta_i$ be the probability of querying bit $i$. Query each bit at most once. Write $\operatorname{Inf}_i$ for the probability that resampling bit $i$ independently changes $F$. Then
$$
 \operatorname{Var}F\le\sum_i\delta_i\operatorname{Inf}_i .
$$
Indeed, after each query replace that bit in a hybrid configuration by a bit of an independent copy, running the algorithm itself on the original configuration. Just before each query, condition on the transcript and the algorithm randomness. The hybrid is a product sample because all previously observed bits have been replaced and the unobserved original bits are fresh. The conditional probability of a change at the next replacement is its resampling influence. At stopping the hybrid is still a product sample conditional on the full transcript, which already determines the original output. Thus its probability of disagreement with the original is $2\operatorname{Var}F$. A union bound even gives the inequality with this factor two on the left.

For our interpolation the resampling influence is $2p_i(1-p_i)$ times the probability of being pivotal for the other bits fixed. Since $p_i(1-p_i)\le |p_i'(v)|$, coordinate differentiation and the two monotonicities give
$$
 f_N(v)(1-f_N(v))\le 2\big(\max_i\delta_i\big)f_N'(v). \tag{5}
$$

Choose a slice boundary $k\Delta$ uniformly among $k=0,\dots,N$. Work first backward from all sites there to time zero. Mark each site at this boundary by its own name. In reverse time query a recovery only when the site has a nonempty mark, and an arrow only when its destination has a nonempty mark. On presence of a recovery clear the mark. On presence of an arrow add the destination's marks to those of the source. These operations compute all sites reachable at the boundary from the origin. Starting with this set, explore forward from the boundary to $T$, querying recoveries at occupied sites and arrows from occupied sites. This determines $F$.

For a bit before the boundary its query requires a path from the bit's relevant site to the full boundary slice. For a bit after the boundary its query requires occupation from a subset of that full slice. On either side the probability at a slice endpoint is bounded by survival over the intervening duration from a single site, by time reversal for forward occupation and direct exploration for the other side. These bounds use the symmetric ordered arrow rates and the continuous-clock comparison with error $O(\Delta)$ above. Passing from within a single slice to its endpoint costs $O(\Delta)$ more by the probability of any clock there. Thus, uniformly in the bit and in $v$,
$$
 \max_i\delta_i\le
 \frac2T\int_0^T\theta_c(e^{-s}u)\,du+o(1),\qquad N\to\infty .
$$
Indeed the two sums of one-sided survival bounds are bounded by the full Riemann sum on each side. All errors may depend on $T$ and the finite box. Integrate (5) in log-odds form and let $N$ increase to obtain (4).

## 3. Explicit subcritical decay

For $t\ge1$,
$$
 \theta_c(t)\le20 t^{-\sigma}. \tag{6}
$$
For $t\ge 2^{12}$ choose $j=\lfloor(\log_2 t-12)/(4M+1)\rfloor$ and $r=2^{Mj}$. The spatial contraction in [Section 3 of the spatial expansion](EXACT.md) gives $\pi_c(r)\le2^{-j}$. By [the translation comparison, Section 6](polynomial.md), using $c\ge1/4$,
$$
 \theta_c(t)\le 4\pi_c(r)+2592\,r^4/t\le5\cdot 2^{-j}\le20 t^{-\sigma}.
$$
The remaining range is immediate. The bound also holds for smaller positive times. Thus $\int_0^T\theta_c(e^{-s}u)\,du\le80 T^{1-\sigma}$ and $f(s)\le40 T^{-\sigma}$. When $T^\sigma\ge80$, (4) yields $f(0)\le \exp(-s T^\sigma/320)$. Take increasing boxes and use nonexplosion to get
$$
 \theta_\lambda(T)\le \exp(-s T^\sigma/320)
 \qquad(0<s\le1/2,\ \lambda e^{2s}\le c,\ T^\sigma\ge80). \tag{7}
$$

## 4. Controlling the moving-box error

Fix $R\ge64$, write $q=4\lambda$, and take $t=R/(64(1+q))$. Counting ordered arrow walks from the origin gives
$$
 M_\lambda(t)\le(2R+1)^2\theta_\lambda(t)
                +\sum_{n>R}(qt)^n/n!.
$$
For every integer $n\ge R/4$, $(qt)^n/n!\le(\exp(1)/16)^n\le4^{-n}$. In particular the corresponding sum over $n\ge R/4$ is at most $2\cdot4^{-R/4}$.

Couple the full and cropped killed walks by the constant-$p$ rules. For the estimate run the full marked walk and auxiliary set also past any killing, ignoring the stopping rule. Walk jumps have total rate $q$. With probability at least $1-2\cdot4^{-R/4}$ there are fewer than $R/4$ jumps by time $t$. On that event every potential source of the auxiliary set, from a jump leaving the old site or a separate immigration, is within distance $R/4+1$ of the origin. For a site ever to be cropped, a descendant of some source must travel at least $R/4$ ordinary contact arrows by time $t$. The potential sources can be generated using only the walk, its marks and the extra immigration clocks, independently of the ordinary contact clocks. Their expected number is at most $2qt$. A union bound conditional on the source data and then integration therefore gives
$$
 0\le M_R(t)-M_\lambda(t)
 \le e^{(q-1)t}\,2(1+2qt)4^{-R/4}.
$$
The common clocks suffice until the first crop or killing. Consequently
$$
 M_R(t)\le(2R+1)^2\theta_\lambda(t)+4(1+R)e^{-R/4}. \tag{8}
$$

## 5. Error of the expansion

Set $\lambda=b_R$ and use the $t$ of Section 4. If $E_R\le1$ put $s=E_R/2$. Then $0<s\le1/2$ and $t^\sigma\ge640\log(4(2R+1)^2)>80$. Were $\lambda e^{2s}\le c$, (7) would give $(2R+1)^2\theta_\lambda(t)\le1/4$. In (8) the second term is smaller than $1/4$ for $R\ge64$, contradicting (3). This proves (2). All radii, constants and coefficients in this estimate can be determined without knowing $c$.

## 6. The first term

The companion [integer check](kinetic_first.py) gives these strict bounds on $b_1$.

| $p$ | Lower endpoint | Upper endpoint |
|---|---:|---:|
| $0$ | $0.351353912691$ | $0.351353912692$ |
| $1/2$ | $0.354563042096$ | $0.354563042097$ |
| $1$ | $0.359026597301$ | $0.359026597302$ |

For $R=1$ the 256 states have 51 orbits under the square symmetries. The matrix preserves functions constant on these orbits, checked on every row for its two coefficients in $\lambda$. The restricted matrix has the same spectral abscissa, since the nonnegative exponential has its maximum row sum on the constant input $\mathbf 1$, and restriction preserves that norm. Equivalently, average a nonnegative eigenvector for the spectral abscissa over the symmetries.

Write $A+\lambda B$ for this restriction multiplied by the positive denominator of $p$. For lower endpoint $a/b$ the integer check interpolates
$$
 51!\det\big(-A+x(-bA-aB)\big)
$$
at the 52 integers from zero to 51, using fraction-free elimination. All its coefficients are strictly positive. The parameter $\lambda=ax/(1+bx)$ ranges over $[0,a/b)$ on $x\ge0$, and positivity of the leading coefficient covers the endpoint. Hence the spectral abscissa cannot first reach zero in $[0,a/b]$. At the upper endpoint the determinant of $-(A+\lambda B)$ is negative. The intermediate value theorem gives the enclosures. The script also checks strict signed vector inequalities at both endpoints on the full 256 states. They are checks on the first term only and do not certify upper bounds for $c$.
