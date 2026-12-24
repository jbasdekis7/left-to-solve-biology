# Smooth critical surfaces from exponentially accurate finite-time tests

Consider the finite-dimensional directed rate space of [the growth theorem](EIGEN.md). Fix a parameter $p_*$ with
$$
 r_{p_*}=0,\qquad \|P_T^{p_*}\|_{2\to2}<1
$$
for some $T>0$. A coordinate of $p$ can be a vertex orbit's recovery rate or an ordered edge orbit's arrow rate. Fix any such coordinate $\lambda$ and call the remaining coordinates $q$. Write $m_t(p)$ for the expected population at time $t$ from one fixed site.

**Theorem.** Near $p_*$ the survival threshold is a smooth graph $\lambda=\lambda_c(q)$ of Gevrey class two. On a sufficiently small compact parameter patch, for every multi-index $\alpha$ of order $k$,
$$
 |\partial_q^\alpha \lambda_c(q)|\le C^{k+1}(k!)^2 .\tag{1}
$$
The nearby roots $\lambda_n(q)$ of
$$
 m_{2n}(\lambda,q)=m_n(\lambda,q) \tag{2}
$$
converge to the threshold exponentially in $n$ in **every fixed derivative**. The same conclusions hold when $\lambda$ is a common factor on a nonempty collection of positive arrow rates, keeping the relative weights fixed or varying them smoothly by the polynomial parameterization $(\lambda,q)\mapsto(\lambda b_i(q),\ldots)$ with affine $b_i$. The Gevrey estimate bounds derivatives. It does not by itself give a convergent Taylor series.

There is also an expansion of the growth rate in all directions at a zero-growth point with a factorial remainder bound, proved in Section 5. We do not need differentiability of every order at an arbitrary positive growth rate.


## 1. The real approximation

By [the survival argument](SQUEEZE.md) and [strict derivatives](EIGEN.md), $r$ is $C^1$ locally, $\partial_\lambda r$ has strict constant sign, and survival occurs exactly where $r>0$. For recovery choose the decreasing orientation. Thus the zero set is a $C^1$ graph by the implicit function theorem. Monotonicity in the designated parameter identifies its value with the global threshold along that line.

Use a compact neighborhood satisfying (1) of [the exponential convergence proof](EXPONENTIAL.md). In that neighborhood
$$
 e^{-r_p t}m_t(p)=a_p(N)h_p(\{x\})+O(e^{-\eta t})
$$
uniformly in $p$, with the leading coefficient bounded away from zero. Here $x$ is the chosen starting site. For positive integers $n$ sufficiently large put
$$
 R_n(p)=n^{-1}\log(m_{2n}(p)/m_n(p)).
$$
Thus
$$
 |R_n(p)-r_p|\le C e^{-\eta n}/n .\tag{3}
$$

## 2. Complex neighborhoods of width proportional to inverse time

For any real center $p_0$ in this patch with $r_{p_0}=0$, the functions $m_n,m_{2n}$ extend holomorphically to a complex polydisc $\|z-p_0\|_\infty<c_0/n$, with a uniform bound there. We prove this using a change of the real rates, with a quadratic cost in the imaginary displacement.

At a real rate vector $w$ with $|r_w|n\le1$ write $H=h_w$. For a fixed $\sigma_0>0$ sufficiently small we first get
$$
 \sup_{0\le t\le 2n}\ \mathbb E_w^{\{x\}}\!\left[N(\xi_t)
 \exp\!\left(\frac{\sigma_0}{n^2}\int_0^t N(\xi_s)\,ds\right)\right]\le C .\tag{4}
$$
Indeed take $u(t)=a e^{-3t/n}/n$ with $a>0$ small. For
$$
 \exp\!\left(u(t)H(\xi_t)+\frac{\sigma_0}{n^2}\int_0^t N(\xi_s)\,ds\right)
$$
its drift divided by itself is at most
$$
 H(\xi_t)\left[-3u(t)/n+r_wu(t)+C_1u(t)^2+C_2\sigma_0/n^2\right].
$$
This follows by $G_w H=r_wH$, bounded one-site changes, total jump intensity at most $C N$ and $H\ge\alpha N$. First choose $a$ small, then $\sigma_0$ small relative to $a e^{-6}$. The drift is nonpositive on the stated interval. Localization and Fatou give expectation at most $e^{a/n}$. Subtract one and use $e^{uH}-1\ge u\alpha N$ with $u\ge a e^{-6}/n$ to get (4).

For actual rates $z_j$ in the complex polydisc use $w_j=|z_j|$ as the real rates. Here and below the indices $j$ run over individual rate classes. If using the common multiplier, take moduli after evaluating the polynomial parameterization. By local Lipschitz continuity of $r$, $|r_w|n\le1$ when $c_0$ is sufficiently small. Also
$$
 0\le |z_j|-\operatorname{Re} z_j\le C c_0^2/n^2 ,
$$
since the real base rates stay bounded away from zero.

Sum over finite ordered histories of occupied-source updates including blocked arrows, with their ordered event times through time $t$. Each update contributes its rate and the intervening holding factors include the final holding interval. The modulus of each density at complex rates is the density at $w$ multiplied by at most
$$
 \exp\!\left((C'c_0^2/n^2)\int_0^t N(\xi_s)\,ds\right) .
$$
Choose $C'c_0^2\le \sigma_0$. Multiplying by terminal population and using (4) gives pointwise absolute convergence with a common bound. Truncating the update count gives finite sums of holomorphic functions. Passing to the limit in the polydisc Cauchy formula by dominated convergence proves holomorphy and gives the required extension. Real equality follows by nonexplosion.

At the center both means are uniformly positive. Thus Cauchy estimates and a fixed reduction of the radius keep the means in right half-planes bounded away from zero throughout. Taking their logs gives holomorphic $R_n$ bounded by $C/n$ on $\|z-p_0\|_\infty<c_1/n$. Its first and second derivatives there, on a smaller such disc, are bounded by $C$ and $Cn$ respectively.

## 3. The finite-time roots

At every such center $\partial_\lambda R_n(p_0)\to\partial_\lambda r_{p_0}$ uniformly. Indeed use a real step $1/n^2$ in (3), the second derivative bound for $R_n$ and uniform continuity of the first derivative of $r$. Consequently $|\partial_\lambda R_n(p_0)|\ge a_0>0$ uniformly for large $n$. For $p_0=(\lambda_0,q_0)$ write
$$
 \Phi_n(v,w)=n R_n(\lambda_0+v/n, q_0+w/n).
$$
These functions have bounded derivatives through order two on a common fixed complex polydisc, $|\Phi_n(0,0)|\le C e^{-\eta n}$ and $|\partial_v\Phi_n(0,0)|\ge a_0$. Hence for $\|w\|_\infty<c_2$ there is a unique small holomorphic root $v_n(w)$ on a fixed disc in $v$. For instance take both radii small so the derivative in $v$ of $v-\Phi_n(v,w)/\partial_v\Phi_n(0,0)$ has modulus at most $1/2$. Make the $w$ radius smaller and $n$ large enough that this map takes zero into the concentric half-disc, and use uniform contraction.


In the original coordinates $\lambda_n(q)=\lambda_0+v_n(n(q-q_0))/n$ is real for real input by conjugation. By (3) and the strict derivative bound on $r$, at these real points it satisfies
$$
 |\lambda_n(q)-\lambda_c(q)|\le C e^{-\eta n}/n. \tag{5}
$$
The local definitions agree on the real patch after shrinking the common radii if necessary. Indeed the true graph has uniformly bounded first derivatives, so for a fixed sufficiently small horizontal radius $c_2/n$ every real solution near it obeying (5) lies in the uniqueness disc. Also every real solution in a fixed small neighborhood of the graph must satisfy (5), by (3).

## 4. Exponential approximation of all derivatives

Here is the complex-variable observation we need. If a holomorphic function on a unit polydisc in $d$ variables is bounded in modulus by one, and by $\delta<1$ on its real slice, then on a fixed smaller complex polydisc it is bounded by $\delta^{c_d}$ for a constant $c_d>0$. For one variable, apply the subharmonic maximum principle to $\log |f|$ on upper and lower half discs of radius $3/4$. On $|z|\le1/4$ the harmonic measure of the straight edge is bounded below by a positive constant. This follows by continuity, including at interior points of the straight edge where it is one, and positivity in the half disc. The two endpoints have harmonic measure zero. Repeat one coordinate at a time with the remaining coordinates real, taking the product of the one-variable exponents.

Apply this observation at each center to the difference $\lambda_{n+1}-\lambda_n$. It is bounded by $C/n$ on the common polydisc of radius $c_2/(2n)$, and by $C e^{-\eta n}/n$ on the real slice. Work on a slightly smaller patch to avoid domain edges. Thus on a disc of radius $c_3/n$ about the center it is bounded by $C e^{-\eta' n}/n$ for some $\eta'>0$. Cauchy's estimate yields
$$
 |\partial_q^\alpha(\lambda_{n+1}-\lambda_n)|\le C k!(C_4 n)^k e^{-\eta'n}/n .\tag{6}
$$
For each fixed $k$ the tail is exponentially small. Moreover $n^k e^{-\eta'n/2}\le k!(2/\eta')^k$. Summing (6) from a fixed sufficiently large starting index and applying Cauchy's estimate to the initial function proves (1) by uniform convergence of every derivative series.

## 5. Expansion of the growth rate at criticality

For any real zero-growth center $p_0$ on the patch there are homogeneous polynomials $A_{p_0,j}$ of degree $j$ such that for real $\|x\|_\infty$ sufficiently small and every $k\ge1$,
$$
 \left|r_{p_0+x}-\sum_{j=0}^{k-1} A_{p_0,j}(x)\right|
 \le C^{k+1} k!\|x\|_\infty^k .\tag{7}
$$
Indeed use the series for $r$ starting at a fixed $R_{n_0}$ and adding $R_{n+1}-R_n$ for $n\ge n_0$. Each difference $d_n$ has bound $C e^{-\eta' n}/n$ on a complex polydisc of radius $c_4/n$ about $p_0$ by Section 2, (3) and the observation in Section 4. Define each polynomial by summing the corresponding homogeneous Taylor terms, absolutely convergent by Cauchy's formula. The initial analytic term is harmless.

Put $z_n=2n\|x\|_\infty/c_4$. Each degree-$j$ term for $d_n$ has modulus at most $(C e^{-\eta'n}/n) z_n^j$, by one-variable Cauchy along the given direction. For $z_n\le1/2$ the tail from order $k$ is bounded by twice the same expression at $j=k$. For $z_n>1/2$, bound the first $k$ terms separately and also use (3) on the real input for $d_n$. Together these bounds are at most $(C e^{-\eta'n}/n)(4 z_n)^k$ after increasing $C$ and reducing $\eta'$ if needed. Summation as in Section 4 proves (7).


## 6. Finite polynomials of degree $O(n^3)$

Both calculations can be made with finite chain tests. We detail a polynomial version of (2). Choose a sufficiently small fixed real parameter box transverse to the surface, with $\lambda$ oriented toward survival, so the graph lies strictly between the ends of its $\lambda$ interval. Then there are positive integer constants $L_1,L_2,L_3,L_4$ with the following property.

Use the ball of undirected radius $L_1 n$ around $x$, and kill the entire process on the first birth outside the ball or on first exceeding $L_2 n^2$ occupied sites. The killed state is absorbing with population zero. Write $G_n(p)$ for this finite generator, $\Omega_n=L_3 n^2$, and $e_x$ for initial point mass on the singleton. Define
$$
 \begin{split}
 D_n(p)=\sum_{j=0}^{L_4 n^3}\frac{(2n\Omega_n)^j}{j!}\ e_x^\top
 \left[\left(I+\frac{G_n(p)}{\Omega_n}\right)^j
       -\left(I+\frac{G_n(p)}{2\Omega_n}\right)^j\right]N .
 \end{split}\tag{8}
$$
For all sufficiently large $n$, the **first root from the extinction side** on this interval converges exponentially to the threshold in every fixed derivative in $q$. With rational input and fixed relative weights this is a polynomial in the trial parameter of degree at most $L_4 n^3$ over the rationals. No claim of polynomial running time is implied. The state count can be very large.

To verify this, fix any large $A_0>0$. Uniformly on the part of the real box with $r\le 0$ and also on the small complex polydiscs of Section 2, choose the constants to give
$$
 |e^{-2n\Omega_n}D_n-(m_{2n}-m_n)|\le C e^{-A_0 n} . \tag{9}
$$
For the polydiscs we may reduce $c_0$ throughout. For real rates with $r\le0$, the same supermartingale proof as Section 2 works since it used only $r\le1/n$.

Under the real moduli $w$ of Section 2, stopping its exponential test at first population above $L_2 n^2$ or time $2n$ gives probability at most $C e^{-a e^{-6}\alpha L_2 n}$ of exceeding that size. Exiting the ball requires an ordered path of at least $L_1 n$ arrows, so its probability by $2n$ is at most $(2e B/L_1)^{L_1 n}$ with $B$ a common bound on outgoing rate per site. Both exponents can be made arbitrarily strong. The modulus of the omitted contribution to a mean is bounded by the expectation under $w$ of terminal population times the exponential cost in Section 2 on these events. By Cauchy–Schwarz this loses only a factor $C n$ and halves the probability exponent. Indeed the second moment of that weighted population is at most $C n^2$ by the same exponential test, using $H\ge\alpha N$ and $2C' c_0^2\le\sigma_0$. This proves (9) up to the time discretization.

Choose $L_3$ sufficiently large that $\Omega_n$ bounds the sum of absolute update rates at each state in the finite chain on these parameter sets. Both matrices in (8) have absolute row sums at most three. Uniformization at the same Poisson mean $2n\Omega_n$ would give the difference of the two killed means exactly if the series had no cutoff. The remaining absolute tail is at most
$$
 2 L_2 n^2 \sum_{j>L_4 n^3}(6 L_3 n^3)^j/j!,
$$
which is exponentially small in $n^3$ for large enough $L_4$. This proves (9).

The proof gives the same absolute error for each of the two approximating means separately. On the real part with $r\le0$, choose $A_0>2\sup|r|+\eta+1$ over the box. By Section 1 both exact means are bounded below by a fixed positive constant times $e^{2nr}$. Thus the normalized log ratio of the approximations still satisfies (3) there. On the complex polydiscs, the approximations are bounded away from zero after the fixed shrinkage used for $R_n$ and their normalized log ratio differs from $R_n$ by $O(e^{-A_0 n}/n)$. The root construction and all derivative estimates of Sections 3 and 4 therefore hold for (8). On the extinction side, (3) for the approximations rules out any other earlier root since all such roots must lie within $C e^{-\eta n}/n$ of the true graph. If the constructed root lies on the survival side, the entire segment from the threshold to it is already within the uniqueness disc. This proves the asserted selection rule.

These estimates give rates with constants depending on the neighborhood and its norm bound. For bracketing with a specified error independently of unspecified asymptotic constants one can use [the two finite-time inequalities](SQUEEZE.md) when their operator data are supplied.
