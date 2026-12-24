# From interval hits to a bound on all crossing masses

Use the one-dimensional notation $m(r), \theta(r), D(r)=m(r)\theta(r)^2$ of [the population bound](POWER-1D.md). Here $m(r)$ is a length. Denote the initial measures by $\mu,\nu$ to distinguish them from that length. As in the two-cut proof, work over a horizon $T$ at $0\le\lambda\le c$, with independent initial measures at opposite ends. Assume spatial translation invariance, support of $\mu$ on finite sets and one-site masses at most one for $\mu_s=\mu P_s^\lambda$ and $\nu_s=\nu P_{T-s}^\lambda$ throughout. Write $a$ for the crossing mass, so at every deterministic cut time $s$,
$$
 a=\int\frac{1_{\{0\in A\cap B\}}}{|A\cap B|}\,d\mu_s(A)\,d\nu_s(B),
$$
with zero value for an empty intersection. We show a power upper bound on $a$ with no excessivity assumption.

## 1. An interval estimate and direct transfer

Put $R=16r$ and $I=[-m(r),m(r)]\cap\mathbb Z$. At the critical rate $c$, for every deterministic initial set $A$,
$$
 \Pr_c^A(0\in\xi_{2R})\ge c_1\theta(R)\Pr_c^A(\xi_R\cap I\ne\varnothing). \tag{1}
$$
To see this, require the walls and horizontal crossings of the gluing argument in Section 2 of the population proof, the indicated arrival in $I$ at time $R$, and a reverse arm from $(0,2R)$ to time $R$. A path reaching $I$ at $R$ either encountered a wall on the way, or stayed between them throughout the first interval. In the latter case a rightward crossing in that first interval takes it to the right wall by $R$. The reverse arm may be taken between the walls, following a wall on its first encounter in reverse. Requiring both horizontal directions during the second interval connects that reverse arm backward to both walls. Hence there is a path to $(0,2R)$. Association gives (1). The argument allows infinite $A$ by increasing finite approximations. All additional wall and crossing events have probabilities bounded below by fixed positive constants.

Let $h=1-\lambda/c$ and suppose $h\le1/2$. Slow the entire critical diagram by the factor $1-h$ so its arrows have rate $\lambda$ and its recoveries have rate $1-h$. The two intervals now have length $b=R/(1-h)$. Add independent recoveries of rate $h$. The probability of arrival in $I$ at $b$ before the addition is at least the arrival probability after it. On the other hand a selected witnessing path to $(0,2b)$ before the addition survives those marks with probability $\exp(-2bh)$. A finite backward search from the endpoint makes the choice measurable. Applying (1) before adding the marks gives
$$
 \Pr_\lambda^A(0\in\xi_{2b})\ge c_1e^{-2bh}\theta(R)
          \Pr_\lambda^A(\xi_b\cap I\ne\varnothing). \tag{2}
$$

For $s=T/2$ and $2b\le T$, integrate (2) over $\mu_{s-b}$. The left side is at most one. Apply the same argument backward to $\nu_{s+b}$. The result is
$$
 \mu_s(A:A\cap I\ne\varnothing),\ \nu_s(B:B\cap I\ne\varnothing)
 \le C e^{2bh}/\theta(R).
$$
By summing the ratio defining $a$ over sites of $I$, translation invariance gives
$$
 |I|a\le\int 1_{\{A\cap B\cap I\ne\varnothing\}}\,d\mu_s\,d\nu_s
       \le C e^{4bh}/\theta(R)^2 .
$$
The doubling estimate in Section 2 of the population proof and $|I|\ge m(r)$ yield
$$
 a\le C e^{4bh}/D(r).
$$
In particular, if $hT$ is bounded, take $b=T/2$, $r=(1-h)T/32$. The positive exponent $\varepsilon$ from the bound on $D$ gives
$$
 a\le C T^{-\varepsilon}. \tag{3}
$$
In this direct estimate $C$ may depend on an upper bound on $hT$.

## 2. A uniform version without a rate condition

For all rates $0\le\lambda\le c$ and all sufficiently large $T$ one has
$$
 a\le C (\log T/T)^{\varepsilon} \tag{4}
$$
after possibly decreasing the positive constant $\varepsilon$. We give the details because the large horizon of a derivative estimate need not satisfy the condition in Section 1.

First, $a\le M_\lambda(T)=\sum_y\Pr_\lambda^{\{0\}}(y\in\xi_T)$ by the one-site mass bounds and a union bound on the possible ending site of a path through zero at the bottom. Rates $\lambda\le\lambda_0=\min(c/2,1/4)$ therefore give $a\le e^{-T/2}$ by linear birth-death domination. Consider $\lambda\in[\lambda_0,c]$ henceforth.

Use the quantities $m_\lambda(t),H_\lambda,V_\lambda,w_\lambda$ defined exactly as in the crossing and tube proofs but at rate $\lambda$. All purely geometric and association arguments are rate-independent. The high-probability finite-size test still rules out simultaneously large $H_\lambda(2m,t),V_\lambda(m,2t)$ by domination by the critical diagram. Also $m_\lambda(t)$ tends to infinity uniformly in these rates. Indeed horizontal trials at the fixed lower rate suffice at any bounded width, and the vertical probabilities there are bounded above by the corresponding critical values. The contraction for $w_\lambda$ in the tube proof is uniform. In that proof $w_\lambda(1)\ge w_{\lambda_0}(1)>0$ supplies all the uniform moment bounds, and a high-probability construction at any of these rates gives one at the critical rate using the very same boxes and slopes. That construction was ruled out by continuity below $c$.

Choose a small fixed $\eta$ such that $9\eta+4\eta/(1-\eta)<1/2$. Let $t_0$ be a sufficiently large uniform starting scale and put $U=T/(10\log T)$. There are two cases.

* Suppose for some $t\in[t_0,U]$, with $m=m_\lambda(t)$, both $H_\lambda(m,t)$ and $V_\lambda(3m,t)$ are below $\eta$. By the second finite-size calculation in the crossing proof, from a full strip of width $m$ the expected number of strips reached at time $t$ is below $1/2$. For every shorter elapsed time the same calculation with the three central strip probabilities bounded by one and the other strips bounded by alternate horizontal crossings gives an expectation at most $3+4\eta/(1-\eta)$. Iterate by independent slabs to get
$$
 M_\lambda(T)\le C(m+1)\,2^{-\lfloor T/t\rfloor}.
$$
Here $m\le C(t+1)$ uniformly. If necessary this follows directly by testing the definition of $m_\lambda(t)$ at a sufficiently large mesh multiple of order $t$. A horizontal crossing of distance $17m/20$ within time $t/32$ has probability at most $(ct/32)^{17m/20}/(17m/20)!$ by ordered outward arrows, which is less than $e^{-t/64}$ when the multiple is large. The latter is a lower bound on the vertical probability from a single recovery-free site. Thus this case gives $a\le C T^{-2}$.

* Otherwise the low-probability finite-size test is excluded by assumption at every $t\in[t_0,U]$. Both finite-size bounds in the critical crossing proof are now available uniformly on that range. Consequently (A) and (B) of the population proof hold there with fixed positive constants. The comparisons (C) hold whenever both participating scales are in the range. For its upper comparison, the uniform contraction of $w_\lambda$ applies even outside the range, and only the two endpoint comparisons to $m_\lambda$ are needed. For the lower comparison use the two crossing bounds at $t$ and $Kt$.

We spell out the scope of the second case. The doubling bound for $\theta_\lambda(v)$ requires only the crossing estimates at $v/16$. Thus it holds throughout $[16t_0,U]$ with the same positive constant. In the proof of the population inequality
$$
 D_\lambda(Nr)\ge c_2\log(N)D_\lambda(r),\qquad
 D_\lambda(v)=m_\lambda(v)\theta_\lambda(v)^2 ,
$$
only scales between $t_0$ and $Nr$ are needed when $r\ge16t_0$ and $N$ is fixed sufficiently large. In particular the longer blocking scale $K^{\lceil\log_2(J+3)\rceil}r$ is at most $Nr$ for this choice of $N$. The estimates involving $\theta_\lambda$ use doubling at arguments between $r$ and $Nr$. Take $N$ fixed so the factor on the right is at least two. Iteration from the compact initial range $[16t_0,16Nt_0]$, where $\theta_\lambda(v)\ge e^{-v}$, gives $D_\lambda(v)\ge c_3 v^{\varepsilon}$ uniformly up through $U$.

Use the wall argument (1) now at rate $\lambda$ itself, at scale $r=U/32$ and $R=16r$. It is justified by the same crossing bounds and has uniform constant. Integrating at the middle of the horizon as in Section 1 yields $a\le C/D_\lambda(r)$, proving (4). No estimate on the dependence of a correlation length on $\lambda$ was used.

For the two normalized population integrals in the [moment formula](differential.md), use $a(0)\le a(T)+T/\chi$ and take $T=\chi^{1/(1+\varepsilon)}$. Equation (4) gives
$$
 \int_0^\infty t M_\lambda(t)\,dt\ \lesssim\
 \chi^{2-\varepsilon/(1+\varepsilon)}(\log\chi)^\varepsilon.
$$
