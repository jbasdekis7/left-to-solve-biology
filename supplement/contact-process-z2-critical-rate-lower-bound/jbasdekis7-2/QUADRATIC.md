# Exact quadratic rate for finite cluster tails near a directed growth surface

Use the strongly connected, finite-orbit contact process of [the directed scaling theorem](networks/WINDOW.md). All recovery rates and ordered arrow rates are positive on their respective orbits. At a fixed vector $p_*$ assume
$$
 r_{p_*}=0,\qquad \|P_{t_0}^{p_*}\|_{2\to2}<1
$$
for some $t_0>0$. Work in a sufficiently small compact neighborhood of $p_*$. Write $p$ for a rate vector, $r=r_p$ for its exponential population growth rate and $h=h_p$ for its eigenfunction normalized by maximum singleton value one. In particular $G_p h=r h$ and $\alpha N\le h\le N$, with $N(A)=|A|$ and uniform $\alpha>0$. See [the growth proof](networks/EIGEN.md).

For a finite nonempty start $A$, let $K$ count updates on occupied sources including blocked arrows, and let $B=\int_0^\infty|\xi_t|\,dt$. Take
$$
 W=aK+bB,\qquad a,b\ge0,\qquad a+b>0
$$
with fixed $a,b$. On survival put $W=\infty$. We determine the exponential rate for the **finite** part to second order on both sides of the surface. We also give uniform estimates for the moment generating function up to any fixed fraction of the limiting scaled rate.

## 1. Statements

Let $e$ range over updates at state $A$ with rates $q_e^p(A)$ and output $A^e$. Write
$$
 Q_p(A)=\sum_e q_e^p(A),\qquad C_p(A)=aQ_p(A)+bN(A),\qquad
 \Gamma_p(A)=\sum_e q_e^p(A)[h(A^e)-h(A)]^2.
$$
Use the positive continuous limits
$$
 (v_p,M_p)=\lim_{t\to\infty}
 \frac{e^{-rt}\mathbb E_p^A(\Gamma_p,C_p)(\xi_t)}{h(A)} . \tag{1}
$$
These are independent of $A$ by [the directed scaling theorem, Section 1](networks/WINDOW.md), since $C_p$ is a positive linear combination of the type counts $N_j$. The coefficients and limits are bounded above and away from zero locally.

Define the exponential moment boundary
$$
 \mathcal I_p=\sup\{u:\mathbb E_p^A[e^{u W};\, W<\infty]<\infty\}.
$$
For some $\zeta>0$, uniformly near the surface,
$$
 \boxed{\displaystyle
 \mathcal I_p=\frac{r_p^2}{2v_p M_p}+O(|r_p|^{2+\zeta}).} \tag{2}
$$
At $r_p=0$ the boundary is exactly zero. The boundary is independent of the finite nonempty start since any such configuration can reach any other by finitely many prescribed updates with positive probability. With $W=K$ it is the logarithm of the radius of the generating function of the finite update probabilities. On a transitive graph with one recovery rate and homogeneous ordered arrow rates, (2) applies also to the logarithm of the radius of the [first singleton return series](RENEWAL.md).

More generally let $\epsilon>0$ tend to zero and take any $p$ in this neighborhood with $\beta=r_p/\epsilon$ bounded. Write
$$
 s_*=\frac{\beta^2}{2v_p M_p},\qquad
 k_-(s)=\frac{-\beta-\sqrt{\beta^2-2v_pM_p s}}{v_p}.
$$
For bounded real $s$ with $s_*-s$ bounded below by a positive constant we have
$$
 \boxed{\displaystyle
 \frac{\log\mathbb E_p^A[e^{s\epsilon^2 W};\,W<\infty]}
      {\epsilon h_p(A)}
 = k_-(s)+O(\epsilon^\zeta).} \tag{3}
$$
The error is uniform over **all** nonempty finite $A$. The estimates depend on distance to the zero-growth surface through $r_p$ and allow arbitrary tangential approaches. The dependence on the moving parameters in the displayed constants is intentional. If $p\to p_*$ these constants converge.

For $W=B$ and negative $s$, the leading term of (3) for fixed $A$ recovers the infinite-horizon field limit in [the directed scaling theorem](networks/WINDOW.md). To include positive exponential moments we correct the generator on every nonempty state. A corrected oscillatory function supported on a bounded range of sizes gives the upper estimate on the point of divergence itself.

## 2. Power averaging at moving parameters

In (1) the error is $O((1+t)^{-\gamma})$ for some $0<\gamma<1$, uniformly in $p,A$. Here is the adaptation of [the power averaging proof](networks/RATES.md). We give details since the growth rate can have either sign.

Write $S_t=S_t^p$ for the semigroup of the process and $f=\Gamma_p$ or $C_p$. The normalized tests $g_t=e^{-rt}S_tf$ and $h$ have uniformly bounded ratio $g_t/h$ on nonempty sets. Both functions have additivity error on pairs of finite sets $A,D$ bounded in absolute value by
$$
 \sum_{x\in A,y\in D} J(x,y)
$$
for a nonnegative matrix $J$ of uniformly bounded $\ell^2$ norm, possibly depending on $p,t$. This is [Section 3 of the growth proof](networks/EIGEN.md) with the tests of [Section 1 of the scaling theorem](networks/WINDOW.md). Also $\|P_u^p\|\le C e^{-\kappa u}$ for some $\kappa>0$ uniformly, by the strict norm bound and continuity at $t_0$.

Choose a vertex orbit with representative $o$. From any $A$ select $n\ge c_1|A|$ distinct sites $y$ in that orbit at bounded directed distance from $A$, using bounded degree and the directed paths among the finitely many types. Isolate these sites individually at time $u\ge1$ by the events of [Section 1 of the power averaging proof](networks/RATES.md). In a fixed-radius ball suppress incident arrows except for a prescribed path in the first half-unit, protect the path then and $y$ throughout, and require all other sites in the ball to recover in the next half-unit. Thin to a common probability $q_u=e^{(r-C_1)u}$, possible for a sufficiently large fixed $C_1$ since the family of rates is compact and positive.

For $Z=\xi_u^A$ and $I$ the successful sites the expected interaction error in removing $I$ one site at a time is at most
$$
 \mathbb E \sum_{y\in I,z\in Z\setminus\{y\}} J(y,z)
 \le q_u\|J\|\|P_u^p\|\sqrt{n|A|}.
$$
Indeed conditional on each individual event the exterior law is dominated by the unconditioned process from $A$. The vector of exterior occupation probabilities is bounded by $(P_u^p)^\top1_A$. The same estimate uses $J^\top$ if needed.

Let $D_t$ be the width of the ratio interval for $g_t/h$. Its endpoints are nested by the eigenfunction identity. As in the cited proofs, expanding $g_{t+u}=e^{-ru} S_u g_t$ and $h=e^{-ru} S_u h$ on removing $I$ yields
$$
 D_{t+u}\le(1-c_2 e^{-C_1u})D_t+C_2 e^{-C_1u}e^{-\kappa u}.
$$
Indeed if the endpoints are $l_t,U_t$, the singleton improvements have factors $U_t h(\{o\})-g_t(\{o\})$ and $g_t(\{o\})-l_t h(\{o\})$, each multiplied by $e^{-ru}nq_u/h(A)\ge c_1 e^{-C_1u}$. Their sum uses $h(\{o\})\ge\alpha$. The two normalized errors use $e^{-ru}q_u=e^{-C_1u}$. Iteration with $u=\max(1,\log(1+t)/(2C_1))$ for $\lfloor t/u\rfloor$ steps proves the power bound. We can take any $0<\gamma<\min(1,\kappa/(2C_1))$.

## 3. A corrected exponential test

The generator with the reward included is
$$
 \mathcal D_s f(A)=
 \sum_e q_e^p(A)[e^{s\epsilon^2 a}f(A^e)-f(A)]
 +s\epsilon^2 b N(A)f(A).
$$
At any nonempty state the sign of $\mathcal D_s f$ for a real test equals the sign of $T_s f-f$, with
$$
 T_s f(A)=\frac{e^{s\epsilon^2a}\sum_e q_e^p(A) f(A^e)}
                    {Q_p(A)-s\epsilon^2 b N(A)} .
$$
The denominator is positive for bounded $s$ and small $\epsilon$. This kernel includes the reward at one update by integrating the exponential waiting time. At the empty state set $T_s f=f$.

For bounded complex $k$ and bounded real $s$, put
$$
 \begin{aligned}
 F_{k,s}&=\tfrac12 k^2\Gamma_p+s C_p,\qquad
 P(k,s)=\beta k+\tfrac12 k^2v_p+sM_p,\\
 g_{k,s}&=\int_0^T(1-t/T)e^{-rt}S_t F_{k,s}\,dt,\qquad
 f_{k,s}=\exp(\epsilon k h+\epsilon^2 g_{k,s}),\\
 T&=\epsilon^{-1/(1+\gamma)},\qquad \zeta=\gamma/(1+\gamma),
 \qquad E=\epsilon^\zeta=T^{-\gamma}=\epsilon T .
 \end{aligned}
$$
The unperturbed generator satisfies
$$
 G_p g_{k,s}=r g_{k,s}-F_{k,s}+\frac1T\int_0^T e^{-rt}S_t F_{k,s}\,dt .
$$
This follows by differentiating the semigroup on the starting state and integrating by parts. The functions in $F_{k,s}$ have uniformly bounded one-site changes by [the scaling argument](networks/WINDOW.md). Thus $g_{k,s}$ has one-site changes $O(T)$ by coupling the extra site and using $\sup_{t,x}e^{-rt}\mathbb E_p^{\{x\}} N(\xi_t)\le1/\alpha$. Since $g_{k,s}(\varnothing)=0$, its absolute value is $O(T h)$. The generator identities on bounded time intervals follow by linear pure birth domination and first-step conditioning.

We obtain the central estimate
$$
 \boxed{\displaystyle
 \frac{\mathcal D_s f_{k,s}(A)}{\epsilon^2 h(A)f_{k,s}(A)}
 =P(k,s)+O(E)}\quad(A\ne\varnothing). \tag{4}
$$
In fact at each update the exponent changes by $\epsilon k\,\Delta h+\epsilon^2(\Delta g_{k,s}+sa)$ with $|\Delta h|\le1$ and $|\Delta g_{k,s}|=O(T)$. Its exponential minus one is
$$
 \epsilon k\,\Delta h+
 \epsilon^2\left(\Delta g_{k,s}+sa+\tfrac12 k^2(\Delta h)^2\right)
 +O(\epsilon^2 E).
$$
Insert this into $\mathcal D_s$, use $G_p h=rh$, and add the holding-time term. After division by $\epsilon^2$ the result before normalizing by $h$ is
$$
 \beta k h+G_p g_{k,s}+F_{k,s}+O(E h).
$$
The term $r g_{k,s}$ is $O(E h)$ and the averaged term gives (4) by Section 2. All errors are uniform for bounded $k,s,\beta$.

## 4. Evaluation on the convergent side

For real $k$, if $P(k,s)$ is negative by more than the absolute error in (4), then $T_s f_{k,s}\le f_{k,s}$. Iterating and restricting to paths extinct by the $n$th update gives
$$
 \mathbb E_p^A[e^{s\epsilon^2 W};\,W<\infty]\le f_{k,s}(A)
$$
after passage to the limit. The value at the empty state is one.

Now suppose $s_*-s$ is bounded below by a positive constant. The derivative in $k$ of $P$ at the smaller real root $k_-(s)$ is negative and bounded away from zero. For sufficiently large fixed $C_3$, set
$$
 k_1=k_-(s)-C_3 E,\qquad k_2=k_-(s)+C_3 E,\qquad s'=s+E.
$$
Then $T_s f_{k_1,s}\ge f_{k_1,s}$ and $T_{s'} f_{k_2,s'}\le f_{k_2,s'}$. Also $f_{k_1,s}\le f_{k_2,s'}$ on every state, by the $O(T h)$ bound on the corrections and choosing $C_3$ large enough. At every nonempty state the kernel $T_s$ is at most $e^{-c_3\epsilon^2 E} T_{s'}$ entrywise for some uniform $c_3>0$. For $a>0$ use the exponential factor. For $b>0$ the denominators also give the bound since $Q_p/N$ is uniformly bounded.

Consequently the contribution from paths still alive at update $n$ to $T_s^n f_{k_1,s}(A)$ is at most
$$
 e^{-nc_3\epsilon^2 E} f_{k_2,s'}(A).
$$
Let $n\to\infty$. The extinct paths give the same finite-part expectation, which therefore lies between $f_{k_1,s}(A)$ and $f_{k_2,s'}(A)$. Taking logs proves (3).

## 5. The divergence side

Take
$$
 k_0=-\beta/v_p,\qquad \Delta=M_p(s-s_*).
$$
If $\Delta<-C_4 E$ with $C_4$ large enough, $P(k_0,s)=\Delta$ and (4) give finiteness by the upper test. To prove divergence take $\Delta>C_4 E$, increasing the constant as needed, with $s$ bounded. Then $s>0$. Choose
$$
 \omega=\sqrt{\Delta/v_p},\qquad k=k_0+i\omega,\qquad
 f=\operatorname{Re}f_{k,s}+\tfrac12 f_{k_0,s}.
$$
The complex function in this expression has modulus at most $f_{k_0,s}$, since
$$
 \operatorname{Re}g_{k,s}-g_{k_0,s}=
 -\tfrac12\omega^2 \int_0^T(1-t/T)e^{-rt}S_t\Gamma_p\,dt\le0 .
$$
Moreover $P(k,s)=\Delta/2$ is real. Hence
$$
 \frac{\mathcal D_s f}{\epsilon^2 h}
 \ge \tfrac12\Delta f + (\tfrac14\Delta-C_5 E) f_{k_0,s}. \tag{5}
$$
This is positive wherever $f>0$ on nonempty states.

To isolate a single positive portion set
$$
 \psi(A)=\omega\epsilon h(A),\qquad
 F(A)=1_{\{\pi\le\psi(A)\le3\pi\}}\max(f(A),0).
$$
For states in this band the phase of $f_{k,s}$ equals $\psi+O(E)$, and $|f_{k,s}|/f_{k_0,s}=1+O(E)$. In fact the imaginary part of $g_{k,s}$ is $O(\omega T h)$ and the real correction difference is $O(\omega^2 T h)$, so these errors are uniform even when $\omega$ tends to zero. Thus $f$ is strictly negative in fixed neighborhoods of the two band endpoints and strictly positive near $2\pi$. One update changes $\psi$ by at most $\omega\epsilon=o(1)$. From a state where $F>0$, every possible next state is therefore still in the band and has $F\ge f$. By (5) and positivity of the kernel this proves
$$
 T_s F\ge F
$$
on every state. The test vanishes at the empty set and at singletons. It is positive at some finite set, since one can grow along a connected sequence starting from one vertex, with $h$ tending to infinity in steps of at most one.

For fixed positive $\epsilon,\omega$ the test is bounded and supported on states with at most $3\pi/(\alpha\omega\epsilon)$ sites. From any such nonempty state the next updates can all be recoveries until extinction with a probability bounded below by $p_0>0$ depending on this size bound. Start where $F(A)>0$. Since $s>0$, the reward through update $n$ on the event still alive cannot exceed the total reward upon later extinction. Thus
$$
 0<F(A)\le T_s^n F(A)
 \le \frac{\|F\|_\infty}{p_0}
 \mathbb E_p^A[e^{s\epsilon^2W};\,K>n,\ W<\infty].
$$
The right side would tend to zero under finiteness. This proves divergence. With $\epsilon=|r_p|$ when $r_p\ne0$, these two signs establish (2). At $r_p=0$ take $\beta=0$ and let $\epsilon$ decrease to zero with a fixed positive $s$ for the same conclusion.

For $W=K$ the same lower test is valid if one kills the update chain at the first singleton encountered after its start in the band. Indeed the test already vanishes on singletons. Finishing with consecutive recoveries down to size one now shows that the exponential moment of the finite time to a singleton, counted in updates, diverges at this $s$. From a prescribed singleton one can grow into the positive part of the band without revisiting a singleton, by following a sequence of outward arrows. In the other direction, a finite first singleton return can be followed by immediate recovery with uniformly positive probability, so finiteness of the exponential moment of $K$ on extinction implies finiteness of the corresponding return moment. These arguments prove the assertion about [the return series](RENEWAL.md).

## 6. Tail laws

For clarity set $p\to p_*$ and $r_p/\epsilon\to \beta_0$ finite. Here $v=v_{p_*}$, $M=M_{p_*}$, $s_0=\beta_0^2/(2vM)$ and $h_*=h_{p_*}(A)$ with $A$ fixed. For every $x>0$,
$$
 \boxed{\displaystyle
 \frac1\epsilon\Pr_p^A(\epsilon^2 W>x,\ W<\infty)
 \ \longrightarrow\
 h_*\sqrt{\frac{M}{2\pi v}}
 \int_x^\infty y^{-3/2} e^{-s_0 y}\,dy .} \tag{6}
$$
To verify this, first $\epsilon^{-1}\Pr_p^A(W=\infty)\to h_*(\beta_0+|\beta_0|)/v$ by [the directed scaling theorem](networks/WINDOW.md), including the case $\beta_0=0$. Indeed at negative or zero growth there is extinction and at small positive growth the survival probability is asymptotic to $2r_ph_*/v$. For $u>0$, apply (3) with $s=-u$ and subtract the survival term. We obtain
$$
 \frac1\epsilon \mathbb E_p^A[1-e^{-u\epsilon^2 W};\, W<\infty]
 \longrightarrow h_*\sqrt{2M/v}\,[\sqrt{s_0+u}-\sqrt{s_0}].
$$
This is the integral of $1-e^{-uy}$ against the density in (6), as follows by differentiation in $u$ and the Gaussian integral. Weight the rescaled finite-part measures by $1-e^{-y}$. Their total masses and all their Laplace transforms converge by the last display and differences of that display. The continuity theorem for finite measures gives weak convergence. On $y>x$ the reciprocal of the weight is bounded, and the limit has no atom at $x$, proving (6).

In particular at $p_*$ the survival probability is zero and
$$
 \Pr_{p_*}^A(W>n)\sim h_*\sqrt{2M/(\pi v n)}.
$$
Here take $\epsilon=n^{-1/2}$ and $x=1$ in (6). Thus the critical power tail and the near-critical exponential rate in (2) apply both to the continuously accumulated population and to the update count including blocked arrows.
