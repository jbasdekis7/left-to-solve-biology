# A direct one-dimensional susceptibility exponent above 5/4

Write $h=1-\lambda/c$ for the relative distance below the survival threshold in the one-dimensional nearest-neighbor contact process, with unit recovery. The preceding [population](POWER-1D.md), [interval hit](TRANSFER-1D.md) and two-rate arguments imply that for some $\kappa>0$,
$$
 \chi_\lambda\gtrsim h^{-5/4-\kappa}.
$$
The key is to integrate the quadratic variation for a fixed terminal target **before** averaging over targets. One can bound the mass of relevant targets by the interval estimate.

## Fixed terminal targets

Use the notation of the interval hit proof. In a rate-$\lambda$ diagram of length $T$, write $\mu_s$ and $\nu_s$ for the translation-invariant moving measures at time $s$. Assume that $\mu$ is supported on finite sets and both one-site masses are bounded by one. Write $a$ for the crossing mass and $b(s)$ for the mass of a unique cut at zero. Fix a terminal cut time $u<T$. For $s<u$ and sets $A,B$, with $A$ finite, put
$$
 d_i(A,B;s)=\Pr_\lambda(A\cap B^*_{s}=\{i\}),
$$
where $B^*_{s}$ is the set of ancestors at $s$ of $B$ placed at $u$. In particular $d_i=0$ unless $i\in A$. Averaging gives
$$
 \int d_0(A,B;s)\,d\mu_s(A)\,d\nu_u(B)=b(s).
$$
We claim
$$
 \int_0^u\int d_0(A,B;s)^2\,d\mu_s(A)\,d\nu_u(B)\,ds\le a. \tag{1}
$$

To verify this, first fix a finite initial set $A_0$ at time zero and an arbitrary terminal $B$ at time $u$. The conditional hit probability of $B$ given the forward process through $s$ is a bounded martingale. At a recovery of an occupied site $i$ in state $A$ its decrement is exactly $d_i(A,B;s)$ by additivity. The expected integral of the sum of squares of these decrements is at most the probability of the terminal hit by the square martingale identity. As in the [slab variance proof](blocks.md), stopping at population cutoffs and removing them by nonexplosion proves the identity also for infinite $B$.

Integrate over $B$ against $\nu_u$ and over $A_0$ against $\bar\mu$, the restriction of $\mu$ to finite sets with minimum zero. The terminal hit mass is $a$, by the anchored translation formula. For each $s$, translating the full term indexed by $i$ by $-i$ changes the integrand to the one at zero, leaves $\nu_u$ invariant and changes the initial measure to the translate of $\bar\mu$. Summing those translates recovers $\mu$. All sums involve nonnegative terms, proving (1).

## The relevant target mass

Take $u=3T/4$, $T/4\le s\le T/2$, and let $hT$ be bounded as $T$ grows. Write $m(t),\theta(t),D(t)=m(t)\theta(t)^2$ for the **critical** quantities. Section 1 of the interval hit proof applies at $u$ with $b=T/4$, $R=(1-h)b$, $r=R/16$. The comparison (C) in the population proof implies $m(T)\le C m(r)$. Consequently for
$$
 I=[-J m(T),Jm(T)]\cap\mathbb Z,\qquad J=\lceil C_*\log T\rceil,
$$
covering $I$ by $O(J)$ intervals gives
$$
 \nu_u(B:B\cap I\ne\varnothing)\le C J/\theta(T). \tag{2}
$$
For targets avoiding $I$, dropping all constraints except $0\in A$ and the existence of a path from zero to some $x\in B$ yields
$$
 \int_{B\cap I=\varnothing} d_0\,d\mu_s\,d\nu_u
 \le \sum_{|x|>Jm(T)} \Pr_\lambda^{\{0\}}(x\in\xi_{u-s})
 \le C m(T)e^{-c_1 J}\le T^{-3}. \tag{3}
$$
The first inequality uses both one-site bounds. For the second use the critical horizontal crossing bound $H(m(T),2T)\le1-q$ along alternate disjoint strips and sum the geometric series. Choose $C_*$ sufficiently large.

Suppose $b(s)\ge p_0$ throughout this range. Apply Cauchy to $d_0$ on $0\in A$, $B\cap I\ne\varnothing$ and integrate over $s$. Equations (1)–(3) give
$$
 (p_0-T^{-3})_+^2\le\frac{C a\log T}{T\theta(T)}.
$$
Section 1 of the interval hit proof also gives $a\le C/D(T)$. Indeed at $s=T/2$ that proof uses a scale $r$ comparable to $T$, so $D(T)\le C D(r)$ by (C) and monotonicity of $\theta$. Thus
$$
 p_0\le T^{-3}+\frac{C\sqrt{\log T}\,m(T)^{1/4}}{\sqrt T\,D(T)^{3/4}}
 \le T^{-3}+C\sqrt{\log T}\,T^{-1/4-\delta/4-3\varepsilon/4}. \tag{4}
$$
Here $m(T)\le C T^{1-\delta}$ by (C), while $D(T)\ge c_2 T^\varepsilon$ by the population proof. Decreasing the positive exponents if necessary, (4) gives $p_0\le C T^{-\alpha}$ for some $\alpha>1/4$.

In the [two-rate proof](quantitative.md) $T=(1+h)/(4h)$ and the lower bound on unique cuts is a constant multiple of $T/\chi_\lambda$. Hence $\chi_\lambda\gtrsim h^{-1-\alpha}$ as claimed.

## Uniform variant for the derivative

For the [subcritical derivative formula](differential.md) $p=(\chi+\lambda\chi'_\lambda)/\chi^2$, the same rate may be used at both ends and unique cuts have mass at least $p/2$ on the entire horizon $T=\chi p/2$. There need be no bound on $hT$. The dichotomy of Section 2 in the interval hit proof works here. If $a(T)\le C T^{-2}$ in the low-probability strip case then $p/2\le a(T)$ suffices. Otherwise put $U=T/(10\log T)$ and use the same two initial measures on the shorter horizon $U$, where the lower bound $p-U/\chi\ge p/2$ still holds. All crossing and population bounds in that section hold uniformly up through $U$. Repeat (1)–(4) at the actual rate $\lambda$ with this horizon and the corresponding scale $m_\lambda$, survival $\theta_\lambda$ and $D_\lambda$. For (2) apply the wall estimate at $r=U/64$ with the rate itself and without added recoveries. In (3) the uniform horizontal bound is available at $U$. Thus $p\lesssim T^{-\alpha}$ after decreasing $\alpha$ slightly, still with $\alpha>1/4$. Bounded $T$ gives $p\lesssim1/\chi$ immediately. Substituting $T=\chi p/2$ yields
$$
 \chi+\lambda\chi'_\lambda\lesssim\chi^{2-\alpha/(1+\alpha)}
 \quad\text{with }2-\alpha/(1+\alpha)<9/5 .
$$
