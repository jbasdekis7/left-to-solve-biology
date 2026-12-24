# A susceptibility derivative and a moment bound

Use unit recovery, nearest-neighbor rate $\lambda$ on $\mathbb Z^d$ and the [two-cut notation](quantitative.md). Write
$$
 M_\lambda(t)=\mathbb E_\lambda^{\{0\}}|\xi_t|,\qquad
 \chi=\chi_\lambda=\int_0^\infty M_\lambda(t)\,dt.
$$
Suppose $0<\lambda<c$ and use the classical subcritical finiteness of $\chi$ (for example [Aizenman and Jung](https://arxiv.org/abs/math/0603227)). We consider $\lambda$ approaching $c$ from below. Then $\chi\to\infty$ by the two-rate identity. All implied constants below are independent of $\lambda$ in this limit.

**Theorem.** For some $\kappa>0$,
$$
 \chi+\lambda\chi'_\lambda\ \lesssim\
 \begin{cases}
 \chi^{17/9-\kappa},&d=1,\\
 \chi^2(\log\chi)^{-1/8}(\log\log\chi)^{-5/8},&d=2.
 \end{cases}
$$
Moreover,
$$
 \int_0^\infty t M_\lambda(t)\,dt\ \lesssim\
 \begin{cases}
 \chi^2/\log\chi,&d=1,\\
 \chi^2/\log\log\chi,&d=2.
 \end{cases}
$$

## Two subcritical rates

For any subcritical $r$ let $m_r$ be the singleton population integral in the two-cut proof, normalized by $\chi_r$. Put
$$
 Q(\lambda,\nu)=(m_\lambda\times m_\nu)(A\cap B=\{0\}).
$$
For $\lambda<\nu<c$ we claim
$$
 Q(\lambda,\nu)=\frac{\nu/\chi_\lambda-\lambda/\chi_\nu}{\nu-\lambda}. \tag{11}
$$
Indeed, for a finite initial set $A$ use
$$
 V_\nu(A)=m_\nu(B:A\cap B\ne\varnothing)
   =\frac1{\chi_\nu}\int_0^\infty\mathbb E_\nu^A|\xi_t|\,dt,\qquad
 D_\nu(A)=m_\nu(B:|A\cap B|=1).
$$
The second expression for $V_\nu$ follows by reversal and summation. In particular $V_\nu(A)\le |A|$ and $V_\nu(\{0\})=1$. First-step decomposition of the integrated population gives $G_\nu V_\nu=-|A|/\chi_\nu$. The recovery generator gives $-D_\nu$. Hence
$$
 G_\lambda V_\nu(A)
 =-\frac{\lambda |A|}{\nu\chi_\nu}
  -\left(1-\frac\lambda\nu\right)D_\nu(A).
$$
Integrate from a singleton at $\lambda$. On finite intervals linear pure birth domination justifies removal of a population cutoff, including the terminal term. As time tends to infinity that term goes to zero at least along a sequence since $\int M_\lambda(t)\,dt<\infty$. The drift terms pass by monotone convergence. As in (1) the integral of the expected $D_\nu$ equals $\chi_\lambda Q(\lambda,\nu)$. Rearrangement proves (11).

Both $\chi_\nu$ and $Q(\lambda,\nu)$ are continuous in the subcritical range. To see this, couple all rates in a compact subinterval using the arrows at the largest rate with independent uniform marks. For fixed starts and fixed finite times the finite descendants are almost surely locally constant as functions of the rate at a given deterministic rate, by the finite search. In the numerator of $Q$ sum and integrate over the two starts and times in two independent diagrams. The event indicator is bounded by that of both processes containing zero at the largest rate. Its integral is the square of the corresponding finite susceptibility. The same argument with one diagram applies to $\chi_\nu$. Dominated convergence proves continuity.

By symmetry (11) holds also for $\nu<\lambda$. Taking either limit proves differentiability and gives
$$
 p=Q(\lambda,\lambda)=\frac{\chi+\lambda\chi'_\lambda}{\chi^2}.
 \tag{12}
$$
Indeed the difference quotient of $1/\chi$ is determined by (11). This computation needs no differentiability assumption on the model. It concerns the derivative of susceptibility. The single-intersection formula of [Sturm and Swart, (1.25)](https://arxiv.org/abs/1110.4777) concerns the derivative of the exponential growth rate.

## Applying both time directions

Take $m=n=m_\lambda$ at the bottom and top of the rate-$\lambda$ diagram of length $T$. Both one-site masses are at most one since $m_\lambda P_s\le m_\lambda$. In particular $a_\delta(v)\ge a$ in the [crossing mass estimate](crossing.md), simply by the order of these measures. Removing the initial segment of length $s$ from the bottom population integral loses at most $s/\chi$ in the mass of a unique cut at zero. This follows from
$$
 \mathbb E_\lambda^{\{0\}} D_\lambda(\xi_t)
 \le\mathbb E_\lambda^{\{0\}} V_\lambda(\xi_t)
 =\frac1\chi\int_t^\infty M_\lambda(u)\,du\le1.
$$
Removing the remaining length $T-s$ from the top costs at most $(T-s)/\chi$ by symmetry. Thus the mass of a unique cut is at least $p-T/\chi$ everywhere.

The crossing mass is
$$
 a(T)=\frac1{\chi^2}\int_T^\infty(t-T)M_\lambda(t)\,dt.
$$
Indeed integrate the displayed formula for the expected $V_\lambda$ over times starting at $T$ and divide by $\chi$. Equivalently, sum over the two initial times and use graphical duality. All integrals are nonnegative and $a(T)\le1$. As another check, $M_\lambda(s+t)\le M_\lambda(s)M_\lambda(t)$ by the Markov property and a union bound, giving $a(0)\le1$ directly. With $T=\sqrt\chi$ the short-interval argument of the crossing mass proof gives $a(T)\lesssim1/\log T$ in dimension one and $a(T)\lesssim1/\log\log T$ in dimension two. This uses the lower bound $a(T)e^{-C/a(T)}$ on unique cuts, independent of $p$. Since $a(0)-a(T)\le T/\chi$, the second assertion follows.

If $p\le\chi^{-1/2}$ the derivative bounds follow at once from (12), with $\kappa$ sufficiently small. Otherwise take $T=\chi p/2\ge\sqrt\chi/2$. In dimension two, (10) with $b=p/2$ gives
$$
 p\lesssim (\log\chi)^{-1/8}(\log\log\chi)^{-5/8}.
$$
In dimension one the [smaller spatial boxes](tubes.md) give $p\lesssim T^{-\alpha}$ for $\alpha=1/8+\delta/16>1/8$, with $0<\delta<1$ the fixed displacement gain. This application uses only the one-site mass bounds and the uniform lower bound on unique cuts. Thus $p\lesssim\chi^{-\alpha/(1+\alpha)}$. Taking $\kappa=\alpha/(1+\alpha)-1/9$ proves the first assertion.
