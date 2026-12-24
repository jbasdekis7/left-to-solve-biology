# Finite-time growth at the critical rate

We use Sections 2–5 of the [quantitative two-cut argument](quantitative.md). Take unit recoveries and nearest-neighbor activation rate $c=\lambda_c$. Write
$$
 M(t)=\mathbb E_c^{\{0\}}|\xi_t|,\qquad X(t)=\int_0^t M(s)\,ds.
$$
For all sufficiently large $t$ there are constants $b_d>0$ with
$$
 X(t)\ \ge\
 \begin{cases}
 b_1 t\log t,&d=1,\\
 b_2 t\log\log t,&d=2.
 \end{cases}
$$
No asymptotic scaling assumption, sharpness theorem or claim of critical survival is needed.

## The two-cut estimate used here

Use independent translation-invariant measures $m,n$ at the bottom and top of a length-$T$ rate-$c$ Harris diagram. Empty sets can be discarded. Let $m_v=mP_v$ and $n_v=nP_{T-v}$ be the measures at an intermediate time $v$ from the bottom and top, respectively. Assume $m$ is supported on finite sets and all these measures have mass at most one on each one-site occupation. If
$$
 (m_v\times n_v)\{(A,B):A\cap B=\{0\}\}\ge b
$$
on a time interval of length $H\ge T/2$, the quantitative argument bounds $b$ by $C T^{-1/8}$ for $d=1$ and by $C(\log T)^{-1/8}$ for $d=2$. Indeed one can restrict the diagram to that interval and take its two endpoint measures. All hypotheses used in the two martingale estimates stay valid. The Cauchy lower estimate for pairs of unique cuts uses $b$ in place of the lower bound in (2). No stationarity of these measures is required.

## Uniform mass of nonempty intersections

Take $T>2$, $\mu=c/(1-1/T)>c$ and let $n$ be the upper invariant probability at $\mu$ divided by its one-site occupation probability. Set
$$
 m(F)=X(2T)^{-1}\int_0^T\sum_x\mathbb E_c^{\{x\}}F(\xi_r)\,dr.
$$
This measure has finite-set support. For $0\le v\le T$, the one-site mass of $m_v$ is $X(2T)^{-1}\int_0^T M(r+v)\,dr\le1$. The one-site mass of $n_v$ is at most one. This follows by slowing the rate-$\mu$ diagram by $c/\mu$ and adding the missing independent recovery marks.

For finite $A$, put $V(A)=n(B:B\cap A\ne\varnothing)$ and $D(A)=n(B:|B\cap A|=1)$. Then $G_cV=-D/T$ and $D\le V$ by the hit identity in Section 1. Since $V$ is bounded,
$$
 \mathbb E_c^{\{0\}}V(\xi_t)\ge e^{-t/T}
$$
by Dynkin's formula and Grönwall's inequality.

Fix $\delta=\min(1/2,1/(2c))$, so $c\delta\le1/2$. At any $v\in[\delta,T]$ use the two independent measures $m_{v-\delta}$ and $n_v$ just outside a short interval of length $\delta$. Denote the initial and terminal sets for that interval by $A$ and $B$, and put $L=|A\cap B|$. The first set is finite. Define a finite measure
$$
 d\omega=\frac{1_{\{0\in A\cap B\}}}{L}\,dm_{v-\delta}(A)\,dn_v(B),
$$
with the ratio taken to be zero for $L=0$. Its mass $a$ satisfies
$$
 \begin{aligned}
 a
 &=X(2T)^{-1}\int_0^T \mathbb E_c^{\{0\}}\!\left[n_v(B:B\cap\xi_{r+v-\delta}\ne\varnothing)\right]\,dr\\
 &=X(2T)^{-1}\int_0^T\mathbb E_c^{\{0\}} V(\xi_{r+T-\delta})\,dr
 \ \ge\ e^{-2}T/X(2T).
 \end{aligned}
$$
In the first equality translate both sets by the negative of each starting site. Summing over starts counts the $L$ common sites, canceling the denominator when $L>0$. The second equality uses graphical duality across time $T-v$. Also $\int L\,d\omega\le1$ by the one-site mass bounds.

## Forcing a single intersection in the short interval

Let $w(z)$ be the sum of $(c\delta)^k/k!$ over all nearest-neighbor walks of length $k\ge1$ from zero to $z$, summed over all $k$. The total is $e^{2dc\delta}-1$. Put
$$
 \Pi(A,B)=\sum_{x\in A,y\in B} w(y-x).
$$
This is finite because $A$ is finite. Translation invariance gives
$$
 \begin{aligned}
 \int\Pi\,d\omega
 &=\sum_z w(z)\sum_x\int
 \frac{1_{\{0\in A\cap B\}}}{L}
 1_{\{x\in A,\ x+z\in B\}}\,dm_{v-\delta}\,dn_v\\
 &=\sum_z w(z)\int
 1_{\{L>0,\ 0\in A,\ z\in B\}}\,dm_{v-\delta}\,dn_v
 \le e^{2dc\delta}-1.
 \end{aligned}
$$
The second equality translates each summand by $-x$ and sums the resulting common-site weights. All sums and integrals are nonnegative.

Given $A,B$, forbid every time-ordered sequence of one or more arrows from $A$ to $B$ during the short interval, ignoring recoveries. For any given length-$k$ walk the probability of such an arrow sequence is at most $(c\delta)^k/k!\le1/2$. This follows by counting tuples of strictly ordered distinct Poisson marks, including repeated uses of the same directed edge. The events of forbidding the walks are decreasing in the Poisson arrow sets, so the probability of all the prohibitions is at least the product of their individual probabilities. For a finite collection this is Harris's product inequality, obtained for instance by resolving each edge into dyadic time cells with independent occupied-cell indicators, requiring strictly increasing cells and passing to the limit. Then take an increasing exhaustion of all walks. Using $1-x\ge e^{-2x}$ for $0\le x\le1/2$ gives a lower bound $e^{-2\Pi(A,B)}$.

If $0\in A\cap B$, additionally require no recovery at zero and at least one recovery at every other common site. These independent restrictions have probability $e^{-\delta}(1-e^{-\delta})^{L-1}$. The descendants of $A$ at the end now meet $B$ exactly at zero. The conditional probability of this is therefore at least $\exp(-C_0 L-2\Pi)$ for a constant $C_0$ depending on $\delta$. Since $d\omega\le1_{\{0\in A\cap B\}}\,dm_{v-\delta}\,dn_v$, Jensen's inequality gives
$$
 (m_v\times n_v)\{A\cap B=\{0\}\}
 \ge\int e^{-C_0 L-2\Pi}\,d\omega
 \ge a\exp(-C_1/a).
$$
All constants are uniform in $T$ and $v$.

## Conclusion

Set $Y=X(2T)/T$. Since $a\le1$ and $a\ge e^{-2}/Y$, the increasing function $a\mapsto a e^{-C_1/a}$ gives a lower bound $e^{-C_2Y}$ on $[\delta,T]$, after increasing $C_2$ by a fixed amount. Comparing with the two-cut upper bounds gives $Y\gtrsim\log T$ in dimension one and $Y\gtrsim\log\log T$ in dimension two. Replacing $2T$ by $t$ proves the assertion.

The same lower bound holds, with a possibly different constant, for $\int_0^\infty e^{-s/t} M(s)\,ds$ since its contribution up to time $t$ is at least $e^{-1}X(t)$.
