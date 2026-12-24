# Near-critical estimates from a comparison with population size

Use a unit-recovery contact process on an infinite connected vertex-transitive graph of degree $D$. All ordered edges have rate $\lambda$. Write $c$ for the global survival threshold and start at one site unless otherwise indicated. Let
$$
 r=\lambda/c-1,\quad \theta_\lambda(t)=\Pr_\lambda(\xi_t\ne\varnothing),
 \quad \rho_\lambda=\lim_{t\to\infty}\theta_\lambda(t),\quad
 \chi_\lambda=\mathbb E_\lambda\int_0^\infty|\xi_t|\,dt.
$$
For a field intensity $a>0$, the probability of seeing at least one independent rate-$a$ mark on an occupied site before extinction is
$$
 Q_\lambda(a)=1-\mathbb E_\lambda\exp\left(-a\int_0^\infty|\xi_t|\,dt\right).
$$
The exponent is $-\infty$ on survival.

Use the critical function $h$ from [the harmonic construction](GROWTH.md) and assume we know
$$
 \alpha |A|\le h(A)\le|A|,\qquad
 |N_\ell(A)|\ge(2/\alpha)|A|
 \tag{1}
$$
for some $\alpha>0$, some positive integer $\ell$ and all finite $A$. Here $N_\ell$ is the closed distance-$\ell$ neighborhood. Examples are [regular trees times finite transitive graphs](TREE.md) and [graphs passing an operator test](OPERATOR.md). Fix an upper bound $U\ge c$. For $|r|\le1/8$ we obtain
$$
 \begin{aligned}
 \chi_\lambda &\asymp 1/|r| &&(r<0),\\
 \rho_\lambda &\asymp r &&(r>0),\\
 Q_\lambda(a)&\asymp r+\sqrt{r^2+a} &&(0<a\le1).
 \end{aligned} \tag{2}
$$
Here $\asymp$ means both inequalities up to strictly positive factors independent of $r,a$. The constants can be computed from $D,\alpha,\ell,U$. The field estimate includes $r=0$ and both sides of the transition. The lower bounds will use only properties of $h$ valid on every such transitive graph, without (1).

## 1. Loss and fluctuation

For a finite set let
$$
 L(A)=\sum_{x\in A}(h(A)-h(A\setminus\{x\})),\qquad
 \Gamma_\lambda(A)=\sum_B q_\lambda(A,B)(h(B)-h(A))^2
$$
with $q_\lambda$ the jump rates. The critical function is normalized to one on singletons and zero at the empty set. Its single-site increments belong to $[0,1]$ and decrease with the base set by additivity of the graphical construction. Adding back the points one at a time thus gives $0\le L(A)\le h(A)$. By critical harmonicity the rate-weighted sum of the birth increments at $\lambda$ is $(1+r)L$. It follows that
$$
 G_\lambda h=rL,\qquad
 G_\lambda h^2=2rhL+\Gamma_\lambda,\qquad
 \Gamma_\lambda\le(2+r)L\le3h. \tag{3}
$$
In particular
$$
 e^{-r_- t} h(A)\le\mathbb E_\lambda h(\xi_t^A)
 \le e^{r_+ t}h(A),\qquad
 r_-=\max(-r,0),\quad r_+=\max(r,0).
$$
All moment identities at bounded stopping times follow by localization and domination by linear pure birth. The lower estimate already gives $\chi_\lambda\ge1/|r|$ for $r<0$. The [exponential chord](GROWTH.md) gives $\rho_\lambda\ge r/(1+r)$ for $r>0$.

We need a lower bound on the **recovery part** $\Gamma_{\rm rec}$ of the fluctuation, averaged over a short delay. Put
$$
 V=\sum_{j=0}^{\ell}D^j,\quad
 p=4^{-\lceil2(\ell+1)(1+4DU)\rceil}(1+4D\ell)^{-\ell}3^{-\ell},
 \quad b=p/(4V).
$$
For $1\le s\le2$,
$$
 \mathbb E_\lambda L(\xi_s^A)\ge
 \mathbb E_\lambda\Gamma_{\rm rec}(\xi_s^A)\ge b |A|. \tag{4}
$$
The first bound holds pointwise. For the second, repeat the [isolated path experiment in Section 2](TREE.md). We have $1/(2D)\le\lambda\le2U$, giving the displayed lower probability $p$ for each event isolating a path of length at most $\ell$ and leaving only its last site occupied on that path. If $g_y$ denotes the expected increment of adding $y$ to the ordinary state at time $s$, the contribution to the expected recovery variance at $y$ is at least $p g_y^2$. Summing the increments over $F=N_\ell(A)$ gives
$$
 \sum_{y\in F}g_y\ge h(F)-\mathbb E_\lambda h(\xi_s^A)
 \ge (2-e^{1/4})|A|\ge |A|/2 .
$$
Cauchy–Schwarz with $|F|\le V |A|$ proves (4).

## 2. Below the threshold

If $r<0$, integrate the first identity in (3) and use (4) at time $s+1$ conditional on the state at time $s$. This gives
$$
 b\chi_\lambda\le \mathbb E_\lambda\int_0^\infty L(\xi_s)\,ds\le 1/|r|.
$$
Also $\mathbb E_\lambda h(\xi_2^A)\le(1-b|r|)h(A)$ by integrating (4) over $[1,2]$. Iterating and using the nonpositive drift for the time left over yields
$$
 M_\lambda(t)=\mathbb E_\lambda|\xi_t|
 \le \alpha^{-1}(1-b|r|)^{\lfloor t/2\rfloor}.
$$
For example $\theta_\lambda(t)\le M_\lambda(t/2)\theta_c(t/2)$ by additivity and monotonicity. The critical time bound in [the variance proof](TREE.md) applies with the constants from (1).

## 3. At and above the threshold

Take $0\le r\le1/8$ and $z\ge2$. Write $Z_s=h(\xi_s)$ and stop at $S=t\wedge\tau_z$, where $\tau_z$ is the first time $Z_s\ge z$. Apply (4) conditional on the state at $u<S$, integrate the delay over $[1,2]$, and use the second identity in (3). As in [the stopped variance proof](TREE.md),
$$
 b\,\mathbb E_\lambda\int_0^S |\xi_u|\,du
 \le \mathbb E_\lambda\int_0^{S+2}\Gamma_\lambda(\xi_v)\,dv
 \le (z+1+9)\mathbb E_\lambda Z_S .
$$
Indeed each $v$ has weight at most one in the delayed integral. The integral up to $S$ is bounded in expectation by $\mathbb E Z_S^2$, since $2rhL$ is nonnegative. The overshoot is at most one. For the two further units use $\Gamma_\lambda\le3h$ and expected growth by at most $e^{1/4}<3/2$.

Set $K=6/b$. For $Krz\le1/2$ the first identity of (3) now yields
$$
 \mathbb E Z_S\le 1+rKz\mathbb E Z_S\le2
$$
where the final bound follows by rearranging the first inequality. Consequently as $t\to\infty$,
$$
 \Pr_\lambda(\tau_z<\infty)\le2/z,\qquad
 \mathbb E_\lambda\int_0^{\tau_z}|\xi_s|\,ds\le 2Kz. \tag{5}
$$
On survival the process must reach the level $z$ since otherwise the last integral would be infinite. Take $z=1/(2Kr)$ when $0<r\le1/(4K)$, and use the trivial probability bound for larger $r$. This proves $\rho_\lambda\le 4Kr$ for $r>0$ and also gives extinction when $r=0$.

## 4. External field

For $r\ge0$ use (5) to obtain
$$
 Q_\lambda(a)\le 2/z+2aKz \qquad (z\ge2,\ Krz\le1/2).
$$
With $z=(2Kr+\sqrt a)^{-1}$, the right hand side is at most $4Kr+(2+2K)\sqrt a$ whenever $z\ge2$. Otherwise that bound already exceeds one. For $r<0$, use monotonicity in the rate and the susceptibility estimate to get
$$
 Q_\lambda(a)\le\min\big((2+2K)\sqrt a,\ a/(b|r|)\big).
$$

For a lower estimate let $s>0$ solve $r_- s+5s^2=a$. In particular $s\le1$. For $|x|\le1$ we have $e^{-s x}\le1-sx+\tfrac32s^2 x^2$. Using (3),
$$
 G_\lambda e^{-s h}(A)\le e^{-s h(A)}[-srL(A)+\tfrac32 s^2\Gamma_\lambda(A)]
 \le a|A|e^{-s h(A)} .
$$
Thus $\exp(-s h(\xi_t)-a\int_0^t|\xi_u|\,du)$ is a bounded supermartingale. It tends to the no-mark weight on extinction, and to zero on survival. From a singleton this proves
$$
 Q_\lambda(a)\ge1-e^{-s}\ge s/2
 =\frac{a}{r_-+\sqrt{r_-^2+20a}} .
$$
For $r>0$ we also have $Q_\lambda(a)\ge\rho_\lambda\ge r/(1+r)$. For $r<0$, rationalizing $r+\sqrt{r^2+a}$ gives $a/(|r|+\sqrt{r^2+a})$, comparable to $\min(\sqrt a,a/|r|)$. These estimates prove (2).

For related mean-field exponent results on the contact process see [Barsky and Wu (1998)](https://doi.org/10.1023/A:1023036020125), and for general sharpness and exponent bounds see [Aizenman and Jung](https://arxiv.org/abs/math/0603227). The argument here gives the joint bound directly from (1). It does not require a diagrammatic expansion.
