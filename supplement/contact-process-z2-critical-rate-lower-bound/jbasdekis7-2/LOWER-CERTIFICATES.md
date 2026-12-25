# Finite lower certificates: a complete family with an explicit rate, and a barrier for all finite systems of stationarity equations

Checked inside the project by a second reader. No outside review yet.

By @jbasdekis7 with Claude Code (Claude Opus 5.6) and subagents, 25 December 2026.

Finite systems that bound the critical rate of the contact process from below are not our idea. H. Ziezold and C. Grillenberger (1988) computed a sequence of lower bounds in one dimension from finite chains. M. Cho (2025) uses linear programs built from stationarity equations and positivity on finite windows. Cho notes, by Theorem 5 of M. Cho and X. Sun (2023), that the upper bounds for the infection density from these programs converge as the window grows, in the supercritical phase to the density of the upper invariant law. No rate is given there. N. Konno (2007) computes three approximations in one dimension that agree with values of the Katori–Konno method. The note says that the inequality for the critical rate is not proved by this approach. The exponential test function in the proof of Theorem 1 is the one that gives the mean-field bound $1-c/\lambda$ for the survival probability in Section 1 of [EXACT.md](EXACT.md). Related results are in J. M. Swart (2018). In our search we found no published completeness statement with a rate for such sequences for the contact process. A search cannot prove absence. References are in Section 9.

A finite certificate for $\lambda < c$ derives a contradiction from finitely many stationarity equations and some inequalities. We show two things. The equations for all subsets of a box of radius $r-1$, with very simple inequalities, reach every rate below $c(1-\pi_c(r))$, where $\pi_c(r)$ is the critical probability to reach distance $r$. Conversely, equations of bounded range leave a positive gap below $c$, whatever further inequalities of a wide class are added.

## 1. Setting and results

**The process.** In the contact process on $\mathbb Z^2$ an infected site recovers at rate $1$ and infects each healthy nearest neighbor at rate $\lambda > 0$. Write $\xi^A_t$ for the infected set at time $t$, started from the finite set $A$, and $\xi^x=\xi^{\lbrace x\rbrace}$. The origin is $o$, and $x\sim y$ means that $x,y$ are nearest neighbors. We use the usual graphical representation with recovery marks and arrows. It gives additivity $\xi^{A\cup B}_t=\xi^A_t\cup\xi^B_t$ and self-duality $\Pr(\xi^A_t\cap B\ne\varnothing)=\Pr(\xi^B_t\cap A\ne\varnothing)$. The critical rate $c$ is the supremum of the rates at which $\xi^o$ dies out almost surely. It is classical that $1/4\le c < \infty$.

Let $|x|_\infty$ be the maximum norm, $Q_r=\lbrace x:|x|_\infty\le r\rbrace$, and let $\pi_\lambda(r)$ be the probability that $\xi^o$ ever infects a site of norm at least $r$.

**Stationarity equations.** For a function $f$ on finite sets with $f(\varnothing)=0$ and a finite nonempty $A$ put
$$
 G_\lambda f(A)=\sum_{x\in A}\big[f(A\setminus x)-f(A)\big]+\lambda\sum_{x\in A,\ y\sim x,\ y\notin A}\big[f(A\cup y)-f(A)\big]. \tag{1}
$$
We write $A\cup y$, $A\setminus x$ for $A\cup\lbrace y\rbrace$, $A\setminus\lbrace x\rbrace$. If $\nu$ is a stationary law of the process, then $h(A)=\nu(\xi\cap A\ne\varnothing)$ satisfies $G_\lambda h(A)=0$ for all $A$.

**Hitting functions.** Let $\mathcal H$ be the set of functions $h(A)=\nu(\xi\cap A\ne\varnothing)$, where $\nu$ is a translation-invariant measure on the nonempty finite subsets of $\mathbb Z^2$, possibly of infinite total mass, with $\nu(o\in\xi)=1$. Let $\overline{\mathcal H}$ be the set of pointwise limits of sequences in $\mathcal H$. Every $h\in\overline{\mathcal H}$ is translation invariant and satisfies $h(\varnothing)=0$, $h(\lbrace x\rbrace)=1$ and $1\le h(A)\le|A|$ for nonempty $A$. Its increments $h(A\cup y)-h(A)$ lie in $[0,1]$ and do not increase when $A$ grows. Indeed for $h\in\mathcal H$ the increment is $\nu(\xi\cap A=\varnothing,\ y\in\xi)$ if $y\notin A$.

By Lemma 1 below, for every $\lambda\ge c$ there is $h\in\overline{\mathcal H}$ with $G_\lambda h(A)=0$ for all finite nonempty $A$. So a contradiction derived from some of these equations and from properties of $\overline{\mathcal H}$ proves $\lambda < c$.

**The program $\mathcal P(r,\mu)$.** Let $r\ge1$ and $\mu > 0$. The unknowns are $f(A)$ for the nonempty $A\subset Q_r$, with $f(\varnothing)=0$. The conditions are

* $f(\lbrace o\rbrace)=1$, and $0\le f(A\cup y)-f(A)\le1$ for all $A\subset Q_r$ and $y\in Q_r$,
* $G_\mu f(A)=0$ for all nonempty $A\subset Q_{r-1}$.

This is a finite linear system. If it has no solution, then $\mu < c$. By Farkas' lemma there is then a finite list of multipliers that shows this, and they can be taken rational if $\mu$ is rational.

**Theorem 1 (completeness).** If $\mathcal P(r,\mu)$ has a solution, then for every $\lambda > \mu$
$$
 1-\frac\mu\lambda\ \le\ \pi_\lambda(r). \tag{2}
$$

**Corollary 2 (rate).** Let $\Lambda(r)$ be the supremum of the rates $\mu$ for which $\mathcal P(r,\mu)$ has no solution. Every $\mu < \sup_{\lambda > 0}\lambda(1-\pi_\lambda(r))$ is such a rate, and
$$
 0\ \le\ c-\Lambda(r)\ \le\ \inf_{0\le\delta < c}\big[\delta+(c-\delta)\pi_{c-\delta}(r)\big]\ \le\ c\pi_c(r)\ \le\ 2cr^{-1/M},\qquad M=21283500. \tag{3}
$$

**Theorem 3 (explicit multipliers).** Let $\mathcal A$ be a translation-invariant class of nonempty finite sets, finite up to translation, that contains $\lbrace o\rbrace$ and with each set all its nonempty subsets. Let $\tau$ be the first time at which $\xi^o_t\notin\mathcal A$, by extinction or otherwise, and $\varphi=\mathbb E_\lambda|\xi^o_\tau|$. For $A\in\mathcal A$ let $z_A$ be the expected time before $\tau$ during which $\xi^o$ is a translate of $A$. Let $f$ be a translation-invariant function on finite sets with $f(\varnothing)=0$, $f(\lbrace o\rbrace)=1$, $f(A)\le|A|$ for $A\in\mathcal A$, and
$$
 f(A\cup y)\ \le\ f(A)+f(\lbrace y\rbrace)\qquad\text{for }A\in\mathcal A,\ y\notin A,\ A\cup y\notin\mathcal A. \tag{4}
$$
Then, with one term for each translation class in $\mathcal A$,
$$
 \sum_A z_AG_\lambda f(A)\ \le\ \varphi-1. \tag{5}
$$
So if $\varphi < 1$, the nonnegative multipliers $z_A$, one inequality (4) for each exterior set and the bounds $f(A)\le|A|$ prove $\lambda < c$. For rational $\lambda$ the $z_A$ are rational.

In particular let $K\ge144$ and let $\mathcal A_K$ consist of all nonempty subsets of connected sets $C$ with $4|C|+6\mathrm{diam}(C)\le K$ (Euclidean diameter). Then this certificate works for every $\lambda\in(0,c)$ with
$$
 c-\lambda\ >\ 8c\Big(\frac{16\log_2K}{\sqrt K}\Big)^{1/M}. \tag{6}
$$

**Theorem 4 (comparison with the determinant bounds).** Let $R\ge1$ and let $b_R$ be the lower bound for $c$ defined by the determinants in [KINETIC-RATE.md](KINETIC-RATE.md), for any rational constant $p\in[0,1]$ there. Consider translation-invariant functions $f$ on the finite sets of maximum-norm diameter at most $2R+1$ with $f(\varnothing)=0$, $f(\lbrace o\rbrace)=1$, increments in $[0,1]$, and
$$
 f(A\cup x\cup y)-f(A\cup y)\ \le\ f(A\cup x)-f(A) \tag{7}
$$
whenever $A\cup x\cup y$ has diameter at most $2R+1$ and $x\notin A\cup y$. If $0 < \lambda < b_R$, then no such $f$ satisfies $G_\lambda f(A)=0$ for all nonempty $A$ of diameter at most $2R$.

**Theorem 5 (barrier).** For every finite set $D\subset\mathbb Z^2\setminus\lbrace o\rbrace$ with $D=-D$ that contains the four neighbors of $o$, and every $\lambda$ with $0 < c-\lambda\le e^{-C|D|}$, there is $h\in\overline{\mathcal H}$ with
$$
 G_\lambda h(A)=0\qquad\text{for every finite nonempty }A\text{ with }A-A\subset D\cup\lbrace o\rbrace . \tag{8}
$$
Here $A-A=\lbrace x-y:x,y\in A\rbrace$, and $C\in(0,\infty)$ depends only on the number $c$.

**What the barrier excludes.** Call a condition on $h$ *admissible* if all functions in $\mathcal H$ satisfy it and if it is preserved by pointwise limits. Examples are all inclusion–exclusion inequalities on windows of any size, and all other nonstrict inequalities between continuous functions of finitely many values $h(A)$ that hold on $\mathcal H$. The function in (8) satisfies all admissible conditions at once. So the equations $G_\lambda h(A)=0$ with $A-A\subset D\cup\lbrace o\rbrace$ cannot refute $\lambda$, whatever admissible conditions are added. Only the sets $A$ of the equations are restricted. The sets in the inequalities, and the sets $A\cup y$ in (1), may be arbitrary. The equation for a general local test function that vanishes at the empty configuration and depends only on sites in a window $W$ is a linear combination of the equations for $A\subset W$. So it is covered if $W-W\subset D\cup\lbrace o\rbrace$. If $D$ is invariant under the symmetries of the square lattice that fix $o$, then $h$ can also be chosen invariant under them, by averaging over the eight symmetries. The average is again in $\overline{\mathcal H}$ and satisfies (8). So invariance under these symmetries may be used in the refutation as well, with the same result.

**Corollary 6 (two-sided bound).** Call $\lambda$ *refutable with range $R$* if no $h\in\overline{\mathcal H}$ satisfies $G_\lambda h(A)=0$ for all nonempty $A$ of maximum-norm diameter at most $R$. Let $\Lambda_R$ be the supremum of these rates. With $C$ from Theorem 5, for all $R\ge1$,
$$
 e^{-8CR^2}\ \le\ c-\Lambda_R\ \le\ c\pi_c(\lfloor R/2\rfloor+1)\ \le\ 4cR^{-1/M}. \tag{9}
$$

**Other files used.** The last inequalities in (3) and (9) use the bound $\pi_c(r)\le2r^{-1/M}$ from [WAYPOINT.md](WAYPOINT.md). Formula (6) also uses [CONDITIONING.md](CONDITIONING.md). Theorem 4 uses [KINETIC-RATE.md](KINETIC-RATE.md) and [KINETIC.md](kinetic/KINETIC.md). These files have had no outside review either. Theorem 1, the bound $c-\Lambda(r)\le c\pi_c(r)$, formula (5) and Theorem 5 do not use them.

## 2. The normalized susceptibility

All integrations below are justified by domination. The number of infected sites, counted with all infection attempts as births, is at most a pure birth process with rate $4\lambda$ per individual, which has finite moments. Put $m_\lambda(t)=\mathbb E_\lambda|\xi^o_t|$, $\chi(\lambda)=\int_0^\infty m_\lambda(t)dt$ and
$$
 u_\lambda(A)=\int_0^\infty\mathbb E_\lambda|\xi^A_t|dt .
$$
We quote one classical fact: $\chi(\lambda) < \infty$ for $\lambda < c$ (Bezuidenhout and Grimmett 1991, Aizenman and Jung 2007, Swart 2018; a short proof is in Section 1 of [EXACT.md](EXACT.md)). By additivity $m_\lambda(s+t)\le m_\lambda(s)m_\lambda(t)$, so $m_\lambda(t)\to0$ exponentially for $\lambda < c$.

**Lemma 1.** (a) For $0 < \lambda < c$ the function $V_\lambda=u_\lambda/\chi(\lambda)$ is in $\mathcal H$, and $G_\lambda V_\lambda(A)=-|A|/\chi(\lambda)$ for all finite $A$.

(b) For $0 < \lambda < c$ we have $\chi(\lambda)\ge\dfrac1{4(c-\lambda)}$.

(c) For every $\lambda\ge c$ there is $h\in\overline{\mathcal H}$ with $G_\lambda h(A)=0$ for all finite nonempty $A$. It can be chosen invariant under the symmetries of the square lattice.

*Proof.* (a) Let $\nu(B)=\chi(\lambda)^{-1}\sum_x\int_0^\infty\Pr(\xi^x_t=B)dt$ for finite nonempty $B$. It is translation invariant. By duality
$$
 \sum_x\Pr(\xi^x_t\cap A\ne\varnothing)=\sum_x\Pr(x\in\xi^A_t)=\mathbb E|\xi^A_t| .
$$
So $\nu(\xi\cap A\ne\varnothing)=V_\lambda(A)$, and $V_\lambda(\lbrace o\rbrace)=1$. By the Markov property $u_\lambda(A)=\int_0^s\mathbb E|\xi^A_t|dt+\mathbb Eu_\lambda(\xi^A_s)$. The derivative at $s=0$ gives $0=|A|+G_\lambda u_\lambda(A)$.

(b) Let $\mu > \lambda$. The increments of $u_\lambda$ are at most $\chi(\lambda)$, and at most $4|A|$ ordered pairs contribute to the infection sum in (1). Hence
$$
 G_\mu u_\lambda(A)\ \le\ G_\lambda u_\lambda(A)+4(\mu-\lambda)\chi(\lambda)|A|\ =\ -\big(1-4(\mu-\lambda)\chi(\lambda)\big)|A| .
$$
Suppose that $4(\mu-\lambda)\chi(\lambda) < 1$. Dynkin's formula at rate $\mu$ and $u_\lambda\ge0$ give $\big(1-4(\mu-\lambda)\chi(\lambda)\big)\mathbb E_\mu\int_0^t|\xi^o_s|ds\le\chi(\lambda)$ for all $t$. So $\int_0^\infty|\xi^o_s|ds < \infty$ almost surely at rate $\mu$, the process dies out, and $\mu\le c$. Letting $\mu$ increase to $\lambda+1/(4\chi(\lambda))$ we get $c\ge\lambda+1/(4\chi(\lambda))$.

(c) *The case $\lambda=c$.* Take rates $\lambda_n\uparrow c$. Since $1\le V_{\lambda_n}(A)\le|A|$ for nonempty $A$, a diagonal subsequence of $V_{\lambda_n}$ converges at every finite set. The limit $h$ is in $\overline{\mathcal H}$. The sum (1) is finite, so $G_ch(A)=-\lim|A|/\chi(\lambda_n)=0$ by (b). The functions $V_\lambda$ have the lattice symmetries, and so has $h$.

*The case $\lambda > c$.* Let $\theta(A)$ be the probability that $\xi^A$ never dies out, $\rho=\theta(\lbrace o\rbrace) > 0$ and $h=\theta/\rho$. The Markov property gives $G_\lambda\theta=0$. Let $X$ have the upper invariant law, the limit law of the process started from all sites. By duality $\Pr(X\cap A\ne\varnothing)=\theta(A)$. For $n\ge1$ put
$$
 h_n(A)=\frac1{\rho|Q_n|}\sum_{z\in\mathbb Z^2}\Pr\big(X\cap Q_n\cap(A+z)\ne\varnothing\big).
$$
This is the hitting function of the measure $(\rho|Q_n|)^{-1}\sum_z\Pr((X\cap Q_n)+z\in\cdot)$ on nonempty finite sets, up to the reflection $z\to-z$ of the summation index, and $h_n(\lbrace o\rbrace)=1$. So $h_n\in\mathcal H$. The term of $z$ is $\theta(A)$ if $A+z\subset Q_n$ and $0$ if $(A+z)\cap Q_n=\varnothing$. For fixed $A$ all but $O(n)$ of the $z$ are of these two kinds. Hence $h_n(A)\to\theta(A)/\rho$. $\square$

## 3. Proof of Theorem 1 and Corollary 2

Let $f$ solve $\mathcal P(r,\mu)$ and let $\lambda > \mu$. Put $b=\log(\lambda/\mu) > 0$ and $F=1-e^{-bf}$. Let $A\subset Q_{r-1}$ be nonempty. For $x\in A$ and $y\sim x$, $y\notin A$ write
$$
 D_x=f(A)-f(A\setminus x)\in[0,1],\qquad B_{xy}=f(A\cup y)-f(A)\in[0,1].
$$
The equation $G_\mu f(A)=0$ says $\sum_xD_x=\mu\sum_{x,y}B_{xy}$. By the definition of $F$,
$$
 e^{bf(A)}G_\lambda F(A)=-\sum_x\big(e^{bD_x}-1\big)+\lambda\sum_{x,y}\big(1-e^{-bB_{xy}}\big).
$$
On $[0,1]$ convexity gives $e^{bD}-1\le D(e^b-1)$ and concavity gives $1-e^{-bB}\ge B(1-e^{-b})$. Therefore
$$
 e^{bf(A)}G_\lambda F(A)\ \ge\ \Big[-(e^b-1)+\frac\lambda\mu(1-e^{-b})\Big]\sum_xD_x\ =\ 0, \tag{10}
$$
because $\lambda/\mu=e^b$.

Let $\tau$ be the first time at which $\xi^o$, at rate $\lambda$, is empty or contains a site outside $Q_{r-1}$. It is finite almost surely, since from each of the finitely many nonempty subsets of $Q_{r-1}$ the process can die by successive recoveries. At time $\tau$ we have $\xi^o_\tau\subset Q_r$. The function $F$ is bounded, and by (10) $F(\xi^o_{t\wedge\tau})$ is a submartingale. So $F(\lbrace o\rbrace)\le\mathbb E F(\xi^o_\tau)$. Here $F(\lbrace o\rbrace)=1-e^{-b}=1-\mu/\lambda$, $F(\varnothing)=0$ and $F\le1$. The event $\xi^o_\tau\ne\varnothing$ has probability $\pi_\lambda(r)$. This proves (2). $\square$

*Proof of Corollary 2.* If $\mu < \lambda(1-\pi_\lambda(r))$ for some $\lambda$, then $\lambda > \mu$ and (2) fails, so $\mathcal P(r,\mu)$ has no solution. This is the first claim. By Lemma 1 (c) all rates without a solution are below $c$, so $\Lambda(r)\le c$. With $\lambda=c-\delta$ we get $c-\Lambda(r)\le\delta+(c-\delta)\pi_{c-\delta}(r)$. For $\delta=0$ this is $c\pi_c(r)$. Finally put $\Psi(R)^2=R^{-1}\sum_{j=0}^{R-1}\pi_c(j)^2$ with $\pi_c(0)=1$. Formula (1) of [WAYPOINT.md](WAYPOINT.md), where $\Psi$ is called $F$, says that $\Psi(2^MR)\le\Psi(R)/2$ for all integers $R\ge1$. Here $\Psi(1)=1$, and $\pi_c(R)\le\Psi(R)$ since $\pi_c$ is nonincreasing. So $\pi_c(2^{Mk})\le2^{-k}$ for integers $k\ge0$. If $2^{Mk}\le r < 2^{M(k+1)}$, then $\pi_c(r)\le2^{-k}\le2r^{-1/M}$. $\square$

**Remarks.** (i) Corollary 2 contains the first-exit bound $c\ge\lambda(1-\pi_\lambda(r))$, which is (5) in [EXACT.md](EXACT.md). So the programs $\mathcal P(r,\mu)$ are at least as strong as that bound at the same radius. More admissible conditions can only help.

(ii) *Submodularity improves the constant.* Assume in addition that $f$ is invariant under those translations and lattice symmetries that stay inside $Q_r$, and that its increments do not increase when the set grows. Lemma 1 (c) provides such $f$ for all rates at least $c$. The equation of $\lbrace o\rbrace$ gives $f(\lbrace o,e\rbrace)=1+a$ with $a=1/(4\mu)$ for each neighbor $e$ of $o$, and then $B_{xy}\le f(\lbrace x,y\rbrace)-f(\lbrace x\rbrace)=a$. So $1-e^{-bB}\ge B(1-e^{-ab})/a$ on $[0,a]$. For every $b > 0$ with $e^b-1\le\frac{\lambda}{\mu}\cdot\frac{1-e^{-ab}}a$ the argument above gives $1-e^{-b}\le\pi_\lambda(r)$. The largest such $b$ makes the left side $\frac{2}{1+a}\cdot\frac{\lambda-\mu}{\lambda}(1+o(1))$ as $\lambda\downarrow\mu$. The factor $2/(1+a)$ is larger than one for $\mu > 1/4$.

(iii) *Other graphs.* The proof of (2) works word for word on every infinite connected vertex-transitive graph of finite degree, with balls in graph distance in place of $Q_r$. Solutions at all rates at least $c$ exist there as well. At $c$ see Section 1 of [networks/GROWTH.md](networks/GROWTH.md), and above $c$ take $\theta/\rho$. So $c-\Lambda(r)\le c\pi_c(r)$ holds on these graphs, where $c$ is the critical rate for global survival. This tends to zero if the critical process dies out.

## 4. Proof of Theorem 3

The process before $\tau$ runs through a finite set of translation classes, and from each of them it can die by at most $\max_{A\in\mathcal A}|A|$ successive recoveries. So $\mathbb E\tau < \infty$. The function $f$ is bounded on $\mathcal A$ and on the sets that can be reached at time $\tau$. Dynkin's formula and translation invariance give
$$
 \sum_Az_AG_\lambda f(A)=\mathbb E\int_0^\tau G_\lambda f(\xi^o_t)dt=\mathbb E f(\xi^o_\tau)-1 .
$$
If $\xi^o_\tau\ne\varnothing$, then $\xi^o_\tau=A\cup y$ with $A\in\mathcal A$, since $\mathcal A$ contains the nonempty subsets of its members and a recovery cannot lead to a nonempty set outside $\mathcal A$. By (4) and $f(A)\le|A|$ we get $f(\xi^o_\tau)\le|A|+1=|\xi^o_\tau|$. This proves (5). If $\varphi < 1$ and all the equations held, the left side of (5) would be zero, a contradiction. Functions in $\overline{\mathcal H}$ satisfy the assumptions on $f$, so $\lambda < c$ by Lemma 1 (c). The numbers $z_A$ solve a finite nonsingular linear system whose coefficients are integers and integer multiples of $\lambda$, so they are rational for rational $\lambda$.

*The class $\mathcal A_K$.* It is translation invariant, finite up to translation and closed under nonempty subsets. Let $R=\lfloor\sqrt K/4-3/2\rfloor$. Since $K\ge144$, $R\ge1$. The box $Q_R$ is connected with $2R+1\le\sqrt K/2-2$ and diameter $2\sqrt2R$. So
$$
 4(2R+1)^2+12\sqrt2R\ \le\ (K-8\sqrt K+16)+17\Big(\frac{\sqrt K}4-\frac32\Big)\ <\ K ,
$$
and $\mathcal A_K$ contains all nonempty subsets of $Q_R$. If $\xi^o_\tau\ne\varnothing$, the process has therefore reached norm $R+1$. The members of $\mathcal A_K$ have at most $K/4$ sites, so $|\xi^o_\tau|\le K/4+1\le K/2$. Together
$$
 \varphi\ \le\ \tfrac K2\pi_\lambda(R+1),\qquad R+1\ \ge\ \frac{\sqrt K}4-\frac32\ \ge\ \frac{\sqrt K}8 .
$$
Let $\lambda=c-\delta$ with $0 < \delta < c$, and $m=\lceil(8c/\delta)^M\rceil$, so $m\le2(8c/\delta)^M$. Section 6 of [CONDITIONING.md](CONDITIONING.md) gives $\pi_{c-\delta}(n)\le2\cdot2^{-n/m}$ for $n\ge0$. So $\varphi\le K2^{-(R+1)/m}$, and this is less than one if $\sqrt K/8 > m\log_2K$. It is enough that $(8c/\delta)^M < \sqrt K/(16\log_2K)$, which is (6). $\square$

**Remark.** The large numerical certificates in [large/README.md](large/README.md) also use the equations of a class built from connected sets $C$ with a bound on $4|C|+6\mathrm{diam}(C)$, with additional limits on the size and the coordinate spans. They remove each exterior set by a relation that combines inclusion–exclusion with a vacancy estimate obtained from stationarity. Theorem 3 shows that the equations of the classes $\mathcal A_K$ together with the subadditivity (4) reach every rate below $c$ as $K$ grows. The multipliers used there are different.

## 5. Proof of Theorem 4

Let $f$ be a function as described that satisfies all the equations, with $\lambda > 0$. For $x\notin W$ put $u(x,W)=f(W\cup x)-f(W)\in[0,1]$ whenever $W\cup x$ has diameter at most $2R+1$. Here $W$ may be empty. Now let $|w-x|_\infty\le R$ for all $w\in W$. The sets $W$ and $W\cup x$ have diameter at most $2R$. All sets that occur below are contained in sets $W\cup x\cup y$ with $y$ adjacent to $W\cup x$, so their diameter is at most $2R+1$. Subtract the equation of $W$ from that of $W\cup x$ (for $W=\varnothing$ the former is trivial). With $n_W(x)$ the number of neighbors of $x$ in $W$ this gives
$$
 0=\Sigma_1+\Sigma_2-u(x,W)-\lambda n_W(x)u(x,W), \tag{11}
$$
where
$$
 \Sigma_1=\sum_{w\in W}\big[u(x,W\setminus w)-u(x,W)\big]+\lambda\sum_{w\in W,\ y\sim w,\ y\notin W\cup x}\big[u(x,W\cup y)-u(x,W)\big],
$$
$$
 \Sigma_2=\lambda\sum_{y\sim x,\ y\notin W}\big[f(W\cup x\cup y)-f(W\cup x)\big].
$$
The last term comes from the arrows from $W$ to $x$, which occur only in the equation of $W$. For $y\sim x$, $y\notin W$ we have two expressions,
$$
 f(W\cup x\cup y)-f(W\cup x)=u(y,W\cup x)=u(x,W\cup y)+u(y,W)-u(x,W).
$$
Use the first with weight $p$ and the second with weight $1-p$. Then (11) becomes $(Q+(4\lambda-1)I)u(x,W)=0$, where $Q$ is the generator of the killed pair in Section 1 of [KINETIC.md](kinetic/KINETIC.md). Indeed there the walk at $x$ and the set $W$ go to $(y,W\cup x)$ at rate $\lambda p$, to $(y,W)$ at rate $\lambda(1-p)$ and to $(x,W\cup y)$ at rate $\lambda(1-p)$ for each $y\sim x$, the set $W$ also performs the contact process, and the pair is killed when the walk is in the set. For $y\sim x$ with $y\notin W$ the total contribution of these three transitions is
$$
 \lambda p\cdot u(y,W\cup x)+\lambda(1-p)\big[u(y,W)+u(x,W\cup y)-u(x,W)\big]-\lambda u(x,W).
$$
For $y\sim x$ with $y\in W$ it is $-\lambda u(x,W)$. The four terms $-\lambda u(x,W)$ cancel with $4\lambda u(x,W)$, and the arrows from $W$ to $x$ give $-\lambda n_W(x)u(x,W)$.

The cropped generator $Q_R$ differs from $Q$ only in this: after each transition without killing, the set of the new pair is replaced by its part within distance $R$ of the walk. New pairs enter with nonnegative coefficients. By (7) $u(x',W'')\ge u(x',W')$ for $W''\subset W'$. So cropping can only increase the expression, and $L_Ru\ge0$ for $L_R=Q_R+(4\lambda-1)I$. By translation invariance $u$ is a function on the finite state space of $L_R$, with $0\le u\le1$ and $u(\varnothing)=f(\lbrace o\rbrace)=1$. The off-diagonal entries of $L_R$ are nonnegative, so $e^{tL_R}$ is entrywise nonnegative and $\frac{d}{dt}e^{tL_R}u=e^{tL_R}L_Ru\ge0$. Hence for all $t\ge0$
$$
 (e^{tL_R}\mathbf 1)(\varnothing)\ \ge\ (e^{tL_R}u)(\varnothing)\ \ge\ u(\varnothing)=1 .
$$
But for $0 < \lambda < b_R$ all eigenvalues of $L_R$ have negative real part, by (3) in [KINETIC-RATE.md](KINETIC-RATE.md), and the left side tends to zero. This is a contradiction. $\square$

## 6. The split process

Fix $D$ as in Theorem 5. The *$D$-components* of a finite set $\eta$ are the components of the graph on $\eta$ in which $x,x'$ are joined if $x-x'\in D$. For a function $\phi$ on finite sets let $(\mathcal S\phi)(\eta)=\sum_i\phi(\eta_i)$, where the $\eta_i$ are the $D$-components of $\eta$, and $\mathcal S\phi(\varnothing)=0$.

Fix a rate $\lambda > 0$, a period $\delta > 0$ and $\vartheta\in[0,1]$. The split process is a finite collection of finite sets, called universes. Between the times $\delta,2\delta,\ldots$ the universes evolve as independent contact processes with rate $\lambda$. At each time $k\delta$, $k\ge1$, each universe is, independently with probability $\vartheta$, replaced by its $D$-components, and each of these is then a universe of its own. Empty universes are deleted. Let $m^\vartheta(t)$ be the expected total number of infected sites in all universes at time $t$, started from the single universe $\lbrace o\rbrace$, and $m^\vartheta_k=m^\vartheta(k\delta)$. A split does not change the number of infected sites, so it does not matter whether we count before or after it. For $\vartheta=0$ this is the contact process.

Let $P_t$ be the semigroup of the contact process and $T_\vartheta=(1-\vartheta)I+\vartheta\mathcal S$.

**Lemma 7.** Let $\mathcal U$ be the set of functions $\phi\ge0$ on finite sets with $\phi(\varnothing)=0$, $\phi(A\cup B)\le\phi(A)+\phi(B)$, and $\phi(A)\le C_\phi|A|$ for a constant $C_\phi$. Then $P_t$ and $T_\vartheta$ map $\mathcal U$ into itself and $\mathcal S\phi\ge\phi$ on $\mathcal U$. Moreover $m^\vartheta_{k+l}\le m^\vartheta_km^\vartheta_l$, $m^\vartheta_k$ is nondecreasing in $\vartheta$, and for fixed $t$ the function $\vartheta\mapsto m^\vartheta(t)$ is a polynomial.

*Proof.* Additivity gives $P_t\phi(A\cup B)=\mathbb E\phi(\xi^A_t\cup\xi^B_t)\le P_t\phi(A)+P_t\phi(B)$, and $P_t\phi(A)\le C_\phi e^{4\lambda t}|A|$. A $D$-component $E$ of $A\cup B$ is the union of the $D$-components of $A$ and of $B$ that it contains, and each $D$-component of $A$ or $B$ lies in exactly one $E$. So $\phi(E)$ is at most the sum of $\phi$ over the components of $A$ and $B$ in $E$. Summing over $E$ we get $\mathcal S\phi(A\cup B)\le\mathcal S\phi(A)+\mathcal S\phi(B)$. Subadditivity also gives $\mathcal S\phi\ge\phi$. The first claims follow.

Let $M^\vartheta_k(A)$ be the expected number of infected sites at time $k\delta$ if the start is the universe $A$. Conditioning on the first period gives $M^\vartheta_k=P_\delta T_\vartheta M^\vartheta_{k-1}$, with $M^\vartheta_0(A)=|A|$. So $M^\vartheta_k\in\mathcal U$. It is translation invariant, hence $M^\vartheta_k(A)\le|A|m^\vartheta_k$. Conditioning on the universes at time $k\delta$ gives $m^\vartheta_{k+l}\le m^\vartheta_km^\vartheta_l$.

Let $\vartheta\le\vartheta'$. If $M^\vartheta_{k-1}\le M^{\vartheta'}_{k-1}$, then $T_{\vartheta'}M^{\vartheta'}_{k-1}\ge T_{\vartheta'}M^\vartheta_{k-1}\ge T_\vartheta M^\vartheta_{k-1}$, since $T_{\vartheta'}-T_\vartheta=(\vartheta'-\vartheta)(\mathcal S-I)$ is nonnegative on $\mathcal U$. Apply $P_\delta$ and use induction. Finally, for $k\delta\le t < (k+1)\delta$ we have $m^\vartheta(t)=(P_\delta T_\vartheta)^kP_{t-k\delta}|\cdot|(\lbrace o\rbrace)$. Expanding the product gives a polynomial in $\vartheta$ of degree at most $k$ with finite coefficients. $\square$

**Proposition 8 (a split process that does not decay is a barrier).** Let $0 < \lambda < c$ and suppose that $m^1_k\ge1$ for all $k\ge1$, for some period $\delta$. Then for every $\varepsilon_0 > 0$ there are $\varepsilon\in(0,\varepsilon_0]$ and $h\in\mathcal H$ with
$$
 G_\lambda h(A)=-\varepsilon|A|\qquad\text{for every finite nonempty }A\text{ with }A-A\subset D\cup\lbrace o\rbrace, \tag{12}
$$
and there is $h\in\overline{\mathcal H}$ that satisfies (8).

*Proof.* *Choice of $\vartheta$.* Let $\Theta$ be the set of $\vartheta\in[0,1]$ with $m^\vartheta_k < 1$ for some $k\ge1$. By Lemma 7 it is relatively open in $[0,1]$, and with $\vartheta$ it contains all smaller values. It contains $0$, since $m^0_k=\mathbb E|\xi^o_{k\delta}|\to0$ for $\lambda < c$. It does not contain $1$. So $\Theta=[0,\vartheta_1)$ with $0 < \vartheta_1\le1$.

For $\vartheta < \vartheta_1$ submultiplicativity gives exponential decay of $m^\vartheta_k$, and $m^\vartheta(t)\le e^{4\lambda\delta}m^\vartheta_k$ for $k\delta\le t < (k+1)\delta$. So $I_\vartheta=\int_0^\infty m^\vartheta(t)dt < \infty$. At $\vartheta_1$ we have $m^{\vartheta_1}_k\ge1$ for all $k$, and $m^{\vartheta_1}(t)\ge e^{-\delta}$ for all $t$, because an infected site stays infected for a time $s$ with probability at least $e^{-s}$. By continuity in $\vartheta$ and Fatou's lemma $I_\vartheta\to\infty$ as $\vartheta\uparrow\vartheta_1$. Choose $\vartheta < \vartheta_1$ with $I_\vartheta\ge1/\varepsilon_0$ and put $\varepsilon=1/I_\vartheta$. Let $X_t$ be the collection of universes at time $t$ for this $\vartheta$.

*The measure.* For finite nonempty $B$ let $\nu(B)$ be $\varepsilon\int_0^\infty dt$ of the expected number of pairs $(\eta,z)$ with $\eta\in X_t$, $z\in\mathbb Z^2$ and $\eta+z=B$. Then $\nu$ is translation invariant. With
$$
 \Phi_A(\eta)=\big|\lbrace z\in\mathbb Z^2:(\eta+z)\cap A\ne\varnothing\rbrace\big|\ \le\ |A||\eta|
$$
its hitting function is
$$
 h(A)=\varepsilon\int_0^\infty\mathbb E\sum_{\eta\in X_t}\Phi_A(\eta)dt .
$$
Since $\Phi_{\lbrace o\rbrace}(\eta)=|\eta|$, we have $h(\lbrace o\rbrace)=\varepsilon I_\vartheta=1$. So $h\in\mathcal H$.

*Splits are invisible.* Let $A-A\subset D\cup\lbrace o\rbrace$. Two different points of $\eta\cap(A-z)$ have a difference in $D$, so they lie in the same $D$-component of $\eta$. Hence each translate of $A$ meets at most one $D$-component of $\eta$, and $\mathcal S\Phi_A=\Phi_A$. The sum $\sum_{\eta\in X_t}\Phi_A(\eta)$ does not change at a split.

*Between splits.* Let $L$ be the generator of the contact process acting on functions of $\eta$, and $H_A(\eta)=1$ if $\eta\cap A\ne\varnothing$, $H_A(\eta)=0$ otherwise. We have $LH_A(\eta)=(G_\lambda H_\bullet(\eta))(A)$. Indeed the recovery terms on both sides equal $-1$ if $|\eta\cap A|=1$ and zero otherwise. The infection terms on both sides equal zero if $\eta\cap A\ne\varnothing$, and otherwise $\lambda$ times the number of pairs $x\in\eta$, $y\in A$ with $x\sim y$. Sum this over the translates of $A$ to get $L\Phi_A(\eta)=(G_\lambda\Phi_\bullet(\eta))(A)$. So between splits
$$
 \frac d{dt}\mathbb E\sum_{\eta\in X_t}\Phi_A(\eta)=\mathbb E\sum_{\eta\in X_t}(G_\lambda\Phi_\bullet(\eta))(A).
$$
Integrate over $[0,\infty)$. The value at time $t$ is at most $|A|m^\vartheta(t)\to0$, and the initial value is $\Phi_A(\lbrace o\rbrace)=|A|$. The integral of the right side is $\varepsilon^{-1}G_\lambda h(A)$. So $-|A|=\varepsilon^{-1}G_\lambda h(A)$, which is (12). The sets $A\cup y$ enter only through the definition of $h$, and nothing is required of them.

*The limit.* Take $h_n\in\mathcal H$ with (12) for $\varepsilon=\varepsilon_n\to0$. For nonempty $A$ we have $1\le h_n(A)\le|A|$. So a diagonal subsequence converges at all finite sets, and the limit satisfies (8). $\square$

## 7. Proof of Theorem 5 and Corollary 6

By Proposition 8 it is enough to show, for period $\delta=1$ and $\vartheta=1$, that $m^1_k\ge1$ for all $k$ if $0 < c-\lambda\le e^{-CK}$, where $K=|D|\ge4$. We write $m_k$ for $m^1_k$ and $X_k$ for the universes just after the split at time $k$, with $X_0=\lbrace\lbrace o\rbrace\rbrace$. The numbers $C_1,C_2,\ldots$ depend only on $c$. We choose $C$ so large that $c-\lambda\le e^{-CK}$ implies $\lambda\ge c/2$.

**The potential.** Let $\chi=\chi(\lambda)$ and $f=V_\lambda$ as in Lemma 1. Then $f$ is translation invariant and subadditive, $f(\lbrace x\rbrace)=1$ and $f(A)\le|A|$. Put $H_k=\sum_{\eta\in X_k}f(\eta)$. So $H_0=1$ and $m_k\ge\mathbb EH_k$. By the Markov property
$$
 \mathbb Ef(\xi^\eta_1)=f(\eta)-\frac1\chi\int_0^1\mathbb E|\xi^\eta_s|ds\ \ge\ f(\eta)-\frac{e^{4\lambda}}\chi|\eta| . \tag{13}
$$
The following split replaces $f(\xi^\eta_1)$ by $\mathcal Sf(\xi^\eta_1)\ge f(\xi^\eta_1)$.

**Claim.** There is $C_1$ such that for every finite $\eta$
$$
 \mathbb E\big[\mathcal Sf(\xi^\eta_1)-f(\xi^\eta_1)\big]\ \ge\ \kappa|\eta|,\qquad\kappa=e^{-C_1K}. \tag{14}
$$

*The claim implies the theorem.* By (13) and (14) $\mathbb EH_{k+1}\ge\mathbb EH_k+(\kappa-e^{4\lambda}/\chi)m_k$. By Lemma 1 (b) $\chi\ge1/(4(c-\lambda))$. So if $c-\lambda\le\frac14\kappa e^{-4c}$, then $\mathbb EH_k$ is nondecreasing and $m_k\ge\mathbb EH_k\ge H_0=1$ for all $k$. Since $K\ge4$, this holds for $c-\lambda\le e^{-CK}$ if $C$ is large enough.

**Proof of the claim.** *Geometry.* Let $b$ be a site outside $D\cup\lbrace o\rbrace$ with least $\ell_1$-norm, and $\ell$ this norm. All sites with $\ell_1$-norm less than $\ell$ are in $D\cup\lbrace o\rbrace$. There are $2(\ell-1)^2+2(\ell-1)+1$ of them, so $2(\ell-1)^2\le K$. Take a nearest-neighbor path $o=p_0,p_1,\ldots,p_\ell=b$ in which $p_i$ has $\ell_1$-norm $i$. Then $p_0,\ldots,p_{\ell-1}\in D\cup\lbrace o\rbrace$. Let
$$
 B=(D\cup\lbrace o\rbrace)\cup\big(b+(D\cup\lbrace o\rbrace)\big),\qquad|B|\le2K+2 .
$$

*An isolated pair.* For $a\in\eta$ let $E_a$ be the event that the following happens in the unit time interval.

* In the first half the arrows $a+p_{i-1}\to a+p_i$, $i=1,\ldots,\ell$, occur once each and in this order, there is no other arrow with source or target in $a+B$, and no recovery at $a+p_0,\ldots,a+p_\ell$.
* In the second half there is no arrow with source or target in $a+B$ and no recovery at $a$ and $a+b$, and there is at least one recovery at every other site of $a+B$.

There are at most $8|B|$ ordered pairs of neighbors that meet $a+B$. So
$$
 \Pr(E_a)\ \ge\ q:=\frac{(\lambda/2)^\ell}{\ell!} e^{-8\lambda|B|}e^{-(\ell+3)/2}(1-e^{-1/2})^{|B|}\ \ge\ e^{-C_2K}.
$$
The last step uses $\lambda\ge c/2$, $\ell!\le\ell^\ell$ and $\ell\le1+\sqrt K$. On $E_a$ the sites $a$ and $a+b$ are infected at time $1/2$ and stay infected, and all other sites of $a+B$ recover and are not infected again. So $\xi^\eta_1\cap(a+B)=\lbrace a,a+b\rbrace$. Here $b\notin D$ and $-b\notin D$, and the sets $a+D$ and $a+b+D$ are contained in $a+B$. Hence $\lbrace a\rbrace$ and $\lbrace a+b\rbrace$ are two $D$-components of $\xi^\eta_1$.

*Many pairs.* Choose $N\subset\eta$ greedily such that the sets $a+B$, $a\in N$, are disjoint and $|N|\ge|\eta|/|B-B|\ge|\eta|/(2K+2)^2$. Let $N'$ be the random set of those $a\in N$ for which $E_a$ occurs. Then $\eta'=\xi^\eta_1$ is the disjoint union of the pairs $\lbrace a,a+b\rbrace$, $a\in N'$, and a rest $\zeta$, and the other $D$-components of $\eta'$ are exactly those of $\zeta$. With subadditivity of $f$,
$$
 \mathcal Sf(\eta')=2|N'|+\mathcal Sf(\zeta)\ge2|N'|+f(\zeta),\qquad
 f(\eta')\le f(\zeta)+|N'|f(\lbrace o,b\rbrace).
$$
So $\mathcal Sf(\eta')-f(\eta')\ge J|N'|$ with $J=2-f(\lbrace o,b\rbrace)$, and the expectation in (14) is at least $Jq|N|$.

*Lower bound for $J$.* By additivity
$$
 J=\frac1\chi\int_0^\infty\mathbb E|\xi^o_t\cap\xi^b_t|dt\ \ge\ \Pr(\xi^o_t\cap\xi^b_t\ne\varnothing\text{ for some }t).
$$
Indeed, at the first time $\sigma$ at which the two sets meet they have a common site $z$, and from then on their intersection contains the process started from $z$ at time $\sigma$. The integrated size of the latter has mean $\chi$ by the strong Markov property. The two sets meet if in one unit of time the arrows $p_{i-1}\to p_i$ occur in this order and there is no recovery at $p_0,\ldots,p_\ell$. So
$$
 J\ \ge\ \frac{\lambda^\ell}{\ell!} e^{-\lambda\ell}e^{-(\ell+1)}\ \ge\ e^{-C_3K}.
$$
Together $Jq|N|\ge e^{-C_1K}|\eta|$ for a suitable $C_1$. This proves (14) and Theorem 5. $\square$

*Proof of Corollary 6.* By Lemma 1 (c) refutable rates are below $c$. *Upper bound.* Put $s=\lfloor R/2\rfloor$. All subsets of $Q_s$ have diameter at most $2s\le R$, and functions in $\overline{\mathcal H}$ satisfy the first group of conditions of $\mathcal P(s+1,\mu)$. So if $\mathcal P(s+1,\mu)$ has no solution, then $\mu$ is refutable with range $R$. Corollary 2 gives $c-\Lambda_R\le c\pi_c(s+1)\le2c(s+1)^{-1/M}$, and $s+1\ge R/2$ gives $2(s+1)^{-1/M}\le4R^{-1/M}$. *Lower bound.* Take $D=Q_R\setminus\lbrace o\rbrace$, so $|D|=4R^2+4R\le8R^2$. The sets $A$ of diameter at most $R$ satisfy $A-A\subset Q_R$. By Theorem 5 no $\lambda$ with $0 < c-\lambda\le e^{-C|D|}$ is refutable with range $R$. So $c-\Lambda_R\ge e^{-C|D|}\ge e^{-8CR^2}$. $\square$

## 8. What is not claimed

* The exponent in (3), (6) and (9) is far too small for numerical use, and the two sides of (9) are far apart. We do not claim that either side is near the truth.
* The barrier concerns admissible conditions only. An inequality that uses survival itself, for example a lower bound for the probability that two distant clusters meet again, is not covered. Conditions that are not homogeneous, such as the normalization of a stationary probability law, are covered only after division by the density of infected sites.
* The barrier restricts the differences inside the sets $A$ of the equations. For each fixed $\lambda < c$ a finite certificate exists, by Corollary 2.
* No numerical lower bound for $c$ is stated here, and nothing is said about upper bounds.
* We claim no priority. A search cannot prove absence.

## 9. Earlier work

* H. Ziezold and C. Grillenberger, *On the critical infection rate of the one-dimensional basic contact process: numerical results*, J. Appl. Probab. 25 (1988), 1–8. Seen only as an abstract. The process on $\mathbb Z$ starts with all sites from the origin to the right infected, and only sites within distance $m$ of the leftmost infected site can change, $m=0,\ldots,14$. Every critical value of this kind is a lower bound. The abstract states neither convergence nor a rate.
* N. Konno, *Approximation for extinction probability of the contact process based on the Gröbner basis*, RIMS Kôkyûroku 1551 (2007), 57–62, [arXiv 0704.0019](https://arxiv.org/abs/0704.0019). Read. Three approximations of the density in one dimension, with thresholds $1/2$, $1$ and about $1.180$, computed with Gröbner bases from stationarity equations and a closure assumption. They coincide with results of the Katori–Konno method. The note says that the inequality for the critical rate is not proved by this approach, so we do not cite it for a rigorous bound.
* M. Cho, *Bootstrapping nonequilibrium stochastic processes*, SciPost Phys. 19, 124 (2025), [arXiv 2505.13609](https://arxiv.org/abs/2505.13609). Linear programs from stationarity and positivity of all cylinder probabilities on finite windows, with lower bounds for $c$ on $\mathbb Z$ and $\mathbb Z^2$. The passages on the linear programs for the contact process and on convergence were read (Introduction, Sections 2.1, 2.2 and 5). Section 2.2 says, by Theorem 5 of the next entry, that the upper bounds for the density converge to the value of the upper invariant law in the supercritical phase. No rate is given in these passages.
* M. Cho and X. Sun, *Bootstrap, Markov chain Monte Carlo, and LP/SDP hierarchy for the lattice Ising model*, JHEP 11 (2023) 047, [arXiv 2309.01016](https://arxiv.org/abs/2309.01016). Theorem 5 shows that the values of such a hierarchy for the stochastic Ising model converge to a value attained by an invariant measure. The proof uses a convergent subsequence of moments and gives no rate. The authors name the rate of convergence as a next step. The passages on convergence and the discussion were read.
* J. M. Swart, *A simple proof of exponential decay of subcritical contact processes*, Probab. Theory Relat. Fields 170 (2018), 1–9, [arXiv 1603.09142](https://arxiv.org/abs/1603.09142). Exponential decay below $c$ (Theorem 1) and the mean-field lower bound for survival (Theorem 2). The proof obtains a harmonic function from an infinite translation-invariant measure; compare Lemma 1 (c). The introduction with both theorems was read.
* C. Bezuidenhout and G. Grimmett, *Exponential decay for subcritical contact and percolation processes*, Ann. Probab. 19 (1991), 984–1009. Not read, cited second hand from the introductions of the paper of Swart and of the next one. M. Aizenman and P. Jung, *On the critical behavior at the lower phase transition of the contact process*, ALEA 3 (2007), [arXiv math/0603227](https://arxiv.org/abs/math/0603227). Finite susceptibility below $c$ on transitive graphs, stated as the equality of two critical rates in Theorem 1.2. The introduction was read.
* Finite linear programs that converge to $c$ on networks, with a prescribed growth condition on balls, are in Section 4 of [networks/GROWTH.md](networks/GROWTH.md).
