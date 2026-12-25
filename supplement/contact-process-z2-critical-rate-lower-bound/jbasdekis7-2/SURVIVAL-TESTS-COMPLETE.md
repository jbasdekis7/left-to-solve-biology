# Completeness and polynomial cost of finite survival tests for the contact process above its threshold

Checked inside the project by a second reader. No outside review yet.

By @jbasdekis7 with Claude Code (Claude Opus 5.6) and subagents, 25 December 2026.

The main input is a theorem of T. S. Mountford (1999): above the critical rate the process in an $m\times m$ square lives for a time that is exponential in $m^2$. That the process in a large box forgets its start long before it dies is a theme of the literature on metastability. For $\mathbb Z^2$ this is due to Mountford (1993), and completeness of the test below at times of order $n^4$ already follows from two propositions of that paper. For rates above the critical rate of the line $\mathbb Z$ a proof of B. Schapira and D. Valesin (2017) gives it at times of order $n(\log n)^2$. Details and references are in Section 8.

The companion file [SURVIVAL-TESTS.md](SURVIVAL-TESTS.md) shows for the contact process on $\mathbb Z^2$: if one event in two finite boxes has probability less than $1/8$, then the infection rate is above the critical rate $c$. Here we show the converse. Above $c$ the test passes in all large boxes. For boxes of side $2n$ the time $n^{1+\varepsilon}$ is enough, and the failure probability is then below any given power of $1/n$. The tool is a coupling lemma that holds at every rate. Two consequences are equivalent descriptions of the rates above $c$, and a sequence of rates that decreases to $c$ and in which each rate is certified by one finite computation.

## 1. Setting and results

In the contact process on $\mathbb Z^2$ an infected site recovers at rate one and infects each of its four neighbors at rate $\lambda>0$. Every site carries recovery marks at the times of a Poisson process of rate one. Every ordered pair $(x,y)$ of neighbors carries arrows from $x$ to $y$ at the times of a Poisson process of rate $\lambda$. All these processes are independent. An *infection path* goes up in time, meets no recovery mark on the way, and may step along arrows. The process *survives* at rate $\lambda$ if, started from one infected site, it has a positive probability of never dying out. The critical rate $c\in(0,\infty)$ is the infimum of the rates with survival.

**Processes in finite sets.** Let $\Gamma\subset\mathbb Z^2$ be finite. A path *inside* $\Gamma$ uses only sites of $\Gamma$ and arrows between them. For $X\subset\Gamma$ let $\xi^X_t$ be the set of sites reached at time $t$ by paths inside $\Gamma$ from $X\times\lbrace 0\rbrace$. We write $\xi^x$ if $X=\lbrace x\rbrace$. The *full start* is $X=\Gamma$. A site $x$ is *alive at time $t$* inside $\Gamma$ if $\xi^x_t\ne\varnothing$. For an integer $m\ge1$ let $\sigma_m$ be the extinction time of the process inside a square of $m\times m$ sites from the full start.

**The test.** Let $n\ge1$ be an integer, $T>0$ and $\Lambda=\lbrace 0,\ldots,2n-1\rbrace ^2$. A *box* $\omega$ consists of the recovery marks at sites of $\Lambda$ and the arrows between sites of $\Lambda$ during the time $(0,T]$. All processes in a box are inside $\Lambda$. Let $F(\omega)=\xi^\Lambda_T$ be the set reached at time $T$ from the full start. Take two independent boxes $\omega_0,\omega_1$, put $A=(F(\omega_0)-(n,n))\cap\Lambda$ and
$$
 \delta_\lambda(n,T)=\mathbb P\big(A=\varnothing\ \text{ or }\ \xi^A_T(\omega_1)\ne F(\omega_1)\big). \tag{1}
$$
In words: keep what is left of the first box in its upper right quarter, put it into the lower left quarter of the second box, and compare the run from there with the full start. The test *passes* at rate $\lambda$ if $\delta_\lambda(n,T)<1/8$.

**Theorem S (soundness).** If $\delta_\lambda(n,T)<1/8$ for some integer $n\ge1$ and some $T>0$, then $\lambda>c$.

This is Corollary 2 in Section 6 of [SURVIVAL-TESTS.md](SURVIVAL-TESTS.md). The proof there uses a bound of T. M. Liggett (1995) for oriented percolation and the theorem of C. Bezuidenhout and G. Grimmett (1990) that there is no survival at rate $c$.

**Theorem M (Mountford 1999).** If $\lambda>c$, then $m^{-2}\log\mathbb E\sigma_m$ converges as $m\to\infty$, and the limit $\gamma(\lambda)$ satisfies $0<\gamma(\lambda)<\infty$.

This theorem is quoted. We have read only the abstract of the paper, which states it for the process on $[1,m]^d$, and later papers that quote it (Section 8). We use only the following consequence.
$$
 \text{If }\lambda>c,\text{ there are }\gamma>0\text{ and }m_0\text{ with }\ \mathbb E\sigma_m\ge e^{\gamma m^2}\ \text{ for all }m\ge m_0. \tag{M}
$$

**Theorem 1 (coupling at every rate).** Let $\lambda>0$ and $\theta>0$. There is $n_0=n_0(\theta,\lambda)$ such that the following holds for every integer $n\ge n_0$ and every rectangle $\Gamma=\lbrace 0,\ldots,n_1-1\rbrace \times\lbrace 0,\ldots,n_2-1\rbrace$ with $n\le n_1,n_2\le2n$. For every nonempty $X\subset\Gamma$ and every real $t\ge13n$ the processes inside $\Gamma$ satisfy
$$
 \mathbb P(\xi^X_t=\xi^\Gamma_t)\ge e^{-\theta n^2}. \tag{2}
$$
Consequently, for every $T>0$,
$$
 \mathbb P\big(\text{there is }x\in\Gamma\text{ with }\xi^x_T\ne\varnothing\text{ and }\xi^x_T\ne\xi^\Gamma_T\big)\le4n^2\exp\Big(-\Big\lfloor\frac T{13n}\Big\rfloor e^{-\theta n^2}\Big). \tag{3}
$$

The rate may be below, at or above $c$. The number $n_0$ is explicit in the proof, and one $n_0$ serves all $\lambda$ in a given compact subset of $(0,\infty)$.

**Theorem 2 (one long-lived square is enough).** For all $\lambda>0$ and $\gamma>0$ there is an explicit number $n_2(\lambda,\gamma)$ with the following property. If $\mathbb E\sigma_n\ge e^{\gamma n^2}$ for one integer $n\ge n_2(\lambda,\gamma)$, then for this $n$
$$
 \delta_\lambda(n,T)\le3e^{-\gamma n^2/2}<\tfrac18\qquad\text{with }T=e^{\gamma n^2/2}, \tag{4}
$$
and $\lambda>c$.

By (M) this applies to every $\lambda>c$ and all large $n$. So above $c$ the test always passes at some scale. The time in (4) is far too long for any use. The next theorem replaces it by a power of $n$ slightly above the first.

**Theorem 3 (polynomial time).** Let $\lambda>c$, $0<\varepsilon<1$ and $B\ge2$. There is $n_3=n_3(\lambda,\varepsilon,B)$ such that for all integers $n\ge n_3$ and all real $T\in[n^{1+\varepsilon},n^B]$ the following holds.

* (i) With probability at least $1-\frac12n^{-B}$ a box has this property: if $x\in\Lambda$ is alive at time $n^{\varepsilon/2}$ and $y\in\Lambda$ is reached at time $T$ from $\Lambda\times\lbrace T-n^{\varepsilon/2}\rbrace$, both inside $\Lambda$, then a path inside $\Lambda$ leads from $(x,0)$ to $(y,T)$.
* (ii) $\delta_\lambda(n,T)\le n^{-B}$.

**Cost.** Two boxes contain on average $2(4n^2+8n(2n-1)\lambda)T\le8n^2(1+4\lambda)T$ marks and arrows, and one pass through them in the order of time decides the event in (1). For $T=n^{1+\varepsilon}$ the mean cost of one random sample is therefore of order $n^{3+\varepsilon}$. For $\lambda>c$ and $n,T$ as in Theorem 3, $K$ independent samples show no failure with probability at least $1-Kn^{-B}$. For $\lambda\le c$ this probability is at most $(7/8)^K$ by Theorem S, whatever $n$ and $T$ are.

**Corollary 4 (the other tests).** Let $\lambda>c$, $0<\varepsilon<1$, $B\ge2$ and let $\gamma$ be as in (M). For all large $n$ the hub test and the test by coupling and crossing of [SURVIVAL-TESTS.md](SURVIVAL-TESTS.md) pass as well.

* (a) *Hub test.* Let $T/2\in[n^{1+\varepsilon},n^B]$. For $h\in\Lambda$ let $S$ be the set of $a\in\Lambda$ such that a path inside $\Lambda$ leads from $(a,0)$ to $(h,T/2)$, and $R$ the set of $b\in\Lambda$ such that a path inside $\Lambda$ leads from $(h,T/2)$ to $(b,T)$. In every box choose by any fixed rule a site $h$ for which $S$ and $R$ are both nonempty, if there is one, for example a site for which $|S||R|$ is largest. If there is none, put $S=R=\varnothing$. Take two independent boxes with sets $S,R$ and $S',R'$, and independent uniformly random symmetries $g,g'$ of the square $\Lambda$. Then $\mathbb P(gR\cap(g'S'+(n,n))=\varnothing)\le2n^{-B}$.
* (b) *Coupling and crossing.* Let $T\in[n^{1+\varepsilon},n^B]$ and $s\in[n^{\varepsilon/2},T]$. Let $S(\omega)$ be the set of $x\in\Lambda$ that are alive at time $s$ inside $\Lambda$, and $R(\omega)$ the set of sites reached at time $T$ from $\Lambda\times\lbrace T-s\rbrace$ inside $\Lambda$. Let $f$ be the probability that for some $x\in S(\omega)$ and $y\in R(\omega)$ no path inside $\Lambda$ leads from $(x,0)$ to $(y,T)$, and $d$ the probability that $R(\omega_0)\cap(S(\omega_1)+(n,n))=\varnothing$. Then $f\le\frac12n^{-B}$ and $d\le2n^Be^{-\gamma n^2}$.

The companion file needs a probability below $1/8$ in (a) (Corollary 1 there), and $f+\sqrt{2d}<1/2$ in (b) (at the end of Section 6 there, where $f$ and $s$ are called $e$ and $\sigma$).

**Corollary 5 (equivalent conditions).** For every fixed $\lambda>0$ the following are equivalent.

* (a) $\lambda>c$.
* (b) $\liminf_{m\to\infty}m^{-2}\log\mathbb E\sigma_m>0$.
* (c) $\limsup_{m\to\infty}m^{-2}\log\mathbb E\sigma_m>0$.
* (d) $\delta_\lambda(n,T)<1/8$ for some integer $n\ge1$ and some $T>0$.
* (e) For all $0<\varepsilon<1$ and $B\ge2$ one has $\delta_\lambda(n,n^{1+\varepsilon})\le n^{-B}$ for all large $n$.

In particular $\log\mathbb E\sigma_m=o(m^2)$ at every rate $\lambda\le c$.

**Corollary 6 ($c$ from above).** Let $u_n$ be the infimum of the rates $\lambda$ with $\delta_\lambda(n,n^2)<1/8$ ($\infty$ if there is none). Then $u_n\ge c$ for every $n\ge1$, and $u_n\to c$ as $n\to\infty$. Moreover there is an algorithm that produces rational numbers $v_1\ge v_2\ge\cdots$ with $v_k>c$ for all $k$ and $v_k\to c$. For each $v_k$ the inequality $v_k>c$ is certified, through Theorem S, by one finite computation with rational numbers.

## 2. Elementary facts

Let $\Gamma\subset\mathbb Z^2$ be finite. The processes in this section are inside $\Gamma$, unless something else is said.

**Monotonicity.** The set $\xi^X_t$ is the union of the sets $\xi^x_t$, $x\in X$. Two processes that use the same marks and arrows and agree at one time agree at all later times. From time $s$ on, the process $\xi^\Gamma$ is contained in the process that starts from all of $\Gamma$ at time $s$. If $\Gamma'\subset\Gamma$, then the process inside $\Gamma'$ is contained in the process inside $\Gamma$ with the same start.

**Duality.** Fix $y\in\Gamma$ and $t>0$. For $0\le s\le t$ let $\eta_s$ be the set of all $x\in\Gamma$ such that a path inside $\Gamma$ leads from $(x,t-s)$ to $(y,t)$. The arrows in the two directions of an edge have the same rate. So $\eta$ has the law of the process inside $\Gamma$ started from $y$. It is called the *dual process* from $(y,t)$.

**Unit steps.** Put
$$
 q_0=\frac{1-e^{-(1+4\lambda)}}{1+4\lambda},\qquad q_1=e^{-2}(1-e^{-\lambda}).
$$
Let $x,x'\in\Gamma$ be equal or neighbors. With probability at least $q_1$ a path inside $\Gamma$ leads from $(x,u)$ to $(x',u+1)$. It is enough that $x$ and $x'$ have no recovery mark in this time interval and, if $x\ne x'$, that there is an arrow from $x$ to $x'$. So if $x$ and $x'$ are joined by a lattice path in $\Gamma$ with at most $k$ steps, $k\ge1$ an integer, then $(x',u+k)$ is reached from $(x,u)$ inside $\Gamma$ with probability at least $q_1^k$.

**Dying out.** Call $y\in\Gamma$ *closed* during $(u,u+1]$ if $y$ has a recovery mark in this time interval and no arrow from $y$ to a site of $\Gamma$ comes before the first such mark. If $y$ has $d\le4$ neighbors in $\Gamma$, this has probability $\int_0^1e^{-(1+d\lambda)s} ds\ge q_0$. For different sites these events depend on different marks and arrows, so they are independent. A path that is at a closed site $y$ at time $u$ cannot leave $y$ before the first mark and ends there. Hence for a set $X\subset\Gamma$ that is determined by the marks and arrows up to time $u$, the conditional probability given these marks and arrows satisfies
$$
 \mathbb P\big(\text{no path inside }\Gamma\text{ leads from }X\times\lbrace u\rbrace \text{ to time }u+1\big)\ge q_0^{|X|}. \tag{5}
$$

**Lifetimes.** Let $\sigma$ be the extinction time of the process inside $\Gamma$ from the full start. For every $t>0$
$$
 \mathbb P(\sigma\le t)\le\frac t{\mathbb E\sigma}. \tag{6}
$$
Indeed $\mathbb P(\sigma>s+t)\le\mathbb P(\sigma>s) \mathbb P(\sigma>t)$ by monotonicity. Hence $\mathbb E\sigma\le t\sum_{k\ge0}\mathbb P(\sigma>kt)\le t\sum_{k\ge0}\mathbb P(\sigma>t)^k=t/\mathbb P(\sigma\le t)$.

**Increasing events.** An event is *increasing* if it is preserved when arrows are added and recovery marks are removed. By Harris' inequality the probability that several increasing events hold together is at least the product of their probabilities.

**The test.** Let $U_\lambda(n,T)$ be the probability that a box contains a site $x\in\Lambda$ with $\xi^x_T\ne\varnothing$ and $\xi^x_T\ne\xi^\Lambda_T$. Then for all $\lambda>0$, $n\ge1$ and $T>0$
$$
 \delta_\lambda(n,T)\le U_\lambda(n,T)+\mathbb P(\sigma_n\le2T)\le U_\lambda(n,T)+\frac{2T}{\mathbb E\sigma_n}. \tag{7}
$$

*Proof.* Take the marks and arrows of $\omega_0$ inside the upper right quarter of $\Lambda$ and move them by $-(n,n)$. Take those of $\omega_1$ inside the lower left quarter and move them up in time by $T$. Together they are the marks and arrows inside the square $\lbrace 0,\ldots,n-1\rbrace ^2$ during the time $(0,2T]$. With probability $1-\mathbb P(\sigma_n\le2T)$ a path inside this square leads from time $0$ to time $2T$. Let $w$ be its position at time $T$. Then $w+(n,n)\in F(\omega_0)$, so $w\in A$, and $w$ is alive at time $T$ in $\omega_1$. If moreover $\omega_1$ contains no site $x$ as in the definition of $U_\lambda(n,T)$, then $F(\omega_1)=\xi^w_T(\omega_1)\subset\xi^A_T(\omega_1)\subset F(\omega_1)$, and there is equality. This is the first inequality. The second is (6). $\square$

## 3. Proof of Theorem 1

The idea is this. A single infected site covers a net of mesh $g$ at a cost of $O(n^2/g)$ in the exponent. From a net only a small fraction $\zeta$ of the sites stays uncoupled at a suitable bounded time. All these sites die before they infect at a cost of $O(\zeta n^2)$. The constants $g$ and $\zeta$ are at our disposal.

**Step 1 (one site covers a net).** For an integer $d\ge1$ let $\mathrm{Net}_d$ be the set of the sites of $\Gamma$ with both coordinates divisible by $d$. For $d\le2n$ it has at most $(2n/d+1)^2\le16n^2/d^2$ sites. Let $r_1$ be the least integer with $2^{r_1}\ge2n$. Then $2^{r_1}<4n$, and $\mathrm{Net}_{2^{r_1}}$ consists of $(0,0)$ only. Let $g=2^{r_0}$ with an integer $r_0\ge0$ and $g\le2n$.

Take $z\in X$. In exactly $n_1+n_2\le4n$ unit steps $(0,0)$ is reached from $z$ with probability at least $q_1^{4n}$. After that use, for $r=r_1,r_1-1,\ldots,r_0+1$ in this order, a time interval of length $2^r$. For $x'\in\mathrm{Net}_{2^{r-1}}$ round both coordinates down to multiples of $2^r$. This gives a site $x\in\mathrm{Net}_{2^r}$ at distance at most $2^r$ from $x'$, and a shortest path from $x$ to $x'$ stays in $\Gamma$. We ask that during this time interval every $x'\in\mathrm{Net}_{2^{r-1}}$ is reached from its $x$. These are increasing events with probability at least $q_1^{2^r}$ each. By Harris' inequality they hold together with probability at least $q_1^{a_r}$, where, since $2^{r-1}\le2^{r_1-1}<2n$,
$$
 a_r=2^r |\mathrm{Net}_{2^{r-1}}|\le2^r\cdot\frac{16n^2}{2^{2r-2}}=\frac{64n^2}{2^r},\qquad \sum_{r>r_0}a_r\le\frac{64n^2}g .
$$
The time intervals are disjoint. So at the integer time $t_1=n_1+n_2+\sum_{r_0<r\le r_1}2^r<4n+2\cdot2^{r_1}<12n$
$$
 \mathbb P(\xi^X_{t_1}\supset\mathrm{Net}_g)\ge q_1^{4n+64n^2/g}. \tag{8}
$$

**Step 2 (a net leaves few uncoupled sites).** Let $X_0$ be a fixed set with $\mathrm{Net}_g\subset X_0\subset\Gamma$, started at time $0$. For integers $h$ put $D_h=\xi^\Gamma_h\setminus\xi^{X_0}_h$. Let $N\ge1$ and $h\ge2g$ be integers. If $y\in D_h$, then the dual process $\eta$ from $(y,h)$ is alive at dual time $h$, and $\eta_h\cap\mathrm{Net}_g=\varnothing$. Divide $\Gamma$ into the cells $\Gamma\cap(\lbrace ig,\ldots,ig+g-1\rbrace \times\lbrace jg,\ldots,jg+g-1\rbrace )$. If $|\eta_{h-2g}|\ge N$, then $\eta_{h-2g}$ meets at least $N/g^2$ cells. The corner $(ig,jg)$ of such a cell belongs to $\mathrm{Net}_g$. The dual process reaches it inside the cell in exactly $2g$ further unit steps with probability at least $q_1^{2g}$, independently for different cells. Hence
$$
 \mathbb P(y\in D_h)\le(1-q_1^{2g})^{N/g^2}+\mathbb P(1\le|\eta_{h-2g}|<N).
$$
The law of $\eta_u$ is that of the process from $y$ at time $u$ and does not depend on $h$. If $1\le|\eta_u|<N$, then by (5) the process dies during the next unit of time with conditional probability at least $q_0^N$. It dies only once, so $\sum_{u=0}^\infty\mathbb P(1\le|\eta_u|<N)\le q_0^{-N}$. Let $J\ge1$ be an integer. Sum over $y\in\Gamma$ and average over $h=2g+u$, $u=0,1,\ldots,J-1$. So there is an integer $h$ with $2g\le h<2g+J$ and
$$
 \mathbb E|D_h|\le\zeta |\Gamma|,\qquad\zeta=(1-q_1^{2g})^{N/g^2}+\frac{q_0^{-N}}J. \tag{9}
$$
By Markov's inequality $|D_h|\le2\zeta|\Gamma|$ with probability at least $1/2$.

**Step 3 (they die before they infect).** By (5), given the marks and arrows up to time $h$, with conditional probability at least $q_0^{|D_h|}$ no path leads from $D_h\times\lbrace h\rbrace$ to time $h+1$. In this case every path from $\xi^\Gamma_h\times\lbrace h\rbrace$ to time $h+1$ starts in $\xi^{X_0}_h$. So $\xi^{X_0}$ and $\xi^\Gamma$ agree at time $h+1$, and from then on.

**Step 4 (conclusion).** On the event in (8) apply Steps 2 and 3 from time $t_1$ on, to $X_0=\xi^X_{t_1}$ and to the process that starts from all of $\Gamma$ at time $t_1$. That process contains $\xi^\Gamma$, and $\xi^\Gamma$ contains $\xi^X$. So if it agrees with $\xi^X$ at some time, then $\xi^X$ and $\xi^\Gamma$ agree from then on. This happens at the latest at time $t_1+h+1\le t_1+2g+J$. Since $|\Gamma|\le4n^2$, it follows that if $2g+J\le n$, then for every $t\ge13n$
$$
 \mathbb P(\xi^X_t=\xi^\Gamma_t)\ge q_1^{4n+64n^2/g}\cdot\tfrac12\cdot q_0^{8\zeta n^2}. \tag{10}
$$
Choose the parameters in the following order.

* $g$ is the least element of $\lbrace 1,2,4,8,\ldots\rbrace$ with $g\ge256\log(1/q_1)/\theta$.
* $\zeta_0=\theta/(32\log(1/q_0))$, and $N$ is the least integer $N\ge1$ with $(1-q_1^{2g})^{N/g^2}\le\zeta_0/2$.
* $J$ is the least integer with $J\ge2q_0^{-N}/\zeta_0$.
* $n_0$ is the least integer such that $2g+J\le n$ and $4n\log(1/q_1)+\log2\le\theta n^2/4$ for all $n\ge n_0$.

These numbers depend only on $\theta$ and $\lambda$. Then $\zeta\le\zeta_0$, and minus the logarithm of the right side of (10) is at most
$$
 4n\log\frac1{q_1}+\frac{64n^2}g\log\frac1{q_1}+\log2+8\zeta_0n^2\log\frac1{q_0}\le\frac{\theta n^2}4+\frac{\theta n^2}4+\frac{\theta n^2}4<\theta n^2 .
$$
This proves (2). For $\lambda$ in an interval $[\lambda_-,\lambda_+]\subset(0,\infty)$ use the value of $q_0$ at $\lambda_+$ and the value of $q_1$ at $\lambda_-$. Since $q_0$ decreases in $\lambda$ and $q_1$ increases, all estimates remain true, and one $n_0$ serves the whole interval.

**Proof of (3).** Let $x\in\Gamma$ and $s_l=13nl$ for $l=0,1,2,\ldots$. Suppose that $\xi^x$ at time $s_l$ is neither empty nor equal to $\xi^\Gamma$. By (2), applied from time $s_l$ on, the process $\xi^x$ agrees at time $s_{l+1}$ with the process that starts from all of $\Gamma$ at time $s_l$, with conditional probability at least $e^{-\theta n^2}$. Then it also agrees with $\xi^\Gamma$, as in Step 4. If $\xi^x_T$ is neither empty nor equal to $\xi^\Gamma_T$, then this has failed $\lfloor T/(13n)\rfloor$ times in succession. The probability of that is at most $(1-e^{-\theta n^2})^{\lfloor T/(13n)\rfloor}\le\exp(-\lfloor T/(13n)\rfloor e^{-\theta n^2})$. Sum over the at most $4n^2$ sites $x$. $\square$

## 4. Proof of Theorem 2

Let $\Gamma=\Lambda$, $\theta=\gamma/4$ and $T=e^{\gamma n^2/2}$. For $n\ge n_0(\gamma/4,\lambda)$ the bound (3) gives
$$
 U_\lambda(n,T)\le4n^2\exp\Big(-\Big\lfloor\frac{e^{\gamma n^2/2}}{13n}\Big\rfloor e^{-\gamma n^2/4}\Big). \tag{11}
$$
Let $n_2(\lambda,\gamma)$ be the least integer such that for all $n\ge n_2(\lambda,\gamma)$ we have $n\ge n_0(\gamma/4,\lambda)$, the right side of (11) is at most $e^{-\gamma n^2/2}$, and $3e^{-\gamma n^2/2}<1/8$. It exists, because the exponent in (11) is $-e^{\gamma n^2/4}/(13n)$ up to a factor that tends to one. If $\mathbb E\sigma_n\ge e^{\gamma n^2}$ for one $n\ge n_2(\lambda,\gamma)$, then (7) gives
$$
 \delta_\lambda(n,T)\le e^{-\gamma n^2/2}+2e^{\gamma n^2/2}e^{-\gamma n^2}=3e^{-\gamma n^2/2}<\tfrac18 ,
$$
and $\lambda>c$ by Theorem S. $\square$

## 5. Proof of Theorem 3

The idea is to use Theorem 1 and (M) in blocks whose side $m$ is of order $\sqrt{\log n}$. These blocks are so large that, with high probability, all blocks in $\Lambda\times(0,T]$ behave well at the same time. They are so small that a single infection enters the network of good blocks after a few attempts.

**Parameters.** Let $\gamma$ and $m_0$ be as in (M). Put
$$
 \begin{aligned}
 &\kappa=\Big(\frac{2B+3}\gamma\Big)^{1/2},\qquad m=\lceil\kappa\sqrt{\log n} \rceil,\qquad\theta=\frac\varepsilon{128\kappa^2},\qquad t_0=e^{8\theta m^2},\\
 &L=\Big\lfloor\frac T{t_0}\Big\rfloor,\qquad T_0=\frac TL,\qquad\nu=\Big\lfloor\frac{2n}m\Big\rfloor,\qquad k_1=\lceil n^{\varepsilon/8}\rceil .
 \end{aligned}
$$
From now on $n$ is large. All conditions of this kind depend only on $\lambda,\varepsilon,B$ and on the choice of $\gamma$ and $m_0$ for $\lambda$, and not on $T\in[n^{1+\varepsilon},n^B]$. Then $\kappa^2\log n\le m^2\le2\kappa^2\log n$, and therefore
$$
 n^{\varepsilon/16}\le t_0\le n^{\varepsilon/8},\qquad e^{4\theta m^2}\ge n^{\varepsilon/32},\qquad e^{-\gamma m^2}\le n^{-(2B+3)},\qquad t_0\le T_0<2t_0,\qquad1\le L\le n^B. \tag{12}
$$

**Cells and blocks.** Cut $\lbrace 0,\ldots,2n-1\rbrace$ into $\nu$ intervals with at least $m$ and at most $2m-1$ sites. The products of two such intervals are the *cells*. A *block* is a union of $2\times2$ neighboring cells. So there are $\nu^2$ cells and $(\nu-1)^2$ blocks, in both cases at most $4n^2$. The sides of a cell have between $m$ and $2m-1$ sites, those of a block between $2m$ and $4m-2$. Every cell lies in a block. *Slab* $k$ is the time interval $(kT_0,(k+1)T_0]$, $0\le k\le L-1$. The slabs fill $(0,T]$.

* A cell $\alpha$ is *good at* $k$, where $0\le k\le L-2$, if a path inside $\alpha$ leads from time $kT_0$ to time $(k+2)T_0$. Choose such a path, and let $w_{\alpha,k}\in\alpha$ be its position at time $(k+1)T_0$.
* For a block $\beta$ and $0\le k\le L-1$ let $S_{\beta,k}$ be the set of $x\in\beta$ such that a path inside $\beta$ leads from $(x,kT_0)$ to time $(k+1)T_0$. Let $R_{\beta,k}$ be the set of $y\in\beta$ such that a path inside $\beta$ leads from time $kT_0$ to $(y,(k+1)T_0)$. The block $\beta$ is *good at* $k$ if for all $x\in S_{\beta,k}$ and all $y\in R_{\beta,k}$ a path inside $\beta$ leads from $(x,kT_0)$ to $(y,(k+1)T_0)$.

If a cell $\alpha$ lies in the blocks $\beta$ and $\beta'$ (possibly $\beta=\beta'$) and is good at $k$, then
$$
 w_{\alpha,k}\in R_{\beta,k}\cap S_{\beta',k+1}. \tag{13}
$$

**All cells and blocks are good.** A cell contains a square of $m\times m$ sites. By monotonicity, (6), (M) and (12) it is bad at $k$ with probability at most $\mathbb P(\sigma_m\le2T_0)\le2T_0/\mathbb E\sigma_m\le4n^{\varepsilon/8-(2B+3)}$. There are at most $4n^2\cdot n^B$ pairs $(\alpha,k)$. So some cell is bad at some $k$ with probability at most $16n^{-B-1+\varepsilon/8}$. A block $\beta$ is bad at $k$ if and only if the process inside $\beta$ that starts at time $kT_0$ from some single site of $\beta$ is alive at time $(k+1)T_0$ and differs there from the one that starts from all of $\beta$. By (3), with $2m$ in place of $n$, this has probability at most
$$
 16m^2\exp\Big(-\Big\lfloor\frac{T_0}{26m}\Big\rfloor e^{-4\theta m^2}\Big)\le16m^2\exp\Big(-\frac{n^{\varepsilon/32}}{27m}\Big).
$$
Here we used $T_0e^{-4\theta m^2}\ge e^{4\theta m^2}\ge n^{\varepsilon/32}$ and $T_0/m\to\infty$. Since $m$ is of order $\sqrt{\log n}$, this is smaller than any power of $1/n$. So for large $n$, with probability at least $1-\frac14n^{-B}$, all cells are good at all $k\le L-2$ and all blocks are good at all $k\le L-1$. Call this event $\mathcal G$.

**The network.** On $\mathcal G$ the following holds. *If $x\in S_{\beta,k}$, if $k'\ge k+\nu$ and $k'\le L-1$, and if $y\in R_{\beta',k'}$ for some block $\beta'$, then a path inside $\Lambda$ leads from $(x,kT_0)$ to $(y,(k'+1)T_0)$.* Indeed number the blocks by $\lbrace 0,\ldots,\nu-2\rbrace ^2$. Two blocks whose numbers differ by at most one in each coordinate have a cell in common. So there is a sequence $\beta=\beta_0,\beta_1,\ldots,\beta_{k'-k}=\beta'$ in which $\beta_i$ and $\beta_{i+1}$ have a cell $\alpha_i$ in common. For this at most $\nu-2$ changes are needed, and blocks may be repeated. Since $\beta_0$ is good at $k$, $x$ is joined to all of $R_{\beta_0,k}$. By (13) this set contains $w_{\alpha_0,k}\in S_{\beta_1,k+1}$. This site is joined to all of $R_{\beta_1,k+1}$, which contains $w_{\alpha_1,k+1}\in S_{\beta_2,k+2}$, and so on up to all of $R_{\beta',k'}$.

**Attempts.** Let $\alpha$ be a cell and $z\in\alpha$. We claim that $z$ is alive at time $T_0$ inside $\alpha$ with probability at least
$$
 p_1=\frac{q_1^{4m}}{8m^2}\ge n^{-\varepsilon/16}. \tag{14}
$$
By (6), (M) and (12) the full start of $\alpha$ is alive at time $T_0$ with probability at least $1/2$. Since $\alpha$ has fewer than $4m^2$ sites, some $x_*\in\alpha$ is alive at time $T_0$ with probability at least $1/(8m^2)$. The site $x_*$ is reached from $z$ inside $\alpha$ in exactly $4m$ unit steps with probability at least $q_1^{4m}$. So $z$ is alive at time $4m+T_0$ with probability at least $p_1$, and then also at time $T_0$. The inequality in (14) holds for large $n$, because $\log(1/p_1)$ is of order $\sqrt{\log n}$.

Fix $x\in\Lambda$. For $k=0,1,\ldots,k_1-1$, as long as $\xi^x$ is alive at time $kT_0$ inside $\Lambda$, let $z_k$ be the first site of $\xi^x_{kT_0}$ in a fixed order of $\Lambda$. Given the marks and arrows up to time $kT_0$, a path that starts at $(z_k,kT_0)$ and stays inside the cell of $z_k$ reaches time $(k+1)T_0$ with probability at least $p_1$. In this case $z_k\in S_{\beta,k}$ for every block $\beta$ that contains the cell. So with probability at least
$$
 1-(1-p_1)^{k_1}\ge1-\exp(-p_1k_1)\ge1-\exp(-n^{\varepsilon/16})
$$
the site $x$ is not alive at time $k_1T_0$, or $(x,0)$ is joined inside $\Lambda$ to $(z,kT_0)$ for some $k<k_1$, some block $\beta$ and some $z\in S_{\beta,k}$.

The same holds for the dual process from $(y,T)$, $y\in\Lambda$. It meets the same slabs in reverse order, because $T=LT_0$. So with probability at least $1-\exp(-n^{\varepsilon/16})$ the dual process from $(y,T)$ is not alive at dual time $k_1T_0$, or $(z',(k'+1)T_0)$ is joined inside $\Lambda$ to $(y,T)$ for some $k'$ with $L-k_1\le k'\le L-1$, some block $\beta'$ and some $z'\in R_{\beta',k'}$. For large $n$ all these statements, for the at most $4n^2$ sites $x$ and the at most $4n^2$ sites $y$, hold together with probability at least $1-8n^2\exp(-n^{\varepsilon/16})\ge1-\frac14n^{-B}$.

**Proof of (i).** For large $n$ we have $k_1T_0\le2n^{\varepsilon/8}\cdot2n^{\varepsilon/8}\le n^{\varepsilon/2}$ and $L\ge n^{1+7\varepsilon/8}-1\ge2k_1+\nu$. Assume that $\mathcal G$ occurs and that the statements about all $x$ and all $y$ under *Attempts* hold. This has probability at least $1-\frac12n^{-B}$. Let $x$ be alive at time $n^{\varepsilon/2}$, and let $y$ be reached at time $T$ from $\Lambda\times\lbrace T-n^{\varepsilon/2}\rbrace$. Then $x$ is alive at time $k_1T_0$, and the dual process from $(y,T)$ is alive at dual time $k_1T_0$. So there are $z\in S_{\beta,k}$ and $z'\in R_{\beta',k'}$ as above, with $k'-k\ge L-k_1-(k_1-1)>\nu$. The network joins $(z,kT_0)$ to $(z',(k'+1)T_0)$. Altogether a path inside $\Lambda$ leads from $(x,0)$ to $(y,T)$.

**Proof of (ii).** Let a box have the property in (i). If $\xi^x_T\ne\varnothing$, then $x$ is alive at time $n^{\varepsilon/2}\le T$. Every $y\in\xi^\Lambda_T$ is reached at time $T$ from $\Lambda\times\lbrace T-n^{\varepsilon/2}\rbrace$. So $\xi^x_T=\xi^\Lambda_T$. Hence $U_\lambda(n,T)\le\frac12n^{-B}$, and (7) and (M) give, for large $n$,
$$
 \delta_\lambda(n,T)\le\tfrac12n^{-B}+2n^Be^{-\gamma n^2}\le n^{-B}. \qquad\square
$$

Nothing about $\lambda$ was used except (M).

## 6. Proof of Corollary 4

**(b)** Since $s\ge n^{\varepsilon/2}$, a site of $S(\omega)$ is alive at time $n^{\varepsilon/2}$, and a site of $R(\omega)$ is reached at time $T$ from $\Lambda\times\lbrace T-n^{\varepsilon/2}\rbrace$. So $f\le\frac12n^{-B}$ by Theorem 3 (i). In the proof of (7) a path leads, except with probability at most $2T/\mathbb E\sigma_n$, from time $0$ to time $2T$ through the upper right quarter of $\omega_0$ and the lower left quarter of $\omega_1$. Its position $w$ at time $T$ satisfies $w+(n,n)\in R(\omega_0)$ and $w\in S(\omega_1)$. So $d\le2T/\mathbb E\sigma_n\le2n^Be^{-\gamma n^2}$. For large $n$ this gives $f+\sqrt{2d}<1/2$.

**(a)** Let $\omega,\omega'$ be the two boxes. Let $S_+(\omega)$ be the set of $a\in\Lambda$ such that a path inside $\Lambda$ leads from $(a,0)$ to $\Lambda\times\lbrace T/2\rbrace$, and $R_+(\omega)$ the set of $b\in\Lambda$ such that a path inside $\Lambda$ leads from $\Lambda\times\lbrace T/2\rbrace$ to $(b,T)$. Let $G$ be the event that in both boxes the full start is alive at time $T$, and that the second half of $\omega$ and the first half of $\omega'$ both have the property in Theorem 3 (i), with $T/2$ in place of $T$. Then $\mathbb P(G^c)\le2 \mathbb P(\sigma_n\le T)+n^{-B}$.

Suppose that $G$ occurs. In both boxes a path leads from time $0$ to time $T$. For its position at time $T/2$ both sets of the hub test are nonempty. So the rule chooses hubs $h$ and $h'$ with nonempty sets. The hub $h$ is alive through the second half of $\omega$. So the property (i) joins it to all of $R_+(\omega)$, and $R=R_+(\omega)$. The hub $h'$ is reached through the first half of $\omega'$. So the property (i) joins every site of $S_+(\omega')$ to it, and $S'=S_+(\omega')$.

The sets $R_+$ and $S_+$ move with the box if it is turned by a symmetry of $\Lambda$, and $g\omega$, $g'\omega'$ are again two independent boxes. Hence
$$
 \mathbb P\big(gR\cap(g'S'+(n,n))=\varnothing\big)\le\mathbb P(G^c)+\mathbb P\big(R_+(\omega)\cap(S_+(\omega')+(n,n))=\varnothing\big).
$$
As in the proof of (7), put the second half of the upper right quarter of $\omega$ below the first half of the lower left quarter of $\omega'$. This is a square of $n\times n$ sites during a time $T$. If its full start is alive at the end, then the last event does not occur. So the last probability is at most $\mathbb P(\sigma_n\le T)$. Altogether, by (6) and (M), the failure probability is at most $n^{-B}+3T/\mathbb E\sigma_n\le n^{-B}+6n^Be^{-\gamma n^2}\le2n^{-B}$ for large $n$. $\square$

## 7. Proofs of Corollaries 5 and 6

**Corollary 5.** (a) implies (b) by Theorem M, and (b) implies (c). If (c) holds, choose $\gamma>0$ smaller than the upper limit. Then $\mathbb E\sigma_n\ge e^{\gamma n^2}$ for infinitely many $n$, and Theorem 2 gives (d). (d) implies (a) by Theorem S. (a) implies (e) by Theorem 3, because $1+\varepsilon\le2\le B$. (e) implies (d), because $n^{-2}<1/8$ for $n\ge3$. $\square$

Theorem M is needed only for the steps from (a) to (b) and to (e).

**A direct bound.** Let $p_\lambda(t)$ be the probability that the process on $\mathbb Z^2$ from one site is alive at time $t$. For all $\lambda>0$, $m\ge1$ and $t>0$
$$
 \log\mathbb E\sigma_m\le\log(2t+2)+2\log(1/q_0) m^2p_\lambda(t). \tag{15}
$$
Indeed let $\xi_t$ be the process inside the $m\times m$ square from the full start. By duality and monotonicity $\mathbb E|\xi_t|\le m^2p_\lambda(t)$. So $|\xi_t|\le2m^2p_\lambda(t)$ with probability at least $1/2$, and (5) gives $\mathbb P(\sigma_m\le t+1)\ge\frac12q_0^{2m^2p_\lambda(t)}$. Now use (6) with $t+1$ in place of $t$. Let $m\to\infty$ and then $t\to\infty$ in (15). With the survival probability $\rho_\lambda=\lim_{t\to\infty}p_\lambda(t)$ this gives $\gamma(\lambda)\le2\log(1/q_0) \rho_\lambda$ for $\lambda>c$. Since there is no survival at rate $c$, it also gives a second proof that $\log\mathbb E\sigma_m=o(m^2)$ for $\lambda\le c$. In this proof the scale from which on $\mathbb E\sigma_m<e^{\gamma m^2}$ depends on the speed with which $p_\lambda(t)$ tends to $0$. Theorem 2 gives an explicit scale. If $\lambda\le c$, then $\mathbb E\sigma_m<e^{\gamma m^2}$ for all $m\ge n_2(\lambda,\gamma)$.

**Corollary 6.** If $\delta_\lambda(n,n^2)<1/8$, then $\lambda>c$ by Theorem S. So $u_n\ge c$. Let $\lambda>c$. Theorem 3 with $\varepsilon=1/2$, $B=2$ and $T=n^2$ gives $\delta_\lambda(n,n^2)\le n^{-2}<1/8$ for all large $n$. So $u_n\le\lambda$ for all large $n$. Hence $u_n\to c$.

For the algorithm let $\lambda$ be rational. The process inside $\Lambda$ is a Markov chain on the subsets of $\Lambda$. The two runs $(\xi^A,\xi^\Lambda)$ in the second box form a Markov chain on the $3^{4n^2}$ pairs $X\subset Y\subset\Lambda$. Both have rational rates. So $\delta_\lambda(n,n^2)$ is a finite sum of products of entries of the exponentials of two rational matrices. The exponential series with a bound for its remainder gives a rational interval of any prescribed length that contains $\delta_\lambda(n,n^2)$.

In stage $k=1,2,3,\ldots$ compute such an interval of length at most $2^{-k}$ for every $n\le k$ and every $\lambda=j2^{-k}$ with integers $1\le j\le k2^k$. Accept $\lambda$ if for some $n\le k$ the upper end of the interval is less than $1/8$. Then $\delta_\lambda(n,n^2)<1/8$, and $\lambda>c$ by Theorem S. Let $v_k$ be the least rate that was accepted in the stages $1,\ldots,k$. Start the sequence at the first stage at which some rate is accepted. It is nonincreasing, and $v_k>c$. Let $\lambda'>c$. Choose a number $\lambda=j2^{-i}$ in $(c,\lambda')$ and an $n$ with $\delta_\lambda(n,n^2)<1/8$. In every stage $k\ge\max(i,n,\lambda)$ with $2^{-k}<1/8-\delta_\lambda(n,n^2)$ the rate $\lambda$ is accepted. So $v_k<\lambda'$ for all large $k$. Hence $v_k\to c$. If repetitions are left out, the sequence is strictly decreasing. $\square$

That $c$ is a computable number is shown in [Computing the contact threshold on periodic graphs](networks/PERIODIC.md), with other finite tests above $c$ and a search from below.

## 8. Literature and what is added

**Lifetimes.** Theorem M is the result of Mountford (1999). We know it from the abstract. It is quoted in the introduction of Mountford, Mourrat, Valesin and Yao (2016) and, with a positive limit, as formula (37) in arXiv version 2 of González Casanova, Tóbiás and Valesin (2024). The introduction of Schapira and Valesin (2021) quotes it for boxes in $\mathbb Z^d$ in the following form: the logarithm of the extinction time, divided by the number of sites, converges in probability to a number in $(0,\infty)$. This also gives (M). Hartarsky and Szabó (2022) state upper and lower bounds for the mean extinction time on tori that are exponential in the number of sites (formula (19) in arXiv version 3). For the contact process in general dimension they credit these bounds to J. W. Chen (1994). The lower bound has the form of (M). We have not seen Chen's paper. Inequality (6) is known, see Lemma 2.3 of Schapira and Valesin (2017).

**Coupling before extinction.** Metastability of the contact process was first studied in one dimension, by Cassandro, Galves, Olivieri and Vares (1984) and Schonmann (1985). For $\lambda>c$ and the process on $[1,n]^2$, Mountford (1993) proves in Proposition 3.1 that there is a time $a(n)$ of order $n^4$ at which, uniformly over all starts, the process is alive but different from the full start with a probability that tends to $0$. By Proposition 2.1 there the full start is alive for a time exponential in $n$, except with exponentially small probability. Use this for the box $\Lambda$ of side $2n$ and the starting set $A$ in the proof of (7). It gives $\delta_\lambda(n,T)\to0$ for $T=a(2n)$. So completeness of the test (1) at a time of order $n^4$ is in substance contained in that paper. A. Simonis (1996) continues this work in $d$ dimensions. According to the abstract he also extends earlier results on the loss of memory of the process. We have not seen the paper itself and do not know which times it reaches. González Casanova, Tóbiás and Valesin (2024) deduce from Mountford's Proposition 3.1 (Lemma 6.2 in arXiv version 2) that in a box of radius $N$, for all times $t\ge N^6$, the process from any start is alive and different from the full start with probability at most $e^{-N}$, if $N$ is large.

Let $\lambda_c(\mathbb Z)\ge c$ be the critical rate of the process on the line $\mathbb Z$. For $\lambda>\lambda_c(\mathbb Z)$ Schapira and Valesin (2017) prove a bound like (3) for trees with $N$ vertices, with $N(\log N)^3$ as the unit of time (Proposition 2.7). The proof (Lemma 2.8) needs only a star or a path $G_0$ in the graph $G$ whose number of sites is at least the diameter and at least $\log|G|$. It works at a time of order $|G_0|(\log|G|)^2$. Read for the box $\Lambda$, with a path of $4n$ sites as $G_0$, it gives a time of order $n(\log n)^2$ from which on, except with a probability smaller than any power of $1/n$, every single start that is still alive agrees with the full start. So for these rates $\delta_\lambda(n,T)$ is smaller than any power of $1/n$ already at times $T$ of order $n(\log n)^2$, by (7) and (M).

For supercritical oriented site percolation with a general neighborhood Hartarsky and Szabó (2022) prove the following in Theorem 4.5 (arXiv version 3). Two independent infections, one forward and one backward in time, which start not too far from each other, up to a shift by the drift of the model, and both live for a time $t$, miss each other with exponentially small probability. We expect that Theorem 3 can also be derived from estimates of this kind.

**Finite conditions for survival.** Bezuidenhout and Grimmett (1990) characterize survival by conditions on finite space-time boxes, see also Part I, Section 2 of the book of Liggett (1999). This already implies that $c$ can be approximated from above by finite computations. We know these conditions through later papers. In the form given there they concern seeds and come without a relation between the size of the box and the failure probability.

**What is added.** For a fixed rate, Theorem 1 can also be deduced from known theorems. For $\lambda\le c$ it follows from critical extinction, as in the proof of (15). For $\lambda>c$, squares, and times of order $n^4$ it follows from Proposition 3.1 of Mountford (1993) and the estimates in Section Two there, by which a single infected site survives in the box up to that time with a probability that is bounded below. The elementary proof above does not need to know on which side of $c$ the rate lies, and it gives an explicit $n_0$ that stays bounded near $c$. This leads to the one-square criterion in Theorem 2 and to the equivalences in Corollary 5. For $c<\lambda\le\lambda_c(\mathbb Z)$ Theorem 3 lowers the time from order $n^4$ to $n^{1+\varepsilon}$. For $\lambda>\lambda_c(\mathbb Z)$ the time of order $n(\log n)^2$ above is shorter. The proof of Theorem 3 is the same for all $\lambda>c$ and uses only the lifetimes of squares. We found no earlier statement of these points in our search. We searched the web with general terms (extinction time of the contact process in finite boxes, metastability, coupling with the full start, finite-size criteria, block constructions) and looked at the papers named here, except where the list below says otherwise.

**References**

* C. Bezuidenhout, G. Grimmett, *The critical contact process dies out*, Ann. Probab. 18 (1990), 1462–1482. Known to us through later papers.
* M. Cassandro, A. Galves, E. Olivieri, M. E. Vares, *Metastable behavior of stochastic dynamics: a pathwise approach*, J. Stat. Phys. 35 (1984), 603–634. Known to us through Mountford (1993).
* J. W. Chen, *The contact process on a finite set in higher dimensions*, Chinese J. Contemp. Math. 15 (1994), no. 1, 13–20. Not seen. Known to us through Hartarsky and Szabó (2022).
* A. González Casanova, A. Tóbiás, D. Valesin, *Scaling limit of an adaptive contact process*, Ann. Probab. 52 (2024), 296–349, [arXiv:2207.03455](https://arxiv.org/abs/2207.03455).
* I. Hartarsky, R. Szabó, *Generalised oriented site percolation*, Markov Process. Related Fields 28 (2022), no. 2, [arXiv:2103.15621](https://arxiv.org/abs/2103.15621).
* T. M. Liggett, *Survival of discrete time growth models, with applications to oriented percolation*, Ann. Appl. Probab. 5 (1995), 613–636. Abstract only. Used only through Theorem S.
* T. M. Liggett, *Stochastic Interacting Systems: Contact, Voter and Exclusion Processes*, Springer, 1999. Known to us through later papers.
* T. S. Mountford, *A metastable result for the finite multidimensional contact process*, Canad. Math. Bull. 36 (1993), 216–226, [doi:10.4153/CMB-1993-031-3](https://doi.org/10.4153/CMB-1993-031-3).
* T. S. Mountford, *Existence of a constant for finite system extinction*, J. Stat. Phys. 96 (1999), 1331–1341, [doi:10.1023/A:1004652719999](https://doi.org/10.1023/A:1004652719999). Abstract only.
* T. Mountford, J.-C. Mourrat, D. Valesin, Q. Yao, *Exponential extinction time of the contact process on finite graphs*, Stochastic Process. Appl. 126 (2016), 1974–2013, [arXiv:1203.2972](https://arxiv.org/abs/1203.2972).
* B. Schapira, D. Valesin, *Extinction time for the contact process on general graphs*, Probab. Theory Related Fields 169 (2017), 871–899, [arXiv:1509.04133](https://arxiv.org/abs/1509.04133).
* B. Schapira, D. Valesin, *Exponential rate for the contact process extinction time*, Ann. Fac. Sci. Toulouse Math. 30 (2021), 503–526, [arXiv:1806.04491](https://arxiv.org/abs/1806.04491).
* R. H. Schonmann, *Metastability for the contact process*, J. Stat. Phys. 41 (1985), 445–464. Known to us through Mountford (1993).
* A. Simonis, *Metastability of the $d$-dimensional contact process*, J. Stat. Phys. 83 (1996), 1225–1239, [doi:10.1007/BF02179561](https://doi.org/10.1007/BF02179561). Abstract only.

## 9. What is not claimed

* We give no numerical bound for $c$, and no bound for the size of the first box that passes at rate $c+\eta$. The constants $\gamma$ and $m_0$ in (M) are not explicit, and nothing here that uses (M) is uniform as $\lambda\downarrow c$. So Corollary 6 has no rate of convergence. The numbers $n_0$ and $n_2$ are explicit but astronomically large.
* "Polynomial" refers to the size of the boxes and to the cost of one random sample. Sampling gives statistical evidence for $\lambda>c$, not a proof. The exact computation of $\delta_\lambda(n,T)$ described in Section 7 takes a time exponential in $n^2$.
* Theorem M is quoted and was not checked by us. Theorems 1 and 2 and the implications (c) to (d) to (a) in Corollary 5 do not use it.
* We do not claim that the exponent $1+\varepsilon$ is best possible. For rates above $\lambda_c(\mathbb Z)$ a shorter time follows from earlier work (Section 8).
* No priority is claimed. A search cannot prove that no earlier statement exists.
