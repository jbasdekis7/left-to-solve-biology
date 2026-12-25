# A population cap criterion below the threshold and anytime-valid sequential tests

Checked inside the project by a second reader. No outside review yet.

By @jbasdekis7 with Claude Code (Claude Opus 5.6) and subagents, 25 December 2026.

The tools are known. A finite criterion of the same form is known in percolation: H. Duminil-Copin and V. Tassion (2016) show that a parameter is below the threshold exactly if, for some finite set $S$ containing the origin, the expected number of open edges on the boundary of $S$ that are reached from the origin inside $S$ is less than one. Theorem 1 and Corollary 3 below are an analogue for the contact process, with a stopping time in place of the set $S$. Additivity of the contact process goes back to T. E. Harris (1978). J. M. Swart (2018) uses a harmonic function, which exists when the mean number of infected sites does not decay exponentially, in his proof of sharpness. Comparison with a branching process, as in Section 4, is a standard way to prove extinction. The finiteness of the total infection below the threshold is a theorem of C. Bezuidenhout and G. Grimmett (1991) on $\mathbb Z^d$ and of M. Aizenman and P. Jung (2007) on transitive graphs. The test is an instance of testing by betting, see I. Waudby-Smith and A. Ramdas (2020), with Ville's inequality (1939). Statistical bounds for critical points with a rigorous error probability are known in percolation, see O. Riordan and M. Walters (2007) and the earlier papers named in [SURVIVAL-TESTS.md](SURVIVAL-TESTS.md). We found no earlier statement of the criterion and of the test for the contact process in our search. References are at the end.

## 1. Setting and results

Let $G$ be an infinite connected graph, simple and undirected, that is vertex-transitive of degree $d<\infty$. So $d\ge2$. Fix a vertex $o$. Let $B(R)$ be the set of vertices at distance at most $R$ from $o$.

In the contact process an infected site recovers at rate one and infects each healthy neighbor at rate $\lambda\ge0$. Let $\xi_t^A$ be the infected set at time $t$ when the process starts from the finite set $A$, and $\xi_t=\xi_t^{\lbrace o\rbrace}$. The process survives from $A$ if $\xi_t^A\ne\varnothing$ for all $t$. Let $\rho(\lambda)$ be the probability of survival from $\lbrace o\rbrace$ and
$$
 c=\inf\lbrace\lambda:\rho(\lambda)>0\rbrace .
$$
Since $\rho$ is nondecreasing, $\rho(\lambda)>0$ for all $\lambda>c$. Moreover $c\le2$. Indeed $G$ contains shortest paths of every length $2n$. By transitivity their midpoints can be moved to $o$, and by compactness $G$ contains a two-sided infinite path without repeated vertices. The process on $G$ dominates the process on this path. So $c$ is at most the critical rate of $\mathbb Z$, which is at most $2$ by R. Holley and T. M. Liggett (1978). The bound $c<\infty$ is needed only to speak about the rate $\lambda=c$. Nothing is assumed about survival at $\lambda=c$.

**The chain of marks.** At an infected site marks arrive at rate $1+d\lambda$: a recovery at rate one and an arrow to each neighbor at rate $\lambda$. An arrow to an infected site has no effect. Let $Y_0=\lbrace o\rbrace$ and let $Y_n$ be the infected set after the $n$-th mark. Given $Y_n=A\ne\varnothing$, choose $x\in A$ uniformly. With probability $1/(1+d\lambda)$ put $Y_{n+1}=A\setminus\lbrace x\rbrace$. For each neighbor $y$ of $x$, with probability $\lambda/(1+d\lambda)$, put $Y_{n+1}=A\cup\lbrace y\rbrace$. The empty set is absorbing. The number of infected sites is dominated by a pure birth process with rate $d\lambda$ per particle. So there are finitely many marks in finite time, and survival means that $Y_n\ne\varnothing$ for all $n$.

**Stopping rules.** For $K\ge2$ and $R\ge1$ let

* $\tau_K$ be the first $n$ such that $Y_n$ is empty or has $K$ sites,
* $\tau_{K,R}$ be the first $n$ such that $Y_n$ is empty, or has $K$ sites, or has a site outside $B(R)$.

The number of infected sites changes by at most one in a step, so it cannot jump over $K$. Clearly $\tau_{K,R}\le\tau_K$. Put
$$
 \sigma_K(\lambda)=\mathbb P_\lambda\big(|\xi_t|\ge K\text{ for some }t\big),\qquad
 F_{K,R}(\lambda)=\mathbb E_\lambda|Y_{\tau_{K,R}}| ,\qquad F_K=F_{K,K}.
$$
Here $\sigma_K$ is defined for all $K\ge1$, and $\sigma_1=1$. For $K\ge2$ we have $\mathbb E|Y_{\tau_K}|=K\sigma_K$.

**Theorem 1 (population cap).** Let $\lambda\ge c$. Then
$$
 K\sigma_K(\lambda)\ge1\quad\text{for every }K\ge1, \tag{1}
$$
and $\mathbb E_\lambda|Y_\tau|\ge1$ for every $K\ge2$ and every stopping time $\tau\le\tau_K$ of the chain. In particular $F_{K,R}(\lambda)\ge1$ for all $K\ge2$, $R\ge1$. So each of the inequalities $K\sigma_K(\lambda)<1$ and $F_{K,R}(\lambda)<1$, for a single choice of $K$ or of $(K,R)$, proves $\lambda<c$.

Let $m(t)=\mathbb E|\xi_t|$, $\chi=\int_0^\infty m(t)dt$ and $M=\sup_tm(t)$, all at the rate $\lambda$.

**Theorem 2 (the criterion is complete, with a rate).** Suppose $\chi(\lambda)<\infty$. Then $M\le1+d\lambda\chi$. With $Q=2\chi^2(1+2d\lambda M\chi)$ we have for every $K\ge2$
$$
 K\sigma_K(\lambda)\le\frac{8Q}{K},\qquad
 F_K(\lambda)\le\frac{(8+2d^2\lambda^2)Q+2d\lambda\chi}{K}. \tag{2}
$$

Aizenman and Jung proved $\chi(\lambda)<\infty$ for every $\lambda<c$ on every transitive graph (their Theorem 1.2). With this quoted theorem we obtain the following.

**Corollary 3.** For every $\lambda\ge0$ the following are equivalent: $\lambda<c$; $K\sigma_K(\lambda)<1$ for some $K\ge2$; $F_K(\lambda)<1$ for some $K\ge2$. The numbers $\lambda_K=\sup\lbrace\lambda:K\sigma_K(\lambda)<1\rbrace$, $K\ge2$, satisfy $\lambda_K\le c$ and $\lambda_K\to c$. At the critical rate
$$
 \mathbb P_c\big(|\xi_t|\ge K\text{ for some }t\big)\ge\frac1K\qquad\text{for every }K\ge1 .
$$

*Proof.* If $\lambda<c$, then the bounds in (2) tend to zero as $K\to\infty$. The converse, $\lambda_K\le c$ and the last claim are Theorem 1. The first bound in (2) gives $K\sigma_K(\lambda)<1$, and so $\lambda_K\ge\lambda$, for every $\lambda<c$ and all large $K$. $\square$

**What is finite here.** $F_{K,R}(\lambda)$ is the entry for the set $\lbrace o\rbrace$ of the unique solution of a finite linear system. The unknowns are indexed by the nonempty subsets of $B(R)$ with fewer than $K$ sites. The system needs only $\lambda$, $d$ and the graph induced on $B(R)$, because the only thing that matters outside is that the process has left. The definition of $K\sigma_K(\lambda)$ is not of this kind. For $K\ge3$ a cluster with fewer than $K$ sites can travel arbitrarily far before it dies or grows to $K$ sites: it infects a neighbor, recovers at the old site, and repeats this. So we cannot say that $K\sigma_K$ needs only the ball of radius $K$. This is why the stop at the boundary of the ball is added in $F_K$. Theorem 1 allows this stop, since it holds for every stopping time up to $\tau_K$.

## 2. Proof of Theorem 1

**Lemma 4.** Let $\lambda\ge c$. There is a function $h$ on the finite sets of vertices with these properties.

* (a) $h(\varnothing)=0$, and $h(\lbrace x\rbrace)=1$ for every vertex $x$.
* (b) $0\le h(A)\le|A|$, and $h(A\cup B)+h(A\cap B)\le h(A)+h(B)$. Also $h(A)\le h(B)$ if $A\subset B$.
* (c) $h$ is invariant under the automorphisms of $G$.
* (d) $h(A)=\mathbb E_\lambda[h(Y_1)\mid Y_0=A]$ for every finite $A$.

*Proof.* Let first $\lambda>c$. In the graphical representation (recovery marks and arrows given by independent Poisson processes) $\xi_t^A=\bigcup_{x\in A}\xi_t^{\lbrace x\rbrace}$. Let $S$ be the random set of vertices $x$ from which the process survives. If $A$ is finite and $\xi_t^A\ne\varnothing$ for all $t$, then some $x\in A$ has $\xi_t^{\lbrace x\rbrace}\ne\varnothing$ for arbitrarily large $t$, hence for all $t$. So the process survives from $A$ exactly if $A\cap S\ne\varnothing$. Put $h(A)=\mathbb P(A\cap S\ne\varnothing)/\rho(\lambda)$. By transitivity $\mathbb P(x\in S)=\rho(\lambda)>0$ for every $x$, which gives (a). Monotonicity and (c) are clear, and $h(A)\le|A|$ is the union bound. For the second inequality in (b) note that
$$
 1_{S\cap(A\cup B)\ne\varnothing}+1_{S\cap A\cap B\ne\varnothing}\le1_{S\cap A\ne\varnothing}+1_{S\cap B\ne\varnothing}.
$$
If $S$ meets $A\cap B$, both sides are $2$. If $S$ meets $A\cup B$ but not $A\cap B$, the left side is $1$ and the right side is at least $1$. Otherwise the left side is $0$. Property (d) is the Markov property at the first mark.

Now let $\lambda=c$. Take rates $\lambda_n>c$ with $\lambda_n\to c$ and their functions $h_n$. There are countably many finite sets $A$, and $h_n(A)\in[0,|A|]$. So a subsequence converges for every finite $A$. The properties (a), (b), (c) pass to the limit. So does (d), because it is a finite sum whose coefficients are continuous in $\lambda$. $\square$

*Proof of Theorem 1.* The case $K=1$ of (1) is trivial. Let $K\ge2$ and let $\tau\le\tau_K$ be a stopping time. From a state with at least one and at most $K-1$ sites, the next $K-1$ steps lead to $\varnothing$ with probability at least $(1+d\lambda)^{-(K-1)}$, since recoveries in a row suffice. Hence
$$
 \mathbb P(\tau_K>n(K-1))\le\big(1-(1+d\lambda)^{-(K-1)}\big)^n , \tag{3}
$$
and $\tau\le\tau_K<\infty$ almost surely. By (d) the sequence $h(Y_{n\wedge\tau})$ is a martingale. It lies in $[0,K]$, because $|Y_{n\wedge\tau}|\le K$. Bounded convergence and (b) give
$$
 1=h(\lbrace o\rbrace)=\mathbb E h(Y_\tau)\le\mathbb E|Y_\tau| . \tag{4}
$$
For $\tau=\tau_K$ the right side is $K\sigma_K(\lambda)$. $\square$

The proof treats $\lambda=c$ without knowing whether the process survives there. This is why the conclusion of the criterion is the strict inequality $\lambda<c$.

## 3. Proof of Theorem 2

**Families.** Attach a label to every initially infected site. A newly infected site gets the label of the site that infected it. Let the sites with label $w$ use their own graphical representation $G^w$, independent for different labels: a site with label $w$ recovers at the recovery marks of $G^w$ and sends the arrows of $G^w$, which are effective if the target is healthy. At every time each infected site uses fresh Poisson marks with the correct rates, so the union of the families is a contact process. Let $D^w$ be the family of $w$, and let $\zeta^w$ be the contact process from the initial site $w$ that uses all marks of $G^w$. Then $D^w_t\subset\zeta^w_t$ for all $t$. Indeed a recovery in $G^w$ acts on both sets, and an arrow that enlarges $D^w$ starts in $D^w\subset\zeta^w$ and so has its target in $\zeta^w$. The processes $\zeta^w$ are independent.

Fix $\lambda$ with $\chi<\infty$. By domination by the pure birth process all moments of $|\xi_t|$ are finite and locally bounded in $t$.

**Step 0.** The expected rate of new infections at time $t$ is at most $d\lambda m(t)$. So $m(t)\le1+d\lambda\int_0^tm(s)ds$ and $M\le1+d\lambda\chi$.

**Step 1: the second moment.** For all $s\ge0$
$$
 \mathbb E|\xi_s|^2\le m(s)+2d\lambda\int_0^sm(u)m(s-u)^2du . \tag{5}
$$
Each infected site $x\in\xi_s$ has a unique line of infection back to $o$: follow $x$ back to the time of its last infection, go to the infecting site, and so on. Take $x\ne y$ in $\xi_s$ and follow both lines back until they meet for the first time. They meet at a time $u$ at which a site $z$ infects a healthy neighbor $z'$. One of the two lines passes through $z'$ just after time $u$, the other one stays at $z$. For an effective infection $z\to z'$ at time $u$ let $D_z,D_{z'}$ be the sets of sites of $\xi_s$ whose lines are at $z$, respectively at $z'$, just after time $u$. Then the number of ordered pairs $x\ne y$ in $\xi_s$ is the sum of $2|D_z||D_{z'}|$ over all effective infections before time $s$. Given the history up to and including such an infection, the family bound with one label for each infected site gives $\mathbb E|D_z||D_{z'}|\le m(s-u)^2$, by independence and transitivity. The rate of effective infections at time $u$ is at most $d\lambda|\xi_u|$. Taking expectations gives (5).

**Step 2.** Let $V=\int_0^\infty|\xi_t|dt$, so $\mathbb EV=\chi$. Additivity gives $\mathbb E|\xi^A_t|\le|A|m(t)$. By the Markov property and (5)
$$
 \mathbb EV^2=2\int_0^\infty\mathbb E\Big[|\xi_s|\int_s^\infty|\xi_u|du\Big]ds\le2\chi\int_0^\infty\mathbb E|\xi_s|^2ds
 \le2\chi\Big(\chi+2d\lambda\chi\int_0^\infty m(t)^2dt\Big)\le Q,
$$
because $\int m^2\le M\chi$.

**Step 3: the first bound in (2).** Suppose $|\xi_t|=K$ for some $t$, and let $T$ be the first such time. The $K$ sites infected at time $T$ stay infected at least until their next recovery marks. So on this event $V\ge\Gamma$, where $\Gamma$ is a sum of $K$ independent exponential variables of mean one, independent of the history up to $T$. The event $\Gamma<K/2$ says that a Poisson variable of mean $K/2$ is at least $K$. By Markov's inequality it has probability at most $1/2$. Hence $\mathbb P(V\ge K/2)\ge\sigma_K/2$, and by Chebyshev's inequality
$$
 \sigma_K\le2\mathbb P(V\ge K/2)\le\frac{8\mathbb EV^2}{K^2}\le\frac{8Q}{K^2}.
$$

**Step 4: the second bound in (2).** Let $I_t$ be the number of effective infections up to time $t$ and $C_t$ its compensator. Then $C_t\le d\lambda\int_0^t|\xi_s|ds\le d\lambda V$. Since $I$ is a counting process, $\mathbb E(I_t-C_t)^2=\mathbb EC_t$. So
$$
 \mathbb EI_t^2\le2\mathbb E(I_t-C_t)^2+2\mathbb EC_t^2\le2d\lambda\chi+2d^2\lambda^2Q .
$$
Monotone convergence gives the same bound for $I=\lim_tI_t$. An effective infection raises the largest distance from $o$ reached so far by at most one. To leave $B(K)$ the process needs more than $K$ effective infections. So $\mathbb P(\xi_t\not\subset B(K)\text{ for some }t)\le\mathbb EI^2/K^2$. If $Y_{\tau_{K,K}}$ is not empty, then the process has reached $K$ sites or has left $B(K)$, and $|Y_{\tau_{K,K}}|\le K$. Therefore
$$
 F_K\le K\Big(\frac{8Q}{K^2}+\frac{2d\lambda\chi+2d^2\lambda^2Q}{K^2}\Big),
$$
which is the second bound in (2). $\square$

**Remark (conditional rate).** Suppose $\chi(c-\delta)\le a\delta^{-g}$ for all small $\delta>0$, with constants $a,g>0$. Since $\chi\ge1$ and $M\le1+d\lambda\chi$, we have $Q\le C\chi^4$ near $c$. So (2) gives $c-\lambda_K\le C'K^{-1/(4g)}$ for large $K$. We do not prove such a bound on $\chi$.

## 4. What one success gives without the quoted theorem

**Proposition 5.** Suppose $\theta=K\sigma_K(\lambda)<1$ for some $K\ge2$. Then the process dies out at rate $\lambda$, $\chi(\lambda)<\infty$, and for every $K'\ge1$
$$
 K'\sigma_{K'}(\lambda)\le\frac{K^2}{K'}\Big(\frac1{(1-\theta)^2}+\frac{K\theta}{(1-\theta)^3}\Big). \tag{6}
$$

*Proof.* Run the process from $o$ until it is empty or has $K$ sites. In the second case give each of the $K$ sites a new label and an independent graphical representation, let each of them start its own process, run each until it is empty or has $K$ sites, and so on. By the family argument of Section 3, applied again after each relabeling, the true process is contained in the union of these runs. (Some labels may have no infected site in the true process, but their runs are counted as well.) The runs form a Galton–Watson tree. The number of children is $K$ with probability $\sigma_K$ and $0$ otherwise, with mean $\theta$ and variance $K\theta-\theta^2\le K\theta$. The total number $N$ of runs satisfies $\mathbb EN=1/(1-\theta)$ and $\mathrm{Var}(N)\le K\theta/(1-\theta)^3$. So $N<\infty$ and every run is finite, and the process dies out.

At any time the population is at most $K$ times the number of current runs, so $|\xi_t|\le KN$. Hence $\sigma_{K'}\le\mathbb P(KN\ge K')\le K^2\mathbb EN^2/K'^2$, which is (6). In one run the integral of the population over time has the mean $\mathbb E\tau_K/(1+d\lambda)$, because a set of $n$ infected sites waits for its next mark a time of mean $1/(n(1+d\lambda))$. This is finite by (3). Whether a run takes place is independent of what happens in it. So $\chi(\lambda)\le\mathbb EN\cdot\mathbb E\tau_K/(1+d\lambda)<\infty$. $\square$

**A second proof of the criterion.** The function $\sigma_K$ is continuous in $\lambda$. Indeed the probability to reach $K$ sites within $n$ steps is a finite sum of products of step probabilities, and by (3) the rest is small uniformly for bounded $\lambda$. So $K\sigma_K(\lambda)<1$ implies $K\sigma_K(\lambda')<1$ for some $\lambda'>\lambda$. By Proposition 5 the process dies out at $\lambda'$. Hence $\lambda<\lambda'\le c$. This gives (1) again, without a harmonic function. Section 2 gives more, since it covers all stopping times and the better weights in Section 6.

Theorem 2 and Proposition 5 also show, without any quoted theorem, that $\chi(\lambda)<\infty$ holds if and only if $K\sigma_K(\lambda)<1$ for some $K\ge2$.

**Remark (monotonicity in $K$).** We do not know whether $\lambda_K$ is nondecreasing in $K$. A monotone variant is $U_K(\lambda)=\inf_\tau\mathbb E_\lambda|Y_\tau|$ over all stopping times $\tau\le\tau_{K,K}$. Since $\tau_{K,K}\le\tau_{K+1,K+1}$, it is nonincreasing in $K$. Moreover $U_K\le F_K$, and $U_K(\lambda)\ge1$ for $\lambda\ge c$ by Theorem 1. So $\lambda<c$ if and only if $U_K(\lambda)<1$ for some $K$, and then this holds for all larger $K$.

## 5. The sequential test

Fix a rate $\lambda_0>0$. We want to reject the hypothesis $c\le\lambda_0$ from simulated runs. Fix $K\ge2$, a stopping time $\tau\le\tau_K$ of the chain, for example $\tau_{K,R}$, a rate $\lambda_1\ge\lambda_0$, and a number $\beta$ with $0<\beta\le1/(K-1)$. Let $X_1,X_2,\ldots$ be the values of $|Y_\tau|$ in independent runs of the chain at rate $\lambda_1$. So $0\le X_i\le K$. Put $W_0=1$ and
$$
 W_n=\prod_{i=1}^n\big(1+\beta(1-X_i)\big). \tag{7}
$$
All factors are nonnegative, because $1+\beta(1-K)\ge0$.

**Theorem 6 (error probability).** If $c\le\lambda_0$, then for every $\alpha\in(0,1)$
$$
 \mathbb P\Big(W_n\ge\frac1\alpha\text{ for some }n\ge1\Big)\le\alpha . \tag{8}
$$

*Proof.* Since $\lambda_1\ge\lambda_0\ge c$, Lemma 4 gives a function $h$ for the rate $\lambda_1$. It is unknown but not random. Let $H_i=h(Y_\tau)$ in the $i$-th run. By (4) and (b), $\mathbb EH_i=1$ and $0\le H_i\le X_i\le K$, and the $H_i$ are independent. So $M_n=\prod_{i\le n}(1+\beta(1-H_i))$ is a product of independent nonnegative factors of mean one, that is, a nonnegative martingale with $M_0=1$. Factor by factor $0\le W_n\le M_n$. Let $\nu$ be the first $n$ with $M_n\ge1/\alpha$. Optional stopping at $\nu\wedge n$ gives $1=\mathbb EM_{\nu\wedge n}\ge\alpha^{-1}\mathbb P(\nu\le n)$. Let $n\to\infty$. This is Ville's inequality, $\mathbb P(\sup_nM_n\ge1/\alpha)\le\alpha$, and (8) follows. $\square$

**Remarks.**

1. The inequality holds for all $n$ at once. So one may look at $W_n$ after every run, stop when it reaches $1/\alpha$, or go on later. No normal approximation and no estimate of a variance is used.
2. In each round $K$, $\tau$, $\lambda_1\ge\lambda_0$ and $\beta$ may be chosen from the results of the earlier rounds. Given the past the factor of the dominating martingale still has mean one. A mixture $\sum_jp_jW^{(j)}_n$ with fixed weights $p_j\ge0$, $\sum_jp_j=1$, of processes of this kind that run in common rounds also satisfies (8), since it is dominated by the same mixture of martingales. The weights $p_j$ must be fixed before the first run. The choices of $K$, $\tau$, $\lambda_1$ and $\beta$ for a round must be made before the data of that round are seen.
3. The state must be taken at a stopping time. If a program stops because an arrow points to a site outside its window, then this site must be counted in $X_i$.
4. Suppose rates $\lambda_0^{(1)}<\lambda_0^{(2)}<\cdots$ are tested in this order, each with a test of level $\alpha$ fixed in advance, and the procedure ends at the first rate that is not rejected. Then the probability that some hypothesis $c\le\lambda_0^{(j)}$ is rejected although it is true is at most $\alpha$. For this can happen only if the hypothesis with the smallest $\lambda_0^{(j)}\ge c$ is rejected.
5. Each factor in (7) is at most $K/(K-1)$, and $\log(K/(K-1))\le1/(K-1)$. So at least $(K-1)\log(1/\alpha)$ runs are needed for a rejection.
6. For $\beta=1/(K-1)$ a single run with $X_i=K$ makes $W_n=0$ for ever. If $\tau=\tau_K$, this happens almost surely at some time, and already in the first run with the probability $\sigma_K(\lambda_1)>0$. The test is still valid, but it then rejects with probability less than one. By Proposition 7 a smaller $\beta$ gives rejection almost surely if $\lambda_1=\lambda_0$ and $\mathbb E_{\lambda_0}|Y_\tau|<1$.

**Proposition 7 (power).** Let the runs be made at the rate $\lambda_1=\lambda_0$ and suppose $F=\mathbb E_{\lambda_0}|Y_\tau|<1$. If
$$
 0<\beta\le\frac1{2(K-1)}\quad\text{and}\quad\beta<\frac{1-F}{(K-1)^2}, \tag{9}
$$
then $W_n\to\infty$ almost surely.

*Proof.* Since $0\le X_i\le K$ and $K\ge2$, we have $|1-X_i|\le K-1$, so $\beta(1-X_i)\ge-1/2$. For $x\ge-1/2$ we have $\log(1+x)\ge x-x^2$: the difference has derivative $x(1+2x)/(1+x)$, so its minimum is at $x=0$, where it vanishes. Hence $\mathbb E\log(1+\beta(1-X_i))\ge\beta(1-F)-\beta^2(K-1)^2>0$. The terms are bounded, and the law of large numbers gives $\log W_n\to\infty$. $\square$

**Corollary 8 (one test for all rates below the threshold).** For given $\lambda_0>0$ and $\alpha\in(0,1)$ there is an explicit procedure on simulated runs at rate $\lambda_0$ with these two properties. If $c\le\lambda_0$, then the probability that it ever rejects is at most $\alpha$. If $c>\lambda_0$, then it rejects after finitely many runs almost surely.

*Proof.* In round $n$ make, for each $j\le n$, one new independent run with $K=2^j$ and $\tau=\tau_{K,K}$. For $i,j\ge1$ let $W_n^{(i,j)}$ be the product (7) with $\beta=2^{-i}/(2^j-1)$ over the runs with $K=2^j$ made in the rounds $\max(i,j),\ldots,n$. The empty product is $1$. Reject when
$$
 \sum_{i,j\ge1}2^{-i-j}W_n^{(i,j)}\ge\frac1\alpha . \tag{10}
$$
In round $n$ only the terms with $i,j\le n$ differ from their weights, so the sum is computable. If $c\le\lambda_0$, then the sum is dominated by the same mixture of the martingales from the proof of Theorem 6. This is a nonnegative martingale with mean one with respect to the rounds, and Ville's inequality applies. If $c>\lambda_0$, then by Corollary 3 and the bound (2) there is a $j$ with $F_{2^j}(\lambda_0)<1$. For large $i$ the number $\beta$ satisfies (9). So $W_n^{(i,j)}\to\infty$ almost surely, and (10) happens at some finite $n$. $\square$

The error bound in Corollary 8 uses only Lemma 4 and Ville's inequality. The statement for $c>\lambda_0$ uses the quoted theorem of Aizenman and Jung.

**What the error probability means.** The rate $c$ is a number and not random. The statement "$c\le\lambda_0$ was rejected at level $\alpha$" means: if $c\le\lambda_0$ were true, then the procedure, fixed in advance and run with ideal random bits by a correct program, would reject with probability at most $\alpha$. It is not a proof that $c>\lambda_0$. By contrast, an exact or rigorously rounded evaluation of the finite system for $F_{K,R}(\lambda_0)$ with a value below one is a proof.

## 6. A smaller weight on edge-transitive graphs

The bound $h(A)\le|A|$ can be improved. Suppose that the automorphism group of $G$ is also transitive on the undirected edges, as for $\mathbb Z^d$. For a finite set $A$ with $n$ sites, whose induced subgraph has $k$ connected components, and $\lambda>0$ put
$$
 w_\lambda(A)=\min\Big(n,\ k+\frac{n-k}{d\lambda}\Big),\qquad w_\lambda(\varnothing)=0 .
$$

**Proposition 9.** Let $\lambda\ge c$ and let $h$ be a function as in Lemma 4. Then $h(A)\le w_\lambda(A)$ for every finite $A$. Consequently $\mathbb E_\lambda w_\lambda(Y_\tau)\ge1$ for every $K\ge2$ and every stopping time $\tau\le\tau_K$. Theorem 6 remains true if $X_i=|Y_\tau|$ is replaced by $X_i=w_{\lambda_0}(Y_\tau)$.

*Proof.* Taking $K=2$ in (1), where $\sigma_2=d\lambda/(1+d\lambda)$, shows $\lambda>0$. By (c) the value $h(\lbrace x,y\rbrace)=p$ is the same for all edges $xy$. Property (d) for $A=\lbrace o\rbrace$ reads $1=d\lambda p/(1+d\lambda)$, so $p=1+1/(d\lambda)$. Order the sites of a component of $A$ as $x_1,\ldots,x_m$ so that each $x_i$ with $i\ge2$ is adjacent to some $x_j$ with $j<i$. Apply (b) to $A'=\lbrace x_1,\ldots,x_{i-1}\rbrace$ and $B'=\lbrace x_j,x_i\rbrace$, whose intersection is $\lbrace x_j\rbrace$. This gives
$$
 h(A'\cup\lbrace x_i\rbrace)-h(A')\le h(\lbrace x_j,x_i\rbrace)-h(\lbrace x_j\rbrace)=\frac1{d\lambda}.
$$
So $h\le1+(m-1)/(d\lambda)$ for a component with $m$ sites. By (b) and $h(\varnothing)=0$, $h$ is subadditive over the components. Together with $h(A)\le n$ this proves $h\le w_\lambda$. The second claim follows from $1=\mathbb Eh(Y_\tau)$ in (4).

For the test let $h$ belong to the rate $\lambda_1\ge\lambda_0$ of the runs. Since $w_\lambda$ is nonincreasing in $\lambda$, we have $h\le w_{\lambda_1}\le w_{\lambda_0}$, and $w_{\lambda_0}(Y_\tau)\le|Y_\tau|\le K$. So $0\le H_i\le X_i\le K$ holds again, and the proof of Theorem 6 applies. $\square$

Since $w_\lambda(A)\le|A|$, this test is at least as strong as the one with $|Y_\tau|$: with the same runs and the same $\beta$ its $W_n$ is never smaller.

## 7. What is not claimed

* No numerical bound for $c$ and no simulation result is given here. A rejection by the test is a statistical statement and not a proof.
* The completeness in Corollary 3 and the power in Corollary 8 rest on the quoted theorem of Aizenman and Jung. The criterion itself, Theorem 1, does not.
* The bound (2) contains $\chi(\lambda)$, for which no explicit estimate near $c$ is given. So there is no explicit rate for $\lambda_K\to c$.
* We do not know whether $\lambda_K$ is monotone in $K$. Nothing is said about survival at $c$.
* The size of the linear system for $F_{K,R}$ grows very fast with $K$ and $R$. We do not claim that it is practical.

Tests in the other direction, which prove $\lambda>c$ on $\mathbb Z^2$, are in [SURVIVAL-TESTS.md](SURVIVAL-TESTS.md). Another use of a critical harmonic function for finite tests is in [networks/GROWTH.md](networks/GROWTH.md). No proof here depends on these two files. They have had no outside review either.

## References

* M. Aizenman and P. Jung, *On the critical behavior at the lower phase transition of the contact process*, ALEA 3 (2007) 301–320, [arXiv:math/0603227](https://arxiv.org/abs/math/0603227). Theorem 1.2 says that $\sup\lbrace\lambda:\chi(\lambda)<\infty\rbrace$ equals the threshold for a positive density of the upper invariant measure. By duality this density is the survival probability from one site, so the threshold is $c$. We read the statement in the arXiv version.
* C. Bezuidenhout and G. Grimmett, *Exponential decay for subcritical contact and percolation processes*, Ann. Probab. 19 (1991) 984–1009.
* H. Duminil-Copin and V. Tassion, *A new proof of the sharpness of the phase transition for Bernoulli percolation and the Ising model*, Comm. Math. Phys. 343 (2016) 725–745, [arXiv:1502.03050](https://arxiv.org/abs/1502.03050). The expected number is formula (1.1) there. We read Sections 1.1 and 1.2 in the arXiv version, not the whole proof.
* T. E. Harris, *Additive set-valued Markov processes and graphical methods*, Ann. Probab. 6 (1978) 355–378. Not read by us, cited from later accounts. The additivity that is used here is immediate from the graphical representation.
* R. Holley and T. M. Liggett, *The survival of contact processes*, Ann. Probab. 6 (1978) 198–206. Used only for $c(\mathbb Z)\le2$, cited from later accounts.
* O. Riordan and M. Walters, *Rigorous confidence intervals for critical probabilities*, Phys. Rev. E 76 (2007) 011110, [arXiv:math/0702232](https://arxiv.org/abs/math/0702232).
* J. M. Swart, *A simple proof of exponential decay of subcritical contact processes*, Probab. Theory Relat. Fields 170 (2018) 1–9, [arXiv:1603.09142](https://arxiv.org/abs/1603.09142).
* J. Ville, *Étude critique de la notion de collectif*, Gauthier-Villars, Paris, 1939. Not read by us. The inequality is proved above.
* I. Waudby-Smith and A. Ramdas, *Estimating means of bounded random variables by betting*, [arXiv:2010.09686](https://arxiv.org/abs/2010.09686), 2020.
