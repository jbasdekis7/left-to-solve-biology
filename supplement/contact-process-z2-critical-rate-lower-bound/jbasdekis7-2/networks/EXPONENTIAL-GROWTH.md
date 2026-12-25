# On quasi-transitive graphs of exponential growth the critical contact process does not survive locally

Checked inside the project by a second reader. No outside review yet.

By @jbasdekis7 with Claude Code (Claude Opus 5.6) and subagents, 25 December 2026.

The argument is the one T. Hutchcroft gave for Bernoulli percolation in *Critical percolation on any quasi-transitive graph of exponential growth has no infinite clusters*, C. R. Math. 354 (2016) 944–947, [arXiv:1605.05301](https://arxiv.org/abs/1605.05301). We carry it over to the contact process. For the frog model O. Angel, D. de la Riva, J. Hermon and Y. Shi state the analogue of the bound (b) below, see Section 6. The proof of sharpness in Section 5 uses an idea of J. M. Swart, cited in Section 1.

## Setting and statement

Let $G$ be an infinite, connected, locally finite, undirected graph without loops or multiple edges. It is *quasi-transitive* if its automorphism group has finitely many vertex orbits, and *transitive* if it has one. In both cases the maximum degree $D$ is finite. Write $d(x,y)$ for the graph distance and $B(x,n)$ for the ball of all vertices at distance at most $n$ from $x$, with all edges of $G$ between them. The number of its vertices is $|B(x,n)|$.

In the contact process an infected vertex recovers at rate one and infects each healthy neighbor at rate $\lambda\ge0$. The rate $\lambda$ is the same for all edges and for both directions of an edge. Let $\xi_t$ be the set of infected vertices at time $t$. Write $\mathbb P_\lambda^A,\mathbb E_\lambda^A$ for the process started from a finite set $A$, and $\mathbb P_\lambda^x,\mathbb E_\lambda^x$ if $A$ consists of one vertex $x$.

* The global threshold $c(G)$ is the supremum of the rates at which the process started from one vertex dies out almost surely.
* The process *survives locally* at rate $\lambda$ if for some vertex $x$ there is positive probability under $\mathbb P_\lambda^x$ that $x$ is infected at arbitrarily large times. The local threshold $c_{\rm loc}(G)$ is the infimum of the rates with local survival.

If the process survives globally or locally at some rate, it does so at every larger rate. The value $c(G)$ does not depend on the starting vertex, since at positive rates every vertex can be infected from every other one. Comparison with a branching process gives $c(G)\ge1/D$. Clearly $c(G)\le c_{\rm loc}(G)$. Finally $c(G)\le c(\mathbb Z)<\infty$. Indeed $G$ has a geodesic of length $2n$ for every $n$. An automorphism moves its midpoint to one of finitely many chosen vertices. By local finiteness a subsequence of these geodesics converges to a two-sided infinite geodesic, that is, to a copy of $\mathbb Z$ in $G$. The process confined to this copy is the process on $\mathbb Z$, and it is contained in the process on $G$. T. E. Harris, *Contact interactions on a lattice*, Ann. Probab. 2 (1974) 969–988, proved that $c(\mathbb Z)$ is finite. R. Holley and T. M. Liggett, *The survival of contact processes*, Ann. Probab. 6 (1978) 198–206, proved $c(\mathbb Z)\le2$. We cite both from later accounts and use only that $c(\mathbb Z)$ is finite.

For integers $n\ge0$ put
$$
 u_\lambda(x,y)=\mathbb P_\lambda^x(y\in\xi_t\text{ for some }t\ge0),\qquad
 U_\lambda(n)=\inf_{d(x,y)\le n}u_\lambda(x,y),\qquad
 \mathrm{gr}(G)=\lim_{n\to\infty}|B(x,n)|^{1/n}.
$$
On a quasi-transitive graph the last limit exists and does not depend on $x$. Indeed let $b(n)$ be the maximum of $|B(x,n)|$ over $x$, which is a maximum over finitely many orbits. The balls of radius $n$ about the points of $B(x,m)$ cover $B(x,m+n)$. So $b(m+n)\le b(m)b(n)$ and $b(n)^{1/n}$ converges by Fekete's lemma. Choose one vertex in each orbit and let $J$ be the largest distance between two chosen vertices. Every vertex has a vertex of each orbit within distance $J$. Hence $b(n-J)\le|B(x,n)|\le b(n)$ for $n\ge J$. The graph has *exponential growth* if $\mathrm{gr}(G)>1$.

Transitive graphs $G_n$ converge *locally* to a transitive graph $G$ if for every $R$ and all sufficiently large $n$ there is a graph isomorphism from a ball of radius $R$ in $G$ to a ball of radius $R$ in $G_n$ that maps center to center.

**Proposition.** Let $G$ be infinite, connected, locally finite and quasi-transitive.

(a) $U_\lambda(m+n)\ge U_\lambda(m)U_\lambda(n)$ for all $\lambda\ge0$ and all integers $m,n\ge0$.

(b) $U_\lambda(n)\le\mathrm{gr}(G)^{-n}$ for all $0\le\lambda\le c(G)$, including $\lambda=c(G)$, and all integers $n\ge1$.

(c) If $\mathrm{gr}(G)>1$, then the process does not survive locally at rate $c(G)$. More generally, for every finite set $A$ and every vertex $y$, almost surely under $\mathbb P_{c(G)}^A$ the vertex $y$ is healthy at all sufficiently large times.

(d) Let $G_1,G_2,\ldots$ and $G$ be infinite, connected, locally finite, transitive graphs such that $G_n\to G$ locally. Suppose there is $g>1$ with $\mathrm{gr}(G_n)\ge g$ for all $n$. Then
$$
 c(G)\ \le\ \liminf_{n\to\infty}c(G_n)\ \le\ \limsup_{n\to\infty}c(G_n)\ \le\ c_{\rm loc}(G),
$$
and the process on $G$ does not survive locally at the rate $\limsup_n c(G_n)$. In particular $c(G_n)\to c(G)$ if $c(G)=c_{\rm loc}(G)$. The first inequality does not need the assumption on growth.

Read backwards, (b) says that $\lambda>c(G)$ as soon as $U_\lambda(n)>\mathrm{gr}(G)^{-n}$ for one $n\ge1$.

## 1. Facts used

**Graphical representation.** Put independent Poisson processes of recovery marks with rate one on the vertices and of arrows with rate $\lambda$ on the ordered pairs of neighbors. An infection path moves forward in time, may follow arrows and meets no recovery mark. The set $\xi_t$ consists of the ends at time $t$ of the infection paths that start in $A$ at time zero. So the process started from $A$ is the union of the processes started from the points of $A$ (additivity). It increases with $A$ and, by adding arrows, with $\lambda$.

**Counting paths.** For the process started from $x$ let $\xi_t^{(R)}$ be the set of ends at time $t$ of the infection paths that stay in $B(x,R)$. We call this the process confined to the ball. A vertex of $\xi_t\setminus\xi_t^{(R)}$ is the end of an infection path with more than $R$ arrows. There are at most $D^j$ walks of $j$ steps from $x$. For each of them the expected number of increasing sequences of arrow times in $[0,t]$ is $(\lambda t)^j/j!$. Hence
$$
 0\le\mathbb E_\lambda^x|\xi_t|-\mathbb E_\lambda^x|\xi_t^{(R)}|\le\sum_{j>R}\frac{(\lambda Dt)^j}{j!},\qquad
 \mathbb E_\lambda^x|\xi_t|\le e^{\lambda Dt}. \tag{1}
$$
The same count shows that almost surely only finitely many vertices are infected up to time $t$. The confined process is a finite Markov chain with rates affine in $\lambda$, so $\mathbb E_\lambda^x|\xi_t^{(R)}|$ is continuous in $\lambda$. The sum in (1) tends to zero as $R\to\infty$, uniformly for $\lambda$ in bounded sets. So $\mathbb E_\lambda^x|\xi_t|$ is continuous in $\lambda$ for each fixed $t$.

**One unit of time.** If $\lambda>0$, then $\mathbb P_\lambda^x(y\in\xi_1)>0$ for all $x,y$. Use the arrows of a shortest path in consecutive time slots and forbid recovery marks on this path.

**Sharpness.** The main input is the following statement.

**Statement (S).** Let $G$ be infinite, connected, locally finite and quasi-transitive, and let $\lambda<c(G)$. Then for every vertex $x$ the *susceptibility* is finite, that is,
$$
 \chi_\lambda(x)=\int_0^\infty\mathbb E_\lambda^x|\xi_t|dt<\infty .
$$

The sources for the three classes are as follows. The rates in this note are symmetric, so the process is self-dual and no choice of orientation enters.

* *Transitive graphs.* M. Aizenman and P. Jung, *On the critical behavior at the lower phase transition of the contact process*, ALEA 3 (2007) 301–320, Theorem 1.2 in [arXiv:math/0603227](https://arxiv.org/abs/math/0603227). It covers every translation-invariant infection kernel of finite total rate on a transitive graph. It identifies the threshold for finite $\chi_\lambda$ with the threshold for a positive density of the upper invariant law. By self-duality this density is the survival probability from one vertex, so the second threshold is $c(G)$.
* *Cayley graphs.* J. M. Swart, *A simple proof of exponential decay of subcritical contact processes*, Probab. Theory Relat. Fields 170 (2018) 1–9, Theorem 1 in [arXiv:1603.09142](https://arxiv.org/abs/1603.09142). It covers all left-invariant rates of finite total rate on a countable group, symmetric or not. The mean number of infected vertices decays exponentially exactly when the recovery rate is above its critical value. By a change of time scale, infection rate $\lambda$ with recovery rate one corresponds to infection rate one with recovery rate $1/\lambda$.
* *Quasi-transitive graphs.* Remark 1 in Section 5 of the paper by Aizenman and Jung says, without details, that their analysis extends to graphs that are quasi-transitive in the sense that certain infection probabilities are comparable for all vertices, uniformly on bounded parameter sets. We do not rely on this remark. Section 1 of [GROWTH.md](GROWTH.md) proves (S) for undirected graphs with finitely many vertex orbits, recovery rate one and the same rate $\lambda$ on every ordered edge. Section 5 below gives that proof in full. It covers the other two classes as well.

Part (d) uses (S) for transitive graphs only.

## 2. Proof of (a) and (b)

**Part (a).** Let $d(x,z)\le m+n$. Choose $y$ on a shortest path from $x$ to $z$ with $d(x,y)\le m$ and $d(y,z)\le n$. Let $\tau$ be the first time at which $y$ is infected, for the process started from $x$. On $\tau<\infty$, the strong Markov property and monotonicity in the initial set show that the conditional probability, given the past up to $\tau$, that $z$ is infected at some time $t\ge\tau$ is at least $u_\lambda(y,z)$. Hence
$$
 u_\lambda(x,z)\ge u_\lambda(x,y)u_\lambda(y,z)\ge U_\lambda(m)U_\lambda(n).
$$
Take the infimum over $x,z$.

**Part (b) below the threshold.** Let $\lambda<c(G)$, start from $x$ and let $\tau$ be the first time at which $y$ is infected. On $\tau<\infty$ the vertex $y$ stays infected at least until the first recovery mark at $y$ after $\tau$. Given the past up to $\tau$ this waiting time has mean one. Therefore
$$
 u_\lambda(x,y)\le\int_0^\infty\mathbb P_\lambda^x(y\in\xi_t)dt. \tag{2}
$$
Fix $x$ and sum (2) over $y\in B(x,N)$. By (S),
$$
 U_\lambda(N)|B(x,N)|\le\sum_{y\in B(x,N)}u_\lambda(x,y)\le\chi_\lambda(x)<\infty .
$$
Let $n\ge1$ and use this for $N=nm$. By (a) we get $U_\lambda(n)^m\le U_\lambda(nm)\le\chi_\lambda(x)/|B(x,nm)|$. Take $m$-th roots and let $m\to\infty$. Since $|B(x,nm)|^{1/m}\to\mathrm{gr}(G)^n$, this gives $U_\lambda(n)\le\mathrm{gr}(G)^{-n}$.

**Lemma 1.** On a quasi-transitive graph the function $\lambda\mapsto U_\lambda(n)$ is nondecreasing and left-continuous on $(0,\infty)$, for every $n$.

*Proof.* For $y\in B(x,R)$ and $T>0$ let $u_\lambda^{R,T}(x,y)$ be the probability that the process from $x$ confined to $B(x,R)$ infects $y$ by time $T$. This is the probability that a finite Markov chain, with rates affine in $\lambda$, hits a given set of states by time $T$. So it is continuous in $\lambda$. It is nondecreasing in $\lambda$, $R$ and $T$. Every infection path has finitely many arrows and ends at a finite time. Therefore $u_\lambda(x,y)=\sup_{R,T}u_\lambda^{R,T}(x,y)$, and for $\lambda>0$
$$
 \sup_{\mu<\lambda}u_\mu(x,y)=\sup_{R,T}\sup_{\mu<\lambda}u_\mu^{R,T}(x,y)=\sup_{R,T}u_\lambda^{R,T}(x,y)=u_\lambda(x,y).
$$
So $u_\lambda(x,y)$ is nondecreasing and left-continuous in $\lambda$. It does not change if an automorphism is applied to both $x$ and $y$. Up to automorphisms there are only finitely many pairs with $d(x,y)\le n$, since $x$ can be moved to one of finitely many vertices and $y$ then lies in a finite ball. So $U_\lambda(n)$ is a minimum of finitely many nondecreasing left-continuous functions. ∎

**Part (b) at the threshold.** We have $c(G)\ge1/D>0$. Let $\lambda$ increase to $c(G)$ in the bound just proved and use Lemma 1.

## 3. Proof of (c)

**Lemma 2.** Let $\lambda>0$, let $A$ be a finite set and let $x,y$ be vertices. Almost surely under $\mathbb P_\lambda^A$, if $x$ is infected at arbitrarily large times, then so is $y$.

*Proof.* This is the conditional Borel–Cantelli argument. Put $p=\mathbb P_\lambda^x(y\in\xi_1)>0$. Let $\tau_1$ be the first time at which $x$ is infected, and let $\tau_{k+1}$ be the first time $t\ge\tau_k+1$ at which $x$ is infected, with value $\infty$ if there is none. These are stopping times. Let $E_k$ be the event that $\tau_k<\infty$ and $y\in\xi_{\tau_k+1}$. It is determined by the process up to time $\tau_k+1\le\tau_{k+1}$. By the strong Markov property and monotonicity in the initial set, on $\tau_k<\infty$ the conditional probability of $E_k$ given the past up to $\tau_k$ is at least $p$. By induction on $M\ge N$,
$$
 \mathbb P_\lambda^A(\tau_M<\infty\text{ and none of }E_N,\ldots,E_M\text{ occurs})\le(1-p)^{M-N+1}.
$$
Let $M\to\infty$. Almost surely, if all $\tau_k$ are finite, then $E_k$ occurs for some $k\ge N$. This holds for every $N$, so infinitely many $E_k$ occur. If $x$ is infected at arbitrarily large times, then all $\tau_k$ are finite. Since $\tau_k\ge k-1$, also $y$ is then infected at arbitrarily large times. ∎

**Lemma 3.** Let $G$ be quasi-transitive and suppose that the process survives locally at rate $\lambda$. Then there is $\beta>0$ such that $u_\lambda(x,y)\ge\beta$ for all vertices $x,y$. In particular $U_\lambda(n)\ge\beta$ for all $n$.

*Proof.* Clearly $\lambda>0$. Let $\beta(x)$ be the probability under $\mathbb P_\lambda^x$ that $x$ is infected at arbitrarily large times. By assumption $\beta(w)>0$ for some vertex $w$. Let $x$ be any vertex. By the Markov property at time one and monotonicity in the initial set, the probability under $\mathbb P_\lambda^x$ that $w$ is infected at arbitrarily large times is at least $\mathbb P_\lambda^x(w\in\xi_1)\beta(w)>0$. By Lemma 2 this is also a lower bound for $\beta(x)$. So $\beta(x)>0$ for every $x$. The function $\beta(x)$ is constant on the finitely many orbits, so it has a minimum $\beta>0$. By Lemma 2 again, under $\mathbb P_\lambda^x$ every vertex $y$ is infected at arbitrarily large times with probability at least $\beta(x)\ge\beta$. Hence $u_\lambda(x,y)\ge\beta$. ∎

**Part (c).** Suppose that the process survives locally at rate $c(G)$. Lemma 3 and (b) give $0<\beta\le U_{c(G)}(n)\le\mathrm{gr}(G)^{-n}$ for all $n\ge1$. This is false for large $n$ if $\mathrm{gr}(G)>1$. Now let $A$ be finite and $a\in A$. Under $\mathbb P_{c(G)}^a$, if $y$ is infected at arbitrarily large times, then almost surely so is $a$, by Lemma 2. This has probability zero because there is no local survival. By additivity the process from $A$ is the union of the finitely many processes from the points of $A$, which proves the second statement.

**Complete convergence.** Let $\bar\nu_\lambda$ be the limit law as $t\to\infty$ of the process started with all vertices infected. By self-duality a vertex $y$ is infected under $\bar\nu_\lambda$ with probability equal to the survival probability from $y$. Complete convergence at rate $\lambda$ means that for every finite $A$ the law of $\xi_t$ under $\mathbb P_\lambda^A$ converges weakly to $\mathbb P_\lambda^A(\text{extinction})\delta_\varnothing+\mathbb P_\lambda^A(\text{survival})\bar\nu_\lambda$. If $\mathrm{gr}(G)>1$, then by (c) the law of $\xi_t$ under $\mathbb P_{c(G)}^A$ converges weakly to $\delta_\varnothing$. So if the process survived globally at $c(G)$, complete convergence would fail at $c(G)$.

## 4. Proof of (d)

Let $o$ and $o_n$ be vertices of $G$ and $G_n$. By transitivity their choice does not matter. Let $D$ be the degree of $G$. For large $n$ it is also the degree of $G_n$.

**First inequality.** Let $\lambda<c(G)$. By (S) on $G$ there is $T>0$ with $\mathbb E_\lambda^o|\xi_T|<1$. Choose $R$ such that this inequality remains true after adding $\sum_{j>R}(\lambda DT)^j/j!$ to the left side. For large $n$ there is an isomorphism from $B(o,R)$ to $B(o_n,R)$ with $o\mapsto o_n$. It carries the confined process on $G$ to the one on $G_n$. So (1) on $G_n$ gives
$$
 \mathbb E_\lambda^{o_n}|\xi_T|\le\mathbb E_\lambda^{o}|\xi_T^{(R)}|+\sum_{j>R}\frac{(\lambda DT)^j}{j!}<1 .
$$
By additivity, transitivity and the Markov property $\mathbb E_\lambda^{o_n}|\xi_{kT}|\le(\mathbb E_\lambda^{o_n}|\xi_T|)^k\to0$ as $k\to\infty$. So the process on $G_n$ dies out at rate $\lambda$, and $\lambda\le c(G_n)$ for all large $n$. Since $\lambda<c(G)$ was arbitrary, the first inequality follows.

**Last inequality.** Put $c_+=\limsup_n c(G_n)$. Then $1/D\le c_+\le c(\mathbb Z)<\infty$. An upper index names the graph on which $U_\lambda$ is taken. We claim
$$
 U_\lambda^{G}(k)\le g^{-k}\qquad\text{for all }0<\lambda\le c_+\text{ and all integers }k\ge1. \tag{3}
$$
First let $\lambda<c_+$. Then $\lambda<c(G_n)$ for infinitely many $n$. For these $n$ part (b) on $G_n$ gives $U_\lambda^{G_n}(k)\le\mathrm{gr}(G_n)^{-k}\le g^{-k}$. Fix $R\ge k$ and $T>0$ and define $u_\lambda^{R,T}$ on $G$ as in Lemma 1. For large $n$ there is again an isomorphism from $B(o,R)$ to $B(o_n,R)$ with $o\mapsto o_n$. It maps $B(o,k)$ onto $B(o_n,k)$. The confined process is contained in the full process on $G_n$. Together with the transitivity of $G_n$ this gives
$$
 \min_{y\in B(o,k)}u_\lambda^{R,T}(o,y)\le U_\lambda^{G_n}(k).
$$
Choose a large $n$ among the infinitely many above. The left side is at most $g^{-k}$. Now let $R,T\to\infty$. The minimum is over finitely many $y$, so it tends to $U_\lambda^G(k)$, and (3) follows for $\lambda<c_+$. Lemma 1 gives (3) for $\lambda=c_+$.

By (3), $U_{c_+}^G(k)\to0$ as $k\to\infty$. By Lemma 3 the process on $G$ does not survive locally at rate $c_+$. Local survival is monotone in $\lambda$, so $c_+\le c_{\rm loc}(G)$. ∎

## 5. Proof of (S)

This is the argument of Section 1 of [GROWTH.md](GROWTH.md). The idea is from the paper of Swart cited above. A function that is harmonic at the threshold for finite susceptibility gives a supermartingale at every larger rate, and this forces survival.

**The threshold for finite susceptibility.** Let $o_1,\ldots,o_k$ represent the vertex orbits and let $m_\lambda(t)$ be the maximum of $\mathbb E_\lambda^x|\xi_t|$ over all $x$, that is, over the $o_i$. By additivity and the Markov property $m_\lambda(s+t)\le m_\lambda(s)m_\lambda(t)$. Also $m_\lambda(t)\le e^{\lambda Dt}$. So if $m_\lambda(T)<1$ for some $T>0$, then $m_\lambda$ decays exponentially and $\chi_\lambda(x)<\infty$ for all $x$. If there is no such $T$, then $\sum_i\chi_\lambda(o_i)\ge\int_0^\infty m_\lambda(t)dt=\infty$.

Let $\Lambda$ be the set of all $\lambda\ge0$ such that $m_\lambda(T)<1$ for some $T>0$. It contains zero. It is an interval by monotonicity in $\lambda$. It is open in $[0,\infty)$, since $m_\lambda(T)$ is continuous in $\lambda$ by Section 1. So $\Lambda=[0,\lambda_0)$ with $0<\lambda_0\le\infty$. We have to show $c(G)\le\lambda_0$. Suppose $\lambda_0<\infty$ and let $\lambda>\lambda_0$. We show that the process survives at rate $\lambda$.

**A harmonic function at $\lambda_0$.** For $0<\mu<\lambda_0$ and finite $A$ put
$$
 X_\mu(A)=\int_0^\infty\mathbb E_\mu^A|\xi_t|dt,\qquad K_\mu=\max_x X_\mu(\lbrace x\rbrace)<\infty .
$$
By additivity $X_\mu(A)\le|A|K_\mu$, and $0\le X_\mu(A\cup\lbrace x\rbrace)-X_\mu(A)\le X_\mu(\lbrace x\rbrace)\le K_\mu$ for $x\notin A$. Conditioning on the first jump from $A$ gives
$$
 \sum_{x\in A}\big[X_\mu(A)-X_\mu(A\setminus\lbrace x\rbrace)\big]
 -\mu\sum_{(x,y)}\big[X_\mu(A\cup\lbrace y\rbrace)-X_\mu(A)\big]=|A| . \tag{4}
$$
The second sum is over all ordered pairs of neighbors with $x\in A$ and $y\notin A$.

As $\mu$ increases to $\lambda_0$, the means $\mathbb E_\mu^{o_i}|\xi_t|$ increase to $\mathbb E_{\lambda_0}^{o_i}|\xi_t|$ by continuity. By monotone convergence $X_\mu(\lbrace o_i\rbrace)$ increases to $\chi_{\lambda_0}(o_i)$. This is infinite for some $i$, because $\lambda_0\notin\Lambda$. So $K_\mu\to\infty$.

There are countably many finite sets $A$, and $0\le X_\mu(A)/K_\mu\le|A|$. So there is a sequence $\mu_j$ increasing to $\lambda_0$ along which $X_{\mu_j}(A)/K_{\mu_j}$ converges for every finite $A$. Call the limit $h(A)$. Then $h(\varnothing)=0$, and $0\le h(A\cup\lbrace x\rbrace)-h(A)\le1$ for $x\notin A$. Since $K_\mu$ is a maximum over the $k$ representatives, $h(\lbrace o_i\rbrace)=1$ for some $i$. Divide (4) by $K_\mu$ and pass to the limit:
$$
 L(A):=\sum_{x\in A}\big[h(A)-h(A\setminus\lbrace x\rbrace)\big]
 =\lambda_0\sum_{(x,y)}\big[h(A\cup\lbrace y\rbrace)-h(A)\big] . \tag{5}
$$

**A supermartingale at $\lambda>\lambda_0$.** Put $z=\lambda_0/\lambda<1$ and $f(A)=z^{h(A)}$. For $0\le v\le1$ convexity gives $z^{-v}-1\le(z^{-1}-1)v$ and $z^{v}-1\le-(1-z)v$. Apply this to every increment of $h$ and use (5). The generator $\mathcal G_\lambda$ of the process at rate $\lambda$ satisfies
$$
 \mathcal G_\lambda f(A)\le f(A)L(A)\Big[(z^{-1}-1)-\frac{\lambda}{\lambda_0}(1-z)\Big]=0 .
$$
The function $f$ has values in $(0,1]$. Let $\sigma_N$ be the first time at which at least $N$ vertices are infected. Before $\sigma_N$ the jump rates are bounded, so $\mathcal G_\lambda f\le0$ gives $\mathbb E_\lambda^A f(\xi_{t\wedge\sigma_N})\le f(A)$ for every $t\ge0$. By Section 1 almost surely only finitely many vertices are infected up to time $t$. So $\sigma_N\to\infty$ almost surely as $N\to\infty$, and $\mathbb E_\lambda^A f(\xi_t)\le f(A)$ by bounded convergence. Since $f(\varnothing)=1$, the choice $A=\lbrace o_i\rbrace$ with $h(\lbrace o_i\rbrace)=1$ gives
$$
 \mathbb P_\lambda^{o_i}(\xi_t=\varnothing)\le\mathbb E_\lambda^{o_i}f(\xi_t)\le z=\frac{\lambda_0}{\lambda}\qquad(t\ge0).
$$
So the process from $o_i$ survives with probability at least $1-\lambda_0/\lambda>0$. Hence $c(G)\le\lambda$ for every $\lambda>\lambda_0$, that is, $c(G)\le\lambda_0$. So every $\lambda<c(G)$ lies in $\Lambda$, which is (S). ∎

## 6. Context

* **Percolation.** Parts (a) and (b) correspond to Lemma 4 and Theorem 2 of Hutchcroft's paper, and Lemma 1 to his Lemma 5. In percolation the bound excludes a unique infinite cluster at the critical point, and known theorems on the number of infinite clusters then exclude all infinite clusters. The corresponding step here would be that global survival at $c(G)$ implies local survival at $c(G)$. We have no proof of it in general.
* **Frog model.** O. Angel, D. de la Riva, J. Hermon and Y. Shi propose the same argument for this model in *Existence and sharpness of the phase transition for the frog model on transitive graphs*, p. 7 of version 3 of [arXiv:2512.06640](https://arxiv.org/abs/2512.06640). They state the analogue of (b) at the critical point, in the form $\lim_nU(n)^{1/n}\le\mathrm{gr}(G)^{-1}$, without a written proof. They also name the missing step on amenable graphs. The uniqueness argument of Burton and Keane fails for directed models, so survival at the critical point is not known to give a positive lower bound for all two-point probabilities.
* **Local limits in percolation.** The first inequality in (d) is known there as lower semicontinuity of the critical probability. G. Pete observed that it follows from the mean-field lower bound, and H. Duminil-Copin and V. Tassion gave another proof, see T. Hutchcroft, *Locality of the critical probability for transitive graphs of exponential growth*, Ann. Probab. 48 (2020) 1352–1371, p. 3 of [arXiv:1808.08940](https://arxiv.org/abs/1808.08940). On p. 4 Hutchcroft notes that the two-point bound implies locality of the critical probability when the limit graph is amenable. Part (d) is the analogue of this remark for the contact process, with $c(G)=c_{\rm loc}(G)$ in place of amenability. Locality on all transitive graphs with critical probability below one is a theorem of P. Easo and T. Hutchcroft, *The critical percolation probability is local*, [arXiv:2310.10983](https://arxiv.org/abs/2310.10983).
* **Local limits for the contact process.** Whether $c(G)=c_{\rm loc}(G)$ holds on all amenable transitive graphs was asked by R. Lyons, *Phase transitions on nonamenable graphs*, J. Math. Phys. 41 (2000) 1099–1126, Section 8 of [arXiv:math/9908177](https://arxiv.org/abs/math/9908177). A. Sturm and J. M. Swart call it an open problem in *Subcritical contact processes seen from a typical infected site*, Electron. J. Probab. 19 (2014), no. 53, Section 1.1 of [arXiv:1110.4777](https://arxiv.org/abs/1110.4777). On $\mathbb Z^d$ with $d\ge2$, C. Bezuidenhout and G. Grimmett, *The critical contact process dies out*, Ann. Probab. 18 (1990) 1462–1482, prove that the thresholds of slabs converge to $c(\mathbb Z^d)$. We use only the abstract and the introduction of that paper. Every slab embeds in $\mathbb Z^{d-1}\times(\mathbb Z/n)$ for large $n$. With the first inequality in (d) this gives $c(\mathbb Z^{d-1}\times(\mathbb Z/n))\to c(\mathbb Z^d)$. We found no published locality theorem for the contact process on general transitive graphs in our search. [LOCALITY.md](LOCALITY.md) has a quantitative estimate under a uniform operator bound at the critical rates.
* **Global extinction at $c(G)$.** This is stronger than (c). It is known for Cayley graphs of nonamenable groups: J. M. Swart, *The contact process seen from a typical infected site*, J. Theoret. Probab. 22 (2009) 711–740, Corollary 1.3 in [arXiv:math/0507578](https://arxiv.org/abs/math/0507578). In this folder it is proved for unimodular nonamenable quasi-transitive graphs in Section 3 of [GROWTH.md](GROWTH.md), and for quasi-transitive graphs with a height in [HEIGHT.md](HEIGHT.md). The second class contains the nonunimodular quasi-transitive graphs and the Cayley graphs of the usual lamplighter group. So (c) adds something only on amenable graphs of exponential growth with $c(G)=c_{\rm loc}(G)$ to which [HEIGHT.md](HEIGHT.md) does not apply, see Section 7. For general groups it is not known whether the critical process dies out, as C. Campailla and J. M. Swart note in Section 2.2 of [arXiv:2611.11441](https://arxiv.org/abs/2611.11441) (2026).

## 7. What is not claimed

* Global survival at $c(G)$ is not excluded. Part (c) only says that a critical process started from a finite set leaves every finite set.
* If $c(G)<c_{\rm loc}(G)$, then (c) follows from the definition of $c_{\rm loc}(G)$ and Lemma 2, for every growth. So (c) has content only if $c(G)=c_{\rm loc}(G)$. We know of no transitive graph with $\mathrm{gr}(G)>1$ for which this equality has been proved.
* Part (d) is not a locality theorem. It leaves the interval from $c(G)$ to $c_{\rm loc}(G)$. This interval is nontrivial for instance on regular trees of degree at least three (Pemantle 1992, Liggett 1996, Stacey 1996, see Theorem 8.1 in the survey of Lyons cited above) and on the graphs of [TILT.md](TILT.md) and [ACYLINDRICAL.md](ACYLINDRICAL.md). The limit in (d) has $\mathrm{gr}(G)\ge g>1$, since submultiplicativity gives $|B(o,m)|=|B(o_n,m)|\ge\mathrm{gr}(G_n)^m\ge g^m$ for each $m$ and all large $n$. So we know of no example in which the condition $c(G)=c_{\rm loc}(G)$ in (d) has been verified.
* For $\mathrm{gr}(G)=1$ the bound (b) is trivial, and (c) and the upper bound in (d) say nothing. Unequal or directed rates and infinite initial sets are not treated.
* We do not claim that the bound in (b) is optimal for the contact process, or that the method is new.
