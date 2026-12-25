# Conditioning on failure: how fast the contact process dies just below a rate where long survival is unlikely

Checked inside the project by a second reader. No outside review yet.

By @jbasdekis7 with Claude Code (Claude Opus 5.6) and subagents, 25 December 2026.

For Bernoulli percolation the idea and the analogue of Theorem 2 are due to H. Vanneuville ([arXiv 2201.08223](https://arxiv.org/abs/2201.08223) and [arXiv 2304.12110](https://arxiv.org/abs/2304.12110)), after L. Russo (1982). We follow the scheme of the first paper and replace its exploration of edges by the Doob transform of the Markov process.

Suppose that at rate $\lambda$ the process from one site is unlikely to reach distance $m$. Condition it on not reaching distance $n+m$. By Theorem 1 the conditioned process still dominates, until it reaches distance $n$, a contact process with a slightly smaller rate, run slightly faster. So a small decrease of the rate has more effect than the conditioning. Iterating this comparison gives exponential decay at the smaller rate, with explicit constants (Corollary 4). The same works in time.

## 1. Results

Let $G=(V,E)$ be an infinite connected graph with all degrees at most $D<\infty$. In the contact process with rate $\lambda$ an infected site recovers at rate $1$ and infects each neighbor at rate $\lambda$. Write $\xi^A_s$ for the set of infected sites at time $s$, started from the finite set $A$, and $\xi^x=\xi^{\lbrace x\rbrace}$.

Let $\mathrm{dist}$ be the graph distance. More generally it may be any integer-valued pseudometric on $V$ with $\mathrm{dist}(x,y)\le1$ for neighbors $x,y$, for example the maximum-norm distance on $\mathbb Z^d$. A process started from $\lbrace x\rbrace$ *reaches distance* $n$ if it ever infects a site $y$ with $\mathrm{dist}(x,y)\ge n$. Put

$$
 \pi^x_\lambda(n)=\Pr_\lambda(\xi^x\text{ reaches distance }n),\qquad \pi_\lambda(n)=\sup_{x\in V}\pi^x_\lambda(n),
$$

$$
 p^x_\lambda(t)=\Pr_\lambda(\xi^x_t\ne\varnothing),\qquad p_\lambda(t)=\sup_{x\in V}p^x_\lambda(t).
$$

These numbers are nondecreasing in $\lambda$ and nonincreasing in $n$ and $t$. For $n\ge1$ and $t>0$ the suprema are less than one. Indeed the first site recovers before time $t$ and before it infects another site, with a probability that is bounded below uniformly in $x$. On a transitive graph with the graph distance the suprema are superfluous.

**Theorem 1 (conditioning on failure).** Let $A\subset V$ be finite and let $\mathcal N$ be one of the following events.

* *Space case.* $\xi^A$ never infects a site of $S$, where $S\subset V\setminus A$ is a given set.
* *Time case.* $\xi^A_\tau=\varnothing$, where $\tau>0$ is a given time.

For finite $B\subset V$ let $g_s(B)$ be the probability, for the process started from $B$ at time $s$, that no site of $S$ is infected at any time $v\ge s$, respectively that the process is empty at time $\tau$ (for $0\le s<\tau$). Let $\zeta$ be the process from $A$ in which, at time $s$, an infected site $x$ infects a neighbor $y$ at rate $\lambda g_s(\lbrace y\rbrace)$ and recovers at rate $1/g_s(\lbrace x\rbrace)$. Then $\zeta$ and the process $\xi^A$ conditioned on $\mathcal N$ can be coupled so that $\zeta_s\subseteq\xi^A_s$ for all $s\ge0$, respectively for all $0\le s<\tau$.

In the space case $g_s$ does not depend on $s$. There $g_s(\lbrace y\rbrace)=0$ for $y\in S$, so $\zeta$ never enters $S$.

**Theorem 2 (space).** Let $\lambda>0$, let $m\ge1$ be an integer and put $u=1-\pi_\lambda(m)$. For all $x\in V$ and all integers $n\ge1$, $i\ge0$,

$$
 1-\pi^x_{\lambda u^2}(n)\ \ge\ \frac{1-\pi^x_\lambda(n)}{1-\pi^x_\lambda(n+m)}, \tag{1}
$$

$$
 \sum_{k\ge1}\pi^x_{\lambda u^2}(km)\ \le\ \log\frac1u, \tag{2}
$$

$$
 \pi_{\lambda u^4}\big((i+1)m\big)\ \le\ 1-u^{2^{-i}}\ \le\ 2^{-i}\log\frac1u. \tag{3}
$$

**Theorem 3 (time).** Let $\lambda>0$, $t>0$ and put $u=1-p_\lambda(t)$. For all $x\in V$, all $s>0$ and all integers $i\ge0$,

$$
 1-p^x_{\lambda u^2}(s/u)\ \ge\ \frac{1-p^x_\lambda(s)}{1-p^x_\lambda(s+t)}, \tag{4}
$$

$$
 \sum_{k\ge1}p^x_{\lambda u^2}(kt/u)\ \le\ \log\frac1u, \tag{5}
$$

$$
 p_{\lambda u^4}\big((i+1)t/u^2\big)\ \le\ 1-u^{2^{-i}}\ \le\ 2^{-i}\log\frac1u. \tag{6}
$$

The factor $1/u^2$ in the time in (6) cannot be dropped. Take $e^{-t}=0.9$, $i=1$ and let $\lambda\to0$. Then $p_\lambda(t)\to e^{-t}$, so $u\to0.1$ and $1-u^{1/2}\to0.683\ldots$, but $p_{\lambda u^4}(2t)\ge e^{-2t}=0.81$.

**Corollary 4.** Let $\lambda>0$ and $0<\delta\le\lambda$.

(a) If $\pi_\lambda(m)\le\delta/(4\lambda)$ for an integer $m\ge1$, then

$$
 \pi_{\lambda-\delta}\big((i+1)m\big)\ \le\ 2^{-i}\frac{\delta}{3\lambda}\qquad(i=0,1,2,\ldots). \tag{7}
$$

(b) If $p_\lambda(t)\le\delta/(4\lambda)$ for a real $t>0$, then

$$
 p_{\lambda-\delta}\big(\tfrac{16}9(i+1)t\big)\ \le\ 2^{-i}\frac{\delta}{3\lambda}\qquad(i=0,1,2,\ldots). \tag{8}
$$

*Proof from Theorems 2 and 3.* Put $u=1-\pi_\lambda(m)$ in (a) and $u=1-p_\lambda(t)$ in (b). Then $1-u\le\delta/(4\lambda)\le1/4$. Hence $\lambda u^4\ge\lambda(1-4(1-u))\ge\lambda-\delta$. Also $\log(1/u)\le(1-u)/u\le\frac43\cdot\frac{\delta}{4\lambda}=\frac{\delta}{3\lambda}$ and $1/u^2\le16/9$. Now use (3) and (6), and monotonicity in the rate and in time. $\square$

The main case is $\lambda=c$, the critical rate. There the correlation length at rate $c-\delta$ is at most $\frac1{\log2}\inf\lbrace m\ge1:\pi_c(m)\le\delta/(4c)\rbrace$. See Sections 5 and 6.

## 2. Proof of Theorem 1

**General rates.** The later proofs iterate Theorem 1. For this we need rates that depend on the site and on time. Let $a_{xy}(s)$, for ordered pairs of neighbors, and $r_x(s)$ be measurable functions of $s\ge0$ with $0\le a_{xy}(s)\le\bar a<\infty$ and $0<\underline r\le r_x(s)\le\bar r<\infty$. We call such a pair $(a,r)$ *admissible*. In the $(a,r)$-process an infected site $x$ infects a neighbor $y$ at time $s$ at rate $a_{xy}(s)$ and recovers at rate $r_x(s)$. The contact process is the $(\lambda,1)$-process. Initial sets are always finite. The number of infected sites is dominated by a pure birth process with rate $D\bar a$ per individual. So the process stays finite and has finitely many jumps in bounded time.

We prove Theorem 1 for every admissible pair. The process $\zeta$ then has the rates

$$
 a_{xy}(s) g_s(\lbrace y\rbrace),\qquad r_x(s)/g_s(\lbrace x\rbrace). \tag{9}
$$

**Comparison principle.** Let $Z$ and $W$ be Markov jump processes, with rates that may depend on time, and with finitely many jumps in bounded time. The states of $Z$ are finite subsets of $V$. Let $X=X(W)$ be a finite subset of $V$ that is determined by the state of $W$. Each jump adds or removes at most one site of $Z$, respectively of $X$. Let $Z_0\subseteq X_0$. Assume that at every time and for all states with $Z\subseteq X$

* (i) each $x\in Z$ leaves $X$ at most at the rate at which it leaves $Z$,
* (ii) each $y\notin X$ enters $X$ at least at the rate at which it enters $Z$.

Then $Z$ and $W$ can be coupled so that $Z_s\subseteq X_s$ for all $s$.

*Proof.* Whenever a site $x\in Z$ leaves $X$, let it leave $Z$ at the same time. In addition let $x$ leave $Z$ alone, at the difference of the two rates in (i). Whenever a site $y\notin X$ enters $X$, let it enter $Z$ at the same time with probability equal to the quotient of the two rates in (ii). All other jumps of $Z$ and of $W$ are made separately. The laws of $Z$ and $W$ are correct, and no jump destroys the inclusion. The pair has finitely many jumps in bounded time, because both components do. $\square$

We call $(a,r)$ *weaker* than $(a',r')$ if $a\le a'$ and $r\ge r'$ everywhere. By the principle the $(a,r)$-process from $A$ can then be coupled to stay inside the $(a',r')$-process from $A$.

**Step 1. The function $g_s$ is supermultiplicative.** For finite $B,C\subset V$,

$$
 g_s(B\cup C)\ \ge\ g_s(B) g_s(C). \tag{10}
$$

Start independent $(a,r)$-processes $\eta$ and $\eta'$ at time $s$ from $B$ and from $C$. Use the comparison principle for the $(a,r)$-process $Z$ started at time $s$ from $B\cup C$ and for $W=(\eta,\eta')$, $X=\eta\cup\eta'$. A site $x\in X$ leaves $X$ at rate $r_x$ if it lies in only one of $\eta,\eta'$, and at rate zero if it lies in both. This is (i). A site $y\notin X$ enters $X$ at rate $\sum_{x\in\eta}a_{xy}+\sum_{x\in\eta'}a_{xy}\ge\sum_{x\in Z}a_{xy}$. This is (ii). So $Z\subseteq\eta\cup\eta'$. If neither $\eta$ nor $\eta'$ ever infects a site of $S$, then $Z$ does not either. If $\eta$ and $\eta'$ are both empty at time $\tau$, then so is $Z$. By independence this gives (10). (It is also a case of Harris' inequality in the graphical representation.)

We also need a lower bound. Put $\kappa=\underline r/(\underline r+D\bar a)$. An infected site recovers before it infects another site with probability at least $\kappa$. It does so before time $\tau$ with probability at least $\kappa(1-e^{-\underline r(\tau-s)})$. Hence

$$
 g_s(\lbrace x\rbrace)\ge\kappa\ \ (x\notin S),\qquad\text{respectively}\qquad g_s(\lbrace x\rbrace)\ge\kappa\big(1-e^{-\underline r(\tau-s)}\big)\ \ (s<\tau). \tag{11}
$$

With (10) it follows that $g_s(B)>0$ for every finite $B$ with $B\cap S=\varnothing$, respectively for every finite $B$ and $s<\tau$. In particular $\Pr(\mathcal N)=g_0(A)>0$.

**Step 2. The conditioned process.** Let $q_s(B,B')$ be the jump rates of the $(a,r)$-process and $q_s(B)=\sum_{B'}q_s(B,B')$. Conditioned on $\mathcal N$, the $(a,r)$-process from $A$ is the Markov jump process with rates

$$
 \hat q_s(B,B')=q_s(B,B') \frac{g_s(B')}{g_s(B)} \tag{12}
$$

on the sets $B$ with $g_s(B)>0$. This is the standard Doob transform. Here is the argument. Let $g_s(B)>0$. Conditioning on the first jump after time $s$ shows that $s\mapsto g_s(B)$ is Lipschitz, with constant $|B|(\bar r+D\bar a)$, and that $-\partial_sg_s(B)=\sum_{B'}q_s(B,B')(g_s(B')-g_s(B))$ for almost every $s$. With $\hat q_s(B)=\sum_{B'}\hat q_s(B,B')$ this says

$$
 \partial_s\log g_s(B)=q_s(B)-\hat q_s(B). \tag{13}
$$

By the Markov property the conditional probability of $\mathcal N$ given the path up to time $s$ is $g_s(\xi_s)$, or zero if a site of $S$ has been infected before. So up to time $s$ the conditioned process has the density $g_s(\xi_s)/g_0(A)$ with respect to the original one, on paths that avoid $S$. Take a path with jump times $0=t_0<t_1<\dots<t_k<t_{k+1}=s$ and successive states $A=B_0,B_1,\dots,B_k$. By (13)

$$
 \frac{g_s(B_k)}{g_0(B_0)}
 =\prod_{j=1}^k\frac{g_{t_j}(B_j)}{g_{t_j}(B_{j-1})}
  \prod_{j=0}^k\exp\int_{t_j}^{t_{j+1}}\big(q_v(B_j)-\hat q_v(B_j)\big) dv .
$$

Multiply this by the original path density $\prod_{j=1}^kq_{t_j}(B_{j-1},B_j)\prod_{j=0}^k\exp\big(-\int_{t_j}^{t_{j+1}}q_v(B_j) dv\big)$. The result is the path density for the rates $\hat q$.

**Step 3. Conclusion.** Let the conditioned process be in the state $B$ at time $s$. By (12) and (10) a site $x\in B$ recovers at rate

$$
 r_x(s) \frac{g_s(B\setminus\lbrace x\rbrace)}{g_s(B)}\ \le\ \frac{r_x(s)}{g_s(\lbrace x\rbrace)},
$$

and a site $y\notin B$ becomes infected at rate

$$
 \sum_{x\in B}a_{xy}(s) \frac{g_s(B\cup\lbrace y\rbrace)}{g_s(B)}\ \ge\ \sum_{x\in B}a_{xy}(s) g_s(\lbrace y\rbrace),
$$

with $a_{xy}=0$ if $x,y$ are not neighbors. These are (i) and (ii) of the comparison principle, with $Z=\zeta$ and with $W=X$ the conditioned process. In (ii) note that $y$ enters $\zeta$ at rate $\sum_{x\in\zeta_s}a_{xy}(s)g_s(\lbrace y\rbrace)$ and that $\zeta_s\subseteq B$. By (11) the rates (9) are bounded on the sites that $\zeta$ can visit, in the time case on $[0,\tau']$ for every $\tau'<\tau$. So $\zeta$ has finitely many jumps in bounded time. The conditioned process has this property too, because $\Pr(\mathcal N)>0$. This proves Theorem 1. $\square$

## 3. Proof of Theorem 2

In this section no rate depends on time. Fix $\lambda>0$ and an integer $m\ge1$ and put $u=1-\pi_\lambda(m)$. By Section 1 we have $0<u\le1$. For $y\in V$ let $v^y_n(a,r)$ be the probability that the $(a,r)$-process from $\lbrace y\rbrace$ does not reach distance $n$. The process with constant rates $(\lambda u,1/u)$ is the contact process with rate $\lambda u^2$, run at speed $1/u$. The process with constant rates $(\lambda u^2,1/u^2)$ is the contact process with rate $\lambda u^4$, run at speed $1/u^2$. The set of all sites that are ever infected does not depend on the speed. So

$$
 v^y_n(\lambda u,1/u)=1-\pi^y_{\lambda u^2}(n),\qquad
 v^y_n(\lambda u^2,1/u^2)=1-\pi^y_{\lambda u^4}(n). \tag{14}
$$

Fix a site $o$ and write $v_n=v^o_n$.

**One step.** Let $(a,r)$ be admissible and $n\ge1$. For $\mathrm{dist}(o,y)\le n$ let $w_y$ be the probability that the $(a,r)$-process from $\lbrace y\rbrace$ never infects a site $z$ with $\mathrm{dist}(o,z)\ge n+m$. For all other $y$ let $w_y=1$. Let $Q_n(a,r)$ be the pair of rates $a_{xy}w_y$, $r_x/w_x$. By (11) the factors $w_y$ are bounded away from zero. So $Q_n(a,r)$ is admissible, and it is weaker than $(a,r)$. We claim

$$
 v_n\big(Q_n(a,r)\big)\ \ge\ \frac{v_n(a,r)}{v_{n+m}(a,r)},\qquad
 v_{n+m}\big(Q_n(a,r)\big)^2\ \ge\ v_n(a,r). \tag{15}
$$

Use Theorem 1 with $A=\lbrace o\rbrace$ and $S=\lbrace z : \mathrm{dist}(o,z)\ge n+m\rbrace$. As long as all infected sites are at distance at most $n-1$ from $o$, the possible recoveries and infections involve only sites at distance at most $n$. For these sites $w_y=g(\lbrace y\rbrace)$. So $\zeta$ and the $Q_n(a,r)$-process have the same law up to the first infection of a site at distance at least $n$. By Theorem 1 the probability that the $Q_n(a,r)$-process reaches distance $n$ is therefore at most the conditional probability that the $(a,r)$-process reaches distance $n$, given that it does not reach distance $n+m$. A process that does not reach distance $n$ does not reach distance $n+m$. So this conditional probability is $1-v_n(a,r)/v_{n+m}(a,r)$, and the first inequality follows. For the second, $v_{n+m}(Q_n(a,r))$ is at least $v_{n+m}(a,r)$, because $Q_n(a,r)$ is weaker than $(a,r)$. It is also at least $v_n(Q_n(a,r))$. Multiply these two bounds and use the first inequality.

**Proof of (1) and (2).** Take $(a,r)=(\lambda,1)$ and let $\mathrm{dist}(o,y)\le n$. A process from $y$ that infects a site $z$ with $\mathrm{dist}(o,z)\ge n+m$ reaches distance $m$ from $y$, by the triangle inequality. So $w_y\ge1-\pi_\lambda(m)=u$. Hence $(\lambda u,1/u)$ is weaker than $Q_n(\lambda,1)$, and (15) gives

$$
 v_n(\lambda u,1/u)\ \ge\ \frac{v_n(\lambda,1)}{v_{n+m}(\lambda,1)} .
$$

By (14) this is (1) for $x=o$, and $o$ was arbitrary. Multiply these inequalities over $n=m,2m,\dots,Km$. The right side telescopes to $v_m(\lambda,1)/v_{(K+1)m}(\lambda,1)\ge v_m(\lambda,1)\ge u$. Let $K\to\infty$. For every $y\in V$ we obtain

$$
 \prod_{k\ge1}v^y_{km}(\lambda u,1/u)\ \ge\ u. \tag{16}
$$

Take logarithms and use $-\log(1-q)\ge q$. This is (2).

**Proof of (3).** Put $(a^0,r^0)=(\lambda u,1/u)$ and $(a^j,r^j)=Q_{jm}(a^{j-1},r^{j-1})$ for $j=1,\dots,i$. By the second inequality in (15) with $n=jm$ we have $v_{(j+1)m}(a^j,r^j)\ge v_{jm}(a^{j-1},r^{j-1})^{1/2}$. Therefore

$$
 v_{(i+1)m}(a^i,r^i)\ \ge\ v_m(\lambda u,1/u)^{2^{-i}}\ \ge\ v_m(\lambda,1)^{2^{-i}}\ \ge\ u^{2^{-i}}. \tag{17}
$$

It remains to compare $(a^i,r^i)$ with constant rates. Fix $y\in V$. Let $k\ge1$ be the integer with $(k-1)m<\mathrm{dist}(o,y)\le km$, and $k=1$ if $\mathrm{dist}(o,y)=0$. Let $w_y^{(j)}$ be the factor at $y$ in step $j$.

* If $j<k$, then $\mathrm{dist}(o,y)>jm$ and $w_y^{(j)}=1$.
* If $j\ge k$, then a process from $y$ that infects a site at distance at least $(j+1)m$ from $o$ reaches distance $(j+1-k)m$ from $y$. The rates $(a^{j-1},r^{j-1})$ are weaker than $(\lambda u,1/u)$. So $w_y^{(j)}\ge v^y_{(j+1-k)m}(\lambda u,1/u)$.

The numbers $j+1-k$ for $j=k,\dots,i$ are $1,\dots,i+1-k$. So (16) gives $\prod_{j=1}^iw_y^{(j)}\ge u$. This holds for every $y$. Hence $a^i_{xy}\ge\lambda u\cdot u$ and $r^i_x\le(1/u)\cdot(1/u)$. In other words $(\lambda u^2,1/u^2)$ is weaker than $(a^i,r^i)$. By (17) and (14), $1-\pi^o_{\lambda u^4}((i+1)m)\ge u^{2^{-i}}$ for every $o$. This is the first inequality in (3). The second is $1-e^{-q}\le q$ with $q=2^{-i}\log(1/u)$. $\square$

## 4. Proof of Theorem 3

Fix $\lambda>0$ and $t>0$. From here on $u=1-p_\lambda(t)$, and again $0<u\le1$ by Section 1. For $y\in V$ and $T\ge0$ let $v^y_T(a,r)$ now be the probability that the $(a,r)$-process started from $\lbrace y\rbrace$ at time $0$ is empty at time $T$. At time $s$ the process with constant rates $(\lambda u,1/u)$ has the law of the contact process with rate $\lambda u^2$ at time $s/u$. The process with constant rates $(\lambda u^2,1/u^2)$ at time $s$ has the law of the contact process with rate $\lambda u^4$ at time $s/u^2$. So

$$
 v^y_s(\lambda u,1/u)=1-p^y_{\lambda u^2}(s/u),\qquad
 v^y_s(\lambda u^2,1/u^2)=1-p^y_{\lambda u^4}(s/u^2). \tag{18}
$$

Fix a site $o$ and write $v_T=v^o_T$.

**One step.** Let $(a,r)$ be admissible and $T>0$. For $0\le s\le T$ let $w_y(s)$ be the probability that the $(a,r)$-process started from $\lbrace y\rbrace$ at time $s$ is empty at time $T+t$. For $s>T$ let $w_y(s)=1$. Let $Q_T(a,r)$ be the pair of rates $a_{xy}(s)w_y(s)$, $r_x(s)/w_x(s)$. By Step 2 of Section 2 the function $w_y$ is Lipschitz on $[0,T]$, so it is measurable. By (11) with $\tau=T+t$ it is bounded away from zero, uniformly in $y$. So $Q_T(a,r)$ is admissible, and it is weaker than $(a,r)$. Use Theorem 1 with $A=\lbrace o\rbrace$ and $\tau=T+t$. Up to time $T$ the process $\zeta$ has the rates $Q_T(a,r)$. So the $Q_T(a,r)$-process is nonempty at time $T$ with probability at most $\Pr(\xi_T\ne\varnothing\mid\xi_{T+t}=\varnothing)$, where $\xi$ is the $(a,r)$-process from $\lbrace o\rbrace$. An empty process stays empty. So this conditional probability is $1-v_T(a,r)/v_{T+t}(a,r)$, and $v_{T+t}(Q_T(a,r))$ is at least $v_{T+t}(a,r)$ and at least $v_T(Q_T(a,r))$. As in Section 3 we get

$$
 v_T\big(Q_T(a,r)\big)\ \ge\ \frac{v_T(a,r)}{v_{T+t}(a,r)},\qquad
 v_{T+t}\big(Q_T(a,r)\big)^2\ \ge\ v_T(a,r). \tag{19}
$$

**Proof of (4) and (5).** Take $(a,r)=(\lambda,1)$. For $s\le T$ the time that remains until $T+t$ is at least $t$, so $w_y(s)\ge1-p_\lambda(t)=u$. Hence $(\lambda u,1/u)$ is weaker than $Q_T(\lambda,1)$ and $v_T(\lambda u,1/u)\ge v_T(\lambda,1)/v_{T+t}(\lambda,1)$. By (18) this is (4), with $T$ in place of $s$. Multiply over $T=t,2t,\dots,Kt$ and let $K\to\infty$. For every $y\in V$

$$
 \prod_{k\ge1}v^y_{kt}(\lambda u,1/u)\ \ge\ u. \tag{20}
$$

Take logarithms and use $-\log(1-q)\ge q$. With (18) this is (5).

**Proof of (6).** Put $(a^0,r^0)=(\lambda u,1/u)$ and $(a^j,r^j)=Q_{jt}(a^{j-1},r^{j-1})$ for $j=1,\dots,i$. By (19) we get, as in (17), $v_{(i+1)t}(a^i,r^i)\ge u^{2^{-i}}$. Fix a site $y$ and a time $s\ge0$. Let $k\ge1$ be the integer with $(k-1)t<s\le kt$, and $k=1$ if $s=0$. If $j<k$, then $s>jt$, and the factor at $y$ and time $s$ in step $j$ is $1$. If $j\ge k$, this factor is the probability that a process with rates weaker than $(\lambda u,1/u)$, started from $\lbrace y\rbrace$ at time $s$, is empty at time $(j+1)t$. The remaining time is at least $(j+1-k)t$. So the factor is at least $v^y_{(j+1-k)t}(\lambda u,1/u)$. By (20) the product of the factors over $j$ is at least $u$. Hence $(\lambda u^2,1/u^2)$ is weaker than $(a^i,r^i)$, and $v_{(i+1)t}(\lambda u^2,1/u^2)\ge u^{2^{-i}}$. By (18) this is $1-p^o_{\lambda u^4}((i+1)t/u^2)\ge u^{2^{-i}}$, for every $o$. This proves (6). $\square$

## 5. Just below the critical rate

Let $c$ be the supremum of the rates at which the process from one site dies out almost surely. It does not depend on the site, since $G$ is connected. We have $1/D\le c<\infty$. The lower bound follows by comparison with branching. The upper bound is a standard fact, which we quote. Since $G$ is infinite, connected and locally finite, it contains an infinite path of distinct sites, and the contact process on such a path survives at large rates by comparison with oriented percolation. See the proof of Lemma 4.18 in J. M. Swart, *Extinction versus unbounded growth*, habilitation thesis, University Erlangen-Nürnberg, 2007, [arXiv math/0702095](https://arxiv.org/abs/math/0702095). Theorems 1–3 and Corollary 4 do not use that $c$ is finite.

Define correlation lengths in space and time, with values in $[0,\infty]$, by

$$
 \frac1{L_\perp(\lambda)}=\liminf_{n\to\infty}\frac{-\log\pi_\lambda(n)}n,\qquad
 \frac1{L_\parallel(\lambda)}=\liminf_{t\to\infty}\frac{-\log p_\lambda(t)}t .
$$

**Corollary 5.** For $0<\delta\le c$, with $\inf\varnothing=\infty$,

$$
 L_\perp(c-\delta)\le\frac1{\log2}\inf\Big\lbrace m\ge1:\pi_c(m)\le\frac{\delta}{4c}\Big\rbrace,\qquad
 L_\parallel(c-\delta)\le\frac{16}{9\log2}\inf\Big\lbrace t>0:p_c(t)\le\frac{\delta}{4c}\Big\rbrace. \tag{21}
$$

*Proof.* Let $\pi_c(m)\le\delta/(4c)$ and $n\ge m$. Choose $i\ge0$ with $(i+1)m\le n<(i+2)m$. Then $2^{-i}<4\cdot2^{-n/m}$, and (7) gives

$$
 \pi_{c-\delta}(n)\ \le\ \frac{4\delta}{3c}\cdot2^{-n/m}\qquad(n\ge m). \tag{22}
$$

In the same way, if $p_c(t)\le\delta/(4c)$, then (8) gives $p_{c-\delta}(s)\le\frac{4\delta}{3c}\cdot2^{-9s/(16t)}$ for $s\ge\frac{16}9t$. $\square$

Read backwards, $\pi_c(m)>\delta/(4c)$ for every integer $1\le m<L_\perp(c-\delta)\log2$. So a lower bound for the correlation length below $c$ is a lower bound for $\pi_c$.

**Power laws.** Let $C,\alpha>0$ and $0<\delta\le c$. If $\pi_c(n)\le Cn^{-\alpha}$ for all $n\ge1$, then

$$
 \pi_{c-\delta}(n)\ \le\ 2\cdot2^{-n/m}\quad(n\ge0),\qquad m=\Big\lceil\Big(\frac{4cC}{\delta}\Big)^{1/\alpha}\Big\rceil . \tag{23}
$$

If $p_c(t)\le Ct^{-\alpha}$ for all $t>0$, then

$$
 p_{c-\delta}(s)\ \le\ 2\cdot2^{-9s/(16t)}\quad(s\ge0),\qquad t=\Big(\frac{4cC}{\delta}\Big)^{1/\alpha}. \tag{24}
$$

Indeed $\pi_c(m)\le\delta/(4c)$. For $n\ge m$ use (22) and $\delta\le c$. For $n<m$ the right side of (23) is larger than one. The proof of (24) is the same.

**Exponents.** Suppose that $\pi_c(n)=n^{-\eta+o(1)}$, $L_\perp(c-\delta)=\delta^{-\nu_\perp+o(1)}$, $p_c(t)=t^{-\theta+o(1)}$ and $L_\parallel(c-\delta)=\delta^{-\nu_\parallel+o(1)}$ with positive exponents, as $n,t\to\infty$ and $\delta\downarrow0$. Then (21) gives

$$
 \eta\nu_\perp\le1,\qquad \theta\nu_\parallel\le1 .
$$

The first is the contact-process form of Vanneuville's inequality $\eta_1\nu\le1$ for percolation. With the mean-field values $\eta=2$, $\nu_\perp=\frac12$, $\theta=\nu_\parallel=1$ both are equalities. Let $\rho_\lambda$ be the probability of survival forever from one site and suppose $\rho_\lambda=(\lambda-c)^{\beta+o(1)}$ as $\lambda\downarrow c$. Under the usual scaling relations $\eta=\beta/\nu_\perp$ and $\theta=\beta/\nu_\parallel$ both inequalities say $\beta\le1$. On transitive graphs $\beta\le1$ also follows from $\rho_\lambda\ge1-c/\lambda$, which is the transitive case of (2) in [networks/GROWTH.md](networks/GROWTH.md).

**Relation to known results.** Let $G$ be transitive with the graph distance and let $\lambda<c$. The process dies out almost surely and then has infected only finitely many sites. So $p_\lambda(t)\to0$ and $\pi_\lambda(m)\to0$. Corollary 4, used at rates $\lambda<c$ close to $c$, therefore gives exponential decay in space and time at every rate below $c$. This is known, see Section 8. Corollary 4 adds the explicit dependence on $\pi_\lambda$ and $p_\lambda$.

## 6. Integer lattices

The bounds at $c$ used in this section are proved in the linked files, which have had no outside review either.

**The square lattice.** Take $\mathbb Z^2$ with the maximum norm and put $M=21283500$. Formula (1) of [WAYPOINT.md](WAYPOINT.md) says that $F(2^MR)\le F(R)/2$ for every integer $R\ge1$, where $F(R)^2=R^{-1}\sum_{j=0}^{R-1}\pi_c(j)^2$ and $\pi_c(0)=1$. Here $F(1)=1$, and $\pi_c(R)\le F(R)$ because $\pi_c$ is nonincreasing. Hence $\pi_c(2^{Mk})\le2^{-k}$ for all integers $k\ge0$. For $n\ge1$ choose $k$ with $2^{Mk}\le n<2^{M(k+1)}$. This gives $\pi_c(n)\le2^{-k}\le2n^{-1/M}$. Now (23) with $C=2$ and $\alpha=1/M$, together with (21), gives for $0<\delta\le c$ and $n\ge0$

$$
 \pi_{c-\delta}(n)\ \le\ 2\cdot2^{-n/m},\qquad
 L_\perp(c-\delta)\ \le\ \frac m{\log2},\qquad
 m=\Big\lceil\Big(\frac{8c}{\delta}\Big)^{21283500}\Big\rceil .
$$

This is an explicit power law. It is far too weak for numerical use.

**All dimensions $d\ge2$.** For $\mathbb Z^d$ with the maximum norm, [polynomial.md](polynomial.md) proves $\pi_c(n)\le Cn^{-b}$ and $p_c(t)\le Ct^{-\sigma}$ for $n,t\ge2$. The constants $C$, $b\in(0,\frac12)$ and $\sigma=b/(d+2-b)$ depend only on $d$ (there $b$ is called $\beta$). After enlarging $C$ this holds for all $n\ge1$ and $t>0$. By (23) and (24) there is $C'$, depending only on $d$, with $L_\perp(c-\delta)\le C'\delta^{-1/b}$ and $L_\parallel(c-\delta)\le C'\delta^{-1/\sigma}$ for $0<\delta\le c$.

## 7. What is not claimed

* No bound on $\pi_c$ or $p_c$ is proved here. If the critical process survives, Corollary 5 says nothing for small $\delta$.
* For $\lambda>c$ and all $m\ge1$, $t>0$ the theorems only give $\pi_\lambda(m)\ge1-\sqrt{c/\lambda}$, for the graph distance, and $p_\lambda(t)\ge1-\sqrt{c/\lambda}$. Indeed by (2), respectively (5), the process dies out at rate $\lambda u^2$, so $\lambda u^2\le c$. On transitive graphs this is weaker than the bound $\rho_\lambda\ge1-c/\lambda$ quoted in Section 5.
* The constants are not optimized, and the bound for $\mathbb Z^2$ is not close to the expected behavior.
* We claim no priority. We found no earlier version for the contact process in our search, but a search cannot prove absence.

## 8. Earlier work

* H. Vanneuville, *Sharpness of Bernoulli percolation via couplings*, [arXiv 2201.08223](https://arxiv.org/abs/2201.08223). We use the numbering of version 2. Proposition 1.9 there is the percolation form of the space case of Theorem 1. Inequality (1) there (from Corollary 1.6), Lemma 1.7 and inequality (4) there correspond to (1), (16) and (3) here. Remark 4.2 contains $\eta_1\nu\le1$.
* H. Vanneuville, *Exponential decay of the volume for Bernoulli percolation: a proof via stochastic comparison*, [arXiv 2304.12110](https://arxiv.org/abs/2304.12110). The same method for the volume of clusters.
* L. Russo, *An approximate zero-one law*, Z. Wahrscheinlichkeitstheorie verw. Gebiete 61 (1982), 129–139. Vanneuville names Section 3 of this paper as his inspiration.
* T. Hutchcroft, *New critical exponent inequalities for percolation and the random cluster model*, Probab. Math. Phys. 1 (2020), 147–165, [arXiv 1901.10363](https://arxiv.org/abs/1901.10363). An earlier inequality of the same type for the volume of percolation clusters, $\gamma\le\delta-1$ in the usual notation for critical exponents.
* Exponential decay below $c$: C. Bezuidenhout and G. Grimmett, *Exponential decay for subcritical contact and percolation processes*, Ann. Probab. 19 (1991), 984–1009, on $\mathbb Z^d$. M. Aizenman and P. Jung, *On the critical behavior at the lower phase transition of the contact process*, ALEA 3 (2007), [arXiv math/0603227](https://arxiv.org/abs/math/0603227), on transitive graphs. J. M. Swart, *A simple proof of exponential decay of subcritical contact processes*, Probab. Theory Relat. Fields 170 (2018), 1–9, [arXiv 1603.09142](https://arxiv.org/abs/1603.09142).
* On $\mathbb Z^2$, (7) in [KINETIC-RATE.md](KINETIC-RATE.md) is an earlier estimate in time just below $c$. It uses the OSSS inequality and has a stretched exponent.
