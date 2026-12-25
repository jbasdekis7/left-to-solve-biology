# Strict monotonicity of the contact threshold: dimension, quotients, products and additional arrows

Checked inside the project by a second reader. No outside review yet.

By @jbasdekis7 with Claude Code (Claude Opus 5.6) and subagents, 25 December 2026.

For percolation, general methods for strict inequalities between critical points are due to M. V. Menshikov (1987), to M. Aizenman and G. Grimmett (1991) and, for covers and quotients, to S. Martineau and F. Severo (2019). Aizenman and Grimmett also announced a version for the contact process on $\mathbb Z^d$, without proof. The step from a strict inequality to a noncomputable threshold is the mechanism of C. Bodart and D. Osin (2024). Details and references are in Section 10.

The survival threshold of the contact process does not increase when a dimension is added, when one passes from a quotient graph to the graph above it, or when arrows are added. We show that a finite threshold strictly decreases, with explicit constants, if the change can be felt within a bounded distance of every site. Nothing is assumed about growth, amenability or the behavior at the threshold.

## 1. Results

**The process.** Let $V$ be a countable set with rates $a(x,y)\ge0$ for $x,y\in V$, and $a(x,x)=0$ for all $x$. An infected site recovers at rate one. An infected site $x$ infects $y$ at rate $a(x,y)$. The sums $\sum_ya(x,y)$ are bounded uniformly in $x$, and we start with finitely many infected sites. Let $\theta_T(V,a;x)$ be the probability that the process started with only $x$ infected is alive at time $T$, that is, has an infected site at time $T$. The process *survives from* $x$ if $\lim_{T\to\infty}\theta_T(V,a;x)>0$. The threshold is
$$
 c(V,a)=\inf\lbrace\lambda>0:\ \text{at the rates }\lambda a\text{ the process survives from some }x\in V\rbrace,\qquad \inf\varnothing=\infty .
$$
Additional arrows can only help the infection. So there is survival from some site at every $\lambda>c(V,a)$.

Graphs are undirected, without loops and multiple edges. For a graph $G$ of bounded degree $c(G)$ is the threshold for $a(x,y)=1$ if $x,y$ are neighbors and $a(x,y)=0$ otherwise. So $\lambda$ is the infection rate along each ordered edge, and $c(\mathbb Z^d)$ is the critical rate of the nearest-neighbor process. The Cayley graph of a group for a finite generating set $S$ has the edges $\lbrace g,gs\rbrace$ with $s\in S$, $s\ne1$.

**Corollary 1 (dimension).** For every $d\ge1$
$$
 \boxed{\ c(\mathbb Z^{d+1})\ \le\ \Big(1-\frac1{72d+36}\Big) c(\mathbb Z^d). } \tag{1}
$$

This is the simplest case, but for the lattices it is not new information. Known explicit bounds imply (1), even with a better factor, see Section 10. The statements that follow are general.

**Corollary 2 (products).** Let $S$ be an infinite connected graph of maximal degree $\Delta<\infty$, and let $H$ be a connected graph of bounded degree with at least two vertices. Then the Cartesian products satisfy
$$
 c(S\square H)\le\Big(1-\frac1{72\Delta+36}\Big)c(S),\qquad
 c(S\square\mathbb Z)\le\Big(1-\frac1{36\Delta+36}\Big)c(S).
$$
There is also a comparison at finite times. Let $\lambda>0$ and $\varepsilon=\lambda/(18(1+(\Delta+2)\lambda))$. For all $v\in S$, $h\in\mathbb Z$ and $T\ge0$, the process on $S\square\mathbb Z$ with infection rate $(1-\varepsilon)\lambda$ started from $(v,h)$ is alive at time $T$ with at least $e^{-1/4}$ times the probability for the process on $S$ with infection rate $\lambda$ started from $v$.

**Theorem 1 (covers).** Let $V,V'$ be countable sets with rates $a$ on $V$ and $a'$ on $V'$, and let $\pi:V\to V'$ be onto. Suppose there are $M<\infty$, $\delta>0$ and an integer $r\ge1$ such that the following holds.

* (L) $\sum_{y: \pi(y)=w}a(x,y)\ge a'(\pi(x),w)$ for all $x\in V$ and all $w\in V'$ with $w\ne\pi(x)$.
* (B) $\sum_ya(x,y)\le M$ and $\sum_ya(y,x)\le M$ for all $x\in V$.
* (P) For every $x\in V$ there are $1\le\ell\le r$ and sites $x=u_0,u_1,\dots,u_\ell=x'$ of $V$ with $x'\ne x$, $\pi(x')=\pi(x)$ and $a(u_{i-1},u_i)\ge\delta$ for $1\le i\le\ell$.

Put $\eta=1/(4(1+M))$ and
$$
 \varepsilon(M,\delta,r)=\frac14 e^{-2(r+1)M\eta-(r+3)\eta/2}\Big(\frac{3\delta\eta}{8r}\Big)^{r}\big(1-e^{-\eta/2}\big)^{r-1}. \tag{2}
$$
Then for $\varepsilon=\varepsilon(M,\delta,r)$, all $x\in V$ and all $T\ge0$
$$
 \boxed{\ \theta_T(V,(1-\varepsilon)a;x)\ \ge\ e^{-1/4} \theta_T(V',a';\pi(x)). } \tag{3}
$$
If $c'=c(V',a')<\infty$, then $c'\ge1/M$ and
$$
 c(V,a)\ \le\ \big(1-\varepsilon(c'M,c'\delta,r)\big) c'\ <\ c'. \tag{4}
$$
In (4) the number $\eta$ of (2) is taken with $c'M$ in place of $M$.

For two graphs of bounded degree let $a,a'$ be the adjacency matrices and $\delta=1$. Then (L) says that every neighbor of $\pi(x)$ is the image of a neighbor of $x$. (P) says that some other vertex of the same fiber has distance at most $r$ from $x$.

**Theorem 2 (additional arrows).** Let $a'\le a$ be rates on the same countable set $V$, let $a$ satisfy (B), and let $\delta>0$ and $r\ge2$. Suppose that for every $x\in V$ there are $2\le k\le r$, a closed walk $x=z_0,z_1,\dots,z_k=x$ in $V$ and an index $0\le i<k$ with
$$
 a(z_{j-1},z_j)\ge\delta\ \ (1\le j\le i),\qquad
 (a-a')(z_i,z_{i+1})\ge\delta,\qquad
 a'(z_{j-1},z_j)\ge\delta\ \ (i+2\le j\le k). \tag{5}
$$
Fix one such choice for every $x$ and let $K$ be the largest number of sites $x$ with the same pair $(z_i,z_{i+1})$. Then $K\le\sum_{j=0}^{r-1}(M/\delta)^j$. With $\eta=1/(4(1+M))$ put
$$
 \varepsilon_2(M,\delta,r,K)=\frac{43\delta}{200K}\ e^{-4rM\eta-(r+1)\eta}\Big(\frac{3\delta\eta}{8r}\Big)^{r-1}\big(1-e^{-\eta/2}\big)^{2r-2}. \tag{6}
$$
Then $\theta_T(V,(1-\varepsilon_2)a;x)\ge e^{-1/4} \theta_T(V,a';x)$ for all $x\in V$ and $T\ge0$. If $c'=c(V,a')<\infty$, then $c(V,a)\le(1-\varepsilon_2(c'M,c'\delta,r,K)) c'<c'$.

So every site has to lie on a short closed walk through an arrow that is really faster under $a$ than under $a'$. The walk may use all arrows before this step and has to use arrows of $a'$ after it.

**Corollary 3 (groups).** Let $\Gamma$ be a countable group. Let $\alpha:\Gamma\to[0,\infty)$ satisfy $\alpha(1)=0$ and $\sum_s\alpha(s)<\infty$, and suppose that the support of $\alpha$ generates $\Gamma$ as a semigroup. Let $c(\Gamma,\alpha)$ be the threshold for the rates $a(x,xs)=\alpha(s)$.

(a) Let $N\ne\lbrace1\rbrace$ be a normal subgroup. Put $\alpha_N(w)=\sum_{s\in w}\alpha(s)$ for the cosets $w\ne N$, and $\alpha_N(N)=0$. If $c(\Gamma/N,\alpha_N)<\infty$, then $c(\Gamma,\alpha)<c(\Gamma/N,\alpha_N)$.

(b) Let $\beta:\Gamma\to[0,\infty)$ satisfy $\beta(1)=0$, $\sum_s\beta(s)<\infty$, $\beta\ge\alpha$ and $\beta\ne\alpha$. If $c(\Gamma,\alpha)<\infty$, then $c(\Gamma,\beta)<c(\Gamma,\alpha)$.

If $\alpha$ has finite support, then $c(\Gamma/N,\alpha_N)<\infty$ whenever $\Gamma/N$ is infinite, and $c(\Gamma,\alpha)<\infty$ whenever $\Gamma$ is infinite.

In particular let $\Gamma$ be any finitely generated group, $S$ any finite generating set and $N\ne\lbrace1\rbrace$ any normal subgroup of infinite index. Then the threshold of the Cayley graph of $\Gamma$ is strictly smaller than the threshold of the Cayley graph of $\Gamma/N$ for the image of $S$. An example of (a) is $d\cdot c(\mathbb Z^d)<c(\mathbb Z)$ for $d\ge2$, from the map $x\mapsto x_1+\dots+x_d$.

By (b) the threshold strictly decreases in every single rate, as long as it is finite. Suppose that $\alpha$ is critical, that is, $c(\Gamma,\alpha)=1$. Then the process survives at the rates $\beta$ for every $\beta$ as in (b). If $\alpha'\le\alpha$, $\alpha'\ne\alpha$ and the support of $\alpha'$ still generates $\Gamma$ as a semigroup, then the process with rates $\alpha'$ is strictly subcritical, and by sharpness (Swart, see Section 10) its mean number of infected sites decays exponentially.

**Corollary 4 (graphs).**

(a) Let a group $\Gamma$ act on a countable set $V$ with rates $a$ that satisfy (B) and $a(\gamma x,\gamma y)=a(x,y)$. Let $V'$ be the set of orbits, with the rates $a'(\Gamma x,w)=\sum_{y\in w}a(x,y)$ for orbits $w\ne\Gamma x$. Suppose there are $\delta>0$ and $r$ such that every $x\in V$ is moved by some element of $\Gamma$ to a different site that can be reached from $x$ by at most $r$ steps of rate at least $\delta$. If $c(V',a')<\infty$, then $c(V,a)<c(V',a')$.

(b) Let $G$ be an infinite connected graph of bounded degree. Add a set of new edges such that the degrees remain bounded, the two ends of every new edge have distance at most $R_1$ in $G$, and every vertex has distance at most $R_2$ in $G$ from an end of a new edge. Then the new graph has a strictly smaller threshold than $G$.

**Corollary 5 (noncomputable thresholds).** Let $\Gamma$ be a finitely presented group with undecidable word problem, and let $S$ be any finite generating set. Then the threshold of the Cayley graph of $\Gamma$ with respect to $S$ is not a computable real number. In particular it is transcendental.

Such groups exist by theorems of P. S. Novikov (1955) and W. W. Boone (1958).

**Idea of the proof of Theorem 1.** Run the process on $V$ up to time $t$, project it to $V'$ and continue there until time $T$. Let $g(t)$ be the probability of being alive at time $T$. We want $g(T)\ge e^{-1/4}g(0)$. The reduction of the rates by the factor $1-\varepsilon$ costs at most $\varepsilon$ times the probability that the infection at time $t$ is connected to time $T$ through exactly one fiber. There is a gain if this fiber contains two infected sites. Suppose $g'(t)<0$. Then typically, during a whole time interval before $t$, exactly one site is both infected and connected to time $T$, and it is always the same site. Near it a local change of the marks produces a fiber with two infected sites. The probability of this change has a lower bound that does not depend on $t$, $T$ or the site. So the gain wins, and $g'(t)<0$ is impossible.

## 2. Notation and standard facts

Let $q$ be rates on a countable set $V$ with $\sum_yq(x,y)\le M$ for all $x$. We use independent Poisson processes: *recovery marks* of rate one at every site and *arrows* $x\to y$ of rate $q(x,y)$ for every ordered pair. Together they are the *marks*. Almost surely no two marks have the same time. An *open path* from $(x,s)$ to $(y,t)$ with $s\le t$ moves forward in time, may follow arrows in their direction, and meets no recovery mark. For finite $A\subset V$ let $\xi_t^A$ be the set of all $y$ such that an open path leads from a point of $A\times\lbrace0\rbrace$ to $(y,t)$. This is the process of Section 1 started from $A$.

**(F1) Size.** The number of sites that are infected at some time in $[0,T]$ is dominated by a pure birth process with birth rate $M$ per particle. So its mean is at most $|A|e^{MT}$. Moreover $\mathbb E|\xi_t^A|\le|A|e^{(M-1)t}$. So at the rates $\lambda q$ the process dies out if $\lambda M<1$, and $c(V,q)\ge1/M$.

**(F2) Generator.** For a bounded function $f$ of finite subsets of $V$ put
$$
 L_qf(A)=\sum_{x\in A}\big[f(A\setminus\lbrace x\rbrace)-f(A)\big]+\sum_{x\in A}\sum_{y\notin A}q(x,y)\big[f(A\cup\lbrace y\rbrace)-f(A)\big],\qquad P_tf(A)=\mathbb Ef(\xi_t^A).
$$
Then $|L_qf(A)|\le2(1+M)|A|\sup|f|$. With (F1) we get the usual forward and backward equations
$$
 \frac{d}{dt}P_tf(A)=P_tL_qf(A)=L_qP_tf(A). \tag{7}
$$

**(F3) Backward sets.** Let $h_t(A)=\mathbb P(\xi_t^A\ne\varnothing)$. Let $D_t$ be the set of all sites $x$ such that an open path leads from $(x,0)$ to time $t$. Then $h_t(A)=\mathbb P(D_t\cap A\ne\varnothing)$. Hence for $v\in A$ and $w\notin A$
$$
 h_t(A)-h_t(A\setminus\lbrace v\rbrace)=\mathbb P(D_t\cap A=\lbrace v\rbrace),\qquad
 h_t(A\cup\lbrace w\rbrace)-h_t(A)=\mathbb P(w\in D_t,\ D_t\cap A=\varnothing). \tag{8}
$$
Being alive at a later time is a smaller event. So (7) gives
$$
 L_qh_t(A)=\partial_th_t(A)\le0. \tag{9}
$$

**(F4) Arrows at random times.** Let $F_{s-}$ be a random set that depends on the marks before time $s$, and $E_s$ one that depends on the marks after time $s$. Both may also depend on independent extra randomness. Then the mean number of arrows $z\to y$ at times $s$ in an interval $I$ for which $(F_{s-},E_s,z,y)$ has a given property is $\int_I\sum_{z,y}q(z,y) \mathbb P\big((F_{s-},E_s,z,y)\text{ has the property}\big)ds$. This is Mecke's formula for Poisson processes.

**(F5) Finite thresholds.** Suppose there are distinct sites $x_0,x_1,x_2,\dots$ with $\inf_nq(x_n,x_{n+1})=\delta>0$. Then $c(V,q)<\infty$. To see this let $\tau>0$ and call $(n,m)$ good if during $(m\tau,(m+1)\tau]$ there is an arrow $x_n\to x_{n+1}$ and there is no recovery mark at $x_n$ and $x_{n+1}$. If $(n,m)$ is good and $x_n$ is infected at time $m\tau$, then $x_n$ and $x_{n+1}$ are infected at time $(m+1)\tau$. At the rates $\lambda q$ the probability of being good is at least $e^{-2\tau}(1-e^{-\lambda\delta\tau})$. This is close to one if $\tau$ is small and then $\lambda$ is large. The events for $(n,m)$ and $(n',m')$ are independent unless $m=m'$ and $|n-n'|\le1$. So the contour argument for oriented percolation gives survival from $x_0$. For this kind of dependence it is carried out in Section 10 of R. Durrett, *Oriented percolation in two dimensions*, Ann. Probab. 12 (1984) 999–1040. The same comparison is used in the proof of Lemma 4.18 in J. M. Swart, *Extinction versus unbounded growth*, habilitation thesis, [arXiv:math/0702095](https://arxiv.org/abs/math/0702095).

## 3. The interface between cover and base

Assume (L) and (B). Let $0\le\varepsilon\le1/4$, put $\tilde a=(1-\varepsilon)a$, and fix $T>0$ and $x_0\in V$. Let $\xi_t$ be the process on $V$ with rates $\tilde a$ started from $\lbrace x_0\rbrace$, with generator $\tilde L$ and semigroup $\tilde P_t$. By (L) the sums $\sum_wa'(v,w)$ are at most $M$. Let $h_s(B)$, for finite $B\subset V'$, be the probability that the process on $V'$ with rates $a'$ started from $B$ is alive at time $s$, and let $L'$ be its generator. Put
$$
 g(t)=\mathbb E h_{T-t}(\pi(\xi_t)),\qquad 0\le t\le T.
$$
This is the usual interpolation between two processes. Then $g(T)=\theta_T(V,\tilde a;x_0)$. With probability $e^{-t}$ there is no recovery mark at $x_0$ up to time $t$. So
$$
 g(t)\ge e^{-t} h_{T-t}(\lbrace\pi(x_0)\rbrace). \tag{10}
$$

Let $D$ be a random subset of $V'$ that is independent of the marks on $V$ and has the law of the set $D_{T-t}$ of (F3) for the process on $V'$. Put $\check D=\pi^{-1}(D)$ and $m(v)=|\xi_t\cap\pi^{-1}(v)|$. Define
$$
 \beta_1=\mathbb P(|\xi_t\cap\check D|=1),\qquad
 \beta_2=\mathbb P\big(\pi(\xi_t)\cap D=\lbrace v\rbrace\text{ for some }v\text{ with }m(v)\ge2\big),
$$
and
$$
 \rho=\mathbb E\Big[\sum_{x\in\xi_t, y\in\check D}a(x,y);\ \xi_t\cap\check D=\varnothing\Big],\qquad
 \rho'=\mathbb E\Big[\sum_{v\in\pi(\xi_t), w\in D}a'(v,w);\ \xi_t\cap\check D=\varnothing\Big].
$$

**Lemma 1.** The function $g$ is continuously differentiable, and

(a) $g'(t)=\beta_2+(1-\varepsilon)\rho-\rho'$ and $\rho\ge\rho'$,

(b) $\rho'-\beta_1-\beta_2=\mathbb E\big[L'h_{T-t}(\pi(\xi_t))\big]\le0$.

Consequently
$$
 g'(t)\ \ge\ (1-\varepsilon)\beta_2-\varepsilon\beta_1. \tag{11}
$$

*Proof.* By (7) and (9) the function $\mathbb E h_{s'}(\pi(\xi_s))$ of $(s,s')$ has the partial derivatives $\mathbb E \tilde L(h_{s'}\circ\pi)(\xi_s)$ and $\mathbb E L'h_{s'}(\pi(\xi_s))$. They are continuous by (F1) and dominated convergence. So with $h=h_{T-t}$
$$
 g'(t)=\mathbb E\big[\tilde L(h\circ\pi)(\xi_t)-L'h(\pi(\xi_t))\big].
$$
Let $A\subset V$ be finite, $B=\pi(A)$ and $m_A(v)=|A\cap\pi^{-1}(v)|$. The recovery of $x\in A$ changes $\pi(A)$ only if $m_A(\pi(x))=1$. An arrow from $A$ changes $\pi(A)$ only if its end lies above some $w\notin B$. So (8) on $V'$ gives
$$
 \tilde L(h\circ\pi)(A)=-\sum_{v\in B: m_A(v)=1}\mathbb P(D\cap B=\lbrace v\rbrace)+(1-\varepsilon)\sum_{x\in A}\ \sum_{y: \pi(y)\notin B}a(x,y) \mathbb P(\pi(y)\in D,\ D\cap B=\varnothing)
$$
and
$$
 L'h(B)=-\sum_{v\in B}\mathbb P(D\cap B=\lbrace v\rbrace)+\sum_{v\in B}\sum_{w\notin B}a'(v,w) \mathbb P(w\in D,\ D\cap B=\varnothing).
$$
If $D\cap B=\varnothing$, then all of $D$ lies outside $B$. Put $A=\xi_t$ and take expectations:
$$
 \mathbb E \tilde L(h\circ\pi)(\xi_t)=(1-\varepsilon)\rho-\beta_1,\qquad
 \mathbb E L'h(\pi(\xi_t))=\rho'-\beta_1-\beta_2. \tag{12}
$$
The difference is the formula in (a). The second identity and (9) give (b). If $D\cap\pi(\xi_t)=\varnothing$, then (L) gives
$$
 \sum_{x\in\xi_t, y\in\check D}a(x,y)\ \ge\ \sum_{x\in\xi_t}\sum_{w\in D}a'(\pi(x),w)=\sum_{v\in\pi(\xi_t)}m(v)\sum_{w\in D}a'(v,w)\ \ge\ \sum_{v\in\pi(\xi_t), w\in D}a'(v,w).
$$
So $\rho\ge\rho'$. Finally $g'(t)\ge\beta_2-\varepsilon\rho'\ge\beta_2-\varepsilon(\beta_1+\beta_2)$. ∎

For $\varepsilon=0$ this gives $g'\ge0$ and the well-known comparison $\theta_T(V,a;x)\ge\theta_T(V',a';\pi(x))$, without (P).

## 4. The backbone in a short window

Let $q$ be rates on $V$ with $\sum_yq(x,y)\le M$ and $\sum_yq(y,x)\le M$ for all $x$. Let $I=[s_0,s_1]$. Let $F$ be a random finite subset of $V$ with $\mathbb E|F|<\infty$ and $E$ a random subset of $V$, such that $F$, $E$ and the marks during $I$ (with rates $q$) are independent. For $s\in I$ let $F_s$ be the set of all $y$ such that an open path leads from $F\times\lbrace s_0\rbrace$ to $(y,s)$, and $E_s$ the set of all $x$ such that an open path leads from $(x,s)$ to $E\times\lbrace s_1\rbrace$. A mark at time $s$ is counted for $F_s$ and not for $E_s$. The *backbone* is $Z_s=F_s\cap E_s$. Put
$$
 b(s)=\mathbb P(|Z_s|=1),\qquad
 \rho(s)=\mathbb E\Big[\sum_{x\in F_s, y\in E_s}q(x,y);\ Z_s=\varnothing\Big].
$$

**Lemma 2.** If $\rho(s)\le b(s)$ for all $s\in I$, then for $i=0$ and for $i=1$
$$
 \mathbb P\big(|Z_{s_i}|=1\text{ and }Z\text{ is not constant on }I\big)\ \le\ \big(e^{(1+M)(s_1-s_0)}-1\big) b(s_i). \tag{13}
$$

*Proof.* Call an arrow $z\to y$ at time $u\in I$ *active* if $z\in F_{u-}$ and $y\in E_u$. An open path from $F\times\lbrace s_0\rbrace$ to $E\times\lbrace s_1\rbrace$ uses only active arrows. The set $Z_s$ consists of the sites of all these paths at time $s$. So $Z_s=Z_{s'}$ if there is no active arrow during $(s,s']$. At an active arrow $z\to y$ at time $u$ put $Y=F_{u-}\cap E_u$. Then $F_u=F_{u-}\cup\lbrace y\rbrace$ and $E_{u-}=E_u\cup\lbrace z\rbrace$, hence
$$
 Z_{u-}=Y\cup\lbrace z\rbrace,\qquad Z_u=Y\cup\lbrace y\rbrace. \tag{14}
$$
By (F1) and (F4) the mean number of active arrows during $I$ is finite.

Let $s<s'$ in $I$. Suppose $|Z_s|=1$ and $Z$ is not constant on $[s,s']$. For the first active arrow $z\to y$ after $s$ we get $|Y\cup\lbrace z\rbrace|=1$ from (14), so $Y\subset\lbrace z\rbrace$. Suppose now $|Z_{s'}|=1$ and $Z$ is not constant on $[s,s']$. Then the last active arrow before $s'$ has $Y\subset\lbrace y\rbrace$ in the same way. So the probabilities of these two events are at most the mean numbers of active arrows during $(s,s']$ with $Y\subset\lbrace z\rbrace$ and with $Y\subset\lbrace y\rbrace$. We use (F4). The active arrows with $Y=\varnothing$ have mean number $\int_s^{s'}\rho(u)\ du$. Those with $Y=\lbrace z\rbrace$ have mean number at most
$$
 \int_s^{s'}\sum_z\mathbb P(Z_u=\lbrace z\rbrace)\sum_yq(z,y)\ du\ \le\ M\int_s^{s'}b(u)\ du .
$$
Those with $Y=\lbrace y\rbrace$ have the same bound, now by $\sum_zq(z,y)\le M$. Since $\rho\le b$, both probabilities are at most
$$
 (1+M)\int_s^{s'}b(u)\ du. \tag{15}
$$
In particular $|b(s)-b(s')|$ is at most (15). So $b$ is continuous, and Gronwall's inequality gives $b(u)\le e^{(1+M)(s_1-u)}b(s_1)$ and $b(u)\le e^{(1+M)(u-s_0)}b(s_0)$ for $u\in I$. Insert this into (15) with $s=s_0$ and $s'=s_1$. ∎

We return to Section 3. Let $\eta=1/(4(1+M))$, let $t\in[\eta,T]$ and put $W=[t-\eta,t]$. Use Lemma 2 with $I=W$, $q=\tilde a$, $F=\xi_{t-\eta}$ and $E=\check D$. Then $F_s=\xi_s$ and $Z_t=\xi_t\cap\check D$, so $b(t)=\beta_1$.

**Lemma 3.** For all $s\in W$
$$
 \rho(s)-b(s)=g'(t)+\mathbb E\big[L'h_{T-t}(\pi(\xi_t))\big]\ \le\ g'(t). \tag{16}
$$

*Proof.* Let $f=h_{T-t}\circ\pi$. So $f(A)=\mathbb P(A\cap\check D\ne\varnothing)$ for finite $A\subset V$. Put $\varphi_s(A)=\mathbb P(A\cap E_s\ne\varnothing)$. This is the probability that the process started from $A$ at time $s$ meets $\check D$ at time $t$. So $\varphi_s=\tilde P_{t-s}f$. The identities (8) hold for $\varphi_s$ and $E_s$ in place of $h_t$ and $D_t$. Since $\xi_s$ and $E_s$ are independent, we get as in (12) that $\mathbb E \tilde L\varphi_s(\xi_s)=\rho(s)-b(s)$. By (7)
$$
 \mathbb E \tilde L\varphi_s(\xi_s)=\tilde P_s\tilde L\tilde P_{t-s}f(\lbrace x_0\rbrace)=\tilde P_t\tilde Lf(\lbrace x_0\rbrace)=\mathbb E \tilde Lf(\xi_t),
$$
which does not depend on $s$. The proof of Lemma 1 shows $\mathbb E \tilde Lf(\xi_t)=g'(t)+\mathbb E L'h_{T-t}(\pi(\xi_t))$. Use Lemma 1 (b). ∎

Let $\mathcal B$ be the event that $|Z_t|=1$ and $Z$ is constant on $W$. Suppose $g'(t)<0$. Then $\rho\le b$ on $W$ by (16). Since $(1+M)\eta=1/4$, Lemma 2 with $i=1$ gives
$$
 \mathbb P(\mathcal B)\ \ge\ (2-e^{1/4}) \beta_1\ \ge\ 0.715 \beta_1. \tag{17}
$$

## 5. Local surgery and the proof of Theorem 1

Assume (P) as well and let $\varepsilon=\varepsilon(M,\delta,r)$. By (2) this is at most $1/4$. Suppose that $g'(t)<0$ for some $t\in[\eta,T]$. We derive a contradiction.

For every $x\in V$ fix a path as in (P) with the smallest possible number $\ell$ of steps. Then its sites are distinct. Put $U=\lbrace u_0,\dots,u_\ell\rbrace$. We say that a mark *touches* $U$ if it is a recovery mark at a site of $U$ or an arrow with at least one end in $U$.

**The event $\mathcal H_x$.** Let $\mathcal H_x$ be the event that $x\in\xi_{t-\eta}$, that $x\in\check D$, and that no open path from $\xi_{t-\eta}\times\lbrace t-\eta\rbrace$ to $\check D\times\lbrace t\rbrace$ stays in $V\setminus U$. It depends only on the marks before time $t-\eta$, on $D$, and on the marks during $W$ that do not touch $U$. If $\mathcal B$ occurs and $Z_t=\lbrace x\rbrace$, then $\mathcal H_x$ occurs, because all sites of an open path from $\xi_{t-\eta}\times\lbrace t-\eta\rbrace$ to $\check D\times\lbrace t\rbrace$ belong to the backbone. Hence
$$
 \sum_{x\in V}\mathbb P(\mathcal H_x)\ \ge\ \mathbb P(\mathcal B). \tag{18}
$$

**The event $\mathcal S_x$.** Let $\mathcal S_x$ be the event that the marks during $W$ that touch $U$ satisfy the following.

* Divide the first half of $W$ into $\ell$ equal parts. For $1\le i\le\ell$ there is at least one arrow $u_{i-1}\to u_i$ during the $i$-th part. No other arrow touches $U$ during $W$.
* During the first half of $W$ there is no recovery mark on $U$. During the second half there is none at $x$ and $x'$, and there is at least one at each of $u_1,\dots,u_{\ell-1}$.

The events $\mathcal H_x$ and $\mathcal S_x$ are independent. On $\mathcal H_x\cap\mathcal S_x$ all sites of $U$ are infected in the middle of $W$. At time $t$ the sites $x$ and $x'$ are still infected and the other sites of $U$ are healthy. No arrow connects $U$ and $V\setminus U$ during $W$. So every site of $\xi_t\setminus U$ is the end of an open path from $\xi_{t-\eta}\times\lbrace t-\eta\rbrace$ that stays in $V\setminus U$, and it is not in $\check D$. Since $\pi(x')=\pi(x)\in D$ we obtain
$$
 \xi_t\cap\check D=\lbrace x,x'\rbrace. \tag{19}
$$
This is part of the event in the definition of $\beta_2$. A pair of sites occurs in (19) for at most two $x$. So
$$
 \beta_2\ \ge\ \frac12\sum_{x\in V}\mathbb P(\mathcal H_x) \mathbb P(\mathcal S_x). \tag{20}
$$

**The probability of $\mathcal S_x$.** The arrows that touch $U$ have total rate at most $2(\ell+1)M$. So with probability at least $e^{-2(\ell+1)M\eta}$ none of them occurs during $W$. To prescribe the $i$-th arrow instead multiplies the probability by $e^{\mu_i}-1\ge\mu_i$, where $\mu_i$ is the mean number of arrows $u_{i-1}\to u_i$ during the $i$-th part. We have
$$
 \mu_i\ \ge\ (1-\varepsilon)\delta\cdot\frac{\eta}{2\ell}\ \ge\ \frac{3\delta\eta}{8\ell}\ \ge\ \frac{3\delta\eta}{8r},
$$
and $3\delta\eta/(8r)<1$ since $\delta\le M$ and $M\eta<1/4$. The conditions on recovery marks have probability $e^{-(\ell+1)\eta/2} e^{-\eta} (1-e^{-\eta/2})^{\ell-1}$. Since $\ell\le r$,
$$
 \mathbb P(\mathcal S_x)\ \ge\ e^{-2(r+1)M\eta-(r+3)\eta/2}\Big(\frac{3\delta\eta}{8r}\Big)^r\big(1-e^{-\eta/2}\big)^{r-1}=4\varepsilon. \tag{21}
$$

**Conclusion.** By (20), (21), (18) and (17) we have $\beta_2\ge2\varepsilon \mathbb P(\mathcal B)\ge1.43 \varepsilon\beta_1$. By (11)
$$
 g'(t)\ \ge\ (1-\varepsilon)\beta_2-\varepsilon\beta_1\ \ge\ \big(\tfrac34\cdot1.43-1\big)\varepsilon\beta_1\ \ge\ 0 .
$$
This contradicts $g'(t)<0$. So $g'\ge0$ on $[\eta,T]$. For $T\ge\eta$ we get from (10), since $\eta\le1/4$ and $h_s$ does not increase in $s$,
$$
 \theta_T(V,\tilde a;x_0)=g(T)\ge g(\eta)\ge e^{-\eta}h_{T-\eta}(\lbrace\pi(x_0)\rbrace)\ge e^{-1/4}h_T(\lbrace\pi(x_0)\rbrace)=e^{-1/4}\theta_T(V',a';\pi(x_0)).
$$
For $T<\eta$ the left side is at least $e^{-T}\ge e^{-1/4}$. This proves (3).

**Thresholds.** Let $\lambda>0$. The rates $\lambda a$ and $\lambda a'$ satisfy the hypotheses with $\lambda M$, $\lambda\delta$ and $r$. Put $\varepsilon(\lambda)=\varepsilon(\lambda M,\lambda\delta,r)$, a continuous function of $\lambda>0$. Let $c'=c(V',a')<\infty$. By (F1) $c'\ge1/M$. Let $\lambda>c'$. At the rates $\lambda a'$ the process on $V'$ survives from some site $v$. Choose $x$ with $\pi(x)=v$. By (3) the process on $V$ with rates $(1-\varepsilon(\lambda))\lambda a$ survives from $x$. So $c(V,a)\le(1-\varepsilon(\lambda))\lambda$ for all $\lambda>c'$. Let $\lambda$ decrease to $c'$. This gives (4) and completes the proof of Theorem 1. ∎

*Remark.* The same proof works for every finite nonempty initial set $A\subset V$ in place of $\lbrace x_0\rbrace$, with $\pi(A)$ on $V'$. For (10) write $g(t)=\mathbb P(\pi(\xi_t)\cap D\ne\varnothing)$ and use a site $x\in A$ with $\pi(x)\in D$ that is chosen by a rule depending only on $D$.

## 6. Products: proof of Corollaries 1 and 2

Let $S$ and $\Delta$ be as in Corollary 2. Then $\Delta\ge2$, since $S$ is infinite and connected. Let $H$ be $\mathbb Z$ or the graph $K_2$ with the vertices $0,1$. Let $\lambda>0$ and let $a$ and $a'$ be $\lambda$ times the adjacency matrices of $V=S\square H$ and $V'=S$. For $\pi(v,h)=v$ (L) holds with equality. (B) holds with $M=(\Delta+2)\lambda$ if $H=\mathbb Z$ and with $M=(\Delta+1)\lambda$ if $H=K_2$. For $x=(v,h)$ let $x'=(v,h+1)$, with addition modulo two if $H=K_2$. So (P) holds with $\ell=r=1$ and $U=\lbrace x,x'\rbrace$. Sections 3 and 4 and the definition of $\mathcal H_x$ apply for every $\varepsilon\in[0,1/4]$. We replace $\mathcal S_x$ by the following event $\mathcal S'_x$ for the marks during $W$ that touch $U$.

* There is no arrow between $U$ and $V\setminus U$, in either direction, and no recovery mark at $x$.
* There is at least one mark among the arrows $x\to x'$ and the recovery marks at $x'$, and the last of these marks is an arrow.

On $\mathcal H_x\cap\mathcal S'_x$ the site $x$ is infected throughout $W$ and $x'$ is infected at time $t$. So (19) holds again.

**The probability of $\mathcal S'_x$.** The arrows between $U$ and $V\setminus U$ have total rate at most $4(1-\varepsilon)(M-\lambda)$. Put $q_0=(1-\varepsilon)\lambda$ and $z=(1+q_0)\eta\le1/4$. The second condition has probability $\frac{q_0}{1+q_0}(1-e^{-z})=q_0\eta \frac{1-e^{-z}}z$, and $(1-e^{-z})/z$ decreases in $z$. Since $(4(M-\lambda)+1)\eta\le1$ and $4\eta=1/(1+M)$,
$$
 \mathbb P(\mathcal S'_x)\ \ge\ e^{-4(M-\lambda)\eta-\eta}\cdot4\big(1-e^{-1/4}\big) q_0\eta\ \ge\ e^{-1}\big(1-e^{-1/4}\big) \frac{(1-\varepsilon)\lambda}{1+M}.
$$

**Choice of $\varepsilon$.** Put $\kappa=(2-e^{1/4}) e^{-1}(1-e^{-1/4})>0.0582$ and suppose $g'(t)<0$ for some $t\in[\eta,T]$. For $H=\mathbb Z$ the pair in (19) determines $x$, so the factor $\frac12$ in (20) is not needed. For $H=K_2$ we keep it. With (18) and (17)
$$
 \beta_2\ \ge\ \kappa \frac{(1-\varepsilon)\lambda}{1+M} \beta_1\quad(H=\mathbb Z),\qquad
 \beta_2\ \ge\ \frac\kappa2 \frac{(1-\varepsilon)\lambda}{1+M} \beta_1\quad(H=K_2).
$$
Let $\varepsilon=\lambda/(18(1+M))$ for $H=\mathbb Z$ and $\varepsilon=\lambda/(36(1+M))$ for $H=K_2$. Then $\varepsilon<1/72$, since $M\ge4\lambda$ and $M\ge3\lambda$ respectively. So $(1-\varepsilon)^2\kappa>0.056>1/18$, and (11) gives $g'(t)\ge(1-\varepsilon)\beta_2-\varepsilon\beta_1\ge0$, a contradiction. As in Section 5 we conclude
$$
 \theta_T\big(S\square H,(1-\varepsilon)a;(v,h)\big)\ \ge\ e^{-1/4} \theta_T(S,a';v)\qquad(T\ge0). \tag{22}
$$
For $H=\mathbb Z$ this is the comparison at finite times in Corollary 2.

**Thresholds.** Both choices of $\varepsilon$ are continuous and increasing in $\lambda$. An infinite connected graph of bounded degree contains an infinite path without repeated vertices. So $c(S)<\infty$ by (F5), and $c(S)\ge1/\Delta$ by (F1). As in Section 5, (22) gives $c(S\square H)\le(1-\varepsilon)c(S)$ with the value of $\varepsilon$ at $\lambda=c(S)$. This is at least the value at $\lambda=1/\Delta$, which is $1/(36\Delta+36)$ for $H=\mathbb Z$ and $1/(72\Delta+36)$ for $H=K_2$. An arbitrary $H$ as in Corollary 2 contains an edge. So $S\square H$ contains $S\square K_2$, and $c(S\square H)\le c(S\square K_2)$. This proves Corollary 2. For $S=\mathbb Z^d$ we have $\Delta=2d$ and $S\square\mathbb Z=\mathbb Z^{d+1}$, which gives Corollary 1. ∎

## 7. Additional arrows: proof of Theorem 2

Use Section 3 with $V'=V$ and $\pi$ the identity. Then (L) says $a'\le a$. We have $\check D=D$ and $\beta_2=0$. Write $b(t)=\beta_1=\mathbb P(|\xi_t\cap D|=1)$. Lemma 1 becomes
$$
 g'(t)=(1-\varepsilon)\sigma-\varepsilon\rho',\qquad
 \sigma=\mathbb E\Big[\sum_{x\in\xi_t, y\in D}(a-a')(x,y);\ \xi_t\cap D=\varnothing\Big],\qquad
 \rho'\le b(t). \tag{23}
$$
Let $\varepsilon=\varepsilon_2(M,\delta,r,K)$. This is at most $1/4$, because $\delta\eta<1/4$, $\eta\le1/4$, $r\ge2$ and $1-e^{-\eta/2}\le\eta/2$. Let $T\ge2\eta$ and suppose that $g'(t)<0$ for some $t\in[\eta,T-\eta]$. We derive a contradiction.

**A window on both sides of $t$.** Use one graphical representation on $V$ with the rates $\tilde a=(1-\varepsilon)a$ up to time $t$ and the rates $a'$ after time $t$. Let $F_s$ be the set of sites infected at time $s$ if only $x_0$ is infected at time zero. Let $E_s$ be the set of all $x$ such that an open path leads from $(x,s)$ to time $T$. So $F_t=\xi_t$, and we may take $D=E_t$. Let $W=[t-\eta,t+\eta]$ and $Z_s=F_s\cap E_s$. Define $b(s)$ and $\rho(s)$ as in Section 4, with $q=\tilde a$ on $[t-\eta,t]$ and $q=a'$ on $[t,t+\eta]$.

On $[t-\eta,t]$ we have $\rho(s)-b(s)\le g'(t)<0$ by Lemma 3. On $[t,t+\eta]$ the set $E_s$ is independent of $F_s$ and has the law of $D_{T-s}$ for the rates $a'$. So as in (12) $\rho(s)-b(s)=\mathbb E L'h_{T-s}(F_s)$, and this is at most zero by (9). Let $\mathcal B$ be the event that $|Z_t|=1$ and $Z$ is constant on $W$. Use Lemma 2 on $[t-\eta,t]$ with $i=1$ and on $[t,t+\eta]$ with $i=0$:
$$
 \mathbb P(\mathcal B)\ \ge\ b(t)-2\big(e^{1/4}-1\big)b(t)=\big(3-2e^{1/4}\big)b(t)\ \ge\ 0.43 b(t). \tag{24}
$$

**Surgery.** For $x\in V$ take the closed walk and the index $i$ fixed in Theorem 2, and put $U=\lbrace z_0,\dots,z_{k-1}\rbrace$. So $|U|\le k\le r$. Let $\mathcal H_x$ be the event that $x\in F_{t-\eta}$, that $x\in E_{t+\eta}$, and that no open path from $F_{t-\eta}\times\lbrace t-\eta\rbrace$ to $E_{t+\eta}\times\lbrace t+\eta\rbrace$ stays in $V\setminus U$. As before, $\mathcal B$ and $Z_t=\lbrace x\rbrace$ imply $\mathcal H_x$, so $\sum_x\mathbb P(\mathcal H_x)\ge\mathbb P(\mathcal B)$. Let $J_1,J_2$ be the two halves of $[t-\eta,t]$ and $J_3,J_4$ the two halves of $[t,t+\eta]$. Let $\mathcal S_x$ be the event that the marks during $W$ that touch $U$ satisfy the following.

* Divide $J_1$ into $i$ equal parts. For $1\le j\le i$ there is at least one arrow $z_{j-1}\to z_j$ during the $j$-th part.
* Divide $J_4$ into $k-i-1$ equal parts. For $i+2\le j\le k$ there is at least one arrow $z_{j-1}\to z_j$ during part number $j-i-1$.
* No other arrow touches $U$ during $W$.
* There is no recovery mark on $U$ during $J_1$ and $J_4$. During $J_2$ there is none at $z_i$ and at least one at every other site of $U$. During $J_3$ there is none at $z_{i+1}$ and at least one at every other site of $U$.

If $i=0$ or $i=k-1$, then there are no prescribed arrows in $J_1$ or in $J_4$, respectively. Note that $z_{i+1}\in U$, also for $i=k-1$, since $z_k=z_0$. The events $\mathcal H_x$ and $\mathcal S_x$ are independent.

Suppose that $\mathcal H_x\cap\mathcal S_x$ occurs. The site $x=z_0$ is infected at time $t-\eta$. So $z_i$ is infected at the end of $J_1$. During $J_2$ all other sites of $U$ recover, $z_i$ does not, and no arrow touches $U$. So $F_t\cap U=\lbrace z_i\rbrace$. In the same way we go backwards from time $t+\eta$, where $z_k=x\in E_{t+\eta}$. The arrows in $J_4$ show that $z_{i+1}$ belongs to the backward set at the beginning of $J_4$. During $J_3$ all other sites of $U$ have a recovery mark, $z_{i+1}$ has none, and no arrow touches $U$. So $E_t\cap U=\lbrace z_{i+1}\rbrace$. We have $z_i\ne z_{i+1}$, since $(a-a')(z_i,z_{i+1})>0$ and $a(y,y)=0$. No arrow connects $U$ and $V\setminus U$ during $W$. So a site of $F_t\cap E_t$ outside $U$ would lie on an open path from $F_{t-\eta}\times\lbrace t-\eta\rbrace$ to $E_{t+\eta}\times\lbrace t+\eta\rbrace$ in $V\setminus U$, which $\mathcal H_x$ excludes. Therefore
$$
 \xi_t\cap D=\varnothing,\qquad z_i\in\xi_t,\qquad z_{i+1}\in D,\qquad (a-a')(z_i,z_{i+1})\ge\delta .
$$
So the pair $(z_i,z_{i+1})$ contributes at least $\delta$ to the sum in the definition of $\sigma$. Every pair comes from at most $K$ sites $x$. Hence
$$
 K\sigma\ \ge\ \delta\sum_{x\in V}\mathbb P(\mathcal H_x) \mathbb P(\mathcal S_x). \tag{25}
$$

**The probability of $\mathcal S_x$.** The mean number of arrows that touch $U$ during $W$ is at most $2|U|M\cdot2\eta\le4rM\eta$. There are $i+(k-i-1)=k-1\le r-1$ prescribed arrows. As in Section 5 each of them gives a factor of at least $\frac34\delta\cdot\frac\eta{2r}=\frac{3\delta\eta}{8r}<1$. The absence of recovery marks has probability $e^{-|U|\eta}$ for $J_1$ and $J_4$ together, and $e^{-\eta}$ for $z_i$ in $J_2$ and $z_{i+1}$ in $J_3$ together. The prescribed recovery marks have probability $(1-e^{-\eta/2})^{2|U|-2}$. So
$$
 \mathbb P(\mathcal S_x)\ \ge\ e^{-4rM\eta-(r+1)\eta}\Big(\frac{3\delta\eta}{8r}\Big)^{r-1}\big(1-e^{-\eta/2}\big)^{2r-2}=\frac{200K}{43\delta}\ \varepsilon .
$$

**Conclusion.** With (25), $\sum_x\mathbb P(\mathcal H_x)\ge\mathbb P(\mathcal B)$ and (24) we get $\sigma\ge\frac{200}{43} \varepsilon\cdot0.43 b(t)=2\varepsilon b(t)$. So (23) gives $g'(t)\ge(1-\varepsilon)\cdot2\varepsilon b(t)-\varepsilon b(t)=(1-2\varepsilon) \varepsilon b(t)\ge0$, a contradiction. Hence $g'\ge0$ on $[\eta,T-\eta]$ for every $T\ge2\eta$. If $\xi_{T-\eta}=\varnothing$, then $h_\eta(\xi_{T-\eta})=0$. With (10) we get
$$
 \theta_{T-\eta}(V,\tilde a;x_0)\ \ge\ \mathbb E h_\eta(\xi_{T-\eta})=g(T-\eta)\ \ge\ g(\eta)\ \ge\ e^{-\eta} h_{T-\eta}(\lbrace x_0\rbrace)=e^{-\eta} \theta_{T-\eta}(V,a';x_0).
$$
Here $T-\eta$ is an arbitrary time in $[\eta,\infty)$, and $e^{-\eta}\ge e^{-1/4}$. For times $T'<\eta$ the left side of the claim is at least $e^{-T'}\ge e^{-1/4}$. This proves the comparison at finite times.

For the thresholds use the rates $\lambda a$ and $\lambda a'$. They satisfy the hypotheses with $\lambda M$, $\lambda\delta$, $r$ and the same walks, so with the same $K$. The rest is as in Section 5.

**The bound for $K$.** Let $u$ be a site. If $z_i=u$ for the walk chosen for $x$, then $u$ can be reached from $x$ by $i\le r-1$ steps of rate at least $\delta$ under $a$. By (B) at most $M/\delta$ sites $y$ have $a(y,u)\ge\delta$. So there are at most $\sum_{j=0}^{r-1}(M/\delta)^j$ such sites $x$. ∎

## 8. Groups and graphs: proof of Corollaries 3 and 4

**Corollary 3 (a).** Let $V=\Gamma$, $V'=\Gamma/N$, $\pi(x)=xN$, $a(x,xs)=\alpha(s)$ and $a'(v,vw)=\alpha_N(w)$. For $w\ne N$ the sum of $a(x,y)$ over all $y$ with $\pi(y)=\pi(x)w$ is $\sum_{s\in w}\alpha(s)=\alpha_N(w)$. So (L) holds with equality. All sums in (B) are equal to $M=\sum_s\alpha(s)$. Choose $n\in N$ with $n\ne1$ and write $n=s_1\cdots s_r$ with $\alpha(s_j)>0$. Then (P) holds with $u_j=xs_1\cdots s_j$, $x'=xn$ and $\delta=\min_j\alpha(s_j)$. Apply (4).

**Corollary 3 (b).** Let $a(x,xs)=\beta(s)$ and $a'(x,xs)=\alpha(s)$. Choose $s$ with $\beta(s)>\alpha(s)$. Then $s\ne1$. Write $s^{-1}=t_1\cdots t_m$ with $\alpha(t_j)>0$. For every $x$ use the closed walk $x,\ xs,\ xst_1,\ \dots,\ xst_1\cdots t_m=x$ with $i=0$ and $k=m+1$. It satisfies (5) with $r=m+1$ and $\delta=\min(\beta(s)-\alpha(s),\alpha(t_1),\dots,\alpha(t_m))$. The pair $(z_0,z_1)=(x,xs)$ determines $x$, so $K=1$. Apply Theorem 2.

**Finite thresholds.** Let $\alpha$ have finite support and let $Q=\Gamma$ or $Q=\Gamma/N$ be infinite. Every element of $Q$ can be reached from $1$ along arrows $v\to v\bar s$, where $\bar s$ is the image of a point $s$ of the support of $\alpha$. Every site has finitely many such arrows. By König's lemma there is an infinite path of distinct sites along such arrows. Their rates are at least the smallest positive value of $\alpha$. So (F5) applies.

**Cayley graphs.** Let $\alpha(s)=1$ for $s\in(S\cup S^{-1})\setminus\lbrace1\rbrace$ and $\alpha(s)=0$ otherwise. Then $c(\Gamma,\alpha)$ is the threshold of the Cayley graph of $\Gamma$. If $w\ne N$ is the image of a point of $S\cup S^{-1}$, then $\alpha_N(w)\ge1$. So the rates of the Cayley graph of $\Gamma/N$ are at most $\alpha_N$, and its threshold is at least $c(\Gamma/N,\alpha_N)$. For the example let $N$ be the kernel of $x\mapsto x_1+\dots+x_d$ on $\mathbb Z^d$. Then $\alpha_N(\pm1)=d$ on $\mathbb Z^d/N=\mathbb Z$, and $c(\mathbb Z,\alpha_N)=c(\mathbb Z)/d$.

**Corollary 4 (a).** By invariance $\sum_{y\in w}a(\gamma x,y)=\sum_{y\in w}a(x,y)$, so $a'$ is well defined. For $\pi(x)=\Gamma x$ (L) holds with equality, and (P) is assumed. Apply (4).

**Corollary 4 (b).** Let $a'$ and $a$ be the adjacency matrices of $G$ and of the new graph, and let $\delta=1$. For $x\in V$ let $z_i$ be an end of a new edge that is nearest to $x$ in $G$, and let $z_0,\dots,z_i$ be a shortest path in $G$ from $x$ to $z_i$. So $i\le R_2$. Let $z_{i+1}$ be the other end of this new edge. Its distance to $x$ in $G$ is at most $R_1+R_2$. Return to $x$ along a shortest path in $G$. This closed walk satisfies (5) with $r=2R_2+R_1+1$. By (F5) $c(G)<\infty$. Apply Theorem 2. ∎

## 9. Noncomputable thresholds: proof of Corollary 5

A real number $x$ is *computable* if an algorithm gives for every integer $k\ge1$ a rational number $x_k$ with $|x-x_k|\le2^{-k}$.

Neither finite presentability nor decidability of the word problem depends on the choice of a finite generating set.

**The groups $\Gamma_w$.** Let $X$ be a finite alphabet with one letter for each element of $(S\cup S^{-1})\setminus\lbrace1\rbrace$. For a word $w$ in $X$ let $\Gamma_w$ be the quotient of $\Gamma$ by the normal closure of the value of $w$. On $Q=\Gamma_w$ let an infected site $g$ infect $gx$ at rate $\lambda$ for every letter $x\in X$. Here $gx$ is the product of $g$ and the image of $x$ in $Q$. Letters with the same image add up, and a letter with trivial image has no effect. Let $c(Q)$ be the threshold in $\lambda$. For $Q=\Gamma$ this is the threshold of the Cayley graph. If $w=1$ in $\Gamma$, then $\Gamma_w=\Gamma$.

A finite group has decidable word problem. So $\Gamma$ is infinite, and $c(\Gamma)<\infty$.

**Step 1.** We claim: if $w\ne1$ in $\Gamma$, then $c(\Gamma)<c(\Gamma_w)$. If $\Gamma_w$ is infinite, this is Corollary 3 (a). If $\Gamma_w$ is finite, then the process on it dies out at every rate, so $c(\Gamma_w)=\infty$.

**Step 2.** Let $m_Q(\lambda,T)$ be the mean number of infected sites at time $T$ for the process on $Q$ started from $\lbrace1\rbrace$. We claim: for $Q=\Gamma_w$ and $\lambda>0$ we have $\lambda<c(Q)$ if and only if $m_Q(\lambda',T)<1$ for some rational $\lambda'>\lambda$ and some integer $T\ge1$.

Let $m_Q(\lambda',T)<1$. The process started from $A$ is the union of the processes started from the points of $A$, and left translations preserve the process. So $m_Q(\lambda',nT)\le m_Q(\lambda',T)^n\to0$. The process dies out at $\lambda'$, and $\lambda<\lambda'\le c(Q)$. Conversely let $\lambda<\lambda'<c(Q)$ with $\lambda'$ rational. If $Q$ is infinite, then $m_Q(\lambda',T)\to0$ as $T\to\infty$ by sharpness. This is Theorem 1 of Swart's paper of 2018. It covers all left-invariant rates of finite total rate on a countable group. Section 10 translates it to our parameter $\lambda$. Another proof for letters with equal or trivial images is in Proposition 3 of [STRICT-QUOTIENT.md](STRICT-QUOTIENT.md). If $Q$ is finite, then $m_Q(\lambda',T)$ is at most $|Q|$ times the probability of being alive at time $T$, which tends to zero.

**Step 3.** We claim: there is an algorithm that, given a word $w$, a rational $\lambda>0$ and an integer $T\ge1$, stops if and only if $m_{\Gamma_w}(\lambda,T)<1$.

Let $Q=\Gamma_w$ and write $\bar u\in Q$ for the value of a word $u$ in $X$. The group $\Gamma$ has a finite presentation with the generators $X$. So an algorithm with input $w$ lists all pairs $(u,v)$ of words in $X$ with $\bar u=\bar v$: it lists the consequences of the relators and of $w$. Let $X_n$ be the set of words of length at most $n$. For $n,k\ge1$ let $\sim$ be the smallest equivalence relation on $X_n$ that contains those of the first $k$ listed pairs that lie in $X_n\times X_n$ and has the following property: if $u\sim v$ and both words are shorter than $n$, then $ux\sim vx$ for every letter $x$. Equality of values in $Q$ has these properties. So $u\sim v$ implies $\bar u=\bar v$. Let $\mathcal K$ be the finite set of classes. If a class $C$ contains a word $u$ shorter than $n$, then draw for every letter $x$ an arrow with label $x$ from $C$ to the class $[ux]$. This does not depend on the choice of $u$. Let $\zeta_t$ be the contact process on $\mathcal K$ with rate $\lambda$ for every labeled arrow, started from the class of the empty word. We claim
$$
 m_Q(\lambda,T)\ \le\ \mathbb E|\zeta_T|+\sum_{j>n}\frac{(\lambda|X|T)^j}{j!}. \tag{26}
$$

To prove (26) attach a word to every infected site of the process $\xi_t$ on $Q$. The site $1$ gets the empty word. If $g$ with the word $u$ infects a healthy site $gx$ through the letter $x$, then $gx$ gets the word $ux$. An infected site keeps its word until it recovers. So the word $u_t(g)$ of an infected site $g$ has the value $g$. Let $M_j(t)$ be the mean number of infected sites at time $t$ whose word has length $j$. Then $M_0\le1$ and $M_j'\le\lambda|X|M_{j-1}$, so $M_j(t)\le(\lambda|X|t)^j/j!$. Hence the sites whose word is longer than $n$ contribute at most the sum in (26). Call the other infected sites short.

Now couple $\xi$ and $\zeta$ such that $[u_t(g)]\in\zeta_t$ for every short $g\in\xi_t$. Give every class $C\in\mathcal K$ a recovery clock of rate one and for every letter $x$ a clock of rate $\lambda$. The process $\zeta$ uses these clocks. A short site $g$ uses the clocks of the class $[u_t(g)]$. Different short sites use different classes, because all words in the class have the value $g$. The other infected sites use additional independent clocks. So both processes have the right law. The inclusion is preserved. If the recovery clock of $[u_t(g)]$ rings, then $g$ recovers as well, and no other short site has this class. If its clock with letter $x$ rings and $gx$ is healthy, then $gx$ gets the word $u_t(g)x$. This site is short only if $u_t(g)$ is shorter than $n$, and then the arrow with label $x$ leads from $[u_t(g)]$ to $[u_t(g)x]$ and puts this class into $\zeta$. So the number of short sites is at most $|\zeta_T|$. This proves (26).

For fixed $n$ and all large $k$ the relation $\sim$ is equality of values on the finite set $X_n$. Then $\mathcal K$ is a subset of $Q$, its arrows are some of the arrows of $Q$, and $\mathbb E|\zeta_T|\le m_Q(\lambda,T)$. The sum in (26) tends to zero as $n\to\infty$. So $m_Q(\lambda,T)$ is the infimum of the right side of (26) over all $n$ and $k$. The right side is computable to any precision, because $\zeta$ is a finite Markov chain with rational rates. The algorithm runs through all $n,k$ and all precisions. It stops as soon as it has verified that the right side is less than one for some $n,k$.

**Step 4.** By Steps 2 and 3 one algorithm with input $w$ lists all rational $\lambda>0$ with $\lambda<c(\Gamma_w)$. Suppose that $c(\Gamma)$ is computable. Then another algorithm lists all rational $\lambda>c(\Gamma)$. Given a word $w$ run two searches in parallel.

* List the words with value $1$ in $\Gamma$ until $w$ appears.
* Look for a rational $\lambda$ with $c(\Gamma)<\lambda<c(\Gamma_w)$, that is, one that appears in both lists.

If $w=1$ in $\Gamma$, then the first search stops. The second one does not, since $c(\Gamma_w)=c(\Gamma)$. If $w\ne1$ in $\Gamma$, then the first search does not stop. The second one does, by Step 1. So the word problem of $\Gamma$ is decidable, a contradiction. Real algebraic numbers are computable, so $c(\Gamma)$ is transcendental. ∎

The proof gives a little more. The number $c(\Gamma)$ is the limit of a computable nondecreasing sequence of rational numbers, but not of a computable nonincreasing one. It is enough that $\Gamma$ is finitely generated with a recursively enumerable set of relations and undecidable word problem.

## 10. Relation to other work

**Percolation.**

* M. V. Menshikov, *Quantitative estimates and rigorous inequalities for critical points of a graph and its subgraphs*, Theory Probab. Appl. 32 (1987) 544–547. M. Aizenman and G. Grimmett, *Strict monotonicity for critical points in percolation and ferromagnetic models*, J. Statist. Phys. 63 (1991) 817–835. Earlier results are in Chapter 10 of H. Kesten, *Percolation Theory for Mathematicians* (1982). P. Balister, B. Bollobás and O. Riordan, *Essential enhancements revisited*, [arXiv:1402.0834](https://arxiv.org/abs/1402.0834), point out that a combinatorial lemma of Aizenman and Grimmett is false as stated. They prove the enhancement theorem in several cases, among them bond percolation on $\mathbb Z^d$, and leave the general case open.
* S. Martineau and F. Severo, *Strict monotonicity of percolation thresholds under covering maps*, Ann. Probab. 47 (2019) 4116–4136, Theorem 2.1 and Corollary 2.2 in [arXiv:1803.09686](https://arxiv.org/abs/1803.09686). For graphs of bounded degree (L) is their weak lifting property and (P) is their condition of tame fibers. They assume in addition that the map is 1-Lipschitz and that trees have disjoint lifts. A proof for bond percolation by couplings is in S. Martineau, R. Poudevigne-Auboiron and P. Rax, *Stochastic domination and lifts of random variables in percolation theory*, [arXiv:2504.02427](https://arxiv.org/abs/2504.02427). A weighted version is in J. Liu, K. Xiang and L. Zou, *Strict monotonicity of weighted inhomogeneous percolation thresholds under covering maps*, [arXiv:2610.22417](https://arxiv.org/abs/2610.22417).

**The contact process and oriented percolation.**

* Aizenman and Grimmett (1991, pp. 826–827) announced that an adaptation of their method gives strict monotonicity of the critical value of the contact process on $\mathbb Z^d$ in the infection rates and, for nearest-neighbor models, in the graph structure of the lattice, with Lipschitz estimates. More generally they announce a shift of the critical value under every systematic enhancement of the transmission that can create doubly infinite directed paths where there were none. On $\mathbb Z^d$ this is close to Theorem 2. They name the necessary adjustments but give no proof. We found no publication that carries this out.
* E. Andjel and L. T. Rolla, *On the one-dimensional contact process with enhancements*, [arXiv:2312.02059](https://arxiv.org/abs/2312.02059), write on p. 2 of version 3 that the enhancement techniques usually fail for the contact process and other oriented models. They add that they know of no proof that the critical value of the contact process strictly decreases with the dimension. Their Theorems 3 and 4 concern the line with one rate at the boundary of the infected region and another rate inside it. The critical value of each rate strictly decreases in the other one, in the ranges given there.
* B. N. B. de Lima, D. Ungaretti and M. E. Vares, *A note on oriented percolation with inhomogeneities and strict inequalities*, Stochastic Process. Appl. 175 (2024) 104387, [arXiv:2405.21026](https://arxiv.org/abs/2405.21026), prove that the critical point of oriented percolation on $\mathbb Z^d$ strictly decreases in $d\ge2$ (Corollary 3). In Remark 3 they ask the same for the contact process, say that they cannot answer it, and treat a model in discrete time.
* S. A. Bethuelsen and C. Mönch, *Strict monotonicity of critical points in independent long-range percolation on Cayley graphs*, [arXiv:2510.26314](https://arxiv.org/abs/2510.26314), leave directed percolation and the contact process open in the closing remarks of version 3 (23 December 2026). Versions 1 and 2 had stated an extension to directed models. It is not claimed in version 3.
* C. Terra, *Monotonicity of critical point in two-dimensional oriented percolation with enhancement*, Braz. J. Probab. Stat. 39 (2025) 204–209, [arXiv:2502.10315](https://arxiv.org/abs/2502.10315), treats oriented percolation on $\mathbb Z^2$ with additional edges.
* The nonstrict comparison for maps between graphs is described in the introduction of R. Pemantle, *The contact process on trees*, Ann. Probab. 20 (1992) 2089–2116, [arXiv:math/0404046](https://arxiv.org/abs/math/0404046).

We searched the web and arXiv in December 2026 for strict inequalities between contact thresholds (dimension, products, covers, quotients, single rates, additional edges) and for noncomputable thresholds of the contact process. We found no earlier proof of Theorem 1, Theorem 2 or Corollary 5. We had no access to Liggett's book *Stochastic Interacting Systems* (1999). We have not read Menshikov (1987), Kesten (1982), Novikov (1955) and Boone (1958) for this note and cite them second hand, the first two from Aizenman and Grimmett (1991).

**The lattices.** Published bounds imply (1) with a better factor.

* $d=1$: $c(\mathbb Z^2)\le\frac12c(\mathbb Z)$ by the nonstrict comparison for $(x,y)\mapsto x+y$.
* $d=2$: $c(\mathbb Z^3)\le0.340$ by X. Xue, *An improved upper bound for critical value of the contact process on* $\mathbb Z^d$ *with* $d\ge3$, [arXiv:1802.02394](https://arxiv.org/abs/1802.02394), Corollary 2.2. On the other side $c(\mathbb Z^2)\ge0.362$ by M. Cho, *Bootstrapping nonequilibrium stochastic processes*, SciPost Phys. 19 (2025) 124, [arXiv:2505.13609](https://arxiv.org/abs/2505.13609). So the ratio is less than $0.94$. A larger lower bound is in [this folder](../large/rate400/README.md).

For $d\ge3$ put $n=d+1$. Let $G_n$ be the mean number of visits of simple random walk on $\mathbb Z^n$ to its starting point, the start included. Theorem 2.1 of Xue says $c(\mathbb Z^n)\le(2G_n-1)/(2n)$. The same paper quotes $c(\mathbb Z^d)\ge1/(2d-1)$ from Section 3.5 of Liggett's *Interacting Particle Systems* (1985). So
$$
 \frac{c(\mathbb Z^{d+1})}{c(\mathbb Z^d)}\ \le\ \frac{(2G_n-1)(2n-3)}{2n}\ <\ 1-\frac1{72d+36}.
$$
For $4\le n\le13$ the last inequality follows from the values of $G_n$, which we computed in floating point ($1.2395$ for $n=4$, $1.1563$ for $n=5$, $1.1170$ for $n=6$). For $n\ge14$ it follows from $G_n-1\le n/(2(n-4)(n-2))$. To see this bound put $J(s)=e^{-s}I_0(s)$ and $R=I_1/I_0$ with the modified Bessel functions. Then $G_n=n\int_0^\infty J^n\ ds$. Since $J'=(R-1)J$ and $J(0)=1$, we get $G_n-1=n\int_0^\infty J^nR\ ds$. The equation $R'=1-R/s-R^2$ gives $R\le s/2$ and $R\le2s/(1+2s)$. So $J'/J\le-1/(1+2s)$ and $J\le(1+2s)^{-1/2}$. Hence $G_n-1\le\frac n2\int_0^\infty s(1+2s)^{-n/2}ds$, which is the bound.

**Ingredients.** C. Bezuidenhout and G. Grimmett, *Exponential decay for subcritical contact and percolation processes*, Ann. Probab. 19 (1991) 984–1009, prove sharpness on $\mathbb Z^d$. They bound the mean number of pivotal time intervals by local changes of the marks (Lemma 2.19). Sections 4 and 5 are related to this. We quote sharpness from J. M. Swart, *A simple proof of exponential decay of subcritical contact processes*, Probab. Theory Relat. Fields 170 (2018) 1–9, Theorem 1 in [arXiv:1603.09142](https://arxiv.org/abs/1603.09142). Swart fixes left-invariant infection rates $a$ on a countable group and varies the recovery rate $\delta$. His theorem says that the exponential growth rate of the mean number of infected sites is negative if and only if $\delta$ is larger than the critical recovery rate. A change of the time unit gives $\lambda=1/\delta$. So at the rates $\lambda a$ with recovery rate one the mean decays exponentially if and only if $\lambda<c$. See also M. Aizenman and P. Jung, *On the critical behavior at the lower phase transition of the contact process*, ALEA 3 (2007) 301–320, [arXiv:math/0603227](https://arxiv.org/abs/math/0603227). Theorems 1 and 2 do not use sharpness.

**Noncomputability.** The parallel search is that of C. Bodart and D. Osin, *Finitely presented groups with transcendental spectral radius*, Groups Geom. Dyn. (2026), [arXiv:2404.17840](https://arxiv.org/abs/2404.17840). They use Kesten's strict inequality for the spectral radius. Their Section 3 treats other parameters of groups, not the contact process. The groups come from P. S. Novikov, *On the algorithmic unsolvability of the word problem in group theory*, Trudy Mat. Inst. Steklov. 44 (1955), 143 pp., and W. W. Boone, *The word problem*, Proc. Nat. Acad. Sci. 44 (1958) 1061–1065.

**In this folder.** [STRICT-QUOTIENT.md](STRICT-QUOTIENT.md) proves the strict inequality for quotients of finitely generated groups by another argument, if the mean number of infected sites stays bounded at the threshold. It bounds the gap in terms of this mean. Theorem 1 does not need that assumption. Corollary N there, on noncomputable thresholds for free products with $\mathbb Z$, is a special case of Corollary 5.

**Numerical checks.** We compared the identities of Lemmas 1 and 3 and the inequalities of Sections 5 to 7 with exact finite Markov chains in floating point. The examples were products of short paths and cycles with $K_2$ or a triangle, the double cover of a triangle by a hexagon, and additional arrows on a directed cycle and on a path with five vertices. We also tested the local changes of Sections 5 to 7 on random configurations of marks, and (26) on small cyclic groups. These tests are not part of the proofs, and the programs are not included here.

## 11. What is not claimed

* The constants are small and not optimized. For $\mathbb Z^d$ the known bounds of Section 10 are better than (1).
* The threshold concerns global survival. Nothing is said about infinitely many returns to a site, or about the process at its threshold.
* The conditions (P) and (5) must hold uniformly in $x$. Finitely many added or removed edges do not change the threshold of a vertex-transitive graph: P. Jung, *The critical value of the contact process with added and removed edges*, Corollary 1.2 in [arXiv:math/0405045](https://arxiv.org/abs/math/0405045).
* Oriented percolation in discrete time is not treated.
* In Corollary 5 the obstruction is the word problem. The balls of these Cayley graphs are not computable. We do not give a graph with computable balls and a noncomputable threshold.
