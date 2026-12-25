# Finite survival tests with independent boxes for the contact process on $\mathbb Z^2$

Checked inside the project by a second reader. No outside review yet.

By @jbasdekis7 with Claude Code (Claude Opus 5.6) and subagents, 25 December 2026.

The ingredients are known. R. Durrett (1992) used disjoint space-time boxes that hand their output to fresh boxes, in one space dimension. The comparison through the probability of missing a set goes back at least to K. Kuulasmaa (1982), who builds on C. McDiarmid (1981). The constant $1/8$ below rests on a theorem of T. M. Liggett (1995) on oriented percolation and on the grouping of directions of P. A. Gomes, A. Pereira and R. Sanchis. That a forward set and an independent backward set meet when both live long is a standard tool above the critical point, see for example Theorem 4.5 of I. Hartarsky and R. Szabó (2022). Finite space-time conditions for survival go back to C. Bezuidenhout and G. Grimmett (1990). Statistical bounds with a rigorous error probability were first proved, according to O. Riordan and M. Walters (2007), by B. Bollobás and A. Stacey (1997) for oriented percolation, and then by P. Balister, B. Bollobás and M. Walters (2005) for undirected continuum percolation, with the largest cluster of each box as a random reference object. For the contact process and for oriented percolation we found no earlier statement of the two tests below in our search. The references are at the end.

## Setting and result

In the contact process on $\mathbb Z^2$ an infected site recovers at rate one and infects each of its four nearest neighbors at rate $\lambda>0$. We use the graphical representation. Every site carries recovery marks at the times of a Poisson process of rate one. Every ordered pair $(x,y)$ of neighbors carries arrows from $x$ to $y$ at the times of a Poisson process of rate $\lambda$. All these processes are independent. An *infection path* goes up in time, meets no recovery mark on the way, and may step along arrows. For a finite set $A\subset\mathbb Z^2$ let $\xi_t^A$ be the set of sites $y$ such that an infection path leads from $(x,0)$ to $(y,t)$ for some $x\in A$. This is the process started from $A$.

The process *survives* at rate $\lambda$ if for some finite $A$ there is positive probability that $\xi_t^A\ne\varnothing$ for all $t$. Since $\xi_t^A$ is the union of the sets $\xi_t^{\lbrace x\rbrace }$ with $x\in A$, a single starting site is then enough. The critical rate $c$ is the infimum of the rates with survival. Bezuidenhout and Grimmett proved that there is no survival at rate $c$. So
$$
 \text{survival at rate }\lambda\ \Longrightarrow\ \lambda>c. \tag{1}
$$

Let $n\ge1$ be an integer, $T>0$ and $\Lambda=\lbrace 0,1,\ldots,2n-1\rbrace ^2$. A *box* consists of all recovery marks at sites of $\Lambda$ and all arrows between two sites of $\Lambda$ during the time $(0,T]$. The paths in the two tests stay inside $\Lambda$ and use only the box.

**Hub test.** In every box choose a site $h\in\Lambda$ by any fixed rule that looks only at this box. Let $S$ be the set of $a\in\Lambda$ with a path from $(a,0)$ to $(h,T/2)$, and $R$ the set of $b\in\Lambda$ with a path from $(h,T/2)$ to $(b,T)$. Take two independent boxes, with sets $S,R$ and $S',R'$. Independently of them take two independent uniformly random symmetries $g,g'$ of the square $\Lambda$. If
$$
 \mathbb P\big(gR\cap(g'S'+(n,n))=\varnothing\big)<\tfrac18, \tag{2}
$$
then $\lambda>c$.

**Reference test.** Let $F$ be the set of sites reached at time $T$ from the full square $\Lambda$ at time $0$. Put $A=(F-(n,n))\cap\Lambda$. Run a second independent box twice, from $A$ and from $\Lambda$. If
$$
 \mathbb P\big(A=\varnothing\text{ or the two runs give different sets at time }T\big)<\tfrac18, \tag{3}
$$
then $\lambda>c$.

Each test concerns one number, the probability of an event that is decided by two bounded boxes and, in the hub test, two random symmetries. No estimate that is uniform over starting sets is needed. The two statements are Corollaries 1 and 2 for the direction $q=(1,1)$. The general versions are Theorems 1 and 2.

## 1. Boxes and independence

The *box variable* $\omega$ consists of the marks and arrows of a box and of a uniform random variable on $[0,1]$ that is independent of them. The uniform variable is for random choices. Almost surely there are finitely many marks and arrows, at different times. For $x,y\in\Lambda$ write $x\to y$ *in* $\omega$ if an infection path inside $\Lambda$ leads from $(x,0)$ to $(y,T)$. For $A\subset\Lambda$ let
$$
 \xi^A(\omega)=\lbrace y\in\Lambda:\ x\to y\text{ in }\omega\text{ for some }x\in A\rbrace .
$$
If $A\subset A'$, then $\xi^A(\omega)\subset\xi^{A'}(\omega)$.

For $k=0,1,2,\ldots$ let
$$
 V_k=\lbrace (i,j)\in\mathbb Z^2:\ i\equiv j\equiv k\pmod 2\rbrace .
$$
We treat $V_0,V_1,\ldots$ as disjoint sets, so a vertex knows its level $k$. The *square* of $v\in V_k$ is $\Lambda+nv$, and its *region* is
$$
 (\Lambda+nv)\times(kT,(k+1)T].
$$
For fixed $k$ the squares of the vertices of $V_k$ are disjoint and cover $\mathbb Z^2$, because the intervals $\lbrace ni,\ldots,ni+2n-1\rbrace$ with $i\equiv k\pmod2$ are disjoint and cover $\mathbb Z$. Regions of different levels are disjoint in time. So all regions are pairwise disjoint. Let $\omega_v$ consist of the recovery marks in the region of $v$ and the arrows between two sites of its square during its time, all moved back to $\Lambda\times(0,T]$, and of a uniform variable of its own. Arrows between different squares of one level are never used. **The variables $\omega_v$, for all vertices $v$ of all levels, are independent copies of $\omega$.**

Put $Q=\lbrace -1,1\rbrace ^2$. The *children* of $v\in V_k$ are the four vertices $v+q\in V_{k+1}$ with $q\in Q$. The squares of $v$ and $v+q$ have a quarter in common, a square of side $n$. For $B\subset\Lambda$ and $q\in Q$ put
$$
 B^{(q)}=(B-nq)\cap\Lambda. \tag{4}
$$
Regard $B$ as the subset $B+nv$ of the square of $v$. Then $B^{(q)}$ is its part in the square of the child $v+q$, in the coordinates of the child:
$$
 B^{(q)}+n(v+q)=(B+nv)\cap(\Lambda+n(v+q)). \tag{5}
$$

## 2. Comparison with site percolation

Let $\mathcal L_4$ be the lattice with vertex set $V_0\cup V_1\cup\cdots$ in which every vertex has its four children. Let $\mathcal L_2$ be the lattice with $V_k=\lbrace i\in\mathbb Z:\ i\equiv k\pmod2\rbrace$ in which $i\in V_k$ has the two children $i\pm1\in V_{k+1}$. This is the usual square lattice of oriented percolation.

In *site percolation of density $p$* every vertex is open with probability $p$, independently. An *open path* from $v\in V_k$ to level $m\ge k$ is a sequence $v=v_k,v_{k+1},\ldots,v_m$ in which every vertex is a child of the one before and $v_k,\ldots,v_{m-1}$ are open. The last vertex need not be open. We say that a lattice *survives at density $p$* if there is $\theta>0$ such that for every $m$ there is an open path from $0\in V_0$ to level $m$ with probability at least $\theta$.

**Lemma 1.** Let $0\le p\le1$, and let $\mathcal G_0\subset\mathcal G_1\subset\cdots$ be $\sigma$-fields. For every $k\ge0$ let $O_k$ be a random finite subset of $V_k$ determined by $\mathcal G_k$. Let $O_0=\lbrace 0\rbrace$ and
$$
 O_{k+1}=\bigcup_{v\in O_k}N(v),
$$
where $N(v)$ is a random set of children of $v$. Suppose that given $\mathcal G_k$ the sets $N(v)$, $v\in O_k$, are independent, and that
$$
 \mathbb P\big(w\in N(v)\mid\mathcal G_k\big)\ge p\qquad\text{for every }v\in O_k\text{ and every single child }w\text{ of }v. \tag{6}
$$
Then for every $m$ the probability of $O_m\ne\varnothing$ is at least the probability of an open path from $0$ to level $m$ in site percolation of density $p$. This holds for $\mathcal L_4$ and for $\mathcal L_2$.

Only the probability of each single child enters. The events $w\in N(v)$ for the different children $w$ of one $v$ may depend on each other in any way.

*Proof.* Fix $m$. Take site percolation of density $p$, independent of everything else. Let $Y_m=V_m$, and for $k<m$ let $Y_k$ be the set of open vertices of $V_k$ that have a child in $Y_{k+1}$. So $Y_k$ is the set of vertices of level $k$ from which an open path leads to level $m$. For finite $C\subset V_k$ put $u_k(C)=\mathbb P(C\cap Y_k=\varnothing)$. We show by downward induction on $k$ that
$$
 \mathbb P(O_m=\varnothing\mid\mathcal G_k)\le u_k(O_k). \tag{7}
$$
For $k=m$ both sides are the indicator of $O_m=\varnothing$. Suppose that (7) holds for $k+1$. Then
$$
 \mathbb P(O_m=\varnothing\mid\mathcal G_k)\le\mathbb E\big[u_{k+1}(O_{k+1})\mid\mathcal G_k\big],
$$
and the right side is the average of $\mathbb P(O_{k+1}\cap Y=\varnothing\mid\mathcal G_k)$ over $Y=Y_{k+1}$. For a fixed set $Y$
$$
 \mathbb P(O_{k+1}\cap Y=\varnothing\mid\mathcal G_k)=\prod_{v\in O_k}\mathbb P(N(v)\cap Y=\varnothing\mid\mathcal G_k)\le(1-p)^{r(Y)},
$$
where $r(Y)$ is the number of $v\in O_k$ with a child in $Y$. Indeed if $w\in Y$ is a child of $v$, then $N(v)\cap Y=\varnothing$ implies $w\notin N(v)$, and (6) applies. Now $(1-p)^{r(Y)}$ is the probability that none of these $r(Y)$ vertices is open. The states of level $k$ are independent of $Y_{k+1}$. So the average of $(1-p)^{r(Y)}$ over $Y=Y_{k+1}$ is the probability, for the given set $O_k$, that no vertex of $O_k$ lies in $Y_k$. This is $u_k(O_k)$, which proves (7) for $k$. Only the finitely many children of vertices of $O_k$ matter, so all averages are finite sums. The case $k=0$ is the claim. $\square$

**Lemma 2.** The lattice $\mathcal L_2$ survives at every density $p>3/4$. The lattice $\mathcal L_4$ survives at every density $p>1/2$.

The step from $\mathcal L_4$ to $\mathcal L_2$ in the proof is the grouping of directions used by Gomes, Pereira and Sanchis (Lemma 4.2 and Theorem 2.4(1) there). They get the same number $1/2$ for oriented site percolation on $\mathbb Z^4$.

*Proof.* The first statement is Liggett's bound: the critical density of oriented site percolation on the square lattice is at most $3/4$. Let $p>1/2$ and consider $\mathcal L_4$. Assume that $0$ is open, which has probability $p$. We construct finite sets $I_k$ of first coordinates and for every $i\in I_k$ a second coordinate $j_k(i)$, such that the vertex $(i,j_k(i))\in V_k$ is open and an open path leads from $0$ to it. Start with $I_0=\lbrace 0\rbrace$ and $j_0(0)=0$. Given $I_k$ and $j_k$, consider every $i'$ for which $i'-1$ or $i'+1$ is in $I_k$. Choose one such neighbor $i\in I_k$ of $i'$ by a fixed rule and look at the two vertices $(i',j_k(i)\pm1)$ of level $k+1$. They are children of $(i,j_k(i))$. Put $i'$ into $I_{k+1}$ if at least one of the two is open, and let $j_{k+1}(i')$ be the second coordinate of an open one. Different $i'$ look at different vertices, and level $k+1$ is independent of the earlier levels. So given the past every such $i'$ belongs to $I_{k+1}$ with probability $1-(1-p)^2$, independently of the others. Now take site percolation of density $1-(1-p)^2$ on $\mathcal L_2$ with an open starting vertex. The set of open vertices of level $k$ that are reached by open paths has the same transition probabilities as $I_k$. The density $1-(1-p)^2$ is larger than $3/4$. So by the first statement the probability of $I_m\ne\varnothing$ is bounded below uniformly in $m$. If $I_m\ne\varnothing$, then an open path of $\mathcal L_4$ leads from $0$ to level $m$. $\square$

From now on $p_\ast<1$ is a density at which $\mathcal L_4$ survives. Then $p_\ast>0$. By Lemma 2 every $p_\ast$ with $1/2<p_\ast<1$ is allowed. Leaving out the value $1$ loses nothing, because every condition below becomes weaker when $p_\ast$ decreases. We keep $p_\ast$ general, because every smaller density that is proved to survive makes the tests below stronger. Simulations put the critical density of $\mathcal L_4$ near $.3446$ (Wang et al. 2013). We do not use this.

## 3. A criterion

A *rule* assigns to every box variable $\omega$ a set $R(\omega)\subset\Lambda$, the *output*, and declares every set $A\subset\Lambda$ *accepted* or *not accepted* by $\omega$, such that

* (a) $\varnothing$ is never accepted, and if $A$ is accepted by $\omega$, then so is every larger subset of $\Lambda$,
* (b) if $A$ is accepted by $\omega$, then $R(\omega)\subset\xi^A(\omega)$.

The rule may use everything in its own box, at all times in $(0,T]$. It may not use other boxes. All choices are assumed to be measurable. Put
$$
 \varphi(A)=\mathbb P(A\text{ is not accepted by }\omega).
$$
So $\varphi(\varnothing)=1$, and $\varphi(A')\le\varphi(A)$ if $A\subset A'$.

**Proposition 3.** Suppose that for some rule and some $\eta\ge0$
$$
 \eta+\mathbb P\big(\varphi(R(\omega)^{(q)})>\eta\big)\le1-p_\ast\qquad\text{for each of the four }q\in Q. \tag{8}
$$
Then the contact process survives at rate $\lambda$, and $\lambda>c$.

Here $\varphi(R(\omega)^{(q)})$ is a random number. Take the output of one box, keep the quarter that belongs to the child $v+q$, and ask how likely it is that a fresh box does not accept it.

*Proof.* Call $A\subset\Lambda$ *good* if $\varphi(A)\le\eta$. By (8) we have $\eta\le1-p_\ast<1$, so $\varnothing$ is not good. Also by (8) the set $R(\omega)^{(q)}$ is good with probability at least $p_\ast+\eta>0$. So good sets exist, and $\Lambda$ is good by monotonicity.

Let $\xi_t$ be the contact process on $\mathbb Z^2$ started from the finite set $\Lambda$, the square of $0\in V_0$. Let $\mathcal G_k$ be generated by the variables $\omega_v$ of all levels below $k$. We construct finite sets $O_k\subset V_k$ and good sets $A_v\subset\Lambda$ for $v\in O_k$, all determined by $\mathcal G_k$, such that
$$
 A_v+nv\subset\xi_{kT}\qquad\text{for all }v\in O_k. \tag{9}
$$
Let $O_0=\lbrace 0\rbrace$ and $A_0=\Lambda$. Given $O_k$ and the sets $A_v$, let $N(v)=\varnothing$ if $A_v$ is not accepted by $\omega_v$, and otherwise
$$
 N(v)=\lbrace v+q:\ q\in Q,\ R(\omega_v)^{(q)}\text{ is good}\rbrace .
$$
Let $O_{k+1}$ be the union of the sets $N(v)$ with $v\in O_k$. For $w\in O_{k+1}$ take the first $v\in O_k$, in a fixed order, with $w\in N(v)$. Put $q=w-v$ and $A_w=R(\omega_v)^{(q)}$. This set is good. Since $A_v$ is accepted by $\omega_v$, (b) shows that every site of $R(\omega_v)+nv$ is reached at time $(k+1)T$ by an infection path that starts in $A_v+nv$ at time $kT$. So (9) for level $k$ gives $R(\omega_v)+nv\subset\xi_{(k+1)T}$. By (5) the set $A_w+nw$ is a part of $R(\omega_v)+nv$. Hence (9) holds at level $k+1$.

Given $\mathcal G_k$ the variables $\omega_v$, $v\in O_k$, are independent copies of $\omega$, and $N(v)$ depends only on $A_v$ and $\omega_v$. So the sets $N(v)$ are independent given $\mathcal G_k$. For $v\in O_k$ and $q\in Q$
$$
 \mathbb P(v+q\notin N(v)\mid\mathcal G_k)\le\varphi(A_v)+\mathbb P\big(\varphi(R(\omega)^{(q)})>\eta\big)\le1-p_\ast,
$$
because $A_v$ is good. By Lemma 1 with $p=p_\ast$ there is $\theta>0$ such that $\mathbb P(O_m\ne\varnothing)\ge\theta$ for all $m$. Good sets are not empty. So (9) gives $\mathbb P(\xi_{mT}\ne\varnothing)\ge\theta$ for all $m$. These events decrease in $m$. Hence with probability at least $\theta$ the process never dies out, and (1) gives $\lambda>c$. $\square$

**An exceptional event.** Let $E$ be an event determined by $\omega$ and $e=\mathbb P(E^c)$. Suppose that (b) is known only for $\omega\in E$. Put $\varphi_E(A)=\mathbb P(\omega\in E\text{ and }A\text{ is not accepted by }\omega)$. If for some $\eta\ge0$
$$
 e+\eta+\mathbb P\big(\varphi_E(R(\omega)^{(q)})>\eta\big)\le1-p_\ast\qquad\text{for each }q\in Q, \tag{10}
$$
then again the process survives and $\lambda>c$. To see this, change the rule and accept nothing if $\omega\notin E$. The new rule satisfies (a) and (b). Its function is $e+\varphi_E$. So (10) is (8) for the new rule, with $e+\eta$ in place of $\eta$.

## 4. One number is enough

Condition (8) involves the law of $\varphi(R(\omega)^{(q)})$, with the same $\eta$ for the four $q$. For a symmetric rule a bound for the mean is enough.

**Lemma 4.** Let $X$ be a random variable with values in $[0,1]$, let $0<a\le1$ and let $M\ge1$ be an integer. If $\mathbb E X^M\le a^{M+1}/(M+1)$, then there is $\eta\in[0,a)$ with $\eta+\mathbb P(X>\eta)\le a$.

*Proof.* Otherwise $\mathbb P(X>s)>a-s$ for all $s\in[0,a)$, and
$$
 \mathbb E X^M=\int_0^1Ms^{M-1} \mathbb P(X>s) ds>\int_0^aMs^{M-1}(a-s) ds=a^{M+1}-\frac{M}{M+1} a^{M+1}=\frac{a^{M+1}}{M+1}. \qquad\square
$$

**Symmetric rules.** Let $D$ be the group of the eight symmetries of the square $\Lambda$. An element $g\in D$ acts on sites, on sets, and on box variables, where it moves the marks and arrows and keeps the uniform variable. All rates are equal, so $g\omega$ has the law of $\omega$. Write $g_\ast$ for the linear part of $g$. It permutes $Q$. Since $g\Lambda=\Lambda$ and $g(B-nq)=gB-n g_\ast q$, definition (4) gives
$$
 g\big(B^{(q)}\big)=(gB)^{(g_\ast q)}. \tag{11}
$$
We call a rule *symmetric* if for every $g\in D$ the random sets $gR(\omega)$ and $R(\omega)$ have the same law and $\varphi(gA)=\varphi(A)$ for all $A\subset\Lambda$. In that case $\varphi(R(\omega)^{(g_\ast q)})$ has the same law as
$$
 \varphi\big((gR(\omega))^{(g_\ast q)}\big)=\varphi\big(g(R(\omega)^{(q)})\big)=\varphi\big(R(\omega)^{(q)}\big).
$$
Every element of $Q$ can be moved to every other by some $g_\ast$ with $g\in D$. So for a symmetric rule the law of $\varphi(R(\omega)^{(q)})$ is the same for the four $q$.

**Every rule can be made symmetric.** Give every box its own uniformly random $g\in D$, independent of everything else. (The uniform variable of the box can supply $g$ and a second uniform variable.) The new rule has the output $g^{-1}R(g\omega)$, and it accepts $A$ if the old rule applied to $g\omega$ accepts $gA$. In words: turn the box by $g$, apply the old rule, and turn the result back. The new rule satisfies (a). It satisfies (b), because $\xi^{gA}(g\omega)=g \xi^A(\omega)$. Since $g\omega$ is a copy of $\omega$ that is independent of $g$, the function of the new rule at $A$ is the mean of $\varphi(gA)$ over $g\in D$, and its output has the law of $g^{-1}R(\omega)$ with $g$ independent of $\omega$. Both are invariant under $D$. So the new rule is symmetric.

**Proposition 5.** Let the rule be symmetric, let $M\ge1$ be an integer, let $\omega_0,\omega_1,\ldots,\omega_M$ be independent copies of $\omega$, and let $q\in Q$. Put
$$
 f_M=\mathbb P\big(R(\omega_0)^{(q)}\text{ is accepted by none of }\omega_1,\ldots,\omega_M\big).
$$
This number does not depend on $q$. If
$$
 f_M\le\frac{(1-p_\ast)^{M+1}}{M+1}, \tag{12}
$$
then the process survives at rate $\lambda$, and $\lambda>c$. In particular
$$
 f_M<\frac1{(M+1) 2^{M+1}} \tag{13}
$$
is enough. This means $f_1<1/8$, or $f_2<1/24$, or $f_3<1/64$.

*Proof.* Let $X=\varphi(R(\omega_0)^{(q)})$. Given $\omega_0$ each of $\omega_1,\ldots,\omega_M$ does not accept $R(\omega_0)^{(q)}$ with probability $X$, independently. So $f_M=\mathbb E X^M$. The law of $X$ does not depend on $q$. By (12) and Lemma 4 with $a=1-p_\ast$ there is $\eta$ with $\eta+\mathbb P(X>\eta)\le1-p_\ast$. The same $\eta$ serves the four $q$, so (8) holds.

Now assume (13). The right side of (12) is continuous in $p_\ast$, and for $p_\ast=1/2$ it is the right side of (13). Since (13) is strict, (12) holds for some $p_\ast>1/2$. By Lemma 2 this density is allowed. $\square$

For $M=1$ and $0<f_1<1/8$ one can take $p_\ast=1-\sqrt{2f_1}>1/2$. The strict inequality in (13) is needed for the following reason. We use Liggett's theorem as a bound for a critical density. Such a bound says nothing about the density $3/4$ itself, that is, about $p_\ast=1/2$.

*Without symmetry* there are four numbers $f^{(q)}=\mathbb P(R(\omega_0)^{(q)}\text{ is not accepted by }\omega_1)$. If all four are less than $1/16$, then the process survives and $\lambda>c$. Indeed choose $p_\ast>1/2$ with $f^{(q)}\le(1-p_\ast)^2/4$ for each $q$ and put $\eta=(1-p_\ast)/2$. By Markov's inequality $\mathbb P(\varphi(R(\omega)^{(q)})>\eta)\le f^{(q)}/\eta\le\eta$, which gives (8).

*With an exceptional event.* In the situation of (10) let the law of $R(\omega)$ and the function $\varphi_E$ be invariant under $D$. Put
$$
 d_E=\mathbb P\big(\omega_1\in E\text{ and }R(\omega_0)^{(q)}\text{ is not accepted by }\omega_1\big).
$$
If
$$
 e+\sqrt{2d_E}<\tfrac12, \tag{14}
$$
then the process survives and $\lambda>c$. Indeed choose $p_\ast>1/2$ with $e+\sqrt{2d_E}<1-p_\ast$ and put $a=1-p_\ast-e$. The variable $X=\varphi_E(R(\omega_0)^{(q)})$ has mean $d_E<a^2/2$. Its law does not depend on $q$, as before. Lemma 4 with $M=1$ gives an $\eta$ that satisfies (10).

## 5. The hub test

Let $S(\omega),R(\omega)\subset\Lambda$ be two sets determined by $\omega$ such that
$$
 a\to b\text{ in }\omega\qquad\text{for all }a\in S(\omega)\text{ and all }b\in R(\omega). \tag{15}
$$
We call such a pair a *biclique rule*. The sets may be empty. The main example is a *hub rule*. Choose a site $h=h(\omega)\in\Lambda$, or no site, in any way that depends only on $\omega$. Let
$$
 \begin{aligned}
 S(\omega)&=\lbrace a\in\Lambda:\text{ an infection path inside }\Lambda\text{ leads from }(a,0)\text{ to }(h,T/2)\rbrace ,\\
 R(\omega)&=\lbrace b\in\Lambda:\text{ an infection path inside }\Lambda\text{ leads from }(h,T/2)\text{ to }(b,T)\rbrace .
 \end{aligned}
$$
If no site is chosen, both sets are empty. A path from $a$ to the hub and a path from the hub to $b$ combine to a path from $a$ to $b$, so (15) holds. For example $h$ can be a site for which the product of the sizes of $S$ and $R$ is largest, with ties broken by a fixed order of $\Lambda$.

Let $\omega'$ be an independent copy of $\omega$ and put
$$
 x_q(\omega)=\mathbb P\big(R(\omega)\cap(S(\omega')+nq)=\varnothing\ \big|\ \omega\big),\qquad q\in Q.
$$
Think of $\omega$ as the box of a vertex $v$ and of $\omega'$ as the box of its child $v+q$. Then $S(\omega')+nq$ is the set $S$ of the child in the coordinates of $v$. If the two sets meet, then the hub of $v$ infects the hub of the child.

**Theorem 1 (hub test).** Suppose that for some biclique rule and some $\eta\ge0$
$$
 \eta+\mathbb P\big(x_q(\omega)>\eta\big)\le1-p_\ast\qquad\text{for each of the four }q\in Q. \tag{16}
$$
Then the contact process survives at rate $\lambda$, and $\lambda>c$. In particular it is enough that for some $\eta\ge0$ the four left sides are less than $1/2$.

*Proof.* Let $A$ be accepted by $\omega$ if $A\cap S(\omega)\ne\varnothing$. Then (a) is clear, and (b) follows from (15). By (4), $R(\omega)^{(q)}\cap S(\omega')=\varnothing$ if and only if $R(\omega)\cap(S(\omega')+nq)=\varnothing$. So $\varphi(R(\omega)^{(q)})=x_q(\omega)$, and (16) is (8). If the four left sides are less than $1/2$, then they are at most $1-p_\ast$ for some $p_\ast>1/2$, and Lemma 2 allows this $p_\ast$. $\square$

**Corollary 1.** Let $(S,R)$ be a biclique rule, let $\omega,\omega'$ be independent copies of the box variable, and let $g,g'$ be independent uniformly random elements of $D$, independent of $\omega,\omega'$. The number
$$
 f=\mathbb P\big(gR(\omega)\cap(g'S(\omega')+nq)=\varnothing\big) \tag{17}
$$
does not depend on $q$. If $f\le(1-p_\ast)^2/2$, and in particular if $f<1/8$, then $\lambda>c$.

*Proof.* Make the rule in the proof of Theorem 1 symmetric as in Section 4. The old rule applied to $g\omega$ accepts $gA$ if and only if $A$ meets $\tilde S=g^{-1}S(g\omega)$. So the new rule belongs to the biclique rule $\tilde S$, $\tilde R=g^{-1}R(g\omega)$, with the same $g$ for both sets of one box and independent $g$ for different boxes. The inverse $g^{-1}$ is also uniform, and $g\omega$ is a copy of $\omega$ that is independent of $g$. So the pair $(\tilde S,\tilde R)$ has the law of $(gS(\omega),gR(\omega))$. Hence $f$ is the number $f_1$ of Proposition 5. $\square$

In practice one applies the rule to the box as it is and then turns the sets by an independent random symmetry. In general $f$ is not the mean of the four numbers $\mathbb E x_q(\omega)$ of the original rule, because the two boxes are turned independently. It is the mean of the failure probability over all pairs $(g,g')$. If the laws of $S(\omega)$ and of $R(\omega)$ are both invariant under $D$, then no turning is needed, and $f=\mathbb E x_q(\omega)$ for every $q$.

Theorem 1 can apply when $f\ge1/8$, because (16) uses the whole law of $x_q(\omega)$. For example it is enough that $x_q(\omega)\le.2$ with probability greater than $.7$ for each $q$. This is the case $\eta=.2$.

## 6. The reference test

Let $R(\omega)\subset\Lambda$ be any set determined by $\omega$, the *reference set*. We say that $A\subset\Lambda$ *fails in* $\omega$ if $A=\varnothing$ or $R(\omega)\not\subset\xi^A(\omega)$. Put $\varphi(A)=\mathbb P(A\text{ fails in }\omega)$.

**Theorem 2 (reference test).** Suppose that for some $\eta\ge0$
$$
 \eta+\mathbb P\big(\varphi(R(\omega)^{(q)})>\eta\big)\le1-p_\ast\qquad\text{for each of the four }q\in Q. \tag{18}
$$
Then the contact process survives at rate $\lambda$, and $\lambda>c$.

*Proof.* Let $A$ be accepted by $\omega$ if it does not fail in $\omega$. Then (a) and (b) hold by definition, and (18) is (8). $\square$

So the next box starts from the reference set of the box before, restricted to a quarter. The starting set is typical and not the worst one.

**Corollary 2.** Let $F(\omega)=\xi^\Lambda(\omega)$ be the set reached from the full square. Let $\omega_0,\omega_1$ be independent copies of $\omega$, let $q\in Q$ and $A=F(\omega_0)^{(q)}$. The number
$$
 \delta=\mathbb P\big(A=\varnothing\text{ or }\xi^A(\omega_1)\ne F(\omega_1)\big) \tag{19}
$$
does not depend on $q$. If $\delta\le(1-p_\ast)^2/2$, and in particular if $\delta<1/8$, then $\lambda>c$.

*Proof.* Take $R=F$. Always $\xi^A(\omega)\subset F(\omega)$. So $A$ fails in $\omega$ if and only if $A=\varnothing$ or $\xi^A(\omega)\ne F(\omega)$. For $g\in D$ we have $F(g\omega)=gF(\omega)$ and $\xi^{gA}(g\omega)=g \xi^A(\omega)$. Since $g\omega$ has the law of $\omega$, the rule is symmetric. So $\delta$ is the number $f_1$ of Proposition 5. $\square$

With $M$ fresh boxes one uses the probability that the same set $A$ fails in each of $\omega_1,\ldots,\omega_M$. The bounds are $1/8$, $1/24$, $1/64$ for $M=1,2,3$. If $\varphi(A)$ were always the same number, then (13) would allow every value below $1/8$, $1/\sqrt{24}\approx.204$ and $1/4$, respectively.

The hub test with $M$ fresh boxes has the same bounds. There $f_M$ is the probability that $gR(\omega_0)$ is disjoint from $g_iS(\omega_i)+nq$ for every $i=1,\ldots,M$, where $g,g_1,\ldots,g_M$ are independent uniformly random elements of $D$, independent of the boxes. This is the number $f_M$ of Proposition 5 for the symmetric rule in the proof of Corollary 1.

**With an extra event.** Let $E$ be an event determined by $\omega$ that is invariant under $D$, and let $e=\mathbb P(E^c)$. Let $\delta_E$ be the probability that $\omega_1\in E$ and that $A=F(\omega_0)^{(q)}$ fails in $\omega_1$. By (14), $e+\sqrt{2\delta_E}<1/2$ implies $\lambda>c$. The same works for other rules, and (b) is needed only on $E$. Here is an example.

*Coupling and crossing.* Let $0<\sigma\le T$. Let $S(\omega)$ be the set of $x\in\Lambda$ such that an infection path inside $\Lambda$ leads from $(x,0)$ to $\Lambda\times\lbrace \sigma\rbrace$. Let $R(\omega)$ be the set of $y\in\Lambda$ such that an infection path inside $\Lambda$ leads from $\Lambda\times\lbrace T-\sigma\rbrace$ to $(y,T)$. Let $E$ be the event that $x\to y$ in $\omega$ for all $x\in S(\omega)$ and all $y\in R(\omega)$. Put
$$
 e=\mathbb P(E^c),\qquad d=\mathbb P\big(R(\omega_0)\cap(S(\omega_1)+nq)=\varnothing\big).
$$
Here $q\in Q$ is one fixed direction. The sets $S$ and $R$ and the event $E$ move with the box under $D$, so $d$ does not depend on $q$. If $e+\sqrt{2d}<1/2$, then $\lambda>c$. To see this let $A$ be accepted by $\omega$ if $A\cap S(\omega)\ne\varnothing$. Then (a) holds, and (b) holds on $E$. By the same symmetry the law of $R(\omega)$ and the function $\varphi_E$ are invariant under $D$. Finally $d_E\le d$, and (14) applies.

## 7. Strips and cylinders

Let $G$ be the strip $\mathbb Z\times\lbrace 0,\ldots,\ell-1\rbrace$ with $\ell\ge1$, or the cylinder $\mathbb Z\times(\mathbb Z/\ell)$ with $\ell\ge3$, with nearest-neighbor edges. The infection rate is $\lambda$ along every edge in both directions. Make the following replacements in Sections 1 to 6. On the cylinder, paths inside $\Lambda$ may also use the edges between the rows $\ell-1$ and $0$.

| Plane | Strip or cylinder |
|---|---|
| $\Lambda=\lbrace 0,\ldots,2n-1\rbrace ^2$ | $\Lambda=\lbrace 0,\ldots,2n-1\rbrace \times\lbrace 0,\ldots,\ell-1\rbrace$ |
| $V_k$ with $i\equiv j\equiv k\pmod2$ | $V_k=\lbrace i\in\mathbb Z:\ i\equiv k\pmod2\rbrace$ |
| square $\Lambda+nv$ | piece $\Lambda+(ni,0)$ |
| $Q=\lbrace -1,1\rbrace ^2$, four children | $Q=\lbrace -1,1\rbrace$, two children $i\pm1$ |
| shift $nq$, $B^{(q)}=(B-nq)\cap\Lambda$ | shift $(nq,0)$, $B^{(q)}=(B-(nq,0))\cap\Lambda$ |
| $\mathcal L_4$, every $p_\ast$ with $1/2<p_\ast<1$ | $\mathcal L_2$, every $p_\ast$ with $3/4<p_\ast<1$ |
| $D$ has eight elements | $D$ consists of the identity and $(x,y)\mapsto(2n-1-x,y)$ |
| (13): $f_M<1/((M+1)2^{M+1})$ | $f_M<1/((M+1)4^{M+1})$ |
| $1/8$, $1/24$, $1/64$ for $M=1,2,3$ | $1/32$, $1/192$, $1/1024$ |
| $1/8$, $1/\sqrt{24}$, $1/4$ if $\varphi(A)$ is constant (Section 6) | $1/32$, $1/\sqrt{192}\approx.072$, $1024^{-1/3}\approx.099$ |
| without symmetry: four numbers less than $1/16$ | two numbers less than $1/64$ |
| (14) and the two conditions with $1/2$ at the end of Section 6 | the same with $1/4$ |
| Theorem 1: four left sides less than $1/2$ | two left sides less than $1/4$ |
| $x_q\le.2$ with probability greater than $.7$ (Section 5) | $x_q\le.1$ with probability greater than $.85$ |
| $f<1/8$ and $\delta<1/8$ | $f<1/32$ and $\delta<1/32$ |

The conditions that contain $p_\ast$ keep their form. The numbers on the right come from the same proofs, with $p_\ast$ slightly above $3/4$ in place of $1/2$.

**Theorem 3.** With these replacements, each of the conditions of Sections 3 to 6 implies that the contact process survives on $G$ at rate $\lambda$, and that $\lambda>c$. Here $c$ is still the critical rate of $\mathbb Z^2$.

*Proof.* The proofs in Sections 1 to 6 give survival on $G$ from a finite set. It remains to show that survival on $G$ at rate $\lambda$ implies survival on $\mathbb Z^2$ at rate $\lambda$. Then (1) applies.

The strip is a part of $\mathbb Z^2$, and infection paths inside it are infection paths in $\mathbb Z^2$.

For the cylinder let $\pi:\mathbb Z^2\to G$ reduce the second coordinate modulo $\ell$. Since $\ell\ge3$, the map $\pi$ takes the four neighbors of a site $x$ one-to-one onto the four neighbors of $\pi(x)$. Take a finite set $\xi_0\subset\mathbb Z^2$ on which $\pi$ is one-to-one, and let $\xi_t$ be the process on $\mathbb Z^2$ started from it. Define sets $\zeta_t$ from the same marks as follows. Let $\zeta_0=\xi_0$. A recovery mark at a site of $\zeta_t$ removes this site. At an arrow from $x\in\zeta_t$ to $y$ the site $y$ is added, unless $\zeta_t$ already contains a site $z$ with $\pi(z)=\pi(y)$. All other marks and arrows have no effect on $\zeta_t$. Then $\zeta_t\subset\xi_t$ for all $t$, and $\pi$ stays one-to-one on $\zeta_t$. In $\pi(\zeta_t)$ every site is removed at rate one. A site $u\notin\pi(\zeta_t)$ is added at rate $\lambda$ times the number of its neighbors in $\pi(\zeta_t)$, because every $x\in\zeta_t$ for which $\pi(x)$ is a neighbor of $u$ has exactly one neighbor $y$ with $\pi(y)=u$. So $\pi(\zeta_t)$ is the contact process on $G$ started from $\pi(\xi_0)$. Every finite subset of $G$ is of the form $\pi(\xi_0)$. Hence if the process on $G$ survives from some finite set, then so does the process on $\mathbb Z^2$. $\square$

## 8. Use in a simulation

We describe the use of Corollaries 1 and 2 with the bound $1/8$.

**Before the run** fix $\lambda,n,T$, the rule, the direction $q$, the number $N$ of trials, the largest allowed number $J$ of failures, the random number generator and its seeds. Runs that were made to find these values are not counted. This follows the method of Bollobás and Stacey (1997) and of Balister, Bollobás and Walters (2005), as described by Riordan and Walters (2007), who also name their generator and its seeds.

**One trial** takes two new boxes, for (17) also two new random symmetries, and decides one event for the fixed direction $q$. No box is used in two trials. So the number of failures in $N$ trials is binomial with parameters $N$ and $f$, or $N$ and $\delta$.

**The test is passed** if there are at most $J$ failures. If $\lambda\le c$, then $f\ge1/8$ and $\delta\ge1/8$ by the corollaries. The probability of at most $J$ failures is a decreasing function of the failure probability. So if $\lambda\le c$, the test is passed with probability at most
$$
 \alpha=\sum_{j=0}^{J}\binom Nj\Big(\frac18\Big)^j\Big(\frac78\Big)^{N-j}. \tag{20}
$$
This is a rational number and can be computed exactly. For example $N=160$, $J=0$ gives $\alpha<5.3\cdot10^{-10}$, and $N=400$, $J=14$ gives $\alpha<3.1\cdot10^{-10}$. If several such tests are made, their numbers $\alpha$ have to be added.

**Exact sampling.** Let $W=4n^2+8n(2n-1)\lambda$. The number of marks and arrows in a box is Poisson with mean $WT$. List them in the order of time. Given their number, the entries of the list are independent. Each is a recovery mark at a uniformly random site of $\Lambda$ with probability $4n^2/W$, and otherwise an arrow along a uniformly random one of the $8n(2n-1)$ ordered pairs of neighbors in $\Lambda$. The sets in Corollary 2 depend only on this finite list, and the times are not needed. For a hub rule sample the two halves of the box separately, with mean $WT/2$ each. The set $S$ is found by following the first half backwards from the hub. This is enough if the rule for $h$ uses only the two ordered lists. If it uses the times, sample them as well. Given their number they are independent and uniform in their half, put in order, and independent of the entries of the list. If the rule uses the uniform variable of the box, sample that too. If rounding changes the law of the samples, a bound for the total variation distance has to be added to $\alpha$.

**What this shows.** A passed test means that $\lambda>c$ or that an event of probability at most $\alpha$ has happened. This assumes independent uniform random numbers and a correct program. It is not a proof of $\lambda>c$. A proof through Corollary 1 or 2 needs a rigorous upper bound for $f$ or $\delta$ below $1/8$. A failed test says nothing about $\lambda$.

**Room in $\lambda$.** Let the rule be a fixed function of the box variable that does not depend on $\lambda$. For $0<\lambda'<\lambda$ delete every arrow independently with probability $1-\lambda'/\lambda$. This turns boxes at rate $\lambda$ into boxes at rate $\lambda'$. The mean number of deleted arrows in two boxes is $16n(2n-1)T(\lambda-\lambda')$, so $f$ and $\delta$ change by at most this amount. Hence
$$
 f(\lambda)<\tfrac18\quad\Longrightarrow\quad c\le\lambda-\frac{1/8-f(\lambda)}{16n(2n-1)T}, \tag{21}
$$
and the same holds for $\delta$. Indeed let $\kappa$ be the fraction in (21). By Corollary 1, or Corollary 2 for $\delta$, the process survives at every rate $\lambda'\in(0,\lambda)$ with $\lambda-\lambda'<\kappa$. For $\lambda'\le1/4$ it dies out by comparison with a branching process, because a site infects others at total rate at most $4\lambda'\le1$ and recovers at rate one. So $\kappa<\lambda$, and (21) follows. This gives $\lambda>c$ again, without the theorem that there is no survival at rate $c$.

For comparison, the four finite tests in Section 2 of [Computing the contact threshold on periodic graphs](networks/PERIODIC.md) find every $\lambda>c$. But there each of four probabilities has to exceed $1-2^{-2000000}/10$, and sampling cannot show this. The tests here need a success probability above $7/8$.

## 9. What is not claimed

* No numerical bound for $c$ and no simulation result is given here.
* We do not show here that every $\lambda>c$ passes one of the tests for some box. The companion file [SURVIVAL-TESTS-COMPLETE.md](SURVIVAL-TESTS-COMPLETE.md) treats this question, with a theorem of T. S. Mountford (1999) as input. The tests never show $\lambda\le c$.
* We do not claim that $\mathcal L_4$ survives at any density $p\le1/2$, or $\mathcal L_2$ at any density $p\le3/4$.
* The constants are what this proof gives. We do not claim that they are best possible.
* The ingredients are not new, and this is not a claim of priority. A search cannot prove that no earlier statement exists.

## References

* C. Bezuidenhout and G. Grimmett, *The critical contact process dies out*, Ann. Probab. 18 (1990), 1462–1482, [doi:10.1214/aop/1176990627](https://doi.org/10.1214/aop/1176990627). Used for (1).
* R. Durrett, *Stochastic growth models: bounds on critical values*, J. Appl. Probab. 29 (1992), 11–20, [doi:10.2307/3214787](https://doi.org/10.2307/3214787). In Lemma 1 there each box starts from one site, the worst starting site counts, and both children are required at once. The condition for the one-dimensional contact process is a probability of at least $.819$, display (4) there.
* T. M. Liggett, *Survival of discrete time growth models, with applications to oriented percolation*, Ann. Appl. Probab. 5 (1995), 613–636, [doi:10.1214/aoap/1177004698](https://doi.org/10.1214/aoap/1177004698). Used for Lemma 2. We have read only the abstract, which states the bound $3/4$. The next paper quotes the bound in the same form.
* P. A. Gomes, A. Pereira and R. Sanchis, *Upper bounds for critical probabilities in Bernoulli Percolation models*, accepted by J. Appl. Probab., [arXiv:2106.10388](https://arxiv.org/abs/2106.10388). Lemma 4.2 there groups the directions. It is stated for undirected site percolation and used in the oriented case for Theorem 2.4(1), which bounds the critical density on $\mathbb Z^d$ by $1-(1/4)^{2/d}$ for even $d$.
* K. Kuulasmaa, *The spatial general epidemic and locally dependent random graphs*, J. Appl. Probab. 19 (1982), 745–758. We know this paper only through later ones. B. Jahnel, J. Köppl and P. Siliņš, *Comparison inequalities for discrete- and continuous-time infection processes*, [arXiv:2609.09892](https://arxiv.org/abs/2609.09892), state such a comparison as their Theorem 2.1 and refer to Theorem 2.1 of Kuulasmaa for a more general one. According to them it is based on results of C. McDiarmid, *General percolation and random graphs*, Adv. Appl. Probab. 13 (1981), 40–60, which we have not read. The proof of Lemma 1 above does not use these papers.
* I. Hartarsky and R. Szabó, *Generalised oriented site percolation*, Markov Process. Related Fields 28 (2022), no. 2, [arXiv:2103.15621](https://arxiv.org/abs/2103.15621). By Theorem 4.5 there an independent forward and backward process that both live for a time $t$, with the backward start shifted by a drift that depends on the parameter and otherwise not too far away, miss each other with exponentially small probability. The constants are not explicit. The theorem is not used here.
* B. Bollobás and A. Stacey, *Approximate upper bounds for the critical probability of oriented percolation in two dimensions based on rapidly mixing Markov chains*, J. Appl. Probab. 34 (1997), 859–867, and P. Balister, B. Bollobás and M. Walters, *Continuum percolation with steps in the square or the disc*, Random Structures Algorithms 26 (2005), 392–403. We know both through O. Riordan and M. Walters, *Rigorous confidence intervals for critical probabilities*, Phys. Rev. E 76 (2007), 011110, [arXiv:math/0702232](https://arxiv.org/abs/math/0702232), who describe the method and use it for eleven planar lattices.
* J. Wang, Z. Zhou, Q. Liu, T. M. Garoni and Y. Deng, *High-precision Monte Carlo study of directed percolation in (d+1) dimensions*, Phys. Rev. E 88 (2013), 042102, [arXiv:1201.3006](https://arxiv.org/abs/1201.3006). Cited only for the value $.3446$, which is not used.
