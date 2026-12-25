# Surviving infections merge: coalescence on finite graphs, local survival from one long-lived finite set, and a two-arm bound uniform in the rate

Checked inside the project by a second reader. No outside review yet.

By @jbasdekis7 with Claude Code (Claude Opus 5.6) and subagents, 25 December 2026.

The model for Theorems 1 and 7 is the argument of M. Aizenman, H. Kesten and C. M. Newman (1987) for undirected percolation, simplified by A. Gandolfi, G. Grimmett and L. Russo (1988) and quantified by R. Cerf (2015). There two large disjoint clusters that touch at many places produce a fluctuation that is too large. Their proofs use the partition of space into clusters, which a process with a time direction does not have. Here it is replaced by revealing the backward cluster of a target.

On $\mathbb Z^d$ the merging of long infections is known. For the contact process at a fixed rate above the critical one it even holds with exponentially small error, with constants that depend on the rate: R. Durrett and D. Griffeath (1982) for large rates, extended to all supercritical rates by means of the work of C. Bezuidenhout and G. Grimmett (1990), see Proposition 5 of O. Garet and R. Marchand (2012). For directed percolation above its critical point G. Grimmett and P. Hiemer (2001) prove that any two vertices on infinite open paths reach a common vertex that is itself connected to infinity. For the contact process on $\mathbb Z^d$ with fixed finite starting and target sets, the probability that two long infections, one forwards and one backwards, both live and are not joined tends to $0$ by the complete convergence theorem, which C. Bezuidenhout and G. Grimmett (1990) obtain in every dimension and at every rate. Finite conditions for survival, as in Section 5, also go back to that paper. The statements here have explicit constants, do not assume that the rate is above the critical one, and Sections 2 to 4 hold on every finite graph.

The other tools are standard: the inequalities of Hoeffding, Azuma and Freedman, the coloring method of S. Janson (2004), Harris' inequality, and the comparison with oriented percolation in the style of R. Durrett (1984, 1992) with the density bound of T. M. Liggett (1995). Exponential limit laws for lifetimes above the critical rate are due to M. Cassandro, A. Galves, E. Olivieri and M. E. Vares (1984, large rates) and R. H. Schonmann (1985) on intervals of $\mathbb Z$, and to T. S. Mountford (1993) in boxes of $\mathbb Z^d$ with $d\ge2$. On general graphs above the critical rate of the line they are due to T. Mountford, J.-C. Mourrat, D. Valesin and Q. Yao (2016) and B. Schapira and D. Valesin (2017). In our search we found no earlier quantitative bound of the type of Theorems 1 and 7 for a process with a time direction that is uniform in the rate.

## 1. Setting

$\Lambda$ is a nonempty finite set. Every $x\in\Lambda$ has recovery marks at rate $\delta_x\ge0$, and every ordered pair of distinct sites has arrows $x\to y$ at rate $\lambda_{xy}\ge0$. All these Poisson processes are independent. An *infection path* goes up in time, meets no recovery mark, and may step along arrows. Write $(x,s)\to(y,t)$ if there is an infection path in $\Lambda$ from $(x,s)$ to $(y,t)$. For $A\subset\Lambda$ let $\xi^A_t=\lbrace y:(x,0)\to(y,t)\text{ for some }x\in A\rbrace$ and $\xi^x_t=\xi^{\lbrace x\rbrace}_t$. Then $\xi^{A\cup A'}_t=\xi^A_t\cup\xi^{A'}_t$. If $\xi^A$ and $\xi^{A'}$ agree at one time, they agree at all later times. A set is *joined* to another one if there is a path from some point of the first to some point of the second.

The *contact process with rate $\lambda$ on a graph* has $\delta_x=1$, $\lambda_{xy}=\lambda$ along every edge in both directions, and no other arrows. On an infinite connected graph $G$ of bounded degree it *survives globally* if $\xi^x_t\ne\varnothing$ for all $t$ with positive probability. It *survives locally* if for some finite $A$ and some vertex $o$ the event that $o\in\xi^A_t$ at arbitrarily large times $t$ has positive probability. Then the same holds for every nonempty finite starting set, since from any vertex all of $A$ is infected at time $1$ with positive probability. Let $\lambda_c(G)$ and $\lambda_{loc}(G)$ be the infima of the rates with global and with local survival. So $\lambda_c\le\lambda_{loc}$. On regular trees of degree at least three the two rates differ (R. Pemantle, T. M. Liggett, A. Stacey, see Stacey 1996).

Put $q_1=q_1(\lambda)=e^{-1}(1-e^{-\lambda})$.

**Fact 0.** *In the contact process with rate $\lambda$ on a graph, if $x,y$ are at distance at most $w$ inside a finite set $U$ of vertices, $w\ge1$ an integer, then $(x,0)$ is joined to $(y,w)$ inside $U$ with probability at least $q_1^{w}$.*

*Proof.* Follow a path of length at most $w$ in $U$, one arrow per unit of time. In a unit of time the first arrow $x\to y$ comes at time $t$, with no recovery at $x$ before it and none at $y$ after it, with probability $\int_0^1\lambda e^{-\lambda t}e^{-t}e^{-(1-t)}dt=q_1$. In the units that are left over stay at the site, with probability $e^{-1}\ge q_1$ each. $\square$

## 2. Two infections that cross a long slab are joined

Let $Q_1,Q_2\subset\Lambda$ be nonempty, $w>0$, $j\ge1$ an integer, $T=jw$, and
$$
 q=\min_{x\in Q_1,\ y\in Q_2}\mathbb P\big((x,0)\to(y,w)\big),\qquad
 \gamma=\frac1{|Q_2|^2}\max\Big(\frac{q^2}2,\ \frac{3q}{28}\Big).
$$

**Theorem 1.** (a) *The probability that there are $a\in Q_1$ and $b\in Q_2$ such that*

* $\xi^a$ *meets* $Q_1$ *at each of the times* $0,w,\ldots,(j-1)w$,
* *the set of sites joined to $(b,T)$ meets $Q_2$ at each of the times* $w,2w,\ldots,jw$,
* $(a,0)\not\to(b,T)$,

*is at most $|Q_2|2^{|Q_1|}e^{-\gamma j}$.*

(b) *Let $K\subset\Lambda$ be one fixed set. The probability that $\xi^K$ meets $Q_1$ at each of the times $0,w,\ldots,(j-1)w$ and that some $b\in Q_2$ satisfies the second condition while $b\notin\xi^K_T$ is at most $2|Q_2|e^{-\gamma j}$.*

No relation to a critical value and no symmetry of the rates is assumed. If $q=0$ the statements are trivial, so let $q>0$.

*Proof.* Fix $b\in Q_2$. Put $s_i=iw$. Let $D_s=\lbrace y:(y,s)\to(b,T)\rbrace$ for $0\le s\le T$, so $D_T=\lbrace b\rbrace$. In (a) let $A_0=Q_1\setminus D_0$. In (b) let $A_0=K$ if $K\cap D_0=\varnothing$ and $A_0=\varnothing$ otherwise. Let $C_s=\xi^{A_0}_s$. Then
$$
 C_s\cap D_s=\varnothing\qquad(0\le s\le T), \tag{1}
$$
since otherwise a site of $A_0$ would be joined to $(b,T)$. Let $F_b$ be the event that the condition of the theorem holds for this $b$, in (a) with some $a\in Q_1$. On $F_b$ we have $a\in A_0$, respectively $A_0=K$. So on $F_b$
$$
 C_{s_{i-1}}\cap Q_1\ne\varnothing,\qquad D_{s_i}\cap Q_2\ne\varnothing\qquad(1\le i\le j). \tag{2}
$$
Let $\mathcal G_i$ be generated by all marks up to time $s_i$.

*First form, $\gamma=q^2/(2|Q_2|^2)$.* For $C\subset\Lambda$ put $f(C)=|C\cap Q_2|/|Q_2|$ and $m(C)=\mathbb Ef(\xi^C_w)$. Let
$$
 Y_i=m(C_{s_{i-1}})-f(C_{s_i}),\qquad t=\frac{jq}{2|Q_2|}.
$$

*Step 1, an upper bound that does not look at $D$.* For a deterministic starting set $A$ the variables $Y_i^A=m(\xi^A_{s_{i-1}})-f(\xi^A_{s_i})$ are martingale differences for $(\mathcal G_i)$, and given $\mathcal G_{i-1}$ each lies in an interval of length one. By the Hoeffding–Azuma inequality $\mathbb P(\sum_iY_i^A\ge t)\le e^{-2t^2/j}$. For $A=\varnothing$ the sum is $0<t$. The random set $A_0$ is empty or one of $M$ deterministic nonempty sets, with $M=2^{|Q_1|}-1$ in (a) and $M=1$ in (b) (there we may assume $K\ne\varnothing$). Hence
$$
 \mathbb P\Big(\sum_iY_i\ge t\Big)\le Me^{-2t^2/j}. \tag{3}
$$

*Step 2, a lower bound given $D$.* Explore $D_s$ downwards from time $T$. The set changes only at recovery marks of sites in it and at arrows whose target is in it. Say that a recovery mark at $(y,s)$, or an arrow $x\to y$ at time $s$, *touches* $D$ if $y\in D_{s+}$. Let $\mathcal D$ be generated by $(D_s)_{0\le s\le T}$ and all marks that touch $D$. Given $\mathcal D$ the marks that do not touch $D$ are still independent Poisson processes with the original rates, outside $D$, because the exploration never looks at them.

Condition on $\mathcal D\vee\mathcal G_{i-1}$. Then $A_0$, $C_{s_{i-1}}$ and $D_{s_i}$ are known, and the marks in $(s_{i-1},s_i]$ that do not touch $D$ are fresh. Replace the marks in $(s_{i-1},s_i]$ that touch $D$ by new independent ones. The result $\tilde\omega$ has the original law. By (1) a path that starts in $C_{s_{i-1}}$ at time $s_{i-1}$ stays outside $D$. So it uses no arrow that touches $D$, and at all its points the recovery marks of $\tilde\omega$ are the true ones. It is therefore a path of $\tilde\omega$ too. Let $\tilde\xi$ be the set reached at time $s_i$ from $C_{s_{i-1}}$ in $\tilde\omega$. Then
$$
 C_{s_i}\subset\tilde\xi\setminus D_{s_i}. \tag{4}
$$
If $C_{s_{i-1}}$ meets $Q_1$, each $y\in Q_2$ is in $\tilde\xi$ with conditional probability at least $q$. So
$$
 \mathbb E[Y_i\mid\mathcal D\vee\mathcal G_{i-1}]\ \ge\ e_i:=\frac q{|Q_2|}\mathbf 1\lbrace C_{s_{i-1}}\cap Q_1\ne\varnothing,\ D_{s_i}\cap Q_2\ne\varnothing\rbrace\ \ge0. \tag{5}
$$

*Step 3.* Given $\mathcal D$ the variables $X_i=Y_i-\mathbb E[Y_i\mid\mathcal D\vee\mathcal G_{i-1}]$ are martingale differences, each in an interval of length one given the past. So $\mathbb P(\sum_iX_i\le-t)\le e^{-2t^2/j}$. On $F_b$ we have $\sum_ie_i=jq/|Q_2|=2t$ by (2). So on $F_b$ either $\sum_iY_i\ge t$ or $\sum_iX_i\le-t$. This gives $\mathbb P(F_b)\le(M+1)e^{-2t^2/j}$ and $2t^2/j=jq^2/(2|Q_2|^2)$. Sum over $b\in Q_2$.

*Second form, $\gamma=3q/(28|Q_2|^2)$.* We use Freedman's inequality in the following form. Let $Z_1,\ldots,Z_j$ be martingale differences with $Z_i\le1$ and conditional second moments at most $v_i$, and $v=\sum v_i$ a constant. Then $\mathbb P(\sum Z_i\ge t)\le\exp(-t^2/(2(v+t/3)))$. Indeed for $0<u<3$ the function $(e^{uz}-1-uz)/z^2$ increases in $z$, so $\mathbb E[e^{uZ_i}\mid\text{past}]\le\exp(v_i(e^u-1-u))$, and $e^u-1-u\le u^2/(2(1-u/3))$. Take $u=t/(v+t/3)$.

For $C$ with $C\cap Q_1\ne\varnothing$ and $y\in Q_2$ let $a_y(C)=\mathbb P(y\in\xi^C_w)\ge q$. Put
$$
 \varphi_i=\frac q{|Q_2|}\sum_{y\in Q_2\cap C_{s_i}}\frac1{a_y(C_{s_{i-1}})}\in[0,1]
 \quad\text{if }C_{s_{i-1}}\cap Q_1\ne\varnothing,
$$
and $\varphi_i=0$ otherwise. Now let $Y_i=q\mathbf 1\lbrace C_{s_{i-1}}\cap Q_1\ne\varnothing\rbrace-\varphi_i\le1$, and define $Y_i^A$ in the same way from $\xi^A$. For deterministic $A$ these are martingale differences for $(\mathcal G_i)$. By the Cauchy–Schwarz inequality their conditional variance is at most
$$
 \mathbb E[\varphi_i^2\mid\mathcal G_{i-1}]\le\frac{q^2}{|Q_2|^2}|Q_2|\sum_{y\in Q_2}\frac{a_y}{a_y^2}\le q .
$$
With $v=jq$ and the same $t=jq/(2|Q_2|)$ the exponent is
$$
 \frac{t^2}{2(v+t/3)}=\frac{jq}{8|Q_2|^2(1+\frac1{6|Q_2|})}\ge\frac{3jq}{28|Q_2|^2}. \tag{6}
$$
This replaces (3). Given $\mathcal D$, (4) gives $\mathbb E[Y_i\mid\mathcal D\vee\mathcal G_{i-1}]\ge q|D_{s_i}\cap Q_2|/|Q_2|\ge e_i$ if $C_{s_{i-1}}$ meets $Q_1$, and both sides are $0$ otherwise. The conditional second moment of $\varphi_i$ is still at most $q$, because $\varphi_i$ is increasing in $C_{s_i}\subset\tilde\xi$. The variables $-X_i=\varphi_i-\mathbb E[\varphi_i\mid\mathcal D\vee\mathcal G_{i-1}]\le1$ satisfy the hypotheses of Freedman's inequality, and (6) bounds the lower tail. The rest is as in Step 3. $\square$

*Remark.* The rates may depend on time. Then $q$ has to be a lower bound for each of the $j$ windows.

## 3. Coupling time and memory loss on every finite graph

Let $|\Lambda|=N$, $w>0$, and suppose
$$
 q=\min_{x,y\in\Lambda}\mathbb P\big((x,0)\to(y,w)\big)>0,\qquad \gamma=N^{-2}\max(q^2/2,\ 3q/28).
$$

**Corollary 2.** *Let $0<\varepsilon<1$.*

(a) *For one fixed $K\subset\Lambda$ and $T\ge w\lceil\gamma^{-1}\log(2N/\varepsilon)\rceil$ a multiple of $w$: with probability at least $1-\varepsilon$, $\xi^K_t\in\lbrace\varnothing,\xi^\Lambda_t\rbrace$ for all $t\ge T$.*

(b) *For $T\ge w\lceil\gamma^{-1}(N\log2+\log(N/\varepsilon))\rceil$ a multiple of $w$: with probability at least $1-\varepsilon$, $\xi^A_t\in\lbrace\varnothing,\xi^\Lambda_t\rbrace$ for all $A\subset\Lambda$ and all $t\ge T$ simultaneously.*

*Proof.* Use Theorem 1 with $Q_1=Q_2=\Lambda$. If $\xi^K_T$ is neither empty nor equal to $\xi^\Lambda_T$, then $\xi^K$ is not empty up to time $T$ and some $b\in\xi^\Lambda_T$ is not in $\xi^K_T$. This is the event in (b) of the theorem. In (b) here, part (a) of the theorem gives the statement for all singletons, and additivity gives it for all $A$. The alternative persists after time $T$. $\square$

The window number is polynomial in $N$ and $1/q$. In the contact process with rate $\lambda$ on a connected graph with $N$ vertices and diameter $\mathfrak d$ one can take $w=\max(1,\mathfrak d)$ and $q=q_1^{w}$. So for one fixed start the time $w\lceil10N^2q_1^{-w}\log(2N/\varepsilon)\rceil$ is enough. It is exponential in the diameter and polynomial in $N$, at every rate.

Now let all $\delta_x>0$. Let $\sigma$ be the first time with $\xi^\Lambda_\sigma=\varnothing$ and $\beta(t)=\mathbb P(\sigma>t)$.

**Corollary 3.** (a) *Let $T\ge w\lceil\gamma^{-1}\log(2N/\varepsilon)\rceil$ be a multiple of $w$. For $s\ge T$ and $t\ge0$*
$$
 0\le\beta(s)\beta(t)-\beta(s+t)\le\beta(t)-\beta(t+T)+\varepsilon .
$$

(b) *Let $(\Lambda_n)$ be finite sets with any rates as above, with quantities $\sigma_n,w_n,\gamma_n,N_n$. Suppose that there are $\varepsilon_n\to0$ such that $\mathbb E\sigma_n/T_n\to\infty$ for $T_n=w_n\lceil\gamma_n^{-1}\log(2N_n/\varepsilon_n)\rceil$. Then $\sigma_n/\mathbb E\sigma_n$ converges in law to an exponential variable of mean one.*

*Proof of (a).* The left inequality is the Markov property and $\xi^A\subset\xi^\Lambda$. For the right one let $F=\xi^\Lambda_s$ and let $D$ be the set of $y$ such that $(y,s)$ is joined to level $s+t$. They are independent, $\mathbb P(F\ne\varnothing)=\beta(s)$, $\mathbb P(D\ne\varnothing)=\beta(t)$, and $\sigma>s+t$ if and only if $F\cap D\ne\varnothing$. So the difference is the probability of $F\ne\varnothing$, $D\ne\varnothing$, $F\cap D=\varnothing$. On this event there are two cases.

* No $y\in D$ is reached at time $s$ from level $s-T$. Then level $s$ is joined to level $s+t$ but level $s-T$ is not. The second connection implies the first one, so this has probability $\beta(t)-\beta(t+T)$.
* Some $b\in D$ is reached at time $s$ from level $s-T$. Let $K=\xi^\Lambda_{s-T}$, which is independent of the marks after time $s-T$. The infection from $K$ is alive at time $s$ because $F\ne\varnothing$. It does not reach $(b,s)$ because $b\notin F$. By Theorem 1(b) in the slab from $s-T$ to $s$, applied given $K$, this has probability at most $2Ne^{-\gamma T/w}\le\varepsilon$. $\square$

*Proof of (b).* Put $e_n=\mathbb E\sigma_n$, $\beta_n(t)=\mathbb P(\sigma_n>t)$ and $\psi_n(r)=\beta_n(re_n)$. Let $r,r',h>0$. The intervals $[r'e_n+kT_n,\ r'e_n+(k+1)T_n]$ with $0\le k<\lfloor he_n/T_n\rfloor$ carry decrements of $\beta_n$ with sum at most one. So for some $t_n\in[r'e_n,(r'+h)e_n]$ we have $\beta_n(t_n)-\beta_n(t_n+T_n)\le1/\lfloor he_n/T_n\rfloor\to0$. For large $n$, $re_n\ge T_n$, and (a) gives
$$
 \psi_n(r+r')\ge\beta_n(re_n+t_n)\ge\psi_n(r)\psi_n(r'+h)-o(1),\qquad \psi_n(r+r')\le\psi_n(r)\psi_n(r').
$$
By Helly's theorem every subsequence has a further one along which $\psi_n\to\psi$ at all continuity points of a nonincreasing right-continuous $\psi$. Take continuity points $r,r',r+r'$ and let $h\downarrow0$ along continuity points $r'+h$. Then $\psi(r+r')=\psi(r)\psi(r')$. All but countably many values are allowed, so right continuity gives this for all $r,r'>0$. Hence $\psi(r)=e^{-\kappa r}$ with $\kappa\in[0,\infty]$. By Markov's inequality $\psi_n(2)\le1/2$, so $\psi_n(r)\le2^{-\lfloor r/2\rfloor}$ by submultiplicativity. Dominated convergence gives $\int_0^\infty\psi=\lim\int_0^\infty\psi_n=1$, and $\kappa=1$. $\square$

No assumption such as $\lambda>\lambda_c$ is made. The hypothesis is that the mean lifetime is much longer than an explicit time. For connected graphs with $N_n\to\infty$ vertices, diameters $\mathfrak d_n\ge1$ and a fixed rate $\lambda$ it holds if $\mathbb E\sigma_n/(\mathfrak d_nN_n^2q_1^{-\mathfrak d_n}\log N_n)\to\infty$. Take $\varepsilon_n=1/N_n$.

## 4. A second proof by variance

This argument gives a weaker tail, but it needs only Harris' inequality and has no logarithm. The setting is that of Section 3, for any rates $\delta_x,\lambda_{xy}\ge0$ with $q>0$.

**Theorem 4.** *For all $A\subset\Lambda$, $b\in\Lambda$, $j\ge1$ and $S=jw$*
$$
 \mathbb P\big(\xi^A_S\ne\varnothing,\ b\in\xi^\Lambda_S\setminus\xi^A_S\big)\le\frac N{2\sqrt{jq}} .
$$

*Proof.* Let $\mathcal F_s$ be generated by the marks up to time $s$. Let $H$ be the event on the left, $M_s=\mathbb P(b\in\xi^A_S\mid\mathcal F_s)$, and $\xi_s=\xi^A_s$. Fix a window from $s=(i-1)w$ to $s'=iw$ with $\xi_s\ne\varnothing$. For $y\in\Lambda$ put
$$
 E=\lbrace y\in\xi_{s'}\rbrace,\quad B=\lbrace b\in\xi^A_S\rbrace,\quad B_y=\lbrace(y,s')\to(b,S)\rbrace,\quad
 a=\mathbb P(E\mid\mathcal F_s)\ge q,\quad k_y=\mathbb P(B_y\setminus B\mid\mathcal F_s).
$$
On $E$ the event $B_y$ implies $B$, so $B\cap E=(B\cup B_y)\cap E$. Given $\mathcal F_s$ the events $E$ and $B\cup B_y$ are increasing in the arrows and decreasing in the recovery marks after time $s$. By Harris' inequality $\mathbb P(B\cap E\mid\mathcal F_s)\ge(M_s+k_y)a$. Since $E\in\mathcal F_{s'}$,
$$
 \mathbb E[(M_{s'}-M_s)(\mathbf 1_E-a)\mid\mathcal F_s]\ge k_ya .
$$
By the Cauchy–Schwarz inequality $k_y^2a^2\le a(1-a)\mathbb E[(M_{s'}-M_s)^2\mid\mathcal F_s]$. So the last factor is at least $ak_y^2\ge qk_y^2$. On $H$ some $y$ satisfies $B_y$, and $B$ fails. Hence $\sum_yk_y\ge\mathbb P(H\mid\mathcal F_s)$, and some $k_y$ is at least $\mathbb P(H\mid\mathcal F_s)/N$. If $\xi_s=\varnothing$ then $\mathbb P(H\mid\mathcal F_s)=0$. Therefore
$$
 \mathbb E(M_{s'}-M_s)^2\ge\frac q{N^2}\mathbb E\big[\mathbb P(H\mid\mathcal F_s)^2\big]\ge\frac q{N^2}\mathbb P(H)^2 .
$$
The sum over the $j$ windows is at most the variance of $M_S=\mathbf 1_B$, which is at most $1/4$. $\square$

Theorem 4 says something as soon as $jq>N^2/4$. Theorem 1(b) needs $jq$ of order $N^2\log N$ and then decays exponentially in $j$.

**The same martingale in continuous time.** In the contact process with rate $\lambda$ on a finite graph let $B=\lbrace b\in\xi^A_S\rbrace$ and $\xi_s=\xi^A_s$ as above. For $x\in\xi_s$ and $y\notin\xi_s$ put
$$
 \pi_s(x)=\mathbb P\big((x,s)\to(b,S),\ (\xi_s\setminus\lbrace x\rbrace)\times\lbrace s\rbrace\text{ not joined to }(b,S)\mid\mathcal F_s\big),
$$
and
$$
 \eta_s(y)=\mathbb P\big((y,s)\to(b,S),\ \xi_s\times\lbrace s\rbrace\text{ not joined to }(b,S)\mid\mathcal F_s\big).
$$
Then
$$
 \mathbb E\int_0^S\Big[\sum_{x\in\xi_s}\pi_s(x)^2+\lambda\sum_{x\in\xi_s}\ \sum_{y\sim x,\ y\notin\xi_s}\eta_s(y)^2\Big]ds
 =\mathrm{Var}(\mathbf 1_B)\le\frac14 . \tag{7}
$$
Indeed $M_s=g(\xi_s,s)$ for a function $g$ that is smooth in $s$. A recovery at $x$ changes $M$ by $-\pi_s(x)$, an arrow $x\to y$ changes it by $\eta_s(y)$, and $\mathbb E M_S^2-M_0^2$ is the expected integral of the sum of rate times squared jump. If all degrees are at most $\Delta$, the Cauchy–Schwarz inequality gives
$$
 \mathbb E\int_0^S\sum_{x\in\xi_s}\ \sum_{y\sim x,\ y\notin\xi_s}\eta_s(y)ds\le\frac12\Big(\frac\Delta\lambda\ \mathbb E\int_0^S|\xi_s|ds\Big)^{1/2}.
$$
So the infection from $A$ and the backward cluster of $(b,S)$ can be neighbors without being joined only on a space-time set whose expected size is at most a constant, depending on $\lambda$ and $\Delta$, times the square root of the expected space-time volume $\mathbb E\int_0^S|\xi_s|ds$.

## 5. Long life of finite pieces gives local survival at the same rate

In this section $G$ is an infinite connected graph of bounded degree, and the process is the contact process with rate $\lambda>0$. For finite $U$ let $\xi^{A,U}$ be the process from $A\subset U$ that uses only the recovery marks in $U$ and the arrows with both ends in $U$. Let $\sigma_U$ be the extinction time of $\xi^{U,U}$.

**Theorem 5 (a chain of pieces, any graph).** *Let $S_k$, $k\in\mathbb Z$, be finite sets of vertices with $S_k\cap S_l=\varnothing$ for $|k-l|\ge2$, and let $I_k\subset S_{k-1}\cap S_k$ be nonempty. Let $S>0$ and*
$$
 \delta_1=\sup_k\mathbb P(\sigma_{I_k}\le2S),\qquad
 \delta_2=\sup_k\sup_{K\subset S_k}\mathbb P\big(\xi^{K,S_k}_S\notin\lbrace\varnothing,\xi^{S_k,S_k}_S\rbrace\big).
$$
*If $\delta_1+\delta_2<1/128$, then the process on $G$ survives locally at the rate $\lambda$.*

*If $|S_k|\le N$ for all $k$, and any two sites of $S_k$, equal ones included, are joined inside $S_k$ in time $w$ with probability at least $q>0$, for all $k$, then $\delta_2\le1/256$ for*
$$
 S=w\Big\lceil\frac{28N^2}{3q}\log(512N)\Big\rceil. \tag{8}
$$

*Proof.* The last statement is Corollary 2(a) with $\varepsilon=1/256$.

*Boxes.* For $l\ge0$ and $k+l$ even let the box $(k,l)$ consist of the marks in $S_k$ and the arrows inside $S_k$ during $(lS,(l+1)S]$. All these boxes are independent, since $S_k$ and $S_{k'}$ are disjoint for different $k,k'$ of the same parity. Let $W(k,l)$ be the set infected at time $(l+1)S$ inside $S_k$ if all of $S_k$ is infected at time $lS$. The *step* from $(k,l)$ to $(k\pm1,l+1)$ is *good* if the process inside $S_{k\pm1}$ that starts at time $(l+1)S$ from $W(k,l)\cap S_{k\pm1}$ is equal to $W(k\pm1,l+1)$ at time $(l+2)S$ and this set is not empty.

*One step.* Let $d_\pm(k,l)$ be the conditional probability, given the box $(k,l)$, that the step to $(k\pm1,l+1)$ is not good. A step that is not good has a process that is empty at time $(l+2)S$, or one that is not empty and different from $W(k\pm1,l+1)$. The second has probability at most $\delta_2$. For the first let $I=I_{k+1}$, respectively $I=I_k$. It is a subset of both $S_k$ and $S_{k\pm1}$. The process inside $I$ that starts from all of $I$ at time $lS$ is contained in $W(k,l)$ at time $(l+1)S$, and afterwards in the process of the step. So the first case has probability at most $\delta_1$. Hence $\mathbb E\max_\pm d_\pm(k,l)\le2(\delta_1+\delta_2)$. Call the box *admissible* if $\max_\pm d_\pm(k,l)\le1/8$. By Markov's inequality it is not admissible with probability at most $16(\delta_1+\delta_2)$.

*Exploration.* Let the box $(0,0)$ be admissible, which has probability at least $7/8$, and let $Z_0=\lbrace0\rbrace$. Then $W(0,0)$ is not empty, because otherwise no step from $(0,0)$ is good and $d_\pm(0,0)=1$. Given the boxes of the levels $0,\ldots,l$ and a set $Z_l$ of positions with admissible boxes, consider every $k'$ with a neighbor in $Z_l$. Choose one such neighbor $k$ by a fixed rule. Put $k'\in Z_{l+1}$ if the step from $(k,l)$ to $(k',l+1)$ is good and the box $(k',l+1)$ is admissible. Given the past these events are independent for different $k'$, since each depends only on the box $(k',l+1)$. Each has probability at least
$$
 p=1-\tfrac18-16(\delta_1+\delta_2)>\tfrac34 .
$$
So $Z_l$ dominates, for every $l$, the set of positions at level $l$ that are reached from $(0,0)$ in independent oriented site percolation with density $p$, given that $(0,0)$ is open. By induction, if $S_0$ is infected at time $0$ and $k\in Z_l$, then the process on $G$ contains the nonempty set $W(k,l)\subset S_k$ at time $(l+1)S$.

*Return to the first piece.* The sites of the percolation are the $(k,l)$ with $l\ge0$ and $k+l$ even, and paths go from $(k,l)$ to $(k\pm1,l+1)$ through open sites, both ends included. By the theorem of Liggett (1995) there is an infinite open path from $(0,0)$ with some probability $\rho>0$, because $p>3/4$. Let $r\ge1$. By reflection there is with probability at least $\rho/2$ an open path from $(0,0)$ to some $(x,2r)$ with $x\ge0$. By reversing the levels $0,\ldots,2r$, there is with probability at least $\rho/2$ an open path from some $(y,0)$ with $y\ge0$ to $(0,2r)$. By Harris' inequality both exist with probability at least $\rho^2/4$. The difference of the positions of the second and the first path is even, is $y\ge0$ at level $0$ and $-x\le0$ at level $2r$, and changes by $-2$, $0$ or $2$ in a step. So it vanishes at some level, and there is an open path from $(0,0)$ to $(0,2r)$.

Consequently, from the start $S_0$, $\mathbb P(\xi_{(2r+1)S}\cap S_0\ne\varnothing)\ge\frac78\cdot\frac{\rho^2}4$ for every $r\ge1$. By Fatou's lemma these events happen for infinitely many $r$ with at least this probability. As $S_0$ is finite, one of its sites is then infected at arbitrarily large times. $\square$

The positions $k$ run through all of $\mathbb Z$. This is used for the return to the first piece.

**Theorem 6 (one finite set in a transitive graph).** *Let $G$ be an infinite connected graph of finite degree whose automorphisms act transitively on the vertices. Let $F$ be a nonempty finite connected set of vertices and $\mathfrak d$ the diameter of the graph induced on $F$. Put*
$$
 N=2(\mathfrak d+1)|F|,\qquad w=4\mathfrak d+1,\qquad S=w\Big\lceil\frac{28}3N^2q_1(\lambda)^{-w}\log(512N)\Big\rceil .
$$
*If $\mathbb P_\lambda(\sigma_F\le2S)<1/256$, for instance if $\mathbb E_\lambda\sigma_F>512S$, then the process on $G$ survives locally at the rate $\lambda$ and at some smaller rate. So $\lambda>\lambda_{loc}(G)$.*

*Consequently, for every rate $0<\lambda\le\lambda_{loc}(G)$ and every nonempty finite connected $F$*
$$
 \mathbb E_\lambda\sigma_F\le512S\le5291wN^2q_1(\lambda)^{-w}\log(512N). \tag{9}
$$

*Proof.* *A two-sided geodesic.* $G$ is infinite, connected and locally finite, so for every $m$ it has a geodesic of length $2m$. Move its midpoint to a fixed vertex $o\in F$ by an automorphism. By compactness a subsequence converges to a path $(x_i)_{i\in\mathbb Z}$ with $x_0=o$ and $d(x_i,x_{i'})=|i-i'|$ for all $i,i'\in\mathbb Z$.

*The pieces.* Let $g_i$ be an automorphism with $g_io=x_i$. Then $g_iF$ lies in the ball of radius $\mathfrak d$ around $x_i$ and contains $x_i$. Put $R=2\mathfrak d+1$ and
$$
 S_k=\bigcup_{i=kR}^{(k+1)R}g_iF,\qquad I_k=g_{kR}F\subset S_{k-1}\cap S_k .
$$
$S_k$ has at most $(R+1)|F|=N$ vertices. In the graph induced on $S_k$ every vertex of $g_iF$ is within distance $\mathfrak d$ of $x_i$, and the $x_i$ with $kR\le i\le(k+1)R$ form a path. So $S_k$ has diameter at most $R+2\mathfrak d=w$. If $k'\ge k+2$, then indices $i$ of $S_k$ and $i'$ of $S_{k'}$ satisfy $i'-i\ge R>2\mathfrak d$, so $g_iF\cap g_{i'}F=\varnothing$. Hence $S_k\cap S_{k'}=\varnothing$.

By Fact 0 one can take $q=q_1^w$ in (8). So $\delta_2\le1/256$. The process inside $I_k$ is a copy of the process inside $F$, so $\delta_1=\mathbb P(\sigma_F\le2S)<1/256$. Theorem 5 gives local survival at the rate $\lambda$.

*A smaller rate.* The set $g_{kR}^{-1}S_k$ lies in the ball of radius $w$ around $o$. So there are only finitely many different $S_k$ up to automorphisms. Keep $S$ fixed and lower the rate. Each of the finitely many probabilities in $\delta_1$ and $\delta_2$ concerns a finite graph and a bounded time and is continuous in the rate. So $\delta_1+\delta_2<1/128$ holds at some smaller rate too. Hence $\lambda>\lambda_{loc}(G)$.

*Means.* By the Markov property and monotonicity $\mathbb E\sigma_F\le t+\mathbb P(\sigma_F>t)\mathbb E\sigma_F$, that is $\mathbb P(\sigma_F\le t)\le t/\mathbb E\sigma_F$. With $t=2S$ this is less than $1/256$ if $\mathbb E\sigma_F>512S$. For (9) note $\lceil z\rceil\le\frac{31}{28}z$ for $z\ge28/3$ and $512\cdot31/3<5291$. $\square$

**Local and global.** The conclusion of Theorems 5 and 6 is local survival, which is the stronger form. On a transitive graph with $\lambda_c<\lambda_{loc}$, for example a regular tree of degree at least three, (9) holds for all rates up to $\lambda_{loc}$. So also in the phase $\lambda_c<\lambda\le\lambda_{loc}$, where the process survives globally, the mean lifetime in a connected finite set $F$ is at most $C|F|^2(\mathfrak d+1)^3\log(2|F|(\mathfrak d+1))q_1^{-4\mathfrak d}$, with a constant $C$ that depends on $\lambda$ only. Theorem 6 needs a transitive graph, because it moves one set $F$ along a geodesic. On a general graph Theorem 5 asks for a chain of pieces with uniform bounds.

## 6. The two-arm bound on finite graphs

Let $\Lambda$ be the vertex set of a finite graph, with the marks of Section 1 and arrows only along edges, at any rates. Fix $w>0$, an integer $j\ge1$, $T=jw$ and a target set $\mathcal B\subset\Lambda$. Put
$$
 D_s=\lbrace y:(y,s)\text{ is joined to }\mathcal B\times\lbrace T\rbrace\rbrace,\qquad
 C_s=\lbrace x:(a,0)\to(x,s)\text{ for some }a\text{ that is not joined to }\mathcal B\times\lbrace T\rbrace\rbrace .
$$
Here $a$ stands for $(a,0)$. Again $C_s\cap D_s=\varnothing$. If $x\in C_s$, there is an arm from $(x,s)$ down to level $0$. If $y\in D_s$, there is an arm from $(y,s)$ up to the target. The two arms are not joined, in the sense that the foot of the first one is not joined to the target.

For an integer $r\ge0$ let $B(y,r)$ be the closed ball in $\Lambda$, and $\chi_r=\max_y|B(y,2r)|$. For $C\subset\Lambda$ let $\rho_r(C,y)$ be the probability that $C\times\lbrace0\rbrace$ is joined to $(y,w)$ inside $B(y,r)$.

**Theorem 7.**
$$
 \frac1j\sum_{i=1}^j\frac1{|\Lambda|}\sum_{y\in\Lambda}\mathbb E\big[\mathbf 1\lbrace y\in D_{iw}\rbrace\rho_r(C_{(i-1)w},y)\big]\le\sqrt{\frac{\chi_r\log2}{2j}} .
$$

*Proof.* For a set $C$ at time $(i-1)w$ let $g_y(C)$ be the indicator that $C$ is joined to $(y,iw)$ inside $B(y,r)$ during $((i-1)w,iw]$, and $U_i(C)=\sum_y(\rho_r(C,y)-g_y(C))$.

*Upper bound.* For $A\subset\Lambda$ let $C^A_i=\xi^A_{iw}$. Given the marks up to time $(i-1)w$, the variables $g_y(C^A_{i-1})$ are functions of the marks inside $B(y,r)$. Color the graph in which $y,y'$ are adjacent if their distance is at most $2r$. Its degrees are at most $\chi_r-1$, so $\chi_r$ colors are enough. Within a color class the balls are disjoint, so the variables are conditionally independent. Let $n_1,n_2,\ldots$ be the sizes of the nonempty classes and $\Sigma=\sum_c\sqrt{n_c}$. By Hölder's inequality with the exponents $\Sigma/\sqrt{n_c}$ and Hoeffding's lemma, for $u>0$,
$$
 \mathbb E[e^{uU_i(C^A_{i-1})}\mid\text{past}]\le\exp(u^2\Sigma^2/8)\le\exp(u^2\chi_r|\Lambda|/8).
$$
So $\mathbb E\exp(u\sum_iU_i(C^A_{i-1}))\le\exp(u^2\chi_r|\Lambda|j/8)$. There are $2^{|\Lambda|}$ sets $A$. By Jensen's inequality
$$
 \mathbb E\max_A\sum_iU_i(C^A_{i-1})\le\frac{|\Lambda|\log2}u+\frac{u\chi_r|\Lambda|j}8=|\Lambda|\sqrt{\frac{j\chi_r\log2}2}
$$
for the best $u$.

*Lower bound.* We have $C_s=\xi^{A_0}_s$ with $A_0=\Lambda\setminus D_0$, so $\sum_iU_i(C_{(i-1)w})$ is at most the maximum over $A$. Reveal $D$ from above, as in the proof of Theorem 1, and condition on this and on the marks up to time $(i-1)w$. If $y\in D_{iw}$, then $g_y(C_{(i-1)w})=0$. If $y\notin D_{iw}$, then the conditional mean of $g_y(C_{(i-1)w})$ is at most $\rho_r(C_{(i-1)w},y)$, because a true path from $C_{(i-1)w}$ avoids $D$ and is also a path of the configuration completed with fresh marks. Hence
$$
 \mathbb EU_i(C_{(i-1)w})\ge\sum_y\mathbb E\big[\mathbf 1\lbrace y\in D_{iw}\rbrace\rho_r(C_{(i-1)w},y)\big].
$$
Sum over $i$ and divide by $j|\Lambda|$. $\square$

If $\mathcal B$ is random and independent of the marks, condition on $\mathcal B$. The bound is the same.

## 7. Infinite amenable transitive graphs

Let $G$ be an infinite connected graph of finite degree $\Delta$ with a transitive automorphism group. Let $G$ be *amenable*: there are finite sets $\Lambda_n$ of vertices such that the share of vertices of $\Lambda_n$ with a neighbor outside $\Lambda_n$ tends to $0$. Take the contact process with rate $\lambda>0$. Let $\mathcal B$ be a random set of vertices, independent of the marks, whose law is invariant under all automorphisms. For example, every vertex is in $\mathcal B$ with probability $\pi$, independently. Let $T=jw$, and define $C_s$ and $D_s$ as in Section 6, now in $G$. Fix a vertex $o$ and write $B(r)=B(o,r)$ for balls in $G$.

**Theorem 8.** *Let $r\ge0$ be an integer and $d(o,x)\le r$. Then*
$$
 \frac1j\sum_{i=1}^j\mathbb P\big(x\in C_{(i-1)w},\ o\in D_{iw}\big)\le\frac{1}{h}\sqrt{\frac{|B(2r)|\log2}{2j}},\qquad
 h=\mathbb P\big((x,0)\to(o,w)\text{ inside }B(r)\big).
$$
*If $w$ is an integer with $w\ge\max(1,r)$, then $h\ge q_1(\lambda)^w$.*

*Proof.* Apply Theorem 7 to the graph induced on $\Lambda_n$ and the target $\mathcal B\cap\Lambda_n$. Balls of the induced graph are contained in balls of $G$, so $\chi_r\le|B(2r)|$. We compare the summand at $y$ with the same quantity in $G$. Ignore all recovery marks. Follow arrows backwards from $B(y,r)$ from any level up to $T$, and then arrows forwards from every site found at level $0$ up to level $T$. Follow also arrows forwards from $y$. The set $V_y$ of sites met in this way is almost surely finite. If $V_y$ is contained in $\Lambda_n$, then $\mathbf 1\lbrace y\in D_{iw}\rbrace$ and $C_{(i-1)w}\cap B(y,r)$ are the same in $\Lambda_n$ and in $G$. Let $\varepsilon(R)$ be the probability that $V_y$ is not contained in $B(y,R)$. It does not depend on $y$, and $\varepsilon(R)\to0$. The share of $y\in\Lambda_n$ within distance $R$ of the complement tends to $0$ for every fixed $R$. For the other $y$ and for $R\ge r$ the summands in $\Lambda_n$ and in $G$ differ by at most $\varepsilon(R)$. In $G$ the summand does not depend on $y$, by invariance. Let $n\to\infty$ and then $R\to\infty$. This gives
$$
 \frac1j\sum_{i=1}^j\mathbb E\big[\mathbf 1\lbrace o\in D_{iw}\rbrace\rho_r(C_{(i-1)w},o)\big]\le\sqrt{\frac{|B(2r)|\log2}{2j}} .
$$
Finally $\rho_r(C,o)\ge h\mathbf 1\lbrace x\in C\rbrace$. The last claim is Fact 0, since a geodesic from $x$ to $o$ stays in $B(r)$. $\square$

For fixed $r$ and $w$ the right side is a constant times $T^{-1/2}$. The constant $q_1(\lambda)^{-w}$ decreases in $\lambda$. So **the bound is uniform over all rates $\lambda\ge\lambda_0$, for every $\lambda_0>0$**, critical rates included.

**Corollary 9.** *Let $r\ge0$ be an integer, $w=\max(1,2r)$ and*
$$
 \kappa_r=|B(r)|^2q_1(\lambda)^{-w}\sqrt{\tfrac12|B(4r)|\log2} .
$$

(a) *$\displaystyle\frac1j\sum_{i=1}^j\mathbb P\big(\text{there are }x,y\in B(r)\text{ with }x\in C_{(i-1)w},\ y\in D_{iw}\big)\le\kappa_rj^{-1/2}$.*

(b) *Let $\mathrm{De}(y,s)$ be the set of $z$ with $(y,s)\to(z,T)$, and $\mathrm{De}(a)=\mathrm{De}(a,0)$. For $0<\varepsilon\le1$ and an integer $L\ge1$ let $H_i$ be the event that there are $x,y\in B(r)$ and a site $a$ with $(a,0)\to(x,(i-1)w)$, $|\mathrm{De}(a)|\le L$ and*
$$
 |\mathrm{De}(y,iw)\setminus\mathrm{De}(a)|>\varepsilon|\mathrm{De}(a)| .
$$
*Then $\displaystyle\frac1j\sum_{i=1}^j\mathbb P(H_i)\le\frac8\varepsilon(2+\log_2L)\kappa_rj^{-1/2}$.*

*Proof of (a).* The distance of $x$ and $y$ is at most $2r$. Use Theorem 8 with $2r$ in place of $r$ and $y$ in place of $o$, and sum over the pairs. $\square$

In words: at a typical window $i$, if some site of $B(r)$ is joined to the target at time $iw$, then every ancestor at time $0$ of every infected site of $B(r)$ at time $(i-1)w$ is joined to the target.

*Proof of (b).* For $m=2^k$, $0\le k\le\log_2(2L)$, let $\mathcal B_m$ contain every vertex with probability $1/m$, independently of each other and of the marks. Let $C^{(m)},D^{(m)}$ be the sets for the target $\mathcal B_m$. On $H_i$ choose $x,y,a$ by a fixed rule from the marks. Let $n_1=|\mathrm{De}(a)|$ and $n_2=|\mathrm{De}(y,iw)\setminus\mathrm{De}(a)|\ge1$. If $n_1=0$ take $m=1$. Then $\mathcal B_1$ is everything, and $x\in C^{(1)}_{(i-1)w}$, $y\in D^{(1)}_{iw}$. If $n_1\ge1$ take the power of two with $n_1<m\le2n_1\le2L$. Given the marks, $\mathcal B_m$ misses $\mathrm{De}(a)$ with probability $(1-1/m)^{n_1}\ge(1-1/m)^{m-1}\ge e^{-1}$. Independently it meets $\mathrm{De}(y,iw)\setminus\mathrm{De}(a)$ with probability at least $1-e^{-n_2/m}\ge1-e^{-\varepsilon/2}\ge3\varepsilon/8$, because $n_2/m>\varepsilon n_1/m\ge\varepsilon/2$. If both happen, then $x\in C^{(m)}_{(i-1)w}$ and $y\in D^{(m)}_{iw}$. Since $3/(8e)>1/8$, in all cases
$$
 \mathbb P(H_i)\le\frac8\varepsilon\sum_m\mathbb P\big(\text{there are }x,y\in B(r)\text{ with }x\in C^{(m)}_{(i-1)w},\ y\in D^{(m)}_{iw}\big).
$$
There are at most $2+\log_2L$ values of $m$. Use (a) for each of them. $\square$

*The size of $L$.* Let $M=\lceil e^2\Delta\lambda T\rceil$. The expected number of chains of $M$ successive arrows that start at a given site, forwards or backwards in time, within time $T$, is at most $(\Delta\lambda T)^M/M!\le(e\Delta\lambda T/M)^M\le e^{-M}$. So, except with probability at most $2|B(r+M)|e^{-M}$, every $a$ in (b) lies in $B(r+M)$ and every $\mathrm{De}(a)$ in $B(r+2M)$. With $L=|B(r+2M)|$ the condition $|\mathrm{De}(a)|\le L$ can be dropped from (b) at the price of this probability. If $\log|B(n)|=o(\sqrt n)$, for instance if $G$ has polynomial growth, the total bound tends to $0$ as $j\to\infty$ with $r,\varepsilon,\lambda$ fixed.

## 8. What is not claimed

* Theorem 8 concerns arms that come within a bounded distance of each other. It does not say that two long infections must come close. So it proves neither uniqueness in a global sense nor $\lambda_c=\lambda_{loc}$ on amenable graphs.
* Theorems 5 and 6 are sufficient conditions for local survival. No converse is claimed, that is, no statement that the test succeeds at every rate above $\lambda_{loc}$. They bound $\lambda_{loc}$ from above, and so also $\lambda_c$, but on graphs where the two rates differ they say nothing about the phase between them except (9).
* The bound (9) is exponential in the diameter $\mathfrak d$, and on lattices it is weak. In each unit of time all sites of $F$ recover and no arrow inside $F$ appears with probability at least $e^{-\Delta\lambda|F|}(1-e^{-1})^{|F|}$, where $\Delta$ is the degree. This gives the trivial bound $\mathbb E_\lambda\sigma_F\le e^{\Delta\lambda|F|}(1-e^{-1})^{-|F|}$. On intervals of $\mathbb Z$ (9) is weaker than this at every rate $\lambda\le2$, and $\lambda_{loc}(\mathbb Z)=\lambda_c(\mathbb Z)\le2$ by R. Holley and T. M. Liggett (1978) and the complete convergence theorem. This is background and is not used in a proof. For cubes of $\mathbb Z^d$ Theorem 2 of [LIFETIME.md](../LIFETIME.md) gives a bound polynomial in the side length for all rates up to the critical one. That file has had no outside review either. So (9) can be of use only when $|F|$ is large compared with $\mathfrak d$ and no better geometric argument is at hand.
* Corollary 3 assumes a long mean lifetime and does not prove one.
* The constants are not optimized. The bounds use the worst pair of sites and all starting sets, and are far from sharp for typical sets.
* No numerical bound for a critical rate is derived here.

## References

* M. Aizenman, H. Kesten, C. M. Newman, *Uniqueness of the infinite cluster and continuity of connectivity functions for short and long range percolation*, Comm. Math. Phys. 111 (1987), 505–531. Background only.
* C. Bezuidenhout, G. Grimmett, *The critical contact process dies out*, Ann. Probab. 18 (1990), 1462–1482, [doi:10.1214/aop/1176990627](https://doi.org/10.1214/aop/1176990627). Background only. For this file we have seen only summaries of its abstract, which mentions complete convergence in all dimensions and at all rates.
* M. Cassandro, A. Galves, E. Olivieri, M. E. Vares, *Metastable behavior of stochastic dynamics: a pathwise approach*, J. Stat. Phys. 35 (1984), 603–634. Background only. Not read; cited from the introduction of a later paper, [arXiv:1907.12662](https://arxiv.org/abs/1907.12662).
* R. Cerf, *A lower bound on the two-arms exponent for critical percolation on the lattice*, Ann. Probab. 43 (2015), 2458–2480, [arXiv:1306.3105](https://arxiv.org/abs/1306.3105). Background only.
* R. Durrett, *Oriented percolation in two dimensions*, Ann. Probab. 12 (1984), 999–1040, and *Stochastic growth models: bounds on critical values*, J. Appl. Probab. 29 (1992), 11–20. Background only.
* R. Durrett, D. Griffeath, *Contact processes in several dimensions*, Z. Wahrsch. Verw. Gebiete 59 (1982), 535–552. Background only. Not read; cited from Garet and Marchand.
* D. A. Freedman, *On tail probabilities for martingales*, Ann. Probab. 3 (1975), 100–118. The form used is proved in Section 2.
* A. Gandolfi, G. Grimmett, L. Russo, *On the uniqueness of the infinite cluster in the percolation model*, Comm. Math. Phys. 114 (1988), 549–552. Background only.
* O. Garet, R. Marchand, *Asymptotic shape for the contact process in random environment*, Ann. Appl. Probab. 22 (2012), [arXiv:0910.1230](https://arxiv.org/abs/0910.1230). Background only.
* G. Grimmett, P. Hiemer, *Directed percolation and random walk*, [arXiv:math/0108062](https://arxiv.org/abs/math/0108062) (2001). Background only. We have read the introduction and the statement of its Theorem 2(a), not the proof.
* R. Holley, T. M. Liggett, *The survival of contact processes*, Ann. Probab. 6 (1978), 198–206. Background only.
* S. Janson, *Large deviations for sums of partly dependent random variables*, Random Structures Algorithms 24 (2004), 234–248. The step used is proved in Section 6.
* T. M. Liggett, *Survival of discrete time growth models, with applications to oriented percolation*, Ann. Appl. Probab. 5 (1995), 613–636, [doi:10.1214/aoap/1177004698](https://doi.org/10.1214/aoap/1177004698). Used in Section 5: independent oriented site percolation on the square lattice survives at every density above $3/4$. We have read only the abstract, which states the bound $3/4$.
* R. H. Schonmann, *Metastability for the contact process*, J. Stat. Phys. 41 (1985), 445–464. Background only. Not read; cited from the introduction of [arXiv:1907.12662](https://arxiv.org/abs/1907.12662).
* A. M. Stacey, *The existence of an intermediate phase for the contact process on trees*, Ann. Probab. 24 (1996), 1711–1726. Background only.
* T. S. Mountford, *A metastable result for the finite multidimensional contact process*, Canad. Math. Bull. 36 (1993), 216–226, [doi:10.4153/CMB-1993-031-3](https://doi.org/10.4153/CMB-1993-031-3). Background only.
* T. Mountford, J.-C. Mourrat, D. Valesin, Q. Yao, *Exponential extinction time of the contact process on finite graphs*, Stochastic Process. Appl. 126 (2016), 1974–2013, [arXiv:1203.2972](https://arxiv.org/abs/1203.2972). Background only.
* B. Schapira, D. Valesin, *Extinction time for the contact process on general graphs*, Probab. Theory Related Fields 169 (2017), 871–899, [arXiv:1509.04133](https://arxiv.org/abs/1509.04133). Background only.
