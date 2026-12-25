# One long-lived finite box proves survival of the contact process on $\mathbb Z^d$

Checked inside the project by a second reader. No outside review yet.

By @jbasdekis7 with Claude Code (Claude Opus 5.6) and subagents, 25 December 2026.

Finite conditions for survival go back to C. Bezuidenhout and G. Grimmett (1990). The lifetime of the critical process in a finite interval was studied by R. Durrett, R. H. Schonmann and N. Tanaka (1989). The proof below bounds squared jumps of conditional hitting probabilities, as Section 6 of [polynomial.md](polynomial.md) does in infinite volume, and it uses a theorem of T. M. Liggett (1995) on oriented percolation. In our search we found no published upper bound for the lifetime of the critical process in a box of dimension two or more.

## 1. Setting and results

In the contact process on $\mathbb Z^d$, $d\ge1$, an infected site recovers at rate one and infects each of its $2d$ nearest neighbors at rate $\lambda>0$. We use the graphical representation. Every site carries recovery marks at the times of a Poisson process of rate one. Every ordered pair $(x,y)$ of neighbors carries arrows from $x$ to $y$ at the times of a Poisson process of rate $\lambda$. All these processes are independent, and we call them the clocks. An *infection path* goes up in time, meets no recovery mark on the way, and may step along arrows. For $V\subset\mathbb Z^d$ we write $(x,s)\to(y,t)$ *inside* $V$ if there is an infection path from $(x,s)$ to $(y,t)$ all of whose sites are in $V$. For sets, $(A,s)\to(B,t)$ means that this holds for some $x\in A$ and $y\in B$. The process *confined* to $V$ uses only paths inside $V$.

The process *survives* at rate $\lambda$ if from some finite set it has positive probability to live for ever. Then this is true from a single site. The critical rate $c=c(\mathbb Z^d)$ is the infimum of the rates with survival. It is known that $0<c\le 2/d$. Indeed R. Holley and T. M. Liggett (1978) proved $c(\mathbb Z)\le2$, and the image of the process on $\mathbb Z^d$ under $x\mapsto x_1+\cdots+x_d$ dominates a contact process on $\mathbb Z$ with rate $d\lambda$ (keep one infected representative for each infected sum).

Let $\sigma_n$ be the extinction time of the process confined to the cube $[0,n)^d$ and started with every site of the cube infected. Put
$$
 \beta=\max(2d,d+2),\qquad L_n(\lambda)=2^{59}d^44^d\frac{n^\beta}{\lambda}.
$$
So $\beta=3$ for $d=1$, $\beta=4$ for $d=2$ and $\beta=2d$ for $d\ge2$.

**Theorem 1 (long life of one box implies survival).** Let $d\ge1$ and $\lambda>0$. If
$$
 \mathbb E_\lambda\sigma_n\ge L_n(\lambda)\quad\text{for one integer }n\ge2, \tag{1}
$$
then the process at rate $\lambda$ survives in the tube $\mathbb Z\times[0,3n-2)^{d-1}$. It also survives there at some smaller rate, so $\lambda>c(\mathbb Z^d)$. Instead of (1) it is enough that $\mathbb P_\lambda(\sigma_n\le2T)\le2^{-10}$ with $T=2^{48}d^44^dn^\beta/\lambda$.

**Theorem 2 (critical lifetimes are polynomial).** For every $d\ge1$ and $n\ge2$, at the critical rate $c=c(\mathbb Z^d)$,
$$
 \frac{n}{125\cdot4^d}\le\mathbb E_c\sigma_n<2^{59}d^44^d\frac{n^\beta}{c}. \tag{2}
$$
The upper bound holds for $\mathbb E_\lambda\sigma_n$ at every $\lambda\le c$, the lower bound at every $\lambda\ge c$. Moreover $\mathbb P_c(\sigma_n>t)\le2\cdot2^{-t/(2L_n(c))}$ for all $t\ge0$.

For $d=2$ this reads $n/2000\le\mathbb E_c\sigma_n<2^{67}n^4/c$.

**Theorem 3 (short life of one box implies extinction).** For an integer $m\ge1$ and a real number $T>0$ let $\mu=2d\lambda T$ and
$$
 g_{m,T}(\lambda)=3^d\mathbb P_\lambda(\sigma_{3m}>T)+m^d\sum_{j\ge m+1}\frac{\mu^j}{j!}. \tag{3}
$$
Then $\lambda<c(\mathbb Z^d)$ if and only if $g_{m,T}(\lambda)<1$ for some $m$ and $T$.

**Corollary 4 (approximation from above by one finite chain).** For $n\ge2$ let $\lambda_n$ be the unique solution of $\lambda\mathbb E_\lambda\sigma_n=2^{59}d^44^dn^\beta$. It is an algebraic number, $\lambda_n>c(\mathbb Z^d)$ for every $n\ge2$, and $\lambda_n\to c(\mathbb Z^d)$ as $n\to\infty$ if $d\ge2$.

The convergence in Corollary 4 uses a quoted theorem of T. S. Mountford (1999). Everything else is proved here, except for the quoted facts that are named where they are used.

## 2. Elementary facts

An event is *increasing* if it is kept when arrows are added and recovery marks are removed. By a standard coupling $\mathbb P_\lambda(\sigma_n>t)$ is nondecreasing in $\lambda$ and in $n$. By the Markov property and monotonicity in the starting set,
$$
 \mathbb P(\sigma_n>s+t)\le\mathbb P(\sigma_n>s)\mathbb P(\sigma_n>t),\qquad
 \mathbb E\sigma_n\le t+\mathbb P(\sigma_n>t)\mathbb E\sigma_n .
$$
The second inequality gives
$$
 \mathbb P(\sigma_n\le t)\le\frac{t}{\mathbb E\sigma_n}. \tag{4}
$$

Throughout, a *box* is a product of $d$ finite intervals of integers. For sets $E,F$ of sites, $E+F$ and $F-E$ are the sets of all sums $u+y$ and all differences $y-u$ with $u\in E$, $y\in F$.

## 3. Translating a finite infection

Fix $n\ge2$ and $T>0$. Let $O=[0,n)^d$ and $O'=O+v$ with $v\in\lbrace0,3ne_1,-3ne_1\rbrace$. Let $W$ be the smallest box that contains $0$ and $O'-O$, and $R=O+W$. For $v=0$ all sides of $W$ have $2n-1$ sites. For $v\ne0$ the first side has $4n$ sites and the others have $2n-1$. Hence
$$
 n^d\le|W|\le2^{d+1}n^d,\qquad \max_{z\in W}|z|_1\le(d+3)n,\qquad \frac{\text{longest side of }W}{\text{shortest side of }W}\le3 . \tag{5}
$$
$R$ is a box, it contains $O$ and $O'$, and it contains $O+z$ for every $z\in W$.

Fix $A\subset O$ and $B\subset O'$. Let $\xi_s$ be the infected set at time $s$ of the process confined to $O$ and started from $A$ at time $0$, and let $\mathcal F_s$ be generated by the clocks up to time $s$. For $0\le s\le T$ put
$$
 \zeta_s=\lbrace y\in R:(y,s)\to(B,T)\text{ inside }R\rbrace,\qquad
 \zeta'_s=\lbrace y\in O':(y,s)\to(B,T)\text{ inside }O'\rbrace\subset\zeta_s .
$$
These sets depend only on the clocks after time $s$. So they are independent of $\mathcal F_s$. For $E\subset R$ let
$$
 f(E,s)=\mathbb P(E\cap\zeta_s\ne\varnothing),\qquad \Delta_yf(E,s)=f(E\cup\lbrace y\rbrace,s)-f(E,s)=\mathbb P(y\in\zeta_s,\ E\cap\zeta_s=\varnothing)\ge0 .
$$

**Lemma 1.** Let $z\in W$ and $z+e\in W$ with $\Vert e\Vert_1=1$. Let $w_s=w(\xi_s)$ with a function $0\le w\le1$ of finite sets. Then
$$
 \mathbb E\int_0^Tw_s\sum_{u\in\xi_s}\Delta_{u+z+e}f(\xi_s+z,s)ds\le\Bigl(\frac1\lambda\mathbb E\int_0^Tw_s^2|\xi_s|ds\Bigr)^{1/2}+\frac1\lambda . \tag{6}
$$

*Proof.* The set $\xi_s+z$ is a contact process confined to $O+z$. The function $f$ solves the backward equation of the process confined to $R$. The process confined to $O+z$ lacks the arrows from $O+z$ to $R\setminus(O+z)$. So $\varphi_s=f(\xi_s+z,s)$ has drift $-b_s$, where
$$
 b_s=\lambda\sum_{u\in\xi_s+z}\ \sum_{y\sim u,\ y\in R\setminus(O+z)}\Delta_yf(\xi_s+z,s)\ge0 .
$$
Let $m=\mathbb E\varphi_T$. Since $\varphi_T$ is an indicator, also $m=\mathbb E\varphi_T^2$. Hence $\mathbb E\int_0^Tb_sds=\varphi_0-m\le1$. Let $\Gamma_s$ be the sum over all transitions of the confined process of the rate times the squared jump of $f$. Dynkin's formula for $\varphi_s^2$ reads $m-\varphi_0^2=\mathbb E\int_0^T(\Gamma_s-2\varphi_sb_s)ds$. As $\varphi_s\le1$,
$$
 \mathbb E\int_0^T\Gamma_sds\le m-\varphi_0^2+2(\varphi_0-m)\le2\varphi_0-\varphi_0^2\le1 .
$$
For $u\in\xi_s$ with $u+e\in O$ the arrow from $u+z$ to $u+z+e$ belongs to the process confined to $O+z$. For different $u$ the endpoints are different. So $\Gamma_s\ge\lambda\sum(\Delta_{u+z+e}f(\xi_s+z,s))^2$, the sum over these $u$. By the Cauchy–Schwarz inequality for the sum over $u$, the integral over $s$ and the expectation, these $u$ contribute at most $(\mathbb E\int w_s^2|\xi_s|ds)^{1/2}\lambda^{-1/2}$ to the left side of (6). If $u\in\xi_s$ and $u+e\notin O$, then $u+z+e\in R\setminus(O+z)$, because $z+e\in W$. The sum over these $u$ is at most $b_s/\lambda$, and their contribution is at most $1/\lambda$. $\square$

Let
$$
 Z_s=\lbrace z\in W:(\xi_s+z)\cap\zeta_s\ne\varnothing\rbrace .
$$
If $z\notin Z_s$ and $z+e\in Z_s$, then some $u\in\xi_s$ has $u+z+e\in\zeta_s$, while $\xi_s+z$ does not meet $\zeta_s$. Therefore
$$
 \mathbb P(z\notin Z_s,\ z+e\in Z_s\mid\mathcal F_s)\le\sum_{u\in\xi_s}\Delta_{u+z+e}f(\xi_s+z,s). \tag{7}
$$

**Lemma 2.** Let $Z\subset W$ with $1\le|Z|\le|W|/2$. The number of nearest-neighbor edges of $W$ between $Z$ and $W\setminus Z$ is at least $|Z|^{(d-1)/d}/(6d)$.

*Proof.* Let $\ell_i$ be the number of sites of side $i$ of $W$, so $|W|=\ell_1\cdots\ell_d$. Let $\pi_iZ$ be the projection of $Z$ along direction $i$. There are $|\pi_iZ|$ lines in direction $i$ that meet $Z$. At most $|Z|/\ell_i$ of them have all their sites of $W$ in $Z$. Each of the others contains an edge between $Z$ and $W\setminus Z$. The Loomis–Whitney inequality $\prod_i|\pi_iZ|\ge|Z|^{d-1}$ gives $\prod_i(|\pi_iZ|\ell_i/|Z|)\ge|W|/|Z|$. So some $i$ has
$$
 |\pi_iZ|\ge\frac{|Z|}{\ell_i}\Bigl(\frac{|W|}{|Z|}\Bigr)^{1/d}\ge2^{1/d}\frac{|Z|}{\ell_i}.
$$
For this $i$ the number of edges is at least $(1-2^{-1/d})|\pi_iZ|$. Here $1-2^{-1/d}\ge1/(2d)$, since $d(1-2^{-1/d})$ is increasing in $d$ and equals $1/2$ at $d=1$. The first bound for $|\pi_iZ|$ also gives $|\pi_iZ|\ge|Z|^{(d-1)/d}|W|^{1/d}/\ell_i\ge|Z|^{(d-1)/d}/3$ by the last part of (5). $\square$

## 4. Two living infections meet in polynomial time

The next lemma holds at every rate. The sets $\xi_s$ and $\zeta'_s$ are the forward infection from $A$ and the backward infection from $B$. If both live for a long time, they are connected with large probability.

**Lemma 3.** Let
$$
 D=\lbrace\xi_T\ne\varnothing,\ \zeta'_0\ne\varnothing,\ (A,0)\not\to(B,T)\text{ inside }R\rbrace,\qquad\delta_B=\mathbb P(\zeta'_0=\varnothing).
$$
For $0<\kappa<1$ put $\alpha=\kappa^{(d-1)/d}/(6d)$, $x=(\lambda T)^{-1/2}$, and $\gamma=1$ if $d\ge2$, $\gamma=n$ if $d=1$. Then
$$
 \mathbb P(D)\le\delta_B+\kappa+(d+3)n\bigl(n^{d/2}x+x^2\bigr)+\frac{4d2^dn^d}{\alpha}\bigl(\gamma^{1/2}x+x^2\bigr). \tag{8}
$$
In particular, if $\lambda T=2^{48}d^44^dn^\beta$, then for all $A\subset O$ and $B\subset O'$
$$
 \mathbb P(D)<\delta_B+\frac1{256}. \tag{9}
$$

*Proof.* *Step 1: if the infections do not meet, then most translates have the same chance not to meet.* Let $g_s(z)=\mathbb P(z\in Z_s\mid\mathcal F_s)$. Join $0$ to $z\in W$ by a shortest path in $W$. By (5) it has at most $(d+3)n$ steps. The difference $g_s(z)-g_s(0)$ is at most the sum of the left sides of (7) over these steps. Lemma 1 with $w=1$ and $|\xi_s|\le n^d$ gives
$$
 \frac1T\int_0^T\mathbb E\bigl(g_s(z)-g_s(0)\bigr)ds\le\eta:=(d+3)n\bigl(n^{d/2}x+x^2\bigr).
$$
Let $G_s=\lbrace\xi_s\ne\varnothing,\ \zeta'_s\ne\varnothing\rbrace$. On $D$ the event $G_s$ occurs for every $s\in[0,T]$. Moreover $0\notin Z_s$ on $D$, since a common site of $\xi_s$ and $\zeta_s$ would give a path from $(A,0)$ to $(B,T)$ inside $R$. If $0\in Z_s$, then $\xi_s\ne\varnothing$. So $0\in Z_s$ without $G_s$ requires $\zeta'_s=\varnothing$, hence $\zeta'_0=\varnothing$. It follows that $\mathbb P(G_s)\ge\mathbb P(D)+\mathbb P(0\in Z_s)-\delta_B$, and
$$
 \mathbb P(G_s,\ z\notin Z_s)\ge\mathbb P(G_s)-\mathbb P(z\in Z_s)\ge\mathbb P(D)-\delta_B-\mathbb E\bigl(g_s(z)-g_s(0)\bigr).
$$
Let $H_s=G_s\cap\lbrace|W\setminus Z_s|\ge\kappa|W|\rbrace$. The average of the left side over $z\in W$ is at most $\mathbb P(H_s)+\kappa$. Averaging also over $s\in[0,T]$ we get
$$
 \frac1T\int_0^T\mathbb P(H_s)ds\ge\mathbb P(D)-\delta_B-\eta-\kappa. \tag{10}
$$

*Step 2: on $H_s$ the set $Z_s$ has a large boundary.* On $H_s$ choose $y\in\zeta'_s$. The sites $y-u$, $u\in\xi_s$, are $|\xi_s|$ different elements of $O'-O\subset W$, and they belong to $Z_s$ because $u+(y-u)=y\in\zeta_s$. So $|Z_s|\ge|\xi_s|\ge1$. Also $|W\setminus Z_s|\ge\kappa|W|\ge\kappa n^d\ge\kappa|\xi_s|$. Lemma 2, applied to the smaller one of $Z_s$ and $W\setminus Z_s$, shows that the number $N_s$ of pairs $(z,e)$ with $\Vert e\Vert_1=1$, $z\in W\setminus Z_s$, $z+e\in Z_s$ satisfies
$$
 N_s\ge\alpha|\xi_s|^{(d-1)/d}\quad\text{on }H_s .
$$

*Step 3: the boundary is paid by the energy.* Let $w_s=|\xi_s|^{-(d-1)/d}$ if $\xi_s\ne\varnothing$ and $w_s=0$ otherwise. There are at most $2d|W|$ pairs $(z,e)$. By (7) and Lemma 1, summed over these pairs,
$$
 \alpha\int_0^T\mathbb P(H_s)ds\le\mathbb E\int_0^Tw_sN_sds\le2d|W|\Bigl[\Bigl(\frac1\lambda\mathbb E\int_0^Tw_s^2|\xi_s|ds\Bigr)^{1/2}+\frac1\lambda\Bigr].
$$
Here $w_s^2|\xi_s|=|\xi_s|^{2/d-1}\le\gamma$ when $\xi_s\ne\varnothing$. Divide by $\alpha T$, use $|W|\le2^{d+1}n^d$, and insert the result in (10). This is (8).

*Step 4: constants.* Take $\kappa=1/512$. Then $1/\alpha\le6d\cdot512=3072d$. Let $\Theta=2^{48}d^44^d$, so $x=\Theta^{-1/2}n^{-\beta/2}$ and $\Theta^{1/2}=2^{24}d^22^d$. Since $\beta\ge d+2$, and $\beta\ge2d$ with $\beta=3$ for $d=1$, each of the four numbers $n^{1+d/2}x$, $nx^2$, $n^d\gamma^{1/2}x$, $n^dx^2$ is at most $\Theta^{-1/2}$. The last two terms of (8) together are at most
$$
 2\Theta^{-1/2}\bigl(d+3+12288d^22^d\bigr)\le\frac{2\cdot12290d^22^d}{2^{24}d^22^d}<\frac1{512},
$$
because $d+3\le2d^22^d$. So $\mathbb P(D)<\delta_B+2/512$. $\square$

## 5. Proof of Theorem 1 and of the upper bound in Theorem 2

Let $T=2^{48}d^44^dn^\beta/\lambda$. By (4), condition (1) implies $\mathbb P(\sigma_n\le2T)\le2T/L_n(\lambda)=2^{-10}$. We assume only this last bound.

**Blocks.** For $j\in\mathbb Z$ let $O_j=[0,n)^d+3nje_1$. For $i\in\mathbb Z$ let
$$
 R_i=[3ni-n+1,\ 3ni+5n-2]\times[-n+1,\ 2n-2]^{d-1}.
$$
If $O$ and $O'$ are chosen among $O_i$ and $O_{i+1}$, in any order and possibly equal, then the box $R$ of Section 3, translated accordingly, is contained in $R_i$. In the first coordinate it is $[3ni-n+1,3ni+2n-2]$ for $O=O'=O_i$, $[3ni+2n+1,3ni+5n-2]$ for $O=O'=O_{i+1}$, $[3ni,3ni+5n-2]$ for $O=O_i$, $O'=O_{i+1}$, and $[3ni-n+1,3ni+4n-1]$ for $O=O_{i+1}$, $O'=O_i$. Moreover $R_i\cap R_{i+2}=\varnothing$, because $3ni+5n-2<3n(i+2)-n+1$.

Call a set $E\subset O_j$ *good* if the process confined to $O_j$ and started from $E$ is alive at time $T$ with probability at least $7/8$. The full cube $O_j$ is good, because $\mathbb P(\sigma_n\le T)\le\mathbb P(\sigma_n\le2T)\le2^{-10}$. (At the rate $\lambda'$ used at the end of the proof this probability is still below $1/8$.)

**Active positions.** We consider positions $(i,l)$ with $l\ge0$ and $i+l$ even. An active position $(i,l)$ carries a set $A_{i,l}$ of sites that are infected at time $lT$, determined by the clocks up to time $lT$, such that $A_{i,l}\cap O_i$ and $A_{i,l}\cap O_{i+1}$ are both good. At level $0$ only $(0,0)$ is active, with $A_{0,0}=O_0\cup O_1$.

Suppose that the levels up to $l$ are defined. For each $i'$ such that $(i'-1,l)$ or $(i'+1,l)$ is active, choose one active neighbor $(i,l)$ by a fixed rule. The sets $\lbrace i,i+1\rbrace$ and $\lbrace i',i'+1\rbrace$ have exactly one element $j$ in common. Run the process confined to $R_{i'}$ during $(lT,(l+1)T]$, started from $A_{i,l}\cap O_j$. Let $A'$ be its infected set at time $(l+1)T$. The position $(i',l+1)$ is active, with $A_{i',l+1}=A'$, if $A'\cap O_{i'}$ and $A'\cap O_{i'+1}$ are both good. Different $i'$ of the same level use disjoint boxes. So, given the clocks up to time $lT$, these decisions are independent.

**One decision.** We show that, given the clocks up to time $lT$, a decision fails with probability less than $7/32$. Take $lT$ as time $0$. Write $O=O_j$, $A=A_{i,l}\cap O_j$, and $O'=O_m$ with $m\in\lbrace i',i'+1\rbrace$. Let $V$ be the event that the process confined to $O$ and started from $A$ is alive at time $T$. Since $A$ is good, $\mathbb P(V^c)\le1/8$. Let $U$ be the event that the process confined to $O'$ and started from $A'\cap O'$ at time $T$ is dead at time $2T$. The event $V$ and the set $A'$ are determined at time $T$. If $A'\cap O'$ is not good, then $U$ has conditional probability more than $1/8$. Hence
$$
 \mathbb P(V,\ A'\cap O'\text{ is not good})\le8\mathbb P(V\cap U). \tag{11}
$$
Let $B=\lbrace y\in O':(y,T)\to O'\times\lbrace2T\rbrace\text{ inside }O'\rbrace$. This set is independent of the clocks before time $T$. On $U$ it does not meet $A'$, so there is no path from $(A,0)$ to $(B,T)$ inside $R_{i'}$. In the notation of Section 3 for this $B$, we get $V\cap U\subset D\cup\lbrace\zeta'_0=\varnothing\rbrace$. Condition on $B$ and use (9). Then
$$
 \mathbb P(V\cap U)<2\mathbb P(\zeta'_0=\varnothing)+\frac1{256}.
$$
Now $\zeta'_0$ is the set of $y\in O'$ with a path from $(y,0)$ to $O'\times\lbrace2T\rbrace$ inside $O'$. It is empty exactly if the process confined to $O'$ and started from the full cube is dead at time $2T$. So $\mathbb P(\zeta'_0=\varnothing)=\mathbb P(\sigma_n\le2T)\le2^{-10}$, and $\mathbb P(V\cap U)<6/1024$. By (11), applied to both choices of $m$, the decision fails with probability less than
$$
 \frac18+2\cdot8\cdot\frac6{1024}=\frac7{32}.
$$

**End of the proof.** The set of active positions dominates the cluster of $(0,0)$ in independent oriented site percolation on this lattice with density $25/32$. By Liggett (1995) the critical density of this model is at most $3/4$. So with positive probability there are active positions at every level. Each active position is reached by infection paths from $O_0\cup O_1$ at time $0$ inside $\mathbb Z\times[-n+1,2n-2]^{d-1}$. This is a tube of width $3n-2$, and the process survives in it at rate $\lambda$ from a finite set.

For fixed $T$ the number $\mathbb P_{\lambda'}(\sigma_n\le2T)$ and the right side of (8) are continuous in $\lambda'$, and the failure bound at $\lambda$ is less than $7/32<1/4$. So for some $\lambda'<\lambda$ all decisions, with the same $T$ and with good sets defined at the rate $\lambda'$, still fail with probability less than $1/4-\varepsilon$ for some $\varepsilon>0$. The process survives in the tube at rate $\lambda'$ too. So $c(\mathbb Z^d)\le\lambda'<\lambda$. This proves Theorem 1.

The upper bound in Theorem 2 follows by contraposition: $\mathbb E_c\sigma_n<L_n(c)$, and $\mathbb E_\lambda\sigma_n\le\mathbb E_c\sigma_n$ for $\lambda\le c$. Markov's inequality gives $\mathbb P_c(\sigma_n>2L_n(c))\le1/2$, and submultiplicativity gives the bound for the tail. $\square$

## 6. Proof of Theorem 3 and of the lower bound in Theorem 2

**Lemma 4.** If $g_{m,T}(\lambda)<1$ for one pair $(m,T)$, then $\lambda<c(\mathbb Z^d)$.

*Proof.* For $z\in\mathbb Z^d$ let $Q_z=mz+[0,m)^d$ and $Q_z^+=mz+[-m,2m)^d$. Start the process on $\mathbb Z^d$ from a finite set. Let $K_k$ be the number of blocks $Q_z$ that contain an infected site at time $kT$. An infected site at time $(k+1)T$ is the end of an infection path that starts at time $kT$ in an occupied block. The clocks after time $kT$ are independent of the past. So $\mathbb EK_{k+1}\le S\mathbb EK_k$, where $S$ is the expected number of blocks that are met at time $T$ by infection paths from $Q_0\times\lbrace0\rbrace$.

A block counted in $S$ is reached by a path that stays in $Q_0^+$, or by a path that leaves $Q_0^+$. In the first case it is one of the $3^d$ blocks in $Q_0^+$, and the process confined to $Q_0^+$ and started from all of $Q_0^+$ is alive at time $T$. These blocks contribute at most $3^d\mathbb P(\sigma_{3m}>T)$. In the second case the path has $j\ge m+1$ arrows. The block contains the endpoint of a sequence of $j$ consecutive arrows, ordered in time, that starts in $Q_0$. The expected number of such sequences during $[0,T]$ is $m^d(2d\lambda T)^j/j!$ when recovery marks are ignored. So $S\le g_{m,T}(\lambda)$.

If $g_{m,T}(\lambda)<1$, then $\mathbb EK_k\to0$ and the process dies out. The function $g_{m,T}$ is continuous in $\lambda$, since the first term belongs to a finite Markov chain at a fixed time and the second is a power series. So the process also dies out at some larger rate, and $\lambda<c$. $\square$

**Lemma 5.** Let $s\ge0.28d+0.65$ and $\mu=(m+1)e^{-1-s}$. Then
$$
 m^d\sum_{j\ge m+1}\frac{\mu^j}{j!}\le\frac{e^{(0.28d-s)(m+1)}}{1-e^{-s}}\qquad(m\ge1),
$$
and for $s=0.28d+0.65$ this is less than $1/2$.

*Proof.* From $j!\ge(j/e)^j$ the term with index $j\ge m+1$ is at most $(e\mu/j)^j\le e^{-sj}$. So the sum is at most $e^{-s(m+1)}/(1-e^{-s})$. The maximum of $(\log m)/(m+1)$ over the integers $m\ge1$ is attained at $m=4$ and is $(\log4)/5<0.28$. Hence $m^d\le e^{0.28d(m+1)}$. For $s=0.28d+0.65$ the bound is at most $e^{-1.3}/(1-e^{-0.93})<0.46$. $\square$

*Proof of the lower bound in (2).* For $n=2$ we have $\mathbb E\sigma_n\ge1$, which is enough. Let $n\ge3$, $m=\lfloor n/3\rfloor$, $s=0.28d+0.65$ and $T=(m+1)/(2dce^{1+s})$. By Lemma 4, $g_{m,T}(c)\ge1$. By Lemma 5 the second term in (3) is less than $1/2$. So $3^d\mathbb P_c(\sigma_{3m}>T)>1/2$, and $\mathbb P_c(\sigma_n>T)>3^{-d}/2$ since $3m\le n$. As $m+1>n/3$ and $dc\le2$, we have $T>n/(12e^{1.65+0.28d})$. Therefore
$$
 \mathbb E_c\sigma_n\ge T\mathbb P_c(\sigma_n>T)\ge\frac{n}{24e^{1.65}(3e^{0.28})^d}\ge\frac{n}{125\cdot4^d},
$$
because $24e^{1.65}<125$ and $3e^{0.28}<4$. For $\lambda\ge c$ use monotonicity. $\square$

*Proof of Theorem 3.* One direction is Lemma 4. For the other let $\lambda<c$. By a theorem of Bezuidenhout and Grimmett (1991) the process started from one site is alive at time $t$ with probability at most $Ce^{-\rho t}$ for some $C,\rho>0$. So $\mathbb P(\sigma_{3m}>T)\le(3m)^dCe^{-\rho T}$. Take $s=0.28d+2$ and $T=(m+1)/(2d\lambda e^{1+s})$. Then $\mu=(m+1)e^{-1-s}$, and by Lemma 5 both terms of (3) tend to $0$ as $m\to\infty$. $\square$

## 7. Proof of Corollary 4

The process confined to the cube is a Markov chain on the $2^{n^d}$ subsets. The mean $\mathbb E_\lambda\sigma_n$ solves a linear system whose coefficients are polynomials in $\lambda$ with integer coefficients. So it is a rational function of $\lambda$ with rational coefficients. It is positive, nondecreasing and finite for every $\lambda\ge0$. Hence $\lambda\mapsto\lambda\mathbb E_\lambda\sigma_n$ is continuous and strictly increasing from $0$ to $\infty$, and $\lambda_n$ exists, is unique and is algebraic. By Theorem 1, $\lambda_n>c$.

Let $d\ge2$ and $\lambda>c$. By Mountford (1999), $n^{-d}\log\mathbb E_\lambda\sigma_n$ has a positive limit. So $\lambda\mathbb E_\lambda\sigma_n>2^{59}d^44^dn^\beta$ for all large $n$, which means $\lambda_n<\lambda$. $\square$

Together with Theorem 3 this gives two finite tests with one number each. If $d\ge2$, the test (1) succeeds for all large $n$ at every rate above $c$. In every dimension the test $g_{m,T}(\lambda)<1$ succeeds for some $m,T$ at every rate below $c$. At $c$ both fail.

## 8. What is not claimed

* No numerical bound for $c(\mathbb Z^2)$ is derived. The constant $2^{67}$ in dimension two is far too large for a computation.
* We do not claim that the exponent $\beta$ is the true order of the critical lifetime. In dimension one Durrett, Schonmann and Tanaka (1989) prove that $\sigma_n$ lies between $an$ and $bn^4$ with probability tending to one, for all $a,b>0$.
* Corollary 4 gives no rate of convergence. For $d\ge2$ a bound $C'n^{-1/M}$ for $\lambda_n-c$, with an astronomically large $M$, is proved in [LIFETIME-WINDOW.md](LIFETIME-WINDOW.md). That file uses Theorem 1 above and has had no outside review either.
* Theorem 1 uses translations and symmetric rates of $\mathbb Z^d$. Nothing is said about other graphs.

## References

* C. Bezuidenhout, G. Grimmett, *The critical contact process dies out*, Ann. Probab. 18 (1990), 1462–1482.
* C. Bezuidenhout, G. Grimmett, *Exponential decay for subcritical contact and percolation processes*, Ann. Probab. 19 (1991), 984–1009. Used for one direction of Theorem 3.
* R. Durrett, R. H. Schonmann, N. Tanaka, *The contact process on a finite set III: the critical case*, Ann. Probab. 17 (1989), 1303–1321.
* R. Holley, T. M. Liggett, *The survival of contact processes*, Ann. Probab. 6 (1978), 198–206. Used for $c(\mathbb Z)\le2$.
* T. M. Liggett, *Survival of discrete time growth models, with applications to oriented percolation*, Ann. Appl. Probab. 5 (1995), 613–636, [doi:10.1214/aoap/1177004698](https://doi.org/10.1214/aoap/1177004698). Used for the bound $3/4$. We have read only the abstract.
* T. S. Mountford, *Existence of a constant for finite system extinction*, J. Stat. Phys. 96 (1999), 1331–1341, [doi:10.1023/A:1004652719999](https://doi.org/10.1023/A:1004652719999). Used only for the convergence in Corollary 4. We know it from the abstract and from quotations.
* L. H. Loomis, H. Whitney, *An inequality related to the isoperimetric inequality*, Bull. Amer. Math. Soc. 55 (1949), 961–962.
