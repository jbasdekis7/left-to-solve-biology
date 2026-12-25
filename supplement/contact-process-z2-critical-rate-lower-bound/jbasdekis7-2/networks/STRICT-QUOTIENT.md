# Strict monotonicity of the contact threshold under quotients, and a finitely presented group whose threshold is not computable

Checked inside the project by a second reader. No outside review yet.

By @jbasdekis7 with Claude Code (Claude Opus 5.6) and subagents, 25 December 2026.

For Bernoulli percolation the strict inequality under quotients is a theorem of Martineau and Severo. For the contact process on $\mathbb Z^d$ Aizenman and Grimmett (1991, pp. 826–827) announced strict monotonicity in the infection rates and, for nearest-neighbor models, in the graph structure of the lattice, without proof. The step from strict monotonicity to a noncomputable number is the mechanism of Bodart and Osin. Sharpness of the contact threshold, used in both proofs below, is due to Bezuidenhout and Grimmett on $\mathbb Z^d$, to Aizenman and Jung on transitive graphs, and to Sturm and Swart in the generality used here. Our proof of it follows a later short proof by Swart. We found no earlier proof of Theorem S or Corollary N in our search. References are in Section 6. More on earlier work is in Section 10 of [STRICT.md](STRICT.md).

**Relation to [STRICT.md](STRICT.md).** The strict inequality between the two thresholds holds without the hypothesis on the mean in Theorem S (a) below. This is Corollary 3 (a) of that file, with another proof. The bound (4) there does not involve the critical mean and is usually much larger. Corollary N is a special case of Corollary 5 there. The present file gives a second proof. It uses a harmonic function on the quotient.

## 0. Setting and results

Let $\Gamma$ be a finitely generated group with identity $e$. Let $S\subset\Gamma\setminus\lbrace e\rbrace$ be a finite set that generates $\Gamma$ as a semigroup, with weights $a_s>0$, and put $|a|=\sum_{s\in S}a_s$. In the contact process with parameter $\lambda>0$ every infected site recovers at rate one, and an infected site $x$ infects $xs$ at rate $\lambda a_s$ for each $s\in S$. Let $\xi_t$ be the set of infected sites at time $t$ when only $e$ is infected at time zero, and put
$$
 c(\Gamma)=\inf\lbrace \lambda>0:\ \mathbb P_\lambda(\xi_t\ne\varnothing\text{ for all }t)>0\rbrace .
$$
If $S=S^{-1}$ and all $a_s=1$, this is the survival threshold of the usual contact process on the Cayley graph, with rate $\lambda$ on every ordered edge.

Let $N\ne\lbrace e\rbrace$ be a normal subgroup such that $\Gamma'=\Gamma/N$ is infinite, and let $\pi:\Gamma\to\Gamma'$ be the projection. (On a finite quotient the process dies out at every rate.) On $\Gamma'$ we use the *image rates*: an infected site $v$ infects $v\pi(s)$ at rate $\lambda a_s$ for each $s\in S$. So the rates of letters with equal images add up, and a letter with trivial image has no effect. Write $c=c(\Gamma)$ and $c'=c(\Gamma/N)$.

Let $\ell\ge1$ be the least length of a word in the letters $S$ that represents an element of $N\setminus\lbrace e\rbrace$, and fix such a word $s_1\cdots s_\ell$. Put
$$
 b=c'|a|,\qquad q_0=\frac{1-e^{-(1+b)}}{1+b},\qquad
 \kappa=\frac{e^{2|S|b}\log(1/q_0)}{1-q_0},
$$
$$
 \varepsilon_0=e^{-(\ell+3)/2-2(\ell+1)b} (1-e^{-1/2})^{\ell-1}\prod_{i=1}^{\ell}\Big(1-e^{-c'a_{s_i}/(2\ell)}\Big).
$$

**Theorem S.** We have $0<c\le c'<\infty$.

(a) If $M_0=\sup_{t\ge0}\mathbb E_c|\xi_t|<\infty$ for the process on $\Gamma$, then $c<c'$. More precisely
$$
 c'-c>\frac{\log 2}{|a| M_0 (1+2M_0/\varepsilon)},\qquad \varepsilon=\tfrac12\varepsilon_0e^{-8\kappa M_0}.
$$

(b) Without this assumption, the process on $\Gamma$ at the rate $c'$ satisfies
$$
 \sup_{0\le u\le t}\mathbb E_{c'}|\xi_u|\ \ge\ \frac1{1+4\kappa} \log\frac{\varepsilon_0(t-1)}2\qquad(t>1).
$$

By [STRICT.md](STRICT.md) the case $c=c'$ does not occur, so (b) concerns a supercritical process on $\Gamma$. Section 3 lists groups with $M_0<\infty$. All finitely generated acylindrically hyperbolic groups are among them.

**Corollary N.** Let $H$ be a finitely presented group with undecidable word problem and $\Gamma=H\ast\mathbb Z$. Let $S\subset\Gamma\setminus\lbrace e\rbrace$ be any finite symmetric generating set and let $a_s=1$ for all $s\in S$. Then $c(\Gamma)$ is the limit of a computable nondecreasing sequence of rational numbers, but not of any computable nonincreasing sequence of rational numbers. Hence $c(\Gamma)$ is not a computable number. In particular it is transcendental.

The group $\Gamma$ is finitely presented. Groups $H$ as required exist by theorems of Novikov and Boone.

## 1. Tools

**Letters acting on a set.** Let $V$ be a countable set on which the letters act, that is, with a map $y\mapsto ys$ for each $s\in S$. In the contact process on $V$ an infected $y$ recovers at rate one and infects $ys$ at rate $\lambda a_s$ for each $s\in S$. Examples are $V=\Gamma$, and $V=\Gamma'$ with $vs=v\pi(s)$. Section 4 uses further ones.

Take independent Poisson processes of recovery marks at rate one for each $y\in V$ and of arrows $y\to ys$ at rate $\lambda a_s$ for each pair $(y,s)$. We say that an arrow *rings* at the times of its process. An *open path* moves forward in time, may follow arrows when they ring, and meets no recovery mark. For finite $A\subset V$ let $\xi_t^A$ be the set of ends at time $t$ of the open paths that start in $A$ at time zero. Then $\xi_t^{A\cup B}=\xi_t^A\cup\xi_t^B$ (additivity). The number of infected sites is dominated by a pure birth process with birth rate $\lambda|a|$ per particle, so its moments are bounded on finite time intervals. Moreover $\mathbb E_\lambda|\xi_t^A|\le|A|e^{(\lambda|a|-1)t}$.

For a function $f$ of finite subsets of $V$ put
$$
 L_\lambda f(A)=\sum_{y\in A}\big[f(A\setminus\lbrace y\rbrace )-f(A)\big]+\lambda\sum_{y\in A}\sum_{s\in S}a_s\big[f(A\cup\lbrace ys\rbrace )-f(A)\big].
$$
Suppose that $f$ changes by at most one when one site is added. Since the expected number of changes of $\xi^A$ up to time $t$ is finite, we have
$$
 \mathbb E_\lambda f(\xi_t^A)=f(A)+\int_0^t\mathbb E_\lambda L_\lambda f(\xi_u^A) du. \tag{1}
$$

For a word $r_1\cdots r_j$ in the letters, the expected number of times $t_1<\dots<t_j$ in $(0,t]$ such that the $i$-th arrow of the path $y\to yr_1\to yr_1r_2\to\cdots$ rings at $t_i$ for every $i$ is $\lambda^ja_{r_1}\cdots a_{r_j}t^j/j!$. Sum over all words of length $j$:
$$
 \mathbb E_\lambda N_j(y)=\frac{(\lambda|a|t)^j}{j!}, \tag{2}
$$
where $N_j(y)$ is the number of time-ordered sequences of $j$ rings in $(0,t]$ along a path from $y$.

**Lemma 1 (covers).** Let $p:V\to V'$ satisfy $p(ys)=p(y)s$ for all $y\in V$ and $s\in S$. Then the processes $\xi$ on $V$ from $\lbrace y\rbrace$ and $\xi'$ on $V'$ from $\lbrace p(y)\rbrace$, with the same $\lambda$, can be coupled such that $\xi'_t\subset p(\xi_t)$ for all $t$. In particular $\mathbb E_\lambda|\xi'_t|\le\mathbb E_\lambda|\xi_t|$.

*Proof.* Suppose the current states are $A\subset V$ and $B\subset p(A)$. For each $v\in B$ choose $y(v)\in A$ with $p(y(v))=v$ by a fixed rule. Let $v$ use the clocks of $y(v)$: if $y(v)$ recovers, so does $v$, and if $y(v)$ infects $y(v)s$, then $v$ infects $vs=p(y(v)s)$. The other sites of $A$ act on $A$ only. The inclusion is preserved, since $y(v)\ne y(v')$ for $v\ne v'$. Each of the two processes has its correct jump rates. ∎

For $p=\pi$ survival on $\Gamma'$ implies survival on $\Gamma$, so $c\le c'$.

**Groups.** Let $G$ be a group, and let each letter $s$ act on $G$ by right multiplication with an element $\bar s\in G$. Left translations commute with the letters. So $M_\lambda(t)=\mathbb E_\lambda|\xi_t^{\lbrace y\rbrace }|$ does not depend on $y\in G$, and $M_\lambda(t+u)\le M_\lambda(t)M_\lambda(u)$ by additivity.

**Lemma 2 (extra arrows).** On a group, for $0<\lambda\le\rho$ and $t\ge0$,
$$
 M_\lambda(t)\le M_\rho(t)\le M_\lambda(t)+(\rho-\lambda)|a|\int_0^tM_\rho(u) M_\lambda(t-u) du. \tag{3}
$$

*Proof.* Build the process at rate $\rho$ from basic arrows of rates $\lambda a_s$ and independent extra arrows of rates $(\rho-\lambda)a_s$. The basic arrows alone give the process at rate $\lambda$. This proves the first inequality. If a site is infected at time $t$ at rate $\rho$ but not at rate $\lambda$, take an open path to it and the last extra arrow on this path. The extra arrow rings at some time $u$ and starts at a site infected at rate $\rho$. After it the path uses basic arrows only. An extra arrow rings at a given infected site with total rate $(\rho-\lambda)|a|$, and the expected number of sites reached from its end by basic arrows is $M_\lambda(t-u)$. This gives the last term in (3). ∎

**Proposition 3 (sharpness).** Let $G$ be an infinite group on which the letters act by right multiplication with elements $\bar s$ that generate $G$ as a semigroup. Then $0<c(G)<\infty$, and for $\lambda>0$ the following are equivalent:
$$
 \lambda<c(G);\qquad X_\lambda=\int_0^\infty M_\lambda(t) dt<\infty;\qquad M_\lambda(T)<1\ \text{for some integer }T\ge1.
$$
Moreover there is a measure $\mu$ on the nonempty subsets $D$ of $G$, with $\mu(D\ni v)=1$ for every $v\in G$, such that the function $h(B)=\mu(D\cap B\ne\varnothing)$ of finite sets $B\subset G$ satisfies $L_{c(G)}h=0$.

*Proof.* The statement is contained in work of Swart. His Theorem 1 (2018) covers all left-invariant rates of finite total rate on a countable group, directed ones included, and $h$ is the function (2.8) in his proof. It goes back to Proposition 1.4 and Lemma 3.5 of his paper of 2009. Rates of letters with equal images add up, and a letter with trivial image has no effect. We include a version of his argument to keep this file self-contained.

*(i) $c(G)<\infty$.* There are finitely many letters and $G$ is infinite. So for every $n$ there is a word of length $n$ whose value is not the value of a shorter word. Prefixes of such words have the same property. By König's lemma there is an infinite word $r_1r_2\cdots$ all of whose prefixes have it. So the sites $v_i=\bar r_1\cdots\bar r_i$, $i\ge0$, are distinct. For $\tau>0$ call $(i,n)$ good if during $(n\tau,(n+1)\tau]$ there is no recovery mark at $v_i$ and $v_{i+1}$ and the arrow $v_i\to v_{i+1}$ rings. If $v_i$ is infected at time $n\tau$ and $(i,n)$ is good, then $v_i$ and $v_{i+1}$ are infected at time $(n+1)\tau$. The probability of being good is at least $e^{-2\tau}(1-e^{-\lambda\tau\min a_s})$. This is close to one for small $\tau$ and then large $\lambda$. The clocks used for $(i,n)$ and for $(j,m)$ are disjoint unless $n=m$ and $|i-j|\le1$. The usual contour argument for oriented percolation gives survival with positive probability.

*(ii) Subcritical rates.* If $M_\lambda(T)<1$, then $M_\lambda(nT+r)\le M_\lambda(T)^nM_\lambda(r)$, so $X_\lambda<\infty$. Conversely $M_\lambda(T)\le e^{\lambda|a|}\int_{T-1}^TM_\lambda(t) dt$, which tends to zero as $T\to\infty$ if $X_\lambda<\infty$. So the second and the third condition are equivalent. Let $\Lambda$ be the set of $\lambda>0$ that satisfy them. By (3) each $M_\lambda(T)$ is continuous and nondecreasing in $\lambda$. Hence $\Lambda=(0,c_0)$ for some $c_0\le\infty$, and $c_0\ge1/|a|$ by the bound $M_\lambda(t)\le e^{(\lambda|a|-1)t}$. For $\lambda\in\Lambda$ the process dies out, since $\mathbb P_\lambda(\xi_t\ne\varnothing)\le M_\lambda(t)\to0$. So $c_0\le c(G)<\infty$. Since $c_0\notin\Lambda$ we have $X_{c_0}=\infty$, and $X_\lambda\uparrow\infty$ as $\lambda\uparrow c_0$ by monotone convergence.

*(iii) The function $h$.* For $\lambda<c_0$ and finite $B$ put $X_\lambda(B)=\int_0^\infty\mathbb E_\lambda|\xi_t^B| dt\le|B|X_\lambda$. Condition on the first ring among the recovery marks in $B$ and the arrows that start in $B$. This gives
$$
 L_\lambda X_\lambda(B)=-|B|. \tag{4}
$$
Reverse time and all arrows. Let $\hat\xi^z$ be the reversed process started from $z$. It has arrows $v\to v\bar s^{-1}$ of rates $\lambda a_s$, and $\mathbb P_\lambda(z\in\xi_t^B)=\mathbb P_\lambda(\hat\xi_t^z\cap B\ne\varnothing)$. Sum over $z\in G$ and integrate over $t$:
$$
 h_\lambda(B):=\frac{X_\lambda(B)}{X_\lambda}=\mu_\lambda(D\cap B\ne\varnothing),\qquad
 \mu_\lambda=\frac1{X_\lambda}\int_0^\infty\sum_{z\in G}\mathbb P_\lambda(\hat\xi_t^z\in\cdot ) dt\quad\text{on nonempty sets}.
$$
Here $\mu_\lambda(D\ni v)=h_\lambda(\lbrace v\rbrace )=1$. For finite $F\subset G$ the sets $D$ that meet $F$ form a compact open subset of $\lbrace 0,1\rbrace ^G$ of $\mu_\lambda$-mass at most $|F|$. These subsets exhaust the nonempty sets. So along a sequence $\lambda_k\uparrow c_0$ the measures $\mu_{\lambda_k}$ converge vaguely on the nonempty sets to a measure $\mu$. For all finite $B$ we get $h_{\lambda_k}(B)\to h(B)=\mu(D\cap B\ne\varnothing)$, and $\mu(D\ni v)=1$. Divide (4) by $X_\lambda$ and let $\lambda=\lambda_k\uparrow c_0$. This gives $L_{c_0}h=0$.

*(iv) Rates above $c_0$.* We have $h(\varnothing)=0$, $h(\lbrace v\rbrace )=1$ and
$$
 h(B\cup\lbrace v\rbrace )-h(B)=\mu(v\in D,\ D\cap B=\varnothing)\in[0,1]. \tag{5}
$$
Let $\lambda>c_0$ and $\gamma=c_0/\lambda$. Put $R=\sum_{v\in B}[h(B)-h(B\setminus\lbrace v\rbrace )]$ and $I=\sum_{v\in B}\sum_sa_s[h(B\cup\lbrace v\bar s\rbrace )-h(B)]$. Then $L_{c_0}h=0$ says $R=c_0I$. By convexity $\gamma^{-x}-1\le(\gamma^{-1}-1)x$ and $\gamma^x-1\le-(1-\gamma)x$ for $0\le x\le1$. Hence
$$
 L_\lambda\gamma^{h}(B)\le\gamma^{h(B)}\big[(\gamma^{-1}-1)R-\lambda(1-\gamma)I\big]=0 .
$$
For the process started from one site (1) gives $\mathbb P_\lambda(\xi_t=\varnothing)\le\mathbb E_\lambda\gamma^{h(\xi_t)}\le\gamma$. So it survives with probability at least $1-c_0/\lambda>0$. Hence $c(G)\le c_0$, and so $c(G)=c_0$. ∎

By (5) we also have $h(B)\le|B|$. For undirected graphs with finitely many vertex orbits and equal rates see Section 1 of [GROWTH.md](GROWTH.md).

## 2. Proof of Theorem S

Proposition 3 and Lemma 1 give $0<c\le c'<\infty$. In this section $\xi_t$ is the process on $\Gamma$ from $\lbrace e\rbrace$ at the rate $c'$. Put $M(t)=\mathbb E_{c'}|\xi_t|$ and let $\mathcal F_t$ be generated by all clocks up to time $t$. We write $\mathbb P,\mathbb E$ for $\mathbb P_{c'},\mathbb E_{c'}$. Let $L$ and $L'$ be the operators $L_{c'}$ on $\Gamma$ and on $\Gamma'$.

**Step 1. A harmonic function on the quotient.** Apply Proposition 3 to $G=\Gamma'$ with $\bar s=\pi(s)$. We get $\mu$ and $h(B)=\mu(D\cap B\ne\varnothing)$ for finite $B\subset\Gamma'$, with $L'h=0$, $h(\lbrace v\rbrace )=1$, $h(B)\le|B|$ and (5).

**Step 2. Its lift grows when two infected sites lie in one fiber.** Put $\varphi(t)=\mathbb E h(\pi(\xi_t))$. Then $\varphi(0)=1$ and $\varphi(t)\le M(t)$. Let $A\subset\Gamma$ be finite, $B=\pi(A)$ and $n_A(v)=|A\cap\pi^{-1}(v)|$. A recovery at $x\in A$ changes $\pi(A)$ only if $n_A(\pi(x))=1$. So
$$
 L(h\circ\pi)(A)=-\sum_{v\in B: n_A(v)=1}\big[h(B)-h(B\setminus\lbrace v\rbrace )\big]+c'\sum_{v\in B}n_A(v)\sum_{s\in S}a_s\big[h(B\cup\lbrace v\pi(s)\rbrace )-h(B)\big].
$$
Subtract $L'h(B)=0$, which is the same expression with every $n_A(v)$ replaced by one, and use (5):
$$
 \begin{split}
 L(h\circ\pi)(A)&=\sum_{v: n_A(v)\ge2}\big[h(B)-h(B\setminus\lbrace v\rbrace )\big]+c'\sum_{v\in B}(n_A(v)-1)\sum_{s\in S}a_s\big[h(B\cup\lbrace v\pi(s)\rbrace )-h(B)\big]\\
 &\ge\sum_{v: n_A(v)\ge2}\mu(D\cap B=\lbrace v\rbrace ).
 \end{split}
$$
Choose $D$ by $\mu$ independently of the process. The measure $\mu$ is $\sigma$-finite, so Fubini's theorem applies. By (5) we may use (1), and
$$
 \varphi(t)\ge1+\int_0^tg(u) du,\qquad
 g(u)=(\mathbb P\times\mu)\big(D\cap\pi(\xi_u)=\lbrace v\rbrace \text{ for some }v\text{ with }|\xi_u\cap\pi^{-1}(v)|\ge2\big). \tag{6}
$$
In particular $\varphi\ge1$.

**Step 3. Typical intersections are small.** For $v,w\in\Gamma'$ let $d(v,w)$ be the *directed* distance, that is, the least $n$ such that $w=v\pi(r_1)\cdots\pi(r_n)$ with $r_i\in S$. This is the least number of arrows that lead from $v$ to $w$. It need not be symmetric. In what follows the first argument is always the projection of an infected site. At most $|S|^n$ sites $w$ have $d(v,w)=n$. Put $\theta=1/(2|S|)$. Then $\sum_{w\in\Gamma'}\theta^{d(v,w)}\le\sum_{n\ge0}2^{-n}=2$ for every $v$. For finite $A\subset\Gamma$ and $D\subset\Gamma'$ put
$$
 Z(A,D)=\sum_{x\in A}\sum_{y\in D}\theta^{d(\pi(x),y)} .
$$
Since $\mu(D\ni y)=1$ for each $y$, the integral of $Z(\xi_{t_0},D)$ under $\mathbb P\times\mu$ is at most $2M(t_0)$ for every time $t_0\ge0$. The event $J_{t_0}=\lbrace \pi(\xi_{t_0})\cap D\ne\varnothing\rbrace$ has mass $\varphi(t_0)\ge1$ under $\mathbb P\times\mu$. So if $M(t_0)\le m$, then by Markov's inequality
$$
 (\mathbb P\times\mu)\big(J_{t_0}\cap\lbrace Z(\xi_{t_0},D)\le4m\rbrace \big)\ge1-\frac{2m}{4m}=\frac12. \tag{7}
$$

**Step 4. Finite energy.** Let $t_0\ge0$ and let $D\subset\Gamma'$ be a fixed nonempty set. We claim that on the event $\pi(\xi_{t_0})\cap D\ne\varnothing$
$$
 \mathbb P\big(\pi(\xi_{t_0+1})\cap D=\lbrace v\rbrace \text{ for some }v\text{ with }|\xi_{t_0+1}\cap\pi^{-1}(v)|\ge2\ \big|\ \mathcal F_{t_0}\big)\ \ge\ \varepsilon_0 e^{-\kappa Z(\xi_{t_0},D)}. \tag{8}
$$

Let $A=\xi_{t_0}$. Choose $x\in A$ with $v=\pi(x)\in D$ by a fixed rule. Put $u_0=x$, $u_i=u_{i-1}s_i$ for $1\le i\le\ell$, and $U=\lbrace u_0,\dots,u_\ell\rbrace$. These sites are distinct, since otherwise a shorter word would represent the same element of $N\setminus\lbrace e\rbrace$. Moreover $\pi(u_\ell)=v$. Let $F$ be the following event for the clocks in $(t_0,t_0+1]$.

* In $(t_0,t_0+\frac12]$ there is no recovery mark on $U$. For $1\le i\le\ell$ the arrow $u_{i-1}\to u_i$ rings at least once in the $i$-th of $\ell$ consecutive intervals of length $1/(2\ell)$.
* In $(t_0+\frac12,t_0+1]$ none of these $\ell$ arrows rings. There is no recovery mark at $u_0$ and $u_\ell$, and at least one at each of $u_1,\dots,u_{\ell-1}$.
* No other arrow that starts or ends in $U$ rings in $(t_0,t_0+1]$.

The recovery marks contribute the factor $e^{-(\ell+1)/2} e^{-1} (1-e^{-1/2})^{\ell-1}$ and the prescribed rings contribute the product in the definition of $\varepsilon_0$. The arrows that start in $U$ have total rate $(\ell+1)b$, and so have the arrows that end in $U$. So the required silence has probability at least $e^{-2(\ell+1)b}$. These three requirements are independent, hence $\mathbb P(F\mid\mathcal F_{t_0})\ge\varepsilon_0$.

On $F$ all of $U$ is infected at time $t_0+\frac12$. Afterwards $u_1,\dots,u_{\ell-1}$ recover and nothing in $U$ is infected again. So $\xi_{t_0+1}\cap U=\lbrace u_0,u_\ell\rbrace$. On $F$ no arrow leads from $U$ to its complement. So $\xi_{t_0+1}\setminus U$ consists of the ends of the open paths that start in $A\setminus U$ at time $t_0$ and avoid $U$.

For $x'\in A\setminus U$ and $y\in D$ let $E(x',y)$ be the event that no open path from $x'$ at time $t_0$ to $\pi^{-1}(y)$ at time $t_0+1$ avoids $U$. Let $q$ be the conditional probability of its complement given $\mathcal F_{t_0}$. With probability $\int_0^1e^{-(1+b)r} dr=q_0$ the site $x'$ recovers before time $t_0+1$ and before any of its arrows rings. So $q\le1-q_0$. On the other hand every path from $x'$ to $\pi^{-1}(y)$ has at least $d=d(\pi(x'),y)$ arrows. By (2)
$$
 q\le\sum_{j\ge d}\frac{b^j}{j!}\le\theta^d\sum_{j\ge d}\frac{(b/\theta)^j}{j!}\le\theta^d e^{2|S|b}.
$$
By convexity $-\log(1-q)\le q \log(1/q_0)/(1-q_0)$ for $0\le q\le1-q_0$. So
$$
 \mathbb P(E(x',y)\mid\mathcal F_{t_0})=1-q\ge\exp\big(-\kappa \theta^{d(\pi(x'),y)}\big).
$$
Each $E(x',y)$ is a decreasing event in the arrows and an increasing event in the recovery marks. By the Harris inequality finitely many of them are positively correlated. Take the limit over finite subsets of $D$. The intersection $E$ of all $E(x',y)$ satisfies $\mathbb P(E\mid\mathcal F_{t_0})\ge e^{-\kappa Z(A,D)}$. The event $F$ depends only on the recovery marks on $U$ and the arrows that start or end in $U$. The event $E$ depends only on the other clocks. So they are independent given $\mathcal F_{t_0}$, and $\mathbb P(F\cap E\mid\mathcal F_{t_0})\ge\varepsilon_0e^{-\kappa Z(A,D)}$. On $F\cap E$ the only point of $\pi(\xi_{t_0+1})$ in $D$ is $v$, and the two sites $u_0\ne u_\ell$ over $v$ are infected. This proves (8).

**Step 5. Conclusion.** Let $t\ge1$ and suppose $M(u)\le m$ for $0\le u\le t$. Integrate (8) with $t_0=u-1$ over the set in (7). This gives $g(u)\ge\frac12\varepsilon_0e^{-4\kappa m}$ for $1\le u\le t$. By (6)
$$
 M(t)\ge\varphi(t)\ge1+\tfrac12\varepsilon_0e^{-4\kappa m}(t-1). \tag{9}
$$

*Proof of (b).* Take $m=\sup_{0\le u\le t}M(u)$. Then $m\ge\frac12\varepsilon_0e^{-4\kappa m}(t-1)$. Since $m\le e^m$, we get $e^{(1+4\kappa)m}\ge\frac12\varepsilon_0(t-1)$. Take logarithms.

*Proof of (a).* Let $\delta=c'-c\ge0$. By (3) with $\lambda=c$ and $\rho=c'$ we have $M(t)\le M_0+\delta|a|M_0\int_0^tM(u) du$. So $M(t)\le M_0e^{\delta|a|M_0t}$ by Gronwall's inequality. Put $T=1+2M_0/\varepsilon$. If $\delta|a|M_0T\le\log2$, then $M\le2M_0$ on $[0,T]$, and (9) with $m=2M_0$ and $t=T$ gives
$$
 2M_0\ge M(T)\ge1+\varepsilon(T-1)=1+2M_0 ,
$$
a contradiction. So $\delta>\log2/(|a|M_0T)$. ∎

## 3. Groups with a bounded critical mean

Let $r(\lambda)=\lim_{t\to\infty}t^{-1}\log M_\lambda(t)$ be the growth rate of the mean on $\Gamma$. The limit exists by submultiplicativity. We always have $r(c)=0$. This is known, see Theorem 0 (b) and (d) of Sturm and Swart. Here is a short proof. Proposition 3 gives $M_c(T)\ge1$ for all integers $T\ge1$, so $r(c)\ge0$. For the other direction let $\lambda<c$ and $\sigma=c/\lambda$. Then $r(\lambda)<0$, again by Proposition 3. Extra recovery marks at rate $1-1/\sigma$ leave a given open path of duration $t$ open with probability $e^{-(1-1/\sigma)t}$. So with arrow rates $\lambda a_s$ and recovery rate $1/\sigma$ the growth rate is at most $r(\lambda)+1-1/\sigma<1-1/\sigma$. Speeding up time by the factor $\sigma$ gives the process with arrow rates $ca_s$ and recovery rate one. So $r(c)\le\sigma-1$, and $\sigma\to1$ as $\lambda\uparrow c$.

In the following cases $M_0<\infty$ for every $S$ and all weights as in Section 0.

* **Acylindrically hyperbolic groups.** The setting of [ACYLINDRICAL.md](ACYLINDRICAL.md) is the one used here. The first inequality in display (7) of its Section 3 says that $\sum_x\mathbb P_\lambda(x\in\xi_t)\le C$ for all $t$ at any parameter with growth rate zero. The left side is $M_\lambda(t)$, and $r(c)=0$. So $M_0\le C$. The paragraph after (7) there also shows that $c$ is the only zero of the growth rate. The bound comes from $\alpha|A|\le h(A)\le|A|$ for the harmonic function $h$ on $\Gamma$, display (4) in Section 2 of [HYPER-EIGEN.md](HYPER-EIGEN.md).
* **Groups with infinitely many ends**, for example free products of two infinite finitely generated groups. Display (2) in Section 3 of [ENDS.md](ENDS.md) gives $M_\lambda(t)\le e^{r(\lambda)t}/\alpha$ at every rate, with $\alpha>0$ depending on the rate. At the rate $c$ this is $M_0\le1/\alpha$.
* **Groups with a finite-index subgroup that maps onto an acylindrically hyperbolic group**, for example $F_2\times K$ with $K$ finitely generated. The theorem in [ACYL-QUOTIENT.md](ACYL-QUOTIENT.md) says that the matrix $P_t(x,y)=\mathbb P_c(y\in\xi_t^{\lbrace x\rbrace })$ has operator norm on $\ell^2$ tending to zero. Since $r(c)=0$, the hypothesis $\Vert P_T\Vert ^2<e^{r(c)T}$ of [EIGEN.md](EIGEN.md) holds for large $T$. Section 2 there gives $M_c(t)\le1/\alpha$, see the end of the proof of its display (3).

For Corollary N we need $\Gamma=H\ast\mathbb Z$ with $H$ infinite. The second item applies. The first one applies too, because $\Gamma$ acts on the Bass–Serre tree of the free product with trivial edge stabilizers. Indeed let $g$ move two vertices $x,y$ at distance more than $2R+2$ by at most $R$ each. Let $f$ be an edge of $[x,y]$ whose ends have distance more than $R$ from $x$ and $y$. Then $f$ lies on $[gx,gy]$, so $f=gf'$ for an edge $f'$ of $[x,y]$ at most $R$ steps away from $f$. Since $f'$ determines $g$, there are at most $2R+1$ such $g$. So the action is acylindrical. It has unbounded orbits and $\Gamma$ is not virtually cyclic, so it is non-elementary by Theorem 1.1 of Osin's paper.

## 4. Proof of Corollary N

A sequence of rational numbers is *computable* if an algorithm computes its $k$-th term from $k$. A real number $x$ is *computable* if there is a computable sequence of rational numbers $x_k$ with $|x_k-x|\le2^{-k}$.

**The groups $\Gamma_w$.** Let $H=\langle X\mid R\rangle$ with $X$ and $R$ finite. Finite groups have decidable word problem, so $H$ is infinite. Let $\tau$ generate the factor $\mathbb Z$. Then $\Gamma=\langle X,\tau\mid R\rangle$. For a word $w$ in $X^{\pm1}$ let $\Gamma_w$ be the quotient of $\Gamma$ by the normal closure of $w$, with the image rates. It is the free product of a quotient of $H$ with $\mathbb Z$, so it is infinite. Since $H$ embeds into $\Gamma$, Section 3 and Theorem S(a) give
$$
 w=1\text{ in }H\ \Rightarrow\ c(\Gamma_w)=c(\Gamma),\qquad
 w\ne1\text{ in }H\ \Rightarrow\ c(\Gamma_w)>c(\Gamma). \tag{10}
$$
The second implication also follows from Corollary 3 (a) of [STRICT.md](STRICT.md), whose proof is complete there and does not use Section 3. With it Corollary N needs only Section 1, the rest of this section and that file.

**Partial Cayley graphs.** Let $W$ be the set of finite words in the letters $S$, including the empty word $\varnothing$. Let $W_n$ be the set of words of length $|u|\le n$, and let $\bar u\in\Gamma_w$ be the value of $u\in W$. Fix for each $s\in S$ a word in $X^{\pm1},\tau^{\pm1}$ that represents it. By substitution and enumeration of the consequences of the relators $R\cup\lbrace w\rbrace$, one algorithm with input $w$ lists all pairs $(u_1,v_1),(u_2,v_2),\dots$ of words in $W$ with $\bar u_i=\bar v_i$.

Let $\approx_n$ be the smallest equivalence relation on $W_n$ such that $u_i\approx_nv_i$ whenever $i\le n$ and $u_i,v_i\in W_n$, and such that $u\approx_nv$ with $|u|,|v|<n$ implies $us\approx_nvs$ for all $s\in S$. It is found in finitely many steps, and $u\approx_nv$ implies $\bar u=\bar v$. Let $[u]$ be the class of $u$. If a class $K$ contains a word $u$ with $|u|<n$, put $Ks=[us]$. This does not depend on the choice of $u$. If $K$ contains only words of length $n$, attach a free tree to $K$: add new points $Kr$ for all nonempty $r\in W$ and put $(Kr)s=K(rs)$. So the letters act on a set $Q_n$. Put $o=[\varnothing]$, and write $ou$ for the point reached from $o$ by the letters of $u\in W$. Then $ou=[u]$ for $u\in W_n$. The map $p:Q_n\to\Gamma_w$ with $p([u])=\bar u$ and $p(Kr)=p(K)\bar r$ satisfies $p(ys)=p(y)\bar s$.

**Approximation from below, uniformly in $w$.** Let $\lambda>0$ be rational and $n,j,T\ge1$ integers. Consider the process on $Q_n$ from $\lbrace o\rbrace$ that uses only the arrows starting at points $ou$ with $|u|<j$. It lives on the finite set $\lbrace ou:|u|\le j\rbrace$. Let $m_{n,j}(\lambda,T)$ be its expected number of infected sites at time $T$. It is computed from the exponential of a finite matrix with rational entries. Put $\beta_j(\lambda,T)=\sum_{i>j}(\lambda|S|T)^i/i!$. The $i$-th arrow of a path from $o$ starts at a point $ou$ with $|u|=i-1$. So a site infected in the full process on $Q_n$ but not in the restricted one is reached only by open paths with more than $j$ arrows. By Lemma 1 and (2)
$$
 \mathbb E^{\Gamma_w}_\lambda|\xi_T|\ \le\ \mathbb E^{Q_n}_\lambda|\xi_T|\ \le\ m_{n,j}(\lambda,T)+\beta_j(\lambda,T). \tag{11}
$$
Fix $j$. For all large $n$ every pair of words of length at most $j$ with the same value in $\Gamma_w$ is among the first $n$ listed pairs. Then two words of length at most $j$ lead from $o$ to the same point of $Q_n$ exactly if they have the same value in $\Gamma_w$. So $m_{n,j}(\lambda,T)$ equals the corresponding number for the process on $\Gamma_w$ restricted in the same way, which is at most $\mathbb E^{\Gamma_w}_\lambda|\xi_T|$. Since $\beta_j(\lambda,T)\to0$ as $j\to\infty$, the infimum of the right side of (11) over $n$ and $j$ equals the left side. By Proposition 3
$$
 \lambda<c(\Gamma_w)\iff m_{n,j}(\lambda,T)+\beta_j(\lambda,T)<1\ \text{ for some integers }n,j,T\ge1. \tag{12}
$$
The left side of the inequality in (12) is a computable real number, by one algorithm with input $w,\lambda,n,j,T$. So if the inequality holds, a finite computation confirms it. Run all these computations in parallel. Let $l_k(w)$ be the largest $\lambda$ confirmed within $k$ steps, or $0$ if there is none. Then $l_1(w)\le l_2(w)\le\cdots$ are rational numbers with limit $c(\Gamma_w)$, computed by one algorithm with input $w$ and $k$. The empty word $w$ gives the first assertion of Corollary N.

**No approximation from above.** Suppose $x_1\ge x_2\ge\cdots$ is a computable sequence of rational numbers with limit $c(\Gamma)$. Given a word $w$ in $X^{\pm1}$, run two searches in parallel.

* Enumerate the consequences of $R$ in the free group on $X$ until $w$ appears.
* Compute $l_k(w)$ and $x_k$ for $k=1,2,\dots$ until $l_k(w)>x_k$.

If $w=1$ in $H$, the first search stops. The second one does not, since $l_k(w)\le c(\Gamma_w)=c(\Gamma)\le x_k$. If $w\ne1$ in $H$, the first search does not stop. The second one does, since the limit $c(\Gamma_w)$ of $l_k(w)$ is larger than the limit $c(\Gamma)$ of $x_k$ by (10). So the two searches decide the word problem of $H$, a contradiction.

If $c(\Gamma)$ were computable, with rational numbers $y_k$ such that $|y_k-c(\Gamma)|\le2^{-k}$, then $\min_{i\le k}(y_i+2^{-i})$ would be a computable nonincreasing sequence of rational numbers with limit $c(\Gamma)$. Real algebraic numbers are computable, so $c(\Gamma)$ is transcendental. ∎

## 5. What is not claimed

* Section 3 contains no amenable group. For amenable groups (a) needs a bounded critical mean from elsewhere. This is known, for example, for $\Gamma=\mathbb Z^d$ with $d>4$, $S=\lbrace x:0<\Vert x\Vert _\infty\le K\rbrace$, equal weights and $K$ large (van der Hofstad and Sakai). For general groups this file proves only (b). The strict inequality for all finitely generated groups, and for $\mathbb Z^{d+1}$ and $\mathbb Z^d$, is in [STRICT.md](STRICT.md).
* In Corollary N the obstruction comes from the word problem. The balls of this Cayley graph are not computable. We do not construct a transitive graph with computable balls and noncomputable threshold.
* The bounded critical means in Section 3 are taken from other files in this folder. They have not had outside review either. The same holds for [STRICT.md](STRICT.md). The proofs of Theorem S and, with Section 3, of Corollary N do not use it.
* The lower bound for $c'-c$ is explicit in terms of $c'$, $M_0$, the weights and the word $s_1\cdots s_\ell$. In general $c'$ and $M_0$ are not known. The bound is extremely small, because it contains the factor $e^{-8\kappa M_0}$ where $M_0\ge1$, and $\kappa\ge e^{2|S|}$ since $b=c'|a|\ge1$ by part (ii) of the proof of Proposition 3. We do not claim that the logarithm in (b) is the right order.
* Nothing is said about local survival.

## 6. Sources

* S. Martineau and F. Severo, *Strict monotonicity of percolation thresholds under covering maps*, Ann. Probab. 47 (2019) 4116–4136, [arXiv:1803.09686](https://arxiv.org/abs/1803.09686). Corollary 2.2 there is the strict inequality for quotients by free group actions. It concerns Bernoulli percolation. The proof above does not follow theirs.
* C. Bodart and D. Osin, *Finitely presented groups with transcendental spectral radius*, Groups Geom. Dyn. 20 (2026) 1227–1243, [doi:10.4171/ggd/1014](https://doi.org/10.4171/ggd/1014), [arXiv:2404.17840](https://arxiv.org/abs/2404.17840). Section 3 of version 3 describes the method for other parameters of groups $H\ast\mathbb Z$. It does not treat the contact process.
* M. Aizenman and G. Grimmett, *Strict monotonicity for critical points in percolation and ferromagnetic models*, J. Statist. Phys. 63 (1991) 817–835.
* C. Bezuidenhout and G. Grimmett, *Exponential decay for subcritical contact and percolation processes*, Ann. Probab. 19 (1991) 984–1009.
* M. Aizenman and P. Jung, *On the critical behavior at the lower phase transition of the contact process*, ALEA 3 (2007) 301–320, Theorem 1.2 in [arXiv:math/0603227](https://arxiv.org/abs/math/0603227).
* A. Sturm and J. M. Swart, *Subcritical contact processes seen from a typical infected site*, Electron. J. Probab. 19 (2014), no. 53, 1–46, Theorem 0 and Appendix A in [arXiv:1110.4777](https://arxiv.org/abs/1110.4777).
* J. M. Swart, *The contact process seen from a typical infected site*, J. Theoret. Probab. 22 (2009) 711–740, [arXiv:math/0507578](https://arxiv.org/abs/math/0507578).
* J. M. Swart, *A simple proof of exponential decay of subcritical contact processes*, Probab. Theory Relat. Fields 170 (2018) 1–9, Theorem 1 and formula (2.8) in [arXiv:1603.09142](https://arxiv.org/abs/1603.09142).
* D. Osin, *Acylindrically hyperbolic groups*, Trans. Amer. Math. Soc. 368 (2016) 851–888, Theorem 1.1 in [arXiv:1304.1246](https://arxiv.org/abs/1304.1246).
* P. S. Novikov, *On the algorithmic unsolvability of the word problem in group theory*, Trudy Mat. Inst. Steklov. 44 (1955) 3–143. W. W. Boone, *The word problem*, Proc. Nat. Acad. Sci. 44 (1958) 1061–1065.
* R. van der Hofstad and A. Sakai, *Gaussian scaling for the critical spread-out contact process above the upper critical dimension*, Electron. J. Probab. 9 (2004) 710–769, Theorem 1.1 in [arXiv:math/0402049](https://arxiv.org/abs/math/0402049). At $k=0$ it says that the critical mean converges to a finite constant.
