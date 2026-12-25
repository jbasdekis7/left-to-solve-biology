# The lifetime test succeeds in a box of polynomial size above the threshold

Checked inside the project by a second reader. No outside review yet.

By @jbasdekis7 with Claude Code (Claude Opus 5.6) and subagents, 25 December 2026.

For a fixed infection rate above the critical rate it is known that the contact process in a large cube lives for a time exponential in the volume (T. S. Mountford 1999, see Section 7). That theorem gives no control of the size of the cube as the rate approaches the critical rate. Here we prove a weaker lower bound for the lifetime which is uniform: at distance $\delta$ above the critical rate it holds in all cubes of side at least $C\delta^{-M}$. The proof is a block construction in the tradition of C. Bezuidenhout and G. Grimmett (1990). The seeds come from [polynomial.md](polynomial.md). The second-moment step in that construction has a close precedent in percolation, due to Yu Feng, see Section 7. Together with the criterion in [LIFETIME.md](LIFETIME.md) this gives upper approximations to the critical rate from one finite Markov chain, with a power-law bound for the error. The power is astronomically small, so this is not a practical method.

The proof uses three other files of this folder: [LIFETIME.md](LIFETIME.md), Sections 1 to 3 of [polynomial.md](polynomial.md), and Section 1 of [networks/GROWTH.md](networks/GROWTH.md). They have had no outside review either.

## 1. Setting and results

Let $d\ge2$. In the contact process on $\mathbb Z^d$ with rate $\lambda>0$ an infected site recovers at rate $1$ and infects each of its $2d$ neighbors at rate $\lambda$. Every site carries recovery marks at the times of a Poisson process of rate $1$. Every ordered pair $(x,y)$ of neighbors carries arrows from $x$ to $y$ at the times of a Poisson process of rate $\lambda$. All these processes (the *clocks*) are independent. An *infection path* goes up in time, meets no recovery mark, and may step along arrows. The process *confined to* a set $V$ uses only the clocks *internal to* $V$: the recovery marks at sites of $V$ and the arrows with both ends in $V$. Disjoint sets have disjoint families of internal clocks.

The process *survives* if from one infected site it has positive probability never to die out. The critical rate $c=c(\mathbb Z^d)$ is the infimum of the rates with survival. We use $1/(2d)\le c\le2$. The lower bound holds because the mean number of infected sites grows at most like $e^{(2d\lambda-1)t}$. For the upper bound, $c(\mathbb Z^d)\le c(\mathbb Z)$ by inclusion, and $c(\mathbb Z)\le2$ by R. Holley and T. M. Liggett (1978).

For $n\ge2$ let $\sigma_n$ be the extinction time of the process confined to the cube $[0,n)^d$ of $n^d$ sites and started with all sites infected. Its mean $E_\lambda\sigma_n$ is finite and nondecreasing in $\lambda$. Put
$$
 L_n(\lambda)=2^{59}d^44^d\frac{n^{2d}}{\lambda},\qquad
 L_n^*=L_n\Big(\frac1{2d}\Big)=2^{60}d^54^dn^{2d}.
$$

**Theorem 1 of [LIFETIME.md](LIFETIME.md), for $d\ge2$.** If $E_\lambda\sigma_n\ge L_n(\lambda)$ for one $n\ge2$, then the process survives on the tube $\mathbb Z\times[0,3n-2)^{d-1}$, and $\lambda>c(\mathbb Z^d)$. (The exponent $\max(2d,d+2)$ in that file equals $2d$ for $d\ge2$.)

So $E_\lambda\sigma_n\ge L_n(\lambda)$ is a test for $\lambda>c$ which is never wrong. The next theorem says when it succeeds.

**Theorem 1.** Let $d\ge2$. There are finite constants $C$ and $M$, which depend only on $d$ and can be computed from the proof, such that for all $0<\delta\le1$ and all integers $n\ge C\delta^{-M}$
$$
 E_{c+\delta}\sigma_n\ \ge\ e^{\sqrt n}\ \ge\ L_n^*\ \ge\ L_n(c+\delta).
$$

**Corollary 2 (approximation from above).** For every $n\ge2$ the equation $E_\lambda\sigma_n=L_n(\lambda)$ has exactly one solution $\lambda_n>0$. The process survives at rate $\lambda_n$ on the tube $\mathbb Z\times[0,3n-2)^{d-1}$, and
$$
 c(\mathbb Z^d)\ <\ \lambda_n\ \le\ c(\mathbb Z^d)+C'n^{-1/M}\qquad(n\ge2)
$$
with a finite constant $C'$ that depends only on $d$.

Here $E_\lambda\sigma_n$ is a rational function of $\lambda$ with rational coefficients. It is obtained from a linear system indexed by the nonempty subsets of the cube. For $d\ge2$ the number $\lambda_n$ is the one in Corollary 4 of [LIFETIME.md](LIFETIME.md). The convergence $\lambda_n\to c$ is proved there from the theorem of Mountford, without a rate. The proof here does not use that theorem.

**Corollary 3 (two regimes).** If $\lambda\le c$, then $E_\lambda\sigma_n<L_n(c)\le L_n^*$ for all $n\ge2$. If $\lambda=c+\delta$ with $0<\delta\le1$, then $E_\lambda\sigma_n\ge e^{\sqrt n}$ for all $n\ge C\delta^{-M}$.

**The size of $M$.** The exponent $M$ is astronomically large. For $d=2$ the proof below gives a value above $10^{10^7}$, see Section 6. The statement is that some power of $1/\delta$ is enough. It says nothing useful about boxes that a computer can treat.

**Plan.** Section 2 shows that a seed construction of [polynomial.md](polynomial.md), written there at the critical rate, holds at every rate. Section 3 finds a scale $R\le(3/\delta)^{M_1}$ at which it can be used at rate $c+\delta$. Section 4 shows that the infection crosses a $K\times K$ array of seeds except with probability $e^{-2K}$. In Section 5 the infection crosses the array back and forth about $e^K$ times, so it lives long.

## 2. Seeds that can be steered, at every rate

For $R\ge0$ let $Q_R=[-R,R]^d\cap\mathbb Z^d$, and for $R\ge1$ let $\partial Q_R$ be the set of its sites of maximum norm $R$. Write $|\cdot|$ for the maximum norm. For a rate $\lambda>0$ let $\pi(R)=\pi_\lambda(R)$ be the probability that the process started from the single site $0$ ever infects a site of $\partial Q_R$. Put $\pi(0)=1$ and
$$
 F(R)^2=F_\lambda(R)^2=\frac1R\sum_{s=0}^{R-1}\pi_\lambda(s)^2\qquad(R\ge1).
$$
The infection moves by unit steps, so $\pi$ is nonincreasing. Hence $F$ is nonincreasing and $\pi(R)\le F(R)$.

**Proposition 4.** Let $d\ge2$ and $0<q<1/2$. There are an integer $C_0\ge10^5d$ and a number $0<\kappa\le1/2$, which depend only on $d$ and $q$, with the following property for **every** rate $\lambda>0$. Suppose that an integer $R\ge1$ satisfies, with $D=C_0R$,
$$
 F_\lambda(R)\le2\pi_\lambda(R)\qquad\text{and}\qquad\pi_\lambda(D)>(1-\kappa)\pi_\lambda(R). \tag{1}
$$
Then there is a family $\mathfrak S$ of nonempty subsets of $Q_R$ with $Q_R\in\mathfrak S$ such that the following holds. Let $b\in\mathbb Z^d$, $z\in b+Q_{2D}$, $B\in\mathfrak S$, and let $b'=b+4De$ with a unit vector $e\in\lbrace\pm e_1,\ldots,\pm e_d\rbrace$. The process confined to $b+Q_{(10+20d)D}$ and started from $z+B$ contains at some finite time a set $z'+B'$ with $z'\in b'+Q_{2D}$ and $B'\in\mathfrak S$, with probability at least $1-q$.

**What is taken from [polynomial.md](polynomial.md).** That file defines $\pi$ at the rate $c$ and uses the construction to exclude (1) at that rate, for suitable constants. We need the construction itself at rates above $c$, where (1) does occur. The following list goes through Sections 1 to 4 of that file. In every item $\pi$ and $F$ are now taken at the rate $\lambda$ under consideration.

| Part of polynomial.md | Used here | What it needs about the rate |
|---|---|---|
| Section 1, choice of $\alpha$, patches, types of seeds | yes | nothing |
| Section 1, from the failure of (1) there to (2) there | yes | only the two inequalities (1) above, and $\pi(R)>0$ |
| Section 1, all types of one symmetry orbit | yes | nothing (lattice symmetry) |
| Section 2, one band (second moment) | yes | only $F(R)\le2\pi(R)$ and $\pi(0)=1$ |
| Section 2, combining the bands | yes | nothing (independence of unexposed clocks) |
| Section 3, steering by at most $1+8d$ displacements, confinement | yes | nothing (geometry, strong Markov property) |
| Section 3, last paragraph, from the words "Each success is an increasing union" on: a time horizon $H$ and a rate $c'<c$ | no | |
| Section 4, survival at $c'<c$ as a contradiction | no | this is the only place where the rate must be $c$ |

*Proof of Proposition 4.* We repeat the argument with its constants, so that the claims in the list can be checked.

*Constants.* Put $\alpha=1/(1000d)$ and $\eta=q/(2(1+8d))$. Let $J=J(\alpha,d)$ be a bound for the number of patches below. Put $\kappa=\eta^J/2$ and $\zeta=1/(448J^2)$, let $N$ be an integer with $(1-\zeta)^N\le\eta$, and let $C_0$ be an integer with $\alpha C_0\ge4N+100$. No constant depends on $\lambda$ or $R$. We have $\alpha D\ge(4N+100)R\ge100$ and $C_0\ge10^5d$.

*Patches and types.* Cover $\partial Q_D$ by at most $J$ sets $P_v=\partial Q_D\cap(v+Q_{\lfloor\alpha D\rfloor})$, $v\in\partial Q_D$, such that the set of centers $v$ is invariant under signed permutations of the coordinates. Grids with spacing $\lfloor\alpha D\rfloor$ on the faces, together with their images, do this with a number $J$ that depends only on $\alpha$ and $d$. For $B\subset Q_R$ let $p_v(B)$ be the probability that the process confined to $Q_D$ and started from $B$ ever infects a site of $P_v$. The set $B$ is a *seed of type* $v$ if $p_v(B)\ge1-\eta$. This property is increasing in $B$, and $B\ne\varnothing$ since $\eta<1$.

*Seeds occur.* Start from the site $0$, let $\tau$ be the first time at which $\partial Q_R$ is hit, and let $B=\xi_\tau\subset Q_R$. This depends only on clocks internal to $Q_R$. Given $\tau<\infty$, the conditional probability that $\partial Q_D$ is never hit is $1-\pi(D)/\pi(R)<\kappa$ by (1). For fixed $B$ the events that $P_v$ is not hit are decreasing, so by positive association the probability from $B$ not to hit $\partial Q_D$ is at least $\prod_v(1-p_v(B))$. This is at least $\eta^J=2\kappa$ if $B$ has no type. So given $\tau<\infty$ the set $B$ has no type with probability at most $1/2$. Hence for some $v_*$
$$
 P(\tau<\infty,\ \xi_\tau\text{ is a seed of type }v_*)\ \ge\ \frac{\pi(R)}{2J}. \tag{2}
$$
By symmetry (2) holds for every $v$ in the orbit $\mathcal V$ of $v_*$ under signed permutations of the coordinates. Let $\mathfrak S$ be the family of all seeds of types in $\mathcal V$. By (2) and $\pi(R)>0$ each of these types has a seed. Types are increasing properties, so $Q_R\in\mathfrak S$.

*One displacement.* Let $v,w\in\mathcal V$ and let $B$ be a seed of type $v$. We claim: with probability at least $1-2\eta$ the process confined to $Q_{2D}$ and started from $B$ contains at some time a set $y+B'$ with $|y-v|\le2\alpha D$, where $B'$ is a seed of type $w$.

Follow the process confined to $Q_D$. It starts at distance at least $D-R>2\alpha D$ from $v$. To reach $P_v$ it must hit, one after the other, all the surfaces $\lbrace x:|x-v|=\rho\rbrace$ with integers $\lfloor\alpha D\rfloor<\rho\le\lfloor2\alpha D\rfloor$. At the first contact with such a surface, at a site $y$, start a *trial*: the experiment (2) for the type $w$ from $y$ with the future clocks internal to $y+Q_R$. A successful trial gives what we want, inside $Q_{2D}$.

Take $N$ bands of $R$ consecutive radii, with largest radii $\lfloor2\alpha D\rfloor-4jR$, $0\le j<N$. They fit since $\alpha D\ge(4N+100)R$. The trial cubes of a band lie in its annulus enlarged by $R$ on both sides, and these enlarged annuli are disjoint. Condition on everything seen up to the end of the previous bands, including the whole future of the clocks internal to their enlarged annuli. Let $X$ be the number of successful trials in the current band. If all contacts of the band occur with conditional probability at least $1/2$, then (2) gives
$$
 EX\ \ge\ \frac{R\pi(R)}{4J}.
$$
If the radii of two trials differ by $s\ge1$, put $r=\lfloor s/3\rfloor$. Both trials can only succeed if both single infections reach distance $r$ from their start. This concerns cubes of radius $r$ in disjoint annuli, since $2r<s$, and has probability at most $\pi(r)^2$. As $RF(R)^2\ge\pi(0)^2=1$,
$$
 EX^2\ \le\ R+2R\sum_{s=1}^{R-1}\pi(\lfloor s/3\rfloor)^2\ \le\ R+6R^2F(R)^2\ \le\ 7R^2F(R)^2\ \le\ 28R^2\pi(R)^2 .
$$
By the Cauchy–Schwarz inequality $P(X>0)\ge(EX)^2/EX^2\ge\zeta$. So the conditional probability that all contacts of the band occur and no trial succeeds is at most $1-\zeta$. This is also true if all contacts occur with conditional probability below $1/2$. Multiplying over the bands, all contacts occur without any success with probability at most $(1-\zeta)^N\le\eta$. The set $P_v$ is missed with probability at most $\eta$. This proves the claim. The order in which clocks are exposed is described in detail in Section 2 of [polynomial.md](polynomial.md). It uses only that after a stopping time the clocks not yet exposed are fresh.

*Steering.* Let $b,b',z,B$ be as in the proposition and let $v\in\mathcal V$ be a type of $B$. The coordinates of $b'-z-v$ have absolute value at most $4D+2D+D=7D$. Round them to nearest multiples of $2D$. The error is at most $D$ and the rounded coordinates have absolute value at most $8D$. Since $v_*\in\partial Q_D$, the orbit $\mathcal V$ contains for each $i$ and each sign a vector with $i$-th coordinate $\pm D$, and also the vector with the same $i$-th coordinate and all others negated. Their sum is $\pm2De_i$. So the rounded vector is a sum $w_1+\cdots+w_m$ of $m\le8d$ vectors in $\mathcal V$. Apply the claim $1+m$ times, from the first observed seed each time: the first displacement is $v$ and asks for a seed of type $w_1$, the next one is $w_1$ and asks for type $w_2$, and so on. The last one asks for a seed of a fixed type in $\mathcal V$. All steps succeed with probability at least $1-(1+8d)2\eta=1-q$. The last center $z'$ satisfies
$$
 |z'-b'|\ \le\ D+(1+8d)2\alpha D\ <\ 2D .
$$
All paths stay within distance $2D+8d(1+2\alpha)D+2D\le(10+20d)D$ of $b$. $\square$

## 3. A usable scale above the critical rate

Let $\rho_\lambda$ be the probability that the process started from one site survives. We use the known linear lower bound
$$
 \rho_\lambda\ \ge\ 1-\frac c\lambda\qquad(\lambda>c). \tag{3}
$$
A proof is in Section 1 of [networks/GROWTH.md](networks/GROWTH.md), formula (2) with one vertex type. For $\lambda=c+\delta$ with $0<\delta\le1$ it gives $\rho_\lambda\ge\delta/(c+\delta)\ge\delta/3$.

**Lemma 5.** Let $C_0$ and $\kappa$ be as in Proposition 4 and put
$$
 r=\tfrac12\big(1+(1-\kappa)^2\big)<1,\qquad M_1=\frac{2\log(2C_0)}{\log(1/r)} .
$$
If $\lambda>c$, then (1) holds for some integer $1\le R\le\rho_\lambda^{-M_1}$.

*Proof.* Suppose that (1) fails at $R$. If $F(R)\le2\pi(R)$, then $\pi(C_0R)\le(1-\kappa)\pi(R)\le(1-\kappa)F(R)$. If $F(R)>2\pi(R)$, then $\pi(C_0R)\le\pi(R)<F(R)/2\le(1-\kappa)F(R)$. In the average that defines $F(2C_0R)^2$ the first half of the terms has mean $F(C_0R)^2\le F(R)^2$, and each term of the second half is at most $\pi(C_0R)^2$. So
$$
 F(2C_0R)^2\ \le\ \tfrac12F(R)^2+\tfrac12\pi(C_0R)^2\ \le\ rF(R)^2 .
$$
Suppose that (1) fails at $R=(2C_0)^i$ for all $0\le i<I$. As $F(1)=\pi(0)=1$, this gives $F((2C_0)^I)^2\le r^I$. On the other hand a process that survives leaves every finite box almost surely, so $\pi(s)\ge\rho_\lambda$ for all $s$, and $F\ge\rho_\lambda$. Hence $\rho_\lambda^2\le r^I$, that is, $I\le2\log(1/\rho_\lambda)/\log(1/r)$. So there is a smallest $i$ for which (1) holds at $R=(2C_0)^i$, this bound applies to $I=i$, and $R\le\rho_\lambda^{-M_1}$. $\square$

## 4. One crossing of an array of seeds

In this section $\lambda>0$ is any rate, and we fix
$$
 g=6+10d,\qquad\bar p=\frac{e^{-6}}{352},\qquad q=\tfrac14\bar p^{g^2} .
$$
Let $C_0,\kappa$ be the constants of Proposition 4 for this $q$. They depend only on $d$. Assume that (1) holds at the integer $R$, and let $D=C_0R$ and $\mathfrak S$ be as in the proposition.

Let $K\ge2$ and let $G=\lbrace0,\ldots,K-1\rbrace^2$ be the square grid with edges between nearest neighbors. Its vertices are written $v=(v_1,v_2)$. The *column* $i$ consists of the vertices with $v_1=i$, the *row* $j$ of those with $v_2=j$. For $v\in G$ put
$$
 b_v=4D(v_1e_1+v_2e_2),\qquad W_v=b_v+Q_{(10+20d)D} .
$$
If $|u-v|\ge g$ in the maximum norm, then $W_u\cap W_v=\varnothing$, because $4g=24+40d>2(10+20d)$. A $v$-*seed* is a set $z+B$ with $z\in b_v+Q_{2D}$ and $B\in\mathfrak S$. Let $\Lambda\subset\mathbb Z^d$ be a finite box that contains all $W_v$, $v\in G$. The process runs in $\Lambda$ from some starting set at time $0$.

**Exploration.** The starting data are a random set $\mathcal S\subset G$ and for every $v\in\mathcal S$ a finite time $\tau_v$ at which the infected set in $\Lambda$ contains a chosen $v$-seed. We assume that $\tau_v$, put equal to $\infty$ for $v\notin\mathcal S$, is a stopping time for the clocks in $\Lambda$, and that the chosen seed is known at time $\tau_v$. A vertex $v$ that is reached at a time $t$ with a $v$-seed starts at once a *test* for each of its neighbors $u$ in $G$. The test follows the process confined to $W_v$, started at time $t$ from this seed, and succeeds when that process contains a $u$-seed. A vertex $u$ is *reached* at the first time at which some test aimed at $u$ succeeds, or at the given time $\tau_u$ if this is earlier. Ties are resolved by a fixed rule. All these seeds are really infected in $\Lambda$, since $W_v\subset\Lambda$.

Let $\mathcal R$ be the set of vertices reached at finite times. A vertex of $\mathcal R$ is *bad* if at least one of its tests never succeeds. Let $\mathcal B\subset\mathcal R$ be the set of bad vertices. By definition
$$
 \text{every neighbor in }G\text{ of a vertex of }\mathcal R\setminus\mathcal B\text{ belongs to }\mathcal R . \tag{4}
$$

**Lemma 6.** For every fixed set $U\subset G$ we have $P(U\subset\mathcal B)\le\bar p^{|U|}$.

*Proof.* First let $U'\subset G$ have pairwise distances at least $g$. Follow all clocks in $\Lambda$ in chronological order until the first vertex $v$ of $U'$ is reached. This is a stopping time. Then reveal the whole future of the clocks internal to $W_v$. By Proposition 4 and the strong Markov property $v$ is bad with conditional probability at most $4q$, since it has at most four neighbors. Continue in chronological order until the next vertex $v'$ of $U'$ is reached. The box $W_{v'}$ is disjoint from $W_v$, so its clocks after that time are still fresh, and $v'$ is bad with conditional probability at most $4q$, whatever was revealed. By induction $P(U'\subset\mathcal B)\le(4q)^{|U'|}$.

For a general $U$ take the vertices of $U$ in one residue class modulo $g$ in both coordinates, chosen to contain as many vertices of $U$ as possible. This gives $U'\subset U$ with $|U'|\ge|U|/g^2$, and $(4q)^{|U'|}\le(4q)^{|U|/g^2}=\bar p^{|U|}$. $\square$

**Contours.** Two different vertices of $\mathbb Z^2$ at maximum norm distance $1$ are called *star-neighbors*. A set is *star-connected* if any two of its vertices are joined by a path of star-neighbors in the set. Connected without the word star refers to nearest neighbors.

**Lemma 7.** Let $G'$ be a finite rectangle of $\mathbb Z^2$, divided into two nonempty connected sets $Y'$ and $Z$. Then the set $\Pi$ of the vertices of $Z$ that have a neighbor in $Y'$ is star-connected and not empty.

*Proof.* Let $\mathcal E$ be the set of edges between $Y'$ and $Z$. It is not empty since $G'$ is connected. Call two edges of $\mathcal E$ linked if they lie in a common unit square. Suppose that $\mathcal E=\mathcal E_1\cup\mathcal E_2$ with disjoint nonempty parts such that no edge of $\mathcal E_1$ is linked to an edge of $\mathcal E_2$. Take one edge from each part, join their ends in $Y'$ by a simple path in $Y'$ and their ends in $Z$ by a simple path in $Z$. This gives a cycle with exactly one edge in $\mathcal E_1$. The cycle is a sum modulo $2$ of unit squares of $G'$. The boundary of each unit square has an even number of edges in $\mathcal E$, and all of them lie in the same part. So the cycle has an even number of edges in $\mathcal E_1$, a contradiction. Hence any two edges of $\mathcal E$ are joined by a chain of linked edges. The ends in $Z$ of two linked edges are equal or star-neighbors. $\square$

**Lemma 8.** Let $B\subset G$ contain no star-connected set of $K$ vertices. Then there is a connected set $X\subset G\setminus B$ that meets every row and every column. For every row $j$ with $(0,j)\notin X$ there is a star-connected component $\mathcal C(j)$ of $B$ that contains a vertex $(i,j)$ with $0\le i<|\mathcal C(j)|$. For every row $j$ with $(K-1,j)\notin X$ there is a star-connected component of $B$ that contains a vertex $(K-1-i,j)$ with $i\ge0$ less than its size.

*Proof.* *The set $X$.* Suppose that no path in $G\setminus B$ joins the first column to the last one. Add a column $-1$ whose vertices are not in $B$, and call the larger rectangle $G'$. Let $Y$ be the connected component of $G'\setminus B$ that contains the column $-1$. It does not meet the last column, because the part of a connecting path after its last visit to the column $0$ would join the first column to the last one in $G\setminus B$. Let $Z$ be the connected component of $G'\setminus Y$ that contains the last column, and $Y'=G'\setminus Z$. The set $Y'$ is connected, since it consists of $Y$ and of other components of $G'\setminus Y$, each of which has a neighbor in $Y$. Let $\Pi$ be as in Lemma 7. A vertex $z\in\Pi$ has a neighbor in $Y'$, and this neighbor is in $Y$, because otherwise it would belong to the same component of $G'\setminus Y$ as $z$. So $z\in B$, since otherwise $z$ would belong to $Y$. Every row starts in $Y'$ and ends in $Z$, so $\Pi$ meets every row and has at least $K$ vertices. Removing end vertices of a spanning tree one by one we get a star-connected subset of $B$ with exactly $K$ vertices. This is a contradiction. So there is a path in $G\setminus B$ from the first to the last column, and in the same way one from the first to the last row. The two paths have a common vertex. Let $X$ be the connected component of $G\setminus B$ that contains them.

*Rows that start outside $X$.* Let $(0,j)\notin X$. If $(0,j)\in B$, let $\mathcal C(j)$ be its star-connected component and $i=0$. Otherwise let $Y\ne X$ be the connected component of $G\setminus B$ that contains $(0,j)$, $Z$ the connected component of $G\setminus Y$ that contains $X$, and $Y'=G\setminus Z$. As before $Y'$ is connected, and the set $\Pi$ of Lemma 7 for $G$ is a star-connected subset of $B$. Let $\mathcal C(j)$ be the component of $B$ that contains $\Pi$. The row $j$ meets $X\subset Z$. Going along it from $(0,j)\in Y'$, let $(i,j)$ be the first vertex in $Z$. It lies in $\Pi$. For $0\le i'<i$ the column $i'$ contains the vertex $(i',j)\in Y'$ and a vertex of $X\subset Z$, so it contains a vertex of $\Pi$. Thus $\Pi$ meets the columns $0,\ldots,i$, and $|\mathcal C(j)|\ge i+1$. The statement on the last column follows by reflection. $\square$

**Counting.** The number of star-connected sets of $l$ vertices that contain a given vertex of $\mathbb Z^2$ is at most $22^l$. For the proof let $l\ge2$ and declare the vertices of $\mathbb Z^2$ open independently with probability $1/7$. A star-connected set $A$ with $l$ vertices has at most $8l-2(l-1)=6l+2$ star-neighbors outside $A$. So $A$ is the open star-connected cluster of the given vertex with probability at least $(1/7)^l(6/7)^{6l+2}$. These events are disjoint. Hence the number of sets is at most $(7/6)^2(7(7/6)^6)^l\le1.37\cdot17.7^l\le22^l$. For $l=1$ the number is $1$.

**Lemma 9 (one crossing).** Let the starting data satisfy $\mathcal S\subset\lbrace v:v_1=0\rbrace$. The probability that $|\mathcal S|\ge K/2$ and that fewer than $K/2$ vertices of the last column are reached is at most $e^{-2K}$. The same holds from the last to the first column.

*Proof.* (a) By Lemma 6 and the count above, $\mathcal B$ contains a star-connected set of $K$ vertices with probability at most $K^2(22\bar p)^K$.

(b) Suppose that this does not happen, and take $X$ from Lemma 8 for $B=\mathcal B$. Suppose that at least $K/2$ rows $j$ have $(0,j)\notin X$. Let $\mathcal C_1,\ldots,\mathcal C_m$ be the different sets among the $\mathcal C(j)$, and $l_i=|\mathcal C_i|$. The set $\mathcal C_i$ contains a vertex in each row $j$ with $\mathcal C(j)=\mathcal C_i$, so there are at most $l_i$ such rows, and $l=l_1+\cdots+l_m\ge K/2$. Assign to $\mathcal C_i$ the smallest such row. For given $l$ there are at most $2^K\le4^l$ choices for the set of the assigned rows, at most $2^l$ choices for the sizes in the order of these rows, at most $\prod l_i\le2^l$ choices for the first coordinates of the vertices of Lemma 8 in these rows, and then at most $22^l$ choices for the sets. The union of the $\mathcal C_i$ has $l$ vertices. By Lemma 6 the probability of this case is at most
$$
 \sum_{l\ge K/2}(4\cdot2\cdot2\cdot22\bar p)^l=\sum_{l\ge K/2}(352\bar p)^l=\sum_{l\ge K/2}e^{-6l}\ \le\ 2e^{-3K} .
$$
The same bound holds for the event that at least $K/2$ rows have $(K-1,j)\notin X$.

(c) Outside the events in (a) and (b) more than $K/2$ vertices of the first column and more than $K/2$ vertices of the last column belong to $X$. If $|\mathcal S|\ge K/2$, then some vertex of $\mathcal S$ belongs to $X$. It is reached. The set $X$ is connected and contains no bad vertex, so by (4) all of $X$ is reached, and with it more than $K/2$ vertices of the last column.

The total probability is at most
$$
 K^2(22\bar p)^K+4e^{-3K}=K^2\Big(\frac{e^{-6}}{16}\Big)^K+4e^{-3K}\ \le\ e^{-2K}\qquad(K\ge2).
$$
Indeed after multiplication by $e^{2K}$ the left side is $K^2(e^{-4}/16)^K+4e^{-K}$. It is decreasing in $K\ge2$ and less than $0.55$ at $K=2$. $\square$

## 5. Many crossings and the proof of Theorem 1

**Proposition 10.** Let (1) hold at the rate $\lambda>0$ and the integer $R$, with the constants of Section 4, and let $K\ge3$. Let $\Lambda$ be a cube with at least $(4K+16+40d)D+1$ sites on each side, and let $\sigma_\Lambda$ be the extinction time of the process confined to $\Lambda$ and started from all of $\Lambda$. Then
$$
 P\Big(\sigma_\Lambda>\frac{e^K}{4de\lambda}\Big)\ \ge\ \frac34-|\Lambda|2^{-e^K}. \tag{5}
$$

*Proof.* The union of the boxes $W_v$, $v\in G$, has extension $4D(K-1)+2(10+20d)D+1=(4K+16+40d)D+1$ in the first two directions and a smaller one in the others. So we may translate $\Lambda$ such that it contains all $W_v$.

*Crossings.* At time $0$ the infected set $\Lambda$ contains the $v$-seed $b_v+Q_R$ for every $v$, since $Q_R\in\mathfrak S$. For the first crossing let $\mathcal S$ be the whole first column with $\tau_v=0$. The second crossing goes back. Its starting data are the vertices of the last column that were reached in the first crossing, with the times at which they were reached and the seeds found there. The third crossing starts in the same way from the vertices of the first column reached in the second one, and so on. In each crossing the sets $\mathcal R$ and $\mathcal B$ are defined anew from its own starting data. The starting times are stopping times for the clocks in $\Lambda$. They may differ from vertex to vertex, and tests of the previous crossing may still be running. This does no harm, because the proof of Lemma 6 uses only that the clocks internal to a box are fresh after a stopping time.

Say that a crossing succeeds if at least $K/2$ vertices of its final column are reached. By Lemma 9 the probability that a crossing starts from at least $K/2$ vertices and does not succeed is at most $e^{-2K}$. No independence of different crossings is needed for a union bound. Let $m=\lceil e^K\rceil$. The first $m$ crossings all succeed with probability at least $1-(e^K+1)e^{-2K}\ge3/4$.

*A path with many arrows.* If the first $m$ crossings succeed, take an infected site of a seed found at the end of the last one and follow the tests backward. This gives an infection path inside $\Lambda$ from time $0$ to that site. In each of the $m$ crossings it goes from a seed of a vertex in one of the two extreme columns to a seed of a vertex in the other one. The first coordinates of the sites of two such seeds differ by at least $4D(K-1)-2(2D+R)=4D(K-2)-2R>0$. So the path has at least one arrow in each crossing, and at least $m$ arrows in total.

*Time.* Let $t=m/(4de\lambda)$. The expected number of sequences of $m$ consecutive arrows inside $\Lambda$ at increasing times in $[0,t]$, with recovery marks ignored, is at most
$$
 |\Lambda|\frac{(2d\lambda t)^m}{m!}\ \le\ |\Lambda|\Big(\frac{2de\lambda t}{m}\Big)^m=|\Lambda|2^{-m} .
$$
If there is no such sequence, the path above has its $m$-th arrow after time $t$, so the process is alive at time $t$. Hence $P(\sigma_\Lambda>t)\ge3/4-|\Lambda|2^{-m}$, and $m\ge e^K$. $\square$

*Proof of Theorem 1.* Let $q$, $C_0$ and $\kappa$ be the constants fixed in Section 4, and let $r$ and $M_1$ be the numbers of Lemma 5 for these $C_0$ and $\kappa$. They depend only on $d$. Let $\lambda=c+\delta$ with $0<\delta\le1$. Then $1/(2d)<\lambda\le3$. By (3) and Lemma 5, condition (1) holds for some $R\le(3/\delta)^{M_1}$, so $D=C_0R\le C_0(3/\delta)^{M_1}$. Put $M=2M_1$ and let
$$
 n\ \ge\ (17C_03^{M_1})^2\delta^{-M},\qquad\text{so that}\quad n\ge(17D)^2 .
$$
Let $K=\lfloor n/(8D)\rfloor$. Since $\sqrt n\ge17D$, we have $n/(8D)\ge\frac{17}8\sqrt n$, and $K\ge\frac{17}8\sqrt n-1\ge2\sqrt n\ge3$. The cube $[0,n)^d$ is large enough for Proposition 10, because
$$
 (4K+16+40d)D+1\ \le\ \frac n2+(17+40d)D\ \le\ n .
$$
The last step needs $n\ge(34+80d)D$. This holds since $n\ge289D^2$ and $D\ge C_0\ge10^5d$. With $K\ge2\sqrt n$, (5) gives
$$
 E_\lambda\sigma_n\ \ge\ \frac{e^{2\sqrt n}}{4de\lambda}\Big(\frac34-n^d2^{-e^{2\sqrt n}}\Big)\ \ge\ \frac{e^{2\sqrt n}}{12de}\Big(\frac34-n^d2^{-e^{2\sqrt n}}\Big).
$$
The last bracket is at least $1/2$. Indeed $\sqrt n\ge17D\ge10^6d$, so $\log_2n\le\sqrt n$ and $n^d\le2^{d\sqrt n}\le2^n$, while $e^{2\sqrt n}\ge2n\ge n+2$. There is a number $n_0=n_0(d)$ such that for $n\ge n_0$ the right side is at least $e^{\sqrt n}$, and $e^{\sqrt n}\ge2^{60}d^54^dn^{2d}=L_n^*$. Finally $L_n^*\ge L_n(\lambda)$ because $\lambda\ge1/(2d)$. So Theorem 1 holds with $M=2M_1$ and $C=\max(n_0,(17C_03^{M_1})^2)$. These numbers depend only on $d$. $\square$

*Proof of Corollary 2.* The function $\lambda\mapsto\lambda E_\lambda\sigma_n$ is continuous and strictly increasing, since $E_\lambda\sigma_n$ is positive, continuous and nondecreasing. It tends to $0$ as $\lambda\to0$ and to $\infty$ as $\lambda\to\infty$. So it takes the value $\lambda L_n(\lambda)=2^{59}d^44^dn^{2d}$, which does not depend on $\lambda$, at exactly one rate $\lambda_n$, and $E_\lambda\sigma_n\ge L_n(\lambda)$ holds if and only if $\lambda\ge\lambda_n$. Theorem 1 of [LIFETIME.md](LIFETIME.md) at the rate $\lambda_n$ gives survival on the tube and $\lambda_n>c$.

Let $n\ge C$ and put $\delta=(C/n)^{1/M}\le1$. Then $n=C\delta^{-M}$, and Theorem 1 gives $E_{c+\delta}\sigma_n\ge L_n(c+\delta)$. So $\lambda_n\le c+\delta=c+C^{1/M}n^{-1/M}$. For the finitely many $n$ with $2\le n<C$ we enlarge the constant: take $C'$ as the maximum of $C^{1/M}$ and of the numbers $(\lambda_n-c)n^{1/M}$ with $2\le n<C$. $\square$

*Proof of Corollary 3.* For $\lambda\le c$ monotonicity gives $E_\lambda\sigma_n\le E_c\sigma_n$, and $E_c\sigma_n<L_n(c)$, since otherwise Theorem 1 of [LIFETIME.md](LIFETIME.md) at the rate $c$ would give $c>c$. Moreover $L_n(c)\le L_n^*$ because $c\ge1/(2d)$. The second statement is Theorem 1. $\square$

## 6. How large $M$ is

We have $M=2M_1=4\log(2C_0)/\log(1/r)$ with $1-r\le\kappa$ and $r\ge1/2$. So $\log(1/r)\le2\kappa$ and
$$
 M\ \ge\ \frac{2\log(2C_0)}\kappa\ \ge\ \frac1\kappa=2\eta^{-J},\qquad \eta=\frac{q}{2(1+8d)},\qquad q=\tfrac14\Big(\frac{e^{-6}}{352}\Big)^{g^2}.
$$
For $d=2$ we have $g=26$ and $\eta<e^{-8024}$. A patch $P_v$ contains at most $3\alpha D+1$ of the $8D$ sites of $\partial Q_D$, with $\alpha=1/2000$. So the number of patches is more than $5000$, and $J>5000$. This gives $M>e^{8024\cdot5000}>10^{10^7}$. We made no attempt to optimize. The true size of the first box that passes the test at rate $c+\delta$ should be much smaller, but we prove nothing about it.

## 7. Literature

For a fixed rate $\lambda>c$ much more than Theorem 1 is known about large $n$. T. S. Mountford (1999) proves that $n^{-d}\log E_\lambda\sigma_n$ converges to a positive finite limit. We know this theorem from the abstract and from later papers that quote it. For rates above the critical rate of the line $\mathbb Z$ there are lower bounds for the extinction time on finite graphs. T. Mountford, J.-C. Mourrat, D. Valesin and Q. Yao (2016) prove a bound exponential in the number of sites for graphs that have a spanning tree of uniformly bounded degree. B. Schapira and D. Valesin (2017) treat all finite connected graphs $G$, with the slightly weaker bound $\exp(|G|/(\log|G|)^a)$ for any $a>1$. We checked both statements against the abstracts. These statements do not say how large $n$ must be when $\lambda$ is close to $c$. In our search we found no lower bound for the lifetime in boxes that is uniform as $\lambda\downarrow c$.

Finite conditions for survival, seeds, and the comparison of seeds with an oriented or unoriented lattice model go back to C. Bezuidenhout and G. Grimmett (1990). We know the details of their construction through later papers. The contour argument in Section 4 is of the usual Peierls type.

The argument for one displacement in Section 2 has a close precedent for undirected critical percolation. Yu Feng (arXiv:2612.24674, Lemmas 5 and 6) uses a scale at which the one-arm probability is nearly constant, a second moment over points along a path, and a pair bound by the square of the one-arm probability at a fixed fraction of the separation. A block exploration follows there too. The last section of [polynomial.md](polynomial.md) compares the two arguments.

Lower bounds of the order of (3) are known. For translation-invariant rates on countable groups, Theorem 2 of J. M. Swart (2018) gives an explicit lower bound for $\rho_\lambda$ of the form $x-\frac12x^2+O(x^3)$ with $x=1-c/\lambda$. His proof also uses a harmonic function at the critical rate. For earlier results of this kind he refers to formula (1.15) of Bezuidenhout and Grimmett (1991), which we have not seen. The proof of (3) that we use is the one in [networks/GROWTH.md](networks/GROWTH.md).

* C. Bezuidenhout, G. Grimmett, *The critical contact process dies out*, Ann. Probab. 18 (1990), 1462–1482, [doi:10.1214/aop/1176990627](https://doi.org/10.1214/aop/1176990627).
* C. Bezuidenhout, G. Grimmett, *Exponential decay for subcritical contact and percolation processes*, Ann. Probab. 19 (1991), 984–1009. Cited through Swart (2018). Not used in the proofs.
* Yu Feng, *Polynomial decay of the one-arm probability for critical percolation in dimensions three and higher*, preprint, [arXiv:2612.24674](https://arxiv.org/abs/2612.24674). Lemma numbers as in version 2. Not used in the proofs.
* R. Holley, T. M. Liggett, *The survival of contact processes*, Ann. Probab. 6 (1978), 198–206. Used for $c(\mathbb Z)\le2$, cited from later accounts.
* T. S. Mountford, *Existence of a constant for finite system extinction*, J. Stat. Phys. 96 (1999), 1331–1341, [doi:10.1023/A:1004652719999](https://doi.org/10.1023/A:1004652719999). Abstract only. Not used in the proofs.
* T. Mountford, J.-C. Mourrat, D. Valesin, Q. Yao, *Exponential extinction time of the contact process on finite graphs*, Stochastic Process. Appl. 126 (2016), 1974–2013, [arXiv:1203.2972](https://arxiv.org/abs/1203.2972). Not used in the proofs.
* B. Schapira, D. Valesin, *Extinction time for the contact process on general graphs*, Probab. Theory Related Fields 169 (2017), 871–899, [arXiv:1509.04133](https://arxiv.org/abs/1509.04133). Not used in the proofs.
* J. M. Swart, *A simple proof of exponential decay of subcritical contact processes*, Probab. Theory Related Fields 170 (2018), 1–9, [arXiv:1603.09142](https://arxiv.org/abs/1603.09142). Theorem number as in the arXiv version. Not used in the proofs.

## 8. What is not claimed

* No useful exponent. $M$ is larger than $10^{10^7}$ for $d=2$, and we do not claim that a power of this kind is of the right order.
* No numerical value or bound for $c(\mathbb Z^d)$ is derived. Computing $\lambda_n$ exactly needs a linear system with $2^{n^d}-1$ unknowns.
* The bound $e^{\sqrt n}$ is far from the known growth, exponential in $n^d$, at a fixed rate above $c$. Only its uniformity in $\delta$ is the point here.
* Nothing is shown for $d=1$. The array in Section 4 needs two directions of steering.
* The result depends on [LIFETIME.md](LIFETIME.md), [polynomial.md](polynomial.md) and [networks/GROWTH.md](networks/GROWTH.md), which have had no outside review.
