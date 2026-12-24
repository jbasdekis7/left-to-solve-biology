# Survival thresholds on acylindrically hyperbolic groups

Let $\Lambda$ be a finitely generated acylindrically hyperbolic group. Use any finite set of nonidentity elements generating $\Lambda$ as a semigroup, arrows $x\to xs$ of rates $\lambda a_s$ with $a_s>0$, and a common positive recovery rate. Write $c$ for the global survival threshold. With $P_t^\lambda$ the connection matrix and $r(\lambda)$ the rate of exponential growth of the singleton expected population, we prove the following.

* The local survival threshold strictly exceeds $c$. In fact for some $v>c$ and $C,\kappa>0$,
$$
 \|P_t^\lambda\|_{2\to2}\le C e^{-\kappa t}\qquad(0\le\lambda\le v,\ t\ge0). \tag{1}
$$
Moreover $c$ is the unique zero of $r$.
* At all positive rates the [growth theorem](EIGEN.md) holds through the existence, uniqueness, convergence and strict derivative conclusions of its first two assertions. In particular the growth rate is continuously differentiable in the ordered edge rates and the recovery rate. The [directed critical scaling results](WINDOW.md) apply at zero growth.

We use a non-elementary acylindrical action on a geodesic Gromov hyperbolic space $X$. For acylindricity and the existence of arbitrarily many independent loxodromic elements see [Osin, Theorem 1.1](https://arxiv.org/html/1304.1246v4). The action need not be proper. Many group elements can have very small displacement in $X$.

The main precedent for the geometry is [Choi and Seo, *Percolation in acylindrically hyperbolic groups*, especially Propositions 7.7 and 7.10](https://arxiv.org/html/2508.08932v2), extending [Hutchcroft's hyperbolic percolation proof](https://arxiv.org/pdf/1804.10191v3). Choi and Seo prove an operator gap for Bernoulli percolation. We use their ideas of marking geodesics by long translated segments and bounding the total hitting probability of unmarked elements by concatenation. The geometric arguments below are included, using nested separated subsets of a finite sample for the covering bound. In the contact process the probability of ever hitting a site need not equal its integrated occupation. We use the hitting bound only to discard the unmarked *first part* of a connection and estimate the chance that its mark fails to persist.

## 1. Counting possible positions of a segment

Write $1$ for the identity, $o\in X$ for a basepoint, $\bar x=xo$ for $x\in\Lambda$, $|x|=d(o,\bar x)$ and $\|x\|$ for undirected word length. Thus $|x|\le l\|x\|$ for some $l\ge1$. Use a hyperbolicity constant $d\ge1$ for thin triangles and the product inequality
$$
 (a|b)_p\ge\min((a|c)_p,(b|c)_p)-d,\qquad
 (a|b)_p=\tfrac12(d(p,a)+d(p,b)-d(a,b)).
$$
The subscript is omitted at $o$. We sometimes use group elements in place of their orbit points in products. For each $H>0$ choose $R(H),N(H)$ such that for any $x,y,x',y'\in X$ with $d(x,y)\ge R(H)$,
$$
 \#\{g:d(gx,x')\le H,\ d(gy,y')\le H\}\le N(H).
$$
Indeed compare to one such $g$ and use acylindricity at displacement $2H$.

Two elementary consequences of thin triangles will be useful. If $(a|b)_p\le D$, then points of $[p,b]$ at distance greater than $D+d$ from $p$ lie within $d$ of $[a,b]$. Indeed proximity to $[p,a]$ would make the product larger. In particular $p$ is within $D+3d$ of $[a,b]$ by going distance $D+2d$ along $[p,b]$ or stopping at $b$. The entire $[p,b]$ is then within $2D+6d$ of $[a,b]$. In the reverse situation the two paths $[p,a]$ and $[p,b]$ stay within $d$ as sets up to distance $(a|b)_p-2d$ from $p$, in the sense that each point in that initial portion lies within $d$ of the other path. This is because $[a,b]$ stays at distance at least $(a|b)_p$ from $p$.

Call a mark an ordered pair $(u,v)$ in $X$. It is seen by $x\in\Lambda$ at tolerance $H$ if some geodesic $[o,\bar x]$ comes within $H$ of both points. If one such geodesic does so, every such geodesic does at tolerance $H+2d$, by thinness.

We will also count translates of a given geodesic that pass close to two fixed points $u,v$. If $d(u,v)\ge R(H+1)$, the number of $g$ for which a translate $g\gamma$ comes within $H$ of both points in its first $m$ units of length is at most $C(m+1)$, with $C$ depending only on $H$ and the action. Indeed apply $g^{-1}$ to $u,v$, rounding the two positions on $\gamma$ to integers. The difference of the two positions in absolute value is within $2H+2$ of $d(u,v)$, so only $O(m+1)$ integer pairs are possible. Apply acylindricity to each.

## 2. A finite-set covering lemma

Fix $D\ge d$, $H>0$ and a **finite** list of marks with lengths at least $R(2D+H+20d)$. Call a group element marked when it sees one of them at tolerance $H$. For each $\epsilon>0$ there is $N<\infty$ depending only on these data such that for any finite $A\subseteq\Lambda$, all but $\epsilon|A|$ of its elements $z$ satisfy the following. There exist $u,v\in\Lambda$ such that, except for at most $N$ elements, every marked $x\in z^{-1}A$ satisfies
$$
 (x|u)>D\quad\hbox{or}\quad (x|v)>D .\tag{2}
$$
The set of unmarked elements can be infinite.

First take any finite sample $F\subset\Lambda$. We claim there are at most $C|F|$ elements $z$ admitting three sample points whose translates by $z^{-1}$ are marked and have pairwise Gromov products at most $D$. At least two such sample points, say $p,q$, have
$$
 (p|o)_{\bar z},(q|o)_{\bar z}\le D+d
$$
by the product inequality. Writing $r=|z|$, the identity for change of basepoint gives
$$
 r-2D-2d\le (p|q)_o\le r+D .\tag{3}
$$
Also $[o,\bar p]$ and $[o,\bar q]$ each come within $2D+H+10d$ of both endpoints of a mark translated by $z$, by Section 1 applied to $[\bar z,\bar p]$ and $[\bar z,\bar q]$. Their positions on these paths differ from $r$ by at most
$$
 J=2D+H+10d+\max\{d(o,u):u\text{ an endpoint of a listed mark}\}.
$$
We assume a nonempty list, since both claims are immediate otherwise.

Construct nested subsets $F_j$, $j\in\mathbb Z$, starting with $F$ for all sufficiently large $j$ and descending. Retain in $F_j$ a maximal subset of $F_{j+1}$ in which distinct elements have product strictly below $4dj$ at $o$. For large $j$ this indeed leaves $F$ unchanged. Every point $p\in F$ either remains or has a representative $p'\in F_j$ with $(p|p')_o\ge4dj-d$. To check this inductively, a point discarded at level $j$ has product at least $4dj$ with a retained point. If a previous representative is discarded, the product inequality and spacing $4d$ give the assertion for the new one. The construction uses group elements throughout and permits repeated orbit points.

For the chosen $z,p,q$ let $j$ be the first integer with $4dj\ge r+J+10d$. Choose representatives $p',q'$ at that level, using the point itself if retained. The initial geodesic estimate shows $[o,\bar p']$ and $[o,\bar q']$ still come within $2D+H+12d$ of their respective translated marks at positions within $J+2d$ of $r$. Also by (3) and the product inequality twice, $p'\ne q'$ and
$$
 (p'|q')_o\ge r-2D-4d .
$$
Indeed one common representative would force $(p|q)_o$ above $r+D$, including when one of the original points was retained. Choose a fixed integer $m$ so large that $4d(j-m)\le r-2D-4d$ always. Then at least one representative disappears between $F_j$ and $F_{j-m}$. Assign $z$ to that discarded element.

Each assigned element is discarded at exactly one level, so $r$ is confined to an interval of uniformly bounded length. On the fixed geodesic to that element the two translated endpoints of some listed mark are within the indicated tolerance at positions in a bounded interval. Rounding to integer positions, only a bounded number of possibilities remain. For each, the separation of the mark endpoints and acylindricity give a uniform bound on the number of $z$. This proves the sample claim.

If $z$ fails (2), sample from $A$ in three independent rounds, retaining each point with probability $1/N$ each round. With probability at least $(1-e^{-1})^3$ one can select three witnesses in order. Indeed even after excluding the product neighborhoods of two previously selected elements more than $N$ eligible points remain, and the first two choices are easier. Apply the sample claim to the union and take expectations. This bounds the number of failures by $3C|A|/[N(1-e^{-1})^3]$, proving (2).

## 3. Separation and the growth theorem

We verify the geometric isolation estimate (2) of [the hyperbolic eigenmeasure proof](HYPER-EIGEN.md) for this group. For clarity, an approximable measure $\omega$ is a vague limit off the empty set of translation-invariant measures supported on finite nonempty configurations, and we assume its singleton masses are at most $B$. We need for any $\eta>0$ and at least half of $x\in A$ some $y$ at bounded word distance from $x$ such that for all $1\le t\le2$,
$$
 \int 1_{\{y\in S\}}\Pr^A(\xi_t\cap S\ne\varnothing)\,\omega(dS)
 \le\eta .\tag{4}
$$
The constants can be uniform on compact positive rate sets.

Use the following elementary fact about loxodromics. Powers applied to any fixed point tend toward the respective attracting and repelling boundary points. Powers applied to a boundary point different from the repelling point tend to the attracting point. Sequences tending to distinct boundary points have bounded mutual products, while those tending to the same point have products tending to infinity. These facts also follow from the Gromov sequence description of the boundary and
$$
 (a^n|a^n u)_o=|a^n|-(a^{-n}|u)_o
$$
for orbit points, taking $u$ along a ray or representing sequence in the boundary case.

Choose a large integer $m$ and loxodromics $a_1,\ldots,a_m$ with $2m$ distinct ends. Take $D$ so large that sufficiently distant powers toward different ends have products at most $D-5d$. Take $H=d$ and
$$
 L>\max(D+10d,R(2D+H+20d)).
$$
For each end fix a sufficiently distant power $u_i^\pm=a_i^{\pm n}$ and the set
$$
 V_i^\pm=\{x:(x|u_i^\pm)>L+2d\}.
$$
Use the marks $(o,w_i^\pm)$ where $w_i^\pm$ is at distance $L$ along $[o,\bar u_i^\pm]$. Every element of $V_i^\pm$ is marked, by Section 1. The sets are disjoint and each product neighborhood in (2) meets at most one of them by the product inequality. Therefore for $(1-\epsilon)|A|$ or more of its $x$, all but $N$ elements of $x^{-1}A$ in the $2m$ sets are in at most two of them.

Take a large $k$ after $N$ is fixed. There are isometries $g_{ij}$ induced by group elements, $1\le i\le m,\ 1\le j\le k$, of arbitrarily large displacement, and disjoint subsets $V_{ij}^\pm\subset V_i^\pm$ with
$$
 (x|g_{ij})\le H_0\quad(x\notin V_{ij}^+),\qquad
 (x|g_{ij}^{-1})\le H_0\quad(x\notin V_{ij}^-), \tag{5}
$$
where $H_0$ is fixed independently of further increases in displacement. Here one may choose the subsets with the elements.

Indeed take $g_{ij}=a_i^n b_j^s a_i^n$ with $b_1,\ldots,b_k$ independent loxodromics whose ends are also distinct from all initial ends. For fixed $n$ and $s\to\infty$, the two limits are $a_i^n b_j^+$ and $a_i^{-n} b_j^-$ using the end notation for $b_j$. Taking $n$ sufficiently large makes the two respective limits arbitrarily close to the prescribed ends of $a_i$. The $2mk$ limits are distinct, since the different large neighborhoods are separated, and for one fixed sign and $i$ the boundary map is injective. Choose the earlier anchor powers $u_i^\pm$ sufficiently far that these limiting directions, with $n$ then chosen sufficiently large, give products with $u_i^\pm$ exceeding $L+5d$ for large $s$. Take as $V_{ij}^\pm$ the sets with product greater than $H_0$ with $g_{ij}^{\pm1}$, taking $H_0>L+5d$ above every pairwise product bound by at least $2d$. The product inequality gives the inclusion and disjointness. The anchor powers here can be chosen before $N,k$ because the final $n$ may depend on the finite list of $b_j$.

For good $x$, translate it to $1$. The translated $A$ meets at most $2k+N$ negative subsets. For a finite configuration the same statement for the positive subsets fails at no more than a fraction $\epsilon$ of its roots. Hence
$$
 \omega\{S:1\in S,\ S\text{ meets more than }2k+N
                  \text{ positive subsets}\}\le B\epsilon
$$
by mass transport as in [the hyperbolic eigenmeasure proof](HYPER-EIGEN.md) §1. The bad event has a finite witness so the estimate passes to vague limits.

Consider a pair of subsets missed by $A$ on the negative side and $S$ on the positive side. Put $g=g_{ij}$. For $a\in A,b\in S$, (5) gives
$$
 (\bar b|\bar g)_o\le H_0,\qquad
 (o|\overline{ga})_{\bar g}\le H_0 .
$$

For $|g|$ large, the middle third of $[o,\bar g]$ lies within $2d$ of every geodesic $[\overline{ga},\bar b]$. Indeed the quadrilateral is $2d$-thin and a point of the middle third within $2d$ of either adjacent side would violate the corresponding product bound. Take the two endpoints of this middle third as the fixed points for the count in Section 1. Their separation tends to infinity.

For a given relative displacement $h=(ga)^{-1} b$ of word length $n$, each pair requires that $ga$ send a chosen geodesic $[o,\bar h]$ to within $2d$ of both fixed points. Its length is at most $ln$. Thus there are at most $C(n+1)$ pairs, and $n$ must tend to infinity uniformly as $|g|\to\infty$. By ordered arrow walks to time two,
$$
 \Pr^{gA}(\xi_t\cap S\ne\varnothing)
 \le\sum_{a,b} P_t(ga,b)
 \le\sum_{n\ge n_0} C(n+1)D_0^n\sum_{j\ge n}\frac{C_0^j}{j!}=o(1), \tag{6}
$$
where $D_0$ bounds word growth, $C_0$ bounds twice the sum of outgoing rates, and $n_0\to\infty$. In particular neither finiteness of the stabilizers of points of $X$ nor bounded geometry of $X$ is required.

Average (6) over the pairs avoiding $A$, treating pairs meeting $S$ with the trivial bound one. With $b_0=2/m+N/(mk)<1$, the average of the left side integrated against $\omega$ on $1\in S$ is at most
$$
 B\epsilon+B b_0/(1-b_0)+o(1) .
$$
The bound for the good pairs is uniform in $t$ and can be used before selecting a pair. Choose $\epsilon$ small, $m$ large, $k$ large after $N$ and finally the displacements large. Invariance gives (4) with $y=xg^{-1}$ on undoing the translation.

Apply [Sections 2–3 of the hyperbolic eigenmeasure argument](HYPER-EIGEN.md). Through those sections the only geometric input is (4), also valid for the reversed process. This proves the stated eigenmeasure, convergence and derivative conclusions. At any parameter with $r=0$ the linear eigenfunction comparison and the stopped variance estimate there imply
$$
 \sum_x P_t(1,x)\le C,\quad
 \Pr^{\{1\}}(\xi_t\ne\varnothing)\le C/(1+t),\quad
 \sup_x P_t(1,x)\le C/(1+t)^2. \tag{7}
$$
Indeed the reversed process has the same growth rate by equality of row and column sums. Use its survival probability on the last half of a connection and the forward survival probability on the first half.

There is a unique zero $c$ of the growth rate on the ray of increasing arrow rates, and it equals the survival threshold. For completeness, this group is nonamenable by the free subgroup from independent loxodromics and ping-pong. The out-neighborhood in some fixed number of steps therefore expands every finite set by a uniform factor greater than one, since the generators generate as a semigroup. Thus for large $\lambda$ following every individual path of that bounded length to time $\lambda^{-1/2}$ has uniformly high probability. Summing over reachable endpoints yields a uniform expected expansion factor greater than one which iterates, while at small $\lambda$ the branching comparison gives negative growth. Continuity and strict derivatives give the unique zero. Below it there is extinction by the mean estimate, and at it by (7). Above it, the positive eigenfunction from Section 3 has $\alpha|A|\le h(A)\le |A|$ and one-site changes bounded by one. The nonnegative martingale $e^{-rt}h(\xi_t)$ is bounded in second moment by its expected squared jumps integrated using $\mathbb E^A |\xi_t|\le e^{rt}|A|/\alpha$. Its limit has positive expectation and vanishes on extinction, proving survival.

## 4. Elements without a long marked segment

At the threshold write $q(x)$ for the probability of ever reaching $x$ from $1$. We prove the following. There is a fixed tolerance $H$ and, for every prescribed minimum length, a list of three group elements $b_i$ with $|b_i|$ at least that length such that
$$
 \sum_{x\in U} q(x)<\infty,\qquad
 U=\{x:x\text{ sees none of the marks }
    (\bar h,\overline{h b_i}),\ h\in\Lambda,\ 1\le i\le3,\quad
    \text{at tolerance }H\}. \tag{8}
$$
Here the list of translations $h$ is unrestricted. We later use a finite sublist at one fixed intermediate time.

Take $b_i$ large positive powers of three independent loxodromics. Fix $A_0>10d$ so that different ones of these elements and their inverses, six in all, have mutual products at most $A_0-4d$, uniformly under further increases of the powers. Set $H=10A_0+100d$ and make every length exceed $100H$ and $R(H)$. For $g\in U$ choose a letter $b$ among the three with $(g^{-1}|b)\le A_0$, and a letter $a$ among the same three with
$$
 ((gb)^{-1}|a)\le A_0,\qquad (gb|a^{-1})\le A_0 .
$$
Each constraint excludes at most one letter. Split $U$ into at most nine classes with fixed choices. In one such class put
$$
 F(g)=gba,\qquad D_a=\{u:(u|a^{-1})\le A_0+3d\}.
$$
Then, for $u\in D_a$, $z=F(g)u$ satisfies
$$
 z\in D_a,\qquad (gb|z)\ge |gb|-A_0-d,\qquad
 (g|z)\ge |g|-A_0-d .\tag{9}
$$
Indeed $(a|au)\ge|a|-A_0-3d$ gives $((gb)^{-1}|au)\le A_0+d$, proving the middle inequality by subtraction from $|gb|$. Since $|gb|\ge |g|+|b|-2A_0$, the product inequality with $(gb|a^{-1})\le A_0$ and $(g|gb)\ge |g|-A_0$ gives the other assertions.

For each fixed $z$ there are at most a constant number of $g$ in this class with $z\in F(g)D_a$. In fact (9) puts both $\bar g,\overline{gb}$ within $A_0+4d$ of a fixed geodesic from $o$ to $\bar z$, by Section 1 applied at each of those two points. If another admissible $g'$ has
$$
 |g'|>|g|+|b|+2H ,
$$
then $(g'|z)\ge |g'|-A_0-d$ ensures that both positions on that geodesic are within $d$ of $[o,\bar g']$. The translated mark would be seen by $g'$, contrary to $g'\in U$. Hence the relevant $|g|$ lie in an interval of bounded length independent of $z$. Round the two positions to integers as before and apply acylindricity to the translated pair $g(o,\bar b)$, giving the constant bound $C$.

Consequently at most $C^n$ index strings give any specified product $F(g_1)\cdots F(g_n)$ since $1\in D_a$ and one can remove the first factor successively. For $\lambda<c$ the analogous hitting probabilities $q_\lambda$ satisfy $\sum_x q_\lambda(x)<\infty$ by counting occupied-source arrows and using negative growth. Also $q_\lambda(xy)\ge q_\lambda(x)q_\lambda(y)$ by first arrival. Summing over the products gives
$$
 \left[q_\lambda(ba)\sum_{g\text{ in class}} q_\lambda(g)\right]^n
 \le C^n\sum_x q_\lambda(x).
$$
Take roots, send $n$ to infinity and then increase $\lambda$ to $c$, using finite witnesses for hits. This proves (8).

## 5. Mass in directions and persistence of marks

Write $p_t(x)=P_t^c(1,x)$. First, given $\eta>0$, there is a large $D$ such that
$$
 \sum_{x:(x|u)>D}p_t(x)\le\eta
 \quad\text{for every }u\in\Lambda\text{ and all sufficiently large }t.\tag{10}
$$

Fix a large time $s$, take $r=C s$ with $C$ large enough for $\sum_{|y|>r}p_s(y)\le C'e^{-s}$ by ordered walks, and choose $D=r+20d+R(2d+1)$. For a nonempty direction in (10) choose points on $[o,\bar u]$ at distances $r+5d$ and $r+5d+R(2d+1)$. Every geodesic from $\bar y$ with $|y|\le r$ to a point $\bar x$ in that direction visits the $2d$ neighborhoods of both points within its first $2r+20d+R(2d+1)$ units. Indeed they lie within $d$ of $[o,\bar x]$, by the initial geodesic estimate, and the nearby points cannot lie within $d$ of $[o,\bar y]$. For any given $v$ there are thus at most $C''(1+s)$ candidates $y$ with $|y|\le r$ and $x=yv$ in the direction, by Section 1 applied to a geodesic to $\bar v$.

Use $p_t\le p_s*p_{t-s}$ for $t\ge s$. The part outside radius $r$ costs $O(e^{-s})$ in mass by (7). In the rest sum first over $v$ and bound each $p_s(y)$ by $C/(1+s)^2$. The count just proved and (7) give a bound $C'''/(1+s)$. Taking $s$ sufficiently large proves (10).

Choose $D$ as in (10), and use (8) with all lengths exceeding $R(2D+H'+20d)$ where $H'=H+D+5d$. By (7), (8) and $p_s\le q$, the mass $\sum_{y\in U}p_s(y)$ tends to zero. Fix $s$ large enough that this is below $\eta$. Since $p_s$ is summable there is now a **finite** list of translates of the three marks such that, except for mass at most $2\eta$, each $y$ at time $s$ sees one of them at tolerance $H$.

If $x=yv$ and $(y^{-1}|v)\le D$, then $(y|x)\ge|y|-D$. Every point of $[o,\bar y]$ is within $D+5d$ of $[o,\bar x]$, by applying the initial geodesic estimate up to distance $|y|-D-2d$ and using the length of the remainder. Thus a mark seen by $y$ at tolerance $H$ is seen by $x$ at tolerance $H'$. For all sufficiently large $t$, the total $p_{t-s}$-mass of exceptions $v$ for any one $y$ is at most $\eta$ by (10). Hence $p_t\le p_s*p_{t-s}$ and (7) give
$$
 \sum_{x\text{ unmarked}}p_t(x)\le C_1\eta \tag{11}
$$
using this finite list and tolerance $H'$, with $C_1$ independent of $\eta$.

## 6. The connection operator

For a finite nonempty set $A$ apply Section 2 with the last list, $H'$, $D$, and exceptional fraction $\eta$. At each good point $z$ sum $p_t$ over $z^{-1}A$. By (10)–(11) the two directions and unmarked elements cost at most $(2+C_1)\eta$. The remaining terms cost at most $N C/(1+t)^2$. Bad points cost at most $C$ each by (7). First send $t$ to infinity and then $\eta$ to zero to get
$$
 \rho_t=\sup_A |A|^{-1}\sum_{x,y\in A}P_t^c(x,y)\longrightarrow0.
$$

For nonnegative, finitely supported unit vectors $f,g$ integrate over the unions of the level sets of $f^2$ and $g^2$ to get
$$
 \sum_{x,y}P_t^c(x,y)\min(f(x),g(y))^2\le 2\rho_t .
$$
The squared maximum in the same sum costs at most $2C$ by (7) and equality of row and column sums. Cauchy–Schwarz proves $\|P_t^c\|\to0$, since absolute inputs suffice. Choose one time with norm below one. The strict inequality persists at some $v>c$ by operator continuity at fixed time from [the growth proof](EIGEN.md) §1. Monotonicity and submultiplication give (1). Finite expected total occupation at each vertex excludes repeated local returns by exponential recovery lifetimes.
