# Finite lower and upper tests on products of trees and other graphs

On the Cartesian product $T_d\square H$ use the rate $\lambda$ along each ordered edge and recovery rate one. Here $T_d$ is the infinite regular tree of degree $d\ge3$. We treat **global** survival. The threshold is denoted by $c$. Sections 1–2 give complete tests under stated hypotheses, independent of the special estimates on regular trees. Sections 3–5 give smaller calculations for concrete graphs.

## 1. A survival test on expanding graphs

First consider any connected, locally finite infinite transitive graph satisfying the mass transport identity in [Section 3](../GROWTH.md). Suppose $|N_R(A)|\ge b_R |A|$ for every finite set $A$, where $N_R$ is the closed distance-$R$ neighborhood and $b_R\to\infty$. For fixed $R$ and $t>0$ let
$$
 p_R(t)=\Pr_\lambda^{\{o\}}(\xi_t\text{ contains some full ball of radius }R).
$$
We have the inequality
$$
 \mathbb E_\lambda^A|\xi_t|\ \ge\ p_R(t)|N_R(A)| . \tag{1}
$$
Indeed from each starting site send unit mass to the center of a uniformly chosen full ball in the state at time $t$, sending nothing if there is none. Almost surely there are only finitely many choices since the process starts at a singleton. This expected transport is diagonally invariant. Its row sums equal $p_R(t)$ and hence so do the column sums. Summing over targets in $N_R(A)$ counts at most the sum over all starts of the probability to intersect $A$ at time $t$. Reversal of the arrows gives (1).

If $p_R(t)b_R>1$ then the singleton mean $M(nt)=\mathbb E^{\{o\}}|\xi_{nt}|$ grows at least as $(p_R(t)b_R)^n$ by the Markov property. This contradicts subcritical exponential decay by [Section 1 of the general argument](../GROWTH.md). The strict test persists at a slightly smaller positive rate, since it holds already in a sufficiently large finite ball, by nonexplosion. Thus $\lambda>c$.

Conversely suppose $\rho_\lambda>0$ is the probability of eternal survival from one site. For each fixed $R$, $p_R(t)\to\rho_\lambda$ as $t\to\infty$. To prove this at integer times, on survival the population tends to infinity along integers. Indeed after any visit at integer time to a nonempty state of at most $a$ sites there is a uniform positive chance of extinction within the next unit by suppressing arrows from those sites and requiring their recoveries. On extinction the population is eventually zero. From a large configuration select many sites at pairwise distances greater than $2R$ by bounded degree. In the last unit each of their disjoint balls can be filled independently with a uniform positive probability using internal clocks. This proves the limit by conditioning at the preceding integer. A last interval of length between one and two with a uniform forcing probability handles all times. Choose $R$ with $b_R\rho_\lambda>1$ and then an integer $t$ large enough to pass the strict test. Thus the tests are complete, and positive survival at $c$ is impossible.

With effective graph data and computable diverging lower bounds $b_R$ this is a finite search. Confine the process to a larger ball, only counting fully contained output balls. Exact rational intervals for the desired probabilities at rational times follow by uniformization of the finite chain. For example use a rational clock rate $L$ larger than the largest exit rate, iterate the stochastic matrix $I+G/L$, and weight the $j$th iterate by $e^{-Lt}(Lt)^j/j!$. After the ratio of successive terms is below $1/2$ the remaining tail is at most twice its first term. Taylor bounds or reciprocal bounds on the positive series give rational enclosures for the exponential. On the other side $M(t)<1$ for some integer $t$ holds exactly below $c$. The full mean differs from the mean confined to radius $r$ by at most $\sum_{j>r}(\lambda Dt)^j/j!$ for degree $D$, by counting all ordered walks leaving the ball. The two searches on rational rates produce arbitrarily short certified intervals. See [Swart, Theorem 1.2](https://arxiv.org/abs/math/0507578) for qualitative exponential growth on nonamenable groups.

## 2. Independent descendant trees

Assume now that $G=T_d\square H$, where $H$ is connected, transitive, unimodular, of bounded degree and subexponential volume growth. This includes finite transitive graphs and integer lattices. The product satisfies the transport assumption under the product action, by applying mass transport in each coordinate. The expansion estimate holds with $b_R=(d-1)^R$ by applying regular tree expansion within each layer.

Delete one tree edge and take the component on one side rooted at the cut. Use its product with $H$, with one initial occupied site in the root fiber. Write $M_+(t)$ for the expected population there. The following is a complete survival test.

* Take a finite ball in this rooted product and suppress external arrows. Choose a rational time $t>0$ and a positive integer $j$.
* Count the number of distinct tree vertices at depth $j$ whose fibers contain an occupied site at time $t$. Require its expectation to exceed one.

For sufficiency keep one site at each counted vertex. Subsequent processes can be confined to the mutually disjoint forward subtrees, ignoring everything else. A forward subtree with its root fiber is isomorphic to the initial rooted product and all choices of the site within that fiber give the same offspring law. Fresh clocks in independent subtrees in successive intervals give a Galton–Watson process with mean greater than one. This yields survival and, by finite-time continuity, survival at slightly smaller rates.

For necessity let $S(t)$ be the expected population in the root fiber of the **full** product from one site in that fiber. Then
$$
 M(t)\le S(t)+d\lambda\int_0^t S(s)\,M_+(t-s)\,ds. \tag{2}
$$
A path to any site outside the root fiber makes a last departure along one of the $d$ outgoing tree directions. Sum over all such arrows with occupied source, using for the future only paths confined to that forward subtree. The Poisson insertion formula, or conditioning on each arrival and using fresh increments, gives (2). There is no conditioning on an arrow actually being last.

By the ordered-walk bound, outside a ball of radius $C(1+t)$ the expected population is exponentially small for sufficiently large $C$, uniformly for either process at this fixed rate. The root fiber inside the ball has subexponential size in $t$, so $\limsup t^{-1}\log S(t)\le0$. On survival with positive probability, Section 1 gives exponential growth of $M$ along a sequence. By (2), $\limsup t^{-1}\log M_+(t)>0$ as well. Indeed otherwise both factors in the integral are bounded by $C_\delta e^{\delta t}$ at time $t$ for every $\delta>0$.

Inside the linear-radius ball the maximum number of sites in any one fiber is subexponential, and there are only $O(1+t)$ possible depths. Thus the expected number of distinct occupied fibers exceeds one at some positive depth and some time. Otherwise the expected population there would be subexponential. By increasing finite balls, the same strict inequality holds in one finite restriction, and by continuity at a rational time. This proves completeness.

## 3. A smaller first-arrival test

For a fixed depth $j$ keep just the internal fibers at depths $0,\ldots,j-1$ of the rooted product. Use finite $H$ here. From one seed let the process run internally to extinction. Count a child for each distinct depth-$j$ tree vertex to which there was at least one arrow from an occupied site. Ignore all arrows from that depth into the internal region. If $P$ is the probability of reaching a specified child then the offspring mean is
$$
 (d-1)^j P . \tag{3}
$$
Start a child at its first incoming arrow from an occupied source and use only its own forward subtree from then on. The internal process and its boundary arrows use no clocks inside those forward subtrees. Thus, conditionally on all choices of times, sites and children in one step, the new processes have independent fresh diagrams. Iterating gives the Galton–Watson test again. An infinite line of descent cannot accumulate in finite time by the ordered-walk bound from the initial site. As before, strictness persists at a smaller rate. We do not require this first-arrival variant alone to be complete.

For the hitting calculation choose one designated final child. For a nonempty internal configuration $A$ let $u(A)$ count occupied sites in the designated child's parent fiber, and $n_A(y)$ the occupied internal neighbor count of a vacant site $y$. The hitting probability $f$ satisfies $f(\varnothing)=0$ and
$$
 \left(|A|+\lambda u(A)+\lambda\sum_{y\notin A}n_A(y)\right) f(A)
 =\lambda u(A)+\sum_{x\in A}f(A\setminus\{x\})
  +\lambda\sum_{y\notin A} n_A(y)f(A\cup\{y\}). \tag{4}
$$
Here all sums stay in the internal graph. At each indicated trial rate, start the unknowns at zero and update by (4), rounding **down** at each update. Every iterate is a lower bound, whether the updates are simultaneous or performed in place, by positivity of all coefficients on the right. It suffices to exceed the threshold in (3) once.

## 4. A lower test from adjacent fibers

For $H=K_m$, the complete graph on $m$ vertices, identify each fiber's occupied configuration with a subset $X$ of $\{1,\ldots,m\}$. Use a nonnegative function on finite configurations given by
$$
 V=\sum_x F(X_x)+\sum_{\{x,y\}\in E(T_d)} G(X_x,X_y).
$$
Take $F(\varnothing)=0$, set $G$ to zero if either argument is empty, and take $G$ symmetric. Also take an antisymmetric function $T$ of two arguments. The tables use only the cardinalities and intersection sizes. For each listed row, `F,k,v` sets $F$ at size $k$ to $v$. A row `G,k,l,i,v` specifies the value for the unordered pair of sizes $k,l$ with intersection $i$. The analogous `T` entry gives the signed transfer when the first size is smaller. Reversing the order negates it, and $T=0$ at equal sizes.

For central state $X$ and adjacent states $Y_1,\dots,Y_d$ write
$$
 W(X)=F(X)+\sum_i G(X,Y_i).
$$
A change at $X$ alters $V$ by the change in $W$, since all other terms in $V$ are fixed. Check
$$
 2F(X)+\sum_i G(X,Y_i)\ge |X|,\qquad
 \sum_{a=1}^m c_a(X)\big[W(X\triangle\{a\})-W(X)\big]
  +\sum_i T(X,Y_i)\le -\epsilon\,1_{\{X\ne\varnothing\}}
 \tag{5}
$$
for some common $\epsilon>0$. Here $c_a(X)=1$ on occupied sites, and otherwise
$c_a(X)=\lambda(|X|+\sum_i 1_{\{a\in Y_i\}})$.
The first inequality summed over all tree vertices gives $2V\ge N$, the total occupied population. The finite tables also give $V\le C N$ for a constant $C$, as all nonzero terms touch occupied fibers. In the second inequality the transfers cancel in pairs. The result is $G_\lambda V\le-\epsilon N/m$ for every finite configuration. Stopping at population cutoffs and using nonnegativity yields integrability of the expected population. By the strict subcritical criterion this proves $\lambda<c$. The same tables do not rely on tree geometry on this side of the test.

## 5. Integer calculations

Run `python3 -BS verify.py` here. It checks (5) at the exact lower rates and (4) at the exact upper rates. See [the output](check.log), including the strict drift margins and offspring means. The process on each indicated product has its global threshold **strictly between** the two rational rates.

| Tree degree $d$ | Clique size $m$ | Lower rate | Upper rate | Export depth |
|---:|---:|---:|---:|---:|
| 3 | 2 | $273431/786432$ | $46249/100000$ | 3 |
| 3 | 3 | $283645/1048576$ | $9963/25000$ | 2 |
| 3 | 4 | $290969/1310720$ | $32023/100000$ | 2 |
| 4 | 2 | $2089/8192$ | $8031/25000$ | 2 |
| 4 | 3 | $273503/1310720$ | $2607/10000$ | 2 |
| 5 | 2 | $53005/262144$ | $23749/100000$ | 2 |
| 6 | 2 | $43983/262144$ | $18981/100000$ | 2 |
| 9 | 2 | $32839/294912$ | $1197/10000$ | 2 |

[verify.py](verify.py) uses all central subsets and all multisets of adjacent subsets. Permuting adjacent fibers has no effect. For (4), [blocks.py](blocks.py) permutes isomorphic sibling subtrees while preserving the path to the designated child. Such permutations preserve all transition counts to each class, including the export rate. Coordinates within a clique are retained. The scale is $10^{15}$ with in-place updates.

The optional [second implementation](cross.cpp) retains **all** labeled configurations, performs simultaneous updates with scale $10^{11}$ and uses a different ordering of vertices. Run `g++ -std=c++20 -O3 cross.cpp -o cross && ./cross` to reproduce [the independent output](cross.log). The optional [fit](fit.py) and [search](probe.py) use numerical optimization with SciPy to choose the inputs. The proofs require only the integer tests and the given inputs.
