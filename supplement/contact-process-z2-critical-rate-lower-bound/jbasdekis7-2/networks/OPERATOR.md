# From a connection operator to certified critical intervals

Consider the undirected unit-recovery contact process on an infinite connected vertex-transitive graph of degree $D$. Write $c$ for the threshold of global survival. With one seed at $x$ let
$$
 P_t^\lambda(x,y)=\Pr_\lambda^{\{x\}}(y\in\xi_t),\qquad
 M_\lambda(t)=\sum_y P_t^\lambda(x,y).
$$
We use the operator norm on $\ell^2$ of counting measure. Suppose we have a certified upper rate $U\ge c$ and a finite bound
$$
 I\ \ge\ \int_0^\infty\|P_t^c\|_{2\to2}^2\,dt. \tag{1}
$$
Then the normalized critical function of [the general argument](GROWTH.md) satisfies
$$
 h(A)\ \ge\ \alpha |A|,\qquad
 \alpha=\frac1{(1+DU)I}. \tag{2}
$$
The proof uses a conditional expectation martingale and avoids a path disjointness assumption. The condition can be verified by a separate one-time estimate or a quadratic inequality. This gives a criterion on graphs with cycles and infinitely many points in each fiber of a Cartesian product.

## 1. A square-sum estimate

Take a finite nonempty set $A$ and a rate $\lambda<c$, suppressing this superscript for now. Write $X=\int_0^\infty M(t)\,dt<\infty$ and $Z_x(t)=|\xi_t^{\{x\}}\cap A|$. By reversal of the graphical construction and symmetry of the two ordered arrow rates,
$$
 \sum_x\mathbb E Z_x(t)=|A|M(t),\qquad
 \sum_x\Pr(Z_x(t)>0)=\mathbb E|\xi_t^A|.
$$
For the prediction of $Z_x(t)$ at time $s$ consider the function $F_s(B)=\mathbb E|\xi_{t-s}^B\cap A|$. Adding or deleting a point $y$ changes $F_s$ by at most $(P_{t-s}1_A)(y)$ by additivity. Its value on the current state is a bounded martingale. Each recovery at $y$ and each active arrow into $y$ therefore contributes at most the square of that bound to its jump variation. Sum the expected contributions over starting sites $x$. At time $s$, the sum of occupation probabilities at any fixed vertex is $M(s)$ by duality, and there are $D$ neighbors supplying arrows. Including the squared starting predictions gives
$$
 \sum_x \mathbb E Z_x(t)^2
 \le \|P_t1_A\|_2^2+
 (1+D\lambda)\int_0^t M(s)\,\|P_{t-s}1_A\|_2^2\,ds. \tag{3}
$$
For precision, prove this first with all paths restricted to any one finite induced subgraph containing $A$, summing only over its starts. The finite-state backward equation gives the martingale variance identity. The full-space probabilities on the right dominate the restricted ones by coupling. Increase subgraphs to the full graph and use monotone convergence.

The nonnegative kernels at $\lambda$ are dominated entrywise by those at $c$, which also orders their operator norms by taking absolute inputs. Integrating (3) and using (1) bounds its left integral by $|A|I[1+(1+D\lambda)X]$. Apply Cauchy–Schwarz simultaneously over the starting site, time and probability space, with $Z_x=1_{\{Z_x>0\}}Z_x$. This gives
$$
 (|A|X)^2\le\left(\int_0^\infty\mathbb E|\xi_t^A|\,dt\right)
 |A| I [1+(1+D\lambda)X].
$$
Divide and let $\lambda\uparrow c$ along the subsequence defining $h$. Since $X\to\infty$, this proves (2).

## 2. Effects of the comparison

Suppose also that $|N_r(A)|\ge (2/\alpha)|A|$ for some integer $r$ and all finite sets $A$. Here $N_r$ denotes the closed neighborhood in graph distance. Sections 2–4 of [the stopped variance proof](TREE.md) now apply word for word, taking this $r$, the value (2) of $\alpha$, and our upper bound $U$. They give
$$
 1\le M_c(t)\le 1/\alpha,\qquad
 \frac{\alpha}{\alpha+t(1+DU)}\le\Pr_c^{\{x\}}(\xi_t\ne\varnothing)
 \le \frac{8K}{t},
$$
where $K=2(1+(1+DU)/\alpha)V/p$ and $V,p$ are specified there using $D,r,U$. In particular, exit probabilities on balls of radius $O(1/\epsilon)$ suffice for certified relative error of order $\epsilon$. This part uses transitivity and the specified comparison and expansion properties. It does not need a tree factor.

## 3. Verifying the norm condition

The semigroup comparison $P_{s+t}^\lambda\le P_s^\lambda P_t^\lambda$ holds entrywise by a union bound over possible sites at time $s$. Thus it is sufficient to show $\|P_T^U\|_{2\to2}\le b<1$ at a single time $T>0$. The operator norm up to time $T$ is bounded by $e^{DUT}$ by symmetry and branching domination of row sums. Consequently (1) holds with
$$
 I=T e^{2DUT}/(1-b^2).
$$
One may also obtain (1) directly from an inequality that accounts for adjoining occupied pairs, as follows.

Let $w$ be a strictly positive function on vertices and $s\le D$ satisfy $\sum_{y\sim x}w_y\le s w_x$ at every vertex. Assume
$$
 k=\frac{U}{2(1+U)},\qquad kD<1,\qquad
 \gamma=1+kUD-U(1-k)s>0 . \tag{4}
$$
Then one can take
$$
 I=\frac{1}{2\gamma(1-kD)^2}. \tag{5}
$$
Indeed set
$$
 S(A)=\sum_{x\in A}w_x,\qquad
 C(A)=\sum_{x\in A}\sum_{y\sim x,\ y\in A}w_y,\qquad
 W(A)=\sum_{x\in A}\sum_{y\sim x}w_y .
$$
At rate $U$ the generator gives
$$
 G_U S=-S+U(W-C),\qquad
 G_U C\ge -2C+U(DS+W-2C).
$$
A birth at $y$ adds $w_x+w_y$ for every occupied neighbor $x$. For the lower bound count only the contribution of the neighbor sending the arrow. This gives the second inequality, with each existing ordered pair lost at rate two. Thus $F=S-kC$ has
$$
 (1-kD)S\le F\le S,\qquad
 G_U F\le -(1+kUD)S+U(1-k)W\le-\gamma F.
$$
Start at a singleton and use the nonnegative local supermartingale $e^{\gamma t}F(\xi_t)$, stopping at arbitrarily large spatial and population cutoffs and removing them by Fatou's lemma. This allows unbounded $w$. It follows that $P_t^U w\le e^{-\gamma t}w/(1-kD)$. A symmetric nonnegative matrix $P$ with $Pw\le a w$ has $\ell^2$ norm at most $a$ by the weighted Schur test. For example bound each $2|f_x f_y|$ by $f_x^2 w_y/w_x + f_y^2 w_x/w_y$ in the quadratic form on finite support. This proves (5) by integrating the squared norm bound.

For $s<D$ we also have $|N_1(A)|\ge(2-s/D)|A|$. Apply the same Schur estimate to adjacency on $1_A$ to count at most $s|A|$ internal ordered edges. Each exterior vertex can receive at most $D$ of the remaining edges. Iteration supplies the needed $r$.

## 4. Example with an infinite fiber

On $T_9\square\mathbb Z$ take $D=11$, $U=1/7$ and $s=23/3$. Here $U$ follows by using one tree layer as in [Section 1](TREE.md). Choose $w(x,z)=3^{-\operatorname{dist}_{T_9}(o,x)}$. At nonroot tree vertices the ratio of the adjacency sum to $w$ is $3+8/3+2=23/3$. It is smaller at the root. Thus the calculation gives
$$
 k=1/16,\qquad \gamma=1/14,\qquad I=1792/25,\qquad
 \alpha=25/4608.
$$
Here $Us>1$, so the simple first moment bound with these inputs alone would give no decay in the weighted norm. The pair correction suffices. The expansion estimate from the tree factor is $|N_r(A)|\ge 8^r|A|$, so $r=3$ works in Section 2.

For the ordinary global lower bound, use $w=1$ in the generator calculation at an arbitrary trial rate $u$ in place of $U$. Then $\gamma=1-uD/(1+u)>0$ and $kD<1$ whenever $u<1/(D-1)$. The resulting exponential decay of the ordinary singleton mean proves $c\ge1/(D-1)$ on any transitive graph of degree $D$. This last use requires no prior upper estimate.

The operator condition concerns a connection over a **time interval**. For related uses of two-point operators in independent bond percolation see [Hutchcroft, *The $L^2$ boundedness condition in nonamenable percolation*](https://arxiv.org/abs/1904.05804). No percolation conjecture is an input to the proof here.
