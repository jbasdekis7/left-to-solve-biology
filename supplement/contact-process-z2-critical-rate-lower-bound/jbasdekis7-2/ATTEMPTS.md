# Monotone algebraic lower bounds by counting occupied-site updates

Consider the nearest-neighbor contact process on $\mathbb Z^2$ with unit recovery, rate $\lambda$ per ordered edge and global survival threshold $c$. This construction gives a nondecreasing sequence $d_n\uparrow c$ of real algebraic numbers of degree at most $n$. Bisection uses a finite recursion with fewer than $C\,14^n$ sets, including auxiliary states. We also give two ways to certify error. One uses directional weights. The other uses a single degree-$n$ polynomial for survival after $n$ updates. Both quantitative rates are too slow for accurate numerics.

Count recovery and outgoing arrow rings from all occupied sites, including arrows into already occupied sites. At each update choose a uniformly random occupied site. With probability $1/(1+4\lambda)$ delete it, and with probability $\lambda/(1+4\lambda)$ in each of the four directions add the corresponding neighbor. The empty state stays empty. Write $P_\lambda$ for this transition operator and $A_j$ for the state after $j$ updates starting from the singleton at zero.

## 1. A terminal bound from pair overlaps

For each $\lambda\ge c$ there exists a translation- and square-symmetric, increasing function $V$ on finite sets with diminishing increments, $V(\varnothing)=0$, $V(\{x\})=1$ and $P_\lambda V=V$. At $c$ use the [normalized susceptibility limit](EXACT.md). At $\lambda>c$ use survival from the set divided by survival from a singleton. The union description in a common diagram gives diminishing increments in both cases.

For an adjacent pair $E$ harmonicity from a singleton gives $V(E)=1+1/(4\lambda)$. At $E$ the sum of the two recovery losses is $1/(2\lambda)$ and each of six exterior birth gains is at most $1/(4\lambda)$ by diminishing increments. Thus $\lambda\ge1/3$, in particular $c\ge1/3$.

Put $D(x)=2-V(\{0,x\})$ and $\gamma=1-1/(4\lambda)$. Then $D(y)=\gamma$ on nearest neighbors. For $x\ne0$, harmonicity and symmetry under interchange of the two points give
$$
 1-D(x)=\lambda\sum_{y\sim0}
 [V(\{0,x,y\})-V(\{0,x\})].
$$
Each increment is at most $1-\gamma$ by comparison to the base $\{0\}$. Comparing the two sets $\{0,y\}$ and $\{x,y\}$ by submodularity also bounds it by $1-\gamma+D(x)-D(x-y)$. Since $4\lambda(1-\gamma)=1$,
$$
 D(x)\ \ge\ \lambda\sum_{y\sim0}(D(x-y)-D(x))_+.
$$
Define rational weights $w(x)$ for nonzero lattice vectors, using $w(x)=1$ at distance one in the $1$-norm. For larger distances let $J(x)$ be the neighbors of $x$ one step closer to zero in this norm, $m=|J(x)|$, and set
$$
 w(x)=\frac{\sum_{v\in J(x)}w(v)}{3+m}.
$$
Keeping only those neighbors in the preceding inequality and using $\lambda\ge1/3$ gives $D(x)\ge\gamma w(x)$ by induction.

For nonempty $A$ let $W(A)$ be the maximum total weight of a spanning tree on $A$ with edge weights $w(x-y)$. Adding points after their parents on such a tree shows
$$
 V(A)\le |A|-\gamma W(A).
$$
On adjoining a point the gain is at most its gain relative to its parent alone.

## 2. The recursion

For trial rates $\lambda\ge1/3$, set $T_j(\varnothing)=0$ and define for nonempty $A$
$$
 T_0(A)=
 \max_{\varnothing\ne B\subseteq A}
 \big[4\lambda(|B|-1)-(4\lambda-1)W(B)\big],
 \qquad
 T_{j+1}(A)=\min(T_0(A),P_\lambda T_j(A)).
 \tag{1}
$$
The maximum ensures monotonicity in the initial set. All $T_j$ vanish on singletons and are nonnegative, with $T_0(E)=1$. For $\lambda\ge c$, Section 1 and induction give $T_j(A)\ge4\lambda(V(A)-1)$ on nonempty sets. For the induction at population at least two all one-step outcomes are nonempty, and the singleton is an immediate equality. Thus $T_j(E)=1$ for $\lambda\ge c$.

These functions decrease weakly in $j$ by positivity of $P_\lambda$. They increase weakly in $A$ and in $\lambda$. This holds for $T_0$ since $W(B)\le |B|-1$. For the induction in $A$, if $\varnothing\ne A\subseteq B$, the uniformly chosen site from $B$ is in $A$ with probability $|A|/|B|$. Then we can couple the updates using the same site and outcome, preserving inclusion. Otherwise the updated $B$ contains $A$. Hence
$$
 P_\lambda T_j(B)\ge
 \frac{|A|}{|B|} P_\lambda T_j(A)+
 \left(1-\frac{|A|}{|B|}\right) T_j(A)
 \ge T_{j+1}(A).
$$
Taking the minimum with $T_0(B)$ preserves the last bound. The induction in $\lambda$ now follows since increasing the rate changes some deletions to additions.

Define
$$
 d_n=\min\{\lambda\ge1/3:T_{n-1}(E)=1\},\qquad n\ge2.
 \tag{2}
$$
All finite recursions are continuous. Thus $1/3\le d_n\le d_{n+1}\le c$, and the test for equality in (2) holds exactly on $[d_n,\infty)$. For any fixed input set, each $T_j$ is given piecewise by finitely many polynomials of degree at most $j+1$ divided by $(1+4\lambda)^j$. This follows by induction, clearing the denominator when taking the minimum. If $d_n>1/3$, choose an expression attained along a sequence increasing to $d_n$ strictly from below. Its difference from one is nonzero along that sequence and vanishes at $d_n$. Clearing the denominator gives a nonzero polynomial of degree at most $n$.

## 3. Convergence and an error bound

At $\lambda=d_n$ we have
$$
 1\le \mathbb E_\lambda|A_n|. \tag{3}
$$
Indeed put $H_j=1+T_j/(4\lambda)$ on nonempty sets and $H_j(\varnothing)=0$. Then $H_0(A)\le|A|$ and $H_{j+1}\le P_\lambda H_j$ for $0\le j<n$. At a singleton the latter inequality follows by $T_j(E)=1$ throughout this range. Iterating proves (3).

For fixed $\lambda<c$, the total update count $K$ through extinction has finite expectation $(1+4\lambda)\chi_\lambda$ by compensation, using [finite subcritical susceptibility](EXACT.md). Thus $\mathbb E|A_n|\le(n+1)\Pr(K>n)\to0$. If the limit of $d_n$ were less than $c$, a fixed rate between the two would satisfy (3) for every $n$ by the same proof. This is impossible.

For an explicit error, put $M=27\cdot2^{75}$ as in [the four-arc contraction](QUARTERS.md) and $r=\lfloor n^{1/3}\rfloor\ge32$. At $\lambda=d_n$, reflection symmetry and (3) imply
$$
 \mathbb E_\lambda\sum_{x\in A_n} z^{x_1}\ge 1
 \qquad(z>1).
$$
Hence the first positive root $b_n(z)$ in [the directional construction](ANGULAR.md) satisfies $b_n(z)\le d_n$. For every positive integer $R$, use its estimates (2)–(3) with $z=1+1/R$. Since $c\le1$, $c-a_\theta\le\log(c/a_\theta)$. We get
$$
 0\le c-d_n\le
 \frac{64R\log(2(n+1))}{r}
 +16(R+1)^{-1/M}\big[1+\log(4(2R+1)^2)\big].
 \tag{4}
$$
Taking $R=\lfloor r^{M/(M+1)}\rfloor$ gives $O((\log n)n^{-1/(3M+3)})$. In particular
$$
 c=d_2+\sum_{n=2}^\infty(d_{n+1}-d_n)
$$
with nonnegative increments and a computable tail bound.

## 4. An upper polynomial using the same updates

Here is an alternative algebraic upper bound. Let $s_n(\lambda)=\Pr_\lambda(A_n\ne\varnothing)$. Then $(1+4\lambda)^n s_n(\lambda)$ is a polynomial with nonnegative rational coefficients of degree at most $n$. The event is $K>n$ where $K$ counts all updates, taken infinite on survival. When the rate increases, every update counted in the smaller common graphical process is also counted in the larger one. Consequently $s_n$ increases in $\lambda$, even though the two processes need not be ordered at their respective $n$th updates. Strict increase follows by requiring no original arrows out of zero before its first recovery and at least $n+1$ extra arrows from zero to an adjacent site before that recovery, within a fixed finite time. The limits at zero and infinity are zero and one, the latter by taking the first $n$ updates to be arrows.

For each integer $j\ge4$ take
$$
 n_j=2^{38+(6M-1)j},\qquad
 s_{n_j}(u_j)=8\cdot2^{-j}.
$$
The real positive root $u_j$ is unique and
$$
 \max\{d_{n_j},(1-8\cdot2^{-j})u_j\}\le c<u_j. \tag{5}
$$

To prove this set $R_j=2^{Mj}$ and $t_j=2^{32+(4M-1)j}$ for $j\ge0$. At $c$ we have $\pi_c(R_j)\le2^{-j}$, and survival through time $t_j$ has probability $p_j\le5\cdot2^{-j}$. For the latter assertion start with $p_0\le1$ and use [the translation estimate in Section 6](polynomial.md) with $t_j/4\ge t_{j-1}$. This yields
$$
 p_j\le4\cdot2^{-j}+2592R_j^4 p_{j-1}^2/t_j
 \le 5\cdot2^{-j}.
$$
If $K>n_j$ but there is neither exit at $R_j$ nor survival through $t_j$, more than $n_j$ rings occur in that time from sources in $Q_{R_j-1}$. The unrestricted count of all such rings has Poisson mean at most $5(2R_j-1)^2t_j\le 5n_j/16$. Its upper tail is at most $e^{-n_j/4}<2^{-j}$ by the exponential moment at $\log2$. Hence $s_{n_j}(c)<7\cdot2^{-j}$. The strict upper bound in (5) follows. The lower bound follows from (2) and [the survival chord](EXACT.md), since $1-c/u_j\le \rho_{u_j}\le s_{n_j}(u_j)$.

## 5. Evaluation and first terms

For any trial rate the needed ordinary states are reached from the initial singleton in at most $n$ steps. The same states suffice to evaluate (1), including starting at $E$ after its formation in one step. For the auxiliary subset maximum store, at each set $A$ and cardinality $m$, the minimum $W(B)$ over its subsets of size $m$. When $m=|A|$ compute $W(A)$ by a maximum spanning tree. For smaller $m$ take the minimum over the tables after deleting one point.

To count states, use the rooted connected encoding of [Section 7 of the directional proof](ANGULAR.md). For a visited set of size $k$, let $j$ be the number now vacant. Then $k+j\le n+1$, and marking an arbitrary subset of the remaining sites gives at most
$$
 \sum_{k+j\le n+1,\ k\ge1}\left(\frac{27}4\right)^k\binom{k}{j}2^{k-j}
 \le 14^{n+1}\sum_{k\ge1}\left(\frac{783}{784}\right)^k
 =783\cdot14^{n+1}.
$$
This includes all subsets needed for the auxiliary tables.

The [companion script](attempts.py) verifies the following enclosures by integer arithmetic and bisection. It works modulo translations and all eight square symmetries. Displacements in a reachable set have $1$-norm at most $n$ by connectivity of the visited set. Hence the weight denominator divides $20^{n-1}$ by its recurrence. The denominators from site choices are cleared one step at a time by least common multiples. At depth eight the [output](attempts.log) lists 3,748 states and 28,231 states including the auxiliary subsets.

| $n$ | Strict lower bound for $d_n$ | Upper bound for $d_n$ |
|---:|---:|---:|
| 3 | 0.337036907432 | 0.337036907433 |
| 4 | 0.340300179229 | 0.340300179230 |
| 5 | 0.342886727266 | 0.342886727267 |
| 6 | 0.345078484800 | 0.345078484801 |
| 7 | 0.346945567466 | 0.346945567467 |
| 8 | 0.348571413067 | 0.348571413068 |

The strict lower column gives certified lower bounds for $c$. The upper column bounds only the individual approximants. For the upper side of (5) the stated degree is far beyond this example.
