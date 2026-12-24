# Predicting a unique cut from the two histories

Use unit recoveries and the hypotheses on the two moving measures $m_s,n_u$ from the [crossing proof](crossing.md). In particular, $m$ is supported on finite sets, the measures are translation invariant, and their one-site masses are at most one throughout the interval $[0,T]$. No excessive-function assumption is needed until Section 4. Let $a$ be the crossing mass per unit volume, and $Z_s$ the set of possible positions at time $s$ of paths across the whole diagram. We allow auxiliary marks on the two histories. At every deterministic pair of times, the two marked histories and the intervening clocks are mutually independent, with the original unmarked marginals. Shared external randomness such as a grid shift is conditioned on first, with these hypotheses holding conditionally.

For each $u$, give each site $j\in B_u$ a label $\ell_u(j)$ from a countable alphabet. This can depend on the entire upper history from $T$ backward to $u$, including the starting set. For $s<u$, let each $i\in A_s$ predict a label $p_{s,u}(i)$ using the entire lower history from zero to $s$. The labeling and prediction rules must be measurable. The labeling rule is fixed for a given $u$ across all $s$. The predictor can use both deterministic times. Write $\widehat n_u$ for the upper history measure and assume each label $k$ has bounded total weight
$$
 w_k(u)=\sum_j\int 1_{\{j\in B_u,\ \ell_u(j)=k\}}\,d\widehat n_u\le W .
$$

For simplicity count both cut sites $i,j$ only in a fixed finite nonempty window $Q$. Let $P_Q(s,u)$ be the mass of the event
$$
 Z_s=\{i\},\quad Z_u=\{j\},\quad i,j\in Q,\quad p_{s,u}(i)=\ell_u(j),
$$
summed over possible $i,j$ and divided by $|Q|$. For $1\le r\le T$ put $\mathcal D_r=\{0\le s<u\le T:r\le u-s<2r\}$. There are nonnegative numbers $q_r$ independent of the labels and predictions, summing to at most $a$ over dyadic $r$, such that
$$
 \frac1{Tr}\int_{\mathcal D_r}P_Q(s,u)\,ds\,du
 \ \le\ 2^{5/4}\left(\frac{W q_r}{r^2}\right)^{1/4}.
 \tag{1}
$$
In fact the right side can be multiplied by $D_Q^{1/2}\le1$, where $D_Q$ is a mean number of occupied labels defined below.

## 1. The energy before averaging

For fixed finite $A$ at time $s$ and arbitrary $B$ at time $u$, write
$$
 d_j(A,B;s,u)=\Pr(\xi_{u-s}^A\cap B=\{j\}).
$$
The unaveraged version of the backward martingale bound is
$$
 e_*(s,u)=\int d_0(A,B;s,u)^2\,dm_s(A)\,dn_u(B),\qquad
 \int_s^T e_*(s,u)\,du\le a .
 \tag{2}
$$
Indeed the recovery decrement at $j$ in the backward hit martingale with target $A$ is exactly $d_j$. Fixing $A$, its total squared recovery cost integrated against $n$ is bounded by $n_s(B:B\cap A\ne\varnothing)$ by the square martingale bound in [Section 3 of the two-cut proof](quantitative.md). Now integrate in $A$ against the restriction of $m_s$ to finite nonempty sets with lexicographic minimum zero. Translating each term of the sum over $j$ to zero recovers the full $m_s$, since each set has just one minimum and $n_u$ is invariant under translations. The right side becomes $a$ by the anchored formula in [the block proof](blocks.md). This proves (2) by Tonelli. Take $q_r=T^{-1}\int_{\mathcal D_r}e_*(s,u)\,ds\,du$.

## 2. Terminal tests for the labels

For a given upper history set
$$
 B_{u,k}=\{j\in B_u\cap Q:\ell_u(j)=k\},\qquad
 f_{u,k}(A)=\int 1_{\{A\cap B_{u,k}\ne\varnothing\}}\,d\widehat n_u .
$$
This is a bounded increasing local function vanishing at the empty state. The total mean number of hit labels per site is
$$
 D_Q=\frac1{T|Q|}\int_0^T\sum_k\int f_{u,k}(A)\,dm_u(A)\,du\le1 .
$$
Indeed the number of hit labels is at most the number of common sites in $Q$, and both one-site masses are at most one. If $D_Q=0$ the assertion is immediate.

Fix $s,u$ and a lower history up to $s$, with current set $A$. Write $H_{ik}$ for the mass over the remaining diagram and upper history of the indicated successful prediction from $i$ with label $k$. Put $H_k=\sum_i H_{ik}$ and $N_k=|\{i\in A\cap Q:p_{s,u}(i)=k\}|$. A path through a unique start position $i$ that hits $B_{u,k}$ is destroyed by deleting $i$. By additivity, with $F_k=P_{u-s} f_{u,k}$,
$$
 H_{ik}\le 1_{\{i\in A\cap Q,\ p_{s,u}(i)=k\}}
 \big[F_k(A)-F_k(A\setminus\{i\})\big].
 \tag{3}
$$
Also the last unique cut alone gives
$$
 H_k^2\le W\int\sum_{j\in B_{u,k}}d_j(A,B_u;s,u)^2\,d\widehat n_u
 \tag{4}
$$
by Cauchy on the measure of marked pairs (history, site). The conditions on $Z_s$ and the prediction were dropped in (4).

## 3. Interpolating the two estimates

Write $d\sigma=d\widehat m_s\,ds\,du$ on $\mathcal D_r$ for the lower history measure and the two time integrations. For each fixed $u,k$ use the convex martingale bound of the two-cut proof on the forward process with terminal test $f_{u,k}$ and truncation height $h>0$. The convex function is $x^2$ up to $h$ and $2hx-h^2$ thereafter. By (3), Cauchy and monotonicity of $F_k$, with the quotient defined as zero at $N_k=0$,
$$
 \sum_k\int_{\{F_k\le h\}}\frac{H_k^2}{N_k}\,d\sigma
 \le 2hD_Q T |Q|,\qquad
 \sum_k\int N_k\,d\sigma\le Tr |Q|.
$$
The second bound uses only that each starting site makes one prediction. Equation (4), translation invariance before labeling and (2) give
$$
 \sum_k\int H_k^2\,d\sigma\le W |Q| T q_r,\qquad
 \sum_k\int F_k\,d\sigma\le r D_Q T |Q|.
$$
The last inequality uses $m_s P_{u-s}=m_u$. By Cauchy on the small part and Cauchy with Markov's inequality on the large part,
$$
 \frac{\sum_k\int H_k\,d\sigma}{Tr |Q|}
 \le \sqrt{\frac{2hD_Q}{r}}
    +\sqrt{\frac{Wq_r D_Q}{rh}} .
$$
Choose $h=\sqrt{Wq_r/2}$. If $Wq_r=0$, (4) and the summed energy bound already give the claim. This proves (1) with the stated factor $D_Q^{1/2}$.

For cubes $Q$ tending to the full lattice and translation-covariant events one can impose only $j\in Q$ when taking the limit. Indeed the boundary layer of width $\lceil\sqrt R\rceil$ in a cube of radius $R$ has vanishing relative volume. For inner $j$ the omitted starting sites require a path of at least $\lfloor\sqrt R\rfloor$ arrows in at most $T$ time. The ordered-arrow tail times the two one-site bounds tends to zero for fixed $T$. This argument also applies when the rule uses a uniformly translated grid, after averaging over its offset.

For example, use the label $j+v_u(j)$ rounded down to a grid cube of side $L$, where the marked upper history law is translation invariant and $v_u(j)$ is any lattice displacement determined from that history in a translation-covariant manner. Then $w_k\le L^d$ by summing over translations. The predicted location from $i$ can use any lower history. Averaging over a common uniform grid shift, two positions at maximum-norm distance at most $L/2$ receive the same label with probability at least $2^{-d}$. Thus (1) applies to the probability of predicting the shifted position to this accuracy. No independence of $v_u(j)$ and the trajectory above the cut is needed.

## 4. A gain for the unshifted problem

Suppose the upper hit function is excessive as in the [block proof](blocks.md). Use labels given by the cubes of a deterministic grid of side $L$ and predict the cube containing the starting site. Use $Q$ a union of full grid cubes. Then $D_Q$ is the time average of $A_L(u)$ there. By (17) of that proof
$$
 D_Q\le C F_d(L)+L/T,\qquad 1\le L\le T .
$$
Here $F_d$ denotes the crossing supremum of that proof, not the spatial root mean square from the extinction proof. In the last $L$ time units one simply uses $A_L(u)\le1$.

In dimension two take $L=\lceil C_0 r\rceil$ for a sufficiently large constant $C_0$. Except for paths of displacement greater than $L/2$, whose mass per site is at most $C e^{-c_1r}$ by ordered arrows, the two locations belong to the same grid cell with probability at least $1/4$ under a uniform shift. Applying (1) and letting $Q$ increase gives, for $1\le r\le\sqrt T$ and $T$ sufficiently large,
$$
 \frac1{Tr}\int_{\mathcal D_r}K(s,u)\,ds\,du
 \le C\big(F_2(L)+T^{-1/2}\big)^{1/2}q_r^{1/4}+C e^{-c_1r}.
 \tag{5}
$$
Use the notation $\bar b=T^{-1}\int_0^T \Pr_M(Z_s=\{0\})\,ds$, with $\Pr_M$ denoting mass under the product measure, which need not be a probability. For each dyadic $B$ with $T^{1/3}\le B\le\sqrt T$, the interval argument preceding (15) of the block proof gives
$$
 \bar b^2/a\le C/B+
 C\sum_{1\le r<B,\ r\ \mathrm{dyadic}}\frac rB
 \frac1{Tr}\int_{\mathcal D_r}K(s,u)\,ds\,du .
$$
Assume $a>0$. The contribution from $r<T^{1/6}$ is at most $C T^{-1/6}$ since $K\le1$. With $\mathcal L_k$ as in [the consecutive-logarithm result](consecutive.md), for each fixed $k\ge2$ the factor $F_2(L)+T^{-1/2}$ in (5) is uniformly $o(1/\mathcal L_k(T))$ over all the remaining lags. The little-$o$ is uniform because $L$ lies between fixed positive powers of $T$ up to constants, and all the iterated logs from the second onward are asymptotically equivalent there. Average over $B$, interchange the dyadic sums using $\sum_{B>r} r/B\le1$, then apply Hölder and (2). We get
$$
 \bar b^2 \le C a T^{-1/6}
    + o\left(a^{5/4}(\log T)^{-1/4}\mathcal L_k(T)^{-1/2}\right).
$$
Since $a\le F_2(T)=o(1/\mathcal L_k(T))$, this proves
$$
 \bar b=o\left((\log T)^{-1/8}\mathcal L_k(T)^{-7/8}\right).
 \tag{6}
$$

Using the lower bound on the mean unique-cut mass in the [two-rate argument](crossing.md), (6) implies
$$
 \frac{h\chi_\lambda}{(\log(1/h))^{1/8}\mathcal L_k(1/h)^{7/8}}\longrightarrow\infty .
$$
Using it instead with the [derivative identity](differential.md), splitting off $p\le\chi_\lambda^{-1/2}$ as there and otherwise taking $T=\chi_\lambda p/2$, gives
$$
 \chi_\lambda+\lambda\chi'_\lambda
 =o\left(\frac{\chi_\lambda^2}{(\log\chi_\lambda)^{1/8}\mathcal L_k(\chi_\lambda)^{7/8}}\right).
$$
These estimates improve the power of the product of iterated logarithms from $5/8$ to $7/8$. They leave open a strict power improvement over $h^{-1}$ on the square lattice.
