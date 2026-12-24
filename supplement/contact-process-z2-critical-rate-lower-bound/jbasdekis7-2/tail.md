# A tail estimate for the density of unique cuts

We strengthen the [mixed martingale argument](mixed.md) on the square lattice. Take any rate $0\le\lambda\le c$, independent homogeneous endpoint measures, finite nonempty lower sets, and moving one-site masses at most one as there. No excessivity assumption is needed for the tail estimate. We use the lower measure anchored by lexicographic minimum zero, the ordinary upper measure and the independent diagram law. Denote this product by $\mathbb P_*$, its integral by $\mathbb E_*$ and the crossing mass by $a\le1$. Let $Z_s$ be the sites of all crossing paths at time $s$, put $E=\{s:|Z_s|=1\}$, and put $D=|E|/T$ with $|\cdot|$ denoting length here. Thus $\mathbb E_*D=\bar b$.

Write $P_d(T)$ for the supremum of $\mathbb P_*(D\ge d)$ over the stated rates and measures. We prove, for $0<d\le1$, $T\ge2$,
$$
 P_d(T)\le\frac{C_*}{(\log T)d^p},\qquad
 p=\frac{3+\sqrt 5}2. \tag{1}
$$
One ingredient is a restriction on pairs of points that jointly intercept every crossing. Another is that independent thinning of one endpoint can turn such an interception into a unique cut. These allow us to apply the same tail estimate on shorter intervals.

## 1. Restriction and induction

For a deterministic subinterval $[l,v]$ a translation-invariant nonnegative functional of the diagram there with endpoint sets $A_l,B_v$, vanishing on noncrossings, has the same integral if we start afresh with the moving lower measure $m_l$ anchored at $l$ and upper measure $n_v$. Indeed summing all translates of the law of $A_l$ obtained from the original anchored measure gives $m_l$ on nonempty sets. After integrating the independent upper endpoint and slab, the remaining function of $A_l$ is translation invariant. Restricting the sum of translates to sets of minimum zero counts each nonempty $A_l$ once.

This also works if we first thin one of the two endpoint sets, keeping each site independently with probability $1/2$ and discarding empty sets. The thinning commutes in law with translations, so the same argument anchors the new lower law. Every moving one-site bound holds by domination in a common diagram. All uses of thinning below are unconditional integrations after averaging over independent colors. There is no conditioning of the shorter experiment on a crossing elsewhere.

We prove (1) by induction from lengths up to $\sqrt T$ to length $T$, starting with a sufficiently large fixed compact range of lengths by taking $C_*$ large. Write $m=\log T$. We need only consider $d\ge m^{-1/p}$. Set
$$
 h=\lceil d^{-(4-p)}\rceil .
$$
Then $h/(md)=O(m^{(5-2p)/p})=o(1)$ uniformly. Take all dyadic subdivision levels of $[0,T]$ of lengths $r\in[T^{1/3},T^{1/2}]$. Their number $M$ is comparable to $m$. Divide the levels from long to short into groups of $h$ consecutive levels, allowing a shorter last group. Denote the largest length in a group by $R$.

Partition $[0,T]$ into dyadic blocks $P$ of length $8R$ for this group. In each $P$ let $J$ be its fourth child of length $R$ counting from the left. Write $J^-,J^+$ for the two adjacent children. We use one mixed martingale test per $J$, common to all levels in the group.

## 2. Testing the exterior density

Fix $\gamma=1/100$. In each neighbor $J^-,J^+$ sample $n$ equally spaced interior grid times, for instance the midpoints of $n$ equal subdivisions. The left label of a nonempty family of paths records the first $\lceil\gamma dn\rceil$ left grid times at which all paths have a common site, together with those sites. It is undefined if there are too few such times. The right label records the last $\lceil\gamma dn\rceil$ such right grid times and sites. For all successful paths take $f$ to be the coordinate vector of this ordered pair of labels, zero if either label is absent or there is no crossing.

Use $F_{s,u},D_{ij}$ and the projected direction $e_{ij}$ of [Sections 1 and 2 of the mixed argument](mixed.md), with these labels. In particular the direction tests the left label of all prefixes to $(i,s)$ and the right label of all suffixes from $(j,u)$. Both are known from the exterior histories. For each fixed $z\in J$ the mixed square estimate over $s<z<u$ in $J$ has right side $\mathbb E_*\|f\|^2$. The same proof applies since the possible sites at each grid time determine both lists.

The sign conclusions there also hold. Indeed after further suppressions at $s,u$, every prefix to the **last** selected common site on the left is still usable if any path remains. Thus all the earlier possible-site sets are unchanged. Use the first selected common site on the right for the reversed assertion. Conversely, if the designated list of common sites holds in a nonempty subfamily and the additional paths pass through all those sites, the combined family has the same list. These are precisely the consistency and extension properties in the partition into $N,I,H,C$ in that proof. In particular the pointwise mixed difference projected onto $e_{ij}$ has the following properties.

* It is $+1$ when $Z_s=\{i\}, Z_u=\{j\}$ and both exterior windows qualify.
* A negative value is $-1$. For fixed $s,u$ at most two pairs give negative values. In every such case all crossings use $(i,s)$ or $(j,u)$, with neither point sufficient by itself. There is no unique time between $s$ and $u$, and at least one exterior window contains a unique time.

Let $\mathcal R_r$ consist of the triples $s<z<u$ in a common selected $J$ with $r/4\le u-s\le r/2$ and $z$ in the middle third of $[s,u]$. Put
$$
 Q_r=\frac1T\int_{\mathcal R_r}
 \mathbb E_*\sum_{i\in A_s,j\in B_u}\|D_{ij}\|^2\,ds\,dz\,du.
$$
For fixed $z$ in a group, the lag ranges are disjoint up to boundaries, so the sum of the inner energies over those levels is at most $\mathbb E_*\|f\|^2$ for its parent. This is bounded by the mass with sampled unique density at least $\gamma d$ in $J^-$. The crossing network changes only finitely often almost surely on any finite interval, by nonexplosion from a finite lower endpoint. The sampled densities therefore converge to the time densities. There are only finitely many windows for fixed $T$, and the dominating crossing indicator has finite integral. By restriction to $J^-$ and induction, the upper limit of the last mass is at most $P_{\gamma d/2}(R)\le C C_*/(m d^p)$. Summing in the groups and integrating in $z$ gives
$$
 \limsup_{n\to\infty}\sum_r Q_r\le\frac{C C_*}{h d^p}. \tag{2}
$$

## 3. The area of two-point covers

Fix $z\in J$ and $r$ in its group. On a crossing diagram consider a bipartite graph with times
$$
 s\in[z-r/3,z-r/12]\cap J,\qquad
 u\in[z+r/12,z+r/3]\cap J .
$$
Join $s$ to $u$ if two sites $i,j$ as in the second bullet jointly intercept every crossing, with neither sufficient by itself. Ignore the label and prediction tests here. The graph is empty off crossings. Its edge set is measurable and piecewise constant in the two times apart from clock boundaries, which may be discarded.

For each $i$ put
$$
 X_{s,i}=\{x\in Z_z:\text{every lower prefix to }(x,z)
                       \text{ uses }(i,s)\}
$$
and define $Y_{u,j}$ by requiring every upper suffix from $(x,z)$ to use $(j,u)$. Prefixes and suffixes can be spliced freely at $(x,z)$. Thus a pair is a witness for the edge exactly when
$$
 X_{s,i}\cup Y_{u,j}=Z_z,\qquad X_{s,i},Y_{u,j}\ne Z_z .
$$
Any two sets in the $X$ family are nested or disjoint. Indeed if $s<s'$ and a common $x$ exists, every prefix to $(i',s')$ must have passed through $(i,s)$, by splicing with a continuation to $(x,z)$. Thus $X_{s',i'}\subset X_{s,i}$. At equal times the assertion is immediate. The $Y$ family has the same property by reversal.

There cannot be three edges with distinct endpoints and no other edge between their endpoints. Choose a witness for each. Comparable $X$ sets would give an additional edge by using the larger $X$ with the other witness's $Y$. The same applies to comparable $Y$ sets. But if all three $X$ sets are pairwise disjoint and all three $Y$ sets pairwise disjoint, any $x\in Z_z$ belongs to at most two of the three unions. This is impossible.

Degrees denote lengths of neighborhoods. For $q>0$ the edges with both degrees at most $q r$ have area at most $4 q^2 r^2$. Indeed restrict the graph to those low-degree vertices and choose a maximal induced matching, meaning disjoint edges with no other edges between their endpoints. It has size at most two. Every edge has at least one endpoint in a neighborhood of one of these at most four matched vertices, by maximality. Each neighborhood has length at most $q r$ and each of its vertices has degree at most $q r$. This bound is diagramwise and requires no measurable choice of matching.

For a negative difference in $\mathcal R_r$ we also require
$$
 r/12\le\operatorname{dist}(z,E)\le 2R .
$$
Let $e_r$ be $T^{-1}$ times the integral in $z$ of the mass of crossings with this distance condition. For a fixed $z$ and diagram at most a bounded number of groups qualify, since the dyadic ranges of the groups are consecutive and disjoint before a fixed-factor enlargement. Consequently
$$
 \sum_r e_r\le C a h\le C h . \tag{3}
$$
The integrated negative contribution from pairs of low degrees, divided by $Tr^2$, is at most $Cq^2 e_r$, using the count of at most two witnesses giving negative terms per time pair.

## 4. Large degrees by thinning

For fixed $z,u$ let $d_u$ be the degree of $u$ divided by $r$. Independently thin $B_u$ as in Section 1. Use the lower endpoint $A_{u-r}$ and this thinned upper endpoint on $[u-r,u]$ and let $D'$ be its unique-time density. The interval lies in $[0,T]$ by our choice of $J$.

For any neighboring time $s$, choose a witness $(i,j)$. There is a path avoiding $j$ at time $u$, with some site $j'\ne j$ there. Deleting $j$ and keeping $j'$ has probability $1/4$. Then at least one path remains and all remaining paths pass through $i$ at time $s$. Indeed every path in the restricted experiment extends to an original crossing. Thus, averaging only the thinning colors on the given diagram,
$$
 \mathbb E_{\rm col} D'\ge d_u/4,\qquad
 d_u 1_{\{d_u>q\}}\le 8\mathbb E_{\rm col}
                     [D'1_{\{D'>q/8\}}].
$$
The first bound integrates the pointwise probability in $s$, so it does not require the same witness for different $s$. For $q\le1$, Section 1 and induction give
$$
 \mathbb E_*\mathbb E_{\rm col}[D'1_{\{D'>q/8\}}]
 \le (q/8)P_{q/8}(r)+\int_{q/8}^1 P_t(r)\,dt
 \le \frac{C C_*}{m q^{p-1}}. \tag{4}
$$
For $q>1$ there are no high degrees. The row bound is identical by thinning $A_s$ on $[s,s+r]$, retaining a site different from $i$ used by an original crossing and deleting $i$. This keeps a finite lower set.

For fixed $z$ the $u$ range has length at most $r$, and the degree equals $r d_u$. Using both directions of (4), the integrated negative contribution from edges with either endpoint of high degree, divided by $Tr^2$, is at most $C C_*/(m q^{p-1})$.

## 5. Predictable pairs on every dense crossing

Use the canonical path $X$ of [Sections 1 and 2 of the dyadic argument](dyadic.md). Their proof only uses the one-site assumptions. At any unique cut $i$ at $s$, its prefix $X^{i,s}$ is known from $i$ and the lower history through $s$. Off exceptional crossing mass at most $T^{-10}$ there is a Lipschitz path $Y$ with
$$
 \|X-Y\|_\infty\le C\log T,\qquad
 \sum_I |I|\beta_I^2\le CT,
$$
where $\beta_I$ is the supremum deviation of $Y$ from its affine chord on the dyadic interval $I$, divided by $|I|$.

Fix a nonexceptional diagram with $D\ge d$. For any interval $H$ write $w_H=|E\cap H|/|H|$. For dyadic $H$ let $\mathcal C(H)$ consist of its eight equal subintervals. Telescoping squared dyadic averages three levels apart gives
$$
 \sum_H\sum_{H'\in\mathcal C(H)} |H'|(w_{H'}-w_H)^2
 \le 3|E|. \tag{5}
$$
If any child density is below $w_H/2$, the inner sum is at least $|H|w_H^2/32$.

For each group keep only blocks $P$ of length $8R$ with $w_P\ge d/4$ and every child density at least $w_P/2$. Count $|E\cap P|$ once per level in the group. Starting from $M|E|$, the first test loses at most $MdT/4$. The second loses at most $C h |E|/d$ by (5), since each parent length receives weight at most $h$. Hence at least $M|E|/2$ remains for large $T$. In each retained $P$, the selected $J$ carries at least $|E\cap P|/16$ of this length, and both neighbors have unique density at least $d/8$. Thus the dyadic intervals $I$ at the levels of the group inside the selected $J$ give, upon summing over all groups,
$$
 \sum_I |I| w_I\ge M|E|/32 .
$$

Require $w_I\ge d/C_0$ for a sufficiently large fixed $C_0$, and require the fifth and eighth children of $I$ to have densities at least $w_I/2$. The losses are at most $M dT/C_0$ and $C C_0|E|/d$, respectively, by (5). Require also $\beta_I^2\le C_1 w_I/(md)$. The loss is at most $C mdT/C_1$. Choosing $C_0,C_1$ large in that order leaves at least $c_1 mTd$ in the sum for a constant $c_1>0$.

Group these intervals by $l_j\le w_I<2l_j$, where $l_j=2^jd/C_0\le1$, $j\ge0$, and put $\alpha_j=(2^j/m)^{1/2}$. For $I$ of length $r$, pairs $s,u$ in $E$ in its fifth and eighth children respectively have area at least $r^2 w_I^2/256$. They have lag in $[r/4,r/2]$ with $2s-u\in I$. Subtracting the affine chord as in the dyadic argument yields
$$
 |X_u-(2X_s-X_{2s-u})|_\infty\le C_2 r\alpha_j ,
$$
since $r\alpha_j\ge T^{1/3}/\sqrt m$. Predict from $i$ at time $s$ by $2i-X^{i,s}_{2s-u}$, using $i$ alone if $2s<u$.

Let $U_{r,j}$ integrate in $s,u$ the mass of pairs of unique cuts in a common selected $J$, with lag in $[r/4,r/2]$, later site within $C_2 r\alpha_j$ of this prediction and both neighboring windows qualifying on the finite grids. No other selection tests are imposed in $U_{r,j}$. Every pair prepared above is counted for all sufficiently fine grids since $d/8>\gamma d$. For fixed level the intervals $I$ are disjoint. Dividing each prepared area by $l_j r$ gives at least a constant times $r w_I$. Thus Fatou's lemma gives
$$
 d\big(\mathbb P_*(D\ge d)-T^{-10}\big)
 \le \frac C m\liminf_{n\to\infty}
       \sum_{r,j}\frac{U_{r,j}}{l_j T r}. \tag{6}
$$

## 6. Closing the induction

The exterior one-site bounds in [Section 5 of the mixed argument](mixed.md) give an expected count at most $C r^2\alpha_j^2$ of candidate site pairs satisfying the prediction test before conditioning on any crossing. Since $|\mathcal R_r|\le CTr^2$, Cauchy bounds the integrated absolute projected mixed decrements over predicted pairs by $C Tr^2\alpha_j\sqrt{Q_r}$. For each projected difference the expectation of the pointwise positive part is at most the absolute conditional mean plus the conditional expectation of the negative part. The prediction and projection direction are exterior measurable. Each pair counted in $U_{r,j}$ contributes a positive term for a range of $z$ of length at least $r/12$. Combining the preceding bound with Sections 3 and 4 gives
$$
 \frac{U_{r,j}}{Tr}\le
 C\left(\alpha_j\sqrt{Q_r}+q^2e_r+\frac{C_*}{m q^{p-1}}\right).
$$
Use $\sum_j\alpha_j/l_j\le C/(d\sqrt m)$, $\sum_j1/l_j\le C/d$, and Cauchy over the levels in (6). By (2) and (3), taking the supremum gives
$$
 d^2\big(P_d(T)-T^{-10}\big)\le
 C\left(\sqrt{\frac{C_*}{m^2h d^p}}
        +\frac{q^2 h}m +\frac{C_*}{m q^{p-1}}\right).
$$
Take $q=B d^{3-p}$ for a fixed $B\ge1$. The bounds hold also when $q>1$. Since $h=\lceil d^{-(4-p)}\rceil$ and $(3-p)(p-1)=p-2$, we obtain
$$
 P_d(T)\le T^{-10}+
 \frac{C\left(\sqrt{C_*}+B^2+C_* B^{1-p}\right)}{m d^p}.
$$
The constants $C$ are independent of $B,C_*,d,T$. First choose $B$ so $CB^{1-p}<1/4$, then choose $C_*$ large enough for the other terms and the initial compact range. This proves (1).

## 7. Consequences

Integrating the lesser of $a$ and the bound (1) over $0<d\le1$ gives
$$
 \bar b\le C (\log T)^{-1/p}a^{1-1/p}.
$$
When the upper hit function is excessive, [the consecutive-logarithm estimate](consecutive.md) gives $a=o(1/\mathcal L_k(T))$ for every fixed $k\ge2$, where $\mathcal L_k(T)=\prod_{j=2}^k\log_j T$. Put
$$
 \rho=1/p=(3-\sqrt5)/2,\qquad
 L(T)=(\log T)^\rho\mathcal L_k(T)^{1-\rho}.
$$
Then $\bar b=o(1/L(T))$. With $h_\lambda=1-\lambda/c$, [the two-rate argument](crossing.md) on horizons comparable to $1/h_\lambda$ gives
$$
 \lim_{h_\lambda\downarrow0}\frac{h_\lambda\chi_\lambda}{L(1/h_\lambda)}=\infty .
$$
For [the derivative identity](differential.md) let $v=(\chi_\lambda+\lambda\chi'_\lambda)/\chi_\lambda^2$. If $v>\chi_\lambda^{-1/2}$, use $\bar b\ge v/2$ at $T=\chi_\lambda v/2$ between $\sqrt{\chi_\lambda}/2$ and $\chi_\lambda$. The other case is immediate. Hence
$$
 \chi_\lambda+\lambda\chi'_\lambda
 =o\left(\frac{\chi_\lambda^2}{L(\chi_\lambda)}\right).
$$
