# Two-sided prediction near a unique cut

Work in dimension two with the moving measures, crossing mass $a$, mean unique-cut mass $\bar b$ and supremum $F_2(T)$ of the [block argument](blocks.md). Take unit recovery and any arrow rate $0\le\lambda\le c$. For every fixed $k\ge2$ and $\mathcal L=\mathcal L_k(T)=\prod_{i=2}^k\log_i T$ as in the [consecutive-logarithm estimate](consecutive.md), we prove
$$
 \bar b=o\big((\log T)^{-1/3}\mathcal L^{-5/6}\big). \tag{1}
$$
We assume the upper hit function is excessive only to use $a\le F_2(T)=o(1/\mathcal L)$. The martingale argument needs just the one-site bounds and finite support sets at the lower end.

We use the anchored lower measure at time zero and the ordinary independent upper measure at time $T$. Denote their product with the diagram law by $\mathbb P_*$ and integration by $\mathbb E_*$. This is a measure, possibly infinite. The mass of crossing diagrams is $a$, and on each such diagram let $E\subset[0,T]$ be the times when the set of sites on crossing paths is a singleton. On noncrossings take $E$ empty. Then $\mathbb E_*|E|=T\bar b$. We ignore deterministic endpoint ambiguities and individual clock times in Lebesgue integrals. For fixed times $s<u$ the lower and upper histories through those times are independent of each other and of the intervening clocks. The lower process $A_s$ and upper process $B_u$ satisfy
$$
 \int |A_s|\,d\widehat{\bar m}_s\le1,\qquad
 \int 1_{\{j\in B_u\}}\,d\widehat n_u\le 1\quad\text{for each }j.
 \tag{2}
$$
Here hats denote histories and the bar indicates anchoring at time zero. The first inequality follows by summing translates as in the [dyadic argument](dyadic.md). These two bounds refer to the separate measures.

## 1. Exterior labels and a mixed energy

Fix an interval $J=[l,v]$ of length $R$ with its neighbors $J^-=[l-R,l]$ and $J^+=[v,v+R]$ contained in $[0,T]$. In each neighbor choose a finite deterministic time grid. For the whole family of successful paths from the bottom to the top, use the following two labels.

* The left label is the earliest grid time in $J^-$ at which all successful paths pass through one common site, together with that site.
* The right label is the latest such grid time and site in $J^+$.

Undefined labels and noncrossings are allowed. Let $f$ be the unit coordinate vector of the ordered pair of labels in a countable Euclidean basis whenever both are defined, and zero otherwise. Thus $\|f\|^2\le 1_{\{\text{crossing}\}}$.

For $l<s<z<u<v$ let $F_{s,u}$ be the conditional expectation of $f$ given the lower history through $s$ and upper history down to $u$, using an independent middle slab. We use four versions. The notation $F_{s,u}^{-i}$ suppresses site $i$ at time $s$ so no successful path may use it. The versions $F_{s,u}^{-j}$ and $F_{s,u}^{-i,-j}$ suppress site $j$ at time $u$, or both sites at their respective times. Define
$$
 D_{ij}=F_{s,u}-F_{s,u}^{-i}-F_{s,u}^{-j}+F_{s,u}^{-i,-j}.
$$
In each version the labels refer to the family remaining after suppression.

For every fixed $z\in(l,v)$ we claim
$$
 \int_l^z\int_z^v\mathbb E_*\sum_{i\in A_s,j\in B_u}
 \|D_{ij}\|^2\,du\,ds\le a. \tag{3}
$$

To prove it, mark each lower occupied site at $l$ by the possible locations of its ancestors at each left grid time. Transport these marks through the lower process. At an arrow from an occupied site take the union of its marks with those at the destination, including when the destination is occupied. At recovery delete the entire marked occupation. On the upper side use the analogous construction in reverse from $v$, marking by reachable positions at the right grid times. The marks at each fixed site are finite almost surely by finite-time nonexplosion of searches in either direction. At $z$ the common sites and the union of their marks give exactly the possible locations of successful paths at every grid time. Hence $f$ is a function of the two independently evolved marked states at $z$. Site suppression means deleting a marked occupation.

For each fixed upper history at $u$ and $j\in B_u$, average $f$ over the upper evolution from $u$ down to $z$ and subtract the average with $j$ suppressed. The result is a bounded vector function of the lower marked state at $z$. Apply the square martingale bound to this function in the forward evolution from $l$ to $z$, counting only recovery jumps. Its squared recovery decrements on the left are precisely $\|D_{ij}\|^2$. Integrate in the upper history and $u$, summing over $j$. The resulting right side is the integrated squared recovery cost of the backward martingale with terminal test $f$ at $z$ for a fixed lower state there, integrated over that state. A second square martingale bound, backward from $v$ to $z$, gives at most $\mathbb E_*\|f\|^2\le a$.

For detail, one can apply the scalar bound coordinate by coordinate and use Tonelli. The lower process starts finite and is nonexplosive, so the bounded-test square identity follows by stopping at population cutoffs and retaining only recoveries. With the finite lower marked state at $z$ fixed, the backward test depends on upper marks at just its finitely many sites. Finite-time searches have uniformly vanishing tails outside growing boxes, by counting ordered arrows. Thus the bounded local martingale and recovery compensation argument in [Section 3 of the two-cut proof](quantitative.md) applies unchanged to the marked upper process. The update of an occupied site's marks at a new arrow gives an extra possible jump whose nonnegative square may be discarded. Conditional expectations here can always be computed from fresh diagram increments at fixed initial histories before integration over the two measures.

## 2. The sign of the mixed decrement

For $i\in A_s$ take the left label of **all** paths from the bottom to $(i,s)$, using the same grid rule. For $j\in B_u$ take the right label of all paths from $(j,u)$ to the top. Let $e_{ij}$ be the unit coordinate vector of this pair, zero when either label is absent. It is measurable from the two exterior histories. The scalar $\langle e_{ij},D_{ij}\rangle$ is the conditional mean of the corresponding mixed difference of four indicators, each testing that the two global labels agree with the designated pair. With $e_{ij}=0$ use zero throughout.

We record two elementary facts about the pointwise difference on a fixed diagram.

1. If the unique positions at $s,u$ are $i,j$ and $E$ meets both exterior grids, the difference is $1$.
2. A negative difference has magnitude at most $1$. It requires $E\cap[s,u]=\varnothing$ and $E$ to meet at least one exterior grid. On each diagram at most two pairs $(i,j)$ give negative differences.

For the first assertion, every prefix to $i$ and suffix from $j$ can be used in a successful path. Both suppressions kill every such path.

To prove the second assertion, first observe a consistency property for nonempty families of successful paths obtained by suppressions at $s,u$. Suppose a larger family has a left label and a nonempty subfamily obtained by further suppressions remains. Then the subfamily has the same left label. Indeed at the common site of the larger family in the left window, every prefix to that site may be followed by a suffix of the subfamily. Thus all possible locations up through that common time coincide for the two families. The same statement holds for the right label by reversal.

Partition the full family into $N,I,H,C$, consisting of paths using neither designated point, only $i$, only $j$, or both. If $N$ is nonempty, a negative difference is impossible. Whenever either singly suppressed indicator is one, the doubly suppressed indicator is one by consistency. If both singly suppressed indicators are one, the full indicator is also one. Indeed both $N\cup I$ and $N\cup H$ have the prescribed labels, and all paths in $C$ pass the designated left and right sites at those times. No earlier left or later right selection is possible in the full family because of the nonempty subfamilies.

If $N$ is empty, a negative difference requires both $I,H$ nonempty. If one is empty, any matching labels of the other are preserved on adding $C$. At least one of $I,H$ alone must have matching labels. If it is $I$, the prescribed right site is common to the full family, since every path in $H\cup C$ passes through $j$. If it is $H$, the left site is common. If both match the full indicator is one, so in every case the negative difference is at worst $-1$. No path in $I$ and path in $H$ can meet between $s$ and $u$, since splicing the prefix from $H$ and the suffix from $I$ would produce a path in $N$. Thus $E$ is absent there. Finally fix any one successful path. Since $N$ is empty, either $i$ is its site at $s$ or $j$ is its site at $u$. With $i$ fixed, all paths avoiding $i$ must pass through $j$ and there is at least one such path. This determines $j$ uniquely. The same reasoning with $j$ fixed proves the count bound.

## 3. Grouping the dyadic levels

Let $m\asymp\log T$ be the number of dyadic subdivision levels of $[0,T]$ of lengths $r$ between $T^{1/3}$ and $T^{1/2}$. Partition these consecutive levels, from long to short intervals, into groups of
$$
 h=\left\lceil m^{1/3}\mathcal L^{1/3}\right\rceil
$$
levels, allowing a shorter last group. In each group let $R$ be its largest length. Take the intervals of length $R$ as parent blocks $J$ and use the same exterior grids and test for all levels of this group inside each $J$. Ignore the two extreme parent blocks with a missing neighbor. Call a parent usable on a crossing if both neighboring windows have a positive Lebesgue measure of unique times. In estimates using finite grids first require a sampled unique time in each window and then let the grids increase through nested dyadic grids. For fixed $T$ there are finitely many windows. On each crossing the successful path network has only finitely many changes in the lower process and among arrows from its occupied sites, so every window with a positive measure of unique times is eventually detected. All estimates below are uniform in the finite grids.

Two observations will control losses in this grouping.

* On any crossing the sum over groups of the lengths of $E$ lost in unusable parents is at most $CT$. Indeed in an interior such parent, each lost time of $E$ lies within distance $R$ of a gap in $E$ of length at least $R$, up to a set of times of measure zero. The loss for a gap of length $g$ is bounded by $\sum_{R\le g}2R\le4g$ over dyadic lengths. Extreme parents contribute at most $\sum_R2R\le4\sqrt T$. For this observation take gaps of the complement of the closure of the intervals of positive length of $E$.
* If a negative difference occurs with $s,u\in J$, $r/4\le u-s\le r/2$ and $z$ in the middle third of $[s,u]$, Section 2 gives
$$
 r/12\le\operatorname{dist}(z,E)\le2R. \tag{4}
$$
For each fixed $z$ on each diagram at most a fixed number of groups can meet (4), since the dyadic ranges within these groups are consecutive and disjoint before the fixed-factor enlargement. Hence at most $C h$ levels can contribute negatives for that $z$.

## 4. Locating many predictable pairs

It suffices to treat $\bar b\ge m^{-1/2}$, the smaller case implying (1) directly. Put $\delta=\bar b/a$, so $1\ge\delta\ge m^{-1/2}$. Use the canonical path $X$, its Lipschitz approximation $Y$ and the dyadic chord errors $\beta_I$ of [Sections 1 and 2 of the dyadic proof](dyadic.md). Outside exceptional mass at most $T^{-10}$,
$$
 \|X-Y\|_\infty\le C\log T,\qquad \sum_I |I|\beta_I^2\le CT.
 \tag{5}
$$
At a unique cut $i$ at time $s$ the prefix of $X$ can be computed from $i$ and the lower history alone.

For an interval $I$ of a selected level of length $r$ put $d_I=|E\cap I_{\rm right}|/r$. As in Section 3 of the dyadic proof, the integrated sum of $r d_I$ on nonexceptional crossings is at least $mT\bar b/5$. Indeed uniform time divided by $T$ belongs to at least $m/4$ of the right halves outside a set of exponentially small relative length, by the binomial lower tail for binary digits. Discard unusable parents. The integrated loss is at most $ChaT=o(mT\bar b)$ by Section 3 and $h/(m\delta)=o(1)$.

Keep only intervals with $d_I\ge\delta/100$ and $\beta_I^2\le C_1d_I/(m\delta)$. The losses are at most $mT\bar b/100$ and $C mT\bar b/C_1$ respectively by (5). Also require that the first and last quarters of $I_{\rm right}$ each contain at least $r d_I/8$ of $E$. The further loss is $O(T\bar b/\delta)=o(mT\bar b)$. Indeed, if either such quarter fails, the squared deviation of the four child averages of $1_E$ from its average on $I_{\rm right}$, weighted by their lengths, is at least $c r d_I^2$. Summing over levels is bounded by $2|E|$ by telescoping squared dyadic averages two levels apart. Use $d_I\ge\delta/100$ to bound the loss in $r d_I$, then integrate.

Thus the retained sum is at least $c mT\bar b$ for a fixed $c>0$, choosing $C_1$ sufficiently large. Group the retained intervals by $l_j\le d_I<2l_j$, where $l_j=2^j\delta/100\le1$ and $j\ge0$. Put $\alpha_j=(2^j/m)^{1/2}$. For unique times $s,u$ respectively in the first and last quarters of $I_{\rm right}$, we have $r/4\le u-s\le r/2$, $2s-u\in I$, and
$$
 |X_u-(2X_s-X_{2s-u})|_\infty\le C_2 r\alpha_j . \tag{6}
$$
This follows by subtracting the chord as in the dyadic proof. For each starting site $i$ predict $2i-X^{i,s}_{2s-u}$ from its backward trace through the lower history. If $2s<u$, use the starting site instead. The prepared pairs in (6) have area at least $r^2 d_I^2/64$ per retained interval.

Let $U_{r,j}$ integrate the anchored mass of both cuts unique, the later site within $C_2r\alpha_j$ of this prediction, and both exterior windows usable, over all $s,u$ in a common nonextreme parent of this group with lag between $r/4$ and $r/2$. The interval count implies
$$
 \bar b\le \frac{C}{m}\sum_r\sum_{j:l_j\le1}\frac{U_{r,j}}{l_j T r}.
 \tag{7}
$$
We bound these quantities first for sampled exterior grids, as explained in Section 3.

## 5. Summation of the mixed energies

For each $r$ restrict the triples $(s,z,u)$ to a common nonextreme parent in the corresponding group, with $r/4\le u-s\le r/2$ and $z$ in the middle third of $[s,u]$. Denote this region by $\mathcal R_r$. Define
$$
 q_r=\frac1T\int_{\mathcal R_r}
   \mathbb E_*\sum_{i\in A_s,j'\in B_u}\|D_{ij'}\|^2\,ds\,dz\,du.
$$
Use the test of the parent containing the triple. For a group and fixed $z$ this is the same test on every level, and the lag ranges are disjoint up to boundaries. Therefore by (3),
$$
 \sum_r q_r\le a\lceil m/h\rceil. \tag{8}
$$

The number of potential pairs with $j'$ within $C_2 r\alpha_j$ of the prediction from $i$ has expectation under $\mathbb P_*$ at most $C r^2\alpha_j^2$ by (2) and independence. Crucially, this is before any conditioning on success. The volume of $\mathcal R_r$ is at most $CTr^2$. Integrating the absolute projected mixed differences for those pairs and using Cauchy gives
$$
 \int_{\mathcal R_r}
 \mathbb E_*\sum_{\rm predicted}|\langle e_{ij'},D_{ij'}\rangle|\,ds\,dz\,du
 \le C T r^2\alpha_j\sqrt{q_r}. \tag{9}
$$

For a fixed diagram and $z$ define $N_r(z)$ as the indicator of a crossing and (4) for that $r$ and its group. By Section 3, $\sum_r\mathbb E_*N_r(z)\le Cah$. Set $e_r=T^{-1}\int_0^T\mathbb E_* N_r(z)\,dz$. For fixed $z$, the permitted $(s,u)$ in $\mathcal R_r$ have area at most $C r^2$. Hence the integrated mass of negative pointwise differences in Section 2, summed over predicted pairs, is at most $CTr^2 e_r$ and
$$
 \sum_r e_r\le C a h. \tag{10}
$$
This subtraction estimate concerns pointwise indicators before averaging the middle slab, whereas (9) concerns the conditional mean. The two estimates combine because for a random signed difference its positive part has expectation at most the absolute value of its expectation plus the expectation of its negative part. The prediction and both projected labels depend only on the exterior histories.

Each pair counted for $U_{r,j}$ with sampled windows contributes one pointwise positive difference for every permitted $z$, an interval of length at least $r/12$. Thus
$$
 \frac{U_{r,j}}{Tr}\le C\alpha_j\sqrt{q_r}+C e_r.
$$
Use this inequality in the right side of (7) before taking the limit of the grids. The finite sum of the sampled $U_{r,j}$ converges to a sum counting at least all the required positive-measure windows. Bounds (8) and (10) hold uniformly and suffice on their own. Since
$$
 \sum_{j:l_j\le1}\frac{\alpha_j}{l_j}\le\frac{C}{\delta\sqrt m},
 \qquad
 \sum_{j:l_j\le1}\frac1{l_j}\le\frac C\delta,
$$
Cauchy in the levels yields
$$
 \frac{\bar b^2}{a}=\delta\bar b
 \le C\sqrt{\frac{a}{mh}}+C\frac{ah}{m}
 =o\big(m^{-2/3}\mathcal L^{-2/3}\big).
$$
The last step uses $a=o(1/\mathcal L)$ and $h=\lceil m^{1/3}\mathcal L^{1/3}\rceil$. Multiply by $a$ and take square roots to obtain (1).

## 6. Susceptibility

Write $h_\lambda=1-\lambda/c$. Applying (1) to the lower bound on the mean unique-cut mass in the [two-rate proof](crossing.md), with $T$ comparable to $1/h_\lambda$, gives
$$
 \lim_{h_\lambda\downarrow0}
 \frac{h_\lambda\chi_\lambda}
 {(\log(1/h_\lambda))^{1/3}\mathcal L_k(1/h_\lambda)^{5/6}}=\infty .
$$
For the [derivative identity](differential.md) put $p=(\chi_\lambda+\lambda\chi'_\lambda)/\chi_\lambda^2$. The case $p\le \chi_\lambda^{-1/2}$ is immediate. Otherwise use $\bar b\ge p/2$ on the horizon $\sqrt{\chi_\lambda}/2\le T=\chi_\lambda p/2\le\chi_\lambda$, obtaining
$$
 \chi_\lambda+\lambda\chi'_\lambda
 =o\left(\frac{\chi_\lambda^2}
 {(\log\chi_\lambda)^{1/3}\mathcal L_k(\chi_\lambda)^{5/6}}\right).
$$
