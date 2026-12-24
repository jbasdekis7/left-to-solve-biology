# Thinning at an interior time

We strengthen [the density estimate](density.md) by thinning at the interior split $z$. The main extra input is the immediate bound $\mathbb E_* |Z_z|\le1$ on the number of crossing sites. We use the hypotheses and notation of that proof, with $m=\log T$, $p=(5+\sqrt{17})/2$ and
$$
 x=\frac1{p-2},\qquad \nu=\frac12+x,\qquad
 \zeta=\frac{2+2\nu}3,\qquad \rho=\frac{3\zeta}8=\frac{1+\nu}4 .
$$
Thus $\rho$ is about $0.472597$. We prove
$$
 P_d(T)\le\frac{C_*}{m^\zeta d^{8/3}},\qquad
 T\ge2,\quad 0<d\le1 . \tag{1}
$$

## 1. A large degree gives a common segment of a single ancestral family

Fix $z,r$ with $z$ in a selected $J$. Consider the time graph of [Section 3 of the tail argument](tail.md) on a crossing. Its edge witnesses are proper sets $X_{s,i},Y_{u,j}$ covering $Z_z$. Let $Y$ denote the maximum degree divided by $r$, setting $Y=0$ on an empty graph. We ignore null sets of clock times. The graph is finite up to its partition into time intervals. Its area is at most $4r^2Y^2$ by the induced matching bound there.

Suppose $u$ has degree at least $vr$. For each neighboring $s$ choose one witness. Among the chosen $X_{s,i}$ there are at most two distinct minimal sets. Indeed distinct minimal sets are disjoint by nesting. If there were three, each corresponding $Y_{u,j}$ would contain the other two minimal sets. Thus all three $Y_{u,j}$ would intersect pairwise, so at the common time $u$ they would be identical. The nonempty complement of this common proper set would have to lie in three disjoint sets, a contradiction. The witnesses and choices may be made constant on time cells. Take a site of $Z_z$ from each minimal set. Every chosen $X_{s,i}$ contains one of these at most two sites.

Consequently some $y\in Z_z$ has at least $vr/2$ times in $[z-r,z]$ at which all lower prefixes to $(y,z)$ have a common site. Likewise a high degree on the other side yields a single $y$ with the corresponding property on $[z,z+r]$ for all upper suffixes. These intervals are contained in $[0,T]$ by the position of $J$.

## 2. Thinning and the cost of a large split set

For $K\ge1$ consider the event $\{Y\ge v,\ |Z_z|\le K\}$. In the prefix case of Section 1 independently thin $B_z$ with retention probability $1/(2K)$. Conditionally on the diagram the site $y$ is retained and every other site of $Z_z$ removed with probability at least $1/(4K)$ by a union bound after retaining $y$. All successful paths of the resulting experiment on $[z-r,z]$ now end at $y$, and their prefixes are precisely the restrictions of the original prefixes to $y$. Thus the new unique-time density is at least $v/2$. In the suffix case thin $A_z$ and use $[z,z+r]$. Both experiments satisfy the one-site bounds after restriction and reanchoring as in [Section 1 of the tail argument](tail.md). The argument needs only existence of a suitable $y$ to lower-bound the conditional probability. Therefore
$$
 \mathbb P_*(Y\ge v,\ |Z_z|\le K)\le C K P_{v/2}(r). \tag{2}
$$

Let $N_r(z)$ indicate a crossing with $r/12\le\operatorname{dist}(z,E)\le2R$ in the selected parent. At most $C h$ levels qualify at any fixed $z$ on any diagram. For any $K>0$,
$$
 \frac1{mT}\sum_r\int_0^T
 \mathbb P_*(N_r(z)=1,\ |Z_z|>K)\,dz\le C\frac h{mK}. \tag{3}
$$
Indeed $\mathbb E_*|Z_z|\le1$ by the independent one-site bounds, summing over the finite anchored lower set. The same $Z_z$ is used over every level, regardless of the parent test.

Let $\mathcal N$ be the sum over levels of the integrated negative pointwise differences in the mixed argument, divided at each level by $mTr^2$. One may drop the prediction and global density restrictions. There are at most two negative witnesses at any pair of times, each of magnitude one. Put $W_v=\sup_{T^{1/3}\le r\le\sqrt T} P_{v/2}(r)$. Using the area bound with dyadic $v=2^{-j}$, $j\ge0$, (2) and (3) yield
$$
 \mathcal N\le C\sum_v v^2
       \left(K_v W_v+\frac h{m K_v}\right)
 \le C\sqrt{\frac h m}\sum_v v^2\sqrt{W_v}. \tag{4}
$$
Here $K_v$ may be any positive real since the event in (2) is empty when $K_v<1$. Optimize each term separately, using a limit for $W_v=0$. The estimate is uniform in the finite grids.

## 3. Closing the estimate

Use the two inductions in [the density proof](density.md), starting with $d\le m^{-\rho}$ and all $T$ in a fixed compact range. For the other cases take
$$
 h=\left\lfloor m^{\nu-\zeta/2}d^{-4/3}\right\rfloor .
$$
This tends uniformly to infinity since $\nu>\zeta/2$ and is at most $m^\nu$. In particular $h(1+\log(1/d))/m=o(1)$, so the deterministic selection of that proof applies without change.

For lengths up to $\sqrt T$, the previous density theorem and the induction hypothesis give, taking $C_*\ge1$,
$$
 W_v\le C C_*\min(m^{-2}v^{-p},m^{-\zeta}v^{-8/3}).
$$
The two expressions agree at $v=m^{-x}$ by the definitions. The dyadic series in (4) is geometric on either side, decreasing away from this point because $8/3<4<p$. Thus
$$
 \sum_v v^2\sqrt{W_v}\le
 C\sqrt{C_*}\,m^{-1+(p/2-2)x}
 = C\sqrt{C_*}\,m^{-\nu}. \tag{5}
$$

Keep the same two-part exterior tests and all the positive-pair estimates of the density proof. Use its energy bound with $P'=P_{\gamma d/2}(T)$ and $\gamma=1/100$. Replace all negative terms by (4) and (5). Its Cauchy summation now reads
$$
 d^2(P_d(T)-T^{-10})\le
 C\left(\sqrt{\frac{P'}{mh}}+
       \sqrt{\frac hm}\sqrt{C_*}\,m^{-\nu}\right).
$$
By induction in $d$, $P'\le C C_* m^{-\zeta}d^{-8/3}$. Using $3\zeta=2+2\nu$ and the definition of $h$, both terms after division by $d^2$ are at most $C\sqrt{C_*}m^{-\zeta}d^{-8/3}$. Taking $C_*$ large completes (1).

## 4. Consequences

The integrated estimate is $\bar b\le C m^{-\rho}a^{5/8}$. Under excessivity of the upper hit function, write
$$
 L(T)=(\log T)^\rho\mathcal L_k(T)^{5/8}
$$
with the iterated logarithms of [the density proof](density.md). By the same final argument there, for $h_\lambda=1-\lambda/c$,
$$
 \lim_{h_\lambda\downarrow0}\frac{h_\lambda\chi_\lambda}{L(1/h_\lambda)}=\infty,
 \qquad
 \chi_\lambda+\lambda\chi'_\lambda
 =o\left(\frac{\chi_\lambda^2}{L(\chi_\lambda)}\right).
$$
