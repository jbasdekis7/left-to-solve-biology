# Thinning whole families of suffixes

Use the hypotheses and notation of [the tail estimate](tail.md). For the nearest-neighbor process on the square lattice, let $m=\log T$ and let $P_d(T)$ be the supremum of the mass of crossings with unique-time density at least $d$. We prove
$$
 P_d(T)\le \frac{C_*}{m^2d^4},\qquad T\ge2,\quad 0<d\le1 . \tag{1}
$$
The key observation concerns a time $z$ inside an interval without a unique cut. Sites in the upper set at $z$ can be grouped using only the upper history. Deleting one whole group can turn many two-point covers into ordinary unique cuts with probability bounded below independently of the number of sites at $z$.

## 1. A partition determined by one history

Use the time graph of [Section 3 of the tail proof](tail.md) for fixed $z,r$ in its allowed range, with $[z-r,z+r]\subset[0,T]$. The two time domains lie in
$$
 [z-r/3,z-r/12],\qquad [z+r/12,z+r/3].
$$
We can further intersect them with the selected interval $J$ containing $z$. On a crossing, each edge has witnesses $i,j$ such that
$$
 X_{s,i}\cup Y_{u,j}=Z_z,\qquad
 X_{s,i},Y_{u,j}\ne Z_z.
$$
Here $X_{s,i}$ is the set of $y\in Z_z$ for which every prefix from the lower endpoint to $(y,z)$ uses $(i,s)$. The set $Y_{u,j}$ uses the analogous condition on all suffixes from $(y,z)$ to the upper endpoint. We ignore clock times, which do not affect the lengths or areas. Let $V$ be the maximum length of a vertex neighborhood divided by $r$, and zero on empty graphs. The network has a finite partition into time cells almost surely on crossings. The graph area is at most $4r^2 V^2$ by the induced matching bound in that proof.

Write $E=\{t:|Z_t|=1\}$. We claim
$$
 \mathbb P_*(V\ge v,\ \operatorname{dist}(z,E)>r)
       \le 8 P_{v/2}(r),\qquad 0<v\le1 . \tag{2}
$$

On $B_z$ define an equivalence relation from the upper history alone. Group $y,y'$ together if they are equal or if at some time $t$ strictly between $z$ and $z+r$ all suffixes from either of them to the upper endpoint pass through the same site at $t$. For measurability use just a countable dense set of times. For each fixed $y,y'$ the forward searches from $z$ are finite up to $T$, so this detects every such coincidence off clock times. This restriction works simultaneously for all pairs by countability.

To see transitivity, suppose $y_1,y_2$ have a common site at $t_1$ and $y_2,y_3$ have one at $t_2\ge t_1$. A suffix from $y_2$ passes through both sites. Every continuation from the first common site to the upper endpoint must pass through the second by splicing. Thus all suffixes from all three sites pass through the second site. The other ordering follows by interchange. More generally, any finite set of at least two sites in the same class has a common site at some time in the allowed interval, by taking the latest of the pairwise witnesses to one fixed member. In particular when $|Z_z|\ge2$ and $\operatorname{dist}(z,E)>r$, no class contains all of $Z_z$. Every nonempty $Y_{u,j}$ lies in a single class.

Retain each class independently with probability $1/2$, using extra randomness. This is a translation-equivariant probability kernel on the upper histories. For example, independent coins indexed by a fixed enumeration of sites may be assigned using the first representative of each class. Although the enumeration is fixed, the conditional law of the independent class coins does not depend on it. The thinned endpoint set is independent of the lower history and clocks before $z$. Its law is homogeneous and dominated by the original upper measure under the thinning coupling, in the sense needed for all moving one-site bounds. More explicitly, after any backward propagation and dropping empty sets, membership of each site is bounded by membership for the unthinned endpoint in the same clocks. The same applies in the reversed construction below.

Suppose a time $u$ has degree at least $vr$. Among all witnesses for its neighboring times $s$, there are at most two choices for $j$. Indeed three distinct choices would give three nonempty disjoint $Y_1,Y_2,Y_3$ at the same time $u$. The first two corresponding $X$ sets both contain $Y_3$ and hence are nested by free splicing. But their union contains $(Z_z\setminus Y_1)\cup(Z_z\setminus Y_2)=Z_z$, contradicting properness. Thus for one $j$ a set of $s$ of length at least $vr/2$ has witnesses with this same $j$. This reasoning only uses existence on each diagram.

On $\operatorname{dist}(z,E)>r$, delete the class containing $Y_{u,j}$ and retain a class containing some site of $Z_z$ outside it. This has conditional probability $1/4$. The experiment on $[z-r,z]$ starting with $A_{z-r}$ and ending with the thinned $B_z$ still has a crossing. All its paths extend to original paths and their endpoints at $z$ are outside $Y_{u,j}$. Therefore every one of the indicated times $s$ is a unique cut. This gives density at least $v/2$. If the large degree is instead at a left time $s$, use the reversed partition determined by the lower history through $z$, thin $A_z$, and use $[z,z+r]$.

Averaging the class coins and using the restriction and reanchoring in [Section 1 of the tail proof](tail.md) gives (2) by adding the two bounds. For clarity, that argument only needs the thinned endpoint law to be homogeneous, obtained independently of the remaining slab and the opposite endpoint. A history-dependent coin kernel on the removed side has these properties here. In the reversed construction the lower endpoint stays finite and the sum of translates of the thinned law from the original anchored history gives the new homogeneous lower law, just as for individual site coins. No conditioning on $E$, on the graph, or on any particular class enters the shorter experiment.

## 2. Wider exterior intervals

We use the mixed tests of [the density proof](density.md), with wider exterior intervals so a group can contain a fixed small fraction of all levels. Use induction on lengths up to $\sqrt T$, and at the current length on densities from smaller to larger by multiplicative steps as there. Fix a large constant $B$ and start with $d\le Bm^{-1/2}$, for which (1) is immediate with $C_*\ge B^4$. For larger $d$ and sufficiently large $T$ put
$$
 h=\lfloor\varepsilon m\rfloor,\qquad
 L=\lceil100/d\rceil .
$$
Here $\varepsilon>0$ is a sufficiently small fixed constant. Group the $M\asymp m$ dyadic levels $T^{1/3}\le r\le\sqrt T$ in consecutive groups of $h$ levels, allowing a shorter final group. Write $R$ for the largest length in each group. Take all dyadic intervals $J$ of length $R$ with room for the adjacent intervals $J^-,J^+$ on the two sides, each of length $LR$.

As in that proof, use $n$ full-grid midpoints on $[0,T]$ and local grids of $n$ midpoints on each of $J^-,J^+$. The left label records the first $\lceil\gamma dn\rceil$ common full-grid times and sites strictly before $J^-$ and the first common local-grid time and site in $J^-$. Use the last such times on the right, with $\gamma=1/100$. Keep the two-sided coordinate test and projected directions of [the mixed proof](mixed.md). Its consistency and sign arguments hold because the last selected time on the left fixes all earlier possible-site sets after any further suppressions leaving a path, and similarly on the right. In particular every negative projected difference requires full sampled unique density at least $\gamma d$ and, for $(s,z,u)\in\mathcal R_r$ as in [the tail proof](tail.md),
$$
 r/12\le \operatorname{dist}(z,E)\le (1+L)R. \tag{3}
$$
The upper bound uses a common site of the full family in at least one local interval. A nonzero terminal test also requires full sampled density at least $\gamma d$. Thus for $P'=P_{\gamma d/2}(T)$, the mixed energies of that proof satisfy
$$
 \limsup_{n\to\infty}\sum_r Q_r\le C(m/h)P'. \tag{4}
$$
Indeed the same test applies for every level in a group at fixed $z$. The full-grid density converges almost surely to $|E|/T$, with domination of the indicators by the integrable crossing indicator.

Here are the changes to the deterministic selection of [Section 2 of the density proof](density.md). On a nonexceptional crossing of density at least $d$, let $E_0$ be the middle half of $E$ in time order. Every $J$ meeting $E_0$ in positive length has room for both enlarged neighbors and at least $|E|/4-(L+1)R>2\gamma dT$ unique length strictly beyond the neighbors on each side. This holds uniformly for large $T$ because $L=O(\sqrt m)$ and $R\le\sqrt T$.

Per level, discard $J$ where the left neighbor has zero unique length. Among intervals with positive $E_0$ length this loses at most $T/L$. Indeed two such left neighbors must be disjoint up to endpoints, since otherwise the later one contains the earlier $J$ by the grid alignment. The right side has the same bound. Thus at most $2T/L\le dT/50$ is lost per level, and every remaining relevant $J$ has both labels available on all sufficiently fine grids.

Within these $J$ use exactly the retained intervals $I$ of the density proof, with $w_I=|E_0\cap I|/|I|$. Require $w_I\ge d/(2C_0)$, all eight child densities at least $w_I/2$, and $\beta_I^2\le C_1 w_I/(md)$ for the chord error. The losses in the sum of $|I|w_I$ are at most $MdT/(2C_0)$, $C|E_0|\log(2/d)$ and $C mdT/C_1$ by its entropy and chord bounds. The middle loss is $o(M|E_0|)$ uniformly. Fixed large $C_0,C_1$ leave at least $c mTd$, with constants independent of $\varepsilon,B$. Therefore the predictable positive pairs and the Cauchy summation of that proof apply unchanged. With $\mathcal N$ the sum of absolute negative projected contributions before conditional averaging, integrated over $\mathcal R_r$, divided per level by $mTr^2$ and taken in the upper limit of fine grids, they give
$$
 d^2(P_d(T)-T^{-10})
 \le C\left(\sqrt{\frac{P'}{mh}}+\mathcal N\right). \tag{5}
$$
In $\mathcal N$ we need not impose the spatial prediction test. The geometric sum of inverse density bins absorbs this relaxation exactly as in [Section 6 of the tail proof](tail.md).

## 3. Negative contributions and induction

For fixed $z$ on any diagram, at most a constant number of dyadic levels have $r/12\le\operatorname{dist}(z,E)\le r$. Using the necessary global density, the area bound $Cr^2$ and at most two negative witnesses per time pair, these levels cost at most $CP'/m$ in $\mathcal N$. For the remaining levels we may impose $\operatorname{dist}(z,E)>r$ and apply (2).

Condition (3) holds at most $C(h+1+\log(1+L))\le C h$ times at fixed $z$ and diagram. In fact it implies $r/12\le\operatorname{dist}(z,E)\le(1+L)2^h r$, and $\log(1+L)=o(h)$ for fixed $\varepsilon$. For dyadic $v=2^{-j}$ with $j\ge0$, use the bin $v\le V<2v$. By (2), (3), the global density requirement, and the area bound in Section 1,
$$
 \mathcal N\le C\frac{P'}{m}
 + C\sum_v v^2\min\left\{
    \sup_{T^{1/3}\le r\le\sqrt T}P_{v/2}(r),\ \frac{h}{m}P'
 \right\}. \tag{6}
$$
Indeed the two bounds in the minimum estimate the same mass averaged by $(mT)^{-1}\sum_r\int dz$. For finite grids one uses the mass of passing the full-grid test instead of $P'$ in the second bound and in the first term. Passage to the upper limit uses the summable bound $C v^2$.

By induction in length the first entry of the minimum is at most $C C_*m^{-2}v^{-4}$. Summing by splitting where the two bounds are equal yields
$$
 \mathcal N\le C P'/m+
 C\sqrt{C_*m^{-2}(h/m)P'} .
$$
By induction in density, $P'\le C C_*m^{-2}d^{-4}$. Since $md^2>B^2$, (5) now gives
$$
 P_d(T)\le T^{-10}+
 \frac{C}{m^2 d^4}\left(
   \sqrt{C_*/\varepsilon}+C_* B^{-2}+\sqrt\varepsilon C_*
 \right).
$$
Choose $B$ large and $\varepsilon$ small to make the last two terms after multiplication by $C$ contribute at most $C_*/2$. Fix a sufficiently large starting range of lengths for all the uniform estimates, then choose $C_*$ large to cover that range and the remaining terms. This closes (1).

Integrating the smaller of (1) and the crossing mass $a$ gives
$$
 \bar b\le C(\log T)^{-1/2}a^{3/4}.
$$
For the excessive upper hit function use [the consecutive-logarithm estimate](consecutive.md). With $L_*(T)=(\log T)^{1/2}\mathcal L_k(T)^{3/4}$ for each fixed $k\ge2$, the result is $\bar b=o(1/L_*(T))$. As in [Section 7 of the tail argument](tail.md), this gives
$$
 \lim_{h_\lambda\downarrow0}
 \frac{h_\lambda\chi_\lambda}{L_*(1/h_\lambda)}=\infty,
 \qquad
 \chi_\lambda+\lambda\chi'_\lambda
 =o\left(\frac{\chi_\lambda^2}{L_*(\chi_\lambda)}\right).
$$
