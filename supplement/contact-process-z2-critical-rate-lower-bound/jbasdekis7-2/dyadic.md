# Dyadic prediction of unique cuts on the square lattice

For the critical rate $c$ with unit recovery, write $h=1-\lambda/c$ below the threshold and $\chi_\lambda$ for mean total occupied time from a singleton. For each fixed integer $k\ge2$ let $\mathcal L_k(t)=\prod_{j=2}^k\log_j(t)$, using iterated natural logarithms at sufficiently large arguments. We prove
$$
 \lim_{h\downarrow0}\frac{h\chi_\lambda}
 {(\log(1/h))^{1/4}\mathcal L_k(1/h)^{7/8}}=\infty,\qquad
 \chi_\lambda+\lambda\chi'_\lambda
 =o\left(\frac{\chi_\lambda^2}{(\log\chi_\lambda)^{1/4}\mathcal L_k(\chi_\lambda)^{7/8}}\right).
 \tag{1}
$$
We use the [prediction lemma](prediction.md) on intervals where a crossing path is nearly straight. A larger error is affordable on intervals with many unique cuts, since these already give many pairs of cuts. A deterministic estimate controls the intervals lost to this selection.

## 1. Crossing paths and a Lipschitz approximation

Use the [block setting](blocks.md) in dimension two at any $\lambda\le c$, including the excessive upper hit function. Use the lower measure anchored by its lexicographic minimum at the initial time and the independent upper measure. The mass of crossing diagrams is $a\le F_2(T)\le1$. Write $\bar b$ for the mean over $[0,T]$ of the mass with a unique cut. We prove
$$
 \bar b=o\left((\log T)^{-1/4}\mathcal L_k(T)^{-7/8}\right)
 \tag{2}
$$
uniformly in the admissible measures. The anchored interpretation is equivalent to counting per site by summing translates. This applies to pairs of unique cuts with any translation-covariant extra test by translating the second cut to the origin.

For each crossing, select the lexicographically first site of the finite intersection $A_T\cap B_T$ and trace its path $X$ back in the lower process. When the traced occupation began at a successful birth, move to the source of that arrow. Ignore arrows into already occupied sites. At a time $s$ when $Z_s=\{i\}$, this path goes through $i$, and its entire prefix can be computed from $i$ and the lower history through $s$ alone. The finite lower process is nonexplosive. Clock times can be discarded in Lebesgue integrals.

Outside a collection of crossings of anchored mass at most $T^{-10}$, $X$ is uniformly within $C\log T$ of a $C$-Lipschitz path $Y$. Indeed, partition $[0,T]$ into equal slabs of length $v\in[\log T,2\log T]$. The mass of crossings having some crossing path taking at least $J=\lceil C_0v\rceil$ arrows in the slab starting at $l$ is bounded by
$$
 \left(\int \mathbb E |A_l|\,d\bar m_0\right)
 \sum_{j\ge J}\frac{(4cv)^j}{j!}\le T^{-12}
$$
for sufficiently large $C_0$. Sum ordered arrows from each possible starting point and use the one-site bound for the independent $n_{l+v}$ at the endpoint. The factor in parentheses is the one-site mass of $m_l$ by translation. Take a union bound, and on the remaining crossings interpolate $X$ linearly at the slab endpoints.

## 2. Deviations from chords

For each dyadic subdivision interval $I$ of $[0,T]$, let $Y_I$ be its affine chord, and put $\beta_I=\sup_I |Y-Y_I|/|I|$. Then
$$
 \sum_I |I|\beta_I^2\le C\int_0^T |Y'|^2\le C'T.
 \tag{3}
$$
In fact let $d_J^*$ denote the difference between the two child chord slopes on $J$. Refining the interpolant changes it by at most $|J||d_J^*|/4$ there. Sum the suprema at each depth $l$ in $I$, then apply Cauchy with weights $2^{-l/2}$ and bound each maximum squared by the sum of squares. This gives
$$
 \beta_I^2\le C\sum_{l\ge0} 2^{-3l/2}
  \sum_{J\subseteq I:\ |J|=2^{-l}|I|}|d_J^*|^2.
$$
After weighting by $|I|$, all ancestors of $J$ contribute a coefficient at most $C|J|$. Finally $\sum_J|J||d_J^*|^2/4\le\int|Y'|^2$ by telescoping squared norms of the dyadic averages of $Y'$.

## 3. Selecting intervals with many usable pairs

Assume $\bar b\ge1/\log T$, since otherwise (2) follows at once. Put $\delta=\bar b/a\in[1/\log T,1]$. Use all $m\asymp\log T$ dyadic levels of lengths $r=T2^{-l}$ in $[T^{1/3},T^{1/2}]$. On a nonexceptional crossing let $E$ be its set of unique cut times, and put
$$
 d_I=|E\cap I_{\rm right}|/r
$$
for the right half of an interval of length $r$ on a selected level. The integral of $\sum_I r d_I$ over nonexceptional crossings is at least $mT\bar b/5$ for large $T$. Indeed a time belongs to at least $m/4$ of the right halves except on a set of length $\le T e^{-c_1m}$, by the binomial lower tail for binary digits of a uniform time divided by $T$. The losses before multiplying by $m/4$ are at most $aT e^{-c_1 m}+T^{-9}$.

Keep the intervals on each such crossing satisfying
$$
 d_I\ge\delta/100,\qquad
 \beta_I^2\le C_1 d_I/(m\delta).
$$
The losses in the integrated sum are at most $mTa\delta/100$ and $C'm\delta Ta/C_1$ respectively, by (3). With a sufficiently large fixed $C_1$, the sum remaining is at least $mT\bar b/10$.

Group retained intervals by $l_j\le d_I<2l_j$, where $l_j=2^j\delta/100$, $j\ge0$, $l_j\le1$. Put $\alpha_j=\sqrt{2^j/m}$. For $s<u$ in $E\cap I_{\rm right}$ we have $2s-u\in I$ and
$$
 |X_u-(2X_s-X_{2s-u})|_\infty\le C_2 r\alpha_j .
 \tag{4}
$$
Indeed the second difference of the affine chord vanishes and the total error is at most $4r\beta_I+O(\log T)$. The logarithm is absorbed since $r\alpha_j\ge T^{1/3}/\sqrt m$. Use $2i-X^{i,s}_{2s-u}$ as the predictor at $i$, tracing backward in the lower history as in Section 1. It only needs the lower history, even though the choice of intervals used to prove (4) can depend on the full crossing.

Let $U_{r,j}$ integrate the anchored mass of unique cuts at both times satisfying (4) over **all** $0\le s<u\le T$ with $u-s<r$ and $2s\ge u$, with no interval or exceptional-set restrictions. Each retained interval gives area $r^2d_I^2/2\ge (rl_j/2)r d_I$ of such pairs. Intervals on each level are disjoint. Hence
$$
 \bar b\le\frac{20}m\sum_r\sum_{j:l_j\le1}
 \frac{U_{r,j}}{l_jTr}.
 \tag{5}
$$

## 4. The two sums

Use the grid of side $L=\lceil2C_2 r\alpha_j\rceil$ as in Section 4 of the prediction lemma, with the predictor above (take $i$ if $2s<u$). The total weight per label is at most $L^2$, and a common uniform grid offset gives probability at least $1/4$ of matching labels on (4). Apply the lemma with that offset fixed, then average and take the counting window to infinity. The bound on $D_Q$ depends only on the unshifted terminal labels. Since $\alpha_j\le C$ by the lower bound on $\delta$, we can use
$$
 D_Q\le D:=\sup_{T^{1/4}\le L\le C_3\sqrt T}
 \big(CF_2(L)+L/T\big)=o(1/\mathcal L_k(T))
$$
by the [consecutive-logarithm bound](consecutive.md). This is uniform since all iterated logs from the second onward are asymptotically equivalent on this range.

Gaps below one contribute at most $T$ to $U_{r,j}$. The remaining gaps are covered by $[t,2t)$ for powers of two $1\le t<r$. The lemma gives
$$
 \frac{U_{r,j}}{Tr}
 \le \frac1r + C\alpha_j^{1/2}D^{1/2}
 \sum_{1\le t<r,\ t\ {\rm dyadic}}(t/r)^{1/2} q_t^{1/4}.
$$
Crucially, $\sum_t q_t\le a$ with the same $q_t$ for every choice of $r,j$ and grid. For fixed $t$, the sum of $(t/r)^{1/2}$ over $r>t$ is bounded. There are $O(m)$ different $t$, so after averaging in $r$ the last sum is at most $C(a/m)^{1/4}$ by Hölder. Also
$$
 \sum_{j:l_j\le1}\frac1{l_j}\le C/\delta,\qquad
 \sum_{j:l_j\le1}\frac{\alpha_j^{1/2}}{l_j}
 \le C m^{-1/4}/\delta .
$$
Thus (5) yields
$$
 \bar b^2/a = \delta\bar b
 \le C T^{-1/3} + C D^{1/2}a^{1/4}m^{-1/2}.
$$
Since $a\le F_2(T)=o(1/\mathcal L_k(T))$, this proves (2).

For the first assertion of (1), use $T$ comparable to $1/h$ and the lower bound on unique-cut mass from the [two-rate argument](crossing.md). For the second, write $p=(\chi_\lambda+\lambda\chi'_\lambda)/\chi_\lambda^2$. The claim is immediate for $p\le\chi_\lambda^{-1/2}$. Otherwise the [derivative argument](differential.md) gives $\bar b\ge p/2$ with $\sqrt{\chi_\lambda}/2\le T=\chi_\lambda p/2\le\chi_\lambda$, so (2) again applies.

The result strengthens the logarithmic power from $1/8$ to $1/4$. It leaves open a strict power improvement of the divergence in $1/h$ on the square lattice.
