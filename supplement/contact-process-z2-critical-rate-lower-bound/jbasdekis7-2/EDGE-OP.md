# Discrete analogue of the half-line edge estimate

The proof of [superdiffusive edge fluctuations](EDGE-1D.md) also applies to critical **oriented bond percolation** on $\{(x,n)\in\mathbb Z^2:x+n\text{ even}\}$ with independent edges from $(x,n)$ to $(x\pm1,n+1)$. Start from all nonpositive even sites at height zero and write $R_n$ for the rightmost reachable position at height $n$. Let $w_n$ be the critical width in [Duminil-Copin, Tassion and Teixeira, Theorem 1.3](https://arxiv.org/pdf/1610.10018v1), abbreviated DCTT. Then for some $a,\epsilon>0$,
$$
 \operatorname{Var}(R_n)\ge a n^{1+\epsilon},\qquad
 w_n\ge a n^{(1+\epsilon)/2}.
$$
By DCTT Proposition 4.1(iii)–(iv) the conditional mean and standard deviation of $R_n$ given a path from the origin to level $n$ are both at least a constant times $n^{(1+\epsilon)/2}$. We detail the discrete changes to clarify exactly which crossing results are needed.

## Width inputs

Take $k_n$ the smallest even integer at least $w_n+2$. DCTT Theorem 1.3 implies $w_n\to\infty$, since a fixed-width horizontal crossing can be tried independently in arbitrarily many consecutive time blocks. Throughout use sufficiently large integer times. DCTT Theorem 1.3 gives
$$
 H(3w_n,n),V(w_n,3n)\ge q,\qquad
 H(w_n,3n),V(3w_n,n)\le1-q.
$$
For every integer translation of a test rectangle, including offsets of either parity, these imply
$$
 H(2k_n,n),V(k_n,2n)\ge q,\qquad
 H(k_n,2n),V(2k_n,n)\le1-q .
$$
For the lower horizontal bound place the translated rectangle within a width-$3w_n$ rectangle, adjusting the left endpoint by at most one site to have the correct parity. A horizontal crossing of the latter contains one of the former. For the upper horizontal bound place a width-$w_n$ interval inside instead. For vertical bounds use an inside width-$w_n$ interval for the lower bound and an outside width-$3w_n$ interval for the upper bound, again correcting parity by at most one site. Temporal extensions and restrictions of vertical crossings are used only in the direction justified by inclusion. Also $V(4k_n,n)\le1-q'$ for a uniform $q'>0$. Forbid vertical crossings of the three consecutive pairs of width-$k_n$ strips and horizontal crossings in both directions of each single strip. Any path in the four-strip box either stays within a consecutive pair or fully traverses an intermediate strip. Use association for the prohibitions.

For $m\le n$, $k_m\lesssim k_n$. Otherwise a rightward crossing of width $2k_m$ in time $m$, of probability at least $q$, would require arbitrarily many independent horizontal crossings of alternate width-$k_n$ strips, each of probability at most $1-q$.

For clarity we give the strict doubling argument of DCTT Proposition 4.3, (4.15), with slack for parity. Write $k=k_n$ and $g=3w_n-2$. A horizontal crossing of $[-k,g-k]$ by time $n$ has probability at least $q$ by containment. Require also vertical crossings in $[-k,0]$ and $[g-2k,g-k]$ through $n$. For the latter require an endpoint in the right half of its strip. This costs at most a factor two by reflection about its integer center. Association and joining the three paths imply
$$
 \Pr(R_n\ge g-3k/2)\ge q^3/2,\qquad g-3k/2\ge5k/4
$$
for large $n$. The strip upper bounds give $\Pr(R_n\ge jk)\le C e^{-a j}$ as in the half-line proof. Thus $\mathbb E R_n^+\asymp k_n$, and for some fixed $J$ the probability of $5k/4\le R_n\le Jk$ is bounded below.

In the next $n$ layers fill the half-line through the actual $R_n$, and call its rightward displacement by the end $\widehat R_n$. This has law $R_n$ by parity-preserving translation and independence, even when $R_n$ is negative. We have $R_{2n}^+\le R_n^++\widehat R_n^+$. If $5k/4\le R_n\le Jk$, prohibit vertical crossings of every consecutive pair and horizontal crossings of every individual strip in the partition of $[0,(J+2)k]$ into width-$k$ strips during the next $n$ layers. This has uniformly positive probability by association. No path starting at or to the left of $R_n$ can then end above $k$. Indeed it cannot fully traverse one of the strips, and a path staying inside the large box must either cross an intermediate strip completely or fit into two adjacent strips. The displayed inequality for $R_{2n}^+$ therefore has slack at least $k/4$ on an event of uniform positive probability. Hence
$$
 \mathbb E R_{2n}^+\le(2-c_0)\mathbb E R_n^+,\qquad
 k_n\le C(n/m)^{1-\delta}k_m\quad(n\ge m)
$$
for some $c_0,\delta>0$. For the latter assertion iterate to the first dyadic multiple of $m$ at least $n$, then use the preceding comparison.

Finally for a fixed sufficiently large power of two $L$ we have $k_{Ln}>2k_n$. If $w_{Ln}\le3w_n$, independent repetitions of width-$3w_n$ crossings in successive slots of length $n$ starting at multiples of $2n$ give $H(w_{Ln},3Ln)>1-q$, a contradiction. For large $n$ the claimed comparison follows.

## Annular tests in discrete time

Use the proof of §§1–5 of [the edge note](EDGE-1D.md) with integer times $t$ and tests at scales $u=u_0 L^j$. Choose $u_0$ a sufficiently large multiple of the fixed integer used to divide slots for the positive lower bound on $H(Bk_u,u)$. A single such integer suffices by taking $B$ as large as the largest aspect required. The concentration and mesh argument of §2 precedes this choice and needs only the basic crossing bounds. The first and last mesh offsets can be any integers. Quasi-monotonicity is sufficient wherever monotonicity of the critical widths was used, and the sublinear upper bound ensures nonnegative mean by the same subadditivity argument. Starting or ending a crossing exactly on a deterministic height poses no independence issue, since edge sets in consecutive time slots are disjoint.

Use every height as a partition point in (6). Interior clocks are replaced by the bonds with both endpoints in the strip and one height step in the test slot. Their laws are independent Bernoulli. The starting test position $x=R_s$ always has the parity of $s$. Thus the translated test event has a deterministic crossing probability after the history through $s$ is fixed. Nearest-neighbor paths cannot exchange their spatial order without meeting, since two positions at the same height have the same parity. All the joining and exclusion arguments in §3 apply. The conditional covariance argument of §4 is the ordinary product association inequality on a time layer.

For the terminal thresholds sum over $z\in t+2\mathbb Z$ only, and put $e=t\bmod 2\in\{0,1\}$. The identity used in (7)–(8) becomes
$$
 R_t=e+2\sum_{z\in t+2\mathbb Z}
 (1_{\{R_t\ge z\}}-1_{\{e\ge z\}}).
$$
After reflecting and translating the reversed half-line to have starting edge zero, its law is the forward half-line law on the same parity lattice. The law of $(y_z-z,p^*(B_z))$ is identical for every allowed terminal threshold. The interval of length $k_u$ used in (5) contains at least $\lfloor k_u/2\rfloor$ allowed translates, so (8) holds with a changed constant. Orthogonality, the variance sum (9) and its iteration give the claimed result. No corresponding continuous-time crossing theorem is required for this discrete specialization.
