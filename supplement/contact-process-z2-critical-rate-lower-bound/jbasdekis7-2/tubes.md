# A polynomial improvement in one spatial dimension

We work at the critical rate $c$ of the continuous-time nearest-neighbor contact process on $\mathbb Z$, with unit recoveries. This argument uses high-probability path crossings as in [Duminil-Copin, Tassion and Teixeira, Proposition 4.3](https://arxiv.org/pdf/1610.10018v1), who prove polynomial sublinearity for a discrete oriented percolation model. For the continuous-time process, [Heeszel, Lemmas 2–3, p. 3](https://arxiv.org/pdf/2512.04431v1) explicitly states the sublinear power scale and an exponential tail for the maximum absolute edge displacement, citing the discrete result. We make no priority claim for the edge bound itself. The following direct proof of the one-sided bound we need uses an all-times maximum and a direct high-probability construction. It needs neither a box-crossing theorem nor extinction at the critical rate.

The application at the end uses the [two-cut estimate](quantitative.md).

## Half-line maximum

In a Harris diagram start with all sites $x\le0$ occupied at time zero. Write $R_t$ for the rightmost occupied site at time $t$, and let
$$
 S_t=\sup_{0\le s\le t} R_s,\qquad w(t)=\mathbb E S_t.
$$
The maximum is nonnegative and finite almost surely. Reaching $k$ requires, in order, arrows $i\to i+1$ for $0\le i<k$. The sum of the corresponding successive waiting times has the gamma law with shape $k$ and rate $c$, so $S_t$ is stochastically bounded by a Poisson variable of mean $ct$. For $t\ge1$, $w(t)\ge w(1)>0$ by the single-arrow event.

For positive integers $a,b$, the strong Markov property at the first visit to $a$, followed by filling the half-line through $a$, gives
$$
 \Pr(S_t\ge a+b)\le\Pr(S_t\ge a)\Pr(S_t\ge b).
$$
Indeed the remaining time is at most $t$, and the occupied set at that visit is contained in the half-line through $a$. Taking $a=\lceil2w(t)\rceil$ and using Markov's inequality,
$$
 \Pr(S_t\ge ja)\le2^{-j},\qquad \operatorname{Var}(S_t)\le C w(t)^2\quad(t\ge1). \tag{A}
$$
The constant absorbs the fixed positive minimum $w(1)$.

For $N$ consecutive slabs of length $t$ define $Q_0=0$. In slab $i$ start a filled half-line through $Q_{i-1}$ and let $Q_i$ be the furthest site it reaches at any time in the slab. By independence and spatial translation invariance the increments are independent copies of $S_t$. Every path starting on the original half-line stays at or below $Q_i$ until time $it$. In particular $S_{Nt}\le Q_N$.

## Near additivity forces crossings of thin tubes

We prove that some fixed even $N$ and some $\zeta>0$ satisfy
$$
 w(Nt)\le(1-\zeta)Nw(t)\qquad(t\ge1). \tag{B}
$$
Fix $\alpha=10^{-4}$ and a small failure tolerance $\eta>0$ to be chosen below independently of $t$. Put $T=Nt$, $A=Nw(t)$ and $v=A/T$. By (A) and Kolmogorov's maximal inequality,
$$
 \Pr\left(\max_{0\le i\le N}|Q_i-iw(t)|>\alpha A/2\right)
 \le \frac{4C}{\alpha^2N}.
$$
Choose $N$ even and so large that this probability is at most $\eta/5$, $1/N\le\alpha/2$, and $Nw(1)\ge 2/\alpha$. The same bound holds for half-length scans from any deterministic site in either space direction, and for scans in a time-reversed diagram with arrows reversed. All these assertions hold by reflection, translation and time-reversal symmetry. Independence between different scans is unnecessary.

Suppose $w(Nt)>(1-\zeta)A$ for some $t\ge1$. Since $Q_N-S_T\ge0$, choose $\zeta>0$ with $2\zeta/\alpha\le\eta/5$. Then
$$
 \Pr(Q_N-S_T>\alpha A/2)\le 2\zeta/\alpha\le\eta/5.
$$
In addition to this estimate and the original scan, use two more scans.

1. Starting at time $T/2$ with the half-line through $a=\lfloor(1/2-3\alpha)A\rfloor$, scan to the right up to time $T$.
2. Starting at time $T/2$ with all sites $x\ge a+1$, scan to the left in reversed time up to elapsed time $T/2$.

With probability at least $1-\eta$ all four estimates hold. The maximum $S_T$ is then at least $(1-\alpha)A$, and $S_{T/2}$ is at most $(1/2+\alpha/2)A$. If $R_{T/2}\le a$, the first additional scan would bound all later rightward positions by
$$
 a+A/2+\alpha A/2\le(1-5\alpha/2)A,
$$
a contradiction. Hence some path from the original half-line reaches a site at least $a+1$ at time $T/2$.

Every such path $x(s)$, $0\le s\le T/2$, satisfies
$$
 vs-4\alpha A\le x(s)\le vs+\alpha A.
$$
For the upper estimate use the first scan through slab $\lceil s/t\rceil$, losing at most $w(t)\le\alpha A/2$ by rounding. For the lower estimate use the reverse scan through slab $\lceil (T/2-s)/t\rceil$ to get $x(s)\ge a+1-v(T/2-s)-\alpha A$. The path itself provides the required reverse connection.

Write $B=T/2$ and $D=A/2=vB$. It follows by restriction in time, integer translation and reflection that **any** specified tube of duration at most $B$, of slope $v$ or $-v$, and half-width $10\alpha D$, has a path crossing it in time with probability at least $1-\eta$. A path here stays in the closed tube for its whole indicated time interval. At jump times both one-sided limits satisfy the inequalities, by continuity of the tube boundaries. Rounding a real initial spatial coordinate to the nearest integer costs at most $1/2\le\alpha D$. Translation in time is unrestricted within the diagram.

## Building paths to infinity

Use coarse vertices $(j,n)$ with $n\ge0$ and $j+n$ even, and steps $(j,n)\to(j+\sigma,n+1)$ for $\sigma=\pm1$. The nominal location is $(jD/2,(n+\rho)B)$, where $\rho=1/100$. Call its space and time coordinates $x_0,t_0$. For each $\sigma$ let $b_\sigma=(1/2+\sigma/4)B$. Require a crossing in each of two tubes of half-width $10\alpha D$.

* The first has center $x_0+v(s-t_0)$ on $[t_0-\rho B,t_0+b_\sigma+\rho B]$.
* The second has center $x_0+\sigma D/2+v(t_0+B-s)$ on $[t_0+b_\sigma-\rho B,t_0+B+\rho B]$.

Call a vertex good when all four crossings are present. Each duration is at most $(3/4+2\rho)B<B$, so its failure probability is at most $4\eta$. The two center lines coincide at their turn and change order over the overlap, being separated by $2\rho D>20\alpha D$ at either end. Hence any two crossing paths meet during this overlap. Integer-valued nearest-neighbor paths cannot exchange order without meeting because distinct Harris marks have distinct times almost surely. The same reasoning joins the second tube to the first tube of the next step, with center lines meeting at the next vertex time. Consecutive overlap intervals are disjoint and ordered since $2\rho<1/4$. Thus an infinite path of good vertices from the origin yields a continuous-time infection path surviving forever from a finite interval at time zero.

Here are details giving the required high-probability criterion. A vertex event uses only marks inside the box $[x_0-D,x_0+D]\times[t_0-\rho B,t_0+(1+\rho)B]$, since a crossing is witnessed by its internal arrows and recoveries. For vertices separated by more than 6 in the maximum norm on $(j,n)$, these boxes are disjoint. Any collection of pairwise separated vertices is therefore independent, and the number of vertices within that distance of one vertex is at most $13^2$.

Map the coarse lattice to east and north steps by $(j,n)\mapsto((n+j)/2,(n-j)/2)$. Suppose the origin is good and no infinite directed path of good vertices starts there. The set of reachable good vertices is finite by finite branching. Sum the counterclockwise boundaries of the closed unit squares centered on these vertices and cancel oppositely oriented shared edges. The remaining directed edges decompose into edge-disjoint directed cycles with total winding number one about the origin. Choose a cycle of length $m$ with nonzero winding number. Of its directed edges exactly $m/2$ have exterior normal pointing east or north, since it is closed. For every such edge the neighboring exterior square has a bad vertex, or that vertex would also be reachable. Each bad vertex accounts for at most two of these edges. A greedy selection gives at least $m/(4\cdot13^2)$ pairwise separated bad vertices. For any fixed candidate cycle the exterior neighbors and the selection can be read off from the walk.

The number of candidate cycles is at most $(2m+2)^2 4^m$ because nonzero winding places the initial vertex within distance $m$ of the origin in each coordinate. If each failure probability is at most $q$, the probability of no infinite good path is bounded by
$$
 q+\sum_{m\ge4}(2m+2)^2\,4^m q^{m/(4\cdot13^2)}.
$$
Choose $\eta>0$ so small that this bound is below one for $q=8\eta$. The choices made above now depend only on this fixed tolerance and $c$.

For the given $t,N$, each event involves only a bounded interval of time and finitely many sites. Under a coupled decrease of the rate from $c$ to $c'<c$, the probability that any mark in a specified vertex box changes tends to zero uniformly in the vertex. Indeed the maximum number of directed edges in such a box is bounded by a constant times $D+1$ and the time length is fixed. The failure probabilities are then at most $8\eta$ at some $c'<c$, giving a positive probability of survival from a finite interval. By additivity this implies survival from a singleton, contrary to the definition of $c$. This proves (B).

## Consequence for susceptibility

Iterate (B) and use monotonicity of the all-times maximum between geometric scales. For some $0<\delta<1$ one gets
$$
 w(t)\le C t^{1-\delta},\qquad t\ge1.
$$
For the second assertion below take $\delta$ smaller if necessary. The tail bound (A) and domination of any lower-rate singleton process by the critical half-line process imply, for $r\le t\le2r$ and $R\ge1$,
$$
 \sum_{|x|>R}\Pr_\lambda^{\{0\}}(x\in\xi_t)
 \le 2\sum_{j>R}\Pr(S_{2r}\ge j)
 \le C r^{1-\delta}\exp[-a R/r^{1-\delta}].
$$
The negative half-line contribution follows by reflection. In the two-cut bound (6) take the spatial box of radius $\lceil 2r^{1-\delta/2}\rceil$. The preceding display bounds the lost far contribution by $C r^{1-\delta}e^{-a r^{\delta/2}}$, since a path from a site outside the box to a site in the central half must travel at least $r^{1-\delta/2}$. The endpoint intensities in the product measure are at most one, and independent of the intervening diagram. The error is summable with weights $r$ on dyadic scales. The volume in (8) is now at most $C r^{1-\delta/2}$, so (9) becomes
$$
 p^2\le C/b+C\sum_{r<b}\frac rb (r^{-1-\delta/2}q_r)^{1/4}
 \le C b^{-(1+\delta/2)/4}.
$$
Use $p=1/(\epsilon\chi_\lambda)$ and $b\asymp1/\epsilon$ as in the quantitative argument. For the one-dimensional nearest-neighbor contact process this gives
$$
 \chi_\lambda\ \gtrsim\ (1-\lambda/c)^{-9/8-\delta/16}.
$$
No useful numerical value of $\delta$ is claimed. A box radius $Cr^{1-\delta}\log(2r)$ instead yields $\chi_\lambda\gtrsim (1-\lambda/c)^{-9/8-\delta/8}(\log(1/(1-\lambda/c)))^{-1/8}$ by the same summation with a sufficiently large constant $C$.
