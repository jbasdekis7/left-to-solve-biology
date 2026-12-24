# Polynomial upper bound for critical survival on the line

For the nearest-neighbor continuous-time contact process on $\mathbb Z$, let $c$ be the survival threshold at unit recovery rate. Then some $\beta>0$ satisfies
$$
 \theta(t)=\Pr_c^{\{0\}}(\xi_t\ne\varnothing)\le C(1+t)^{-\beta}.
$$
In particular for any interval of $L$ sites the probability of surviving to time $(2CL)^{1/\beta}$ is at most $1/2$, by additivity and the union bound.

This is a direct implementation of [Duminil-Copin, Tassion and Teixeira, Theorems 1.1 and 1.3](https://arxiv.org/pdf/1610.10018v1). They prove a polynomial bound for discrete oriented percolation. Their abstract states that all results extend to the one-dimensional contact process and their discussion on p. 5 describes the extension as expected. Here we supply details in continuous time, including a planar approximation and a short argument for growth of the crossing scale. We claim no novelty for the survival estimate.

## Events and symmetries

Work at rate $c$ throughout unless specified. For integer $k\ge1$ and real $u>0$, let $H(k,u)$ be the probability of a path inside $[0,k]\times[0,u]$ from the left boundary to the right boundary, with arbitrary increasing starting and ending times. Write $V(k,u)$ for the probability of a path there from bottom to top. A path can wait vertically without crossing recoveries and follow directed arrows. Each horizontal crossing event is increasing in the available time and decreasing in the required distance. Each vertical one is increasing in the width and decreasing in the duration. We use translation, spatial reflection, and time reversal accompanied by reversal of arrows.

Crossing events are positively associated, as are their complements. Thus if an event of probability at least $p$ is covered by $n$ increasing events then at least one has probability at least
$$
 g_n(p)=1-(1-p)^{1/n}.
$$
These facts follow by independent product association in finite discretizations as described below. All path joins used here follow from the same observation. Two nearest-neighbor paths present throughout the same time interval whose left-to-right order is reversed between the endpoints have a common point. Almost surely no two distinct Harris marks occur at the same instant.

## Increasing the width

For $k$ a multiple of $10$ and $a=4k/5$ we claim
$$
 H(k,2u)\ \ge\ H(a,u)^2\,g_2(V(k,2u)). \tag{1}
$$
The proof adapts Lemma 2.2 of the cited paper. Use $B=[-k/2,k/2]\times[0,2u]$ and $B_r=[0,a]\times[u,2u]$. We first show that with probability at least $H(a,u)g_2(V(k,2u))$ there is a path, inside $B\cup B_r$, from the bottom of $B$ to the right side of $B_r$.

Here it is convenient to work on a planar graph with independent edge states. Partition time into equal small cells of length $\Delta$, respecting the midpoint $u$. In each cell put a recovery layer followed by an arrow layer. The first consists only of independent vertical edges open with probability $e^{-\Delta}$. In the arrow layer all vertical segments are open. For every neighboring pair draw deterministic edges from the two lower endpoints to their shared space-time midpoint and two independent edges from it to the upper endpoints, each open with probability $1-e^{-c\Delta}$. The outgoing edge to the right realizes the arrow to the right and likewise on the left. The additional way to stay at the same site changes nothing. All edges are directed strictly upward in time. This is a planar graph invariant under spatial reflection. At integer boundary sites allow starts and ends at layer endpoints. The probability of two or more marks in any single cell somewhere in the fixed finite region, summed over cells, tends to zero. On the complementary event the order and type of all marks can be preserved by moving each mark into its designated layer. Thus the finite-box crossing probabilities converge to their Harris counterparts. This argument also works for any fixed finite family of rectangles whose prescribed times belong to the mesh. Arbitrary fixed times can be included as cell boundaries using unequal cells.

On a horizontal crossing of $B_r$, choose the leftmost crossing path $\gamma$ at each time, counting positions before a path starts as $0$ and after it ends as $a$. Trim each candidate to its last departure from the left boundary and first arrival at the right boundary. The lower envelope is a crossing. Indeed at the latest departure time it can start on the left, and whenever two paths exchange order they meet at a vertex where one can change paths. The same argument gives its arrival at the latest arrival time. In case there is only a boundary contact before departure or after arrival, trim it as well. There are finitely many candidates.

For clarity, the event selecting any fixed $\gamma$ is determined by the edges of $\gamma$ and those lying on its left, with the same boundary extensions just described. To see this, a competing crossing strictly to its left somewhere has a segment there, entered by departing the left boundary, or by leaving $\gamma$, and exited by rejoining $\gamma$ or arriving at the right boundary. Such a segment certifies an improvement by concatenating with the appropriate prefix or suffix of $\gamma$. This includes competitors starting later or ending later. No competitor strictly to its left can occur before the starting time of $\gamma$, when the extension is at position zero. After its arrival the whole region to the left of the right boundary can be used for this test. Conversely, such an improvement precludes selection of $\gamma$. Planarity ensures this test uses no edge on the strict right side. Edges directly joining boundary points along an extension need not be inspected.

For this fixed path consider the event $E_\gamma$ that a path in $B$ from its bottom arrives at $\gamma$ from the right. Allow arrival at the initial vertex of $\gamma$ and require the path to be strictly to its right during the common times preceding the meeting. There is no restriction before $\gamma$ starts. This event uses only unexamined edges. The event and its reflection about the vertical axis cover every vertical crossing of $B$. At the time $\gamma$ starts, the vertical crossing is either at zero, to its right or to its left. In the second case it must meet $\gamma$ before $\gamma$ reaches $a>k/2$, and the third case is reflected. Thus the probability of $E_\gamma$ is at least $g_2(V(k,2u))$ in this finite graph, by symmetry and association. Independence from the event selecting $\gamma$ and summation over candidates prove the asserted bottom-to-right probability.

Additionally require a left-to-right crossing of $[k/2-a,k/2]\times[0,u]$. Either this crossing meets the bottom-to-right path and can be joined to it, or that path already visits the line $x=k/2-a$ or further left. To check the latter, if the path stayed strictly to the right of that line during the lower crossing, it would start to the right of the crossing and end at or to its left since it remains in $B$ through time $u$. In both cases the union contains a crossing of horizontal distance $2a-k/2\ge k$ in time $2u$. The two required events are increasing. Association and passage to the limit prove (1).

## Combining vertical and horizontal crossings

Let $E(k,u)$ denote the event in the strip $[0,k]$ that a path starts on the left at time in $[0,u]$ and either reaches the right side at time in $[2u,3u]$ or is anywhere in the strip at time $3u$. For any positive integer $j$,
$$
 V(k,ju)\ge \Pr(E(k,u))^{2j}. \tag{2}
$$
Indeed require $E$ and its time reverse within $[0,3u]$. The two paths meet because they have opposite order at the start and end of their common time interval. This gives a path from the left boundary in $[0,u]$ back to that boundary in $[2u,3u]$. Require translated copies of this event with time shifts $0,u,\ldots,(j-1)u$. Consecutive return paths intersect, since each later path starts on the left before the previous one returns to the left. The intersections can be used in order. More explicitly, after joining the first two paths one has a path with the original start and the second end, and the same order argument applies inductively. Association proves (2).

Put $M=20\cdot4^4$. For every positive multiple $m$ of $M$ and every $t>0$, define
$$
 F(m,t)=\min\{H(4m/5,t/32), V(m,t/64)\}.
$$
There is a continuous increasing function $f$ with $f(1)=1$ and $f(p)>0$ for $p>0$, independent of $m,t$, such that
$$
 \min\{V(m,2t), H(\lfloor(5/4)^4 m\rfloor,t)\}\ge f(F(m,t)). \tag{3}
$$
Write $p=F(m,t)$ and $u=t/768$. Split the possible starting times of a crossing of width $4m/5$ and height $24u=t/32$ into 24 intervals of length $u$. The event starting in the first interval has the largest probability, by translation. It implies $H(4m/5,2u)$ occurs or $E(4m/5,u)$ occurs, by stopping the path at time $3u$ if needed. Hence one of these last events has probability at least $g_{48}(p)$.

If it is $E$, (2) at width $4m/5$ gives the required vertical bound. Otherwise (1) gives
$$
 H(m,4u)\ge g_{48}(p)^2g_2(p).
$$
Simultaneously requiring a vertical crossing at width $m$ and height $12u=t/64$ yields $E(m,4u)$ since the horizontal path meets the vertical one. Association and (2) again give a vertical bound. In either case this bound tends to one as $p\uparrow1$ and is positive for every $p>0$.

Finally apply (1) at widths $m,(5/4)m,\ldots,(5/4)^4m$, starting with the horizontal bound at width $4m/5$ and time $t/32$, and doubling the available time in each of five steps. All five widths are multiples of 10. At each step the vertical probability is bounded below by $V(m,2t)$. This proves (3), taking the minimum of the preceding continuous increasing bounds.

## Two finite-size tests

We use only the following consequences of criticality.

* At any width $m$ and time $t$, $H(2m,t)$ and $V(m,2t)$ cannot both exceed $1-\eta$ for a sufficiently small absolute $\eta>0$.
* At any width $m$ and time $t$, $H(m,t)$ and $V(3m,t)$ cannot both be below $\eta$.

For the first statement mark the vertices $(j,n)$ with $n\ge0$, $j+n$ even, of the oriented lattice with children $(j\pm1,n+1)$. Require a vertical crossing of $[jm,(j+1)m]\times[nt,(n+2)t]$ and, in $[(n+1)t,(n+2)t]$, horizontal crossings to the right of $[jm,(j+2)m]$ and to the left of $[(j-1)m,(j+1)m]$. These three events make a vertex good. On a directed path of good vertices the chosen horizontal crossings meet the two successive vertical paths in order, by considering the first arrival at the common boundary between the strips. Thus an infinite good path gives survival from a finite interval. The boxes used by vertices farther apart than 6 in maximum norm are disjoint. The elementary contour count in [the tube proof](tubes.md) bounds the chance of no infinite good path by
$$
 q+\sum_{l\ge4}(2l+2)^2 4^l q^{l/(4\cdot13^2)}
$$
when a vertex has failure probability at most $q$. This is below one for small $q$. If both crossings had probability above $1-\eta$, the same would hold with $2\eta$ at a rate slightly below $c$ by finite-box continuity, so take $q=6\eta$. This would contradict the definition of $c$ by additivity.

For the second, start with all sites of one strip $[0,m]$ occupied and count the strips $[jm,(j+1)m]$ reached at time $t$. Reaching any strip requires survival through this time. Either there was a path inside $[-m,2m]$ throughout, or there was a horizontal crossing of one of the two exterior strips. Thus the probability of reaching each of the three strips $|j|\le1$ is at most $V(3m,t)+2H(m,t)$. For $|j|\ge2$ the path traverses at least $|j|-1$ entire consecutive strips. Taking alternate strips gives independent crossings in disjoint spatial intervals. The probability of reaching that strip is at most $H(m,t)^{\lceil(|j|-1)/2\rceil}$. The expected number reached is consequently at most
$$
 3V(3m,t)+6H(m,t)+4H(m,t)/(1-H(m,t)).
$$
If both probabilities were small enough, the same bound would be strictly below one at a slightly larger rate. Independence between time slabs and additivity would then force the expected number of strips reached at times $jt$ to decay geometrically. This contradicts survival above $c$.

## A useful scale

For each sufficiently large $t$ let $m=m(t)$ be the smallest positive multiple of $M$ with
$$
 H(17m/20,t/32)\le V(m,t/64).
$$
This exists because for fixed time the horizontal probability tends to zero by the ordered-arrow bound and the vertical one to one by independent recovery-free sites. It tends to infinity as $t\to\infty$ since horizontal trials across any fixed width can be repeated independently, while a fixed finite strip dies out by repeated intervals with no interior arrows and a recovery at every site.

Write $H^+,V^+$ for the two probabilities here and $H^-,V^-$ for those at $m-M$. Thus
$$
 \max(V^-,H^+)\le\min(H^-,V^+). \tag{4}
$$
For large $m$, $4m/5\le17(m-M)/20$. By (3) and the first finite-size test, $\min(H^-,V^+)\le1-q$ for some fixed $q>0$.

Both a vertical crossing of $[0,4m]\times[0,t]$ and a horizontal crossing of $[0,m]\times[0,2t]$ are covered by a union of a bounded number of events with probabilities at most $x=\max(V^-,H^+)$. Here are details. Use spatial mesh $m/20$ and temporal mesh $t/128$. A path of duration at least $3t/128$ contains a time interval of length $t/64$ aligned with that mesh. This subpath either fits in an interval of width $m-M$ starting at a spatial mesh point or traverses an interval of width $17m/20$ aligned with the spatial mesh, in one of the two directions. Indeed if its spatial range exceeds $m-M-m/20$, it is at least $17m/20+m/20$ for $m\ge20M$. A shorter path across the whole width $m$ fits inside a mesh-aligned window of length $t/32$ and traverses the required horizontal distance. Boxes can extend past the given spatial and upper time boundaries. The mesh indices belong to a fixed bounded range. All these covering events are increasing. Thus, for some fixed integer $J$,
$$
 \max\{V(4m,t),H(m,2t)\}\le 1-(1-x)^J.
$$
In particular this maximum is bounded away from one. By the second finite-size test $x$ must also be bounded away from zero. If $H^+$ is bounded below, then so is $V^+$ and (3) applies at $m$. If $V^-$ is bounded below then so is $H^-$ and (3) applies at $m-M$. Since $(5/4)^4(m-M)\ge2m$ for large $m$, we have proved, with a fixed $q_0>0$,
$$
 H(2m,t)\ge q_0,\qquad \max\{V(4m,t),H(m,2t)\}\le 1-q_0. \tag{5}
$$

## Independent blocking regions

Take an integer $K>2$ so large that $1-(1-q_0)^K>1-q_0$. Independent trials of horizontal crossings of width $2m(t)$ in $K$ successive intervals of length $t$ and (5) give
$$
 H(2m(t),Kt)>1-q_0,\qquad m(Kt)>2m(t).
$$
At each scale $t$, prohibit a rightward crossing of $[m,2m]\times[0,2t]$, a leftward crossing of $[-2m,-m]\times[0,2t]$, and a vertical crossing of $[-2m,2m]\times[t,2t]$. By (5) and association the simultaneous prohibitions have probability at least $q_0^3$. They rule out any path from the origin surviving to time $2t$. Indeed a path exiting the central box must make one of the horizontal crossings, and a path remaining in it must make the vertical crossing.

For the successive scales $t=t_0,Kt_0,K^2t_0,\ldots$ these blocking events depend on disjoint sets of space-time marks. The new side strips lie outside every earlier box, and the new upper time slab is strictly later. Avoiding all blocking events with $2t\le T$ costs at most $(1-q_0^3)^{\lfloor\log_K(T/(2t_0))\rfloor+1}$ for $T\ge2t_0$. This proves the stated polynomial bound.
