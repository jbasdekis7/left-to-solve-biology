# A moving waypoint and a matching along an open contour arc

Use the nearest-neighbor square-lattice contact process with recovery rate one at its global survival threshold $c$. Write $\pi(j)$ for the probability from the origin of ever reaching maximum norm $j$, with $\pi(0)=1$, and put
$$
 F(R)^2=R^{-1}\sum_{j=0}^{R-1}\pi(j)^2 .
$$
Then for every positive integer $R$,
$$
 \boxed{ F(2^{21283500}R)\le F(R)/2. } \tag{1}
$$
This improves the exponent denominator in [the two-displacement argument](MATCHING.md). The resulting rigorous convergence rate is still too slow for accurate numerical estimation.

We move a target point along a segment as each step succeeds, which reduces the cost of repeated starts. On extinction we extract a sequence of disjoint edge tests on a long arc of a contour. The contour may double back very closely on itself. We count the possible sequences directly, allowing an arbitrarily long portion of the contour to be discarded at a single step. A finite count suffices to allow a failure probability strictly below $.15$ per directed neighbor test.

[The companion script](waypoint.py) verifies the numerical inequalities with rational arithmetic. Its printed decimals are for display only. Exponential bounds use a Taylor polynomial through degree $48$ for positive arguments and a geometric bound on the remaining terms with ratio at most the argument divided by $50$.

## 1. Preparing steps

We give the changes to Sections 1–2 of [the two-displacement proof](MATCHING.md), including the new constants. Write
$$
 \begin{aligned}
 D&=2^{35}R,& \eta&=.0000012,& \kappa&=.00000114,\\
 \epsilon&=.001,& \gamma&=1.0001,& z&=\eta+10^{-10}.
 \end{aligned}
$$
Assume for contradiction
$$
 F(R)\le\gamma\pi(R),\qquad
 \pi(D)>(1-\kappa)\pi(R). \tag{2}
$$
A seed is a set inside $Q_R=[-R,R]^2\cap\mathbb Z^2$ from which the probability of reaching $\partial Q_D$ inside $Q_D$ is at least $1-\eta$. The first hit of $\partial Q_R$ from zero produces a seed with unconditional probability at least $(1-\kappa/\eta)\pi(R)=\pi(R)/20$. This follows by Markov's inequality for the conditional failure probability from the state at first hit.

For any subclass of seeds arising on this first hit with probability at least $\pi(R)/160$, call $y$ a candidate center when the current configuration contains a translate by $y$ of a member. From any seed at zero, with paths confined to $Q_{D+R}$, a candidate center occurs with probability at least $1-z$ separately for each region
$$
 |y|\le\epsilon D,\qquad (1-\epsilon)D\le |y|\le D,
$$
where $|\cdot|$ is Euclidean distance.

Indeed use first contacts at integer Euclidean levels in the process confined to $Q_D$, and run the singleton square test of radius $R$ at each contact as in [the chronological band proof](polynomial.md). Use $24\cdot240000$ bands of $R$ consecutive levels starting $5R$ apart, from $2R$ or $\lceil(1-\epsilon)D\rceil$ respectively. A first contact with level $j$ lies in the radial range $[j,j+1)$. These bands fit since $5\cdot24\cdot240000+4<\epsilon 2^{35}$. Their radial ranges enlarged by $\sqrt2 R$ are disjoint, and the test squares are inside $Q_{D+R}$.

In a band conditional on prior disclosures, if all contacts have probability at least $.999$, the number $X$ of successful tests has
$$
 \mathbb E X\ge .999 R\pi(R)/160,\qquad
 \mathbb E X^2\le R+8R^2 F(R)^2\le 9\gamma^2 R^2\pi(R)^2.
$$
For the second bound use the joint upper probability $\pi(\lfloor s/4\rfloor)^2$ at separation $s$ in levels, since the two smaller tests use disjoint radial ranges when $\lfloor s/4\rfloor>0$. Indeed $2\sqrt2\lfloor s/4\rfloor<s-1$ then. Expose the first smaller test before reaching the second contact. For the diagonal contribution use $RF(R)^2\ge1$.

Thus by Cauchy–Schwarz the probability of all contacts and no success is at most $1-1/240000$, also when all contacts have probability below $.999$. After each band expose its tests, leaving the next bands fresh. Failure on reaching $\partial Q_D$ costs at most $e^{-24}<10^{-10}$, in addition to at most $\eta$ for missing that boundary. Only this estimate uses future exposures. Actual candidate selection uses first appearances at ordinary stopping times.

## 2. A displacement

Rescale lengths by $D$. Put $h=.027$, $b=1+\epsilon$. For a given seed use the first full-class candidate in the outer region, with displacement $Y$ taken to be zero on failure. Fix a total order of centers for ties and allow all four right-angle rotations of this rule. A seed is biased if one available law has $|\mathbb E Y|\ge h$. As in [the two-displacement proof](MATCHING.md), use mode A throughout if biased seeds have first-hit probability at least $\pi(R)/40$. Otherwise use mode B throughout, with the remaining seeds.

For each desired unit direction $q$, first prepare an appropriate seed in the inner region, then from it alone apply a rule producing a full-class seed in the outer region relative to the prepared center. In mode A use biased seeds rotated so that $q\cdot\mathbb E Y\ge h/\sqrt2$. In mode B use the following rule. For one of $q$ and its perpendicular, denoted $v$, we have $\mathbb E|v\cdot Y|\ge (1-\epsilon)(1-z)/2$. Hence for both signs
$$
 \mathbb E(\pm v\cdot Y)_+\ge (1-\epsilon)(1-z)/4-h/2.
$$
For one sign the first candidate in the corresponding closed half-plane has failure probability at most $\sqrt z$. Indeed the two failure events are positively associated and their intersection is failure on the entire outer region. Use the restriction of the same order for ties. Then the signed projection is at least the positive part of the original one. Rotate the seed and rule to put the chosen normal along $q$. For each mode the four rotations of the appropriate subclass cover the seeds of that mode, so by invariance the subclass has first-hit probability at least $\pi(R)/160$.

Write $U$ for the outer displacement and $W$ for the total displacement, both zero if either part fails. All paths used are at maximum-norm distance less than $1+2\epsilon$ from the initial center, since each part uses $Q_{D+R}$ and the preparatory displacement has length at most $\epsilon$. Put $P=q\cdot U$. Then $|W|\le b$ and $q\cdot W\ge P-\epsilon$. In mode B we also have $0\le P\le1$. The bounds $\mathbb E P\ge m$ and $\Pr(\text{failure})\le p$ hold for
$$
 \begin{array}{c|cc}
 &m&p\\ \hline
 A&(1-z)h/\sqrt2&2z\\
 B&(1-z)((1-\epsilon)(1-z)/4-h/2)&.0010967 .
 \end{array} \tag{3}
$$
The latter failure bound uses $z+\sqrt z$. These bounds apply conditionally at each restart, including when the direction changes.

## 3. The moving waypoint

Use a square grid with centers $H(i,j)$ and circular windows of radius $r$ around them. The two modes have the following choices.
$$
 \begin{array}{c|rrrr}
 &r&H&L&s\\ \hline
 A&142&828&412.99&.0285\\
 B&6.7&20.375&9.185&.2535
 \end{array}
$$
In each case $HD$ is integral and $L+1+2\epsilon<H/2$.

Start with any seed centered in a window. Move the waypoint from this window's grid center along the straight segment to the neighboring grid center. Whenever the seed center lies strictly within distance $r$ of the waypoint, advance the waypoint until distance $r$ is attained or the endpoint of the segment is reached. If the endpoint is within distance $r$ when it is reached, stop with success. This also applies at equality. Otherwise the current distance $d$ to the waypoint is at least $r$. Take a displacement toward the waypoint. Freeze on failure. For a successful displacement, if the new distance to the unchanged waypoint is at least $L$, stop and count an excursion. Otherwise apply the waypoint advancement rule again.

Let $d'$ be the distance immediately after a step before any advancement, with $d'=d$ on failure. Write $X=d'-d$. Concavity of the square root gives
$$
 |X|\le b,\quad X\le -P+\epsilon+b^2/(2r),\quad
 \mathbb E X\le -d_0,\quad d_0=m-\epsilon-b^2/(2r)>0 .
$$
When an advancement occurs after a step the increase in distance is at most the length advanced. The sum of such lengths is at most $H$. At every step including the last, $d'\ge r-b$. Starting at distance $r$ after the initial advancement, the sum of the $X$ up to any stop is therefore at least $-H-b$. Stopping first at a bounded number of steps, then taking a limit, gives
$$
 \mathbb E(\text{number of steps})\le (H+b)/d_0 .
$$
The count includes a failed step. As usual these are iterations of probability kernels with a failure symbol, so no stopping decision at infinity is needed.

Use $V(d)=e^{s(d-r)}$ in mode A and $V(d)=e^{s(d^2-r^2)}$ in mode B. We have
$$
 \mathbb E\, V(d')/V(d)\le
 \begin{cases}
 \frac12(1-d_0/b)e^{sb}+\frac12(1+d_0/b)e^{-sb}&(A),\\
 e^{s(b^2+2L\epsilon)}(1-m+m e^{-2rs})&(B).
 \end{cases}
$$
The first is the convex chord bound on $[-b,b]$. In the second use $(d')^2-d^2\le b^2+2L\epsilon-2rP$ and the chord on $[0,1]$. Both upper bounds are strictly below one.

The increase in $V$ at a waypoint advancement is at most the length advanced times $V'(r)$, since the distance stays at most $r$ during the advancement. Summing the conditional inequalities up to a bounded stop therefore gives expected stopped value at most $1+H V'(r)$. The excursion probability is at most this bound divided by $V(L)$. Thus the probability of failing to reach the next window is bounded by
$$
 p\frac{H+b}{d_0}+\frac{1+H V'(r)}{V(L)}
 <.1495 \tag{4}
$$
in both modes, as [verified exactly](waypoint.py).

All successful paths remain strictly inside the outer rectangle of the two adjacent grid cells by the bound on $L$. Use as edge test the existence of a seed in the next window by paths in this open rectangle. As in [the matching proof](MATCHING.md), take a fixed finite time horizon, then a rate slightly below $c$ keeping the seed definitions fixed. There are finitely many possible inputs up to translation and bounded-time probabilities are continuous. The failure probability stays at most $q_0$ for a fixed $q_0<.15$.

Call a grid cell reached when the unrestricted process ever contains a seed centered in its window. For any prescribed matching of $k$ directed edges the probability that all go from reached to unreached is at most $q_0^k$. Test each edge from the first occurrence of a seed in its starting window. These open rectangles are disjoint for a matching. Thus at each start the future marks in the needed rectangle are fresh even with previously started tests exposed, by [the chronological argument](polynomial.md).

## 4. Extracting a matching on a long arc

Start with seeds already present at every grid center in a large square of cells about the origin. This uses only finitely many sites. On extinction, form a simple positive-winding contour around zero as in [the matching proof](MATCHING.md), with a reached cell on the left and an unreached cell on the right of each oriented contour side. Write grid distances now in units of the grid spacing. The larger of the horizontal and vertical spans $J$ tends to infinity with the initial square, since its interior is avoided and the contour surrounds zero.

Take the arc from a vertex minimizing the chosen coordinate to a vertex maximizing it. Follow the contour orientation from the first vertex to the second. Use all the sides in that arc, so the first side starts at the minimum and the last ends at the maximum. Select the first side. For each selected side $e$, take the **last** side $g$ on the remaining arc, including $e$ itself, that shares either incident cell of $e$. Select its immediate successor $f$ and repeat, stopping if $g$ ends the arc.

The selected sides represent a matching of directed edges from reached to unreached. By construction all later selected sides avoid the two cells of $e$. Also $g$ is in one of those cells' boundaries regardless of the length discarded. Thus the distance in maximum norm from the start of $e$ to the end of $g$ is at most two. If $k$ sides are selected then $J\le2k$. Since the contour surrounds zero its vertices have both coordinates in $[-J,J]$, so at most $O(k^2)$ choices of the initial directed side are needed.

For every nonterminal selection there are at most nine possibilities for $(g,f)$ given $e$. To see this, translate and rotate so $e$ goes from $(0,0)$ to $(1,0)$. If $g=e$, then $f$ continues straight since it must avoid both cells. Otherwise, on either incident cell, $g$ must have the direction forced by that cell's reached status. The side ending at $(0,0)$ cannot be used since by simplicity it is the immediate predecessor of $e$ and is outside the remaining arc. Thus $g$ is either the next side around the cell or its opposite side relative to $e$. From either possibility, $f$ continues straight or turns away from that cell. This gives the remaining eight possibilities. No claim is made that the intervening portion of the contour runs around the cell.

## 5. Counting the sequences

Encode the $k-1$ transitions by words on these nine choices, in coordinates relative to the current directed side. From a fixed initial side retain words of length five satisfying two necessary conditions.

* The six selected sides have pairwise disjoint incident cell pairs.
* No cell specified as reached by any side is specified as unreached by another. Here we include both selected sides and the intervening last sides $g$ in the consistency check.

The [finite enumeration](waypoint.py) retains $20643$ of the $9^5$ words. It first takes the straight option, then for each sign the next and opposite sides described above, each followed by the two allowed departures. The function that finds cell centers uses doubled coordinates to work entirely with integers.

Form the $9^4$-square matrix $T$ with a unit entry for each retained word from its four-symbol prefix to its four-symbol suffix, accumulating if necessary. The integer comparison
$$
 3T^7\mathbf1\le20T^6\mathbf1
$$
is checked entrywise. Nonnegativity then gives $T^{6+j}\mathbf1\le(20/3)^j T^6\mathbf1$. Every actual sequence passes the two tests for every successive five transitions. Thus from a fixed initial side the number of possible words is at most $C(20/3)^k$. A whole word determines each selected side. For the union bound we can restrict to words in which all selected sides form a matching, not just those in local tests.

The probability of extinction is therefore bounded by the tail of
$$
 \sum_{k\ge1} C' k^2 (20q_0/3)^k
$$
with the lower cutoff tending to infinity as the initial square grows. This gives positive survival from a finite set at the smaller rate, contradicting additivity. Hence (2) is impossible.

## 6. Iterating at the same scale ratio

Write $A=2^{35}$, $\alpha=1-\kappa$, and $K=1.00001$. For $R_n=A^n R$ we claim
$$
 \pi(R_n)\le\alpha^n F(R),\qquad F(R_n)\le K\alpha^n F(R).
$$
These hold at $n=0$. If $F(R_n)\le\gamma\pi(R_n)$, the impossibility of (2) gives the first bound at $n+1$. Otherwise use monotonicity and $K/\gamma<\alpha$. For the second, averaging the first $R_n$ summands separately gives
$$
 F(R_{n+1})^2
 \le A^{-1}\big(K^2+A-1\big)\alpha^{2n}F(R)^2
 \le K^2\alpha^{2(n+1)}F(R)^2.
$$
Now $n=608100$ gives $K e^{-n\kappa}<1/2$ and $35n=21283500$, proving (1).

## 7. Two-coordinate projections

The same denominator $21283500$ holds under the hypotheses of [the projection theorem](PROJECTION.md), with $D$ here denoting the large projected distance. Apply the finite seed restriction, lifted test rules and final finite cutoff of Section 1 there as in [the previous extension](MATCHING.md) Section 6. The strict inequality in (2) allows a finite restriction still giving first-hit mass at least $\pi(R)/20$. Use the order of projected centers to select displacements and rotate this order with each rule. The grid centers are attainable even when the projection has index two, since the displacement group contains $2\mathbb Z^2$ by reflection and the two choices of $HD$ are even integers.

For clarity, replace the inverse band probability $240000$ by $285000$. The Euclidean overshoot is bounded by $\sqrt2$. Allow consecutive first contacts to coincide. For levels at separation $s$ use the two smaller square tests at radius $\lfloor s/5\rfloor$. At $s\ge5$ they have disjoint radial ranges since
$$
 \sqrt2+2\sqrt2\lfloor s/5\rfloor<s.
$$
At smaller separation the joint upper bound is simply one. The second moment is at most $R+10R^2 F(R)^2\le11\gamma^2 R^2\pi(R)^2$. The enlarged band ranges at separation $5R$ are still disjoint, since $R-1+\sqrt2+2\sqrt2 R<5R$ for all $R\ge1$. Both regions have room for all $24\cdot285000$ bands and the inverse probability estimate holds as checked in [the script](waypoint.py). The subsequent stopping and contour estimates use only the projected geometry. This proves (1) for these projections and permits replacing the previous denominator throughout the resulting locality bounds.
