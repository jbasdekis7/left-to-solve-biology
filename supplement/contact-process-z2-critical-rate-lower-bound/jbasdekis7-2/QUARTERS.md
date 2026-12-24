# A smaller explicit constant for spatial contraction in two dimensions

Let $\pi(R),F(R)$ be as in [the critical extinction proof](polynomial.md). In dimension two we can replace the spatial constant in [the exact radius construction](EXACT.md) and [the killed-walk error bound](KINETIC-RATE.md) by
$$
 M=27\cdot 2^{75}<2^{80}.
$$
More precisely, for every integer $R\ge1$,
$$
 F(2^M R)\le F(R)/2.
$$
The resulting convergence rate is still too slow for a numerical estimate. Two changes give the smaller constant. Four asymmetric arcs suffice for steering if one corrects the direction at each step. In a prescribed direction, all tests across exposed edges on the outer contour use disjoint boxes.

## 1. Four arcs

Take $D=2^{26}R$, $\eta=2^{-18}$ and $\kappa=\eta^4/2=2^{-73}$. Suppose $F(R)\le 2\pi(R)$ and $\pi(D)>(1-\kappa)\pi(R)$. Cover the boundary of the square $Q_D$ by the four rotations through multiples of $90$ degrees of
$$
 P=\{(D,t):-D/2\le t\le D\}\ \cup\ \{(t,D):D/2\le t\le D\}.
$$
All sets of lattice sites here use integer coordinates. Use all eight signed coordinate permutations of $P$ as possible types. A seed of type $U$ is a set $B\subseteq Q_R$ from which the probability of ever reaching $U$ within $Q_D$ is at least $1-\eta$.

At the first hit $\tau$ of radius $R$ from zero, the conditional expected failure probability of reaching radius $D$ from $\xi_\tau$ is less than $\kappa$. If $\xi_\tau$ is of none of the four covering types, its failure probability is at least $\eta^4$ by positive association of the four failure events. Thus at least one covering type occurs with probability at least $\pi(R)/8$, counting only finite hits. By symmetry this holds for every type in the eight-element orbit, even those outside the cover.

## 2. From one arc to the next

For every input type $U$ and prescribed output type $W$, from any seed of type $U$ the probability of seeing a seed of type $W$ at a center $z$ satisfying
$$
 \operatorname{dist}_\infty(z,U)\le D/100
 \tag{1}
$$
is at least $1-2\eta$. All paths can be confined to $Q_{2D}$ and the first such appearance is used as a stopping time.

Here [the band proof in Section 2](polynomial.md) applies with the distance to $U$ replacing the distance to a single point. Use its chronological approach process in $Q_D$, and the first contacts with the integer distance levels above zero in decreasing order. Every path to $U$ visits all levels up to $\lfloor D/100\rfloor$ since the initial distance is at least $D-R$ and the distance is $1$-Lipschitz. Each singleton test starts at its actual contact site and uses the future inside its radius-$R$ square. A successful test produces a $W$ seed centered there. Such a test has probability at least $\pi(R)/8$.

Use $N=18\cdot7168$ bands of $R$ levels each, with outer levels $\lfloor D/100\rfloor-4jR$ for $0\le j<N$. Indeed $\lfloor D/100\rfloor\ge4NR$. Enlarging each band by $R$ levels at both ends gives pairwise disjoint deterministic sets containing all possible test squares of the respective bands. The same disjointness holds within one band for two tests at levels separated by $s>0$ if both radii are reduced to $\lfloor s/3\rfloor$. These are precisely the disjointness conditions for the future exposures in the band proof.

In each band, conditional on past exposures, either the probability of making all contacts is less than $1/2$ or the count $X$ of successful tests has
$$
 \mathbb E X\ge R\pi(R)/16,\qquad
 \mathbb E X^2\le 28R^2\pi(R)^2 .
$$
The probability of all contacts and no success in a band is at most $1-1/7168$ in either case. All bands together cost at most $\exp(-18)\le\eta$, in addition to the probability at most $\eta$ of missing $U$. The extra future exposures are used only for this probability bound. The first appearance of any admissible output seed is measured using the ordinary chronological filtration.

## 3. Steering despite a one-step delay

Measure space in units of $D$. For every vector $q$ choose a signed coordinate permutation putting it in the form $(a,b)$ with $a\ge b\ge0$. Choose the type obtained by transforming $P$ back to the original coordinates. Then for *every* allowed displacement $u$ in (1) for this type,
$$
 \|u\|_2\le3/2,\qquad q\cdot u\ge\|q\|_2/3.
$$
Indeed in the transformed coordinates $q\cdot u\ge a/2-(a+b)/100\ge0.48a$ and $\|q\|_2\le\sqrt2\,a$. Norms below are Euclidean unless indicated otherwise.

Use the nonnegative quadrant as coarse lattice, with centers $64(i,j)$ in the rescaled units and windows of radius $18$. A vertex is reached as soon as the unrestricted process contains any seed centered in that window. To reach an east neighbor set eight successive waypoints at offsets $(8l,0)$ from the vertex center, $1\le l\le8$. For a north neighbor use $(0,8l)$. The aim at each waypoint is to arrive within radius $18$ of it.

When the current seed is outside the required radius of the next waypoint, take one step of Section 2. Its incoming type is already determined. The *output* type requested for the next step is chosen using the current vector to the waypoint, before the displacement of this step is known. Stop the stage on first success in reaching the required radius. Skip a stage already within that radius. For the first displacement of each stage use only the bound $3/2$, so its initial distance at most $26$ increases to at most $27.5$.

For each later step of that stage let $q$ be the current vector to the waypoint, $L=\|q\|_2>18$, and $q'$ the vector when the incoming type was chosen. Then $\|q-q'\|_2\le3/2$. On success of this step its displacement $u$ satisfies
$$
 q\cdot u\ge (L-3/2)/3-9/4=L/3-11/4,\qquad
 \|q-u\|_2^2\le L^2-2L/3+31/4\le(L-1/10)^2.
$$
Thus a stage takes at most $96$ successful steps including the first. All seed centers lie within $27.5$ of their current waypoint. The paths used in each stage stay within maximum-norm distance $30$ of that waypoint, since each local test is confined to a square of radius $2$ about the starting center.

It follows by stopping and restarting that a given outgoing edge succeeds from the first observed seed with probability at least $1-1536\eta$. For an east edge use only the box with offsets
$$
 [-30,94]\times[-30,30]
 \tag{2}
$$
from the coarse center in rescaled units, and transpose this box for a north edge. The success event can be taken to be reaching the required window by any paths in this box. Use a deterministic finite time horizon from first reach and then decrease the rate slightly to $c'<c$, keeping the seed definitions fixed. As in Section 3 of the critical extinction proof there are only finitely many inputs and finite-time probabilities are continuous. These two operations can each lose at most $\eta$, giving failure probability at most
$$
 q_0=1538\eta<25/4096.
$$

## 4. Directional contours

At rate $c'$ start from any seed furnished in Section 1. Mark a reached vertex bad in a specified direction if its test in that direction from the first observed seed fails. A prescribed list of edges with disjoint test boxes has probability at most $q_0^l$ that all $l$ tails are reached and bad in the specified directions. This is the chronological exposure argument of [Section 4](polynomial.md). The reaching paths need not be confined to any test boxes.

On extinction take the directed boundary of the finite reached set, using counterclockwise boundaries of unit squares centered at reached vertices and cancelling shared edges. Split the boundary into simple directed cycles. The total winding about zero is one. Choose a positive winding cycle of length $m$. Each edge has a reached square on its left and an unreached one on its right. Exactly $m/2$ of its edges have right normal east or north. Choose the more numerous of these two directions, breaking a tie deterministically, and use all such edges. At least $m/4$ distinct vertices are reached and bad in that direction.

Their test boxes are pairwise disjoint. For east edges, different rows have transverse separation at least $64>60$. Within one row the tails cannot be consecutive since the immediate east neighbor of a tail is unreached. Their longitudinal separation is therefore at least $128>124$. The same reasoning applies to north edges. For a fixed hypothetical cycle which would force adjacent tails in the chosen direction the event is impossible, so the probability bound $q_0^{m/4}$ still holds.

A positive winding cycle crosses the positive horizontal ray upwards at some $x=k+1/2$, $k\ge0$. The horizontal span is at most $m/2$ and the minimum coordinate is negative, so at most $m/2$ initial edges are possible. From each, there are at most $3^{m-2}$ continuations, since immediate reversal is forbidden and the last edge is determined by closure. Only even $m$ occur. With $x=9\sqrt{q_0}<45/64$, the extinction probability is at most
$$
 \sum_{\substack{m\ge4\\m\ {\rm even}}}\frac m2\,3^{m-2}q_0^{m/4}
 \le\frac{x}{9(1-x)^2}
 \le \frac{2880}{3249}<1 .
$$
This gives survival at $c'<c$, an impossibility by additivity.

## 5. The constant

Consequently $F(R)\le2\pi(R)$ implies $\pi(D)\le(1-\kappa)\pi(R)$. If $F(R)>2\pi(R)$ we still have $\pi(D)\le(1-\kappa)F(R)$. Thus
$$
 F(2^{27}R)^2\le \tfrac12(1+(1-\kappa)^2) F(R)^2,\qquad
 F(2^{27}R)\le (1-\kappa/4)F(R).
$$
Iterating $4/\kappa=2^{75}$ times gives the stated result.

The [rational check](quarters.py) verifies the geometric margins, contour bound and contraction constants without constructing the very large radii.
