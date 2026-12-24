# Vacancy information after one change of state

For flags 126 we use [the backward comparison](../expanded/FLOW.md) on new events inside two other inequalities. The first is the one-occupation inequality for sites with no available deletion. The second is the cost of imposing an extra vacancy. Both are used in the [entry calculation](../expanded/ENTRY.md). The numerical input to [the rational implementation](memory.py) is the rate alone.

Let $\lambda\in(0,1/2]$. Use an event $E$ specifying all sites in $W$ vacant and both disjoint groups $I,J$ hit. The first is a singleton and the second has size at most three. Keep $H,R,B,B_*,R_*,U,V$ from the entry calculation. In particular $B_*$ is the flux from $E$ by activation into $W\setminus V$, and $U$ is the sum of the *relaxed* indirect source masses. Let $d$ count the boundary edges of $W$, and let $m$ of these end in free sites, outside $W\cup I\cup J$. We select all these $m$ edges. We apply the new calculation only for even $4\le d\le44$ and $0\le d-m\le5$.

Write $h=0$ for two singletons and $h=2$ otherwise. Start with $u=d-m$ if $h=0$ and $u=0$ otherwise. Define
$$
 C(r,d',m',u',n)=d'-L(n,r,h,d',m',d'-m'-u',u')
$$
where $L$ is the [proved conditional mean lower bound](../expanded/FLOW.md) on the number of selected vacant incidences, expressed as a rational number with denominator $2^{20}$. In particular, on any corresponding event, $\lambda C$ bounds the conditional mean rate of activation into its vacant region from above. We allow an overestimate of the boundary size and a lower bound for the contacts to singleton groups exactly as in that proof. No estimate is needed on a null event. Set $N=6$ for $h=0$ and $N=4$ otherwise.

## 1. Recoveries at sites without a deletion

Set $U_0$ equal to the sites in $W\setminus V$ with at least one neighbor outside $W$. Let $S$ be the occupied subset of $W$ and $j=|S|$. Choose $\eta$ by starting at zero and iterating
$$
 x\longmapsto 1/[4+\lambda(1-x)(d+6)]
$$
three times. The code checks $0<\eta\le1/4$, $1/\eta\ge4+\lambda(1-\eta)(d+6)$ and $1/\eta\ge1+4\lambda(1-\eta)$.

Test with the nonnegative function equal to $\eta^{j-1}$ when $I,J$ are hit and $S\cap U_0\ne\varnothing$, and zero elsewhere. On its support with $j\ge2$ the generator divided by this value is at least
$$
 (j-1)/\eta-(j+2)-\lambda(1-\eta)(d+4j-2).
$$
Indeed at least $j-1$ recoveries in $S$ preserve support. At most two recoveries destroy a required hit. The boundary of $W\setminus S$ has size at most $d+4j-2$ because some removed site had a neighbor outside $W$. Any activation there multiplies the value by $\eta$. The displayed expression is nonnegative at $j=2$ and nondecreasing thereafter.

On a one-site event $J_w$ with $w\in U_0$, let $t$ count neighbors of $w$ outside $W$ and $v$ the selected edges there. Requiring $w$ occupied gives a third hit group. The remaining vacant boundary has size $D'=d+4-2t$, with $m-v$ retained edges and at least $u'=(u-t+v)_++4-t$ contacts to singletons. Consequently the integrated loss per unit mass of $J_w$ is at most
$$
 3+\lambda(1-\eta) C(3,D',m-v,u',N-1).
$$
The factor $1-\eta$ applies because a further occupation preserves the support.

Off support every transition contributes nonnegatively. Retain the entries from $E$, all hitting $U_0$, and the selected indirect entries $w\to x$. As in [the boundary calculation](../expanded/INDIRECT.md), their combined contribution is
$$
 B_*+\lambda U-\lambda\sum_{w\in U_0}s_w\,\nu(J_w)
$$
where $s_w$ is the number of selected indirect arrows at $w$. This is at most the number of singleton targets, the $t-v$ hit contacts there and the total $d-m$ hit contacts. With $s=\min(2-1_{\{h=2\}},t-v,d-m)$ take $b$ to be the reciprocal of the maximum of
$$
 3+\lambda\{s+(1-\eta) C(3,D',m-v,u',N-1)\}
$$
over $1\le t\le4$, $0\le v\le\min(m,t)$ with $D'\ge m-v+u'$. The enumeration includes every possible $w$. Since $R_*\ge\sum_{w\in U_0}\nu(J_w)$, integration of the generator proves
$$
 R_*\ge b(B_*+\lambda U). \tag{1}
$$
This also holds when the list is empty because then both retained entrance fluxes vanish. We use (1) when $b$ rounded down is at least the old coefficient of $B_*$, which in turn is at least the old coefficient of $\lambda U$.

## 2. Additional vacancies

Let $z$ be any free site with $t$ neighbors in $W$. Require it vacant and write $H_z$ for the resulting mass. This adds $4-2t$ to the boundary, drops exactly $t$ selected incidences and preserves the lower bound $u$. Put $D'=d+4-2t$ as before. The exit rate on the new event, averaged conditionally, is at most $2+\lambda C(2,D',m-t,u,N-1)$. Recovery at $z$ enters from mass $H-H_z$. Also retain the recoveries at old sites $w\in W$.

To bound these entries, consider a one-site event $J_w$ for any $w\in W$, with $z$ additionally vacant. Its vacant set has boundary at most $D'+4$. At least $(m-t-4)_+$ selected edges remain. Apply the same comparison with three required groups, ignoring any lower bound on singleton contacts. Recovery of $z$ enters from the portion of $J_w$ with $z$ occupied. Thus the mass of the vacant portion is at least the mass of $J_w$ times
$$
 b_1(t)=\frac1{4+\lambda C(3,D'+4,(m-t-4)_+,0,\min(3,N-1))}.
$$
Substituting this into the first comparison yields
$$
 H_z\ge b_0(t)[H+b_1(t)R],\qquad
 b_0(t)=\frac1{3+\lambda C(2,D',m-t,u,N-1)}. \tag{2}
$$
For a general free site take the minima of the two factors separately over $0\le t\le\min(4,m)$. For a selected endpoint take these minima over $1\le t\le\min(4,m)$. If $m=0$ the latter comparison has multiplier zero. The original elementary bounds hold for each factor separately, so we can take the larger of the old and new bounds on each.

## 3. Application

In [the two linear inequalities](../expanded/ENTRY.md) use the factors in (2) for the inactive sources of the direct arrows, and the factors for selected endpoints when subtracting inactive available incidences. This gives the same linear forms $a,\chi,\tau,\varepsilon$ with the improved factors. Use (1) for both coefficients of the unavailable-site comparison when it qualifies. Use the same pair $(K,F)$ as for flags 62, with the same dominance check. All new lower bounds on positive factors are rounded down to multiples of $10^{-9}$ before the comparisons. The coefficient table is then obtained by the same elimination, checking positivity before division.

This proof uses only generator integrals bounded above by zero, including for the signed tests from [the backward proof](../expanded/FLOW.md). The new tests outside that proof are indicators and the nonnegative function in Section 1. They vanish at the empty configuration. Starting from a singleton or from full occupancy satisfies the initial sign conditions of the [susceptibility calculation](../../README.md#finite-susceptibility-at-the-base-rate). An extra free site is either adjacent to $W$ or is a direct source adjacent to a hit. It therefore costs one spatial step. We decrease the recursive depth by at least one and keep the same seven-layer allowance. The numerical checks use no spatial truncation of the process.
