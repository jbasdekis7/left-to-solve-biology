# Combined entry and indirect coefficients

This note treats flags equal to 30. Use the notation of the
[large-family replay](README.md) and its [boundary slack proof](INDIRECT.md).
The estimates apply to any explicit pair override with hit groups $I,J$
and $|I|=1$. Write $X=W\sqcup I\sqcup J$, let $V$ be the available set,
$n=|V|$, and write $v=d_V$ for the number of edges out of $W$ with source
in $V$. Here $d$ is the boundary size of $W$ and $m$ counts **all** its
edges into the complement of $X$. Keep the geometric potentials with
$\theta=1/(4+\lambda(d+10))$, and set $e=u(0)$, $b=g(0)$. As in the
[geometric calculation](../verification/TAIL.md), correct $\beta,C$ for
joint vacancies only for two singleton groups.

## Direct entries

If the pair mode includes direct arrows, select every eligible
$z\to x$ with $z\notin X$, $x$ in a target group $A$, for which
$W\cup Y\cup\{z\}$ is in the family, with $Y$ the other group. If
both groups are singletons, either can be the target. If $|J|=2$, only
$J$ is eligible. Otherwise no direct arrows are selected. This applies on
every layer, and $t$, the number of selected arrows, is at most eight.

Write $H_z$ for the target event with the additional vacancy at $z$,
using the same letter for its normalized probability. For each arrow the
relaxed predecessor has $W$ vacant with $Y$ and $z$ hit. Its mass is
$$
 Z_z=f(W\cup Y)+f(W\cup\{z\})-f(W)-f(W\cup Y\cup\{z\}).
$$
Write $Z$ for the sum of these terms. The true predecessor must have
the entire target group $A$ vacant. Its mass is $Z_z-(H-H_z)$. Even
when sources coincide, the selected clocks are distinct. Therefore the
entry flux is $B=\lambda\sum(Z_z-H+H_z)$.

For an event requiring $r$ disjoint groups hit and a disjoint set $S$
vacant, adding one vacancy at $y$ outside both requirements preserves at
least the fraction $1/[r+1+\lambda d(S\cup\{y\})]$ of its stationary mass.
Indeed recovery enters from the difference, and the exit rate is bounded
by $r+\lambda d(S\cup\{y\})$. This applies to the true predecessor with
$r=2$ and $S=W\cup A$. For each exterior incidence of $W$ ending at
$y\ne z$, one has $d(S\cup\{y\})\le d+2+4|A|$, since $y$ is adjacent
to $W$. At most four incidences end at $z$. By convexity the value on
entry is at least $e+D\Delta u(0)$, where $D$ counts vacant exterior
incidences. Thus
$$
 e'=e+\frac{(m-4)_+\Delta u(0)}{3+\lambda(d+2+4|A|)},\qquad
 \beta H\ge CR+e' B.
$$
Use $|A|=1$ for singleton pairs and $2$ otherwise. When no direct
arrows are present, $e'$ is immaterial. First increments are zero for
$m=0$.

## Unavailable sites and inactive sources

The test on unavailable sites from the [boundary slack proof](INDIRECT.md)
preserves the indirect flux at weight $b$. For activations from the
target at aggregate flux $B_*$, a true predecessor requires $W$ vacant
and at most three hit groups. Its occupied source either forces its
own hit group or is an additional singleton. At most four exterior
incidences can end at that source. The same additional-vacancy estimate
gives the new entry weight
$$
 b_B=b+\frac{(m-4)_+\Delta g(0)}{4+\lambda(d+2)},\qquad
 T=1-\lambda(1-2\theta)b,\qquad
 R_*\ge (b_B/T) B_* + (b/T)\lambda U .
$$
The normalized quantity $U$ is the sum over the selected indirect
arrows as in the large replay. No indirect entries into a two-site group
are used. With two singleton hits, direct plus indirect counts total
at most eight. For a two-site target there are at most eight direct
and four indirect arrows.

Define
$$
 a_0=\frac1{3+\lambda(d+2)},\quad a_1=\frac1{4+\lambda(d+6)},\quad
 b_0=\frac1{3+\lambda(d+4)},\quad b_1=\frac1{4+\lambda(d+8)}.
$$
Imposing an exterior vacancy $z$ on the target and on each one-site
occupation event gives $H_z\ge b_0(H+b_1R)$, or
$H_z\ge a_0(H+a_1R)$ when $z$ is adjacent to $W$.
For the first inequality, remove the occupied site $w$ from the
vacancy region of the one-site event, which increases the boundary by
at most four. Then add $z$ at cost at most four and apply the
additional-vacancy estimate with three hit groups. For the second
inequality add $z$ first at cost at most two, then remove $w$.
In either case retain the entries by recovery of $w$ in the target
comparison in addition to recovery of $z$.

There are at least $j=(v-d+m)_+$ exterior incidences at available
sites. Subtract their inactive sources in the bound for the exit flux
from the target to available sites. Balance on the target, retaining
$R+B$ on entry and using two as an upper bound for the recovery exit
rate, now yields
$$
 a=2+\lambda v-\lambda j a_0,\quad \chi=\lambda j a_0a_1,\qquad
 B_*\ge(1+\chi)R+B-aH.
$$
Using the estimate for the inactive direct sources in the formula for $B$
gives
$$
 \tau=\lambda t(1-b_0),\quad \varepsilon=\lambda t b_0 b_1,\qquad
 B\ge\lambda Z-\tau H+\varepsilon R.
$$

## Elimination and integer arithmetic

Put $K=\beta/C$, $F=e'/C$, and use $g_*=b_B/T$ when $K>a$ and
$g_*(1+\chi+\varepsilon)<1$, zero otherwise. The zero choice discards
the nonnegative $B_*$ on the right side of the unavailable-site estimate.
The checker verifies $3b_B\le T$ and the inequality
$(b_B/T)(1+\lambda d a_0a_1+8\lambda b_0b_1)<1$.
As $R=G-nH+R_*$, substitution of the direct estimate above gives
$$
 (1+F\varepsilon)R\le (K+F\tau)H-F\lambda Z,
$$
$$
 PR\ge G+(b/T)\lambda U+g_*\lambda Z-[n+g_*(a+\tau)]H,\qquad
 P=1-g_*(1+\chi+\varepsilon)>0.
$$
With $s=P/(1+F\varepsilon)$ we obtain
$$
 H\ge \frac{G+\lambda(g_*+sF)Z+(b/T)\lambda U}
 {n+g_*(a+\tau)+s(K+F\tau)}.
$$
All three numerator terms are nonnegative event masses. Each of their
coefficients can therefore be rounded down independently.

The small tests substitute into this expression directly. For the full
family multiply through by $1+F\varepsilon$ and expand the denominator
$$
 (1+F\varepsilon)(n+g_*(a+\tau))+P(K+F\tau).
$$
The quadratic terms in $t$ cancel. Both the constant and linear
coefficients are affine in $n,v,j$. Clearing all denominators once
per system and per branch gives the integer table. To select the branch,
$K>a$ is equivalent to
$v-a_0(v-d+m)_+<(K-2)/\lambda$. The left side is increasing and
piecewise affine with break at $d-m$. Rounding the inverse threshold
up and comparing strictly gives the same choice even at equality.
