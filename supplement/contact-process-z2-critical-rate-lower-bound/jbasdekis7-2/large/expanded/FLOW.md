# Bounding entry rates by tracing vacancies backwards

For a pattern requiring vacancies in $W$ and at least one occupied site in each of two disjoint hit groups, let $H$ be its stationary probability. Write $R$ for its total entry rate by recovery and $B$ for any selection of its entry rates by arrows. Include each clock rate in these fluxes. The result of this calculation is
$$
 R+F B\ \le\ K H. \tag{1}
$$
After division by $K$ the two coefficients are lower bounds on the contributions of recoveries and arrows to $H$. They enter the [elimination of the unobserved probabilities](ENTRY.md) directly. Shared edges, adjacent sites, and changes in the local distribution at an entry all affect this calculation.

This note proves the additional comparison used by flags 62. The proof uses no approximation by an independent gas or by an independent family of branching particles. A contact with a free endpoint that is already vacant cannot activate a site in $W$. The procedure keeps track of this dependence on the states just before an entry. [The exact implementation](flow.py) uses no numerical solver.

## Cylinder data

For the recursion, allow any finite number of required hit groups and let $X$ be their union with $W$. Write $E$ for this event. Select $m$ distinct edges from $W$ to sites outside $X$, counting distinct edges even if their endpoints coincide. The count $D$ includes one unit for every selected edge with vacant free endpoint. Throughout the recursion the stored bound $r$ is at least two. The actual number of hit groups remains positive. If the sole hit group is vacated, its arrow source is outside the old pattern and becomes a new singleton. Use the following parameters. A star denotes an actual value.

* $r$ is an upper bound for the number $r_*$ of groups.
* $h\ge\sum_i(|G_i|-1)$.
* $d$ bounds the number $d_*$ of edges leaving $W$.
* $u$ is a lower bound on the number $u_*$ of edges from $W$ to singleton groups.
* $g$ bounds $g_*=d_*-m-u_*$. It can always be reduced to $\min(g,d-m-u)$.

With $n_*$ the number of nonsingleton groups, set
$$
 A_*=r_*+\lambda d_*,\quad C_*=n_*+\lambda g_*,
 \qquad A=r+\lambda d,\quad C=\min(h,r)+\lambda g.
$$
The exit rate $e$ on $E$ lies between $A_*-\lambda D-C_*$ and $A_*-\lambda D$. The uncertainty is the possible redundancy in a hit group and the unknown state at the end of each unresolved edge. In particular $A_*-C_*\ge\lambda m$. For a free site $z$ with $t$ neighbors in $W$,
$$
 P(z\text{ vacant}\mid E)\ge\frac{1}{r+1+\lambda(d+4-2t)}. \tag{2}
$$
Indeed the event imposing this additional vacancy has exit rate at most $r+\lambda(d+4-2t)$, and recovery of $z$ enters from the difference. Summing gives the elementary estimate $E[D\mid E]\ge m/[r+1+\lambda(d+2)]$ at every depth. Conditional statements are used only at positive mass. With zero mass the influx is zero by stationarity, or more generally by $\nu(L1_E)\le0$ for a nonnegative measure $\nu$.

At the root $r=2$, $d=d_*$, and all edges to the complement of $X$ are selected. For two singletons use $(h,u,g)=(0,d-m,0)$. For one singleton and a group of two or three sites use $(2,0,d-m)$. Only even $4\le d\le44$ and $0\le d-m\le5$ enter this additional table. Other cases retain the earlier proof.

## Passing to a predecessor

Each indexed entry is a recovery or an arrow whose clock has constant rate on its predecessor event. Thus conditioning on the corresponding predecessor cylinder gives the law required for that entry. No entry flips a selected free endpoint. We lower bound the mean of the **old** count $D$ given each predecessor, retaining $m'=m-v$ edges for recursion. Cap every proposed $g'$ by $d'-m'-u'$. A negative cap or $u'>4r'$ rules out the branch. The following lists may contain extra cases, which only weakens the estimate.

1. A recovery at $w\in W$ replaces the vacancy by a singleton hit. Let $t$ count edges at $w$ leaving $W$, and $v$ count selected edges there. Enumerate $0\le v\le\min(t,m)$ and $0\le t\le4$. Use
$$
 r'=r+1,\quad h'=h,\quad d'=d+4-2t,\quad
 u'=(u-t+v)_++4-t,\quad g'=g .
$$
At most $t-v$ old contacts to singleton hits are lost and $4-t$ new ones lead to $w$. The $v$ discarded endpoints remain free. Add $v/[r+2+\lambda(d'+4)]$ by (2), even when an endpoint is also counted among the retained edges.
2. An arrow from $y$ into $G_i$ requires $G_i$ vacant just before entry and requires $y$ occupied. Keep every other hit. If $y$ belongs to another group, its forced occupation replaces that group's hit requirement and frees the remaining sites. Use $r'=r$ in either case. Discard only the $v$ edges ending at $y$, since their vacancy indicators vanish. Enumerate $0\le v\le\min(3,m)$ because the arrow edge itself is outside $W$. At least $1+v$ edges now reach the singleton $y$ in addition to the retained old singleton contacts.
   * For a singleton target with $t$ neighbors in $W$ use $(u-4(r-1))_+\le t\le3$. Put $h'=h$, $d'=d+4-2t$, $u'=(u-t)_++1+v$ and $g'=g+3-t$. The last bound covers all new edges other than the arrow.
   * For a group of size $a\ge2$ we must have $u\le4(r-1)$. Enumerate $2\le a\le h+1$. Put $h'=h-a+1$, $d'=d+4a$, $u'=u+1+v$ and $g'=g+4a-1$. The contacts to the original group were unresolved, so omitting their removal in the upper bounds is safe.

Use the minimum bound in each class, denoted $b_R,b_B$, and use $m$ for a class with no possible predecessors. A recursive call with $m=0$ returns zero. A depth-zero call uses (2).

## The vacancy generator and a joint correction

For increasing discretely convex $f$ on $\{0,\ldots,m\}$ define
$$
 \mathcal Q f(j)=(m-j)[f(j+1)-f(j)]+3\lambda j[f(j-1)-f(j)].
$$
Ignore terms with zero coefficient. A free endpoint of multiplicity $\ell$ recovers at rate one. When vacant it becomes occupied at rate at most $3\lambda$, as at least one neighbor belongs to $W$. Both changes move $D$ by $\ell$ units. Convexity bounds each increment below by $\ell$ times its first one-step increment in that direction. The contribution on $E$ from free endpoints is therefore at least $\mathcal Q f(D)$.

There is a useful improvement. Write $\Delta=f(1)-f(0)$, zero if $m=0$. At a selected endpoint $z$ let $w_z,h_z$ count neighbors in $W$ and hit groups. With $H_z$ and $H_{zy}$ denoting the probabilities on imposing one or two additional vacancies, the gain in expected drift is at least
$$
 \lambda\Delta\sum_z\ell_z\left[(w_z-1)H_z+
                 \sum_{y\sim z,\ y\notin X}H_{zy}\right].
$$
Indeed each known vacant neighbor beyond the first removes an activation clock. For $s=0,1$ put
$$
 a_s=\frac1{r+1+s+\lambda(d+2+4s)},\quad
 b_s=\frac1{r+1+s+\lambda(d+4+4s)},\quad
 c_s=r+2+s+\lambda(d+4+4s),\qquad L_s=\frac{a_s+b_s}{c_s}.
$$
Adding $z$ increases the boundary by at most two and adding $y$ by at most four. Adding both costs at most four since they are adjacent. Turning one old vacancy into an occupied site costs at most four additional edges and one hit. Using (2) and both recovery entries in the two-vacancy balance gives $L_1$ as a joint-vacancy lower bound on each recovery predecessor. Keeping the entries from all such predecessors in the same balances for $E$ gives
$$
 H_z\ge a_0(H+a_1R),\quad H_y\ge b_0(H+b_1R),\qquad
 H_{zy}\ge (H_z+H_y+L_1R)/c_0.
$$
In particular $H_z\ge 2L$ and $H_{zy}\ge L$, with
$$
 L=L_0H+\eta R,\qquad
 \eta=\min\{a_0a_1/2,(a_0a_1+b_0b_1+L_1)/c_0\}.
$$
Here $a_0\ge2L_0$ by $a_0\ge b_0$ and $c_0\ge4$. The contribution at $z$ in units of $L$ before multiplication by $\lambda\Delta$ is at least
$$
 \ell_z(2(w_z-1)+4-w_z-h_z)
 \ \ge\ 3\ell_z-h_z+(\ell_z-1)(\ell_z-h_z)
 \ \ge\ 3\ell_z-h_z.
$$
Use $w_z\ge\ell_z$ and $h_z\le4-\ell_z$. There are at most $r+h$ marked sites with at least $u$ incident edges leading to $W$. The gain is therefore at least $\lambda\Delta T L$ with $T=(3m-4(r+h)+u)_+$.

## Certifying the recursive mean

Write $b=\min(b_R,b_B)$. For $\theta\ge0$ with $2\theta b<1$, use $f(j)=(j-b)+\theta(j-b)^2$. This is increasing, convex and has the sign of $j-b$. On each predecessor the mean of $f(D)$ is nonnegative, since $f(D)\ge D-b$. Flips inside $X$ that preserve $E$ cannot change $D$. Flips at selected free endpoints enter the vacancy generator. Stationarity for $1_E f(D)$ and the two exit bounds imply that the conditional expectation of the following expression with the **true** parameters is nonpositive.
$$
 \Psi_*(j)=\mathcal Q f(j)-(A_*-\lambda j)f(j)+
                  C_*\min(0,f(j))+\lambda\Delta T L_0 .
$$
The last summand comes from a bound in expectation on $E$. We discarded the further nonnegative term proportional to $R$.

Let $\Psi$ use $A,C$ instead. Check $x\ge b$, $s>A-C-\lambda m$ and $\Psi(j)\ge s(x-j)$ for all $j=0,\ldots,m$. With $\delta=A-A_*$, $\gamma=C-C_*$ and $v=(\delta-\gamma)_+$, we have $0\le v\le A-C-\lambda m$. For $j\ge b$ the difference $\Psi_*-\Psi=\delta f(j)$ is at least $v(j-b)$. For $j<b$ the difference is $(\delta-\gamma)f(j)$, again at least $v(j-b)$. Consequently
$$
 \Psi_*(j)\ge(s-v)(x-j)+v(x-b).
$$
Since $s-v>0$, this proves $E[D\mid E]\ge x$. All accepted lines are checked pointwise on the full integer range. Failure to find a line supplies just zero. Use the best of (2), the linear test and the curved test.

## The root

Solve $[2+\lambda(d-j)]f(j)-\mathcal Q f(j)=1$. The code checks every equation, positivity, monotonicity and discrete convexity over a common integer denominator. For a predecessor with mean at least $b$, the mean of $f(D)$ is at least $\widehat f(b)$, its linear interpolation at $b$. A line through two adjacent values supports all the integer points. All omitted entries contribute nonnegatively. The generator inequality on $E$ gives
$$
 H\ \ge\ \widehat f(b_R)R+\widehat f(b_B) B+
             \lambda\Delta T(L_0H+\eta R).
$$
Hence (1) follows with
$$
 K=\frac{1-\lambda\Delta T L_0}{\widehat f(b_R)+\lambda\Delta T\eta},
 \qquad F=\frac{\widehat f(b_B)}{\widehat f(b_R)+\lambda\Delta T\eta}.
$$
For $m=0$ use $K=2+\lambda d$ and $F=1$. Increase $K$ and decrease $F$ to multiples of $10^{-9}$. Use the new pair in the [entry formula](ENTRY.md) only if $1/K$ increases and $F/K$ does not decrease. The checkers still round the resulting coefficients down separately.

## Arithmetic, support and time integrals

In [flow.py](flow.py), $Q=2^{20}$, $q$ is the rate denominator, $p$ its numerator, and $B_0=Qb$. All recursive mean lower bounds are floored in units of $1/Q$. For $t=0,p$ and $J=(qA+2(q+3p))Q+2pB_0$ use $\theta=tQ/J$. The integer polynomial is $(Qj-B_0)(J+t(Qj-B_0))=JQ f(j)$. Multiply $\Psi$ by $qJQ$ and round the joint gain **down**. The line check guards its slope in these same units. The root uses exact fractions until the last rounding.

An activation predecessor can add one new site adjacent to the previous support, and a recovery never enlarges it. The selected endpoints lie one step outside the original $X$, and their neighboring vacancy tests require one further step. Generator tests add one step. Six levels for two singletons and four for a larger second group therefore fit within seven lattice steps of $X$. With span at most twelve and a one-site extension, the square $[-7,20]^2$ suffices after translation.

The [susceptibility argument](../../README.md) also works here. The only sign-changing tests added in the recursion are $1_E f(D)$ with the polynomial above. On a singleton starting state, either $E$ fails or the single occupied site is a hit and all free endpoints are vacant, giving $D=m\ge b$. From full occupancy either $E$ fails or $W$ is empty and $m=0$. Thus the initial value is nonnegative in both integrals. The integral of its generator is nonpositive, the same direction needed in the recursive proof.
