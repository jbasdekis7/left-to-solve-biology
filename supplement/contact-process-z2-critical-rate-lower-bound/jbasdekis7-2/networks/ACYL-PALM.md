# Finite intersections at all rates on acylindrically hyperbolic groups

Use the group hypotheses, notation and estimates of [the acylindrical proof](ACYLINDRICAL.md), abbreviated A. The two independent normalized eigenmeasures conditioned on containing the identity have almost surely finite intersection. Consequently the full [derivative formulas](EIGEN.md) §5 hold at every positive rate, including
$$
 -\partial_{\rm recovery}r=
 \frac{\Pr(A_1\cap A_2=\{1\})}
      {\mathbb E[1/|A_1\cap A_2|]} .
$$
We prove this by controlling the directions of all but a bounded number of points of a sampled configuration. The argument allows nonproper actions.

Assume $r>0$, since otherwise [the growth proof](EIGEN.md) applies by A (1) or the negative growth rate. For either choice of process (forward or reverse), put
$$
 p_t(y)=e^{-rt}P_t(1,y),\qquad
 \omega_t=e^{-rt}\sum_x\mathcal L^{\{x\}}(\xi_t)
$$
off the empty set. Let $\omega_\infty$ be the corresponding eigenmeasure with singleton mass one. All $\omega_s$, $0\le s\le\infty$, have singleton masses bounded by $C$ by A §3. They are approximable by measures on finite configurations. Evolving $\omega_s$ for time $t$ and multiplying by $e^{-rt}$ gives $\omega_{s+t}$, with $\infty+t=\infty$. All constants below may depend on the rates.

## 1. Connections and directions

The functions $p_t$ satisfy the three bounds
$$
 \sum_y p_t(y)\le C,\qquad \sup_y p_t(y)\le e^{-rt},\qquad
 \sum_{\|y\|>C_0t}p_t(y)\le C e^{-t}
$$
for a sufficiently large $C_0$. Use ordered walks for the last one. Thus the proof of A (10), using $p_{t+s}\le p_t*p_s$, applies to these normalized functions.
Moreover for every $L<\infty$,
$$
 \sum_{|y|\le L}p_t(y)\longrightarrow0 . \tag{1}
$$
Indeed put $q_\sigma(y)=\mathbb E[e^{-\sigma T_y};T_y<\infty]$ for the first hit $T_y$ from $1$. These quantities are supermultiplicative by restarting at first hits. They are summable for $\sigma>r$ by counting occupied-source arrows and integrating the discounted mean population. The concatenation argument A §4 therefore applies to $q_r$ by sending $\sigma\downarrow r$. Take the three lengths there greater than $L+2H$ so a geodesic of length at most $L$ cannot see any translated mark at tolerance $H$. Then $q_r$ is summable on $\{|y|\le L\}$ and dominates $p_t$ there. This proves (1).

Write $C(u,D)=\{x:(x|u)_o>D\}$ for a direction. Two estimates for propagation in fixed time will be useful. Choose
$$
 J_0=R(2d+1)+20d
$$
using the acylindricity constants of A §1. In time $t$ the expected number of descendants in $C(u,D+J_0)$ from **all** starting sites outside $C(u,D)$ is bounded by $C_t$, independently of $u\in\Lambda,D\ge0$. Indeed if the smaller set is nonempty, every geodesic between these two parts passes within $2d$ of the two points at depths $D+5d$ and $D+J_0-5d$ on $[o,\bar u]$, by A §1. The count and ordered-walk estimate A (6) apply with fixed time $t$, giving a finite bound.

Likewise for $|y|>B+D+J_0$ the expected number of descendants **outside** $C(y,D)$ from all starts outside $y C(y^{-1},B)$ is bounded by $C_t$. Use two points of $[o,\bar y]$ between depths $D+5d$ and $|y|-B-5d$, as in A §3.

## 2. Few sites in a prescribed deep direction

Given $\epsilon>0$ there are $B,N$ such that uniformly in $u$ and for all sufficiently large $s$, including $s=\infty$,
$$
 \omega_s\{S:1\in S,\ |S\cap C(u,B)|>N\}\le\epsilon . \tag{2}
$$
Cardinalities refer to group elements, irrespective of repetitions in their orbit points.

Take a large time $t$ and set $Y=\{y:\|y\|\le C_0 t\}$. We choose an initial depth $B_0$ and estimate the number of $y\in Y$ for which a random rooted configuration $S$ has many points in $y^{-1} C(u,B_0)$. We will take $B=B_0+J_0$.

Put $r_1=l C_0t+20d$, $r_2=r_1+R(3d+1)$ and $D=l C_0t+r_2+20d$. Choose $r_3=r_2+10d$ and $r_4=r_3+R(2D+22d)+1$. Set $B_0=r_4+20d$. Assume $|u|>B_0$ since otherwise the assertion is trivial. On $[o,\bar u]$ take points $w_i$ at respective depths $r_i$. For each $y\in Y$, any point $x\in y^{-1}C(u,B_0)$ has a geodesic from $o$ to $\bar x$ within $2d$ of all four $y^{-1}w_i$, by A §1 first at $o$ in the untranslated geometry and then moving the start to $\bar y$.

Apply the finite-set lemma A §2 with the list of marks
$$
 (y^{-1}w_3,y^{-1}w_4),\qquad y\in Y,
$$
at tolerance $2d$ and depth $D$, taking a small exceptional fraction $\delta$. The exceptional count $N_0$ can be chosen independently of $u$, since the proof uses only the list size and an upper bound on endpoint distances from $o$, besides the displayed separation requirement.

At a good root translated to $1$, if $|S\cap y^{-1} C(u,B_0)|>N_0$ then some such $x\in S$ belongs to one of the two product neighborhoods of depth $D$ supplied by the lemma. For a neighborhood with reference $v$, the geodesic $[o,\bar v]$ must therefore come within $3d$ of both $y^{-1}w_1$ and $y^{-1}w_2$ in its first $D$ units. This follows from A §1 since their distances from $o$ are at most $lC_0t+r_2$. The translated segment count there applied to $w_1,w_2$ bounds the number of such $y$ by $C(1+t)$, independent of $u,t,\delta$. Thus
$$
 \#\{y\in Y: |S\cap y^{-1} C(u,B_0)|>N_0\}\le C(1+t) . \tag{3}
$$
Failure of (3) has a finite witness. By mass transport as in A §3, on restriction to $1\in S$ the mass of failure under any $\omega_{s'}$ is at most $C\delta$.

Now evolve $\omega_{s'}$ for time $t$ and multiply by $e^{-rt}$, reaching $\omega_s$ with $s=s'+t$. Bound occupation of $1$ by summing over possible ancestors $y$. Ancestors outside $Y$ cost $O(e^{-t})$ using the reversed process. For $y\in Y$, if the initial set has more than $N_0$ elements in $C(u,B_0)$, the cost is bounded by
$$
 \sum_{y\in Y} p_t(y^{-1})
  \omega_{s'}\{S:1\in S,\ |S\cap y^{-1}C(u,B_0)|>N_0\}
 \le C(1+t)e^{-rt}+C\delta .
$$
Here the configuration was translated by $y^{-1}$ separately in each term so (3) applies to the same integration variable.

Otherwise Section 1 and branching domination bound the expected number in $C(u,B)$ after time $t$ by $C_t(1+N_0)$ from every allowed initial configuration. Dropping the connection condition but retaining the initial occupation at $y$, Markov's inequality costs at most $C|Y| C_t(1+N_0)/N$ in total. Take $t$ large, $\delta$ small and then $N$ large. This gives (2).

## 3. All but boundedly many points in one direction

For any $D>0$ and $\epsilon>0$, choose $t$ arbitrarily large subject to a lower bound depending on these two numbers. Take $Y$ as before. There is $M<\infty$ such that for every $Y'\subseteq Y$ and all sufficiently large $s$, including $\infty$,
$$
 \omega_s\{S:1\in S,\ |S\setminus C(y,D)|>M
                      \text{ for all }y\in Y'\}
 \le\epsilon+C\sum_{y\in Y\setminus Y'}p_t(y^{-1}). \tag{4}
$$

Indeed first choose $B,N$ by (2) with error $\delta$ sufficiently small compared with $\epsilon$. Evolve for time $t$ as before. Ancestors outside $Y$ and those with $|y|\le B+D+J_0$ cost arbitrarily little by the word tails and (1), applied in reverse. Those in $Y\setminus Y'$ give the displayed sum. For the remaining $y$ the cost of initial sets with more than $N$ elements in $y C(y^{-1},B)$ is at most $C\delta$ by translating and using (2), then summing the ancestor weights. From every other allowed input the expected number outside $C(y,D)$ after time $t$ is at most $C_t(1+N)$ by the second estimate in Section 1. Markov's inequality as in Section 2 costs at most $C|Y| C_t(1+N)/M$. Take $M$ sufficiently large for (4).

For the fixed eigenmeasure $\omega_\infty$ we deduce
$$
 \lim_{D\to\infty}\lim_{R\to\infty}
 \sup_{u\in\Lambda}\omega_\infty\{S:1\in S,\quad
    S\cap C(u,D)\setminus B_R(1)\ne\varnothing\}=0 ,\tag{5}
$$
where $B_R(1)$ is a word ball. Indeed take $Y'$ in (4) to consist of those $y$ with $(y|u)_o\le D-d$. The other $y$ cost arbitrarily little by A (10) for the normalized reversed process when $D$ and then $t$ are sufficiently large. For $y\in Y'$ the directions $C(u,D)$ and $C(y,D)$ are disjoint. Outside the event in (4), a hit of $C(u,D)$ beyond the word ball therefore requires for some $y\in Y$ that
$$
 |S\setminus C(y,D)|\le M,\qquad
 (S\setminus C(y,D))\setminus B_R(1)\ne\varnothing .
$$
The mass of this event on $1\in S$ tends to zero by dominated convergence and the fixed finite list $Y$, uniformly in $u$. This proves (5). The same argument for any one point $u$ outside $B_R(1)$ bounds its mass of co-occurrence with $1$, since $(u|y)_o\le D-d$ excludes $u\in C(y,D)$ even when $|u|$ is small. Thus
$$
 \sup_{u\notin B_R(1)}\omega_\infty\{S:1,u\in S\}\longrightarrow0 . \tag{6}
$$
Both bounds remain true with $1\in S$ replaced by $w\in S$ for fixed $w$. Translating costs at most $|w|$ in product depth by change of basepoint and $\|w\|$ in word radius.

## 4. Intersections

Take $\nu$ the fixed eigenmeasure of the reversed process, and $\omega_s$ for the forward process. For every fixed $w$,
$$
 \lim_{R\to\infty}\limsup_{s\to\infty}
 (\omega_s\otimes\nu)\{1\in F,\ w\in S,\quad
       (F\cap S)\setminus B_R(1)\ne\varnothing\}=0,
$$
also with $s=\infty$ throughout. To see this choose $D$ large in (5) for $\nu$ on $w\in S$, then apply (4) with $Y'=Y$ to the first configuration $F$. Apart from arbitrarily small mass, $F$ is in one such direction except for at most $M$ elements. Choose any one witnessing $y$ by a fixed order of $Y$. The cost of the direction under the independent second measure is uniformly small by (5) for large $R$. The exceptions beyond the ball cost at most $M$ times the vanishing supremum in (6). This proves the limit.

In particular with $s=\infty$ the intersection is almost surely finite on the stated restriction. For $s\to\infty$ the estimate allows the bounded tests of [the derivative formula proof](EIGEN.md) §5 to be truncated to a finite ball and passed through vague convergence. Taking $w=1$ and each fixed generator in turn gives both derivative formulas there. Each eigenmeasure is supported on infinite configurations by the final transport in that same section.
