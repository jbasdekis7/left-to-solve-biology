# Geometric returns through larger occupied subsets

The `--tail` option extends the [coupled comparison](COUPLED.md). Write $S$ for the occupied sites of $W$ and $t=|S|$. Keep the notation $V$ for available relaxations and $U=W\setminus V$. The constants below are independent of the $\beta$ used in the joint vacancy estimate.

$$
q_t(j)=r+t+\lambda(d+4t-j),\quad
h=\frac{1}{r+2+\lambda(d+10)},\quad
P_a=r+1+\lambda(1-a)(d+4-j)-Q_{3+a}.
$$

The verifier solves the systems
$$
(q_0-Q_3)u-\lambda(d-j)v=1,\qquad
P_{2h}v=u-c,\qquad v(0)=0,\qquad P_h g=1.
$$
It checks $u\ge v\ge0$, $g\ge0$, $c>0$, all three vectors' first and second differences, and the bounds
$$
(q_2-Q_3)v\le v/h,\qquad (q_2-Q_3)g\le g/h,\qquad 2h(1+4\lambda)\le1.
$$
These checks are performed for every index with integers after clearing denominators.

## Generator estimates

Make both tests zero unless every required group is hit. Where all are hit, set
$$
F=\begin{cases}u(D),&t=0,\\(2h)^{t-1}v(D),&t\ge1,\end{cases}
\qquad
G=\begin{cases}h^{t-1}g(D),&S\cap U\ne\varnothing,\\0,&\text{otherwise}.\end{cases}
$$
On $E$ the bound for $F$ is the same as for the coupled test. It also keeps the optional joint vacancy gain. When $F$ vanishes for lack of a hit, its generator is nonnegative and retains direct arrows into $E$ with value at least $u(0)$. The generator of $G$ is nonnegative anywhere outside its support. In particular, activations in $U$ from $E$ contribute at least $g(0)$ each.

First take a supported state with $t=1$, occupied site $w$, and use $(f,a)=(v,2h)$ for $F$ or $(g,h)$ for $G$. Each new activation in $W-w$ costs $(1-a)f(D)$, since $w$ stays occupied. With $t_w,D_w$ as in the coupled comparison, the rate bound has slack $\lambda(2t_w-D_w)$. The excess activation cost for selected exterior endpoints above the $3\lambda$ bound is at most $\lambda D_w\Delta^-f(D)$, with $\Delta^-f(j)=f(j)-f(j-1)$ for $j>0$ and zero otherwise. Because $D_w\le t_w$ and $\Delta^-f(D)\le f(D)$, the exit slack pays at least a fraction $1-a$ of this cost. The rest is bounded by $\lambda aD\Delta^- f(D)$, covered by the operator $Q_{3+a}$. Recovery of $w$ returns to $E$. Consequently $LF\ge u-P_{2h}v=c$ on each $J_w$ and $LG\ge-P_hg=-1$ on $J_w$ for $w\in U$.

Now take $t\ge2$ and divide each generator estimate by $a^{t-1}$. Let $T$ count edges from $S$ to the complement of $W$, $I$ edges internal to $S$, and $D_S$ selected edges incident to $S$ with vacant exterior endpoints. The number of occupied-to-vacant arrows into $W\setminus S$ is at most
$$
d-T-(D-D_S)+4t-T-2I=d+4t-D-2T+D_S-2I.
$$
Discarding the destination values of these activations gives slack $\lambda(2T-D_S+2I)f(D)$. If a selected vacant endpoint has activation rate greater than $3\lambda$, all its neighbors in $W$ are occupied. Every selected incidence at this endpoint belongs to $D_S$. Discrete convexity bounds the total excess cost by $\lambda D_S\Delta^- f(D)$, absorbed by the slack since $D_S\le T$.

For $F$ each of the $t$ recoveries in $S$ preserves the group hits. For $G$, at least $t-1$ preserve an occupied site of $U$. Thus the two respective lower bounds after division are
$$
-(q_t-Q_3)v+\frac{t}{2h}v,\qquad
-(q_t-Q_3)g+\frac{t-1}{h}g.
$$
At $t=2$ both bounds are nonnegative by the exact checks. Each remains nonnegative for larger $t$ since $q_{t+1}-q_t=1+4\lambda\le1/(2h)$.

Stationarity therefore gives the same two flux inequalities as in the coupled calculation, with $c$, $e=u(0)$ and $b=g(0)$ from the new systems. When requested, the joint vacancy correction uses the new $u(1)-u(0)$. The state space still uses the same sites. The tests take values at most one since $u(m)\le1/r$, $v(m)\le u(m)/(r+1)$, $g(m)\le1/(r+1)$ by the terminal equations and monotonicity.
