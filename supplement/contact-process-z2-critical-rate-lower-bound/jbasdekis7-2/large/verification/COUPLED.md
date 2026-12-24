# Optional coupled comparison

The `--coupled` flag uses the following extension of [the base estimate](PROOF.md). It retains the same linear program, geometry and charge calculation. The `--kinetic` flag remains independently selectable.

## A sharper comparison on recovery events

On $J_w$ let $t_w$ count the neighbors of $w$ outside $W$, and let $D_w$ count the selected vacant edges incident to $w$. The number of active incoming edges to $W-w$ is at most
$$
(d-t_w)-(D-D_w)+(4-t_w)=d+4-D-(2t_w-D_w).
$$
The first two terms concern the original sources. The last term counts arrows from $w$. Thus the exit-rate bound $q_1(D)$ has slack at least $\lambda(2t_w-D_w)$.

An exterior endpoint can activate above $3\lambda$ only when $w$ is its sole neighbor in $W$. Its selected multiplicity is then exactly one. For a nonnegative increasing potential $v$ and $D>0$, all excess activation rates combined cost at most
$$
\lambda D_w[v(D)-v(D-1)]\le\lambda D_w v(D).
$$
This is absorbed by the exit slack times $v(D)$, since $D_w\le t_w$. For $D=0$ the excess is zero. Consequently $Q_3$ can be used in place of $Q_4$ on $J_w$, including for the auxiliary function $g$.

## Coupling the two types of events

Use
$$
F=1_Eu(D)+\sum_{w\in W}1_{J_w}v(D).
$$
The events are disjoint. Solve the following two equations together, with $c$ an unknown scalar and $v(0)=0$,
$$
(q_0-Q_3)u(j)-\lambda(d-j)v(j)=1,
\qquad (q_1-Q_3)v(j)=u(j)-c.
$$
The checker requires $c>0$, $u\ge v\ge0$ and nonnegative first and second differences of both vectors. On $E$, each activation of a site in $W$ enters the corresponding $J_w$ with $D$ unchanged. The resulting change $v(D)-u(D)$ is nonpositive. Multiplication by the upper rate $\lambda(d-D)$ therefore yields a lower generator bound. Together with the recovery and exterior-source terms this gives $LF\ge-1$ on $E$. On $J_w$ the recovery of $w$ enters $E$ and adds $u(D)$ to the bound for $1_{J_w}v(D)$. Thus $LF\ge c$ there. Off all these events the generator is nonnegative and retains the direct arrows at weight $e=u(0)$. Taking expectations gives $H\ge cR+eB$.

The checker uses the solution of $(q_1-Q_3)g=1$ for the return from unavailable sites. Once $g(0)$ and $c$ have been replaced accordingly, the rest of the calculation is the same as in the base estimate.

## Joint vacancies before recovery

When both flags are enabled, the kinetic estimate for pairs of singleton hits admits an extra term proportional to $R$. Keep $b_0,b_1,b_2,\delta$ as in [the base estimate](PROOF.md). For a selected exterior endpoint $z$ and an exterior neighbor $z'$ let $R_z,R_{z'},R_{zz'}$ be the contributions to $R$ with the respective additional vacancies.

On $J_w$ the vacant set $W-w$ has perimeter $d+4-2t_w$. Adding $z$ increases its perimeter by at most two if $z$ retains a neighbor in $W-w$. Otherwise $z$ was adjacent to $w$, so $t_w\ge1$ and the increase is at most four. The resulting perimeter is at most $d+6$. Adding $z'$ on its own gives at most $d+8$, and adding both gives at most $d+8$ since the two are adjacent. The same stationary recovery estimates now give
$$
R_z\ge A R,\quad R_{z'}\ge B_1 R,\quad R_{zz'}\ge B_2 R,
$$
where
$$
A=\frac1{4+\lambda(d+6)},\quad B_1=\frac1{4+\lambda(d+8)},\quad
B_2=\frac{A+B_1}{5+\lambda(d+8)}.
$$

In the single-vacancy balance on $E$, retain the entries by recovery of $w$ in addition to recovery of the exterior site. This gives $H_z\ge b_0(H+A R)$ and $H_{z'}\ge b_1(H+B_1 R)$. Retaining the same entries in the two-vacancy balance gives
$$
H_{zz'}\ge b_2 H+
\frac{b_0 A+b_1 B_1+B_2}{4+\lambda(d+4)}R.
$$
For the multiple-edge argument, reduce the coefficient of $R$ in this last bound to
$$
b_3=\min\left(\tfrac12 b_0 A,\frac{b_0 A+b_1 B_1+B_2}{4+\lambda(d+4)}\right).
$$
This ensures the single-vacancy coefficient $b_0 A$ is at least twice the joint coefficient, exactly the inequality used in the base argument. The full lower estimate is
$$
\beta H\ge(c+\kappa)R+eB,\qquad
\kappa=\lambda\delta b_3\max(0,2m+d-8).
$$
Replace $c$ by $c+\kappa$ for both the recovery and direct terms. There is no change to $\beta$ or $e$.

## Independent block elimination

In `blocksolve.py`, cast the equations as $L_j X_j-a_j X_{j+1}-B_j X_{j-1}=f+c h$ for $X_j=(u(j),v(j))^T$. Here $L_j$ is the two-by-two diagonal block, $B_j$ is diagonal, $a_j=q(m-j)$, $f=(q,0)^T$ and $h=(0,-q)^T$. Start from $j=m$ and represent each solved row as
$$
z X_{j+1}=M X_j+R_0+c S_0.
$$
Substitution leaves the matrix $zL_j-a_j M$ for $X_j$. Multiply by its adjugate to get the next integer coefficients, removing common factors. At zero impose $v(0)=0$ to recover $c$ and $u(0)$. The routine then reconstructs and checks every original equation using a common positive denominator. No general invertibility or shape assumption about a coupled solver is needed for a successful run.
