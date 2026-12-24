# Boundary slack for indirect arrows

The optional flag of value 8 improves the unavailable-site estimate in [the large-family replay](README.md). Put $\eta=0$ for the separate or coupled comparison and $\eta=1/(4+\lambda(d+10))$ for geometric returns. The new coefficient is
$$
b_0=\frac{g(0)}{1-\lambda(1-2\eta)g(0)}.
$$
It replaces the formula involving the maximum number of selected indirect arrows, whether or not such an arrow is present. No other term or selection changes.

## Which unavailable sites matter

For each unavailable $w\in W\setminus V$, let $t_w$ count its neighbors outside $W$. Let $s_w$ count selected indirect arrows $w\to x$ into singleton hits. Restrict the unavailable-site test to those $w$ with $t_w\ge1$. Every entry from $E$ to an occupied unavailable site must occur at such a $w$, since all of $W$ is vacant on $E$. Every selected indirect arrow likewise has $t_w\ge1$. Write $R_0$ for the sum of the one-occupation probabilities on this restricted list. We have $R_*\ge R_0$. In the geometric case use the test on all supported states where at least one such site is occupied. The argument for two or more occupied sites is unchanged.

## Lower bound at one occupied site

At a supported one-site state $J_w$, let $D_w$ count selected vacant incidences at $w$. Each selected indirect arrow ends in $X$, whereas every selected vacant incidence ends outside $X$. Therefore $D_w\le t_w-s_w$.

As in [the coupled comparison](../verification/COUPLED.md), the number of active arrows into $W-w$ is at most $d+4-D-2t_w+D_w$. The exit slack contributes at least
$$
\lambda(1-\eta)(2t_w-D_w)g(D).
$$
For the separate comparison there is no excess source cost above $4\lambda$. For the coupled and geometric tests the excess above $3\lambda$ costs at most $\lambda D_w\Delta^-g(D)$, where the increment is zero at $D=0$. The $Q_{3+\eta}$ term in the geometric test accounts for $\lambda\eta D\Delta^-g(D)$. Thus in every case the remaining slack is at least
$$
\lambda(1-\eta)\big[(2t_w-D_w)g(D)-D_w\Delta^-g(D)\big].
$$
If $D>0$ this bracket is $2(t_w-D_w)g(D)+D_wg(D-1)$. At $D=0$ it is $2t_w g(0)$. Monotonicity gives the lower bound $(2t_w-D_w)g(0)\ge(t_w+s_w)g(0)$.

Selected indirect entries add at least $\lambda g(0)[U-\sum_w s_w P(J_w)/\rho]$. The part subtracted for the already occupied hit is covered by the preceding slack. Indeed
$$
(1-\eta)(t_w+s_w)-s_w=(1-\eta)t_w-\eta s_w
\ge(1-2\eta)t_w\ge1-2\eta
$$
because $s_w\le t_w$, $t_w\ge1$ on the restricted list and $0\le\eta\le1/4$. After summing and applying stationarity this proves
$$
[1-\lambda(1-2\eta)g(0)]R_0\ \ge\ g(0)(B_*+\lambda U).
$$
The denominator is positive since $g(0)\le 1/3$ and $0<\lambda<1$. Hence $R_*\ge b_0(B_*+\lambda U)$ as claimed.

## Time-integrated use

Write $z=1-\lambda(1-2\eta)g(0)$. The terminal equation for $g$ gives
$$
z\ge 3g(m)+3\lambda m\Delta^-g(m),
$$
since the killing term beyond 3 is at least $\lambda(1-\eta)(d+4-m)\ge\lambda(1-2\eta)$ and $g(m)\ge g(0)$. At $m=0$ omit the increment. After division by $z$ the test thus has supremum at most $1/3$ and total endpoint-activation sensitivity at most $4/(3\lambda)$. This retains the original time-integrated error bounds.
