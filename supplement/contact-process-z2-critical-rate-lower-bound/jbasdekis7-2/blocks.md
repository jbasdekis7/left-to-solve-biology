# Crossing probabilities on spatial blocks

This proof uses the two martingale estimates of the [two-cut argument](quantitative.md), the [crossing mass](crossing.md), and one further variance estimate. It gives a strict asymptotic improvement in each of the two dimensions. The qualitative part needs no rate for extinction at criticality. All processes are nearest-neighbor contact processes on the integer lattice with unit recovery.

For large $T$ write
$$
 R_1(T)=\log T,\qquad R_2(T)=\log\log T.
$$
In dimension $d=1,2$, at the survival threshold $c$, let $X(t)$ be the expected integrated population up to time $t$ starting at a single site. Then
$$
 \lim_{t\to\infty}\frac{X(t)}{t R_d(t)}=\infty. \tag{13}
$$
On the square lattice as $h=1-\lambda/c$ decreases to zero,
$$
 \frac{h\chi_\lambda}
 {(\log(1/h))^{1/8}(\log\log(1/h))^{5/8}}\longrightarrow\infty. \tag{14}
$$
The upper estimates for $\int tM_\lambda(t)\,dt$ in both dimensions and for $\chi+\lambda\chi'_\lambda$ in dimension two in the [derivative argument](differential.md) hold with little $o$ in place of big $O$.

## Setting and mean number of unique cuts

Fix $\lambda\le c$. Use a diagram of length $T$, with independent translation-invariant measures $m,n$ at the two ends. Assume $m$ is supported on finite sets, and the moving measures $m_s=mP_s,n_s=nP_{T-s}$ have one-site masses at most one. In addition, require that
$$
 H_n(A)=n(B:B\cap A\ne\varnothing),\qquad P_t H_n(A)\le H_n(A)
$$
for all finite $A$ and $t\ge0$. The same inequality holds with $n$ replaced by $n_u$ since $H_{n_u}=P_{T-u}H_n$. Let $Z_s$ be the set of sites on a path crossing the diagram at time $s$. Denote by $a$ the crossing mass and by $b(u)$ the mass of $Z_u=\{0\}$. Write $F_d(T)$ for the supremum of $a$ over these measures and all $\lambda\le c$. In particular $F_d(T)\le1$.

The mean $\bar b=T^{-1}\int_0^T b(u)\,du$ satisfies (10) with $b$ replaced by $\bar b$. Indeed, in (3) the sharpened right side for any interval $I$ is at least
$$
 \frac{c_0}a\left(\int_I b(u)\,du\right)^2 .
$$
For each dyadic $L\le T$, partition the whole interval into $\lceil T/L\rceil$ equal intervals of length between $L/2$ and $L$. Apply Cauchy to the sum of these lower bounds. Only lags at most $L$ occur. Thus the upper estimates on dyadic lags are unchanged, up to constants. In particular
$$
 \bar b\le C a^{5/8}\exp[-R_d(T)/8]. \tag{15}
$$
If $a=0$ the claim is immediate. All constants can be chosen uniformly for rates up to $c$.

For clarity about translations, fix the measure $\bar m_s$ obtained by restricting $m_s$ to finite nonempty sets with lexicographic minimum zero. Translating this restriction by every lattice vector and summing gives $m_s$. In particular $\int |A|\,d\bar m_s(A)\le1$. For any $u\ge s$, the mass of a crossing computed with this anchored lower measure at $s$ and the upper measure $n_u$ at $u$ is precisely $a$. Indeed translate the ratio $1_{\{0\in Z_s\}}/|Z_s|$ and sum over translations to obtain the indicator of a crossing. The same computation with $1_{\{Z_v=\{0\}\}}$ gives the mass $b(v)$ of a single cut at any site when working with the anchored measure and $s\le v\le u$.

## A variance bound on a slab of length $\delta$

Fix $s$ with $s+\delta\le T$. For finite $A$ and arbitrary $B$ put
$$
 G(A,B)=\Pr_\lambda(\xi_\delta^A\cap B\ne\varnothing).
$$
All probabilities here refer to the intervening slab. We claim
$$
 \int G(1-G)\,d\bar m_s\,dn_{s+\delta}
 \le 2\int_s^{s+\delta} b(v)\,dv. \tag{16}
$$

For fixed $A,B$ consider the forward martingale $P_{s+\delta-v}f_B(C)$, where $f_B(D)=1_{\{D\cap B\ne\varnothing\}}$ and $C$ is the current process from $A$. Its terminal variance is $G(1-G)$. The usual square martingale identity gives this variance as the expected integral of squared jumps times their rates. For a direct justification, stop on reaching population $N$. On each finite state the semigroup obeys the backward equation by first-step decomposition, also for this bounded test and infinite $B$. Apply the time-dependent generator to the square. The linear derivative terms cancel, leaving the sum of squared jump increments with their rates. Nonexplosion, boundedness of the martingale and monotone convergence of the nonnegative costs remove the cutoff.

All jumps have magnitude at most one. Bound each square by the absolute increment. An arrow gives a nonnegative increment and a recovery a nonpositive one. Averaging first in $B$ changes the function at a given time $v$ to $H_{n_v}(C)$. Its generator is nonpositive by the hypothesis on $H_n$. Indeed $H_{n_v}(C)\le |C|$ and there are finitely many effective clocks at any finite $C$, so the right derivative at zero is the finite-set generator by pure birth domination. Therefore the total arrow gain after averaging is at most the total recovery loss. The latter is exactly the mass of upper samples meeting $C$ at a single site, by duality in the future slab. Integration over the forward state and $\bar m_s$ gives $b(v)$ by the anchored computation. All integrations of absolute increments use nonnegative terms. This proves (16).

## Bounding the cost of blocking all paths

For a lattice cube $\Lambda$ of integer side $L$ define
$$
 A_L(s)=\frac1{|\Lambda|}\int
 1_{\{A\cap B\cap\Lambda\ne\varnothing\}}\,dm_s(A)\,dn_s(B).
$$
For $s+L\le T$,
$$
 A_L(s)\le C F_d(L). \tag{17}
$$
To prove this, use a fresh diagram of length $L$ with upper measure $n_{s+L}$ and lower measure
$$
 m'(f)=|\Lambda|^{-1}\sum_z\int f(z+(A\cap\Lambda))\,dm_s(A),
$$
dropping empty sets. Its crossing mass equals $A_L(s)$ by translation and reversal. For example, sum the translated unique-site weights $1_{\{0\in Z_0\}}/|Z_0|$ to count each nonempty intersection once. The one-site mass after elapsed time $u\le L$ from $m'$ is
$$
 |\Lambda|^{-1}\int \mathbb E_\lambda|\xi_u^{A\cap\Lambda}|\,dm_s(A).
$$
On the cube enlarged by distance $K L$ this is bounded by the ratio of volumes since descendants are dominated by those from $A$ and $m_{s+u}$ has one-site mass at most one. Outside, the bound is $\sum_{j\ge KL}(2dcL)^j/j!$ by counting arrow chains from the initial cube. Choose a fixed large $K$. This proves a uniform constant bound. Divide $m'$ by this constant to obtain (17).

Suppose the time $\delta$ is long enough that
$$
 \Pr_c^\Lambda(\xi_\delta\ne\varnothing)\le 1/2. \tag{18}
$$
For fixed $A,B$ use a grid of disjoint translates $\Lambda_i$ of $\Lambda$. Write $q_i=G(A\cap\Lambda_i,B)$. Each $q_i\le1/2$ by monotonicity. The events of absence of a path from each starting block to $B$ are decreasing in arrows and increasing in recovery marks. Harris's product inequality gives
$$
 1-G\ \ge\ \prod_i(1-q_i)\ \ge\ \exp\left(-2\sum_i q_i\right).
$$
Only finitely many starting blocks contribute. The inequality follows first for finite regions by independent Poisson association, or by time discretization and the product inequality on Bernoulli variables, and then by exhaustion. No independence between paths is used.

Average over a uniform translate of the grid. With $\mathbb E_g$ denoting this average,
$$
 \mathbb E_g\int\sum_i q_i\,d\bar m_s\,dn_{s+\delta}
 =\frac1{|\Lambda|}\int G(A\cap\Lambda,B)\,dm_s(A)\,dn_{s+\delta}(B)
 = A_L(s).
$$
The first equality sums over translates of the anchored sets, the second uses duality. Jensen under the probability measure $G\,d\bar m_s\,dn_{s+\delta}/a$ times the grid law, with $G\le1$, now gives
$$
 \int G(1-G)\,d\bar m_s\,dn_{s+\delta}\ge
 a\exp[-2A_L(s)/a]. \tag{19}
$$
In particular this comparison has no exponential cost for the length of the slab.

## Iteration

Assume $L,\delta\le T/2$ and (18). Integrate (16) and (19) over $0\le s\le T/2$ and use (17) and (15). This yields
$$
 a\exp[-C F_d(L)/a]\le 4\delta\bar b
 \le C'\delta a^{5/8}\exp[-R_d(T)/8].
$$
Whenever $\delta\le\exp(R_d(T)/16)$, one obtains for all sufficiently large $T$
$$
 F_d(T)\le e^{-R_d(T)/16}+\frac{C''F_d(L)}{R_d(T)}. \tag{20}
$$
Indeed when $a\ge e^{-R_d(T)/16}$, divide by $a^{5/8}$ and take logarithms to get $C F_d(L)/a\ge 5R_d(T)/128-\log C'$. Otherwise use the first term directly.

For any fixed finite $L$, condition (18) holds at some finite $\delta$ by [Bezuidenhout and Grimmett, *The critical contact process dies out* (1990)](https://doi.org/10.1214/aop/1176990627). Taking first $L=1$ gives $F_d(T)=O(1/R_d(T))$. Then for any large fixed $L$, take the upper limit in (20) after multiplication by $R_d(T)$. Finally let $L\to\infty$. We obtain
$$
 F_d(T)=o(1/R_d(T)).
$$

In the [critical-time setting](critical-time.md) the crossing mass is at least $e^{-2}T/X(2T)$ by that proof's mass identity with zero time gap. The top hit function is excessive since its generator equals $-D/T$. This gives (13). In the [two-rate setting](crossing.md), the same supermartingale property holds. Use the improved crossing mass in (10) to obtain (14). Both uses in the [derivative and moment argument](differential.md) have top hit function $V_\lambda$ with generator $-|A|/\chi_\lambda$, so the same substitution gives the stated little-$o$ estimates.
