# Products of consecutive logarithms in the square-lattice estimates

Use the normalized crossing mass $F_2(T)$ of the [block argument](blocks.md), in the same setting of the homogeneous nearest-neighbor contact process with recovery rate one. Let $\log_j(t)$ be the $j$-fold natural logarithm and for each fixed integer $k\ge2$ write
$$
 \mathcal L_k(T)=\prod_{j=2}^k\log_j(T)
$$
for sufficiently large $T$. Then
$$
 F_2(T)=o(1/\mathcal L_k(T)).
 \tag{21}
$$

To prove this, take $\delta=(\log T)^{1/16}$. By the [spatial and temporal estimates](plateau.md), the chance that one critical singleton survives to time $\delta$ is at most $C\exp(-a(\log\delta)^{1/3})$ with fixed $a,C>0$. Set
$$
 L=\left\lfloor\exp\left(\frac{a}{4}(\log\delta)^{1/3}\right)\right\rfloor.
$$
A full square of side $L$ has survival probability to $\delta$ at most $C L^2\exp(-a(\log\delta)^{1/3})$ by additivity. This tends to zero. Hence (18) of the block argument holds, as do $L,\delta\le T/2$. Equation (20) gives
$$
 F_2(T)\le(\log T)^{-1/16}+\frac{C'F_2(L)}{\log_2 T}.
$$
Now $\log_2 L\sim \tfrac13\log_3 T$ and $\log_j L\sim\log_{j+1}T$ for each fixed $j>2$. The case $k=2$ of (21) is already in the block argument. If it holds for $k$, use it at $L$ and note that $\log_2 T\cdot\mathcal L_k(L)\sim\tfrac13\mathcal L_{k+1}(T)$. The first term on the right is $o(1/\mathcal L_{k+1}(T))$. This proves (21) by induction.

Let $M_\lambda(t)$ be the expected population at time $t$ from a single site, $c$ the survival threshold, $X(t)=\int_0^t M_c(s)\,ds$, $h=1-\lambda/c$ and $\chi_\lambda=\int_0^\infty M_\lambda(t)\,dt$ at $\lambda<c$. For every such fixed $k$,
$$
 \frac{X(t)}{t\mathcal L_k(t)}\longrightarrow\infty,\qquad
 \frac{h\chi_\lambda}{(\log(1/h))^{1/8}\mathcal L_k(1/h)^{5/8}}
 \longrightarrow\infty
$$
as $t\to\infty$ and $h\downarrow0$, respectively. Also, as $h\downarrow0$,
$$
 \int_0^\infty tM_\lambda(t)\,dt=o\left(\frac{\chi_\lambda^2}{\mathcal L_k(\chi_\lambda)}\right),\qquad
 \chi_\lambda+\lambda\chi'_\lambda
 =o\left(\frac{\chi_\lambda^2}{(\log\chi_\lambda)^{1/8}\mathcal L_k(\chi_\lambda)^{5/8}}\right).
$$

Indeed the [critical-time proof](critical-time.md) gives $F_2(T)\ge e^{-2}T/X(2T)$. In the [two-rate comparison](crossing.md) use (21) for the crossing mass in (10) with $T$ comparable to $1/h$. The [derivative and moment proof](differential.md) uses (21) at $\sqrt{\chi_\lambda}$ for the moment. For the derivative take $p$ as in (12) there. The case $p\le\chi_\lambda^{-1/2}$ suffices on its own. Otherwise $T=\chi_\lambda p/2\ge\sqrt{\chi_\lambda}/2$ and (10) applies again. The block proof checks the excessive upper hit functions for these uses. Multiplying the argument of $\mathcal L_k$ by a fixed positive constant or raising it to any fixed positive power preserves its asymptotic equivalent.
