# Retaining the mass of all crossing paths

Consider the setting and notation in the [two-cut proof](quantitative.md). This note sharpens the conclusion in two dimensions to
$$
 \chi_\lambda\ge C h^{-1}(\log(1/h))^{1/8}(\log\log(1/h))^{5/8},\qquad
 h=1-\lambda/c\downarrow0.
$$
There is also a version that controls the derivative of susceptibility. Neither conclusion requires a numerical bound on $c$.

## Counting crossings only once

Use the same translation-invariant product measure $M$ and write
$$
 a=M\!\left(\frac{1_{\{0\in Z_s\}}}{|Z_s|}\right)
$$
with ratio zero on the empty set. In this formula $M(f)$ means integration. The set $Z_s$ is finite and is nonempty exactly when there is a path crossing from the initial set to the terminal set. Thus the mass $a$ is independent of $s$. Indeed, on each crossing, send total mass one from $Z_s$ to $Z_v$, splitting it equally over all ordered pairs of sites in the two sets. Translation invariance equates mean outgoing and incoming mass at zero by summing these nonnegative quantities. In particular $0\le a\le1$.

Suppose the one-site masses from each end are bounded by one throughout and $M(Z_s=\{0\})\ge b>0$ on $[0,T]$. We prove the following sharper form of the two-cut estimate, with $T\ge 4$:
$$
 b\le C a^{5/8}
 \begin{cases}
 T^{-1/8},& d=1,\\
 (\log T)^{-1/8},& d=2.
 \end{cases} \tag{10}
$$
Assume the bottom measure $m$ is supported on finite sets. The constant is uniform over rates up to $c$.

First, the Cauchy argument of (3) gives an improved right side $c_0 b^2 |I|^2/a$. To see this, for cubes $Q$ increasing to the lattice one has
$$
 \frac{M(Z_0\cap Q\ne\varnothing)}{|Q|}\longrightarrow a.
$$
Insert $1=\sum_{i\in Z_0}1/|Z_0|$ on nonempty sets and translate $i$ to zero. The resulting integrand is $1_{\{0\in Z_0\}}/|Z_0|$ times $|Q-Z_0|/|Q|$, with $Q-Z_0=\{x-y:x\in Q,y\in Z_0\}$. For each finite nonempty set the last ratio tends to one and is at most $|Z_0|$. The integrable majorant is $1_{\{0\in Z_0\}}$. Apply this limit to the cube of double radius in (3).

Second, (5) improves to
$$
 \int_s^T e(s,u)\,du\le a.
$$
Indeed, in its proof retain the hit mass $n_s(B:B\cap A\ne\varnothing)$ instead of bounding it by $|A|$. After restricting $A$ to $Q$ and integrating against $m_s$, the right side is precisely $M(Z_s\cap Q\ne\varnothing)$. Division by $|Q|$ and the preceding limit prove the assertion.

Thus $\sum_r q_r\le a$ and (9) becomes, for dyadic $L\le T$,
$$
 b^2/a\le C/L+C\sum_{r<L}(r/L)(r^{d-2}q_r)^{1/4}.
$$
For $d=1$, choose $L$ of order $T$ to get $b^2\le C(a/T+a^{5/4}T^{-1/4})$. For $d=2$, sum over $L$ to get $b^2\le C(a/\log T+a^{5/4}(\log T)^{-1/4})$. In either case, put $Y=T$ or $Y=\log T$ respectively. When $a\ge Y^{-3}$ the second term dominates. When $a<Y^{-3}$ use $b\le a$. This proves (10). The same argument works when the lower bound $b$ holds only in the second half of the interval, since after restriction to this slab the crossing mass remains $a$.

## Bounding the crossing mass

Suppose additionally that for some fixed $\delta>0$ with $c\delta\le 1/2$, the measure at the top run backward to $v$ and the measure at the bottom run forward to $v-\delta$ have intersection mass
$$
 a_\delta(v)=\int \frac{1_{\{0\in A\cap B\}}}{|A\cap B|}
                  \,dm_{v-\delta}(A)\,dn_v(B)\ge a
$$
throughout the second half. Here we identify the two spatial lattices without running the process over the missing interval. The [short interval argument](critical-time.md) uses only this mass, the one-site bounds, translation symmetry and the upper bound on the arrow rate. It gives
$$
 M(Z_v=\{0\})\ge a_\delta(v)e^{-C/a_\delta(v)}\ge ae^{-C/a}.
$$
Consequently (10) implies $a\le C'/\log Y$ for large $Y$. In detail $a^{3/8} e^{-C/a}\le C_1Y^{-1/8}$, and $\log(1/a)\le 1/a$.

The additional hypothesis holds whenever $mP_s\le m$ for each $s$, since then $m_{v-\delta}\ge m_v$ as measures. Here is also a direct interpretation in the original application. With $m$ the population integral at $\lambda$ and $n$ the normalized upper invariant measure at $\mu>c$, define $\phi(t)=\mathbb E_\lambda^{\{0\}}V(\xi_t)$ as in the two-rate proof. A sum over singleton starts gives
$$
 a=\chi_\lambda^{-1}\int_T^\infty\phi(t)\,dt,\qquad
 a_\delta(v)=\chi_\lambda^{-1}\int_{T-\delta}^\infty\phi(t)\,dt.
$$
For the first identity, sum over translated starts to cancel the factor $1/|Z_s|$. Average over the remaining slab of length $T-s$ by graphical duality, and shift the time variable in the population integral. For the second identity that slab is unchanged while the elapsed time from the bottom has decreased by $\delta$. This proves $a_\delta(v)\ge a$.

Choosing $\epsilon,T$ as in the two-cut proof, the lower bound on the unique cut is $b=e^{-1/2}/(2\epsilon\chi_\lambda)$. Substitution into (10) gives the announced logarithmic improvement on the square lattice. The corresponding one-dimensional estimate has an additional factor $(\log(1/h))^{5/8}$ over the original power $9/8$. The [tube argument](tubes.md) gives a stronger power on the line.
