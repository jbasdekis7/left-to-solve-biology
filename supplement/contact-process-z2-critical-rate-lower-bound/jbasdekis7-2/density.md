# Using the two exterior densities in the tail estimate

Keep the hypotheses and notation of the [tail argument](tail.md), including $m=\log T$ and $P_d(T)=\sup\mathbb P_*(|E|\ge dT)$. We strengthen the estimate there to
$$
 P_d(T)\le\frac{C_*}{m^2 d^p},\qquad
 p=\frac{5+\sqrt {17}}2,\qquad T\ge2,\quad 0<d\le1 . \tag{1}
$$
The proof uses the elementary two-point geometry and restriction facts there. It does not need the previous tail estimate. The main change is that every negative term now requires a positive fraction of the target unique times in the full diagram. We also sharpen the deterministic selection using entropy.

## 1. Test and parameters

Let $\gamma=1/100$. Define
$$
 \alpha=\frac4{p+1},\qquad q=B d^\alpha,\qquad
 h=\left\lfloor\varepsilon m d^2/q^2\right\rfloor,
$$
with $\varepsilon>0$ small and $B\ge1$ large fixed later. Use induction from lengths up to $\sqrt T$ to length $T$, and at fixed $T$ from smaller density $\gamma d/2$ to $d$. This can be done by successive multiplicative ranges of $d$, starting with $d\le m^{-2/p}$ where (1) is trivial for $C_*\ge1$. The initial compact range of lengths will also be covered by choosing $C_*$ large.

For the remaining densities, $h$ is comparable to $\varepsilon m d^2/q^2$ for all sufficiently large $T$, uniformly in $d$, since $0<2-2\alpha<p/2$. Also
$$
 \frac{h}m(1+\log(1/d))
 \le \varepsilon d^{2-2\alpha}(1+\log(1/d))\le C\varepsilon . \tag{2}
$$
Use the same groups of $h$ levels, parent blocks $P$ and selected intervals $J$ with neighbors $J^-,J^+$ as in [Section 1 of the tail argument](tail.md).

For a fixed $J$ take $n$ equally spaced grid midpoints on $[0,T]$ and another $n$ equally spaced grid midpoints in each neighbor. Require the following two parts of the left label.

* In the part of $[0,T]$ strictly before $J^-$, record the first $\lceil\gamma dn\rceil$ full-grid times with a common site, together with those sites.
* In $J^-$ record the first $\lceil\gamma dn\rceil$ local grid times with a common site, together with those sites.

Use the last such times after $J^+$ and within $J^+$ for the right label. A label requires both parts. Keep the same coordinate-vector test and projections onto the pair of prescribed prefix and suffix labels. The mixed martingale estimate and both sign conclusions of [Section 2 of the tail argument](tail.md) continue to hold. Indeed the last recorded local time on the left fixes all earlier possible locations under any further suppressions leaving a path, and similarly on the right. Adding paths which use all recorded sites leaves both parts unchanged.

In particular either a nonzero test on the full crossing, or a negative projected pointwise difference, requires sampled density at least $\gamma d$ on the **full time interval**. For the negative case at least one of the two prescribed labels has its selected sites common to the full family. This follows from the $N,I,H,C$ partition in [Section 2 of the mixed proof](mixed.md). The same side's local label also gives a unique time at distance at most $2R$ from the split $z$.

Let $P'=P_{\gamma d/2}(T)$. With the normalized energies $Q_r$ and the distance-condition masses $e_r$ of the tail proof, including the extra full-grid condition in $e_r$, we have
$$
 \limsup_{n\to\infty}\sum_r Q_r\le C(m/h)P',
 \qquad
 \limsup_{n\to\infty}\sum_r e_r\le C h P'. \tag{3}
$$
Indeed energies cost at most the mass meeting the full-grid condition per group. The distance condition holds at most $C h$ times per diagram and split $z$. Sampled full-grid densities converge to $D=|E|/T$ and all indicators are dominated by the integrable crossing indicator.

## 2. Selecting pairs within the middle of the unique times

Fix a nonexceptional crossing with $|E|\ge dT$. Write $E_0$ for the set after removing the first and last quarters of the length of $E$ in time order, so $|E_0|=|E|/2$. Put $w_H=|E_0\cap H|/|H|$. A selected $J$ meeting $E_0$ in positive length has at least $|E|/4-2R$ of $E$ strictly before $J^-$ and at least that much after $J^+$. Both exceed $2\gamma dT$ for large $T$, since $R\le \sqrt T$.

For dyadic intervals $H$, let $\mathcal C(H)$ be their eight equal children three levels below. Call $H$ uneven if some child has $w_{H'}<w_H/2$. We claim
$$
 \sum_{H\ \mathrm{uneven}} |H| w_H
 \le C |E_0|\log(T/|E_0|). \tag{4}
$$
Indeed put $\psi(x)=x\log x$ with $\psi(0)=0$. The gain
$$
 \sum_{H'\in\mathcal C(H)} |H'|\psi(w_{H'})-|H|\psi(w_H)
$$
is nonnegative. When $w_H>0$, it equals the sum over children of $|H'|w_H(t\log t-t+1)$ with $t=w_{H'}/w_H$. On an uneven interval it is at least a positive constant times $|H|w_H$. Telescoping these gains three levels apart bounds their sum by $3|E_0|\log(T/|E_0|)$ using $\psi\le0$ on $[0,1]$ and Jensen at the first three levels.

Carry out [the deterministic selection in Section 5 of the tail proof](tail.md) using $E_0$ and density parameter $d/2$ throughout the selection. For clarity, start with $M|E_0|$ over $M\asymp m$ levels. Discard $P$ with $w_P<d/8$, losing at most $MdT/8$. Discard uneven $P$, losing at most $C h |E_0|\log(2/d)$ by (4). By (2) this is at most $M|E_0|/4$ for sufficiently small fixed $\varepsilon$. Each retained $P$ has its selected $J$ carrying at least $|E_0\cap P|/16$, and both local neighbors have density at least $d/16>\gamma d$. Thus the full and local labels qualify for all sufficiently fine grids.

Within the selected $J$ keep level intervals $I$ with $w_I\ge d/(2 C_0)$, all eight child densities at least $w_I/2$ and squared chord error $\beta_I^2\le C_1 w_I/(md)$. The losses in the sum of $|I|w_I$ are at most $MdT/(2 C_0)$, $C|E_0|\log(2/d)$ and $C mdT/C_1$. Hence fixed large $C_0,C_1$ leave at least $c_1 mTd$. The pairs from the fifth and eighth children, with bins $l_j=2^j d/(2C_0)$ and prediction widths $C_2 r\sqrt{2^j/m}$, give precisely (6) of the tail proof with our two-part labels. All constants in this lower bound are independent of $\varepsilon,B$ once $\varepsilon$ is sufficiently small.

## 3. Induction

For the high-degree estimate (4) in [the tail proof](tail.md), thinning at $u$ or $s$ gives an experiment of length $r\le\sqrt T$ with $\log r\asymp m$. The induction hypothesis bounds the truncated mean by $C C_*/(m^2 q^{p-1})$ if $q\le1$. For $q>1$ there are no high degrees. The area of low-degree edges with negative terms is bounded exactly as before using the new $e_r$. By (3) and the Cauchy summation of [Section 6 there](tail.md),
$$
 d^2(P_d(T)-T^{-10})\le
 C\left(\sqrt{\frac{P'}{mh}}
       +\frac{q^2 h}m P'+\frac{C_*}{m^2 q^{p-1}}\right).
$$
Apply induction at density $\gamma d/2$ in $P'$ and the definition of $h$. The identities
$$
 \alpha=3-p/2,\qquad \alpha(p-1)=p-2
$$
follow from $p^2-5p+2=0$. Consequently
$$
 P_d(T)\le T^{-10}
 +\frac{C}{m^2 d^p}\left(
    \frac{B\sqrt{C_*}}{\sqrt\varepsilon}
    +\varepsilon C_*+B^{1-p}C_*
 \right).
$$
Choose $\varepsilon$ sufficiently small, then $B$ sufficiently large, so the last two terms in parentheses after multiplication by $C$ contribute at most $C_*/2$. Choose the fixed starting range of lengths large enough for the uniform estimates above, and finally take $C_*$ large for that range and the remaining terms. This proves (1).

## 4. Consequences

With $\rho=2/p=(5-\sqrt{17})/2$ the integrated tail yields
$$
 \bar b\le C(\log T)^{-\rho} a^{1-1/p}.
$$
Under excessivity of the upper hit function, put
$$
 L(T)=(\log T)^\rho\mathcal L_k(T)^{1-1/p},\qquad
 \mathcal L_k(T)=\prod_{j=2}^k\log_j T .
$$
The [consecutive-logarithm estimate](consecutive.md) gives $\bar b=o(1/L(T))$. Exactly as in [Section 7 of the tail proof](tail.md), for $h_\lambda=1-\lambda/c$ this proves
$$
 \lim_{h_\lambda\downarrow0}\frac{h_\lambda\chi_\lambda}{L(1/h_\lambda)}=\infty,
 \qquad
 \chi_\lambda+\lambda\chi'_\lambda
 =o\left(\frac{\chi_\lambda^2}{L(\chi_\lambda)}\right).
$$
