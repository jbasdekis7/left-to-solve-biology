# A terminating search for the one-time operator certificate

Under [the directed quotient hypotheses](DIRECTED-QUOTIENT.md), including symmetric rates as a special case, assume the following data.

* The finitely many orbit representatives have computable finite balls labeled by rate classes and quotient elements, and the rates are computable. The common positive multiplier on ordered arrow rates is the variable $\lambda$.
* In the hyperbolic quotient $H$ the word metric and finite balls are computable, and a certified integer $d\ge1$ for thinness of geodesic triangles on vertices is available.

Then one can find a rational bracket containing the global threshold in its interior with a certified one-time operator norm bound strictly below one throughout. Hence [the finite-time estimates](SQUEEZE.md) give a halting approximation to the threshold and bounds on the growth rate with explicit errors near it. The construction needs no input on the size of the strict survival gap.

## 1. An explicit convolution estimate

Let $f$ on $H$ be supported on the sphere of radius $n$. For $R=4d+2$ we have
$$
 \|f*g\|_2\le C_H(2n+1)\|f\|_2\|g\|_2,\qquad
 C_H=|B_R(1)|^2 .\tag{1}
$$
Here is a proof of this form of the rapid decay estimate. Choose a shortest word for each element. Write $p_i(u)$ for the element at position $i$ on this path from $1$. Start with $g$ supported on radius $m$ and take outputs $z=xy$ at radius $k$, with $|x|=n,|y|=m$. Put
$$
 i=\lfloor(n+k-m)/2\rfloor,\qquad j=n-i,
 \qquad a=p_i(x),\quad b=p_i(z),\quad c'=x p_j(y).
$$
The points $a,b,c'$ on the triangle of chosen paths are pairwise within $R$. Indeed each is within $d$ of one of the other two sides. Comparing distances to the shared endpoint then puts it within $2d+1$ of one of the two other points, the one-step allowance coming from rounding. These close pairs connect the three points.

Split the sum according to $u=a^{-1}b$ and $v=a^{-1}c'$ in $B_R(1)$. Write $w=a^{-1}x$ and $z=bt$. Then
$$
 x=bu^{-1}w,\qquad y=w^{-1}ut,\qquad w p_j(y)=v .
$$
For each $u,v$ use Cauchy–Schwarz on the sum over $w$. In the first squared sum retain the restriction $p_i(x)=bu^{-1}$. In the second retain $w p_j(y)=v$. The resulting factors depend respectively on $b$ alone and $t$ alone. Sum over $z$ by bounding with the sum over all $b,t$. In the first factor each $x$ determines $b,w$ and in the second each $y$ determines $w,t$. The norm at output radius $k$ is therefore at most $C_H\|f\|_2\|g\|_2$ after summing over $u,v$.

For general $g$ the norm at radius $k$ is bounded by $C_H\|f\|_2$ times the sum of its spherical norms over $|m-k|\le n$. Taking the $\ell^2$ norm in $k$ proves (1). Inversion gives the corresponding right convolution bound.

## 2. An effective one-time test

Write $p_t^\lambda(z)$ for the maximum over starts $o_i$ of the total connection probabilities to the fiber $z$. Write $\widehat p_t^\lambda$ for the corresponding maximum for the reversed process. Let $D$ be the maximum undirected degree, $B$ be $D$ times an upper bound for the individual arrow rates and $l$ an integer bound on projected one-step distances. For rational $t>0$ and integer $n$ restrict the process to its graph ball of radius $n$ about the start and compute the two projected vectors there. Call the sum of the first vector at $z$ and the second at $z^{-1}$ the function $f(z)$. A certified norm bound is
$$
 \|P_t^\lambda\|\le
 C_H\sum_{j=0}^{ln}(2j+1)\|1_{\{|z|=j\}} f\|_2
       +2k\sum_{j>n}\frac{(Bt)^j}{j!}, \tag{2}
$$
where $k$ is the number of types.

Indeed the block on the original graph between first labels $x,y$ has rows bounded in sum by $p_t^\lambda(x^{-1}y)$ and columns by $\widehat p_t^\lambda(y^{-1}x)$. Apply the row and column bound separately to each block, and then bound the full operator by convolution with the sum of the first vector and the inverted second on $H$. Replacing that sum by $f$ costs at most the displayed tail in $\ell^1$ by counting ordered walks outside the finite balls. Apply (1) to $f$. Finite-state evolution and the Poisson tail permit certified evaluation to any positive tolerance.

## 3. Why the search terminates

Write $G_\lambda$ for the maximum over types of integrated occupation over each fiber as in [the hyperbolic quotient proof](HYPER-QUOTIENT.md), and $\widehat G_\lambda$ for the reversed analogue. Use brackets $[F]$ for the convolution operator on $H$ with matrix $F(x^{-1}y)$. By Section 5 there,
$$
 \|[G_\lambda]\|+\|[\widehat G_\lambda]\|=o(X_\lambda)\qquad(\lambda\uparrow c)
$$
where $X_\lambda\le C/(c-\lambda)$ is the maximum susceptibility. The directed extension uses the same argument for both directions.

This implies that at some $v>c$ both $[G_v]$ and $[\widehat G_v]$ are bounded. Indeed for some fixed finite $C_0$ the total unscaled arrow weight from any one vertex to each possible destination first coordinate summed over types is bounded by $C_0$, and the first coordinate increments have length at most $l$. Thus with $A=C_0 1_{\{|z|\le l\}}$, insertion of extra arrows as in Section 6 there gives
$$
 [G_v]\le\sum_{n\ge0}[G_\lambda]\big[(v-\lambda)[A][G_\lambda]\big]^n
$$
entrywise, and likewise for the reverse. Each intervening segment costs at most the maximum integrated occupation for the appropriate displacement, independently of its starting type.
Choose $\lambda<c<v$ sufficiently close to $c$ to make both norm series converge.

Set $Q_t=[p_t^v]$. Then $Q_{t+s}\le Q_t Q_s$ entrywise,
$$
 \int_0^\infty Q_t\,dt\le k[G_v],\qquad
 Q_t\le (\max_x d(x))[G_v]
$$
by the sum over types and the recovery bound. The last Cauchy–Schwarz calculation of [the hyperbolic quotient proof](HYPER-QUOTIENT.md), with the transpose on the first factor, gives $\|Q_t\|\le C/t$, hence exponential decay by submultiplication. In particular $\|p_t^v\|_2$ decays exponentially by testing on the point mass at $1$. The same holds for $\widehat p_t^v$.

Now for any positive rational $\lambda\le v$, take $t$ through the integers and $n=\lceil C t\rceil$ for large enough $C$. The tail in (2) decays exponentially, and the first part is at most polynomial in $t$ times $\|p_t^v\|_2+\|\widehat p_t^v\|_2$. Thus (2) eventually certifies a bound below one. The constants in this existence argument need not be known. Enumerate positive rational endpoints and all positive integer choices of $t,n$, increasing computation precision by dovetailing. At the upper endpoint require (2) strictly below one, which by monotonicity supplies a common certificate throughout the bracket. Require also the lower-endpoint extinction test and upper-endpoint survival test of [the finite-time estimates](SQUEEZE.md). Every tested bracket passing these strict conditions is valid. Some pair of rational endpoints straddling $c$ and below $v$ passes all three, with arbitrarily small prescribed width.
