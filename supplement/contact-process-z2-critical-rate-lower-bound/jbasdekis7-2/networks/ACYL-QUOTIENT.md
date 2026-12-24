# Operator decay for arbitrary fibers over an acylindrically hyperbolic group

Keep the hypotheses of [the directed quotient theorem](DIRECTED-QUOTIENT.md), abbreviated DQ, except that the target of the homomorphism can be **any finitely generated acylindrically hyperbolic group** $Q$. Thus a unimodular symmetry group acts with finitely many vertex orbits, preserves all positive rate classes of a strongly connected locally finite directed graph, and maps onto $Q$ killing every vertex stabilizer. The arrow rates have a common positive multiplier $\lambda$, and reversal need not preserve them.

**Theorem.** The global survival threshold $c$ is the unique zero of the exponential population growth rate and there are $v>c$ and $C,\kappa>0$ with
$$
 \|P_t^\lambda\|_{2\to2}\le C e^{-\kappa t}\qquad(\lambda\le v,\ t\ge0). \tag{1}
$$
This applies to every Cayley graph of a finitely generated group having a finite-index subgroup mapping onto $Q$, including every product $Q\times K$ with $K$ finitely generated. In particular the kernel and the stabilizers for the hyperbolic action of $Q$ can both be infinite.

We use [the acylindrical geometry](ACYLINDRICAL.md), abbreviated A, and [the hyperbolic quotient proof](HYPER-QUOTIENT.md), abbreviated H. The label comparisons of [the finite-orbit argument](LARGE.md), abbreviated L, hold for $Q$ without change. In particular each type over a first coordinate $z\in Q$ is a single orbit of the kernel and L (1) transfers between rows and columns over those labels. Nonamenability gives DQ §1, including equality of the forward and reverse thresholds and zero growth at $c$.

Write $\bar g=go$ for an orbit point in the hyperbolic space $X$ of A, $|g|=d(o,\bar g)$ for displacement, and $\|g\|$ for word length in $Q$. The first-coordinate increments form a finite set. Take $l$ bounding both their displacement and word length. Use the constant $d$ of A for thin triangles and product inequalities. All products below refer to $X$.

## 1. A code of disjoint sets

Let $q_\lambda(z)$ be the maximum over singleton representatives of the probability of ever reaching first coordinate $z$, and $q=q_c$. As in H §1,
$$
 q_\lambda(xy)\ge c_1 q_\lambda(x) q_\lambda(y)
 \quad(c/2\le\lambda\le c),\qquad
 \sum_z q_\lambda(z)<\infty\quad(\lambda<c).
$$
These estimates hold for each process separately, as does the fixed start and end type comparison of L §2.

Take large positive powers $b_1,b_2,b_3$ of independent loxodromics with all six signed powers having products at most $A_0-4d$ between distinct ones and each having displacement larger than $100 A_0$, for fixed $A_0>10d$. Put $b=b_1$ and
$$
 D=\{u\in Q:(u|b^{-1})\le A_0+3d\}.
$$
A code is a finite set of elements $a$ with $aD\subset D$ and pairwise disjoint images. Distinct strings of equal length then represent different elements since $1\in D$. Define
$$
 d_*=\inf\{s>0:\sup_{\mathcal A\text{ a code}}
       \sum_{a\in\mathcal A} q(a)^s<\infty\}.
$$
As in H §1 the sum at exponent one is bounded by $1/c_1$, by considering concatenations below $c$ and taking the limit. Also $d_*>0$. Indeed $b_2 b,b_3 b$ form a code. For $u\in D$ we have $(b|bu)\ge |b|-A_0-3d$, so $(b_i^{-1}|bu)\le A_0+d$ and $(b_i|b_i b u)\ge |b_i|-A_0-d$ for $i=2,3$. This gives containment and disjointness by the product inequality. Products of length $n$ from this code form a code with $2^n$ elements whose hitting probabilities are at least $a_0^n$ for fixed $a_0>0$.

Choose the exponents of H §1 and a code with sufficiently large sum at $d_-<d_*$ to permit fixed-type trials with thinned probabilities $0<\beta_i<1$ such that $\sum_i\beta_i^{d_-}>1$. This uses the fixed comparison and finite witnesses. Use the stopped strings $w$ and products $\beta(w)$ of [the free quotient proof](FREE-QUOTIENT.md) §1, abbreviated F. Their sets $wD$ are disjoint for distinct stopped strings. For any one string, the images of $D$ under successive prefixes are strictly nested, because the code has at least two elements. In particular its successive prefix elements in $Q$ are distinct even if some orbit points in $X$ coincide.

## 2. Choosing disjoint trial regions

As in H (3), use restricted paths to a first coordinate $z$ subject to
$$
 d(\bar p,\bar y)\le d(\bar p,\bar z)+l
 \quad\text{at every projected vertex }y,\qquad p\in Q .\tag{2}
$$
For any finite $E\subset Q$ and any assignment $p_z$ we will choose $E'\subset E$ with $|E'|\ge c_2|E|$ and sets $U_z\subset Q$ from a fixed finite list such that

* $z U_z$ misses the region (2) and the initial label $1$,
* the $z U_z$, $z\in E'$, are pairwise disjoint,
* there are buffers $v_z$ from a fixed finite list with a fixed large word neighborhood of $v_zD$ contained in $U_z$. The required neighborhood radius may be prescribed in advance.

**A direction missing all the other centers.** As in A §3 choose five independent loxodromics, and then $D_0$ large enough that sufficiently distant positive powers along distinct ones have product at most $D_0-5d$. Fix $L$ greater than both $R(2D_0+21d)$ and $D_0+10d$, with the acylindricity notation of A §1. Around these five ends use disjoint sets
$$
 V_i=\{x:(x|a_i)>L+2d\}
$$
for sufficiently distant positive powers $a_i$.
Use A §2 with exceptional fraction $1/2$, depth $D_0$, tolerance $d$ and the five marks consisting of $o$ and the point at distance $L$ on $[o,\bar a_i]$. As in A §3, at each good $z$ the set $z^{-1}E$ meets at most two of the $V_i$ apart from $N$ exceptions. Thus some $V_i$ avoids $z^{-1},z^{-1}p_z$ and contains at most $N$ elements of $z^{-1}E$.

Inside each $V_i$ take $N+1$ disjoint narrower sets with distinct limiting directions, as in A §3. More explicitly, choose $N+1$ sequences of group elements converging to distinct boundary points sufficiently close to the selected end. For each sequence use a sufficiently distant element $a$ and set $W=\{x:(x|a)>L_1\}$, with common $L_1>L+5d$ above all products between the different sequences by at least $3d$ for sufficiently distant terms. The sequences can be chosen by applying a fixed high positive power of the initial loxodromic to distinct independent ends. The anchors $a_i$ may be taken sufficiently deep before choosing $N$, since the $N+1$ ends may subsequently be taken arbitrarily close to the selected end. Thus $W\subset V_i$. For each good $z$ choose one such $W$ missing $z^{-1}E,z^{-1},z^{-1}p_z$.

Put $B=L_1+d$. Choose
$$
 J>\max(2B+l+10d,\ R(10B+20d)).
$$
For each $W$ take a further point $w$ on its sequence sufficiently far and set
$$
 U=\{x:(x|w)>J+5d\}.
$$
We require $(a|w)>L_1+3d$, and take $w$ so far that all sufficiently late elements of the sequence have product with $w$ exceeding $J+10d$. The product inequality gives $(x|y)\le B$ for $x\in U$ and $y\notin W$. Hence $zU$ has the first required property.

**Bounded overlap.** Attach to $U$ the point $u$ at depth $J$ on a fixed $[o,\bar w]$. If $zU$ and $z'U'$ intersect at $h$, then
$$
 d(\bar z,\bar z')=(z'|h)_{\bar z}+(z|h)_{\bar z'}\le 2B.
$$
Every $[\bar z,\bar h]$ passes within $d$ of $zu$ and similarly for $z'u'$. The two points $zu,z'u'$ are within $10B+20d$ of each other. Indeed the nearby point of $[\bar z,\bar h]$ cannot be within $d$ of $[\bar z,\bar z']$ by its depth, so is within $d$ of $[\bar z',\bar h]$. Compare distances from $\bar z'$ on that geodesic. Thus $z^{-1}z'$ sends $o,u'$ within tolerance $10B+20d$ of $o,u$. Acylindricity and $J>R(10B+20d)$ bound the number of possibilities for $z'$ uniformly since the list is finite. Greedy selection gives the required subset with disjoint regions.

**Buffers and a common initial translate.** For each $U$ take an arbitrarily distant element $w'$ from its sequence. Choose one $b_i$ such that $((w')^{-1}|b_i)\le A_0$. Set $v=w'b_i b$. For all $x\in D$ the argument of Section 1 gives $(b_i|b_i b x)\ge |b_i|-A_0-d$, also when $i=1$. Thus
$$
 (w'|v x)\ge|w'|-A_0-d .
$$
In particular by making $w'$ sufficiently distant the prescribed word neighborhood of $vD$ lies in $U$. To check the margin, every point $y$ in that neighborhood still has $(w'|y)\ge |w'|-C$ by the uniform displacement bound on the word neighborhood. Use $(w'|w)>J+10d$.

We may further retain at least one third of this subset of centers so that for one fixed $\tau$ among the $b_j$,
$$
 \tau z v_z D\subset D\qquad(z\in E'). \tag{3}
$$
Indeed choose for each $z$ a $\tau$ with $(\tau^{-1}|zw')\le A_0$. The products $(zw'|zv_z x)$ are uniformly larger than $A_0+2d$ for $x\in D$, by taking $|w'|$ sufficiently large. In detail, $w',v_z x\in U$ give
$$
 (zw'|zv_z x)=|z|+(w'|v_z x)-(z^{-1}|w')-(z^{-1}|v_z x)
 \ge |w'|-A_0-d-2B .
$$
Thus $(\tau^{-1}|zv_z x)\le A_0+d$, and $\tau z v_z x$ has product at least $|\tau|-A_0-d$ with $\tau$, proving (3). The finite list of buffers was chosen before this last selection. For each stopped family the elements $\tau z v_z w$, for $z\in E'$ and all stopped $w$, now form one code. Indeed distinct centers give disjoint images of $D$, and within each center the $wD$ were already disjoint.

## 3. Projected occupation estimates

Use $X_{z,p,i}$ for occupation over $z$ from type $i$ restricted by (2), and choose $p_z,i_z$ separately for each $z$. At criticality
$$
 q(\tau z v_z w)\ge c_3\beta(w)\,
             \mathbb E(X_{z,p_z,i_z}\wedge M) .\tag{4}
$$
This is the launch estimate F §2 with the finite-type and directed changes in L §2 and DQ §2. The fixed initial displacement $\tau$ costs a uniform factor by the hitting comparison. We detail why the other requirements apply here.

* Reserve the labels over $zU_z$ from which the buffer at type one can be reached by a directed path within these labels. The margin in the choice of $v_z$ may include every trial ball and bounded directed return paths for each step of those balls. As in DQ §2 this puts every trial ball inside the reserved part. The centers project to $z v_z w'$ for successive prefixes $w'$ and thus belong to $z v_z D$. As in L §2, from each type over $z$ use a bounded directed path up to its first entry to the reserved part and then within that part to the buffer. The list of translated regions is finite. The outside process admits all paths counted by (2).
* In F (7) the initial stage is fixed and every later center has the prescribed successive-prefix projection. The number of other stage indices with an intersecting stage ball is bounded uniformly for each index. Indeed the relevant projected labels have bounded **word** distance and the prefixes are distinct in $Q$. Thus the sum over relevant $i,j$ of $\beta_{\min(i,j)}$ is still bounded, where $\beta_j$ denotes the probability product through stage $j$. Charge each pair to its smaller index and use geometric decay there. The row to column transfer L (1) and time integration for each stage pair are unchanged.

This gives (4). H §3 now yields the same fractional moment bound for the restricted variables. Use the two-direction projected moments of DQ §2, with the maximum $G_\lambda(z)$ over start types of integrated total occupation in fiber $z$ and the analogous reverse quantities. The first-maximum split uses the **displacement** $|h|$ and the finite collection of possible first-coordinate increments; the latter must not be enlarged to an entire displacement ball. Prefix and reversed suffix obey (2) with the same choices as in H §3. If the maximal displacement is zero along a path to the fiber over $g$, its contribution is bounded by the restricted mean at $g$ with $p=1$, including when $g\ne1$.

Consequently the same Young inequality and susceptibility proof H §§3–4, DQ §§2–3 gives
$$
 G_c\in\ell^{4/3}(Q),\qquad X_\lambda\le C/(c-\lambda)
       \quad(c/2\le\lambda<c), \tag{5}
$$
where $X_\lambda$ is the maximum singleton susceptibility. Both statements hold in reverse too.

## 4. Averaging in time on unmarked elements

Set
$$
 Z_s^i(z)=|\xi_s^{\{o_i\}}\cap\pi^{-1}(z)|,\qquad
 p_s^\lambda(z)=\max_i \mathbb E_\lambda Z_s^i(z),\qquad
 M(s)=\max_i \mathbb E_c|\xi_s^{\{o_i\}}|.
$$
Then for $T\ge2$,
$$
 \int_0^T M(s)\,ds\le C T . \tag{6}
$$
Indeed take $\lambda=c(1-1/T)$ and slow the critical process by the factor $a=\lambda/c$. Add independent deaths to restore the original recovery rates. Any specified successful connection at critical time $s\le T$ has a witnessing path which, in the slowed diagram to time $s/a$, avoids the added deaths with conditional probability at least $\exp(-2d_{\max})$, where $d_{\max}$ bounds the original recovery rates. Integrate and apply (5), summing over the finite number of types.

Pointwise $\int_0^\infty p_s^c\,ds\le k G_c$ with $k$ the type count, and $p_s^c\le d_{\max}G_c$ by the remaining lifetime. In particular
$$
 \int_0^\infty\|p_s^c\|_2^2\,ds<\infty .
$$
We deduce
$$
 \int_0^T\sum_z\mathbb E_c Z_s^i(z)^2\,ds\le C T .\tag{7}
$$
Indeed in the prediction martingale for $Z_s^i(z)$, a jump at time $u$ changing a site over $h$ has absolute size at most $p_{s-u}^c(h^{-1}z)$ by additivity. Summing squared jump bounds over $z$ and using total expected jump rate at most $C M(u)$ yields
$$
 \sum_z\mathbb E_c Z_s^i(z)^2
 \le\|p_s^c\|_2^2+C\int_0^s M(u)\|p_{s-u}^c\|_2^2\,du .
$$
This follows first for finite graphs with the unrestricted upper bounds and then by exhaustion. Integrate using (6) to obtain (7).

Use A §4 to take marks of any required minimum length for which their unmarked set $U$, with unrestricted translations, satisfies
$$
 \sum_{z\in U} q(z)<\infty .
$$
Indeed the multiplicity estimate on products in $Q$ only uses the action, and the hitting argument works with the fixed factor $c_1$ in Section 1 at each concatenation. We then have
$$
 \lim_{T\to\infty}\frac1T\int_0^T \sum_{z\in U}p_s^c(z)\,ds=0 .\tag{8}
$$
For a finite subset this follows from the integrated first moment. Over its complement $U'$ in $U$ use $\Pr_c(Z_s^i(z)>0)\le q(z)$ and Cauchy–Schwarz in probability, $z$ and time. By (7) the average there is at most $C(\sum_{z\in U'}q(z))^{1/2}$. This passage to the averaged second moment allows an infinite fiber over each group element.

## 5. The normalized occupation operator

We first claim that for any $\epsilon>0$ some $D$ gives
$$
 \sup_u\sum_{z:(z|u)>D}G_\lambda(z)\le\epsilon X_\lambda
 \quad\text{for all }\lambda<c\text{ sufficiently close to }c. \tag{9}
$$

Indeed for each $T\ge2$ use the splitting of H §5 averaged over the first time interval:
$$
 G_\lambda\le T f_T + f_T*G_\lambda,\qquad
 f_T=\frac1T\int_0^T p_s^c\,ds,\qquad \|f_T\|_1\le C . \tag{10}
$$
The first term costs $O(T)$ in total. In the second term $y$ with $|y|>C_0T$ in $f_T$ cost $O(e^{-T}X_\lambda)$ by ordered walks for sufficiently large $C_0$. Take $D=C_0 T+20d+R(2d+1)$. For fixed $v$ at most $C(1+T)$ of the other $y$ can have $(yv|u)>D$, by the two-point count of A §5. Since $\|f_T\|_2\le k\|G_c\|_2/T$, their total $f_T$ weight is at most $C/\sqrt T$. Sum against $G_\lambda(v)$, using $\sum_vG_\lambda(v)\le kX_\lambda$. Taking $T$ large and then $\lambda\uparrow c$ proves (9).

Fix this $D$. Take the marks in (8) long enough for A §2 at depth $D$ and tolerance $H'=H+D+5d$, where $H$ is their initial tolerance. Take another sufficiently large $T$ in (10). By (8) the $f_T$-mass of unmarked elements is at most $\epsilon$. Since $f_T$ is summable, there is a finite list of translates giving the same statement with $2\epsilon$. If $y$ sees one of these and $(y^{-1}|v)\le D$, then $yv$ sees it at tolerance $H'$, as in A §5. The exceptional $v$ have $G_\lambda$-mass at most $\epsilon X_\lambda$ by (9). Thus by (10)
$$
 \sum_{z\text{ unmarked at }H'}G_\lambda(z)\le CT+C'\epsilon X_\lambda
$$
for this fixed finite list.

Apply A §2 with exceptional fraction $\epsilon$ to an arbitrary finite nonempty $F\subset Q$. For each good $x$ the $G_\lambda$-mass of $x^{-1}F$ is bounded by the last display plus $2\epsilon X_\lambda + N\|G_c\|_2$. The bad fraction costs at most $k\epsilon X_\lambda$ on average. Since $X_\lambda\to\infty$, first taking $\lambda\uparrow c$ and then $\epsilon\downarrow0$ gives
$$
 \lim_{\lambda\uparrow c}\sup_F
 \frac{\sum_{x,y\in F}G_\lambda(x^{-1}y)}{|F|X_\lambda}=0 .
$$
The squared level-set argument, block transfer, extra-arrow expansion and integrated operator estimate of H §§5–6 with the transpose changes of DQ §3 now give (1). As in DQ §3 strict positivity of the growth derivative at $c$ and monotonicity give the claim about zero growth.
