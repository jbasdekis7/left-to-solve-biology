# Finite orbits and large groups

A group is called large if a finite-index subgroup admits a surjection onto a nonabelian free group. The [free quotient gap](FREE-QUOTIENT.md) holds for every finite symmetric generating set of every finitely generated large group. Here is the general finite-orbit statement.

Let a unimodular group $\Gamma$ act on a connected locally finite graph with finitely many vertex orbits. Suppose a surjective homomorphism
$$
 \psi:\Gamma\to F
$$
onto a free group of finite rank at least two kills all vertex stabilizers. Arrow rates are $\lambda a(x,y)$ with $a$ positive, invariant and symmetric on edges. Recoveries have rate one. Then for some $v>c$ the connection matrices obey (1) of [the free quotient proof](FREE-QUOTIENT.md) uniformly for rates up to $v$. In particular $c<c_{\rm loc}$. For the large group application take $\Gamma$ to consist of left translations by the finite-index subgroup. This action is free and unimodular, and it preserves all translation-invariant symmetric edge weights.

## 1. Labels and transfer between fibers

Choose orbit representatives $o_i$ and label every $x=\gamma o_i$ by $(\psi(\gamma),i)$. The assumption on stabilizers makes this well-defined. Write $\pi(x)$ for the first coordinate and $F_{h,i}$ for the sites with label $(h,i)$. The kernel $K=\ker\psi$ acts transitively on each $F_{h,i}$. Labels form a connected graph with adjacency induced by existence of an edge between the corresponding sets of sites. Left multiplication on first coordinates preserves it, there are finitely many neighbor labels for each type at $1$, and each label path lifts from any specified starting site of the right label by transitivity within those sets. Take $l$ to bound all one-step projected word distances.

For nonnegative $K$-invariant kernels $T$ from $F_{h,i}$ to $F_{g,j}$ the row and column sums satisfy
$$
 w_i\sum_{y\in F_{g,j}} T(x,y)=
 w_j\sum_{x'\in F_{h,i}} T(x',y')
 \qquad (x\in F_{h,i},\ y'\in F_{g,j}), \tag{1}
$$

where the $w_i$ are the positive unimodular root weights as in [the mass transport discussion](GROWTH.md). Indeed extend the kernel to all simultaneous translates of the two label classes, assigning zero on other pairs. The extension is well-defined by $K$-invariance, since only elements of $K$ preserve the pair of labels. Apply mass transport to the resulting $\Gamma$-invariant kernel. Thus all changes of row to column below cost at most a fixed factor. The integrated population is finite below $c$ by the same weighted generator argument.

## 2. Codewords, restricted occupations and the pair bound

Use Section 1 of [the free quotient proof](FREE-QUOTIENT.md) with
$$
 q_\lambda(z)=\max_i\Pr_\lambda^{\{o_i\}}
    (\exists t:\ \xi_t\cap\pi^{-1}(z)\ne\varnothing).
$$
The minimum over start types, even with a prescribed terminal type, is at least $a q_\lambda(z)$ for some $a>0$ uniform for $c/2\le\lambda\le c$. Indeed at either end a path of bounded length connects any two types at the same first coordinate, with intermediate labels unrestricted. Force one such path in a unit of time initially and one at the stopping time of the first hit. This also gives
$$
 q_\lambda(zu)\ge a q_\lambda(z)q_\lambda(u).
$$
Consequently the prefix-free bound (2) there holds with the extra factor $a^2$ inside the brackets for the lower bound on the concatenation sum. Spheres still give a positive lower bound for the exponent $d_*$. In (4) choose $b_i$ below the success probabilities for a fixed start and terminal type, say type one, retaining $\sum b_i^{d_-}>1$ by the unbounded supremum and the fixed comparison factors. Use finite-ball finite-time trials to first reach the specified terminal label and thin to $b_i$. They are equivariant because the first site to attain a new label is unique almost surely. Every codeword trial starts and ends at type one. This gives (5) unchanged.

For the restricted occupations permit every starting type and use the same forbidden projections. In Section 2 there use the component $V$ of the label $(zv_\sigma,1)$ inside the labels projecting to $U(z,\sigma)$. It contains all projected labels of trial balls just as before. For each type over $z$ choose a label path to the buffer and cut it at its first entry $a\to b$ into $V$. As before complete from $b$ by a path within $V$. All lengths are uniformly bounded since the number of types and branch choices is finite and the construction is invariant under label translation. For each starting type of the process, prove (6) first for the contribution at one particular type over $z$, using that label path. Its initial section has a lift from each site. The endpoint map to sites over $a$ has uniformly bounded multiplicity, by bounded distance and degree. Thus the stopped occupation comparison goes through with this extra factor. Sum over types to get the bound for their total since truncation by $M$ is subadditive.

More explicitly, use all crossing arrows from each occupied site with label $a$ to the specified label $b$. Their total rate per such site is bounded above and bounded below away from zero. From the arrow head use the one-unit path to the buffer within $V$, choosing uniformly among its finitely many lifts with an independent mark. This retains $K$-invariance. For a stage launch kernel include the sum over possible crossing heads with their rate weights. Its row sum is at most $C p_j$, so its column sum is as well by (1). Both input and launch labels are fixed for each stage, including the preliminary step. The estimates on launch times and the chronological comparison with independent histories in the proof of (7) there now apply verbatim, with rate weights in place of the single crossing rate. This proves (6) uniformly in starting type. Section 3 there applies with the further maximum over that finite type choice.

## 3. Occupation estimates and operator norm

In Section 4 there let $G(z)$ and $B(z)$ take the maximum over the finitely many start types. Thus the number of jumps at projected label $h$ is bounded in expectation by a constant times the sum of $G(hs)$ over a fixed finite set of projected increments $s$ including the identity. The jump size bound remains $G(h^{-1}z)$ by translating to the first coordinate $1$. Hence (8)–(9) there are unchanged up to constants.

For a largest-length crossing with head over $h$, sum the suffix probability over targets over $g$ by reversing and using (1). Specifically, for each head type and target type use the kernel of connections from target to head constrained to projected length at most $|h|$, which is $K$-invariant. Its time-integrated row sum is at most $B(g^{-1}h)$ by translating the target label to first coordinate $1$ and using the same single exemption. Thus the required integrated column sum is at most $C B(g^{-1}h)$. The preceding occupation estimate over the projected tail labels is unchanged. This proves the convolution bound and uniform square summability of $G$.

Finally $G(z)\asymp G(z^{-1})$ follows from reversal and (1), summing over types. Bounded right multiplication still costs at most a fixed factor by lifting the fixed paths with bounded endpoint multiplicity as before. Thus the argument of Section 5 there gives (10) and (11). On each fiber block apply (1) and sum over types to bound both row and column sums by a constant times $p_t(x^{-1}y)$, with $p_t$ taking the maximum over starting types at $1$. Its bound by $G$ and its pointwise convergence to zero follow from the same recovery estimate. The free group convolution norm bound now gives the asserted result.
