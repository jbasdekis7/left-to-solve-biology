# Directed rates with a hyperbolic quotient

Keep the graph, group action and quotient from [the hyperbolic quotient theorem](HYPER-QUOTIENT.md), abbreviated H. Allow a strongly connected invariant orientation, including edges carrying arrows in both directions. Let each ordered edge have rate $\lambda a(x,y)$ with arbitrary positive invariant $a$ on these edges, and allow positive invariant recovery rates $d(x)$. The reversed process uses the transposed arrow rates.

Then H (1) holds at and beyond the global survival threshold $c$ for these directed rates. Moreover $c$ is the unique rate of zero exponential population growth. In particular the hypotheses of [the directed scaling theorem](WINDOW.md) hold at every parameter of zero growth in this class. The forward and reversed survival thresholds agree.

We supply the details changed from H. Write $F_{z,i}$ for a label fiber, and $w_i$ for the positive mass-transport weights, normalized to sum to one, as in [the finite-orbit transfer](LARGE.md) (1). Use $P_t$ for the connection kernel, so that $P_t^\top$ is the kernel of the reverse process.

## 1. A finite threshold

For every pair of types $i,j$ and every element $s$ of length at most one in the quotient, take a fixed directed path of labels from $(1,i)$ to $(s,j)$. Such paths exist by strong connectivity and have a common length bound $L$. Translate in the quotient and lift each path from a given site by taking a uniformly random available edge at each step. By the transfer identity on the endpoint kernel its row sum is one and its column sum is $w_i/w_j$. For finite $A$ put
$$
 m(z)=\max_i |A\cap F_{z,i}|/w_i .
$$
The set $N_L^+(A)$ of all sites reachable from $A$ by at most $L$ directed steps has
$$
 |N_L^+(A)\cap F_{z,j}|\ge w_j\max_{|y^{-1}z|\le1}m(y).
$$
Indeed the image of each corresponding part of $A$ has at least the row mass divided by the column bound.

Nonamenability of the quotient gives $\kappa>1$ such that summing over $j,z$ and integrating over the level sets of $m$ gives
$$
 |N_L^+(A)|\ge\kappa\sum_z m(z)\ge\kappa |A| .
$$
At time $\lambda^{-1/2}$ the chance of following a specified directed path of length at most $L$ tends to one uniformly as $\lambda\to\infty$. Suppress recoveries along the path and prescribe its arrows in consecutive slots. Thus for sufficiently large $\lambda$ the expected population at that time exceeds $(1+\eta)|A|$ for a fixed $\eta>0$ and every nonempty $A$. Iteration gives exponential growth.

The rate where singleton susceptibilities first diverge is therefore finite. It is positive by branching domination. It agrees with the survival threshold by [the critical potential argument](GROWTH.md) §1. That argument uses additivity, bounded-time reachability of each type and a positive lower bound on the recoveries, all valid here. In the supermartingale calculation take the total recovery loss weighted with $d(x)$ and the birth increments weighted with $a(x,y)$, giving the same inequality. By mass transport the weighted averages of the forward and reverse singleton means coincide at every time. Thus the divergence thresholds agree. The growth rates also coincide and are zero at $c$ by divergence, negative growth below and continuity from [the growth proof](EIGEN.md) §1.

## 2. Projected moments

Run H §§1–3 for each of the two processes, allowing different codes and buffers. Take sufficiently close exponents $d_-,d_+$ to each process's respective $d_*$ in the sense of H §1, using $\delta=1/10$ for both but choosing the two pairs separately. Subcritical integrability for each direction is already proved. Directed paths between any two labels at bounded quotient distance have a uniform length bound. Moreover every single edge has a directed return path of uniformly bounded length by the finite number of ordered edge orbits.

In H §2, reserve inside $zU$ the labels from which there is a directed path within $zU$ to the buffer label $(zv_z,1)$. Every trial ball projects with types into this reserved part. Indeed, enlarge the fixed margin $lR_*$ in choosing the buffer to include a directed return path for every step of each ball. From each vertex of a ball one can then return to the center without leaving $zU$, and by previous successful trials all the way to the buffer. The margin remains fixed since the return to earlier centers uses those centers' own balls. Cut the initial directed label path from a type over $z$ on first entering the reserved part. By definition a directed path onward to the buffer is then available internally. Its length can be bounded uniformly since all choices up to label translation are from a finite list. The outside clocks, crossing arrows and internal clocks have exactly the independence needed in the launch argument. If types have different recovery rates use uniform positive lower bounds for the relevant finite-time forcing probabilities, including the post-hit lifetime estimate in H §3.

Write $G_+,G_-$ and $B_+,B_-$ for the two projected occupation estimates of H §3, at a common $\lambda<c$ near $c$. Use $L'=\max(\|G_+\|_2,\|G_-\|_2,1)$ in the second moment argument and H (6). In the first-maximum split, a reversed and translated suffix now uses the other process. Thus
$$
 G_+(g)\le B_+(1)1_{\{g=1\}}+
 C\sum_h\sum_{|s|\le l}B_+(hs)B_-(g^{-1}h)
$$
and similarly with signs exchanged. Consequently $L'\le C(L')^{6\delta/(1+\delta)}$ and H (7) holds for both processes.

## 3. Susceptibility and operator estimates

Let $\nu_{\lambda,+},\nu_{\lambda,-}$ be the integrated singleton laws of H §4 for the two processes, each divided by the maximum singleton susceptibility of the **opposite** process, giving the same singleton bounds as there. At $c$ take subsequential vague limits. The forward harmonic function $h$ is represented by $\nu_{c,-}$.

For $\nu_{\lambda,+}$ the martingale argument H (9) gives the pair bound
$$
 C\int_0^\infty (P_t^c)^\top P_t^c\,dt
 \le C'\mathcal G_c^\top\mathcal G_c
$$
entrywise, with $\mathcal G_c$ the forward integrated operator. The constant includes the upper bound on recovery rates since $P_t^c\le(\sup_x d(x))\mathcal G_c$. Indeed sums of forward singleton occupation probabilities at a fixed site are reverse singleton means. For $\nu_{\lambda,-}$ reverse both factors. Both bounding matrices have square-summable rows by convolution of the two projected bounds. Thus H (10) holds for $\nu_{\lambda,+}\otimes\nu_{c,-}$ by evolving and isolating in the forward process. In the final identity of H §4 the recovery increments are multiplied by $d(o_i)$ on the right, and $X_\lambda$ denotes the maximum reverse susceptibility. This proves H (8) for it and hence for the comparable forward susceptibility.

In H §5 apply the directional and level-set estimates to the forward $G_+$. The original integrated block for $x,y$ has row bound $G_+(x^{-1}y)$ and column bound $G_-(y^{-1}x)\le C G_+(x^{-1}y)$ by reversal, transfer and summing over finitely many types. Hence H (11) follows as before. Insert extra arrows with the directed rate matrix. In the final Cauchy–Schwarz estimate use $(P_s^v)^\top f$ and $P_{t-s}^v g$ with the same recovery-factor correction for both. The conclusion H (1) follows.

At $c$, now of zero growth and satisfying the operator test, [the strict derivative result](EIGEN.md) gives strictly positive derivative of the growth rate with respect to $\lambda$. By monotonicity this implies positive growth at every $\lambda>c$. This proves the assertions.
