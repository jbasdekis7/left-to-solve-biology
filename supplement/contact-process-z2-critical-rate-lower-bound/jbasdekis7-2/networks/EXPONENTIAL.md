# Exponential convergence of normalized means through zero growth

Consider the directed finite-orbit process of [the growth theorem](EIGEN.md), with its notation $r=r_p$, $h=h_p$, $S_t=S_t^p$, $P_t=P_t^p$ and $N(A)=|A|$. Use any compact set of positive parameters satisfying
$$
 \|P_T\|_{2\to2}^2<\min(1,e^{rT})\quad\text{for some }T=T(p)>0 .\tag{1}
$$
In particular there is such a neighborhood about every zero-growth point with $\|P_T\|<1$. Set $U_t=e^{-rt} S_t$. We have $U_t h=h$, $\alpha N\le h\le N$, and uniformly
$$
 M(t)=\sup_x S_tN(\{x\})\le C e^{rt},\qquad
 \|P_t\|\le C e^{(\min(r,0)/2-\kappa)t}\quad(\kappa>0) .\tag{2}
$$
The second bound follows by submultiplication and a finite open cover as in the growth proof.

Let $f$ be spatially invariant with $|f|\le C N$. Suppose for **disjoint** finite sets $A,B$,
$$
 |f(A\cup B)-f(A)-f(B)|\le \langle 1_A,K 1_B\rangle
 \quad\text{with } K\ge0\text{ entrywise},\quad\|K\|\le C .\tag{3}
$$
Then for some $a_p(f)$ and uniform $C',\eta>0$,
$$
 \boxed{\displaystyle
 |U_t f(A)-a_p(f)h(A)|\le C'e^{-\eta t} h(A).} \tag{4}
$$
Uniformity holds for all tests with common bounds. This includes $N$, all the vertex-type counts, the recovery and arrow tests of [the growth theorem](EIGEN.md) and the variance rate of $h$ by [the path limit proof](WINDOW.md). It improves the power averaging estimate for these observables under (1).


## 1. A second moment with one marked site

Define
$$
 L_t(x,y)=\mathbb E^{\{x\}}\big[(1+N(\xi_t))1_{\{y\in\xi_t\}}\big].
$$
Writing $\mathcal A$ for adjacency of the underlying graph,
$$
 L_t \le (1+M(t))P_t
      +C\int_0^t M(t-s) P_s(I+\mathcal A)P_{t-s}\,ds \tag{5}
$$
entrywise. To see this, predict $N(\xi_t)$ and $1_{\{y\in\xi_t\}}$ by conditional expectation up to time $t$. At a change of site $z$ at time $s$ the respective prediction jumps have absolute values bounded by $M(t-s)$ and $P_{t-s}(z,y)$ by additivity. The expected intensity of changes of $z$ is bounded by $C[P_s(I+\mathcal A)](x,z)$, counting recoveries and arrows into $z$. The martingale product formula gives (5). Finite-time moments and the localization needed here follow by linear pure birth domination.

Write $r_+=\max(r,0)$, $r_-=\min(r,0)$. Equation (2) gives
$$
 \|L_t\|\le C(1+t)e^{(r_++r_-/2-\kappa)t},\qquad
 e^{-rt}(\|L_t\|+\|P_t\|)\|P_t\|\le C e^{-\kappa t}.\tag{6}
$$
The second bound uses $r_++r_-=r$.

## 2. Giving an existing set priority

Let $l_t,U_t^{\rm top}$ be the infimum and supremum of $U_t f/h$ on nonempty finite sets, and $D_t=U_t^{\rm top}-l_t$. The intervals are nested since $U_t h=h$. They are bounded, so choose $a$ in their intersection. Put
$$
 g_t=U_t(f-ah),\qquad |g_t|\le D_t h .
$$
The function $g_0$ satisfies (3), with a possibly larger kernel $K_0$, because $h$ has that property by Section 2 of [the growth proof](EIGEN.md). We claim there is a nonnegative matrix $Q_t$ such that for every site $x$ and every finite set $B$ not containing $x$,
$$
 \begin{split}
 |g_t(B\cup\{x\})-g_t(B)-g_t(\{x\})|&\le\sum_{y\in B}Q_t(x,y),\\
 \|Q_t\|&\le C\left(e^{-\kappa t}+\int_0^t e^{-\kappa s}D_{t-s}\,ds\right).
 \end{split}\tag{7}
$$

Use two independent processes $B_s$ and $Y_s$ started at $B$ and $\{x\}$. Maintain an extra set $X_s\subseteq Y_s$ disjoint from $B_s$ with $X_0=\{x\}$. Use the diagram of $Y$ for $X$, suppressing births into $B_s$. Whenever $B_s$ gains a site currently in $X_s$, remove it from $X_s$. Then $B_s\cup X_s$ has exactly the contact-process law from the union, by checking the rates into vacant sites and the recovery rates. The process $B_s$ has its own unmodified dynamics throughout.

At time $t$ the expectation of the interaction of $B_t,X_t$ in $g_0$, multiplied by $e^{-rt}$, is bounded in absolute value by
$$
 e^{-rt} [P_t K_0^\top P_t^\top 1_B](x).
$$
Indeed apply (3), enlarge $X_t$ to $Y_t$ in the bound, and use independence and the singleton union bound. After subtracting $g_t(B)$, it remains to compare $e^{-rt}\mathbb E g_0(X_t)$ with $g_t(\{x\})$.

Apply the backward equation to $e^{-rs}g_{t-s}(X_s)$. Only the suppressed births and the removals caused by $B_s$ remain in its drift. The absolute value of each change before the discount is at most $2 D_{t-s}(1+|X_s|)$, using the bound on $g_{t-s}$ on the two sets. Crucially the size here is that of the **extra** population. The rate of these corrections is at most $C\langle1_{X_s},\mathcal A 1_{B_s}\rangle$. Replacing $X_s$ by $Y_s$ in the estimate and using independence bounds the absolute integrated expected drift by
$$
 C\int_0^t e^{-rs}D_{t-s}
       [L_s\mathcal A P_s^\top 1_B](x)\,ds .
$$
The backward equation on finite sets follows by first-step conditioning, with every integral on a bounded time interval dominated using the second moment of a pure birth process. Adding the two kernel bounds and using (6) proves (7).

## 3. A contraction with memory

Fix a vertex orbit with representative $o$. From each nonempty $A$ choose $n$ distinct sites in this orbit, with $c_0 |A|\le n\le |A|$, each reachable from $A$ by a directed path of uniformly bounded length. This follows by mapping each start to one nearby site in the orbit and using bounded degree for multiplicities. For time $u\ge1$ use the individual isolation events of [the averaging proof](RATES.md). On a chosen path suppress all incident arrows except prescribed steps in consecutive slots of the first half-unit. Protect the path from recovery up to the half-unit, protect the endpoint throughout, and require every other path site to recover in the next half-unit. Maintain the arrow restrictions until $u$. Thin the event to common probability $q_u=e^{(r-C_0)u}$ using a sufficiently large fixed $C_0$. No independence among the events is required.


Write $Z=\xi_u^A$ and $I$ for the set of successful endpoints. Conditional on one event at $x$, $Z$ contains $x$ and its remaining sites are dominated by an unconditioned process from $A$, since the path is isolated and the exterior clocks are independent of the event. Peel off the sites of $I$ one by one using (7). The expected sum of errors is at most
$$
 q_u\sum_{x\ {\rm chosen}}[Q_t P_u^\top1_A](x)
 \le q_u\sqrt{n|A|}\,\|Q_t\|\|P_u\|.
$$
Hence, with $\delta=e^{-ru}q_u=e^{-C_0u}$,
$$
 g_{t+u}(A)= e^{-ru}\mathbb E g_t(Z\setminus I)
         +n\delta g_t(\{o\})+O(\delta |A| e^{-\kappa u}\|Q_t\|).
$$
The same equation holds with $h$ on both sides and $1$ in place of $\|Q_t\|$ in the error, by (3) for $h$.

The upper and lower endpoints of $g_t/h$ are $b=U_t^{\rm top}-a$ and $d=l_t-a$, both of modulus at most $D_t$. Subtract $b$ times the equation for $h$ to bound $g_{t+u}/h$ above, and $d$ times to bound it below. The remaining-set terms have the favorable signs. The two singleton gains $b h(\{o\})-g_t(\{o\})$ and $g_t(\{o\})-d h(\{o\})$ are nonnegative and sum to at least $\alpha D_t$. Their common factor $n\delta/h(A)$ is at least $c_0\delta$. Taking the range across $A$ gives
$$
 D_{t+u}\le (1-c_1\delta)D_t+
 C_1\delta e^{-\kappa u}
 \left(D_t+e^{-\kappa t}+\int_0^t e^{-\kappa s}D_{t-s}\,ds\right).\tag{8}
$$
All constants are independent of $u\ge1$.

Fix $u$ sufficiently large that $C_1 e^{-\kappa u}(2+2/\kappa)<c_1/2$, taking $0<c_1\le1$. Choose $0<\eta<\kappa/2$ with $e^{-\eta u}\ge1-c_1\delta/2$. The bound $D_t\le C_2 e^{-\eta t}$, with $C_2\ge1$ large enough on $[0,u]$, propagates by (8) successively on intervals of length $u$, using
$$
 \int_0^t e^{-\kappa s}e^{-\eta(t-s)}\,ds\le (2/\kappa)e^{-\eta t}.
$$
This proves (4) and identifies $a=a_p(f)$. Equation (7) now also gives $\|Q_t\|\le C e^{-\eta t}$.

## 4. A Poisson equation and averaged increments

Suppose in addition $f$ has bounded one-site changes. Define
$$
 R_f(A)=\int_0^\infty U_t(f-a_p(f)h)(A)\,dt .
$$
By (4), $|R_f|\le C h$. Integrate the semigroup identity or use the finite list of updates at each state to get
$$
 (G_p-r)R_f= -f+a_p(f)h. \tag{9}
$$
Here is a useful strengthening. Let $e$ enumerate the occupied-source updates at $A$, including blocked arrows, with rates $q_e$ and state changes written as $\Delta_e$. There are uniform constants $C,\sigma>0$ such that
$$
 \sum_e q_e(A)\exp(\sigma|\Delta_e R_f(A)|)\le C |A| .\tag{10}
$$

Indeed each one-site change of $g_t$ is uniformly bounded by coupling from the extra site and using $e^{-rt}M(t)\le C$. At any changed site $x$, equation (7) bounds its absolute value also by $C e^{-\eta t}+[Q_t1_A](x)$, whether a birth or a recovery takes place. At most $D+1$ updates have the same target, and rates are uniformly bounded. Therefore
$$
 \sum_e q_e|\Delta_e g_t(A)|^2\le C e^{-2\eta t}|A|.
$$
For every integer $k\ge2$ use the uniform one-site bound for the other $k-2$ powers, and Minkowski's inequality to get
$$
 \left(\sum_e q_e|\Delta_e R_f(A)|^k\right)^{1/k}
 \le C|A|^{1/k}\int_0^\infty e^{-2\eta t/k}\,dt
 \le C' k |A|^{1/k}.
$$
The first moment follows by Cauchy–Schwarz. Summing the exponential series proves (10). We only assert an average over the available updates. Uniform pointwise boundedness of the changes of the infinite integral is unnecessary.
