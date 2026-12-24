# An operator gap from uniform bounds on the mean population

Use a nonamenable, locally finite graph with a unimodular group of symmetries and finitely many vertex orbits. The directed edges give a strongly connected graph. All directed rates and vertex recovery rates are positive and invariant under the group. Write $N(A)=|A|$, $m_t(A)=\mathbb E^A N(\xi_t)$ and $P_t(x,y)=\Pr^{\{x\}}(y\in\xi_t)$. Norms on the vertices use counting measure.

**Theorem.** If some $0<b\le1\le B<\infty$ satisfy
$$
 b|A|\le m_t(A)\le B|A|\qquad
 (t\ge0,\ A\text{ finite}),\tag{1}
$$
then $\|P_t\|_{2\to2}\to0$ exponentially. In fact at a finite horizon $T$ satisfying (1) just through $T$ we have
$$
 \|P_T\|\ge1\quad\Longrightarrow\quad T\le T_0(b,B)
 \tag{2}
$$
where $T_0$ also depends on the graph, action and rate data, with the same bound on compact positive rate ranges.

In particular at **zero population growth**, each of the following is equivalent to a strict critical operator gap.

* Condition (1).
* Existence of a harmonic function on finite configurations bounded above and below by positive multiples of $N$.
* A constant $\alpha>0$ with $m_t(A)\ge\alpha |A|M(t)$ for all finite $A$ and times, where $M(t)=\max_x m_t(\{x\})$.

Indeed a strict gap gives the harmonic function by [the growth theorem](EIGEN.md), and such a function implies (1) by the semigroup identity. If harmonicity is stated for the generator, localization is valid using pure birth domination. The last condition gives $M(s+t)\ge\alpha M(s)M(t)$. Iteration and zero growth give $M(t)\le1/\alpha$, while submultiplication gives $M(t)\ge1$. Condition (1) implies the last condition immediately. On a common ray of arrow multipliers, zero growth with this gap identifies the global survival threshold by [the sign criterion](SQUEEZE.md). In particular the equivalence holds at that threshold in the present setting by [the directed result](DIRECTED.md).

We adapt the vector argument of [the square diagram proof](HILBERT-GAP.md). Two devices are useful here. Predict a terminal population at a finite horizon, with no limiting eigenmeasure required. To detect spatial variation, average over **many dispersed choices** for the location of an extra site. The linear lower bound then replaces any estimate on pair correlations. A lower bound for singleton starts alone would not justify that step.

## 1. Prediction at a fixed horizon

Pass to the closed unimodular symmetry group $\Gamma$ as in [the square diagram proof](HILBERT-GAP.md). Let $\sigma_i>0$ be the Haar mass of the stabilizer of a vertex in orbit $i$ and let $o_i$ represent this orbit. All second moments of functions of group elements below use Haar measure. Take $\|P_T\|\ge1$, so some nonnegative unit vector $f$ on the vertices has $\|P_T f\|_2\ge1/2$. Write
$$
 F_x(g)=f(gx),\qquad
 h_t(A)=m_{T-t}(A),\qquad
 H_t(A)=\mathbb E^A\sum_{x\in\xi_{T-t}}F_x
 \quad(0\le t\le T).
$$
Then $\|F_x\|_{L^2(\Gamma)}=\sqrt{\sigma_i}\|1_{\Gamma o_i}f\|_2\le\sqrt{\sigma_i}$ for $x$ of type $i$. Put $p_t(A)=H_t(A)/h_t(A)$ for nonempty sets and zero otherwise. All vectors are nonnegative functions and $\|p_t(A)\|\le C$. Constants $C$ may change from line to line, independently of $T,t,f$. Write $\Delta_z$ for the difference of a function between a set containing $z$ and that set with $z$ removed. By additivity in a common diagram,
$$
 0\le\Delta_z h_t(A)\le B,\quad
 0\le\Delta_z H_t(A)\le H_t(\{z\})\quad\text{pointwise},\quad
 \|\Delta_z H_t(A)\|\le C .
$$
The increments of $h_t$ decrease when the other sites increase.

Use $\mathbb E$ for the process started at a uniformly sampled orbit representative. Both $h_t(\xi_t)$ and $H_t(\xi_t)$ are martingales. Set
$$
 \Phi_t(A)=h_t(A)\|p_t(A)\|^2,\qquad
 D_z^t(A)=\|\Delta_z H_t(A)-p_t(A)\Delta_z h_t(A)\|^2,\qquad
 D^t(A)=\sum_{z\in A}D_z^t(A).
$$
At the initial time
$$
 \mathbb E\Phi_0(\xi_0)
 \ge\frac{\min_i \sigma_i}{B k}\|P_T f\|_2^2
 \ge c_0>0,
$$
where $k$ is the number of orbits. Indeed $H_0(\{o_i\})(g)=(P_T f)(g o_i)$.

Let $G$ be the generator with transition rates $q(A,Y)$. The two backward equations give
$$
 (\partial_t+G)\Phi_t(A)=
 \sum_{Y\ne\varnothing}q(A,Y)h_t(Y)\|p_t(Y)-p_t(A)\|^2
 \ge \frac{\min_x d_x}{B}\frac{D^t(A)}{N(A)} .
$$
Here $d_x$ denotes the recovery rate. Use just the recovery transitions on the right, counting zero at the empty set. A singleton has $D^t=0$. All differentiations at fixed states follow by first-step conditioning, and linear pure birth bounds justify integration on every finite time interval. Equivalently one can localize on population size before taking expectations. Since $\Phi_t\le C h_t$ we obtain
$$
 \mathbb E\Phi_t(\xi_t)\ge c_0,\quad
 \int_0^T\mathbb E\frac{D^t(\xi_t)}{N(\xi_t)}\,dt\le C,\quad
 \mathbb E N(\xi_t)^2\le C(1+t).
 \tag{3}
$$
For the last inequality predict $N(\xi_t)$ from earlier times. Each jump has size at most $B$, and the expected total jump rate is bounded by $C$ by (1).

## 2. Dispersion by an auxiliary random walk

Let $Q$ be the symmetric stochastic matrix with weight $1/(2D)$ on each underlying edge, filling the diagonal, where $D$ bounds the degree. Nonamenability gives $\|Q\|\le\rho<1$ by the edge boundary inequality applied to the level sets of the square of a finitely supported function and Cauchy–Schwarz. The matrix is positive semidefinite by laziness. For each $x$ and integer $l\ge1$,
$$
 \left\|\sum_z Q^l(x,z) H_t(\{z\})\right\|_{L^2(\Gamma)}
 \le C\rho^l .\tag{4}
$$
Indeed the function is $g\mapsto(Q^l P_{T-t} f)(gx)$. The norm of $P_{T-t}$ is uniformly bounded by (1) for rows and by weighted mass transport for columns. In detail, the weighted sum of column sums at representatives equals the weighted sum of row sums for the positive unimodular root weights.

Fix finite sets $A,Z$, put $w=Q^l1_A$, and let
$$
 d_z(Z)=h_t(Z\cup\{z\})-h_t(Z).
$$
For $0<\tau\le1$, with $L_v=\{z:w_z>v\}$, integration and diminishing increments give
$$
 \begin{split}
 \sum_z w_z d_z(Z)
 &\ge \int_0^\tau [h_t(Z\cup L_v)-h_t(Z)]\,dv\\
 &\ge b |A|(1-\rho^{2l}/\tau)-B\tau |Z| .\tag{5}
 \end{split}
$$
Indeed $\sum w_z=|A|$ and $\sum(w_z-\tau)_+\le\|w\|_2^2/\tau\le\rho^{2l}|A|/\tau$. This estimate only uses the lower bound in (1) on the level sets.

## 3. Inserting the extra site

Let $1\le t\le T$ and $A=\xi_{t-1}$. Draw one ordinary unit of evolution from $A$ with resulting set $Z$. For each $x\in A$ and $z$ with $Q^l(x,z)>0$ fix a directed path from $x$ to $z$ of length at most $L=L(l)$. Such a bound exists by the finite number of ordered pairs up to symmetry within distance $l$. Let $W_x$ be the result of running from $A\setminus B_L(x)$ on the induced exterior of that ball with the same clocks. Thus $W_x\subseteq Z$.

In a unit of evolution one may force $z$ to be the only site occupied inside $B_L(x)$ at the end, with a fixed probability $q_l>0$. Suppress all incident arrows except prescribed path steps in the first half-unit. Protect the path until time $1/2$, the endpoint throughout, and require each other site in the ball to recover in the second half. Thin to common probability. The exterior under this event has the law of $W_x$. Each $z$ has bounded multiplicity of possible $x$. Conditioning on each event separately therefore gives
$$
 \mathbb E D^t(\xi_t)\ge c_l\,
 \mathbb E\sum_{x\in A,z}Q^l(x,z) D_z^t(W_x\cup\{z\}),
 \qquad c_l>0 .\tag{6}
$$
The joint realization of $Z,W_x$ is only used to estimate the right side.

For $Y=W_x\cup\{z\}$, test the increment against $p_t(Z)$. Equations (4)–(5) will be used on the last two terms in the following inequality, in which $p=p_t(Z)$:
$$
 \begin{split}
 C\sqrt{D_z^t(Y)}+C\|p_t(Y)-p\|
 &\ge \langle p,\ p\Delta_z h_t(Y)-\Delta_z H_t(Y)\rangle\\
 &\ge \|p\|^2 d_z(Z)-\langle p,H_t(\{z\})\rangle.
 \end{split}\tag{7}
$$
This uses nonnegativity and $W_x\subseteq Z$. When $z\in Z$ the lower bound on the scalar increment is just zero.

Sum with weights $Q^l(x,z)$ over $x\in A,z$ and take expectations. We have $\mathbb E\|p\|^2 |A|\ge c_1>0$ uniformly. Indeed (3) gives $\mathbb E\|p\|^2|Z|\ge c_0/B$. Given $A$, $\mathbb E[|Z|^2\mid A]\le C|A|^2$ for nonempty $A$ by pure birth domination. Cauchy–Schwarz with factors $\|p\|\sqrt{|A|}$ and $\|p\| |Z|/\sqrt{|A|}$ proves the claim by (1) and boundedness of $p$. Thus the expected weighted sum on the last line of (7) is bounded below by
$$
 b c_1(1-\rho^{2l}/\tau)-C\tau-C\rho^l
$$
when $\rho^{2l}<\tau$. Choose $\tau$ small and then $l$ large once and for all, making this at least $c_2>0$.

## 4. Summing the cost

The replacement of $p_t(Y)$ by $p_t(Z)$ in (7) is inexpensive for large $A$. The increment bounds and (1) give
$$
 \|p_t(Y)-p_t(Z)\|\le
 C\min\{1,(1+|Z\setminus W_x|)/(1+|Z|)\}.
$$
Conditionally on $A$, $\mathbb E |Z\setminus W_x|\le C_l$ since all additional successful paths either start in the fixed ball or have a last exit arrow during one unit of time. Sum all such arrow intensities and use the bounded singleton means. Also $|Z|$ dominates a binomial count with $|A|$ trials of probability $e^{-\max_x d_x}$ from sites with no recovery. Splitting at half that binomial mean and using the lower-tail bound gives
$$
 \mathbb E[\|p_t(Y)-p_t(Z)\|\mid A]\le C_l/(1+|A|).
$$
Consequently the total expected replacement cost in (7) is at most $C_l\Pr(\xi_{t-1}\ne\varnothing)$. The other term is bounded by $C_l\sqrt{\mathbb E D^t(\xi_t)}$ by Cauchy–Schwarz, (1) and (6).

Uniformly over the rate range, for any fixed $J$ the integral over $[0,T]$ of $\Pr(1\le |\xi_s|\le J)$ is bounded by a constant depending on $J$. Indeed from any such state there is probability at least $\varepsilon_J>0$ of extinction within one unit. Integrate the probability of extinction in $(s,s+1]$, which costs at most one in total. By (1) the probability of size greater than $J$ is at most $B/J$. Choose $J$ so large that $C_l B/J<c_2/4$. Apart from a set of $t$ of bounded length the replacement cost is therefore less than $c_2/2$. This proves
$$
 \mathbb E D^t(\xi_t)\ge c_3>0
$$
throughout $[1,T]$ except on this exceptional set.

Since $D^t\le C N$, Cauchy–Schwarz and (3) now give
$$
 \mathbb E\frac{D^t(\xi_t)}{N(\xi_t)}
 \ge\frac{(\mathbb E D^t(\xi_t))^2}{\mathbb E[D^t(\xi_t) N(\xi_t)]}
 \ge \frac{c_4}{1+t}
$$
outside that set. The integral contradicts (3) when $T$ is sufficiently large, proving (2). At any one time with $\|P_T\|<1$ use submultiplication to conclude exponential decay.
