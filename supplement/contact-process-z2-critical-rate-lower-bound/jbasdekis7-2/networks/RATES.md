# A power rate for critical averaging and computable amplitudes

Assume the hypotheses and notation of [the population limit theorem](YAGLOM.md). For each $f=N,L,\Gamma$ there are $C,\gamma>0$ with
$$
 \sup_{A\ne\varnothing}
 \left|\frac{\mathbb E_c^A f(\xi_t)}{h(A)}-a_f\right|
 \le C(1+t)^{-\gamma} ,\qquad
 a_N=m,\quad a_L=l,\quad a_\Gamma=v .\tag{1}
$$
The constants are computable given the maximum degree $D$, number of types $k$, a numerical upper bound on $c$ and a strict bound $\|P_T\|_{2\to2}\le b<1$ at a specified positive time. When $c$ is computable and finite graph balls at the representatives are available, $m,l,v$ and $h$ on finite sets are computable as well. These hypotheses hold with the graph data of [the nonunimodular criterion](QUASI.md).

## 1. A fixed-site isolation event

We refine Section 3 of the population proof. Isolation needs only a bounded spatial region over a long time. The expected interaction with other sites will be small by operator decay.

Retain the choices of distinct $y$ in one orbit from a starting set $A$, in number $n\ge|A|/C_0$. For a real $s\ge1$, isolate each chosen $y$ by the event $E_y$ that all arrows incident to its radius-$k$ ball are suppressed throughout $[0,s]$, except the prescribed path arrows in slots in the first half-unit. Forbid recoveries on the path during that half-unit and protect $y$ throughout. Require all other sites in the ball to recover in the next half-unit. Choose the path of length at most $k-1$ as in the population proof. By additional independent thinning make the event probabilities a common $p_s=e^{-C_1s}$ for a sufficiently large fixed $C_1>0$. The events for distinct sites need not be mutually compatible.

For example let $V=\sum_{j=0}^kD^j$, use $C_0=V$, take slots of length $1/(2k)$ and write $1/D\le c\le U$. A lower bound on each unthinned probability is
$$
 e^{-sV(1+2DU)}(1+2kD)^{-k}3^{-V} .
$$
The exponential accounts for all suppressions, each required arrow has probability at least $1/(1+2kD)$ and each requested recovery at least $1/3$. Thus one may take $C_1=V(1+2DU)+k\log(1+2kD)+V\log 3$.

Let $Z=\xi_s^A$ and $I=\{y:E_y\text{ occurs}\}$. For each $y$ separately the conditional law outside its ball is dominated by the ordinary process from $A$. The ball contains only $y$ at time $s$. Hence for any nonnegative bounded matrix $Q$,
$$
 \mathbb E\sum_{y\in I}\sum_{z\in Z\setminus\{y\}} Q(y,z)
   \le p_s\|Q\|\,\|P_s\|\sqrt{n|A|}.
$$
This uses Cauchy–Schwarz over the selected $y$, exactly as in the population proof. We used the entire matrix and the norm of $P_s$.

## 2. The rate

For explicit bounds set $a=(D+1)^{1-k}$, $0<b<1$, $\kappa=-\log(b)/T$ and $C_2=e^{DUT}/b$. By submultiplication
$$
 \|P_s\|\le C_2 e^{-\kappa s},\quad
 I_0=C_2^2/(2\kappa),\quad K_0=(1+DU)I_0,\quad
 \alpha=\min(1,a^2/K_0).
$$
Here $I_0$ bounds the integral in the population proof and $K_0$ bounds $\|K\|$. Thus (5) there holds with this $\alpha$. Use $B=20(1+DU)$ as a common bound on the absolute jump sizes of $N,L,\Gamma$. In (7) there one may take
$$
 Q=B(\mathrm{Id}+K+\mathcal A K+K\mathcal A)
$$
by the bounds in Section 2 there. Here $\mathrm{Id}$ is the identity matrix and $\mathcal A$ is adjacency. Consequently
$$
 \|Q_t\|\le C_3=
 B\left[C_2^2(1+(1+2D)K_0)+C_2^2+K_0/\alpha\right]
$$
by (6) and the disjoint-label coupling.

Let $W_t=U_t-d_t$ be the width of the ratio interval in Section 3 of the population proof. It is nonincreasing and $0\le d_t\le U_t\le B_*=2/\alpha$. Repeating the upper and lower inequalities with the isolation event at time $s$ and subtracting gives
$$
 W_{t+s}\le (1-p_s a/V) W_t+
 C_4 p_s e^{-\kappa s},
 \qquad C_4=2(C_3+B_*K_0)C_2/\alpha .
$$
Indeed the main singleton corrections have sum $h_o W_t$ with $h_o\ge a$. Each of the two errors is bounded by $p_s(C_3+B_*K_0)\|P_s\|/\alpha$. Iteration gives the explicit estimate
$$
 W_t\le B_* \exp\left(-p_s(a/V)\lfloor t/s\rfloor\right)
        +(V/a) C_4 e^{-\kappa s}\qquad(s\ge1). \tag{2}
$$
Taking $s=\max(1,\log(1+t)/(2C_1))$ gives (1), for example with $\gamma=\kappa/(2C_1)$. To see that the prefactor is effective, when $s>1$ and $t\ge2s$ the exponent in the first term has magnitude at least $a C_1 t/(V\sqrt{1+t}\log(1+t))$. For $t\ge1$ this lower bound is at least $a C_1(1+t)^{1/4}/(8V)$ since $\log x\le4x^{1/4}$. Multiplying the exponential by $(1+t)^\gamma$ has a computable maximum by elementary calculus. For the remaining bounded times use $W_t\le B_*$. In practice one can simply choose $s$ and then $t$ in (2).

## 3. Computing the constants

For $f=N$, write $M_t^*=\max_x\mathbb E_c^{\{x\}}N(\xi_t)$. Since $\max h_x=1$, (2) bounds $|M_t^*-m|$ by $W_t$. Moreover $M_t^*\ge1$ by harmonicity. Thus
$$
 \left|\frac{\mathbb E_c^A N(\xi_t)}{M_t^*}-h(A)\right|\le 2 W_t |A|.
$$
All finite-time mean populations at computable $c$ are effectively approximable using integer times, finite boxes and the ordered-walk error bound. This determines $m$ and $h$ to any prescribed precision.

Now compute $L$ and $\Gamma$ on finite configurations from $h$ and the neighboring graph data. Their finite-time expectations from any singleton are effectively approximable as well. Indeed the absolute error from restricting paths to a graph ball is at most $B$ times the expected number of missing sites by the bounded one-site changes. For a radius-$R$ ball about the start this last expectation is at most $\sum_{j>R}(DUt)^j/j!$. The restricted law is computable by a finite matrix exponential. The maximum over singleton starts of each of these two expectations differs from the corresponding $a_f$ by at most $W_t$ by (1)–(2) and $\max h_x=1$. This yields $l,v$ and all amplitudes in the population theorem.
