# Scaling limits on directed networks across the zero-growth surface

Use the strongly connected, finite-orbit contact process of [the growth theorem](EIGEN.md). The rates $p$ include a positive recovery rate at each vertex type and a positive arrow rate on each ordered edge orbit. Assume
$$
 r_{p_*}=0,\qquad \|P_{t_0}^{p_*}\|_{2\to2}<1
 \quad\hbox{for some }t_0>0.
$$
The norm is on counting measure. Examples include [directed hyperbolic networks with unimodular symmetries](HYPER-EIGEN.md) under the hypotheses there and [groups with infinitely many ends](ENDS.md). No symmetry between the forward and reverse dynamics is required. We use the eigenfunction $h_p$ with maximum singleton value one. In a compact neighborhood of $p_*$ the growth theorem gives
$$
 S_t^p h_p=e^{r_pt}h_p,\qquad
 \alpha N\le h_p\le N,\qquad N(A)=|A| .
$$
Fix a nonempty finite start $A$ and write $h_*=h_{p_*}(A)$ and $B=\int_0^\infty N(\xi_t)\,dt$. Let $p=p_T$ follow **any** sequence with
$$
 p_T\longrightarrow p_*,\qquad Tr_{p_T}\longrightarrow\beta\in\mathbb R .
$$
In particular the displacement along the critical surface can be much larger than $1/T$.

There are constants $m,v>0$, specified in Section 1, such that for $s>0$ and $W(s)=(v/2)\int_0^s e^{\beta u}\,du$,
$$
 T\Pr_p^A(N(\xi_{sT})>0)\longrightarrow h_* e^{\beta s}/W(s),\qquad
 \mathcal L_p^A(N(\xi_{sT})/T\mid N(\xi_{sT})>0)
 \Longrightarrow\operatorname{Exp}(\text{mean }mW(s)). \tag{1}
$$
For $q>0$ the infinite-horizon field satisfies
$$
 T\,\mathbb E_p^A[1-\exp(-qB/T^2)]
 \longrightarrow (h_*/v)(\beta+\sqrt{\beta^2+2vmq}). \tag{2}
$$
As $p\to p_*$ through either side of the zero-growth surface,
$$
 |r_p|\mathbb E_p^A B\longrightarrow h_*m\quad(r_p<0),\qquad
 \Pr_p^A(B=\infty)/r_p\longrightarrow 2h_*/v\quad(r_p>0). \tag{3}
$$
Section 4 strengthens (1) to convergence of paths, including all vertex-type counts. This extends [the one-parameter calculation](YAGLOM.md) by moving the eigenfunction with the rates. It uses no approximation of the trajectory by an entropy estimate at a fixed parameter.


## 1. Averaging at a moving parameter

For jump rates $q_p(C,D)$ put
$$
 \Gamma_p(C)=\sum_D q_p(C,D)(h_p(D)-h_p(C))^2,
 \qquad N_j(C)=|C\cap j|
$$
for a vertex orbit $j$. For $f_p=N,N_j,\Gamma_p$ we have
$$
 \frac{e^{-r_p t}S_t^p f_p(C)}{h_p(C)}\longrightarrow a_p(f_p) \tag{4}
$$
uniformly in nonempty finite $C$ and $p$ in this compact neighborhood. The limits are continuous in $p$. Put $m=a_{p_*}(N)$, $m_j=a_{p_*}(N_j)$ and $v=a_{p_*}(\Gamma_{p_*})$.

Indeed the one-site changes of $h_p$ are bounded by one. In Section 3 of [the growth proof](EIGEN.md) the recovery and arrow tests sum nonnegative increments of $h_p$, each at most one. The sum of the decreases of old summands caused by adding a site is bounded, and each decrease is bounded by a pair mass for the eigenmeasure. The same bounds with factor two hold after squaring increments, since $|a^2-b^2|\le2|a-b|$ on $[0,1]$. Bounded rates and the same bounded number of new terms give the one-site and interaction bounds there for $\Gamma_p$. For $N_j$ one uses only the diagonal interaction. Thus the proof of the uniform ratio limit in that section applies, including continuity by a fixed finite-time approximation. Alternatively for $N_j$ and $\Gamma_p$ the required continuity on each finite configuration follows directly from that of $h_p$ and the rates, and linear growth gives domination at a fixed time.

The limiting constants are positive. For $N_j$ this follows from domination of $L_{p,j}$, the recovery test in [the derivative formula](EIGEN.md). For $\Gamma_p$ put $L_p=\sum_j L_{p,j}$. If $d_0>0$ is a common lower bound for recovery rates, then
$$
 S_t^p\Gamma_p\ge d_0(S_t^p L_p)^2/(S_t^p N)
$$
on nonempty starts by Cauchy–Schwarz, first in sites and then in expectation. Apply the strict recovery derivatives and (4). In particular there are a fixed $U>0$ and $\gamma>0$ such that, shrinking the neighborhood if needed,
$$
 \mathbb E_p^C\int_0^U\Gamma_p(\xi_t)\,dt\ \ge\ \gamma h_p(C). \tag{5}
$$
Use (4) on a fixed unit interval starting at a sufficiently large time.


## 2. A uniform survival estimate

Let $\theta_p(t)$ be the largest singleton survival probability up to time $t$. For any fixed $K_0<\infty$,
$$
 \theta_p(t)\le C/(1+t)\qquad (|r_p|t\le K_0). \tag{6}
$$
Start from a singleton and write $H_s=h_p(\xi_s)$ and $Z_s=e^{-r_ps}H_s$. This is a nonnegative martingale with predictable quadratic variation $\int_0^s e^{-2r_p u}\Gamma_p(\xi_u)\,du$. The identities follow by localization and pure birth domination on finite horizons. Stop at $\sigma$, the first extinction or $H_s\ge K$, with $K>1$. The maximum overshoot is one. Optional stopping at $\sigma\wedge t$ gives
$$
 \Pr_p(\sigma\le t,\ H_\sigma\ge K)\le C/K,\qquad
 \mathbb E_p\int_0^{\sigma\wedge t}\Gamma_p(\xi_u)\,du\le C(K+1),
$$
using $Z_{\sigma\wedge t}^2\le e^{K_0}(K+1) Z_{\sigma\wedge t}$.

Apply (5) on disjoint blocks $[iU,(i+1)U]\subset[0,t]$ on the event $iU<\sigma$. The only possible excess beyond the stopped integral comes from the remainder of the block containing $\sigma$. Its expectation is at most $C_U\mathbb E_p[H_\sigma;\sigma\le t]\le C'$ by the strong Markov property, $\Gamma_p\le C H$ and the eigenfunction identity. Consequently
$$
 \sum_{(i+1)U\le t}\mathbb E_p[H_{iU};iU<\sigma]\le C(K+1).
$$
For large $t$ some block start in $[t/3,2t/3]$ has expectation at most $CK/t$ in this sum. Condition there. The contribution of paths already stopped is at most $C/K$. For the rest use additivity and $N\le H/\alpha$ to get
$$
 \theta_p(t)\le C/K+(CK/t)\theta_p(t/3).
$$
The block start may depend on the type but the bounds are uniform. Take $K=\epsilon t$ with $3C\epsilon<1/2$ and iterate after multiplying by $t$. Smaller times still satisfy the same bound on $|r_p|t$, proving (6).


## 3. Scalar laws and infinite time

For $p=p_T$ and $f_p$ as in (4), write $a=a_{p_*}(f_{p_*})$. At each $s>0$,
$$
 \mathbb E_p^A|f_p(\xi_{sT})-aH_{sT}|\longrightarrow0. \tag{7}
$$
To verify this, condition at $sT-u$ for fixed $u$. By (4) the absolute conditional mean of the difference is at most $e^{r_p u}H_{sT-u}(\epsilon(u)+|a_p(f_p)-a|)$ with $\epsilon(u)\to0$. The conditional variance is at most $C_u N(\xi_{sT-u})$. Indeed predict the terminal difference by its conditional expectation. The prediction jumps are bounded by the one-site bound times the largest singleton mean over the remaining horizon. Its expected integrated jump intensity is bounded by $C_u$ times the starting size. Therefore the centered part in (7) costs at most
$$
 C'_u\sqrt{\Pr_p^A(N(\xi_{sT-u})>0)\,\mathbb E_p^A N(\xi_{sT-u})},
$$
which tends to zero by (6), additivity and the mean bound. Take $u$ large after the limit in $T$. The expectations in (7) are uniformly bounded on each $0\le s\le S$, so the errors vanish also in the integral over $s$.

For $z,q\ge0$ let $u_q(s;z)$ solve
$$
 u'=\beta u-vu^2/2+qm,\qquad u(0)=z .
$$
Then
$$
 T\mathbb E_p^A\left[1-\exp\left(-zH_{sT}/T-\frac{q}{T^2}\int_0^{sT}N(\xi_t)\,dt\right)\right]\longrightarrow h_*u_q(s;z). \tag{8}
$$
Use the time-dependent test given by the exponential inside (8) with $z$ replaced at time $t$ by $U(t)=u_q(s-t/T;z)$ and the integral stopped at $t$. Divide its drift by the test and multiply by $T^2$. Taylor expansion with bounded jumps yields
$$
 [u'_q(s-t/T;z)-Tr_pU(t)] H_t+\tfrac12 U(t)^2\Gamma_p(\xi_t)
 -qN(\xi_t)+O(N(\xi_t)/T).
$$
By (7) and the equation for $u_q$ the integrated expected drift multiplied by $T$ vanishes. The initial value gives (8).

For $q=0$ the solution is $u_0(s;z)=z e^{\beta s}/(1+zW(s))$. Sending $z\to\infty$ in the limit gives the survival lower bound in (1). For the upper bound condition at $(s-d)T$ with $0<d<s$. By (6) the chance of continuation is at most $C_d H_{(s-d)T}/T$. Write $Y=H_{(s-d)T}/T$ and use
$$
 \min(1,C_dY)\le 1-e^{-zY}+C_d Y e^{-zY},
 \qquad Y e^{-zY}\le (2/z)(1-e^{-zY/2}).
$$
Use (8), send $z\to\infty$ and then $d\downarrow0$. This proves (1) for survival. Dividing (8) at $q=0$ by the scaled survival probability gives the exponential law for $H_{sT}/T$ conditional on survival. Equation (7) transfers this to $N$.

For (2), replacing the integral to infinity by that to $sT$ costs at most the scaled survival probability at $sT$. When $\beta>0$ that bound does not vanish as $s\to\infty$. Instead bracket the field by (8) with $z=0$ and with terminal exponential replaced by the extinction indicator. The latter scaled expectation of one minus the test has limit $h_*u_q(s;\infty)$, since its error from a finite $z$ is bounded by the scaled difference between survival and (8) at $q=0$. For $q>0$ both limiting solutions tend at large $s$ to the positive root in (2).

Below zero growth integrate (4) for $N$ with weight $e^{r_pt}$ to obtain the first formula of (3), splitting at any sufficiently large fixed time. Above zero take $T=1/r_p$ and $\beta=1$. The upper bound follows from (1) by $s\to\infty$. For a fixed small $a>0$, the generator applied to $\exp(-a r_p h_p)$ is nonpositive. Dividing by the exponential gives at most
$$
 r_p^2[-a h_p+C a^2 N]\le0
$$
by bounded jumps. Thus survival from any $C$ is at least $1-\exp(-a r_p h_p(C))$ by taking the expectation and bounding the extinction probability by the initial exponential. At $sT$ apply this bound and use (8) with $q=0,z=a$, then send $s\to\infty$, proving (3). Extinction in finite time gives $B<\infty$ by nonexplosion, and survival implies $B=\infty$.


## 4. Paths and vertex types

Fix $0<s\le S$. Conditional on nonextinction at $sT$, the paths on $[0,S]$ satisfy
$$
 T^{-1}\big(H_{uT},N(\xi_{uT}),(N_j(\xi_{uT}))_j\big)_{0\le u\le S}
 \ \Longrightarrow\ (X_u,mX_u,(m_jX_u)_j)_{0\le u\le S} .\tag{9}
$$
Use Skorokhod $J_1$ convergence. The limit is continuous with $X_0=0$. Its law is the branching diffusion excursion with linear growth $\beta$, variance coefficient $v$ and conditioning on being positive at $s$. Here is a characterization that also proves existence.

For a finite list of times $t_i\in[0,S]$ and weights $z_i\ge0$, let $V(\mathbf z)$ be the value at time zero obtained by starting at zero just after the last time, adding $z_i$ at each listed time and moving backwards over each gap $d$ by $z\mapsto u_0(d;z)$. Include $s$ as a time with weight zero if needed. Write $V(\mathbf z+L\mathbf e_s)$ for the same evaluation with an extra weight $L$ at $s$. Then
$$
 \mathbb E\exp(-\sum_i z_i X_{t_i})=
 \lim_{L\to\infty}
 \frac{V(\mathbf z+L\mathbf e_s)-V(\mathbf z)}{e^{\beta s}/W(s)}. \tag{10}
$$
Indeed the calculation of (8) with $q=0$ works for any finite list of penalties by carrying along the product of previous factors in the drift calculation. The backward update at a listed time makes the tests agree across it, giving the limit $h_* V(\mathbf z)$ for the scaled expectation of one minus this product of terminal factors. Subtract the two finite-weight limits and use (1). The error replacing survival at $sT$ by $1-\exp(-LH_{sT}/T)$ is bounded on the scaled measure by the corresponding difference in (1) and (8), vanishing as $L\to\infty$. The formula is also the limit of the conditional Laplace transforms for a branching diffusion started with mass $x\downarrow0$. Its generator is $\beta x\,\partial_x+(v/2)x\,\partial_{xx}$, with Laplace semigroup $\exp(-x u_0(d;z))$ by the same backward equation. Conditioning and expanding at zero gives (10).

To prove tightness, work first under the original law with $Z_t=e^{-r_p t}H_t$ on $[0,ST]$. Its jumps are bounded by $C$ and its predictable variance rate by $C H_t$. Thus $\mathbb E Z_t^2\le C(1+t)$. For a deterministic interval $[a,a+b]$ in this range the fourth-moment martingale maximal inequality gives
$$
 \mathbb E\sup_{a\le t\le a+b}|Z_t-Z_a|^4\le C\left(b^2(1+T)+b\right).
$$
Indeed the Burkholder–Davis–Gundy inequality bounds the left side by a constant times the second moment of the sum of squared jumps. Its compensator has second moment at most $C b^2(1+T)$ by Cauchy–Schwarz in time and the bound on $\mathbb E Z_t^2$. The compensated sum has second moment at most $C b$ by bounded jumps and the first moment bound. All needed moments are finite at finite times by pure birth domination.

Cover $[0,ST]$ by $O_S(1/\delta)$ intervals of length at most $\delta T$. A deviation of $\epsilon T$ in any interval, measured from its start, costs $O_{\epsilon,S}(\delta+T^{-2})$ after conditioning, since (1) costs at most a factor $C_s T$. Consecutive intervals control the modulus of continuity at scale $\delta$, and the initial value divided by $T$ tends to zero. This proves tightness with continuous limits for the rescaled martingale. Multiplication by $e^{r_p T u}$ preserves the conclusion. Together with (10) this proves (9) for the first coordinate.

For completeness, the pointwise replacement (7) holds uniformly along paths in the following sense. For $F=f_p-a h_p$ as there and each $\epsilon>0$,
$$
 \Pr_p^A\left(\sup_{0\le t\le ST}|F(\xi_t)|>\epsilon T\ \Big|\ N(\xi_{sT})>0\right)\longrightarrow0. \tag{11}
$$
Choose $K$ so the event $\sup_{t\le ST} H_t>KT$ has arbitrarily small conditional probability by tightness. Stop on exiting this bound.

Choose fixed $u$ large enough that (4) and continuity give $|S_u^p F(C)|\le\epsilon T/4$ whenever $h_p(C)\le KT$, for all large $T$. At each deterministic grid time $t\ge u$ predict $F(\xi_t)$ from $t-u$ using the martingale in Section 3. Up to the stop its jumps are bounded by $C_u$ and the total rate of possible jumps by $C K T$. The probability of a martingale increment exceeding $\epsilon T/4$ in absolute value on that interval is at most $2e^{-cT}$, for some $c>0$ depending on $u,K,\epsilon$. Indeed for a small fixed $\theta>0$ the two signed exponential moments of the stopped increment are at most $\exp(C_{u,K}\theta^2 T)$ by $e^x-1-x\le C x^2$ on bounded sets and the jump compensator. Exponential Markov gives the estimate. For $t<u$ predict from time zero, where the mean is bounded uniformly for fixed $u$.

On the same stopped process each grid interval of length at most $\eta$ has jump count dominated by a Poisson variable of mean $C K T\eta$. Because $F$ has bounded one-site changes, taking a fixed sufficiently small $\eta$ makes the probability of oscillation exceeding $\epsilon T/2$ on any specified interval exponentially small. The union over $O(T)$ grid times and the conditioning factor $O(T)$ still cost a vanishing probability. Send the allowed stop probability to zero to prove (11), and hence (9).
