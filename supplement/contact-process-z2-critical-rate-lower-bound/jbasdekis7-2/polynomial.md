# A polynomial upper bound for critical survival on the integer lattice

Let $d\ge2$. Consider the nearest-neighbor contact process on $\mathbb Z^d$, with unit recovery rate and infection rate $\lambda$ per occupied neighbor. Write $c$ for its survival threshold from the singleton at the origin. At rate $c$, let
$$
 \pi(R)=\Pr^{\{0\}}(\xi_t\cap\partial Q_R\ne\varnothing\text{ for some }t),
 \qquad \theta(t)=\Pr^{\{0\}}(\xi_t\ne\varnothing),
$$
where $Q_R=[-R,R]^d\cap\mathbb Z^d$ and $\partial Q_R$ is its inner vertex boundary. We prove that constants $0<\beta<1/2$, $\sigma=\beta/(d+2-\beta)$ and $C>0$ depending only on $d$ satisfy
$$
 \pi(R)\le C R^{-\beta},\qquad
 \theta(t)\le C t^{-\sigma} \qquad(R,t\ge 2).
$$
In particular, if $\rho(\lambda)$ denotes survival for all time from a singleton, then for all sufficiently small $u>0$
$$
 \rho(c+u)\le C u^{\beta/(d+1-\beta)}.
$$

The proof uses the finite-size principle of the block construction. A spatial plateau in the one-arm probability would generate a seed that reproduces with high probability in each of two prescribed spatial directions. The two directions supply the two coordinates of a coarse oriented percolation argument. No uniform duration of a reproduction step will be needed. The only external facts used are the elementary graphical construction, additivity and positive association for increasing events of the independent Harris clocks, and the usual $0<c<\infty$. In particular the proof does not assume critical extinction.

## 1. A spatial plateau supplies a directional seed

Put $\pi(0)=1$ and
$$
 F(R)^2=\frac1R\sum_{s=0}^{R-1}\pi(s)^2.
$$
We first show that for some $0<\kappa\le1/2$ and positive integer $C_0$ independent of the positive integers $R,D$,
$$
 F(R)\le 2\pi(R),\quad D\ge C_0 R\quad\Longrightarrow\quad
 \pi(D)\le (1-\kappa)\pi(R). \tag{1}
$$

Choose $\alpha=1/(1000d)$. Fix a small $\eta>0$ depending only on $d$ to be specified by the final contour estimate. Take $C_0$ sufficiently large depending on $\alpha,\eta,d$. In particular $R\le \alpha D/100$ and $\alpha D\ge100$.

Cover $\partial Q_D$ by at most $L=L(\alpha,d)$ patches
$$
 P_v=\partial Q_D\cap(v+Q_{\lfloor\alpha D\rfloor}),\qquad v\in\partial Q_D.
$$
For example take a grid on each face, with spacing $\lfloor\alpha D\rfloor$ in each free coordinate and include both extreme points. Include all signed coordinate permutations of the patches in the cover.

For $B\subseteq Q_R$ let $p_v(B)$ be the probability that paths from $B$ using only the clocks internal to $Q_D$ reach $P_v$ at some time. Call $B$ a seed of type $v$ if $p_v(B)\ge1-\eta$. This property is increasing in $B$. We use the same names and the same types after translating the center. No symmetry of $B$ is required.

Suppose (1) fails. Start a singleton at zero at rate $c$ and let $\tau$ be its first hitting time of $\partial Q_R$. On $\tau<\infty$ put $B=\xi_\tau\subseteq Q_R$. This experiment can be performed with the clocks internal to $Q_R$. Conditional on $\tau<\infty$ the expected probability that descendants of $B$ never hit $\partial Q_D$ is
$$
 1-\pi(D)/\pi(R)<\kappa .
$$
Here we use the strong Markov property and the fact that the first hit of $\partial Q_D$ needs only the internal clocks of $Q_D$. For deterministic $B$, positive association of the failure events gives
$$
 \Pr^B(\text{never hit }\partial Q_D)
 \ \ge\ \prod_{v}(1-p_v(B)).
$$
The assertion for the infinite time interval follows by taking limits from finite intervals. Thus if $B$ is of no type, the last probability is at least $\eta^L$. Take $\kappa=\eta^L/2$. On $\tau<\infty$ the conditional probability of at least one type is then at least $1/2$. Some patch center $v_*$ satisfies
$$
 \Pr^{\{0\}}(\tau<\infty,\ \xi_\tau\text{ is a seed of type }v_*)\ge\frac{\pi(R)}{2L}.
 \tag{2}
$$
By the exact lattice symmetries the same bound holds for every type in the orbit $\mathcal V$ of $v_*$ under signed coordinate permutations. From now on we need only these types.

## 2. Preparing the next type locally

For each $v,w\in\mathcal V$ and any seed $B$ of type $v$, the process from $B$ has probability at least $1-2\eta$ of producing a seed of type $w$ centered in
$$
 v+Q_{\lfloor 2\alpha D\rfloor}
 \tag{3}
$$
at some finite time, using only paths confined to $Q_{2D}$. We prove this by a second moment estimate.

**The approach to the patch.** Run the process from $B$ confined to $Q_D$. Consider concentric surfaces centered at $v$ with integer radii strictly above $\lfloor\alpha D\rfloor$ and at most $\lfloor 2\alpha D\rfloor$. The process starts outside them since $D-R>2\alpha D$. To reach $P_v$ it must first contact every such surface, in decreasing order. Record each first contact time and the occupied site of first contact, resolving ties deterministically. From each recorded site $z$ start the singleton test (2) for type $w$ at the contact time, using only future clocks internal to $z+Q_R$. A success produces the required seed along paths confined to $Q_{2D}$. The process used for first contacts always remains the original approach process in $Q_D$. It does not use any extra paths authorized for the tests.

Select $N$ bands. Each band contains $R$ consecutive radii in decreasing order. Take their outer radii to be $\lfloor2\alpha D\rfloor-4jR$ for $j=0,\ldots,N-1$. Here $N$ is a fixed integer chosen below, and we take $\alpha D\ge(4N+100)R$. The possible trial cubes for a band lie in a deterministic annulus, obtained by expanding its radial interval by $R$ at both ends. These expanded annuli are pairwise disjoint.

**One band.** Allow all the information from completed earlier bands as specified below. Until now clocks in the current expanded annulus have been revealed only through the current chronological time. Consider the conditional probability that all contacts in the band occur and no test there succeeds. We show that it is at most $1-\zeta$, where $\zeta=1/(448L^2)$. If the conditional probability that all its contacts occur is below $1/2$, this is immediate.

Otherwise let $X$ be the number of successful tests in this band, counting zero for a contact that never occurs. For this estimate consider the ordinary chronological exploration from the current time, without additionally revealing any of the band's test outcomes. At each contact the future in the chosen trial cube is fresh. By (2), under the current conditional law,
$$
 \mathbb E X \ge R\pi(R)/(4L).
$$
For the joint success of two tests whose radii differ by $s>0$, set $r=\lfloor s/3\rfloor$. Both singletons must reach their own radius $r$. This uses only clocks internal to their respective radius-$r$ cubes. Regardless of the chosen contact sites these cubes lie in disjoint deterministic annuli since $2r<s$. For this pair estimate alone, at the earlier contact reveal the whole future internal to its radius-$r$ cube. Resume chronological exploration to the later contact, which might never occur. Its radius-$r$ test still has fresh clocks and success probability $\pi(r)$. Thus the joint success probability is at most $\pi(r)^2$, including $r=0$ by the convention $\pi(0)=1$. In particular we have not conditioned on the later contact occurring. Consequently
$$
 \mathbb E X^2\le R+2R\sum_{s=1}^{R-1}\pi(\lfloor s/3\rfloor)^2
 \le 7 R^2 F(R)^2 \le 28 R^2\pi(R)^2.
$$
Cauchy–Schwarz gives $\Pr(X>0)\ge\zeta$ as claimed.

**Combining the bands.** To pass from one band to the next, explore chronologically until the last contact of the current band. If the last contact never occurs, the event of all the required contacts has failed. Otherwise reveal the remaining future clocks internal to that band's expanded annulus. All the test outcomes of that band are then known, including those of tests that started at earlier contacts. The expanded annuli of later bands are disjoint from this one, and no later band's first contact has yet occurred. Continue with the next band. This proves that the probability of contact with every selected surface and failure of all selected tests is at most $(1-\zeta)^N$.

Here a chronological filtration records marks up to and including the current time, without sampling future waiting times in advance. The extra revelations in both arguments above are justified by the same observation. At a stopping time the remaining increments of the unexposed Poisson processes are independent. A chosen finite collection of these clocks is specified by the information then available. Revealing their entire future leaves all the other future increments independent Poisson processes, and the next contact is a stopping time for their chronological filtration augmented by the information already revealed. One can iterate this rule even when parts of the approach path use clocks whose future is known. No conditioning on the ultimate approach to the patch is involved.

Choose $N$ large enough that $(1-\zeta)^N\le\eta$, and then $C_0$ large enough for the geometric inequalities above. Together with $p_v(B)\ge1-\eta$ this proves the claim. For subsequent constructions use the first time the confined process in $Q_{2D}$ contains any required seed at an allowed center, with a fixed tie rule. This is a stopping time of the ordinary chronological filtration. The extra test exposures above serve solely to prove a probability bound for this existence event.

## 3. Steering and the coarse lattice

Use vertices $(i,j)$ of the nonnegative quadrant with steps east and north. Their spatial centers are $b=4D(i e_1+j e_2)$ and their windows are $b+Q_{2D}$. A vertex is reached when the unrestricted process first contains a seed of any type in $\mathcal V$ with center in its window. Start at zero from any seed supplied by (2). Ties are resolved deterministically.

Fix a reached vertex, a seed center $z\in b+Q_{2D}$ and its type $v\in\mathcal V$. Take either target $b'=b+4D e_i$, $i\in\{1,2\}$. We show that from this seed alone the probability to reach a seed in the target window is at least $1-2(1+8d)\eta$, using paths confined to $b+Q_{(10+20d)D}$.

The first nominal displacement is $v$. Round each coordinate of $b'-z-v$ to a nearest multiple of $2D$, with error at most $D$. Each rounded coordinate has absolute value at most $8D$. The orbit $\mathcal V$ contains a vector with specified coordinate $\pm D$ and also the vector with the same specified coordinate and all others negated. Their sum is $\pm 2D$ times that coordinate vector. Thus a sequence of at most $8d$ orbit vectors realizes the rounded displacement. Use the preassigned sequence beginning with $v$. On each application of Section 2 require as output the next designated type, and use any fixed orbit type at the last step. Each successful displacement differs from its nominal one by at most $2\alpha D$ in maximum norm. The final error is at most
$$
 D+(1+8d)2\alpha D <2D.
$$
The stated confinement follows from the initial offset, at most $1+8d$ displacements of size at most $(1+2\alpha)D$ and the $2D$ radius needed around each center. Restart from the first observed output seed each time. The strong Markov property and a union bound prove the assertion.

By a union bound, both successors can be reached from the chosen seed by paths inside that large box with probability at least $1-4(1+8d)\eta$. Each success is an increasing union over bounded times. For fixed $R,D$ the possible starting sets, offsets and types are finite. Hence there is a deterministic finite time $H$ such that the union bound for both within $H$ loses at most another $\eta$ uniformly over these possibilities. Finite-box continuity in the arrow rate yields a common rate $c'<c$ at which the failure probability is at most
$$
 q=(4(1+8d)+2)\eta .
$$
The seed types remain the deterministic sets defined at rate $c$. This continuity follows, for example, by coupling processes through independent extra arrows in a finite box over a bounded time.

## 4. Contours with chronologically chosen tests

At rate $c'$, call a reached vertex bad if the test for both successors within $H$ from its first observed seed fails. For any $l$ vertices with disjoint spatial test boxes,
$$
 \Pr(\text{all }l\text{ vertices are reached and bad})\le q^l.
$$
Explore all relevant clocks in chronological order until the first of the specified vertices is reached, then reveal the next $H$ units of its test box and continue. As in Section 2, the future of each as yet untested box at its reaching time is unaffected by earlier exposures since the spatial boxes are disjoint. Reaching times are ordinary stopping times, and simultaneous reaches can be ordered deterministically. In particular a source of reachability may use paths outside every test box. The estimate follows by induction.

On extinction the reached set of coarse vertices is finite by nonexplosion, and contains $(0,0)$. Orient the boundaries of the unit squares centered on the reached vertices counterclockwise and cancel shared edges. The remaining edges split into directed simple cycles of total winding number one about the origin. Take a cycle of nonzero winding, length $m$. By closure exactly $m/2$ of its edges have outward normal east or north, with outward taken to the right of the oriented edge. Each has a reached square on its left and an unreached neighbor on its right. The reached square's vertex must be bad. There are at least $m/4$ distinct such vertices. Take $K=20+20d$. Greedy selection from the cycle alone gives at least $m/(4(2K+1)^2)$ of them at pairwise maximum norm distance greater than $K$. Their spatial test boxes are disjoint. At most $(2m+2)^2 4^m$ cycles of length $m$ can wind around the origin. Thus the probability of extinction from the initial seed is bounded by
$$
 \sum_{m\ge4}(2m+2)^2 4^m q^{m/(4(2K+1)^2)}.
$$
Choose $\eta>0$ small enough initially to make this less than one. Survival from a finite seed at $c'<c$ contradicts the definition of $c$ by additivity. This proves (1).

## 5. Contraction in space

The restriction on the second moment in (1) costs only a fixed factor in the resulting scale inequality. If $F(R)\le2\pi(R)$ then (1) gives
$\pi(C_0R)\le(1-\kappa) F(R)$. If $F(R)>2\pi(R)$ the same bound follows from monotonicity and $\kappa\le1/2$. Since $F$ is nonincreasing and $\pi(R)\le F(R)$, in either case
$$
 F(2C_0R)^2\le\tfrac12 F(R)^2+\tfrac12\pi(C_0R)^2
 \le\tfrac{1+(1-\kappa)^2}{2}\, F(R)^2 .
$$
This is a fixed-factor contraction. Iteration and monotonicity prove $\pi(R)\le C R^{-\beta}$ with some $0<\beta<1/2$.

## 6. A time comparison by translating the terminal target

Here the argument works in any dimension and at any fixed positive rate. Set $A_s=\xi_s^{\{0\}}$ and $X(T)=\int_0^T\mathbb E|A_s|\,ds$. We prove
$$
 \theta(T)\le 4\pi(R)+\frac{144R^2}{cT^2}
 \int_{T/2}^T \mathbb E|A_s\cap Q_R|\,ds . \tag{4}
$$
For $j=0,1,\ldots,3R$ let
$$
 f_j(A,s)=\Pr^A(\xi_{T-s}\cap(je_1+Q_R)\ne\varnothing),\qquad
 \Delta_y f_j(A,s)=f_j(A\cup\{y\},s)-f_j(A,s).
$$
The conditional hit probability $f_j(A_s,s)$ is a bounded martingale in the chronological filtration. For each arrow from $x\in A$ to $y=x+e_1\notin A$ its jump equals $\Delta_y f_j(A,s)$. Squaring these jumps and dropping all other nonnegative contributions to quadratic variation gives
$$
 c\int_0^T \mathbb E\sum_{x\in A_s}\big(\Delta_{x+e_1} f_j(A_s,s)\big)^2 ds
 \le \mathbb E f_j(A_T,T)^2\le\theta(T).
 \tag{5}
$$
Terms with already occupied endpoint vanish. This estimate also follows by stopping at population cutoffs, applying the jump martingale square identity and compensating arrows of rate $c$ for each selected ordered edge. Nonexplosion and monotone convergence remove the cutoffs. The stopped second moment is bounded by the terminal second moment by conditional Jensen. For finite $A$ the functions $f_j(A,s)$ are continuous in $s$ by the holding probabilities and the Markov property, so the displayed jumps contain no deterministic time increment.

Translation invariance and additivity give, for every $j\ge1$,
$$
 f_{j-1}(A,s)-f_j(A,s)
 = f_j(A+e_1,s)-f_j(A,s)
 \le \sum_{x\in A}\Delta_{x+e_1} f_j(A,s).
$$
Indeed any hit from the translated set on a diagram with no hit from $A$ must come from some added point $x+e_1$. Each summand is the probability of exactly such a hit from that point with none from $A$.

Let $E_s$ be the event that $\partial Q_R$ has not yet been hit by time $s$. The expected value of $1_{E_s} f_0(A_s,s)$ is at least $\theta(T)-\pi(R)$, by considering survival without any boundary visit through time $T$. The expectation of $1_{E_s} f_{3R}(A_s,s)$ is at most $\pi(R)$ since the far target requires a boundary visit. Telescope in $j$, restrict to $E_s$ and integrate over $T/2\le s\le T$. Cauchy–Schwarz and (5) give
$$
 \frac{T^2}{4}(\theta(T)-2\pi(R))_+^2
 \le 3R\int_{T/2}^T\mathbb E|A_s\cap Q_R|\,ds
       \,\frac{3R\theta(T)}{c}.
$$
If $\theta(T)>4\pi(R)$, cancellation yields (4). Otherwise (4) is immediate.

The integral in (4) is at most $X(T)$, and also at most
$$
 (T/2)|Q_R|\theta(T/4)^2.
$$
For the latter bound, a path from $(0,0)$ to $(x,s)$ requires survival through time $s/2$ both forward from zero and backward from $x$ in independent time intervals. In particular
$$
 \theta(T)\le C R^{-\beta}
       +C R^{d+2}\theta(T/4)^2/T .
$$
Taking $R=\lceil(T/\theta(T/4)^2)^{1/(d+2+\beta)}\rceil$ for $T\ge1$ gives
$$
 \theta(T)\le C T^{-\gamma}\theta(T/4)^{2\gamma},
 \qquad \gamma=\frac{\beta}{d+2+\beta}<\frac12.
$$
Set $\sigma=\gamma/(1-2\gamma)=\beta/(d+2-\beta)$. Then $T^\sigma\theta(T)$ is bounded by a fixed constant times $((T/4)^\sigma\theta(T/4))^{2\gamma}$. Iterating down to a bounded time proves $\theta(T)\le C T^{-\sigma}$.

## 7. A comparison above the survival threshold

Write $\rho(\lambda)=\Pr_\lambda^{\{0\}}(\xi_t\ne\varnothing\ \forall t\ge0)$. Consider the occupied-set trajectory in $Q_R$ from a singleton at zero with exterior arrows suppressed. Let $P_c,P_{c+u}$ denote its two laws up to time $T=R^{d+2-\beta}$. For the event that the trajectory hits $\partial Q_R$ by time $T$ or survives until $T$ write $p,p'$ for its probabilities under these laws. Then
$$
 p\le\pi(R)+\theta(T)\le C R^{-\beta},\qquad
 \rho(c+u)\le p'.
$$
Both assertions use agreement with the unrestricted process until the first hit of the boundary.

For a configuration $A$ let $L(A)$ count ordered neighboring pairs internal to the cube with occupied first site and vacant second site. Each successful birth has path likelihood ratio $c/(c+u)$ since the number of occupied neighbors cancels. The holding terms contribute $u\int_0^T L(A_s)\,ds$ to the log likelihood ratio, and the expected number of births under $P_c$ is $c\int_0^T\mathbb E_c L(A_s)\,ds$. Thus relative entropy satisfies
$$
 \begin{aligned}
 {\rm KL}(P_c\|P_{c+u})
 &= [u-c\log(1+u/c)]\int_0^T\mathbb E_c L(A_s)\,ds\\
 &\le C u^2 R^d \int_0^T \theta(s/2)^2\,ds
 \le C u^2 R^{2d+2-3\beta}.
 \end{aligned}
$$
Here $L(A)\le2d|A|$, and the two independent half-interval arms used in Section 6 also bound the expected occupation of each site for the confined process.

By Jensen's inequality on the event and its complement,
$$
 {\rm KL}(P_c\|P_{c+u})\ge p\log(p/p')+(1-p)\log((1-p)/(1-p'))
 \ge p\log(p/p')+p'-p .
$$
If $p'\ge2p$ the last expression is at least $(1-\log 2)p'/2$. In every case
$$
 \rho(c+u)\le C\big(R^{-\beta}+u^2 R^{2d+2-3\beta}\big).
$$
Taking $R=\lceil u^{-1/(d+1-\beta)}\rceil$ proves $\rho(c+u)\le C u^{\beta/(d+1-\beta)}$ for small positive $u$.

## 8. Total occupied time and spontaneous arrivals

Write $Z=\int_0^\infty|\xi_s^{\{0\}}|\,ds$ at criticality. The argument implies the power tail
$$
 \Pr_c(Z\ge z)\le C z^{-\beta/(2d+2-2\beta)}
 \quad(z\ge 1). \tag{6}
$$
Indeed, couple the unrestricted process to the one confined to $Q_R$ up to time $T=R^{d+2-\beta}$. Outside the exceptional event in Section 7 with probability at most $C R^{-\beta}$, the confined integral through $T$ is exactly $Z$. Its expectation is bounded by $C R^{2d+2-3\beta}$ by the two independent arms estimate of that section. Apply Markov's inequality and take $R=\lceil z^{1/(2d+2-2\beta)}\rceil$.

Let $a=\beta/(2d+2-2\beta)$ and introduce spontaneous occupations at rate $f$ at each site, independently of one another and of the original diagram. The stationary occupation probability at zero at rate $c$ is
$$
 \mathbb E_c(1-e^{-f Z})
 = f\int_0^\infty e^{-f z}\Pr_c(Z>z)\,dz
 \le C' f^a,\qquad 0<f<1.
$$
To see the identity, trace the ancestor set of the site backward in a two-sided graphical construction, omitting the spontaneous marks. By reversal its total space-time volume has law $Z$. It dies out in finite backward time almost surely by Section 6, so the initial state sufficiently far in the past cannot affect the site. It is occupied precisely when at least one spontaneous mark lies in that ancestor set. Conditioning on the set gives the formula. The bound follows from (6) and $0<a<1$.

There is also a time and rate estimate uniform in $t\ge1$ and small $u>0$,
$$
 \Pr_{c+u}^{\{0\}}(\xi_t\ne\varnothing)
 \le C\big(t^{-\sigma}+u^{2a}\big).
$$
Use Section 7 with $R=\lfloor\min(t^{1/(d+2-\beta)},u^{-1/(d+1-\beta)})\rfloor$. Then $T\le t$ and survival until $t$ implies the required event in the confined experiment. In the bound for $p'$ we have $u^2 R^{2d+2-3\beta}\le R^{-\beta}$. This proves the estimate, enlarging $C$ at bounded times.

## Background

The starting point is the block-construction method of [Bezuidenhout and Grimmett (1990)](https://doi.org/10.1214/aop/1176990627). The quantitative changes from our [earlier argument](plateau.md) are the second moment at successive contacts in Section 2, the spatial average in Section 5 and the translation estimate in Section 6. The survival and field observables also appear in [Aizenman and Jung](https://arxiv.org/abs/math/0603227). The exponents here can be very small. The bounds do not identify a critical exponent or assert its existence.

## Related one-arm arguments

A close precedent for the spatial argument is [Yu Feng, *Polynomial decay of the one-arm probability for critical percolation in dimensions three and higher*, Lemmas 5 and 6](https://arxiv.org/pdf/2612.24674v2). In undirected Bernoulli bond percolation Feng uses a plateau, a second moment for points along a deterministic path and a pair bound by the square of the one-arm probability at one third of the separation, followed by a symmetry and renormalization argument. See also the related [preprint by Daniil Demin](https://doi.org/10.5281/zenodo.25143778) discussed there. In the contact process here the test sites and times are random. Section 2 works directly at first contacts using disjoint spatial annuli and the chronological filtration. Section 6 uses the dynamics explicitly to pass from distance to time.

In sufficiently high dimensions for the nearest-neighbor contact process and for sufficiently spread-out processes above four dimensions, [Sakai, Theorem 2.1](https://eprints.lib.hokudai.ac.jp/repo/huscap/all/57819/JSP_104_111-.pdf) gives stronger mean-field results for survival above criticality and the response to a spontaneous source. The point of these estimates is their applicability to the square lattice and to all fixed dimensions from two onward. We make no priority claim for the second moment method or for high-dimensional power bounds.
