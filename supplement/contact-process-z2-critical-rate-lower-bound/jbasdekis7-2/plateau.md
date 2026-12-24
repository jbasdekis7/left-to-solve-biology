# An upper bound for critical survival on the integer lattice

Let $d\ge2$. Consider the nearest-neighbor contact process on $\mathbb Z^d$, with unit recovery rate and infection rate $\lambda$ per occupied neighbor. Write $c$ for its survival threshold from the singleton at the origin. At rate $c$, let
$$
 \pi(R)=\Pr^{\{0\}}(\xi_t\cap\partial Q_R\ne\varnothing\text{ for some }t),
 \qquad \theta(t)=\Pr^{\{0\}}(\xi_t\ne\varnothing),
$$
where $Q_R=[-R,R]^d\cap\mathbb Z^d$ and $\partial Q_R$ is its inner vertex boundary. We prove that constants $a,C>0$ depending only on $d$ satisfy
$$
 \pi(R)\le C\exp(-a\sqrt{\log R}),\qquad
 \theta(t)\le C\exp(-a(\log t)^{1/3}) \qquad(R,t\ge 2).
$$
In particular, if $\rho(\lambda)$ denotes survival for all time from a singleton, then for all sufficiently small $u>0$
$$
 \rho(c+u)\le C\exp(-a(\log(1/u))^{1/3}).
$$

The proof uses the finite-size principle of the block construction. A spatial plateau in the one-arm probability would generate a seed that reproduces with high probability in each of two prescribed spatial directions. The two directions supply the two coordinates of a coarse oriented percolation argument. No uniform duration of a reproduction step will be needed. The only external facts used are the elementary graphical construction, additivity and positive association for increasing events of the independent Harris clocks, and the usual $0<c<\infty$. In particular the proof does not assume critical extinction.

## 1. A spatial plateau supplies a directional seed

We first show that for some $\kappa>0$ and $C_0<\infty$ independent of the positive integers $R,D$,
$$
 D\ge C_0 R/\pi(R)\quad\Longrightarrow\quad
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
at some finite time, using only paths confined to $Q_{2D}$.

To prove this, run the process from $B$ confined to $Q_D$. Consider concentric surfaces about $v$ with integer radii starting at $\lfloor 2\alpha D\rfloor$ and decreasing in steps of $3R$ while still strictly above $\lfloor\alpha D\rfloor$. Their number $m$ is at least $\alpha D/(4R)$. The process starts outside all these surfaces, since $D-R>2\alpha D$. On reaching $P_v$ it must first visit every surface, in order. At the first visit to a surface, choose the occupied site of first contact $z$ by a fixed tie rule. It lies in (3). Starting there, try the singleton experiment of (2) with the designated type $w$, using only future clocks internal to $z+Q_R$. Success gives the desired seed along paths in $Q_{2D}$, since the approach to $z$ was confined to $Q_D$.

There is no conditioning on the event of hitting $P_v$ in these trials. The probability that all $m$ contacts occur and all trials fail is at most
$$
 (1-\pi(R)/(2L))^m \le \exp(-\alpha D\pi(R)/(8LR))\le\eta
$$
by increasing $C_0$. Indeed the possible trial cubes for different radii lie in deterministic disjoint annuli, by the reverse triangle inequality. Reveal the confined process chronologically to the first contact, then reveal all future internal clocks of the chosen trial cube. Resume the chronological exploration on the unexposed clocks. At each later contact the whole next trial cube is disjoint from every previously exposed cube. Its clocks after the contact are still fresh. More explicitly, after each stopping time, independently evolving Poisson increments remain on all clocks outside the revealed cubes. The selected cube and stopping time are known at the moment of this additional exposure. Conditioning on its entire future leaves the remaining increments unchanged, and the next contact is a stopping time in the resulting filtration. Induction gives the displayed bound, also when a required contact may never occur. Together with $p_v(B)\ge1-\eta$ this proves the claim.

For subsequent constructions we can use the first time the confined process in $Q_{2D}$ contains any required seed at an allowed center, with a fixed tie rule. This is a stopping time of the ordinary chronological filtration. The extra trial exposures are solely a way of proving a lower bound for this existence event.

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

## 5. The time comparison

Given $0<\delta<1/2$, take $B=\lceil\log(1/\delta)/[-\log(1-\kappa)]\rceil+1$. Starting at $R=1$, increase the radius by a factor $\lceil C_0/\delta\rceil$ at each step until $\pi(R)<\delta$. By (1) at most $B$ steps suffice. Thus the first dyadic radius $2^n$ with $\pi(2^n)<\delta$ exists and
$$
 n\le C(1+\log(1/\delta))^2.
$$
This implies the asserted spatial estimate by monotonicity.

Take $\delta<\pi(1)$, so $n\ge1$. For a dyadic $R<2^n$ let $H_R$ be a finite time by which the probability of hitting $\partial Q_R$ is at least $\pi(R)/2$. We may take $H_1$ to be a fixed constant. By symmetry and a union bound the probability of hitting any specified face of $Q_R$ by $H_R$ is at least $\pi(R)/(4d)$. Starting from any occupied point strictly inside $Q_{2R}$, choose the sign of its first coordinate, using either sign at zero. Require a displacement of $R$ in that signed direction within $H_R$, then start from the reached point to require another such displacement within a further $H_R$. Both events together imply a visit to $\partial Q_{2R}$, possibly earlier. Their conditional probability given the starting state is at least $(\delta/(4d))^2$ by additivity and the strong Markov property. Consequently
$$
 \Pr^{\{0\}}(\xi_{2kH_R}\ne\varnothing,\ \partial Q_{2R}
              \text{ not yet hit})\le(1-(\delta/(4d))^2)^k.
$$
Take $k=\lceil(4d/\delta)^2\log(2/\delta)\rceil$, making this at most $\delta/2$. When $2R<2^n$ we may therefore take $H_{2R}=2kH_R$, since a later hit requires survival until this time, and $\pi(2R)\ge\delta$. In the final step we get
$$
 \theta(T)\le 3\delta/2,\qquad T=H_1(2k)^n,\qquad
 \log T\le C(1+\log(1/\delta))^3 .
$$
Monotonicity yields the claimed bound in time.

Finally couple rate $c+u$ to rate $c$ by extra arrows of rate $u$ per ordered neighboring pair. With probability at least $1-Ce^{-bt}$ the process at rate $c$ remains in $Q_{\lceil Ct\rceil}$ up to time $t$, by counting ordered arrow paths and increasing $C$. The chance of an extra arrow with tail in that cube before $t$ is at most $Cu t^{d+1}$ for $t\ge1$. Taking $t=u^{-1/(2d+2)}$ proves the estimate for $\rho(c+u)$.
