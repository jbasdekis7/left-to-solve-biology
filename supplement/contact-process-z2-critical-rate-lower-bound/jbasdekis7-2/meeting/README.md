# A comparison by counting unique intersections

A susceptibility estimate can be used more efficiently if we take account of how two independent occupied sets overlap. For the square lattice let $\lambda,\mu$ be rates per occupied neighbor with recovery rate one and $\lambda<\mu$. Put
$$
 \chi_\lambda=\int_0^\infty\mathbb E_\lambda^{\{0\}}|\xi_t|\,dt.
$$
Assume this is finite. For $7979/20000\le\lambda<\mu\le 2/5$, if the process survives at $\mu$, then
$$
 \boxed{\frac{\mu}{\mu-\lambda}\le
 \frac{4839059}{10000000}\chi_\lambda-\frac{9979731}{20000000}.} \tag{1}
$$
The right side uses two successive local bounds, each retaining the occupation pattern on a three-by-three square. The [first verifier](verify.py) checks the inequalities by symmetry classes. The [second verifier](independent.py) constructs the geometry afresh and checks every labeled state. Both take only the [integer table](square.json) and standard-library Python. The proof of (1) is independent of the proof of the starting bound on $\chi_\lambda$.

## An identity on any translation-invariant graph of this form

Let $\pi$ be a translation-invariant stationary probability measure at rate $\mu$ with positive density $\rho$ and the spatial symmetries of the lattice. For survival one can use the law obtained as the limit from full occupancy. Let $S$ have law $\pi$, independently of the process at rate $\lambda$. Write $V(A)=\Pr(S\cap A\ne\varnothing)/\rho$ for finite sets $A$. Time reversal of the arrows gives $G_\mu V=0$ for the generator of the finite-set process. Equivalently, the generator on the configuration variable in the hit indicator is the finite-set generator on its set variable, since the arrows have symmetric rates. Define
$$
 D(A)=\sum_{x\in A}[V(A)-V(A\setminus\{x\})]=\Pr(|S\cap A|=1)/\rho.
$$
The recovery part of $G_\mu V$ is $-D(A)$. Its birth part is consequently $D(A)$ and scales linearly in the rate. It follows exactly that
$$
 -G_\lambda V=(1-\lambda/\mu)D.
$$
Start the process at rate $\lambda$ at a singleton, where $V=1$. Stop at a population cutoff and a fixed time, apply Dynkin's formula and then let the cutoff tend to infinity. The number of births is dominated on finite intervals by a linear pure birth process, $V\le1/\rho$, and the signed drift has fixed sign. This justifies the passage by bounded and monotone convergence. Finite susceptibility implies extinction almost surely, so the same arguments let time tend to infinity. Thus
$$
 \frac{\mu}{\mu-\lambda}
 =\int_0^\infty\mathbb E_\lambda^{\{0\}}D(\xi_t)\,dt . \tag{2}
$$
In particular the expression on the right is the same for every choice of $\pi$ as above.

For an equivalent probability statement, choose a finite configuration and a distinguished occupied site by integrating the singleton law over time, counting each possible distinguished site once and dividing by $\chi_\lambda$. Translate this site to zero. Call the resulting random set $R$. Independently take $S$ conditional on $0\in S$. Then
$$
 \Pr(R\cap S=\{0\})=\frac{\mu}{(\mu-\lambda)\chi_\lambda}.
$$
The local comparison below bounds this probability without assuming independent occupations within either set.

## Local tests in the two measures

Let $W=\{-1,0,1\}^2$. For a subset $a$ of $W$ containing zero, let $O_a$ be the indicator that the occupied set intersects $a$ exactly at zero. The tests give numbers $c_a\in[0,1]$ such that
$$
 \pi(O_a)\le c_a\rho
$$
at every rate $\mu$ in the stated interval. They depend only on the orbit of $a$ under square symmetries. If $A$ is finite and $S$ meets it exactly at $x$, then the intersection with $A\cap(x+W)$ is also exactly $x$. Hence
$$
 D(A)\le\sum_{x\in A}c_{(A-x)\cap W}.
$$
For a configuration restricted to $W$ with occupied sites $s$ define $O(s)=c_s$ if $0\in s$, and zero otherwise. Define the singleton-source integral by
$$
 \nu(F)=\int_0^\infty\sum_z\mathbb E_\lambda^{\{z\}}F(\xi_t)\,dt.
$$
For every bounded local $F$ vanishing on the empty pattern the integral converges absolutely by a union bound and the finite susceptibility assumption. Translation invariance therefore gives
$$
 \int_0^\infty\mathbb E_\lambda^{\{0\}}\sum_{x\in \xi_t}c_{(\xi_t-x)\cap W}\,dt
 =\nu(O).
$$
The last row of the table gives $\nu(O)\le b\chi_\lambda+g$ with $b=4839059/10^7$ and $g=-9979731/(2\cdot10^7)$. Combining with (2) proves (1).

## How the local inequalities are certified

The origin is the first site and the other eight follow in lexicographic order of their coordinates. Use binary masks with the first site in the least significant bit. A representative is the smallest mask in its orbit. Set $T(s)=|s|/9$. Each row of the table specifies a signed function $f$ on patterns, symmetric under the eight square symmetries, with $f(\varnothing)=0$. The other function $z$ has six binary arguments. Divide entries of both functions by the integer `scale`. There are 101 values of $f$ in order of increasing nonempty representative, followed by 64 values of $z$ in mask order.

Let $P(s)$ be the six-bit restriction to sites with first coordinate less than one, preserving the site order. Let $P'(s)$ record the states one step to their right in the same order. Form the symmetry average
$$
 Z(s)=\frac18\sum_{r\in D_4}[z(P(rs))-z(P'(rs))].
$$
Its integral is zero in each measure by translation and symmetry. For the first 51 rows, taken in order of increasing representative $a$ containing zero, average $O_a$ over the same symmetries to obtain $H$. For the final row take $H=O$.

In every state $s$ check the local inequality
$$
 H(s)\le t\,T(s)+Z(s)+L_\theta f. \tag{3}
$$
Here $L_\theta$ is the spin-process generator at either endpoint of the rate interval. A recovery contributes the known change in $f$. At a vacant site let $h$ count its occupied neighbors in the box, $d$ its neighbors outside the box, and $\Delta$ the increment of $f$ on filling that site. Replace its generator contribution by the pointwise lower bound
$$
 \theta(h\Delta+d\min\{\Delta,0\}).
$$
The checked expression is affine in the rate, so (3) holds throughout the interval. In the empty state every boundary singleton value must be nonnegative, which suffices there. In every other state solve (3) for $t$ using $T(s)>0$. Take the largest of zero and all requirements, rounding **up** to a multiple of $1/10^7$.

At stationarity $\pi(L_\mu f)=0$, and $\pi(T)=\rho$. Thus each of the first 51 rows gives an upper estimate for $\pi(O_a)/\rho$. We may also use the trivial upper bound one. Use the smaller of the two for $c_a$. For the last row the balance is
$$
 \nu(L_\lambda f)=-\sum_{y\in W}f(\{y\})=g,\qquad \nu(T)=\chi_\lambda.
$$
Indeed both the generator and the function are absolutely integrable against $\nu$. The terminal expectation summed over singleton starts has a finite limit by Dynkin's formula and this limit vanishes by integrability. This step accounts for the source even for signed $f$. The two arithmetic checks give identical $b=t$ and $g$.
