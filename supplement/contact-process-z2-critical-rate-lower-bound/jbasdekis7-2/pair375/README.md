# Joint occupation on two square-lattice neighborhoods

Let the contact process have recovery rate one and activation rate $\lambda$ per occupied neighbor, $0\le\lambda\le 2/5$. Write $\eta_x$ for the indicator of occupation at $x$. Use any of the following positive linear functionals on local functions $F$ vanishing on the empty state.

* A stationary law invariant under translations and square symmetries, with $I=0$.
* The singleton-source integral $\nu(F)=\int_0^\infty\sum_z\mathbb E^{\{z\}}F(\eta_t)\,dt$, with $I=1$.
* The full-start integral $\nu(F)=\int_0^\infty\mathbb E^{\mathbf1}F(\eta_t)\,dt$, with $I=1$.

Assume the one-site mass $u=\nu(\eta_x)$ is finite. In the second case $u$ equals susceptibility. In the third it equals mean extinction time from a singleton by duality. Let $J_{xy}=\nu(\eta_x\eta_y)$.

For **distinct** sites,
$$
 J_{xy}\le \tfrac38 u+\tfrac58 I.
$$
For **nonadjacent distinct** sites, the checked bound is
$$
 J_{xy}\le \tfrac{37333}{100000}u+\tfrac58 I.
$$
Consequently at $7979/20000\le\lambda\le2/5$ an adjacent pair maximizes $J_{xy}$ among all distinct pairs, and
$$
 J_{xy}\le u-\frac{u-I}{4\lambda}.
$$
This last comparison follows since $1-1/(4\lambda)\ge37333/100000$ on this interval and $1/(4\lambda)\ge5/8$.

Run `python3 -I -S verify.py` beside [witness.json](witness.json). All 2,440 local inequalities at interval endpoints are integer calculations. No numerical optimization is used for verification. The separate [independent.py](independent.py) checks the same coefficients using 12,800 labeled configurations at endpoints, including a second check on the cancellation of moments by expanding in Boolean monomials and grouping by lattice isometry.

## Balance and adjacent pairs

For the generator $L$ the relevant identity is $\nu(LF)=-I\,S(F)$, where $S(F)=\sum_z F(\{z\})$ or $F(\mathbf1)$ in the respective source cases. Both $F$ and $LF$ are dominated in absolute value by a constant times the number of occupied sites in a finite set. Thus the integrals and any sums over starting sites converge absolutely. Dynkin's formula gives existence of a finite limit of the expected terminal value, summed over initial singleton sites where appropriate. Integrability forces that limit to be zero. The argument allows either sign of $F$.

For adjacent $x,y$, applying this rule to $\eta_x$ gives $u-I=4\lambda(u-J_{xy})$. Since $u-J_{xy}\ge0$ and $4\lambda\le8/5$, this implies $J_{xy}\le(3u+5I)/8$, including at $\lambda=0$.

## Nonadjacent pairs

Fix a nonadjacent pair $P$ and an auxiliary adjacent pair $E$. The two neighborhoods may overlap. Separate pointwise estimates will be integrated and added, with no independence assumptions.

For each pair record $s=(x,y,a,b,c)$, with $x,y$ the occupation bits at its two centers, $a,b$ the counts at their respective exclusive neighbors omitting both centers, and $c$ the count at the common neighbors. Write $e=1$ for $E$ and $e=0$ for $P$. The number of common neighbors $m$ is zero for $E$ and is $k\in\{0,1,2\}$ for $P$. Each exclusive class has size $n=4-m-e$. The occupied neighbor counts at the centers are $X=a+c+ey$ and $Y=b+c+ex$. Define
$$
 T=\frac{x+y+a+b+c}{2+2n+m},\quad
 C=\frac{x+y}{2},\quad
 R=\frac{xa+yb}{2n},\quad
 R'=\frac{(x+y)c}{2m}
$$
with $R'$ omitted at $m=0$. The expectation of $T$ is $u$. Both $R$ and $R'$ have the expectation of an adjacent pair.

Each neighborhood has its own function $f(s)$ and a linear combination $Z$ of zero-mean statistics. The first two statistics are $C-(a+b)/(2n)$ and, when $m>0$, $C-c/m$. For $e+m>0$ six more are indexed by $i=0,1$ and $j=1,2,3$. Set $M_x=y,M_y=x$ on $E$ and $M_x=M_y=c/m$ on $P$. Use
$$
 \tfrac12\left[1_{x=i,X=j}(M_x-j/4)+1_{y=i,Y=j}(M_y-j/4)\right].
$$
Indeed the one-center event that fixes a center bit and its neighbor count is invariant under rotations about the center. Every designated neighbor contributes a quarter of the count in expectation on this event. This also holds for the average over a fixed subset of neighbors. These statistics all vanish at the empty state.

To link the two estimates use a table $p(i,j)$ with $p(0,0)=0$ and set $A=(p(x,X)+p(y,Y))/2$ separately on each neighborhood. With scalar coefficients $r_0,r_1,r_2$, the link terms are
$$
 H_E=-A_E+r_0R_E-(r_0+r_1+r_2)x_Ey_E,\qquad
 H_P= A_P+r_1R_P+r_2R'_P.
$$
Take $r_2=0$ at $k=0$ and omit $R'_P$ then. Translation and square symmetries imply $\nu(H_E)+\nu(H_P)=0$. In particular the two one-center statistics $A$ agree in expectation regardless of the distance between centers.

### Generator comparison

Both center flip rates are known exactly, namely recovery at rate one when occupied and activation at $\lambda X$ or $\lambda Y$ when vacant. For the remaining classes use rows $(z,t,h,d)$ equal to $(a,n,x,3)$, $(b,n,y,3)$ and $(c,m,x+y,2)$. The total recovery rate is $z$. The total activation rate lies between $\lambda(t-z)h$ and $\lambda(t-z)(h+d)$. These bounds allow any additional neighbors, including those belonging to the observed neighborhood. If incrementing the count changes $f$ by $\Delta$, the activation contribution is at least
$$
 \lambda(t-z)\big(h\Delta+d\min(0,\Delta)\big).
$$
Use this lower bound and the exact recovery and center terms to define $\underline L f$. This estimate is pointwise and does not assume that the five counts evolve as a Markov chain.

For each neighborhood $D\in\{E,P\}$ the verifier checks
$$
 \underline L f_D+\beta_D T_D+ Z_D+ H_D\ \ge\ 1_{D=P}x_Dy_D
$$
on every state. The expression is affine in $\lambda$, so the two endpoint tests cover the whole indicated interval. It also checks $f_D(0)=0$, $\beta_E+\beta_P\le37333/100000$ and $-S(f_E)-S(f_P)\le5/8$ for both source functionals. Integrating and adding proves the claim.

### Witness layout

The seven rows cover the full interval separately for $k=0,1,2$. Rates have denominator $10^3$. Every coefficient and function value has denominator $10^9$. For each neighborhood the first nine entries are $\beta_D$, the two one-site coefficients and the six rotation coefficients in lexicographic order of $(i,j)$, with zero for omitted terms. Then come the values of $f$ in lexicographic order of the representatives $\min((x,y,a,b,c),(y,x,b,a,c))$. The link vector consists of $r_0$, the nine table values $p(i,j)$ in lexicographic order excluding $(0,0)$, then $r_1$ and optionally $r_2$. The integer verifier clears the remaining denominators of the local statistics with a factor of 360.
