## Upper bound using four colors

With recovery rate one and birth rate $\lambda=51/100$ per occupied
neighbor, the ordinary square-lattice contact process survives from one
site with probability at least
$$
 \delta=\frac{26388237133807085534984316007713}{100000000000000000000000000000000}.
$$
Run `python3 -I -S both51_compact.py` to check the integer certificate.

### A four-color quotient

Write $i=x+y$ and give the lattice site $(x,y)$ color
$(-1)^i x+t_i\pmod4$, where $t_0=0$ and $t_i+t_{i+1}$ is one for even
$i$ and zero for odd $i$. This recurrence defines all $t_i$ in both
directions. In either neighboring row, a site of color $j$ has one
neighbor in each color of $D_j=\{-j,1-j\}\pmod4$.

Retain at most one site per row and color, starting with the initial
singleton. Keep each retained recovery. At any arrow from a retained
site to a row and color without a retained representative, retain its
endpoint. Ignore all other arrows. This preserves inclusion in the full
contact process, since a previously occupied target may also be retained.
The retained row subsets are Markov with the indicated color adjacency,
as the exact locations of the representatives do not affect these
rates. Finite sets give nonexplosion by comparison with linear pure
birth at rate $4\lambda$ per site.

For rows $X,Y$ of sizes $a,b$, the number of available arrows from
$Y$ into $X$ is
$$
 M(X,Y)=\sum_{j\in Y}|D_j\setminus X|.
$$
Use the pair label $k(X,Y)=(a,b,r)$ with
$$
 m(a,b)=\mathbf1_{a<4}\max\{2(b-a),\mathbf1_{a=b>0}\},
 \qquad r=M(X,Y)-m(a,b).
$$
There are 39 labels and $r\in\{0,1,2\}$, as can be checked by
enumerating the 256 ordered pairs. Positive surplus occurs only between
positive nonfull rows. In a triple $XYZ$ the center $Y$ changes to
$Y\triangle\{i\}$ at rate one if $i\in Y$, and at rate
$\lambda(|X\cap D_i|+|Z\cap D_i|)$ otherwise. The verifier uses
these actual subset transitions.

### Transfer matrices for rows

Use $ab$ as shorthand for the full label $k(X,Y)$, suppressing the
overlap indicator. In $abc$ and in longer words each adjacent pair
carries its own indicator from the corresponding rows. A triple in
a subscript means the actual three subsets. Different triples with
the same two labels may have different distributions of new labels.

Use finitely supported columns indexed from zero, with first unit
vector $e$. For positive $r_i$ the tridiagonal $L$ has diagonal $r_i+r_{i+1}$ and adjacent
entries $L_{i-1,i}=L_{i,i-1}=-r_i$, so $\mathbf1^TL=r_0e^T$.
For each ordered pair put
$$
 J_{ab}=K_a+C_{ab},\quad P_{ab}=I-LJ_{ab},\quad A_{ab}=I-LJ_{ab}^T.
$$
Thus $P_{ab}L=LA_{ab}^T$. Since $K_0$ is symmetric, $K_0e=0$ and
$C_{00}=0$, we have $P_{00}e=A_{00}e=e$ and
$\mathbf1^TP_{00}=\mathbf1^T$.

For every pair of consecutive labels the verifier checks entrywise
$$
 P_{ab}P_{bc}\ge0,\qquad A_{bc}A_{ab}\ge0.
$$
On any word padded with three or more zeros at each end put
$$
 H=\mathbf1^T P_{a_0a_1}\cdots P_{a_{m-1}a_m} e .
$$
Padding is immaterial, so we can group factors in pairs to obtain
$H\ge0$. The empty value is one and the singleton value is
$\mathbf1^TP_{01}P_{10}e=1-\delta$.

Write $W_{abc}=J_{ab}P_{bc}+J_{bc}$, so $P_{ab}P_{bc}=I-LW_{abc}$.
Sum over all actual center-row changes, with rates $s_d$ as above,
using the new size $d$ and both new labels in each term. Define
$$
 T_{abc}=\sum_d s_d(W_{adc}-W_{abc})+G_{ab}P_{bc}-A_{ab}^TG_{bc}.
$$
The first row and column of $G_{00}$ vanish. With $U,V$ the prefix and
suffix products outside the two affected factors, the negative generator
of $H$ is
$$
 \sum_{\rm centers}\mathbf1^TUL T_{abc}V e.
$$
Sum over every interior row, including those without possible jumps.
The extra $G$ terms telescope since $P_{ab}L=LA_{ab}^T$ and
the two boundary terms vanish. Indeed, at the left end the first factor
is $G_{00}$ and $\mathbf1^TLG_{00}=0$. At the right end
$G_{00}e=0$.

Allow one more scalar $\beta_{abc}$ for each ordered pair of edge labels,
with $\beta_{000}=0$, and write $B_{abc}=\beta_{abc}ee^T$. Add
$$
 \mathbf1^T U L B_{abc} V e -
 \mathbf1^T U P_{ab} L B_{bcf} V' e ,
 \qquad V=P_{cf}V'.
$$
These terms too telescope over the centers, with harmless extra zero
padding at the right boundary. The second term at any center cancels
the first term at the next center. Use $P_{00}e=e$ for the extra
suffix factor at the last center. Both uncanceled terms vanish by
$B_{000}=0$.

Independently, allow scalars $\gamma_{abc}$ with $\gamma_{000}=0$
and write $E_{abc}=\gamma_{abc}ee^T$. Use the previous row $d$
to add a correction in the opposite direction,
$$
 \mathbf1^T U L E_{abc} V e -
 \mathbf1^T U' L E_{dab} P_{bc} V e,
 \qquad U=U'P_{da}.
$$
The second term at one center cancels the first at the preceding
center. Again the boundary terms vanish after zero padding.

For every sequence of rows with sizes $mdabcfg$ and associated labels,
and every pair of input coordinates $i,j$, put
$$
 w=A_{md}e_i,\qquad x=A_{da}w,\qquad z=P_{fg}e_j,\qquad y=P_{cf}z .
$$
The verifier checks
$$
 x^T T_{abc} y+(\beta_{abc}+\gamma_{abc})x_0y_0
 -\beta_{bcf}(A_{ab}x)_0 z_0-\gamma_{dab}w_0(P_{bc}y)_0\ge0.
$$
Moving $L$ through $U$ gives
$\mathbf1^TUL=r_0(x')^TA_{md}^T A_{da}^T$, and write
$V e=P_{cf}P_{fg}y'$. Here $x',y'$ are the remaining factors
applied to $e$ in the corresponding order. Pad as needed to make
each remaining product even in length. Both columns are nonnegative
by the product conditions. Expanding them in the coordinate basis
gives nonnegative summands by the displayed sign test. The jump chain held at extinction
has nonincreasing expected $H$, finite since only finitely many states
are reachable in any fixed number of jumps. The probability of
extinction by any given jump is bounded by this expectation. Passing
to the limit proves the claim.

### Finite arithmetic

The transfer table stores integers with denominator $D=100000000$.
Decode base85 and decompress the LZMA stream. The data start with a bit mask marking the nonzero entries,
with the first entry in the low bit of the first byte. For those
entries the eight bytes of $2|x|-\mathbf1_{x<0}$ are grouped by
position, least significant bytes first.
For zero surplus use entries of the $C,F$ arrays indexed by the two
row sizes. For unit surplus use $R,S$ instead, both indexed from one.
For surplus two use $2R-C,2S-F$ at the corresponding indices.
Use five head rows followed by
a common tail, with $r_i=1$ for $i\ge5$. The upper diagonals of $K,Y$
are at offsets $0,1,2$ and $1,2,3$ respectively, completed symmetrically
and skew-symmetrically. Each $C,F$ occupies the leading $4\times4$ corner
of half-width at most two and three respectively. Use
$$
 G_{ab}=Y_a+F_{ab}+\lambda M(X,Y)(K_{a+1}-K_a)
                  -\tfrac a2(K_a-K_{a-1})
$$
with zero-rate terms omitted. The scalar $\beta_{abc}$ on labels
$(a,b,r),(b,c,s)$ is $u+sv$ using the two coefficients stored
at index $(a,b,r,c)$ in the first of the last two arrays. Similarly
$\gamma_{abc}=u'+rv'$ uses coefficients stored at index $(c,b,s,a)$
in the second of these arrays. Both use denominator $D$.

Both $P,A$ have half-width three. With both indices at least six, they
use a common symmetric convolution stencil. Columns beyond column 12
of either adjacent product are translations of that column. The matrix
$T$ has half-width at most six. When both indices are at least nine,
all intermediate indices are at least six. The $W$ terms cancel
independently of the letters, and the common convolution stencils of
$Y,P$ commute. Thus $T$ is supported on the first 15 coordinates.
Only the first 21 input columns of the two-factor products can contribute
there, via the first 18 intermediate coordinates. The extra scalar
terms use only $w_0,z_0$ and the first four components of
$x,y$, so they obey the same cutoffs. For the separate product
checks in columns 0 through 12 the output support lies in rows 0 through 18.

For fixed row sizes both $P$ and $A$ vary affinely in $r$.
An intermediate-surplus factor is the average of its zero- and
two-surplus versions. The verifier includes all extreme-surplus
combinations with matching heights, even without requiring the middle
subset to be identical. Each sign test is affine in each exterior surplus separately,
including those of $cf$ and $da$. Indeed $\beta_{bcf}$ depends
affinely on the former surplus and $\gamma_{dab}$ on the latter,
and the multipliers are independent of $cf$ and $da$, respectively. Thus every sign
test is a convex combination of tests using only exterior extrema.
Every actually occurring combination of adjacent labels is included,
since matching heights is the only compatibility condition imposed
on the exterior rows.
This reduction is only applied to exterior factors. All 4096 center triples are enumerated. Center
triples with the same old labels and aggregate rates to every pair of
new labels give identical kernels. There are 529 distinct cases.
Keep one copy of identical restricted columns at each endpoint size,
recording $z_0$ and, when $z_0\ne0$, the label $cf$ on right columns.
Similarly retain $w_0$ and, when $w_0\ne0$, the label $da$ on left columns. This leaves 47,287,440 pairings covering all 268,435,456
words of seven rows.

For $\lambda=p/q$, use integer scales $D^2,D^3,2qD,2qD^3$ for
$P$ and $A$, $W$, $G$, $T$ respectively. Define
$$
 a_*=\gamma_{dab}w_0,\qquad b_*=(P_{bc}y)_0,
 \qquad y_*=(T_{abc}+B_{abc}+E_{abc})y-\beta_{bcf}z_0 A_{ab}^Te.
$$
The sign test is the dot product of the two columns
$$
 (x,\max(a_*,0),\max(-a_*,0)),\qquad (y_*,-b_*,b_*).
$$
The first column is nonnegative. For a fixed central edge $ab$ and
a fixed left input it is independent of all other rows on the right.
Compute both columns as integers at scales $D^4$ and $2qD^7$
respectively. In the arithmetic below write $x,y$ for these enlarged
integer columns. To test many left
columns $x$ at once set $Q=2^{30}$,
$R=1+\lfloor\max_x\sum_i x_i/Q\rfloor$,
$S=1+\lfloor\max_i|y_i|/Q\rfloor$. Put $t_i=\lfloor y_i/S\rfloor$ and round $x_i/R$ to
$l_i$ upwards when $t_i<0$, downwards otherwise. Since $x_i\ge0$,
$$
 x^Ty/(RS)\ge\sum_i l_i t_i.
$$
The absolute value on the right is at most $Q(Q+17)<2^{63}$. After
adding $2^{63}$ the integers fit in base-$2^{64}$ digits. Linearity
computes all digits in one packed integer without carry between final
digits. A set top bit proves the sign. All other cases are checked by
the full integer dot product.
