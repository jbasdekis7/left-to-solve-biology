## Upper bound using four colors

With recovery rate one and birth rate $\lambda=1/2$ per occupied
neighbor, the ordinary square-lattice contact process survives from one
site with probability at least
$$
 \delta=\frac{3105996594721157467156305952809}{12500000000000000000000000000000}.
$$
Run `python3 -I -S bridge500_compact.py` to check the integer certificate.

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
Use the row type $u(X)$ equal to its size except that
$\{0,2\}$ and $\{1,3\}$ have type 5. Thus for two sites,
type 2 means adjacent colors and type 5 means opposite colors.
Write
$$
 m(a,b)=\mathbf1_{a<4}\max\{2(b-a),\mathbf1_{a=b>0}\},
 \qquad r=M(X,Y)-m(a,b).
$$
Use the pair label $k(X,Y)=(u(X),u(Y),t)$ as follows.

* If neither row has type 5, take $t=r$.
* Between types 2 and 5 in either order, take $t=1$ if the
  unique common neighbor color of the adjacent pair is a member
  of the opposite pair. Otherwise take $t=0$.
* In all other cases involving type 5, take $t=0$.

There are 51 labels. The tag $t$ is in $\{0,1,2\}$ and the
surplus $r$ is determined by the label. Indeed when either row
has type 5, $r$ is one if both sizes are positive and less than
four, and zero otherwise. The verifier checks these rules on all
256 ordered pairs. In a triple $XYZ$ the center $Y$ changes to
$Y\triangle\{i\}$ at rate one if $i\in Y$, and at rate
$\lambda(|X\cap D_i|+|Z\cap D_i|)$ otherwise. The verifier uses
these actual subset transitions.

### Transfer matrices for rows

Write $ab$ for the full label on neighboring rows of sizes $a,b$,
including both row types and the tag. A triple in a subscript means
the actual three subsets with the labels induced by those subsets.
Triples with the same two labels can give different distributions
of new labels.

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
On any word padded with four or more zeros at each end put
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

Choose a matrix $B_{abc}$ supported in the first four rows and
columns for each pair of successive edge labels, with $B_{000}=0$. Add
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

Independently choose matrices $E_{abc}$ with the same support
restriction and $E_{000}=0$. Use the previous row $d$
to add a correction in the opposite direction,
$$
 \mathbf1^T U L E_{abc} V e -
 \mathbf1^T U' L E_{dab} P_{bc} V e,
 \qquad U=U'P_{da}.
$$
The second term at one center cancels the first at the preceding
center. Again the boundary terms vanish after zero padding.

Independently, choose matrices $H_{abcf}$ and $N_{dabc}$ supported
in the first four rows and columns and vanishing at four empty rows.
Here the four subscripts distinguish these matrices from the scalar
function $H$. Write
$U=U'P_{da}=U''P_{md}P_{da}$ and $V=P_{cf}V'=P_{cf}P_{fg}V''$.
Add
$$
 \mathbf1^T U L H_{abcf}V'e-\mathbf1^T U P_{ab} L H_{bcfg}V''e
 +\mathbf1^T U'L N_{dabc}Ve-\mathbf1^T U''L N_{mdab}P_{bc}Ve .
$$
The first two terms telescope toward the next center and the last
two toward the preceding one. Extend the padding by zeros at either
end as needed. The four uncanceled terms vanish since all their
arguments are empty.

For any six-row word $s$, let $Q_s$ be a scalar, with
$Q_{000000}=0$. Write $R_s=Q_s ee^T$ and add
$$
 \mathbf1^T U''L R_{mdabcf}V'e -
 \mathbf1^T U'L R_{dabcfg}V''e.
$$
The second term cancels the first at the next center, with both
boundary terms zero after padding.

For every sequence of rows with sizes $mdabcfg$ and associated labels,
and every pair of input coordinates $i,j$, put
$$
 u=e_i,\quad v=e_j,\quad
 w=A_{md}u,\qquad x=A_{da}w,\qquad z=P_{fg}v,\qquad y=P_{cf}z.
$$
The verifier checks
$$
 \begin{aligned}
 &x^T(T_{abc}+B_{abc}+E_{abc})y
 -(A_{ab}x)^T B_{bcf}z-w^TE_{dab}P_{bc}y \\
 &+x^TH_{abcf}z-(A_{ab}x)^TH_{bcfg}v
 +w^TN_{dabc}y-u^TN_{mdab}P_{bc}y \\
 &+Q_{mdabcf}u_0z_0-Q_{dabcfg}w_0v_0\ge0.
 \end{aligned}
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
For tag zero use entries of the $C,F$ arrays indexed by the two
row types. For tag one use $R,S$ instead, both indexed from one.
For tag two use $2R-C,2S-F$ at the corresponding indices.
Use five head rows followed by
a common tail, with $r_i=1$ for $i\ge5$. The upper diagonals of $K,Y$
are at offsets $0,1,2$ and $1,2,3$ respectively, completed symmetrically
and skew-symmetrically. Each $C,F$ occupies the leading $5\times5$ corner
of half-width at most two and three respectively. Use
$$
 G_{ab}=Y_a+F_{ab}+\lambda M(X,Y)(K_{a+1}-K_a)
                  -\tfrac a2(K_a-K_{a-1})
$$
with zero-rate terms omitted. The next arrays represent the matrix
entries of $B,E$ using the consecutive full labels $(u,v,r),(v,w,s)$,
where $u,v,w$ are row types and $r,s$ are their tags. The list
of terms is R00, L00, L30, R03, L03. A term with prefix R and digits $i,j$ contributes
$(h+sk)e_i e_j^T$ to $B_{abc}$ using the two coefficients at index
$(u,v,r,w)$. A term with prefix L and digits $i,j$ contributes
$(h'+rk')e_i e_j^T$ to $E_{abc}$ using coefficients at index
$(w,v,s,u)$. All coefficients use denominator $D$.

The next arrays encode the four-row shifts for the terms H00, W00, H02, W10.
For three successive labels $(a,b,r),(b,c,s),(c,f,t)$, with row types
in the first two positions, a term with prefix H and digits $i,j$
contributes
$$
 \frac1D\sum_{h,k=0}^1 U[a,b,r,c,h,f,k]s^h t^k
$$
to entry $(i,j)$ of the corresponding matrix $H$. Here $U$ denotes
the integer array for this term. The same rule applied to the reversed
labels $(f,c,t),(c,b,s),(b,a,r)$ gives the entry of $N$ for a term
with prefix W.

The last table lists sparse six-row terms. Each record
$(a,b,i,c,j,d,t,e,h,f,r,g)$ contributes to $Q$ only on the six
row types $(a,b,c,d,e,f)$ when their five consecutive tags
$(s_1,s_2,s_3,s_4,s_5)$ satisfy $s_3=t$. Its contribution is
$$
 \frac gD s_1^i s_2^j s_4^h s_5^r.
$$
Each exponent is zero or one, with $0^0=1$. Every record has
at least one nonzero row type.

Both $P,A$ have half-width three. With both indices at least six, they
use a common symmetric convolution stencil. Columns beyond column 12
of either adjacent product are translations of that column. The matrix
$T$ has half-width at most six. When both indices are at least nine,
all intermediate indices are at least six. The $W$ terms cancel
independently of the letters, and the common convolution stencils of
$Y,P$ commute. Thus $T$ is supported on the first 15 coordinates.
Only the first 21 input columns of the two-factor products can contribute
there, via the first 18 intermediate coordinates. The extra terms
use only the first four coordinates of $u,v,w,z$ and the first seven
coordinates of $x,y$, so they obey the same cutoffs. For the separate product
checks in columns 0 through 12 the output support lies in rows 0 through 18.

For fixed row types, every tag that occurs is either zero or the
largest available tag for those types, except when the intermediate
tag one lies strictly between tags zero and two. The verifier checks
all exterior choices of extreme tags with matching types. Each sign
test is affine separately in each exterior tag. Indeed $P,A$ depend
affinely on the tag and the physical surplus is either equal to the
tag or constant. Also $B_{bcf}$ depends affinely on the tag of $cf$
and multiplies a term independent of $cf$. The same property holds for
$E_{dab}$ with respect to $da$. For the four-row shifts, each matrix
uses only two exterior tags at most, separately affinely. The
multiplied columns use neither of those tags. The same argument for
$Q$ uses the fact that its third tag always lies on a central edge.
In its positive term the only exterior edge outside the six rows is
$fg$, used by $z$. In its negative term that edge is $md$, used by
$w$. Hence every test using an intermediate tag is a convex combination
of extreme tests. The reduction applies
only to the exterior edges. All 4096 center triples are enumerated. Center
triples with the same old labels and aggregate rates to every pair of
new labels give identical kernels. There are 603 distinct cases.
Keep one copy of identical restricted columns at each endpoint type,
recording the needed entries of $z,v$ and the label $cf$ when
any is nonzero. Also keep the label $fg$ when any needed entry of
$v$ is nonzero. Similarly retain $w,u$ and the labels $da,md$ on
left columns. This leaves 108,244,735 pairings covering all 268,435,456
words of seven rows.

For $\lambda=p/q$, use integer scales $D^2,D^3,2qD,2qD^3$ for
$P$ and $A$, $W$, $G$, $T$ respectively. Define
$$
 y_*=(T_{abc}+B_{abc}+E_{abc})y-A_{ab}^TB_{bcf}z
 +H_{abcf}z-A_{ab}^TH_{bcfg}v .
$$
Begin with the two columns $x,y_*$. For every term
$\eta_{dab} e_i e_j^T$ of $E_{dab}$ set
$a_*=\eta_{dab}w_i$, $b_*=(P_{bc}y)_j$. Append
$$
 (\max(a_*,0),\max(-a_*,0)),\qquad (-b_*,b_*),
$$
respectively. For each entry $(i,j)$ of $N$ do the same with
$(a_*,b_*)=((N_{dabc})_{ij}w_i,-y_j)$ and again with
$(a_*,b_*)=((N_{mdab})_{ij}u_i,(P_{bc}y)_j)$.
Finally, for each six-row record matching the central edges, split
the corresponding contribution as a product $ab$ of a left and a
right factor. Put the signed coefficient, the central tag powers,
the left exterior tag powers and the component $u_0$ or $w_0$ in
$a$. Put the right exterior tag powers and the component $z_0$ or
$v_0$ in $b$. Each side includes the indicators for its own exterior
types. Append $(\max(a,0),\max(-a,0))$ to the left column and
$(b,-b)$ to the right. The resulting dot product is the required sign
test.
The first column is nonnegative. For fixed central edges $ab,bc$ and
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
The absolute value on the right is at most $Q(Q+n)<2^{63}$ where $n$ counts the enlarged coordinates. Each six-row record
adds at most four coordinates, two for each translate. After
adding $2^{63}$ the integers fit in base-$2^{64}$ digits. Linearity
computes all digits in one packed integer without carry between final
digits. A set top bit proves the sign. All other cases are checked by
the full integer dot product.
