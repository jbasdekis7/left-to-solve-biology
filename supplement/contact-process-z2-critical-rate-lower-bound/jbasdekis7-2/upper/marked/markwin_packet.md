## Upper bound using marked pairs

With recovery rate one and birth rate $\lambda=8/15$ per occupied
neighbor, the ordinary square-lattice contact process survives from one
site with probability at least
$$
 \delta=\frac{27991152717305968726148437863}{100000000000000000000000000000}.
$$
Run `python3 -I -S markwin_compact.py` to check the integer certificate.

### A retained process with marked pairs of neighboring counts

Fix recovery rate one and arrival rate $\lambda$ per directed edge of
the square lattice. On diagonal $x+y=i$ retain a set of at most four sites.
Index these sites by their first coordinates. A site on a neighboring
diagonal has two possible targets, whose first coordinates are consecutive.
Record the height of each retained set. Between neighboring heights 1 and
2, in either order, we may additionally record a mark. A mark certifies
that at most one of the two sites is adjacent to the singleton. No
condition is imposed without a mark. Marks are part of the retained
state and need not be assigned to every qualifying pair.

#### Basic rates

For target height $b$ and source height $a$ put
$$
  m(b,a)=\mathbf 1_{b<4}\max\{2(a-b),\mathbf1_{b=a>0}\}.
$$
At most $2b$ of the $2a$ arrows point at retained sites. When $a=b>0$,
the possible targets include $a$ integers and their unit translate,
hence at least $a+1$ integers. This proves the basic count of eligible
edges. A mark gives at least one more eligible edge. Indeed for
$(b,a)=(1,2)$ it gives at least three instead of two, and for $(2,1)$
it gives at least one instead of zero.

Write a local state as $a,r,b,s,c$ with marks $r,s\in\{0,1\}$
on the two incident pairs. Let $0\le\gamma_{arbsc}\le1$ be arbitrary.
Keep $B=m(b,a)+m(b,c)$ basic incoming edges at rate $\lambda$ and
$r+s$ further edges at rate $\lambda\gamma_{arbsc}$. Every
retained recovery is kept. A change of height at the center clears both
incident marks. Further edges always produce an unmarked outcome.
Basic edges and recoveries are assigned to outcomes as follows.

#### Assignment of new marks

Let $d=b\pm1$ be the new height. Only neighboring heights adding up
with $d$ to three, both heights positive, can receive a new mark.
Use the indicated numbers of basic edges on arrivals or recovery
clocks on removals. The other outcomes remain unmarked.

If just one incident pair can be marked, denote the opposite neighboring
height by $t$. The numbers assigned to a new mark are

| Change | Neighbor to mark against | Number |
| --- | ---: | ---: |
| $0\to1$ | 2 | $2+2t-\min(t,2)$ |
| $1\to2$ | 1 | $m(2,t)$ |
| $2\to1$ | 2 | 1 |
| $3\to2$ | 1 | 2 |

* Two distinct sites have at most one common neighbor on the center
  diagonal. For $0\to1$ at most two of the four arrows from that pair
  hit this common neighbor, and at most $\min(t,2)$ arrows from the
  other side do. Every remaining landing position qualifies.
* For $1\to2$ let $D$ be the two positions adjacent to the neighboring
  singleton. If the current center site is outside $D$, any addition
  qualifies. Otherwise any incoming edge landing outside $D$ qualifies.
  The opposite side has at least $m(2,t)$ such edges.
* For $2\to1$ there is at most one recovery leaving a singleton
  adjacent to both neighboring sites. For $3\to2$ there is at most one
  recovery leaving the exact pair adjacent to the neighboring singleton.

If both sides can be marked, the following assignments are used.
The entries give rates divided by $\lambda$ on arrival rows and rates
on recovery rows.

| Change | Left only | Right only | Both |
| --- | ---: | ---: | ---: |
| $0\to1$ | 1 | 1 | 2 |
| $1\to2$ | 0 | 0 | 0 |
| $2\to1$ | $1/2$ | $1/2$ | 0 |
| $3\to2$ | $1/2$ | $1/2$ | 1 |

For $0\to1$ both neighboring heights are two. The eight incoming edges
are all eligible. At least four qualify for each side. At least two
qualify for both, since at most two landing positions are forbidden
and each neighboring pair sends at most three of its four arrows
into any fixed two positions. Reserve two edges qualifying for both
marks. At least two of the remaining edges qualify on each side, so
choose one distinct edge for each single mark.

For $2\to1$, designate one qualifying removal per side. At a designated
recovery issue its mark with probability one half. If the two designated
removals coincide, use a fair coin to choose one of the two marks.
For $3\to2$ the two sets of at least two qualifying removals out of
three overlap. Use one common removal for both marks, leaving at least
one qualifying removal on each side. Use the same fair-coin rule to
assign the two half rates.

#### Coupling

The choices above use at most the basic number of edges, and one may
fill any unassigned basic or further slots with arbitrary remaining
eligible edges. Choices of edges, positions and designated removals
can be made deterministically, for instance in lexicographic order,
with independent uniform marks on the clocks for thinning and fair
coins. All choices are made from the state just before the event.
The rates of the recorded changes depend only on the heights and
marks. Thus the recorded process is Markov. Its retained sets stay
inside the full process in the common graphical construction. Births
are dominated by a linear pure birth process of per-particle rate
$4\lambda$, so there is no explosion from finite sets.


### Transfer matrices for marked words

Write $ab$ for the full edge label, including its mark when present.
A triple $abc$ denotes two labels with matching middle height. On
increasing or decreasing $b$ to $d$, both new labels in $adc$ include
the marks assigned in that outcome. All admissible labelings are
tested, even if some are never reached.

Use finitely supported columns indexed from zero, with first unit
vector $e$. The tridiagonal $L$ has diagonal $r_i+r_{i+1}$ and adjacent
entries $L_{i-1,i}=L_{i,i-1}=-r_i$, so $\mathbf1^TL=r_0e^T$.
For each ordered pair put
$$
 J_{ab}=K_a+C_{ab},\quad P_{ab}=I-LJ_{ab},\quad A_{ab}=I-LJ_{ab}^T.
$$
Thus $P_{ab}L=LA_{ab}^T$. Since $K_0$ is symmetric, $K_0e=0$ and
$C_{00}=0$, we have $P_{00}e=A_{00}e=e$ and
$\mathbf1^TP_{00}=\mathbf1^T$.

Use a basis $B^R_a$ at each right endpoint and $B^L_c$ at each left
endpoint. Each has the form $B=(I-\Theta)^{-1}$ with $\Theta$ zero
except for nonnegative entries $(i,i-1)$ at $i=1,2,3$. Thus
$B=I+\Theta+\Theta^2+\Theta^3\ge0$. The two vacuum bases fix $e$.
For all 147 triples the verifier checks
$$
 (B_a^R)^{-1}P_{ab}P_{bc}\ge0,\qquad
 (B_c^L)^{-1}A_{bc}A_{ab}\ge0
$$
entrywise. In particular both products themselves are nonnegative.
On any word padded with three
or more zeros at each end put
$$
 H=\mathbf1^T P_{a_0a_1}\cdots P_{a_{m-1}a_m} e .
$$
Padding is immaterial, so we can group factors in pairs to obtain
$H\ge0$. The empty value is one and the singleton value is
$\mathbf1^TP_{01}P_{10}e=1-\delta$.

Write $W_{abc}=J_{ab}P_{bc}+J_{bc}$, so $P_{ab}P_{bc}=I-LW_{abc}$.
For the rates $s_d$ of middle-letter jumps $b\to d$ including their new marks, define
$$
 T_{abc}=\sum_d s_d(W_{adc}-W_{abc})+G_{ab}P_{bc}-A_{ab}^TG_{bc}.
$$
The first row and column of $G_{00}$ vanish. With $R,S$ the prefix and
suffix products outside the two affected factors, the negative generator
of $H$ is
$$
 \sum_{\rm centers}\mathbf1^TRL T_{abc}S e.
$$
Indeed the extra $G$ terms telescope since $P_{ab}L=LA_{ab}^T$ and
the two boundary terms vanish.

The verifier checks entrywise
$$
 (A_{da}A_{md}B_m^L)^T T_{abc}(P_{cf}P_{fg}B_g^R)\ge0
$$
for every marked word $mdabcfg$. Moving $L$ through $R$ gives
$\mathbf1^TRL=r_0x^T$, where $x$ is the corresponding $A$ factors
in reverse order applied to $e$. Pad as needed to write
$x=A_{da}A_{md}x'$ and $S e=P_{cf}P_{fg}y'$, with even numbers of
factors in $x',y'$. Both are nonnegative by the product conditions.
Moreover $(B_m^L)^{-1}x'\ge0$ and $(B_g^R)^{-1}y'\ge0$ by applying
the stronger product conditions to the outermost two factors in each
of these vectors. An empty product gives $e$ at a vacuum endpoint.
Hence every summand is nonnegative. The jump chain held at extinction
has nonincreasing expected $H$, finite since only finitely many states
are reachable in any fixed number of jumps. The probability of
extinction by any given jump is bounded by this expectation. Passing
to the limit proves the claim.

### Finite arithmetic

The transfer and rate table stores integers with denominator $D=10^{15}$.
Index the 25 unmarked labels by lexicographic order, followed by
the marked labels $(1,2,1)$ and $(2,1,1)$. On the latter labels,
the two entries of the $R,S$ tables replace $C,F$ respectively.
The 22 entries of the gain table specify $D\gamma_{arbsc}$, in
lexicographic order of the two label indices among triples carrying
at least one mark. Use five head rows followed by
a common tail, with $r_i=1$ for $i\ge5$. The upper diagonals of $K,Y$
are at offsets $0,1,2$ and $1,2,3$ respectively, completed symmetrically
and skew-symmetrically. Each $C,F$ occupies a $4\times4$ corner
of half-width at most two and three respectively. Use
$$
 G_{ab}=Y_a+F_{ab}+\lambda m(a,b)(K_{a+1}-K_a)
                  -\tfrac a2(K_a-K_{a-1})
$$
with zero-rate terms omitted. This formula uses only the basic
count even on a marked pair. The gauge terms telescope for any
choice of $G$ with the required vacuum rows and columns.

Both $P,A$ have half-width three. With both indices at least six, they
use a common symmetric convolution stencil. Columns beyond column 12
of either adjacent product are translations of that column. The matrix
$T$ has half-width at most six. When both indices are at least nine,
all intermediate indices are at least six. The $W$ terms cancel
independently of the letters, and the common convolution stencils of
$Y,P$ commute. Thus $T$ is supported on the first 15 coordinates.
Only the first 21 input columns of the two-factor products can contribute
there, via the first 18 intermediate coordinates. The basis factors
affect only the first four coordinates. Their three stored coefficients
in $\Theta$ have denominator $1000$, so $B$ has denominator $10^9$.
Identical restricted
columns with the same connecting letter give identical tests. This
leaves 4,832,529 tests covering all 129,627 marked words.

For $\lambda=p/q$, use integer scales $D^2,D^3,2qD,2qD^4$ for
$P$ and $A$, $W$, $G$, $T$ respectively. Each jump rate has denominator
$2qD$, including the half rates and thinned arrows. Compute $y=Tv$ exactly on
integer coordinates for each right column $v$. To test many left
columns $x$ at once set $Q=2^{28}$,
$R=1+\lfloor\max_x\sum_i x_i/Q\rfloor$,
$S=1+\lfloor\max_i|y_i|/Q\rfloor$. Write $l_i=\lfloor x_i/R\rfloor$
and $t_i=\lfloor y_i/S\rfloor$. Because $x_i\ge0$,
$$
 x^Ty/(RS)\ge\sum_i l_it_i+\sum_i\min(t_i,0).
$$
The absolute value on the right is at most $Q(Q+15)<2^{63}$. After
adding $2^{63}$ the integers fit in base-$2^{64}$ digits. Linearity
computes all digits in one packed integer without carry between final
digits. A set top bit proves the sign. All other cases are checked by
the full integer dot product.
