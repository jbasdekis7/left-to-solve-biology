## Upper bound using endpoint-dependent bases

With recovery rate one and birth rate $\lambda=2743/5000$ per occupied
neighbor, the ordinary square-lattice contact process survives from one
site with probability at least
$$
 \delta=\frac{286133105637956703085346855303}{1000000000000000000000000000000}.
$$
Run `python3 -I -S conewin_compact.py` to check the integer certificate.

Retain at most four sites per diagonal $x+y=i$. From a neighboring
diagonal of size $b$ into one of size $a$, at most $2a$ of the $2b$
edges hit retained sites. If $a=b>0$, the targets contain the union
of $b$ integers with their unit translate, hence at least $b+1$ sites.
Select exactly
$$
 m(a,b)=\mathbf1_{a<4}\max\{2(b-a),\mathbf1_{a=b>0}\}
$$
eligible edges each way by a deterministic rule. Keep their original
arrows and the original recoveries. The retained sites stay inside the
full process. Their counts are Markov since the middle letter $b$ of
$abc$ increases at rate $\lambda(m(b,a)+m(b,c))$ and decreases at rate
$b$. Births are dominated by linear pure birth at rate $4\lambda$ per
particle.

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
For every triple the verifier checks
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
For the rates $s_d$ of middle-letter jumps $b\to d$, define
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
for every word $mdabcfg$. Moving $L$ through $R$ gives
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

Divide stored entries by $D=10^{15}$. Use five head rows followed by
a common tail, with $r_i=1$ for $i\ge5$. The upper diagonals of $K,Y$
are at offsets $0,1,2$ and $1,2,3$ respectively, completed symmetrically
and skew-symmetrically. Each $C,F$ occupies a $4\times4$ corner
of half-width at most two and three respectively. Use
$$
 G_{ab}=Y_a+F_{ab}+\lambda m(a,b)(K_{a+1}-K_a)
                  -\tfrac a2(K_a-K_{a-1})
$$
with zero-rate terms omitted.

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
leaves 3,140,625 tests covering all $5^7$ words.

For $\lambda=p/q$, use integer scales $D^2,D^3,2qD,2qD^3$ for
$P$ and $A$, $W$, $G$, $T$ respectively. Compute $y=Tv$ exactly on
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
