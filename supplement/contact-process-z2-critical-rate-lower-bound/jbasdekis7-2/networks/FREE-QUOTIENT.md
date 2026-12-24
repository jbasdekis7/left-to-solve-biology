# A strict survival gap from a free quotient

Let $\Lambda$ be a finitely generated group admitting a surjection
$$
 \pi:\Lambda\longrightarrow F
$$
onto a free group of finite rank at least two. Use **any** finite symmetric generating set without the identity for $\Lambda$, with Cayley edges $x\to xs$. Take unit recoveries and arrow rates $\lambda a_s$ with $a_s=a_{s^{-1}}>0$. Write $c$ for the global survival threshold and $P_t^\lambda(x,y)$ for the connection matrix.

**Theorem.** For some $v>c$ and $C,\kappa>0$,
$$
 \|P_t^\lambda\|_{2\to2}\le C e^{-\kappa t}\quad (0\le\lambda\le v,\ t\ge0). \tag{1}
$$
In particular the local survival threshold is strictly larger than $c$. For ordinary equal rates the [population limits](YAGLOM.md) apply. The graph need not be hyperbolic, the kernel of $\pi$ may be infinite, and the symmetries need not include any nonunimodular subgroup. Examples include arbitrary Cayley graphs of $F\times H$ for any finitely generated $H$.

We work on the tree of a free basis of $F$, writing $1$ for its identity. Let $o$ be the identity of $\Lambda$. The images of the generators of $\Lambda$ may be trivial or long words. Write $l\ge1$ for their maximum reduced length. A word always means a reduced word. The key estimates are for the total occupation times of entire fibers. By comparison, [the tilted proof](TILT.md) uses a height coming directly from graph symmetries. Here we instead use a family of prefix-free trials adapted to the actual probabilities of reaching the fibers.

## 1. The exponent for a family of incomparable targets

Write
$$
 q_\lambda(z)=\Pr_\lambda^{\{o\}}(\exists t:\ \xi_t\cap\pi^{-1}(z)\ne\varnothing),
 \qquad q(z)=q_c(z),\quad z\in F .
$$
The subcritical expected integrated population is finite by [the susceptibility argument](GROWTH.md), unchanged for fixed symmetric edge weights by using the weighted birth sum throughout.

We have $\sum_z q_\lambda(z)<\infty$ below $c$, by counting the initial site and all arrows from occupied sources. At every rate,
$$
 q_\lambda(zu)\ge q_\lambda(z)q_\lambda(u)
$$
by stopping on first reaching the fiber and continuing from a single reached site. The probabilities are positive, and increasing rates to $c$ gives their critical values by finite witnesses.

Call a set of words prefix-free if none is a proper initial segment of another. Then
$$
 \sup_{\mathcal A\ {\rm prefix\text{-}free}}\sum_{z\in\mathcal A}q(z)<\infty .\tag{2}
$$
Indeed take a finite family of nonempty words and first separate by common first letter and common last letter. Append one fixed letter $\tau$ to every word in a part so that arbitrary concatenations of the extended words are reduced, by avoiding the inverses of the first and last letters. Concatenations of $n$ words are all distinct because of the prefix condition. Their total hitting probability is at least
$$
 \left[q_\lambda(\tau)\sum_{z\text{ in part}}q_\lambda(z)\right]^n .
$$
Below $c$ this stays bounded in $n$ by the sum over the whole group. Take $\lambda\uparrow c$ and sum over the bounded number of parts to get (2). A family containing the empty word is trivial.

Define
$$
 d_*=\inf\left\{d>0:\sup_{\mathcal A\ {\rm prefix\text{-}free}}
       \sum_{z\in\mathcal A}q(z)^d<\infty\right\}.
$$
Then $0<d_*\le1$. The lower bound follows by taking entire spheres and using $q(z)\ge b^{|z|}$ for $b$ the minimum hit probability over the basis letters and inverses. Fix $\delta=1/10$ and choose
$$
 0<d_-<d_*<d_+,\qquad
 d_+-d_-<\delta d_+/2,\qquad (1+\delta)d_+<4/3 . \tag{3}
$$

There is a finite prefix-free family of nonempty codewords $u_i$ with a common first letter, with all their concatenations reduced, and numbers $0<b_i<1$ such that
$$
 b_i<q(u_i),\qquad\sum_i b_i^{d_-}>1 .\tag{4}
$$
To see this use the divergent supremum at $d_-$, take a part with common first and last letters, and append $\tau$ as above. The fixed lower bound on $q(\tau)$ suffices. For each codeword construct a trial at $c$ from a singleton. Within fixed graph radius $R$ and fixed time $T$ stop on first reaching relative projection $u_i$, and thin success to probability exactly $b_i$. The same $R,T$ work for the finite family. Each successful trial selects its unique first-arrival site and restarts there at the arrival time. All choices can be made equivariantly by left translation.

For real $M\ge1$, take all strings $w=u_{i_1}\cdots u_{i_n}$ stopped at the first index with
$$
 b(w)=b_{i_1}\cdots b_{i_n}\le 1/M ,
$$
using the empty string when $M=1$. They form a finite prefix-free family $\mathcal W_M$. We have
$$
 b_{\min}/M\le b(w)\le1/M,\qquad
 \sum_{w\in\mathcal W_M} b(w)^{d_+}
   \ge (b_{\min}/M)^{d_+-d_-}. \tag{5}
$$
Indeed the sum of the $d_-$ powers is at least one by (4), since replacing a prefix by its children increases that sum. Here $b_{\min}=\min_i b_i$.

## 2. Trials in a reserved branch

For $z\in F$, call a letter $\sigma$ forward if $z\sigma$ is reduced. For each such $\sigma$ write
$$
 U(z,\sigma)=\{w:\ z\sigma^{l+1}\ \text{is an initial segment of }w\}.
$$

At $c$ from $o$, let $X_{z,e}$ be the total occupation time in the fiber over $z$ using paths forbidden to enter any $U(z,\sigma)$ in projection, with at most one forward letter $e$ exempted. We count sites with multiplicity in time, so this is the time integral of the number of occupied sites of the restricted process in that fiber. We claim for every nonexempt forward $\sigma$ and every $w\in\mathcal W_M$ that
$$
 q(zv_\sigma w)\ge c_0\, b(w)\,\mathbb E(X_{z,e}\wedge M) ,\tag{6}
$$
where $v_\sigma$ is a fixed word beginning with $\sigma^{l+1}$, the indicated concatenation is reduced, and $c_0>0$ does not depend on $M,z,e,w$.

**Preparing the trial region.** Choose $v_\sigma$ to begin with a sufficiently long string of $\sigma$'s, followed by a letter ensuring that concatenation with any codeword is reduced. Choose its length so that all tree balls of radius $lR$ about $zv_\sigma$ and its codeword extensions lie in $U(z,\sigma)$. In the graph on $F$ with steps projected from the generators, take $V$ to be the component of $zv_\sigma$ within $U(z,\sigma)$. Every trial ball about the buffer endpoint or a later codeword endpoint projects into $V$. Indeed each vertex of a trial ball can be connected to its center inside that ball, and every codeword can be realized by some trial in such a ball. The translate $z^{-1}V$ depends only on $\sigma$.

In the projected generator graph choose a fixed path from $z$ to $zv_\sigma$ and let $a\to b$ be the first step entering $V$. Use the path up to $a$ and choose a path from $b$ to $zv_\sigma$ inside $V$. Specify generator lifts of these paths and of the crossing edge. They have uniformly bounded lengths by translation. Run a lower process outside $\pi^{-1}(V)$ from $o$, using only internal clocks. Let $B$ denote its total occupation time at the fiber over $a$.

We have $\mathbb E(X_{z,e}\wedge M)\le C\mathbb E(B\wedge M)$. Indeed the restricted paths defining $X_{z,e}$ are available to the lower process. Count its occupation over $z$ up to accumulated mass $M$. For each such site-time, during the next unit force the lifted path to the fiber over $a$ with probability at least a fixed positive constant. This lower bound is conditional on the past, including whether the mass cutoff has been reached. The resulting endpoint map between fibers is injective since it is right multiplication by a fixed group element. The integral of successful trials is thus at most $M$ and at most $B$. Taking expectations proves the comparison.

**Continuing each entry.** Conditional on the lower process, at each occupied site over $a$ consider all arrows of the specified generator crossing to a site over $b$. They form a Poisson process on those site-times with a fixed positive rate. Their clocks and all clocks internal to $\pi^{-1}(V)$ are independent of the lower process. Each entry starts an attempt. First use one unit to force the internal path to the fiber over $zv_\sigma$ with probability bounded below uniformly. Upon success use in sequence the trials making up $w$, with fresh independent thinning marks. A successful attempt gives a hit of $zv_\sigma w$ in projection.

Restrict entries first to a finite time horizon, and denote the corresponding lower occupation by $B'$. Let $Q$ count successful attempts. Conditional on the lower process we have
$$
 \mathbb E Q\ge c_1 B' b(w),\qquad
 \mathbb E Q^2\le C\big[B'b(w)+(B'b(w))^2\big]. \tag{7}
$$
The first assertion and the diagonal term follow by the Poisson intensity formula. For the off-diagonal term apply the second factorial moment formula to pairs of entries. We detail the interaction estimate.

Number the preliminary unit as stage zero, and codeword trials as $1,\ldots,n$. Let $p_j$ be the product of the $b_i$'s of the first $j$ codewords, with $p_0=1$. The probability of launching stage $j$ is at most $C p_j$, absorbing a factor $1/b_{\min}$. A stage follows only clocks in a fixed larger graph ball of radius $R_*$ about its launch center and for time at most $T_*$, stopping at the actual decision time. The center projection at stage $j\ge1$ is the buffer endpoint followed by the first $j-1$ codewords. Stage zero starts over $b$. Thus intersecting stage balls require $|i-j|\le C_*$, since all codeword lengths are positive, all concatenations reduced, and the preliminary path length bounded.

For a fixed entry time the probability kernel of the stage $j$ center, including nonlaunch as lost mass, has column sums at most $C p_j$ when summed over the entire input fiber. Indeed left multiplication by the kernel of $\pi$ is simply transitive on both the input and output fibers, and the law of the attempt is equivariant under this action. Summing a column therefore equals summing one row. Integrating over all entry times also, the mass of stage $j$ launches within distance $2R_*$ and time $T_*$ of a specified site-time is at most $C' p_j$. For the time factor, each realization's delay relative to entry allows an input time interval of length at most $2T_*$. The law of the delay and endpoint relative to the start does not depend on the entry time.

As in [the trial pair estimate](TILT.md), couple two attempts to independent explorations until the first encounter of simultaneously active stages with intersecting balls. Up to the encounter the clocks revealed in each time increment are disjoint and have the same law as in independent diagrams. Previously completed stages need no further disclosures. The encounter is at the later launch. The probability of joint success without an encounter is at most $b(w)^2$. At an encounter of stages $i,j$ the newly launched attempt still has to complete its remaining trials with fresh clocks, so the conditional probability of joint success is at most $b(w)/p_{\max(i,j)}$.

Fixing the first input and summing and integrating the second over all possible inputs, we can upper bound the encounter probability using the two nearby launches in independent diagrams. Including the completion factor gives at most
$$
 C p_i p_j\, b(w)/p_{\max(i,j)}
   = C b(w) p_{\min(i,j)}
$$
for each stage pair. This sums to at most $C' b(w)$, since $|i-j|\le C_*$ and $p_j\le(\max_i b_i)^j$. Conditioning up to a launch uses only the clocks already revealed chronologically, including the stage-terminating mark when a launch occurs at a preceding success. The new stage uses strictly future increments. As usual, order ties deterministically. Integrating over the first input now proves (7).

Cauchy–Schwarz gives a lower bound $c_2\min(1,B'b(w))$ on the conditional probability of success. Increase the entry horizon and take expectations. Since $b(w)\le1/M$, we have $\min(1,B b(w))\ge b(w)(B\wedge M)$. This proves (6).

## 3. A summable fractional moment

Set $u_M(z)=\max_e\mathbb E(X_{z,e}\wedge M)$. For every finite set $A\subset F$ there is a subset $A'\subset A$ of size at least $|A|/2$ on which the targets in (6) can all be chosen prefix-free, simultaneously for $z\in A'$ and $w\in\mathcal W_M$. Indeed at least half the elements $z$ of $A$ have at most one forward child with a descendant in $A$, counting the child itself. In the finite rooted tree formed by all prefixes of $A$, vertices with at least two children are fewer than leaves, and every leaf belongs to $A$. Take these good $z$ as $A'$. Choose an exemption maximizing $u_M(z)$. There are at least three forward letters, so one nonexempt letter $\sigma$ has no element of $A$ in the entire forward branch $z\sigma$.

The chosen branches are disjoint for distinct $z$. Within each, use prefix-freeness of $\mathcal W_M$. Hence by (5)–(6) and the defining bound at $d_+$,
$$
 \sum_{z\in A'} u_M(z)^{d_+}\le C M^{d_+-d_-}.
$$
Applying this to arbitrary finite subsets of the level sets gives, for $x>0$,
$$
 \#\{z:u_M(z)>x\}\le C M^{d_+-d_-} x^{-d_+}.
$$
Also $\#\{z:q(z)>x\}\le C x^{-d_+}$ by the same branch choice and $q(z\sigma)\ge q(z)q(\sigma)$.

Now set $a(z)=\max_e\mathbb E X_{z,e}^{1-\delta}$. By splitting the positive values into $(0,1)$ and the ranges $[2^j,2^{j+1})$,
$$
 a(z)\le q(z)+\sum_{j\ge0}2^{-j\delta} u_{2^{j+1}}(z).
$$
Test $q(z)$ at level $x/2$ and the successive terms at levels $c_3 x\,2^{-j\delta/2}$ summing to $x/2$. The counting bounds and (3) give
$$
 \#\{z:a(z)>x\}\le C x^{-d_+}.
$$
In particular $a$ is bounded, and $a\in\ell^p(F)$ for each $p>d_+$ by integrating the counting bound.

## 4. Interpolation and splitting paths

For $c/2\le\lambda<c$ let
$$
 G(z)=\int_0^\infty\sum_{\pi(y)=z} P_t^\lambda(o,y)\,dt,
 \qquad L=\|G\|_{\ell^2(F)} .
$$
Then $1\le L<\infty$ by the initial lifetime and subcritical integrability. Also $G(z^{-1})=G(z)$ by symmetry and left translation on $\Lambda$. Let $Y_z$ denote unrestricted total occupation of the fiber over $z$, at $\lambda$.

We have uniformly
$$
 \mathbb E_\lambda Y_z^2\le C L^3 .\tag{8}
$$
To prove this, first truncate at a fixed time and use the martingale predicting the total truncated occupation. A jump changing a site in the fiber over $h$ changes this prediction by at most $G(h^{-1}z)$ by additivity. The expected integrated number of such jumps is bounded by
$$
 G(h)+c\sum_s a_s G(h\pi(s)^{-1})\le C L ,
$$
counting recoveries and incoming arrows from occupied sources, with $s$ ranging over the generators. Thus the expected squared jump sum is at most $C L^3$, and the squared mean at most $L^2$. The computation is valid first in finite graph balls using full-space upper bounds. Increase the balls and time by monotone convergence.

Let $B(z)$ be the maximum mean of the restricted occupation defining $X_{z,e}$, now at rate $\lambda$. Its fractional moment is bounded by $a(z)$ by monotonicity. Its second moment is bounded by (8). Interpolation gives
$$
 B(z)\le C a(z)^{1/(1+\delta)} L^{3\delta/(1+\delta)},\qquad
 \|B\|_{4/3}\le C L^{3\delta/(1+\delta)} .\tag{9}
$$
The second estimate uses (3) and Section 3.

To split paths, consider any connection from $o$ to a site projecting to $g$ at time $t$. If its projection never leaves $1$, its integrated contribution is bounded by $B(1)1_{\{g=1\}}$. Otherwise let $h$ be the first vertex of largest word length reached along the projected path. It is reached by an arrow from a site with projection $k$ where
$$
 |h|-l\le |k|<|h| .
$$
The preceding path has projection of length at most $|k|+l$. It thus avoids every forbidden branch at $k$, since those begin at depth $|k|+l+1$.

For a fixed arrow head $x$ over $h$, sum the probability of the remaining constrained path over all targets $y$ over $g$. Reverse and translate by $y^{-1}$. The endpoints $y^{-1}x$ run bijectively over the fiber of $g^{-1}h$. Since the original remaining path never exceeds length $|h|$ in projection, in these translated coordinates it avoids every forward forbidden branch at $g^{-1}h$ except possibly the letter taking $h$ back toward $1$. Indeed any other forward letter continued for $l+1$ steps also extends $h$ without cancellation before translation. The time integral of this target sum is at most $B(g^{-1}h)$.

Count all candidate arrows, with independent past and future conditions at an inserted arrow. Integrating over the two elapsed times and using the preceding estimates gives
$$
 G(g)\le B(1)1_{\{g=1\}}+
 C\sum_{h\in F}\sum_s B(h\pi(s)^{-1}) B(g^{-1}h).
$$
This argument only requires the two separate path restrictions, with no conditioning on a chosen maximum. The last sum is a convolution of a sum of right translates of $B$ with the reflected function $B(z^{-1})$. Young's inequality and (9) now yield
$$
 L\le C\big(\|B\|_{4/3}+\|B\|_{4/3}^2\big)
 \le C' L^{6\delta/(1+\delta)}.
$$
The exponent is less than one, so $L$ is bounded uniformly as $\lambda\uparrow c$. Monotone convergence yields $G\in\ell^2(F)$ at $c$.

## 5. From square summability to the operator gap

Use the critical $G$ from now on. For any reduced concatenation $h k$ we have
$$
 G(h k)\le C G(h)G(k). \tag{10}
$$
Indeed $G$ changes by bounded factors under left or right multiplication by words of fixed bounded length. For right multiplication force the corresponding lifted path over one extra unit from each possible occupied site, with injective endpoint map. Integrate and use inversion symmetry for left multiplication.

If both $h,k$ are nonempty, interpolate the projected steps of any witnessing path to $hk$ by tree geodesics. Some step passes through $h$. Count such arrows, whose projected tails $a$ and heads $b$ are within distance $l$ of $h$. There are only boundedly many possible projected labels and generators. The integrated contribution for each label and generator is bounded by its rate times $G(a)G(b^{-1}hk)$, by summing the two separate connection probabilities before and after the inserted arrow. Bounded-factor comparison gives (10). Empty words are immediate from $G(1)\ge1$.

By (10), $S_n=\sum_{|z|=n}G(z)^2$ satisfies $S_{n+m}\le C^2 S_n S_m$. Since $S_n\to0$, choosing $n$ with $C^2 S_n<1$ gives exponential decay. In particular
$$
 \sum_{n\ge0}(n+1)\sqrt{S_n}<\infty .\tag{11}
$$

We recall the free group convolution estimate of Haagerup. If $f$ is supported on words of length $n$, then
$$
 \|f*g\|_2\le (n+1)\|f\|_2\|g\|_2 .
$$
Indeed separate the products by the number $j$ of cancellations. The product word then splits uniquely as $uv$ with $|u|=n-j$ and the summands are $f(uw)g(w^{-1}v)$ over $|w|=j$, both arguments written without cancellation. Apply Cauchy–Schwarz in $w$ and sum over $u,v$, dropping the restriction on their concatenation after squaring. The two factors sum to the squared norms or less, since the prescribed suffix or prefix length $j$ splits each input word uniquely. Sum the $n+1$ bounds.

Put $p_t(z)=\sum_{\pi(y)=z}P_t^c(o,y)$. On the block from the fiber of $x$ to that of $y$ in $F$, the matrix $P_t^c$ has constant row and column sums $p_t(x^{-1}y)$ by translation, symmetry and inversion.

Apply the row and column sum estimate to each block and then the convolution estimate in projection to the vector of input norms on the fibers. Right and left convolution have the same norm by inversion. Thus
$$
 \|P_t^c\|_{2\to2}\le
 \sum_{n\ge0}(n+1)\left(\sum_{|z|=n}p_t(z)^2\right)^{1/2}.
$$
Each $p_t(z)$ tends to zero and is bounded by $G(z)$, since a site occupied at time $t$ stays occupied until its next recovery, so $p_t(z)\le\int_t^\infty p_s(z)\,ds$. Dominated convergence using (11) proves $\|P_t^c\|\to0$.

Choose one time with norm below one. Continuity in $\lambda$ of the connection operator at fixed time follows by ordered-walk row and column tails and finite-ball approximation. This strict bound persists at some $v>c$. Submultiplication and monotonicity give (1), which excludes repeated local occupation by finite expected occupation time.
