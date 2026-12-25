# A finite matrix product that clusters is never a survival certificate

Checked inside the project by a second reader. No outside review yet.

By @jbasdekis7 with Claude Code (Claude Opus 5.6) and subagents, 25 December 2026.

R. Holley and T. M. Liggett, *The survival of contact processes*, Ann. Probab. 6 (1978), 198–206, proved survival with the help of a renewal measure. The upper bounds in [this folder](upper/README.md) use the same principle with matrix products: a superharmonic function that is less than one somewhere proves survival. The argument below plays a volume term against a boundary term in a stationary law. This is an old idea for spin systems. See for instance R. A. Holley and D. W. Stroock, *In one and two dimensions, every stationary measure for a stochastic Ising model is a Gibbs state*, Comm. Math. Phys. 55 (1977), 37–45. We checked the bibliographic data of these two papers, but did not consult their full text for this note. The proofs below do not use them. They use standard facts on the contact process: the graphical representation, monotonicity, self-duality, and the fact that a stationary law gives mean zero to the generator applied to a function of finitely many sites. For these facts see the book T. M. Liggett, *Interacting Particle Systems*, Springer, 1985. We did not re-read it for this note.

A related published result is in L. Fredes and J.-F. Marckert, *Invariant measures of interacting particle systems: algebraic aspects*, ESAIM Probab. Stat. 24 (2020), 526–580, [arXiv:1711.07713](https://arxiv.org/abs/1711.07713). By its abstract, contact processes have no Markov law with finite memory as an invariant law. (The trivial point mass at the empty configuration has to be excepted.) We know this paper only from search results that report its abstract. The connection is duality: for an invariant Markov law with finite memory on the line, the probabilities that finite sets are empty would form a finite matrix product $H$ with $\mathcal LH=0$.

## 1. Setting and results

**Graph.** Let $S$ be a finite nonempty set and let $G$ be a connected graph with vertex set $V=\mathbb Z\times S$. The set $\lbrace i\rbrace\times S$ is row $i$. Edges join sites of the same row or of consecutive rows. There are no loops. Finitely many parallel edges are allowed and are counted with multiplicity. The shift $(i,s)\mapsto(i+1,s)$ is an automorphism. Let $d$ be the maximal degree. Examples are the line, the cylinders $\mathbb Z\times\mathbb Z_w$ for $w\ge2$, and $\mathbb Z^2/\langle(w,-w)\rangle$ for $w\ge1$ with the diagonals $x+y=i$ as rows. If only a power of the shift is an automorphism, group rows into blocks.

**Process.** Infected sites recover at rate $1$. Each edge transmits the infection in each direction at rate $\lambda>0$. For $A\subset V$ and $y\in V$ let $n_y(A)$ be the number of edges from $y$ to $A$. For finite $A$ the generator is
$$
 \mathcal LH(A)=\sum_{x\in A}[H(A\setminus x)-H(A)]+\lambda\sum_{y\notin A}n_y(A)[H(A\cup y)-H(A)].
$$
The process survives if it has positive probability never to reach $\varnothing$ from one site. Since $G$ is connected, this does not depend on the site, and it is equivalent to survival from any finite nonempty set.

**Superharmonic functions.** Here this means a function $H\ge0$ on the finite subsets of $V$ with $H(\varnothing)=1$ and $\mathcal LH\le0$.

**Lemma 0.** If $H$ is superharmonic, then $H(A)\ge P(\text{the process started from }A\text{ dies out})>0$ for every finite $A$.

*Proof.* Let $X_n$ be the jump chain, held at $\varnothing$. Let $\mathbb E^A$ be the expectation for $X_0=A$. Then $\mathbb E^AH(X_{n+1})\le\mathbb E^AH(X_n)$. Hence $H(A)\ge\mathbb E^AH(X_n)\ge P^A(X_n=\varnothing)$. Let $n\to\infty$. The total jump rate of a set $A$ is at most $(1+d\lambda)|A|$, so there is no explosion and extinction happens after finitely many jumps. Its probability is positive since all sites can recover before any transmission. $\square$

So $H(A)<1$ for one finite $A$ proves survival. Such an $H$ is called a survival certificate.

**Matrix products.** Let $\mathcal S$ be the finite set of all subsets of $S$, with $\varnothing\in\mathcal S$ written as $0$. A finite set $A\subset V$ is a word of letters $a_i\in\mathcal S$, where $a_i$ is the content of row $i$. All but finitely many letters are $0$. A *finite matrix product* is a function
$$
 H(A)=\ell P_{a_m}P_{a_{m+1}}\cdots P_{a_n}r\qquad(\text{all sites of }A\text{ in rows }m,\dots,n) \tag{1}
$$
with real $D\times D$ matrices $P_a$ $(a\in\mathcal S)$, $D<\infty$, a row vector $\ell$ and a column vector $r$ such that $\ell P_0=\ell$, $P_0r=r$, $\ell r=1$. Thus $H(\varnothing)=1$ and the choice of $m,n$ does not matter. The entries may have any sign.

**Clustering.** The product (1) *clusters* if for all finite words $A,B$
$$
 H(A0^mB)\to H(A)H(B)\qquad(m\to\infty). \tag{2}
$$

**Theorem 1.** Let $H$ be a finite matrix product that is superharmonic at rate $\lambda$ and clusters. Then $H(A)\ge1$ for every finite $A$. If the process survives at rate $\lambda$, then $H(A)=1$ for every finite $A$.

So a finite matrix product that clusters is never a survival certificate, at any rate, however large.

**Theorem 2 (mixtures).** Let $H=\sum_{i=1}^kt_iH_i$ with $t_i>0$ and $\sum_it_i=1$. Let every $H_i$ be a finite matrix product that is nonnegative and clusters. Assume that $H$ is superharmonic. The $H_i$ need not be superharmonic. Then the conclusions of Theorem 1 hold for $H$.

A mixture is itself a finite matrix product, with block diagonal matrices, and in general it does not cluster.

**What this says about the search for upper bounds.**
1. Enlarging finite matrices that cluster cannot produce a certificate, at any size $D$ and any rate. A matrix product certificate must use an infinite bond space or fail to cluster.
2. The [certificate below one half](upper/bridge/README.md) in this folder has an infinite bond space. [Its matrices](upper/bridge/bridge500_packet.md) act on columns indexed by one unbounded counter $0,1,2,\dots$, for the contact process on a graph as above with four sites per row. The theorem shows that a finite clustering truncation of such a counter always fails.

**Examples.** For $D=1$ the clustering products are $H(A)=\prod_i\rho(a_i)$ with $\rho(0)=1$. Take the line and $H(A)=\rho^{|A|}$ with $0<\rho<1$. An interval of $n$ sites has $\mathcal LH/H=(1-\rho)(n/\rho-2\lambda)$. This is positive for large $n$, so $H$ is not superharmonic. On the other hand let $\lambda d<1$ and $\rho=1/(\lambda d)>1$. Then $\mathcal LH/H\le(\rho-1)|A|(\lambda d-1/\rho)=0$. So the hypotheses of Theorem 1 can hold with $H\ne1$ when the process dies out.

Clustering and positive weights cannot be dropped for the conclusion $H=1$. Let $\gamma>0$, $H(\varnothing)=1$ and $H(A)=1+\gamma$ for $A\ne\varnothing$. Then $\mathcal LH(A)=-\gamma$ if $|A|=1$, and $\mathcal LH(A)=0$ otherwise. So $H$ is superharmonic at every rate. It is a finite matrix product with $D=2$ and
$$
 \ell=(1,0),\qquad r=\begin{pmatrix}1\cr1\end{pmatrix},\qquad P_0=\begin{pmatrix}1&0\cr0&1\end{pmatrix},\qquad P_a=\begin{pmatrix}0&1+\gamma\cr0&1\end{pmatrix}\quad(a\ne0).
$$
It does not cluster, since $H(A0^mB)=1+\gamma\ne(1+\gamma)^2$ for nonempty $A,B$. Moreover $H=(1+\gamma)H_1-\gamma H_2$ with $H_1=1$ and $H_2(A)=\mathbf 1_{A=\varnothing}$. Both $H_1$ and $H_2$ are nonnegative clustering products with $D=1$, but one weight is negative. This $H$ satisfies $H\ge1$. So the example does not decide whether clustering is needed for $H\ge1$.

**Remarks.** (a) Matrices $P_{ab}$ attached to pairs of consecutive letters are included if there are finitely many states. Let
$$
 H(A)=\ell P_{0a_m}P_{a_ma_{m+1}}\cdots P_{a_n0}r,\qquad \ell P_{00}=\ell,\quad P_{00}r=r,\quad \ell r=1 .
$$
Use pairs (letter, state) as new states. The matrix $P'_a$ has the block $P_{xa}$ in position $(x,a)$ for every letter $x$, and zero blocks elsewhere. The row vector $\ell'$ has the block $\ell$ at the letter $0$ and zero blocks elsewhere. The column vector $r'$ has the block $P_{x0}r$ at the letter $x$. Then (1) holds.

(b) Products of finite range are included. Let $H(A)=\prod_{i\in\mathbb Z}\varphi(a_i,\dots,a_{i+q})$ with $\varphi\ge0$ and $\varphi(0,\dots,0)=1$. This is a finite matrix product whose states are the last $q$ letters. It clusters, since $H(A0^mB)=H(A)H(B)$ for $m\ge q$. By Theorem 1 it is never a certificate.

## 2. Superharmonic functions are inert in the bulk

This section holds on every countable graph of maximal degree $d$. Put
$$
 \kappa(s)=e^{-s}-1+s\ge0,\qquad f=-\log H .
$$
By Lemma 0, whose proof uses only the degree bound, $f$ is finite. For finite $A$ let $Q(A)=|A|+\lambda\sum_{y\notin A}n_y(A)$ be the total jump rate. If $A\to A'$ is a jump of rate $q>0$, then $\mathcal LH(A)\le0$ and $H\ge0$ give $qH(A')\le Q(A)H(A)$, that is
$$
 f(A)-f(A')\le\log(Q(A)/q). \tag{3}
$$

**Proposition 3.** Let $\nu$ be a stationary law of the process on $\lbrace0,1\rbrace^V$. Let $B,E$ be finite disjoint sets, $E\neq\varnothing$, such that every neighbor of $B$ outside $B$ lies in $E$ and every site of $E$ has a neighbor in $E$. For $\eta\subset V$ put $A'=E\cup(\eta\cap B)$. Write $\mathbb E_\nu$ for the expectation over $\eta$ with law $\nu$. Then for every superharmonic $H$
$$
 \mathbb E_\nu\Big[\sum_{x\in\eta\cap B}\kappa(f(A'\setminus x)-f(A'))\Big]\le(1+d\lambda)|E|\log K,\qquad K=\frac{(1+d\lambda)(|B|+|E|+1)}{\min(1,\lambda)} .
$$

*Proof.* Divide $\mathcal LH(A')\le0$ by $H(A')$. A jump of rate $q$ that changes $f$ by $\Delta f$ contributes $q(e^{-\Delta f}-1)=q(\kappa(\Delta f)-\Delta f)$. So, with sums over the jumps of $A'$,
$$
 \sum q\kappa(\Delta f)\le\sum q\Delta f . \tag{4}
$$
The function $F(\eta)=f(E\cup(\eta\cap B))$ depends on finitely many coordinates. By stationarity $\int\mathcal LF d\nu=0$, where
$$
 \mathcal LF(\eta)=\sum_{x\in\eta\cap B}[f(A'\setminus x)-f(A')]+\lambda\sum_{y\in B\setminus\eta}n_y(\eta)[f(A'\cup y)-f(A')].
$$
The right side of (4) minus $\mathcal LF(\eta)$ is
$$
 \sum_{x\in E}[f(A'\setminus x)-f(A')]+\lambda\sum_{y\notin B\cup E}n_y(A')[f(A'\cup y)-f(A')]+\lambda\sum_{y\in B\setminus\eta}[n_y(A')-n_y(\eta)][f(A'\cup y)-f(A')]. \tag{5}
$$
A site $y\notin B\cup E$ has no neighbor in $B$, so $n_y(A')=n_y(E)$. A site $y\in B$ has all its neighbors in $B\cup E$, so $0\le n_y(A')-n_y(\eta)=n_y(E\setminus\eta)\le n_y(E)$. All weights in (5) are therefore nonnegative. The weights of the last two sums add up to at most $\lambda\sum_{y\notin E}n_y(E)\le\lambda d|E|$.

The increments in (5) are at most $\log K$. For a birth, apply (3) to the recovery $A'\cup y\to A'$ of rate one:
$$
 f(A'\cup y)-f(A')\le\log Q(A'\cup y)\le\log[(1+d\lambda)(|A'|+1)].
$$
For $x\in E$, apply (3) to the birth $A'\setminus x\to A'$. Its rate is at least $\lambda$, since $x$ has a neighbor in $E\setminus x$. So
$$
 f(A'\setminus x)-f(A')\le\log(Q(A'\setminus x)/\lambda)\le\log[(1+d\lambda)|A'|/\lambda].
$$
Since $K\ge1$, the sum (5) is at most $(1+d\lambda)|E|\log K$. Integrate (4) over $\nu$, subtract $\int\mathcal LFd\nu=0$, and drop the nonnegative birth terms with $y\in B$ and all terms from outside $B$ on the left of (4). $\square$

## 3. Finite energy

Return to $V=\mathbb Z\times S$. Assume that the process survives at rate $\lambda$. Let $\nu$ be the upper invariant law, the limit of the process started from $V$. It is shift invariant, and by monotonicity it is the largest stationary law in the stochastic order. By duality $\nu(x\in\eta)$ is the probability of survival from $\lbrace x\rbrace$, which is positive.

We also need $\nu(\lbrace\varnothing\rbrace)=0$. Let $\alpha=\nu(\lbrace\varnothing\rbrace)$. Then $\alpha<1$ and $\nu=\alpha\delta_\varnothing+(1-\alpha)\nu'$ with $\nu'$ stationary. So $\nu(x\in\eta)/(1-\alpha)=\nu'(x\in\eta)\le\nu(x\in\eta)$. Since $\nu(x\in\eta)>0$, this gives $\alpha=0$.

**Lemma 4.** Let $W\subset V$ be finite and $\pi\subset W$. Then $\nu(\eta\cap W=\pi\mid\eta\setminus W)>0$ for $\nu$-almost every $\eta$.

*Proof.* Let $\mathcal F_0$ be an event that depends only on $\eta\setminus W$, with $\nu(\mathcal F_0)>0$. We show $\nu(\mathcal F_0\cap\lbrace\eta\cap W=\pi\rbrace)>0$. This suffices. Otherwise take for $\mathcal F_0$ the event that the conditional probability vanishes.

Let $\xi_t$, $-\delta\le t\le0$, be the stationary process with law $\nu$, built from Poisson recovery marks and Poisson arrows. Choose a finite connected $U\supset W$ with $\nu(\eta\cap U=\varnothing)\le\nu(\mathcal F_0)/4$. This is possible since $\nu(\lbrace\varnothing\rbrace)=0$. Then choose $\delta>0$ such that some arrow leaves $U$ during $[-\delta,0]$ with probability at most $\nu(\mathcal F_0)/4$. Let $\mathcal G$ be generated by $\xi_{-\delta}$, the recovery marks outside $U$, and the arrows with at least one end outside $U$. Let $M\in\mathcal G$ be the event that $\xi_{-\delta}\cap U\ne\varnothing$ and no arrow leaves $U$. Then $P(M\cap\lbrace\xi_0\in\mathcal F_0\rbrace)\ge\nu(\mathcal F_0)/2>0$.

On $M$ the set $\xi_0\setminus U$ is determined by $\mathcal G$. Also on $M$, every subset $\varrho\subset U$ has $P(\xi_0\cap U=\varrho\mid\mathcal G)>0$. To see this, note that almost surely finitely many arrows enter $U$, all before some time $s<0$. The marks and arrows inside $U$ are independent of $\mathcal G$. With positive conditional probability one site of $\xi_{-\delta}\cap U$ does not recover until after time $s$, then infects all of the connected set $U$ before any recovery there, and after that exactly the sites of $U\setminus\varrho$ recover, with no further arrow inside $U$.

With positive probability $M$ occurs and $P(\xi_0\in\mathcal F_0\mid\mathcal G)>0$. Then there is a $\zeta\subset U\setminus W$ such that the configuration outside $W$ formed by $\xi_0\setminus U$ and $\zeta$ belongs to $\mathcal F_0$. Take $\varrho=\zeta\cup\pi$. So $P(\xi_0\in\mathcal F_0,\ \xi_0\cap W=\pi\mid\mathcal G)>0$ with positive probability. $\square$

## 4. The window criterion

For $T\ge1$ let $W_j$ be the set of the $T$ consecutive rows $jT,\dots,(j+1)T-1$.

**Proposition 5.** Let $H$ be superharmonic at rate $\lambda$. Suppose there are $T\ge1$ and $\varepsilon>0$ with the following property. For every $j\in\mathbb Z$ and every finite $A_0\subset V\setminus W_j$ there are $\pi\subset W_j$ and $z\in\pi$ with
$$
 |\log H(A_0\cup\pi)-\log H(A_0\cup\pi\setminus z)|\ge\varepsilon . \tag{6}
$$
Then the process dies out at rate $\lambda$.

*Proof.* Suppose that it survives, and let $\nu$ be as in Section 3. By Lemma 4 the function $g_j(\eta)=\min_{\pi\subset W_j}\nu(\eta\cap W_j=\pi\mid\eta\setminus W_j)$ is positive $\nu$-almost surely. So there is $p>0$ with $\nu(g_j\ge p)\ge1/2$. By shift invariance the same $p$ serves for all $j$.

*Choice of $B$ and $E$.* Let $B_0$ be the union of $W_0,\dots,W_{n-1}$. Let $B$ be $B_0$ together with all sites outside $B_0$ whose neighbors all lie in $B_0$. Let $\partial$ be the set of sites outside $B$ with a neighbor in $B$. A site added to $B_0$ has no neighbor outside $B_0$. So each $y\in\partial$ has a neighbor in $B_0$, and it lies in one of the two rows next to $B_0$. Since $y\notin B$, it has a neighbor $y'\notin B_0$. This $y'$ is not an added site, because its neighbor $y$ is outside $B_0$. So $y'\notin B$. Let $E$ consist of $\partial$ and one such $y'$ for every $y\in\partial$. Then $B$ and $E$ satisfy the hypotheses of Proposition 3. Here $E\ne\varnothing$ since $G$ is connected and infinite. Moreover $|E|\le4|S|$ and $|B|\le(nT+2)|S|$.

*Lower bound.* Fix $0\le j<n$ and let $A_0=A'\setminus W_j=E\cup(\eta\cap B\setminus W_j)$. It is determined by $\eta\setminus W_j$. Let $\pi,z$ be as in (6). On $\lbrace g_j\ge p\rbrace$ the conditional probability of $\eta\cap W_j=\pi$ is at least $p$. In that case $A'=A_0\cup\pi$ and $z\in\eta\cap B$. The function $\kappa$ decreases on $(-\infty,0]$ and increases on $[0,\infty)$, and $\kappa(-\varepsilon)-\kappa(\varepsilon)=2\sinh\varepsilon-2\varepsilon\ge0$. So the term of $z$ in Proposition 3 is at least $\kappa(\varepsilon)>0$. Summation over $j$ and Proposition 3 give
$$
 \frac{np}2\kappa(\varepsilon)\le4(1+d\lambda)|S|\log\frac{(1+d\lambda)((nT+6)|S|+1)}{\min(1,\lambda)} .
$$
This is false for large $n$. $\square$

## 5. Minimal realization

Let $H$ be a finite matrix product (1) that is nonnegative and clusters. It need not be superharmonic here. For a word $w=a_1\cdots a_b$ write $P_w=P_{a_1}\cdots P_{a_b}$ and $|w|=b$. The empty word gives the identity.

Let $X$ be the span of all $P_wr$ and let $N=\lbrace v\in X:\ell P_wv=0\text{ for all words }w\rbrace$. Both spaces are invariant under all $P_a$, and $\ell$ vanishes on $N$. Replace the space of column vectors by $X/N$. This changes neither $H$ nor the relations for $\ell,r,P_0$. After this reduction the vectors $P_wr$ span the space of columns and the vectors $\ell P_w$ span its dual.

**Lemma 6.** After the reduction there are $C<\infty$ and $\theta<1$ with $|P_0^m-r\ell|\le C\theta^m$ for all $m\ge1$.

*Proof.* By (2), $\ell P_AP_0^mP_Br\to(\ell P_Ar)(\ell P_Br)$ for all words $A,B$. By the two spanning properties $P_0^m\to r\ell$. Since $\ell P_0=\ell$, $P_0r=r$ and $\ell r=1$, we have $P_0^m-r\ell=(P_0-r\ell)^m$ for $m\ge1$. The powers of $P_0-r\ell$ tend to zero, so its spectral radius is less than one. $\square$

**Lemma 7.** After the reduction there are finite sets of words $\mathcal W,\mathcal W'$ and $c>0$ such that for all words $L,R$ and $u=\ell P_L$, $v=P_Rr$
$$
 \max_{w\in\mathcal W}\ell P_wv\ge c|v|,\qquad\max_{w'\in\mathcal W'}uP_{w'}r\ge c|u| .
$$

*Proof.* Let $\mathcal K$ be the closed convex cone generated by all $P_wr$. Since $\ell P_{w}P_{w_1}r=H(ww_1)\ge0$, we have $\ell P_w\ge0$ on $\mathcal K$. For $v\in\mathcal K\setminus0$ some $\ell P_wv$ is nonzero, hence positive. The set $\mathcal K\cap\lbrace|v|=1\rbrace$ is compact and is covered by the relatively open sets $\lbrace\ell P_wv>0\rbrace$. Take a finite subcover. The maximum of the corresponding functions is continuous and positive on the compact set. The second statement is proved in the same way with the cone generated by all $\ell P_w$. $\square$

## 6. Proof of Theorem 1

If the process dies out, Lemma 0 gives $H\ge1$. Now let the process survive. Suppose that $H(Y)\ne1$ for some finite word $Y$ of $b$ letters. By Lemma 0, $H>0$. We verify the property in Proposition 5, which is a contradiction.

Use the reduction of Section 5. Let $L,R$ be arbitrary words, $u=\ell P_L$, $v=P_Rr$. Then $u,v\ne0$ since $ur=H(L)>0$ and $\ell v=H(R)>0$. Choose $w'\in\mathcal W'$ and $w\in\mathcal W$ which attain the maxima in Lemma 7. For $m_1,m_2\ge m$ Lemma 6 gives
$$
 \frac{H(Lw'0^{m_1}Y0^{m_2}wR)}{H(Lw'0^{m_1+b+m_2}wR)}=\frac{(uP_{w'}r)H(Y)(\ell P_wv)+O(\theta^m|u||v|)}{(uP_{w'}r)(\ell P_wv)+O(\theta^m|u||v|)} .
$$
The constants in $O(\cdot)$ depend only on the matrices and on $Y,\mathcal W,\mathcal W'$. Since $(uP_{w'}r)(\ell P_wv)\ge c^2|u||v|$, the ratio tends to $H(Y)$ as $m\to\infty$, uniformly in $L,R,m_1,m_2$. Fix $m$ such that the logarithm of the ratio is always at least $\frac12|\log H(Y)|$ in absolute value.

Let $T=2m+b+\max_{\mathcal W'}|w'|+\max_{\mathcal W}|w|$. Given $j$ and $A_0\subset V\setminus W_j$, let $L$ and $R$ be the words of $A_0$ to the left and to the right of $W_j$, including the zeros up to $W_j$. Take $m_1=m$ and choose $m_2\ge m$ such that $w'0^{m_1}Y0^{m_2}w$ has exactly $T$ letters. Place this word in $W_j$. Remove the sites of $Y$ one after the other. In total $\log H$ changes by at least $\frac12|\log H(Y)|$ in absolute value. So one of the $|Y|$ removals changes it by at least $\varepsilon=|\log H(Y)|/(2|Y|)$, where $|Y|\ge1$ is the number of sites of $Y$. The configuration before this removal is $A_0\cup\pi$ with $\pi\subset W_j$, and the removed site belongs to $\pi$. This is (6), with $T$ and $\varepsilon$ independent of $j$ and $A_0$. $\square$

## 7. Proof of Theorem 2

If the process dies out, use Lemma 0. Let it survive. We show $H=1$ by induction on $k$. Use the reduction of Section 5 for every $H_i$ separately, with common constants $C,\theta,c$ and with sets $\mathcal W_i,\mathcal W_i'$. We write $P_{i,w},\ell_i,r_i$ for the reduced data of $H_i$.

**Ratios.** For words $L,R$ let $u_i=\ell_iP_{i,L}$, $v_i=P_{i,R}r_i$ and $M=\max_it_i|u_i||v_i|$. Then $M>0$ since $0<H(LR)=\sum_it_iu_iv_i$. Let $i_0$ attain the maximum. Choose $w'\in\mathcal W'_{i_0}$ and $w\in\mathcal W_{i_0}$ by Lemma 7 for $u_{i_0}$ and $v_{i_0}$. Put
$$
 \beta_i=t_i(u_iP_{i,w'}r_i)(\ell_iP_{i,w}v_i),\qquad\bar\alpha_i=\beta_i/\sum_l\beta_l .
$$
Here $\beta_i\ge0$, because $uP_{w'}r=H_i(Lw')$ and $\ell P_wv=H_i(wR)$ for the $i$-th data and $H_i\ge0$. Also $\sum_l\beta_l\ge\beta_{i_0}\ge c^2M$. Let $Z$ be a word of $b$ letters. By Lemma 6, for all sufficiently large $m$ and all $m_1,m_2\ge m$,
$$
 \frac{H(Lw'0^{m_1}Z0^{m_2}wR)}{H(Lw'0^{m_1+b+m_2}wR)}=\frac{\sum_i\beta_iH_i(Z)+O(\theta^mM)}{\sum_i\beta_i+O(\theta^mM)}=\sum_i\bar\alpha_iH_i(Z)+O_Z(\theta^m), \tag{7}
$$
uniformly in $L,R,m_1,m_2$. Here "sufficiently large" depends only on $Z$ and on the data of the $H_i$, not on $L,R$. It means that the error in the first denominator is at most $c^2M/2$. Since $\sum_l\beta_l\ge c^2M$, this denominator is then at least $\frac12\sum_l\beta_l\ge c^2M/2$, and the second equality follows.

**A common weight.** We claim that there are $\alpha_i\ge0$ with $\sum_i\alpha_i=1$ and
$$
 \sum_i\alpha_iH_i(Z)=1\qquad\text{for every finite word }Z. \tag{8}
$$
For each $Z$ the set of $\alpha$ in the simplex with (8) is closed. By compactness it suffices to treat a finite set $\mathcal Z$ of words. Suppose that no $\alpha$ works for all $Z\in\mathcal Z$. By compactness again there is $\epsilon'>0$ such that every $\alpha$ in the simplex has $|\sum_i\alpha_iH_i(Z)-1|\ge2\epsilon'$ for some $Z\in\mathcal Z$. Fix $m$ so large that (7) holds with an error of at most $\epsilon'$ for all $Z\in\mathcal Z$. Then for all $L,R$ some $Z\in\mathcal Z$ makes the ratio (7) differ from one by at least $\epsilon'$. So its logarithm is at least $\log(1+\epsilon')$ in absolute value. Such a $Z$ contains a site. As in Section 6, with
$$
 T=2m+\max_{Z\in\mathcal Z}b(Z)+\max_{i,w'\in\mathcal W'_i}|w'|+\max_{i,w\in\mathcal W_i}|w|,
$$
where $b(Z)$ is the number of letters of $Z$, and with $\varepsilon=\log(1+\epsilon')/\max_{Z\in\mathcal Z}|Z|$, where $|Z|$ is the number of sites of $Z$, the property in Proposition 5 holds. Then the process dies out, a contradiction.

**Conclusion.** Let $Y$ be a finite word. Apply (8) to $Z=Y0^mY$ and let $m\to\infty$. Since every $H_i$ clusters, $\sum_i\alpha_iH_i(Y)^2=1$. Together with (8) for $Z=Y$,
$$
 \sum_i\alpha_i(H_i(Y)-1)^2=1-2+1=0 .
$$
So $H_i=1$ identically for every $i$ with $\alpha_i>0$. Take one such $i$. If $k=1$ we are done. If $k>1$, then $(H-t_i)/(1-t_i)$ is a convex combination of the other $k-1$ functions with positive weights. It is nonnegative, it equals one at $\varnothing$, and $\mathcal L$ of it is at most zero because $\mathcal L$ annihilates constants. By induction it is identically one. Hence $H=1$. $\square$

## What is not claimed

* The clustering hypothesis (2) is used in the proof and belongs to the statement. By the last example in Section 1 it cannot be dropped for the conclusion $H=1$. This note does not decide whether it is needed for $H\ge1$. For finite matrix products that do not cluster we only treat the mixtures of Theorem 2.
* Nothing is said about infinite bond spaces. The certificate linked in Section 1 is of that kind, so there is no conflict. We do not claim that one counter is enough to reach the threshold.
* Functions that take negative values are not treated. There is no quantitative statement on how close a finite matrix product can come to being a certificate.
* The theorems give no bound for the critical rate of any graph.
