# A lower estimate for susceptibility up to the transition

Let $c=\lambda_c(\mathbb Z^2)$ for recovery rate one and rate per occupied neighbor. Define the susceptibility as the expected integral of the number of occupied sites over time from one occupied site. For $7979/20000\le\lambda<c$ we obtain
$$
 \boxed{\displaystyle
 \chi_\lambda\ \ge\
 \frac{5000000}{2439651}
 \left(\frac{c}{c-\lambda}+\frac{86847}{200000}\right).} \tag{1}
$$
In particular,
$$
 \liminf_{\lambda\uparrow c}\left(1-\frac{\lambda}{c}\right)\chi_\lambda
 \ \ge\ \frac{5000000}{2439651}>2.04947 .
$$
This is a lower bound. It does not imply a matching upper estimate or a particular critical exponent.

If $\chi_\lambda=\infty$ the claim holds immediately. Otherwise use the [unique-intersection identity](README.md) with any $c<\mu\le14/25$. Such rates can be chosen arbitrarily close to $c$ by the [survival proof](../../../../evidence/contact-process-z2-critical-rate-lower-bound/jbasdekis7-2/README.md#upper-endpoint-via-diagonal-counts) at $5517/10000<14/25$. At each $\mu$ use the nonempty upper invariant law. With the [wider table](wide.json), both [integer calculations](../check.log) give
$$
 \frac{\mu}{\mu-\lambda}
 \le \frac{2439651}{5000000}\chi_\lambda-\frac{86847}{200000}.
$$
Send $\mu$ down to $c$. This proves (1). Since $c>7979/20000$ by [finite susceptibility at the base rate](../README.md#finite-susceptibility-at-the-base-rate), the claimed range includes a left neighborhood of $c$. There is no need to assume survival at the critical rate or continuity of the stationary laws.

The two comparisons use the same window. The wider table covers both rates in $[7979/20000,14/25]$. It succeeds even at hypothetical stationary rates where survival is later ruled out. Run the following commands from this directory.

~~~sh
python3 -BS verify.py wide.json
python3 -IS independent.py wide.json
~~~
