# A sharper two-rate inequality on the square lattice

Use recovery rate one and rate per occupied neighbor. Suppose
$$
 \frac25\le\lambda<\mu\le \frac{1601}{4000},\qquad
 \chi_\lambda=\int_0^\infty \mathbb E^{\{0\}}_\lambda |\xi_t|\,dt<\infty .
$$
If the contact process survives at $\mu$, then
$$
 \boxed{\frac{\mu}{\mu-\lambda}\le
 \frac{4556171}{10000000}\chi_\lambda-\frac{1572217837}{2500000000}.}
$$
This implication uses no input about the value of the critical rate $c$. In particular if $\chi_\lambda\le X$ and $J=0.4556171X-0.6288871348>1$, it gives
$c\ge\min(1601/4000,\lambda J/(J-1))$. Indeed survival rates form an upper interval, and the left side of the displayed inequality is decreasing in $\mu$.

## What the calculation checks

Apply the [two-rate identity and local test argument](README.md) with
$$
 W=\{(i,j)\in\mathbb Z^2: |i|+|j|\le 2\},\qquad T(s)=|s|/13.
$$
The new sites are the endpoints of the four straight two-step paths from the origin. They matter even when both samples have a vacancy at the intermediate site. Seeing another common occupied site anywhere in $W$ rules out uniqueness.

Index sites with zero first and the other twelve in lexicographic order. The shift in the translation comparison is from the eight sites $p$ with $p+(1,0)\in W$ to their right neighbors, preserving this order. Use all eight symmetries of the square as before. There are 1,235 nonempty pattern representatives, 618 of them containing the origin. The [table](sx400.json.xz) is an XZ-compressed JSON object. Each row gives 1,235 integers for the test function on nonempty representatives followed by 256 integers for the translation comparison. Both functions have denominator $10^{10}$.

For each mask representative $a$ containing the origin, the first calculation gives a coefficient $c_a$, rounded up in units of $10^{-7}$ and capped at one. The masks are taken in ascending order. Check (3) of the linked proof on each eightfold average of the event $s\cap a=\{0\}$. Thus the conditional probability of this event given the occupied origin under the stationary law at $\mu$ is at most $c_a$. In the last row use the target $c_s$ on patterns $s$ containing zero, extended by symmetry and set to zero on the others. Its integral in the singleton-source measure at $\lambda$ bounds the right side of (2) of the linked proof. Integrate (3) and retain the contribution $-\sum_{p\in W} f(\{p\})$ from the source. This gives the displayed inequality. The signs of the singleton values at the boundary are checked in all 619 rows.

## Reproduction

From this directory run

~~~sh
python3 -BS diamond.py
~~~

Use Python 3.10 or later with assertions and the standard library. [verify.py](verify.py) uses rational arithmetic on the symmetry classes. [labeled.py](labeled.py) separately constructs the sets and every one-site flip and checks both endpoints in integers on all 8,192 labeled configurations. It tests $619\cdot8192\cdot2=10{,}141{,}696$ inequalities, including the empty states. Both recover the same pair of coefficients. The use of two implementations here does not constitute external sign-off.

The SHA-256 of the compressed table is `046d115f81d6065df54015c5df8f0fb19850dd1f50d729e5edd9b84c45a34ac1`. The search used a linear program with generator tests projected to the central square and to the axial sites. The checks allow the full 13-site functions and need no optimizer.
