# Extinction at 2/5 and a larger lower endpoint

Use the square-lattice contact process with recovery rate one and per-neighbor infection rate $\lambda$. For the threshold for global survival from a singleton the finite calculation gives
$$
 \lambda_c\ge
 \frac{8713996352659603077318951321762}{21779234387058253488372378304405}
 > 0.40010572446190.
$$
At rate $2/5$ itself we also obtain finite susceptibility and an upper bound on mean extinction time. We make no assertion of survival or extinction at the displayed rational endpoint.

## Reproduction

In the parent directory run `bash replay400.sh` on little-endian Linux with Python 3.10 or later, assertions enabled, xz, GNU coreutils and g++ with C++20 and signed 128-bit integers. Use several GiB for scratch space. This is a large supplementary verification with a compiled checker. It exceeds the time limit for the ordinary desk packet.

The [script](../replay400.sh) checks [the four parts and the byte rearrangement](parts.sha256), concatenates the parts in order, verifies the compressed digest, decompresses and reverses the byte rearrangement, then verifies the [digest of the original 2,591,525,720-byte array](witness.sha256). It prints a temporary directory and leaves the data there for inspection. The [shuffle code](shuffle.cpp) is a reversible encoding to improve compression, outside the mathematical check.

The script builds the [independent integer checker](../expanded/large_audit.cpp) with a signed overflow sanitizer, runs smaller tests including invalid controls, reconstructs the [coefficient table](../expanded/large_verify.py) and checks all terms of the large inequality. It next checks the [pair inequalities](../../pair375/README.md) and the [two-rate bound](../../meeting/ORBIT.md) and reads back the signed multipliers in [the final calculation](../corollary.py). The [large replay](replay.log) and [corollary output](corollary.log) are reference logs. A text log alone is insufficient evidence.

## Integer inequality

Here $p=2$, $q=5$, $D_0=65536$, maximum size 16, maximum span 12, cutoff 92 and flags 62. Follow the [finite hit and vacancy calculation](../verification/PROOF.md), [expanded family](../expanded/README.md), [indirect terms](../expanded/INDIRECT.md), [combined entries](../expanded/ENTRY.md) and [vacancy recursion](../expanded/FLOW.md). The checker obtains the following counts.

| Count | Value |
|---|---:|
| Nonempty shape classes | 29,330,255 |
| Deletions | 307,174,169 |
| Directed arrows | 841,048,412 |
| Exterior columns | 166,415,061 |
| Recovery relaxations | 256,868,309 |
| Direct terms | 136,952,411 |
| Indirect terms | 182,233,646 |

In the normalization before the factor of eight the total charge is $26923135363$, of which $C_2=26284749610$ units require two distinct singleton hits. The upper sum before taking a discount on these units is
$$
 U=-458366320572285194<0.
$$
This is the extinction certificate at $2/5$. Negativity is strict with all local rounding in the unfavorable direction.

## Source terms and unique intersections

The [finite-susceptibility argument](../../README.md#finite-susceptibility-at-the-base-rate) applies on the window $[-7,20]^2$ here. All correction tests use the generator in the required direction, including the signed tests discussed at the end of [the vacancy proof](../expanded/FLOW.md). At the empty configuration the hit tests vanish. On the singleton-source occupation integral the generator of the hit row indexed by $A$ integrates to $-|A|$ and on the full-start integral to $-1$. For row multipliers $h_A$ the independently read signed sums are
$$
 w=\sum_A |A|h_A=12157703792478558,\qquad
 v=\sum_A h_A=1121791746577139.
$$
Let $u$ denote the one-site mass, equal respectively to susceptibility $\chi$ and mean extinction time $m_0$ by duality. The pair estimate bounds each eligible wrong term by $3u/8+5/8$ in place of $u$. Since $5p/8=q/4$, put $B=qD_0 C_2/4=2153246688051200$. For $(u,y)=(\chi,w)$ or $(m_0,v)$ this gives
$$
 -qD_0y\le Uu-B(u-1),\qquad
 u\le\frac{qD_0 y+B}{B-U}.
$$
Hence
$$
 \chi\le X=\frac{1991919265983030968320}{230259783630168197},
 \qquad m_0\le\frac{183795436382542479360}{230259783630168197}.
$$

If a higher rate $\mu\le1601/4000$ has positive survival, the [13-site calculation](../../meeting/ORBIT.md) implies
$$
 \frac{\mu}{\mu-2/5}\le J=
 \frac{546939}{1250000}X-\frac{3626987427}{5000000000}
 =\frac{4356998176329801538659475660881}{1151298918150840985000000000}.
$$
The endpoint in the introduction is $(2/5)J/(J-1)$, strictly below $1601/4000$. Both symmetry-reduced and fully labeled generator checks enter this calculation. The [first diamond table](../../meeting/DIAMOND.md) yields $0.40010152800567$ with the final argument `sx400.json.xz`, as shown in [this separate check](first-diamond.log). The smaller [nine-site table](../../meeting/c400.json) yields the intermediate lower bound $0.40009622779557$ when the last argument of the corollary script is changed to `c400.json`.
