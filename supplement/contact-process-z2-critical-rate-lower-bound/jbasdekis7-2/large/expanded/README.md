# Independent large-family replay

This checker takes a binary list of choices and integer multipliers. It regenerates the connected families, their deletion closures, every oriented boundary arrow and all replacement terms. It reconstructs the rational coefficients by the [independent block elimination](../verification/COUPLED.md).

## Build and use

Keep this folder next to `verification/`. Use Linux on a little-endian machine with Python 3.10 or newer and a C++20 compiler supporting signed 128-bit integers. From this directory run

```sh
g++ -std=c++20 -O3 -march=native -Wall -Wextra \
    -fsanitize=signed-integer-overflow -fno-sanitize-recover=signed-integer-overflow \
    large_audit.cpp -o large_audit
python3 -BS small_check.py
python3 -BS large_verify.py --snapshot "$WITNESS" --rate "$RATE"
```

Set `WITNESS` to the input path and `RATE` to the exact fraction to verify. Assertions are required. The checker exits successfully only for a strictly negative upper sum. The directly enumerated upper sum is multiplied by eight on a separate output line for comparison with a solver using eighths as its orbit-weight unit.

To exercise the disk merge on small tests, compile a second binary with `-DSORT_LIMIT=127` and pass its path as a positional argument to `small_check.py`. The small fixtures compute the entire sum separately using point sets, all eight symmetries, direct enumeration of every subset of each connected shape and the exact fraction formulas before rounding. They cover each system, explicit pair modes, group replacement and a nonnegative upper sum which the checker must reject.

## Input

All numbers are little-endian. Each integer is signed 32-bit unless specified otherwise. The header consists of eight integers in order.

| Field | Meaning |
| --- | --- |
| `K` | Maximum size, at most 16 |
| `span` | Maximum sum of the two coordinate spans, at most 12 |
| `cut` | Cutoff code for the family (see below) |
| `N` | Total number of internal shapes including the empty shape |
| `p`, `q` | Positive numerator and denominator of the base rate |
| `shift` | Logarithm to base two of the correction denominator $D_0$ |
| `flags` | Low two bits specify separate (0), coupled (1) or geometric-return (2) systems. Add 4 for the joint vacancy correction on two singleton groups. Add 8 for [the boundary slack estimate](INDIRECT.md). The combination 30 also adds 16 for the [entry improvements](ENTRY.md). Add 32 to 30 for [entry history and joint vacancies](FLOW.md). |

With $1\le\mathrm{cut}\le100$ the rule for connected shapes is $4\lvert A\rvert+6\operatorname{diam}_2(A)\le\mathrm{cut}$. Larger codes give the integer $10^6s+10^4r+c$, where $1\le s,r\le99$ and $sK\le c\le9999$. Use $s\lvert A\rvert+r\operatorname{diam}_2(A)\le c$ for these. The Euclidean diameter test uses squared integers. Both versions also impose the cardinality and span limits, then close the family under deletions. The checker independently grows the connected shapes and takes the same closure. On a custom example with $(s,r,c)=(16,40,211)$ it agrees with the Python point-set computation on all totals both for acceptance and for a witness with its singleton sign reversed.

After the header come $N$ signed **64-bit** row multipliers starting with a zero for the empty shape. Their common positive denominator cancels. Sort rows by cardinality and then by canonical code, with width in the high byte. For each parent size $k=1,\ldots,K$ in increasing order, supply counts $n_2,n_3,n_1$, then the corresponding three arrays in order.

| Entries | Fields per entry |
| --- | --- |
| $n_2$ pair overrides | column, singleton site index, second group mask, mode |
| $n_3$ triple replacements | column, first mask, second mask, third mask |
| $n_1$ one-group replacements | column, singleton site index |

Each array is strictly sorted by column, numbered from zero among distinct exterior targets of that parent size in increasing code order. A site index is zero-based in increasing bit order. The one-group and triple lists are disjoint and supersede any pair in the same column. Untouched pairs use the first farthest valid pair or, if only one singleton is admissible, the largest legal prefix of its nearest sites. Only explicit pairs receive quantitative corrections.

## Mathematical differences from the smaller replay

The base formulas below apply before the optional flags of values 8 and 16.
With flag 8 use [boundary slack](INDIRECT.md). With flags equal to 30 or 62
use the full calculation in [Combined entry and indirect coefficients](ENTRY.md).
The latter adds direct arrows into a two-site second group, only when mode
bit 0 is set. It changes the recovery, direct and indirect weights in every
mode through additional vacancy information. Neither extension changes
the witness layout. The signed objective always uses full mismatch charges.


The [base estimate](../verification/PROOF.md), [coupled estimate](../verification/COUPLED.md), and [geometric returns](../verification/TAIL.md) apply with the configured $K$ and span. Each exterior target fits $[0,\mathrm{span}+1]^2$ after translation. Adding three layers on all sides contains every original test and generator. The backward comparison at flags 62 uses seven layers as shown in [the support argument](FLOW.md). The largest possible bounding-box area for canonical codes is 56. Every site in $W$ with a legal singleton deletion is relaxed. Denote that set by $V$ with $n=|V|$. Use the exact number $m$ of edges from $W$ to outside $X$, and the exact number $d_V$ of edges from $V$ to outside $W$. The exit rate bound for available sites uses $a=2+\lambda d_V$.

Each pair override has mode 0, 1, 2 or 3. All modes use available recoveries. Bit 0 adds direct arrows into either group of a pair of singleton hits whenever the shifted target is in the family. Bit 1 adds every indirect arrow $w\to x$ from an unavailable site $w\in W\setminus V$ to a singleton hit $x$. For the other group $Y$, put
$$
T_w^x=f(W)+f((W-w)\cup Y)-f(W-w)-f(W\cup Y).
$$
This is the probability, normalized by the singleton marginal, that $w$ is occupied, all other sites in $W$ are vacant and $Y$ is hit, with $x$ unrestricted. Every required argument is a subset of $X-x$, hence legal. Let $U$ be the sum over the selected indirect arrows, and $s\in\{0,1,2\}$ the maximum number from a common source.

Retain $H,R,R_*,B,B_*$ from the base comparison. Activation $w\to x$ enters the corresponding $J_w$ at normalized flux $\lambda(T_w^x-P(J_w)/\rho)$. All these arrows are distinct from the entries from $E$. The unavailable-site test therefore yields
$$
R_*\ge g(0)(B_*+\lambda U-s\lambda R_*),\qquad
R_*\ge b_0(B_*+\lambda U),\qquad b_0=\frac{g(0)}{1+s\lambda g(0)}.
$$
One may discard $B_*$ or use $B_*\ge R+B-aH$. Write $C$ for the recovery coefficient including any selected joint vacancy strengthening and $\beta$ for its left-hand factor. Use $b=b_0$ if $\beta>Ca$ and zero otherwise. In both cases retain $b_0\lambda U$. Writing $G=\sum_{w\in V}H_w$, $Z$ for the direct sum, $t$ for the direct arrow count, and $\alpha=(1-b)e+bC$ gives
$$
H\ge\frac{CG+\alpha\lambda Z+Cb_0\lambda U}
 {(1-b)\beta+C(n+ba)+\alpha\lambda t}.
$$
The Python implementation divides numerator and denominator by $C$, then uses a common positive denominator and floors each of the three coefficients independently in units of $1/D_0$. All terms they multiply are probabilities. Every unfavorable remainder is charged at its full magnitude. A diagnostic reports how much could be eligible for the two-singleton saving.

## Enumeration and arithmetic

The checker generates each connected level by adding one site along an edge, followed by deduplication under the dihedral symmetries and translations. Every connected set in the size, span and diameter limits admits an ordering with connected prefixes, and each prefix still passes the limits. Downward closure is imposed from the top level. Every signed interior hit coefficient is accumulated directly from oriented edges. This avoids any dependence on stabilizer ratios or sparse-matrix inputs.

Exterior records are reduced in sorted chunks. An all-zero sum is kept as a position in the ordered list. The checker can skip substituting at a zero column with no supplied choices because its contribution vanishes. Runs exceeding the configured chunk size are stored in temporary files and merged before substitution. The default sorting buffer is 256 MiB. Temporary files are closed at the end of each layer. Their storage requirements depend on the family and available disk space.

The checker requires $\sum |h_j|\le2^{56}$, $q<10^7$ and $D_0\le2^{20}$. Each source has at most 64 directed birth terms, so partial birth sums fit in signed 64-bit integers. The absolute sum of all contributions to eight times the final upper bound is less than
$$
2^{56}2^{24}2^{20}\left[32+64(2+7+16\cdot4+12\cdot4)\right]16\cdot8 <2^{121}.
$$
This covers recovery terms and diagonals, sign charge, up to seven inclusion-exclusion terms, at most sixteen four-term relaxations and at most twelve four-term direct or indirect entries. With two singleton groups the direct and indirect arrows together form a subset of the eight incoming directed edges. With a two-site second group there are at most eight direct arrows into it and four indirect arrows into the first singleton. Thus signed 128-bit integers suffice. Python computes all rational quantities with arbitrary-precision integers.

The optional flag of value 8 replaces only the expression for $b_0$ by the [boundary slack estimate](INDIRECT.md).
