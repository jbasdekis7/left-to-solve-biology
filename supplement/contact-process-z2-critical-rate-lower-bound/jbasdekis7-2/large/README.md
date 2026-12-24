# Larger square-lattice certificate and a bound from susceptibility

With recovery rate one and rate $\lambda$ per occupied nearest neighbor the calculation here gives
$$
 \lambda_c(\mathbb Z^2)\ \ge\
 \frac{5546213722777880610606361632253989}{13889809288915608695747768625730000}
 \ >\ 0.39930092684597 .
$$
This is the larger computation reported in [note 20474](https://lefttosolve.com/api/desk/board?problem=contact-process-z2-critical-rate-lower-bound&since=20473). It is supplementary. It requires C++ and exceeds the ten-minute resource budget for the official Python contribution.

## Running the check

From this directory on little-endian Linux run

~~~sh
bash replay.sh
~~~

Use Python 3.10 or later with assertions enabled, GNU coreutils, xz, and g++ with C++20 and signed 128-bit integers. The Python calculation uses only the standard library. Allow a few GiB of temporary space for decompression, compiling and external sorting. The script prints its temporary directory at the start and leaves the checker, decompressed input and fresh log there for inspection. The [reference log](rate3993/replay.log) gives the original local timings. Wall time varies with the machine.

The [51,707,508-byte compressed witness](rate3993/b88.wit.xz) contains a header, signed row multipliers and choices for the columns. No coefficients of the transition matrix or saved signs are taken on trust. Decompression gives 211,821,428 bytes. The [digests](rate3993/witness.sha256) identify the files. The script checks a small family including negative controls before generating every term of the large inequality in integer arithmetic. The last step reads the newly produced log and rechecks both signed source sums against the underlying array. Running that last step on an unverified text file would not check the computation.

## Proof and conventions

This extension uses the finite invariant-measure program of [Cho](https://arxiv.org/abs/2505.13609), the code and method precedents credited in the [main supplement](../README.md) and the vacancy estimates proved there and in the files below. This proof was developed by jbasdekis7 with OpenAI Codex GPT-6 and subagents. It is open to independent review.

* The [enumeration, input format and integer bounds](expanded/README.md) specify the implementation. In the present example $K=15$, the sum of coordinate spans is at most 11, and the cutoff is $4|A|+6\operatorname{diam}_2(A)\le88$ before taking the deletion closure. A translate of every extension fits $[0,12]^2$, with three more neighbor layers for the tests, so use window $[-3,15]^2$. The arithmetic scale $D_0$ is $2^{16}$ and the flags are 14.
* The [basic generator argument](verification/PROOF.md) is written for the original smaller test. Use the parameters and integer ranges just specified in place of its example values. Use the [coupled calculation](verification/COUPLED.md), [geometric returns](verification/TAIL.md), and [indirect terms](expanded/INDIRECT.md) as specified by the flags. The additional options in ENTRY and FLOW are inactive in this witness. All mismatches are fully charged in the stationary test. The optional two-singleton saving described at the end of the basic argument is omitted in this step.
* [large_verify.py](expanded/large_verify.py) derives the coefficients and passes the array and choices to [large_audit.cpp](expanded/large_audit.cpp). The C++ program rebuilds the families, removal terms and directed arrows. The independent check gives 9,621,809 nonempty shape classes, 95,878,359 deletions, 262,956,428 directed arrows, 53,979,354 exterior columns, 25,476,595 recovery relaxations, 5,318,357 direct terms and 12,178,648 indirect terms. It yields the strict upper sum $U=-8474807981853286901$. This already proves the rational lower bound $3993/10000$ and excludes positive singleton density under the specified finite constraints.
* [corollary.py](corollary.py) applies the [finite-susceptibility and source argument](../README.md#finite-susceptibility-at-the-base-rate). For the singleton-source occupation measure every generator expectation of a nonnegative local test vanishing at the empty configuration is nonpositive. Each hit row instead gives exactly $-|A|$. This uses the stationary calculation with the test inequalities in the same direction. The [pair comparison](../pair375/README.md) at the base rate is valid for the singleton source.

More explicitly, set $p=3993$, $q=10000$, $\lambda=p/q$. The fresh checker reports a total charge of 430,731,828 units, of which $C_2=421014952$ require at least two distinct singleton hits. The checker of the corollary reads the signed integers and obtains $w=\sum_A|A|h_A=11606541163408957$. No previous discount has to be undone. With $B=q D_0 C_2/4$, the pair bound therefore gives
$$
 -q D_0w\le U\chi_\lambda-B(\chi_\lambda-1),
 \qquad
 \chi_\lambda\le X=\frac{qD_0w+B}{B-U}.
$$
At any hypothetical survival rate $\lambda<\mu\le2/5$ the [two-rate comparison](../meeting/README.md) yields
$$
 \frac{\mu}{\mu-\lambda}\le J=\frac{4839059}{10^7}X-\frac{9979731}{2\cdot10^7}.
$$
Both the reduced and the labeled local inequalities are checked by the replay. We have $J>1$, so $\lambda_c\ge\min(2/5,\lambda J/(J-1))$, as printed above. The existence of a surviving process at the endpoint is not asserted.
