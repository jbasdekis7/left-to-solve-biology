# A further 13-site estimate

With the normalization and hypotheses of [the first diamond calculation](DIAMOND.md), if the process survives at $\mu$,
$$
 \frac25\le\lambda<\mu\le\frac{1601}{4000},\quad \chi_\lambda<\infty
 \quad\Longrightarrow\quad
 \boxed{\frac{\mu}{\mu-\lambda}\le
 \frac{546939}{1250000}\chi_\lambda-\frac{3626987427}{5000000000}.}
$$
Both coefficients improve. The window, generator, shift, and [unique-intersection argument](README.md) are unchanged. For the search we enlarged the set of trial functions to include counts by distance class and functions of the center and the eight sites at graph distance two. The table stores the resulting function on every symmetry class. None of the restrictions of the numerical search are assumptions in the proof.

In this directory run `python3 -BS diamond.py orc400.json.xz`. The [signed table](orc400.json.xz) has SHA-256 `c37bcede2513d31b22a2c1710b56fa94a5544425e1bf92eee368c18326140dfe`. For each of the 618 first-stage rows and the one final row, [the rational verifier](verify.py) checks the symmetry classes and [the integer verifier](labeled.py) covers 8,192 labeled states at both rate endpoints. As in the preceding calculation, affinity in the tested rate extends the inequalities to the full interval.
