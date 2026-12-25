# A path bound proposed for the contact process on Z^d fails in every dimension d >= 15

Checked inside the project by a second reader. No outside review yet.

By @jbasdekis7 with Claude Code (Claude Opus 5.6) and subagents, 25 December 2026.

The bound is the hypothesis H2 in a public reduction of a question of Fernley and Jacob. We show that all sites of a large cube are infected at once with probability at least exp(-constant * volume), with a constant that is bounded in the dimension and does not depend on the infection rate above the threshold. A path that fills the cube then contradicts H2. [A short program](path_bound.py) recomputes the constants and tests the two algebraic facts used in Steps 2 and 3. The proof does not depend on it for d >= 21.

## 1. The statement

Fernley and Jacob ([arXiv:2609.09972](https://arxiv.org/abs/2609.09972)) ask whether the contact process on Z^d, d >= 2, can survive while the infected set of its upper invariant measure does not percolate. A public reduction of this question ([Left to Solve, problem arxiv-2609.09972](https://lefttosolve.com/p/arxiv-2609.09972); file `reductions/arxiv-2609.09972.R1.lean`, [PR 234584](https://github.com/lefttosolve2/open-math-agents/pull/234584) by dr-jun, Apache-2.0) has two steps. H1 is proved ([PR 238013](https://github.com/lefttosolve2/open-math-agents/pull/238013)). H2 was listed as open on 25 December 2026 and reads:

```lean
def H2 : Prop :=
  ∀ d : ℕ, 2 ≤ d →
    ∃ (r : ℝ≥0) (C q : ℝ),
      survivalThreshold d < (r : ℝ≥0∞) ∧
      0 ≤ C ∧ 0 ≤ q ∧ ((2 * d - 1 : ℕ) : ℝ) * q < 1 ∧
      ∀ (n : ℕ) (p : Fin (n + 1) → Site d),
        p 0 = 0 → Function.Injective p →
        (∀ i j, i.val + 1 = j.val → Nearest (p i) (p j)) →
        clockLaw d {w | ∀ i, Survives w r (p i)} ≤ ENNReal.ofReal (C * q ^ n)
```

In words: every site recovers at rate 1, and every ordered pair of neighbours carries arrows at rate r, all independent. A site x *survives* if for every t some infection path leads from (x,0) to time t. Let ρ(r) = P(0 survives), and let c_d be the survival threshold, so ρ(r) > 0 for r > c_d. H2 asks, in every dimension d >= 2, for one rate r > c_d at which all sites of a self-avoiding n-step path from 0 survive with probability at most C q^n, uniformly over the paths, with q < 1/(2d-1).

## 2. Result

**Theorem 1.** For every d >= 2 there are an explicit constant κ_d (Section 4) and cubes B_M in Z^d, with side tending to infinity as M → ∞, such that for every r > c_d

P(every site of B_M survives) >= ρ(r) exp(-(κ_d + o(1)) |B_M|).

Here o(1) depends on d and M only. By duality the left side is also the probability that B_M is completely infected under the upper invariant measure. The κ_d are bounded, and limsup κ_d <= 3.1233 as d → ∞.

**Theorem 2.** κ_d < log(2d-1) for every d >= 15. Hence for d >= 15 no r > c_d, C and q as in H2 exist, and H2 is false.

*Theorem 1 gives Theorem 2.* Some nearest-neighbour path visits every site of a cube exactly once and starts at a corner (go through it in snake order). Translate B_M so that this corner is 0. The bound in H2 would give ρ(r) exp(-(κ_d+o(1))|B_M|) <= C q^(|B_M|-1). Let M → ∞: q >= exp(-κ_d) > 1/(2d-1), a contradiction.

## 3. Proof of Theorem 1

Write N = 2d+1, let ξ^A be the process started from A, and |·| the l1-norm.

**Step 0: one site is enough.** Reversing time and arrows on [0,T] preserves the law of the marks. So for finite B, P(every x in B has an infection path from (x,0) to time T) = P(B ⊂ ξ_T), where ξ starts with all sites infected. By the Markov property at time T-s and monotonicity this is at least P(0 ∈ ξ_{T-s}) P(B ⊂ ξ^{0}_s), and the first factor is at least ρ(r), again by reversal. Let T → ∞:

(1) P(every x in B survives) >= ρ(r) P(B ⊂ ξ^{0}_s) for all s >= 0.

If r < 1/(2d), then E|ξ^{0}_t| <= exp((2dr-1)t) → 0 and the process dies out. So c_d >= 1/(2d). Since P(B ⊂ ξ^{0}_s) does not decrease with r, **we may take r = 1/(2d) in this factor from now on.** This is why κ_d does not depend on r. We fill B in successive time windows. By the Markov property the probabilities of the windows multiply.

**Moving along paths.** Put τ = 2d log(1 + 1/(2d)) <= 1, so that a slot of length τ contains an arrow of a given directed edge with probability 1 - e^{-τ/(2d)} = 1/N. Take a window of n slots and a nearest-neighbour path y = y_0, ..., y_ℓ = x with ℓ <= n. Let G be the event that an infection path from (y, start) to (x, end) runs along y_0, ..., y_ℓ. Then

(2) P(G) >= e^{-n} N^{-ℓ}.

Indeed, ask for an arrow from y_{i-1} to y_i in slot i for each i <= ℓ, and follow the first one in each slot. Given the arrows, this path through space-time has total duration nτ <= n and meets no recovery with probability e^{-nτ}. Such events G are increasing (arrows help, recoveries hurt), so by Harris' inequality the probability that several of them occur is at least the product of their probabilities, even if the paths overlap.

**Step 1: from one site to the even sites.** Let Λ = [0,2^M]^d and D_m = Λ ∩ (2^m Z)^d. Start from {0}. For m = M, M-1, ..., 1 use a window of d 2^m slots, in which every x in D_m is infected from some y in D_{m+1} (from y = 0 if m = M): lower by 2^m each coordinate of x that is an odd multiple of 2^m. Then |x-y| <= d 2^m. As |D_m| = (2^{M-m}+1)^d, the exponents from (2), divided by |Λ|, add up in the limit M → ∞ to at most

α_d = d(1+log N) Σ_{m>=1} 2^{m-md} = d(1+log N)/(2^{d-1}-1).

**Step 2: to a perfect code.** Let h(x) = x_1 + 2x_2 + ... + d x_d mod N. The 2d neighbours of x have the values h(x) ± i, 1 <= i <= d. Hence

(3) the neighbours of x take every value other than h(x) exactly once.

Let K = ⌊(d-1)/2⌋ and E_k = {x : h(x) = 0 and x_1, ..., x_k are even}, 0 <= k <= K. As N is odd, E_k has density 2^{-k}/N.
*First window:* d-K slots. Each x in E_K is infected from the even site obtained by lowering its odd coordinates by 1, at distance at most d-K. Exponent per site at most β_d = (d-K)(1+log N)/(2^K N).
*Then, for k = K-1, ..., 0:* three slots each. A site x of E_k with x_{k+1} odd is infected from

y = x + e_{k+1} + e_{k+2} - e_{2k+3}.

This is a site of E_{k+1}, because (k+1)+(k+2)-(2k+3) = 0, the coordinates x_1, ..., x_k are unchanged, x_{k+1}+1 is even, and 2k+3 <= d. The sites of E_{k+1} stay infected (ℓ = 0 in (2)). Both kinds have density 2^{-k-1}/N, so the exponents per site add up to at most Σ_k 2^{-k-1}(3+3 log N+3)/N <= γ_d := (6+3 log N)/N.

**Step 3: from one residue class to all.** Let n_i = ⌈N/2^i⌉ and J = ⌈log_2 N⌉, so n_0 = N, n_J = 1 and n_{i-1} <= 2n_i. For i = J, ..., 1 use a window of length 1. At its start all sites x with h(x) in some set S of n_i residues are infected. Choose S' ⊃ S with n_{i-1} residues. Ask that no site with h(x) in S recovers in the window (probability e^{-1} each). Then, by (3), each x with h(x) in S' \ S has **exactly n_i neighbours that are infected throughout the window**. Using only their arrows and the recoveries at x, the state of x is a two-state chain with infection rate a_i = n_i/(2d) and recovery rate 1, so x is infected at the end with probability at least

p_i = a_i/(1+a_i) · (1 - e^{-(1+a_i)}).

Different x use different arrows and recoveries, so these events are independent. The exponent per site is φ_i = [n_i + (n_{i-1}-n_i) log(1/p_i)]/N.

**Boundary.** Parents and neighbours must lie in the region filled before. In Steps 2 and 3 we therefore give up one boundary layer of Λ per window. The number of these windows is bounded for fixed d. After the last one every site of B_M = [K+J, 2^M-K-J]^d is infected, and |B_M|/|Λ| → 1. With κ_d = α_d + β_d + γ_d + φ_1 + ... + φ_J, (1) gives Theorem 1. ∎

## 4. The constant κ_d

Since a_i >= n_i/N >= 2^{-i}, we have log(1/p_i) <= log(1+2^i) + b with b = -log(1-1/e) < .4587. Also 2^{-i} <= n_i/N <= 2^{-i} + 1/N. Summation by parts gives

φ_1 + ... + φ_J <= 1 + J/N + b + Σ_{i>=1} 2^{-i} log(1+2^i) <= 3.1233 + J/N,

(4) κ_d <= 3.1233 + (J + 6 + 3 log N)/N + α_d + β_d.

For d >= 21 the second term is at most .552 and α_d + β_d <= .002, so κ_d < 3.678 < 3.713 < log 41 <= log(2d-1). For 15 <= d <= 20 the definition gives:

| d | 15 | 16 | 17 | 18 | 19 | 20 |
|---|---|---|---|---|---|---|
| κ_d | 3.313 | 3.391 | 3.344 | 3.327 | 3.290 | 3.295 |
| log(2d-1) | 3.367 | 3.433 | 3.496 | 3.555 | 3.610 | 3.663 |

(κ_d rounded up, logarithms rounded down.)

This proves Theorem 2. For d = 14 this construction does not suffice (κ_14 > 3.369 > 3.296 > log 27).

## 5. Counting paths does not help in high dimension

H1 follows from a bound on the expected number of self-avoiding n-step paths from 0 whose sites all survive. One might hope to bound that number directly, without H2. **For d >= 1500 and every r > c_d it grows exponentially along a sequence of n.**

*Proof.* The cube Q = {0,1}^d has at least (d/e)^(2^(d-1)) perfect matchings (van der Waerden's bound for permanents, proved by Egorychev and Falikman). Each extends to a Hamiltonian cycle (J. Fink, J. Combin. Theory Ser. B 97 (2007), 1074–1076), and a cycle contains two of them. So Q has H >= (d/e)^(2^(d-1))/2 Hamiltonian cycles, and by symmetry each edge lies on 2H/d of them. Take a cube B' of even side, visit its translates of Q in snake order, and cross each by a Hamiltonian path between two adjacent sites. The exit can always be chosen next to the following translate: change the coordinate in which one has to move, or any other coordinate if that one is already right. This gives at least (2H/d)^(|B'|/2^d) >= exp(|B'| [(log d - 1)/2 - 2^{-d} log d]) paths through all of B'. Choose B' inside B_M with |B'|/|B_M| → 1 and apply Theorem 1. The expected number is at least ρ(r) exp(|B'| [(log d - 1)/2 - 2^{-d} log d - κ_d - o(1)]). For d >= 1500 the bracket is positive by (4). ∎

## 6. What this does not show

- Nothing about the question itself. Whether c_d is below the percolation threshold on Z^d stays open, for every d >= 2.
- Nothing about H2's bound in dimensions 2 to 14. In particular d = 2 is not decided here. H2 is false as stated because it asks for all d >= 2.
- H1 is not affected. It is a correct implication, but for d >= 15 no rate above c_d satisfies its hypothesis.
- Theorem 1 concerns paths that fill cubes. It says nothing about typical or straight paths.
- This is a proof in ordinary mathematical language, not a Lean proof. The site records a refutation of H2 only from a Lean proof.
- We claim no priority. We found no earlier refutation of H2 in the places named above on 25 December 2026.

**Heuristic, not proved.** The constant 3.1233 is not optimal. In the mean-field model with a = 2dr, moving the infected fraction u from its equilibrium 1-1/a to 1 costs ∫ log(1/(a(1-u))) du = 1/a per site. Since 2d c_d → 1 as d → ∞, this suggests that the true cost per site tends to 1 near the threshold, that is exp(-κ) → 1/e.
