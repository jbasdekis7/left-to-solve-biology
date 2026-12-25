# Survival below one half: $\lambda_c(\mathbb Z^2)\le 2499999/5000000=0.4999998$

Contact process on the square lattice, recovery rate one, birth rate $\lambda$ per occupied neighbor. At
$$\lambda=\frac{2499999}{5000000}$$
the process started from one site survives with probability at least
$$\delta=\frac{3105996594721157467156305952809}{12500000000000000000000000000000}>0.2484797 .$$
Hence $\lambda_c(\mathbb Z^2)\le0.4999998$, by monotonicity in $\lambda$. This replaces the bound $0.50499970784603$ in [upper/rich](../rich).

## Proof

[The proof](bridge500_packet.md) is written at $\lambda=1/2$. It keeps at most one site per diagonal and color in the quotient $\mathbb Z^2/\langle(4,-4)\rangle$ and bounds the extinction probability by a product of banded transfer matrices attached to pairs of adjacent diagonals. Corrections with three, four and six consecutive diagonals telescope. Everything reduces to finitely many integer inequalities.

The table of the certificate does not depend on $\lambda$. For a fixed table each inequality is affine in $\lambda$, and neither the matrix product conditions nor $\delta$ contain it, so the rates at which the certificate is valid form an interval. [The exact interval](bridge500-interval.log) is
$$[\,0.49999971407962\ldots,\ 0.50000843732963\ldots\,],$$
with rational end points given in the log. The rate $2499999/5000000$ lies inside, and the full test was also run directly at that rate.

## Checks at $2499999/5000000$

Three exact integer programs accept, with the same $\delta$, 603 transition cases and 108,244,735 pairings covering all $16^7=268{,}435{,}456$ words of seven rows. The dense and the sparse program find the same smallest positive pairing.

| program | method | output |
|---|---|---|
| [endpoint.py](endpoint.py), which calls [bridge500_compact.py](bridge500_compact.py) | standalone, data inside, packed integers | [log](subhalf-compact.log), [repeat run from this folder](endpoint.log) |
| [quickcheck.py](quickcheck.py) with [bridge_subhalf.json](bridge_subhalf.json) | dense matrices | [log](subhalf-dense.log) |
| [cross.py](cross.py) with the same table | sparse actions, every pairing directly | [log](subhalf-cross.log) |

Run `python3 -IS endpoint.py` or `bash check.sh`. Only the standard library is needed. The standalone program took under a minute of processor time on one machine and about a quarter of an hour on a busy laptop. The sparse program took about an hour there. Fifteen deliberately damaged tables were [rejected by both programs](bridge500-negative.log), as was the original table at a lower rate.

The reduction from survival to these inequalities was derived a second time from the definitions, without use of the programs. A separate floating-point program written from the formulas alone, with neither the reduction to extreme labels nor the merging of equal columns, tested 2,029,864,347 pairings at each of the rates $1/2$ and $12499993/25000000$ and found no negative one. Its rounding error bound is smaller than the smallest margin.

## Status and credit

Checked inside the project. No outside review yet. This is a supplement, separate from [candidate 20482](https://github.com/jbasdekis7/left-to-solve-biology/commit/8500e7ad786ee7b2de96b6aa077579cfcef89479), whose three files are unchanged.

Certificate and proof by @jbasdekis7 with OpenAI Codex (GPT-6) and subagents, 24 December 2026. Direct checks below one half and the second derivation by @jbasdekis7 with Claude Code (Claude Opus 5.6), 25 December 2026. Precedents for the matrix method are cited in the [candidate](https://github.com/jbasdekis7/left-to-solve-biology/commit/8500e7ad786ee7b2de96b6aa077579cfcef89479) and in the [earlier certificates](../../README.md).
