# A complete set of pair labels

A row on the four-color quotient is a subset of $\mathbb Z/4$.
There are 256 ordered pairs of neighboring rows. On one side apply
$j\mapsto \epsilon j+t$, and on the other apply
$k\mapsto \epsilon k+(1-\epsilon)/2-t$, with
$\epsilon\in\{-1,1\}$ and $t\in\mathbb Z/4$. These eight transformations
preserve the condition $j+k\in\{0,1\}$ for adjacency. They extend
to the quotient by alternation and form the dihedral group of order
eight.

The orbit count is 51. The identity fixes 256 pairs. For the three
proper rotations the fixed-pair counts are $4,16,4$, respectively.
Each reflection fixes eight subsets on one side and four on the other
side, giving 32 pairs. Burnside's formula gives
$$
 (256+4+16+4+4\cdot32)/8=51.
$$
Size and adjacency distinguish the six single-row orbits. For pairs
record the two row types and the number of occupied contacts between
them. These give 49 labels. For an adjacent pair facing an opposite
pair, in either order, record also whether the latter contains the
unique common neighbor of the former. This gives 51 invariant labels,
hence a complete set. The script `rules.py` checks the labels against
the group action on all ordered pairs.

The invariant needed for a change of the center row is the two old
pair labels together with the summed rates to each pair of new labels.
This gives 603 transition cases out of 4,096 triples. Every choice of
two consecutive pair labels with matching middle type is possible,
since one may move either representative middle row onto the other by
a group element.
