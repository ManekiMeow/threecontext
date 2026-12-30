# From a Route A path table to Route B with positive pair moments

**Proposition.** Suppose a four-cover graph of cover size $n$ has no
contacting transversal and has a feasible formal shared-path table at
$D/r=n$ with all clique remainders allowed as endpoints. Suppose its
second moments are positive on every contact. Then there is a Route B
graph of cover size $6n$ with a feasible table at $D/r=6n$ for the same
test. Every contact has positive second moment. If every input contact
has value $p$, every output contact has value $p/3$. Connected input
gives connected output.

## Six sectors per cover

Use four covers with six sectors numbered 0 through 5 in each. The
following three lines are partitions of the 24 sectors into blocks.
A word denotes one sector from each cover in order.

```text
0013 2300 5155 4441 3224 1532
0102 1020 4315 5243 2434 3551
0230 5001 1354 4123 3412 2545
```

Join sectors from different covers when they occur in a common block.
The [finite check](route_b_lift.py) verifies the following facts.

* No sector pair occurs in more than one block.
* The only four mutually joined sectors outside these 18 blocks are
  given by the word 0000. The sector graph is connected.
* Mark sectors 1 and 2 in each of the first two covers and sector 1 in
  each of the last two. Every block contains one marked sector, and
  0000 misses all six marks.
* Each block contains at most two sectors numbered zero.

## Graph and moments

Put $n$ vertices in each sector. In each of the 18 blocks use a copy
of the input contact graph, with an independent bijection from each
input cover to its sector in that block. Take the union of the contact
edges of all copies. Choose one particular vertex in sector 0 in each
cover. Every pair of these four vertices can be made a contact since
its block contains exactly those two zero sectors. Choose the local
bijections to take one contacting input pair to the specified vertices.
Such a pair exists for every pair of covers by the full-basis identities.
The six choices are independent since their blocks are distinct.

Any four mutually contacting vertices project to four mutually joined
sectors. If these form a listed block, every one of their pairs comes
from that block by pair uniqueness. This would give a contacting input
transversal. Therefore every contacting transversal projects to 0000.
The six marked sectors are pairwise nonadjacent, so their $6n$ vertices
form a full orthogonal clique missed by all contacting transversals.
This gives Route B.

For each of the three partitions take a direct sum of six copies of
the original moment table. A nonempty word within a single block has
its original moment, a word meeting multiple blocks has value zero,
and the empty word has value $6n$. For any orthogonal clique of the
output graph its restriction to each block is an orthogonal clique
there. Consequently the unused projection of the clique restricts to
the corresponding unused projection in each block. Every required
endpoint quadratic form is the sum of six nonnegative input forms,
with the middle identity coefficient retained in each block. Every
input clique has size at most $n$ by the unused-projection tests.
Hence a full $6n$-clique restricts to a full $n$-clique in every
block, giving all full-basis identities as well.

Average the three direct sums. All constraints are preserved. Each
contact lies in exactly one block across the three partitions and
therefore has exactly one third of its original pair moment. If the
input graph is connected then the connected sector graph and the
connected copies sharing entire sectors make the output connected.

This construction gives formal moment tables. It does not construct
quantum projections or a four-cover KS set.

## A uniform gap at every contacting pair

For an input with no contacting transversal, assigning equal probability to
the two remaining covers gives the [pair hit score](../shared_paths.md)
at most $1/2$. In the output, if a pair lies in no contacting transversal,
the same argument applies. Otherwise both vertices are in zero sectors,
so the marked basis misses both. Give equal weight to that basis and the
two remaining covers. A compatible selection from the common neighbours
can hit at most two of the three. Hitting both remaining covers would
complete a transversal, which necessarily misses the marked basis.
Thus every pair has minimum score at most $2/3$. This gap is uniform
in the size of the input.
