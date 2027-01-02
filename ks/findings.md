# How much dimension do four covering bases require?

**Both routes have [real examples](four64/README.md), at dimensions 64 and 192 respectively.** The current bounds are **at least
[10](nine.md)** for any four-cover Kochen–Specker set and **at least 21** if there is
no pairwise nonorthogonal transversal. The first open dimension on the
second route, where every transversal misses an internal basis, is ten.
The arguments work over the complex numbers.

## Why orthogonal rank addresses both routes

Let $G$ prescribe orthogonality on four disjoint groups of $d$ vertices.
Each group is a clique. A transversal takes one vertex per group, with
no prescribed orthogonality between any two selections. A colouring
is such a transversal meeting every $d$-clique. On Route A there are
no transversals. On Route B they exist but each misses a $d$-clique.

Write $\xi_{\mathbb C}(G)$ for the least dimension in which every vertex
can be assigned a unit vector satisfying the prescribed orthogonalities.
The four cliques give $\xi_{\mathbb C}(G)\ge d$. Equality makes every
$d$-clique a complete basis, so a colouring of the resulting rays would
pull back to a graph colouring of the stated kind. This remains true
with extra orthogonalities and repeated nonadjacent labels. Conversely,
a genuine KS union supplies such a graph with equality.

Thus the general nonexistence question is precisely whether **every**
such uncolourable graph has a strict dimension gap. Failure to realize
an exact zero pattern alone would give a weaker conclusion.

The [shared path examples](shared/README.md) show that the fourth-order
path relaxation need not detect a strict gap, even with all clique
remainders at both endpoints. The genuine examples attain equality on both routes.

In particular, on an uncolourable graph the [strict inequality
$\xi_{\mathbb C}(G)\ge d+1$](dimension_bounds.md) holds whenever
$d\le9$ or some ray has at most nine allowed contacts across two
other covers combined. No numerical optimization is needed for this test.

## What is settled for the examples

| Graph | Cover size | Least real and complex dimension |
|---|---:|---:|
| Route A, Shrikhande construction with $r$ copies | $4r$ | $\lceil16r/3\rceil$ |
| Route B, first construction with $r$ copies | $8r$ | $\lceil28r/3\rceil$ |
| Route B, second construction with $r$ copies | $8r$ | $9r$ |

Here each original vertex is replaced by $r$ mutually orthogonal copies,
with all orthogonalities between groups retained. The two example graphs
in [§5.4](../RESULTS.md) use $r=1,2$ respectively, giving **10 versus 8**
and **18 versus 16**. Their elementary graph bounds equal the cover size.
The [sharp lower bounds](orthogonal_rank.md) use traces of products
of projections and the projection left over by each orthogonal clique.
Integer certificates cancel all unknown pair and triangle coefficients.
Explicit coordinate assignments attain the bounds. These higher-dimensional
assignments do not make the covering cliques complete measurements.

A [shorter proof for both Route B graphs](pair_cover.md) uses just
26 and 20 linear inequalities. It bounds the **total overlap with a
clique** using two other cliques. The bounds $190/21$ and $196/11$
round up to the exact minima 10 and 18. For complete bases the same
idea limits an overlap to $(k+1)/(k+3)$ if no transversal through
the pair can hit $k$ further bases missing it.
[Counting vertices seeing just one endpoint](pair_labels.md) improves
the cap for every $k\ge2$. The new bound starts with $7/13$ at
$k=2$ and $7/11$ at $k=3$.

For the ten index-four examples the [shared projector products](dimension_paths.md)
give larger lower bounds. The size-97 example needs **at least 113 dimensions**
even though the [separate neighbourhood tests](dimension_bounds.md) can saturate
every full clique. The exact minimum here is unknown.

## Two concrete research targets

* **Route B in dimension ten.** Any KS example would require
  [at least six independent additional bases](hit/hidden.md) and the
  forty ray projectors could span at most 31 dimensions. The minimum number of contacts into
  any other cover must be **four or five**. The [support reduction](six_dense.md)
  and [the first set of certificates](support3/README.md) exclude
  supports below four through dimension eight. An [endpoint
  argument](support9/README.md), a [chain argument](support10/README.md)
  and the [five-position case](support11/README.md) extend this through
  dimension eleven. In the other direction, a
  [colouring theorem](two_thirds.md) forces some support strictly below
  two thirds of the dimension. A [three-row geometric argument](ten_six.md)
  excludes six in dimension ten. It also combines with
  [the four-row result](hit/eleven/four.md) to exclude seven in dimension
  eleven. The [local Gram argument](double4.md)
  excludes support pairs summing to eight. That excludes [dimension seven](seven.md) and supplies an essential
  constraint for the [dimension-eight exclusion](eight.md).
  A [joint test over the completed bases](four_five.md) strengthens
  the minimum sum to **ten**. A four-contact ray must therefore have
  at least six contacts in each remaining cover.
* **Route A in dimension 21.** The [density bound](density/README.md)
  strengthens the [triangle count](triangle_count.md). At least three rays
  have 31- or 32-event neighbourhoods, each a three-context GHZ paradox. [Every local support has size 10–12](route_a_extensions.md).
  The possible small neighbourhoods therefore have sizes $(10,10,11)$,
  $(10,10,12)$ or $(10,11,11)$. Excluding just these shapes in dimension
  21 with the four-cover overlap cap would raise the bound to 22. Proving
  event minimality of H33 would also suffice. Neither implication settles
  the unrestricted question.

The [rank-$r$ bound](rankr.md) gives a strict dimension gap for
**every** K₄-free support graph on four parts of size $d\le20$.
Representing the prescribed orthogonalities by rank-$r$ projections
requires $D\ge rd+1$. The [quantitative form](projective_gap.md) gives
$D/r>d+1/200$, improving to $D/r\ge d+152/557$ through 19 and
$D/r\ge d+1/3$ through 18. Even at $d=21$, a complete representation
requires a 31- or 32-event three-context paradox.

On Route A, a [nine-element support](no9.md) forces $d\ge34$.
If each transition is flat on its support, [the equality
obstruction](flat24.md) gives $d\ge25$. For a single common degree $k$,
[third moments](flat_density.md) give $d>7k/4$. The [covariance
inequality](projection_general.md) and [collision probability
bound](effective.md) also apply to unequal amplitudes. Every example
has [a nonzero squared overlap at most $1/12$](universal12.md).
In [dimension 21](angle27.md) some nonzero squared overlap is
strictly below $2/27$. For [real bases](four64/dimension.md) a common
nonzero modulus forces $d\ge32$, and the minimum for real binary Walsh
bases with arbitrary coordinate signs is 64.

In every dimension a ray with just three contacts in one cover needs
[at least eight in each other cover](three_chain.md) for a KS union.
Through dimension thirteen a transversal through any ray can hit
[any one further basis](hit/README.md), and through ten it can hit
[any two](hit/hidden.md). The same method gives quantitative projective-rank bounds
for prescribed graphs. In **every dimension**, failure to hit
one, two, three or four rows through a root requires at least
[24, 19, 16 or 12 neighbours](hit/degree.md) respectively at
equal rank in $D=dr$. Below those thresholds $D/r>d+1/2308$
is necessary. [Five contacts in each other cover](hit5/README.md)
suffice to hit three further rows. With at most 21, 17 or 15 neighbours in the first
three cases the gap is greater than $1/170$. In dimensions nine and ten, if the root can be chosen
freely, [any five further bases](hit/five.md) can be hit at once. A KS
example needs at least **six independent blocker rows** and its
rank-one projectors span a real space of dimension at most **27** and **31**, respectively.
With [six blockers](hit/six.md), triple memberships are necessary
and there must be [two nonorthogonal rays with complementary
triples](hit/complement/triple10.md). This last implication holds
at arbitrary rank in dimension $dr$ with $d\le10$. In that setting
[at least four vertices](hit/fourtriples/four.md) must each occur three
times. If all complementary contacts are forbidden, the
[error estimate](hit/complement/gap.md) gives $D/r>d+2\cdot10^{-9}$.
For rays in
a shortest list of six, the [three-factor trace argument](hit/disjoint.md)
forces the two triples of bases to have intersecting unions. In
dimension ten [at least five rays](hit/mixed.md) must be in both
unions, with [at least two nonorthogonal pairs](hit/oneedge.md).
The [four-crossing case](hit/four_independent.md) forces a
[contact triangle](hit/triangle.md). The [edge inequalities](hit/puretriangles.md)
and [the remaining mixed case](hit/mixed.md) rule this out.
Every ray used at least twice among the six must have
[at least five contacts per other cover](fourk6/README.md). The
intersection proof combines [a sign identity](hit/sign3.md) on the
common subspace with an inverse bound for a sum of projections.
For a prescribed graph, failure to hit five given cliques forces
[$D/r>d+(21-2d)/471$](hit/fivegap.md) through dimension ten, even
with extra zeros. In dimension nine the [shortest-list argument](nine.md)
rules out all list lengths.
Its replacement lemma holds in every dimension. Among any three
blockers in a shortest list, fewer than $d$ rays occur at least twice.
Otherwise two new bases impose all three conditions. Through eight
blockers a [weighted counting argument](hit/line.md) lowers the cap
from $d-1$ to $d-2$, in every dimension.

In dimension eleven [any five bases](hit/eleven/five.md) can be hit
together. This extends the six-row lower bound to dimension eleven,
where the 44 projectors span at most 35 real dimensions in a KS union.

In any dimension, a ray seeing at most four members of one other
cover can hit [any three further bases](hit4/README.md) at once.
At most three contacts suffice for [any five](support35/README.md).
For six further bases [only two of 196 patterns](support36/README.md)
remain possible at three contacts. Both are impossible at two contacts.
In the prescribed graph, failure forces $D/r\ge d+1/15$ for
[the first test](hit4/gap.md) and $D/r\ge d+1/8$ for the second.
For [nested families](nested.md), the argument uses the unselected
rays completing each basis. An [explicit local example](chain29.md)
demonstrates the limitation of dropping those rays.

There are separate [parity bounds](parity_bounds.md). After taking the
symmetric difference with the four covers, a parity proof has at least
[13 bases in every dimension](parity11.md). A parity proof using all four
covers therefore needs at least 17 bases in total. An [analytic
proof](parity_omissions.md) shows that each ray is absent from at least
eight labels. At thirteen labels only multiplicities 1, 3 and 5 remain,
[at least seven labels](parity13_singletons.md) carry singletons and
[exactly $d/2$ singletons](parity13_minimal.md) would require
[$d\ge20$](parity13_eighteen.md).

## A family where strict rank gaps can be proved

Use four copies of the prime field and require the allowed nonorthogonality
graph to be invariant under simultaneous translations and multiplication
by nonzero $e$-th powers. For $e\le5$ and any prime $p$ with $e\mid p-1$,
[every such four-partite graph with no transversal](multiplier_templates.md)
forces orthogonal rank at least $p+1$ on its complement. Extra zeros can
break the symmetry. When the *actual* graph has this symmetry, a single
transversal already gives a colouring by translation averaging.

For $e=6$, 6,764 of 6,770 enumerated actual support patterns are excluded.
The [six remaining patterns](index6/README.md) occur at primes 1033,
1297, 2089, 2281, 2341 and 3457. Their survival gives no construction.
At primes 1801 and 1933 exact rational witnesses pass the specified
[aggregated fourth-order tests](multiplier_fourth_witness.md) while
[fifth-order products](multiplier_fifth.md) give exact contradictions.

## Reproduction

Run these commands from the repository root with Python assertions enabled.
The first three use the Python standard library. The last rebuilds the
multiplier lists, checks rank certificates and includes the first three
checks. It needs Bash, GNU C++20, xz, Python 3, NumPy and SymPy.

```sh
python3 ks/route_b_exact.py
python3 -I ks/support3/check.py
python3 -I ks/flat_by_pair.py
bash ks/check_dimension.sh
```

The two large SAT proofs, now optional by [the two-thirds bound](two_thirds.md),
are regenerated separately with python-sat and
drat-trim using the [dimension-six instructions](six_dense.md#reproduction).
Both returned `s VERIFIED`. The certificates check the finite calculations.
The mathematical reductions and the SAT encoding remain part of the proof
to review.
