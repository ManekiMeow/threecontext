# A three-coordinate transition with a second short support

**Proposition (computer-assisted).** Let $w$ be a ray in one of four
disjoint orthonormal bases. Suppose it sees exactly three rays $A$ in
a second basis and at most seven rays $B$ in a third. There is a KS
colouring through $w$, in arbitrary dimension and with arbitrarily
many positive rays $C$ in the fourth cover.

By the tensor padding argument in [double4](double4.md), it suffices
to treat seven rays in $B$. Use the same
notation and method as there, now with ten coordinates. The extra
reductions below keep the enumeration small.

## Selecting rows

We may impose every positive orthogonal expansion of $w$ within
$A\cup B\cup C$, including expansions that need not come from complete
bases. For each fixed part $J\subseteq A$, select a maximal chain
of the remaining $B,C$ pieces, ordered by inclusion on $B$.
Hitting this chain by a nonorthogonal pair of $B,C$ is sufficient to hit
the whole family whenever our chosen $A$ ray lies outside $J$.
This is the [short-chain argument](support3/README.md) with label
$I=A\setminus J$. If $|J|=2$, the singleton-label argument there
gives a colouring as soon as the family has more than one member.
Neither step uses a support lower bound or a dimension bound.

If no desired triple exists, take an inclusion-minimal list of these
chain rows obstructing every pairwise nonorthogonal triple.
Adjoin the full rows $A,B$ as in the eight-coordinate test. These
rows together are independent. Indeed the hit test is a linear equality
on the row span, so a dependent nonfull row would be redundant.
For each nonfull row $t$ there must be a possible edge $e$ and actual
mask $m$ containing it that hit every other row while missing $t$.
This means $e$ misses $t$, the mask meets $t$, and the mask misses
all other rows disjoint from $e$. This necessity applies on every
prefix, using any superset of surviving masks. In the checker the union
of the other rows missing $e$ is obtained by deleting $t$ from the
whole union and restoring coordinates appearing at least twice.

## Symmetry and separators

List the nonempty neighbourhoods in $A$ of the $B$ rays in increasing
order as bit masks. Keep a least list up to permutations of $A$ and
discard graphs with an isolated vertex or isolated edge.
Enumerate nonfull rows in increasing size, breaking ties by the mask
of $J$. Two rows with equal size and equal $J$ cannot both occur
because the $B$ pieces are nested. Thus the relative order of selected
rows is independent of the order of the $B$ vertices.
Among equal $B$ neighbourhoods we may order the columns of the
selected membership matrix lexicographically with one before zero.
The program enforces this for each consecutive pair at its first
distinction.

The remaining mask tests and the integer separator check are those of
[double4](double4.md). One further saving is to skip a subspace $U_m$
when its mask is contained in an already tested mask $m'$ having the
same row hits. Then $U_m\subseteq U_{m'}$, and $m$ is retained as a
possibility for every remaining combinatorial test. Quotient minors
have modulus at most $8^4$ by Hadamard, below the prime $32749$.

From `ks/`, run the standalone [checker](three_chain.cpp) with a C++20 compiler
supporting 128-bit integers.

~~~sh
g++ -O3 -std=c++20 -DCOLUMNS=7 three_chain.cpp -o three_chain && ./three_chain
~~~

The run visits 75,550,227 families on 313 graphs and checks 11,242,091
integer separators. There are no exceptional families. Omitting
`-DCOLUMNS=7` gives the shorter run through six rays, with 3,060,308
families on 169 graphs, 410,420 separators and no exceptions.
