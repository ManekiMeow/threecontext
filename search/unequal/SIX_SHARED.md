# Disjoint triples for all sixes between the tens

**Theorem.** In any maximal triangle-free extension at $(10,10,11)$
with minimum directed degree three, mark every event of a ten having
six neighbors in the opposite ten. The marked events have **pairwise
disjoint triples of neighbors in the eleven**. In particular at most
**three** events are marked, counting both directions together. This
holds in every dimension, for positive real or complex realizations.

The [triple size](SIX_ACROSS.md) and [opposite sides](SIX_OPPOSED.md)
are already known. Consider two marked events $x,z$ in the same
ten $A$. In the other ten $B$ they miss distinct four-sets $U,V$.
A shared neighbor $y$ in the eleven $T$ would have at least three
neighbors inside $U\cap V$. Thus $U\cap V$ has size exactly three
and is the entire $B$-list of $y$. A second shared neighbor is
impossible since equal lists could be [merged](SIX_ACROSS.md#eleven-partitions).

## Six patterns

Label the three common positions $1,2,3$. For each of the two
other $T$-neighbors of $x$ the $B$-list must contain the unique
element of $U\setminus V$, since otherwise the list equals that
of $y$. It contains at least two of $1,2,3$. Record the omitted
common position, or $0$ if none is omitted. The two codes are
distinct. Do the same for $z$ with $V\setminus U$.

The two pairs of codes are determined up to exchanging $x,z$ and
permuting $1,2,3$. If neither pair contains $0$, they coincide or
meet in one position. If just one pair contains $0$, its other code
belongs to the second pair or lies outside it. If both pairs contain
$0$, the nonzero codes agree or differ. Representatives are
$$
12|12,\quad 12|13,\quad 01|12,\quad 01|23,\quad
01|01,\quad 01|02.
$$

Mark $x,z$, the five events of $U\cup V$ and the five members
of the union of the two triples. In each context group all remaining
events together. Use only the lists of $x,z$ and the $B$-lists of
the five displayed events of $T$. The [projection inequalities](SEVEN_SHADOW.md#verification)
give six integer contradictions. The largest group has size eight,
so residual bound ten still applies. In the case $01|12$ the
grouping has no transposition and the checker uses a principal
submatrix directly.

## Consequences for two or three on the same side

If two marked events lie in $A$, the union of their two four-sets
missed in $B$ has size at least six. Indeed the six members of the
two disjoint triples in $T$ see at least six positions in $B$ by
[strict expansion](SHIFTED_HALL.md). If three lie in $A$, their
four-sets cover all of $B$. Any uncovered member would miss the
nine members of the three triples and have degree at most two into
$T$. Thus the twelve incidences cover all ten positions, with
either one triple intersection or two positions used twice. This
does not assert that any such pattern is possible.

## Verification

Run `python3 -B -S six_shared.py` for the
[checker](six_shared.py) and [six certificates](six_shared.json.gz).
Optional regeneration uses `python3 -B six_shared.py --generate`.

Run `python3 -B -S audit_shared.py` for the
[separate check](audit_shared.py). It obtains the six types from
all allowable omissions, reconstructs the contacts, checks all
63,670 ordered pairs of allowed columns, the remaining scalar and
Gram conditions and both integer expansions. The largest upper
bound is $-3923561118678680704$.
