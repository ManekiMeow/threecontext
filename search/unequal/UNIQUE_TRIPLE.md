# One triple on four columns across two tens

**Theorem.** Take any two ten-event contexts $T,B$ of a positive
three-context GHZ realization. Allow arbitrary size of the third
context, arbitrary dimension, either field and any triangle-free
extension. Look in both $T$ and $B$ for triples whose three lists in
the other ten have size at least three each and union of size four.
**There is at most one such triple across both directions.**
Its total probability is strictly less than $3/11$.

**Corollary for $(10,10,11)$.** If all directed degrees are at least
three, at most **one event of the eleven** has degree six to either
ten, counting the two directions together. No maximality is needed.
Indeed, for a six from $x$ to $B$ the $T$-neighbors of $x$ must fit
their lists into the four missed positions. By [strict expansion](SHIFTED_HALL.md)
there are exactly three such neighbors and their lists cover the four
positions. Thus the triple determines the direction of the six, the
entire $T$-list of $x$ and its complementary six-list in $B$. Two
events giving that same triple would have identical lists. Adding
their state-weighted vectors merges them into one, contradicting
[the thirty-event exclusion](../audit30/README.md).

## One triple and its mass

Equal lists in a ten allow merging the two corresponding events. Their
state-weighted vectors add, and the union of their lists in the third
context avoids their common list in the opposite ten. This would give
[a nine facing a ten](../audit30/input/inputs.md). Thus the three lists
are distinct. A full list on the four positions would give two
inclusions differing by one, impossible by [the one-step bound](ONE_STEP.md).
Consequently any triple $Y=\{y_1,y_2,y_3\}$ in $T$ has the form
$$
N_B(y_i)=U\setminus\{b_i\},\qquad U=\{b_1,b_2,b_3,b_*\}.
$$

Mark these seven events and retain the other seven in $T$ as one group
and the other six in $B$ as one group. Test `mass` gives an integer
contradiction to $11\sum_{y\in Y}p_y\ge3$. Thus each such triple
consumes more than $6/11$ of the unit deficit $\sum_{y\in T}(1-9p_y)$.

## Two triples on the same side

Suppose distinct triples $Y,Y'$ in $T$ use $U,U'$ in $B$. If they
share two events, those two lists already have union of size four.
Hence $U=U'$, and four rows see only four columns, contrary to strict
expansion. If they share just one event, $|U\cap U'|\ge3$. Then at
least five columns avoid both triples, so five columns see at most
five rows in $T$, again impossible by strict expansion. The triples
must be disjoint, contradicting the deficit bound.

## Two triples on opposite sides

Let $Y\subset T$ and $Z\subset B$ be triples, with list unions
$U\subset B$ and $V\subset T$. If there are no contacts between the
triples, then $Z\cap U=Y\cap V=\varnothing$. Test `apart` marks the
seven displayed events in each ten and groups the remaining three
together. The two prescribed list families give an integer contradiction.

Otherwise some $z\in Z\cap U$ sees at least two members of $Y$, so
$|Y\cap V|\ge2$. Two members of $V$ together see all of $Z$ because
each member of $Z$ misses just one position of $V$. Thus $Z\subset U$.
The same reasoning gives $Y\subset V$. Between the triples the missing
contacts are a matching, since each row and column of either
three-by-four pattern has at most one noncontact. At least two are
missing since at most one column of $U$ sees all three members of $Y$.
Up to relabeling these are tests `two` and `three`, with the missing
contacts on the first two or all three diagonal entries. The fourth
position in each ten is adjacent precisely to the opposite triple
members with a missing diagonal contact. The remaining six events
in each ten form one group. Both tests give integer contradictions.

## Verification

Run `python3 -B -S unique_triple.py` from this directory. The
[checker](unique_triple.py) verifies the
[four certificates](unique_triple.json.gz) with the
[grouped projection test](SEVEN_SHADOW.md#verification).
Only contacts between the two tens are prescribed. The entire third
context is one group of unknown size. The checker uses nine as a
placeholder (every context has at least nine events), drops the mass
cap and trace block for this group, and checks that none of its trace
variables occurs. No group union test occurs within a one-group
context. The remaining scaled traces are bounded by seven and all
other variable coordinates by one. The integer residual test uses
bound ten. Optional regeneration uses `python3 -B unique_triple.py
--generate`.

The [additional check](audit_triple.py) changes the placeholder from
nine to 100 and verifies that all model coordinates and conditions are
identical. It checks all 29,051 pairs of allowed columns and compares
two expansions of each certificate. The four upper bounds are
$-576130340732775217$, $-4023265606132235332$,
$-7781893287202130703$ and $-13921703046841958669$ in the order
`mass`, `apart`, `two`, `three`. Run `python3 -B -S audit_triple.py`.
