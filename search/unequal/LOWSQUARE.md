# A four-cycle needs at least three degree-four events

Use the [nearly uniform hypotheses](FLAT_HOLES.md) on two tens.
In particular, this covers two exactly uniform tens and an eleven
with arbitrary probabilities. No dimension or field restriction is
needed. Here high means degree four toward the other ten and low
means degree three.

**Result.** In any four-cycle at most one event is low. If there is a
low event, the neighborhoods of its two same-side corners together
have just 24 possible local patterns after the tests below.

## Five columns

We know that each side of a four-cycle has a high event. Suppose
one row $x$ is low and the other row $z$ is high. Mark their five
columns, ordering them so the lists are $123$ and $1245$.
Use bits $1,2,4,8,16$ for these columns. The two rows have masks
$7,27$. Each other row hits at most one of $123$, since $x$ cannot
belong to a second four-cycle. It hits at most two of $1245$ by
the common-neighbor bound.

Record only the multiset of masks of size at least two on the eight
remaining rows. Each such mask can occur at most twice. Discard
any multiset making a column pair meet more than twice, including
the two original rows. Give each column degree three or four. Two
high columns must meet, two low columns cannot meet twice, and
each low column can meet at most one other column twice. These are
all [previous restrictions](FLAT_HOLES.md). The degrees determine
the missing singleton counts, then the empty count by subtraction.
Reject any negative count.

Keep the lexicographically first multiset, then degree tuple, under
interchange of columns 1 and 2 or 4 and 5. This leaves 222 patterns.
Apply the [third-context projection test](FLAT_HOLES.md#checking-the-local-contradictions)
called `cells` there, marking the five columns and grouping the rows
by mask. Add the state equations of $x,z$ against their column
neighbors since their lists are complete. There are 192 integer
contradictions. Among the 30 other patterns, 24 have both common
columns high.

## Joining the two views

Suppose now that one common column is low. Put it first. Label the
five rows in the same manner as for the columns, starting with
$x,z$ and then the extra neighbor of column 1 and the two extra
neighbors of column 2. The six remaining patterns with one common
column low give just the following masks for those three extra rows.

| Extra masks in sorted order | Patterns |
| --- | ---: |
| $1,2,2$ | 4 |
| $1,2,10$ | 2 |

The same two possibilities apply with rows and columns interchanged.
They must agree, since they count zero or one extra contact between
the two pairs of private neighbors of the high corners. Put the row
of mask 10 fourth if present, and likewise the column. This gives
the same matrix on the five marked events on each side in both
descriptions. If there is no extra contact, either order of the last
two equal masks works. The unmarked groups on each side now have
the known masks avoiding bits 1 and 2. Their mutual contacts across
the two sides are unspecified. Up to transposition this gives
$4\cdot5/2+2\cdot3/2=13$ joint tests. All give integer contradictions.

## The joint test

Use ten times the real Gram matrix $X$ of the state-weighted group
sums. Its diagonal $p_i$ satisfies $50000|p_i-n_i|\le n_i$ for a
group of size $n_i$. The diagonal totals ten on each side. Distinct
groups on the same side and known noncontacts are orthogonal. Each
row sums to its diagonal on the opposite side by the state equation.

Every third-context event can have contacts only in an independent
set of the known incidences. Use all maximal such sets. It suffices
to choose an independent subset of the ten marks and include every
unmarked group compatible with it, then drop sets contained in
others. Assign each event to one covering set. For set $U$ its
projected Gram matrix is positive semidefinite and supported on $U$.
The signed sum of the projected group vectors vanishes, with plus on
rows and minus on columns, because both sides sum to the state.
Eliminate the last vector by this relation. Sum these matrices to
obtain $S$, the Gram after projection onto the third span. Each row
of $S$ sums over the row side to $p_i$, since the state is in the
span. The complementary Gram $X-S$ is positive semidefinite, so test
its principal matrix omitting one group from each side. All free
entries are bounded by ten by Cauchy.

Run `python3 -B -S lowsquare.py` to check the [integer duals](lowsquare.json.gz)
with [the checker](lowsquare.py). The optional `--generate` command
requires the numerical dependencies. A skipped first-stage test is
retained for the next step and asserts no feasibility.
