# Two nearly uniform tens are impossible

**Theorem (integer certificates).** Let $A,B$ be positive ten-event
contexts in a three-context GHZ realization. Then
$$
\max_{i\in A\cup B}|10p_i-1|>1/50000.
$$
This holds in any finite dimension over the reals or complexes. The
third context $C$ may have **any size and any probabilities**. In
particular, making just the eleven-event context nonuniform cannot
give a 31-event example with two flat tens. The same holds for
$(10,10,12)$.

[The two-percent bound](INTERVAL31.md) is stronger in radius at
31 events when the eleven is itself within two percent of uniformity.
The theorem here dispenses with that last hypothesis. Neither argument
settles general probabilities.

## Outline

Use the graph of nonzero products between the tens, or any of its
triangle-free extensions with the third context. Assume the displayed
bound fails. Call a four-cycle a square.

1. [Degree bounds](NEAR_FIVE.md) force all mutual degrees to be
   three or four. Call the former low, the latter high.
2. [Intersection bounds](FLAT_HOLES.md) give codegrees at most two,
   at most one for two lows and at least one for two highs. A low
   event is on at most one square.
3. [A square exists](FOUR_CYCLE.md), and [some square has a low
   corner](HIGH_SQUARES.md). The latter step uses [a compulsory
   disjoint pair](ALL_INTERSECT.md) and tests the square sharing
   edges with the most other squares.
4. [Any such square has three high corners](LOWSQUARE.md). Its
   two rows together see five columns. On these five columns just
   24 patterns for the ten rows remain up to the stated orderings.
5. The proof below excludes all 24 by fixing six rows, propagating
   possible neighbor lists and applying [partial-support
   certificates](PARTIAL_DUAL.md). It uses no upper bound on the
   number of events in $C$.

## Six rows, five columns

Transpose so the low corner is a row $x$. Call the other row $z$.
Use the column order of the five-column test, so their neighbor
lists are $123$ and $1245$. Columns 1 and 2 have degree four.
Besides $x,z$ each has two neighbors. These two pairs of rows are
disjoint since columns 1 and 2 already share two rows. Order the
six marked rows as $x,z$, the other neighbors of 1 in increasing
five-bit mask order, then those of 2 in the same manner. The remaining
four rows are ordered by their masks too.

The remaining five columns miss $x,z$. Give each a four-bit mask on
the other four marked rows and sort the five masks. This fixes the
top six rows and the first five columns of a ten-by-ten incidence
matrix. Only a four-by-five rectangle is undetermined.

Enforce the degree, codegree and low-square-count bounds of step 2
on the six rows. No two columns may already share three of the six.
Keep the least ordered tuple under permutations of the four extra
marked rows preserving their original five-bit masks. This gives
4,569 alignments over all 24 patterns.

## Removing impossible lists

Give every row and column all completions of its list with degree
three or four consistent with the fixed incidences and its pairwise
codegree bounds against fixed lists. Repeat the following tests with
both orientations until stable.

* A proposed list must agree in each position with some opposite
  list for that position.
* For every other event on the same side there must be a possible
  partner list meeting the codegree bounds. If the two lists meet
  twice and either event is low, neither of the common neighbors
  may be forced low. Indeed the square would have two low corners.
* For a low event, at most one other event can require an intersection
  of size two with this proposed list across all its remaining
  compatible partner lists.

Each test preserves the actual lists of any realization by induction
on the deletions. An empty list of options discards the alignment.
There are 2,370 alignments left.

## Integer matrices for partial incidence

In each row take the intersection of its possible lists for the
required incidences and their union for the allowed incidences.
The [partial-support argument](PARTIAL_DUAL.md) checks one symmetric
integer matrix for every completion between these bounds.

If the stored record is null, split at a row or column with the
fewest remaining choices among those with more than one. Break ties
in favor of rows, then by position. Try every one of its lists,
propagate the same deletions and check all surviving children. A
null record with no available split is an error.

| Lists fixed by splitting | Tests | Integer witnesses | Splits |
| ---: | ---: | ---: | ---: |
| 0 | 2,370 | 2,328 | 42 |
| 1 | 170 | 141 | 29 |
| 2 | 111 | 107 | 4 |
| 3 | 8 | 8 | 0 |

All branches terminate with a contradiction, using 2,584 matrices.
Thus there is no square with a low corner. This contradicts step 3.

Run `python3 -B -S two_tens.py` in this directory with ordinary
assertions. [The checker](two_tens.py) reconstructs the 24 patterns
from the [five-column records](lowsquare.json.gz), then checks
[the proof tree](two_tens.json.gz) in depth-first order. See the
[reproduction list](README.md#reproduction) for preceding steps.
The optional `--generate` command requires numerical dependencies.
Only the integer checks establish the inequalities.

## A symmetry consequence

Suppose a group of permutations of the twenty events preserves the
pair graph and either preserves or interchanges the two sides. Within
every orbit average the original probabilities. Some orbit must have
mean $p$ with $|10p-1|>1/50000$.

Indeed, take the orthogonal direct sum of a copy of the realization
for every group element, permuting the two tens accordingly. Divide
all state-weighted vectors by the square root of the group order.
Combine the copies of each labeled event of the tens into a single
direct-sum vector. Keep the third events of the copies distinct.
Within each context the vectors remain orthogonal and sum to the
same unit state. No new triangle can appear, since a third event
belongs to just one copy and the same pair graph covers every copy.
The resulting probabilities on the tens are the orbit means, so
the theorem applies. This argument needs no extension of the group
action to the original third context.
