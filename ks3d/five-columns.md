# Classifying the remaining angular orders by five columns

Use the five real survivors of [§31](fifteen-tests.md) with
at most three occurrences per class. Give angular position
$4t\bmod15$ the **slot** $t\bmod15$. Divide the slots into
five columns by $t\bmod5$. This uses no information about
which angular spacings are zero.

**Theorem 102.1.** Up to rotation, reflection and naming the
bases, a smaller real record in this setting has at most
**eleven** possible angular words. The number $s$ of marked
positions of §31 is one of $7,9,11,13$. In particular the
number of bases with gaps $4,5,6$ is even.

Here is the complete list of necessary forms. A part of size
one denotes an entire column occupied by one basis. A part of
size $r\ge2$ denotes a path on $r$ consecutive columns, with
the bases in that path given below. Columns are cyclically
ordered.

| column parts | counts of $A,B,C$ | $s$ | upper bound on words |
|---|---|---|---|
| 5 | 3, 2, 0 | 7 | 1 |
| 4, 1 | 2, 2, 1 | 9 | 1 |
| 3, 2 | 1, 4, 0 | 9 | 2 |
| 3, 1, 1 | 1, 2, 2 | 11 | 1 |
| 2, 2, 1 | 0, 4, 1 | 11 | 3 |
| 2, 1, 1, 1 | 0, 2, 3 | 13 | 1 |
| three parallel triples, 2 | 3, 2, 0 | 7 | 1 |
| three parallel triples, 1, 1 | 3, 0, 2 | 9 | 1 |

The table concerns the directions of survivor occurrences
before assigning classes, angles, poles or contacts. It
does not claim any of the words is possible in a KS set.

## A congruence that eliminates all net transfers of one or two

The three gap types in §31 have the following forms in slots.
Choose a central slot $t$ for each basis. Its column is the
home column of the basis.

| type | angular gaps | slots | slots sent to other columns |
|---|---|---|---|
| $A$ | $4,4,7$ | $t-1,t,t+1$ | one each way |
| $B^+$ | $4,5,6$ | $t-5,t,t+1$ | one to the right |
| $B^-$ | $4,5,6$ | $t-1,t,t+5$ | one to the left |
| $C$ | $5,5,5$ | $t-5,t,t+5$ | none |

Indeed multiplication by four is its own inverse modulo
15 and sends the gaps $4,5,6,7$ to $1,5,9,13$. For $C$
the choice of central slot in its column is immaterial.

Let $n_i$ count bases with home $i$. Across the boundary
from column $i$ to $i+1$ let $f_i$ be the number of slots
sent right minus the number sent left. Since column $i$
has three positions,
$$
 3n_i-3=f_i-f_{i-1}.
$$
Thus all $f_i$ agree modulo three. But the sum of the
fifteen slot indices is zero modulo three. Each $A$ or $C$
contributes zero, each $B^+$ contributes $-1$, and each
$B^-$ contributes $1$. Consequently
$$
 0\equiv \#B^--\#B^+=-\sum_i f_i\pmod3 .
$$
There are five columns, so **every $f_i$ is divisible by
three**.

If a nonzero transfer occurs, one column must send three
slots in one direction. The three bases there use a central
slot each, so all three are of type $A$. They occupy this
column and both its neighbours completely, in three triples
$t-1,t,t+1$ translated by five slots. Only two adjacent
columns remain. These are either two $C$ bases or two
opposite types of $B$ exchanging a slot. These give the
last two rows of the table.

## The paths when all transfers vanish

Now $n_i=1$ everywhere. Mark a boundary when its two homes
each send one slot across it. The degree at a home is two
for $A$, one for $B$, zero for $C$. If every boundary is
marked, the word has five short bases, excluded by
[§101](short-minimum.md). If none is marked, the word is
repeated, excluded by [§76](repeated-minimum.md).

The marked edges therefore give paths and isolated columns.
A nontrivial path has type
$$
 B^+,\ \underbrace{A,\ldots,A}_{r-2},\ B^- .
$$
If the first central slot is $t$, the others are **forced**
to be $t+6,t+12,\ldots,t+6(r-1)$ modulo 15. Indeed the
first basis leaves $t+5$ vacant in its own column, so the
second has to send its left slot there. At an internal
centre $v$, the slot from its predecessor is now $v-5$,
so again $v+5$ must come from the next basis. At the final
$B^-$ this is consistent with its two home positions.
This argument applies also to the exceptional two-column
path in the preceding paragraph.

The first six rows of the table are exactly the possible
partitions of five with at least one nontrivial part. There
is just one cyclic order of each partition up to reflection.
The count $s=\#A+2\#B+3\#C$ follows from §31.

## Relative positions

One nontrivial path can be normalized to start at slot
zero. A second path has its starting column determined,
so there are at most three choices. In the case $3,2$ put
the first path at $0,6,12$ and the second at $3+5a,9+5a$
for $a$ modulo three. Reflection $t\mapsto12-t$ changes
$a$ to $-a$, leaving at most two words. In the exceptional
rows the three parallel triples are invariant under adding
five, so no relative choice is needed. Summing gives eleven.

For instance at $s=13$ the word is obtained by interchanging
two adjacent letters **once** in the repeated word. In the
two-column path with centres $0,6$ the columns exchange slots
$1,5$, whose angular positions are $4,5$. The same description
works at $2,2,1$ with two disjoint exchanges. The proof
of the classification uses only the congruence and the
propagation along a path.
