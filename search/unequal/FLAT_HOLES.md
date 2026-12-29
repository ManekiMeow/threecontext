# Two degree-four rows must intersect between nearly uniform tens

**Theorem.** Suppose two positive ten-event contexts in a three-context
GHZ realization have all mutual degrees three or four, and
$|10p-1|\le 1/50000$ on these twenty events. The third context has
arbitrary size and probabilities. For any triangle-free extension
satisfying the stated degree hypothesis, over either field in any
dimension, the following hold.

1. Any two rows have at most two common neighbors. Two degree-three
   rows have at most one. A degree-three row lies on at most one
   four-cycle.
2. **Any two degree-four rows have a common neighbor.** Both conclusions
   apply to columns as well.

Consequently [the four-regular obstruction](REGULAR_DEFECT.md) excludes
four-regularity entirely in this interval. In $(10,10,11)$ with the
two tens exactly flat, the degree hypothesis follows from
[the five-neighbor exclusion](FLAT_FIVE.md). By [the four-cycle
theorem](FOUR_CYCLE.md), the two tens then have a four-cycle. Each
four-cycle has a degree-four event on each side.

## Local restrictions

Write $A$ for the rows, $B$ for the columns. The
[chain bound](CHAIN.md) precludes nested lists. Call an event
**high** if it has degree four and **low** here if it has degree
three, always between the tens. The codegree is the number of common
neighbors. The following local contradictions are verified
[below](#checking-the-local-contradictions).

* Codegree three would require two high rows with three common
  and one private neighbor each. This is excluded.
* Two low rows sharing two columns are excluded whether the
  columns have degrees $3,3$, $3,4$ or $4,4$.
* For a low event on two four-cycles, mark its three neighbors.
  Two pairs of marks must each meet at an additional event.
  No additional event sees all three, by the first restriction.
  The two pairs have a common mark, so label them $12,13$.
  Pair $23$ may also have an additional contact. Choose all three
  degrees in $\{3,4\}$ with the last two ordered. This gives
  twelve contradictions, proving assertion 1.

Suppose two high rows $x,y$ have disjoint lists $X,Y$. Denote the two
other columns by $b,c$. For a third row of degree $d$ let $m,n$ be its
counts in $X,Y$. We have $0\le m,n\le 2$ and $0\le d-m-n\le 2$.
Up to exchanging $x,y$, the six excluded triples $(d,m,n)$ are
$$
(3,0,1),(3,0,2),(3,1,2),(4,0,2),(4,1,1),(4,2,2).
$$
Hence every other row sees **exactly one** of $b,c$. The eight rows
split into two sets $R_b,R_c$ of four, since the column degrees
are at most four. The columns $b,c$ are themselves high and disjoint.
The same reasoning applies to them in the reverse direction.

For rows outside $x,y$ use types $U,V,M$ according to their counts
in $X,Y$, respectively $(2,1),(1,2),(1,1)$. For two such rows
let $i,j,l$ count their common neighbors in $X,Y,\{b,c\}$.
Ten further local contradictions are

| Types | Excluded $(i,j,l)$ |
| --- | --- |
| $U,U$ | $000,001,110,010$ |
| $U,V$ | $000,101,110,011$ |
| $M,U$ | $011,110$ |

Use also the exchange of $X,Y$ and $U,V$. For $U,U$ we cannot have
$i=2$, since two shared columns in $X$ would also see $x$. Thus
two $U$ rows in different $R$ sets meet in $X$. In the same $R$ set
they could instead meet in $Y$ (pattern $011$). Their codegree is two **exactly**
when they are in the same $R$ set. A $U,V$ pair always has codegree
one. An $M,U$ pair can have codegree two only if it shares a column
in $X$ and one in $\{b,c\}$. All these claims follow by using the
table and $i+j+l\le2$.

## Four blocks of order four

Consider the four blocks $R_b,R_c$ against $X,Y$. Within any block
all row and column sums are one or two, by the third-row rule in both
directions. Call the number of row sums equal to two the excess of
the block. It is the number of column sums equal to two as well.

Suppose $R_b$ contains $u$ rows of type $U$ and $v$ of type $V$.
These are the two block excesses in that strip. There are exactly
$u+v$ pairs of codegree two in $R_b$. Indeed each column meeting
$R_b$ twice contributes one such pair and no pair repeats. The pairs
internal to $U$ or to $V$ contribute $\binom u2+\binom v2$. Every
other such pair uses one of the $4-u-v$ low rows, each usable at most
once by assertion 1. Thus
$$
0\le u+v-\binom u2-\binom v2\le 4-u-v.
$$
This leaves $(0,0),(1,0),(1,1),(2,0),(3,0)$ and their reversals.
It applies to the two excesses in any row or column of the block array.

In fact no two positive excesses share a row or column of that array.
Suppose both blocks in the $X$ strip have positive excess, necessarily
one each. There are two $U$ rows, one in each $R$ set. They meet in
some column of $X$.
The column lies on two four-cycles, one for each $U$ row paired with
$x$, so it is high. Thus it sees two members in one $R$ set and one
member in the other. Consider the $U$ row in the latter set. It sees
two columns of $X$, one of them the column just found. In the
**transposed** rules, these two columns share $x$ and this $U$ row.
The column just found has its two contacts in the opposite $R$ set.
It cannot pair with one having two contacts in the latter set
(the $U,V$ rule), nor with a low column (the $M,U$ rule requires
the shared contact in the set where it has two). The second column
would therefore also have two contacts in the opposite $R$ set,
contrary to excess one there. Transposition and exchange prove the claim.

After exchanges the two off-diagonal blocks are permutation matrices.
Two rows in one $R$ set cannot share a contact in its permutation block. Thus two $U$ rows there must meet in $X$ and two $V$ rows must meet in $Y$. The diagonal block of excess $a$ is determined up to independent row
and column labels.

* For $a=0$ it is a permutation matrix.
* For $a=1$ the degree-two row must meet the degree-two column.
  Otherwise two low columns would share this row and their common
  anchor $x$ or $y$. This leaves a path of three edges and two
  isolated edges.
* For $a=2$ the two degree-two rows share a column in the block,
  and dually the degree-two columns share a row. The four degree-two
  vertices therefore form a three-edge path, since a four-cycle would
  give codegree three including the anchor. This leaves a five-edge
  path and one isolated edge.
* For $a=3$ each pair of degree-two rows shares a column in the block.
  These three distinct columns use all six incidences, giving a
  six-cycle and an isolated edge.

## Aligning the two blocks

Use the permutation blocks to align the labels. The resulting array is
$$
\begin{pmatrix}F&I\\ I&G^T\end{pmatrix}.
$$
Choose $F$ to have the larger excess $a$, and put $b'$ for that of
$G$. Order both index sets to put $F$ in the form given by
`block(a)` in [the checker](flat_holes.py). For $G$ take the indicated
shape with every alignment of the two sets of four labels. Keep the
lexicographically least list of positions under the permutations
preserving $F$.

Row $i$ in the upper half and row $j$ in the lower have codegree
$F_{ij}+G_{ij}$. This is at most one by the table and assertion 1.
When both are high it must equal one since they have opposite types.
The same applies across the two column groups. Thus $F,G$ are disjoint
and their union covers both products of opposite high index sets.
After these tests the counts are

| $a$ | $b'=0$ | $1$ | $2$ | $3$ |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 2 | | | |
| 1 | 3 | 16 | | |
| 2 | 4 | 12 | 10 | |
| 3 | 1 | 1 | 0 | 0 |

Restore $x,y,b,c$ as specified above. Each of the 49 alignments
has a [zero-rectangle dual](FOUR_CYCLE.md#exact-certificates)
excluding the two tens even at unrestricted probabilities.
This proves assertion 2.

## Checking the local contradictions

All vectors below use the state weighting and the real part of the
Hermitian product. In size ten a group of $n$ events has summed vector
$f$ with $50000|10\|f\|^2-n|\le n$. For marked rows split the columns
by their exact masks on those rows, **including** the unmarked group.
Use the full degrees for the marks. For the third-row tests the mask
counts in order starting at zero are
$$
(2-d+m+n,4-m,4-n,0,d-m-n,m,n,0).
$$
For the four-row table assign bits $1,2,4,8$ to $x,y$ and the two
additional rows. Within each of $X,Y,\{b,c\}$, let $s$ be its size,
$p,q$ the two additional row counts there and $t$ their intersection
there. The four counts are $s-p-q+t,p-t,q-t,t$ in increasing mask order.

Two tests use the procedure `cells`, for codegree three and the
$010$ case in the $U,U$ row. Form ten times the Gram matrix of
the marked vectors and the column groups. Each diagonal is the
scaled mass, distinct groups on one side are orthogonal, and
noncontacts have zero product. The products of a mark with the
columns sum to its diagonal. The column masses sum to one before
scaling. Split the Gram matrix into positive semidefinite parts by
orthogonal projection onto each mask cell of the third context
and its whole orthogonal complement. Here the complement means
the complement of the full third context span. For mask $S$,
the only possible nonzero projected vectors are marks in $S$
and column groups whose masks miss $S$. A mask meeting every column
group cannot occur, since an event there would have no neighbor
in the column context. In the complementary matrix the columns sum
to zero, since their vector sum is the state.

The other tests use the Gram of the unit state and each group vector
projected on each of the three full context spans, including its own.
The substitutions use [the projected Gram rules](TEN_FIVE.md#projected-cell-gram-matrix).
In particular two groups with all cross pairs incident have orthogonal
projections on the third span. Each group and its complement in the
same ten obey [the group inequality](PAIR_FIVE.md). For a whole side
partitioned into groups, pair its state sum with every displayed
vector. In the three-mark tests for a low event on two four-cycles,
the full-mask singleton sees only those marks, so include its state
equation against the marks too.

For the three tests of two low rows sharing two columns, mark all
four corners. Partition each side into its two marks, the two private
lists of the opposite marks, and the remainder. For opposite degrees
$d,e$ these sizes are $1,1,d-2,e-2,12-d-e$. The two common contacts
on either side are exactly the opposite marks by the codegree bound.
All incidences between unmarked groups on opposite sides are left
unspecified.

Run `python3 -B -S flat_holes.py` for the [32 local and 49 alignment
certificates](flat_holes.json.gz). The local tests use the
[integer residual check](MODEL.md), with every variable bounded by ten.
Run `python3 -B flat_holes.py --generate` to recreate and check the data.
