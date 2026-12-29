# Between two nearly uniform tens every degree is three or four

**Theorem.** Suppose $|10p-1|\le1/50000$ on two positive ten-event
contexts $A,B$ of a three-context GHZ realization. Every mutual
degree in a triangle-free extension is three or four. This holds in
any dimension over either field. The third context $C$ has arbitrary
size and probabilities.

## Two marks

The [simplex](SIMPLEX.md) and [leaf](../audit30/input/inputs.md)
bounds give the lower bound three. If $u$ is the probability of the
neighbor list, the [sector bound](../audit30/input/inputs.md) gives
$$
p\le f(u)=\frac{u(1-u)}{1+3u}.
$$
Six or more neighbors would give $u>59/100$, impossible since $f$
decreases above $1/3$. The [chain bound](CHAIN.md) precludes containment.

Assume $x\in A$ has five neighbors, called $U$. Write $W=B\setminus U$.
For any other row $z$ of degree $e$ with $m$ contacts in $U$, the
four counts of columns seeing neither row, just $x$, just $z$, or
both are
$$
(5-e+m,5-m,e-m,m).
$$
For $3\le e\le5$ and $0\le m<e$ use the [projected Gram test](FLAT_HOLES.md#checking-the-local-contradictions)
on both marks. Eight integer contradictions leave only
$e\in\{3,4\}$ and $m\in\{1,2\}$. This applies in either ten and
shows there is at most one degree-five event per side.

All codegrees are at most two, by the preceding exclusions,
noncontainment and the degree-four pair test in [the same note](FLAT_HOLES.md).
Two degree-three events on the same side cannot share two neighbors.
For this use the three local square tests there and their two additional
versions with opposite degrees $3,5$ and $4,5$. These local tests do
not use any degree assumptions on the other events.

Two degree-four columns with at least one in $W$ cannot be disjoint.
For this test mark $x$ and these two columns. If $b=0,1$ of the columns
belong to $U$, group the other columns by $U,W$ with counts $5-b,3+b$.
Group the other rows by contact with the first column, second column or
neither, with counts $4-b,4,1+b$ respectively, putting the column in
$U$ first if present. Both cases have integer contradictions.

## The other rows must meet W twice

For a third row of degree $a$ with $b$ contacts in $U$, let $s,t$
count the contacts shared with $z$ inside $U,W$ respectively. Split
off the counts
$$
(a-b-t,b-s,t,s)
$$
from the four counts above to get the eight column masks of the three
rows. Use the [cell projection test](FLAT_HOLES.md#checking-the-local-contradictions)
with all nonnegative counts, subject to the codegree bounds.

* If $(e,m)=(4,1)$, all seven tests with $s=1$ are contradictions.
  Thus no third row can use the one shared column, making its degree
  two. This excludes $(4,1)$ in both orientations.
* If $(e,m)=(3,2)$, six tests exclude any second row of type $(3,2)$
  and require every row of type $(4,2)$ to share exactly one contact
  with $z$. A row of type $(3,1)$ can share at most one by the
  degree-three square bound.

Continue with $(3,2)$. Mark $x,z$ and the three neighbors of $z$,
two in $U$ and one in $W$. Write $a\le b$ and $d$ for their degrees
in that order. Each remaining row sees at most one mark among the
three columns. Group these rows by that contact or its absence with
counts $a-2,b-2,d-1,13-a-b-d$. Split the other columns into the
remaining three in $U$ and four in $W$. Twelve contradictions leave
only $(a,b,d)=(4,4,3)$.

Record the masks on $U$ of all rows besides $x$. Each is a singleton
or pair, with no pair repeated since its columns already share $x$.
If there are $h$ pairs, $1\le h\le9$, the five column degrees sum
to $14+h$. Take these degrees in sorted order and the least pair set
under permutations preserving them. A degree-five column and a
degree-four column must appear as a pair since $(4,1)$ is excluded.
The singleton counts follow by subtraction.

Choose the pair of $z$ on two degree-four columns. Choose the two
other rows seeing its one $W$ column. They must miss this pair and
must include all other pair rows missing it, by the exact intersection
rule for type $(4,2)$. Among the 53 patterns on $U$ admitting such a
choice, 43 are excluded already with $W$ grouped together, marking
$x$ and the five columns. In the remaining ten, mark also the sixth
column, specifying its three contacts. The remaining four columns are
a single group missing $x,z$. All 95 refinements give contradictions.

## Five columns outside the list

Thus every other row meets $W$ exactly twice. In particular any
degree-five event and any other event on its side of degree $e$ have
codegree $e-2$. Apply this in both directions.

The nine pairs on $W$ have multiplicity at most two. The column degrees
sum to 18 and are $3,3,4,4,4$ or $3,3,3,4,5$. Two degree-four
columns must meet, and the contacts of a degree-five column obey
the preceding rule. Take the least mask counts under degree-preserving
permutations. Seven patterns remain. The test marking $x$ and the five
columns of $W$ excludes five, with all of $U$ grouped together.

For the other two patterns distinguish one column of $U$. Its extra
contacts form a submultiset of two, three or four of the nine pairs.
Enforce the degree and codegree restrictions between it and each
column of $W$, and keep one submultiset per orbit under permutations
of $W$ preserving the pairs. For multiple distinguished columns restore
all images, including all choices of copies of repeated pairs.
Two such columns share at most one extra row, since both see $x$.
Three cannot all see the same extra row, since a row other than $x$
sees at most two columns in $U$.

At each stage keep only choices surviving on all smaller subsets.
The canonical key is the least sorted list of the nine row masks on
$W$ and the distinguished columns under the same permutations of $W$
and independent permutations of the distinguished columns.

| Distinguished columns in $U$ | Tested | Excluded |
| ---: | ---: | ---: |
| 1 | 51 | 39 |
| 2 | 88 | 69 |
| 3 | 40 | 40 |

Every choice of three leads to a contradiction, proving the theorem.

## Verification

Except for the local tests specified above, use the [joint projection
test](LOWSQUARE.md#the-joint-test). For each fully specified set of
marked columns, group the rows by their complete masks on the marks.
The unassigned columns remain one group. Contacts between unmarked
groups are free except for explicitly specified contacts or zeros.
The independent sets may ignore known zeros, which impose orthogonality
on the unprojected Gram. The third context does not enter by its size.

Run `python3 -B -S near_five.py` for [the checker](near_five.py)
and [integer data](near_five.json.gz), with [the earlier checker](flat_holes.py)
for the reused local tests. The optional `--generate` flag regenerates
the proposals. A null record keeps that pattern for further tests.
