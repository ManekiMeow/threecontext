# Four covering bases in dimension nine

**Theorem (computer-assisted).** Every union of four orthonormal bases in
complex dimension nine has a KS colouring. Together with [dimension
eight and below](eight.md) this gives **$d\ge10$** for any KS set
covered by four cliques.

We first reduce the problem to lists of internal bases. A replacement
argument restricts every three rows of a shortest list. The [finite
check](nine.cpp) handles intersecting triples of labels. When the label
triples are disjoint, counting projector sums disposes of every list
of length eight or more. At length seven the main additional input is a
pair of [integer certificates](hit/check.py) for incompatible counts
of neighbours.

## Shortest lists and replacement

Use the disjoint-cover reduction of [§5.1](../RESULTS.md). A contact
means a nonzero inner product. A transversal takes one ray in each
cover with all six contacts. It meets a basis at most once. Assume
the union is KS, so that no transversal meets all contained bases.
Take a **shortest** list of $k$ contained bases that no transversal hits
simultaneously. Call its rows blockers. The labels of a ray are the
indices of its blockers. A triple of labels is realized when it is
the exact label set of some ray. Several rays may have the same labels.

We use the following inputs.

* Every ray has at least four contacts in each other cover by the
  [two-coordinate argument](six_dense.md) and [support-three
  exclusion](support9/README.md). The sum of any two of these three
  counts is [at least ten](four_five.md). Thus a ray misses at most
  five members of one other cover and at most eight in any two.
* A pair with absolute overlap greater than $1/3$ extends to a
  transversal by Lemma 5.9. [Through any specified ray](hit/README.md)
  a transversal can hit any two further bases. With a free choice of
  ray one can hit [any five](hit/five.md), so $k\ge6$.
* In **any** five rows with no ray carrying three of their labels,
  the rays omitted by those rows are pairwise orthogonal by the
  [five-row identity](hit/five.md). By [the multiplicity-two
  case](hit/six.md), some ray in our list must carry at least three
  labels.

As in [the dimension-eight proof](eight.md), each blocker has at least
three nonempty pieces by Lemma 5.5. Each piece has size at most five,
by looking from a ray of a different piece. Two different bases share
at most seven rays. Three pairwise disjoint blockers are impossible.
The remaining nine rays would sum to the identity and form a fourth
basis, so every transversal would hit each of those blockers. All
blocker rows are independent modulo the four cover rows. Indeed, the
indicator of a transversal minus $\mathbf1/9$ annihilates each cover
row and precisely the basis rows hit by the transversal. A dependent
row could be dropped.

**Replacement lemma, valid in every dimension.** In any three rows of
a shortest list, **fewer than $d$ rays occur at least twice**.
Write $T,D,S$ for the sets used three, two and one times in those rows.
Use the same letters for sums of their projectors. Every two rays in
$T\cup D$ share a label, so $T+D$ is a projection. If it has rank $d$,
then $T\cup D$ is a basis and so is $T\cup S$, because
$$
 2(T+D)+(T+S)=3I.
$$
The corresponding equality of indicator rows says that hitting both
new bases guarantees all three original hits. Substituting these two
bases shortens the list. This uses minimum **length** among all lists of
contained bases. Mere inclusion-minimality would not justify a substitution.

## Division into cases

1. A ray carrying at least four labels permits us to put four rows
   containing it first. Search **Four** below excludes all such lists.
2. Now every ray has at most three labels. If two distinct realized
   triples have two labels in common, order them as $123,124$ and use
   search **Two**. If the largest intersection between distinct triples
   is one, start with $123,145$ up to permuting the first three labels
   and use search **One**. These searches also exhaust all list lengths.
3. The remaining realized triples have pairwise disjoint label sets.
   When $k=6$ there are two by [the six-row result](hit/six.md). They
   use labels $123$ and $456$. Their unions of rays either intersect
   (search **Crossing**) or are disjoint (search **Disjoint**).
   The arguments below reduce all longer lists to a seventh row added
   to two such disjoint unions (search **Seventh**).

All enumerations use necessary conditions on a partial list. A rejection
that requires the list to be complete does not prune its extensions.

## Disjoint triples of labels and at least seven rows

Write $t$ for the number of realized triples of labels. For each such
triple $A$, let $T_A$ be the rays carrying it. Their number is between
one and seven. In this section $O,L,D,T$ refer to vertices used zero,
one, two and three times in the **whole list**, and also to the sums
of their projectors. Thus $T=\sum_A T_A$. Counting the cover and row
resolutions gives
$$
 O+L+D+T=4I,\qquad L+2D+3T=kI,\qquad L+2O=(8-k)I+T. \tag{1}
$$
In particular $9(k-8)\le7\lfloor k/3\rfloor$, so $k\le10$.
A ray in rows belonging to two different triples $A,B$ is called a
crossing. It is doubly used and orthogonal to $T_A$ and $T_B$.
On a transversal the four label sets are disjoint. Membership counts
summing to at least $k$ therefore give a contradiction.

### Nine or ten rows

Equation (1) requires $T\succeq(k-8)I$. One triple is impossible
and at $k=10$ even two have insufficient trace. With two at $k=9$
take any ray $w$ in a blocker of $A$ but outside $T_A$. Its expectation
of $T$ is at most one, so equality holds. It cannot itself be a single
and is therefore a double. With three triples apply the same reasoning
to any crossing $w$, which can only see the third triple group. This
forces $k=9$ too. In either case $w$ lies in the span of one triple
group and sees no omitted or single ray. Some member of that group
has squared overlap at least $1/7$ with $w$, so the pair extends.
The four membership counts are at least $2,3,2,2$. This excludes two
triples and implies that with three there are no crossings. Choosing
one blocker from each would give three disjoint blockers, impossible.

### Eight rows

A crossing is impossible. By (1) it sees no omitted or single ray,
so any transversal through it hits all eight rows. With just one
triple, (1) forces $O$ empty and $L=T$ a nonempty projection.
Any single $y$ lies in its range. With two triples, a single $y$
whose label belongs to $A$ has expectation of $T$ at most one.
It must belong to the span of $T_B$. In either situation (1)
shows that $y$ is orthogonal to all other singles and to $O$.
Extend with a triple using the same overlap bound. Counts at
least $1,3,2,2$ are impossible. Hence there are two triples
and no singles with labels in $A$.

Here is a local decomposition we will also use later. Within
the three rows of $A$ let $D_{ij}$ be the rays occurring in $i,j$
and missing the remaining row. Put
$$
 E_A=I-T_A-\sum_{\{i,j\}\subset A}D_{ij}.
$$
This is a projection of rank $e_A\ge1$ by the replacement lemma.
For $i\in A$ with remaining labels $j,l$, let $S_i$ be the rays in
row $i$ alone within $A$. Subtract the projections of the other
pieces from the resolution of row $i$ to obtain
$$
 S_i=E_A+D_{jl}. \tag{2}
$$
Every member of $S_i$ must carry a label outside both triples, since
we excluded singles in $A$ and crossings. Hence the sum over the
three disjoint sets $S_i$ is bounded above by $2I$. But this sum
dominates $3E_A$. This finishes the case $k=8$.

### Seven rows with one triple

If there is just one triple $A$, a vertex omitted by all seven is
orthogonal to all other omitted rays, all singles, and any double
with a label in $A$. Indeed we can delete two labels including at
least one from $A$ to leave five rows omitting both rays and carrying
no triple. Apply the five-row identity. On a transversal through the
omitted ray, three partners of use at least two cannot include a
triple since the total would be at least seven. The three doubles
would need six distinct labels outside $A$, impossible. Thus $O$
is empty.

Fix $x\in T_A$. Every transversal through $x$ must use three singles.
Every neighbour belongs to $L$ or $D$, and doubles cannot extend
with $x$. From (1) we have $Lx=2x$ and $Dx=x$. These are exactly the
conditions at the root of [test six124](hit/six.md), impossible.

### Seven rows with two triples

Write $A,B$ for the triples and $c$ for the remaining label. Suppose
$w$ is a crossing. It is orthogonal to $T$ and to every omitted
ray. For the latter delete its two labels and use the five-row
identity. Equation (1) gives $Lw=w$.

In the other three covers group the rays in contact with $w$ by
cover and single or double membership. Every transversal through
$w$ must use at most one double, since $2+2+2+1=7$. Thus the
product trace of any three groups from distinct remaining covers,
at least two double, is zero. Indeed each term in its expansion
would otherwise give the forbidden transversal. Also the three
single groups summed take $w$ to $w$.

Use [the grouped trace matrices](hit/README.md) with group codes
$1,7$ for singles and doubles, respectively. As in test **six124**,
use only the three cover rows and project onto the root with
$W=P_w$. Impose the triple trace zeros just described, and multiply
$(L-I)W=0$ by up to two further letters and trace. No pair overlap
inequality is needed. The [integer checker](hit/check.py) rules out
the following two possibilities.

| Test | Condition excluded | Cover averaging | Certified upper bound on the sum of squares |
|---|---|---|---:|
| cross0 | At most nine doubles in all three groups | All permutations | −45793711266438474623 |
| cross1 | At least four doubles in the first group | Last two covers only | −17430071280645527123 |

Thus at least ten such neighbours are required, with at most three
in each of the three covers. This rules out every crossing.

## Two disjoint unions at six or seven rows

The remaining two triples have disjoint unions of rays. Return to
the notation of (2) for each. Let $R$ be the sum of projectors of
the rays outside both unions. The sum over all distinct rays in the
first union is $2I-T_A+E_A$ by (2). Therefore
$$
 R=T_A+T_B-E_A-E_B.
$$
Since $R$ is positive and $E_A$ is orthogonal to $T_A$, taking its
quadratic form on unit vectors of $E_A$ gives
$E_A\preceq T_B$. Likewise $E_B\preceq T_A$.

Neither $E_A$ nor $E_B$ can contain an actual ray $y$ of the union.
For example $y$ in $E_A$ would be in the span of each $S_i$ of $A$
and of $T_B$. These are four disjoint sets of mutually orthogonal
rays, each accounting for unit squared overlap with $y$. The four
covers sum to $4I$ so $y$ has no contacts outside these sets, counting
itself as a contact. Every transversal through $y$ therefore meets
all four sets, hitting the six labels of $A,B$. At seven rows choose
one also hitting $c$ by the one-basis theorem. This is a contradiction.
In particular every $D_{jl}$ is nonempty by (2) and $e_A,e_B\ge1$.

It remains to place two such triples side by side in every relative
cover order. A seventh row must avoid the vertices already used twice
or more since no further triple occurs.

## The finite check

[The C++20 verifier](nine.cpp) uses 36-bit subsets of rays in four
ordered covers. Its general tests follow [the dimension-eight
proof](eight.md). Here are the details that govern completeness.

### Partial lists

The lower set $L(x)$ of contacts initially contains just $x$. The upper
set $U(x)$ initially omits all other rays in every basis containing $x$.
This notation for contacts is separate from the membership counts above.
Keep both sets symmetric. Reject if a forced contact is excluded or a
zero budget is exceeded. If one more zero in a cover would exceed a
budget, force every remaining contact in that cover.

For a listed basis $B$ missing $x$, the expansion of $x$ needs at
least two terms by distinctness. If the possible terms are all in
one cover, the expansion in that cover is unique, so there must be
at least four. Expanding $\langle x,y\rangle$ in a basis missing
both, zero possible common contacts force orthogonality. One possible
common contact $z$ means that $x,y$ see each other exactly when both
see $z$.

There is an extra test using **two expansions** of $x$. For bases
$A,B$ missing $x$ subtract their common terms. Then
$$
 \sum_{a\in A\setminus B} P_a x
 =
 \sum_{b\in B\setminus A} P_b x .
$$
If the left side has no possible term, all terms on the right must
vanish. If its only possible term is at $z$ and $x$ sees $z$, then
$z$ lies in the span of the actual terms on the right. Consequently
$z$ misses every member of $B$ known to miss $x$. Conversely, if
a contact with such a member is forced, $x$ must miss $z$.
All the contact tests are iterated to closure.

For **six blockers only** use these additional tests.

* No ray occurs four times. Every triply used ray $x$ needs at least
  five contacts in each other cover by [the four-contact
  theorem](hit4/README.md). In any blocker missing $x$ it must have
  contacts in at least two covers. Otherwise expansion in a single
  cover implies that every transversal through $x$ hits that blocker.
  Choose one hitting the two remaining rows as well.
* Each such $x$ sees two rays in contact with one another among the
  rays omitted by all six. Also each row misses some triply used ray
  by [the six-row result](hit/six.md). After five rows, each must
  already miss some ray used at least twice.
* By [the complementary-pair argument](hit/triple.md) there are two
  triply used rays $x,y$ in contact. Their labels partition the six.
  They have a common contact in each of the two remaining covers,
  by expansion. All common contacts there are omitted rays, and
  together form an orthogonal set since an extension would hit all
  six. By the previous test each endpoint must also see an omitted
  ray missed by the other. Thus each sees at least three omitted
  rays and there are at least four in total.

In **Crossing** the final length is known to be six, so some of these
tests are also used on prefixes. Elsewhere the verifier copies the state
before testing a complete six-row list. The original state remains
available for extensions.

### Generating all relevant lists

Start with three rows containing a common ray, so the first two
intersect. In **Four** this ray may have more labels. Generate all ordered piece sizes summing to
nine with at least three nonzero pieces and none larger than five.
While appending a row, rays with the same membership in each cover
are interchangeable. Use prefixes in each class. Reject a row with
a forced internal contact, one exceeding a zero budget, a duplicate,
an intersection of more than seven, a disjoint triple or a violation
of the replacement lemma. Test independence with the covers by
elimination modulo $10^9+7$. Hadamard bounds every minor on at most
18 rows by $9^9$, so the rank is exact. The array limits are checked
and never used as cutoffs.

The deduplication key orders rows by the multisets of piece and
intersection sizes, trying all orders within ties. It records every
ray membership bit, sorting within covers and then sorting covers.
Only isomorphic families are identified. The verifier retains the
original row order of one representative. The following ordering
conditions are preserved by this procedure.

* **Four** puts a fourth row through a ray in the first three.
  No multiplicity cap is used and subsequent rows are unrestricted.
* **Two** puts a fourth row through a ray used exactly twice in
  the first three. This and **One** prohibit a fourth use of any ray.
* **One** requires distinct realized triples to share at most one label.
  Row four meets the first union, avoiding its doubles and triples.
  Row five must contain a ray in row four and the first union.
  The first three labels are still identified by the unique realized
  triple of labels just before adding row five. After that the
  intersection condition is invariant under every row permutation.
* **Crossing** orders rows four to six by nonincreasing intersection
  size with the union of the first three rows. The fourth intersection
  is nonempty. The fifth row meets the fourth. Each new row avoids
  already doubly used rays, except the sixth must meet the intersection
  of rows four and five. This generates exactly the required triple
  pattern subject to the other tests. Until the last step the first
  three labels are identified by their triple. Permuting rows four
  and five does not change the final upper bound, which is the smaller
  of their two intersection sizes.
* **Disjoint** takes pairs of admissible triples, including equal types,
  in all 24 relative cover orders. In each cover their disjoint pieces
  can occupy consecutive positions. Test the rank consequences of (2), nonemptiness of each
  $D_{jl}$ and $e_A\le |T_B|$, $e_B\le |T_A|$. **Seventh** appends
  one row avoiding every ray already used at least twice.

### Complete lists

If no ray is omitted, a ray with at least $k-3$ labels suffices.
All three partners on any transversal through it contribute at least
one new label each. For the other lists, form all transversal candidates
using possible contacts and hitting the whole list. At least one of
the six contacts in each candidate must be absent. Reject if all six
are forced. If just one is undecided force it absent, and repeat
together with the partial-list rules. Test both values of undecided
contacts, keeping forced consequences and otherwise branching on a
pair. The verifier raises an exception if any branch survives.

**Four**, **Two** and **One** continue until there are no extensions.
All live lists of length at least six are also tested as complete lists.
The other branches have the fixed lengths justified above.

## Reproduction and counts

From the repository root with Python 3 and a C++20 compiler, run

~~~sh
python3 -I ks/hit/check.py
g++ -O3 -march=native -std=c++20 ks/nine.cpp -o /tmp/nine
/tmp/nine
~~~

For all the prerequisite support checks see
[check_dimension.sh](check_dimension.sh). The first three rows give
13,416 candidates, of which 2,360 pass the general partial-list tests
and 2,056 pass the stronger six-row version. The table counts distinct
incidence candidates after generation, including some early tests,
then those still live after closure, and finally the number needing
the complete-list contact search. Passing that final search would stop
the verifier with an error.

| Search | Rows | Candidates | Live | Contact searches |
|---|---:|---:|---:|---:|
| Four | 4 | 2,673 | 35 | 0 |
| | 5 | 4,342 | 467 | 0 |
| | 6 | 212,707 | 1,262 | 0 |
| | 7 | 154,401 | 1 | 0 |
| | 8 | 5 | 0 | 0 |
| Two | 4 | 30,047 | 696 | 0 |
| | 5 | 269,366 | 11,396 | 0 |
| | 6 | 1,417,660 | 4,608 | 22 |
| | 7 | 35,807 | 19 | 19 |
| | 8 | 3 | 0 | 0 |
| One | 4 | 281,501 | 14,386 | 0 |
| | 5 | 196,850 | 812 | 0 |
| | 6 | 5,636 | 142 | 0 |
| | 7 | 148 | 0 | 0 |
| Crossing | 4 | 249,876 | 12,647 | 0 |
| | 5 | 3,348,642 | 63,441 | 0 |
| | 6 | 915,148 | 338 | 79 |
| Seventh | 7 | 10 | 0 | 0 |

For **Disjoint** there are 761 triple types and 4,456,796 placements
before deduplication. Exactly 132 placements survive the partial-list
tests. None survives as a complete list of six and their extensions
are the ten candidates for **Seventh**. Every branch is exhausted.
This proves the theorem. $\square$
