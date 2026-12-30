# Four covering bases in dimension eight

**Theorem (computer-assisted).** Every union of four orthonormal bases in
complex dimension eight has a KS colouring. Combined with the exclusions
[through six](six_dense.md) and [in seven](seven.md), this gives
**$d\ge9$** for any KS set covered by four cliques.

Use the disjoint-cover reduction of [§5.1](../RESULTS.md). A contact
means a nonzero inner product. The proof uses two constraints on the
*actual* supports of each ray in the three other covers.

* By the [support-two argument](six_dense.md) and the [support-three
  certificates](support3/README.md), every support has at least four entries.
* By the [two-support obstruction](double4.md), no two supports can both have
  size four. Equivalently a ray can have four zeros in at most one other cover,
  and at most three zeros in each of the others.

These are restrictions under the assumption that the union is KS. The
rest of the proof is a finite integer check in [eight.cpp](eight.cpp).
The argument places no symmetry conditions on the rays.

## A minimal list of bases

A transversal is a selection of one ray in each cover, with all six
pairs in contact. It can meet any orthonormal basis at most once.
A colouring is a transversal meeting every contained basis. In a KS
example take an inclusion-minimal list of contained bases such that
**no transversal hits the whole list**. Call the members blockers.
Write $k$ for the length of the list.

1. Each blocker has at least three nonempty pieces in the covers by
   Lemma 5.5. Each piece has size at most four, since a ray of another
   piece is orthogonal to it. Distinct bases share at most six rays,
   since seven determine the eighth.
2. No three blockers are disjoint. The remaining eight rays would
   have projector sum $4I-3I=I$, so form another basis. Every
   transversal would hit each of those four disjoint bases,
   contradicting minimality.
3. The blocker rows are independent modulo the four cover rows.
   Indeed, writing $b$ for the indicator of a transversal, the vector
   $b-\mathbf1/8$ annihilates the cover rows. It annihilates a blocker
   row precisely when the transversal hits the blocker. A row in the
   span of all the others could be dropped.
4. We need $k\ge4$. Each ray lies on a transversal, since its neighbourhood
   has at most 24 rays and would otherwise give a three-context paradox
   with fewer than 31 events. A ray missing just one blocker has squared
   overlap at least $1/8>1/9$ with some member of that blocker. This pair
   extends to a transversal by Lemma 5.9. Both observations give a
   colouring if one ray hits all but at most one of the blockers. For
   $k\le3$ such a ray exists by item 2, or any ray works if the list
   is empty.

## Testing a partial list

For each ray $x$ keep a lower set $L(x)$ of forced contacts and an
upper set $U(x)$ of possible contacts. Initially $L(x)=\{x\}$, and
$U(x)$ excludes all other rays in any listed basis containing $x$.
Include the four covers throughout. All updates are symmetric.

* If the zero budgets are exceeded or $L(x)\nsubseteq U(x)$, reject.
  If one more zero in a part would exceed a budget, every remaining
  contact there is forced.
* For a listed basis $B$ missing $x$, the expansion of $x$ in $B$
  needs at least two terms because the rays are distinct. If all
  possible terms are in a single cover, at least four are needed by
  the first support bound.
* For $x,y$ outside $B$ expand $\langle x,y\rangle$ in $B$. If there
  is no possible common contact there, force $x\perp y$. With just one
  possible common contact $z$, contact of $x,y$ forces both contacts
  with $z$. Orthogonality of $x,y$ together with one forced contact
  to $z$ forbids the other.

Repeat to closure. All these tests and items 1–3 above apply to every
sublist of the minimal list. In particular any rejected sublist can
be discarded before generating larger lists.

## Testing a proposed complete list

There is a useful short **rank test**. For a partition of the list
into two nonempty groups let $S,T$ be the intersections within each
group. A common ray gives a colouring. Otherwise, in a counterexample
every pair $x\in S,y\in T$ has overlap modulus at most $1/3$. An overlap
above this threshold would extend to a transversal by Lemma 5.9, already
hitting every blocker. Both intersections are orthogonal sets. With
$P_S,P_T$ the projections onto their spans,
$$
 |S|+|T|-8\le \operatorname{tr}(P_S P_T)
 =\sum_{x\in S,y\in T}|\langle x,y\rangle|^2
 \le \tfrac19\sum_{x\in S}|U(x)\cap T|.
$$
The first inequality follows by taking the trace of
$(I-P_S)(I-P_T)$. The program tests every partition.

For the other lists enumerate every selection of one ray per cover
meeting the list and with all six pairs possible. Each such selection
must have **at least one orthogonal pair** to avoid a colouring.
When five contacts are forced, force the last pair orthogonal.
Six forced contacts give a contradiction. Alternate this with the
partial-list rules and split on any undecided pair from an outstanding
selection. Both values are tested. If one already contradicts the
rules the other is forced. The scores used to order the splits have
no role in rejecting a branch.

Crucially, a list proved too short to prevent a colouring can still be
part of a longer list. **Every** list surviving the partial-list rules
is extended, independently of the complete-list test.

## Enumeration and reproduction

Number the rays $0,\ldots,31$ with consecutive groups of eight forming
the covers. Start with one representative for each of the seven possible
piece sizes up to order. Append one row at a time in every possible
shape and part order. Within a cover, rays with equal membership in all
previous rows can be permuted freely in the incidence data. A prefix of
each such class suffices for the new piece. A forced contact cannot lie
inside the new row. The program also checks the zero budgets and the
two expansion-size conditions during generation.

For deduplication order rows by their multisets of piece sizes and
intersection sizes with the other rows, trying all orders within ties.
A key lists every membership bit for every ray, sorting rays within
covers and sorting the four covers. Equality of keys therefore identifies
only equivalent lists. Row independence uses elimination modulo the prime
$10^9+7$. Hadamard's inequality bounds every minor on at most 18 rows by
$8^9$, so the rank is exact. The code checks the array and rank bounds
and runs until there is no extension.

Run from the repository root with a C++20 compiler.

~~~sh
g++ -O3 -std=c++20 ks/eight.cpp -o /tmp/eight
/tmp/eight
~~~

| $k$ | Generated | After partial-list tests | Rank test | Contact search |
|---:|---:|---:|---:|---:|
| 1 | 7 | 7 | — | — |
| 2 | 407 | 301 | — | — |
| 3 | 26,779 | 5,627 | — | — |
| 4 | 829,491 | 23,993 | 4,129 | 19,864 |
| 5 | 2,329,050 | 11,829 | 1,233 | 10,596 |
| 6 | 452,642 | 2,056 | 0 | 2,056 |
| 7 | 78,818 | 1,024 | 0 | 1,024 |
| 8 | 2,741 | 569 | 0 | 569 |

Generation already does some pruning, including an early independence
test for lists of at least six. No row extends the last level. The two
rightmost columns exhaust every possible complete list. Thus the
assumption of a KS union is impossible.
