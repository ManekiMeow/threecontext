# Hitting four further bases in dimension ten

**Theorem (computer-assisted).** Consider the union of four disjoint
orthonormal bases in complex dimension ten. For **any four further
contained bases** there is a choice of one ray per cover, all six pairs
in contact, hitting all four further bases. Here a contact is a nonzero
inner product. The choice of the initial ray is free.

Consequently any four-cover KS example in dimension ten needs at least
**five independent basis constraints** beyond the automatically hit
rows. Its 40 projectors span a real space of dimension at most **32**
by [Corollary 5.29](../RESULTS.md). Existence in dimension ten remains
open.

The [full-row bound](hit/hidden.md) independently proves the theorem
and strengthens these conclusions to six constraints and span at most 31.

## Equal sums of projectors

Assume a shortest list of contained bases with no such transversal has
length at most four. The [one-basis result](hit/README.md) at a
specified ray ensures that any three bases with a shared ray between
two can be hit. Three disjoint bases are hit automatically, since the
remaining ten rays form a fourth basis by subtraction. A shorter list
can be padded by cover rows. Thus the shortest list has length four,
no ray belongs to three rows, and some ray belongs to two.

Call the four rows blockers. Write $O,L,D$ for rays in zero, one,
two blockers respectively, and also for their sums of projectors.
The resolutions of the four covers and the four blockers give
$$
 O+L+D=4I,\qquad L+2D=4I,\qquad O=D.
$$
Write $m=|O|=|D|$, $L_i$ for the single rays in row $i$, and $D_{ij}$
for the rays in rows $i,j$.

Fix a double ray $w\in D_{12}$, renumbering rows as necessary. Retain
only rays in the other three covers seeing $w$. They are in $O,L_3,L_4$
or $D_{34}$. A superscript $+$ means that only retained rays are summed.
Use $W=P_w$. Then
$$
 (O^+-D^+-I)W=0,\qquad
 4I-2O^+-L^+\succeq0,\qquad 2I-O^+\succeq0. \tag{1}
$$
Indeed $Dw=w+D^+w$ and the inequalities hold even before discarding
rays. No transversal through $w$ hits both missing rows 3 and 4.

## Local restrictions

Apply the [two-basis moment test](hit/README.md) with $k=2$,
using rows 3 and 4 for the two membership bits. Include (1) by
multiplying the first equation by up to two letters and tracing.
Adjoin both positive operators to the operators used in the Gram
and scalar inequalities. Positive semidefiniteness suffices since
the matrices with entries $\operatorname{Re}\operatorname{tr}(QXRY)$
are Gram matrices of $Q^{1/2}XR^{1/2}$ for self-adjoint letters.
The extra operators are expanded before bounding rounding errors.
No approximate solution is used in verification.

Let $o,l,c$ be the counts of retained omitted, single and double rays,
respectively. Set $u=l+c$ and use a subscript $i$ for counts in just
one of the three other covers. The [integer checker](hit/check.py) uses
the following tests, with files in [four](hit/four/). Each line gives
a necessary consequence.

| Test | Consequence |
|---|---|
| joint, ten, d5 | $1\le c\le5$ and $u\ge10$ |
| omitted, single, five | $o_i\ge2$, $l_i\ge2$, $o_i+l_i+c_i\ge5$ |
| allpairs | Between any distinct other covers $i,j$ there is a contact from a retained $L_3$ ray in $i$ to a retained $L_4$ ray in $j$. |
| oo | For each such pair $i,j$ there is a contact between their retained omitted rays. |
| s6d1 | If $o\le6$ then $c_i\ge2$ in every other cover. |
| s7d0u10 | If $o\le7$ and $c_i=0$ then $u\ge11$. |
| d0o3t4, d0o3l3, d0o3u12 | If also $o_i\ge3$ then $c\le3$, $l_i\le2$, $u\le11$. |

The two contact tests rule out zero trace between respective group
projections. In **allpairs** their codes are 1 and 6. It averages over
the identity and the simultaneous exchange of the two indicated covers
and the two missing labels. In **oo** their codes are 4 and 8. This
uses the mode fixing the first cover and allowing the other two covers
and both labels to interchange independently. The same mode is used
for single-cover counts. Tests involving only totals may also average
over all covers. There is no assumption of symmetry in the ray set.

Since $c\le5$, **s6d1** gives $o\ge7$. There is an additional consequence
that involves **two roots**. Take $y\in D_{34}$ in contact with $w$,
guaranteed by **joint**. In the two remaining covers the omitted
neighbours of $y$ include a pair in contact by **oo** at $y$. At
least one of those rays must miss $w$, or we have a transversal
hitting every blocker. Thus $w$ misses an omitted ray **outside both
their covers**. Every double needs at least eight omitted rays
outside its cover. Every cover contains at least two omitted rays
by **omitted**, since the doubles occur in at least two covers.
In particular $m\ge10$.

## Incidence enumeration

Use [ten_four.cpp](ten_four.cpp). The union is assumed KS, so the
[support test](support10/README.md) and [two-support bound](four_five.md)
permit at most six zeros in one other cover and at most ten in any
two. Each blocker has at least three nonempty pieces by Lemma 5.5.
Each piece has size at most six. No two blockers share more than eight
rays.

1. Choose the sizes of the six $D_{ij}$, from zero to eight. Each pair
   of complementary label sets is either active on both sides or empty
   by **joint**. Their sizes sum over all six to $m$. If $p=|D_{12}|>0$
   and $q=|D_{34}|$, the eligible non-omitted contacts at $w$ are
   $Y=L_3\cup L_4\cup D_{34}$, of size $20-m+p$. Indeed only the
   doubles with a label in each pair must be removed from the union
   of rows 3 and 4. Thus $m-p\le10$ and $m\le18$. The single counts
   are determined by the row sums. Keep the lexicographically least
   six-tuple under the 24 label orders. The code puts the inactive
   complementary pairs first and last in the six positions, which
   is possible by relabelling and required by lexicographic minimality.
2. Within each cover record the eleven counts for the omitted type,
   four single types and six double types. For a cover containing a
   member of $D_{12}$ there must be at least one $D_{34}$, ten members
   of $Y$, six members of $L_3\cup L_4$ and eight omissions outside
   the cover. For any cover with a member of $D_{12}$ outside it,
   there must be at least two members of $L_3\cup L_4$ and at least
   five of $Y\cup O$ inside. Apply these tests for every ordered
   complementary pair.
3. Match pairs of columns by complementary totals. Taking the four
   columns in sorted order loses only cover permutations. Within
   each cover put the rays of each type in consecutive positions.
   Test the piece counts and linear independence of the eight rows
   as in [dimension nine](nine.md). Hadamard bounds every minor by
   $10^4$, so the modular test is exact.

## Contact search

Use the [same closure and branching rules](nine.md#the-finite-check)
on 40 vertices, with the dimension-ten zero budgets. Additionally,
propagate the table at every double. If a lower count equals the number
of possible contacts, force all of them. If an upper count equals
the number already forced, remove all other possibilities. If just
one pair remains for **oo** or **allpairs**, force all three contacts
between the root and the endpoints and between the endpoints themselves.
For each possible opposite double in cover $i$ apply the two-root
omission rule. If no omission outside those two covers can be missed,
delete the contact. If the contact is forced, require at least one
such miss. Every remaining transversal hitting the four blockers has
to lose at least one contact. Both values are tested when a branch is
necessary. Any surviving branch stops the checker with an error.

## Reproduction

Run from the repository root. The first command checks the shared
certificates including all thirteen in `ks/hit/four/`.

```sh
python3 -I ks/hit/check.py
g++ -O3 -march=native -std=c++20 ks/ten_four.cpp -o /tmp/ten_four
/tmp/ten_four
```

| Active complementary pairs | Total profiles | Placements | All four blockers mixed | Contact searches |
|---:|---:|---:|---:|---:|
| 1 | 9 | 42,347 | 41,513 | 50 |
| 2 | 33 | 2,069 | 1,753 | 6 |
| 3 | 28 | 0 | 0 | 0 |

The mixed column requires three or more pieces in every blocker. The last
column counts systems after the first closure and independence tests.
No contact search leaves a surviving system.
