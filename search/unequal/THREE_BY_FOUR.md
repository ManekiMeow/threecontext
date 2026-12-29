# Complete three-by-four rectangles in two tens

In two positive ten-event contexts, suppose three A-events see the
same four B-events. The result below presumes the [exclusion](COMMON.md) of a
complete three-by-five rectangle, so the common list has size exactly
four. It applies to actual supports and triangle-free extensions, over
either field, for all probabilities and ambient dimensions.

**Restriction.** Of the six other B-events, each sees at most one of
the three marks. The counts seeing the individual marks are either
(2,2,2) or (2,2,1), up to permutation. In particular at least two of
the three A-events have degree six. The last section excludes both patterns when the third context has size eleven.

## A projected Gram argument

Let $f_i$ denote the state-weighted event vectors and $P_A,P_B,P_C$
the full projections. For a sum $f$ of $m$ event vectors in a single
context, write $t$ for its projection onto the other ten and $c$ for
its projection onto the third context. Take real parts in all products.
Then

$$
8(t,c)\le(m-1)\|f\|^2,\qquad \|f\|^2\le m\|\psi\|^2/9.
$$

Indeed $2t+2c-f$ has squared norm $\|f\|^2+8(t,c)$. For an individual
event $(t,c)=0$ by triangle freedom. Summing those individual vectors
and applying Cauchy proves the first inequality. The second follows
from the individual probability cap.

Group the B-events by the exact subset of the three marked events
that they meet. Take the Gram matrix of the state and the triples
$(f,t,c)$ for each mark and each nonempty B-group. A group of positive
size meeting no marks is included. Only the marked rows of A are
individualized. Use these conditions.

* The sums of all B-groups, of their $t$ vectors, and of their $c$
  vectors are all the state. The checker sets the three squared
  distances to zero.
* Within each side, distinct $f$ vectors are orthogonal. Their squared
  norms and state products agree. State products stay fixed under
  either projection. Projection identities are $(t_i,t_j)=(f_i,t_j)$,
  and likewise for $c$.
* For a marked row and a B-group,
  $(f_i,f_j)=(t_i,f_j)=(f_i,t_j)$ and
  $(c_i,c_j)=(f_i,c_j)=(c_i,f_j)$. When the group meets the mark,
  $(c_i,f_j)=0$ since they cannot share any neighbor in C.
  Otherwise $(f_i,f_j)=0$.
* Impose the two displayed inequalities on each triple, with equality
  in the first one for single events. Also impose them on the seven
  remaining A-events together, whose triple equals the state in each
  slot minus the sum of the three marks in that slot.

## Certificates

The [checker](three_by_four.py) assigns each of the six remaining
B-events a mask from 0 through 6, up to permutations of the marks
and of the six columns. Identical marked lists would admit a merger
to a nine-event context opposite a ten and are excluded by the
[nine-event bound](../audit30/input/inputs.md). This leaves 168
profiles. Apart from the two listed above, every profile has an
[integer certificate](three_by_four.json.gz). These are local count
profiles. They involve no enumeration of the other seven rows.

Each equality has an arbitrary integer coefficient. Each nonnegative
expression has a nonpositive integer coefficient. The combined
quadratic form is positive definite by integer elimination, a
contradiction since the state is nonzero. The factors of two in the
checker symmetrize the products. Run
`python3 -B -S three_by_four.py`. Optional regeneration with
`python3 -B three_by_four.py --generate` uses NumPy, SciPy and Clarabel.

## Five distinct masks in the third context

Write $X$ for the three marked rows and $Y$ for the four common columns.
Each C-event also has a mask, the exact subset of $X$ it meets.
**All three singleton masks and at least two of the three two-element
masks occur.** In particular C contains at least five neighbors of
$X$. In $(10,10,11)$ the [expansion bound](SHIFTED_HALL.md) also
gives at least five C-neighbors of $Y$, disjoint by triangle freedom.
At most one C-event can miss both sets.

For this step use the same projected Gram matrix as above. For each
permitted nonempty mask $M$ let $P_M$ be the orthogonal projection
onto the C-events of that exact mask. Enlarge the matrix by the
vectors
$$
P_M\psi,\qquad P_M f_i\quad(i\in M).
$$
Include the following constraints.

* Different masks are orthogonal. The projections of each marked row
  sum to $P_C f_i$.
* Against any of the added vectors for $M$, the state and the three
  marks have the same products as their $P_M$ projections. A mark outside
  $M$ has zero projection.
* Against each added vector a B-group sum has the same product as
  its full C-projection. When the B-group mask intersects $M$, this
  product vanishes by triangle freedom.

These conditions allow an unused mask through zero projections.
Number the marks by the bits 1, 2 and 4, with the first two having
two private columns each. In both profiles those two marks can be
exchanged. Thus to test a missing singleton it suffices to omit mask
1 or 4, and to test two missing doubletons it suffices to omit masks
3 and 5, or 5 and 6. These four tests on each profile give eight
[integer certificates](three_by_four_masks.json.gz). Run
`python3 -B -S three_by_four_masks.py` for the
[verification](three_by_four_masks.py).

## Closing the case of eleven

**Result.** In $(10,10,11)$ there is no complete three-by-four rectangle
between the tens, even in a triangle-free extension.

The five distinct masks in C just proved require at least five events.
There can be at most six such events in C, since the four common
columns have at least five C-neighbors, all with empty mask. Thus their
positive masks consist of 1, 2 and 4, two distinct members of
$\{3,5,6\}$, and at most one optional mask in the range 1 through 7.
Repetitions are permitted. Up to permutation of marks with the same
private count, there are six such multisets for the private counts
(2,2,2) and thirteen for (2,2,1).

For each multiset take the projected Gram system of the first section.
For this test append a triple
$(z,P_Az,P_Bz)$ for each C-cell sum $z$, with the empty-mask triple
equal to the state in each slot minus the other triples. Its size is
eleven minus the multiset length. Use the same norm, state and
projection conditions for these C-groups as for the B-groups. In
particular, when the cell has one member, $(P_Az,P_Bz)=0$ exactly.
Against each marked row the same edge and nonedge rules apply with B,C
interchanged. Between a B-group sum $y$ and a C-group sum $z$ use

$$
(y,z)=(P_Cy,z)=(y,P_Bz),\qquad
(P_Ay,P_Az)=(P_Ay,z)=(y,P_Az).
$$

If the two masks intersect, $(y,z)=0$ by triangle freedom. This
argument makes no assumption on inner products between groups with
disjoint masks.

All 19 cases have [integer certificates](three_by_four_eleven.json.gz)
verified by [the same definiteness test](three_by_four_eleven.py).
To check all three stages, run

```sh
python3 -B -S three_by_four.py
python3 -B -S three_by_four_masks.py
python3 -B -S three_by_four_eleven.py
```
