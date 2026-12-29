# A 31-edge pair without four-cycles

**Proposition 3.22f (computer-assisted).** Suppose two positive ten-event
contexts have degree sequence (3⁹,4) on each side of their actual
nonorthogonality graph. Then this pair contains a four-cycle. The
third context can have any size. The result holds over ℝ or ℂ in
every dimension.

We first describe an integer certificate, an alternative form of
[Proposition 3.52](13-pair-reduction.md). We then reduce the proof to
five small configurations of cycles and paths.

## A dual on the two contexts

Let H denote the pair support. Seek a symmetric 20-by-20 matrix D with
zero diagonal and D_ab=−20 on every edge of H. Require D to be positive
semidefinite on each of the following subspaces.

1. Vectors that sum to zero separately on A and B.
2. For each maximal zero rectangle U×V of H with U,V nonempty, vectors
   supported on U∪V whose sum on U equals their sum on V.

Such a D is impossible in a realization. Indeed take the Gram matrix W
of the state-weighted vectors f_i in A and B. These sum to ψ on each
side, so tr(DW)=−40. But project the f_i onto the orthogonal complement
of the third context span. Their Gram matrix contributes nonnegatively
since the projected sums are zero. Each third-context unit vector z
also contributes nonnegatively. The coefficients ⟨z,f_i⟩ have equal
sums on A and B, and their support lies in a zero rectangle by triangle
freedom. If one side is empty the sum is zero on both sides. Real D
applies also to complex coefficients by separating real and imaginary
parts. The contributions add to tr(DW), giving a contradiction.

## Five configurations

Assume no four-cycle. Call the two degree-four vertices the roots and
delete both roots and all their neighbours to form the residual graph.

**Adjacent roots.** The three other neighbours on each side each
attach to two residual vertices. On either side these pairs are
disjoint and partition the six residual vertices, by the absence of
four-cycles. Thus the residual graph is 2-regular, hence C₁₂ or two
copies of C₆. No paired vertices share a residual neighbour.

* On C₁₂ the six vertices of one side form a hexagon in cyclic order.
  A pairing uses only distances two and three. Counting the two parity
  classes shows that either all pairs are diameters or exactly one is,
  and in the latter case the remaining pairs are forced. Interchanging
  sides if necessary, taking one diameter in a one-diameter pairing to
  the first position by rotation, leaves the cases (all,all), (all,one)
  and (one,one) with three possible choices of the second diameter.
* On two C₆'s each pair joins different cycles. Fix the pairing on
  one side by permuting the three vertices on that side in the second
  cycle, which always extends to a cycle automorphism. This leaves six
  bijections for the other pairing.

**Nonadjacent roots.** The four neighbours on each side have a
matching between them, since a repeated endpoint would form a
four-cycle through a root. If its size is t, they have 8−t attachments
to the five residual vertices on the other side. The attachments have
distinct endpoints for the same reason. Thus t=3 or 4.

* For t=3 all residual vertices have degree two, giving C₁₀.
  The unmatched neighbour on each side attaches to a nonconsecutive
  pair in the cyclic order of the five vertices on the opposite side.
  Fix one pair by rotation. There are five choices on the other side.
  The remaining triples are joined by a bijection via the three
  matched edges, avoiding any pair already adjacent in the residual
  graph, since that would close a four-cycle.
* For t=4 the residual degrees on each side are 3,2,2,2,2. The graph
  is connected, since two components would require at least twelve
  vertices by minimum degree two and girth at least six. Suppressing
  the degree-two vertices gives three paths between the degree-three
  vertices or two disjoint cycles joined by a path. The latter again
  needs twelve vertices. The three paths have odd lengths summing to
  eleven and each two sum to at least six. Thus the lengths are
  (1,5,5) or (3,3,5). As before, match the four degree-two vertices
  on either side by a bijection avoiding residual edges.

## Verification

Run [`python search/reflected_31.py`](../search/reflected_31.py) with NumPy, SciPy and Clarabel. The five configurations
above give 5,6,8,5,6 cases respectively, allowing some isomorphic
repetitions. Only the local pairings and bijections need be varied.

For each resulting H, the checker starts from all B vertices and
successively allows deleting the neighbours of each A vertex. This
gives every possible right side of a maximal zero rectangle. Take all
compatible A vertices as the left side. For the first subspace the
checker uses differences against one reference vertex on each side.
For a rectangle it uses differences within U against a reference in U
and sums of that reference and each vertex of V.

Clarabel proposes the free coefficients. The checker fixes the
diagonal and edge values exactly and verifies using integers alone
that D is positive definite on each indicated subspace, by testing
all leading principal minors in the given basis. All thirty cases
satisfy the dual conditions. ∎
