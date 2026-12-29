# Joint moment tests allowing all low-event patterns

The question is whether any positive (10,10,10) realization can satisfy
the [projected pair identities](25-projected-pairs.md) when events of
side degree one and two are allowed. The following three tests add
**necessary conditions**, with no assumed symmetry of a realization.
They work over ℝ or ℂ. The first uses the known degree restrictions
for ten-event contexts. The other two follow from Gram positivity.

The tests can be used separately. They do not prove that the combined
system is infeasible. A solution of a relaxation may mix different
combinatorial patterns and need not come from any single graph.

## Lifting the low-row deficit bounds into the pair averages

This layer applies to (10,10,10) and the uniform naming of contexts
used in [note 23](23-degree-moments.md). It consists entirely of
necessary linear conditions. The underlying moment equations already
include the identity ∑(1−9p_i)=1 in each context. We retain information
about which rows pay this cost. For example, averaging the triple
bound in [note 46](46-deficit.md) over all seven outside rows would
give only U(I) > 83/300, weaker than U(I) > 57/200 in
[note 40](40-low-mass.md), where U(I)=∑_{i∈I}(1−9p_i).

### Low patterns and their frequencies

For each row of context 0, mark its neighbourhood in each of contexts
1 and 2 as high (size at least three), an isolated pair, an edge of a
two-edge path, or a singleton. Here the paths are in the graph on the
target context formed by the two-element neighbourhoods. In the code
the four marks have values 0,1,2,3 in this order.

* [Theorems 3.93u](43-degree-two-path.md) and
  [3.93aj](72-disjoint-four.md) permit at most three pairs towards
  either side and at most one two-edge path there. At most five rows
  in the union are low by [Theorem 3.93an](83-opposite-triples.md).
* A triple containing a path meets every opposite path, and two such
  triples overlap in at least two rows by
  [Theorem 3.93ao](90-path-pair-against-triple.md).
* A singleton occurs in at most one direction at one event, and all
  other rows of its context have high marks by
  [Theorems 3.116ad](88-converging.md) and
  [3.116ag](92-leaf-caps.md).

These tests leave **95 multisets** σ of the two marks of a row
across one ordered context, including the empty low pattern and the two
singleton orientations. They are an outer approximation. No completed
incidence graph is required.

Write q_σ for the probability of σ and n_v for the multiplicity
of a mark pair v in σ, including v=(0,0). For each occupied v put

    d_{σ,v} = E[1_σ ∑_{i of type v} (1−9p_i)] / n_v.

Identify variables under simultaneous interchange of contexts 1,2.
There are 232 auxiliary scalars in total. Require

    q_σ ≥ 0,   ∑_σ q_σ = 1,   ∑_v n_v d_{σ,v} = q_σ.

The empty low pattern has frequency at most 2/3 by
[Theorem 3.93j](31-minimum-side-degree.md), and singleton patterns
together have frequency at most 1/3 by Theorem 3.116ad.

### Conditional deficits

With u_i=1−9p_i, all rows satisfy 0 ≤ u_i ≤ 41/44 by
[Theorem 3.94a](19-small-probabilities.md) and Lemma 1.1. A singleton
costs at least 16/25 by [Proposition 3.83](13-pair-reduction.md)
and a row of degree two on some side costs at
least 1/15. A (2,2) row costs at least 1/6 by the same
[sector argument](35-three-hall.md). Indeed the two neighbourhood
masses x,y in units of 9p are at most two and

    1/(9p_i) ≥ 1/x + 1/y + 1/(9−x−y) ≥ 6/5,

since the expression decreases in x,y over this range.

For each choice of two or three degree-two rows I towards the same
side and each other row z, apply the following bounds from notes 40
and 46, weakening strict inequalities.

| I | Lower bound |
|---|---|
| Two rows | U(I)+2u_z ≥ 1/4 |
| Two rows forming a path | U(I)+3u_z ≥ 9/25 |
| Three rows | U(I) ≥ 57/200 and U(I)+u_z ≥ 19/50 |

Multiply by the indicator of σ, average uniformly over the choices of
rows with the prescribed marks, and take expectations. This replaces
each u_i by the corresponding d_{σ,v} and each constant c by c q_σ.
Even when z has the same mark as a selected row, the averages of their
individual deficits coincide by sampling without replacement. A (2,2)
row participates in both directions but contributes just once to the
context total.

### Matching to the two-root model

Group same-context profiles by the ordered status of both roots
(degree 1, 2 or at least 3 on each side) and, wherever both degrees
are two, the common-neighbour count. Two pairs on the same side meet
precisely when both rows bear the path mark for that side. Thus the
two marks v,w specify this key for any distinct rows of those marks.

For each key, sum over all matching templates and ordered mark pairs
on the left, and over matching pair profiles on the right. With
N_{vw}=n_v(n_w−1_{v=w}), profile frequency r, and the first root's
unnormalized diagonal g_{11} in units of 10p, use

    ∑ N_{vw} q_σ      = 90 ∑ r,
    ∑ N_{vw} d_{σ,v}  = ∑ (90r − 81g_{11}).

The factor 90 counts ordered pairs of distinct rows. This step ties
the deficit distribution and path overlaps to the *same* two-root
frequencies that enter the Gram tests.

### Group variance

For each union S of the four nonsingleton statuses, up to reflection,
let m=|S|, t=∑_{i∈S}9p_i, F=∑_{i∈S}f_i, P=Π_1 F and Q=Π_2 F.
Use [u,v]=9 Re⟨u,v⟩. The vectors V_i=2Π_1 f_i+2Π_2 f_i−f_i
satisfy |V_i|²=9p_i by triangle freedom and [ψ,V_i]=27p_i.
The squared norm of their sum is t+8[P,Q]. Projection onto ψ
and the variance inequality give

    t² − t ≤ 8[P,Q] ≤ (m−1)t.

Replace the left side by its tangent at t=9m/10. After multiplying
by the indicator of σ and averaging, t contributes m q_σ−∑_{v∈S}n_v d_{σ,v}.
Sum over patterns. Since all same-row cross terms vanish,
the middle term contributes 648 times the sum over ordered distinct
profiles in S of the mixed projection entries in the pair model
(8 × 90 × 9/10). The names of the two other contexts may be
interchanged since real parts are used.

### Reproduction and error bound

The [layer](../search/degree30/budget.py) adds constraints with
`budget.apply(s)` after the two-root system has been built.
All auxiliary variables have modulus at most one. For tighter error
accounting group residual coefficients by canonical pattern. For each
pattern add the absolute coefficient of its frequency to the largest
absolute coefficient of any of its mean deficits. The maximum over
patterns bounds the total absolute contribution because the distinct mean
deficits of a pattern sum to at most its frequency, and the canonical
frequencies sum to at most one. `budget.cost(s, errors)` returns this
bound *before* scaling by nine in the wide verifier.

    python -S search/degree30/audit_budget.py

The [diagnostic](../search/degree30/audit_budget.py) independently
generates the 95 patterns by overlapping two lists. Rational fixtures
with nonuniform weights exercise the count, deficit and variance units.
Three negative controls violate different conditional bounds despite
having the correct total deficit. The fixtures test identities and
inequalities of this layer alone. They do not model realizations.

## Grouped Gram matrices with a second projection

Let the root i lie in A and let X,Y be B,C in either order. Write P_X
for the orthogonal projection onto the span of X and put

    S_X = ∑_{j∈X, j~i} f_j,      U_X = P_X f_i,
    T_X = P_Y S_X,              V_X = P_Y U_X.

Use the real Gram matrix of the nine vectors

    f_i, S_B, S_C, U_B, U_C, T_B, T_C, V_B, V_C.

All projections are taken in the original field. Multiply by 10 and
average with the indicator of the ordered degree pair d of i. The
average is unconditional, so a missing type yields a zero matrix.

The first five vectors are already available from same-context pairs.
The following identities determine most entries involving the other
four. Both S_X and U_X are supported on X-neighbours of i, so by
triangle freedom they are orthogonal to S_Y and U_Y. For W,Z taken
from S_X,U_X,

    P_Y W ⟂ f_i, S_Y, U_Y,
    ⟨P_Y W, Z⟩ = ⟨W, P_Y Z⟩ = ⟨P_Y W, P_Y Z⟩.

For example, ⟨P_Y W,f_i⟩ = ⟨W,U_Y⟩ = 0. In addition,

    ‖T_X‖² = ∑_{j∈X, j~i} ⟨S_X, P_Y f_j⟩,

available by summing the edge profiles with a partner in X. For the
remaining entries introduce auxiliary variables for the averaged real
inner products. Each has absolute value at most 10, since context sums
over subsets have norm at most one and projections are contractions.
In the symmetric model exchange B,C together with the two degree
coordinates. For equal coordinates this also identifies the exchanged
auxiliaries. Named contexts keep the two orientations separate.

Append three sets of grouped columns in **separate** PSD matrices.
Each group contributes the sum of f_j over its members. Groups in a
single context are mutually orthogonal and their squared norms are
the sums of the corresponding p_j.

* For partners j in A other than i, group by the pair of numbers of
  common neighbours in B,C. The focus option truncates each number at
  two. Append f_i separately. For W in S_X,U_X use
  ⟨P_Y W,f_j⟩ = ⟨W,P_Y f_j⟩ from the same-context pair table.
* For partners j in X, group by adjacency to i and the number of
  common Y-neighbours. Omit V_X, since the pair table lacks its product
  with f_j. The products with U_X,T_Y,V_Y equal those with f_i,S_Y,U_Y
  respectively because P_X f_j = f_j. For T_X use
  ⟨T_X,f_j⟩ = ⟨S_X,P_Y f_j⟩. This uses only projections onto the
  context different from both roots. Use this rule once for each X.

Sampling without replacement multiplies the same-context pair marks
by |A|−1 and the X-partner marks by |X|. Those factors are 9 and 10
in the ten-event model. In named contexts the X=C rows are read from
the view with B and C exchanged. Averaging over context orders permits
omitting the exchanged matrix when the root degree coordinates agree.

### Integer checks

Run `python -S search/degree30/audit_twice.py` with assertions enabled.
The test obtains the pair marks from the labelled data of audit_h33.py
or audit_minimum.py. It computes all nine vectors independently by
successive projections of Gaussian-integer coefficients, using the
square of the least common multiple of the diagonal masses to clear
denominators. It compares all entries in both grouping modes. The
physical controls also undergo exact PSD elimination.

| Control | Blocks per mode | Entries, full | Entries, focus |
|---|---:|---:|---:|
| H33, all six named orders | 18 | 2,102 | 2,102 |
| Refined H33, all six named orders | 78 | 10,758 | 10,712 |
| Indefinite complex data, averaged orders | 21 | 8,383 | 4,692 |

The last row tests the identities and symmetry identifications alone.
The first two use sizes (9,12,12) and (10,20,21) and impose none of
the restrictions specific to three ten-event contexts.

## Coupling the two source contexts through a common target

The projected pair tables give two additional positive semidefinite
matrices without any new variables. They require neither minimum side
degree three nor restrictions on which events have low degree.

Order the contexts A, B, C of a (10,10,10) instance. C is the target.
Classify each source i in X = A or B by its ordered degrees towards the
other source and then C. Classify each z in C by its ordered degrees
towards A and then B. Any fixed partition of the ordered degree pairs
works. For class d put

    S_{X,d} = ∑_{i∈X,d} ∑_{z∈C, z~i} f_z
    P_{X,d} = ∑_{i∈X,d} Π_C f_i
    F_{C,d} = ∑_{z∈C,d} f_z.

Here Π_C projects onto the span of C. Average the real Gram matrix of
all these vectors over all six orders of the contexts. A second matrix
uses S and F with f_z replaced by a unit coordinate e_z, divided by
10 after forming the Gram. Both matrices are PSD. The second tests
unweighted incidence counts. In the first, the projections are taken
in the original field before taking real parts.

Use the 10-scaled Gram marks of notes 23 and 25. For distinct roots i,j
in the sources, only their common C-cell T contributes to the four
entries for (S_i,P_i) against (S_j,P_j). With r the profile frequency
and g its averaged marked Gram, contribute

    [ g(T,T)   g(j,T) ]       and       |T| r
    [ g(i,T)   g(Π_T f_i, Π_T f_j) ]

to the two matrices. Multiply by 9 for a common source or 10 for opposite
sources. There are 90 or 100 ordered pairs respectively, and the marks
carry the factor ten. For i=j use the edge i~z in C, contributing

    [ g(z,z)   g(i,z) ]       and       r
    [ g(i,z)   e(i,z) ]

with multiplier 10. Here e is the edge projection energy of note 25
onto z. The first column also gives the entries against F for z's
class. The target classes are mutually orthogonal, with diagonal given
directly by one-root sums of g(z,z) or r. When using the edge table
the target appears first in the source degree list, so reverse that
list. If the source is B also reverse the target list.

The routine neighbour_sums.apply(s) appends these matrices to a built,
symmetric (10,10,10) Projected model. The default groups use up to five
classes. Pass part=lambda d: d for the full degree pairs. No projections
onto either root's context in an opposite-source profile are used.
Run `python -S search/degree30/audit_neighbour_sums.py` for a
direct integer comparison with labelled complex data. The test form is
indefinite and checks identities only.
