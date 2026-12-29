# The other neighbour of a singleton cannot have side degree two

**Proposition 3.116j (integer certificates).** Choose any maximal
triangle-free tripartite extension of a (10,10,10) support.
Let x in C see just b in B, and let b see precisely x,u in C.
Then u has at least **three** neighbours in A. In particular,
if x has five neighbours in A, then u has exactly three.
The result holds for real and complex rays in all dimensions.

## Reduction to ten tests

Use [Proposition 3.116i](58-leaf-gap.md) and its notation. Write
h=|N_A(x)|, so 5≤h≤8. Assume L=N_A(u)={y,z}. Both y,z see x,
since N_A(b)=A∖N_A(x) by maximality.

Fix x,u,b,y,z. The possible contact patterns with these five
events for one additional event are as follows.

| Context | Possible patterns |
|---|---|
| C | ∅, {y}, {z} |
| B | {u}, {y}, {z}, {y,z} |
| A | {x}, {b} |

Indeed, a member of V=C∖{x,u} misses b and cannot see both y,z
by the incomparability of its A-neighbourhood with that of u
([Proposition 3.92(d,e)](13-pair-reduction.md)). A member of
B∖{b} misses x. It sees neither y nor z if it sees u, and
must see at least one of them otherwise, since maximality
prevents adding its edge to u.

Write p,q for the counts of {y},{z} in V. Each is in [0,6]
because each event has at most eight neighbours in one other
context ([Theorem 3.93m](34-strict-total.md) and positivity).
The first six certificates rule out p=0,1,3,4,5,6 with q
and h unspecified. By relabelling this forces p=q=2. The
last four certificates then rule out all h, using the
multiplicity h−2 of the pattern {x} in A.

## Gram equations

Use the projected Gram construction of
[Theorem 3.93p](38-seven-leaf.md), here with five fixed events.
Use the state-weighted vectors f_i with sum ψ in each context,
[v,w]=9 Re ⟨v,w⟩ and t_i=[f_i,f_i]. Apply the complex projections
before taking real parts. Write Π_Y for projection onto context
Y and P_j for projection onto the ray j.

Take the Gram matrix on ψ, all five f_i, the two projections
Π_Y f_i onto the other contexts for each i, and P_j f_i for
each ordered contact (i,j) among the five. For each of the
nine patterns form a second table by adjoining one event w
with that pattern to the fixed list, using the same vector
labels and summing the Gram matrix over w in the pattern.
These tables are positive semidefinite. In the summed tables
only require positivity of the principal submatrix omitting
the P_j f_i with both i,j fixed. The weight of a table is
one for the original matrix and the multiplicity otherwise.

The following computations specify entries and linear equations
in the [checker](../search/degree30/verify_leaf_low.py).

* Products of different f vectors vanish without a contact.
  Projections onto events without a contact vanish too. For
  Π_Y f_i the support lies among the Y-neighbours of i. Allow
  an unknown remainder in Y unless the list is complete, as
  it is for x into B, u into A and b into C. Products of
  vectors with mutually orthogonal supports vanish.
* Use self-adjointness and idempotence, including Π_Y P_j=P_j
  when j is in Y. For instance [P_j f_i,f_k]=[f_i,P_j f_k].
  Also [Π_Y f_i,ψ]=t_i and [P_j f_i,ψ]=[f_i,f_j]. Projections
  from the same event onto the two other contexts are orthogonal
  by triangle freedom, even with either projection restricted
  to a single event. For adjacent i,k the projection of f_i
  into the third context is orthogonal to f_k.
* For a complete list, Π_Y f_i is the sum of the P_j f_i
  on it. Against a vector supported on a displayed part of a
  context, ψ can be replaced by the sum of f_j on that part.
* For each context Y, sum the pattern tables there on the fixed
  labels. This gives the original matrix times the number of
  additional events in Y. For a known multiplicity impose the
  analogous equality on the individual pattern table. Match
  the following sums against each fixed vector, combining the
  fixed entries with all pattern tables in Y. Here Z≠Y and i
  is a fixed event outside Y.

      ∑_{j∈Y} f_j       = ψ,       ∑_{j∈Y} Π_Z f_j = ψ,
      ∑_{j∈Y} P_j f_i   = Π_Y f_i, ∑_{j∈Y} P_i f_j = f_i.

Use the pointwise bounds of [Proposition 3.116g](52-leaf-four.md)
§2 in each table before summing. We have 3/44≤t_i≤1,
t_x≤9/25, t_b≤min(4t_x,708/1000), t_u≤14/15 by side degree
two, and mass at least n−1 for any n displayed events of a
context. For the omitted part use Cauchy–Schwarz. Indeed
W_i=2(Π_Y+Π_Z)f_i−f_i for the two other contexts has squared
norm t_i by triangle freedom and idempotence. The sum of W_i
over any context is 3ψ. For its displayed events S impose

    |3ψ−∑_{i∈S} W_i|² ≤ (10−|S|)(9−∑_{i∈S} t_i).

## Integer verification

Run the checker with [these data](../search/degree30/leaf_low.json.gz).

    python -S search/degree30/verify_leaf_low.py

Every variable has absolute value at most 81. Indeed each
vector has squared norm at most nine, each sum has at most
nine terms and each pattern weight is at most nine. Each
certificate combines exact Gram squares, nonnegative
multipliers of inequalities and unrestricted multipliers of
equalities to produce a nonnegative form c₀+∑e_i X_i.
The checker finds c₀+81∑|e_i|<0 in all ten tests. ∎

Numerical discovery used Clarabel on a relaxation with a common
diagonal shift in the Gram matrices and scaled additive shifts
in the inequalities. The proof uses integer arithmetic only.
