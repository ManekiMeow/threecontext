# Excluding the two disjoint triples

**Theorem 3.116l (integer certificates).** In a (10,10,10) realization
let x in C see only b in B. If b has four neighbours in C,
then it has exactly **three** neighbours in A. All three of
these contacts are actual. This holds over
ℝ or ℂ in all dimensions, including in every triangle-free
extension satisfying the hypotheses.

The [reverse-degree bound](36-leaf.md) and
[Proposition 3.116h](54-four-four.md) leave only two or three
neighbours in A. Excluding two will also prove actuality. Indeed
one could delete an added b–A edge while keeping all the stated
C–B contacts.

Suppose there are two. Use the notation of
[Proposition 3.116k](62-reverse-partition.md). Write J={a,c} and
put R₁=N_C(a), R₂=N_C(c). Then S, R₁ and R₂ partition the nine
nonleaf rows into three triples. We can complete x to H and then
take a maximal triangle-free extension. No further edge at x
is possible by [Theorem 3.93m](34-strict-total.md). The four
C-neighbours of b remain unchanged since every row of R meets J,
and its two A-neighbours remain unchanged since x sees H. The
partition persists.

Use the same split projected Gram matrices as in the
[partition proof](62-reverse-partition.md), with p=q=3.
In particular S, R₁, R₂ are groups 0,1,2 with vector sums
X₀,X₁,X₂. Write X₃=f_x. For a column α, let d_i be the number
of neighbours in group i for i=0,1,2. Retain the scaling
[v,w]=9 Re ⟨v,w⟩ and t_y=[f_y,f_y]. All projections are
complex orthogonal projections before taking real parts.

## Reflecting a row and contracting its partners

At a column α in A or B denote the other context in this pair
by O. Apply the reflection 2Π_O−I to all ten vectors f_y
in C. They remain orthogonal. Their squared norms are at most
one, with the sharper bound 9/25 at x. Thus

    ∑_{y≠x} |P_α(2Π_O−I) f_y|² + (25/9)|P_α(2Π_O−I) f_x|² ≤ 1

by Bessel on the ray α. In each summand the two projected
terms cannot both be nonzero by triangle freedom. This gives
the inequalities in `strengthen` using E_i+4F_i in the notation
of [§5 of the reverse-degree proof](51-reverse-limit.md).

Set L=Π_A−Π_B, a contraction since −I≤L≤I. Modify the simultaneous
partner test of §4 of the same proof. At each row y use the original
list F,W_y, the partner sums indexed by group and pair flags, and
two more singletons f_y and f_x among the partner sums. Write V for
the resulting list of sums, which are mutually orthogonal. Keep the
Gram matrices on F,W_y and on V. In the block between them replace
each [u,v] by [u,Lv]. This remains positive semidefinite by
Cauchy and contraction, since

    |u|² + 2[u,Lv] + |v|² = |u+Lv|² + |v|² − |Lv|² ≥ 0.

The additional entries use just the two projections already present
for each row. This gives `difference` upon summing over y in each
group.

## Projecting the two J-columns through B

Use the four extra vectors

    f_a,  P_a f_b,  f_c,  P_c f_b.

Their entries in the aggregate Gram matrix of §4 are available
since, for example, summing K(E_J(y)) and Π_{E_J(y)} f_b over
R₁ gives three times f_a and P_a f_b respectively.

For α in D the two vectors associated with a have zero
projection onto α if d₁>0, by triangle freedom. Otherwise α
sees a by maximality. Likewise d₂=0 detects adjacency to c.
For each D profile add the allowed projections of the four
vectors to the table of §5, which already uses P_α X_i and
P_α Π_A X_i. Keep the column sum identity against the new
vectors and use |P_α f_a|²+|P_α f_c|²≤1. A projection omitted
from the positive semidefinite block is redundant by

    ∑_i P_α X_i = f_α = ∑_i P_α Π_A X_i.

For each of a,c the number of adjacent D-columns is at most
five by the total degree bound and at least one by the actual
witnesses in the partition proof. Those adjacent to a see at
least three rows of R₂ counting multiplicity, and likewise
with c and R₁ interchanged.

For α=b retain the projections of the four extra vectors,
f_b, P_b f_x, Π_A X₁ and Π_A X₂. The projections of X₁ and X₂
vanish, the projection of X₀ equals f_b−P_b f_x, and those of
Π_A X₀ and Π_A X₃ vanish since both lie in H. Impose

    ∑_i P_b Π_A X_i = f_b = P_b(f_a+f_c).

Entries against f_b and P_b f_x are known from the original
Gram matrix. For the whole context B subtract the new projected
Gram matrices from the Gram on the X_i, the Π_A X_i and the four
extra vectors. This difference is positive semidefinite. Its
analogous entries between the four vectors and any of

    ψ, f_b, P_b f_x, Π_D X_i, P_b X_i, ∑_{y in i} K(E_D(y))

are zero since the latter vectors lie in B. The last vector
has projection d_i f_α at each α in D and zero projection at b.
This gives `opposite`. For the new scalar variables in this test
the bound nine in absolute value suffices. They are Gram entries
of projections of vectors of norm at most three, summed over
distinct columns.

## The integer cuts

For a column write k=d₀+d₁+d₂. In D this is its full degree
towards C. In H the full degree is k+1. As in
[Proposition 3.116h](54-four-four.md), test the following
patterns successively by adding the corresponding column
count minus one to the nonnegative forms. After each exclusion
remove the pattern from the table. A dash leaves a count free.

| Column | k | d₀ | d₁ |
|---|---:|---:|---:|
| D | 1 | — | — |
| H | 1 | — | — |
| D | 8 | — | — |
| D | 7 | — | — |
| H | 7 | — | — |
| D | 6 | — | — |
| H | 6 | — | — |
| D | 5 | 3 | — |
| D | 5 | 0 | — |
| H | 5 | 3 | — |
| H | 5 | 1 | — |
| H | 5 | 0 | — |
| D | 5 | 2 | 0 |
| D | 5 | 2 | 1 |
| D | 5 | 1 | — |
| H | 5 | — | — |

Each test specifying d₁ also excludes the pattern with d₁ and
d₂ interchanged, by exchanging a,c. Earlier exclusions are
invariant under this exchange. This symmetry of the statement
requires no symmetry of the support. The final test after all
16 exclusions has 2≤k≤4 throughout H and D. It yields the
final contradiction.

Run the [checker](../search/degree30/verify_four_balanced.py)
with the [integer data](../search/degree30/four_balanced.json.gz).

    python -S search/degree30/verify_four_balanced.py

Use the absolute variable bounds in §6 of the reverse-degree
proof and the bound above for the two new kinds of variables.
All 17 integer upper bounds are strictly negative. ∎

**Further consequences.** Now take J=N_A(b) of size three and
H=A∖J of size seven. Still write S=N_C(b)∖{x}, R=C∖({x}∪S)
and D=B∖{b}. Then the following witnesses are actual.

* Every member of R sees a member of J. Otherwise, keeping just
  the actual support and the stated contacts at b, one could
  join it to b, contradicting [Theorem 3.116f](51-reverse-limit.md).
* Every member of H sees x or a member of S. Otherwise one could
  similarly join it to b in violation of
  [Proposition 3.116h](54-four-four.md).
* Every member of D sees a member of H. Otherwise complete x to H
  starting from the actual support with the stated contacts at b,
  and join x to this member of D. This gives a (7,2) event with a
  B-neighbour seeing three A-columns, contrary to
  [Theorem 3.93ab](53-nested-seven.md).
