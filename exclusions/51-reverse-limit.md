# A singleton forces at most four neighbours in reverse

**Theorem 3.116f (integer certificates).** In a (10,10,10) GHZ
realization let x in C see only b in B. Then b has **at most
four neighbours in C**. This holds over ℝ or ℂ in all dimensions,
for the actual support and in every triangle-free extension
in which x still sees only b in B.

The key is to retain x and b when examining **two more rows** of C.
Separate the A-columns that can see x from those that see b. The
resulting pair matrices must use one common table of projected
inner products at the columns. For each fixed first row, all its
partners also face a single simultaneous projection constraint in C.

## 1. Reduction to eleven cases

By [Proposition 3.116c](36-leaf.md) it suffices to exclude five
neighbours in reverse. Write

    S = N_C(b) ∖ {x},     R = C ∖ ({x} ∪ S),     |S|=4, |R|=5,
    J = N_A(b),          H = A ∖ J,             D = B ∖ {b}.

Then h=|H| is seven or eight. Add edges from x to all of H.
This preserves triangle freedom. Each row of S misses J and sees
a proper subset of H by [Proposition 3.14](04-support-structure.md).
Each row of R meets J, since otherwise it could be joined to b
in contradiction with Proposition 3.116c.

For h=7 use the two groups S,R. For h=8 write J={a,c} and
split R by its three possible nonempty neighbourhoods in J.

| Neighbours in J | Number in R |
|---|---:|
| a only | p |
| c only | q |
| both | 5−p−q |

Omit empty groups. Exchange a,c so p≤q. Their C-neighbourhoods
are distinct by Proposition 3.14 and each is nonempty. Thus
1≤q≤4 and p+q≤5, giving ten cases. These are counts of a
two-column incidence pattern. They assume no symmetry of the
other neighbourhoods or of the realization.

The other nine rows have these side degrees by
[Proposition 3.116e](48-reverse-five.md).

| Group | A | B |
|---|---:|---:|
| S | 2–4 | 4–5 |
| R or a subgroup of R | 2–5 | 3–4 |

## 2. A table at each column

Use the notation of [the forest proof](37-forest.md). The vectors
f sum to ψ in each context, [v,w]=9 Re ⟨v,w⟩ and |v|²=[v,v].
Write t_z=|f_z|². All projections precede taking real parts.

For a set E of events of one context let K(E) be their vector
sum and Π_E their orthogonal projector. For a single column α
write P_α for the ray projector. Let the groups of §1 have
sizes n_i and vector sums X_i. Append one last group {x} to
these definitions when forming the column table.

Group the columns by T in H,J,D,{b} and by their numbers d_i
of neighbours in each row group. The last count equals one
in H and {b}, zero elsewhere. Column b sees every row of S
and no row of R. Columns in J miss S. In the split cases of
§1 their counts are known exactly. Columns in H cannot see x
alone by [Proposition 3.116b](20-single-neighbour.md).
Every column sees between one and eight rows.

In each class sum the following over its columns α.

* The count and the real Gram matrix of V_i=P_α X_i, adding
  P_α f_b when T=J. Here ∑ V_i=f_α, so this gives the column
  mass and all entries [f_α,X_i].
* The energies E_i=∑_{y in i}|P_α f_y|². Use d_i E_i≥|V_i|²
  by Cauchy, with equality E_i=|V_i|² for d_i≤1.
  Also ∑ E_i≤1 since each row mass is at most one and the
  row rays are orthogonal.

Use 3/44≤t_α≤1 by [Theorem 3.94a](19-small-probabilities.md).
For one or two neighbours use t_α≤9/25 or t_α≤14/15 as in
[the earlier leaf proof](36-leaf.md). For k neighbours other
than x, their combined mass is at least k−t_x, since all nine
nonleaf rows have total deficit t_x≤9/25. Thus the mass of
all neighbours is at least l/25 where l=25k for a column seeing
x and l=25k−9 otherwise. When l>75 apply the decreasing part
of the [sector bound](04-support-structure.md),

    25(225+3l)t_α ≤ l(225−l).

## 3. Pair matrices

Take distinct rows y,z other than x. Group ordered pairs by
their two group indices i,j, retaining i≤j, and by whether
they share a neighbour separately in H, J and D. The J flag
is redundant when the J-neighbourhoods are specified. For each
pair split each T further into cells E by the two adjacency
bits to y,z. Use these vectors in one Gram matrix.

* Start with ψ,f_x,f_y,f_z.
* In each cell use K(E) and Π_E f_u for each u among x,y,z
  seeing the cell. For cells in J use Π_E f_b as well.
  The cell {b} supplies f_b as its sum.

The unused cell of D, adjacent to neither y nor z, needs no
vectors. Drop one J cell sum after imposing ∑_{E in A} K(E)=ψ.
The checker sums these Gram matrices over the given pair class.

Distinct cells on the same side are orthogonal. Across A and B
two cells with a common adjacent row are orthogonal by triangle
freedom. For a row u the projection in a cell it misses is zero.
Against any vector in the cell, f_u gives the same entry as
its projection there. The same holds for f_b against A cells,
and ψ gives the same entry as K(E). Each row's entries with
the cell sums on either side add to its mass, as do the entries
of b on A. The checker leaves the remaining cross entries free.

The count m and mass t of any cell satisfy m−1≤t≤m and
44t≥3m. Use the fixed sizes of H,J,D and the neighbourhood
conditions of §1. Further constraints used are as follows.

* The masses of x,y,z add to at least two by the cap on
  the other seven rows. A pair with no common column on
  either side satisfies 9t_y+t_z≤9 and its reverse by
  [Proposition 3.93(a)](13-pair-reduction.md).
* Both y and z have a private neighbour on each side by
  [Proposition 3.92(d,e)](13-pair-reduction.md). Their D-union
  has size at least four by [Theorem 3.93q](39-leaf-triples.md)
  applied to x,y,z. Each has total degree at most nine by
  [Theorem 3.93m](34-strict-total.md).
* The nine rows together have at least 25 A-neighbours
  counting multiplicity, since at most two of them can have
  degree two by [Theorem 3.93x](46-deficit.md).

### Matching the column table

Sum over the pair flags at fixed i,j. There are n_i(n_j−δ)
pairs with δ=1 for i=j and zero otherwise. To count the cell
entries through a column α, let a equal d_i or n_i−d_i according
as the first cell bit is one or zero. Define c from j by the
second bit. Put e=δ if the two bits agree and zero otherwise.

* The multiplicity of the column is a(c−e). This applies to
  the cell count and to all entries using only the cell sum
  and projections of x or b.
* For an entry involving a projection of y but no z, sum
  the projections over y to obtain V_i, then multiply by c−e.
  For the squared norm use E_i instead. Exchange the roles
  for z, with multiplier a−e.
* For the two projected rows in a common cell use
  [V_i,V_j]−δ E_i.

These identities give exactly the linear equations in
`whole` for the entries within a cell.

## 4. Simultaneous sums and partners

Write E_T(y) for the neighbours of y in T. Form a fixed list F

    ψ, f_x, f_b, K(H), Π_H f_x, Π_J f_b, P_b f_x

and the following ten-vector list W_y

    f_y,
    K(E_H(y)), Π_{E_H(y)} f_y, Π_{E_H(y)} f_x,
    K(E_J(y)), Π_{E_J(y)} f_y, Π_{E_J(y)} f_b,
    K(E_D(y)), Π_{E_D(y)} f_y, P_b f_y.

Each pair matrix gives entries on F,W_y,W_z by summing cells.
At fixed i,j, after summing the flags, entries on F alone
repeat n_i(n_j−δ) times. Entries involving y but no z repeat
n_j−δ times for each y. Equate different expressions for these
same sums. This gives two more types of positive semidefinite
matrices, up to a common integer factor clearing denominators.

1. Use F and ∑_{y in i} W_y for each group i. Diagonal group
   blocks include both equal and distinct pairs. Use the
   identities ∑_{y in C} f_y=ψ and
   ∑_{y in C} Π_T f_y=K(T), then take a principal submatrix.
2. For each y in group i start with F,W_y. Partition the
   other nonleaf rows z by group and pair flags, appending
   the sum of f_z in each part. These appended vectors are
   orthogonal. Their squared norms are sums of t_z. Their
   entries with F,W_y are sums of the pair entries. Sum the
   resulting matrices over y in i. This is the simultaneous
   partner test in `bes`.

## 5. Projecting through the opposite context

Return to the table of §2. For α in A or B let O denote the
other one of these two contexts. Add to the projected list

    Q_i = P_α Π_O X_i.

The Q_i sum to f_α. Each neighbour of α in C has zero
contribution by triangle freedom, so Q_i vanishes if d_i=n_i.
For all other i include the sum of individual energies
F_i=∑_{y in i}|P_α Π_O f_y|². As before use
(n_i−d_i)F_i≥|Q_i|² and equality F_i=|Q_i|² if n_i−d_i≤1.

Record the masses M_i and N_i of the neighbours and
non-neighbours of α in each row group. Their total is nine.
A set of k nonleaf rows has mass between k−9/25 and k,
also for the union across groups. Use the bounds on t_x
from §§2–3. One more Gram matrix uses

    2(Π_C+Π_O) f_α − f_α

and all the corresponding neighbour and non-neighbour sums
in C. The first vector has squared norm t_α by triangle
freedom. Its entries with those sums are [f_α,V_i] and
2[f_α,Q_i] respectively. Sum the matrix over columns of
the indicated class.

For each T the total of M_i+N_i over columns is |T| times
the group mass. To match Q_i to §4, use

    ∑_{α in T} [P_α v, Q_i] = [Π_T v, Π_O X_i].

Take v=ψ, X_j, x's vector when T=H or {b}, and b's vector
when T=J. Likewise summing d_j[f_α,Q_i] gives the entry
of ∑_{y in j} K(E_T(y)) against Π_O X_i. For a whole side
Y=A or B the Gram matrix of the Π_O X_i minus the sum of
the Q_i Gram matrices over α in Y is positive semidefinite
by projection contraction.

Finally let U=2Π_O−I, a reflection. For an individual row
the projections P_α f_y and P_α Π_O f_y cannot both be
nonzero. Thus, writing t_i for the group mass,

    ∑_{y in i} |(I−Π_Y) U f_y|² = t_i − ∑_{α in Y} (E_i+4F_i).

Cauchy gives n_i times this expression at least
t_i−∑_{α in Y}|2Q_i−V_i|². This gives the last inequalities
in `col`.

## 6. Integer verification

The [checker](../search/degree30/verify_reverse_limit.py)
and [integer data](../search/degree30/reverse_limit.json.gz)
use the convention of [Theorem 3.93c](23-degree-moments.md).
An integer combination of nonnegative forms, zero forms
and positive semidefinite Gram matrices is nonnegative.
Write its coefficients as a constant c and a residual r_j
per variable. The checker bounds it above by

    c + ∑_j |r_j| b_j

with the following bounds b_j on the absolute variable values.

* Column counts are at most |T|. A sum of projected Gram
  entries through distinct columns is bounded by the product
  of the original norms by orthogonality and Cauchy. Group
  squared norms are at most their sizes, and the same bounds
  hold for sums of individual energies. Each M_i or N_i
  contributes at most the corresponding number of rows
  times |T| after summation.
* For a pair class multiply the per-pair bound by
  n_i(n_j−δ). Counts in a cell are at most |T|. Every
  projected individual vector has norm at most one and each
  cell sum has norm at most three, with squared norm at most
  |T|. Bound every entry by the product of the norm bounds.

All eleven upper bounds are strictly negative. This excludes
reverse degree five. ∎

    python -S search/degree30/verify_reverse_limit.py
    python -S search/degree30/audit_reverse_limit.py

The second command checks the equalities and Gram entries on
[synthetic Hermitian examples](../search/degree30/audit_reverse_limit.py)
with Gaussian-integer arithmetic. These indefinite examples
test the algebra only.

Numerical discovery used `generate_projections.select_equations`
and a common slack ε on the scaled nonnegative rows and the
diagonal of every Gram matrix. Minimize ε with `generate.solve`
using refinement. Apply `generate.round_dual` with denominator
10¹⁴ and restore zeros at the omitted equations. Only the exact
integer checks certify exclusion.
