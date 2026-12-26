# At most one two-edge path

**Theorem 3.93ae (integer certificate).** Between two positive ten-event
contexts C,B, the degree-two neighbourhoods in the direction C to B
can contain **at most one two-edge path**. The result holds in any
dimension over ℝ or ℂ with no size restriction on A, and also in
triangle-free extensions of the actual support.

Suppose two disjoint paths occur. Write D for their four rows and
U for the six columns. In order, the four neighbourhoods are

    {1,2}, {2,3}, {4,5}, {5,6}.

By [Theorem 3.93ad](56-five-low.md) and
[Theorem 3.93w](45-leaf-edge.md), each row in W=C∖D sees at
least three B-columns. We retain all six rows of W through a
single marked row w, **averaging over its six possible identities**.

## 1. Local Gram matrices

Use the [forest notation](37-forest.md). For each w, permute the
paths and reverse them as needed to put the contacts of w on U in
canonical form. On one path the bit code, adding weights 1,2,4, has
six possible values up to reversal,

    0, 1, 2, 3, 5, 7.

Order the paths so the second code is no larger than the first.
This gives 21 masks, including ones seeing a whole pair.

For each mask M let G_M be the sum over its marked rows, divided by
six, of the forest Gram matrices on D,w and U. Append to each the
sum z of the unlisted B-neighbours of w, using the
[same inner products](50-path-cover.md) as in the two-edge witness
bound. Impose all five row equations, including z in the equation at
w, and no column equation. Use D₅≤0 for the five undisplayed rows
and the analogous variance inequality in B for B∖U. Use t_i≤1 and

    max(0,2−|M|) ≤ |z|² ≤ 4,        |z|² + ∑_{j in U} t_j ≤ 9,

where |M| counts contacts on U. Indeed at least 3−|M| unlisted
neighbours are required, and their total deficit is at most one.
The sum of the 21 state entries is nine.

For each of f_w,P_w,T_w take the inner product of

    6 f_w + ∑_{i in D} f_i − ψ

or its P- or T-projection with ψ and each of the following sums.
Sum f_i, P_i or T_i over the four rows, the four end columns, or
the two middle columns. All these anchors are invariant under the
path relabellings. The resulting inner products sum to zero over the
masks, since the four rows and the six choices for w exhaust C.

## 2. Projecting the fixed labels back onto C

Keep the following labels L:

    ψ,  f_j and P_j for j in U,   P_i and T_i for i in D.

Let L_y be the ray projector at a row y. Use one more matrix H_M per
mask, the same average as G_M after applying L_w to the labels L.

* The state row of H_M is the f_w row of G_M since L_w ψ=f_w.
* A column j contributes only f_j on a contact and only P_j
  on a non-contact, by orthogonality and triangle freedom.
* T_i vanishes under L_w when w and i have disjoint B-neighbourhoods.
* The sum of projected squared norms of f_j is at most one per w.
  For each of the three lists (P_j), (P_i), (T_i) the bound is 1/4.

For the last assertion let e be an ordinary unit vector on the
ray of w and Π the context projector defining the list. Every
original ray that can contribute is orthogonal to e. For the column
list this uses the vanishing on contacts. Thus Bessel and t≤1
bound the sum by the squared norm of the component of Πe orthogonal
to e, equal to λ−λ²≤1/4 for λ=⟨e,Πe⟩. All projections are taken
before passing to real parts.

## 3. Matching all ten projections

Write Γ for the eight relabellings and use gM for simultaneous
relabelling of matrix indices. On fixed labels put

    G = ∑_{g in Γ} ∑_M gG_M,       H = 6∑_{g in Γ} ∑_M gH_M.

The sum over Γ removes the dependence of the initial labelling
on w. Thus G is the sum of the original Gram over the eight
labellings. H is the same sum on L after projection onto the span
of W, by orthogonality of its six rows.

For each d in D include the analogous sum H_d after projection
by L_d in each labelling. These four matrices permute under Γ,
so one positive semidefinite test suffices. Apply the same zero
rules as in §2, now using the fixed contacts of d. The state row
of H_d is the f_d row of G.

Consequently K=H+∑_d H_d sums the Grams after projection onto C.
For every column j in U and label v in L,

    K(f_j,v)=G(T_j,v).

It suffices to impose one equation per orbit. Also G−K is positive
semidefinite on L, used on the restriction deleting ψ and the f_j.

## 4. Integer verification

The [checker](../search/degree30/verify_two_paths.py) reconstructs
these equations, inequalities and 44 positive semidefinite blocks.
The [integer certificate](../search/degree30/two_paths.json.gz)
combines them with nonnegative multipliers on inequalities and
integer Gram factors on the matrix blocks. The combined form is
nonnegative, but its constant plus ten times the sum of absolute values of
the remaining coefficients is strictly negative. Indeed all local
Gram entries have modulus at most nine, including the sum z.
An H_d entry sums at most eight terms of modulus at most one,
since the projected state equals f_d. The larger global entries
are expressions, never additional variables. This proves the
exclusion. ∎

    python -S search/degree30/verify_two_paths.py

## Consequences

For a fixed direction with k degree-two rows, at most one column
can meet two of the rows. If k≥3, at least k−2 of the pairs must
be isolated. For k=4 at least six columns see exactly one low row.

In (10,10,10), fix the order A,B of the other contexts. **At most
one event of C can have degrees (7,2) into A,B.** Indeed the two
B-neighbours of such an event give a two-edge path towards A by
[Theorem 3.93ab](53-nested-seven.md). The path is unique, so all
such events would have the same pair of B-neighbours. This violates
[Proposition 3.14](04-support-structure.md) for two distinct events.
