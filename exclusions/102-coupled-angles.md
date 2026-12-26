# Coupling the angle bound to both common-neighbour counts

**Proposition 3.48i.** For any positive (10,10,10) realization and any
triangle-free extension of its support there are simultaneous moments
as in §§2–4 below. In every dimension the squared norms C of the
cross-context products and L of the differences within contexts satisfy

    C + L = D + Q/2 − 3/8 < 1 + Q/2 ≤ 89/8.                         (1)

Here D and Q are the ordered sums of [Theorem 3.48g and Corollary
3.48h](101-angle-all.md). A lower bound C+L ≥ 1+Q/2 would therefore
exclude thirty events. We have **not** proved that lower bound.
The technical point is that both C and L can be estimated on the
*same* profile distribution. Each term in L sees the two opposite
neighbourhoods simultaneously.

## 1. Signed difference in a context

Write Π_X for a full context projection, P for ψψ† and
A_XY = Π_X Π_Y Π_X. Put R_XY = A_XY − Π_X/4 − 3P/4. Use the
Frobenius norm. The sums are

    Q = ∑_{X≠Y} tr A_XY,      D = ∑_{X≠Y} ‖R_XY‖²,
    C = ∑_{X,Y,Z distinct} ‖Π_Y Π_X Π_Z‖²,
    L = ∑_X ‖A_XY − A_XZ‖²,   J = ∑_X ‖R_XY + R_XZ‖².

In the last line take the two remaining contexts once per X. All
other sums are ordered. For any total event number N,

    D = C + L − Q/2 + (N−27)/8,                J + L = 2D.           (2)

Indeed tr(A_XY A_XZ) = ‖Π_Y Π_X Π_Z‖² by cyclicity. Therefore
C+L = ∑ tr A_XY². Expanding one defect square contributes
−tr A_XY/2 + (|X|−9)/16 since A_XY ψ = ψ. The parallelogram identity
gives the second equality. Substitution of N=30 proves (1).

For example let M be the sum of p_i p_j on all **directed** edges.
For adjacent i in Y and j in Z, ⟨g_i,Π_X g_j⟩ = 0 by triangle
freedom, where g_i are unit event vectors with phases chosen to
give ⟨ψ,g_i⟩ = √p_i. For each ordered Y,Z the sum of these entries
weighted by √(p_i p_j) over all i,j is one. Hence C ≥ 36/(6−M)
by Cauchy. At M=2 this would force L < 17/8.

For N=30 extend E = ∑ Π_X − (3/2)I on the state complement by zero
on the state. Then J = ∑ ‖Π_X E Π_X‖². As in [note 99](99-angle-budget.md),
O counts the remaining squared norms ‖(I−Π_X) E Π_X‖². By Lemma 1.1,
J+O = 3/4. Using (2) we obtain two further identities

    D + C = Q/2 + 3/8 − O,                   L + 2C = Q − O.        (3)

## 2. Joint moments of two unit-vector products

Use the exchangeable labelling of [note 98](98-frame-cuts.md),
t_i = 10p_i, and brackets including the indicator of the specified
profile, without normalizing by its frequency. Restrict now to N=30.
All Gram matrices below use real parts **after** complex products.

For distinct i,j in A, set x = ⟨g_i,Π_B g_j⟩ and y = ⟨g_i,Π_C g_j⟩.
At each profile (two ordered degree pairs and both common counts) keep
the averaged real Gram of the three scalars

    √(t_i t_j),    x,    y.

Its first row uses a new product [t_i t_j] and the existing marks
[10 Re ⟨f_i,Π_B f_j⟩], [10 Re ⟨f_i,Π_C f_j⟩] with f_i=√p_i g_i.
The remaining entries are [|x|²], [|y|²], [Re x̄y]. If the B common
count is zero then x=0, and likewise for C. In particular a pair
with a common neighbour on just one side contributes the whole square
on that side to L. More generally the profile contributes at least

    270 ([√(t_i t_j) Re(x−y)])² / [t_i t_j]

to L, by Cauchy. The Gram form covers zero weights too. Here
270=3·10·9. On the diagonal, for each ordered degree keep the second
moment matrix of (1,t_i,q_B,q_C) with q_B = ‖Π_B g_i‖² and similarly
for q_C. The entries [q_B], [t_i q_B], [t_i²] are those in note 98.
The nonnegative variables q_B,q_C sum to at most one by triangle
freedom, so [q_B q_C] ≥ 0 and [q_B²+q_B q_C] ≤ [q_B].

For i in A and j in B nonadjacent, use the two scalars √(t_i t_j)
and ⟨g_i,Π_C g_j⟩. On edges the latter scalar vanishes, and note 98
already introduced the product. For any orthogonal pair of unit
vectors the cross entry of an orthogonal projection has absolute
value at most 1/2 by reflection. Thus any off-diagonal square kept
here is at most one quarter of the profile frequency.

Use the caps a,b on t_i,t_j from note 98. On every profile impose
the inequalities given by t_i t_j ≤ min(a t_j,b t_i) and
(a−t_i)(b−t_j) ≥ 0. At fixed first degree the sum of the products
over the nine distinct partners in A equals [10t_i−t_i²]. Over all
ten partners in B it equals [10t_i]. Each sum uses nine or ten
times the corresponding average. Swapping the two roots conjugates
the entries and preserves their real Gram. Swapping B and C for
same-context partners also swaps x and y. These identifications
require no automorphism of the underlying graph.

## 3. Returning to the first context or going to the third

For i in A put u=Π_B g_i, v=Π_C g_i. Let

    K_B = ‖Π_A u‖²,    V_B = ‖Π_C u‖²,    U = Re ⟨Π_A u,Π_A v⟩,

and define K_C,V_C by exchanging B and C. Each degree-restricted
average is obtained directly from §2 by summing over the last event.
For example K_B uses the diagonal q_B² and the other nine squares,
while V_B uses the ten cross products through B. Summing over all
thirty roots, the totals of K_B+K_C, V_B+V_C, 2U are respectively
C+L, C, C. This last equality couples the two families of moments.

For each degree use the Gram of (I−Π_A)u, (I−Π_A)v, with diagonal
q_B−K_B, q_C−K_C and cross entry −U. Also let G₀ be the real Gram
of g_i,u,v and G₁ that with the frame operator F=∑Π_X inserted.
They have the forms

    [  1   q_B  q_C ]          [ 1+q_B+q_C      2q_B         2q_C    ]
    [ q_B  q_B   0  ]    and   [    2q_B     q_B+K_B+V_B      U      ].
    [ q_C   0   q_C ]          [    2q_C         U        q_C+K_C+V_C ]

For example the cross entry of G₁ uses only Π_A since u ⟂ v.
For spectral endpoints l,h of F off the state, impose

    l G₀ + (3−l)p_i 11ᵀ ⪯ G₁ ⪯ h G₀ + (3−h)p_i 11ᵀ

after averaging, where 1 is the all-ones vector. We use the upper
bound 21/10 from the cubic trace identity, and in dimension 19 both
bounds 3/4 and 41/20 from [note 94](94-dimension-spectral.md).

## 4. The fifth trace and its local matrices

Write G for the Gram of unit events, H = G−I, and F for the sum of
context projections. At i in A put u = Π_B g_i, v = Π_C g_i,
z = Π_C u, w = Π_B v. Put X = ∑_i Re ⟨z,w⟩, using each event once.

A nonzero cyclic word in the block expansion of tr H⁵ must use each
context at most twice, since equal consecutive letters give zero.
Its multiplicities are therefore 1,2,2. Starting at the single letter
A leaves BCBC or CBCB, giving conjugate traces. The five rotations
give tr H⁵ = 10X. Likewise tr H² = Q and tr H³ = 0 by triangle
freedom. The diagonal block of H² at A is the matrix of
Π_A(Π_B+Π_C)Π_A on A. The other blocks have the form G_AB G_BC.
Taking the squared Frobenius norm gives

    tr H⁴ = D + 2C + Q/2 − (N−27)/8.

For j from zero to four, 16 tr(F E^j) off the state is

    16 tr((I+H)(H−I/2)^j) − 48(3/2)^j.

This formula uses the equality of nonzero frame and Gram spectra.
In particular, at N=30 the last two values are
16(D+2C)−4Q−228 and 160X−16(D+2C)+8Q−207.

Use the real Gram matrix of u, v, g_i−u−v, z, w, √(10t_i)ψ with
t_i = 10p_i. All projections precede taking real parts. Triangle
freedom gives u ⟂ v and w ⟂ u, z ⟂ v. Both z,w are orthogonal to
g_i. For example ⟨g_i,z⟩ = ⟨v,u⟩. The first five vectors pair with
the last to give t_i, t_i, −t_i, t_i, t_i. Multiplication by t_i or
by a−bt_i preserves positivity whenever t_i ≤ a/b.

Let S_C sum the state-weighted vectors on i's C-neighbours.
Then z ⟂ S_C. In the Gram of z, t_i z, √(10t_i)(ψ−S_C), replacing
the second diagonal by (a/b)t_i‖z‖² adds a nonnegative amount.
The last diagonal is 10t_i−∑_{j∈N_C(i)}t_i t_j. Exchange B,C for
the second orientation. Finally |X| ≤ C/2 by Cauchy.

These use exactly the weighted fourth and fifth moments in
[the second-projection test](97-global-moments.md) when multiplied by t_i.
For the spectral constraints, write m_j = 16 tr(F E^j) off the state.
The first three are 432, 16Q−312, 12. Apply positivity to the measure
putting weight 16λ at λ−3/2 for each eigenvalue λ of F off the state.
Use squares of quadratics and squares of linear polynomials times
(x−l+3/2)(h−3/2−x) with the endpoints from §3. Also m₃ ≤ (3/5)m₂
gives D+2C ≤ 147/10+Q/4.

In dimension 19, writing T_j = tr E^j on the state complement, the
recurrence m_j = 16(T_{j+1}+(3/2)T_j) gives T₀ through T₅ from T₀=18.
Apply positivity to squared quadratics times 3+4x or 11−20x for
the eigenvalues x of E. With T=T₂=Q−39/2 we have

    D+2C = 81/4 − 2T + T₄,        64(D+2C) ≤ 2883 − 82Q.

Indeed the sums of squared positive and negative eigenvalues are
each ≤ 3T/4 by [note 94](94-dimension-spectral.md), hence T₄ ≤ 5T²/8.
Use the chord of this last quadratic over 2/5 ≤ T ≤ 3/4.
Finally retain [Theorem 3.48e](99-angle-budget.md) and the extra
terms in (4) of [Theorem 3.48f](100-angle-sharp.md), using

    ∑ μ = 32 O,    tr α(S) S²(I−S²)² ≥ (7/144) (4T−16T₄)²/(4T).

The first is the squared commutator identity with S=2E, A_i=2P_i−I.
The second follows from α ≥ 7/144 and Cauchy with weights s².

## 5. Checks

The operators and products in §§1–4 are implemented by
[`coupled.py`](../search/degree30/coupled.py) and
[`pencil.py`](../search/degree30/pencil.py). Auxiliary moments are
stored with absolute value at most one. Divide product moments by
two and the totals D,C,Q,X by 32. For the latter use (1), Q ≤ 81/4
and |X| ≤ C/2. All local unweighted moments are averages of products
of numbers or inner products of vectors bounded by one.

Run these standard-library checks from the repository root with
assertions enabled.

    python search/degree30/audit_coupled.py
    python search/degree30/audit_pencil.py

On H33 they give (D,C,Q,J,L)=(15/4,9,24,3/2,6) with N=33 and
tr H⁵ = 45/2, hence X=9/4. The local Gram tests pass there.
On the indefinite complex sample of `audit_minimum.py` they check
the product and trace identities, 558 scalar moment matrices, fifteen
local blocks entry by entry, and the dimension-19 recurrence formally
after subtracting extra zero modes. This sample tests algebra only.
The checks impose neither physicality nor a dimension bound on it.
