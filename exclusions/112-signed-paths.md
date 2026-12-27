# The two orders of projection and the cost of a small commutator

**Proposition 3.48t.** Let A,B,C denote the full context projections in
a positive (10,10,10) realization. For each A take B,C in either order.
With E on the state complement extended by zero on the state, put

    R = ∑_A ‖A(CB−BC)A‖²_F,     Y = ∑_A ‖H_A‖²_F,     H_A=4AE²A.

With Q,D,L,C,O as in [note 102](102-coupled-angles.md) and X as in
[note 104](104-angle-overlap.md), in every dimension

    C²      ≤ (Q−L)(C−2X−R),
    (C−4X)² ≤ O (C+2X−(213+Y)/16).                                   (1)

Here C inside a product of projections denotes the third projection.
The C in (1) is the scalar sum of squared norms from note 102. Both
R and Y can be bounded **from below** by support and event moments.
In particular, when the first inequality has little slack even at R=0,
the two orders of an open three-edge path cannot vary arbitrarily.

For a unit event g in A put

    u=Bg,    v=Cg,    z=CBg,    w=BCg,    u₀=(I−A)u,    v₀=(I−A)v.

Sum over all g in each A, once per context, averaging the two orders
of B,C. Since ⟨u,v⟩=0 by triangle freedom,

    ∑ ‖u₀−v₀‖² = Q−L,      ∑ ‖u₀+v₀‖² = O,
    ∑ ‖z±w‖² = C±2X,       ∑ Re⟨u±v,z±w⟩ = C.

The first row follows by splitting parallel and perpendicular to A,
using u₀+v₀=(I−A)Eg. Also

    ∑ Re⟨Au,z⟩ = ∑ Re⟨Au,w⟩ = X.

Indeed after summing over g the words are ABACB and ABABC, equivalent
to ABCBC by cyclic permutation, reversal and renaming. These operations
preserve the averaged real trace. The same holds for Av. Therefore
the mixed sums for u₀±v₀ against z±w equal C−4X and C for the plus
and minus signs respectively. In either case discard the A component
of the latter vector. The squared norm discarded for the minus sign
is R. For the plus sign use 4A(CB+BC)A=H_A−A+9Ψ by
[note 111](111-upper-endpoint.md), where Ψ=ψψ†. Since H_A has trace
one and kills ψ, the sum is (Y+3·(10−2+63))/16. Cauchy gives (1). ∎

## Contributions forced by a pair of rows

Choose the phases so that ⟨ψ,g_i⟩=√p_i and put t_i=10p_i. On distinct
events i,j in A let

    h = √(t_i t_j) Re⟨B g_i,C g_j⟩,     k = √(t_i t_j) Re⟨C g_i,B g_j⟩.

For any partition of these ordered pairs into classes, one has

    R ≥ ∑_classes (∑ (h−k))² / ∑ t_i t_j,
    Y ≥ ∑_i (1−9p_i)² + ∑_classes (∑ (4h+4k−9t_i t_j/10))² / ∑ t_i t_j.

Use a consistent orientation of B,C for each A, or average the
inequalities over their orders. This is entrywise Cauchy. Empty classes
give zero. If every B-neighbour of i is a B-neighbour of j, then h=0
by triangle freedom. Thus it is useful to remember directional
inclusions when grouping. The Gram formulation below keeps mixed
terms with the ordinary two-edge paths as well.

## Spending the commutator budget on actual neighbours

These inequalities are necessary in **every dimension**, over ℝ or ℂ.
Write A, B, C for the full context projections in a uniformly ordered triple
and g for a uniformly chosen unit event in A with probability p. Choose
phases to have nonnegative state coefficients. As in note 102 set

    u = Bg,        v = Cg,         z = Cu,        w = Bv,     s = √p ψ,
    u₀ = (I−A)u,   v₀ = (I−A)v,    U = Re ⟨Au,Av⟩,             x = Re ⟨z,w⟩.

Use q=‖u‖², K=‖Au‖², V=‖z‖² and primes for exchange of B and C. Thus
‖w‖²=V′. In formulas for products of vectors we take real parts *after*
all projection operations. We have

    u₀+v₀ = (I−A)Eg,       o = ‖u₀+v₀‖² = q+q′−K−K′−2U.

The sum of o over all thirty events is the commutator budget O of
note 102. Write [·] for the unconditional average with an indicator of
a specified oriented degree d=(d_B,d_C) of the root. No symmetry of
an individual support is assumed.

### An explicit inequality

For a B-neighbour y of g let Y=⟨g_y,g⟩ and put
ω=Re(Ȳ ⟨g_y,u₀+v₀⟩). For each root the sum of ω over these neighbours
is q−K−U. For a fixed y the sum over its A-neighbours is q_y−K_y−V_y,
where y uses the order (A,C). Indeed the latter sum is

    Re ⟨g_y,(I−A)(B+C)A g_y⟩ = q_y−K_y−V_y,

using ⟨g_y,CAg_y⟩=0 by triangle freedom. The entire B- and C-neighbour
family of g is orthonormal. It is also perpendicular to g−u−v, which has
inner product −o with u₀+v₀. Hence

    ∑_{y in both neighbourhoods} ω²/|Y|² + o²/(1−q−q′) ≤ o,

where zero denominators omit a term with zero numerator. Let
A_dh=[∑_{y in B-neighbours of degree h} |Y|²], W_d=[q−K−U],
H_d=[q−K−V], Q_d=[q], R_d=[1−q−q′], O_d=[o]. For arbitrary real
scores f_h the two marginal identities and Cauchy give

    ∑_d O_d²/R_d + 2∑_d W_d²/Q_d
    + 2(∑_h f_h H_h − ∑_{d,h} f_h A_dh W_d/Q_d)²
        / (∑_{d,h} f_h² A_dh − ∑_d (∑_h f_h A_dh)²/Q_d)
    ≤ O/30.

Indeed subtract (W_d/Q_d)|Y|² from ω on the B-side, giving zero
conditional sum. The cost of this mean is W_d²/Q_d. Pair the remainder
with f_h after centering f by its weighted mean in row d. The C-side
contributes the same average. A vanishing denominator requires a
vanishing numerator. This constraint can detect an inconsistency even
when all the degree-by-degree row costs fit independently.

### Reversing an edge

The full implementation retains more information. Keep the 5-by-5 real
Gram of the coefficients at y of

    g,  s,  u₀,  v₀,  z

on each ordered edge degree pair d,h, summed over y in B and averaged
over roots. Its leading 2-by-2 block is known from the existing
edge moments. Under reversal the entries are conjugated and the columns
map to

    g,  s,  u₀,  −z,  −v₀.

Indeed the third coefficient is Y−⟨g_y,ABg⟩, unchanged up to conjugation.
The fourth is −⟨g_y,ACg⟩ since ⟨g_y,Cg⟩=0, giving the negative of
the reversed fifth. This exchanges the corresponding rows and columns
of the real Gram. Summing the first row against the last three columns
gives [q−K], −[U], [V], respectively. Denote the resulting summed
Gram by G_d.

Put a=Re ⟨Au,z⟩ and b=Re ⟨Au,w⟩. The unrestricted averages of a,b,x
are equal by cyclicity, permutation of the context names and reversal
of a trace. For instance the word for a is ABACB and that for x is
ABCBC. In addition the curvature table of note 111 gives
k=[Re ∑_{j≠i in A} ⟨u,g_j⟩ ⟨g_j,4E²g⟩]. Then

    4[a+b] = k−9[pq]+9[p].

Indeed 4AE²g = g+4A(z+w)−9s with diagonal 1−9p.
This ties the new fifth moments to the existing off-diagonal ones.

Take the conditional Gram of the following six vectors after removing
all B- and C-neighbour coordinates,

    g−u−v,  s,  u₀,  v₀,  z,  w.

On B-neighbours the first and last vanish, so subtract the last four
rows and columns of G_d in positions 2,3,4,5. For C-neighbours do the
same with G_rev(d) in positions 2,4,3,6. The original Gram uses

    ⟨u₀,v₀⟩ = −U,   ⟨u₀,z⟩ = V−a,   ⟨u₀,w⟩ = −b,

and their exchanges, with real parts understood. This PSD condition
together with the edge blocks implies the explicit inequality above.

### Retaining the non-neighbours

Also keep the Gram N_d on B non-neighbours of the coefficients of

    w,  s,  u₀,  v₀,  z.

Here w has no support on B-neighbours. Thus its first row is
[V′,p,−b,V′−a′,x] under the conditional brackets. The state row follows
by subtracting the G_d contributions from the full B projections.
Under endpoint reversal the first three columns are unchanged up to
conjugation and the last two become w−z and w−v₀. This follows by the
same calculation as on edges, retaining the term ⟨g_y,Cg⟩. Impose
this symmetry on the sum of N_d over d.

Finally take the conditional Gram of g,v,u₀,v₀,z after removing the
full B projection. In the lower 3-by-3 corner the subtracted terms
are exactly the corresponding entries of G_d+N_d. This gives another
PSD condition.

The implementation scales all Gram entries by ten. Every new variable
before scaling is bounded by one in absolute value by Cauchy, since
each vector in an edge or nonedge block, before restriction, has norm
at most one. The same applies to a,b. Run the exact audit on H33, its
51-event refinement and the formal complex sample. The last sample
tests identities only since the form is indefinite.

## Joint moments of all products of three projections

In [rootwords.py](../search/degree30/rootwords.py) use lowercase letters
for the same projections. At each ordered degree of g take the real
Gram of all words of lengths zero through three applied to g−√p ψ.
This includes the empty word. Remove adjacent repeats and a final a,
leaving fifteen words. For lengths through two additionally test the
same vectors against (41/20)I−F, and in dimension 19 against F−(3/4)I,
where F=A+B+C. The two spectral bounds are in
[notes 106](106-spread.md) and [94](94-dimension-spectral.md).

The uncentred entries are expectations of words of length at most six.
An identity of degree zero gives the frequency. Single projections
give q,q′, and bc gives zero by triangle freedom. Words bab,cac,bac
give K,K′,U, while bcb,cbc,bcbc give V,V′,x. Identify words with
their reversals since only the real part is taken. Exchange b,c and
the two degrees together. On summing over the degree classes each
word W gives a normalized trace of aW. Identify all such traces
related by cyclic permutation, reversal or permutation of the context
names. Each new word variable has magnitude at most one by contraction.

For T=(2F−3I)²=9Ψ+4E² impose the compression bound of note 111, §2.
On the span of k orthonormal events T is bounded in compression by kI.
Test on u and w, supported on the neighbours and non-neighbours in B
respectively, and on the span of u,v for the combined orthonormal
neighbourhood. For a singleton the inequality on u is an equality.
Also, on each full context, the compression of 4E² has trace one
and kills ψ. Thus T is bounded there by I+8Ψ. Test on words with
image in the given context. The mixed products of T with Au,Av are
fixed by the curvature table. The other table identity is

    ‖A T g‖² = 81p + (1−9p)² + ∑_{j≠i in A} |(H_A)_{ji}|².

For each of u,v,z,w take the column of its A coefficients away from
i. Its products with the other columns are the moments with an A
inserted, less the root contribution. Append the vector with entries
√(t_i t_j) restricted to each partner class. The classes remember
the two common counts capped at two and whether the root has a private
neighbour on each side. The mixed entries are the existing marks in
the two-root calculation. Finally identify a,b of the edge calculation
with the words bacb,babc. Its two tables G_d,N_d partition the B
coordinates of u₀,v₀,z, so their submatrices sum to the corresponding
word Gram with B inserted.

### The deficit on a neighbourhood

Write m,n for the sums of t_j over the B,C neighbours of g, and h,l
for the two degrees. The deficit carried by the B-neighbours is
Δ=h−9m/10. The compression of 4E² to their span is positive of trace
Δ. Thus 4‖Eu‖²≤Δ q, retaining the mixed moment of m and q.
[adjacent_mass.py](../search/degree30/adjacent_mass.py) takes the
Gram of 1,t_i,m,n,q,q′ at each ordered degree. Summing m² gives
the sum of t_j² times reverse degree plus t_j t_k times the common
count over distinct ordered pairs j,k in B. For mn use the corresponding
cross-context common counts. These identities are averaged over
context orders, giving factors nine and ten on the distinct-pair
tables. The new products of masses are divided by 64 and products
with q by eight, so their magnitudes are at most one since each side
degree is at most seven.

Impose 0≤Δ≤1 and its C counterpart, multiplied by each of q,q′,1−q−q′.
Also use Δ(1−Δ)≥0 and nonnegativity of products of deficits or
complements on both sides. The three extra Cauchy tests are mq≥t_i,
nq′≥t_i and (10−m−n)(1−q−q′)≥t_i from the orthogonal sectors of note 98.

## Reproduction

Run from the root with the Python standard library.

    python -S search/degree30/audit_edge_commutator.py
    python -S search/degree30/audit_rootwords.py
    python -S search/degree30/run_whole.py --products
    python -S search/degree30/run_whole.py --products --dimension19

The first two checks recompute the new edge and projection-product
tests directly from H33, refined H33, and the formal complex sample.
For unequal sizes each orientation is summed over its roots and
divided by twice the total number of events. In the two positive
controls use the maximum size for the complementary support bound,
trace at most that size minus nine for 4E², and F≤3I. Neither control
is subject to the ten-event degree restrictions. The complex sample
tests coefficient identities only.

The last two commands include the [walk tests](109-walks.md) and
the general part of [the curvature calculation](111-upper-endpoint.md).
They impose no endpoint or degree-pattern specialization. They only
build a relaxation. No conclusion on existence follows from this step.

An additional check exercises the assembled tables, including the
intermediate maps from profiles to the Gram blocks and identities.

    python -S search/degree30/audit_products.py

On two formal complex examples, one with side degrees one and two,
this checks 296 equalities, 2,032 word values, 317 blocks and 458
scalar rows against direct arithmetic. The forms are indefinite.
For positivity checks use the two physical controls above.

The [integration check](../search/degree30/audit_product_chain.py)
uses a maximal extension with a degree-two event and a permitted
edge of zero overlap. It keeps all 321 observed ordered profiles,
assigns the moments directly and checks the 2,399 equalities of
this restricted system, plus 794 inequalities and 241 Gram blocks
involving scalar marks. Its complex input is again indefinite. The
script separately checks the trace-only inequalities used in
[note 127](127-rank-two.md).

    python -S search/degree30/audit_product_chain.py
