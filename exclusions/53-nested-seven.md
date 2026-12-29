# A (7,2) event forces a two-edge path

**Theorem 3.93ab (integer certificates).** Suppose x in C sees
seven events of A and two of B in a (10,10,10) realization.
Then the two B-neighbours have **exactly two A-neighbours each**
and these pairs have exactly one element in common. This holds
over ℝ or ℂ in every dimension and in any triangle-free extension
of the support. All four edges of the two pairs are actual. Each
missing contact in the three available columns has an actual
common neighbour in C, distinct for the two contacts.

Thus excluding two-edge paths between ten-event contexts would
exclude the whole (7,2) case. Even without that exclusion,
[Theorem 3.93aa](50-path-cover.md) applies to all eight remaining
B-events.

## 1. The nested case

The alternatives in [Theorem 3.93p](38-seven-leaf.md) are two
intersecting pairs or a pair contained in a triple. Suppose the
latter. Write b,d for the B-neighbours of x. Label the unused
A-columns u,v,w so that b sees u,v and d sees u,v,w. Complete
the graph to a maximal triangle-free extension. No new edge at x
is possible by [Theorem 3.93m](34-strict-total.md). The only
possible enlargement of the pair at b would make it equal to
the triple, contrary to [Proposition 3.14](04-support-structure.md).

Put H=N_A(x), U={u,v} and R=B∖{b,d}. Partition C∖{x} as follows.

| Row group | Contacts in {b,d} | Contacts in {u,v,w} | Size |
|---|---|---|---:|
| P | b,d | none | k |
| L | b | w only | m |
| Q | none | at least one of u,v | 9−k−m |

Indeed a row missing b has a common A-neighbour with b, hence
also with d. A row meeting b but missing d needs w as a common
neighbour with d. The C-neighbourhoods of b,d are distinct,
so m≥1. Also k≥1. Otherwise d would see only x in C, whereas
the neighbour of a singleton has total degree at most eight
by [Proposition 3.116c](36-leaf.md). The total degree of b is
3+k+m≤9. This gives just **15 pairs of counts**, without fixing
any of the edges to the other seven A-columns or eight B-columns.

Once the nested case is excluded, both pairs must consist of
actual edges by the actual degree lower bound of Theorem 3.93p.
If one of their missing contacts had no actual common neighbour,
add it to the actual support together with the specified edges
of x. This preserves triangle freedom since x misses u,v,w.
It would give the excluded nested case. The witnesses are
distinct since either one is adjacent to a column seen by the
other B-event.

## 2. A first test with six fixed events

Use state-weighted vectors f with sum ψ in each context and

    [v,w] = 9 Re ⟨v,w⟩,    |ψ|²=9,    t_i=|f_i|²=[ψ,f_i].

Write K(S) for the sum on a subset of a context and Π_S for
projection onto its span, with P_z the individual projector.
All projections precede taking real parts. Use 3/44≤t_i≤1 by
[Theorem 3.94a](19-small-probabilities.md) and the probability cap.

The class `Nested` uses the six fixed events x,b,d,u,v,w in
the [local test of Theorem 3.93p](38-seven-leaf.md). Keep the
same vector and projection identities, now averaging over swapping
u,v. Use the Gram on these labels and, separately, sums of
enlarged Grams over one additional event of a given contact
pattern. In C use the table above. In A the additional event
sees x, and in B it can see a subset of u,v,w.

In addition to the sums over all events of each context, sum
each entry on the fixed labels over the extra rows separately
in P,L,Q. These sums equal the group size times the original
entry. The only extra scalar combination here is redundant.
It adds 1000(t_b+t_d−1)≥0 to 100 times the variance Δ of the
eight remaining B-events, as defined in the earlier proof.
No disjunction concerning that variance is needed.

This test suffices at eight pairs of counts. The following
second test is joined to it at

    (k,m) = (1,2), (1,3), (2,1), (2,2), (2,3), (3,1), (3,2).

## 3. A pair of rows and the same sums through each column

Number the row groups {x},P,L,Q by 0–3 and the column groups
{b},{d},R,H,U,{w} by 4–9. Write n_i for row group sizes and
X_i for their vector sums. In the column table, classify each
column α in group g by the four counts d_i of its neighbours in
the row groups. Retain the count of such columns and sum over
them the Gram of V_i=P_α X_i and the energies

    E_i(α) = ∑_{a in i} |P_α f_a|².

The V_i sum to f_α. Use d_i E_i≥|V_i|² with E_i=|V_i|² for d_i≤1.
By Bessel, ∑ E_i≤1. For degree e=∑ d_i use 1≤e≤8 and t_α≤9/25
when e=1. Use t_α≤14/15 when e=2 and
t_α≤(e−1)(10−e)/(9+3(e−1)) when e≥5, from the sector bound
at mass between e−1 and e.

Take distinct rows y,z outside {x}. Group ordered pairs by their
row groups i,j with i≤j, and by whether they have a common
neighbour separately in R and H. In each column group g use the
four cells E with given adjacency bits to y,z. Sum the Gram of
these vectors over the pair class.

* Use ψ,f_x,f_y,f_z.
* In each cell use K(E) and Π_E f_a for each a in {x,y,z}
  that sees the cell. Incidence of x is constant on g.

Distinct cells on the same side are orthogonal. Cells on opposite
sides sharing an adjacent row are orthogonal, in particular H
against b,d. Project against a vector in a cell by projecting
the other vector into it. Sum the cell vectors K(E) to ψ on
each side and use those equations before dropping one sum
column per side.

Use the incidence table of §1, the degree and mass bounds, and
the fact that a cell of size l has mass between l−1 and l.
The three row masses sum to at least two. Also t_x≤2/3 by
the sector bound since x sees seven. With no common column on
either side use 9t_y+t_z≤9 and its reverse by Proposition 3.93.
For F=ψ−f_x−f_y−f_z, use 6|F|²≥8[Π_A F,Π_B F] by the variance
inequality for the seven remaining rows.

The method `match` counts all within-cell entries again by the
column table. At a given column put a=d_i or n_i−d_i according
to the first bit and c=d_j or n_j−d_j according to the second.
Put δ=1 for i=j and zero otherwise, and let e be δ if the bits
agree and zero otherwise. The multiplicity of the column is
a(c−e). For a projection of y against a fixed vector use V_i
against that vector with multiplier c−e, or E_i with that
multiplier for its own squared norm. Exchange the roles for z.
For the cross entry in the common cell use [V_i,V_j]−δ E_i.

## 4. Simultaneous projections

Form the fixed list D of ψ, f_x, K(g) and Π_g f_x over the column
groups g. For each y take the list Y_y of f_y and, for each g,
the sum on its neighbours there and Π_g f_y. Omit zeros and
duplicate entries. All products involving D,Y_y,Y_z are in the
pair data. At fixed i,j the products on D occur n_i(n_j−δ)
times and those on D,Y_y repeat n_j−δ times for each y. Match
these sums over different choices of partner group.

Take the Gram of D and the group sums of Y_y. The diagonal
group blocks include both equal and distinct pairs. For each
group, n_i times the sum of individual Grams minus the Gram
of the sum is positive semidefinite by Cauchy. Impose
∑ X_i=ψ and ∑ Π_g X_i=K(g). As in
[Theorem 3.116f §4](51-reverse-limit.md), for each y append to
D,Y_y the vectors f_x,f_y and the sums of f_z over the other
rows partitioned by group and pair flags. These appended
vectors are orthogonal. Sum the Grams over y in each group.

Join this model to §2 on the fixed products and the one-row
sums, using

    K(H)=ψ−K(U)−f_w,          K(R)=ψ−f_b−f_d,
    Π_H=Π_A−Π_U−P_w,         Π_R=Π_B−P_b−P_d.

Here f_y uses the extra label 6 of §2. On named columns, the
sum on neighbours of y is known from its contact pattern.
No such identification is needed for the unlisted columns.
All entries matched are invariant under exchanging u,v or use
the sum over the corresponding contact patterns.

## 5. A two-dimensional covariance inequality

For a column α on side Y=A or B, write O for the other side and
add Q_i=P_α Π_O X_i to the column Gram. These vectors sum to
f_α. Each row adjacent to α contributes zero by triangle freedom.
Match their products with the V_j and f_α to the group sums of
§4 by projection. In particular

    ∑_{α in g} [V_j,Q_i] = [Π_g X_j,Π_O X_i],
    ∑_{α in g} d_j [f_α,Q_i] = [∑_{y in j} K(N_g(y)),Π_O X_i].

The Gram of the Π_O X_i dominates the sum of the Q_i Grams on
Y. Also use the Gram of 2(Π_C+Π_O)f_α−f_α with the neighbour
and non-neighbour sums in each row group, exactly as in
[Theorem 3.116f §5](51-reverse-limit.md). Its squared norm is
t_α and its entries are [f_α,V_i] and 2[f_α,Q_i] respectively.
The total deficit outside x is t_x≤2/3.

Here a useful strengthening is to keep **two vectors per row**
in the variance bound. For y in a group i of size n≥2 take

    (I−Π_Y)f_y,   (I−Π_Y)Π_O f_y.

Multiply the sum of their Grams by n and subtract the Gram of
their sums. This positive semidefinite matrix has the following
upper bound in positive semidefinite order. Set

    A = ∑_{α in Y} E_i(α),    B = ∑_{α in O} E_i(α),
    b = nB−|Π_O X_i|².

Then the checker imposes

    [ (n−1)|X_i|²−nA+∑ |V_i|²       b+∑ [V_i,Q_i]          ]
    [ b+∑ [V_i,Q_i]                 b−∑ d_i|Q_i|²/(n−d_i) ]  ⪰ 0,

where all sums are over α in Y and the last summand is zero
at d_i=n. Indeed the top row is exact since P_α f_y and
P_α Π_O f_y cannot both be nonzero. On the bottom right the
subtracted term before bounding is

    ∑_{α in Y} (n ∑_{y in i}|P_α Π_O f_y|² − |Q_i|²).

For d_i<n Cauchy on the n−d_i possible contributors gives the
displayed bound. For d_i=n both terms vanish.

## 6. Exact verification

Run the [checker](../search/degree30/verify_nested_seven.py)
with the [stored integers](../search/degree30/nested_seven.json.gz).

    python -S search/degree30/verify_nested_seven.py
    python -S search/degree30/audit_nested_seven.py

As in [Theorem 3.93c](23-degree-moments.md), an integer combination
of the constraints is nonnegative. Bound every nonconstant
coefficient in absolute value times a bound on its variable.

* In §2 the count of extra events is at most nine, and the
  individual entries apart from the state norm are bounded
  by one. The state norm is nine times the count.
* In the pair table multiply by n_i(n_j−δ). Each count is
  at most the size of its group, and so is the squared norm
  of each cell sum. For mixed products use norm bounds three
  for a cell sum and one for an individual projection.
* In a column table use nine by orthogonality of projections
  through distinct columns and contraction. For the auxiliary
  column variables and repeated single-row products use 64.
  At most eight columns can each count up to six row masses,
  and up to six rows can each contribute an entry bounded by
  nine. The separate group masses are at most nine.

All fifteen resulting upper bounds are strictly negative.
This excludes the nested case. ∎

The [independent identity test](../search/degree30/audit_nested_seven.py)
evaluates all equations of the seven coupled systems on synthetic
indefinite Hermitian forms. Its floating-point comparisons check
the modelling and are separate from the integer proof.

Discovery used the common additive relaxation in
`generate_projections.py`, followed where needed by linear
optimization of the residual against the original linear rows
and elementary Gram inequalities on single coordinates and
their sums and differences. Rounding Gram factors after adding
these corrections leaves an ordinary integer certificate.
