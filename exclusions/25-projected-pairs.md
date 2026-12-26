# Excluding every support with three or four neighbours per side

**Theorem 3.93d (computer-assisted).** In any (10,10,10) three-context
GHZ realization, some event has **at most two or at least five**
neighbours in one other context. This holds over the real or complex
numbers, in any dimension. More strongly, the actual support cannot
even be contained in a triangle-free tripartite graph on the same
contexts with all sixty degrees into individual other contexts in
{3,4}.

In particular this removes the entire range left open by
[Theorem 3.93c](23-degree-moments.md), including sparse and asymmetric
graphs in that degree range. No assumption is made about the relative
probabilities. The key additional data are the projections of a root
onto its shared neighbours. One can sum their inner products in two
orders, by the pair of endpoints or by the middle event.

## 1. Adding projections to the two-root Gram matrices

Work in the proposed supergraph. As before use f_i=√p_i g_i,
∑_{i in A} f_i=ψ, and the scaled real inner product
[x,y]=10 Re ⟨x,y⟩. Every nonedge imposes orthogonality. Each sum
over a context below is over ten events. Use the sampling,
exchange equations and two-root profiles of §§1–2 of the
[previous proof](23-degree-moments.md), **without** an edge floor.
All entries include the indicator of their profile.

For two roots i,j in the same context A there must be a path of
length three through the other contexts, by Proposition 3.14.
Such a path survives in a triangle-free supergraph, so the two
internal vertices must belong to private cells on opposite sides.
Omit profiles without those two cells in either order. If i,j have no
common neighbour, include 9p_i+p_j ≤ 1 and its reverse by Proposition
3.93. Both arguments apply even if some added edges carry zero overlap.

Write P_T for orthogonal projection onto the events of a cell T,
and S_T=∑_{z in T} f_z. Enlarge each profile Gram matrix by P_T f_i
when T consists of neighbours of i and its colour differs from both
root colours. Do the same for j. The new entries follow from

    [ψ,P_T f_i] = [S_T,P_T f_i] = [S_T,f_i],
    [f_i,P_T f_i] = [P_T f_i,P_T f_i],
    [f_j,P_T f_i] = [P_T f_j,P_T f_i].

The last entry vanishes on an i-only cell. Distinct cells are
orthogonal if in the same context or adjacent to a common root.
All other unconstrained entries can be left as variables. Take real
parts **after** projection, so these rules hold for complex rays.
The code identifies profiles related by swapping the two roots
or by interchanging unused context names. This permutes the sampled
positions and the Gram indices together.

## 2. Simultaneous projections at a fixed first root

Name the contexts A,B,C. Write S_B(i) for the sum of f_z over the
B-neighbours of i in A and Π_B for projection onto all of B.
Fix the two degrees of i. Use the six vectors

    ψ, f_i, S_B(i), S_C(i), Π_B f_i, Π_C f_i.

For each choice of partner context, A or B, group the partners j by
their full profile with i. Append the sums of f_j in each group to
the six vectors. Include the singleton f_i separately for A. As in
§3 of the previous proof, these appended columns are mutually
orthogonal, and their sum is ψ. Multiply the Gram matrix by the
degree-type indicator of i and average.

The common six-by-six block is obtained by summing same-context
profiles. Indeed Π_B f_i is the sum of P_T f_i over B-cells adjacent
to i, and likewise for C. The profile entries against j and the
diagonal of j acquire factors nine or ten for partners in A or B
respectively. With a B-partner, [Π_B f_i,f_j]=[f_i,f_j], and the
other five leading vectors can be read directly from the profile.
This also gives a second calculation of their five-by-five block.
The grouped Gram constraints are the function `grouped` in
[projections.py](../search/degree30/projections.py).

For v equal to S_B(i) or Π_B f_i we have

    ∑_{j in A, j≠i} [v,Π_C f_j] = [v,ψ].

Indeed the sum inside the inner product is ψ−Π_C f_i and the second
term is orthogonal to v by triangle freedom. Include these equations
with the two sides exchanged as well.

## 3. Counting through an intermediate event

For an ordered edge i,z put P_z=P_{ {z} } and define

    e_iz = [P_z f_i,P_z f_i],    x_iz = [f_i,f_z],    t_i = 10p_i.

Thus 0 ≤ e_iz ≤ t_i. Use one variable for the average e_iz on each
edge profile, and the PSD Gram of f_z,P_z f_i. These variables
also govern how energy is distributed among cells of *other* pairs.

With i in A fix the context of j and let z be in a context different
from both. For i adjacent to z sum the following list over all
j≠i such that z is also adjacent to j.

    1, t_i, t_z, x_iz, e_iz, x_jz, [P_z f_i,P_z f_j].

Let k be the degree of z towards j's context and let δ be one
when i,j are in the same context, zero otherwise. The first five
quantities simply acquire the factor k−δ. The last two sums are

    t_z − δ x_iz,     x_iz − δ e_iz.

Indeed ∑_j P_z f_j=f_z over a whole context, and non-neighbours
contribute zero. For the private cell of i use just the first five
quantities and the factor 10−k.

Alternatively first fix i,j and sum over z in the specified cell T.
The first two entries acquire the factor |T|. The next three give
[S_T,S_T], [f_i,S_T] and [P_T f_i,P_T f_i]. For the shared cell the
last two give [f_j,S_T] and [P_T f_i,P_T f_j]. Equate the two orders
for every degree type of i. The edge averages carry the factor ten
for choosing z. The pair averages carry 10−δ for choosing j. When
renaming contexts to place z in B, reorder the degree type accordingly.

For the common cell, keep separate contributions for k=3 and k=4,
including e_jz,t_j as two more entries. For each k use positivity of
the Gram matrix of f_z,P_z f_i,P_z f_j summed over the indicated z,
the probability bounds and the energy bounds. Swapping the roots in
A interchanges the two lists of endpoint data and preserves k. These
are `edge_totals`, `split` and `through_cell` in the code.

## 4. Verification

Run the following from the repository root with Python 3.10+.

    python -S search/degree30/verify_projections.py

The [checker](../search/degree30/verify_projections.py) rebuilds the
system and uses the same [integer verification](../search/degree30/verify.py)
as Theorem 3.93c. Every variable has absolute value at most ten.
For a split cell, at most four terms are added and each has absolute
value at most 10/9 by the probability cap and Cauchy–Schwarz.
With 5,443 variables and 582 PSD blocks, the [integer multipliers and
Gram factors](../search/degree30/projections.json) give

    0 ≤ weighted sum ≤ −99999695401809879110 + 46720788581525221050 < 0.

The second term bounds the complete uncancelled part by ten times
the sum of absolute coefficients. This proves the theorem. ∎

The optional [generator](../search/degree30/generate_projections.py)
uses a common numerical relaxation to find multipliers, setting
multipliers of skipped equations to zero. The checker uses the original
system and no numerical libraries. It tests the resulting inequality
directly. The calculation does not enumerate supports.

## 5. Allowing degree five on either side

**Theorem 3.93e (computer-assisted).** In a (10,10,10) realization
some degree into another context is **at most two or at least six**.
Again this holds for every triangle-free tripartite supergraph of
the support on the same contexts, over either field and in every
dimension.

Use exactly the preceding argument with all nine ordered degree
types in {3,4,5}². In §3 split by k in {3,4,5}. One modest refinement
makes it possible to keep a short integer certificate. In bounding
the uncancelled terms of the weighted sum, use the probability of
the profile in which the variable occurs.

* Each ordinary marked or unmarked moment has absolute value ≤10/9.
* Write r for the probability of a particular profile. Its Gram
  entries have absolute value ≤10r. The additional edge energy is
  at most 10r/9. In a split cell of size m, the extra variables for
  any given k have absolute value ≤10mr/9.
* Add these bounds times the absolute residual coefficients, collecting
  the coefficient b of each r. If a single variable represents h
  equiprobable profiles by relabelling, charge each b/h. Take the
  maximum of these charges over same-context profiles, and separately
  over different-context profiles. The two maxima suffice since each
  distribution sums to one.

The [integer checker](../search/degree30/verify_wide.py) uses these
rules in ninths and rounds each charge upwards. Run

    python -S search/degree30/verify_wide.py

For 42,577 variables and 4,877 PSD blocks the
[certificate](../search/degree30/wide.json.gz) gives

    0 ≤ 9 × weighted sum ≤ −899934479177354694144 + 116820566555608171760 < 0.

The [generator](../search/degree30/generate_wide.py) is optional. ∎

**Remaining large degrees if all side degrees are at least three.**
Suppose x has at least seven B-neighbours. Each of its at least
three C-neighbours sees at least three B-events, all among the at most
three B-nonneighbours of x. This forces identical neighbourhoods,
contrary to Proposition 3.14. Thus six is the only remaining large
degree. Its partner degree is three or four by Theorem 3.19. The
argument applies unchanged to a triangle-free supergraph, since every
length-three path between two events of one context survives there.

## 6. Forcing total degree ten

**Theorem 3.93f (computer-assisted).** In a (10,10,10) realization
in which every degree into an individual other context is at least
three, **some event has total degree ten**. This applies also to
every triangle-free tripartite supergraph of the support with the
stated minimum, over either field and in every dimension.

Indeed Theorem 3.19 gives total degree at most ten, even in the
supergraph. If every total is at most nine, the possible pairs up to
order are precisely

    (3,3), (3,4), (3,5), (3,6), (4,4), (4,5).

Apply §§1–3, splitting by k in {3,4,5,6}, with the same error bound
as in §5. Run the [checker](../search/degree30/verify_nine.py) with

    python -S search/degree30/verify_nine.py

There are 62,722 variables and 7,193 PSD blocks. The
[integer certificate](../search/degree30/nine.json.gz) gives

    0 ≤ 9 × weighted sum ≤ −899737767940801756023 + 492308065665859251620 < 0.

The multipliers were found with the same relaxation as in §5, using
the indicated degree list. Their verification is independent of the
solver and its stopping criterion. ∎

Combining §§5–6, some event has type (6,4), or there are **two
distinct events**, one of type (6,3) and one of type (5,5). In
either case a pair support has a zero rectangle whose side sizes
sum to ten. Every perfect matching of this pair must match each
side of that rectangle onto the complement of the other side.

## 7. Remaining cases and further equations

An attempt to allow **all** types with minimum three gave a candidate
numerical separator. Its rounding error was too large to certify a
contradiction. The large-degree case is still open. One can condition
separately on the existence of a (6,4) event, or on having both (6,3)
and (5,5) with no (6,4), and use the
[local bounds on D](28-six-neighbours.md). The following additional
constraints need no new scalar variables in §3. They are **not used**
in any certificate above.

For roots i in A and j in B and common neighbour z in C, let h,k
be the two degrees of z into A,B respectively. Section 3 splits by
k. The reversed profile splits by h. For any set K of k-values let
L be all h allowed with some k in K. The contribution with h in L
minus that with k in K is exactly the contribution with h in L and
k outside K. Hence, after putting the endpoints back in the same
order, the difference satisfies **all** the split positivity and
Gram constraints of §3. For example, k=6 forces h in {3,4} under
the minimum-three hypothesis.

There is also a second way to count the same triples. Fix the degree
type of j and k. In the following vector sum first over i adjacent
to z, holding the edge j,z fixed. Put M=∑_{i adjacent to z in A} t_i.
In the notation of §3 we get

    ∑_i (1, t_i, t_z, x_iz, x_jz, [P_z f_i,P_z f_j], e_jz, t_j)
      = (h, M, h t_z, t_z, h x_jz, x_jz, h e_jz, h t_j).

The missing component H=∑_i e_iz satisfies, with E=[Π_A f_z,Π_A f_z],

    H ≥ t_z/h,     M−10h/9 ≤ H−E ≤ 10/9−t_z.

The first follows by summing P_z f_i to f_z. For the other two,
H−E is the sum of (t_i−t_z)|⟨g_i,g_z⟩|² over those i. Use t_i,t_z
at most 10/9 and the sum of the squared overlaps at most one.
On the edge profile M and E are the squared norms of the A-cell
sum and the projection of f_z onto it, since j cannot share any of
these A-neighbours. Here projection is onto the **span of the cell**.
The two orders of counting have the same normalization since A and C
both have size ten.

For the other branch, take a maximal triangle-free extension on the
given contexts. If this still has a degree one or two, choose such
an event x in A with that small neighbourhood in B. Then exactly

    N_C(x) = C ∖ ⋃_{b in N_B(x)} N_C(b).

Indeed a missing edge without a common neighbour could be added.
So one or two B-rows determine the whole opposite neighbourhood.
The same equality holds with B and C interchanged. Any extension
reaching minimum three must instead pass the tests in §§5–6.
