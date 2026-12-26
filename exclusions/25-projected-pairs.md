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
