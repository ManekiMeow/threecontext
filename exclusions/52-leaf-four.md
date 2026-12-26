# A singleton needs five neighbours on the other side in a maximal extension

**Proposition 3.116g (integer certificates).** In a (10,10,10) realization
choose **any maximal triangle-free tripartite extension** of the
support. If x in C sees just b in B, then x sees at least **five**
members of A. Equivalently, b sees at most five members of A.
The result holds in every dimension over ℝ or ℂ.

## 1. Two distinguished rows

Put H=N_A(x) and P=N_A(b). By maximality P=A∖H, since any
member of A missing both x and b could be joined to x. By
[Proposition 3.116c](36-leaf.md), b sees at least two rows in C
and has total degree at most eight. Thus |H|≥4. Suppose |H|=4.
Then N_C(b)={x,u} for one row u. Both contacts are actual by
positivity and [Proposition 3.116a](20-single-neighbour.md).

Write V=C∖{x,u}. Split the two other contexts as follows.

| Index g | Group | Size | Neighbours among x,u |
|---|---|---:|---|
| 0 | {b} | 1 | x,u |
| 1 | R=N_B(u)∖{b} | r | u |
| 2 | D=B∖({b}∪R) | 9−r | none |
| 3 | L=N_A(u) | m | x,u |
| 4 | T=H∖L | 4−m | x |
| 5 | P | 6 | none |

Every row other than x sees at least three members of B by
[Theorem 3.93w](45-leaf-edge.md) and at least two of A by
[Proposition 3.83(d)](13-pair-reduction.md). The A-neighbourhoods
of x and u are distinct by [Proposition 3.14](04-support-structure.md).
Using [Theorem 3.93m](34-strict-total.md) on total degree gives

    2 ≤ m ≤ 3,    2 ≤ r ≤ 8−m.

Each v in V sees a member of P, since otherwise it could be joined
to b. Each member of R sees a member of T, since it misses L and
cannot be joined to x. Hence a row v meeting R must miss at least
one member of T. Within C∖{x}, all pairs have incomparable
neighbourhoods on each side by
[Proposition 3.92(d,e)](13-pair-reduction.md). In particular v
sees a member of D and misses at least one of L. Each member
of T must see V, by [Proposition 3.116b](20-single-neighbour.md)
applied to the potential chain through x and b.

This gives nine cases (m,r). For (3,3) only, split by the number
k of V-neighbours of the unique member of T. We have 1≤k≤5,
since it already sees x and all three members of R. Moreover
each member of R sees at most 8−k rows in V by triangle freedom.

## 2. Mass bounds

Use the state-weighted f vectors with sum ψ in each context.
Set [v,w]=9 Re ⟨v,w⟩ and |v|²=[v,v]. Use the complex orthogonal
projections before taking real parts. Write t_i=|f_i|² and
t(S)=∑_{i in S} t_i. Then |ψ|²=9 and 3/44≤t_i≤1 by
[Theorem 3.94a](19-small-probabilities.md) and the probability cap.
Hence a cell of size n has mass between n−1 and n.

Set a=t_x, c=t_u and β=t_b. Then a≤9/25 by Proposition 3.83(b)
and the deficit 8−t(V)=a+c−1 belongs to [0,9/25]. Also a<β and
a/β>1/4 by Proposition 3.116a. In particular with P_z the
ray projection of z,

    P_b(f_x+f_u)=f_b,      5a − 4|P_b f_x|² − β ≥ 0,

since P_b f_x=(a/β)f_b. As in that proposition, project f_b
against the orthogonal vectors f_x, f_u, the sum on P and their
residual in ψ. Their overlaps are a, β−a, β and −β. Thus

    β ≥ a + (β−a)²/c + 4β²/(9−a−c) ≥ a + (β−a)² + β²/2.

Consequently β²/2≤(β−a)−(β−a)²≤1/4 and β≤708/1000.
The deficit of B∖{b} is β. All these bounds hold pointwise,
so we can also sum them over any class below.

For an event z in A or B with e neighbours in C, 1≤e≤8.
Use t_z≤9/25 if e=1, t_z≤14/15 if e=2 and

    t_z ≤ (e−1)(10−e)/(9+3(e−1))     if e≥5.

Indeed the sector bound M(9−M)/(9+3M) of
[Theorem 3.17](04-support-structure.md) applies at neighbourhood
mass e−1≤M≤e, increasing up to 3 and decreasing thereafter.

## 3. Column and pair tables

Call members of A or B columns. For group g retain fixed labels
0 for ψ, 1 for f_x and 2 for f_u when adjacent, and 5 for f_b
in group P. Denote these vectors by W_i. For each column z
write k_z for its number of V-neighbours. For each g and each
possible j=k_z use the count n and the sums

    H_il = ∑_z [P_z W_i,P_z W_l],
    E    = ∑_z ∑_{v in V} |P_z f_v|².

In this table also use label 3 for W₃=ψ−f_x−f_u by subtraction.
When j=0 its projection vanishes. We have H₃₃≤jE with equality
for j≤1, and E+H₁₁+H₂₂≤n by Bessel and t_i≤1, with absent
entries zero. H₀₀ is the column mass. Count and mass sums
are fixed by §1 and §2. The H_i0 over one side sum to |W_i|²
for i=1,2. For i=5 sum on the A side alone.

For v,w distinct in V group the 56 ordered pairs by two bits
recording existence of common neighbours in B and A. Within
each group g of columns mark a cell by 1 for seeing v, 2 for
seeing w, adding the bits for both. In each pair class sum the
Gram matrices of the following vectors.

* Use ψ,f_x,f_u,f_v,f_w. Here label 3 means f_v and 4 means f_w.
* In each cell take the projections of the fixed labels and
  of f_v,f_w when marked, onto the span of that cell.

Against an unprojected label, use the inner product in the cell
after projecting that label too. Distinct cells on one side
are orthogonal. Across sides they are orthogonal whenever they
share any of x,u,v,w. The projection of ψ onto b is f_b, so its
inner products with the projected labels on P can also be taken
in their cells. The projections of ψ sum to ψ on each side.
Use these identities and the first identity in §2 to omit three
columns. Exchange of v,w preserves each pair class, so use the
sums and differences of exchanged columns as two Gram blocks.

Impose the count and mass bounds of §§1–2 on the cells. Each
of v,w has a private neighbour on each side. When neither side
has common neighbours impose 9t_v+t_w≤9 and its reverse by
[Proposition 3.93(a)](13-pair-reduction.md). Also for a sum Y
of f over the s omitted rows of C impose

    (s−1)|Y|² ≥ 8[Π_A Y,Π_B Y],

as in [Theorem 3.93p §1](38-seven-leaf.md). Here s=6 for the
pair table, or 7 for the single-row table of §5.

Match the cell sums over pairs with the column table. For masks
0,1,3 multiply n or fixed H entries by (8−j)(7−j), j(8−j),
j(j−1) respectively. For the projection of f_v in masks 1,3
against a fixed label i use (8−j)H₃ᵢ and (j−1)H₃ᵢ. For its own
energy use E in place of H₃ᵢ. The common-cell projection inner
product of f_v and f_w gives H₃₃−E by deleting the diagonal.
All formulas sum over j, and mask 2 follows by exchange.

## 4. Simultaneous projections

For p=0,1 take the Gram matrix of the group sums

    G(g,p,i) = ∑_{z in g} k_z^p P_z W_i

with weight one when p=0 and omitting p=1 on b. Within a group
use H with the corresponding power of j. Across sides sum the
pair entries of §3, restricting the first group to neighbours
of v when p=1 and the second to neighbours of w when its power
is one. This counts the desired inner product 56, 7 or 1 times
for zero, one or two restrictions. In the last case the missing
diagonal v=w contributes zero by triangle freedom.

For each column z in the table (g,j), append to the projected
labels the vectors P_z G(h,0,i) for all groups h on the opposite
side. Call the summed mixed entries L and the summed new Gram
entries Q. Omit opposite groups necessarily orthogonal to g.
Use the state sum on that side and match the sums of j^p L
with the preceding group Gram matrix. At j=8, P_z annihilates
the projection of W₃ onto every opposite group since z sees all
of V. For d=0,5,7,8 impose that the Gram matrix of the opposite
group sums G(h,0,i) restricted to columns y with k_y≤8−d
dominates the sum of Q over columns z on this side with k_z≥d.
Indeed every omitted y is orthogonal to all such z by a common
V-neighbour. The assertion follows by projection contraction.

There is a second test on (g,j). For z in g let U be its set
of V-neighbours, S the sum of f on U, and Π the projection
onto the opposite column context. Sum Gram matrices of

    J_z=2(Π_C+Π)f_z−f_z,   f_x, f_u, S, Π_U f_z, W₃−S.

Triangle freedom gives |J_z|²=t_z. Against an adjacent row
f_i in C the entry is [f_z,f_i], against a non-neighbour it
is 2[Π f_z,f_i]. The latter terms use L and the state sum,
since Π f_z is orthogonal to all adjacent rows.
The inner product of J_z with Π_U f_z is |Π_U f_z|². Denote
the sum of this last quantity by F and the sum of t(U) by M.
For unit rays g_i we have

    E−F = ∑_z ∑_{v in U} (t_v−t_z)|⟨g_v,g_z⟩|²,
    M−jn ≤ E−F ≤ n−H₀₀.

The lower bound uses t_z≤1 and the upper bound uses t_v≤1
and Bessel. Apply §2 to the masses here, including the sums of
t_x and t_u over the complementary class within group g.

## 5. One marked row and exact verification

Group v in V by three bits recording contacts with R,L,T. Use
the same construction as §3 omitting w, now using all the
contact bounds of §1. When v misses R and L the far-pair
inequalities apply to u,v. Forgetting the w mark in all pair
matrices gives seven copies of the corresponding cell entries
summed over these classes. The total contacts with group g equal
the sum of jn for that group.

In the split case (3,3), exactly k rows meet T. After forgetting
the v mark the fixed labels and their group projections are
independent of v. Thus their Gram entries summed over these k
rows are k/8 times the corresponding sums over all eight rows.

Run the [checker](../search/degree30/verify_leaf_four.py) with
the [integer data](../search/degree30/leaf_four.json.gz).

    python -S search/degree30/verify_leaf_four.py

All scalar variables have magnitude at most 450. Each column
table sums at most seven terms bounded by nine. The cell counts
and entries sum at most 56 terms bounded by seven, since each
group contains at most seven columns and the state norm squared
is represented as nine times a count. Each G has squared norm
at most 8²·7=448. The checker uses the integer Gram factors
and multipliers as in [Theorem 3.93c](23-degree-moments.md).
Writing c₀ and e_i for the resulting constant and coefficients,
every case violates 0≤c₀+450∑|e_i|.

| m | r | k | Variables | Blocks | Upper bound |
|---:|---:|---:|---:|---:|---:|
| 2 | 2 | - | 3010 | 127 | -40813436086330627119031502 |
| 2 | 3 | - | 3010 | 127 | -88411701013700288832808758 |
| 2 | 4 | - | 3010 | 127 | -83261634922009613927444639 |
| 2 | 5 | - | 3010 | 127 | -62930031200304018603026802 |
| 2 | 6 | - | 2948 | 127 | -99538615197501860612094579 |
| 3 | 2 | - | 2733 | 125 | -95648934192578026316354890 |
| 3 | 3 | 1 | 2733 | 125 | -96901497085765028781544907 |
| 3 | 3 | 2 | 2733 | 125 | -72137093587218143653180045 |
| 3 | 3 | 3 | 2733 | 125 | -9273690839723679138256867 |
| 3 | 3 | 4 | 2733 | 125 | -99228286206187876272003952 |
| 3 | 3 | 5 | 2733 | 125 | -36413049391717816911492204 |
| 3 | 4 | - | 2733 | 125 | -97743920561612450983957459 |
| 3 | 5 | - | 2733 | 125 | -92658473924387670638572579 |

This proves the assertion. ∎

Numerical discovery used `generate.solve` with refinement and
`generate_projections.select_equations`, rounding dual factors
at scale 10¹³. Where necessary minimize ε with nonnegative
expressions relaxed by ε times their coefficient scale and
Gram matrices by 0.005ε times the identity. The checker uses
only the original constraints and standard-library integers.
