# At most five pairs without common neighbours

**Proposition 3.93a.** Let A be a ten-event context of a three-context
GHZ realization with positive probabilities, over ℝ or ℂ in any dimension.
There is no size restriction on B,C. Join two events of A in a graph H
if they have no common neighbour in either B or C. We call such pairs
*far*. Then

* H has at most five edges. At least 40 of the 45 pairs in A share
  a neighbour. If one event belongs to five far pairs, all far pairs
  contain it.
* **A perfect matching of far pairs requires |B| ≥ 20 and |C| ≥ 20.**
  In particular, if there are five far pairs below 50 events, some
  event belongs to at least two of them.
* Each x in A satisfies deg(x) + deg_H(x) ≤ |B|+|C|−10, where deg(x)
  is its total degree in the support. The bound is 10 in (10,10,10).

The proof uses the actual support. Write p_i=c_i, u_i=1−9p_i, so
u_i≥0 and ∑_{i∈A}u_i=1. Use E of Lemma 1.1 and the notation of
[Proposition 3.93](13-pair-reduction.md). In particular, for every i,

    ∑_{j∈N_H(i)} p_j ≤ u_i.                                      (1)

## 1. Localizing to events with a common neighbour

Fix x in A. Put U=N_H(x), W=A∖({x}∪U), h=|U|, k=|W|=9−h, c=p_x,
R=p(W), T={x}∪W and L=p(T)=c+R. By (1), 8c≤R, so k≥1.
Every neighbour of x sees only T in A, so its overlap with η=Π_T ψ
is its state amplitude. Let S and S′ be the projections of ψ onto
the B- and C-neighbours of x respectively. Then S,S′ and η−S−S′
are mutually orthogonal and their overlaps with g_x are √c,√c,−√c.
With α=‖S‖², β=‖S′‖², Bessel gives

    c (1/α + 1/β + 1/(L−α−β)) ≤ 1.

Thus α+β < L−c = R ≤ k/9. In B,C the probability cap on the
complements gives α+β ≥ (deg(x)+18−|B|−|C|)/9. Since k=9−h,
this proves the stated degree bound.

A related bound is useful if a neighbour b of x has N_A(b)={x}.
Then **p_b ≤ L/25**. Write V=(Π_B+Π_C)g_x and D=‖V‖².
By triangle freedom V is the projection of g_x onto all its neighbours.
Thus D=⟨g_x,V⟩≤1. For v=V−g_x/2 we have ‖v‖²=1/4 and
⟨η,v⟩=3√c/2. Put q=c/L. The component of v perpendicular to η has
squared norm (1−9q)/4. Its overlap with g_b equals
√(p_b/c)(1−3q)/2 since ⟨g_b,g_x⟩=√(p_b/c). Cauchy–Schwarz after
projecting g_b off η gives

    p_b/(L−p_b) ≤ q(1−9q)/(1−3q)² ≤ 1/24,

the last inequality equivalent to (1−15q)² ≥ 0. Here L>p_b because
L>α+β. This localizes the 1/25 bound of Proposition 3.83(b).

## 2. At most five far partners of one event

With V,D as above, V is orthogonal to the span of U, and
⟨ψ,V⟩=2√c. Removing its g_x component gives

    ⟨Π_W ψ,V⟩ = √c (2−D),     c/R ≤ D(1−D)/(2−D)².                 (2)

The inequality uses ‖V−Dg_x‖²=D(1−D). In particular D<1 since c>0.
Substituting E g_x = V−g_x/2−(3/2)√c ψ gives

    ∑_{i∈W} √p_i ⟨g_i,E g_x⟩ = √c (2−D−3R/2).

Each i in U has u_i≥c by (1). Thus d=∑_{i∈W}u_i=k−9R ≤ kc.
Self-adjointness, ‖E g_i‖²=u_i/4 and Cauchy–Schwarz give

    1 < 2−D ≤ 3R/2 + (∑_{i∈W} √(p_i u_i))/(2√c)
            ≤ 3R/2 + √(Rd/c)/2 ≤ k/3,                            (3)

using R≤k/9. Therefore k≥4, or h≤5.

## 3. Counting far pairs

Now choose x of maximum far degree h. Let m be the number of edges of H
and d_i the degree of i in H. By (1), 9u_i + ∑_{j∈N_H(i)}u_j ≥ d_i.
Summing gives

    2m ≤ 9 + ∑_i d_i u_i ≤ 9 + h.

In case of equality in the last inequality, all vertices with u_i>0
have degree h. This includes every nonisolated vertex by (1). Thus
m=7 would require h=5 and degree sum 14 divisible by five, impossible.
For m=6, the case h=3 would require four nonisolated vertices forming
a complete graph, with u_i=0 on the other six. Then at x we have
d=0 and R=2/3, contradicting (3). It remains to exclude m=6 for h=4,5.

**Case h=4.** For i≠x put w_i=u_i−c if i∈U, and w_i=u_i otherwise.
These numbers are nonnegative and sum to 5c. With N′ and d′ denoting
neighbours and degrees in H−x, (1) gives

    9w_i + ∑_{j∈N′(i)}w_j ≥ (1−c)d′_i.

There are two edges in H−x. If disjoint, sum the four endpoint
inequalities to get 5c ≥ 2(1−c)/5. For a path, weight the two endpoint
inequalities by 8/79 and the middle one by 7/79. This gives
5c ≥ 30(1−c)/79. Both are impossible since c≤R/8≤5/72.

**Case h=5.** Here k=4, d=4−9R≤4c and c≤R/8≤1/18. Equation (3) gives

    1 < 2−D ≤ 3R/2 + (∑_{i∈W} √(p_i u_i))/(2√c)
            ≤ 2/3 + √(d/c)/3.

The right side of (2) decreases for D≥2/3. Let y,z be the endpoints
of the unique edge of H−x, put t=u_y+u_z and let j of these endpoints
be in U. Summing (1) at y,z gives 10t ≥ 2+9jc.

* If j=2, d≤6c−t ≤ (21c−1)/5, so d/c≤3/5. This contradicts the last
  display.
* If j=1, say y∈U, then t≤5c gives c≥2/41. Hence c/R≥9/82, forcing
  D<0.81 by (2). Moreover 9u_y≥1+9c−u_z≥1+5c, so d≤5c−u_y gives
  d/c≤(40−1/c)/9≤22/9. Thus 2−D≤2/3+√22/9<1.19, impossible.
* If j=0, 4c≥d≥t≥1/5 gives c≥1/20, R≤19/45 and c≤19/360. Hence
  c/R>1/9, forcing D<0.8. Here d−t≤4c−1/5≤1/90. Split the middle
  sum in the display over y,z and the two other events of W and apply
  Cauchy–Schwarz separately. Since p_y+p_z≤1/5,

      2−D ≤ 19/30 + [√(4c/5) + √((2/9)(1/90))]/(2√c)
           ≤ 19/30 + √(1/5) + 1/9 < 1.2,

  again impossible.

## 4. A perfect matching forces a fractional triangle decomposition

Suppose there are five disjoint far pairs. Each pair has mass at most
1/5 by (1), so all attain equality. Applying (1) at both ends gives
p_i=1/10 for all i in A. Write i′ for the partner of i. Since i and i′
have no common neighbour, ⟨g_i′,E g_i⟩=−3/20. As Eψ=0 and
‖E g_i‖²=1/40, equality in Cauchy–Schwarz gives

    E g_i = −(g_i′ − ψ/√10)/6.

Thus S_A is invariant under F=Π_B+Π_C. In its event basis the restriction is

    F|_{S_A} = I/2 − J/6 + (1 · 1ᵀ)/6,

where J swaps partners and 1 is the all-ones vector. Its eigenvalue on
ψ is 2. On S_A ∩ ψ^⊥ the eigenvalues are 1/3 and 2/3. Now Δ=Π_B−Π_C
annihilates ψ and anticommutes with F−I. In an eigenbasis on S_A ∩ ψ^⊥
every entry of Δ between two basis vectors vanishes, since the two
eigenvalues of F−I have strictly negative sum. Consequently the
compressions of Π_B and Π_C to S_A both equal half the displayed matrix.

Fix one side, say B. For every b adjacent to i, the edge formula and
g_b ⟂ g_i′ give ⟨g_b,g_i⟩=(√10/3)√p_b. Expanding ψ in A therefore
shows that b sees exactly three events in A. They form a triangle in
the complement of H. For each nonpartner pair i,j the compression
gives

    1/12 = ⟨g_i,Π_B g_j⟩ = (10/9) ∑_{b adjacent to i,j} p_b.

Thus the 40 edges of the complete graph minus the matching carry a
fractional triangle decomposition. Give each triangle arising from b
weight 40p_b/3 and merge identical triangles by adding weights.
Every edge has total weight one.

Remove all triangles of weight one and their edges. If e edges remain,
e≡1 modulo 3 and all vertex degrees are even. Each remaining edge is
in at least two distinct remaining triangles, so every nonisolated
vertex has degree at least four. Hence e≥10. The number of distinct
triangles before removal is at least

    (40−e)/3 + ceil(2e/3).

This is at least 20 for e≥19. There are three smaller possibilities.

* If e=10 the remaining graph is a complete graph on five vertices.
  The total remaining triangle weight is 10/3, and the weight at each
  vertex is two. The unique possible triangle avoiding the endpoints
  of any edge has weight 10/3−2−2+1=1/3. Thus all ten triangles occur,
  in addition to the ten removed.
* If e=13 there are at most six nonisolated vertices of even degree,
  each of degree at most four. The degree sum cannot reach 26.
* If e=16, eleven remaining triangles would give 33 edge incidences,
  just one more than twice the number of edges.
  Exactly one edge would occur three times and all the rest twice.
  The total multiplicity at either endpoint of this edge would be odd,
  whereas each incident triangle contributes two. Hence there are at
  least twelve remaining triangles and eight removed ones.

Therefore |B|≥20. The same proof applies to C. ∎
