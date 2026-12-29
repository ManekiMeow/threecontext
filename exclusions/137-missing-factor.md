# Six distinct partners on each ordered side

**Theorem 3.48bd (six partners).** Given two ten-event contexts A,B in a positive three-context GHZ
realization, some event in A has at least **six distinct partners through B**.
That is, six other events of A each share a B-neighbour with this event.
The third context can have arbitrary size. This works over both fields and
in every dimension, with no degree or symmetry assumption. It persists on
triangle-free extensions. In a (10,10,10) realization this gives a witness
in each of the six ordered directions. The proof does not require the witnesses to coincide.

The proof uses the reflection of [note 129](129-missing-projection.md)
on the same vectors as the incidence inequality of
[note 22](22-ten-row-bound.md). It first gives a weighted obstruction
for arbitrary B,C when A alone has size ten.

## A fractional factor obstruction

In any positive three-context GHZ realization take A with ten events.
On A join two distinct events in H if they have **no common B-neighbour**.
There is no size restriction on B or C. The assertions work over either
field in every dimension and survive triangle-free extensions.

**Theorem 3.48be (fractional factor).** For every nonnegative symmetric stochastic matrix W supported
on H, necessarily

    ∑_{i∈A} p_i ∑_j W_ij² > 63/250.

In particular H cannot support a fractional 4-factor, meaning edge weights
in [0,1] of sum four at every vertex. Equivalently, writing e_H(U,V) for
the ordered count from U to V, there are nested sets U⊆V⊆A with

    e_H(U,V) < 4 (|U|+|V|−10).                                     (1)

## A matrix test linear in the probabilities

Use the weighted vectors f_i=√p_i g_i with ∑_{i∈A} f_i=ψ. Set
S_v=N_A(v), k_v=|S_v| and r_vi=⟨g_v,f_i⟩/√p_v for v in B or C.
These coefficients vanish outside S_v and sum to one on S_v, so k_v≥1.
Write p for the column of probabilities in A. Let J be a real
symmetric positive definite matrix on A, R=J⁻¹, and λ any real column. Then

    L_B = pᵀ diag(R) − 2pᵀRλ + λᵀRλ
        ≥ ∑_{v∈B} p_v (r_v+λ)[S_v]† J[S_v,S_v]⁻¹ (r_v+λ)[S_v].      (2)

Here Π_C denotes the full projection. Take the columns
(2Π_C−I) f_i − λ_i ψ. Their Gram is
diag(p)−pλᵀ−λpᵀ+λλᵀ by the reflection in [note 129](129-missing-projection.md).
Taking the trace against R gives L_B. Projecting on B can only decrease
it. The row on v in B has entries −√p_v(r_vi+λ_i) on S_v by triangle
freedom. For a row z with prescribed entries on S, the minimum of
z R z† is z[S] J[S,S]⁻¹ z[S]† by square completion. This proves (2).

The proof uses the same weighted contact columns as
[note 22](22-ten-row-bound.md), so those costs can be added **before**
minimizing over r_v. More precisely choose (J_B,λ_B) and (J_C,λ_C)
independently, and any real matrix M on A. Then

    L_B+L_C+∑_{i∈A} p_i ‖M_{·i}‖²
       ≥ ∑_{Y=B,C} ∑_{v∈Y} p_v min_{1ᵀr=1}
          [ ‖M[S,S]r‖² + (r+λ_Y[S])ᵀ J_Y[S,S]⁻¹(r+λ_Y[S]) ],      (3)

with S=S_v. Indeed project each ∑_i M_{ji} f_i onto the neighbours
of j in B and C. They form one orthonormal family by triangle freedom,
so Bessel and summation over j give the first cost on the same r_v.
Their imaginary parts can be dropped in both costs. The
minimum is rational for rational choices and uses positive definite
block solves. For example let T=M[S,S], D=J_Y[S,S]⁻¹,
P=(TᵀT+D)⁻¹ and z=Dλ_Y[S]. The minimum is

    λ_Y[S]ᵀDλ_Y[S] − zᵀPz + (1+1ᵀPz)²/(1ᵀP1).

One can use the deficit budget after summing as in
note 22, with no restriction on the support of M or J_Y.

## The collision estimate

Suppose now that J has unit diagonal and is supported off the diagonal
on H. Each J[S_v,S_v] for v in B is the identity. Set λ=l1 with
l=1/√6. By Cauchy, the v cost is at least

    (1+k_v l)²/k_v ≥ 2l+5/6,

where the excess is (k_v−2)(k_v−3)/(6k_v) ≥ 0 by integrality.
Therefore

    2l+5/6 ≤ ∑_i p_i [ R_ii − 2l (R1)_i ] + (1/6) 1ᵀR1.           (4)

This gives a test using only H on taking the average of the nine
largest bracket values, since p_i≤1/9. In it take J=I+tW for t=8/17.
The spectrum of W lies in [−1,1], so J is positive definite and
R1=1/(1+t) times the all-ones vector. The nonnegative entries of W
give (W^(2k+1))_ii≥0. For k≥1, W^(2k)≼W². Hence the Neumann expansion
gives

    R_ii ≤ 1 + t² (W²)_ii/(1−t²).

Substitution in (4) gives

    ∑ p_i (W²)_ii ≥ (1−t²)/t² [ (2+2/(1+t))/√6 − 1/6 − 5/(3(1+t)) ]
                     > 63/250.

The last strict comparison is equivalent to 1/√6 > 8573/21000. A fractional
4-factor divided by four would give ∑ W_ij²≤1/4 at every i.

## From the factor to a cut

Build the bipartite double cover of H with capacity one on each
permitted edge, capacity four from the source into each left vertex
and four from each right vertex to the sink. A flow of value 40 would provide the fractional
factor by averaging the matrix of edge flows with its transpose,
and the factor would itself supply such a flow.
By max-flow min-cut, some cut with U on the left source side
and V on the right sink side has capacity
4(10−|U|)+4(10−|V|)+e_H(U,V)<40. This proves (1). Replace U,V by
their intersection and union. This preserves the right side and
drops the nonnegative count from U∖V to V∖U by symmetry.

## Returning to two ten-event contexts

Use the graph H of pairs in A with no common B-neighbour and inequality
(4) above. We prove that H has minimum degree at most
three. By strict Hall expansion in [note 32](32-middle-hall.md),
[note 33](33-two-hall.md) and [note 35](35-three-hall.md), H has no
K_{a,b} for a,b≥2, a+b≥9. Indeed it suffices to consider a+b=9,
and the two sides would need disjoint neighbourhoods in B of combined
size at least eleven.

Suppose H has minimum degree at least four. Delete edges while preserving
this property, until no further deletion is possible. Continue to write H
for this subgraph. Every test matrix supported here is still allowed.
Call the vertices of degree greater than four high, and the others low,
referring throughout to degrees in H. High vertices are independent by
minimality. Denote their number by h, and their degrees by d_i.
Since high vertices send at least 5h edges to the other vertices,
5h≤4(10−h) and h≤4. The sum of the high degrees is even.
If h=0, apply the fractional factor obstruction directly. Otherwise
5≤d_i≤10−h for each high vertex.

## Controlling the irregular degrees

Use d_i=4 also at low vertices. Take

    W_ij = 1/√(d_i d_j) on edges, 0 otherwise,
    t=.47,     R=(I+tW)⁻¹,     b=1/(1+t),     q=t/(1−t²),
    l=1/√6,    a=2l/9,         g=1/6−a,       u_i=√(d_i/4)−1.

The nonnegative matrix W fixes the positive vector 1+u and has
spectrum in [−1,1], by diagonal similarity to a stochastic matrix.
In particular R exists. Write δ_i=1−9p_i, so ∑δ_i=1 in A.
The right side of (4) minus its left side is

    L=∑ p_i R_ii + g 1ᵀR1 + a δᵀR1 − 2l − 5/6 ≥ 0.

Write D_i=(W²−W⁴)_ii≥0. The Neumann expansion used above, now keeping
the cubic and bounding every even power from the fourth by W⁴, gives

    R_ii ≤ 1 + qt (W²)_ii − t³ (W³)_ii − qt³ D_i.                 (5)

We have 1/4−(W²)_jj=∑_{i~j}(1/4−1/d_i)/d_j. For i high, all
its neighbours have degree four and their probability is at least
(d_i−1)/9 in total. Therefore

    ∑ p_j (W²)_jj ≤ 1/4 − ∑_{i high} (d_i−4)(d_i−1)/(144 d_i).

Each triangle containing a high vertex i contributes at least 1/(36 d_i)
to ∑ p_j (W³)_jj, since its three probabilities sum to at least 2/9.
Denote by T_i the number of such triangles through i. These counts do
not overlap between high vertices.

To bound the other terms of L, put F=R−bI, so F(1+u)=0. Thus

    1ᵀR1 = 10b + uᵀFu ≤ 10b + (1−b+qth/4)∑ u_i².

Indeed uᵀWu=0 by independence. Dropping odd powers and bounding the
higher even powers by W² gives uᵀFu≤(1−b)‖u‖²+qt‖Wu‖². Now
‖Wu‖²≤h‖u‖²/4 by rowwise Cauchy, since each column of W indexed
by a high vertex has squared norm 1/4. Put

    m=∑_{i high} u_i/(2√d_i) ≤ 1/5.

The bound follows from d_i≤10−h for h=1,…,4. In fact Wu vanishes
on the high vertices and is at most m on the low vertices. Since
Wu≤m(1+u) entrywise, the same holds for all positive powers applied to u.
Consequently

    δᵀR1 = b − δᵀFu ≤ b + qm − (1−b−qm)δᵀu.

Here we dropped even powers starting at two. In (5) we may now charge
qt³ D_i/9 at every high vertex in place of qt³ p_i D_i. The cost of the
change fits in the last negative term, because D_i≤1/4, u_i>.118 for
high i, and a(1−b−q/5)·.118>qt³/36.

## Accounting for four-step returns

Suppose low vertices have at most w low neighbours each, and for
each high i write V_i for any lower bound on the number of two-edge
walks from i to a low vertex. Then after the preceding replacement,

    ∑_{i high} D_i/9 + ∑_{j low} p_j D_j
      ≥ ∑_{i high} [(4−w)V_i+(V_i−w)(d_i−4)]/(576 d_i).           (6)

Indeed for any vertices i,j put Z=N_H(i)∩N_H(j). The contribution
indexed by j to D_i is

    [ d_j ∑_{z∈Z} 1/d_z² − (∑_{z∈Z} 1/d_z)² ]/(d_i d_j) ≥ 0.

This follows by summing the first term over j to obtain (W²)_ii.
For i high and j low, all members of Z are low. With c=|Z|≤w,
the contribution is c(4−c)/(64 d_i), and in reverse order it is
c(d_i−c)/(64 d_i). Sum these two bounds separately, using
∑_{j low} c≥V_i and ∑_{j low} p_j c≥(V_i−w)/9. This proves (6).

## The degree count

Combining all the bounds gives L at most

    1 + qt/4 + 10gb + ab − 2l − 5/6
    + ∑_{i high} [
        g(1−b+qth/4)u_i² + aq u_i/(2√d_i)
        − qt (d_i−4)(d_i−1)/(144 d_i) − t³ T_i/(36 d_i)
        − qt³ [(4−w)V_i+(V_i−w)(d_i−4)]/(576 d_i) ].               (7)

Always T_i≥max(ceil(d_i(d_i−6)/2),1{d_i=6}). Indeed the d_i low
neighbours have only 10−d_i possible neighbours outside that set.
At d_i=6, zero triangles would force a forbidden K_{6,4}.

For h≤2, take w=4 and V_i=(4−h)d_i since each low vertex has at
least 4−h low neighbours. The possible high degree lists are
6, 8, 55, 57, 66, 68 and 77, with digits denoting individual degrees.
Two eights would force K_{2,8}.

For h=3,4 the only possibilities are listed below. Lists 677 and
6666 would force K_{3,6}. There are two exceptional arrangements
specified below. Otherwise use these bounds.

    degrees       w        V_i           lower bound on ∑T_i
       556        4       5,5,8                   3
       567        3       5,7,10                  7
       666        3       7,7,7                   7
      5555        2       2,2,2,2                 2
      5566        exceptional

Here is the count. Write m₀ for the number of edges among low vertices,
r_j the degree of low j among those vertices and k_j=r_j−(4−h) the
number of high vertices not adjacent to j. For high i write M_i for the low
vertices not adjacent to i. Thus

    2m₀=4(10−h)−∑_{i high} d_i,
    V_i=2m₀−∑_{j∈M_i}r_j,
    ∑ T_i=hm₀−∑_{j low} k_j r_j+∑_{i high} e(M_i),

where e counts internal edges. In the middle formula one may use
any smaller V_i. The last identity counts low edges with neither
endpoint in M_i and sums over all high i.

* In 567 and 666 the k_j sum to three with maximum two, since
  concentrating all three would force K_{3,6}. Thus m₀=5 and
  ∑ k_j r_j≤8.
* In 5555 the two low edges give k_j=r_j≤2, ∑ k_j²≤6.
* In 556 the k_j sum to five, m₀=6. If all k_j≤2, ∑ k_j r_j≤14.
  Otherwise their positive list is 311 or 32. In 311 the vertex
  of low-subgraph degree four must see at least one of the two vertices of
  low-subgraph degree two. Otherwise the four degree-one vertices would be
  exhausted, leaving the two unable to fill their degrees. This
  edge is internal to some M_i, so ∑ T_i≥18−16+1.
  In 32, the degree-four and degree-three vertices must meet as
  only five degree-one vertices remain in that subgraph. The degree-four vertex
  misses all high vertices and the degree-three vertex misses
  both high vertices of degree five. The other five low vertices are
  leaves within this subgraph, three on the first and two on the
  second. This gives the first exception up to relabelling.
* In 5566 the only low edge joins the two vertices missed by the
  respective high vertices of degree five. This is the other
  exception, also determined up to relabelling.

The [rational check](../search/degree30/check_missing_factor.py)
substitutes these bounds into (7), assigning triangles beyond the
individual lower bounds to a largest high degree. In every row the
upper bound is below −.00007. In the two exceptions take instead
J=I+.11H with H denoting the adjacency matrix. It is positive
definite by strict diagonal dominance. The average of the nine
largest bracket values in (4), plus 1ᵀR1/6−2l−5/6, is below −.001
in each case by direct inversion. This contradicts (4) throughout,
proving the claim. ∎

    python -S search/degree30/check_missing_factor.py --controls

The scalar bounds and the two inversions use rational arithmetic. The
optional controls test (2)–(4) with nonconstant test matrices, on H33
and its refinement in all six orderings. They do not impose the
ten-event degree conclusion on the other sizes.
