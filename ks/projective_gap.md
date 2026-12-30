# A uniform projective-rank gap for Route A through twenty outcomes

**Theorem.** Partition the vertices of a K₄-free graph H into four independent sets of size d≤20. Prescribe orthogonality at all nonedges, allowing additional zeros. If each vertex x is assigned a rank-r projection P_x in dimension D, then

    D/r > d + 1/250.

In particular the projective rank of the orthogonality graph is at least d+1/250. No completeness is assumed. For the smaller sizes the same proof gives

    D/r > d + 1/5     when d ≤ 19,
    D/r ≥ d + 1/3     when d ≤ 18.

These estimates concern arbitrary rank r. They also apply if the vertex groups are replaced by r-cliques with all prescribed orthogonalities retained between groups. The constants need not be sharp.

Use the actual contact graph, still K₄-free. Put τ=tr/r and δ=D/r−d≥0. For a contradiction suppose δ≤1/250 at d=20, δ≤1/5 at d=19, or δ<1/3 at d≤18. Write R_A=I−∑_{x∈A}P_x for the missing projection in a part A. Thus τ(R_A)=δ.

## Exact root states inside incomplete measurements

For x in A let K_x be the subspace of ran P_x orthogonal to the three other missing ranges, with a_x=dim K_x/r. Then a_x≥1−3δ. For every unit vector ψ in K_x the nonzero P_y ψ, normalized and grouped by the other three parts, give a positive three-context paradox. Thus every neighbourhood size n_x is at least 31 by [Corollary 1.18](../RESULTS.md). Lemma 1.1 also gives

    ∥P_y ψ∥≤1/3    for ψ in K_x of norm one.

Let Q_i project onto the sum of all neighbours of x in part i. The three Q_i contain K_x, and their triple trace is zero. On the complement of K_x the reduced triple trace is −r a_x. The three-projection bound and the codimension argument in Corollary 1.5 give

    n_x ≤ 2(d+δ)−7a_x ≤ 2d−7+23δ,
    k_i ≤ d+δ−8a_x ≤ d−8+25δ,

where k_i counts the neighbours in that part. Indeed each nontrivial two-projection block costs one codimension of each projection and contributes at worst −1/8. At d=20 integrality gives n_x≤33 and k_i≤12. At d≤19 we use only k_i≤d. Also d≥11 since n_x≥31.

**At d=20** every support has at least ten outcomes. To prove this, choose a unit vector ψ in K_x subject also to P_y ψ∈K_y for each neighbour y. These impose at most 3δr n_x further linear conditions, leaving dimension at least r(1−102δ)>0. Then all normalized components have mutual overlap at most 1/3 across parts by Lemma 1.1 applied at their own roots. A size-nine support would give H33 by Theorem 1.2, since both other context sizes are at most twelve. Its overlap 1/2 is impossible. A smaller support is excluded by the probability cap.

For each triangle T write δ_T for the number of outcomes of the fourth part orthogonal to its three vertices. At d=20, multiplicity at most two and the lower support bound give Δ=max δ_T ≤ d−15 = 5. At d≤19 each support still has at least nine outcomes from the probability bound at any unit vector of K_x. This gives Δ≤d−14≤5. Write m for the edge count. We have m≥62d.

## Principal pairs and the total lost trace

At an edge e=xy between A,B, choose principal vectors u_i,v_i of the two projections with ⟨u_i,v_j⟩=s_i δ_ij, s_i≥0, and let an average over i be denoted by a bar. Write

    a_e = overline s_i,       p_e = overline s_i² = τ(P_x P_y),
    ε_i = Re ⟨u_i,(R_C+R_D)v_i⟩,     μ_e = overline s_i ε_i,

where C,D denote the other two parts. Thus μ_e=Re τ(P_x (R_C+R_D) P_y). Put M=∑_e μ_e and B=∑_e overline |ε_i|. We have

    M ≤12δ,      B ≤12bδ,     b=12 at d=20 and b=d otherwise.                              (1)

For M, sum over all x,y for a fixed choice of their parts and one missing projection R_C. Nonedges vanish by trace cyclicity, so the sum is Re τ((I−R_A) R_C (I−R_B)) ≤δ. There are twelve choices. For B use Cauchy and AM–GM to bound one missing projection by (τ(P_x R_C)+τ(P_y R_C))/2 after averaging, then sum using the degree bound b.

Let F be the summed projection of all common neighbours of the edge in C and D. They are mutually orthogonal. Then Re ⟨u_i,F v_i⟩=2s_i−ε_i and Re ⟨u_i,(I−F)v_i⟩=−s_i+ε_i. Consequently

    2s_i−ε_i ≤ (∥F u_i∥²+∥F v_i∥²)/2 ≤ 1−s_i+ε_i.             (2)

Define the nonnegative sum

    X = ∑_e overline s_i(1−3s_i+2ε_i) = ∑_e(a_e−3p_e)+2M.

For t_T=Re τ(P_x P_y P_z) we have

    ∑_{T⊃e} t_T = 2p_e−μ_e,       ∑_{T⊃e}|t_T| ≤ a_e−p_e+μ_e.

Indeed the terms through e are averages of s_i Re⟨v_i,P_z u_i⟩. Bound the absolute values by AM–GM and (2). Subtract and sum as in [the global triangle count](triangle_count.md) to obtain 6∑_T (−t_T)₊≤X.

## The perturbed triangle count

At each root x put S_x=∑_{i<j} τ(Q_iQ_j). The triangles orthogonal to x are counted by the real trace of the product of I−Q_i−R_i over the other three parts. Replacing the three factors successively by I−Q_i changes this trace by terms Re τ(R_i U V), with U,V orthogonal projections. Each such term is at least −δ/8 since UV+VU=(U+V)²−(U+V)≥−I/4. Thus the original real trace is at most

    d+δ−n_x+S_x+3δ/8.

Also ∑_x S_x equals the sum over edges of the middle of (2) averaged over i. Since ∑_e p_e≥6(d−δ) by summing (I−R_A)(I−R_B), we find

    ∑_x S_x ≤ m−∑_e a_e+B ≤ m−18(d−δ)−X+2M+B.

Combine these estimates and sum over 4d roots:

    −(5/6)X ≤ ∑_T δ_T t_T
              ≤ 4d²−m−18d−X+(18+11d/2)δ+2M+B.

By (1),

    m+X/6 ≤ 4d²−18d + (42+11d/2+12b)δ.                                   (3)

For d<20 this contradicts m≥62d. In fact 4d(20−d)≤(42+35d/2)δ would give 76≤74.9 at d=19, and at least 144 on the left against less than 119 on the right at 11≤d≤18. At d=20 the coefficient of δ in (3) is 296. Set g=m−62d≥0. The number n₃₁ of 31-event neighbourhoods is at least 80−2g.

## A uniform contribution from every 31-event root

At such a root the supports have sizes (10,10,11). For every unit ψ in K_x all ten components in each ten are nonzero. A reduction to nine is impossible by Theorem 1.2 since the opposite ten would need at least twelve. By the strict bound on nine rows facing a ten in [the strict minor estimate](../search/unequal/TT_HIGH_STRICT.md), applied to this scalar three-context paradox, each of these twenty squared norms exceeds 2431/90000, hence each norm exceeds 4/25.

For any of these twenty edges, the min-max principle implies that the fraction of principal singular values below 4/25 is at most 1−a_x. On [4/25,1/3] one has

    s−3s² ≥ (24/25)(1/9−s²),

since 9s/(1+3s)≥36/37. Outside this interval the summands defining X remain nonnegative by (2). Thus, on any such edge,

    overline s_i(1−3s_i+2ε_i)
        ≥ (24/25)(1/9−p_e−(1−a_x)/9) − (2/3) overline |ε_i|.

Indeed values above 1/3 only give negative terms in 1/9−s². Summing over the twenty neighbours uses ∑ p_e≤2 there. Sum over the 31-event roots and divide by two, using nonnegativity because every edge has been counted at most twice. By (1) and 1−a_x≤3δ this gives

    X ≥ (24/25)(n₃₁/9 − (10/9)·80·3δ) − (2/3)B
      ≥ (8/75)(80−2g) −352δ.

But (3) requires 6g+X≤1776δ. Consequently

    128/15 + (6−16/75)g ≤ 2128δ ≤ 2128/250 < 128/15,

a contradiction. ∎
