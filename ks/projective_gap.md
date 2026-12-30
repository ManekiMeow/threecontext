# A uniform projective-rank gap for Route A through twenty outcomes

**Theorem.** Partition the vertices of a K₄-free graph H into four independent sets of size d≤20. Prescribe orthogonality at all nonedges, allowing additional zeros. If each vertex x is assigned a rank-r projection P_x in dimension D, then

    D/r > d + 1/200.

In particular the projective rank of the orthogonality graph is at least d+1/200. No completeness is assumed. For the smaller sizes the same proof gives

    D/r ≥ d + 152/557   when d ≤ 19,
    D/r ≥ d + 1/3     when d ≤ 18.

These estimates concern arbitrary rank r. They also apply if the vertex groups are replaced by r-cliques with all prescribed orthogonalities retained between groups. The constants need not be sharp.

Use the actual contact graph, still K₄-free. Put τ=tr/r and δ=D/r−d≥0. We first treat d=20 and suppose δ≤1/200. The last section gives the modifications for smaller d. Write R_A=I−∑_{x∈A}P_x for the missing projection in a part A. Thus τ(R_A)=δ.

## Exact root states inside incomplete measurements

For x in A let K_x be the subspace of ran P_x orthogonal to the three other missing ranges, with a_x=dim K_x/r. Then a_x≥1−3δ. For every unit vector ψ in K_x the nonzero P_y ψ, normalized and grouped by the other three parts, give a positive three-context paradox. Thus every neighbourhood size n_x is at least 31 by Corollary 1.18 or directly the three-context event bound. Lemma 1.1 also gives

    ∥P_y ψ∥≤1/3    for ψ in K_x of norm one.

Let Q_i project onto the sum of all neighbours of x in part i. The three Q_i contain K_x, and their triple trace is zero. On the complement of K_x the reduced triple trace is −r a_x. The three-projection bound and the codimension argument in Corollary 1.5 give

    n_x ≤ 2(d+δ)−7a_x ≤ 2d−7+23δ,
    k_i ≤ d+δ−8a_x ≤ d−8+25δ,

where k_i counts the neighbours in that part. Indeed each nontrivial two-projection block costs one codimension of each projection and contributes at worst −1/8. By integrality n_x≤2d−7≤33 and k_i≤d−8≤12.

Every support has at least ten outcomes. To prove this, choose a unit vector ψ in K_x subject also to P_y ψ∈K_y for each neighbour y. These impose at most 3δr n_x further linear conditions, leaving dimension at least r(1−102δ)>0. Then all normalized components have mutual overlap at most 1/3 across parts by Lemma 1.1 applied at their own roots. A size-nine support would give H33 by Theorem 1.2, since both other context sizes are at most twelve. Its overlap 1/2 is impossible. A smaller support is excluded by the probability cap.

For each triangle T write δ_T for the number of outcomes of the fourth part orthogonal to its three vertices. Multiplicity at most two and the lower support bound imply Δ=max δ_T ≤ d−15 ≤5. Write m for the edge count. We have m≥62d.

## Principal pairs and the total lost trace

At an edge e=xy between A,B, choose principal vectors u_i,v_i of the two projections with ⟨u_i,v_j⟩=s_i δ_ij, s_i≥0, and let an average over i be denoted by a bar. Write

    a_e = overline s_i,       p_e = overline s_i² = τ(P_x P_y),
    ε_i = Re ⟨u_i,(R_C+R_D)v_i⟩,     μ_e = overline s_i ε_i,

where C,D denote the other two parts. Thus μ_e=Re τ(P_x (R_C+R_D) P_y). Put M=∑_e μ_e and N=∑_e overline (−ε_i)₊. We have

    M ≤12δ.                              (1)

For M, sum over all x,y for a fixed choice of their parts and one missing projection R_C. Nonedges vanish by trace cyclicity, so the sum is Re τ((I−R_A) R_C (I−R_B)) ≤δ. There are twelve choices.

Let F be the summed projection of all common neighbours of the edge in C and D. They are mutually orthogonal. Then Re ⟨u_i,F v_i⟩=2s_i−ε_i and Re ⟨u_i,(I−F)v_i⟩=−s_i+ε_i. Consequently

    2s_i−ε_i ≤ (∥F u_i∥²+∥F v_i∥²)/2 ≤ 1−s_i+ε_i.             (2)

Define the nonnegative sum

    X = ∑_e overline s_i(1−3s_i+2ε_i) = ∑_e(a_e−3p_e)+2M.

For t_T=Re τ(P_x P_y P_z) we have

    ∑_{T⊃e} t_T = 2p_e−μ_e,       ∑_{T⊃e}|t_T| ≤ a_e−p_e+μ_e.

Indeed the terms through e are averages of s_i Re⟨v_i,P_z u_i⟩. Bound the absolute values by AM–GM and (2). Subtract and sum as in the global triangle count to obtain 6∑_T (−t_T)₊≤X.

## The perturbed triangle count

At each root x put S_x=∑_{i<j} τ(Q_iQ_j). Define the nonnegative quantities

    J = ∑_{A<B} τ(R_A R_B),
    B = (1/2)∑_x ∑_i (n_x−k_i) τ(P_x R_i),

where i ranges over the three parts other than x's own. They count the terms in two ways:

    2B = ∑_x ∑_{i≠j} τ(R_i Q_j)
       = ∑_{xy edge} τ((P_x+P_y)(R_C+R_D)).

The first equality exchanges x with one of its neighbours, and in the last C,D are the parts not containing x,y. Thus ∑_e overline |ε_i| ≤ B by AM–GM, so ∑_e overline ε_i ≤ B−2N.

As in the [global triangle count](triangle_count.md), ∑_x S_x equals the sum over edges of the middle of (2) averaged over i. Since ∑_e p_e=6(d−δ)+J by summing (I−R_A)(I−R_B), we find

    ∑_x S_x ≤ m−18(d−δ)−3J−X+2M+B−2N.

The sum of t_T for triangles orthogonal to x is the real trace of the product of I−Q_i−R_i over the other three parts. Replace those three factors successively by I−Q_i. Each difference is Re τ(R_i U V), with projections U,V. Since UV+VU≥U+V−I by squaring U+V−I,

    Re τ(R_i U V) ≥ τ(R_i (U+V−I))/2.

The three lower bounds together at x give

    (3δ − ∑_{i≠j} τ(R_i Q_j) − ∑_{i<j} τ(R_i R_j))/2.

Indeed each unordered pair of missing projections is subtracted at the earlier replacement. Summing over x gives 6dδ−B−dJ. The real trace after replacement at x equals d+δ−n_x+S_x. Hence

    −(5/6)X ≤ ∑_T δ_T t_T
              ≤ 4d²−m−18d−X+(42−2d)δ+2B+(d−3)J−2N.           (3)

Put g=m−62d≥0. Since k_i≥10 and τ(P_x R_i)≤δ,

    2B ≤ 21(12δ−2J) + 3δ∑_x(n_x−31) = 21(12δ−2J)+6δg.

In (3) the J coefficient is now negative. At d=20,

    (6−36δ)g+X ≤ 1524δ−12N,                                    (4)

and there are n₃₁≥80−2g roots with n_x=31.

## An interlacing contribution from the 31-event roots

At each such root the supports have sizes (10,10,11). For every unit ψ in K_x all ten components in each ten are nonzero. A reduction to nine is impossible by Theorem 1.2 since the opposite ten would need at least twelve. By the strict bound on nine rows facing a ten in [the strict minor estimate](../search/unequal/TT_HIGH_STRICT.md), applied to this scalar three-context paradox, each of these twenty squared norms exceeds 2431/90000>27/1000.

Write c=24/25 and define for every edge

    H_e = overline (s_i²−1/9)₊,       L_e = overline (.027−s_i²)₊.

For s_i>1/3, equation (2) implies s_i²−1/9 ≤ (4/3)s_i ε_i. Also ε_i<0 implies s_i≤1/3. Therefore

    ∑ H_e ≤ (4/3)(M+N/3) ≤ 16δ+(4/9)N.                           (5)

For s in [0,1/3],

    s−3s² ≥ c(1/9−s²)−4(.027−s²)₊.

The difference is concave on each subinterval cut at √.027, so check the three endpoints. For s above 1/3 the principal summand in X remains nonnegative. It follows that

    overline s_i(1−3s_i+2ε_i)
        ≥ c(1/9−p_e+H_e)−4 L_e−(2/3) overline (−ε_i)₊.         (6)

Let P_K project onto K_x and put b_x=1−a_x. For y in either ten, compress T=P_x P_y P_x on ran P_x to K_x. The eigenvalues of T are s_i²; those of the compression are at least .027. With r b_x directions removed, the compressed eigenvalues dominate the bottom r a_x eigenvalues of T by interlacing. All eigenvalues below .027 lie among those bottom eigenvalues by the other direction of interlacing (a_x≥1/2). Thus

    τ((P_x−P_K)P_y) ≤ b_x/9 + H_e − L_e.

Indeed the top r b_x eigenvalues have normalized sum at most b_x/9+H_e, and the compressed sum exceeds the bottom sum by at least L_e.

Use a star to denote half the sum over these twenty directed contacts from all 31-event roots. Set R_* equal to half the sum of τ(P_x R_i) on their ten-element directions, so R_*≤6δ. Summing the interlacing bound uses ∑_{y in both tens} τ((P_x−P_K)P_y) = 2b_x−∑_{i ten} τ(P_x R_i), giving

    L_* ≤ (1/9)∑_{x:n_x=31} b_x + H_* + R_*.

Apply (6) to the same directed contacts; each edge is charged at most twice and X has nonnegative summands. Since the starred sum of 1/9−p_e is n₃₁/9+R_*,

    X ≥ c n₃₁/9 − (4/9)∑ b_x − (4−c)(H_*+R_*) − (2/3)N
      ≥ (8/75)(80−2g) − 174δ − 3N,

using (5) and b_x≤3δ on at most eighty roots. Equation (4) now requires

    128/15 + (6−36δ−16/75)g + 9N ≤ 1698δ ≤1698/200<128/15,

a contradiction. ∎

## Simpler bounds for smaller d

For any δ<1/3 the subspaces K_x are still nonzero, giving n_x≥31 and k_i≥9. Thus Δ≤5 for d≤19. In B the same argument gives B≤132δ+3δg. In place of the telescoping estimate before (3), use Re τ(R_i U V)≥−δ/8 for each of the three replacements, from UV+VU=(U+V)²−(U+V)≥−I/4. The same derivation yields

    4d(20−d) + (1−3δ)g + X/6 ≤ (174+11d/2)δ.

For d=19 this gives δ≥152/557>1/4. For d≤18 the assumption δ<1/3 is impossible, since k_i≥9 already requires d≥9. These two smaller-d arguments use no strict nine-row estimate. In place of the first section only nonzero K_x, n_x≥31 and k_i≥9 are needed.
