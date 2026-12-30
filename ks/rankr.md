# Four complete rank-r measurements require at least 21 outcomes in Route A

Let four measurements each be d mutually orthogonal projections of rank r summing to the identity on ℂ^(rd). The graph has one vertex per outcome and xy is an edge if P_x P_y ≠ 0. Suppose this graph is K₄-free. Then

* d ≥ 21, independently of r.
* At d=21 the total number of edges m is strictly below 66d. In particular at least one root gives a 31- or 32-event three-context paradox.

Here d counts outcomes per measurement. They apply also to any prescribed K₄-free graph allowing those nonorthogonalities. Thus on four cliques of size d≤20, every rank-r orthogonal representation of its orthogonality graph needs dimension at least rd+1.

Use τ = tr/r. For any edge xy, choose orthonormal principal pairs a_j in ran P_x and b_j in ran P_y with ⟨a_i,b_j⟩=δ_ij s_j, 0≤s_j≤1. Let

    a_xy = mean_j s_j,        p_xy = mean_j s_j² = τ(P_x P_y).

The common neighbours of the edge in the two remaining measurements form an orthogonal family by K₄-freeness. Let R be their summed projection. As in the rank-one argument, ⟨a_j,R b_j⟩=2s_j, since the noncommon terms vanish in each resolution. Also ⟨a_j,(I−R)b_j⟩=−s_j. Consequently

    2s_j ≤ (∥R a_j∥² + ∥R b_j∥²)/2 ≤ 1−s_j.

Thus ∥P_x P_y∥≤1/3, and a_xy≥3p_xy.

## Local restrictions

For a fixed root x let Q_i be the projection onto the sum of all neighbours in part i among the three remaining measurements. Then Q_i contains P_x and tr Q_1 Q_2 Q_3=0. On the orthogonal complement of P_x the reduced projections therefore have triple trace −r. Applying Lemma 1.4 and the two-projection codimension argument in Corollary 1.5 of [RESULTS.md](../RESULTS.md), with ranks and dimensions scaled by r, gives

    n_x ≤ 2d−7,    and each individual support size ≤ d−8.

For the latter, each nontrivial two-projection block contributes at worst −1/8 and consumes one codimension of each of the two projections, so at least 8r blocks are necessary.

Every unit vector ψ in ran P_x gives a three-context paradox by taking all the nonzero P_y ψ, normalized, in each other measurement. Their inter-context overlaps obey the same 1/3 cap. By Corollary 1.18, n_x≥31. For d≤21 every ψ has at least ten nonzero components in each other measurement. Indeed there must be at least nine by the cap. A nine-event context with the other sizes at most thirteen contradicts §5.17 (or the opening argument of [the nine-event reduction](route_a_extensions.md)). In particular all contacts of any ten-element support are invertible as maps ran P_x→ran P_y. Otherwise a kernel vector would have at most nine components in that measurement.

## The global count

Write t_T=Re τ(P_x P_y P_z) for a triangle T=xyz. For an edge e=xy,

    ∑_{T⊃e} t_T = 2 p_xy,        ∑_{T⊃e} |τ(P_x P_y P_z)| ≤ a_xy−p_xy.

Indeed each triangle trace is the mean of s_j ⟨b_j,P_z a_j⟩, and the sum over z of the absolute values for each j is at most s_j(1−s_j), by the common-neighbour estimate. Put X=∑_e(a_e−3p_e)≥0. Then 6∑_T (−t_T)₊≤X.

The rest of [the global triangle count](triangle_count.md) applies with normalized trace. For each root x, write S_x=∑_{i<j} τ(Q_iQ_j). The trace of the product of the three complementary projections gives

    ∑_T δ_T t_T = 4d²−2m + ∑_x S_x.

Here δ_T counts outcomes in the fourth measurement orthogonal to the triangle. Each S_x sums p_yz over edges between neighbours of x. The sum of S_x over all x is also the sum over edges xy of the mean of (∥R a_j∥²+∥R b_j∥²)/2. Hence ∑_x S_x ≤ m−∑_e a_e = m−18d−X. Writing Δ=max δ_T gives

    m + (1−Δ/6)X ≤ 4d²−18d.

For d≤21 one has Δ≤d−15, since three supports of size at least ten have multiplicity at most two at each position. Also m≥62d. This excludes d<20. At d=20 equality forces n_x=31 throughout, hence supports (10,10,11), and X=0. All principal singular values are then 0 or 1/3. Since ten-element contacts are invertible, all ten contribute p=1/9, impossible.

## Equality at d=21

If m=66d at d=21, equality is necessary in the common-neighbour upper bound for every principal pair. In particular

    (I−R)(a_j+b_j)=0.                                         (1)

Also equality holds in 6∑_T(−t_T)₊≤X. This is automatic if X=0 and otherwise follows since Δ=6 is necessary. For each triangle choose σ=±1 to be the sign of its real trace, taking either sign at trace zero. Then for each edge xy of the triangle and each s_j>0,

    P_z b_j = σ P_z a_j.                                     (2)

Indeed along the edge the sum of the nonnegative slacks of

    s_j Re(σ ⟨b_j,P_z a_j⟩) ≤ (s_j/2)(∥P_z a_j∥²+∥P_z b_j∥²)

over all j,z is zero. This also covers zero traces. Let S_y=(P_x P_y P_x)^(1/2) on ran P_x, with S_z similarly defined. Equation (2) gives P_z P_y P_x = σ P_z S_y on that space. Interchange y,z, multiply by P_x on the left and compare adjoints to obtain

    S_z² S_y = S_z S_y².                                     (3)

### No ten-element support at equality

Suppose x has ten neighbours in part A. Take any edge xy into another part and a positive principal value s with unit principal vector a in ran P_x. Each common neighbour z in A has S_z invertible, so (3) gives S_z a=s a. Expanding ⟨a,b⟩=s in A and using (2) yields

    1/s = ∑_{z common in A} σ_xyz.

Thus 1/s=j is an integer at least three. There are at least j common neighbours, each contributing 1−9/j² to the sum of the deficits 1−9∥P_z a∥² over the ten neighbours. That sum is one. Since j−9/j>1 for j≥4, necessarily j=3.

This proves that all positive principal values from x into either other part are 1/3. The same holds for any edge xz into A. For a unit eigenvector u of S_z with positive eigenvalue, expansion of its principal overlap in another part supplies a common neighbour y with S_y u≠0. The adjoint of (3) after cancelling S_z on the left gives S_y S_z=S_y²=S_y/3. Hence the eigenvalue is 1/3. This contradicts the ten invertible contacts.

### Eleven everywhere is also impossible

The average neighbourhood size is 33. With no ten-element supports, all support sizes are eleven. Thus Δ≤4 and X=0. Every block has only singular values 0 and 1/3.

Fix a root x. For each neighbour y let K_y be the kernel of P_y restricted to ran P_x. Call y deficient when K_y≠0. Each part has deficient neighbours by completeness. Within the same part, any two such kernels intersect trivially, since a common kernel vector would have at most nine nonzero components there.

For any y write h_A(y) for its number of contacts into part A of the neighbourhood of x. This number is at most five. In fact any unit u in ran P_x perpendicular to K_y has principal value 1/3 against y. At this value the common projections in either part carry exactly 1/3 of its mass, by (2) and the edge expansion (or equality in common-neighbour Cauchy). The other 2/3 requires at least six neighbours. If h_A(y)=5, all six noncommon neighbours z in A therefore satisfy ∥P_z u∥=1/3 for every such u, whence

    K_z ⊆ K_y     whenever z in A is nonadjacent to y.          (4)

Every deficient y has at least **nine deficient neighbours** among the two other parts. To see this take a unit b in ran P_y perpendicular to ran P_x, possible because both projections have equal rank. By (1), R b=b. Indeed the zero singular pairs may be chosen with either sign, so (1) holds for a_j+b_j and a_j−b_j. If z is a nondeficient common neighbour, its whole range is spanned by principal vectors for xz of value 1/3. Each such vector has the same projection onto y as its partner in ran P_x by equality in common-neighbour Cauchy. It is therefore orthogonal to b. Thus the mass of b on R is supplied by deficient neighbours only, each contributing at most 1/9. This proves the assertion. Combined with h≤5, it implies at least four deficient neighbours in each of the two other parts.

Each part A must now contain at least eight deficient neighbours of x. Indeed choose a deficient pair joined across the other two parts, which exists by the preceding paragraph. Their sets of deficient neighbours in A are disjoint by triangle-freeness in the neighbourhood of x.

Finally fix two parts A,B. If q deficient vertices y in B have h_A(y)=5, every deficient z in A meets all but at most one of them, by (4) and the trivial intersections in B. For q≥1 counting edges gives

    5q ≥ 8(q−1),     hence q≤2.

Each deficient vertex of B must have five contacts in at least one of the two opposing parts since it has at least nine in total. Thus B contains at most four deficient vertices, contradicting the lower bound of eight. ∎

## Further bounds that transfer without new combinatorics

All second- and third-moment bounds in [the collision estimates](effective.md) transfer with p_xy=τ(P_x P_y). Indeed the pinching inequalities use the scalar state τ(P_z′ · ) of each rank-r coordinate, and Jensen holds for that state. All sums of traces use τ. The singular-value bound replaces ρ_j by

    ∑ p_xy^j a_xy / ∑ p_xy^j ≥ 3∑ p_xy^(j+1) / ∑ p_xy^j ≥ 3/k,

for j=1,2. Thus d ≥ 8k/(5−9/k), the support inequality with L=(1−3/k)/2 holds, and d>(29/18)k. For flat scalar probabilities p_xy=0 or 1/k the proof of [the third-moment estimate](flat_density.md) applies too, giving d>7k/4 even without isoclinic blocks. Its only use of principal angles is t<1/2, which follows from a_xy≥3/k on each contact.
