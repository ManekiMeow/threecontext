# Further restrictions on four K₄-free bases

Use the notation of [the global triangle count](triangle_count.md). Numbered results refer to [RESULTS.md](../RESULTS.md). A flag consists of an edge e and a choice of a third basis. Let hₑ, jₑ be its two common-neighbour counts in the other two bases. Both are positive by expansion in those bases.

The elementary nine-event argument below gives d ≥ 31. The
[computer-assisted strengthening](no9.md) gives **d ≥ 34** under the
B–C overlap cap alone. It therefore also applies after merging events
in A. The final **d ≥ 25** bound for six individually flat transitions
uses [the analytic exclusion](flat24.md) of the last case below.

## An unweighted count and strictness

Let L denote the minimum over triangles of the **sum** of their three support sizes in the fourth basis. Then

    d ≥ L − 6 ∑ₑ hₑ jₑ / ∑ₑ (hₑ + jₑ).

Indeed a triangle has no triple point among those three supports. Thus δ_T is d minus their size sum plus the three pairwise intersection counts. Across all triangles the latter counts add up to 2∑ hₑjₑ. The number of triangles is ∑(hₑ+jₑ)/3.

Inequality (1) of [the global triangle count](triangle_count.md) is **strict for every Δ > 0**. In particular Δ ≤ 6 always gives m < 4d² − 18d, except that Δ = 0 requires the separate observation X > 0. In fact X = 0 would give supports of size nine throughout, contrary to Theorem 1.2.

Suppose equality held with Δ > 0. Equality in the triangle estimates gives identical moduli on every triangle and real triangle products, as in the repository proof. For each edge ab phased so its overlap is s > 0, equality in the residual estimate gives

    (I − Pₑ)(a+b) = 0,

where Pₑ projects onto all common neighbours. Every neighbourhood N(a) is therefore connected. If b and c belonged to different components of N(a), then c would be orthogonal to b and every common neighbour of a and b. The displayed equality would give c ⟂ a. Thus each connected component of the whole graph has one common edge modulus 1/ℓ. Expanding one edge in either remaining basis and multiplying by its conjugate gives 1/ℓ² as a signed sum of terms 1/ℓ³. Every vertex of the component has k = ℓ² neighbours in each other basis and hₑ+jₑ = k−ℓ by equality in the residual estimate. In particular ℓ is integral, and ℓ ≥ 4 by Theorem 1.2.

Apply the unweighted count **within this component**, retaining the original ambient d. All neighbours of its vertices lie in it and L = 3k. Since 4hₑjₑ ≤ (k−ℓ)², this gives d ≥ 3(k+ℓ)/2. Write dᵢ for the size of the component in any one basis. These four sizes agree by regularity, and ∑ dᵢ = d. Thus

    m + X = ∑ᵢ 6dᵢ (kᵢ+ℓᵢ−3) ≤ 4d²−18d.

Since X > 0 and Δ > 0, equality in (1) is impossible.

## Dimension 21 or 22 admits no support of size d−8

We prove the stronger statements that every individual support is between 10 and 12 in d = 21 and between 10 and 13 in d = 22.

### A nine-event context in a K₄-free cover forces d ≥ 31

Write ψ for the root and A, B, C for its three neighbourhood contexts. Use phases giving positive root amplitudes √pₓ. Suppose |A| = 9. We only need the B–C overlap cap 1/3 and the fact that contacts attaining the cap have equal endpoint probabilities at the root. The latter follows from equality in common-neighbour Cauchy–Schwarz and is used only in dimension 30. In particular these hypotheses survive any compression of A that leaves B, C and the root unchanged. For a three-context paradox with nine events in A under these hypotheses, either B and C both have at least twenty events, or |B|+|C| ≥ 42. If either has at most seventeen events, |B|+|C| ≥ 48. At this first stage Corollary 1.5 gives d ≥ 28. We subsequently eliminate dimensions 28 through 30.

By Theorem 1.2 each B-event determines a triple on the nine A-points, and each point pair has total covering weight 1/12. Merge identical triples at the level of their weights. A triple has weight at most 1/12. Call one of weight 1/12 full, and the others light. For s distinct triples there are 3s−36 excess pair incidences. Each pair of a light triple occurs at least twice, so light triples account for at most 2(3s−36) incidences. There are at least 24−s full triples.

Suppose |B| ≤ 19, so there are at least five full triples. Two must be disjoint. Otherwise any full triple meets at most three others unless some point belongs to three full triples. In that case the last two pairs through that point force a fourth full triple there. A fifth cannot meet all four lines in that pencil. Call two disjoint full triples U,V, and let W denote the remaining three points. Every other triple meeting U meets V as well, since the total mass through a fixed point of U outside its full line is 1/4, accounted for by its three pairs into V. Likewise for V. Thus W is full too, and all other triples take one point from each group.

The C-events have the same partition property. Use (Π_B + Π_C)a = (a + ψ)/2 from Theorem 1.2 as in [§5.17](../RESULTS.md#517-h33-nine-neighbour-supports-and-covariant-constructions). For an original C-event c with triple T and a point a outside T, Theorem 1.2 gives

    ∑_{b through a, triple disjoint from T} √p_b ⟨c,b⟩ = √p_c / 2.

If T took two points in U and one in V, every disjoint B-triple would contain equally many points of U and V. Summing the equations over the remaining U-points and over the remaining V-points would give equal left sides and unequal right sides. Thus T is one of U,V,W or a transversal, and pair coverage forces all three groups full for C.

For two distinct groups i,j let mᵢ be the number of original B-events on i and nⱼ the number of original C-events on j. The normalized sums of the events weighted by √pₓ on i and j have overlap 1/2. Indeed the equations through any point of i have just the B-events on i when T is j. Cauchy–Schwarz and the 1/3 entry bound give mᵢ nⱼ ≥ 9/4, hence mᵢ+nⱼ ≥ 4. Summing over the six ordered pairs gives ∑(mᵢ+nᵢ) ≥ 12.

The transversal weights, multiplied by twelve, form a 3×3×3 array with every line sum one. Either its support consists of nine triples forming a Latin square, or there are at least fifteen distinct triples. To see this, take the three parallel 3×3 doubly stochastic slices. A nonpermutation slice has at least five positive entries, since a nonintegral entry forces a cycle of nonintegral entries and every row is nonempty. If one slice is a permutation, the other two sum to its complement, a six-cycle. The two slices are then both permutations or both positive everywhere on that cycle.

If neither design is affine, there are at least 30 transversal events altogether. Adding the twelve events on the three groups gives |B|+|C| ≥ 42. If either is affine, compress its bundles and apply the affine-plane equations of §5.17. All triples on the opposite side are then lines of that same plane. For each of its four parallel classes, the preceding multiplicity argument gives twelve events across B and C. Thus |B|+|C| ≥ 48. In particular this holds when |B| ≤ 17, since the nonaffine case needs three groups and fifteen transversals. Interchanging B and C completes the proof.


**A further edge count improves this to d ≥ 30.** Write b = |B|, c = |C| with b ≤ c and let D count the ordered choices of one original B-event and one original C-event whose triples are disjoint. The cap and triangle-freeness give

    D ≥ 9 tr(Π_B Π_C) ≥ 9(b+c−d+2).

Indeed the nine-event context gives eight common trine planes by the two-projection trace bound, contributing two to this trace besides one on the state. The remaining B- and C-directions, of dimensions b−9 and c−9, live in dimension d−17 and intersect in dimension at least b+c−d−1.

Suppose d ≤ 29, so b,c ≤ 21. If either design has a parallel class of full triples the other has that same class, by the point equations above. The affine case is already excluded. Thus each side has at least fifteen transversals, and equality must hold in all the counts giving b+c ≥ 42. Hence b = c = 21, there are fifteen distinct transversals each, and every group occurs twice per side, since mᵢ+nⱼ = 4 for i ≠ j. The group triples give 24 disjoint pairs, with no group–transversal pairs. On the 27 transversals, disjointness has matrix (J₃−I₃)⊗³, with constant eigenvalue 8 and operator norm 4 on the orthogonal complement of the constants. Projecting each support indicator off the constants gives

    D ≤ 24 + 8·15²/27 + 4(15−15²/27) < 135,

contrary to the trace bound.

Otherwise 20 ≤ b ≤ c ≤ 21 and there are at most four full B-triples. Let F be their number. For each point pair e write the multiplicity of e among the original B-events as

    m(e) = 2 − f(e) + x(e),

where f(e) is 1 if e is in a full triple and 0 otherwise. Thus x(e) ≥ 0 is integral, and X = ∑ x(e) = 3b−72+3F. For a fixed C-triple T, inclusion-exclusion gives

    # B-events disjoint from T
      ≤ b−18 + # full B-triples meeting T − (1/2) ∑_{e crossing T} x(e).

Here a crossing pair has exactly one endpoint in T. To see the formula, the number of B-events at a point i is 8 minus the number of full triples through i plus half the incident x-sum. Substitute this and m(e) into inclusion-exclusion. The omitted term is −m_B(T) − 1_{T full in B}, with m_B(T) the number of original B-events on T. It is nonpositive.

Each fixed triple has C-mass at least 1/6 disjoint from it, by the pair balances and the point masses 1/3. Each point pair has C-mass 1/2 meeting exactly one of its points. Since each event has mass at most 1/12 these give at least two and six C-events respectively. Thus

    D ≤ c(b−18) + F(c−2) − 3X.

For b = 20 necessarily F = 4. For b = 21 the upper bound is largest at F = 4. The resulting bounds on D for (20,20), (20,21), (21,21) are 112, 118, 130. The trace lower bounds are 117, 126, 135. All are impossible.


**Dimension 30 can be excluded too.** Continue with b ≤ c ≤ 22.

If either side has a parallel class of full triples, both have the same class. The affine case is excluded. Let M denote the total number of original events on the three groups across the two sides, and R the total number of transversals. Then M ≥ 12, R ≥ 30, M+R ≤ 44. If R > 30 there may be repeated transversals, so we apply the spectral estimate to fifteen distinct transversals on each side first. These give at most 4·15 + 4·15²/27 < 94 disjoint pairs, hence at most 93. The additional R−30 events give at most 8(R−30)+1 further pairs, since each is disjoint from at most eight distinct transversals and there can be at most one pair between two extra events. The groups give at most M²/4−M+3 pairs, since ∑ mᵢnᵢ ≥ M−3. For M = 12, 13, 14 the sum of these bounds is strictly less than 9(M+R−28), a contradiction.

If neither side has a parallel class then each fixed triple has at least **three** disjoint C-events. Indeed if it had only two they would both have probability 1/12 and the fixed triple would also have full C-mass 1/12 by inclusion-exclusion. Two disjoint full triples would then force a parallel class. Thus

    D ≤ c(b−18) + F(c−3) − 3X.

For each b this bound is largest at F = 4. In order (20,20), (20,21), (20,22), (21,21), (21,22), (22,22) the upper bounds are

    108, 114, 120, 126, 133, 146.

The trace lower bounds are 108, 117, 126, 126, 135, 144.

When c = 22 the C-tail fills the entire 13-dimensional complement of the state and trine planes. A B-event x has squared projection norm 3pₓ + (1−9pₓ) = 1−6pₓ onto C, using its trine squared norm 8pₓ. Thus its C-degree kₓ satisfies kₓ−9+54pₓ ≥ 0. Over the B-events covering any fixed point pair the sum of these slacks is a half-integer, since the total probability there is 1/12. Each of the 36 sums is at least 1/2 and each event occurs three times. This improves the degree lower bound to D ≥ 9b−54+6, excluding (22,22).

Only equality cases (20,20) and (21,21) remain. Applying the count in both directions, equality requires four full triples on each side, all disjoint B–C pairs to be actual contacts, and every such overlap to have modulus 1/3. The last condition forces p_b = p_c on every contact by the common-neighbour Cauchy equality applied to that edge with the root as common neighbour. Fix a full B-triple T represented by a single original event. All its disjoint C-events must then have mass 1/12 and there must be exactly three of them since their total mass is at most 1/4. The four full C-triples cannot meet T in exactly one of their number. Indeed four pairwise intersecting linear triples either form a pencil, in which case any three points meet at least two lines, or every covered point lies in two lines. To see the dichotomy, three lines concurrent at a point force a fourth there, and otherwise each line meets the other three at its three different points.

For completeness, at least one full B-triple is a single original event in both cases. A split full B-triple uses at least one extra original event and the distinct support has at least twenty members by the parallel-class argument. Thus at most one full B-triple is split. This completes the exclusion in dimension 30.

### A saturated largest context

Suppose C has d−8 events. In ψ-perp the reduced C-projection has codimension eight. In its two-projection decomposition with the reduced A-projection, the symmetrized product has at most eight negative eigenvalues, each at least −1/8. The trace against the reduced B-projection is −1. Hence all eight blocks are trine planes with principal cosine 1/2, and B contains the negative and kills the positive eigenspace on each. Off these planes C is the identity, and A and B have orthogonal ranges. This follows directly by equality in the trace bound of Theorem 3.53, or by writing the two eigenvalues on each block as (u² ± u)/2.

Consequently A–B is exact, with cross entries 3√(p_a p_b) on contacts and neighbourhood masses 1/3. In the A-span the kernel of projection into B has dimension |A|−9, supported on the deficient A-events. For the latter assertion, the kernel consists of the extra A-directions off ψ and the trine planes. A rigid event has no component there by the equality description or by applying E, which acts as 1/2 on these directions and annihilates rigid events.

For any d ≤ 33, order A,B by size and suppose |A| ≤ 11. The preceding bound gives |A| ≥ 10. We show that merging groups of A-events having identical B-neighbourhoods produces a nine-event context. Such a group can be replaced by its normalized state-weighted sum. Orthogonality within A and the state expansion are preserved. A C-ray meeting the new event met some old member, and hence meets no B-ray in the common neighbourhood. Thus the compressed triple is triangle-free. All B–C entries are unchanged. The [strengthened nine-event bound](no9.md) now applies, a contradiction.

For |A| = 10 the merging assertion is Theorem 1.8, step 4, whose argument only needs exactness and rank nine. Every B-neighbourhood is either a rigid triple or contains all deficient events. The deficient rows are proportional, and rank nine allows exactly two of them.

For |A| = 11 let r denote the number of rigid events. Choose a B-event with its Born probability and let J count its rigid A-neighbours. Write t = Pr(J=3). Each B-neighbourhood has at least three events and exactly three precisely when those events are rigid. Its mean size is 11/3, hence t ≥ 1/3. By exactness and the rigid pair identity of Theorem 3.1,

    E J = r/3,       E binom(J,2) = binom(r,2)/12.

In particular 3t ≤ binom(r,2)/12, so r ≥ 6. If r = 6 then Pr(J=0) = 1−r/3+binom(r,2)/12−t = 1/4−t < 0. There are at least three deficient events since their total normalized deficit is two and every probability is positive. Thus r is seven or eight.

At r = 8 the remaining three events have total mass 1/9. Every B-neighbourhood meets either all of them or none. At r = 7 the four deficient events have total mass 2/9. Restrict the A–B incidence matrix to these rows. It has rank two because positive row and column scaling recovers the overlap matrix, whose two-dimensional left kernel is supported on these four rows. Its column span contains the all-ones vector by the B-mass identity. Choose any nonconstant binary column. Every other column is constant on its two level sets. Hence these four rows form two groups with identical B-neighbourhoods within groups, proving the merging assertion.

Thus for d ≤ 33 a support of size d−8 requires the other two sizes to be at least twelve. Corollary 1.5 gives |A|+|B| ≤ d+1, excluding this for d = 21 and 22. In d = 21 the only surviving shape with 35 events is therefore (11,12,12). A 31- or 32-event neighbourhood is required by [the global count](triangle_count.md).

## If each of the six transitions is flat on its own support, then d ≥ 25

The six moduli are allowed to differ. For a pair of bases i,j write the common nonzero modulus as 1/√kᵢⱼ. Then each row and column of this transition has kᵢⱼ contacts, by unitarity. Suppose d ≤ 24. The short integer check [flat_by_pair.py](flat_by_pair.py) leaves just two lists up to relabelling, in order AB, AC, AD, BC, BD, CD:

    (12,12,12,12,12,12),   (12,13,13,13,13,12).

The loop uses 9 ≤ kᵢⱼ ≤ 16 and each row sum ≤ 41 by the 1/3 bound and Corollary 1.5. If any entry is nine, both others in that row are at least fourteen by Theorem 1.2 and §5.17. To check the remaining steps, fix an edge in bases a,b and let c,d' denote the other bases. Put t = k_ab, u = k_ac, v = k_bc, p = k_ad', q = k_bd'. Its common-neighbour counts h,j obey

    h²t ≥ uv,     j²t ≥ pq,
    (1−h/u−j/p)(1−h/v−j/q) ≥ 1/t,

with both factors nonnegative. These follow from expansion in c and d' and residual Cauchy–Schwarz. On a triple of bases the number of triangles divided by the dimension belongs to each side's interval of t times its possible common counts towards the third basis. Finally every edge belongs to a triangle on each such triple. In the fourth basis the three supports have union of size at most 24, so their pair counts sum to at least the three support sizes minus 24. This last test can be iterated, deleting impossible pairs of counts until no further change.

In the second list every sum of three supports in the fourth basis is 38. Both common counts are at least four and their sum is at most nine by the displayed inequalities. Thus hₑjₑ/(hₑ+jₑ) ≤ 20/9, and the unweighted count gives d ≥ 38−120/9 > 24. In the first list the counts are both four, and the same count gives d ≥ 36−12 = 24. At equality every triangle has δ_T = 0. This last case is [impossible](flat24.md) by
diagonalizing a sum of three projections and testing the complex phases.

For the special case of a single common modulus 1/√k, no search is needed. The two counts are each at least ⌈√k⌉ and their sum at most H = ⌊k−√k⌋. This excludes k = 10 and 11. The unweighted count gives

    d ≥ 3k − 6 ⌊H²/4⌋ / H ≥ 3(k+√k)/2,

and k = 9 contradicts Theorem 1.2. The [covariance inequality](projection_general.md)
gives an additional bound, and the [cubic bound](flat_density.md) improves
the asymptotic coefficient to 7/4.

## A quantitative restriction on common counts in d = 21

Let F count flags (ab,C) with h_C(ab) ≤ 3. Put ρ = (√3556−38)/22 < 0.984. Then

    ρ² F ≥ 9 (66d − m + X) > 9X.

Indeed if h_C(ab) = 3, apply the three-neighbour estimate of [the weighted neighbourhood estimates](../search/unequal/SIMPLEX.md) in the neighbourhood of a to b, dropping its nonnegative collision term. With rₐ the probability mass of the three common C-neighbours at a this gives 38rₐ+33s² ≤ 16. The same holds for r_b, and their average is at least s by expansion of the edge in C. Thus 38s+33s² ≤ 16, or 3s ≤ ρ. For h = 1 or 2 the ordinary cap on the h summands gives 3s ≤ h/3. Consequently (4−h)·9s² ≤ ρ² on each counted flag.

On summing over all flags,

    ∑ (4−h) s² = 48d − ∑_w S_w ≥ 66d−m+X

by the upper bound in the global triangle count. This proves the claim. An edge attaining the largest modulus must have at least four common neighbours in both remaining bases. Otherwise its expansion gives s ≤ 3s² and hence s = 1/3, violating the bound just proved for a flag with h ≤ 3.
