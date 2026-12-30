# Nine neighbours in one basis require dimension at least 34

Consider three contexts A, B, C of positive-probability events at a state ψ, with no nonorthogonal transversal. Suppose |A| = 9 and all B–C overlaps have modulus at most 1/3. Below d denotes the ambient dimension, b = |B| and c = |C|. The argument applies to a neighbourhood of a K₄-free cover, as well as after compressing only its A-side.

Use Theorem 1.2 in [RESULTS.md](../RESULTS.md), as in [the earlier proof](route_a_extensions.md). The B- and C-events have triples on the nine points of A. In each of these designs the weight of all events covering a specified pair is 1/12. Each event x has weight pₓ > 0. For a C-event y of triple T, only B-events on triples disjoint from T can have nonzero overlap with y. For each point i outside T,

    ∑_{x∈B : i∈Tₓ, Tₓ disjoint from T} √pₓ ⟨y,x⟩ = √p_y / 2.       (1)

The reverse equation also holds. In the two designs merge identical triples at the level of weights only. Call a distinct triple full if its total weight is 1/12. Write E for the number of nonzero B–C entries. The eight trine planes consume 16 dimensions off ψ. The remaining tails have dimensions b−9 and c−9 in dimension d−17, so

    E ≥ 9 tr(Π_B Π_C) ≥ 9(b+c−d+2).                            (2)

## A full parallel class costs six extra dimensions

If either side has a partition of the points into three full triples, both have that partition and the remaining triples take one point from each group. This follows by summing (1) over each of the groups, as in the repository proof. Call the three group triples a parallel class.

Let m_i,n_i count the original B- and C-events on each group i. Compress each bundle to its normalized state-weighted sum. Its orthogonal complement within that bundle has dimension m_i−1 or n_i−1. For i ≠ j, (1) gives overlap 1/2 between the compressed vectors for B-group i and C-group j. It also implies that every extra direction in either bundle is orthogonal to the compressed vector in the other. Indeed the overlap of the compressed B-vector with an individual C-ray y in the other group is √(3p_y). All extra directions are orthogonal to A and to all events outside this class, since every transversal triple meets each group. They are also orthogonal to their own compressed bundles by construction.

Write x_i = m_i−1, y_i = n_i−1, X = ∑ x_i and Y = ∑ y_i. The spans U,V of the extra B- and C-directions have dimensions X,Y. We claim dim(U+V) ≥ 6. The block between distinct groups has squared Frobenius norm at most m_i n_j/9 before compression. Therefore m_i n_j ≥ 9/4 and m_i+n_j ≥ 4, so X+Y ≥ 6. Also

    dim(U∩V) ≤ tr(Π_U Π_V) ≤ ∑_{i≠j} (m_i n_j/9−1/4)
      = (XY + 2X + 2Y + 6 − ∑ x_i y_i)/9 − 3/2.            (3)

If either dimension is at least six the claim follows. For 8 ≤ S = X+Y ≤ 10, replacing XY by S²/4 in (3) gives a strict upper bound below S−5. For S = 7 the same holds if XY ≤ 10. In the last case, {X,Y} = {3,4}, we have ∑ x_i y_i ≥ 1. Otherwise one side has at least two zero entries, forcing all three entries opposite to be at least two, contrary to X,Y ≤ 5. This again makes (3) strictly less than S−5.

At S = 6, all six inequalities m_i+n_j ≥ 4 are equalities, so the two multiplicity lists are constant. If X,Y ≤ 5 the only choice is m_i=n_j=2. The 3×3 overlap matrix of the extra directions has zero diagonal and each off-diagonal entry has modulus at most √7/6. Its operator norm is at most √7/3 < 1 by the row and column sums. Hence U∩V is zero. This proves the claim.

If one design is affine, so is the other on the same lines by §5.17. Applying the claim in four mutually orthogonal parallel classes leaves the compressed H33 realization, of dimension at least 20. Thus **the affine case needs d ≥ 44**, sharp for these local conditions by the construction in §5.17.

Otherwise compress this one class. The trilinear array of transversal weights on each side has line sums one after scaling by twelve. There are at least fifteen distinct transversal triples per side. In any direction the three slices are 3×3 doubly stochastic matrices. If one is a permutation matrix, the remaining two sum to its complement, a six-cycle. Both are positive everywhere on the cycle, since the alternative of two permutations gives an affine plane. If none is a permutation, each has at least five positive entries. A nonintegral entry forces a cycle of nonintegral entries and every row is nonempty.

Suppose d ≤ 33. The compressed contexts have dimension at most d−6, so each has at most 19 events (Corollary 1.5). Thus the original transversal counts u,v each lie between 15 and 16. The compressed B–C trace is at least (u+3)+(v+3)−27+2 by (2), and the compressed group triples contribute only 6/4 to that trace. The transversal entries are unchanged. Therefore at least 9(u+v−20.5) transversal contacts are necessary.

To bound their number, first count disjoint pairs between distinct transversal supports of sizes n,m. The disjointness matrix on the 27 transversals is K = (J₃−I₃)⊗³, with eigenvalue 8 on constants, −4 on the direct sum of the three spaces of mean-zero functions of one coordinate, and absolute eigenvalue at most 2 on the rest. The two support indicators have squared norms off constants n−n²/27 and m−m²/27, both at most 20/3. Their squared norms on the −4 space are at most 2. Indeed the squared norm contribution for one coordinate with slice counts r₁,r₂,r₃ is ∑(rᵢ−n/3)²/9. As just shown, the counts in any direction are (3,6,6), (5,5,5) or (5,5,6) up to order. Each such contribution is at most 2/3. Splitting the −4 eigenvalue as −2−2 and using Cauchy–Schwarz gives

    # disjoint pairs ≤ 8nm/27 + 2·20/3 + 2·2 ≤ 84+8(n+m−30).

Restoring u+v−n−m extras adds at most eight pairs per extra against the distinct triples, and at most one pair between extras. Thus the number of contacts is at most 85+8(u+v−30), strictly below 9(u+v−20.5). This excludes every design with a parallel class.

## Reduction with no full parallel class

Two disjoint full triples would force such a class by the point-pair balances. Thus all full triples meet. They have at most one point in common pairwise. If three pass through a point, the remaining two pairs there force a fourth full triple through that point. A fifth cannot meet all four lines in this pencil. Otherwise, each line meets at most three others. There are at most four full triples. The possible patterns, up to relabelling, are

    none
    012
    012 034
    012 034 135
    012 034 056 078
    012 034 135 245.

Indeed when three or four lines are present without concurrence, their pairwise meeting points are distinct.

Every pair outside those full triples occurs in at least two other distinct triples. For s distinct triples and F full ones this gives 3(s−F) ≥ 2(36−3F), hence 20 ≤ s and 24−s ≤ F. In dimension at most 33 each context size is at most 25. For the upper endpoint (2) strengthens to

    E ≥ 9(b+c−31) + 6·1_{max(b,c)=25}.                        (4)

Indeed if c=25 then d=33 and the C-tail fills the 16-dimensional complement of the state and trine planes. A B-event x has squared projection norm 3pₓ+(1−9pₓ) = 1−6pₓ onto C, since its trine component has squared norm 8pₓ. Its C-degree kₓ satisfies kₓ−9+54pₓ ≥ 0. Over the events covering any fixed point pair the sum of these slacks is a half-integer, as 54/12 = 9/2. Summing over the 36 pairs counts each event three times and gives a total slack of at least six. Interchange the sides for b=25.

If F=0 and s=25 on side B, write the multiplicity of each point pair as 2+xₑ, with ∑ xₑ = 3. Inclusion-exclusion bounds the number of B-events disjoint from a triple T by 25−18−(1/2)∑_{e crossing T}xₑ, since point i has degree 8 plus half the incident x-sum. Each pair crosses at least six original C-events by the pair and point masses and the 1/12 cap. Thus E ≤ 7c−9 < 9c−48, contrary to (4). Here a pair crosses T when exactly one endpoint belongs to T. This removes the exceptional case in the enumeration.

### What the integer check uses

Enumerate the six full patterns above. Select at most 25−F additional distinct triples avoiding every pair of a full triple. A pair still needing two covers is completed by choosing a subset of its undecided triples and declaring the rest absent. All unresolved pairs must reach multiplicity at least two, and the sum of their excess multiplicities over two cannot exceed 3(25−F)−2(36−3F). Relabellings preserving the full pattern may be discarded. For speed the generator first fixes the triples through one point, up to relabellings preserving that point and the full pattern. For F=0 only s=24 remains, and the triples through a point form a simple two-regular link graph on the other eight points. The cycle lengths are (8), (3,5) or (4,4). For each support solve the pair equations, with weights scaled by twelve, by integer elimination. Discard inconsistent systems and those forcing a nonpositive variable or a variable greater than one. In these tests the free variables need only lie in [0,1]. Passing a necessary test does not assert feasibility.

Fix a surviving B-support and a proposed C-triple T. The equations (1) require the incidence matrix of the B-triples disjoint from T, on the six points outside T, to have the all-ones vector in its column span. This follows by aggregating coefficients of identical triples and rescaling. If the variable for triple i is identically zero over all solutions and i occurs only once, its overlap with every event on T vanishes. An inconsistent system rules out T. Compute these masks also in the reverse direction.

For every pair of supports up to all relative permutations of the nine points, discard incompatible pairs. For each remaining disjoint pair i,j of triples write I_ij,J_ij for the two indicators that the corresponding variable is not forced to zero in the respective directional equations. Let

    e = ∑ I_ij J_ij,   h = max_i ∑_j (2−I_ij),   k = max_j ∑_i (2−J_ij),

where all sums run only over disjoint pairs. If there are s,t distinct triples and b,c original events then

    E ≤ e + (b−s)h + (c−t)k + (b−s)(c−t).                    (5)

In fact for a pair of multiplicities 1+u,1+v, at most I J + (2−I)u + (2−J)v + uv contacts are possible. With no duplicates this follows from both masks. With a duplicate on just one side, a forced aggregate zero there can free at most 1+u ≤ 2u entries, and the singleton on the other side must still pass its mask. With duplicates on both sides, the bound is at least (1+u)(1+v). Summing proves (5).

For speed the checker first discards some choices of b by a one-sided count. For each B-multiplicity assignment summing to b, compute an upper bound on the number of B-neighbours of a single C-event of each compatible triple T. Count every disjoint B-bundle in full except for singleton bundles forced to have zero overlap by the B-side equations. Since at least twenty distinct C-triples must occur, an upper bound for E is the sum of the twenty largest counts plus c−20 times the largest. A value of b is discarded only if this fails (4) for all multiplicities and c.

### Reproduce

From `ks/`, run the following with a compiler supporting C++17 and 128-bit integer masks. Keep assertions enabled.

```sh
g++ -std=c++17 -O3 nine_support.cpp -o nine_support
g++ -std=c++17 -O3 nine_pairs.cpp -o nine_pairs
./nine_support 25 > supports.txt
./nine_pairs 25 < supports.txt
```

The check uses no floating-point arithmetic. The generator produces 555 records before the last symmetry reduction. The pair checker finds 177 support classes, of which 120 survive its one-sided test. Across 2,962,875 compatible relative labellings, the largest difference between the upper bound (5) and the lower bound (4) is −2. Thus no support pair survives. These are counts of the checker's intermediate candidates. Only the exclusion is claimed, since the preliminary necessary tests need not imply feasibility.
