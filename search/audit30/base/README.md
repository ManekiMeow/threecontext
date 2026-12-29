# Audit of the pair moments, projections and fourth moments

The comparison found no coefficient discrepancy in the eight modules below. This is a conditional check. It uses the support assumptions and bounds in A and B of the supplied conditions. Here each context has **exactly ten events**. The dimension flag in the pinned verifier is false.

| Module | Equations | Inequalities | Gram matrices | Entries, both triangles |
|---|---:|---:|---:|---:|
| model | 20,188 | 100,190 | 4,924 | 749,254 |
| projections | 5,850 | 1,818 | 1,330 | 2,539,360 |
| twice | 0 | 0 | 68 | 699,589 |
| marginals | 0 | 2,080 | 520 | 2,080 |
| fan | 308 | 0 | 0 | 0 |
| d19 | 0 | 3,327 | 660 | 2,640 |
| variance19 | 0 | 92 | 92 | 1,472 |
| coupled | 156 | 17,979 | 4,072 | 20,726 |
| **Total** | **26,502** | **125,486** | **11,666** | **4,015,121** |

## Method and limits

I derived the generic moment, projection and trace identities in [blind.md](blind.md) and tested them in [blind.py](blind.py) before reading source or proof notes. I then read the source to identify its coordinates, normalizations, compressed matrices, active options and auxiliary variables. [rebuild.py](rebuild.py) implements the ensuing coefficient comparison independently. The initial blind outline alone did not specify the lists of auxiliary variables or their ordering.

Run from the audit directory with assertions enabled.

```sh
python -B base/blind.py
python -B base/sectors.py
python -B base/rebuild.py
```

The optional blind test uses NumPy. Its four examples have prescribed nonzero event masses, complex Hermitian cross entries obeying the state equations and a triangle-free graph on thirty vertices. It works in a finite field and does not assume positivity of those examples. It tests algebraic identities only. [sectors.py](sectors.py) checks the scalar supporting planes and the first variance matrix decomposition with rational arithmetic, using enough parameter points for polynomial interpolation.

The full comparison imports the pinned generator only through the audit driver. The reconstruction takes variable names and their IDs, plus the ordered list of oriented profile names for column alignment. It verifies all 13,406 orientations and all profile Gram entries. It derives extension and collision counts by enumerating the induced graphs on up to four marked events. It recomputes caps by optimizing the reciprocal bound on each degree rectangle. It compares all coefficients exactly, including both triangles of every matrix. For the two files that deduplicate equations jointly, it compares primitive integer rows up to sign and removes zero rows. The other scalar rows are compared as multisets. The three excluded global inequalities of coupled are identified by their complete coefficient maps. The bound on Q is retained. No numerical row-space tolerance is involved.

Both cases have these same rows. The remaining case-specific inequality and the filtering of pair types are outside this comparison. The codes do not independently prove B, rule out graph types, or prove that a PSD realization exists. The following derivations give the nonnegative terms and vectors needed to interpret the checked coefficients.

## Normalization and notation

Use phases with ⟨gᵢ,ψ⟩ = √pᵢ and put fᵢ = √pᵢ gᵢ, tᵢ = 10pᵢ, δᵢ = 1 − 9pᵢ. Write [u,v] for the real part of the Hermitian product. Each average below includes the indicated type or class indicator. For a Gram matrix averaging over samples ω of weight μ, the actual vector for column j is the direct sum of √μ vⱼ(ω). A factor 10 in front of a Gram matrix multiplies every vector by √10. This applies also to complex scalar vectors with the real inner product. Empty types contribute zero.

The first root i is in A. Average over all six ordered choices of A,B,C and all ten choices of i, giving weight 1/60. The partner j is uniform over the other nine in A, or over all ten in B. Call these same and cross pairs. For additional marked events of color X choose uniformly without replacement in that context. A sum over all eligible partners therefore multiplies a pair average by 9 or 10. Let S_X(i) be the sum of fₖ on the neighbors of i in X and Z_X(i) = P_X fᵢ. Put P_T = Σₖ∈T gₖ gₖ* for any subset of a context. The completion may add orthogonal edges. All calculations need only the implication that a nonedge has zero overlap.

## model, including its augmented profile matrices

* **Exchange.** With the required induced graph indicator, an unmarked moment has integrand 1, a singleton mark i has tᵢ, and an edge mark i,j has 10[fᵢ,fⱼ]. Their positivity rows are 1, tᵢ, 10δᵢ and 10‖fᵢ ± fⱼ‖². Here the actual min-mass row comes from the override in Elem. With r marked vertices in X there are 10 − r possible extensions. Sum over all allowable incidence patterns for the new vertex. The unaltered marks sum back to the original moment. The new mass and edge sums, multiplied by 10 − r and augmented by the old marks of X, give 10 and tᵢ respectively, by Σₖ∈X fₖ = ψ. Relabeling events or permuting contexts preserves the law.
* **Profile.** Exclude the two roots and group remaining events in each context by two incidence bits. Mask 1 means adjacent only to i, 2 only to j, 3 to both. Use the Gram matrix of ψ, fᵢ, fⱼ and e_T = Σₖ∈T fₖ for each nonempty nonzero-mask cell, scaled by 10. The mask-zero sum is ψ minus the displayed vectors in that context. The mass rows for each cell, including the omitted one, are Σ tₖ and 10 Σ δₖ. Root masses have the singleton versions. The frequency is nonnegative. Pairing fᵢ or fⱼ with all displayed vectors in another context sums to pᵢ or pⱼ, since that root is orthogonal to the omitted cell. Distinct cells of a common context are orthogonal. Across contexts cells sharing a bit are orthogonal by triangle freeness.
* **Augmentation.** Append P_T fᵢ for each cell whose context contains neither root and whose mask contains bit 1. Append P_T fⱼ for bit 2. In particular [ψ,P_T fᵢ] = [e_T,P_T fᵢ] = [e_T,fᵢ]. The root pairing and the diagonal are both ‖P_T fᵢ‖². On a common cell [P_T fᵢ,P_T fⱼ] = [fᵢ,P_T fⱼ] = [P_T fᵢ,fⱼ]. The cell orthogonalities persist for these restricted vectors. These rules select exactly the zero, repeated and free entries checked by Profile.base. Stabilizers of a profile equate its entries under root exchange and allowed context renaming. This accounts for identify.
* **Moment matching.** A marked cell sum expands into a choice of a member, a cross-cell entry into two choices, and multiplying by cell sizes introduces further unrestricted choices. For at most two additional indices, list the distinct choices with multiplicity ∏_X (10 − r_X) falling to length s_X, with r_X roots and s_X distinct extra indices in X. If both choices use the same cell and equality is allowed, also include the one-index coincidence. Marks involving two different cells and a nonzero inner product require their edge. Summing over the other free incidence bits gives the corresponding moment combination. This proves each link, including the repeated-cell term. The routine direct enumerates these cases without the source recursion.

## projections

* For a same pair without a common neighbor the two inequalities are 10(1 − 9pᵢ − pⱼ) and its reverse, by B.3. On a cross edge i,z the energy is 10‖P_{z} fᵢ‖². The two-column Gram matrix uses √10 times f_z and P_{z} fᵢ. Its complementary inequality is 10‖(I − P_{z})fᵢ‖².
* **Grouped columns.** Start with ψ, fᵢ, S_B(i), S_C(i), Z_B(i), Z_C(i), scaled by √10. Represent them in the same-pair cells and average over j. Doing this instead with a cross partner gives the same entries where available. In a cross pair [Z_B(i),fⱼ] = [fᵢ,fⱼ]. Summing pairings over the partners gives the pairing with ψ after adding fᵢ back on the same side. The actual matrix after refinement drops ψ and appends the orthogonal sums of fⱼ grouped by edge status, common-neighbor counts and the ordered degree pair of j. On the same side fᵢ was retained in the leading list. Each new diagonal is the sum of the corresponding tⱼ. For X,Y the two opposite contexts and V = S_X(i) or Z_X(i), the equality Σ_{j∈A, j≠i} [V,Z_Y(j)] = [V,ψ] follows from [V,Z_Y(i)] = 0. This gives sum_projections.
* **Through a middle event.** Take z in a cell adjacent to i, write R = P_{z} and fix the partner j. For every such z use the list

      1, tᵢ, t_z, 10[fᵢ,f_z], 10‖R fᵢ‖²,
      10[fⱼ,f_z], 10[R fᵢ,R fⱼ], 10‖R fⱼ‖², tⱼ.

  Use the last four only for a common cell. The sum over z is obtained from the profile entries by mutual orthogonality of its rank-one summands. In the edge-first order fix i,z. If z has k neighbors in the partner context, there are k − 1 eligible common-cell partners in A, k in the opposite context and 10 − k private-cell partners in either case. Multiply the first five marks by that count. For a common cell the next two marks sum to t_z and 10[fᵢ,f_z], minus 10[fᵢ,f_z] and 10‖R fᵢ‖² respectively if j = i was excluded. This uses RΣⱼ fⱼ = f_z. Thus the edge view multiplied by 10 agrees with the pair view multiplied by 9 or 10. Exchanging same-context roots gives the zero-based permutation (0,8,2,5,7,3,6,4,1). The active inherited split uses one bucket per direction, so the three-vector matrices of the unused multi-bucket routine are absent.

## twice

Fix the ordered root degrees d. Use √10 times the following vectors, with zero-based positions.

    fᵢ, S_B(i), S_C(i), Z_B(i), Z_C(i),
    P_C S_B(i), P_B S_C(i), P_C Z_B(i), P_B Z_C(i).

For positions h = 1,…,4, position h+4 is the projection onto the opposite context. Its pairing with fᵢ vanishes because S_B(i), Z_B(i) are orthogonal to S_C(i), Z_C(i). Pairing an original vector with one projected onto the original's own context gives the same zero across sides. Within a side [v,Pw] = [Pv,Pw] = [Pv,w]. For example ‖P_C S_B(i)‖² is Σ_{j∈N_B(i)} [S_B(i),Z_C(j)]. The other free entries are named by the two original indices for a same-side projection and the two projected indices for opposite projected sides. For equal root degrees, interchanging B and C acts by swapping adjacent indices beginning at 1.

Append orthogonal sums of same-context partners grouped by the two common-neighbor counts each capped at two and the ordered degree of j, and append fᵢ as a singleton. The last four pairings use [Pv,fⱼ] = [v,Pfⱼ]. For partners in B, omit P_C Z_B(i), reorder as (0,1,2,3,4,5,6,8), and append sums grouped by adjacency and the number of common C neighbors. The last three entries against fⱼ are [S_B(i),Z_C(j)], [S_C(i),fⱼ], [Z_C(i),fⱼ]. The C-partner version exchanges B,C. Equal root degrees need just one cross version. This is the actual focus option inherited from Whole and the degree refinement installed for the same-context partners.

## marginals and fan

Only capacity and the fan equations are active.

* For i ∈ A, z ∈ B a common neighbor of i,j, define q as the degree of z toward C for j ∈ A, and toward A for j ∈ C. For j ∈ A, q ≤ b = 10 − |N_C(i) ∪ N_C(j)|. For j ∈ C, q ≤ b = 10 − |N_A(j)|. These disjointness bounds use triangle freeness. For each threshold k, the difference between the edge-first sum restricted to q ≤ k and the endpoint-first sum restricted to b ≤ k selects precisely q ≤ k < b. Use the first five middle-event marks above on this residual set. The four inequalities are sums of 1, 10δᵢ, 10δ_z and 10‖(I − P_{z})fᵢ‖². The two vectors are √10 times f_z, P_{z}fᵢ.
* For fan, write d_X(j) = |N_X(j)|. Each identity below is paired with V and averaged at the fixed degree of i. The first uses V = S_C(i), Z_C(i), the second uses V = S_B(i), S_C(i), Z_C(i), and the last two use S_B(i).

      Σ_{j∈A} S_B(j) = Σ_{y∈B} d_A(y) f_y
      Σ_{y∈B} S_A(y) = Σ_{j∈A} d_B(j) fⱼ
      Σ_{y∈B} S_C(y) = Σ_{z∈C} d_B(z) f_z
      Σ_{y∈B} P_C f_y = ψ

  Each follows by reversing the finite sum or applying P_C to ψ. The j = i pairing in the first equation vanishes. The second keeps d_B(i)[V,fᵢ] separately. This yields seven equations per ordered degree class.

## d19 and variance19

Fix i in A and put t = tᵢ. Use the three pairs of vectors

| Group | U | S | k |
|---|---|---|---:|
| B | P_B gᵢ | S_B(i) | d_B(i) |
| C | P_C gᵢ | S_C(i) | d_C(i) |
| R | gᵢ − P_B gᵢ − P_C gᵢ | S_B(i) + S_C(i) − ψ | 11 − d_B(i) − d_C(i) |

The U vectors are mutually orthogonal and sum to gᵢ. The S vectors are mutually orthogonal as well, and [U,S] = √pᵢ in every row. Indeed the B and C supports cross orthogonally, and [P_B gᵢ,ψ] = [P_C gᵢ,ψ] = √pᵢ. Put q = ‖U‖², m = 10‖S‖², w = t q, y = t m, h = t² and L = 10k/9. Then

    q m − t = m ‖U − (10√pᵢ/m) S‖² ≥ 0,
    0 < m ≤ L.

The upper bound follows from p ≤ 1/9 on the two neighbor groups, and from their lower bounds (d_X − 1)/9 on R. Strict positivity of m follows from [U,S] > 0. For a degree cap write a/b ≥ t and c/f ≥ tⱼ. All formulas below are pointwise before applying the common average.

### Edge rows and defect sums

For a cross edge set H = ⟨gᵢ,gⱼ⟩, v = tⱼ, z = |H|², u = tv, and x = √u Re H. The energy is t z and its reverse v z. The variable half_product is the average of u/2. For every fixed edge degree type the rows are

* (a − b t)z and (a − b t)v,
* (a − b t)(c − f v) once per unordered type,
* the real Gram matrix of the two complex scalars H and √u.

The extra degree-two row is 9ℓ b z times a/b − t − (k/ℓ)(10/9 − v). Here the slope k/ℓ is specific to this paragraph. To derive it, write x₁,x₂,x₃ for the unscaled masses ‖S‖² and take

    s₁ = 2/9,
    s₂ = 7/18 clipped to [(d_C − 1)/9, d_C/9],
    s₃ = 1 − s₁ − s₂,    P = 1/(1/s₁ + 1/s₂ + 1/s₃).

The weighted sum Σ (P/sⱼ) Sⱼ has squared norm Σ (P/sⱼ)² xⱼ and inner product √pᵢ with gᵢ. Subtract √pᵢ gᵢ to obtain a nonnegative squared residual. Hence

    pᵢ ≤ P + α(x₁ − s₁) + β(x₂ − s₂),
    α = P²(1/s₁² − 1/s₃²),    β = P²(1/s₂² − 1/s₃²).

The clipping ensures β(x₂ − s₂) ≤ 0. With two B-neighbors including j, x₁ ≤ pⱼ + 1/9. Thus 10P = a/b and α = k/ℓ give the stated row. In order d_C = 2,3,4,5 the slopes are 7/48, 27/169, 11/75, 20/169. The same supporting-plane argument gives all reciprocal-sum caps by choosing the stationary point on the minimizing face of the reciprocal sum. The implementation corner checks the affine upper bound at all rectangle corners using fractions, and applies the additional leaf cap from B.4.

The defect expression 100 − 90(t+v) + 81tv is 100δᵢδⱼ. The row at fixed root degree sums 100δᵢ Σ_{j∈B outside N_B(i)} δⱼ since each context has total deficit one. The final global row in d19 is

    10 Σ_{i∈A,j∈B,k∈C} δᵢδⱼδₖ (2 − eᵢⱼ − eⱼₖ − eₖᵢ),

where e is the completed adjacency indicator. Every parenthesis is nonnegative. Each unordered context edge is counted twice in the six orders. Multiplying its contribution by the model factor 3 gives 3·100·2/60 = 10, establishing the displayed normalization.

### Sector rows

On R the remaining cap row is (a − b t)q. Its two-column Gram matrix uses U and 10√pᵢ S, giving the diagonal q,y and off-diagonal t. The root second moment variable half_second has integrand h/2. Its elementary inequality is t(a − bt). For each active group the next inequality is

    (a − b t)(10k q − 9t) = 9(a − bt)((L − m)q + (m q − t)).

The first four-column matrix of variance19 is the sum of the following three outer products. The vectors displayed are rows, so their vertical concatenation gives the requested four columns.

    3 (0, m, t, 1)
    3 √((L − m)/m) (t, m, 0, 0)
    3 √(L t (q − t/m)) (1, 0, 0, 0)

Its leading entries are 10k w − 9h and 10k t − 9y. The other four-column matrix is the Gram matrix of t gᵢ, U_B, U_C, U_R. In particular its first row is h,w_B,w_C,w_R and its bottom three diagonal entries sum to 1. Reversing the ordered root degree accesses the opposite context. When the degrees agree, the two sectors have equal averages but still occupy separate positions in this last matrix.

## coupled

For the fixed degree of i the first matrix is the scalar Gram matrix of 1,t,q_B,q_C. The entries called diag and diag_mix are the averages of q_B² and q_B q_C. The three inequalities are q_B q_C, q_B q_R, q_C q_R.

For a distinct nonedge pair take the remaining context X, or both B and C for a same-context pair. Write H_X = ⟨gᵢ,P_X gⱼ⟩. Without a common neighbor in X this vanishes. The variable four/product has integrand tv/2. The three mass inequalities are (a − bt)(c − fv), (a − bt)v and (c − fv)t. The Gram matrix uses the complex scalars √(tv) and all available H_X. Its entries are tv, √(tv) Re H_X, |H_X|² and Re(H_B conjugate(H_C)). With neither direction available the remaining scalar tv is nonnegative. The other inequalities are

    1 − 4|H_X|² = ‖(I − gᵢgᵢ*)(2P_X − I)gⱼ‖².

This uses orthogonality of gᵢ,gⱼ and unitarity of 2P_X − I. Swapping the roots conjugates the H entries and leaves all these real products unchanged. Interchanging B and C permutes the corresponding directions, including on self-dual types.

For each fixed root degree, summing t tⱼ over all j of one context gives 10t. On A split off h, and on B split off the edge sum y_B. This gives the two Y equations per degree with the remaining nonedge pair averages multiplied by 9 and 10 respectively.

Let u = P_B gᵢ, v₀ = P_C gᵢ. Write K_B = ‖P_A u‖², V_B = ‖P_C u‖² and U = [P_A u,P_A v₀], and define K_C,V_C by exchange. Expanding in the A basis expresses K_B and U as the diagonal terms q_B² and q_B q_C plus the same-context H products over the nine other events. Expanding in the C basis gives V_B as the sum of |H_B|² over ten cross partners. The summands on edges vanish by triangle freeness. In that last computation the root degrees are read in reverse order. Thus U is invariant under exchange and the local C variable is the average of V_B.

For the total variables in the code, D, C and Q each denote 32 times the corresponding stored coordinate. All sums below run over the six orders of the three contexts. The first unshifted trace is called D₀ to distinguish it from the stored normalization and from the notation in blind.md.

    Q  = Σ tr(P_A P_B) = 60 E q_B
    D₀ = Σ tr(P_A P_B P_A P_B) = 60 E K_B
    D  = D₀ − Q/2 + 3/8
    C  = Σ tr(P_A P_B P_A P_C) = 60 E U = 60 E V_B.

The two formulas for C follow by cyclic permutation of the trace and summation over all context orders. Consequently 8D − 480 E K_B + 4Q − 3 vanishes. These identities **define** the auxiliary coordinates. The active inequality 81 − 4Q ≥ 0 is four times the slack in B.8. The verifier excludes the three other global inequalities involving D, including 11 − 8D. No dimension-19 spectral lower bound is used.

The remaining two-column matrix uses (I − P_A)u and (I − P_A)v₀. Its off-diagonal is −U. For the last three-column matrix put J = ψψ* and

    T = 420 I − 200 F + 180 J.

This annihilates ψ. On its orthogonal complement F ≤ 41/20 by B.8, so T ≥ 10 I there. Use T^(1/2) applied to gᵢ,u,v₀. Their ψ pairings all equal √pᵢ, giving the additive 18t in every matrix entry. The three separate compressions of P_A,P_B,P_C are constructed in coupled in the comparison code. For example [u,Fv₀] = U and [u,Fu] = q_B + K_B + V_B. Thus the active flag uses the valid upper bound 42/20, with slack 1/20 relative to B.8.
