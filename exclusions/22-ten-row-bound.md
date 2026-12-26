# A support test from all ten events at once

**Proposition 3.93b.** Fix A with ten events and let H be its incidence
matrix into B∪C in a three-context GHZ realization. For v in B∪C put
S_v=N_A(v), k_v=|S_v|. Use any real 10 × 10 matrix M. Define

    g_v(M) = min { ‖M[S_v,S_v] r‖² : 1ᵀr = 1 }.

If the principal block is invertible, put b_v=(M[S_v,S_v]ᵀ)⁻¹1.
Then g_v(M)=1/‖b_v‖² by Cauchy–Schwarz, attained when the image is
parallel to b_v. A singular block can always be assigned the lower
bound zero. With positive probabilities p_i=c_i we have

    ∑_{i∈A} p_i ‖M_{·i}‖² ≥ ∑_{v∉A} p_v g_v(M).                    (1)

This holds over ℝ or ℂ in any dimension. There is no assumption of
symmetry or uniformity. H can also be the incidence in a prescribed
triangle-free supergraph of the actual support.

## Proof and the role of the common neighbours

Write f_i=√p_i g_i for the rephased event vectors, with ∑_{i∈A} f_i=ψ.
In this paragraph g_i without a matrix argument denotes a unit ray.
Set

    r_vi = ⟨g_v,f_i⟩/√p_v,      ∑_{i∈S_v} r_vi = 1.

For every j in A, project ∑_{i∈A} M_ji f_i onto the neighbours of j.
Those neighbours form one orthonormal set by triangle freedom, even
though they lie in two contexts. Bessel gives

    ∑_{i∈A} p_i M_ji² ≥ ∑_{v∈N(j)} p_v |∑_{i∈S_v} M_ji r_vi|².

Sum over j. The term from v is exactly p_v ‖M[S_v,S_v] r_v‖².
Taking real parts of r_v preserves its sum and can only reduce the
squared norm. Minimizing independently for each v gives (1). ∎

There is freedom to set M_ji=0 when i,j have no common neighbour.
Such entries never occur in a block S_v and zeroing them only reduces
the left side. Another strengthening keeps the vectors r_v in the
proof. For each of B,C separately they satisfy ∑_v p_v r_vi=p_i.
Two neighbours v,w of j can contribute to the same entry M_ji only
when i,j share both neighbours. Thus (1) incorporates all repeated
intersections, including those within just one of B,C.

## A fixed formula for thirty events

In each of the three orientations take

    W = H diag(1/k_v) Hᵀ,     ℓ_i = W_ii,     d_i = ∑_v H_iv,
    M_ij = W_ij + (3−ℓ_j)/5 + δ_ij (10−d_j)/4.                     (2)

Every k_v is positive by the state sum. W counts common neighbours,
giving a smaller weight to a neighbour that sees more rows. Its row
sums are d_i and its trace is 20. The other terms in (2) adjust for
variation in the diagonal of W and in the total degree.

Sum left minus right in (1) over the three choices of A and write the
result as ∑ p_i z_i. Each event contributes one positive squared column
norm and two subtracted terms. The probability cap then gives

    0 ≤ ∑ p_i z_i ≤ (1/9) ∑_{X=A,B,C} (∑_{i∈X} z_i − min_{i∈X} z_i).   (3)

Indeed at most 1/9 can be assigned to any entry of z. All the quantities
on the right are computable from the graph with rational arithmetic.
The same reasoning allows different matrices in each orientation and
nonnegative linear combinations of tests, collecting coefficients
before applying the cap.

## Checks and limitations

Run `python search/ten_row_bound.py` from the repository root.
The [checker](../search/ten_row_bound.py) verifies the partition, triangle
freedom, linear solves and rational sign comparisons. It uses (2) as
written, including entries at far pairs. The following maxima are rounded
for display. Every upper bound is strictly below −1/40.

| Archived supports | Labelled inputs | Largest right side of (3) |
|---|---:|---:|
| Development examples | 118 | −0.02631531 |
| Final overnight leader 097316a813a1e997f5f6 | 1 | −0.78196743 |
| Additional selected representatives | 357 | −0.43452020 |

The first group comprises best30_support.json, the overnight review
shortlists and the shared and symmetry seed files. These examples were
used to choose the formula. The other two groups were checked after
fixing it. The checker removes duplicate edge sets on the same labels
across groups. Isomorphic copies may remain. The graph count measures
coverage of these archives. It gives no exhaustive coverage of the
(10,10,10) problem.

**Open target.** Does every support surviving the earlier necessary
conditions admit a negative upper bound in (3), using (2) or a suitable
choice of matrices? A proof of this would exclude (10,10,10).

## Two degree-dependent tests

The answer for (2) alone is negative **as a filter on the listed
combinatorial conditions**. Of the 28 labelled inputs supplied
in [the Opus benchmark](../search/ten_row_opus.txt)
from [commit 1182482](https://github.com/ManekiMeow/threecontext/commit/1182482446cb4c1bfb51f05c123f96869d311bba),
take the 26 selected there (omit zero-based labels 3 and 22).
All 26 give a nonnegative right side in (3). All 26 also have a
singleton and a distinct event in the same context seeing two
on the other side. Thus the later [Theorem 3.116ag](92-leaf-caps.md)
excludes them. Neither of the following tests needs that theorem.

Let k_j now denote the **smaller side degree of j**, and put

    δ_j = 16/25 if k_j=1,   1/15 if k_j=2,   0 otherwise.

Keep W, ℓ and d from (2) and use the same matrix rule in all three
orientations, including entries at far pairs:

    M_ij = W_ij + (3−ℓ_j)/q + [i=j] ((10−d_j)/4 + δ_j).

**Test 1.** Take q=4 and use (3) unchanged. The numbers δ_j merely
specify a matrix. The only required probability bounds are p_i ≤ 1/9.

**Test 2.** Take q=5 and apply the lower bounds u_j=1−9p_j ≥ δ_j
from [Proposition 3.83(b)](13-pair-reduction.md) and the
[sector bound](35-three-hall.md). They persist for added contacts,
as the lower bound is nonincreasing with degree. The residual deficits
u_j−δ_j are nonnegative and sum to 1−∑_{j∈X}δ_j on each context X.
Their contribution is bounded using a minimizer of z in that context.
This gives

    0 ≤ ∑ p_i z_i ≤ (1/9) ∑_X ( ∑_{i∈X} (1−δ_i) z_i
                                      − (1−∑_{i∈X} δ_i) min_{i∈X} z_i ).

Run the [rational checker](../search/ten_row_deficit.py) with

    python -S search/ten_row_deficit.py

| Inputs | Count | Largest bound, test 1 | Largest bound, test 2 |
|---|---:|---:|---:|
| Opus | 26 | −0.00003016 | −0.11289739 |
| Development | 118 | −0.09639552 | −0.32407761 |
| Final overnight leader | 1 | −0.61713195 | −0.88665567 |
| Additional representatives | 357 | −0.32142122 | −0.58733975 |

The checker verifies both strict margins 3/100000 and 1/10 before
rounding. The inputs were used to develop the tests. The 502 distinct
labelled edge sets are a finite benchmark. Neither rule is known to
exclude every possible support.
