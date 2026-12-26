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
