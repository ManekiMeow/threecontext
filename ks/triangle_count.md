# A global triangle count excludes four K₄-free bases in dimension 20

Let four orthonormal bases of ℂᵈ have a K₄-free nonorthogonality graph H. Use edges between different bases and count every edge and every triangle once. Write m for the number of edges. For an edge e = ab define sₑ = |⟨a,b⟩|, and for a triangle T = abc define

    τ_T = ⟨a,b⟩⟨b,c⟩⟨c,a⟩,       t_T = Re τ_T.

The real part is independent of orientation. Let δ_T count the vectors of the remaining basis orthogonal to all three members of T. Put Δ = max_T δ_T.

**Proposition.** With X = ∑ₑ sₑ(1 − 3sₑ),

    m + (1 − Δ/6) X ≤ 4d² − 18d.                              (1)

Here every summand of X is nonnegative.

**Proof.** The common neighbours of a and b in the other two bases form an orthonormal set, since a nonorthogonal pair among them would complete a K₄. Let P be its orthogonal projector and rₐ = ‖Pa‖², r_b = ‖Pb‖², with the dependence on e implicit. Expanding ⟨a,b⟩ in each of the other two bases gives ⟨a,Pb⟩ = 2⟨a,b⟩ and ⟨a,(I−P)b⟩ = −⟨a,b⟩. Hence

    2sₑ ≤ √(rₐ r_b) ≤ (rₐ + r_b)/2 ≤ 1 − sₑ,

where the last inequality uses Cauchy–Schwarz on the residual projection and AM–GM. Thus sₑ ≤ 1/3.

The triangles through e satisfy

    ∑_{T ⊃ e} t_T = 2sₑ²,        ∑_{T ⊃ e} |τ_T| ≤ sₑ √(rₐ r_b) ≤ sₑ(1−sₑ).

The first equality again uses the two resolutions of the identity. Subtract the equality from the upper bound, use 2 max(0,−t_T) ≤ |τ_T| − t_T, and count each triangle at its three edges. This gives

    6 ∑_T max(0,−t_T) ≤ X.                                   (2)

To use the fourth basis, fix a ray w and let Π₁, Π₂, Π₃ be the projections onto its neighbours in the other bases. Put n_w = |N(w)| and S_w = ∑_{xy an edge in N(w)} s_{xy}². Expanding the projections gives tr(Π₁Π₂Π₃) = 0 by K₄-freeness and ∑_{i<j} tr(ΠᵢΠⱼ) = S_w. The complementary projections give

    Re tr((I−Π₁)(I−Π₂)(I−Π₃)) = d − n_w + S_w.

The left side is the sum of t_T over precisely those triangles in the other three bases that are orthogonal to w. Summing over w gives

    ∑_T δ_T t_T = 4d² − 2m + ∑_w S_w.                        (3)

Each triangle contributes the sum of its three squared edge moduli to ∑_w S_w. It contributes twice that sum to ∑_{e=ab}(rₐ+r_b). Therefore

    ∑_w S_w = (1/2) ∑_{e=ab}(rₐ+r_b) ≤ m − ∑ₑ sₑ.

The six pairs of bases have ∑ₑ sₑ² = 6d, so ∑ₑ sₑ = 18d + X. Substitution in (3) and then (2) gives

    −(Δ/6) X ≤ ∑_T δ_T t_T ≤ 4d² − m − 18d − X,

which proves (1). ∎

**Corollary.** Route A requires d ≥ 21.

**Proof.** By Corollary 1.18 of RESULTS.md, d ≥ 20 and n_w ≥ 31 for every w, so m ≥ 62d. If d = 20, each ray has at least ten neighbours in each other basis (§5.17). Each triangle has no common neighbour in the fourth basis. Its three supports there therefore contain at least 30 incidences with multiplicity at most two, covering at least 15 positions. Thus Δ ≤ 5. Also X > 0, since X = 0 would make every nonzero cross overlap have modulus 1/3 and each support size nine. Equation (1) now gives m < 4d² − 18d = 62d, a contradiction. ∎

This bound uses the lower bound of 31 events for a three-context GHZ paradox, whose proof is computer-assisted. The global count itself is analytic and uses no flatness, phase or symmetry assumption. It concerns Route A only. A four-basis KS union with blocked nonorthogonal transversals need not be K₄-free.

## A link with three-context minimality at dimension 21

In dimension 21 every ray has at least ten neighbours in each other basis
by [§5.17](../RESULTS.md#517-h33-nine-neighbour-supports-and-covariant-constructions).
Thus Δ ≤ 6 and (1) gives m ≤ 66d. In fact **m < 66d**, so the average
neighbourhood size is strictly below 33. At least one three-context
neighbourhood must have 31 or 32 events. In particular, proving
three-context minimality at 33 would raise the Route A bound to 22.

To see strictness, equality would force equality throughout (2) and the
upper bound in (3). For every edge this requires rₐ = r_b and equality
in Cauchy–Schwarz for the vectors of absolute overlaps of a and b with
their common neighbours. The two vectors are therefore identical. Hence
all three edge moduli in any triangle agree. Also every τ_T is real by
equality in 2 max(0,−t_T) ≤ |τ_T| − t_T.

Fix w. Its neighbourhood is connected. Otherwise each connected component
spans a subspace orthogonal to the others. The projection of w to each
component is nonzero and has an expansion using that component in each of
the three bases. After normalization this is a three-context paradox, since
there are no triangles in N(w). Each component therefore has at least 31
vertices, whereas n_w ≤ 35 by Corollary 1.5.

It follows along paths in N(w) that every edge through w has the same
modulus s. In each other basis there are k = 1/s² neighbours, with
10 ≤ k ≤ 11 since 3k ≤ 35. Expand the overlap along any edge through
w in one remaining basis and multiply by the conjugate overlap. Each
nonzero summand is a real triangle product ±s³ and the sum is s².
Thus 1/s = √k is integral, impossible for k = 10 or 11. ∎
