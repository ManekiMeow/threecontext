# Near-rigidity budgets

Full proofs for [RESULTS.md](../RESULTS.md) §2.1 and §2.2. Statement numbers are global and unchanged.
Section numbers inside the text (§N.M, Section N.M) refer to the layout of RESULTS.md before the
reorganisation of 7 December 2026; [README.md](README.md) maps them to the current layout.

**Statements:** Lemma 59; Corollary 60; Remark 61.

**Computation files used** (paths cited in the proofs below):

* `search/ebudget_check.py`

---
## Near-rigidity budgets (new, 4 Nov) (former §2.4)

In H33 every event is "rigid" towards the others in a precise sense: Theorem 31's edge formula
⟨g_x|g_y⟩ = 3√(c_xc_y) holds where E vanishes. The operator E = F − (3/2)(1 + |ψ⟩⟨ψ|) measures the deviation, and
Lemma 3 caps it event by event. Writing the cap entrywise gives a budget that holds **in every dimension**.

**Lemma 59 (E-budget).** For every event x of context k and every context l,

    Σ_{y ∈ I_l} |⟨g_y|E|g_x⟩|² = ‖Π_l E g_x‖² ≤ ‖E g_x‖² = (1 − 9c_x)/4.

With phases ⟨g|ψ⟩ = √c > 0 and m the remaining context, the entries are:
* for y ∈ I_l with l ≠ k: ⟨g_y|E|g_x⟩ = ½⟨g_y|g_x⟩ + ⟨g_y|Π_m|g_x⟩ − (3/2)√(c_xc_y);
* for y ∈ I_k, y ≠ x: ⟨g_y|E|g_x⟩ = ⟨g_y|Π_l|g_x⟩ + ⟨g_y|Π_m|g_x⟩ − (3/2)√(c_xc_y), with l, m the two other contexts.

*Proof.* Π_k g_x = g_x, and ⟨g_y|Π_l|g_x⟩ = ⟨g_y|g_x⟩ when y ∈ I_l. Expand ⟨g_y|F|g_x⟩ and subtract
(3/2)(⟨g_y|g_x⟩ + √(c_xc_y)). The bound is Bessel's inequality for the orthonormal set I_l, together with Lemma 3. ∎

On an edge, triangle-freeness kills ⟨g_y|Π_m|g_x⟩, so the entry is ½⟨g_y|g_x⟩ − (3/2)√(c_xc_y). This is the edge
formula with its error term. The rigid values are therefore:
* 3√(c_xc_y) on edges;
* (3/2)√(c_xc_y) for ⟨g_y|Π_m|g_x⟩ on non-edges;
* (3/2)√(c_xc_y) for the common-neighbour overlaps ⟨g_y|Π_l + Π_m|g_x⟩ inside one context.

Lemma 59 caps each event's total squared deviation from these values, separately for each context, by (1 − 9c_x)/4.

**Corollary 60 (covering).** Put δ_x = 1/9 − c_x.
* (a) Fix l ≠ k. Let B_0(x) be the events of I_l that are neither adjacent to x nor share a neighbour with x in
  I_m. Then c_x · Σ_{y ∈ B_0(x)} c_y ≤ δ_x.
* (b) Let D_2(x) be the other events of I_k that share no neighbour with x. Then c_x · Σ_{y ∈ D_2(x)} c_y ≤ δ_x.

*Proof.* For such y both overlap terms vanish, so the entry is −(3/2)√(c_xc_y). Sum the squares and compare with
Lemma 59. ∎

Consequences:
* A rigid event is adjacent to, or at distance 2 from, every event of the other contexts. It shares a neighbour with
  every event of its own context.
* H33 satisfies all of this (`search/ebudget_check.py`: max slack 8·10⁻¹⁶, entry formulas to 10⁻¹⁵, no
  violation).
* For (10,10,10), so in dimension 19, summing gives Σ_{x ∈ I_k} c_x c(B_0(x)) ≤ 1/9, and likewise for D_2.
  With probabilities near 1/10, each event leaves **at most about one event** of each context uncovered. With
  exactly uniform probabilities (all 1/10), |B_0(x)| ≤ 1 and |D_2(x)| ≤ 1.

**Remark 61 (more structure in the generic shape).**
* *Perfect matchings.* In shape (ii), the overlap matrix of every pair of contexts is nonsingular: its singular values
  are 1 and the nine cosines, all positive. By the Frobenius–König theorem each pair support has a perfect matching.
  With the connectivity condition above, each pair support is connected and has a perfect matching.
  Moreover, for every event x, N_l(x) × N_m(x) is a zero block of the nonsingular (l, m) overlap matrix, so
  |N_l(x)| + |N_m(x)| ≤ 10.
* *One isoclinic pair is already restrictive.* Suppose a single pair (B, C) has all nine cosines equal to t. Its
  overlap matrix X then satisfies XX† = t²I + (1 − t²)pp†.
  * For b ≠ b′, Σ_c X_bc X̄_b′c = (1 − t²)√(c_bc_b′) > 0. So every two B-events share a C-neighbour, and likewise
    with B and C exchanged (the disjoint-support graph of Theorem 35 is empty).
  * Counting pairs gives Σ_c C(k_c, 2) ≥ 45, so the pair has at least 35 edges (average degree ≥ 3.5; 35 needs
    five degrees 4 and five degrees 3). About half of its neighbourhoods are therefore heavy (weight > 1/3).
  * Theorem 36 needs all three pairs isoclinic; this constraint holds pair by pair.
* *Transfer form of triangle-freeness.* Take the pair (A, B) and principal frames, with Y − pp† = R_A†DR_B and D
  the diagonal matrix of cosines. The compression through C is Z = Y_AC Y_CB. Then
  Z = pp† + Φ̃Y with Φ̃ = R_A† M D⁻¹ R_A, where M is the matrix of A_C between the principal frames.
  Triangle-freeness reads Φ̃Y = −pp† on the support of Y.
  * Theorem 36 is the case Φ̃ ∝ I − pp†. There the edge entries all become proportional to √(c_ac_b), which leads to
    the design contradiction.
  * In the generic case Φ̃ mixes the rows.

**Why this does not yet close dimension 19.** For spread patterns the budgets are not exhausted. Take probabilities
near 1/10, so each budget is (9/4)(1/90) = 1/40 per context. By Cauchy–Schwarz on the row identities, a row needs
at least:
* about 0.0012 of its budget with three neighbours;
* about 0.0042 with four neighbours;
* exactly the whole budget with two neighbours (so equality is forced there).

Integrality gaps of the Theorem 31/36 type (1/12 or 1/6 against sums of probabilities near 1/9) bite only with
rigid or isoclinic structure, so the generic non-isoclinic case still needs one more idea. Two routes look viable:
1. A design argument for the three transfer matrices Φ̃ simultaneously, generalising Theorem 36.
2. A finite, isomorph-free enumeration of support graphs, followed by exact ϑ certificates. The pruning rules would
   be:
   * connected pair supports with perfect matchings;
   * Proposition 37's degree pairs;
   * Corollary 60.

   With uniform probabilities all of these are purely combinatorial, so the search in `event30_uniform_search.py`
   could be made exhaustive for that sub-case.
