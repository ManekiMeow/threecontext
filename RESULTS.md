# Smaller three-context GHZ graphs, lower bounds, and the four-context Kochen–Specker problem

Follow-up to *Exploring the boundary of quantum correlations with a time-domain optical processor*
(arXiv:2208.07794; Sci. Adv. 2025). Everything numerical is reproducible from `search/` and `ks/`. Every graph
certificate marked **(exact)** is checked in rational arithmetic by `search/verify_all.py`, `search/minimal37.py`,
`search/dualcert.py`, or the standalone checkers named with each result.

Notation (following Theorem 1 of the paper). `H` is the graph whose vertices are the events and
whose edges join **non-orthogonal** pairs. In the paper's figure this is the Perkel graph. The
exclusivity graph is `G = complement(H)`. A three-context GHZ paradox is the same thing as a graph
`H` with

* `H` triangle-free (`alpha(G) = 2`),
* `H` 3-colourable (`chi(H) = 3`; the colour classes are the contexts),
* `theta(complement(H)) = 3`.

Because `theta(Hbar) <= chi(H) = 3`, only the inequality `theta(Hbar) >= 3` needs a certificate.

**Layout.**
* §1: **H33 and the minimality bounds**, the main results, including extremal realizations (n = 2d − 7) and the state of the
  open sizes below 33 events (§1.5).
* §2: **applications** of H33: self-testing and one-way communication.
* §3: **exclusions**. Every proved obstruction appears there in condensed form: statement and idea of proof. The full
  proofs, their checks and the computation files they use are in [`exclusions/`](exclusions/README.md).
* §4: the other three-context GHZ examples found (tri-Cayley graphs, H36, H37, the Z13 graph, Perkel, the affine
  family).
* §5: Kochen–Specker sets covered by four cliques (four contexts).

Statements are numbered by section in reading order: Theorem 3.5 is the fifth numbered statement of §3. They
were renumbered on 8 December 2026. Scripts, logs and briefings still use the old global numbers, and
[exclusions/README.md](exclusions/README.md#statement-numbers) has the concordance.

## Summary

| question | result |
|---|---|
| (1) smaller graph than Perkel (57 vertices) | **H33: 33 events, dimension 20** (exact; §1.1). Built from the affine plane AG(2,3): the 9 points form one context and two copies of the 12 lines the other two. Its realization is unique, so dimension 20 is forced, real or complex. It came from the equality case of Theorem 1.2, not from a search. Previous records: the 36-vertex tri-Cayley graph H36 (dimension 26) and Perkel (57 vertices, dimension 37); see §4. |
| (2) minimality | **n_min ∈ [31, 33] and d_min = 20** (§1.2). Every three-context GHZ graph has at least 30 events (Corollary 1.3), and 30 events would need contexts (10,10,10). **These are impossible in every dimension** (Theorem 1.16, §1.4; computer-assisted, with exact integer certificates). The projection bound **n ≤ 2d − 7** (Corollary 1.5) rules out dimension 18, and its equality case shows that dimension 19 would also force contexts (10,10,10) (Theorem 1.6). H33 attains both n = 2d − 7 and d = max_k\|I_k\| + 8. Equality n = 2d − 7 has a rigid normal form, and in dimension 20 it allows only H33 or contexts (11,11,11) (Corollary 1.9; §1.3). In every d ≥ 21 it is attained by edge blow-ups of H33 (Proposition 1.10). Whether 31 or 32 events are possible is open; the contexts would be (10,10,11), (10,10,12) or (10,11,11). Two contexts at a time (§3.10): a pair of contexts occurs in some GHZ graph iff one semidefinite program on its events has value 3 (Proposition 3.52); pairs of 10 and 11 or 11 and 11 events do occur (Proposition 3.57), so a proof of n_min = 33 must use all three contexts. Any two contexts satisfy dim(S_k ∩ S_l) ≤ min(\|I_k\|, \|I_l\|) − 8, with a local trine normal form at equality (Theorem 3.53); consequently **(10,10,12) needs d ≥ 21** (Corollary 3.56). For a 10-event context the case of eight blocks is excluded, so in all partitions below 33 events every pair with a 10-event context has exactly nine principal-angle blocks (Corollary 3.62). Vertex splitting makes the open partitions upward closed: **n_min ≤ 32 iff (10,10,12) or (10,11,11) is realizable**, and n_min = 31 iff (10,10,11) is (Corollary 3.64). Below 33 events no pair of contexts is exact (Π_ZEΠ_X = 0; Lemma 3.65, Corollary 3.66). In dimension 20 the three projections cannot have eight common trine planes in (10,10,10) or (10,10,11), and in (10,11,11) only in one open sub-case (Theorems 3.70, 3.71). In any dimension, a 10-event context of (10,10,10), (10,10,11) or (10,10,12) has no eight common trine planes, so rank-one Ω forces exactly seven (Theorem 3.76, Proposition 3.78); aligned pairs (σ = 0) satisfy a strict 3-path positivity and are excluded near the isoclinic case (Theorems 3.80, 3.81). In that seven-plane case the pair support of the other two contexts has maximum degree at least 4 (Corollary 3.85), and aligned pairs whose principal cosines take exactly the two values 1/3 and 2/3 are excluded when the third context has 10 events, and for some multiplicities otherwise (Theorem 3.88). With computer assistance, seven common trine planes force an event with at least four neighbours in another context also when Ω has rank two (Theorem 3.99). For rank-two Ω with five or six common trine planes the same holds when the tilt of the tail is at most 1/680 (Theorem 3.113, computer-assisted). In the eight-plane case of (10,11,11) both 11-event contexts X satisfy 4‖Π_XEl‖² > 1/50 for the tail vector l (Theorem 3.103). |
| (3) applications | §2. H33 self-tests its realization (Theorem 2.1) with error O(√ε) and an explicit constant (Proposition 2.2). The three H33 measurements give an N-player parity game with quantum optimum (2 + √3)/4 and local optimum [1 + (2/3)^(N−1)]/2 (Theorem 2.3). Two H33 measurements implement the readouts for 2D hidden linear function circuits (Proposition 2.4). One copy admits exact one-way costs of 33 private-coin classical values, 21 public-coin classical values, and quantum dimension 20. The public-coin classical optimum for k copies is 21^k (Theorem 2.5). |
| (4) exclusions | §3 and [`exclusions/`](exclusions/README.md). **Contexts (10,10,10), and with them dimension 19, are excluded completely (Theorem 1.16).** The earlier partial results on this case do not use the computer-assisted theorem: a dimension-19 realization would have no event of probability 1/9; the generic projection shape with not all pairs isoclinic (Theorems 3.7–3.8); connected pair supports with perfect matchings; no context-preserving symmetry transitive on a context, and no C5-double symmetry (Theorems 3.35, 3.36); α(H) ≤ 13. With uniform probabilities, no isoclinic pair and no cubic pair support (Theorems 3.9, 3.27). The most rigid aligned case (E² scalar) is reduced to 55 degree profiles (Lemma 3.29, Theorem 3.30 and Lemmas 3.31–3.33). All balanced linear-incidence generalizations of H33 and all regular unweighted Hoffman constructions on 30 events are excluded (Theorem 3.43, Proposition 3.23). In all four partitions below 33 events, every pair involving a 10-event context meets only in ψ and has exactly nine principal-angle blocks (Corollaries 3.56, 3.62, 3.66), and no pair of contexts is exact (Lemma 3.65). In these partitions, with all probabilities positive, pair supports with a 10-event context are connected in every dimension (Proposition 3.82), and a 10-event context has at most one event with a single neighbour in another context, of probability at most 1/25 (Proposition 3.83). If Ω has rank one on a context of a dimension-19 realization, the three subspaces are real in a suitable basis, and the pair support of the other two contexts has maximum degree at least 4 (Proposition 3.84, Corollary 3.85). In dimension 19 every probability would exceed 1/326, and each combination Y_XY − Y_XZY_ZY of overlap matrices would have rank 9 with no vanishing 9 × 9 minor (Theorem 3.94, Proposition 3.100). An event a with a single neighbour b in another context would be joined by 3-paths to at least eight of the other nine events of its context, and b would have exactly four neighbours in the context of a unless c_a > 0.045c_b (Proposition 3.116). Further partial results have numbers that end in a letter (from the branch `research/ghz31-32`, see the note in §3): for example, in (10,10,10) every event has total degree at most nine (Theorem 3.93m), and between any two contexts of ten events some event has at least four neighbours (Theorem 3.22e). |
| (5) other examples | §4. Tri-Cayley graphs over Z13, Z14 and Z2×Z6 (36–42 events), the vertex-critical graphs H36 and H37, the affine family H(q, r) (H33 is H(3,4)), and Perkel. Realization dimensions are determined by the graph for H33, H36 and Perkel; H37 has a 92-dimensional optimal face. The pair reduction gives certified GHZ graphs with contexts (11,11,14) (36 events), (11,11,16) and (10,11,29) (§3.10). |
| (6) four-context KS set | **Yes, on both routes.** [256 real rays in dimension 64](ks/four64/README.md) have no contacting transversal. [768 real rays in dimension 192](ks/four64/route_b.md) have transversals but one basis blocks them all. Four covering bases are optimal. On Route A, every ray is non-orthogonal to at least 31 rays in the other bases, and the dimension must be at least **21** by the [global triangle count](ks/triangle_count.md) in §5.9. Dimension 21 would require [at least three rays with 31- or 32-event neighbourhoods](ks/density/README.md). The K4-free case is the only one in which this bound applies. **Reductions (Section 5.2):** rays outside every basis are redundant, so the problem is exactly "four disjoint orthonormal bases with a KS union". Only internal bases meeting ≥ 3 of the four can block a K4. A symmetry group transitive on all four bases forces the K4-free case. Four Pauli eigenbases are never KS. In the K4-free case every cross overlap is at most 1/3. **[No example exists in d ≤ 9](ks/nine.md), so d ≥ 10** (§5.3, computer-assisted). **The orthogonality graph is never strongly regular, and a vertex-transitive one forces the K4-free case** (Section 5.4). **H33 cannot be used in the K4-free route** (two of its contexts have overlap 1/2 > 1/3; Theorem 5.30). **In dimension 20 every completion of H33 with ψ in the fourth basis is KS-colourable** (Theorem 5.32). Proposition 5.31 classifies all contained bases through ψ. Each of the 24 parallel line pairs extends to a colouring of a disjoint cover. The affine-plane equations also force at least 36 neighbours in the third basis of a K4-free cover if a root has nine and twelve or thirteen in the first two (§5.17). Section 5.14 describes the duality and the 10000-ray orbit. **Symmetric families (Section 5.6, computer-assisted):** Cayley skeletons over Z_p that are invariant under the e-th powers are empty for 56 pairs (p, e) with p ≤ 151, including every e = 2, 3. |

**Multiplier families (Sections 5.6–5.7)**

* [**No multiplier-family KS graph for any prime p and index e ≤ 5**](ks/multiplier_theorem.md) (§5.7, computer-assisted). Exact neighbourhood certificates exclude 829 support patterns and [shared projector moments](ks/multiplier_moments.md) exclude the other 29. The latter include the ten index-4 and nineteen index-5 patterns that passed the earlier census.
* The [orthogonal rank exceeds p](ks/multiplier_templates.md) for all K4-free multiplier supports with e ≤ 5, even with arbitrary extra zeros. At index six [six patterns remain](ks/index6/README.md), all with one class per part pair. The general existence question remains open.

**KS-uncolourable skeletons without a realization exist** (Section 5.8, exact certificates): the 16-ray Shrikhande pattern; a d = 41 skeleton satisfying every combinatorial condition; and a d = 137 skeleton in the zoo's family that passes the local GHZ test at three of its four bases. More certified non-realizable skeletons (the historical d = 6 SAT model, Shrikhande blow-ups up to d = 20) are in Section 5.9. **Proposition 5.20 (§5.9)** turns the duality of Proposition 3.44 into a global rank test: a realizable skeleton's ϑ-optimal face must contain a point of rank ≥ 2d − c_kl (the Gram matrix of the projectors). All 20 multiplier candidates pass it. In d = 19, Theorem 3.35 also forbids ray stabilisers that are transitive on a neighbour set. A moment relaxation that couples the neighbourhoods of different rays is strictly feasible for p = 97 (§5.10), so it does not exclude that candidate either. Section 5.11 shows that phase parity is exhausted on the other candidates. Section 5.12 and the [eleven-label exclusion](ks/parity11.md) require at least thirteen bases after toggling the covers in a parity proof, in every dimension. Section 5.13 gives a local colouring criterion (Proposition 5.25), shows that exact Born couplings can fail at every root of a colourable union, and derives the blocker and projector-rank bounds of Corollaries 5.28–5.29.

---

## 1. H33 and the minimality bounds

### 1.1 H33: the 33-vertex graph from the affine plane AG(2,3)

This graph came out of the equality case of Theorem 1.2 (§1.2), not out of a search.

* **Contexts.** A = the 9 points of AG(2,3) = Z3². B and C = two copies of its 12 lines.
* **Edges (non-orthogonal pairs).** A point and a line (in B or in C) are adjacent iff the point lies on the line. A
  line b ∈ B and a line c ∈ C are adjacent iff they are distinct and parallel. That gives 96 edges, with degree 8 for
  points and 5 for lines.
* **Triangle-free.** A triangle would need a point on two parallel lines.
* **Realization (exact).** The Gram matrix has 1/√12 on point–line edges, 1/2 on line–line edges and 0 on non-edges.
  * Its spectrum is `3^1, 2^3, (3/2)^16, 0^13`, so it is PSD of rank **20**. The check uses the rational matrix
    `D⁻¹GD` and the identity `K(K − 3/2)(K − 2)(K − 3) = 0`.
  * The state is ψ = (1/3)Σ_A g_a = (1/√12)Σ_B g_b = (1/√12)Σ_C g_c.
  * Every point has probability 1/9 and every line 1/12, so each context sums to 1 and `θ(H̄33) = 3`.
* **Unique realization.** By Theorem 1.2 the realization is unique up to unitaries, so dimension 20 is forced. For
  comparison: H36 needs 26, Perkel 37, and H37's approximate 24 is not certified.
* **Vertex-critical and edge-critical (exact).**
  * Deleting a vertex leaves a proper 3-colouring with a class of at most 9 vertices, out of only 32. By Lemma 1.1 and
    Theorem 1.2 that is impossible.
  * Deleting a point–line edge violates step 3 of Theorem 1.2. Deleting a line–line edge violates step 6.
* **3-colourings.** Every proper 3-colouring has the 9 points as one class; the 16 colourings with a fixed colour for one
  point all have this shape. Every vertex sees both other colours in each colouring, as the rigidity argument of
  [exclusions/01](exclusions/01-basic-bounds.md) requires.
* **Why the earlier searches missed it.** The contexts have unequal sizes (9, 12, 12) and the graph is not regular,
  so it lies outside the tri-Cayley and Cayley families of Section 4.1.
* Files: `search/h33.py` (exact verification, including the uniqueness step), `search/h33.log`, `search/h33.g6`.

### 1.2 The minimality bounds

Proofs: [`exclusions/01-basic-bounds.md`](exclusions/01-basic-bounds.md) and
[`exclusions/02-projection-bound.md`](exclusions/02-projection-bound.md).

**Setup.** Unit event vectors g_i with g_i ⊥ g_j for non-edges, a state ψ, and contexts I_1, I_2, I_3 that are
orthonormal with ψ in each span S_k. Write c_i = |⟨ψ|g_i⟩|², Π_k for the projection onto S_k, F = Π_1 + Π_2 + Π_3
(so Fψ = 3ψ and tr F = n), and E = F − (3/2)(1 + |ψ⟩⟨ψ|). Triangle-freeness gives tr(Π_1Π_2Π_3) = 0.

* **Lemma 1.1 (one identity per event).** ‖E g_i‖² = (1 − 9c_i)/4. So every probability is at most 1/9, every
  context has at least 9 events, and Σ_i ‖E g_i‖² = (n − 27)/4. Summed, this is the trace identity
  Σ_f f(f − 3/2)² = n/4 over the spectrum of F.
* **Theorem 1.2 (a context with exactly 9 events).** Then every event of it has probability 1/9, the other contexts
  have at least 12 events, and d ≥ 20. If both have 12, the graph is H33 and its realization is unique.
  *Idea:* T = Π_2 + Π_3 equals 1/2 on S_1 ⊖ ψ; a two-projection argument gives each pair of points common-neighbour
  mass 1/12, which forces a Steiner triple system, i.e. AG(2,3).
* **Corollary 1.3 (n ≥ 30, d ≥ 18).** From Lemma 1.1 and Theorem 1.2, with an exact spectral table for d.
* **Lemma 1.4 (three-projection trace inequality).** 8 Re tr(ABC) ≥ rank A + rank B + rank C − 2D for orthogonal
  projections on C^D. *Idea:* the two-projection block decomposition; each nontrivial block costs at least −2.
* **Corollary 1.5 (n ≤ 2d − 7, hence d ≥ 19).** Apply Lemma 1.4 to A_k = Π_k − |ψ⟩⟨ψ|, where tr(A_1A_2A_3) = −1.
  Also d ≥ max_k |I_k| + 8. H33 attains both.
* **Theorem 1.6 (dimension 19 forces 30 events).** Equality in Lemma 1.4 gives eight trine blocks and pair sectors;
  31 events would make two size-10 contexts with twin deficient events, and an integrality mismatch 1/12 against a
  multiple of 1/9. So d = 19 needs exactly 30 events in contexts (10,10,10).

**Where minimality stands.** **n_min ∈ [31, 33] and d_min = 20.** H33 has 33 events and dimension 20, so only the
number of events is open.
* Contexts (10,10,10) are impossible (Theorem 1.16, §1.4). This excludes 30 events (Corollary 1.3) and dimension 19
  (Theorem 1.6).
* A paradox with 31 or 32 events has contexts (10,10,11), (10,10,12) or (10,11,11). It exists iff (10,10,12) or
  (10,11,11) is realizable, and one with 31 events iff (10,10,11) is (Corollary 3.64).
* (10,10,11) is excluded in part (§1.5).
* In dimension 20 itself, 33 events means H33 or the open (11,11,11) case (Corollary 1.9), for which a calibrated
  search found nothing.
* (10,10,12) needs d ≥ 21 (Corollary 3.56).
* Pair level (§3.10): every partition below 33 contains a (10,10) or a (10,11) pair of contexts. (10,11) and (11,11) pairs
  occur in GHZ graphs (Proposition 3.57); no (10,10) pair is known to (Conjecture 3.58 would leave only (10,11,11)).

### 1.3 Extremal realizations: n = 2d − 7

Proofs: [`exclusions/02-projection-bound.md`](exclusions/02-projection-bound.md). Call a realization *extremal* if
equality n = 2d − 7 holds in Corollary 1.5. H33 is extremal.

* **Proposition 1.7 (normal form).** Equality forces the normal form ℂψ ⊕ eight trine blocks ⊕ pair sectors
  Q_12, Q_13, Q_23 of total dimension d − 17. Equivalently W = G − I has spectrum 2, 1^(d−17), (1/2)^16, (−1)^(d−7),
  or W⁴ − (5/2)W³ + (5/2)W − I = 0. So an extremal realization is a choice of bases of three fixed subspaces, and on
  every edge the normalized trine components meet at inner product −1/2. Degenerate extremal examples (with a
  zero-probability event) exist in every d ≥ 20.
* **Theorem 1.8 and Corollary 1.9.** In an extremal realization, a 10-event context C shares no pair sector with
  one other context B, which then needs ≥ 12 events, so d ≥ 21. *Idea:* any two of the nine probability classes of
  C have common B-mass 1/12, and each B-event covers only three pairs; with 12 events this is AG(2,3) again. Hence
  **a 33-event realization in dimension 20 is H33 or has contexts (11,11,11)** with three one-dimensional sectors.
* **Proposition 1.10 (edge blow-ups).** Double both ends of an edge using one new dimension. These give extremal
  realizations with **all probabilities positive in every d ≥ 21**. The first one has the (10,12,13) shape forced by
  Theorem 1.8.
* **Lemma 1.11 (modules).** Events of a context X with a common neighbourhood in another context differ only in the
  pair sectors, so there are at most 1 + dim Q_X of them. In particular the difference vector of a twin pair is a
  sector vector.
* **Trine cocycle.** The trine Gram blocks M_XY satisfy M_AB M_BC = M_AC and M_XY M_XY* = I − P_X. This restates
  the spectral identity of Proposition 1.7, and it is the complete system for the open (11,11,11) case.
* **Theorem 1.12 and Corollaries 1.13–1.14.** In a positive (11,11,11) realization in dimension 20, every context pair
  has connected support. In each context at most one pair of events can have identical neighbourhoods toward either
  other context. Over the reals, every context pair needs a negative overlap in positive-state phases, and at least
  two contexts must contain a probability below 1/12. In particular the real flat case is impossible.
* **Proposition 1.15.** Across a one-dimensional pair sector, every neighbourhood has mass at most 1/3, with an exact
  formula, and the pair's edge mass Σ_{x~y} c_x c_y lies in [1/4, 1/3]. With connected support it is strictly above
  1/4: equality would make the pair matrix positive, and Perron–Frobenius forbids the double singular value 1. In
  (11,11,11), a set of events with pairwise disjoint neighbourhoods in another context has at most three members
  unless two of them have identical coordinates. Every extremal realization satisfies G_XZ + 2 G_XY G_YZ =
  3 s s^T + R (rank two). These conditions do not close (11,11,11) on their own: the Z_11 pattern {1,2,3} passes them.
* **Numerical evidence against (11,11,11).** A normal-form search with the binary edge condition (each cross Gram
  entry is 0 or exactly 3√(c_x c_y) + sector term) finds H33 in 16 of 80 starts and the d = 21 blow-ups in 4 of 40,
  but nothing in 125 starts for (11,11,11) (`search/extremal_binary.py`). With complex bases it finds H33 in 3 of
  20 starts and nothing in 40 for (11,11,11) (`search/extremal_binary_complex.py`). A search restricted to trine
  components that are rays of ℂ³ finds H33 in 18 of 30 starts and nothing in 89 for (11,11,11) (§4.8,
  `search/extremal_rays.py`).
* So the real question is whether every extremal graph is a blow-up of H33. An (11,11,11) example with all
  probabilities positive cannot be a blow-up, since un-blowing it would give 31 positive-probability events in
  d = 19, which Theorem 1.6 excludes.

### 1.4 No paradox with three contexts of ten events

Proof: [`exclusions/14-ten-ten-ten.md`](exclusions/14-ten-ten-ten.md). Programs and certificates:
[`search/ten_ten_ten/`](search/ten_ten_ten/README.md).

* **Theorem 1.16 (computer-assisted, exact certificates).** No three-context GHZ paradox has three contexts of ten
  events, in any dimension, over the real or the complex numbers. *Idea:* complete the graph to a maximal
  triangle-free one. Take a random order of the contexts, a random event and a random partner, and sort the pairs by
  their local pattern (3,234 patterns are possible). The averages of overlaps and probabilities over the pairs of a
  pattern satisfy linear equations, inequalities and Gram conditions, each proved by hand. Integer combinations of them
  give a contradiction: one certificate for graphs in which some event has a single neighbour in another context, one for
  all others. Two programs check both with integers only.
* **Corollary 1.17 (n ≥ 31, d ≥ 20).** Every three-context paradox has at least 31 events and dimension at least 20. With
  H33: **n_min ∈ [31, 33] and d_min = 20**. *Idea:* 30 events and dimension 19 both force contexts (10,10,10)
  (Theorems 1.2 and 1.6).
* **Corollary 1.18 (K4-free four bases).** If the non-orthogonality graph of four orthonormal bases of ℂ^d is K4-free, then
  d ≥ 20 and every ray is non-orthogonal to at least 31 rays of the other bases.
* **Inputs.** Lemma 1.1, Propositions 3.14, 3.83, 3.92 and 3.93, a bound on each probability in terms of the two degrees, two
  spectral bounds, and *strict expansion*: in (10,10,10), any s events of one context, 2 ≤ s ≤ 8, have at least s + 1
  neighbours in each other context.
* **Status.** The proof was checked by independent readings, by a second program and by a separate audit on the branch
  `research/ghz31-32`, all of them by AI systems. No person has refereed it yet, and it is not formalised.

### 1.5 Contexts (10,10,11): excluded in part

Proof: [`search/unequal/JOINT_FIVE.md`](search/unequal/JOINT_FIVE.md), with an
[index of all conditions](search/unequal/JOINT_INDEX.md). Check: [`search/check31/`](search/check31/README.md).

Take the graph of nonzero overlaps of a (10,10,11) paradox and complete it to a maximal triangle-free graph (the added
edges have overlap zero). Count the neighbours of every event in each of the two other contexts.

* **Theorem 1.19 (computer-assisted, exact certificates).** In every such completion, some event has at most two or at
  least six neighbours in one of the other contexts. *Idea:* the averages of Theorem 1.16, for three different sizes. If
  all numbers were between 3 and 5, fives could occur in three directions: from the eleven to a ten, from a ten to the
  eleven, and between the tens. Each of the eight sets of directions is excluded by one integer certificate.
* **Open for (10,10,11).** All completions in which one of the numbers is at most 2 or at least 6.
* **Status.** Checked, no error found ([`search/check31/`](search/check31/README.md)): three programs confirm every
  certificate, and five readers proved every condition and constant again; a sixth tried to refute them. The proof and the
  check are the work of AI systems; no person has refereed them. All three programs use the same generator of the
  conditions, which was compared with values computed directly from the definitions.

---

## 2. Applications

Further applications are in [`applications/README.md`](applications/README.md): certified randomness (every
three-context paradox gives at least log₂9 bits per round; H33 gives 3.17 to 3.58, with three settings and
arbitrarily weak seeds), the noise law v > 7/(d+7), a dimension witness, and a proof that three stabilizer bases
never give a three-context paradox.

### 2.1 Self-testing with H33

Full checks: `search/self_test.py` (log `search/self_test.log`). This is the graph-theoretic self-testing of Bharti
et al. (PRL 122, 250403, 2019), applied to the GHZ paradox.

**Setting.**
* A quantum realization of the 33 events is a state ρ on any Hilbert space and projections P_i of any rank, with
  P_iP_j = 0 whenever i ≠ j are non-adjacent in H33. In particular, the projections within each context are
  orthogonal.
* No assumption is made on the dimension, the ranks or purity. The exclusivity relations are assumed, as in all
  contextuality-based self-testing.
* Purify ρ to ψ. Then the Gram matrix X of (ψ, P_1ψ, …, P_33ψ) is feasible for the theta SDP of H̄33: X_00 = 1,
  X_ii = X_0i, X_ij = 0 on the 432 exclusive pairs, X ⪰ 0. Its objective is the GHZ sum Σ_i ⟨ψ|P_i|ψ⟩ ≤ 3.

**Theorem 2.1 (H33 self-tests its realization).** Suppose Σ_i ⟨ψ|P_i|ψ⟩ = 3. Then X equals the ideal Gram matrix X*,
which is rational:
* ⟨ψ|P_i|ψ⟩ = 1/9 for points and 1/12 for lines;
* ⟨ψ|P_aP_ℓ|ψ⟩ = 1/36 on incident point–line pairs;
* ⟨ψ|P_bP_c|ψ⟩ = 1/24 on distinct parallel line pairs.

Hence span{P_iψ} is 20-dimensional, and some isometry maps ψ and the vectors P_iψ onto the ideal ψ and √c_i g_i.

*Proof.* There are two independent proofs.
1. *Via Theorem 1.2.* Normalizing the nonzero P_iψ gives a GHZ realization of a spanning subgraph of H33. Lemma 1.1 forces
   all nine points to be present. Theorem 1.2 then forces all 24 lines and the whole graph H33, whose realization is
   unique.
2. *Exact computation.* Take the certificate Z of Proposition 2.2, with ker Z = range X*. Any optimal X has
   ⟨Z, X⟩ = 0, so range X ⊆ range X*. With U an integer basis of range X*, the map M ↦ A(UMU^T) on symmetric
   20 × 20 matrices has full rank 210 modulo the prime 2147483629, so the optimal face is the single point X*. ∎

**Proposition 2.2 (robust self-testing, explicit constant).**
* *The certificate.* There is an Aut(H33)-invariant rational dual matrix Z. Its free orbital parameters are 12/23 on
  pairs of copies of the same line and 19/46 on intersecting B–C pairs. It satisfies Z X* = 0 and ⟨Z, X⟩ = 3 − Σ_i X_ii
  for every feasible X.
* *Its spectrum.* The characteristic polynomial is λ^20 (23λ − 33)^12 (23λ² − 432λ + 1518). So Z ⪰ 0, its rank is 14
  = 34 − rank X* (strict complementarity, exact), and its smallest nonzero eigenvalue is λ = 33/23.
* *The bound.* If Σ_i ⟨ψ|P_i|ψ⟩ ≥ 3 − ε, then
  `‖X − X*‖_F ≤ (1 + ‖A‖/σ)(√(8ε/λ) + ε/λ) ≤ 22.95 √ε + 6.77 ε`.
  Here ‖A‖ = √(3/2) is the norm of the constraint map, and σ = 0.1405 is its smallest singular value on the face.

*Proof.* Let K = ker X* and R = range X*.
1. ε ≥ ⟨Z, X⟩ ≥ λ tr X_KK.
2. ‖X_RK‖_F² ≤ tr X_RR · tr X_KK ≤ 4ε/λ.
3. X_RR − X* is supported on R and has A(X_RR − X*) = −A(X_RK + X_KR + X_KK). So its norm is at most ‖A‖/σ times
   that of the right-hand side. ∎

**Numbers and consequences.**
* *The true worst case.* Exact SDPs at ε = 10⁻² to 10⁻⁵ give much smaller deviations, and the order √ε is attained:
  * every probability lies within 0.52√ε of 1/9 or 1/12;
  * every point–line entry lies within 0.14√ε of its ideal value;
  * every line–line entry lies within 0.24√ε.
* *Vector level.* By Powers–Størmer, Σ_i ‖x_i − x_i*‖² ≤ ‖X − X*‖_1 for suitable representatives. So the states P_iψ
  are certified up to an isometry and an error O(ε^(1/4)).
* *For experiments.* A measured GHZ sum of three bases of at least 3 − ε certifies the whole 20-dimensional
  configuration and all 33 event probabilities. KCBS-type self-tests certify only a qutrit. The white-noise
  threshold of H33 is 1/(3 − 33/20) = 20/27 ≈ 0.741, against 37/54 ≈ 0.685 for Perkel. Self-testing was not checked
  for Perkel or H36.

### 2.2 One-way communication with the H33 preparations

Full argument: [`H33/communication.md`](H33/communication.md); exact checks: `python3 H33/communication.py`.

**Task.** Alice receives one of the 33 event labels i and sends a single message. Bob independently receives one of the
three contexts k and outputs an outcome of k. The target statistics are those of H33: p(j|i, k) = |⟨g_j|g_i⟩|² for
every event j of context k, with the remaining outcomes merged into one completion outcome per context or reported
individually in the stored bases. There is no prior entanglement and no other communication.

**Exact worst-case message sizes.**
* *Classical, private coins: 33 values.* The 33 × 33 table of event probabilities is strictly diagonally dominant
  (off-diagonal row sums 2/3 for points and 3/4 for lines), so it has rank 33 and cannot factor through fewer values.
* *Classical, unlimited shared randomness: 21 values.*
  * Lower bound: the linear witness W = Σ_i p_ii − (1/2) Σ p_ij, summed over all ordered cross-context pairs, satisfies
    W ≤ m for every m-valued protocol. In a message group, correctly answered inputs lie in distinct contexts, and
    each pair of them costs 1. H33 gives W = 33 − 72/12 − 24/4 = 21.
  * Protocol: twelve edges of a fixed matching (three A–B, three A–C, six B–C) plus nine singletons give 21 message
    values. The shared seed applies a uniform affine map of AG(2,3), and affine transitivity then reproduces every edge
    probability (1/12 point–line, 1/4 line–line). An exact rational allocation handles separate completion outcomes.
* *Quantum: dimension 20.* With E_j ≥ ρ_j forced by perfect own-context answers and R = Σ_i ρ_i,
  33²/d ≤ tr R² ≤ Σ_ij tr(ρ_i E_j) = 33 + 24 = 57. So d ≥ ⌈1089/57⌉ = 20, which the H33 rays attain. Mixed states,
  general POVMs and shared coins are allowed.

**For experiments.** The witness separates 20 from 21 classical values. Under depolarizing noise
ρ_i → vρ_i + (1 − v)I/20 with ideal measurements, it certifies more than 20 classical values for v > 727/747 ≈ 97.3%.
That is sufficient, not necessary. A physical test must enforce the message resource; a homodyne amplitude record can
itself carry more than 20 values.

### 2.3 Scalable games, circuits and communication with H33

**Theorem 2.3 (three-question H33 parity game).** Give each of N ≥ 2 separated players one of the three H33
contexts. They return +1 for any original event and −1 for any completion. On an entangled state encoded in
one of the trine planes of Proposition 1.7, the optimal quantum winning probability is (2 + √3)/4 ≈ 93.30%
when the sum of the questions is promised to have residue zero or one, and 7/8 in the version sampling all tuples. The optimal local
winning probability with shared randomness is [1 + (2/3)^(N−1)]/2. Even arbitrary cooperation inside either side
of a bipartition gives at most 5/6 when the sides share only classical randomness. A bounded-fan-in classical
circuit exceeding 5/6 needs depth Ω(log N) after the questions arrive, allowing arbitrary wiring. The quantum
strategy requires a shared cat state before the questions arrive. [Game, input distribution and proof](applications/scaling.md#1-a-parity-game-using-all-three-h33-measurements)

**Proposition 2.4 (logical Pauli readout).** One B-line and the union of its two distinct parallel C-line partners
give anticommuting binary observables on an explicit H33 plane. Preparing the B-line at every grid site, applying
logical controlled-Z gates in four nearest-neighbour layers and reading B or C realizes the 2D hidden linear
function task with certainty. The randomized bounded-fan-in classical depth is Ω(log n) for high worst-case
success by the Bravyi–Gosset–König theorem. This construction includes state preparation and requires two-site
entangling gates. [Encoding and circuit](applications/scaling.md#2-an-h33-readout-for-shallow-quantum-circuits)

**Theorem 2.5 (exact product communication).** For k independent uses of the full 33-preparation table with
separately chosen context queries, exactly 21^k classical message values are necessary and sufficient, even with an
arbitrary joint encoder, joint decoder and unlimited shared randomness. A quantum message of dimension 20^k
suffices, and the quantum trace bound scales as (33²/57)^k. The optimal fixed lengths at three copies are 14 classical
bits and 13 qubits. [Message bound and experimental witness](applications/scaling.md#3-exact-communication-for-the-full-h33-table)
The proof does not use H33: for every realization, k copies need at least W^k classical values and quantum dimension
at least (n²/tr F²)^k, with W the single-copy witness (28^k and 38^k for H(4,3) and the Perkel paradox; whether these
are attained is open). With depolarizing noise of visibility v on each copy the imperfect-data witness is
(15+6v)^k − 33^k[3^k − (2+p)^k], p = (1+19v)/20; at k = 3 it exceeds 2^13 only for v > 99.88% (97.3% for one copy).

---

## 3. Exclusions

Everything in this section is proved, either analytically or computer-assisted with exact certificates, unless it is
marked as a search. Each item gives the statement and the idea of the proof. The full proof, its checks and the
computation files are in the linked file of [`exclusions/`](exclusions/README.md). A *thirty-event GHZ graph* has
contexts (10,10,10), as forced in dimension 19. By Theorem 1.16 there is none. The results on this case below are older
and do not use Theorem 1.16; some are inputs of its proof, and many also hold for 31 and 32 events. Unless stated otherwise, the results hold in every dimension, with
arbitrary probabilities and complex overlaps.

**Statements whose number ends in a letter** (3.2a–b, 3.22a–g, 3.28a–b, 3.48a–br, 3.93a–ao, 3.94a, 3.116a–ah), the
strengthened Theorem 3.27 and Corollary 3.28, and the sharpening in Propositions 3.115 and 3.116 come from the branch
`research/ghz31-32` (26–27 December). They were checked on that branch only. Theorem 1.16 supersedes those that assume
contexts (10,10,10), and "open" in them refers to the time before it. Those on contexts of ten events with an arbitrary
third context also restrict (10,10,11) and (10,10,12).

### 3.1 Rigid and near-rigid events

Proofs: [01-basic-bounds](exclusions/01-basic-bounds.md), [03-dimension-19](exclusions/03-dimension-19.md),
[06-near-rigidity](exclusions/06-near-rigidity.md).

* **Theorem 3.1 (rigid events).** Call an event rigid if c = 1/9, i.e. Eg = 0. Two rigid events in one context force
  at least 11 events in each other context, and three force at least 12. *Idea:* rigid events have overlaps
  √c_x towards their neighbours, and two rigid events share neighbour mass exactly 1/12; then count classes.
* **Nearly rigid events.** With at most 32 events, the counts of Theorem 3.1 also hold for events of probability
  above (1 − ε)/9, with a non-explicit ε (compactness).
* **Corollary 3.2.** In (10,10,10), (10,10,11) and (10,10,12) no event is rigid; in (10,11,11) only the 10-event context
  can contain one. *Idea:* a rigid event has neighbourhood weight 1/3 in a 10-event context, which forces three rigid
  events there.
* **[Theorem 3.2a](exclusions/116-deficit-floor.md).** Every event facing two ten-event contexts has
  **p < 1111/10000** in any dimension, whatever the size of its own context. In particular every
  (10,10,10) deficit 1−9p exceeds 1/10000. Three neighbours would overspend the deficit on
  missing partners. Four on each side would force an integer count too close to 3/2.
* **[Theorem 3.2b](exclusions/128-discrepancy.md).** An event facing even one ten-event
  context has **1−9p > 1/2500**. Facing two such contexts gives **1−9p > 1/2000**.
  In any sizes a rigid event would have at least four neighbours and seven
  non-neighbours in each other context.
* **Lemma 3.3 (E-budget).** Σ_{y∈I_l} |⟨g_y|E|g_x⟩|² ≤ (1 − 9c_x)/4 for every event x and context l. The entries are
  explicit: ½⟨g_y|g_x⟩ + (2-path weight) − (3/2)√(c_xc_y). *Idea:* Bessel's inequality and Lemma 1.1.
* **Corollary 3.4 (covering).** c_x·c(B_0(x)) ≤ 1/9 − c_x and c_x·c(D_2(x)) ≤ 1/9 − c_x. Here B_0(x) (another context)
  and D_2(x) (its own context) are the events with no edge and no common neighbour to x. In (10,10,10) each event
  leaves at most about one event uncovered per context.

### 3.2 Geometry of dimension 19

Proofs: [03-dimension-19](exclusions/03-dimension-19.md), [06-near-rigidity](exclusions/06-near-rigidity.md),
[07-transfer-aligned](exclusions/07-transfer-aligned.md). Here W = ψ^⊥ has dimension 18 and A_k = Π_k − |ψ⟩⟨ψ| has
rank 9.

* **Lemma 3.5 (two shapes).** Either (i) eight trine blocks and a two-dimensional tail, or (ii) the generic shape: for
  every pair of contexts, nine two-dimensional blocks with angles strictly between 0 and π/2. *Idea:* the block
  decomposition of (A_2, A_3), with the per-block bound −1/8 from Lemma 1.4.
* **Proposition 3.6.** No neighbourhood weight equals 1/3. In shape (i) the tail lines are in general position, with
  explicit neighbourhood weights above or below 1/3.
* **Theorem 3.7 (shape (i) is impossible).** *Idea:* an exact edge formula makes every row support have at most three
  events. The graph of disjoint row supports is then connected and bipartite, and normalisation gives RS = 1 against
  RS = K > 1.
* **Theorem 3.8 (not all three pairs isoclinic).** *Idea:* odd rank forces nine identical line blocks, hence E² = 1/36
  and all probabilities 1/10. The support would be a 9-regular design whose cosines contradict the blocks.
* **Connected pair supports.** In shape (ii), S_k ∩ S_l = span ψ, so every pair support is connected. Every pair
  support also has a perfect matching (Theorem 3.19), so |N_l(x)| + |N_m(x)| ≤ 10 for every event x.
* **Theorem 3.9 (uniform probabilities: no isoclinic pair).** With every probability 1/10 in dimension 19, no reduced
  pair is isoclinic. *Idea:* the cosine lies strictly in (1/3, 2/3). Local column graphs force all degrees four and
  columns of star or triangle type, and both types end in counting contradictions.
* **Theorem 3.10 (one isoclinic pair, any dimension).** With principal cosine u: 1/3 < u < 2/3, and 1 − 9q < c ≤ q for
  every probability in the third context, where q = t/(2 + t) and t = u(1 − u). Trace bounds on the third subspace
  follow. Any two events on one side of the pair share a neighbour on the other, so the pair has at least 35 edges.
* **Lemma 3.11 (transfer matrices).** Ω = Y_AB⁻¹Y_ACY_CB is the event matrix of an operator on S_B, and every
  B-neighbourhood is a singular set of Ω. For aligned triples Ω is normal with spectrum {1, conj(τ_j)/|⟨α_j|β_j⟩|²}.
  Theorem 3.8 is the one-eigenvalue case.
* **Proposition 3.12 (aligned triples).** E² commutes with the three projections iff the triple splits into nine
  two-dimensional blocks with one line of each context ("aligned"). E² scalar forces all probabilities 1/10,
  Re τ_j = −1/9 and Y³ = (7/9)Y + (2/9)(J − I). An aligned triple has σ = Σ tr(A_kA_l) = 7, so an aligned uniform
  realization needs a four-element neighbourhood. *Idea:* central anticommutators give Clifford blocks of
  dimension ≤ 2.

### 3.3 Support obstructions on thirty events

Proofs: [04-support-structure](exclusions/04-support-structure.md).

* **Proposition 3.13 (30–32 events, any dimension).** Within any context, join pairs linked by a three-step path
  through the other contexts. This graph needs at least ten colours. In particular, on eleven events all missing
  pairs must lie in a star. On twelve events three disjoint missing pairs already exclude the support.
* **Proposition 3.14 (contraction).** Any two events of one context are joined by a path through the other two
  contexts. Neighbourhood maps are injective, context-preserving automorphisms act faithfully, and an involution
  moving one pair per context induces a 6-cycle. *Idea:* identifying vertices would give a GHZ graph with fewer than
  30 events.
* **Corollary 3.15 (orbit counting).** A group with r orbits on context A fixes at most 2^r − 2 vertices of another
  context; that context embeds equivariantly into the nonempty proper subsets of A.
* **Theorem 3.16 (bridges).** For a component (X, Y) of a pair support, c(X) = c(Y) ≤ c(W), where W are the
  third-context events seeing both X and Y. No component is complete bipartite, and |W| ≥ max(|X|, |Y|).
* **Theorem 3.17 (degree budget).** Σ_{i∈I_k} U(q_i, r_i) > 1 in each context, for an explicit rational function U of
  the two cross-degrees. *Idea:* the sector bound c ≤ 1/(1/α + 1/β + 1/ρ) maximised over neighbourhood masses.
* **Theorem 3.18 (regular pairs).** If the A–B and A–C supports are q- and r-regular, then
  (q, r) ∈ {(3,3), (3,4), (4,3)}.
* **Theorem 3.19 (perfect matchings).** Every pair support has a perfect matching. *Idea:* c(S) ≤ c(N(S)) and Hall.
* **Theorem 3.20 (disjoint neighbourhoods).** m events with pairwise disjoint neighbourhoods in another context have
  total probability below 7/32, 5/16, 2/5, 15/32, 21/40, 23/40, 49/80, 13/20, 27/40 for m = 2, …, 10. So there are
  never six such events, and no context splits as (5,5), (5,4,1) or (5,3,2). *Idea:* a symmetrised Gram-matrix SDP
  with rational certificates.
* **Theorem 3.21 (weighted degrees).** 2 < Σ_b c_b|N_A(b)| < 5 for every ordered pair of contexts. A pair support that is
  regular on one side has degree 3 or 4, and every pair support has at least 20 edges.
* **Corollary 3.22 (closed small neighbourhoods).** No set of events containing a whole context can have every member
  with a neighbourhood of at most two events, inside the set, in some other context. Hence some event has at least
  three neighbours in each other context, and some pair support has a 3×3 zero rectangle.
* **[Proposition 3.22a (subcubic pairs)](exclusions/16-subcubic.md).** A pair with all degrees at most three
  needs at least four degree-three events on each side and at least 23 edges. With 29 edges it must contain
  a four-cycle. These tests use a stochastic matrix on disjoint neighbourhoods and a shifted reflection bound.
  Theorem 3.27 rules out 30 edges. Theorem 3.22e below now excludes all subcubic pairs.
* **[Proposition 3.22b (reflected profiles, computer-assisted)](exclusions/24-reflected-profiles.md).**
  In any two positive ten-event contexts, if every degree in their pair support is two or three then
  there is a four-cycle. This holds for any third context. The proof combines the reflected pair
  contraction with local counts of common neighbours and verifies eighteen rational certificates.

* **[Proposition 3.22c (repeated intersections, computer-assisted)](exclusions/24-reflected-profiles.md).**
  In any two positive ten-event contexts the degrees cannot all be in {2,3}, even with four-cycles.
  The proof matches reflected inner products in the two orientations and counts pairs with two common neighbours.
* **[Proposition 3.22d (one-sided cubic, computer-assisted)](exclusions/26-reflected-flows.md).**
  If each event on one side of such a pair has three neighbours in the other, there must be a four-cycle.
* **[Theorem 3.22e (no subcubic pair, computer-assisted)](exclusions/26-reflected-flows.md).**
  **Every pair of positive ten-event contexts has a vertex of degree at least four in that pair**, in
  every dimension with any third context. For pairs with leaves the proof groups the reflected inner
  products by endpoint degrees and numbers of length-three paths.
  An [independent proof](exclusions/96-subcubic-independent.md) uses the analytic cubic result and nine
  integer certificates covering all other degree sequences, including those with leaves.
* **[Proposition 3.22f (31-edge pairs, computer-assisted)](exclusions/27-thirty-one-edges.md).**
  In any two positive ten-event contexts, degree sequence (3⁹,4) on each side forces a four-cycle.
  Without one, removing the two degree-four vertices and their neighbours leaves just five possible
  residual graphs. The proof checks integer duals on the corresponding zero rectangles.
* **[Theorem 3.22g (one-sided cubic, computer-assisted)](exclusions/26-reflected-flows.md).**
  In any two positive ten-event contexts, if all ten degrees on one side equal three then at least one degree
  on the other side is five or more. The proof handles repeated intersections using the full list of
  intersection sizes at the three neighbours of a root.

### 3.4 Uniform probabilities

Proofs in [05-uniform-probabilities](exclusions/05-uniform-probabilities.md) and [15-uniform-exclusion](exclusions/15-uniform-exclusion.md).

* **Proposition 3.23.** With all probabilities 1/10: every event's cross-degrees are (2,4), (3,3), (3,4), (4,2), (4,3)
  or (4,4); not all events are (4,4); and no regular unweighted Hoffman construction I + A/r exists on 30 events.
  *Idea:* for r = 3, A³ = 7A − 6I + 6J, and then common-neighbour counts give Σμ² = 42 < 44.
* **Theorem 3.24 (zero rectangles).** If two contexts are uniform, their pair support has a 3×3 zero rectangle.
  Saturated events in a uniform context are all of type (2,4), all (4,2), or a single (4,4). Each context has at most
  three degree-two events.
* **Corollary 3.25.** No isoclinic reduced pair with closed-Petersen support I + P, in any dimension.
* **Lemma 3.26.** A saturated event's empty rectangle is maximal on both sides.
* **Theorem 3.27 (no cubic pair, strengthened).** Two contexts of ten positive events cannot have a
  3-regular pair support, in any dimension, with arbitrary probabilities and any third-context size.
  The [reflection proof](exclusions/14-pair-reflection.md) gives an exact rational inequality violated by
  1,163 of the 1,165 cubic pairs. Equality forces incompatible third-context neighbourhoods in the other two.
  An [analytic proof covering all pairs, including four-cycles](exclusions/95-cubic-analytic.md) uses
  a contraction estimate weighted by the number of repeated intersections. The earlier uniform proof is in
  [05-uniform-probabilities](exclusions/05-uniform-probabilities.md).
* **Corollary 3.28 (strengthened).** In any thirty-event realization at least two pair supports are irregular
  by Theorems 3.18 and 3.27. For uniform probabilities this closes 154 of 8,854 degree-profile classes.
* **[Theorem 3.28a (no uniform realization)](exclusions/15-uniform-exclusion.md).** No thirty-event realization has
  every probability 1/10, over ℝ or ℂ in any dimension. *Idea:* in one context count pairs that share at least
  two neighbours in each of the other two. Two explicit squared-norm inequalities force these pairs to form a
  matching of opposite degree types. Pairs without common neighbours form a second matching, on flat events.
  Double counting around all three contexts forces a nonintegral common-neighbour count.
  This proof uses neither a support catalogue nor an SDP solver.
* **[Theorem 3.28b (quantitative version, strengthened)](exclusions/18-weighted-local.md).** Every thirty-event
  realization has some event with |c_x − 1/10| > 1/2000, fifty times the [earlier radius](exclusions/17-near-uniform.md).
  The weighted two- and four-event inequalities also apply away from uniformity. For example, two disjoint
  pairs in one context, each pair without common neighbours, have combined probability below 2/5−1/810.
  Within the excluded interval four events cannot form two such pairs. The remaining positive terms
  in the double count form a matching by the two- and three-event inequalities.

### 3.5 The scalar-defect case

Proofs: [08-scalar-defect](exclusions/08-scalar-defect.md). This is the case E² = 1/36 on W, the most rigid aligned
case. It is equivalent to a weighting Y of a triangle-free (10,10,10) support with row sums 1 into each other context
and Y³ = (7/9)Y + (2/9)(J − I).

* **Lemma 3.29.** E² scalar forces probabilities 1/10, dimension exactly 19, and every cross-degree 3 or 4. *Idea:*
  Clifford blocks give squared pair cosines in [1/9, 4/9]; a degree-two row would need too many common neighbours.
* **Theorem 3.30.** No event has type (4,4), so every type is (3,3), (3,4) or (4,3). *Idea:* a (4,4) event forces a
  local tree whose extension to the third context has a parity contradiction.
* **Lemma 3.31.** Every ordered pair of events in one context is joined by an oriented path through the other two
  contexts, in each order. Neighbourhoods form antichains. *Idea:* M = Y_ABY_BCY_CA = (J − I)/9 + iK with ‖K‖² < 1/81.
* **Lemma 3.32.** Every two events of a context share a neighbour. Pairs with neither an edge nor a common neighbour
  form a cross-context matching of flat (3,3) events. *Idea:* the frame budget 9/200 > 1/24, and the reflection 6E.
* **Lemma 3.33.** The eigenprojections of Y are linear in Y and Y², so row norms lie in [1/2, 4/5]. The total squared
  deviation of the rows from flat is exactly T/6. Real realizations satisfy Y_AB⁻¹ = J − 9Y_BCY_CA.
* **Closed.** Theorem 3.28a and Lemma 3.29 exclude all 55 previously remaining degree profiles at once.
  A nonuniform realization, if it exists, must have nonscalar E² on the reduced span.

### 3.6 Symmetric supports

Proofs: [09-symmetry](exclusions/09-symmetry.md). The realizing vectors need not share the symmetry.

* **Lemma 3.34 and Theorem 3.35.** Every transitive group of degree 10 contains C10, D5, F20, A5, 2⁴:5 or 5²:8. An
  exhaustive screen of the 46 allowed action triples (5316 classes, exact certificates) shows that **no thirty-event
  GHZ graph has a context-preserving symmetry transitive on some context**. This includes every covariant
  configuration (a group acting transitively on each context).
* **Theorem 3.36 (C5-double).** No context-preserving automorphism has two 5-cycles on each context. The proof reduces
  2,947,616 labelled quotients to 31,084 phase representatives, each excluded exactly.
* **Proposition 3.37 and Theorem 3.38.** Single p-cycles per context obey a displacement condition. No orbit pattern
  (m, 1, …, 1) with m = 7, 8, 9 exists, so there is no element of order 7 or 9.
* **Theorems 3.39, 3.40, 3.41 and 3.42.** No context has a nine-vertex orbit (Theorem 3.42). The proof goes through the
  C3×C3 cases: two nine-orbits and a fixed point (Theorem 3.39), three or two kernel lines (Theorems 3.40 and 3.41).
* **Consequences.** Every vertex-transitive candidate whose automorphisms preserve the contexts is excluded, and an
  element of order 5 has exactly one 5-cycle per context. What remains: C2, C3, C4 and single-5-cycle actions,
  automorphisms permuting contexts, and no symmetry at all.
* **Proposition 3.50 (rotating automorphism).** An automorphism of order 3 that rotates the contexts turns H into a
  digraph D on one context without loops and directed triangles. The overlap matrix N between consecutive contexts has
  numerical range in the triangle with vertices 1, ω, ω̄, and `tr N = tr N³ = 0`. So its other eigenvalues satisfy
  `Σ (Re λ³ + 1/8) = (m − 9)/8` with nonnegative terms, where m is the context size. For m = 10 the slack is 1/8.
* **Proposition 3.51 (swap family).** An involution that fixes A pointwise and exchanges B and C makes B = C a system
  of blocks on A, with B–C edges only between disjoint blocks. The Gram matrix is positive iff
  `2NᵀN − 1 ⪯ Ẑ ⪯ 1` for the normalized incidence and disjointness plans. This is H(q, r) with nets replaced by
  arbitrary block systems.
* **Searches in these two families (not proofs; `search/rotation30.py`, `search/swap30.py`).** Rotation family, 30
  events: 11 of 12 annealing chains end at the same support with **ϑ = 2.916007**. The same search reaches ϑ = 3 in
  both chains at 39 events, but misses H36 at 36 events (best 2.9947 in four chains), so it is not exhaustive. At 33
  events with contexts (11,11,11) the best value is 2.940. Swap family: the search rediscovers H33 at (9,12,12) from a random start, and reaches at
  most 2.866 at (10,10,10), (11,10,10), (12,10,10) and (10,11,11).
* **Vertex-transitive graphs (exhaustive, numerical).** A scan over all transitive groups of degree 30 and 33 covers
  the vertex-transitive graphs whose automorphisms do not preserve the contexts: the largest ϑ(H̄) is 2.845 and 2.836
  (2.807 and 2.554 among 3-colourable graphs). See §4.1.

### 3.7 Constructions excluded wholesale

Proofs: [10-linear-incidence](exclusions/10-linear-incidence.md).

* **Theorem 3.43.** Replacing H33's affine plane by a linear 10₃ configuration gives ten graphs up to isomorphism; all
  have θ(H̄) ≤ 11/4. Bounded searches over different B and C line systems and over repeated point pairs found
  nothing.
* Proposition 3.23 (§3.4) excludes every regular unweighted Hoffman construction on 30 events.

### 3.8 Upper bounds on the dimension

Proofs: [11-dimension-duality](exclusions/11-dimension-duality.md). These are upper bounds on d, by complementary
slackness for ϑ(H̄) = 3. They constrain dimension-19 supports from the other side.

* **Proposition 3.44.** Every strict vector 3-colouring of rank r (unit vectors at inner product −1/2 on edges) gives r
  linear relations among the events, so d ≤ N − r. This is exact on all 21 GHZ graphs from our searches. A rank-13
  colouring of H33 reproves d = 20, also for complex realizations.
* **Corollary 3.45.** Probability-one independent sets and Kempe components give such relations. The maximal colouring
  rank is N for ϑ < 3 and at most (N − 7)/2 for GHZ graphs.
* **Proposition 3.46.** N − d ≥ min(ρ_A + 1, |I_A|) + c_BC, where ρ_A counts rigid events and c_BC counts B–C
  components. Tight at H33.
* **Lemma 3.47.** dim(S_k ∩ S_l) ≤ 1 + (|I_k| + |I_l| − 18)/2; the triple intersection is span ψ for N ≤ 53.
* **Proposition 3.48.** α(H) ≤ N − d + k₁, where k₁ counts eigenvalues of A_A + A_B + A_C that are ≤ 1. In dimension 19
  this gives α(H) ≤ 13 using the original trace estimate.
* **[Theorem 3.48a and Corollary 3.48b](exclusions/94-dimension-spectral.md).** For three pairwise complementary
  nine-planes in dimension 18, the k largest negative deviations of the sum of the projections from 3/2
  are bounded in magnitude sum by the 3k largest positive ones, and conversely. In dimension 19 the frame
  spectrum off the state lies in **[3/4, 41/20)** with at most one eigenvalue ≤ 1 and **45/112 ≤ tr E² ≤ 3/4**.
* **[Proposition 3.48c](exclusions/94-dimension-spectral.md#4-a-dimension-free-independent-set-bound).**
  In (10,10,10), **α(H) ≤ 11 in every dimension**. An independent set of size 11 leaves total deficit
  at most one outside it and meets each context in two through seven events.
* **[Proposition 3.48d](exclusions/98-frame-cuts.md).** The weighted edge energies and products of
  endpoint probabilities constrain the unweighted sum Q of squared overlaps over directed edges.
  In dimension 19 the same moments must satisfy **2229/112 ≤ Q ≤ 81/4**. Sector inequalities
  and a compressed spectral test give further joint constraints.
* **[Theorem 3.48e (angle budget)](exclusions/99-angle-budget.md).** In dimension 19 the sum D of
  **(κ²−1/4)² over all 54 reduced principal cosines of ordered pairs is strictly below 3/2**.
  The fifth moments of the three sums of two projections control how much E moves each context out of
  itself. In event coordinates each ordered pair i,j missing a common neighbour on one side contributes
  9p_i p_j/16 to D.
* **[Theorem 3.48f](exclusions/100-angle-sharp.md).** A weighted commutator estimate strengthens this to
  **D < 11/8**, hence one pair has sum below 11/48 over its nine reduced angles. The weak bound is sharp
  for the projection trace constraints alone if intersections are allowed.
* **[Theorem 3.48g and Corollary 3.48h](exclusions/101-angle-all.md).** For (10,10,10) the bounds
  **D < 11/8 and Q ≤ 81/4 hold in every dimension**. Each unit of frame eigenvalue sum beyond the
  largest nineteen eigenvalues lowers the upper bound on Q by 3/2.
* **[Proposition 3.48i](exclusions/102-coupled-angles.md).** The total squared norm C of the six
  products of three distinct context projections plus the squared norm sum L of the three differences
  compressed to the remaining context satisfies **C+L < 1+Q/2 ≤ 89/8**. Their joint lower bounds use
  both common-neighbour counts of each pair. The fifth trace adds a consistency condition.
* **[Theorem 3.48j](exclusions/104-angle-overlap.md).** The angle bound tightens away from Q=20.
  In all dimensions **8D ≤ 4Q−69 and 32D ≤ 64−Q**. In dimension 19 also **8D ≤ 44Q−869**.
* **[Theorem 3.48k](exclusions/105-overlap-range.md).** In all dimensions **Q > 18+1/12**.
  The excess over 18 is a sum of squares for each choice of a pair. A low row together with
  the missing pairs among the remaining nine rows forces a positive gap.
* **[Theorem 3.48l and Propositions 3.48m–n](exclusions/106-spread.md).** The spread of each pair's
  nine principal cosines forces **3−3√3/2 ≤ Q−39/2 ≤ 3/4** in dimension 19. At either endpoint
  the three contexts have seven shared trine planes. In all dimensions
  **256(D+2C) ≤ 11769−340Q** and **80(D+2C) ≤ 1173+20Q**.
* **[Theorem 3.48o and Corollary 3.48p](exclusions/107-pair-gap.md).** In every dimension, each
  (10,10,10) pair satisfies ‖P_X E P_Y‖²_F > 1/1000. This quantitative gap from an exact pair
  improves the global angle bound to **D < 11/8 − 1/50000**.
* **[Theorem 3.48q](exclusions/108-commutator-spread.md).** In every dimension
  **D+C+Q ≤ 243/8**, with a further cubic improvement for Q>20.
  This couples the angle error and the fourth moment of the cross-context products.
* **[Theorem 3.48r](exclusions/110-joint-line.md).** Retaining the contributions of each opposite pair
  improves this to **D+C+Q+(2/5) max(0,Q−20) ≤ 243/8** in every dimension, strictly when Q>20.
* **[Theorem 3.48s](exclusions/111-upper-endpoint.md).** In every dimension **Q < 81/4**.
  The equality geometry would force a two-coordinate identity on every pair of events,
  incompatible with the joint degree and projection moments by an exact integer certificate.
  An [analytic proof](exclusions/111-weighted-proof.md) uses the weight δ+4j/5. The event of
  maximum probability would force three distinct missing partners that cost too much in this weight.
* **[Proposition 3.48t](exclusions/112-signed-paths.md).** The two orders of projection obey
  **C² ≤ (Q−L)(C−2X−R)** and **(C−4X)² ≤ O (C+2X−(213+Y)/16)** in all dimensions.
  Here R and Y measure the compressed commutator and the compression of 4E².
  The support gives lower bounds on both. The new edge and product checks pass on H33.
* **[Theorem 3.48u and Proposition 3.48v](exclusions/113-fifth-line.md).** In all dimensions,
  with T=Q−39/2, **τ(E⁵) ≥ (7/9)(81/4−Q)−15/64 + max(0,45/112−T)**.
  For T>0, **τ(E⁴) ≤ T²/2+9(T−1/2)²/(8T)**, giving 1/8 at Q=20.
* **[Theorem 3.48w and Corollary 3.48x](exclusions/114-rank-trines.md).** For any three projections,
  the space outside common trine planes has dimension at most **2 rank E**. In dimension 19,
  global rank two forces exactly seven trine planes and Q=20. More generally the tail of the
  absolute frame spectrum bounds each pair’s tail of deviations from cosine 1/2.
* **[Theorem 3.48y](exclusions/115-lower-endpoint.md).** In dimension 19 the lower endpoint
  is excluded too, so **3−3√3/2 < Q−39/2 < 3/4**. At the lower endpoint a most probable
  event would have three neighbours with no other shared partner. Interlacing then forces one
  neighbour to violate a weighted Cauchy bound. The polynomial signs are checked exactly.
* **[Theorem 3.48z, Corollary 3.48aa and Proposition 3.48ab](exclusions/117-center.md).**
  On the state complement **Q≥20 implies F≤2I** in all dimensions and **Q≤20 implies F≥I**
  in dimension 19. At Q=20 in dimension 19 either spectral equality forces rank E=2.
  A most probable event has side degrees three or four. Two fours require an eigenvalue of E
  strictly between −3/10 and zero. The note gives fifth-moment bounds on both sides of Q=20.
* **[Spectral measures](exclusions/118-spectral-measures.md).** The `--spectra` tests link each
  ordered degree to both signs of the frame spectrum and the two principal lines at each angle of
  the opposite pair. The sign comparisons hold jointly through order seven, including a correction
  for extra dimensions. The two new measure constructions have exact checks on projection triples.
* **[Theorem 3.48ac](exclusions/119-upper-stability.md).** In every dimension **Q < 20.249999**.
  The distance from 81/4 splits into three nonnegative terms controlling the two extreme cosines,
  the remaining deviations and the third projection. The resulting comparison of event bases
  preserves enough of the weighted-deficit argument to exclude an explicit interval.
* **[Theorems 3.48ad–ae](exclusions/120-signed-angles.md).** In dimension 19 the deviations
  |2κ−1| of each pair are weakly majorized by **each** sign list of 2E in magnitude.
  If k is the smaller sign count, at most **4k dimensions** remain outside common trine planes.
  A single eigenvalue of either sign forces exactly seven planes, including the rank-three case.
  The angle comparison has a correction for higher dimensions.
* **[Theorem 3.48af, Corollary 3.48ag and Proposition 3.48ah](exclusions/121-large-angle.md).**
  In any dimension **some pair has κ² > 4/15**. Consequently either 2E has an eigenvalue
  with 0 < |s| < 1 or the span is 19 and 2E has just two nonzero eigenvalues, ±1.
  A joint inequality charges the deficits of all low events to the small eigenvalues.
  In the second alternative a low event costs at least 1/4, so there are at most three per
  context counting both sides together. Theorem 3.48aq below excludes this second alternative.
* **[Joint projection and incidence tests](exclusions/122-incidence.md).** The `--joint` model keeps
  the two sums of neighbouring event vectors and their projections together with the spectral measures.
  It charges [signed frame entries](exclusions/122-signed-entries.md) to the deficits at both ends of each edge.
  The incidence and sign identities pass the exact H33 and refined H33 controls.
* **[Theorem 3.48ai through Theorem 3.48al](exclusions/123-cosine-gap.md).**
  In any dimension every reduced principal cosine lies in **(1/100000,1249/1250)**.
  In dimension 19 the nine nonzero singular values of the transfer Ξ in Proposition 3.100
  all exceed 1/30. In every dimension the entries with real part above 1/35 on edges
  or below −1/35 on nonedges, in state-positive phases, still contain a perfect matching
  after deletion of any one row and one column.
* **[Theorem 3.48am (simultaneous spectral bounds)](exclusions/124-angle-line.md).**
  In dimension 19, for every pair put h=1/4−∑(κ−1/2)² and x=Q−20.
  Then h≥max(x/5,−6x/5) and the negative eigenvalues of S=2E contribute at most
  1+38h+54x to the sum of seventh powers of magnitudes. The note includes fourth
  and sixth powers and the extension to all dimensions. The five linear tests
  are active in `--spectra` and `--joint`.
* **[Theorems 3.48an–ao (partners on the two sides)](exclusions/125-partners.md).**
  In any two ten-event contexts, the d neighbours of a row see at least d+2 events
  back for d=4,…,7. In (10,10,10) every maximum-probability event lies on a
  four-cycle through all three contexts. A (4,4) maximum shares neighbours on
  both sides with at least three different events of its own context.
* **[Theorem 3.48ap (two nonzero transfers)](exclusions/126-common-transfers.md).**
  At least **47** of the 135 unordered same-context pairs have nonzero
  projected overlaps through both other contexts, so they share neighbours on both sides.
  The bound increases to 57 for Q≤19.95 in dimension 19. Every ten-event context
  contains at least twelve such pairs even when the two other sizes are unrestricted.
* **[Theorem 3.48aq (integer certificate)](exclusions/127-rank-two.md).**
  In any dimension the frame defect E has **rank at least three** and S=2E has
  an eigenvalue with 0 < |s| < 1. In dimension 19 one can require 0 < |s| ≤ 1/√2.
  At Q=20 the reduced frame sum then has spectrum strictly inside (1,2) in
  dimension 19. Higher ranks at Q=20 remain open.
* **[Theorems 3.48ar–as](exclusions/129-missing-projection.md).** Every graph of pairs
  without a common neighbour on one side obeys a matrix inequality for **every** positive
  definite correlation matrix supported on the graph. A missing pair has probability
  sum at most 27/125, strictly less when the third context has ten events. Thus in
  (10,10,10) the events of probability at least .108 within a context share neighbours
  pairwise on both sides. The note also gives an exact trace norm test for completing
  two Gram matrices with prescribed real diagonal of their mixed product.
* **[Theorem 3.48at](exclusions/130-maximum.md).** Every maximum-probability
  event in (10,10,10) shares a neighbour with **all nine** other events of
  its context. This holds on the actual nonzero support, in any dimension.
* **[Theorem 3.48au and Corollaries 3.48av–aw](exclusions/131-four-values.md).**
  In dimension 19 a list of four numbers with the same second and third moments as E
  bounds **every even moment** from above. In all dimensions with T=Q−39/2>0,
  τ(E⁴) ≤ T²/2 + 9(T−1/2)²/(16T), halving the correction in Proposition 3.48v.
  For every pair in dimension 19 the fourth, sixth and negative seventh powers of
  S=2E obey stronger linear inequalities in Q and the pair's angle deviations.
* **[Theorems 3.48ax–ay](exclusions/132-small-spectrum.md).** Mark the q smallest
  eigenvalues of S=2E on the state complement in span 19+q. If k of the remaining
  eighteen are negative, then q≤2k and there are at least 9−2k common trine planes.
  A nonzero eigenvalue of magnitude at most 1/√2 is forced except possibly in
  spans 20 and 21 with **seven common trines**, Q<20 and just two nonzero
  unmarked eigenvalues. The note gives the exact moment curve in this exception.
* **[Theorem 3.48az (stability)](exclusions/133-stability.md).** At least three
  eigenvalues of S have magnitude above 10⁻⁶. Some eigenvalue satisfies
  **10⁻⁶ < |s| < .999** in every dimension, with upper bound 1/√2 inclusive
  in span 19. The two possible exceptions in Theorem 3.48ay require Q<19.998001.
  The proof bounds the loss of the same integer certificate on a perturbed spectrum.
* **[Theorem 3.48ba](exclusions/134-fifth-pair.md).** In every dimension for
  **each pair**, write h=1/4−∑(κ−1/2)² and e=∑(3+s) over the marked eigenvalues
  of S=2E. Then τ(E⁵)−τ(E⁴)/2 + 5(Q−20)/4 + 5h/12 + 8/125 ≥ 9e/4.
  A one-variable polynomial certificate verifies the comparison after elimination
  of the cubic moment. The averaged test enters the full spectral relaxations.
* **[Theorem 3.48bb](exclusions/135-joint-fourth.md).** With Δ=∑(9/4−v²) over
  the marked eigenvalues −v of E, **640 τ(E⁴) + 40 D + 480 Δ ≤ 135 + 464(Q−20)**.
  At Q=20 the projection bound is sharp before imposing the event constraints.
  Each marked 3+s is at most two, with a termwise bound from every pair of
  principal cosines. Both tests apply in arbitrary dimension.
* **[Theorem 3.48bc](exclusions/136-four-all.md).** The three moment inequalities
  of Corollary 3.48aw extend to all dimensions on the top eighteen positions,
  with explicit errors proportional to e. For corrected moments the errors
  become gains of at least **16e** for τ(S⁴) and **295e** for τ(S⁶).
* **[Theorems 3.48bd–be](exclusions/137-missing-factor.md).** For every ordered
  pair A,B of ten-event contexts some event in A shares a B-neighbour with
  **at least six** other A events, even with arbitrary third context. More
  generally when only A has size ten, the graph on A joining pairs with no
  common B-neighbour cannot admit a fractional 4-factor. The proof combines
  reflection and incidence inequalities on the same contact coefficients.
* **[Theorems 3.48bf–bg](exclusions/138-transfer-stars.md).** Opposite two
  ten-event contexts every pair of events in the third has total deficit
  greater than .0018. In (10,10,10) if ‖A(BC−CB)A‖²_F ≤ 3/40 then all
  vanishing ordered transfers between distinct A events have a **common endpoint**.
  In particular all strict neighbourhood inclusions on the two sides in A
  involve a single event. At total commutator cost R≤.00000729 all six
  neighbourhood families are antichains.
* **[Theorem 3.48bh and Proposition 3.48bi](exclusions/139-robust-commutator.md).**
  In any dimension Q−20 ≤ 3(1−W)/8 + 18000 R, with W the average squared Frobenius
  norm of the three compressions of S² and R the total squared commutator cost.
  Four diagnostic points lie strictly inside the convex hull of (Q,W,R,D) of ordinary
  projection triples with the required cyclic trace. Linear tests on those four
  coordinates alone using only this projection geometry cannot separate them.
* **[Theorems 3.48bj–bk and Proposition 3.48bl](exclusions/140-hermitian.md).**
  In dimension 19 two Hermitian cyclic compressions imply Q≥20, with equality
  exactly for simultaneous principal alignment. If all three are Hermitian (R=0),
  the reduced projections split into real blocks of dimension two or four and
  Q≤20+5/2−3·2^(−1/3). This does not imply real event vectors. In arbitrary
  dimension R=0 forces Q≤23−2√2, and Q>20 requires a repeated eigenvalue.
* **[Theorem 3.48bm](exclusions/141-sign-range.md).** For the largest unmarked
  negative magnitude u and positive value v of S, one has
  3v+u+7(u−v)²/12 < 4 and a sharper cubic test near u=v. A single
  interval for u (or for Q in dimension 19) now constrains every degree
  and every projection word through length two. At Q=20 in dimension 19,
  each sign occurs at least twice, so rank E≥4.
* **[Theorems 3.48bn–bo](exclusions/142-marked-cap.md).** In all dimensions
  Q>18+17/200, e<7/4 and Q+60e/49≤81/4. The fifth-moment lower bound
  in Theorem 3.48ba gains the complete marked correction and a positive
  multiple of the marked energy, raising its right side from 9e/4 to at least 21e/5.
* **[Theorem 3.48bp and Example 3.48bq](exclusions/143-global-star.md).**
  All three contexts have the star property of Theorem 3.48bg if R≤1/8,
  if W−16R/3≥−2/7, or if even one reduced cyclic product has real spectrum.
  The diagonal transfer equations alone admit an exact real example with
  two disjoint missing transfers in every context and a support triangle.
* **[Corollary 3.48br](exclusions/141-sign-range.md#a-quantitative-two-sign-consequence-in-dimension-19).**
  In dimension 19, |Q−20|≤10⁻⁷ forces two magnitudes above 1/30000000 on
  **each sign** of S. At Q=20 the second magnitudes differ by a factor of at most 32.
* **Lemma 3.49.** An added edge whose colouring overlaps straddle −1/2 changes neither the maximal dimension nor the
  colouring rank. Perkel plus eight unusable edges shows that d_max + r_v = N can fail.

### 3.9 What remains open, and bounded searches

Before Theorem 1.16 the state of (10,10,10) was as follows (see the [global model, proof checks and numerical
diagnostics](search/degree30/README.md)). In every dimension
[Theorem 3.48bm](exclusions/141-sign-range.md) requires at least one
sign of the frame spectrum to have seventh magnitude moment no larger
than its sixth, on the top eighteen positions. Four previous **relaxed
points** violate both alternatives. Neither alternative was excluded by itself. In dimension 19 the remaining overlap range was
39/2 + 3 − 3√3/2 < Q < 81/4 − 10⁻⁶. The centre Q=20 still allowed
rank four or more for E.

Search logs: [12-search-campaigns](exclusions/12-search-campaigns.md).

* Below 33 events the contexts (10,10,11), (10,10,12) and (10,11,11) are open. The case (10,10,10), and with it
  dimension 19, is closed by Theorem 1.16.
* Extremal side: a 33-event realization in dimension 20 with contexts (11,11,11) (Corollary 1.9; numerically not found
  in 165 real and complex starts of searches that find H33 in 15–20% of starts). Theorem 1.12, Corollaries 1.13–1.14 and
  Proposition 1.15 constrain it, and every remaining linear identity follows from the spectral identity. A closure has to
  use the trine part, the eight singular values 1/2 of each pair. Is every extremal graph a blow-up of H33 (Proposition 1.10)?
* Sub-cases of (10,10,10) that the arguments of this section leave open, so that they rest on Theorem 1.16 alone:
  non-uniform probabilities, among them aligned triples with non-scalar E² and non-aligned triples. Theorem 3.28a
  covers uniform probabilities and the scalar case.
* **Structured families (11 December).** Vertex-transitive graphs are excluded by an exhaustive numerical scan
  (§4.1). Supports with a context-rotating automorphism of order 3 reach ϑ = 2.9160, and block systems with a
  context-exchanging involution reach 2.866 (heuristic searches with positive controls, §3.6).
* **Searches (not proofs).** The best 30-event support found has ϑ = 2.93747 (exact bound 2.9385). The overnight
  campaigns scored more than 10⁶ labelled supports, best ϑ ≈ 2.92, and every reviewed leader is excluded
  individually. The same searches failed to rediscover H33 at its own sizes, so their silence at 30 events was weak
  evidence only. Theorem 1.16 now settles 30 events.
* **Pair level (§3.10).** By Corollary 3.62 every pair involving a 10-event context meets only in ψ and has exactly
  nine principal-angle blocks; the eight-block case (Theorem 3.60) and two-dimensional intersections
  (Proposition 3.61) are excluded. The nine-block regime is not empty in general (the certified (10,11,29) graph), and
  neither perturbation in σ nor near-rigidity closes it. Conjecture 3.58 (no two contexts of 10 events) would leave
  only (10,11,11) below 33 events. Inside the regime, eight common trine planes are excluded in (10,10,x) (Theorem 3.76) and aligned pairs
  near the isoclinic configuration are excluded (Theorem 3.81); rank one with seven planes, the eight-plane case of
  (10,11,11) and the general aligned case remain open.

### 3.10 Two contexts at a time

Proofs: [13-pair-reduction](exclusions/13-pair-reduction.md). Code: `search/pair_reduction.py`,
`search/pair_intersection.py`, `search/pair_examples/`; checks of Lemma 3.63 to Proposition 3.72 in
`search/minimality_work/round3/twoten/split_check.py` and `search/minimality_work/round3/verify-d20/`, of Lemma 3.73
to Proposition 3.83 in `search/minimality_work/round3/twoten/` and `search/minimality_work/round4/` (`rank1/`,
`aligned/`, `dim19/` and the referee folders `verify-twoten/`, `verify-rank1/`, `verify-aligned/`, `verify-dim19/`),
of Proposition 3.84 to Theorem 3.88 in `search/minimality_work/round5/` (`seven/`, `eightplanes/`, `aligned2/` and
the referee folders `verify-seven/`, `verify-eightplanes/`, `verify-aligned2/`), of Proposition 3.89 to
Proposition 3.104 in `search/minimality_work/round6/` (`rank2/`, `seven2/`, `d19/`, `connect8/` and the referee folders
`verify-rank2/`, `verify-seven2/`, `verify-d19/`, `verify-connect8/`), and of Proposition 3.105 to Proposition 3.119 in
`search/minimality_work/round7/` (`seven3/`, `rank56/`, `d19b/`, `eight3/` and the referee folders `verify-seven3/`,
`verify-rank56/`, `verify-d19b/`, `verify-eight3/`).

* **Proposition 3.52 (pair reduction).** For a bipartite graph Γ on two contexts A, B, let H_Γ add one vertex per
  maximal independent set of Γ. A GHZ graph H with H[A ∪ B] = Γ exists iff θ(complement H_Γ) = 3. *Idea:* sending each
  third-context event to a maximal independent set containing its neighbourhood is a homomorphism H → H_Γ, and θ of
  the complement is monotone under homomorphisms. The value is an SDP on |A| + |B| + 1 points with one small block per
  maximal independent set. Excluding a pair size therefore means a strict vector colouring with κ > 1/2 of every
  bipartite Γ in which every maximal independent set has a common "anti-vector".
* **Theorem 3.53 (pair-intersection bound).** For two contexts X, Y and the third context Z,
  Σ_j κ_j(1 − κ_j)(1 − ⟨m_j|Π_Z|m_j⟩) + Σ_j κ_j(1 + κ_j)⟨p_j|Π_Z|p_j⟩ + 2 tr(Π_Z P_cap) = Σ_j κ_j(1 − κ_j) − 2 over the
  principal-angle blocks of (S_X, S_Y). Hence there are ≥ 8 blocks and **dim(S_X ∩ S_Y) ≤ min(|X|, |Y|) − 8**. At
  equality the pair is eight trines with κ = 1/2 and Z contains every m_j and is orthogonal to every p_j and to the cap.
  Per event, 9c + (weight outside ψ ⊕ M) ≤ 1. *Idea:* tr(Z'(X'Y' + Y'X')) = −2 in the two-subspace decomposition.
* **Lemma 3.54 (ten-event counting).** If a 10-event context A and another context W satisfy
  Π_AΠ_WΠ_A = P + (Π_A − P − qq†)/4 with q ⊥ S_W, E g_a ⊥ S_W, and E g_a = 0 ⇒ ⟨q|g_a⟩ = 0, then W has ≥ 12 events,
  with equality only in the AG(2,3) pattern. *Idea:* Theorem 1.8's counting: overlaps 3s_as_w, common-neighbourhood
  mass 1/12, nine classes, 36 pairs covered three at a time.
* **Theorem 3.55 (equality cases).** If |X| ≤ |Y| and dim(S_X ∩ S_Y) = |X| − 8, then |X| = 10 forces ≥ 12 events in
  the third context, and a third context of 10 events forces |X| ≥ 12. *Idea:* the equality normal form gives (H).
* **Corollary 3.56.** A 10-event context A and a context with at most 11 events force S_A ∩ S_C = Cψ for the third
  context C, so d ≥ |C| + 9. **(10,10,12) needs d ≥ 21.** In (10,10,10) and (10,10,11) all pairwise span intersections
  are Cψ; in (10,11,11) the 10-event context meets both others only in ψ and dim(S_B ∩ S_C) ≤ 2 (= 2 if d = 20).
* **Lemma 3.59 (frame of a ten-event context).** For a 10-event context A the vectors y_a = (3s_a, 2Eg_a) are unit
  vectors with Σ y_ay_a† = 9 ⊕ Ω, Ω = 4EΠ_AE of trace 1, and the A-neighbourhood of every other event w satisfies
  Λ_{N(w)}(s_w, g_w) = (3s_w, 2EΠ_Ag_w), Λ_N = Σ_{a∈N} y_ay_a†. *Idea:* Lemma 1.1 and the edge formula.
* **Theorem 3.60 (eight blocks and a sector).** If a 10-event context A and another context meet only in ψ with eight
  principal-angle blocks and an A-sector, the third context has ≥ 12 events, and ≥ 13 if A has ≥ 5 non-rigid events.
  *Idea:* the blocks are trines and Ω has rank one, so the frame lives in C²; Bloch vectors turn each neighbourhood
  equation into an exact pair-sum identity, uncovered pairs are orthogonal for an explicit form, and counting
  uncovered and over-covered pairs gives the bound (with a finite check of bipartite patterns).
* **Proposition 3.61.** If a 10-event context meets another context in dimension 2, it has ≥ 8 rigid events and both
  other contexts have ≥ 12 events. *Idea:* the hypothesis (H) of Lemma 3.54 holds, and its class step.
* **Corollary 3.62 (only the nine-block regime remains).** In (10,10,10), (10,10,11), (10,10,12) and (10,11,11), every
  pair (A, Y) with |A| = 10 has S_A ∩ S_Y = Cψ and exactly nine principal-angle blocks, with no sector on A's side and
  Σ_j(κ_j − 1/2)² = 1/4 − σ_AY ∈ [0, 1/4]. In particular the two 10-event contexts of (10,10,12) meet only in ψ.
* **Lemma 3.63 (vertex splitting).** Replacing g_u by a g_u + b e and adding −b̄ g_u + ā e to u's context (e a new
  direction, ab ≠ 0) gives a realization with one more event and one more dimension, in which u′, u″ are twins and E
  gains the eigenvalue −1/2. Conversely, twins of positive probability can be merged. *Idea:* the two new vectors are
  an orthonormal basis of span(g_u, e).
* **Corollary 3.64 (upward closure).** Splits turn (10,10,10) into (10,10,11), and (10,10,11) into (10,10,12) or
  (10,11,11). So **n_min ≤ 32 iff (10,10,12) or (10,11,11) is realizable**, and n_min ≤ 31 iff (10,10,11) is; excluding
  a partition excludes the smaller ones. (10,10,10) is excluded by Theorem 1.16, so a (10,10,11) realization has no
  twins and is not a split. Minimal realizations are twin-free.
* **Lemma 3.65 (exact pairs).** If Π_ZEΠ_X = 0, every X–Z edge has overlap 3s_xs_z and all neighbourhood masses are
  1/3; if X has at most 11 events of positive probability, some event of Z has exactly three neighbours in X, all
  rigid, so both other contexts have ≥ 12 events. **Below 33 events no pair of contexts is exact.** This re-proves the
  inequality parts of Theorem 1.8, Lemma 3.54 and Theorem 3.55. *Idea:* Σ_z c_z|N_X(z)| = |X|/3 with |N_X(z)| ≥ 3.
* **Corollary 3.66.** The equality case of Theorem 3.53 is an exact pair (E g_x = P_cap g_x/2). Hence two contexts
  with at most 11 events meet in dimension ≤ min(|X|, |Y|) − 9: two 11-event contexts in dimension ≤ 2, in every
  dimension, and the two 10-event contexts of (10,10,12) only in ψ.
* **Proposition 3.67 (blow-up reduction).** An edge blow-up of a dimension-19 realization is a (10,11,11) realization
  in dimension 20, with nine blocks in every pair and the new direction in S_B ∩ S_C. (This was a route to
  d_min = 20, which now follows from Theorem 1.16.)
* **Lemma 3.68 (one-line tail).** Let |A| = 10, |X| ≤ 11, all probabilities positive, E g = ⟨l|g⟩h on S_A,
  Π_AΠ_XΠ_A = P + (Π_A − P − ll†)/4 + ν ll† and Π_X(2h − l) = 0. Then ν = 1, i.e. l ∈ S_A ∩ S_X, which is impossible in
  the open partitions. *Idea:* row and column identities give neighbourhood masses ≤ 1/3, hence small degrees; the
  graph of A-pairs with disjoint X-neighbourhoods is connected, and the phases along it force ν = 1. At ν = 0 this is
  Lemma 3.54 under a rank-one hypothesis; it also gives a new proof of Theorem 3.7.
* **Lemma 3.69, Theorems 3.70–3.71 (dimension 20).** In dimension 20, realizations of (10,10,10) and (10,10,11) have
  exactly nine principal-angle blocks in every pair and no eight common trine planes. In (10,11,11) every pair has
  nine blocks, and eight common trine planes remain possible only in one real sub-case (i-gen) of the
  three-dimensional tail, which is open. *Idea:* eight blocks force eight common trine planes and a three-dimensional
  tail with vanishing triple trace; in every tail but (i-gen), Lemma 3.68 applies.
* **Lemma 3.73 (sectors; block form of Lemma 1.1).** For q in the Y-sector of (X, Y), Eq = Π_Zq − q/2, so
  ‖P_Qg_z‖² ≤ 1 − 9c_z. The Y-sectors of (X, Y) and (Z, Y) together satisfy 4 tr(P_VE²) = dim V − 8Σt_i ≤ |Y| − 9
  with explicit t_i ≤ 1/8. For x ∈ X, 1 − 9c_x ≥ Σ_j(2k_j + 1)²|⟨p_j|g_x⟩|² + (2k_j − 1)²|⟨m_j|g_x⟩|² over the blocks
  of (Y, Z), with equality in dimension 19. *Idea:* Eg_x = (Y′ + Z′ − 1/2)(g_x − s_xψ).
* **Lemma 3.74 (common trine planes).** E vanishes on every common trine plane. For a 10-event context with Ω of rank
  r, U = ker E ∩ A′ has an explicit trine-like geometry, and the number n_t of common trine planes satisfies
  9 − 2r ≤ n_t ≤ 9 − r; eight planes force r = 1, and r = 1 gives n_t ∈ {7, 8}. Triple identity:
  tr(P_LΠ_YΠ_Z) = (1 − r)/8, so for r = 1, Π_Yl ⊥ Π_Zl. *Idea:* Π_Y + Π_Z − 1 and Π_Y − Π_Z anticommute and their
  squares add to 1.
* **Proposition 3.75 (rank-one calculus).** For rank-one Ω on a 10-event context: Π_AΠ_XΠ_A with an explicit defect
  vector κ_X, and edge, row, column, Gram and reality identities. n_t = 8 iff κ = 0 iff l is an eigenvector of
  Π_AΠ_YΠ_A iff 1/2 is a principal cosine of (A′, Y′) of multiplicity ≥ 8 (9 iff ν_Y = 1/4). *Idea:* the computations
  of Lemma 3.68 with the κ-term kept.
* **Theorem 3.76 (eight common trine planes).** In (10,10,10), (10,10,11) and (10,10,12), in any dimension, no 10-event
  context has eight common trine planes, so rank-one Ω forces exactly seven. Among the open partitions eight planes
  occur only in (10,11,11), with a generic tail (d ∈ {20, 21, 22}, real tail components; in dimension 20 exactly the
  sub-case (i-gen)) and disconnected D_Y, D_Z. *Idea:* eight planes give (T1) and (T2) of Lemma 3.68, and a 10-event
  partner gives (T3) by the triple identity; Lemma 3.68's phase step needs only a connected D_X.
* **Theorem 3.77 (sector correlation).** In (10,10,11) the lines q_A = S_C ∩ S_A^⊥ and q_B = S_C ∩ S_B^⊥ are parallel
  (iff S_C meets (S_A + S_B)^⊥) or have an explicit correlation 0 < t ≤ 1/8, and then the eight smallest (κ_j − 1/2)² of
  the (A, B) blocks sum to at most 2t; so q_A is never orthogonal to q_B. Analogues hold for (10,10,12). *Idea:* the
  budget of Lemma 3.73, E = Π_A + Π_B − 1/2 on S_C ⊖ ψ, Ky Fan, and Theorem 3.76 at t = 0.
* **Proposition 3.78 (seven common trine planes; splits).** Normal form of the seven-plane tail: a near-trine plane
  that does not reduce Π_A, explicit vectors, two non-trine blocks, and (T3) of Lemma 3.68 fails for both partners; in
  (10,10,x) the other 10-event context then has Ω of rank two and seven planes, and α² ≤ 1/3. Splits and edge blow-ups
  keep the rank-one data, so the seven-plane case cannot be excluded in the larger partitions without excluding it in
  dimension 19. *Idea:* Lemma 3.74(b) for the defect direction m.
* **Proposition 3.79 (aligned pairs: calculus).** If σ_AY = 0, every event satisfies c_x = Σ_j q_j|x_j|² with
  q_j = κ_j(1 − κ_j)/2, the compressions of Π_Z, Π_Y and Π_YΠ_Z to S_A are explicit (Γ = P − Q), A-neighbourhoods of
  Y- and Z-events satisfy η_z = s_zC_N⁻¹s_N with s_N†C_N⁻¹s_N = 1 (and the analogue for Y), and the overlap matrices
  satisfy compact matrix equations. Splits preserve alignment, so (|Y|, |Z|) ∈ {(10,12), (12,10), (11,11)} suffice.
  *Idea:* σ = 0 makes every block plane reduce all three projectors.
* **Theorem 3.80 (aligned pairs: positivity).** In any realization the 3-path matrix Γ_ab = ⟨g_a|Π_YΠ_Z|g_b⟩ vanishes
  under neighbourhood containment; for an aligned pair 2s_as_b Re Γ_ab ≥ q_min(c_a + c_b) > 0. So the Y- and the
  Z-neighbourhoods of the A-events are ten distinct incomparable sets, every pair of A has a common neighbour, the
  A-neighbourhoods of Z-events (Y-events) form at least ten classes with a Parseval-frame multiplicity bound, and all
  six cross degrees are ≥ 2. *Idea:* ⟨w|Q|w⟩ = 2s_as_b Re Γ_ab for w = s_bg_a − s_ag_b.
* **Theorem 3.81 (aligned pairs near the isoclinic case; computer-assisted).** Neighbourhood masses and probabilities
  are bounded by the extreme κ_j, and uncovered pairs carry bounded mass; so no aligned pair has all κ_j within 0.079
  of 2/3 or all within 0.118 of 1/3 (exact rational check). An isoclinic aligned pair needs |Y| ≥ 45. *Idea:*
  Sherman–Morrison in the neighbourhood equations and a Frobenius-norm bound at uncovered pairs.
* **Proposition 3.82 (connectivity and Hall conditions).** A pair support has at most dim(S_X ∩ S_Y) components of
  positive probability, so with positive probabilities the pair supports of a 10-event context in an open partition
  are connected in every dimension. In (10,10,x), x ≤ 12: a perfect A–B matching, |N_A(c)| + |N_B(c)| ≤ 10 and
  |N_B(a)| + |N_C(a)| ≤ |C|. For two 10-event contexts meeting in ψ with invertible overlap matrix, Hall-tight sets
  split the overlap matrix and carry strictly less probability than their neighbourhoods. *Idea:* Π_{X_i}ψ lies in
  S_X ∩ S_Y for each component; m(S) ≤ m(N(S)); Frobenius–König.
* **Proposition 3.83 (cross degree one).** If N_Y(x) = {y}, then ⟨g_y|g_x⟩ = s_x/s_y, c_x < c_y, c_x ≤ 1/25 and
  c_x(1 + 3c_y) ≤ c_y(1 − c_y). A 10-event context has at most one such event, an 11-event context at most three. In
  dimension 19, if N_B(a) = {b}, the other nine events of A have Σu = 9c_a ≤ 9/25, and C^19 = Cg_a ⊕ U_A ⊕ U_B with
  U_A, U_B the spans of A ∖ a and B ∖ b. *Idea:* the edge formula and Cauchy–Schwarz with Lemma 1.1.
* **Proposition 3.84 (half-cosines, and the pair (B, C) of the seven-plane case).** If |X|, |Y| ≥ 10, S_X ∩ S_Y = Cψ
  and 1/2 is a principal cosine of (X′, Y′) of multiplicity ≥ |X| − 2, then (T2) of Lemma 3.68 holds for (X, Y),
  the graph of the X-pairs without a common Y-neighbour is disconnected, and some X–Y degree is ≥ 4. In the
  seven-plane case of (10,10,x), x ≤ 12, this applies to the other two contexts B and C. The B–C edges and rows
  have explicit formulas (the row formula gives no sign), and in dimension 19 the three subspaces are real. *Idea:*
  Π_BΠ_CΠ_B = P + (Π_B − P − b′b′†)/4 + ν b′b′† with 0 < ν < 1, the phase step of Lemma 3.68, and a count of covered
  pairs for degrees ≤ 3.
* **Corollary 3.85 (seven planes need a degree of at least 4).** If a 10-event context A of (10,10,10), (10,10,11) or
  (10,10,12) has rank-one Ω, then the pair support of the other two contexts B and C has maximum degree at least 4. In
  (10,10,10) this also excludes rank one when f_C(b) ≤ 1/3 and f_B(c) ≤ 1/3 for all b and c.
* **Proposition 3.86 (the eight-plane tail in (10,11,11)).** In the remaining eight-plane case Lemma 1.1 becomes a
  quadratic form in two real tail coordinates, the Gram matrix of the Y-events over common A-neighbours and the
  kernel of the A–Y overlap matrix are explicit, rows and columns satisfy exact identities, and a Y-event with n ≥ 5
  A-neighbours has Φ_y² ≥ ρ_nc_y (ρ_5 = 1, …, ρ_9 = 120) while Σ_yΦ_y² ≤ 1. By Theorem 3.76(c) the case is excluded
  as soon as D_Y or D_Z is shown to be connected. *Idea:* on the tail E = ll† + P_{Y_R} + P_{Z_R} − 3/2, and 2 × 2
  positivity in the frame of Lemma 3.59.
* **Proposition 3.87 (aligned pairs: cross pairs, zero blocks, mixed profile).** In block coordinates every cross pair
  satisfies one linear relation if it is an edge and another one if it is not. Moreover |N_A(z)| + |N_Y(z)| ≤ |Y|,
  |N_A(y)| + |N_Z(y)| ≤ |Z| and |N_Y(a)| + |N_Z(a)| ≤ 13. For a mixed profile (all κ_j ∈ {1/3, 2/3}, m of them 1/3,
  1 ≤ m ≤ 8) two matrices built from the overlaps have rank m + 1, and for m ≥ 7 at most two 4-element sets are
  A-neighbourhoods of Z-events. *Idea:* triangle-freeness and the rank of zero blocks.
* **Theorem 3.88 (aligned pairs with a mixed profile; partly computer-assisted).** Then every A-event has probability
  1/10, Z-events have 3 or 4 and Y-events 2 to 5 A-neighbours, with explicit vectors at the sizes 4, 2 and 5. A mixed
  profile is impossible if |Z| = 10, for (|Y|, |Z|) = (11,11) with m ∈ {1, 2, 7, 8} and for (10,12) with m ∈ {7, 8}.
  *Idea:* a neighbourhood of four events is an equality case of Theorem 3.81(a), which fixes the Gram matrix of these
  Z-events; then count the covered pairs of A and the probability.
* **Proposition 3.89 (half-cosines from ker E, and the deficiency bound).** Each w ∈ ker E ∩ X′ spans with
  (Π_Y − Π_Z)w a plane on which Π_Y and Π_Z project onto unit vectors with overlap −1/2, so 1/2 is a principal cosine
  of (Y′, Z′) of multiplicity at least dim(ker E ∩ X′). For any two contexts, Σ_j|κ_j² − 1/4| ≥ (3/4)(1 − def(X, Y)),
  where def(X, Y) is the probability-weighted Hall deficiency of the graph D_Y of X-pairs without a common
  Y-neighbour. *Idea:* Lemma 3.74(b); test Π_XΠ_YΠ_X against a weighted adjacency matrix of D_Y (Schur test), and
  max-flow min-cut.
* **Proposition 3.90 (small degrees force large Σ_j|κ_j² − 1/4|).** For a 10-event context A of an open partition and
  another context X: if all A–X degrees are at most 3, then Σ_j|κ_j² − 1/4| > 7/12; if every a has
  Σ_{x∈N_X(a)}(|N_A(x)| − 1) ≤ 4, then def(A, X) = 0 and the sum is at least 3/4. *Idea:* small degrees make D_X dense,
  so its deficiency is small (Proposition 3.89); the few remaining configurations are bounded directly.
* **Proposition 3.91 (the row budget of a pair).** The row identity of Proposition 3.84(e) holds for any two contexts;
  summed over a context it gives a symmetric pair defect Δ_XY = 4 tr(Π_XEΠ_YE) − 2 Re tr(Π_XΠ_YE) that bounds the
  neighbourhood masses, the edge mass Σ_{x~y}c_xc_y, and, for |Y| = 10, the excess of the degrees |N_Y(x)| over 3; for two
  10-event contexts with degrees 3 and 4 and few pairs without a common neighbour, Δ_XY > 0. *Idea:* the edge formula,
  the expansion of ψ in a basis of Y, and Cauchy–Schwarz.
* **Proposition 3.92 (ordered 3-paths; partly computer-assisted).** If there is no 3-path x–Y–Z–x′ from x to x′ in
  one context, then c_x + c_x′ < 8/45 (an exact rational certificate for an SDP bound). So in a 10-event context two
  events meet every pair lacking a 3-path in one direction, and at least eight events are pairwise joined in both
  directions; such pairs have incomparable neighbourhoods. *Idea:* ⟨v|Π_YΠ_Z|v′⟩ expressed through Ev and Ev′, and a
  positive definite certificate matrix.
* **Proposition 3.93 (events far apart).** A set S of events of one context at distance at least 3 from x has
  m(S) ≤ 1 − 9c_x (sharpening Corollary 3.4); for sets R, S at distance at least 3 in two contexts, one of 10 events,
  8m(R)m(S) + m(R) + m(S) ≤ 1, which bounds |R| and |S| for two 10-event contexts. An identity for Σc_bc_b′ over pairs
  with common neighbours gives a second proof of the counting step of Theorem 1.2. *Idea:* ⟨g_x|F|P_Sψ⟩ = 0 and
  Cauchy–Schwarz with ‖Eg_x‖² = u_x/4.
* **[Proposition 3.93a (at most five far pairs)](exclusions/21-far-pairs.md).** In a ten-event context A,
  at least 40 of the 45 pairs have a common neighbour in B or C, regardless of the other context sizes.
  For each event, its total support degree plus its number of far partners is at most |B|+|C|−10.
  Five disjoint far pairs require |B|, |C| ≥ 20. The proof uses the E-budget on the events with
  common neighbours. Equality for a perfect matching forces a fractional triangle decomposition
  of the complete graph minus that matching on each side.
* **[Proposition 3.93b (weighted common-neighbour test)](exclusions/22-ten-row-bound.md).** Project ten
  linear combinations of the event vectors onto their respective neighbourhoods. Minimizing over the
  unknown overlaps gives a rational test on the three incidence matrices. One fixed formula rejects
  476 archived labelled supports but misses 26 later examples. Two
  [degree-dependent tests](exclusions/22-ten-row-bound.md#two-degree-dependent-tests)
  each reject all 502 with rational arithmetic. Universal coverage is open.
* **[Theorem 3.93c (three or four neighbours per side, computer-assisted)](exclusions/23-degree-moments.md).**
  In (10,10,10), if all degrees into individual other contexts are three or four then the support has at most
  103 edges. At least four events must have two threes. This excludes the pattern with one three and one four
  at every event, in any dimension. The same edge bound holds for triangle-free tripartite supergraphs in the
  degree range. The integer certificate couples the nine partners of a root by their common-neighbour counts.
* **[Theorem 3.93d (projection extension, computer-assisted)](exclusions/25-projected-pairs.md).**
  In (10,10,10), **some event has at most two or at least five neighbours in one other context**.
  Even a triangle-free supergraph with all sixty side degrees in {3,4} is impossible. Project each
  root onto its shared neighbours and count the same inner products again by the middle event.
  A second integer certificate excludes the entire remaining degree range of Theorem 3.93c.
* **[Theorem 3.93e (including degree five, computer-assisted)](exclusions/25-projected-pairs.md).**
  In (10,10,10), if all side degrees are at least three then some event has degrees (6,3) or (6,4)
  up to order. The proof extends the projected Gram certificate to all side degrees in {3,4,5}.
* **[Theorem 3.93f (total degree ten, computer-assisted)](exclusions/25-projected-pairs.md).**
  In (10,10,10), if all side degrees are at least three then some event has total degree ten.
  Thus there is a (6,4) event or both a (6,3) and a (5,5) event, up to order. This also applies
  to every triangle-free tripartite supergraph of the support meeting the minimum degree condition.
* **[Theorem 3.93g (four available partners)](exclusions/28-six-neighbours.md).**
  Under the same minimum, let x have six neighbours in B and m neighbours D in C.
  For m=4, D and the four remaining B-events form K₄,₄ minus a perfect matching.
  Each missing edge has its own common neighbour in A in the actual support, and 9p(D)<3.23.
  For m=3, 9p(D)<2.59, improved to 2.06 if a row is full or a missing edge lacks such a witness.
* **[Theorem 3.93h (five-row expansion, computer-assisted)](exclusions/29-five-neighbours.md).**
  In a ten-event context, any five rows each seeing at least three events of another context
  jointly see at least six, provided that at least one of the two other contexts has size at most
  eleven. In (10,10,10) with all side degrees at least three, this rules out type (5,5) and
  forces a (6,4) event. The proof uses 81 integer matrices of order eleven.
* **[Theorem 3.93i (local (6,4) obstruction)](exclusions/30-six-four.md).** Suppose x in A
  sees six events in B and four in C. Write U for its four B-nonneighbours and D for its
  four C-neighbours. Some member of D sees at most two in B, or some member of D ∪ U sees
  at most two in A. The final two inequalities use only matrices of order two and three.
* **[Theorem 3.93j (minimum side degree, computer-assisted)](exclusions/30-six-four.md#5-the-minimum-degree-conclusion).**
  In any (10,10,10) realization, **some event has at most two neighbours in one other context**.
  This remains true in every triangle-free tripartite supergraph of the support on the same contexts.
  Theorem 3.93f forces total degree ten under the contrary hypothesis, and Theorems 3.93h–i exclude
  both possible types. A [direct proof](exclusions/31-minimum-side-degree.md) uses a single
  integer certificate after restricting the neighbourhoods available to common neighbours.
  A [smaller proof by reflection](exclusions/31-minimum-side-degree.md#a-smaller-proof-using-reflection)
  reduces the certificate to 791 PSD blocks and needs no quantitative probability floor.
  [Exact positive controls](search/degree30/audit_h33.py) verify the shared identities on H33
  and on a (10,20,21) refinement with every side degree at least three.
* **[Theorem 3.93k (middle Hall inequalities)](exclusions/32-middle-hall.md).**
  In any two positive ten-event contexts every set of four, five or six events on one side
  sees strictly more events than its size on the other. The third context is unrestricted.
  The proof is analytic. It tests a shifted projection of each column against its adjacent
  rows and uses the integrality of their degrees. In particular (6,4) and (5,5) are excluded
  without any hypothesis on the other events.
* **[Theorem 3.93l (two-row expansion)](exclusions/33-two-hall.md).**
  Any two events in a positive ten-event context together see at least three events of
  each other context, even when their sizes are unrestricted. A single positive definite
  integer matrix of order nine suffices for the three-edge pattern. In particular a pair
  of ten-event contexts has no 2 × 8 or 8 × 2 zero rectangle.
* **[Theorem 3.93m (strict total degree bound)](exclusions/34-strict-total.md).**
  In any (10,10,10) realization and in every triangle-free tripartite supergraph of the
  support, **each event has total degree at most nine**. For the (7,3) split, the event
  itself gives a second direction on which to test the middle Hall estimates. The other
  splits are excluded by Theorems 3.93k–l and Proposition 3.116b. Together with 3.93f
  this gives another proof of 3.93j.
* **[Theorem 3.93n (three-row expansion)](exclusions/35-three-hall.md).**
  In any two positive ten-event contexts every set of three or seven events on one
  side sees strictly more events than its size on the other, with arbitrary third context.
  A tight triple would induce a six-cycle. Two integer matrices of order 22 exclude
  any fourth row touching the cycle, and the isolated cycle contradicts a norm bound.
  Together with 3.93k–l, this leaves **only sizes one and nine** for a nonempty proper
  tight Hall set, each requiring an event with just one neighbour.
* **[Theorem 3.93o (degree-two rows)](exclusions/37-forest.md).**
  In any direction between two positive ten-event contexts, the two-element
  neighbourhoods form a simple forest with at most five edges and at most three
  edges per component. If a singleton occurs in that direction, there are at most
  three two-element neighbourhoods and they are pairwise disjoint. The third context
  is unrestricted. Twelve integer matrices exclude the forbidden subgraphs.
* **[Theorem 3.93p (a (7,2) event, computer-assisted)](exclusions/38-seven-leaf.md).**
  In (10,10,10), if x sees seven in B and two in C, its two C-neighbours each
  have at least two actual B-neighbours. Their B-neighbourhoods are two distinct
  pairs in the three remaining columns, or one pair and the full triple. The
  proof gives a separate inequality for any eight rows missing a common column.
* **[Theorem 3.93q (triple containing a leaf)](exclusions/39-leaf-triples.md).**
  In any positive ten-event context, any three rows including one with a single
  neighbour in B see at least five B-events together. In (10,10,10) this excludes
  any B-leaf among the three C-neighbours of an event seeing six in B and three in C.
* **[Theorem 3.93r (both directions together)](exclusions/40-low-mass.md).**
  In each context of a (10,10,10) realization at least three events see at least
  three neighbours in **each** other context. If there is a singleton in that context,
  at least four events do so. The proof bounds the probability carried by the
  small forests, retaining one extra row in the case of four disjoint edges.
* **[Theorem 3.93s (three rows seeing four columns)](exclusions/41-comparable-triples.md).**
  Between two positive ten-event contexts such rows have three pairwise incomparable
  neighbourhoods, each of size two or three. This leaves five patterns opposite a
  (6,3) event. Every four-column neighbourhood contains at most one other neighbourhood,
  and every two-column neighbourhood is contained in at most one three-set.
* **[Theorem 3.93t (degree-two paths)](exclusions/42-degree-two-star.md).**
  In any positive ten-event context, at most two rows of degree two towards B
  can meet the same column of B. The other sizes are unrestricted. Thus the
  forest in Theorem 3.93o is a union of paths, and four patterns remain in 3.93s.
* **[Theorem 3.93u (two edges per component)](exclusions/43-degree-two-path.md).**
  In any positive ten-event context, the three degree-two neighbourhoods {1,2},
  {2,3}, {3,4} cannot occur together. Between two tens, **only isolated edges
  and two-edge paths remain**. Opposite a (6,3) event, the three patterns left in
  Theorem 3.93s all contain an actual induced six-cycle with three different
  actual witnesses for its three missing pairs. [The projected inner products](exclusions/43-degree-two-path.md#5-a-signed-lower-bound-at-every-hole)
  at the holes are strictly positive. Each of the seven other rows also requires
  a witness at one of the four columns.
* **[Theorem 3.93v (a singleton and pairs)](exclusions/44-leaf-pair.md).**
  In any positive ten-event context, if one row sees just one column of B, at most
  one row sees exactly two columns of B. The other context sizes are arbitrary.
  This strengthens Corollary 3.116d by testing which rows can meet the singleton column.
* **[Theorem 3.93w (a singleton excludes all pairs)](exclusions/45-leaf-edge.md).**
  In any positive ten-event context, **a single neighbour on one side forces
  all nine other rows to see at least three on that side**. This supersedes
  Theorem 3.93v. The proof records external contacts on just three columns.
* **[Theorem 3.93x (weighted extra row)](exclusions/46-deficit.md).**
  In each context of a (10,10,10) realization **at least four events see at least
  three neighbours on both sides**. In a context containing a singleton there
  are at least seven. The other low rows there have disjoint neighbourhoods
  of size two on the opposite side. The proof uses the least deficit among
  the extra rows in each group.
* **[Theorem 3.93y (a singleton with five or more neighbours back)](exclusions/47-leaf-nested.md).**
  In any positive ten-event context, if x sees only b in B and b sees at least
  five rows, each other row seeing b has at least four B-neighbours. There
  are at least 32 edges between these two contexts.
* **[Corollary 3.93z (forced matching edges)](exclusions/49-matching-core.md).**
  In any pair in (10,10,10), remove all singleton edges with their endpoints.
  The remaining graph has strict Hall expansion for every nonempty proper subset.
  Exactly the singleton edges occur in every perfect matching.
* **[Theorem 3.93aa (witnesses for a two-edge path)](exclusions/50-path-cover.md).**
  In a positive ten-event context, if two rows see {1,2} and {2,3}, every other
  row shares an actual third-context neighbour with at least one of columns
  1,2,3. There is a strictly positive projected overlap at such a missing
  pair. In particular no other row sees all three columns.
* **[Theorem 3.93ab (a (7,2) event forces a two-edge path)](exclusions/53-nested-seven.md).**
  In (10,10,10) the nested pair and triple in Theorem 3.93p are impossible.
  Only two **actual** pairs with one common column remain. Their two missing
  contacts have distinct actual witnesses in the context of x. This reduction
  uses all fifteen possible counts in the reverse direction.
* **[Theorem 3.93ac (every row witnesses both pairs)](exclusions/55-path-exception.md).**
  In (10,10,10), if d,e in C see {1,2},{2,3} in B, then **no other row
  contains either pair**. For every other w in C there are actual paths
  d–B–A–w and e–B–A–w. This also applies to the path forced by 3.93ab.
* **[Theorem 3.93ad (at most four low rows per direction)](exclusions/56-five-low.md).**
  Between two positive ten-event contexts at least **six** rows see three or
  more columns. To exclude both five-edge forests of 3.93u, retain a row
  of maximum remaining mass and all the column projections. The third context
  may have arbitrary size.
* **[Theorem 3.93ae (at most one two-edge path)](exclusions/57-two-paths.md).**
  In any direction between positive ten-event contexts at most one column
  can meet two degree-two rows. Consequently in (10,10,10) at most one
  event in C has degrees (7,2) into A,B in that order.
* **[Theorem 3.93af (reverse counts at (7,2))](exclusions/59-path-seven.md).**
  In a maximal triangle-free extension, let x in C see seven in A and just
  b,d in B. Each of b,d sees two to five in C, they see at most three
  in common and **four to seven in union**. Integer certificates remove
  28 of 43 profiles of the two neighbourhood sizes and their intersection.
* **[Theorem 3.93ag (four low rows force witnesses)](exclusions/61-four-antichain.md).**
  In a direction between positive ten-event contexts with four degree-two rows,
  no outside row contains one of the four pairs. Each of the four rows has an
  actual path through B then A to each outside row. This uses a positive
  semidefinite test for the occurrence of even one containment.
* **[Theorem 3.93ah (four disjoint pairs)](exclusions/68-path-four.md).**
  Between two positive ten-event contexts, any four rows with degree two
  toward the other context have **pairwise disjoint** neighbourhoods.
  A two-edge path therefore allows at most three such rows in that
  direction. The third context has arbitrary size.
* **[Theorem 3.93ai (global uniqueness of a (7,2) event)](exclusions/71-unique-seven.md).**
  In any (10,10,10) extension **at most one event among all thirty** has
  degrees seven and two in either order. If x in C sees seven in A and two
  in B, then t_x=9p_x<1/2 and no other event of C or B has side degree
  seven. In a maximal extension the only possible singleton then goes
  from an A-neighbour of x to a B-nonneighbour of x.
* **[Theorem 3.93aj (at most three low rows in either direction)](exclusions/72-disjoint-four.md).**
  In any two positive ten-event contexts at most three rows on either
  side have degree at most two. Together with Theorem 3.22e this
  gives **at least 28 edges** between the two contexts, with equality
  forcing degree sequence (2³,3⁶,4) on at least one side.
  The third context has arbitrary size.
* **[Theorem 3.93ak (a (7,2) event excludes all singletons)](exclusions/74-seven-singleton.md).** In any triangle-free extension containing a (7,2) event, every other event has both side degrees in 2..6. Four integer certificates eliminate the remaining possible singleton of Theorem 3.93ai, also without global maximality.
* **[Theorem 3.93al (matching opposite contacts)](exclusions/76-opposite-contacts.md).**
  In a maximal extension, twelve of the fifteen reverse profiles at a (7,2) event remain.
  Its two neighbours on the small side cannot both have reverse degree five, and
  if they share only that event neither has reverse degree five.
* **[Theorem 3.93am (a path beside an isolated pair)](exclusions/82-path-isolated.md).**
  When three rows see {1,2}, {2,3} and {4,5}, none of the seven others
  sees a whole pair. Each has an actual ordered path from each of the three rows.
* **[Theorem 3.93an (coupled triples)](exclusions/83-opposite-triples.md).**
  In each context of a (10,10,10) realization at least five events have
  at least three neighbours on both sides. Coupled variance tests exclude
  six distinct low events split three and three.
* **[Theorem 3.93ao (a path against an opposite triple)](exclusions/90-path-pair-against-triple.md).** If three rows have pairs {1,2}, {2,3}, {4,5} on one side, every two-edge path on the other side uses at least one of these rows. Two triples of this form in opposite directions share at least two rows, forcing at least two (2,2) events.
* [Joint constraints with low events allowed](exclusions/97-global-moments.md) match the degree and
  probability information of 95 one-context patterns to the pair moments. A second projection strengthens
  the Gram tests and passes exact controls on H33 and its refinement. The full exclusion remains open.
* The [path constraints](exclusions/109-walks.md) couple integer neighbour counts, squared overlaps,
  and cancellation between repeated paths. Run `search/degree30/run_whole.py --walks` to assemble
  the enlarged relaxation. These necessary conditions do not establish nonexistence.
* The [full averaged model](exclusions/103-whole.md) allows every surviving ordered degree.
  It can additionally retain the two neighbours of each degree-two event and apply the angle
  constraints in every dimension or just in dimension 19. Numerical shifts alone are inconclusive.
* **Theorem 3.94 (no small probabilities in a 10-event context).** In a 10-event context whose other two contexts have
  at most 11 events, every probability exceeds 1/1050, and 1/326 if both have 10 events; this covers (10,10,10),
  (10,10,11) and (10,11,11), not (10,10,12). *Idea:* compress Π_B and Π_C to the span of the other nine events of A,
  combine an integrality inequality for the traces of their squares with trace identities and the edge formula; the
  resulting scalar inequality is monotone in c and fails at the two thresholds.
* **[Theorem 3.94a (weighted nine-event bound)](exclusions/19-small-probabilities.md).** For a ten-event context
  with N events outside it, every probability exceeds 1/132, 1/200, 1/400 or 1/1050 for N = 20, 21, 22 or 23
  respectively. Even with the third context unrestricted the bound is 1/800 for a partner of size 10 and
  1/3000 for size 11. The proof uses a weighted norm on the other nine events to control the degrees of
  their neighbours, together with a sharper trace estimate. In (10,10,10) the ratio of any two probabilities
  exceeds 3/44. This excludes the entire range c_a ≤ 0.045c_b in Proposition 3.116(f).
* **Proposition 3.95 (rank two with seven common trine planes).** If a 10-event context A has r = 2 and seven common
  trine planes, its tail is a plane L with tr(P_LΠ_YΠ_Z) = −1/8, and P_LE²P_L = P_L/4 + T_L + T_L† > 0 with trace 1/4.
  In (10,10,x) the seven planes are common to all three contexts, and either the other 10-event context B has rank one
  (Proposition 3.78), or ker E meets the tail of the third context and 1/2 has multiplicity at least 8 in (A′, B′), or
  B also has rank two and seven planes. *Idea:* the planes and ψ reduce the three projectors.
* **Proposition 3.96 (two principal cosines different from 1/2).** If seven of the nine principal cosines of a pair are
  1/2, the remaining 2 × 2 block determines the D_X-edges: the classes of equal coordinates form a graph without
  4-cycles, and no class is adjacent to all others. In (10,10,x) with rank two, the other two contexts have seven
  half-cosines, and the number of non-trine planes is controlled by σ_BC; if all their degrees are at most 3, then
  σ_BC < 0.1387. *Idea:* the eigenvalue 3/4 would give a cosine 1; Theorem 3.53(a) for (B, C).
* **Proposition 3.97 (the rank-one seven-plane case: shape and the graph of (B, C)).** In the case of
  Proposition 3.78, E, the column defects of Proposition 3.91 and the three pair defects have explicit formulas, and in
  (10,10,10) a Gram determinant vanishes iff d = 19. The graph of B-pairs without a common C-neighbour lies in a
  disconnected graph whose components are complete bipartite graphs and cliques; so at least 37 of the 45 pairs of B
  have a common C-neighbour if ν_BC ≤ 1/2, and if every C-event has at most three B-neighbours, then ν_BC > 0.777,
  0.658, 7/12 for x = 10, 11, 12. *Idea:* the one-line form of Proposition 3.84(b) and a cost count of
  components.
* **Lemma 3.98 (three tails; computer-assisted).** For two planes A_R, B_R and a subspace C_R with
  Re tr(P_AP_BP_C) = −1/8, the three numbers ϑ = Σ|κ² − 1/4| of the pairs are not all ≥ 0.54, ϑ(A_R, B_R) ≥ 3/4
  forces the other two to be ≤ 0.58, and their sum is at most 1.86. *Idea:* a Lagrangian dual bound, certified by branch and bound
  (5·10⁵ to 10⁷ boxes) and re-proved by the referee in interval arithmetic.
* **Theorem 3.99 (seven common trine planes need a degree of at least 4; computer-assisted).** In (10,10,x) with seven
  pairwise orthogonal common trine planes, some event has at least four neighbours in another context, also when Ω
  has rank two; a pair with very small degrees forces such an event in the other pairs (for x = 10; in part for
  x = 11, 12), and the deficiencies of the three pairs sum to at least 0.52. *Idea:* the tail numbers ϑ equal the sums
  Σ|κ_j² − 1/4| of the pairs; Proposition 3.90 and Lemma 3.98.
* **Proposition 3.100 (dimension 19).** In dimension 19 every probability exceeds 1/326 (now 1/132 by Theorem 3.94a). For each ordering (X, Y; Z) the 10 × 10 matrix
  Y_XY − Y_XZY_ZY has rank 9, kernel spanned by (s_y), and all 9 × 9 minors non-zero; so a zero block, in particular a
  pair of sets at distance at least 3, has |T| + |S| ≤ 9. Also σ_BC ≥ 1/4 − tr(E²)/2 on ψ^⊥, with equality only if E
  commutes with A′. *Idea:* S_X + S_Z = C^19; the spectral moments of E.
* **Proposition 3.101 (eight planes in (10,11,11): events and pairs).** In the eight-plane case: |φ_x|² ≤ u_x, degree-1
  and degree-2 events have c ≤ 1/33 and 1/12, at least four X-events have c > 1/12; a pair inequality for two
  A-neighbours of one X-event that needs no reality; uncovered pairs, negative edges, the column budget and
  χ_X² ≤ 4ν_{X^c}(1 − ν_Y − ν_Z)/(1 − ν_X), with equality for both contexts iff d = 20. *Idea:* the edge formula,
  (T2) and the tail of Proposition 3.86.
* **Proposition 3.102 (eight planes: the graphs D_Y, D_Z).** Neighbours in D_X have equal (3s, λ); for ν_X ≤ 1/2 the
  graph D_X has at most five edges, forming one star (none for 1/7 < ν_X < 1/3), so connectivity cannot close this
  case for at least one of Y, Z, and many pairs of A must be covered by X-events of degree ≥ 4; a rigid A-event has
  exactly four neighbours in each 11-event context. *Idea:* a 2 × 2 frame Σ_ay_ay_a† = diag(9, 1) and a Gram criterion.
* **Theorem 3.103 (eight planes: ω_X > 1/50).** In the eight-plane case ν_X + χ_X² = 4‖Π_XEl‖² > 1/50 for both
  11-event contexts, so max(ν_Y, ν_Z) > 1/250. *Idea:* otherwise every X-event has c < 1/11, by the pair inequality at
  a Radon point of four neighbours, and a planar argument for three.
* **Proposition 3.104 (eight planes: two conditional bounds).** If the remaining common-neighbour terms are
  non-negative and ν_X < 1/4, then 2ν_X + χ_X² ≥ 1/4; if all quantities are real, overlaps positive and ν_X ≤ 5/12, an
  X-event with three A-neighbours has c ≤ 1/12. These hypotheses fail in some genuine realizations of other
  partitions. *Idea:* as in Theorem 3.103, without error terms.
* **Proposition 3.105 (a compressed duality bound, and a zero-block identity).** For contexts X ≠ Y,
  tr|Θ_XY| ≥ (3/4)s^TVs/‖P_sVP_s‖ for every real symmetric V supported on the edges of D_Y (s = s_X, P_s = I − ss^T),
  which gives a ratio bound by the masses of the sets Cov_Y(a) of events sharing a Y-neighbour with a; it is an equality
  with value 9/4 for H33, where Proposition 3.89(b) gives only 3/4. Every event z of the third context satisfies
  4m(N_X(z))m(N_Y(z)) + m(N_Y(z)) ≤ 1 + 4y†Θ_YXy for an explicit unit vector y. *Idea:* Θ_XYs = 0 and trace duality;
  M = 2Y_XY − 2s_Xs_Y^T has M†M = I − s_Ys_Y^T + 4Θ_YX and equals −2s_Xs_Y^T on the zero block N_X(z) × N_Y(z).
* **Lemma 3.106 (a block trace-norm bound).** For Hermitian H and T = [[0, K], [K†, H]],
  tr|T| ≤ tr|H| + 2‖KP_s‖₁ + 2 tr(KP_b|H|⁻¹P_bK†) for every split of the spectrum of H into a part P_s and a part P_b on
  which H is invertible; so K changes the trace norm to first order only along eigenvectors of H with small
  eigenvalues. *Idea:* write the P_b-part as a difference of two positive semidefinite Gram forms.
* **Lemma 3.107 (the number of common trine planes).** n_t is the largest number of pairwise orthogonal common trine
  planes, so the two 10-event contexts of (10,10,x) have the same n_t, and 9 − 2r ≤ n_t ≤ 9 − r for the rank r of E on
  each of them; n_t = 6 needs r ∈ {2, 3} and n_t = 5 needs r ∈ {2, 3, 4}. *Idea:* the definition is symmetric in the three
  contexts (Lemma 3.74(c)).
* **Proposition 3.108 (seven common trine planes: covering).** In (10,10,x) with seven common trine planes, a pair
  (X, Y) with |X| = 10 has ϑ_XY > (3/4)(8/9 − γ)/(1/9 + γ) if the largest mass γ of a set Cov_Y(a) is below 8/9; some
  event shares Y-neighbours with at least three others; at most one pair is thinly covered (all |Cov_Y(a)| ≤ 3, which
  forces ϑ_XY > 15/16); and a pair with ϑ_XY < 0.54, which exists by Lemma 3.98(a), has γ > 0.4702, so some event shares
  Y-neighbours with at least five others. *Idea:* Proposition 3.105(b), whose ratio is controlled by the covering
  sets, and Lemma 3.98(b), (c).
* **Proposition 3.109 (seven common trine planes: a Gram identity for each pair).** For a 10-event context X with seven
  common trine planes and any other context Y, the points ρ̂_a = (1, P_{X_R}g_a/s_a) ∈ C³ satisfy
  ρ̂_a†(Σ_{y∈N_Y(a)∩N_Y(b)}φ̂_yφ̂_y† − H′)ρ̂_b = δ_ab/(4c_a) with φ̂_y = (3s_y, 2P_{X_R}Eg_y) and
  H′ = (3/4) ⊕ (Θ_XY on X_R); so ρ̂_a and ρ̂_b are H′-orthogonal on D-edges and orthogonal for the form of their common
  neighbourhood otherwise.
  *Idea:* the edge formula ⟨g_a|g_y⟩ = 3s_as_y + 2⟨Eg_a|g_y⟩, with E = 0 on the trine planes.
* **Proposition 3.110 (exact-trine pairs).** If two 10-event contexts X, Y meet only in ψ and all nine principal cosines
  are 1/2 (the case ϑ_XY = 0), then 2Y_XY − s_Xs_Y^T is unitary, every two events of one context have a common
  neighbour in the other and some two have at least two, no event with three or more neighbours is the only common
  neighbour of each pair of them, and every event z of the third context has
  4m(N_X(z))m(N_Y(z)) + max(m(N_X(z)), m(N_Y(z))) ≤ 1. *Idea:* Θ_XY = Θ_YX = 0; a single common neighbour would need
  c_y = 1/3.
* **Lemma 3.111 (three tails with an inequality constraint; computer-assisted).** For two-dimensional A_R, B_R and an
  operator 0 ≤ Q ≤ 1 with Re tr(P_{A_R}P_{B_R}Q) ≤ −1/8, the numbers ϑ(A_R, B_R), ϑ(A_R, Q), ϑ(B_R, Q) are not all at
  least 0.535; this extends Lemma 3.98(a) from projectors to contractions. *Idea:* the interval-arithmetic
  branch-and-bound of Lemma 3.98 with the constraint relaxed to an inequality (3.5·10⁷ boxes for the hardest type),
  re-run by the referee.
* **Proposition 3.112 (rank two with five or six common trine planes: the tail).** For r = 2 and n_t = 7 − m ∈ {5, 6}
  the tail is explicit: Θ_AB, Θ_AC, Θ_BC are given by a map Γ: L → C^m and a contraction J with Γ†Γ + J†J = 1, the
  **tilt** ε = tr Γ†Γ is the quantity of Proposition 3.96(e), and tr(P_LP_{B_1}P_{C_1}) = −1/8 − (3/8)ε; so if
  |B| = 10 the triple (L, B_1, Π_C) satisfies Lemma 3.111, and the three tail numbers exceed its three numbers by at most
  (√3/2)√(mε) + (3/4)ε. A dual upper bound for tr|Θ_AC| + tr|Θ_BC| is also given. *Idea:* the vectors (Π_B − Π_C)u_k
  for the kernel vectors u_k outside the trine planes; the loss is the triangle inequality with pinching (Lemma 3.106
  sharpens it when |H_C| is bounded below).
* **Theorem 3.113 (rank two with five or six common trine planes and small tilt; computer-assisted).** In (10,10,x)
  with r = 2 and n_t = 7 − m ∈ {5, 6} on a 10-event context, if (√3/2)√(mε) + (3/4)ε ≤ 29/600, in particular if
  ε ≤ 1/360 (n_t = 6) or ε ≤ 1/680 (n_t = 5), some event has at least four neighbours in another context; so if all
  degrees are at most 3, then 0.0028457 < ε < 0.18484 (n_t = 6) or
  0.0014863 < ε < 0.18484 (n_t = 5). *Idea:* degrees at most 3 give tail numbers > 7/12 (Proposition 3.90(a)), and
  7/12 − 29/600 = 0.535 is the threshold of Lemma 3.111; the upper bound is the proof of Proposition 3.96(g).
* **Proposition 3.114 (dimension 19: a Ky Fan bound for every event).** In dimension 19, let β_r be the sum of the r
  smallest numbers (k_j − 1/2)² over the principal cosines k_j of two contexts Y, Z. Every event x of the third context X
  gives β_8 ≤ 2c_x/(1 − c_x), every T ⊆ X gives a bound on β_{9−|T|}, and β_9 ≤ 1/4. *Idea:* E = S + 1/2 on X′ in the
  two-subspace blocks of (Y′, Z′), and Ky Fan's minimum principle on X′ ∩ w_x^⊥ (Proposition 3.83(e)).
* **Proposition 3.115 (two events of a 10-event context).** For a ∈ A, Eg_x = −(s_as_x/(1 − c_a))Eg_a + Ev_x (x ≠ a)
  with Σ_x‖Ev_x‖² = 2c_a/(1 − c_a); the events x with Re T_ax ≤ 0 (T_ax the 3-path sum of Proposition 3.72) have total
  probability at most (1 − c_a)u_a/8 < 1/8. In fact there are none if A has at most seven rigid events,
  by [Proposition 3.72(a) and the probability sum](exclusions/19-small-probabilities.md#6-a-separate-sharpening-of-the-3-path-condition). *Idea:* Proposition 3.83(e)
  and Cauchy–Schwarz.
* **Proposition 3.116 (dimension 19: an event with a single neighbour in a context).** If N_B(a) = {b} in dimension 19,
  then β_8(B, C) ≤ 2c_a/(1 − c_a) ≤ 1/12, every other event of A has c ≥ 16/225, a is joined by 3-paths with Re T_ax > 0
  to all nine other events of A by the preceding sharpening, an exact identity relates c_b − c_a to m(N_A(b) ∖ a), and
  |N_A(b)| = 2, 3, 5 and ≥ 6 need c_a/c_b > 0.2353, 0.0582, 0.0450 and 0.1137 respectively (and |N_A(b)| = 2 needs
  c_b < 0.0978). *Idea:* Propositions 3.114 and 3.115 for x = a, and the column identity from the proof of
  Proposition 3.91(b).
* **[Propositions 3.116a–b (single neighbours)](exclusions/20-single-neighbour.md).** For |A| = 10 and
  N_B(a) = {b} in any dimension, 2 ≤ |N_A(b)| ≤ 6 and c_a ≤ 14/351. Reverse degrees two and six require
  c_a/c_b > 1/4 and > 1/3 respectively. In (10,10,10) the ratio exceeds 7/100 in all cases and 1/14
  unless the reverse degree is four. **Two successive single-neighbour steps a → b → z are impossible.**
  Bessel would give c_a ≤ 1/121 and then c_b < 1/40. Retaining the term at b in the proof of
  Theorem 3.94a rules out that entire range.
* **[Proposition 3.116c (neighbour of a leaf, computer-assisted)](exclusions/36-leaf.md).**
  In (10,10,10), if x in C sees just b in B, then b sees two to five in C, at least
  two in A and **at most eight in total**. This holds in every triangle-free extension
  preserving the leaf. The five integer certificates compare pairs of C-events grouped
  by common neighbours with the same sums grouped by their intermediate event.
* **[Corollary 3.116d (singletons and degree two)](exclusions/36-leaf.md#a-leaf-and-three-degree-two-rows).**
  In any direction in (10,10,10), a singleton neighbourhood allows at most two
  two-element neighbourhoods on its side. Consequently at least seven rows see
  at least three columns in that direction.
* **[Proposition 3.116e (five neighbours back)](exclusions/48-reverse-five.md).**
  In (10,10,10), suppose x in C sees only b in B and b sees five in C.
  The four other rows seeing b have B-degree 4–5 and A-degree 2–4.
  The five rows missing b have B-degree 3–4 and A-degree 2–5.
* **[Theorem 3.116f (at most four neighbours back)](exclusions/51-reverse-limit.md).**
  In (10,10,10), if x in C sees only b in B, then **b sees two, three or four in C**.
  This holds in every triangle-free extension preserving that singleton. Eleven
  integer certificates exclude five by projecting the same groups of rows
  through both other contexts and testing all partners of a row simultaneously.
* **[Proposition 3.116g (opposite a singleton)](exclusions/52-leaf-four.md).**
  In any maximal triangle-free extension in (10,10,10), if x in C sees
  only b in B, then **x sees at least five in A** and b sees at most five
  in A. The proof retains the second row seeing b in the excluded case.
* **[Proposition 3.116h (a singleton excludes a (4,4) column)](exclusions/54-four-four.md).**
  In (10,10,10), if x in C sees only b in B and b sees four in C, then b
  sees at most three in A. This holds in every extension preserving the singleton.
* **[Proposition 3.116i (the second row at reverse degree two)](exclusions/58-leaf-gap.md).**
  In a maximal triangle-free extension in (10,10,10), suppose x in C sees
  only b in B and b sees just x,u in C. If x sees h in A, then u sees
  **two to min(4,h−2)** in A, three to five in B and at most eight in total.
* **[Proposition 3.116j (the second row is high on both sides)](exclusions/60-leaf-low.md).**
  In Proposition 3.116i, u has at least **three** neighbours in A as well.
  Thus if h=5 then u has exactly three in A. The proof separates ten cases
  by counting the additional contacts at two proposed A-neighbours of u.
* **[Proposition 3.116k (two disjoint triples)](exclusions/62-reverse-partition.md).** If x in C sees only b in B and b sees four in C and two in A, the two A-neighbours of b partition the remaining six C-rows into triples by actual contacts. Each missing contact across this partition has an actual common neighbour in B.
* **[Theorem 3.116l (reverse degree four forces three actual contacts)](exclusions/63-four-balanced.md).**
  In (10,10,10), if x in C sees only b in B and b sees four events of C,
  then b sees **exactly three events of A**, all by actual contacts.
  Reflected Bessel inequalities, a difference of projections and the two
  individual A-columns exclude the balanced partition in 3.116k.
* **[Theorem 3.116m (a singleton with two neighbours across)](exclusions/64-two-across.md).**
  In a maximal triangle-free extension, if x sees only b in B and b sees
  just a,c in A, then b sees **exactly three events in C**. These are precisely
  the events with zero actual overlap with both a and c. Each of a,c sees
  at most six in C.
* **[Theorem 3.116n (three plus four)](exclusions/65-seven-partition.md).**
  In the setting of 3.116m, a and c have disjoint C-neighbourhoods of
  sizes three and four. All seven contacts and all witnesses for the missing
  contacts are forced on the actual support.
* **[Proposition 3.116o (five opposite contacts at reverse degree two)](exclusions/66-leaf-path.md).**
  In a maximal triangle-free extension, let x in C see five in A and just b
  in B. If b sees only x,u in C, the degrees of u into A and B are
  **(3,4) or (3,5)**.
* **[Theorem 3.116p (maximum side degree seven)](exclusions/67-no-eight.md).**
  In any (10,10,10) realization **all side degrees are at most seven**,
  even after any triangle-free extension. A singleton points to a column
  with at least three actual contacts in the third context. Its own opposite
  degree in a maximal extension is five, six or seven. The final exclusion
  of the partition in 3.116n uses nine integer certificates.
* **[Theorem 3.116q (the nine other rows at reverse degree four)](exclusions/69-four-rows.md).**
  When b sees four rows of C including the singleton x, each other row
  has three to five neighbours on both sides. All 36 pairs among those
  nine rows have actual common neighbours. Joining x to all seven
  available A-events gives witnesses for all 45 pairs.
* **[Proposition 3.116r (eight rows meet the same four columns)](exclusions/70-four-across.md).**
  In the (3,5) case of 3.116o all eight remaining C-rows meet the four
  B-neighbours of u other than b. No such row meets both A-neighbours
  of x outside the three seen by u.
* **[Proposition 3.116s (three and four at the second row)](exclusions/73-leaf-triad.md).**
  In the setting of 3.116o the second row u must see exactly three
  in A and four in B. Coupling the three A-columns to the six-group
  calculation excludes the (3,5) alternative.
* **[Theorem 3.116t (four reverse neighbours restrict all columns)](exclusions/75-four-columns.md).**
  In the setting of Theorem 3.116q, all A- and B-events see two through six C-rows.
  Only x can have a side degree seven. All nine other C-rows have total degree at most eight.
  The three A-neighbours of b see a total of 8–11 C-rows counted with multiplicity.
* **[Theorem 3.116u (a singleton facing four contacts is unique)](exclusions/77-four-unique.md).**
  In the setting of Theorem 3.116q no other side degree equals one,
  even in the actual support. No two columns of A and B have complementary C-neighbourhoods.
* **[Proposition 3.116v (three common neighbours at a singleton)](exclusions/78-leaf-counts.md).**
  In a maximal extension let x in C see only b in B and let b see just x,u in C.
  If u sees three A-columns then each sees three to six C-rows.
* **[Theorem 3.116w (no opposing singletons)](exclusions/79-opposed.md).**
  In any (10,10,10) realization if x in C sees only b in B then every
  event of B has at least two actual C-neighbours. No maximality is needed.
* **[Theorem 3.116x (reverse four forces degrees three and four)](exclusions/80-four-cap.md).**
  In the setting of Theorem 3.116q the C–B pair has at least 31 edges.
  Apart from the singleton all 19 side degrees of this pair are three or four,
  as are the nine other rows' A-degrees. Every two rows in S share a member of H.
* **[Theorem 3.116y (no chain of singletons)](exclusions/81-chain.md).**
  In any (10,10,10) realization a context with an outgoing singleton
  has no incoming singleton, even on the actual support.
  In a maximal extension two singleton arrows must therefore have a common target context.
* **[Proposition 3.116z (coverage of the two triples)](exclusions/84-leaf-cover.md).**
  In the setting of Proposition 3.116s, at least five of the eight
  remaining C-rows meet the A-triple of u and at least six meet
  its B-neighbours other than b.
* **[Proposition 3.116aa (two remaining incidence patterns)](exclusions/85-leaf-shape.md).**
  In Proposition 3.116z the two columns seen by x but missed by u
  in A meet the B-triple of u in disjoint sets of sizes one and two
  or intersecting sets of size two. Every member of that triple sees
  exactly three or four C-rows.
* **[Theorem 3.116ab (reverse four is impossible)](exclusions/86-four-shape.md).**
  In any (10,10,10) realization a singleton has **two or three reverse contacts**,
  even in any extension preserving it. With four, a pair among the three
  other rows would share a unique H-column and no D-column. Both possible
  remaining contact counts at that column are excluded.
* **[Theorem 3.116ac (one outgoing singleton direction per context)](exclusions/87-double-singleton.md).**
  Even on the actual support there is no event of side degrees (1,1).
  In particular all singleton arrows, if more than one, have distinct sources
  and a common target context by Theorem 3.116y.
* **[Theorem 3.116ad (at most one singleton globally)](exclusions/88-converging.md).** At most one of the sixty side degrees can equal one, on actual supports or in any triangle-free extension. If it occurs, every other event has both degrees in 2–6. The proof excludes two singletons pointing into the same context by 35 integer certificates.
* **[Theorem 3.116ae (reverse three versus five)](exclusions/89-three-five.md).** If x sees only b and b sees three events back, b has three or four neighbours in the third context. In a maximal triangle-free extension a singleton with five neighbours on the other side therefore has reverse degree two.
* **[Theorem 3.116af (when b has degrees three and four)](exclusions/91-three-six.md).** If x in C sees just b in B, and b sees three in C and four in A, then every A- and B-column sees at most five in C. Every other row of C sees three to five on each side. The two other C-neighbours of b have just five possible combinations of A-degrees and intersection size.
* **[Theorem 3.116ag (all nine nonleaf rows)](exclusions/92-leaf-caps.md).** If x in C sees just b in B, every other row of C has both side degrees in 3–5. Every column of B sees at most five in C. If b has reverse degree three, any A-column seeing six in C has B-degree two. These bounds hold on actual supports and all extensions retaining the singleton.
* **[Theorem 3.116ah (unique low singleton)](exclusions/93-sole-leaf.md).** If x in C sees just b in B, any A-event seeing six in C sees exactly two in B. If x is the only low event in a maximal extension, it sees six or seven in A, and every A- or B-column sees three or four in C, except possible fives among the seven A-neighbours in the latter case.
* **Proposition 3.117 (eight planes in (10,11,11): the signed overlap matrix).** In the eight-plane case,
  𝒮 = Y_AX − 2(⟨g_a|Π_{X^c}|g_x⟩) is the matrix (3s_as_x + λ̄_aφ_x) of the edge formula with the sign changed off the
  edges, 𝒮𝒮† = I − (1 − ω_X)λ̄λ^T, and the sums of products of these entries over N_X(a) ∖ N_X(a′), over common and over
  non-neighbours are explicit 2 × 2 forms in y_a = (3s_a, λ_a); the row expansion Σ_{x∈N_X(a)} complements the column
  expansion in the proof of Proposition 3.86(e), and Σ_x(s_x, φ_x)(s_x, φ_x)† = diag(1, ω_X). *Idea:* both overlap
  matrices are U_A†DU_X for diagonal D in adapted orthonormal bases, and their supports are disjoint.
* **Proposition 3.118 (eight planes: A-neighbourhoods and degrees).** The sets N_X(a), a ∈ A, form an antichain of sets
  with at least two elements; an event with two X-neighbours has c ≤ 1/12, so at most three events of A have a
  neighbourhood of size 2 and Σ_a(|N_Y(a)| + |N_Z(a)|) ≥ 54; X-events with n_x ≥ 4 and U_x ≤ 1 − t have total probability
  at most χ_X²/(4t²); and ν_Y, ν_Z < 0.995. *Idea:* an empty sum in Proposition 3.117(b) forces u_a + u_a′ = 1 and eight
  rigid events, against Theorem 3.1; the row and column identities of Proposition 3.86(d); Theorem 3.103.
* **Proposition 3.119 (eight planes: the overlap matrix of Y and Z, and a matching).** In the eight-plane case Y_YZ is
  invertible, so |∩_{a∈T}N_Y(a)| + |∪_{a∈T}N_Z(a)| ≤ 11 for every non-empty T ⊆ A; there is a bijection π: Y → Z along
  Y–Z edges with N_A(y) ∩ N_A(π(y)) = ∅, so n_y + n_{π(y)} ≤ 10; and Y_YZ + 2(⟨g_y|Π_A|g_z⟩) has rank at most 3.
  *Idea:* Π_Y maps S_Z onto S_Y (the tail block has determinant −τ_Yτ_Z ≠ 0), Frobenius–König, and a non-zero term
  of the Leibniz expansion of det Y_YZ.
* **Proposition 3.57 (computer-assisted, exact certificates).** There are GHZ graphs with contexts (10,11,29),
  (11,11,16) and (11,11,14) (50, 38 and 36 events; realizations of dimension 48, 36 and 34), built on pieces of PG(2,3).
  So 10+11 and 11+11 pairs occur, and no pair-level argument can exclude (10,11,11) or (11,11,11).
* **Census (numerical).** Among pieces of PG(2,3): no (10,10) piece extends (best value 2.99450, a triangle and its sides
  removed; the best (10,10) pattern found from random starts reaches 2.99676, `search/minimality_work/round11/`); one (10,11) piece, five of seven (11,11), four of six (10,12) and all three (11,12) pieces extend; among the
  nine (9,12) pieces only AG(2,3) extends, as Theorem 1.2 requires.
* **Conjecture 3.58.** Any two contexts have at least 21 events together. This would leave only (10,11,11) below 33
  events.
* **Proposition 3.72 (3-path coupling).** For events x ≠ x′ of one context, the sum T_xx′ over the 3-paths x–y–z–x′
  through the other two contexts equals ⟨Eg_x|Eg_x′⟩ + (9/4)s_xs_x′, so |T_xx′ − (9/4)s_xs_x′| ≤ (9/4)√(δ_xδ_x′) with
  δ = 1/9 − c, and c_x + c_x′ ≤ 1/9 if there is no such path. The Gram matrix of the Eg_x is
  I/4 − (3/4)Y + Y³ − (9/4)ss^T (no Y² term); it is positive semidefinite for every realization, so all its information
  lies in the zero pattern of Y and Y³, and among cubic certificates of this kind it gives the best cross-context
  bound, c_a + c_b ≤ 1/9. *Idea:* (F − 1)(F − 2) = E² − 1/4 + (9/4)P.
* Routes that do not close on their own (details in the file): the trace of the third context restricted to S_A + S_B
  (its minimum over compatible third contexts is 10.3 for the example pairs, which need 14–29 events), single-event
  bounds c ≤ D(R), Lemma 1.4 for contractions, the spectral moments of F, partial identities in the sub-case
  (i-gen) of Theorem 3.70, a global identity for three overlap matrices, Parseval frames of the third context when
  (S_A + S_B)^⊥ ⊆ S_C, merging of pairs not joined by 3-paths (minimal realizations are twin-free), a compressed
  identity for Π_ZE + EΠ_Z, and the fact that the per-event slack identities alone do not constrain S_C
  (Fillmore, Schur–Horn).
* Open: rank one on a 10-event context (seven planes in all four partitions, with a degree ≥ 4 between the other two
  contexts in (10,10,x) and a pair with ϑ_XY < 0.54 in which some event shares neighbours with at least five others
  (Proposition 3.108), which bounds from D-edges and tail numbers alone cannot exclude; eight planes in (10,11,11),
  excluded as soon as D_Y or D_Z is shown to be connected, which can work only for a context with ν_X > 1/2
  (Proposition 3.102), or as soon as no 10 + 11 pair carries the eight-plane pair data, which is conjectured from
  numerical searches), rank two with five or six common trine planes (a degree ≥ 4 is proved for tilt ε ≤ 1/680,
  Theorem 3.113, and conjectured for the rest of the window ε < 0.18484; for r ≥ 3 this method needs
  Proposition 3.90(a) with a constant above 0.661), the aligned case outside the boxes of Theorem 3.81 (among the mixed
  profiles, (11,11) with m = 3, …, 6 and (10,12) with m = 1, …, 6), and the sector case q_A ∥ q_B of Theorem 3.77. For
  (10,10,10) all of this is settled by Theorem 1.16.

---

## 4. Other three-context GHZ examples

### 4.1 Tri-Cayley graphs

For a group Γ and subsets S0, S1, S2 ⊂ Γ, let `T(Γ; S0, S1, S2)` be the graph with vertex set `Z3 × Γ`, where
`(a, g) ~ (a+1, g·s)` for every `s ∈ S_a`.

* It is 3-partite, and the classes `a = 0, 1, 2` are the three contexts.
* It is triangle-free iff `e ∉ S0·S1·S2`.
* Γ acts by automorphisms. For abelian Γ the Lovász SDP splits into |Γ| Hermitian 3×3 blocks (`search/ftheta.py`).
* The Perkel graph is `T(Z19; S, 7S, 49S)` with `|S| = 3`.

**Uniform weights.** If each `|S_a| = 3`, the optimal weights are forced to be uniform. A full scan (`search/tricayley333.py`)
shows that **q = 19 is the smallest cyclic group that works**. So the Perkel graph is the smallest 6-regular member of
this family, and smaller examples need larger connection sets.

**Complete scans** (all connection-set sizes, all S up to symmetry, exact SDP):

* Γ = Z_q with q ≤ 12: **nothing** (`search/fsall.log`).
* Γ = Z3², D5, Z2×Z6, D6, A4, Dic3 (all non-cyclic groups of order 9–12): exactly **one** graph up to isomorphism (`search/groups.log`). It appears both over
  Z2×Z6 and over Dic3, and it is H36 below.
* Γ = Z13: two graphs (39 vertices). Γ = Z14: several (42 vertices).

**Vertex-transitive graphs below 36.** If H is vertex-transitive, then `θ(H̄) ≤ χ_f(H) = n/α(H)`. Also `α ≥ n/3` because H is
3-colourable. So `α = n/3`, which forces `3 | n` and `deg ≤ α = n/3` (neighbourhoods are independent). Moreover
`θ(H) = n/θ(H̄) = n/3` forces `λ_min(A) ≤ −k/2` (Hoffman). Combined with Corollary 1.3 (n ≥ 30), the only VT orders below 36
are 30 and 33. An exhaustive scan of **all** triangle-free Cayley graphs on Z30, D15, Z3×D5, Z5×S3 and Z33
(`search/cayley_vt.py`, `search/cayvt.log`; best θ = 2.839) finds nothing. So **H36 is the smallest Cayley-graph
example**. The non-Cayley graphs are covered as well: every vertex-transitive graph is a union of orbital classes of a
transitive group, and `search/vt_enumerate.g` runs over all 5712 transitive groups of degree 30 and all 162 of degree 33
(GAP library). This gives 52,053 labelled triangle-free graphs of degree at most 10 on 30 vertices and 1375 of degree at
most 11 on 33 vertices; `search/vt_theta.py` finds the largest ϑ(H̄) = 2.8451 and 2.8355, on graphs that are not
3-colourable, and 2.8067 and 2.5542 among the 3-colourable ones (`search/vt_theta.log`). So **H36 is the smallest
vertex-transitive example** (numerical).

### 4.2 The 36-vertex graph (previous record)

Let `H36 = T(Z2×Z6; S0, S1, S2)`, where elements of Z2×Z6 are written as pairs (a, z), and

    S0 = S1 = {(0,0), (0,3), (0,4), (1,4)},   S2 = {(0,1), (1,0), (1,1), (1,3)}.

* 36 vertices with contexts of size 12, 12, 12. 144 edges, 8-regular (4 neighbours in each other context).
  Triangle-free, girth 4, diameter 3. Every vertex has a unique vertex at distance 3.
* Adjacency spectrum: `8^1, 2^16, 0^9, −4^10`. Since `λ_min = −4 = −k/2`, Hoffman's bound gives
  `θ(H̄) ≥ 1 − 8/(−4) = 3` **(exact; the certificate is the 0/1 adjacency matrix)**.
* **Quantum realization.** Take the Gram matrix `I + A/4` (PSD of rank 36 − 10 = **26**). It is the only one (Section 4.6). The state ψ is the normalized
  sum of the vectors of any one context. Then every event has probability exactly 1/12, every non-orthogonal pair has
  overlap 1/4, and each context sums to 1.
* **(exact)** It is vertex-critical: by vertex-transitivity one deletion suffices, and a rational dual certificate gives
  `θ(complement(H36 − v)) ≤ 2.959`.
* Quantum–classical ratio 3/2, as for every three-context GHZ graph.

### 4.3 The 37-vertex graph (smallest dimension found: 24)

Let `H37 = T(Z13; {0,1,3,9}, {0,1,4}, {1,2,5,7})` with the vertices `(0,5)` and `(2,11)` removed.

* Contexts of size 12, 13, 12. 129 edges, degrees 6/7/8, triangle-free.
* **(exact)** `θ = 3`, via the rational certificate `search/shr_q13_1_0139_014_1257_cert.json`. This gives weights
  `c_i > 0` and `Y_ij` on edges with `B = Y + diag(c)` PSD, `B_ij = 0` on non-edges, and `sum(B)/tr(B) = 3`.
  The event probabilities are `c_i`.
* **(exact)** It is vertex-critical: every one-vertex deletion has `θ ≤ 2.9857` (`search/minimal37.py`).
* Unlike Perkel and H36, its optimal Gram matrix is **not unique** (Section 4.6). Walking inside the optimal face
  reaches an extreme point of rank **32** (non-edge residual 1e-10). A gradient search gives an approximate rank-**24**
  realization (orthogonality residual 3e-6, context sums 0.99997), which is not certified.

### 4.4 The 39-vertex graph over Z13

`T(Z13; {0,1,3,9}, {0,1,10}, {1,6,8})` has 130 edges and degrees 6/7.

* Certificate **(exact)**: `W = 1/4 A_{01} + 1/3 A_{12} + 1/3 A_{20}`. Every vertex has W-weight exactly 1 into each
  other class, so `W1 = 2·1`.
* `W + I ⪰ 0`, with spectrum of W equal to `2, 0.714^12, 0.244^12, −0.958^12, −1^2`. Hence `θ(H̄) ≥ 1 + 2/1 = 3`.
* All 39 events have probability 1/13. Deleting any edge orbit destroys the paradox.

### 4.5 Local search

* Randomized vertex deletion from all tri-Cayley hits never went below 36 or 37.
* Annealing over edge-maximal tripartite triangle-free graphs on 36 vertices (starting near H37) reached θ = 2.989 at
  best.

### 4.6 Is the realization dimension determined by the graph?

Any realization (vectors g_i, state ψ) gives an optimal point `B_ij = <ψ|g_i><g_i|g_j><g_j|ψ>/3` of the Lovász SDP.
Here rank B = dimension. The graph fixes only the **zero pattern** of B (zeros on non-edges). The edge entries and the
weights are free, subject to B ⪰ 0, tr B = 1, sum B = 3. So the dimension is fixed by the graph only when this optimal
face is a single point. In general the realizations form a face whose points have different ranks. The Cholesky rank
of the solver output is the **maximum** rank on that face, not the minimum.

`search/face2.py` computes the face around the interior-point optimum B₀, i.e. the affine space of `U M Uᵀ` with
`range U = range B₀` satisfying the constraints. It then walks to extreme points (numerical, tolerance 1e-7):

| graph | max rank (solver/Cholesky) | face dimension | lowest rank found |
|---|---|---|---|
| Perkel (57) | 37 | **0**, so the Gram matrix is unique | 37 |
| H36 | 26 | **0**, so it is unique: `I + A/4` | 26 |
| H37 | 35 | 92 | 32 at an extreme point; about 24 approximately |
| H33 | 20 | **0** (Theorem 1.2, step 6), so it is unique | 20 |

So for Perkel the answer to the paper's open question ("we do not know if a lower-dimensional realization exists")
is no among real realizations. **37 is forced**, because the optimal Gram matrix is unique, as expected for an
edge-transitive graph where symmetrization loses nothing. The same holds for H36 with 26. Complex realizations were
not analysed: a complex Gram matrix could add antisymmetric imaginary parts on edges. For H33 the uniqueness proof
(Theorem 1.2) covers complex realizations as well: 20 is forced.

### 4.7 A family: GHZ graphs from affine planes and nets

H33 is the first member of an infinite family (`search/affine_ghz.py`, log `search/affine_ghz.log`).

* **Construction.** Take a net of order q with r parallel classes: q² points and rq lines, r ≤ q + 1, and r = q + 1 is
  the affine plane. The graph H(q, r) has three contexts:
  * A = the points; B and C = two copies of the lines;
  * a point and a line are adjacent iff incident; a B-line and a C-line are adjacent iff they are distinct and parallel.
* **The paradox is the parallel postulate.** A noncontextual assignment would be a point on two distinct parallel
  lines. So H(q, r) is triangle-free.
* **Realization.** Expanding ψ in each context forces the probabilities 1/q² (points) and 1/(rq) (lines), and the
  overlaps 1/√(rq) (incidences) and 1/(q − 1) (parallel pairs).
  * This Gram matrix is PSD, i.e. a GHZ realization, **iff r(q − 2) ≥ 2(q − 1)**.
  * The dimension is r + (q − 1)(2r + q + 1), minus r(q − 1) in the equality case.
* **Members:**

  | (q, r) | n | contexts | dimension |
  |---|---|---|---|
  | (3, 4) | **33** | 9, 12, 12 | **20** (H33) |
  | (4, 3) | 40 | 16, 12, 12 | 27 |
  | (4, 4) | 48 | 16, 16, 16 | 43 |
  | (5, 3) | 55 | 25, 15, 15 | 51 |
  | (4, 5) | 56 | 16, 20, 20 | 50 |
  | (5, 6) | 85 | 25, 30, 30 | 78 |

* **Failures, consistent with §3.** (2, 3) fails, because its points would have probability 1/4 > 1/9 (Lemma 1.1). (3, 3)
  fails too; it has 27 vertices, and Corollary 1.3 excludes 27.
* **Minimality within the family.** Only the two equality cases, (3, 4) and (4, 3), drop in dimension. H33 is the
  smallest member, since q = 3 needs all four classes and q ≥ 4 gives n ≥ 40.

### 4.8 Is there a link with the 3D KS problem?

The two minimum problems have similar numbers. KS sets in ℝ³ need between 25 and 31 rays (25 reported by Li and
Ganesh, arXiv:2611.35799; 31 from Conway–Kochen), and three-context GHZ graphs between 30 and 33 events. The numbers
measure different things, and there is no reduction either way.

* **Dimension separates them.**
  * A GHZ realization needs dimension ≥ 18 and contexts of ≥ 9 events (§1.2).
  * So no ray set in ℂ³ contains a three-context GHZ paradox, and no GHZ graph is realizable in ℂ³.
  * In particular, the Xu–Chen–Gühne reduction of a 3D KS set at a ray (§5.16) always yields all-versus-nothing proofs
    with many contexts of 2–3 rays, never three contexts.
* **"33 = 33" is a coincidence.** Peres's 33 rays in ℝ³ also split 9 + 12 + 12: the rays with entries in {0, ±1}, and
  two families of 12 with √2. But the 9 rays are orthogonal to 0 or 4 rays of one family and 0 or 2 of the other. An
  affine plane would need 4 and 4 for every point.

**The genuine link is with qutrit geometry (complex dimension 3), exact; `qutrit_picture` in `search/affine_ghz.py`.**
* **H33 inside qutrit operator space.** The 9 points of H33 span S₁, which is the operator space M₃(ℂ). The dictionary
  is:
  * **points:** the qutrit phase-point operators A_a/√3, where A_a = I − 2|f_a⟩⟨f_a| and the f_a form the Hesse SIC;
  * **lines:** the S₁-parts of the lines are the 12 MUB projectors P_ℓ/2;
  * **state:** ψ = I/√3, the maximally mixed qutrit state.
* **Orthogonality flips.** In ℂ³ the Hesse configuration has ⟨f_a|m_ℓ⟩ = 0 iff a ∈ ℓ. This is the orthogonality
  pattern of the 21-ray state-independent contextuality set of Bengtsson, Blanchfield and Cabello (arXiv:1109.6514).
  In operator space it becomes tr(A_a P_ℓ) = 1 iff a ∈ ℓ: incidence turns into *non*-orthogonality.
* **From inequality to paradox.** Those 21 rays are not a KS set: the SIC rays lie in no basis, so they can be coloured
  0. Lifting them, plus 11 extra dimensions that make each copy of the lines orthonormal, turns the same incidence
  structure into the smallest known all-versus-nothing paradox with three contexts.
* **Other dimensions.** The same dictionary holds for H(q, q + 1) with the phase space of a q-level system (checked for
  q = 3, 5, 7).
* **Why the 3 of "three contexts" selects the qutrit.**
  * Lemma 1.1's bound c ≤ 1/9 is a three-context bound. It excludes the qubit plane (points of probability 1/4).
  * Theorem 1.2 forces a context of exactly 9 events to be AG(2,3), the qutrit phase space.
  * So among phase-space constructions the qutrit is the smallest one with three contexts.

**Graph-theoretic relations (15 December; `search/ks3d_link.py`, log `search/ks3d_link.log`).** There is still no
reduction between the two minimum problems. But the two classes of graphs are related in three precise ways.

* **Opposite ends of the Lovász sandwich at level 3.** For every graph ω ≤ ϑ̄ ≤ ξ ≤ χ. Here ϑ̄(G) = ϑ(Ḡ), and ξ(G)
  is the smallest dimension in which the vertices can be labelled by rays with adjacent vertices orthogonal.
  * A three-context GHZ graph H (edges = non-orthogonal events) has ω = 2 < ϑ̄ = ξ = χ = 3.
  * The orthogonality graph O of a KS set in dimension 3 has ω = ϑ̄ = ξ = 3 < χ. A proper 3-colouring would give a KS
    colouring, since each colour class meets every basis once. For real rays χ = 4.
  * In the semidefinite program for ϑ̄ the roles are exchanged. For H the dual optimum is classical (the 3-colouring)
    and the primal optimum is not (the paradox). For O the primal optimum is classical (one basis) and the dual optimum
    is not (the rays).
  * In the homomorphism order H → K₃ → O, both arrows are strict and ϑ̄ = 3 on all three graphs.
* **Rays in dimension 3 are the dual certificates of a three-context paradox (exact).** Let (g_v, ψ) realize a GHZ
  graph with b contexts. Let v ↦ P_v assign rank-one projectors on ℂ^m with P_vP_w = 0 on every edge. Then
  ‖Σ_v ⟨g_v|ψ⟩ P_v ⊗ g_v − 1 ⊗ ψ‖² = m − b.
  * *Proof.* Expand the square. ⟨g_v|g_w⟩ ≠ 0 with v ≠ w only on edges, where tr(P_vP_w) = 0. So the quadratic term is
    Σ_v c_v = b. The cross term is −2b and the last term is m. ∎
  * So m ≥ b: a paradox with b contexts has no ray labelling below dimension b. For three contexts and dimension 3
    every ray labelling gives **Σ_v ⟨g_v|ψ⟩ P_v ⊗ g_v = 1 ⊗ ψ**.
  * Each entry of this identity is a linear dependency among the g_v. If all ray labellings together give ρ
    independent dependencies, then d ≤ n − ρ. With n ≤ 2d − 7 this gives ρ ≤ (n − 7)/2.
  * The 3-colouring is the labelling by one basis. It gives ρ = 2, the statement that ψ lies in every context.
  * **H33: all 13 = 33 − 20 dependencies come from ray labellings in ℂ³** (checked numerically): 2 from the
    3-colouring, 8 from the Hesse labelling (points ↦ SIC vectors, both copies of a line ↦ its MUB vector), and 3 from
    labellings that send all points to one ray and the lines of one parallel class to a rotated basis of the
    orthogonal plane. So ρ = (n − 7)/2: H33 is extremal for ray labellings as well.
  * A paradox with 31 events would have ρ ≤ 11 (d ≥ 20, Corollary 1.17).
* **Context-labelled ray sets.** Let R be a set of rays in ℂ³ with orthogonality graph O, and let L assign to each
  ray a subset of the contexts {0, 1, 2}. Let H_L be the subgraph of the categorical product O × K₃ induced on the
  pairs (r, i) with i ∈ L(r).
  * H_L is 3-partite and ϑ̄(H_L) ≤ 3. It is triangle-free iff no basis {u, v, w} of R has distinct representatives in
    L(u), L(v), L(w).
  * **H33 = H_L** for the 21 rays of the Hesse configuration, with L = {0} on the SIC and L = {1, 2} on the MUB vectors
    (checked). The only bases are the four MUB bases, and their labels use two contexts.
  * In this family two events of one context have at most one common neighbour in another context, since two rays of
    ℂ³ have one common orthogonal ray. H36 is not in the family: each of its pair graphs has 48 edges, more than
    the 45 that a 12 + 12 bipartite graph without 4-cycles can have.
  * ϑ̄ is monotone in L, so only maximal labellings matter.

    | ray set | rays | bases | KS | maximal labellings | largest ϑ̄ |
    |---|---|---|---|---|---|
    | Hesse SIC + MUB | 21 | 4 | no | 50,625 (84 orbits, all solved) | 3 in one orbit, then 2.9207 |
    | Yu–Oh | 13 | 4 | no | 3709 (all solved) | 2.6151 |
    | Peres | 33 | 16 | yes | annealing (heuristic), three chains | 2.5571 |
    | 49 integer rays, largest coordinate 2 | 49 | 26 | yes | annealing (heuristic), three short chains, still rising | 2.6250 |

  * The Hesse orbit with ϑ̄ = 3 has 51 events (SIC in all three contexts, MUB in two). Its third context has only the
    nine SIC events. So every GHZ graph inside it is H33 (Theorem 1.2). **The Hesse rays carry H33 and no other
    three-context GHZ graph.**
  * Local constraint. Take an event of context 0 on a ray r. From each basis {r, w, w'} it has at most two neighbours:
    one of w, w' in both other contexts, or both in the same context. An orthogonal ray outside the bases through r
    gives up to two. In Peres's set this allows degree 8 on the three axes, 6 on 24 rays and 4 on six rays. H33 has
    degrees 8 and 5.

* **Ray labellings of the known paradoxes (numerical; `search/ray_labellings.py`, log `search/ray_labellings.log`).**
  * *Method.* For every optimal Lovász solution X and every traceless Hermitian T, the vector (tr(T P_v))_v lies in
    ker X. So P_v − 1/3 = M k_v with one real 8 × k matrix M, where the k_v are the rows of a basis of ker X and
    k = n − rank X. The script solves for M from random starts and collects the dependencies.
  * *What every labelling satisfies.* Σ_v c_v P_v = 1. At every event w the rays of its neighbours resolve the plane
    orthogonal to its own ray, Σ_{v~w} ⟨g_v|ψ⟩⟨g_w|g_v⟩ P_v = ⟨g_w|ψ⟩(1 − P_w), so the neighbours carry at least two
    rays. In every 4-cycle of H one diagonal pair has equal rays.
  * *3-colourings.* Every proper 3-colouring is a labelling by one basis. So ψ lies in the span of every colour class
    of every proper 3-colouring, and ρ ≥ ρ₃, the dimension of the span of the differences of colour-class indicator
    vectors over all proper 3-colourings.

    | graph | n | d | n − d | ρ | richest image in ℂ³ | contextual |
    |---|---|---|---|---|---|---|
    | H33 | 33 | 20 | 13 | 13 | 21 rays: Hesse SIC + MUB, 4 bases | yes, state-independent (10/9) |
    | H36 | 36 | 26 | 10 | 4 | one basis (two kinds of 3-colouring) | no |
    | H37 | 37 | 35 | 2 | 2 | one basis | no |
    | H39 | 39 | 37 | 2 | 2 | one basis | no |
    | H(4,3) | 40 | 27 | 13 | 4 | 7 rays: one ray and 3 bases of its plane | no |
    | H(4,4) | 48 | 43 | 5 | 5 | 9 rays: one ray and 4 bases of its plane | no |
    | H(4,5) | 56 | 50 | 6 | 6 | 11 rays: one ray and 5 bases of its plane | no |
    | Perkel | 57 | 37 | 20 | 20 | one basis (many 3-colourings) | no |
    | H(5,6) | 85 | 78 | 7 | 7 | 13 rays: one ray and 6 bases of its plane | no |

  * d is the largest realization dimension (rank of the solver's X). "10/9" is the largest state-independent value
    of Σ_i w_i P_i when the noncontextual bound is 1 (weights 1/9 on the SIC and 7/36 on the MUB vectors).
  * **So a three-context paradox does not in general map to a contextual ray set in ℂ³.** The only guaranteed
    image is one basis. Among the known paradoxes only H33 has a contextual image, and it is rigid: the Hesse
    labelling is found in 28 of 100 starts, and 66 give the one-ray family.
  * For n − d = 2 (H37, H39) the kernel is that of the 3-colouring, so there is provably no other labelling. For
    H(4,4), H(4,5), H(5,6) the kernel vectors are constant on the points and on each parallel class of each copy, so
    every labelling is the one-ray family. For H36, H(4,3) and the Perkel graph the statement is what the search
    found.
  * The Perkel graph has ρ = n − d = 20 from 3-colourings alone. H36 and H(4,3) have dependencies that no labelling
    explains (ρ = 4 against 10 and 13).
* **What ρ says about the number of events.** From d ≤ n − ρ and n ≤ 2d − 7 (Corollary 1.5): **n ≥ 2ρ + 7**.
  * It does not improve n ≥ 31, because ρ can be 2 (H37, H39).
  * It is tight only at H33 (33 = 2·13 + 7). The next smallest slack n − 2ρ − 7 in the table is 10 (Perkel).
  * A paradox with 31 events has ρ ≤ 11, and one with 32 events has ρ ≤ 12, because d ≥ 20 (Corollary 1.17).
    In particular the differences of colour-class indicators over all its proper 3-colourings span at most that
    many dimensions.
  * Equality n = 2ρ + 7 means that the realization is extremal (§1.3) and every dependency comes from a labelling.
    In an extremal realization ker G has dimension d − 7 = 2 + 8 + (d − 17): the 3-colouring, the eight trine blocks
    and the pair sectors of Proposition 1.7. The normalized trine components are unit vectors in dimension 8 with
    inner product −1/2 on edges, so they are a dual optimum built from the realization itself.
  * **In H33 the eight trine blocks are the Hesse labelling** (checked): the trine component of event v is
    √(8c_v) · √(3/2)(P_v − 1/3). Whether the trine components of every extremal realization are rays of ℂ³ is open.
    The (11,11,11) case is tested under this hypothesis below.

**Can the bound on ρ give stronger obstructions? (15 December)** Not on its own.

* n ≥ 2ρ + 7 is the projection bound n ≤ 2d − 7 read on the dual side (d ≤ n − ρ). It can only exclude a candidate
  with many labellings: with d ≥ 20, ρ ≥ 12 at 30 or 31 events and ρ ≥ 13 at 32.
* The hard candidates have very few. The best 30-event support (ϑ̄ = 2.9375) has two proper 3-colourings, spanning
  3 dimensions; the rotation-family support (2.9160) has one, spanning 2. The cap is 11.
* The bound holds for every dual optimum, not only for ray labellings. In that form it is a dichotomy: if ϑ̄ < 3 there
  is a strict vector 3-colouring of full rank n, and in a paradox every one has rank at most (n − 7)/2. This is
  equivalent to the problem and does not shorten it.
* A stronger obstruction would need a lower bound on ρ, that is a theorem forcing ray labellings to exist. The only
  place where the realization supplies candidates is the extremal case (the eight trine blocks). With 31 or 32 events
  a realization is not extremal, and no trine normal form is forced.

**Ray form of an extremal realization (15 December; `search/extremal_rays.py`, log `search/extremal_rays.log`).**
Call an extremal realization *of ray type* if its trine components are √(12c_v)(P_v − 1/3) for rank-one projectors
P_v on ℂ³, as in H33. Blow-ups and degenerate splits of H33 are of ray type too: twins share a ray, and a
zero-probability event has no trine component. No
(11,11,11) realization is known, so the test is whether one of ray type exists.

* *Formulas (exact).* Let x_vw = tr(P_vP_w) and let τ_v = s_v/√c_v be the sector coordinates of event v (taken real).
  Then c_v = 1/(9 + |τ_v|²), and

  | pair v, w | x_vw |
  |---|---|
  | same context | 1/4 − τ_v·τ_w/12 |
  | different contexts, adjacent | 0, with G_vw = √(c_vc_w)(3 + τ_v·τ_w) |
  | different contexts, not adjacent | 1/2 + τ_v·τ_w/6 |

  (across contexts k, l only the coordinates in Q_kl enter). So the graph and the sector coordinates fix every
  overlap of the rays. Equivalently each context is a weighted projective 2-design of ℂ³ with weights c_v.
  Check on H33: τ = 0 on the SIC context (x = 1/4); on the two 12-event contexts τ is one of four tetrahedron
  vectors of length √3, one per parallel class, which gives the overlaps 0, 1/3 and 1 of the Hesse rays.
* *Consequences for ray type (exact).* Fix an event w and another context k with n_k events.
  1. The neighbours of w in context k lie in the plane r_w^⊥, and Σ κ_v P_v = (1/2)(1 − P_w) with
     κ_v = c_v(3 + τ_v·τ_w). In H33 these are a tetrahedron, a trine or a basis on the Bloch sphere.
  2. With Bloch vectors n_v, the vectors √(6c_v)·(n_v, τ_v/√6, 1/√2) are orthonormal. Their sector and constant
     parts have a Gram matrix M ≤ 1 of rank at most n_k − 8 and trace |N| − 6m, where m is the mass of the
     neighbourhood N, and M ≥ 3√c√cᵀ. Hence m ≤ 1/3 and |N| ≤ n_k − 8 + 6m ≤ n_k − 6. **In (11,11,11) every event has between 2 and 5
     neighbours in each other context**, and 5 forces mass 1/3 and coplanar Bloch vectors. In H33 the bound is
     attained from the 12-event contexts to the SIC context (3 = 9 − 8 + 2).
  3. The neighbourhoods of w in the two other contexts lie in the same plane and are not adjacent to each other.
     Their Bloch vectors satisfy n_v·n_u = τ_v·τ_u/3, a matrix of rank at most dim Q. In (11,11,11) it has rank one.
* *Search (numerical).* The script minimises the violation of these equations from random starts. An accepted
  solution has residual below 10⁻¹⁴, no triangle and all probabilities positive; "converged" means residual below
  10⁻¹².

  | sector dimensions | contexts | starts | converged to a solution | result |
  |---|---|---|---|---|
  | (0,0,3) | (9,12,12) | 30 | 18 | H33 each time (96 edges, 21 rays) |
  | (0,1,3) | (10,12,13) | 7 | 5 | each has an event of probability below 10⁻⁴ (22–23 rays); none accepted |
  | (1,1,1) | (11,11,11) | 89 | 0 | no start below residual 0.05 |

  Starts that fail end at the same kind of point in all three rows (residual 0.01 to 0.08, almost no cross entry
  near zero).
  So the search converges on two shapes that have solutions, including one with a one-dimensional sector, and never
  on (11,11,11), not even to a solution with zero-probability events. This is evidence, not a proof, that **no
  (11,11,11) realization of ray type exists**. It adds to the unrestricted searches of §1.3 and uses the same
  normal form with fewer unknowns.
* *Limits.* (a) The ray hypothesis itself has no independent support: every known extremal realization comes from
  H33. (b) The search assumes real sector coordinates, as in H33. (c) The positive blow-ups were not hit in 7 starts
  of the (10,12,13) shape; the search prefers the larger family with a zero-probability event.

Conclusion. The two minimum problems are not reducible to each other, and the numbers 30–33 and 25–31 measure different
things. But the "3" is shared for a reason: ray labellings in dimension 3 are exactly the tight dual certificates of
three-context paradoxes, and KS sets in dimension 3 are the ray sets with no classical counterpart. H33 is the one
graph found where the two meet: its dual certificates are all qutrit ray labellings, and its image in ℂ³ is the
21-ray Hesse set, which is state-independently contextual but not KS. On the real KS sets tested, no labelling came
close to a paradox.

---

## 5. Four-context Kochen–Specker sets

**The question.** Is there a Kochen–Specker (KS) set covered by four contexts? Equivalently: are there four
orthonormal bases B₁, …, B₄ of ℂ^d (the *covers*) whose union admits no KS colouring? A KS colouring puts exactly
one 1 on every orthonormal basis contained in the set, not only on the four covers, and never puts 1 on two
orthogonal rays. Three contexts never suffice (§5.1). Five suffice in d = 8 (the Mermin star) and in d = 6 (the
27-ray set under Background below). **Four suffice and are optimal.**

**Theorem (existence on both routes).** The [four bases in dimension 64](ks/four64/README.md)
have 256 distinct real rays and no pairwise nonorthogonal transversal. All coordinates are
$\pm1/8$ and all cross overlaps lie in $\{0,\pm1/4\}$. A binary change of coordinates makes the
six contact conditions imply $0=1$ over $\mathbb F_2$. In [dimension 192](ks/four64/route_b.md),
mixing three copies gives four bases with exactly 98,304 such transversals. Every one misses
the same internal basis. The proofs use no search. The independent integer checks are
`python3 ks/four64/verify.py` and `python3 ks/four64/verify_b.py`.

**Vocabulary.**
* A *K4* is a transversal (one ray from each cover) of pairwise non-orthogonal rays. Putting 1 on it and 0
  elsewhere respects the four covers.
* An *internal basis* is any other orthonormal basis contained in the union. It *blocks* a K4 if it contains none
  of its four rays; the K4 is then not a colouring. So **the union is KS iff every K4 is blocked**.
* The *neighbourhood* N(w) of a ray w consists of the rays of the other three covers not orthogonal to w. In state
  w each of these three restricted contexts has total probability 1.

[Summary of the dimension argument](ks/guide.md) · [Proof index and reproduction guide](ks/findings.md)

**Two routes.**
* **Route A (K4-free).** There is no K4 at all, and internal bases are irrelevant. The neighbourhood of every ray is
  triangle-free, so (w, N(w)) is a three-context GHZ paradox with state w. So every ray has at least 31 neighbours
  by Corollary 1.18. Counting triangles across all four bases gives d ≥ 21 (§5.9).
* **Route B (K4s exist, all blocked).** A blocking basis must meet at least three covers (Lemma 5.5). The best lower
  bound is [d ≥ 10](ks/nine.md) (Theorem 5.10a, computer-assisted).

**What is known.**

| | Route A (K4-free) | Route B (K4s exist, all blocked) |
|---|---|---|
| minimum dimension | [21](ks/triangle_count.md) to [64](ks/four64/README.md) | [10](ks/nine.md) to [192](ks/four64/route_b.md) |
| each ray | neighbourhood is a three-context GHZ graph with ≥ 31 rays, ≥ 9 in each other basis ([≥ 10 if d ≤ 33](ks/no9.md)); all cross overlaps ≤ 1/3 (Lemma 5.9) | [≥ 3 neighbours in each other cover](ks/six_dense.md), [any two of the three support sizes sum to ≥ 10](ks/four_five.md), lies in a K4 if d ≤ 19 (§5.2); its Born vector is not a mixture of transversal triples (§5.1); pairs with overlap > 1/3 lie in a K4 |
| internal bases | irrelevant | blockers meet ≥ 3 covers (Lemma 5.5) |
| symmetry | allowed; with a group transitive on every cover, KS iff one ray's neighbourhood is triangle-free (Corollary 5.7) | no group transitive on all four covers (Corollary 5.7) |
| orthogonality graph | may be regular or vertex-transitive, never strongly regular (Theorem 5.11) | never strongly regular, vertex-transitive (Theorem 5.12) or doubly Hoffman-tight regular (Proposition 5.13) |
| Pauli eigenbases | impossible (Theorem 5.8) | impossible (Theorem 5.8) |
| parity proofs | — | [≥ 13 after toggling the four covers in all dimensions](ks/parity11.md) (§5.12) |
| built from H33 | impossible (Theorem 5.30) | every completion in d = 20 with the GHZ ray ψ in the fourth cover is colourable (Theorem 5.32) |
| candidates | [all multiplier families with e ≤ 5 excluded](ks/multiplier_theorem.md), including the ten graphs of Theorem 5.18 | [exact ranks 10 and 18](ks/orthogonal_rank.md) for two graphs with cover sizes 8 and 16 that pass both theta tests |

**How this section is organised.**
* §§5.1–5.4, both routes: the covers are disjoint, which internal bases matter, no example in d ≤ 6, and what graph
  invariants can show.
* §§5.5–5.11, Route A: combinatorial skeletons, symmetric families and the resulting "zoo" of candidates, their
  realizability, and exact obstructions.
* §§5.12–5.13, Route B: bounds for parity proofs and colourings through one ray.
* §§5.14–5.19: constructions starting from H33.
* §5.20: open problems.

**Background** (Lisoněk–Badziąg–Portillo–Cabello, PRA 89, 042101 (2014); Cabello, arXiv:2011.13790).
* A four-context KS set has at most 4d rays. The smallest KS sets have 18 rays in d = 4 (proven minimal) and at least
  24 in d = 3 (computer-assisted; Li–Bright–Ganesh, arXiv:2306.13319), so d ≥ 5. Lisoněk et al. list the vertex-transitive parity
  candidates up to 31 rays: 18 (d = 4), 21 (d = 6), 26 (d = 4), 27 (d = 6) and 30 (d = 4). All but the 21-ray set
  violate |V| ≤ 4d.
* The 21-ray, 7-basis set in d = 6 needs exactly 5 contexts (`ks/ks21.py`, exact arithmetic in Z[ω]). Its
  orthogonality graph is the line graph of K7 (105 edges, no hidden orthogonalities), and any four orthogonal groups
  cover at most 18 of its rays. Completing B1, B2, B3 and the triangles {45,46,56} and {47,57,67} to bases
  (`ks/ks21_cover5.py`) gives a 27-ray KS set covered by **5 contexts in d = 6**.
* The paper's Theorem 4 and the K4-free criterion assume that the covers are the only bases. Internal bases make the
  general problem strictly larger: they are the mechanism of Cabello's true-implies-false sets, and the 7 bases of the
  21-ray set are internal to any 5-cover.

### 5.1 Two contexts never suffice: Theorem 4 holds with internal bases

The paper's proof of Theorem 4 reasons with α and θ of the exclusivity graph left after removing v₀. That does
not account for internal bases, whose "exactly one" constraints the exclusivity graph cannot see (§5.2).
Here is a proof that includes them.

**Lemma (two-context colouring).** Let S be a set of rays and v₀ ∈ S. Suppose every ray non-orthogonal to v₀ lies in
C ∪ C′, the remnants (after deleting rays ⊥ v₀) of two complete bases contained in S. Then S has a KS colouring with
f(v₀) = 1.

*Proof.*
1. Let p(x) = |⟨x|v₀⟩|² on C and p′(y) = |⟨y|v₀⟩|² on C′. Each sums to 1, since v₀ lies in the span of each remnant.
2. For X ⊆ C, let Y ⊆ C′ be the rays orthogonal to all of X. Then X ∪ Y is orthonormal, so Bessel gives
   p(X) + p′(Y) ≤ 1, i.e. p(X) ≤ p′(N(X)).
3. By Hall's / the transportation theorem there is a coupling q(x, y) with marginals p, p′ supported on
   non-orthogonal pairs.
4. Any other basis B′ ∌ v₀ of S has remnant A ∪ A′ (A ⊂ C, A′ ⊂ C′, A ⊥ A′) of total probability 1 in state v₀. So
   P(x ∈ A) + P(y ∈ A′) = 1, and the two events are disjoint under q. Hence every (x, y) in the support of q hits B′
   exactly once.
5. f = 1 on {v₀, x, y} (pairwise non-orthogonal) and 0 elsewhere is a KS colouring. ∎

(Shared rays. If the two bases share rays, so that C ∩ C′ ≠ ∅, put mass p(z) on (z, z) for each shared z and
apply Hall to the rest. X ∪ Y ∪ (C ∩ C′) is still orthonormal, so step 2 goes through. In step 4,
E|{x, y} ∩ R| = p(R ∩ C) + p(R ∩ C′) − p(R ∩ C ∩ C′) = p(R) = 1 for the remnant R of B′. So the lemma, and
Theorem 4 below, need no disjointness assumption.)

**Consequences (internal bases allowed).**
* **Theorem 4 holds in general.** If a KS set is covered by four bases, they are pairwise disjoint (a ray in two of
  them has all its neighbours in the other two). So the union has 4D distinct rays.
* In a KS set covered by k bases, no ray lies in k − 2 or more of them.
* No KS set is covered by three bases. This extends the Xu–Chen–Gühne lemma, which assumed each vector lies in exactly
  one context.

**Necessary condition per ray.** Let w ∈ B₄ with neighbours in B₁, B₂, B₃ and probabilities p(w)_r = |⟨r|w⟩|².
Suppose p(w) is a convex combination of pairwise non-orthogonal transversal triples, i.e. p(w) ∈ STAB(G_w). Then every
internal basis is hit exactly once almost surely, so a KS colouring exists. Hence **in a four-context KS set every ray w
gives a state-dependent contextual point p(w) ∉ STAB(G_w)** for the other three bases.
* Route A (K4-free) satisfies this trivially, since there are no transversal triples.
* In Route B it is a genuine constraint.

**What an impossibility proof still needs.** A single ray cannot give the contradiction: the GHZ graphs are
maximally contextual for one state. The argument has to combine all rays, e.g. show p(w) ∈ STAB(G_w) for at least one
w, using Σ_{w∈B₄} p(w)_r = 1 for every r. Proposition 5.26 gives a counterexample to this universal pure-root suggestion.

### 5.2 Which rays and internal bases matter

Conventions: V is a finite set of rays in ℂ^d (d ≥ 3). A *clique* is a set of mutually orthogonal rays, and a
*basis* is a clique of size d (automatically a maximal clique). A KS colouring puts exactly one 1 on every basis
contained in V and never puts 1 on two orthogonal rays.

**Question: can a KS set contain a ray that lies in no orthonormal basis of the set?** Yes, but such a ray is never
needed. Also, the four cliques of a four-clique cover can always be taken to be complete bases.

**Lemma 5.1 (deletion).** Let V be KS and r ∈ V. If r lies in no basis contained in V, then V \ {r} is KS. The same
holds if r lies in exactly one basis B ⊆ V and every ray orthogonal to r lies in B.

*Proof.* Let f colour V \ {r}.
* First case: put f(r) = 0. The bases of V are those of V \ {r}, and a 0 never breaks exclusivity.
* Second case: B \ {r} is still a clique, so it carries at most one 1. Put f(r) = 1 − f(B \ {r}). Then B has exactly
  one 1, and if f(r) = 1, every ray orthogonal to r (all in B \ {r}) is 0.

Either way f colours V. ∎

* So in a critical KS set every ray lies in a basis and has at least d orthogonal neighbours. A ray in two bases has
  at least d + 1, because two distinct bases share at most d − 2 rays. For d = 3 this is the "minimum degree 3"
  property of Uijlen–Westerbaan (arXiv:1412.8544, Prop. 10).
* Check (`ks/reductions_check.py`): Mermin's star plus 7 rays in no basis (5 generic, 2 orthogonal to some star
  rays) is KS, and it stays KS after they are deleted. Peres' 33-ray set has no ray outside its 16 triads.

**Lemma 5.2 (monotonicity).** Any finite superset of a KS set is KS. A colouring of the superset restricts to a
colouring of the subset, because orthogonality is intrinsic and every basis of the subset is a basis of the superset.

**Corollary 5.3 (four cliques = four disjoint bases).** Suppose the orthogonality graph of a KS set is covered by four
cliques C₁, …, C₄ (the paper's "four context-cover"); the cliques need not be bases. Complete each C_i to an
orthonormal basis B_i. By Lemma 5.2, B₁ ∪ … ∪ B₄ is KS. By Theorem 4 (§5.1) the B_i are pairwise disjoint.
* So **a four-context KS set exists iff some ℂ^d has four pairwise disjoint orthonormal bases whose union (4d rays) is
  KS.** Rays outside the four bases never help, and assuming complete contexts, as the paper's Theorem 4 does, loses
  nothing.
* The other reading, "the orthogonality graph has only four maximal cliques", is impossible:
  1. Delete the rays that lie in no basis (Lemma 5.1). What remains is covered by those of the four cliques that are bases.
  2. Three or fewer bases are never KS (§5.1).
  3. Four bases are disjoint, so every orthogonal pair lies inside one B_i, and one ray from each B_i is a colouring.
* Critical cores can still have incomplete covering cliques. The critical 21-ray set needs five cliques, two of them
  triangles in d = 6 (§5, item 1); only its completion is covered by bases.

**Lemma 5.4 (common coordinate subspaces split the problem).** Let W be a proper nonzero subspace spanned by subsets
of all four bases. Then V is KS iff V ∩ W and V ∩ W^⊥ are both KS. Each of these is again a union of four disjoint
bases, of W and of W^⊥ respectively.

*Proof.* Every ray of V lies in W or in W^⊥. So every basis B′ ⊆ V splits into a basis of W and a basis of W^⊥, both
inside V, and every such pair is a basis. Rays of W are orthogonal to rays of W^⊥, so a colouring has all its 1s on
one side, where it restricts to a colouring. Conversely, a colouring of one side, extended by 0, colours V. ∎

So in the smallest dimension d_min with an example, the four bases share no proper coordinate subspace. An example
that has one satisfies d ≥ 2·d_min ≥ 10.

**Lemma 5.5 (two-piece internal bases never block a K4).** Let T = {a₁, …, a₄} with a_k ∈ B_k be pairwise
non-orthogonal, and let B′ ⊆ B_k ∪ B_l be an internal basis. Then T meets B′.

*Proof.* Put A_k = B′ ∩ B_k, A_l = B′ ∩ B_l and W = span A_k, so that span A_l = W^⊥. If T misses B′, then a_k is
orthogonal to A_k, so a_k ∈ W^⊥; and a_l is orthogonal to A_l, so a_l ∈ W. Then a_k ⊥ a_l, a contradiction. ∎

* **Consequence.** V is KS iff every K4 misses some internal basis that meets **at least three** of the B_k. If no
  internal basis meets three covering bases, V is KS iff it is K4-free (Route A), and then d ≥ 21 by §5.9. In particular the
  two-basis links of §5.15 can never help.
* Structure of a blocking basis B′ with pieces A_k (k ∈ S, |S| ≥ 3): the spaces W_k = span A_k are mutually
  orthogonal with ⊕ W_k = ℂ^d, and B_k \ A_k spans ⊕_{l≠k} W_l. B′ blocks exactly the K4s with a_k ∈ B_k \ A_k for all
  k ∈ S, and never a K4 through one of its own rays.
* The lemma is sharp. In d = 3, let e_k ∈ B_k with B_k \ {e_k} spanning e_k^⊥ (k = 1, 2, 3). Then {e₁, e₂, e₃} is a
  3-piece internal basis, and the K4 ((e₂+e₃)/√2, (e₁+e₃)/√2, (e₁+e₂)/√2, a₄) misses it (`ks/reductions_check.py`).

**Lemma 5.6 (averaging).** Let μ be a probability distribution on K4s and ρ a state with μ(a_k = r) = ⟨r|ρ|r⟩ for every
k and every r ∈ B_k. Then μ-almost every K4 is a KS colouring. In particular V is not KS.

*Proof.* For any basis B′ ⊆ V, |T ∩ B′| ≤ 1 because T is pairwise non-orthogonal, and
E_μ|T ∩ B′| = Σ_{r∈B′} ⟨r|ρ|r⟩ = tr ρ = 1. ∎

* ρ = |w⟩⟨w| with w ∈ B₄ gives the per-ray condition of §5.1. The two-context lemma is the case where Hall's theorem
  supplies μ.
* ρ = I/d gives χ_f(G) > d, the Ramanathan–Horodecki condition for state-independent contextuality (PRL 112, 040404
  (2014)). For four disjoint bases χ_f(G) ≥ 4d/α(G) = d always holds. So the condition says that the 4d rays cannot be
  fractionally partitioned into K4s.
* *State-averaging test.* Equivalently, V (with any internal bases) is not KS as soon as the Born vector
  (⟨r|ρ|r⟩)_r of some state ρ is a convex combination of K4 indicators. No state passes this test iff there are
  weights λ_r with Σ_{r∈T} λ_r ≥ 0 for every K4 T and Σ_r λ_r |r⟩⟨r| ≺ 0. This follows by separating the two convex
  sets, and shifting λ by a constant on one basis.
* **Corollary 5.7 (symmetry kills Route B).** Suppose a group of unitaries or antiunitaries maps each B_k onto itself
  and acts transitively on each B_k. Then **every K4 is a KS colouring**, so V is KS iff it is K4-free, and then
  d ≥ 20. To see this, average one K4 over the group. The marginals are uniform, i.e. ρ = I/d, so every K4 in the
  orbit, T included, meets every basis exactly once.
  * Hence every covariant construction (§5.16–5.17: one group acting transitively on all four bases) is Route A, and
    minimizing the K4 count there was the right objective.
  * A Route-B example, if one exists, has no symmetry group that is transitive on all four bases.

**Theorem 5.8 (Pauli bases).** Four eigenbases of maximal commuting sets of n-qubit Pauli operators (or n-qudit, p
prime) never form a KS set. Neither do any four bases that are invariant under the full Pauli group.

*Proof.*
1. The Pauli group preserves the eigenbasis of each Lagrangian L_k and acts transitively on it: a Pauli P shifts the
   eigenvalue characters by ω(P, ·). By Corollary 5.7, the union is KS only if it is K4-free.
2. Take w in the eigenbasis of L₄. The span S_k of N_k(w) is a joint eigenspace of the abelian group L₄ ∩ L_k ⊆ L₄.
   So the three projectors commute, and tr(Π₁Π₂Π₃) = dim(S₁ ∩ S₂ ∩ S₃) ≥ 1, because w lies in all three.
3. Triangle-freeness gives tr(Π₁Π₂Π₃) = 0 (the commuting-span obstruction, §5.17). Contradiction.
4. Second claim: if the Pauli group preserves B_k, the Paulis that fix a ray of B_k form a subgroup of index ≤ d. They
   share an eigenvector, so they commute and form a Lagrangian, and B_k is its eigenbasis. ∎

* Check (`ks/pauli4.py`):
  * The Mermin star (5 bases, 40 rays, 25 bases inside) is KS, and each of its five 4-subsets is colourable.
  * 4000 random 4-tuples of the 135 three-qubit Lagrangians (half of them chains of overlapping Lagrangians) are all
    colourable, and their K4s always have uniform marginals.
  * Internal bases meeting ≥ 3 covering bases occur in about 30% of these 4-tuples but never block a K4.
* So Mermin-type constructions provably need a fifth context. This extends the abelian covariant argument of §5.16.
* **Consequence for covariant Route A.** Suppose the stabilizer H of a ray w acts on ℂ^d without multiplicities. Then
  the commutant of H is commutative, so all H-invariant subspaces have commuting projectors. The S_k(w) are
  H-invariant, so the contradiction of step 3 applies. A covariant Route-A example therefore needs ray stabilizers
  with multiplicities (as in regular actions, H = 1) and a symmetry group that does not contain the Pauli group.

**Lemma 5.9 (pairs outside every K4 have overlap ≤ 1/3).** Let a ∈ B_k and w ∈ B_l (k ≠ l) be non-orthogonal rays that
lie in no common K4. Then |⟨a|w⟩| ≤ 1/3.

*Proof.* Let B_m, B_n be the other two bases, X = N_m(a) ∩ N_m(w) and Y = N_n(a) ∩ N_n(w). Since (a, w) lies in no K4,
every ray of X is orthogonal to every ray of Y. So P = P_X, Q = P_Y and R = I − P − Q are orthogonal projectors.
Expanding in B_m gives ⟨a|w⟩ = ⟨a|P|w⟩, and expanding in B_n gives ⟨a|w⟩ = ⟨a|Q|w⟩. Hence ⟨a|R|w⟩ = −⟨a|w⟩. By
Cauchy–Schwarz, |⟨a|w⟩|² is at most each of ‖Pa‖²‖Pw‖², ‖Qa‖²‖Qw‖² and ‖Ra‖²‖Rw‖². The three ‖·a‖² sum to 1, and so do
the three ‖·w‖². By AM–GM the smallest of the three products is at most 1/9. ∎

* **Route A:** every non-orthogonal pair from different bases has |⟨a|w⟩| ≤ 1/3. So every ray is non-orthogonal to
  at least **9 rays of each other basis** (the per-basis version of the bound of 30). By Theorem 1.2, if it meets
  exactly 9 rays of one basis, it meets at least 12 of each of the other two.
* **Route B:** every cross pair with overlap above 1/3 lies in a K4.
* The same argument, with ψ in place of the fourth basis, applies to any three-context GHZ paradox: every event has
  probability ≤ 1/9, so every context has at least 9 events. The known examples comply: 1/12 (H36), 1/13 (H39), 1/19
  (Perkel), and a maximum of 0.094 for H37. The 9 points of H33 attain 1/9 (§1.1). Lemma 1.1 (§1.2) gives a one-line proof
  of the bound.

**Refinement: when does a KS set contain a GHZ graph?** Let V be covered by B_1, …, B_4 and take w ∈ B_4.
* The rays non-orthogonal to w lie in B_1, B_2, B_3, and each restricted context has probability 1 in state w.
  So θ(G_w) = 3.
* If those rays contain **no** pairwise non-orthogonal triple, then α(G_w) = 2. G_w is then a three-context GHZ
  graph and **d ≥ 20** (Corollary 1.17).
* Hence a four-context KS set with d < 20 must have, for **every** ray w, such a triple among the rays non-orthogonal
  to w. Every ray lies in a pairwise non-orthogonal 4-tuple, and all of these must be killed by internal bases
  ("Route B everywhere").
* Illustration (`ks/ks_neighbourhood.py`): in the 21-ray d = 6 KS set, the paradox derived from any ray w has
  10 events, clique cover 3, α = 2 but θ = 2.5. Its contradiction is a parity argument over 5 contexts, which the
  exclusivity graph does not capture. This is why KS sets exist far below the GHZ dimension bound.

### 5.3 Small dimensions: no example for d ≤ 6

In fixed dimension §5.2 reduces the problem to finite combinatorics plus realizability: four disjoint d-cliques plus
cross orthogonalities, where every K4 must miss a d-clique meeting at least three of them. The original SAT search settles
d ≤ 5. Theorem 5.10a below gives an independent proof and covers dimension six as well.

* `ks/smalld_sat.py` encodes this together with necessary geometric conditions:
  * each ray is orthogonal to ≤ d − 2 rays of another basis;
  * expanding ⟨x|y⟩ in a third basis forces the supports to meet when x ̸⊥ y, and not in exactly one ray when x ⊥ y;
  * no two rays are orthogonal to a common (d − 1)-clique;
  * the span equalities forced by internal bases hold (B_k \ A_k and B′ \ A_k have the same orthogonal rays);
  * no common coordinate subspace exists (Lemma 5.4);
  * every ray lies in a K4 (valid for d ≤ 19, Corollary 1.17).

  UNSAT would prove that no four-context KS set exists in ℂ^d.
* **Validation, d = 3 and d = 4:** the same encoding is UNSAT for d = 3 (instantly) and for d = 4 (17 s). This
  reproduces "no four-context KS set in d ≤ 4" without the 18- and 24-ray theorems.
  * Ablation at d = 4: dropping the span, unique-completion or splitting clauses still gives UNSAT.
  * Dropping the support clauses, or "every ray lies in a K4", gives SAT within 1 s.
  * So at d = 4 the trace identity (through "every ray lies in a K4") together with Lemma 5.5 and the
    support-intersection combinatorics already rules everything out.
* **d = 5 (Theorem 5.10 below).**
  * The instance has about 19k variables and 2.06M clauses.
  * Without the unique-completion and span clauses it is satisfiable in 0.4 s, by a model that completes the same
    4-clique twice, which is geometrically impossible. So the geometry carries the difficulty.
  * With all clauses, fix one K4 (WLOG the last ray of each basis) and an internal basis blocking it, made of the
    first rays of the bases it meets. Its piece sizes are 3+1+1, 2+2+1 or 2+1+1+1, the only ≥ 3-piece shapes in
    d = 5 (`--case 311 | 221 | 2111`, with lex-leader breaking of the remaining symmetry).
    * **All three cases are UNSAT** (CaDiCaL 1.5.3: 493 s, 1287 s and 2256 s; `ks/smalld_d5.log`).
  * Checks on the case split: with the geometric clauses removed, each of the three cases is SAT, and brute force
    confirms that the models satisfy "every ray lies in a K4" and "every K4 is blocked by a ≥ 3-piece basis".
  * Independent second encoding (`ks/smalld_cegar.py`):
    * the blockers are encoded with selection variables instead of one variable per d-subset;
    * unique completion and span equalities are added lazily (CEGAR);
    * it is about 10× smaller (228k static clauses at d = 5) and settles d = 4 in 3 s (both shapes UNSAT);
    * it provides an alternative for d = 6, where the unrestricted first encoding does not fit.
  * Soundness: `ks/smalld_soundness.py` fixes the variables to the patterns of genuine configurations, and every
    geometric clause is satisfied. The configurations tested:
    * disjoint bases from the {0, ±1} alphabet, hill-climbed to have 3–5 internal bases meeting ≥ 3 covering bases
      (`--three`), with 47–50 cross orthogonalities;
    * the {0, 1, ω, ω²} alphabet;
    * designed configurations containing a blocking basis of each d = 5 shape.

**Theorem 5.10 (computer-assisted).** No four-context KS set exists in ℂ⁵. Hence every four-context KS set has
d ≥ 6 (previously d ≥ 5).
* The proof rests on three things:
  * the validity of each clause group (§5.2 and the list above);
  * the WLOG case split with lex-leader symmetry breaking;
  * the correctness of `ks/smalld_sat.py` and of CaDiCaL.
* Supporting evidence: the soundness tests, the relaxed-instance checks, and d = 3, 4 reproduced from scratch.
* Not yet done: an independently checked proof certificate (DRAT/LRAT), and an independent cross-check.
  * The second encoding `ks/smalld_cegar.py` hit its 7000 s limit in all three cases without a verdict. Its last
    logged rounds were 450, 850 and 850, each round slower than the last.
  * It never found a model satisfying all clauses, but it did not reach UNSAT either. So it neither confirms nor
    contradicts Theorem 5.10.
  * At d = 5, adding completion and span clauses lazily is slower than adding them all at once. So for d = 6 a
    hybrid is the better design: completion clauses static, span clauses lazy.

**Theorem 5.10a (computer-assisted).** No four-context KS set exists in dimension at most nine.
In any dimension, two support sizes at the same ray must sum to at least **ten**.

1. [Two-context coupling](ks/six_dense.md) shows that every support has at least three entries.
2. [Short chains of projection identities](ks/support3/README.md) exclude support three through dimension
   eight. The proof uses 21 integer certificates on grouped Gram matrices, with a standard-library checker.
3. At minimum support four each piece of a mixed basis has size at most d − 4, already impossible for d ≤ 5.
   In dimension six only 222 and 2211 can block. Both dense cases are UNSAT by
   [the SAT reduction](ks/six_dense.md) and [generator](ks/six_dense.py), with independent DRAT verification.
4. The [disjointness argument](ks/six_dense.md#a-complementary-bound-when-all-supports-are-large) shows
   that if each row has at most two zeros in d = 7 or 8, the mixed bases are disjoint and a colouring exists.
5. [Rotating a pair and classifying blocker intersections](ks/seven.md) forces one ray
   to have support four in two other bases in dimension seven.
6. [A local Gram matrix separation](ks/double4.md) rules out support pairs (4,4) and (3,5)
   in all dimensions. The integer check leaves twelve families for (4,4). The unused
   projections of three basis expansions are forced to be both orthogonal and
   nonorthogonal. This excludes dimension seven and gives a minimum sum of nine.
7. In dimension eight the [minimal blocker enumeration](ks/eight.md) uses steps 2 and 6.
   It exhausts the possible lists of independent blockers with no three disjoint,
   using rank and contact constraints. Every such list permits a colouring or violates
   a necessary condition for realization.
8. The [three-coordinate test](ks/three_chain.md) excludes (3,6) and
   (3,7). A [joint test for completing mixed bases](ks/four_five.md)
   excludes (4,5), giving the stated minimum sum of ten in every
   dimension. It uses the same contribution for each ray in every basis
   containing it, even for rays perpendicular to the root.
9. In dimension nine use the [shortest-list proof](ks/nine.md). For any
   three blockers, the rays used at least twice form an orthogonal set.
   If there were nine, the three blockers could be replaced by two.
   This restricts every stage of the enumeration. The cases where triples
   of labels are disjoint use a separate projector count. At seven rows,
   a crossing between two triples would require at least ten doubly used
   neighbours in three covers with room for at most three in each.
   Two integer Gram tests certify these incompatible bounds.
10. In dimension ten [one specified ray and two further bases](ks/hit/hidden.md)
    can be hit simultaneously. Keep the perpendicular rays in the full
    basis sums. This gives five further bases with the root chosen freely.
    There is also an [independent four-basis calculation](ks/ten_four.md)
    using a trace identity and 56 contact searches. Under minimum
    support six, [the common subspace of a triple](ks/ten_six.md)
    gives a geometric contradiction. Minimum support four or five
    remains open.
11. In dimension eleven [any five further bases can be hit](ks/hit/eleven/five.md).
    With the same geometric argument as in dimension ten this leaves
    minimum support four, five or six.

**A dimension-independent upper bound on the minimum support.**
If every ray sees at least two thirds of the rays of each other basis,
[the union admits a colouring](ks/two_thirds.md). Intersecting blockers have
many common rays. There are at most two classes of intersecting blockers.
At equality a failed extension would create an additional basis disjoint
from the blockers of both classes. This gives another proof of step 3
after the support reduction, without SAT.

**A second short support.** In any dimension a ray with just three contacts
in one other cover must have [at least eight in each of the remaining two](ks/three_chain.md)
in a KS union. The integer check treats an unbounded third support.

**Dimensions nine through eleven.** The [first-exchange argument](ks/support9/README.md),
[refinement of the chains](ks/support10/README.md) and
[analysis of the middle positions](ks/support11/README.md) give minimum support
at least four, using another 1, 22 and 25 integer certificates respectively.
Together with the [geometric reduction](ks/ten_six.md), this forces the
minimum to be **4 or 5** in dimension ten and **4, 5 or 6** in dimension eleven.

**A restriction using the zero-weight rays.** If the positive parts of the remaining
blockers lie in just two of the other covers and are [nested](ks/nested.md), there
is a colouring through the root whenever it has at most five contacts in the third.
This uses all the bases completing the positive parts. A [179-dimensional example](ks/chain29.md)
shows why retaining only the positive parts can lose this conclusion.

**Alphabet search, d = 6** (`ks/alphabet6.py`, `ks/ks4search.py`). All 1365 rays with entries in {0, 1, ω, ω²} and
their 1609 bases. Local search over 4-tuples of bases, counting all internal bases and KS colourings exactly by SAT:
the best unions contain 16 internal bases but still have ≥ 162 KS colourings.

### 5.4 Graph invariants: what they can and cannot exclude

Route A in graph language: the orthogonality graph G on |V| = 4d rays is four disjoint d-cliques with α(G) = 3.
This forces ϑ(G) = 4 (cover by 4 cliques, and every state sums to 4) and ϑ(Ḡ) = d (the rays are an orthonormal
representation of Ḡ in dimension d, and ϑ(G)ϑ(Ḡ) ≥ n). It also gives χ(G), χ_f(G) ≥ 4d/3 > d automatically.

**Counterexample to a purely graph-theoretic proof.** The GHZ exclusivity graph (complement of the Shrikhande
graph) has n = 16, four disjoint 4-cliques, α = 3, ϑ(G) = ϑ(Ḡ) = 4 and χ_f ≥ 16/3 > 4. So it meets every condition
for d = 4. Yet no four-context KS set exists in d = 4, since every KS set has ≥ 18 rays (Xu–Chen–Gühne).
The obstruction is the rank: the Gram matrix P must satisfy P² = 4P with identity blocks. ϑ(Ḡ) = d is only its SDP
relaxation. Rank-sensitive arguments (the trace identity behind d ≥ 19 in Route A, the 18-ray bound in Route B)
are needed.

**Can the orthogonality graph be strongly regular? Regular?**

Notation: G is the orthogonality graph of V = B₁ ⊔ … ⊔ B₄ (n = 4d), and H = Ḡ is the non-orthogonality graph
(4-partite, with the bases as parts). For every such V, ϑ(G) = 4 and ϑ(H) = d (see above). The bases are maximum cocliques
of H (α(H) = d), and ω(H) ≤ 4, with ω(H) = 4 exactly in Route B. For comparison:
* the paper's Theorem 3 says no strongly regular graph (SRG) hosts a three-context GHZ paradox;
* the four-context GHZ (Mermin) paradox *is* hosted by an SRG: G is the complement of the Shrikhande graph, (16, 9, 4, 6).

For KS sets the answer is negative.

**Theorem 5.11 (no strongly regular graph).** For four pairwise disjoint orthonormal bases whose orthogonality graph is
strongly regular, the union is KS-colourable. So the orthogonality graph of a four-context KS set is never an SRG
(equivalently, neither is H).

*Proof.* G is primitive: if G = 4K_d there are no cross orthogonalities, and if G is complete multipartite then H is a
union of cliques of size ≤ 4, whereas every ray has ≥ 2 non-orthogonal rays in each other basis. Let k > r > s be
its eigenvalues.
1. *Every K4 is a colouring.*
   * For an SRG, ϑ(G) equals the Hoffman bound −ns/(k − s), and ϑ(H) = n/ϑ(G) = 1 − k/s, the Delsarte clique bound
     of G. (The feasible point aI + bĀ and the dual point J + tA meet; `ks/srg_check.py` has the parameter checks.)
   * So −ns/(k − s) = 4 and 1 − k/s = d.
   * Every 4-coclique T of G (a K4 of H) attains Hoffman's bound, so 1_T − 𝟙/d is an s-eigenvector.
   * Every basis C ⊆ V, covering or internal, is a d-clique attaining Delsarte's bound, so 1_C − 𝟙/4 is an
     r-eigenvector.
   * These eigenspaces are orthogonal, so |C ∩ T| = 1. A K4 that meets every basis once is a KS colouring, so a KS
     set would have to be K4-free (Route A).
2. *Parameters.* A Delsarte clique has the property that every vertex outside it has the same number of neighbours
   in it. So every ray outside B_j is orthogonal to the same number e of its rays, with 1 ≤ e ≤ d − 2 by
   disjointness.
   * Hence k = d − 1 + 3e, r = d − 1 − e and s = −k/(d − 1) = −1 − 3e/(d − 1).
   * Since n = 4d ≢ 1 (mod 4), G is not a conference graph, so s is an integer: s ∈ {−2, −3}.
3. *s = −2.* Then d = 3e + 1. Integral multiplicities force e ∈ {1, 2, 5}, i.e. d ∈ {4, 7, 16}, but Route A needs
   d ≥ 20.
4. *s = −3.* Then H has the parameters (12t + 4, 3t + 3, 2, t + 1) of a GQ(3, t) collinearity graph, with d = 3t + 1.
   * Since λ_H = 2, the graph H[N(w)] is 2-regular for every ray w, i.e. a disjoint union of cycles.
   * The three remnants sum to 3 in state w, so ϑ(G_w) ≥ 3 for the orthogonality graph G_w on N(w).
   * ϑ of the complement of a union of cycles is the largest ϑ(C̄_m) over its components. That is 3 for m = 3, 2 for
     even m ≥ 4, and 1 + 1/cos(π/m) < 3 for odd m ≥ 5.
   * So H[N(w)] contains a triangle, i.e. w lies in a K4, contradicting step 1. ∎

* The Mermin GHZ graph is the t = 1 member of the s = −3 family: H is the Shrikhande graph, whose local graphs are
  6-cycles (ϑ = 2 < 3). This is why it cannot be completed to four bases of ℂ⁴ even though it passes all the global
  invariants above.
* The other (16, 6, 2, 2) graph is the rook graph L₂(4) with a Latin-square partition. There each of its 8 K4s meets
  each of its 24 candidate bases exactly once, as step 1 predicts (`ks/srg_check.log`).

**Theorem 5.12 (a vertex-transitive graph forces Route A).** If the orthogonality graph G is vertex-transitive, every K4
is a KS colouring. Here any graph automorphisms count, not only those induced by unitaries. So a four-context KS set
with vertex-transitive G is K4-free, with d ≥ 20 and all of Route A.

*Proof.* Average |gT ∩ C| over g ∈ Aut(G), for a K4 T and a basis C. The average is |T||C|/n = 1, and each term is
≤ 1 because gT is a coclique and C a clique of G. So every term is 1, including g = 1. ∎

* This is the combinatorial form of Corollary 5.7. It covers Cayley graphs and all symmetric constructions.
* A Route-B example therefore needs an orthogonality graph that is not vertex-transitive and not doubly Hoffman-tight
  (Proposition 5.13, part 3).

**Proposition 5.13 (regular graphs are allowed, with spectral conditions).** Regularity is not excluded: covariant
constructions give regular graphs, and so do the four product bases of the Mermin star. If H is D-regular, i.e. every
ray is non-orthogonal to D rays:
1. λ_min(H) ≤ −D/3, from ϑ(H) = d ≤ −n λ_min/(D − λ_min). Equality holds iff the bases are Hoffman cocliques of H, and
   then every ray meets exactly D/3 rays of each other basis.
2. λ_min(G) ≤ −k_G/(d − 1), equivalently λ₂(H) ≥ (3d − D)/(d − 1), from ϑ(G) = 4 ≤ Hoffman's bound.
3. If both are equalities, every K4 meets every basis exactly once. The argument is step 1 of Theorem 5.11, with the
   eigenspaces E_{λmin(G)}(G) and E_{−1−λmin(H)}(G). So Route B is impossible there.
4. *Flat* configurations are those in which every nonzero overlap between different bases has modulus 1/√m, i.e. the
   transition matrices are scaled weighing matrices.
   * They are D-regular with D = 3m and λ_min(H) = −m, because the Gram matrix of the projectors, I + A_H/m, is PSD
     and singular.
   * In Route A they need m ≥ 11 (D ≥ 31, Corollary 1.18).
   * Every non-orthogonal pair then has between 2√m and m − √m common non-orthogonal rays, by the three-way split in
     the proof of Lemma 5.9.

* Check (`ks/srg_check.py`): the four Mermin product bases (d = 8) are flat and 12-regular. They have
  λ_min(H) = −4 = −D/3 (equality in 1) and λ₂(H) = 4 > 1.71 (strict in 2), and they are colourable (Theorem 5.8).
* In Route A every local graph H[N(w)] is a three-context GHZ graph.
  * By the paper's Theorem 3 it is not strongly regular.
  * Since ϑ(complement) ≤ χ_f, it cannot be triangle-free with maximum degree ≤ 3, because such graphs have
    χ_f ≤ 14/5 (Dvořák–Sereni–Volec).
  * So in Route A every ray w has a non-orthogonal neighbour a with at least 4 common non-orthogonal rays, and H
    cannot be edge-regular with λ_H ≤ 3.
  * With Theorem 5.12, a vertex-transitive edge-regular H with λ_H ≤ 3 is impossible outright.
* **Consequence for searches.**
  * Route A searches may stay inside regular or vertex-transitive graphs. These must satisfy the inequalities of
    Proposition 5.13, d ≥ 20, D ≥ 31 with ≥ 9 per basis, and GHZ local graphs.
  * Route B searches must leave the vertex-transitive and strongly regular worlds altogether.

#### Comparing rank to the dimension required by a KS proof

The [graph bounds and proofs](ks/dimension_bounds.md) give an upper bound on the dimension of a KS
realization and lower bounds on the dimension required by the orthogonalities. Weighting internal cliques together with covers in a
local theta test recovers both integer minima below, 10 and 18. An independent proof uses common-state
equations to give D/r ≥ 9 and 35/4 at the level of 32 groups, and short trace identities exclude equality
at 9 for the first graph. The H33 completion shows why χ_f cannot be used directly as a
quantum lower bound even for four disjoint covers. Run `python ks/dimension_bounds.py` for the integer checks.

A [linear proof using common neighbours](ks/pair_cover.md) also recovers
both minima. For projections of rank r, adding 26 or 20 inequalities gives
D/r ≥ 190/21 or 196/11, respectively. All coefficients can be checked by
integer addition with `python ks/pair_cover.py`. For complete covers, the
same idea generalizes the overlap cap of Lemma 5.9. If no transversal
through a pair hits k further bases missing both, their overlap modulus
is at most (k+1)/(k+3).

For larger examples, [sharing projector products between roots](ks/dimension_paths.md)
gives quantitative dimension lower bounds on all ten index-four patterns. For p = 97
the required dimension for rays is at least **113**, although each neighbourhood
separately saturates every proposed basis. The same test takes arbitrary graphs as
input. Run `python ks/dimension_paths.py` to check the ten integer certificates.

#### Route B graphs with every transversal blocked

Two graphs pass both theta tests, have a K4 through every vertex, and block **every** K4.
Neither admits a ray realization in the indicated dimension, even allowing additional orthogonalities.
Here H records allowed nonorthogonal pairs, G = complement(H), and a *basis* in the graph means a d-clique of G.
The four covers partition the vertices. The bases column counts the covers as well as all internal bases.

| d | vertices | edges of H | bases | blockers | K4s in H | unblocked | χ_f(G) | χ(G) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 32 | 216 | 12 | 4 | 88 | 0 | 28/3 | 10 |
| 16 | 64 | 860 | 10 | 6 | 3,440 | 0 | 18 | 18 |

**Construction and exact checks.** Start with two disjoint Shrikhande graphs on ℤ₄², with differences
±(1,0), ±(0,1), ±(1,1). The four covers group vertices by the two coordinate parities across both layers.
Add edges between different covers as specified in [`ks/route_b_examples.py`](ks/route_b_examples.py).
For d = 8 all 120 added edges run between layers. For d = 16 first add 119 edges, then replace each of the
32 vertices by two independent clones in H and each edge by all four edges between the corresponding groups.
Use labels `kxy` at d = 8 and `xyk` at d = 16, where k is the layer and x,y are the coordinates.

Each Shrikhande layer has independence number four. Hence a basis takes four vertices from each layer
before cloning. After cloning it must take both clones of each of those eight vertices. A K4 takes at most
one clone from each group, so the 215 K4s before cloning give 215 · 2⁴ = 3,440 afterwards.
The checker enumerates these sets and verifies the table, including rational primal and dual certificates
for χ_f(G) and explicit colourings. Run `python ks/route_b_examples.py` with standard Python.

**Theta values.** A K4 and the four covers give 4 = α(G) ≤ ϑ(G) ≤ χ(H) = 4. Every neighbourhood in H
likewise contains a triangle and has a three-colouring, so its complement has theta three.
For the other direction let A be the adjacency matrix of the two original layers before adding edges.
Each layer has degree six and its adjacency S satisfies S² = 4I + 2J, so J − 4A has largest eigenvalue eight.
For any trace-one feasible X in the theta SDP for H, tr(AX) = 0. Thus tr(JX) ≤ 8 before cloning.
Tensoring J − 4A with the 2 × 2 all-ones matrix gives the bound 16 after cloning. A cover attains the
bound in each case, so ω(G) = α(H) = ϑ(H) = d.

**d = 8. Test the internal bases too.** Four internal bases use two covers each and meet every K4.
The other four have shape 4+2+2 and each blocks 26 K4s. Of the 88 K4s, 80 miss one basis and eight miss
three. For example, `{000,001,110,111}` misses `{002,010,022,030,100,102,121,123}`.

The graph passes the structural checks of §5.3, including the support tests through the four covers.
Yet expanding an inner product through *any* basis D forces x ⊥ y if x,y lie outside D and have
no common H-neighbour in D. Apply this to x = `010`. Its only possible neighbours in the basis
`{001,003,020,022,100,112,120,132}` are `003,020,120`. The two bases below eliminate all three.

| y | Basis D with no common neighbour of x and y |
|---|---|
| `003` | `{002,011,020,033,102,111,120,133}` |
| `020` or `120` | `{003,011,023,031,110,112,131,133}` |

Thus `010` would be orthogonal to an entire basis.

**d = 16. Compare two sums of basis probabilities.** Five blockers have shape 8+4+4 and one has
shape 4+4+4+4. Of the 3,440 K4s, 1,840 miss one blocker and 1,600 miss three. The support tests
now pass through **all ten bases**. Every edge outside a basis has a common neighbour in that basis,
and a nonedge never has exactly one, since common neighbours come in clone pairs.

Take either clone of `100` as the state. Let p(v) be the total Born probability of the two clones
in group v. Each row below has total probability one on its listed support. A group label in a
basis stands for both clones.

| Basis | Allowed support in the state |
|---|---|
| Cover of parity (0,0) | `000 021 200` |
| Cover of parity (1,1) | `110 111 130 310 330 331` |
| `000 111 120 131 200 301 320 321` | `000 111 200` |
| `021 101 110 130 221 300 301 320` | `021 110 130` |

Subtracting the last two sums from the first two gives p(310) + p(330) + p(331) = 0.
In particular, every clone of `100` is orthogonal to every clone of `310`.

Even this one forced group orthogonality suffices. Delete the edge `100–310` from the 32-group graph.
In each round delete simultaneously every remaining edge whose endpoints have no common neighbour
in some original basis containing neither endpoint. Each deletion is valid for all four clone pairs
by the same basis expansion as at d = 8. The original bases remain bases as orthogonalities are added.
The nine rounds delete 2, 7, 13, 21, 37, 44, 48, 36 and 6 edges, exhausting all 214 remaining edges.
This contradicts completeness of the covers.

**Exact dimensions.** The [orthogonal-rank calculation](ks/orthogonal_rank.md) gives
minimum complex and real dimensions **10 and 18** respectively for the two prescribed
graphs, with further orthogonalities and coincident nonadjacent labels allowed. The
same calculation is sharp at every common projection rank. With r clones of each
of the 32 groups the minima are **⌈28r/3⌉ and 9r**. Thus even allowing higher-rank
outcomes leaves a strict dimension gap. The lower bounds combine the Gram matrices
of projector products with projections onto the complements of eight-group cliques.
Run `python ks/route_b_exact.py` to check the integer cancellations and matching
colourings. The same note gives the exact dimension ⌈16t/3⌉ for every t-fold
Shrikhande example of §5.9.

### 5.5 Route A: the combinatorial skeleton

**Conditions** (`ks/skeleton_sat.py`, checker `ks/skeleton_check.py`). Necessary conditions
on the 4-partite non-orthogonality graph of four complete bases, all proved from completeness alone:
* (K4) no transversal 4-clique;
* (C2) a ~ b ⇒ a, b have a common neighbour in each other basis (⟨a|b⟩ = Σ_c ⟨a|c⟩⟨c|b⟩);
* (C4) a ⊥ b ⇒ a, b have 0 or ≥ 2 common neighbours in each other basis (the zero-pattern condition of unitaries);
* (DEG) ≥ 3 neighbours in each other basis and ≥ 28 in total (the bounds available when the encoding was
  written; Lemma 5.9 and Corollary 1.18 now give ≥ 9 and ≥ 31);
* (TRI) each triple of bases has a triangle (Re tr U₁₂U₂₃U₃₁ = d).
With sound symmetry breaking (double-lex on the B₁–B₂ block, column-lex on B₂–B₃ and B₃–B₄):
* d = 4, 5: **UNSAT** (instant). d = 6: **SAT**, a perfectly regular skeleton (4 neighbours per other basis).
* With the full requirement n ≥ 28: d = 10 **UNSAT**; d = 17 **undecided** (CaDiCaL, 14000 s, no verdict). Both are
  now superseded: Corollary 1.18 gives d ≥ 20, and (DEG) can be raised to ≥ 31 in total, with ≥ 12 in
  the other two bases whenever one basis contributes exactly 9 (Theorem 1.2).
* So these combinatorial conditions alone are insufficient to establish realizability. Since d ≥ 20,
  the content is in θ(H̄_w) = 3 for every neighbourhood. Section 5.9 certifies that the reproduced d = 6 skeleton
  fails this test, and supplies a d = 20 example passing the updated size bounds that still fails it.

### 5.6 Route A: symmetric families (four-partite Cayley graphs)

Idea: construct symmetric K4-free four-partite graphs H and ask whether they are non-orthogonality graphs of four
bases. An earlier unstructured search gave no hint of a solution: `search/k4opt.py` minimizes
`Σ_{4-tuples} Π_{pairs} |<v_a|v_b>|²` over four real orthonormal bases (D = 8, 12, 17, 20, 24, two random starts
each), and the minimum stays at 37–50% of the Haar-random value. The landscape is highly non-convex and any solution
is non-generic, so this is weak evidence only.

**The colouring step is automatic.** Take the colour classes to be the four bases. A 0-1 colouring of the
complement (the orthogonality graph) needs one ray per basis, pairwise non-orthogonal, which is a K4 in H. So
every K4-free H gives a non-colourable complement, and the SAT check below confirms this on every candidate.
* Complete classes lose nothing (Corollary 5.3).
* The whole question is therefore **realizability** (Route A). It needs d ≥ 21 (§5.9), and the
  neighbourhood of every ray must be a three-context GHZ graph with ϑ = 3.

**Families.** Four-partite Cayley graphs: Γ a group of order d, (k, g) ~ (l, h) iff g⁻¹h ∈ S_kl.
* These are exactly the non-orthogonality graphs of four bases on which Γ acts regularly.
* By Corollary 5.7 any four-context KS set with such a symmetry is K4-free. So "UNSAT for Γ" means that **no
  four-context KS set of either route has a symmetry group acting regularly on all four bases with that Γ**.
* Two families are searched:
  * **multiplier family:** Γ = Z_p and every S_kl a union of orbits of the e-th powers in Z_p^*;
  * **group family:** all Cayley graphs over each group of order 18–40 in `ks/groups.py` (every abelian
    group, dihedral, dicyclic and metacyclic groups, a few products; complete for orders 18–23).

**Method** (`ks/cayley4.py`): SAT over the connection sets with every necessary condition we have:
* (K4) no transversal K4;
* (DEG) ≥ 9 neighbours per basis (Lemma 5.9), ≥ 30 in total (Corollary 1.3; now ≥ 31, Corollary 1.18), and the Theorem 1.2 refinement;
* (C2) and (C4), including (C4) for pairs inside one basis;
* (TRI) every three bases contain a triangle;
* normalisation (group family only, see the results below), and lex-leader symmetry breaking.

New sound pruning — **quotient constraints**. A homomorphism Γ → Z_m maps every neighbourhood homomorphically into
the neighbourhood of a residue pattern. If that pattern neighbourhood is bipartite, ϑ = 2 < 3, so such patterns are
forbidden for m = 2, 3. These were the dominant failure: without them, every model over Z₁₈ and Z₃×Z₆ had all four
neighbourhoods bipartite, because each S_kl avoided a whole coset mod 3.

CEGAR on the local GHZ condition: an SDP computes ϑ(N̄(v)) for one vertex per basis. A failure is blocked by "N(v)
gains a vertex or an edge"; a bipartite N(v) is blocked by "an edge inside one side". Candidates passing all four
checks get:
* a brute-force recheck of every condition;
* the 0-1 colouring of the complement (SAT);
* a Douglas–Rachford realizability test on the 4d × 4d Gram matrix, which must be 4 × a rank-d projector with the
  prescribed zeros.

**Validation.**
* The SAT encoding agrees with an independent brute-force checker:
  * every model passes the checker;
  * on random assignments over D₁₈ and Z₃⋊Z₆ the solver and checker give the same verdict (40/40);
  * the orbit version agrees on 30/30 random invariant assignments over Z₃₁;
  * it reproduces an exhaustive enumeration of the cyclotomic family (`ks/cyclo4.py`, without the normalisation: no
    survivor for e = 2 and any prime 19 ≤ p ≤ 151, `ks/cayley4_mult/cyclo4_e2.log`; an earlier check with the
    normalisation covered e = 3, p ≤ 73).
* Realizability controls:
  * four bases of ℂ²⁰ with a planted zero pattern (31% zeros) are recovered to residual 2·10⁻¹²;
  * an impossible pattern stays at residual 1.18.

**Results** (`ks/cayley4_run.py`; logs `ks/cayley4.log`, `ks/cayley4_results.jsonl`, `ks/cayley4_mult/summary.txt`).
* **Multiplier family**, primes 19 ≤ p ≤ 151 with orbit size h = (p − 1)/e ≥ 3, 600–900 s per instance.
  * **UNSAT: 56 instances.** e = 2 and e = 3 for every prime in this range (29 + 14 instances); e = 4: p = 29, 37,
    41, 101, 109, 149; e = 5: p = 31, 41; e = 6: p = 19, 67, 79, 97; e = 7: p = 29.
  * Meaning of UNSAT: for these (p, e) no four-context KS set has a non-orthogonality graph on which the affine group
    {x ↦ mx + t : m ∈ H_e, t ∈ Z_p} acts on every basis (H_e = the e-th powers in Z_p^*).
  * 15 of the 56 needed the ϑ-CEGAR (up to 107 rejected graphs, for p = 41, e = 4). The largest blocked ϑ was 2.966
    (p = 89, e = 4), and 2.922 within the UNSAT instances. The 10⁻⁶ threshold is far away, so the blocks are not a
    solver-precision artefact.
  * Undecided: 21 instances (e = 4: p = 53, 61, 73, 89, 97, 113, 137; e = 5: p = 61, 131, 151; e = 6: p = 31, 37,
    43, 73, 109, 139, 151; e = 7: p = 43, 71; e = 8: p = 97, 137). The instance (151, 10) and the 29 instances with
    h = 2 were not run.
  * For e = 2 the obstruction is pure combinatorics of quadratic residues: in the brute-force check every member fails
    (DEG) or contains a transversal K4. Theorem 5.15 (§5.7) proves this for every p.
  * A first run also imposed the normalisation e ∈ S_3k on this family. That is not without loss of generality here:
    x ↦ mx fixes 0 in every basis and does not commute with translating one basis. The verdicts above come from the
    corrected run; the encoder and `ks/cyclo4.py` now use all four bases in the lex-leader clauses instead. For the
    group family the normalisation is a right translation, which commutes with Γ, so it stays.
* **Group family**, orders 18–24, 1800 s per group: nothing decided.
  * Z₁₈ and Z₃×Z₆: no model at all. With the quotient constraints the solver no longer finds the bipartite blow-ups
    mod 3, and finds nothing else.
  * D₁₈ (32 models), Dih(Z₃×Z₃) (149 models), Z₃⋊Z₆ (23 models): in every model all four neighbourhoods were
    bipartite (ϑ = 2), although none is forced to be by a quotient pattern (those are excluded).
  * Z₁₉ and Z₂₀: no model found. The other 23 groups of orders 20–24 were not reached.
* Overall 3217 models were examined, and 11 802 ϑ-blocks and 939 bipartite blocks were learned. Apart from the
  candidate below, no graph passed the local GHZ test, so the colouring and realizability stages were never reached.

**A candidate: p = 137, e = 4.** The undecided instance (137, 4) produced the first graph, in either family, that
passes every test we have.
* Connection sets: S₀₁ = S₂₃ = H₄ (the fourth powers) and S₀₂ = S₀₃ = S₁₂ = S₁₃ = 3H₄. Each has 34 elements and is
  symmetric (−1 ∈ H₄ since p ≡ 1 mod 8).
* Checks (`ks/cayley4_candidate_p137.json`):
  * (K4), (DEG), (C2), (C4) and (TRI) hold (brute-force recheck);
  * every neighbourhood is a 102-vertex, 12-regular, triangle-free, non-bipartite three-partite graph with
    ϑ = 3.000000000000 (Clarabel at tolerance 10⁻¹²). By the criterion in the notation section these are
    three-context GHZ graphs (new ones, tri-Cayley over H₄ ≅ Z₃₄);
  * the complement is not 0-1 colourable, as it must be;
  * global invariants (§5.4): ϑ(G) = 4 and ϑ(H) = 137 = d; the graph is vertex-transitive (D₄ permutes the
    bases);
  * Proposition 5.13: H is 102-regular with λ_min(H) = −34 = −D/3 (equality, multiplicity 3) and
    λ₂(H) = 12.76 ≥ 2.27. This is the spectral signature of a *flat* configuration with m = 34, i.e. transition
    matrices that are complex weighing matrices W(137, 34);
  * every non-orthogonal pair has exactly 6 + 6 common non-orthogonal rays, just above the flat bound √34 = 5.83 per
    basis.
* The [four-projector calculation](ks/multiplier_moments.md) excludes realizability in ℂ¹³⁷ (548 rays). Earlier observations follow.
  * Douglas–Rachford on the 548 × 548 Gram matrix (`cayley4.realize` projections) does not converge. From four
    random starts (two run to 3000 iterations, two to 900) it plateaus at residual ≈ 15.7. With the overlaps forced
    flat (modulus 1/√34 on the pattern), two runs of 2000 iterations plateau at ≈ 27.3. A d = 137 control with a
    known solution and this sparsity is not available, so this is evidence, not proof.
  * A realization on which Z₁₃₇ acts by unitaries would need a function supported on a coset of H₄ with a flat
    Fourier transform. Alternating projections from 200 starts stay at rms deviation 0.11 from flat, so numerically
    there is no such symmetric realization.
  * Parameter count: with basis 3 fixed, three unitaries (3p² = 56 307 real parameters) must satisfy
    12p(p − 34) = 169 332 real zero conditions. Only special algebraic structure could beat that.
  * A rigid feature to exploit: (0, x) and (1, x) are orthogonal but have the same 34 + 34 neighbours in bases 2
    and 3. So for every x the spans of {(2, x + 3H₄)} and {(3, x + 3H₄)}, both 34-dimensional, meet in at least 2
    dimensions; likewise for bases 0, 1 with (2, x), (3, x).
* None of these points is evidence against realizability (§5.8): DR also stalls on a realizable control, the
  covariant case is special, and the parameter count also fails for the realizable control. The proof uses the shared moments.

**The candidate is one member of a family.** I scanned every pattern in which each S_kl is a single class of index 4
(4⁶ patterns, up to multiplying by a generator) for the primes p ≡ 1 mod 4 with 41 ≤ p ≤ 229, through (DEG), (K4),
(C2), (C4), (TRI) and ϑ = 3 at all four bases (`ks/cayley4_mult/siblings_e4.py`, log `siblings_e4.log`). Survivors,
up to basis permutations and multipliers:

| p | rays | pattern (classes of S₀₁, S₀₂, S₀₃, S₁₂, S₁₃, S₂₃) | neighbourhood N(v) | common nbrs of a non-orth. pair | √h | Douglas–Rachford |
|---|---|---|---|---|---|---|
| 97 | 388 | 0, 1, 2, 2, 3, 0 | 72 vertices, 10-regular | 5 + 5 | 4.90 | no convergence (≈ 13.3; flat ≈ 22.9) |
| 137 | 548 | 0, 0, 3, 3, 0, 0 (a perfect matching gets one class) | 102, 12-regular | 6 + 6 | 5.83 | no convergence (≈ 15.7; flat ≈ 27.3) |
| 157 | 628 | 0, 1, 2, 0, 3, 1 | 117, 14-regular | 7 + 7 | 6.24 | not run |
| 173 | 692 | 0, 0, 0, 1, 3, 1 | 129, degrees 15–18 | 9 + 9 or 9 + 6 | 6.56 | not run; **no flat realization** (6 < √43) |
| 193 | 772 | 0, 0, 0, 2, 3, 3 | 144, degrees 16–19 | 11 + 8 or 8 + 8 | 6.93 | not run |
| 193 | 772 | 0, 0, 3, 3, 0, 0 (same shape as 137) | 144, 16-regular | 8 + 8 | 6.93 | not run |

* Class i is g^i H₄ for the smallest primitive root g (`cyclo4.classes`); h = (p − 1)/4.
* There are no survivors at p = 41, 53, 61, 73, 89, 101, 109, 113, 149, 181, 197, 229: most patterns contain a K4,
  and the rest fail ϑ = 3. p = 233 and 241 were not scanned.
* Every member was re-verified independently (`ks/cayley4_candidate_p*.json`):
  * the conditions hold by brute force, and the complement is not 0-1 colourable;
  * all four neighbourhoods have ϑ = 3 to 10⁻¹¹, so they are three-context GHZ graphs;
  * H is D-regular with D = 3h and λ_min(H) = −h = −D/3, the flat signature of Proposition 5.13, and λ₂(H) is well
    above its bound;
  * so a(I + A_H/h) is a feasible point with value 4, and ϑ(G) = 4 for every member.
* The last two columns test flat realizations, where every nonzero overlap has modulus 1/√h. A non-orthogonal pair
  with t common neighbours in some basis needs t ≥ √h. At p = 97, 137 and 157 this holds only just: t unit phases
  must sum to modulus √h, just below t.

These graphs pass every local and global test used in this scan. The scan is completed for every p in §5.7, where
the all-fourth-powers pattern adds members at p = 281, 337, 353 and 457. The near-tightness of the flat bound
suggests looking first at flat realizations, i.e. complex weighing matrices W(p, h) with cyclotomic support; §5.7
excludes them at p = 97 and 173. The Douglas–Rachford column says nothing either way, since DR also stalls on a
planted realizable control. Proposition 5.21 (§5.11) later excludes the exact p = 97 support.

**What the runs show.**
* Every other graph the solver produced, in both families, failed at a single ray: its neighbourhood was bipartite or
  had ϑ < 3. The local GHZ condition is what kills these symmetric families.
* The decided instances are the ones with few orbits. For small orbits and for the group family the SAT search itself
  is the bottleneck (no model in 30 min for Z₁₈ or Z₃×Z₆).
* All of this is computer-assisted without certificates: no DRAT proofs yet, and the ϑ-blocks rest on floating-point
  SDP values (with margin ≥ 0.03).

### 5.7 Route A: multiplier families, no quadratic or cubic examples, a finite quartic list

F(p, e) is the multiplier family of §5.6:
* four-partite Cayley skeletons over Z_p, (k, x) ~ (l, y) iff y − x ∈ S_kl, with S_lk = −S_kl;
* every S_kl is a union of classes C_j = g^j H_e (H_e the e-th powers in Z_p^*, j ∈ Z_e), possibly with 0.

Equivalently, the affine group {x ↦ mx + t : m ∈ H_e} acts on all four bases. A four-context KS set with such a
graph is K4-free (Corollary 5.7), so Route A applies: d = p ≥ 18 and |S_kl| ≥ 9 (Lemma 5.9). In particular every S_kl
contains a whole class once (p − 1)/e ≥ 9, and always for e ≤ 2.

**Lemma 5.14 (cyclotomic extension property).** Let a_1, …, a_m ∈ F_p be distinct, m ≤ 3, and j_1, …, j_m ∈ Z_e. The
number N of x ∉ {a_i} with x − a_i ∈ C_{j_i} for all i satisfies

    N ≥ (p − 3e² − (e − 1)²(2e + 1)√p) / e³        (m = 3),

and N > 0 already for smaller p when m ≤ 2. For e = 2 the sharper bound N ≥ (p − 15 − 2√p)/8 holds, positive for
p > 25.

*Proof.* Write 1_{C_j}(y) = (1/e) Σ_r ψ^r(y) ψ^{−r}(g^j), with ψ a character of order e, and expand the product.
The trivial term gives p − m. A term with s ≥ 1 nontrivial factors is a character sum of a polynomial with s distinct
roots, each of multiplicity < e:
* it vanishes for s = 1;
* it has modulus ≤ √p for s = 2;
* it has modulus ≤ 2√p for s = 3 (Weil);
* the excluded points x = a_i change each term by at most 1 per point.

For e = 2, Σ_x χ((x − a)(x − b)) = −1 exactly, which gives the sharper bound. ∎

**Theorem 5.15 (no quadratic-residue symmetry).** For no prime p does a four-context KS set have its
non-orthogonality graph in F(p, 2).

*Proof.* d ≥ 18 excludes p ≤ 17, so let p ≥ 19. Each S_kl contains a class, QR or QNR. A transversal K4 through
(3, 0) is a triple
* a ∈ S_30, b ∈ S_31, c ∈ S_32, with
* b − a ∈ S_01, c − a ∈ S_02 and c − b ∈ S_12.

Choose a in its class. Choose b with b ∈ S_31 and b − a ∈ S_01, which is Lemma 5.14 with m = 2. Choose c, which is
m = 3 and needs p > 25. So for p ≥ 29 every member has a transversal K4 and is not K4-free. For p = 19 and 23 the
exhaustive scan (`ks/multiplier_classify.py 2`) finds a K4 in every single-class pattern, hence in every member. ∎

**Proposition 5.16 (multiplier families are finite).** For every e, a member of F(p, e) satisfying (DEG) can be K4-free
only if p − (e − 1)²(2e + 1)√p − 3e² ≤ 0, that is, p < p₀(e):

| e | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|
| p₀(e) | 46 | 838 | 6657 | 31126 | 105841 |

Same proof as Theorem 5.15. Union patterns contain single-class patterns, so a single-class scan up to p₀(e) is
complete.

**Complete scans** (`ks/multiplier_classify.py`). These list the single-class patterns without a transversal K4,
up to multiplying by a generator:
* **e = 2:** only p ≤ 17 (excluded by d ≥ 18). This gives Theorem 5.15 a second time, by exhaustion.
* **e = 3:** p = 19, 31, 37, 43, and at p = 61, 67, 79, 127 only the pattern S_kl = H₃ for all pairs. There are none
  for 128 ≤ p ≤ 838.
  * Every instance (p, 3) with 19 ≤ p ≤ 151 is UNSAT in the corrected multiplier run (§5.6).
  * **Corollary 5.17: no four-context KS set has its graph in F(p, 3), for any p.** This is computer-assisted: it
    relies on the uncertified SAT verdicts for p ≤ 151.
* **e = 4:** many patterns for p ≤ 193; at p = 233, 281, 313, 337, 353, 457 exactly one, S_kl = H₄ for all pairs;
  none for 458 ≤ p ≤ 6657.
  * Of these, the patterns that also pass (C2), (C4), (TRI), (DEG) and ϑ = 3 at all four bases are the six of §5.6
    and the all-H₄ pattern at p = 281, 337, 353 and 457.
  * The all-H₄ pattern fails at p = 233 (ϑ = 2.653) and at p = 313 (ϑ = 2.918).
  * ϑ comes from the h 3×3 blocks of `search/ftheta.py`: a neighbourhood is a tri-Cayley graph over H₄ ≅ Z_h.
* **e = 4, unions.** A union pattern is K4-free only if every single-class choice inside it is, so its class sets
  form a box inside the K4-free set. Enumerating all boxes, with or without 0 in each S_kl
  (`multiplier_classify.py unions`):
  * at p = 29, 137 and 233–457, nothing passes beyond the single-class patterns above;
  * at the other primes up to 173, the boxes leave 1275 multi-class patterns (some with 0) that pass the exact
    checks: 36 at p = 37, 399 at 41, 372 at 53, 186 at 61, 189 at 73, 45 at 89, 24 at 97, 18 at 113 and 6 at 173.
  * **Every one of them fails ϑ = 3** at some basis. The test is the orbit-reduced `theta_orbits`: free H₄-orbits
    are circulant blocks, 0 is a fixed point, and it was checked against the dense SDP. At p = 37 and 41 this agrees
    with the SAT verdicts.

**Theorem 5.18 (computer-assisted). F(p, 4) has exactly ten skeletons, up to isomorphism, that pass the combinatorial and theta tests of this census:** p = 97, 137, 157, 173, 193 (two), 281, 337, 353 and 457. The exact conditions are decided
exactly; ϑ = 3 is a numerical SDP value. The all-H₄ members are the most symmetric possible: all four bases are
equivalent under graph automorphisms.

**Beyond e = 4: more graphs pass the earlier tests** (logs in `ks/multiplier_runs/`). Isomorphism is basis
permutations together with multiplying by a generator.
* **e = 5.** The single-class scan is complete up to p₀ = 31126; K4-free patterns end at p = 941.
  * Single-class survivors of every condition: **ten classes**, at p = 191, 211 (two), 241, 251 and 281, and the
    all-H₅ pattern at p = 631, 701, 761 and 941.
  * Union patterns add more. Each is a single-class pattern with one or two connection sets enlarged to two classes:
    p = 131 (two classes), 151, 191, 211 (two), 241, 251 and 271 (one each). At p = 131, 151 and 271 no single-class
    pattern survives.
  * No union pattern passes at p = 61, 71, 101 or 181. At p = 31 and 41 only unions can meet (DEG), and both are
    UNSAT in the corrected SAT run. **So the e = 5 list is complete: 10 single-class and 9 union-type skeletons,
    19 in all.**
* **e = 6.** The single-class scan is complete up to p₀ = 105841; K4-free patterns end at p = 3457.
  * Single-class survivors: **76 classes** over 42 primes from 223 to 3457. For p ≥ 769 there is one per prime.
  * Union patterns at p ≥ 283 add 35 classes over 13 primes from 307 to 661.
  * The original search left unions for p < 283 unfinished. The new enumeration in Theorem 5.18b
    includes those primes and excludes every union pattern with actual multiplier support.
* So the multiplier families are empty for e ≤ 3, give ten skeletons for e = 4, and grow with e. All of these pass
  the earlier screens used for the census. Proposition 5.21 shows that these conditions are insufficient for exact-support realizability.

**Theorem 5.18a (computer-assisted). No four-cover KS graph belongs to F(p,e) with e ≤ 5.**
This holds for every prime p and includes unions of classes with or without zero.
The [full proof and reproduction commands](ks/multiplier_theorem.md) use a fresh enumeration
through the integer bounds of Proposition 5.16. It leaves 15, 151 and 692 support patterns at
indices 3, 4 and 5 respectively. Integer neighbourhood certificates exclude 829 of these 858.
The [remaining 29 certificates](ks/multiplier_moments.md) couple the neighbourhoods by sharing
real traces of projector products. In particular these 29 graphs still fail if more zeros
are allowed. The enumeration requires the actual graph to have the multiplier symmetry.
No unitary implementation of the graph automorphisms is assumed.

**Theorem 5.18b (computer-assisted).** Suppose the graph H of allowed nonorthogonalities is
K4-free and belongs to F(p,e). If e ≤ 5, then **ξℂ(H̄) ≥ p + 1**, including when the actual
overlaps break the multiplier symmetry. At e = 6 the same holds unless H contains one of the
[six remaining patterns](ks/index6/README.md) up to relabelling. The [proof for allowed supports](ks/multiplier_templates.md)
accounts for 55,113 patterns. For actual supports, the 6,770 index-six cases reduce to just two
families, listed in part-pair order 01, 02, 03, 12, 13, 23. Write K for the sixth powers and g
for the least primitive root.

| Six sets of differences | Remaining primes |
|---|---|
| K, g²K, g⁴K, g⁴K, g²K, K | 1033, 1297 |
| K, K, K, K, K, K | 2089, 2281, 2341, 3457 |

The [fifth-order certificates](ks/multiplier_fifth.md) exclude the first pattern at 601
and the second at 1801 and 1933. All verdicts use exact checks. The unexcluded graphs
have no known realization.

**Earlier realizability searches.** The calculations below predate Theorems 5.18a and 5.18b.

**Realizability: calibration first** (`ks/realize_search.py`).
* The control is four bases of (ℂ²)⁶, basis k a Hadamard on a set Q_k of qubits with |Q_k Δ Q_l| = 4. It has
  d = 64 and density 1/4, the same density as the candidates, and is flat with h = 16. Results on it:
  * Douglas–Rachford and RRR (β = 0.5) stall at residual 2.35 and 2.85. **So the DR failures in §5.6 carry no
    information.**
  * A flat-phase search solves it in one start. That search minimises ‖S² − 2√h S − 3h I‖² over the edge phases of
    S with L-BFGS; G = I + S/√h is the Gram matrix of four bases iff S² = 2√h S + 3h I.
  * A general search solves it in 17 of 40 starts. Here bases 0–2 are free matrices, basis 3 is the standard basis,
    and L-BFGS minimises the orthonormality error plus the forbidden overlaps. The failed starts end at objective
    1–3.4.
* On the candidates, every start of every search stalls far from zero, with a tiny spread across starts. Logs are
  in `ks/realize_runs/`. (§5.8: the control is a flat product configuration, so this calibration says little
  about non-flat realizations of 388+ rays, and a small spread is also what a symmetric landscape gives. This is weak
  evidence, not a sign of an obstruction.)

| candidate | flat search: starts, ‖G² − 4G‖ best–worst | general search: starts, objective best (median) |
|---|---|---|
| e = 4, p = 97 | 30, 53.39–53.57 | 735, 58.98 (60.37) |
| e = 4, p = 137 | 30, 63.95–64.26 | 150, 81.87 (84.15) |
| e = 4, p = 157 | 10, 69.09–69.17 | 40, 96.92 (97.81) |
| e = 4, p = 193 (matching shape) | 8, 77.06–77.20 | 30, 119.0 (120.1) |
| e = 4, p = 193 (other) | 8, 76.48–76.64 | — |
| e = 4, p = 281 (all-H₄) | 3, 90.33–90.38 | — |
| e = 5, p = 191 | (no flat realization) | 40, 117.9 (120.0) |
| e = 5, p = 211 | (no flat realization) | 40, 135.5 (136.9) |
| control (d = 64) | 1, 0 (solved) | 40, 5.6·10⁻¹⁶ (17 of 40 solved; failures 1–3.4) |

**Proposition 5.19 (no flat realization at p = 97 or 173).** Neither member has four bases in which every nonzero
overlap between different bases has modulus 1/√h.

*Proof.* For p = 173, some non-orthogonal pairs have only t = 6 common neighbours in a basis. Flatness needs
t/h ≥ 1/√h, i.e. t ≥ √43 ≈ 6.56. Contradiction.

For p = 97 (h = 24, and t = 5 common neighbours per basis for every non-orthogonal pair), fix a ray u and rephase
every ray in N(u) so that ⟨u|z⟩ = 1/√h > 0.
1. **Edges inside N(u) are almost real.** Take adjacent y, c ∈ N(u), and let B be the basis of c, which is neither
   u's nor y's. Completeness of B gives ⟨u|y⟩ = Σ_{c′ ∈ B} ⟨u|c′⟩⟨c′|y⟩. The five nonzero terms come from the
   common neighbours c′ of u and y in B, one of which is c. They make √h⟨c′|y⟩ five unit complex numbers that sum to
   √24 ≈ 4.899, so each has real part ≥ 0.899, i.e. phase within ±26° of 0. In particular ⟨c|y⟩ does.
2. **The obstruction.** Now take u = (0, 0), x = (3, 2) and x′ = (3, 95). Both are in N(u) and they are orthogonal
   (same basis). In basis 2 their only common neighbours are (2, 45) and (2, 52), both in N(u). Completeness of
   basis 2 gives
   0 = ⟨x|x′⟩ = Σ_{y ∈ {(2,45), (2,52)}} ⟨x|y⟩⟨y|x′⟩.
   By step 1 each term has phase within ±52° and modulus 1/h, so its real part is ≥ cos 52°/h > 0. Two such terms
   cannot sum to zero. ∎

**Flat realizations across the families.** The bound t ≥ √h alone (t = common neighbours of a non-orthogonal
pair in one basis, minimised over all pairs) rules out flat realizations for:
* p = 173 at e = 4;
* 4 of the 10 single-class classes at e = 5 (p = 191, 211 twice, 241);
* 45 of the 76 at e = 6.

Flat realizations remain possible only for:
* e = 4: p = 137, 157, 193 (both), 281, 337, 353, 457;
* e = 5: p = 251, 281, 631, 701, 761, 941;
* e = 6: 31 classes, at p = 277, 397, 421, 457, 487, 601, 661, 673 and the single-class primes ≥ 769.

(`ks/multiplier_runs/tmin_e.py`.)

`ks/flat_obstruction.py` checks this count for every u, every orthogonal pair x, x′ ∈ N(u) and every third basis; at
u = (0, 0) alone there are 12 contradictions. The same count gives no contradiction at p = 137, where the phase bound is ±34° and cos 68° is too small; for p ≥ 157 the bound
gives no information. Flatness was the natural guess from the spectrum (Proposition 5.13). Proposition 5.21 subsequently excludes non-flat realizations of the exact p = 97 support as well.

**The rank-constrained hierarchy** (references/, `ks/rankhier.py`). Level 2 with PPT is implemented in the complex
case: Eq. (40) of the paper with SEP relaxed to PPT, reduced by the U(k) symmetry of Eq. (25). The variables are
index permutations of one matrix, solved with SCS.
* *Validation on C₅* (ϑ = 2.236, true dimension 3): k = 2 and 2.2 are infeasible; k = 2.5, 3 and 4 are feasible.
* *The paper's Fig. 3 graph* (11 vertices, 26 edges; ϑ = 4 recomputed), which the paper excludes in dimension 4:
  * SCS finds feasible points for k = 4.01, 4.02, 4.05, 4.1, 4.3 and 5 (residual ≤ 2·10⁻⁸). The iteration count
    grows steeply as k approaches 4: 8425 at 4.01, 1950 at 4.02, 500 at 4.05.
  * It finds none at k = 4 or 4.005. There the residual stays at 2–3·10⁻⁵ for 19 000 and 38 750 iterations, with
    margin |t| < 10⁻⁵.
  * So the level-2 threshold lies in [4, 4.01], within 0.01 of ϑ = 4.
  * The real variant behaves the same way. It adds the paper's extra constraint ρ^{T_A} = ρ and is reduced by O(k)
    (`feasible_real`). It is feasible at k = 4.01 and 4.05. At k = 4 SCS ends "inaccurate" with margin
    −8·10⁻⁶ after 40 000 iterations.
  * The paper's exclusion of dimension 4 is consistent with this, but it rests on a sliver at most 0.01 wide. We
    could not certify it: there is no Farkas certificate from SCS, and Clarabel needs more than 15 GB here.
* *Audit: do our reductions hide an obstruction?*
  * The U(k) reduction is exact, since Eq. (25) is a symmetry of Eq. (40). The constraints match Eq. (40) term by
    term: support on the symmetric subspace (Φ_V = VΦ_I), PPT, normalisation, (Λ_A ⊗ id)(ρ) = 1_n ⊗ Tr_A(ρ)/n.
  * One numerical weakness was found and fixed. With normalisation 1, the entries were O(1/(k²n²)), so a small
    negative margin could hide inside the solver tolerance. The normalisation is now n².
* *The Shrikhande pattern of §5.4* (16 rays; not four bases of ℂ⁴, because every local graph is a 6-cycle with
  ϑ = 2):
  * Level 2 is **feasible at k = 4**: residual < 10⁻⁸ and margin 10⁻¹² after 48 s. It stays feasible when the
    degree-2 identities of complete bases (Σ_{m∈B} Γ_im Γ_mj = Γ_ij) are added.
  * It is infeasible at k = 3.5 (margin −0.0127), so the code does detect level-2 infeasibility on this graph. Its
    level-2 threshold is ϑ = 4 itself.
* **So level 2 is genuinely weaker than the local ϑ test; this is not an artefact of the code.**
  * The Fig. 3 graph has an obstruction of degree 2 in Γ, visible in Γ ⊗ Γ with PPT.
  * The Shrikhande obstruction is the local test: completeness forces Σ_{c∈N(u)} |⟨u|c⟩|² = 3, and the matrix
    ⟨u|c⟩⟨c|c′⟩⟨c′|u⟩ is cubic in Γ. Level 2 contains only quadratic moments. Level 3 contains the cubic ones.
  * "Similar size" (11 vs 16 vertices) does not mean "similar degree of obstruction".
  * Shrikhande's minimal orthonormal-representation dimension is ≥ 5, so level 2 is not tight on it.
* Level 3 lives on (ℂⁿ)^{⊗3}. For Shrikhande (n = 16, k = 4) the U(k)-reduced variables are six 4096 × 4096
  blocks, and for the candidates (n = 4p ≥ 388) it is far out of reach. The hierarchy is the right framework for
  certificates, but not a practical one here.

### 5.8 Route A: realizability re-examined

Two questions prompted this section:
* Why did §5.6–5.7 lean towards "the zoo is not realizable"?
* Can we exhibit at least one KS-uncolourable skeleton that provably has no realization?

**The evidence for "not realizable", weighed again.**

| evidence | what it actually shows |
|---|---|
| Douglas–Rachford and RRR stall (§5.6) | nothing: they also stall on the realizable control (§5.7) |
| flat-phase search stalls; Proposition 5.19; t < √h | no **flat** realization (proved for p = 97 by Proposition 5.19, and for 50 family members by t < √h: p = 173 at e = 4, 4 classes at e = 5, 45 at e = 6); nothing about non-flat ones |
| general L-BFGS search stalls (735 starts at p = 97, best 59.0) | weak: its only calibration is a tensor product of Hadamards (d = 64, flat, product structure, 17 of 40 starts succeed); a 388-ray non-flat solution can be missed |
| small spread across starts | weak: a highly symmetric landscape has many equivalent local minima |
| no covariant realization (§5.6) | excludes only realizations on which Z_p acts by unitaries; a realization need not share the symmetry of its graph |
| parameter count (12p(p − h) zero conditions against about 3p² parameters) | void: the realizable control fails the same count (an excess of about 2.5·10⁴ equations at d = 64, h = 16) |
| "the zoo passes every condition, so the conditions are far from sufficient" (§5.7) | circular: it assumes the zoo is unrealizable |

The known KS sets use uneven overlaps (unequal event probabilities), so flatness was never required. Proposition 5.13
made it the natural first guess, nothing more.

**Rigorous exclusions.** For skeletons that pass the local test, the rigorous exclusions are:
* flat realizations (Proposition 5.19 and t < √h);
* d ≤ 19 (Corollary 1.18);
* the exact p = 97 support, by the phase argument of Proposition 5.21 (§5.11).

**KS-uncolourable skeletons without a realization** (`ks/unrealizable_examples.py`, exact rational dual
certificates, about 4 minutes):

| skeleton | d, rays | (DEG), (C2), (C4), (TRI) | local ϑ (certified bound) | realization |
|---|---|---|---|---|
| Shrikhande pattern (§5.4) | 4, 16 | (DEG) and (C4) fail | ≤ 2.0001 at every ray (ϑ = 2) | none |
| F(41, 4), best of all 113 SAT models (`ks/unrealizable_p41.json`) | 41, 164 | all hold | ≤ 2.79253 at every ray | none |
| F(137, 4), single-class pattern (0, 3, 3, 0, 0, 2) (`ks/unrealizable_p137.json`) | 137, 548 | all hold | 3 at the rays of bases 0, 2, 3; ≤ 2.67248 at the rays of basis 1 | none |

* All three are K4-free, so the union of the four bases is KS-uncolourable. The SAT colouring of the orthogonality
  graph confirms this.
* *Proof of non-realizability.*
  * For a ray u, completeness of the other three bases gives Σ_{c ∈ N(u)} |⟨u|c⟩|² = 3.
  * The matrix ⟨u|c⟩⟨c|c′⟩⟨c′|u⟩/3 is then a feasible point of the ϑ SDP of N(u) with value 3.
  * A dual point (λ, Y) with λI − J − Y ⪰ 0, rationalised and checked by an exact LDLᵀ, bounds the SDP by λ < 3.
* The p = 137 skeleton is the sharpest example. It has the dimension and family of a zoo member, satisfies every
  combinatorial condition, and passes the local GHZ test at three quarters of its rays. It still has no
  realization. The local test is decided per basis, and one basis is enough to kill it.

**Quantitative rank bounds.** Weighting the other three parts separately and adding the deficits over a
whole cover gives [D ≥ 45 and D ≥ 155](ks/dimension_bounds.md) for these specific p = 41 and p = 137
patterns, respectively. These lower bounds allow arbitrary extra zeros. The calculation uses
[integer local matrices](ks/dimension_weights.json) with no symmetry assumption on the vectors.

Near misses of this kind are the rule in F(p, 4), single-class patterns (`ks/realize_runs/nov1/nearscan.py`,
`nearscan_e4.log`). Every pattern listed
satisfies (K4), (DEG), (C2), (C4) and (TRI), and has ϑ < 3 at some basis:

| p | K4-free patterns | near misses | best near miss: bases with ϑ = 3, smallest ϑ |
|---|---|---|---|
| 89 | 48 | 48 | 2 bases, 2.873 |
| 97 | 51 | 45 (the other 6 are the zoo member) | 0, 2.682 |
| 101, 109 | 6, 6 | 6, 6 | 0, 2.715; 0, 2.853 |
| 113 | 25 | 25 | 0, 2.849 |
| 137 | 15 | 12 | 3 bases, 2.672 |
| 157 | 6 | 0 (all six are the zoo member) | — |
| 173 | 20 | 12 | 2 bases, 2.745 |

**The local test cannot be pushed further at p = 97** (`ks/realize_runs/nov1/local_face.py`, `closed_relations.py`):
* The moduli are not pinned. The optimal face of the local ϑ SDP (rank 70, dual slack of rank 2, real dimension
  288) projects onto a 69-dimensional set of moduli vectors (|⟨u|c⟩|²)_c: every direction allowed by the three
  basis sums. So the local test cannot force flatness, and Proposition 5.19 cannot be extended through it.
* The off-diagonal entries are shared between neighbourhoods. The completeness identities
  Σ_{c ∈ B} ⟨u|c⟩⟨c|y⟩⟨y|u⟩ = |⟨u|y⟩|² are linear in the triple products and moduli:
  * 13 968 real moduli and 46 560 complex triple products, i.e. 107 088 real unknowns;
  * 27 936 complex equations, i.e. 55 872 real equations;
  * so they cannot pin them either.
* Only 12 completeness relations close inside {u} ∪ N(u), exactly the 12 used in Proposition 5.19. A proof confined to
  one neighbourhood therefore cannot exclude non-flat realizations.
* [Exact local witnesses](ks/dimension_bounds.md#a-limit-of-the-weighted-bound-at-size-97) have uniform
  probabilities 1/24 and nonuniform edge entries, respecting the caps of Lemmas 1.1 and 5.9.
  Every local witness saturates every 97-clique. The previously stated constant edge entry 1/360
  with diagonal 1/72 fails positive semidefiniteness. The checker gives a negative integer quadratic form.

The pair-block phase argument of §5.11 excludes exact support at p = 97. The [four-projector proof](ks/multiplier_moments.md) also excludes every subpattern.
The [quantitative test with unused projections](ks/dimension_paths.md) gives
D/r ≥ 112.38 for that graph.

**Small d.** By Corollary 1.18, a skeleton with d ≤ 19 that passes the local test would be
locally consistent yet unrealizable. There is none among small Cayley skeletons. Already the combinatorial encoding (K4, DEG, C2, C4, TRI,
quotients) has no model:
* UNSAT: Z₁₃, Z₁₄, D₁₄, Z₁₅, Z₁₆, Z₄×Z₄, Z₂×Z₂×Z₄, Z₂⁴, Dih(Z₂×Z₄);
* no model found (600 s each): Z₂×Z₈, D₁₆, Dic₁₆, Z₈⋊Z₂ (both actions), Z₄⋊Z₄;
* no model found (900 s): Z₁₇.

(These are the 11 groups of order 16 in `ks/groups.py`, not all 14.)

### 5.9 Route A: exact rejection of combinatorial candidates; dimensions 19 and 20

The certificates here are the bipartite case (ϑ = 2) of the local test of §5.8, so they need no numerical
tolerance. §5.8 also has examples that pass every combinatorial condition, or the local test at three of four
bases.

**A local obstruction with no numerical tolerance.** If a vertex w of a four-partite non-orthogonality skeleton H
has a bipartite neighbourhood, the prescribed zeros cannot be realized by four complete orthonormal bases.
In state w, the rays in each of the other three parts have total Born weight 1. Thus N(w) has weight 3.
But each of its two bipartition classes is an orthogonal set and has weight at most 1 by Bessel's inequality.
Equivalently, `θ(complement(H[N(w)])) ≤ 2 < 3`. This argument also permits additional zero overlaps in a
putative realization: rays omitted from N(w) are already prescribed orthogonal to w, and each colour class remains
orthogonal when more zeros are added. It works over ℂ.

**The historical d = 6 SAT skeleton is not realizable.** Running `skeleton_sat.py 6 12 4` reproduces a regular
24-vertex graph with four neighbours in each other part. Its full graph and a bipartition of a 12-vertex
neighbourhood are saved in `ks/skeleton_d6_certificate.json`. The independent checker confirms K4-freeness,
C2, C4, and TRI, and verifies the obstruction above. This particular model also has an 8-clique in its
orthogonality graph, already too large for d = 6. It is a combinatorial relaxation, not an unresolved quantum
candidate. Its uniform blow-ups retain both obstructions.

**A candidate passing the clique-size and updated degree bounds still fails.** Start instead with the Shrikhande
graph on Z₄², with connection differences ±(1,0), ±(0,1), ±(1,1). Its four parity classes are independent sets of
size 4. Replace every vertex by t independent clones, and every edge by a complete bipartite graph between clones.
For t = 5 the resulting H has:

* 80 vertices in four parts of size 20; its complement has a four-clique cover;
* no K4, so the covering-basis constraints are KS-non-colourable;
* independence number 20, so no prescribed orthogonal clique exceeds the target dimension;
* 10 neighbours per other part, 30 in total, satisfying the current local event-count lower bounds;
* C2, C4, and TRI satisfied (common-neighbour counts scale by t);
* a neighbourhood that is a blow-up of C₆, hence bipartite, giving the exact impossibility certificate above.

Thus increasing dimension and degree by cloning cannot repair this obstruction. The same argument excludes all
uniform blow-ups of Shrikhande, including every t ≥ 5, where the displayed dimension and degree bounds hold.
This extends the known local obstruction of §5.4 to explicit larger skeletons; it is not a general four-context
impossibility theorem. Data: `ks/shrikhande_blowup_certificate.json` stores the base graph and the bipartition.

**Solver-independent verification (standard Python only):**

```sh
python ks/skeleton_certificate.py verify ks/skeleton_d6_certificate.json
python ks/skeleton_certificate.py verify ks/shrikhande_blowup_certificate.json --blowup 5
```

The checker verifies the skeleton constraints and computes the base graph's independence number exactly by
bitset recursion; the clone extension follows from the recorded construction. Regeneration of the first graph
requires python-sat, but verification of the saved witness does not.

**Route A requires d ≥ 21.** The [triangle count and its equality case](ks/triangle_count.md)
combine Corollary 1.18 with all four resolutions of the identity. Write m for the edge count
of H, sₑ for the modulus on an edge, and Δ for the maximum number of rays in the fourth
basis orthogonal to a triangle. Then

    m + (1 − Δ/6) Σₑ sₑ(1 − 3sₑ) ≤ 4d² − 18d.

In d = 20, §5.17 gives at least ten neighbours per part. No coordinate of the fourth
basis can lie in all three supports of a triangle, so their union has size at least 15.
Thus Δ ≤ 5. The sum is positive, while m ≥ 62d by Corollary 1.18, a contradiction.
In d = 21 the same argument gives Δ ≤ 6 and the equality analysis forces m < 66d.
Thus some neighbourhood has **31 or 32 events**. If H33 is minimal by event count,
Route A needs d ≥ 22. This argument uses K4-freeness and gives no such bound for Route B.

**[Cross-basis density on Route A](ks/density/README.md).** For four complex bases of rays put
X = Σₑ sₑ(1 − 3sₑ). The three-projection trace estimate and a concentration bound give

    X > 2d/5,      m + (7/9)X ≤ 4d² − 14d.

Counting the intersections of the three supports in the fourth basis also gives

    m + (6/25 − (d−21)/6)X ≤ 4d² − 18d      for d ≥ 21.

In d = 21 there are at most **1,383 contacts**, forcing **at least three rays**
with 31- or 32-event neighbourhoods by Corollary 1.18. In d = 22 there are at
most **1,539 contacts**, so some neighbourhood has at most 34 events.
Independently, [local Gram certificates](ks/density/exclusive.md) require at least
46 orthogonal pairs between any two neighbourhood parts at every ray.
The [84-vertex example](ks/density/example.py) passes the d = 21 pair totals
but has an orthogonal clique of size 28.

**[Equal-rank projections](ks/rankr.md).** The bound **d ≥ 21** is on the number of
outcomes per measurement and holds for every rank r when the four measurements
are complete and have no transversal. At d = 21 there are strictly fewer than 66d
contacts, so a 31- or 32-event neighbourhood is required also at higher rank.
For every K4-free allowed graph on four parts of size d ≤ 20, even with
incomplete measurements, [the quantitative estimate](ks/projective_gap.md)
gives **D/r > d + 1/200**. Through 19 the gap is at least 152/557 and through 18
it is at least 1/3. These bounds are uniform in the projection rank r.

**[Further restrictions on Route A](ks/route_a_extensions.md).** A [nine-event support](ks/no9.md) forces **d ≥ 34**, or **d ≥ 44** if one of the two triple designs is affine.
For d = 21 every transition row has 10–12 nonzeros, and for d = 22 it has 10–13.
In particular the only possible 35-event neighbourhood in d = 21 has shape (11,12,12).
If each of the six transitions is flat on its own support, even allowing six different moduli,
then **d ≥ 25** by the [integer count](ks/flat_by_pair.py) and the [exclusion at equality](ks/flat24.md).
With a single common modulus 1/√k, [third moments across the four bases](ks/flat_density.md)
also give **d > 7k/4**. See the [covariance inequality](ks/projection_general.md)
and [collision probability estimate](ks/effective.md) for variable amplitudes.
A [phase-sensitive count](ks/universal12.md) forces at least one nonzero squared
overlap **≤ 1/12** in every dimension, with strict inequality if all supports have
size at most eleven. In [dimension 21](ks/angle27.md) the upper bound is **strictly below 2/27**.
The unrestricted d = 21 case remains open.

**[Dimension bounds for real Route A bases](ks/four64/dimension.md).**
If all nonzero cross overlaps have one common magnitude, then **d ≥ 32**.
At magnitude 1/4, every ray has an incident contact with at most ten common
neighbours across the two remaining bases. In d = 32 this limits the
contact graph to 12,244 triangles. For four copies of the same real binary
Walsh basis with arbitrary coordinate signs fixed per basis, d = 32 would
force magnitude 1/4 and at least 12,288 triangles. Hence the
[dimension-64 construction](ks/four64/README.md) is optimal in this family.

**Earlier local constraints.** Before applying this global count, in d = 20 every ray would have 31, 32 or 33
neighbours, **10 or 11 in each other basis**. *Proof:* the neighbourhood is a paradox in dimension 20, so it has at most 33
events (Corollary 1.5) and at least 31 (Corollary 1.17). Contexts (10,10,12) need d ≥ 21 (Corollary 3.56). With 33 events the
neighbourhood is H33 or has contexts (11,11,11) (Corollary 1.9), and H33 is excluded by Theorem 5.30. ∎ So H would have 80
vertices and degrees 31 to 33. Its local theta values must all equal 3; the certificates above show why degree and
support-intersection conditions alone do not suffice. The [constructions](ks/four64/README.md) settle existence in larger dimensions.

**Dimension 19 (superseded by Corollary 1.18; the argument does not use Theorem 1.16).** In d = 19 every ray r would have a
neighbourhood N(r) with contexts (10,10,10) realized in dimension 19 (Theorem 1.6). So H would have 76 vertices, be 30-regular
and have 10 neighbours per other basis at every vertex, and every constraint on thirty-event graphs becomes a constraint on each
ray:
* *Symmetry (Theorem 3.35).* No automorphism of the skeleton that preserves the four bases and fixes r acts
  transitively on the ten neighbours of r in another basis. In particular, no d = 19 example has a symmetry group that
  is transitive on the non-orthogonal pairs between two of its bases.
* *Local structure (Proposition 3.44, Lemma 3.47, Proposition 3.48).* For every ray r:
  * at most 13 of its 30 neighbours are pairwise orthogonal;
  * its neighbours in two other bases span subspaces that meet in at most two dimensions, so the bipartite graph
    between them has at most two components;
  * every strict vector 3-colouring of N(r) has rank at most 11.

  These are cheap filters for 76-vertex skeletons. No d = 19 candidate is known to test them on.

The duality of Proposition 3.44 also has a genuinely four-context form, valid in every dimension:

**Proposition 5.20 (projector identity for four bases).** Let four orthonormal bases of C^d have a K4-free
non-orthogonality skeleton G. Let u_x ∈ R^r be unit vectors with ⟨u_x, u_y⟩ = −1/3 whenever x and y are
non-orthogonal (a strict vector 4-colouring of G). Then

    Σ_x u_x ⊗ |x⟩⟨x| = 0.

Consequences:
* dim span{|x⟩⟨x|} ≤ 4d − rank U.
* The projectors of two bases B_k and B_l already span 2d − c_kl dimensions, where c_kl is the number of components of
  the bipartite graph between them. So every strict vector 4-colouring has rank at most 2d + c_kl.
* Equivalently, the optimal face of ϑ(Ḡ) = 4 contains a point of rank at least 2d − c_kl.

*Proof.*
1. For a unit vector ψ, the computation of Proposition 3.44 with Σ_x |x⟩⟨x| = 4I gives
   ‖Σ_x u_x ⊗ |x⟩⟨x|ψ⟩‖² = 4 − (1/3)(16 − 4) = 0.
2. The point of the face is the Gram matrix (|⟨x|y⟩|²)/(4d) of the projectors, i.e. the maximally mixed state. It is
   PSD, vanishes on orthogonal pairs, and has trace 1 and entry sum 4.
3. An operator diagonal in both B_k and B_l is constant on each component of their bipartite graph. So the two
   diagonal algebras meet in exactly c_kl dimensions. ∎

**Consequence: a global rank test.** A skeleton has no realization if the largest rank on its ϑ-optimal face is
below 2d − c_kl, even when every local test passes.
* It is a single SDP. For the multiplier skeletons it reduces to five or six 4 × 4 blocks, by the Z_p ⋊ H_e
  symmetry of the analytic centre.
* All 20 multiplier candidates of §5.6–5.7 (e = 4 and 5, p = 97 to 941) attain the generic largest rank 4d − 3
  (`ks/projector_rank.py`, log `ks/projector_rank.log`). They pass the rank test, including the p = 97 exact support excluded by Proposition 5.21.

### 5.10 Route A: coupling several neighbourhoods, and remarks on a general proof

The numerical work in §5.8 suggested combining several neighbourhoods. This section does
that with a convex relaxation. **It does not exclude the p = 97 candidate.**

**The relaxation.** Take the vectors v_x = |x⟩ for all rays, and u_(w;x) = P_x|w⟩ for w in one fixed basis and x a
neighbour of w. Their Gram matrix M is positive semidefinite.
* Its entries are the path moments ⟨z|w⟩, ⟨z|P_x|w⟩ and ⟨w|P_xP_y|w′⟩. An entry vanishes when two consecutive rays
  are orthogonal in the skeleton.
* Completeness gives linear relations: Σ_{x∈B_k}⟨z|P_x|w⟩ = ⟨z|w⟩ and Σ_{x∈B_k}⟨w|P_xP_y|w′⟩ = ⟨w|P_y|w′⟩.
* The principal blocks with w = w′ are the local ϑ tests of §5.8. The blocks with w ≠ w′ couple different
  neighbourhoods; for example they contain Σ_x⟨w|x⟩⟨x|w′⟩ = 0 for orthogonal w, w′ of one basis.
* The relaxation is convex. So it can be averaged over the automorphisms Z_p ⋊ H of a multiplier skeleton, and over
  complex conjugation, which makes all orbit variables real. A Fourier transform leaves one real block of size
  4 + 3|S| per H-orbit of characters.
* Completeness forces three null vectors in every block. The program maximises λ with M ⪰ λ on their complement.
  λ < 0 would prove that the skeleton has no realization. λ ≥ 0 is inconclusive.

**Results** (`ks/moment_coupling.py`, log `ks/moment_coupling.log`; numerical).
* Control: four mutually unbiased bases in dimension 5 satisfy every relation (residual 10⁻¹⁵), with PSD blocks.
* **p = 97, e = 4:** five blocks of size 76, 1917 real orbit variables, 600 independent completeness relations.
  The optimum is **λ = 4.7·10⁻³ > 0**. The relaxation is strictly feasible, so this level of coupling does not
  exclude the candidate.
* Not tried: u-vectors for w in all four bases (blocks of size 292), the other candidates, and the cuts
  |⟨x|y⟩| ≤ 1/3.

**Remarks on a general proof that Route A is impossible.** None was found. Three observations:
1. *Any such proof must beat the zoo.* The 20 multiplier candidates pass the earlier tests: the combinatorial
   conditions, the local ϑ tests, the global rank test (Proposition 5.20) and, for p = 97, the coupled relaxation
   above. Every one of these tests is convex or combinatorial. A general proof therefore needs information that
   convex relaxations of low order do not see, such as rank or algebraic identities (Proposition 5.19 is of that
   kind, for flat realizations only).
2. *A tensor form of the K4-free condition.* For bases B_1, B_2, B_3 and a ray e of B_4, the condition says that
   |e⟩⊗|e⟩⊗|e⟩ is orthogonal to |a⟩⊗|b⟩⊗|c⟩ for every triangle (a, b, c). With τ_abc = ⟨a|b⟩⟨b|c⟩⟨c|a⟩ and
   D_abc = Σ_e |⟨a|e⟩⟨b|e⟩⟨c|e⟩|², both sums Σ τ_abc and Σ D_abc equal d, and K4-freeness says τ_abc·D_abc = 0
   for every triple. We did not turn this into a contradiction: τ is complex, and the cyclic shift has off-diagonal
   entries in the product basis.
3. *Route A is overdetermined in every dimension.* By Corollary 1.5 every ray is orthogonal to at least d + 7 rays
   of the other bases. That is at least 4d(d + 7) real equations on fewer than 3d² real parameters (three
   unitaries). A solution would have to be non-generic. Sparse unitary structures of this kind do exist (tensor
   products, group-covariant bases), so this is not an obstruction by itself.

### 5.11 Route A: a phase obstruction for exact supports

**Proposition 5.21 (an odd cycle of two-term cancellations).** Let U be a complex unitary with rows
and columns indexed by an odd cyclic group of order p. Suppose its *actual* nonzero positions are
exactly (i,i+s), s ∈ S, where S = −S. For each t ≠ 0 for which S ∩ (t+S) = {a,b}, join
the antipodal classes [a] = {a,−a} and [b]. The resulting graph must be bipartite.

*Proof.* Let z(i,s) be the unit phase of U at (i,i+s), and D_s its product over i.
Orthogonality of rows i and i+t has exactly two nonzero terms. Their phases are opposite, so

    z(i,a) conjugate(z(i+t,a−t)) = −z(i,b) conjugate(z(i+t,b−t)).

The involution x ↦ t−x preserves the two-element intersection and has at most one fixed point
since p is odd. It therefore interchanges a and b. Multiply the identity over all i. The minus
sign survives because p is odd, and translation permutes the factors. Substituting a−t = −b and
b−t = −a gives D_a D_{−a} = −D_b D_{−b}. These are nonzero phases indexed by antipodal classes.
They must alternate on every walk, which rules out an odd cycle. U itself was never assumed
translation invariant, real, flat, or drawn from a prescribed phase alphabet. ∎

**Application to the p = 97 multiplier candidate.** For its 01 block, row separations 1, 35, 36
give intersections {36,62}, {36,96}, {1,35} in ℤ₉₇, respectively. Their class pairs are
[36]–[35], [36]–[1], [1]–[35]. This triangle contradicts Proposition 5.21. Even two of the
proposed bases cannot have the specified transition support. The finite check
`python ks/phase_cycle.py ks/cayley4_candidate_*.json` finds a triangle in each of this candidate's
six pair blocks. Of the 20 stored patterns, two have no symmetric blocks to which this screen
applies, and the other 17 give no further odd-cycle witness. If a realization is allowed to delete
edges of the mask, a two-term identity can become 0 = 0 and the phase proof no longer applies.
Thus any realization respecting the p = 97 forbidden positions would have to delete additional
edges in **each** block. In particular it cannot preserve the stated affine action transitively
on the allowed entries of each block, since a unitary has at least one nonzero entry.

**Remark (the phase method is exhausted on the zoo).** The proof of Proposition 5.21 needs neither S = −S nor a
single block. Let U_kl = B_k^*B_l have its nonzero entries exactly at (i, i+s), s ∈ S_kl, and let D_kl(s) be the
product over i of their phases. Expand U_kl U_lm = U_km (with U_kk = I) entry by entry and multiply over i, as in the
proof. A zero entry at offset t with exactly two paths s, s′ gives D_kl(s)D_lm(t−s) = −D_kl(s′)D_lm(t−s′). A
nonzero entry with exactly one path gives D_km(t) = D_kl(s)D_lm(t−s). These form a linear system over ℝ/ℤ in the
arguments of the D's. It is solvable iff no integer combination of the relations cancels every variable while using
the two-path relations an odd number of times. `python ks/cocycle_phase.py ks/cayley4_candidate_*.json` decides this
by unimodular row reduction (log `ks/cocycle_phase.log`). It reproduces the p = 97 obstruction with a three-relation
certificate, and p = 97 is the only stored candidate for which the system is non-empty. In the other 19, every entry
of every product U_kl U_lm that has a path has at least four (p = 191, e = 5), and elsewhere at least six. So there are
no two-term cancellations and no forced single products, and no argument from short cancellations can exclude these
supports. The shared moment proof in Theorem 5.18a now excludes them all.

### 5.12 Route B: parity proofs and the nine-label normal form

**Stronger bounds.** The [signed projection proof](ks/parity_bounds.md) excludes the
nine-label case in **every dimension**, including all three patterns below in d = 6.
The [fifth-order trace certificate](ks/parity11.md) also excludes eleven labels
in every dimension. Thus a parity proof has **at least thirteen bases after
toggling the cover**. If it contains all four covers, these thirteen bases are
internal and at least seventeen bases are needed in total.

An independent [analytic argument](ks/parity_omissions.md) gives a restriction at any
odd number of labels. Every ray omits at least eight labels. At thirteen labels
only multiplicities 1, 3 and 5 occur and [at least seven different labels](ks/parity13_singletons.md)
contain rays of multiplicity one. There are at least d/2 such rays, with
[equality requiring d ≥ 18](ks/parity13_minimal.md). An analysis of the three
unitary blocks in [the equality case at d = 18](ks/parity13_eighteen.md)
raises this to **d ≥ 20 for exactly d/2 singletons**. These arguments concern parity
proofs. General KS uncolourability has no such incidence hypothesis. The earlier conditional structure
and the direct argument for one trine pattern are retained below.

Parity proofs are not excluded once internal bases are counted. For a parity proof using all four disjoint covering bases, each ray lies in
1 + m(r) bases, where m(r) counts internal bases. A parity proof therefore needs every m(r) odd and an odd number M of
internal bases. Double counting, Σ_r (1 + m(r)) = d(4 + M), then forces d even. Every ray lies in an internal basis, so
M ≥ 4, i.e. M ≥ 5 by counting. Proposition 5.22 improves this to M ≥ 9.

**Proposition 5.22 (parity needs at least nine bases after toggling the cover).** Fix four disjoint
covering bases. Let L be an odd family of M bases in their union such that every ray occurs in an odd
number m(r) of members of L. Then M ≥ 9. This formulation also covers a parity proof that uses only
some covering bases: take the symmetric difference of its odd family of even-incidence bases with
the four covering bases. For a parity proof including all four covers, M counts exactly the selected
internal bases. The restriction below applies to parity proofs; general KS uncolourability has no
such incidence hypothesis.

*Proof.* Write P_r for the rank-one ray projectors. Summing the resolutions of the identity over L
and subtracting the four cover resolutions gives

    Σ_r ((m(r)−1)/2) P_r = ((M−4)/2) I.

The left side is positive, so M ≥ 5. Every coefficient is a nonnegative integer bounded by the
scalar on the right. For M = 5 this forces all coefficients to vanish, a contradiction. For M = 7
the only positive coefficient is 1. Its rays occur in three members of L and their projectors sum
to (3/2)I. Nonorthogonal rays have disjoint membership sets, since rays in a common basis are
orthogonal. Three disjoint triples cannot fit in seven labels, so these rays have a triangle-free
non-orthogonality graph. Their Gram matrix G satisfies G² = (3/2)G. On any nonzero off-diagonal
entry, triangle-freeness gives (G²)_ij = 2G_ij from the two diagonal terms alone. Without any such
entry G is the identity, also impossible. ∎

**Corollary 5.23 (normal form for the nine-label parity construction).** If M = 9, every ray has
membership size one or three. The singleton rays in the four covers span four subspaces with
projections R_i whose sum is (3/2)I. Up to a unitary these subspaces split into d/2 orthogonal
two-dimensional blocks. On each block three R_i select trine lines (pairwise overlap modulus 1/2)
and the fourth vanishes. The individual rays can mix blocks inside their subspaces.

*Proof.* A positive coefficient in Proposition 5.22's identity is now 1 or 2. A weight-two ray
occurs five times. Any triangle through it in the positive-weight support would require at
least 5+3+3 disjoint labels. On an edge ij through it, taking the ij matrix element of the
identity gives (5/2)⟨i|j⟩ = (weight_i+weight_j)⟨i|j⟩, impossible by integrality. An isolated
weight-two ray instead gives 5/2 = 2 on its diagonal. Thus only the triple rays carry weight;
their projectors sum to (5/2)I. Subtracting from 4I gives the singleton identity.

For the block description, take T from the external direct sum of the four singleton subspaces
to the ambient space, summing their inclusions. Then TT* = (3/2)I, N = ker T has dimension d/2,
and P_N = I − (2/3)T*T. Its compression to each summand is I/3. Hence J_i, defined by √3 P_N
on summand i, is an isometry into N, and Σ_i J_i J_i* = 3I_N. The four complementary projections
I_N − J_i J_i* sum to I_N, so their ranges are mutually orthogonal and split N. For each unit
basis vector in the kth complementary range there are copies in exactly the three ranges
J_i with i ≠ k. Their preimages, mapped by T, have diagonal Gram entries 1 and off-diagonal
entries −1/2 by the formula for P_N. They span a trine plane. Distinct basis vectors give
orthogonal planes, proving the assertion. ∎

**Concrete construction problem.** In dimension six the normal form has only three trine planes.
The counts of planes omitting each row, up to permutation, are (3,0,0,0), (2,1,0,0), or (1,1,1,0).
In a row omitted from t planes, choose 3−t orthonormal singleton rays in its prescribed range and
3+t orthonormal triple rays in its orthogonal complement. Give each singleton one label and each
triple three distinct labels out of nine. Require that rays sharing a label be mutually orthogonal,
with disjoint rays across the four covering bases. These conditions suffice: there are 9 singleton
and 15 triple rays, so the nine orthogonal label classes have 54 incidences in total. Each has
size at most six and therefore each is a basis. Counting ones on the nine labelled bases gives an
odd number, whereas the four selected cover rays contribute four odd multiplicities with even sum.
A solution of *any one* of these fixed-subspace problems would settle existence. Their exclusion
would close only this dimension and this parity construction. Proposition 5.24 below excludes
(3,0,0,0). The [general proof](ks/parity_bounds.md) now also excludes (2,1,0,0) and (1,1,1,0). The proof below starts from the fact
that nine of the triples are forced to be product rays τ_j^⊥⊗g, so that every label contains
exactly three of them. In (2,1,0,0) only the six triples of the two covers met by every plane are
forced to be product rays, and in (1,1,1,0) only three, so the counting in step 1 fails.

**Proposition 5.24 (the single-omission pattern is impossible).** In dimension six the
nine-label construction of Corollary 5.23 has no solution in which all three trine planes omit
the same covering basis.

*Proof.* Call the omitted basis B₁ and the others B₂, B₃, B₄. Use the block description to write
ℂ⁶ = ℂ²⊗ℂ³, with the trine τ₂, τ₃, τ₄ in the ℂ² factor (τ₂+τ₃+τ₄ = 0, ⟨τ_j,τ_k⟩ = −1/2). Then
B₁ has no singletons. For j = 2, 3, 4 the three singletons of B_j are τ_j⊗f with f in an
orthonormal basis F^j of ℂ³, and its three triples are τ_j^⊥⊗g with g in an orthonormal basis G^j.
Call the latter *g-rays of colour j*. Since |⟨τ_j,τ_k⟩|, |⟨τ_j^⊥,τ_k^⊥⟩| and |⟨τ_j,τ_k^⊥⟩| are
all nonzero for j ≠ k, two product rays of different colours are orthogonal iff their ℂ³ factors
are. Write Λ(r) for the set of labels (selected bases) containing r. Two labels are never the same
basis: deleting a repeated basis twice would leave a valid odd family of seven, against
Proposition 5.22.

1. *Each label L contains exactly three g-rays, and their ℂ³ factors form an orthonormal basis
   T_L.* The ℂ³ factors of the colour-j rays of L span subspaces U_j^L, and these are mutually
   orthogonal, so L has at most three g-rays. The nine g-rays have 27 incidences over nine labels,
   which forces equality. Hence U_j^L is spanned by the colour-j part of T_L, and the singletons
   of L of colour j are τ_j⊗f with f in a set F_L^j ⊂ U_j^L. The remaining rays of L lie in B₁ and
   form an orthonormal basis of S_L = ⊕_j τ_j⊗(U_j^L ⊖ F_L^j). So L has 3 − |F_L| rays of B₁.
2. *Weights.* Every c ∈ B₁ can be written c = Σ_j τ_j⊗u_j with mutually orthogonal u_j
   (u_j ∈ U_j^L for any label L of c). Its reduced state on ℂ² is Σ_j w_j τ_jτ_j* with
   w_j = ‖u_j‖². The three trine projectors are linearly independent, so the weights depend only
   on c. Put J(c) = {j : w_j > 0}. If |J(c)| ≤ 2, the decomposition is unique, and u_j lies in
   U_j^L for every L ∈ Λ(c). Because G^j is an orthonormal basis, u_j is then a combination of
   colour-j g-rays whose label set is exactly Λ(c).
3. *If c ∈ B₁ shares a label with every g-ray of colour j, then w_j = 1.* Indeed
   ‖(τ_j^⊥*⊗I)c‖² = (3/4)(1 − w_j), and the hypothesis makes this vector zero.
4. *|J(c)| ≤ 2.* If |J(c)| = 3, every label L of c has one g-ray of each colour and F_L = ∅, and
   c = Σ_j a_j τ_j⊗g_j^L with all a_j ≠ 0. Expanding in the basis τ₂, τ₃ shows that two labels of
   c sharing one g-ray share all three. They would then have the same S_L, hence the same rays of
   B₁ and be the same basis. So the three labels of c use every g-ray, and step 3 gives
   w₂ = w₃ = w₄ = 1, a contradiction.
5. *No three g-rays have the same label set X.* Otherwise T_L is the same for the three labels
   L ∈ X, and every B₁ ray in an X-label lies in the three-dimensional space ⊕_j τ_j⊗U_j and has
   label set X by step 2. If there are k of them, each X-label has 3 − k singletons. The
   singletons of the X-labels are orthonormal product rays in that space, so 3(3 − k) ≤ 3 and
   k ≥ 2. For k = 3 the three labels coincide. For k = 2 each singleton spans the line orthogonal
   to the two B₁ rays, so the three singletons coincide.
6. *Rays with two weights come in pairs.* Let J(c) = {k,l} and X = Λ(c). By steps 2 and 5,
   exactly one g-ray g of colour k and one g-ray g′ of colour l have label set X, and
   c ∈ V_X = span{τ_k⊗g, τ_l⊗g′}. Let n be orthogonal to g and g′. For L ∈ X, T_L = {g, g′, t_L}
   with t_L ∥ n.
   - The B₁ rays with label set X lie in V_X. By step 2, any other B₁ ray in an X-label equals
     τ_j⊗n with j the colour of t_L. Such rays of different colours are not orthogonal, so there
     is at most one; call it q.
   - The singletons of an X-label L are orthogonal to c, so they are parallel to τ_j⊗n with j the
     colour of t_L. There is at most one per label, and different X-labels have singletons of
     different colours.
   - Write C_X for the B₁ rays with label set X. Step 1 gives 3 − |F_L| = |C_X| + [q ∈ L]. If
     C_X = {c}, then every X-label contains q and Λ(q) = X, which is impossible since q ∉ V_X.
     So C_X is an orthonormal basis of V_X. A product ray in V_X would force its partner to be a
     product ray too, so both rays of C_X have two weights.
   - Two X-labels containing q would have the same T_L and the same B₁ rays. So at most one
     X-label contains q, and each of the others has exactly one singleton, parallel to n.
7. *Conclusion.* Product rays in B₁ have orthonormal ℂ³ factors, so there are at most three of
   them, and B₁ contains two or three pairs C_X. Their label sets are disjoint, because a common
   label would contain four g-rays. If there are two pairs, the two product rays of B₁ are
   orthogonal to V_{X₁}, so both have ℂ³ factor parallel to n_{X₁} and are not orthogonal. If
   there are three pairs, q never exists. Then for each r the three X_r-labels contain τ_j⊗n_r
   for j = 2, 3, 4, so each F^j consists of n₁, n₂, n₃, and each G^j contains a copy of every n_r.
   Thus G^j = F^j for every j. The colour-j copy of n_r is t_L for the X_r-label L whose singleton
   has colour j. It differs from g and g′ for every X, and from t_{L′} for every L′ ≠ L. So it
   lies in L only, but every g-ray has three labels. ∎

### 5.13 Route B: how far can colouring through one ray go?

**Proposition 5.25 (a local gluing criterion, including internal bases).** Fix w in one covering
basis. Name the other three X,Y,Z. For every y ∈ Y nonorthogonal to w, consider the two sets of
common neighbours of w,y in X and Z. If every cross pair between these two sets is nonorthogonal
for every such y, there is a KS colouring choosing w. In particular a pair of covering bases with
no cross orthogonalities rules out a KS set in every dimension.

*Proof.* In state w the marginal probabilities on X,Y,Z each sum to one. The two-context
transport argument of §5.1 gives couplings on X–Y and Y–Z, supported on nonorthogonal pairs:
for any subset of one basis, its weight is at most the weight of its neighbours in the other,
by Bessel's inequality. Sample y with its Born probability and sample x and z from the two
conditional distributions given y. The hypothesis gives x nonorthogonal to z, so (w,x,y,z)
is a K4 with the Born marginals of w. Lemma 5.6 makes it a colouring almost surely, including
every internal basis. If a whole pair has no cross zeros, use it for X,Z. ∎

For a general impossibility proof the promising extension is to allow a *coupled* choice of x,z
at each y. For fixed two pair transports this is again a weighted Hall problem between their
conditional distributions on the allowed X–Z edges. Allowing the two transports to vary gives
exactly the rooted triple-coupling problem of §5.1 by disintegration. A proof that some root of
every configuration admits such transports would settle nonexistence. Pairwise Hall inequalities
alone do not give that result: a GHZ neighbourhood admits both pair transports and has no triangle.
Proposition 5.26 below disproves that universal rooted transport conjecture. The perfect-graph special case
gives another screen: if the *orthogonality* graph of one rooted neighbourhood is perfect,
its stable-set polytope is described by nonnegativity and clique inequalities, which the Born
weights satisfy by Bessel. Each part has mass one, so a stable-set decomposition chooses one ray
per part almost surely. Thus every root of a KS example must have an imperfect neighbourhood.
A [quantitative extension](ks/orthogonal_rank.md#even-one-perfect-neighbourhood-can-force-a-strict-gap)
gives a dimension gap at arbitrary common rank. On Route A any deletion making a
neighbourhood bipartite must remove at least nine vertices, and every neighbour
lies on an induced odd cycle using only that vertex from its part.

The sufficient condition in §5.1 asks for a distribution on nonorthogonal transversals through w with the
one-ray marginals of the pure state w. Call this a Born coupling at w. A colouring through w only asks for
one transversal meeting all internal bases. The suggestion after Proposition 5.25 that *some* ray of
every four bases admits a Born coupling is false, even for an irreducible union of real bases in which
*every* ray belongs to a colouring.

**Proposition 5.26 (no Born coupling at any root).** There exist four disjoint real orthonormal bases in
dimension 1296 with no Born coupling at any covering ray. Their K4s admit a distribution with uniform
one-ray marginals. They have no nontrivial common coordinate subspace. The dimension is an upper bound
for this counterexample construction.

*Proof.* First build three bases of a real three-dimensional space H. With ψ the unit vertical vector,
put five unit rays v_j at height h = 5^(−1/4) and azimuth 4πj/5. Consecutive rays of this pentagon are
orthogonal, since (1−h²)cos(4π/5)+h² = 0. Pairwise nonorthogonal selections therefore contain at most
two pentagon rays, but their total Born probability in state ψ is √5. Complete (v_0,v_1), (v_2,v_3),
and (v_4) separately to bases C_0,C_1,C_2. They can be taken disjoint and with no ray parallel to ψ:
any three pentagon rays are independent, their only orthogonalities are consecutive pairs, and the last
two completion vectors can avoid finitely many lines. This is the elementary KCBS pentagon obstruction.

1. **One whole basis of bad roots.** Double H as H₁ ⊕ H₂ and double each C_i block-diagonally. In
   ψ-perp take three planar unit vectors t_j making angles of 120°. The fourth basis W consists of
   f_j = (√(2/3)t_j, ψ/√3) and g_j = (ψ/√3, √(2/3)t_j). Within each triple the negative trine overlap
   cancels 1/3, and between triples the supports in each summand are orthogonal. Rotate the trine in its
   plane so no t_j is orthogonal to any C_i ray. Only finitely many angles are forbidden. Thus every f_j
   sees every ray in H₁, and every g_j sees every ray in H₂.

   Any compatible triple from the three doubled bases lies entirely in one summand. In a hypothetical
   Born coupling at f_j the H₂ triples must have total mass 1/3, from any one basis marginal. Their
   expected count of H₂ pentagon rays is at most 2/3, whereas the required marginals give √5/3.
   The same contradiction holds for g_j using H₁. In particular these failures have an explicit
   linear witness even though each root has compatible triples.

2. **Uniform marginals do work.** Choose a summand uniformly. In its three bases one can sample a
   compatible triple with uniform marginals: sample y uniformly from C_1, then use the two-context
   Hall coupling of §5.1 between C_0 and C_2 in state y. Both sampled rays see y, and averaging over a
   complete basis y gives uniform marginals in C_0 and C_2. Independently sample a uniform f_j for
   an H₁ triple, or a uniform g_j for an H₂ triple. This is a K4 distribution with probability 1/6
   on every ray of each doubled basis and W.

3. **Make every root bad.** Write D_0,D_1,D_2,D_3 for the four six-dimensional bases, D_3 = W.
   On four tensor factors use the four complete product bases B_k = ⊗_{r=0}³ D_{(k+r) mod 4}.
   For any root w in B_k, one factor of w is a W-ray. A Born coupling at w would project in that factor
   to a Born coupling at the W-ray: product overlaps multiply, and summing a product Born marginal over
   the other coordinates preserves the chosen marginal. Step 1 forbids this. Conversely four independent
   samples from step 2, with their settings cyclically relabelled, give uniform marginals on the product
   K4s. Lemma 5.6 gives a colouring almost surely, including any internal bases of the product union.
   Each ray has positive marginal, so every ray occurs in some such colouring. Distinct product bases
   have no shared ray since their local factors come from disjoint bases.

4. **Splitting cannot remove the example.** In six dimensions W has connected bipartite support with
   each doubled C_i: all f's see all H₁ rays, all g's see all H₂ rays, and some C_i ray in each summand
   sees ψ. Fix a product basis and one coordinate. Choose another setting whose pair in that coordinate
   consists of W and a doubled basis. Even-length walks back to the original setting can now connect
   any two values of that coordinate, holding the others fixed at every return step: in each other
   coordinate step out to any neighbour and back. Varying one coordinate at a time connects the whole
   product basis. All remaining covering rays have neighbours there. The support union is connected,
   precluding the common coordinate split of Lemma 5.4. ∎

`python ks/rooted_coupling_control.py` cross-checks the small factor numerically (180 K4s for the
specified real bases), the six pentagon witness gaps, and uniform marginal feasibility. The proof uses
exact counts and trigonometric identities and does not enumerate product transversals.

**Proposition 5.27 (rooted certificates using the blockers).** Keep the internal bases meeting at
least three covers (Lemma 5.5). Further discard any basis assigned positive weight in a fractional
partition of the union by contained bases: nonnegative weights λ_D with Σ_{D containing r} λ_D = 1
at every ray. Indeed Σ_D λ_D = 4 by counting incidences, and every K4 T satisfies
Σ_D λ_D |T ∩ D| = 4. Each intersection has size at most one, so T hits every positively weighted
basis. One may discard bases certified by different fractional partitions simultaneously. In
particular, **three disjoint contained bases are always redundant**: the remaining d rays have
projector sum 4I−3I = I and hence form a fourth orthonormal basis. These four give a partition.
Call the retained bases blockers. Keeping extra bases without testing fractional partitions is safe.

Fix a ray w and let F consist of the retained blockers missing w.

* If a ray a from another cover meets every member of F (belongs to each) and |⟨a,w⟩| > 1/3, there is
  a colouring through w and a. Indeed Lemma 5.9 extends the pair to a K4, which already hits every
  active basis. If F is empty, the existence of any K4 through w suffices; this is automatic for d ≤ 19
  by Corollary 1.17 applied to a triangle-free neighbourhood.
* More generally choose X,Y,Z for the three remaining bases, and use any distribution on (x,y,z)
  with the Born marginals of w supported on x∼y and y∼z. At least one such distribution exists
  by the two Hall transports in Proposition 5.25. There is a colouring through w if

      E[ 1_{x ⟂ z} (1 + #{D in F : x and z both belong to D}) ] < 1.

  For D in F the expected number of hits by x,y,z is one: the fourth-cover rays of D have weight zero
  in w. The number of hits lies in {0,1,2}, and two hits are possible only from x,z. Therefore
  Pr(miss D) = Pr(x,z both in D). A union bound over misses and the event x ⟂ z gives the result.
  Duplicate rooted remnants need only be counted once. This test permits some incompatible endpoint
  pairs and keeps the contributions of bases that actually require hitting. It gives a sufficient
  upper-bound test for an explicit transport; failure of a chosen transport proves nothing.

**Corollary 5.28 (few active bases).** In dimensions 6–13, a four-cover KS example needs
at least four retained blockers even after the redundancy removal in Proposition 5.27.
Every ray misses at least two retained blockers.

*Proof.* Each ray lies on a transversal since otherwise its neighbourhood gives
a three-context paradox in dimension below twenty. A transversal through any ray
can also hit any one prescribed basis, by the [grouped projection argument](ks/hit/README.md).
Through dimension nine the [equality argument](ks/one_more.md) already suffices.
A ray missing none also extends to a colouring. With at most two retained blockers
these facts give a colouring. With three, either two intersect and a shared ray
misses at most one, or all three are disjoint and every K4 hits them by Proposition
5.27. ∎

**Dimensions nine and ten.** The [full-row projection argument](ks/hit/hidden.md)
handles two further bases through dimension ten. It applies at arbitrary
rank and also proves that failure at a root in a prescribed graph at
d = 10 forces **D/r > 10 + 1/149**. An independent proof in dimension
nine uses [117 cases](ks/hit/README.md). Every ray in a KS example in
this range would miss at least three retained blockers.
There is also a transversal meeting [any five specified bases](ks/hit/five.md)
when the root may be chosen freely. If no ray belongs to three of the
five, subtract the four cover resolutions from the five basis resolutions.
The trace of the cube forces all rays omitted by the five bases to be
pairwise orthogonal. One more certificate then gives a transversal
through any doubly used ray. In an obstruction with [six blockers](ks/hit/six.md),
some ray must lie in three. The triples of labels that occur have empty
total intersection. Through dimension ten there are
[two nonorthogonal rays with complementary triples](ks/hit/complement/triple10.md)
even for equal-rank projections. This follows by averaging over the
triply used vertices with a common projection onto the span of
omitted vertices. There must be [at least four vertices with three
labels each](ks/hit/fourtriples/four.md). If complementary contacts are
forbidden by the graph then [D/r > d + 2·10⁻⁹](ks/hit/complement/gap.md).
In a shortest list of six bases for rays, [the
three-factor trace inequality](ks/hit/disjoint.md) forces the two
unions of three rows to intersect. In dimension ten the intersection
has [at least five rays](ks/hit/mixed.md), with
[at least two nonorthogonal pairs](ks/hit/oneedge.md).
The proof first [excludes three crossings](ks/hit/threecross.md).
Four crossings would be [linearly independent](ks/hit/four_independent.md)
and contain a [triangle of contacts](ks/hit/triangle.md).
Comparing the two remaining singleton groups along a triangle edge
excludes [four double memberships](ks/hit/puretriangles.md).
A [modified estimate](ks/hit/mixed.md) excludes a triple membership
at the fourth crossing. Every ray occurring at
least twice in the six must have [at least five contacts](ks/fourk6/README.md)
in each other cover. A useful intermediate
result in every dimension is that, for a shortest list of length at
most eight, [at most d − 2 rays](ks/hit/line.md) can occur at least twice
among any three rows.

**[Degree versus dimension](ks/hit/degree.md).** Suppose a transversal through a
vertex of allowed degree m cannot hit k further d-cliques missing it.
For k = 1, 2, 3, 4 respectively, any rank-r representation of the
prescribed orthogonalities has D/r − d strictly greater than
(87−4m)/364, (281−16m)/1469, (233−16m)/1526, (89−8m)/879.
In the first two cases a count by covers and memberships gives
additional bounds of 1/2308 for m ≤ 23 and 1/1697 for m ≤ 18.
For three rows the [degree-fifteen argument](ks/hit5/README.md) gives
a gap greater than 1/154 at m ≤ 15.
These hold in every dimension. At D = dr one needs at least
**24, 19, 16, 12 neighbours**, respectively. For one further clique,
the same proof gives D/r > d + (157−12d)/640 through d = 13.
Only trace products containing the root or a retained group enter the
proof, so the rounding bound is independent of the ambient dimension.

**Short support in arbitrary dimension.** [A pair estimate](ks/pair_labels.md)
gives an overlap cap of (k²+k+1+η)/(k²+3k+3+η) when the two endpoints
cannot extend to a transversal meeting k further bases missing them
(η = k mod 2). In particular a ray with at most three contacts into
one cover can hit any two further bases, and a ray with at most two
contacts can hit any four. At any ray seeing at most four
members of one other cover, a transversal can hit [any three further
bases simultaneously](ks/hit4/README.md). Twenty test vectors suffice.
Project them onto the rays and require the sum of their projected Gram
matrices to be identical in all seven bases. This includes the rays
of zero probability. The same 65 integer certificates give a
[gap of at least 1/15 in D/r](ks/hit4/gap.md) for a failed extension.
With just three allowed contacts in a cover, failure to hit
[four additional bases](ks/fourfour/support3.md) or
[five](ks/support35/README.md) gives a gap of at least 1/7 or 1/8,
respectively. For [six further bases](ks/support36/README.md)
only two of 196 omission patterns survive at support three, and
none at support two. Hence a triply used ray in the six-blocker case above needs at least five contacts
in each other cover. The [full exclusion](ks/nine.md) uses these restrictions.

**Corollary 5.29 (independent blocker constraints and projector rank).** Work with incidence
vectors b_D ∈ ℝ^(4d) of all contained bases D. Let U₀ be the span of the cover rows and any
internal rows already known to be hit by every K4, including those discarded in Proposition 5.27.
Write k for the dimension added to U₀ by all remaining basis rows. A four-cover KS example needs
k ≥ 4 in d = 6–13. In particular its rank-one ray projectors must span a real space of
dimension at most 4d−7. In **dimension nine** the stronger bounds are
**k ≥ 6** and projector span of dimension **at most 27**.
In **dimension ten** one needs **k ≥ 6** and the projector span has
dimension **at most 31**. In dimension eleven one needs **k ≥ 6**
and the projector span has dimension at most 35.

*Proof.* Choose k actual remaining bases whose rows span the quotient. A K4 hitting all k satisfies
every basis constraint: its incidence vector minus the constant vector (1/d)1 annihilates U₀ and
these k rows, and therefore annihilates every basis row. Apply the proof of Corollary 5.28 just to
the chosen bases. For example, with three generators in d ≤ 13 a ray shared by two allows the third
to be hit by Corollary 5.28. Three disjoint generators are already hit by every K4. In dimensions nine and ten
the [five-basis result](ks/hit/hidden.md) rules out k ≤ 5.
In dimension eleven the [four-row result](ks/hit/eleven/four.md) and its
[five-row extension](ks/hit/eleven/five.md) also exclude k ≤ 5. The proof
handles the [case of multiplicity at most two](ks/hit/five.md#dimension-eleven-with-multiplicity-at-most-two)
separately. At higher multiplicity it uses the negative eigenspaces of
symmetrized products of two projections and eight additional integer certificates.
This reasoning does not limit the total number of internal bases.

The map b ↦ Σ_r b_r P_r sends every basis row to I. The span of all basis rows has dimension
dim U₀ + k, and hence contributes dim U₀ + k − 1 kernel dimensions. Since the four disjoint cover
rows are independent, the projector rank is at most 4d−3−k. This incidence bound applies with
internal blockers, including where the K4-free hypothesis of Proposition 5.20 is unavailable.
For an actual dimension-six candidate, a projector rank of at least 18 suffices to rule out KS
without listing its K4s. ∎

**Uniform gap for five generators.** In any graph of prescribed
orthogonalities as above, if no transversal hits five specified
d-cliques simultaneously and d ≤ 10, [the quantitative five-row
argument](ks/hit/fivegap.md) gives **D/r > d + (21−2d)/471** for
rank-r projections. The bound also applies to an uncolourable graph
with at most five independent generators in Corollary 5.29. The proof
controls the total squared overlap between omitted vertices by
(49/2)(D−dr), allowing every clique to have unused dimensions.
The [six-row argument](ks/hit/sixgap.md) also gives **D/r > d + 1/3000**
through dimension ten for any blocking list in which every vertex
occurs at most twice. Through dimension seven **D/r > d + 1/750**
holds for up to six additional rows with arbitrary membership counts.

**Implication for the existence problem.** A proof of universal colourability can still look for a
root that extends while satisfying the actual blockers, or a state and a K4 mixture as in Lemma 5.6.
It cannot require exact Born marginals at a covering root of every irreducible input. For d = 6 the
new incidence and overlap tests apply to the asymmetric, non-parity cases as well as the parity
normal form of Corollary 5.23. Transitive and Pauli cases already have the separate reductions of
Corollary 5.7 and Theorem 5.8. The K4-free route has no transversal to extend; there the local GHZ,
rank, symmetry and phase obstructions in §§5.8–5.11 retain their original scope. The [Route B construction](ks/four64/route_b.md) gives a common blocker in dimension 192.

### 5.14 H33: building a four-context KS set from it

The template of §5.15 puts ψ in B₄ and completes the points and both line contexts of H33
to the other three bases. Theorem 5.32 proves that every such completion is colourable in
dimension 20. The geometric model and earlier experiments below are reproduced by
`ks/h33_attempt.py` (log `ks/h33_attempt.log`).

**Theorem 5.30 (H33 cannot be used in Route A).** Let B₁, …, B₄ be orthonormal bases of ℂ^D (any D). Suppose some ray w
has a neighbourhood whose non-orthogonality graph is H33. Then the union contains K4s, so the K4-free route is closed.

*Proof.*
1. By Theorem 1.2 the realization of H33 is unique. In particular, each B-line and each distinct C-line parallel to it
   have overlap exactly 1/2.
2. 1/2 > 1/3, so by Lemma 5.9 each of these 24 pairs lies in a K4. ∎

So a KS set built on H33 must use Route B: internal bases meeting ≥ 3 covering bases have to block those K4s. Among
the known GHZ graphs, H33 is the only one whose forced realization breaks the Route-A bound:

| graph | cross overlaps of its known realization |
|---|---|
| H36 | 1/4 |
| H39 | at most 1/3 |
| Perkel | exactly 1/3 (Gram matrix I + A/3, rank 37) |
| H37 | 0.51 in the certified realization, but H37's realizations are not unique, so no obstruction follows |

**The state-averaging test here.** By Lemma 5.6, a state ρ whose Born vector is a convex combination of K4 indicators
shows that V is not KS. For ρ = |y⟩⟨y| this is the per-ray condition of §5.1. In the form used below, NCF(y) is the
largest weight of K4 mixtures through y; NCF(y) = 1 means y can carry the 1 of B₄.

**Structure of the H33 realization (exact, `ks/h33model.py`).**
* **Class subspaces.** ℂ²⁰ = V₁ ⊕ V₂ ⊕ V₃ ⊕ V₄, one 5-dimensional subspace per parallel class.
  * V_i is spanned by the class sum u_i and the two Fourier blocks of that class.
  * The lines of class i lie in V_i. Points and ψ spread over all four V_i with weight 1/4 each.
* **Natural completions.** In each Fourier block the six relevant directions are 30° apart. The block-pure completions
  B′ = {β_k} and C′ = {γ_k} make B₂ and B₃ **block-diagonal**: 5 rays in each V_i.
* **Ten equiangular lines.** Inside V_i, the components of ψ, of the points and of everything below run over 10
  equiangular lines with overlap 1/3. All their triple products are real (±1/27), so this is the maximal system of
  10 equiangular lines in ℝ⁵.
* **Duality W (exact).** There is a unitary involution W with W ψ = the point (0,0). W maps B₂ and B₃ onto themselves,
  fixing the 4 lines through (0,0) and exchanging the other 8 with the β's (resp. γ's). Consequently:
  * Each point a is itself a GHZ state for (B₂, B₃, B₄) whenever B₄ contains ψ and 8 specific vectors (its "dual
    points").
  * The neighbourhood of a is then an exact copy of H33. Its lines are the 4 lines through a plus the 8 β's (resp. γ's).
* **Orbit.** Γ = ⟨AGL(2,3), W⟩ has an orbit of **10000 = 10⁴ rays** through ψ (`ks/h33orbit.py`).
  * The orbit is a product of the four 10-line systems. All overlaps are multiples of 1/6.
  * Every orbit ray carries its own copy of H33: 9 orbit rays, 12 rays of B₂ and 12 of B₃. It is a GHZ state as soon
    as B₁ contains its 9 "points".
  * No orbit ray is orthogonal to a full 9-context. The 72 dual points of the 9 points are distinct, and no two of the
    dual 8-sets are mutually orthogonal.

**Attempts in d = 20. All of them fail.**

| design | GHZ rays | K4s | internal bases (≥ 3 pieces) | outcome |
|---|---|---|---|---|
| random completions, random B₄ | ψ | 80408 | – | every other ray of B₄ has NCF = 1; the uniform state on ψ⊥ is a K4 mixture |
| symmetric completion, random B₄ | ψ | 7448 | – | uniform state on ψ⊥ is a K4 mixture |
| block-aligned (B₄ = {e, β} in every block) | ψ | 512 | 111 (65) | all 512 K4s meet every internal basis once |
| W-symmetric, B₄ = W(B₁) | ψ, (0,0) | 1184 | 14 (0) | all K4s are colourings; uniform state on {ψ, a₀}⊥ is a K4 mixture |
| second copy of H33 with an orthogonal state in the same three bases (`ks/h33copies.py`) | – | – | – | not found (best penalty 2.7, 30 starts per placement) |

* Contextual states orthogonal to ψ do exist: NCF ≈ 0.80 for the symmetric completion and ≈ 0.96 for random ones
  (`ks/h33ctx.py`, smoothed search, checked on ψ itself). So the per-ray test alone does not rule out d = 20.
* The failure is structural. With block-diagonal B₂, B₃, a K4 must take its B₂- and B₃-rays from the same V_i. The
  only internal bases inside B₂ ∪ B₃ are the 14 "block switches", and those meet only two covering bases.
* Section 5.19 explains why every completion in this dimension admits a colouring, including
  choices mixing the four class subspaces and containing genuine internal blockers. Higher-dimensional
  H33 lifts with the original span mixed into extra directions remain open.

### 5.15 H33: a gadget inside the four covering bases

**H33 as a three-basis gadget.** Write A for the nine points, B and C for the two copies of the
twelve lines, and ψ for the state of §1.1. Complete A, B and C to bases B₁, B₂ and B₃ of ℂᴰ,
D ≥ 20, and put ψ in B₄. We consider disjoint covers, as any shared ray already gives a colouring
(§5.1). In a KS colouring, assigning 1 to ψ would force the choices in the first three bases to be
a point and two distinct parallel lines through it. Thus ψ is forced to 0 for every completion.
The same argument works for any three-context GHZ graph. What distinguishes H33 is the overlap
1/2 between each of its 24 ordered pairs of distinct parallel B- and C-lines. Lemma 5.9 extends
each pair to a K4, a pairwise non-orthogonal transversal of the four bases. These are at least
24 distinct K4s. Each uses an added ray of B₁ and a ray of B₄ other than ψ.

**Which internal bases can block these K4s?** Every basis in the union contains ψ, all nine points,
or three lines from one copy in each of the four parallel classes (the choice of copy can vary by
class). These are mutually exclusive possibilities. To see this, evaluate the basis in state ψ.
Apart from ψ itself, only the original points and lines have positive probability. If k points and
l lines occur then 4k + 3l = 36. For k = 6 the three remaining points support at most one line,
with two copies. For k = 3 collinear points, only the two parallel lines disjoint from them are
available. Three noncollinear points leave one line free in each of three directions and none in
the fourth, giving at most six copies. Both cases fall short. For k = 0 every direction must
contribute three lines. Taking both copies in one direction allows only two lines there, the two
copies of the same line. This gives exactly 16 possible line selections, plus A. The 16 are
possible original-ray selections, independent of whether the rest of a particular cover completes them.

Every K4 through a distinct parallel pair hits all 16 line selections. In D = 20 even a basis
containing A cannot block it. Indeed the point–line incidence matrix divided by √12 has a single
singular value equal to 1 (its product with its adjoint is (3I + J)/12, with J the all-ones matrix). Thus the point span and either
line span intersect in ℂψ and together span dimension 9 + 12 − 1 = 20. No added B₂- or B₃-ray
can be orthogonal to all of A. A basis containing A therefore uses only B₁ and B₄, and every K4
hits it by Lemma 5.5. **In dimension 20 a blocker for any of the 24 pairs' K4s must contain ψ.**

Such a blocking basis E must also contain **at least eight of the other 19 rays of B₄**.
In the coordinates of §5.14 write the 20-space as U ⊕ (ℂ⁸ ⊗ ℂ²), where U is the four-dimensional
span of the class sums and R = U ∩ ψ⊥. The three spaces of added rays are respectively
R ⊕ (ℂ⁸ ⊗ ε), ℂ⁸ ⊗ β and ℂ⁸ ⊗ γ. The three directions ε, β, γ have nonzero pairwise overlaps.
The B₂- and B₃-rays of E therefore occupy orthogonal coefficient spaces in ℂ⁸, of total
dimension m. Orthogonality restricts its B₁-rays to R plus the remaining 8 − m coefficient
dimensions along ε. Thus E uses at most m + (3 + 8 − m) = 11 rays from the first three covers.
At least nine come from B₄, including ψ. By Lemma 5.5 it must also use added rays from at
least two different original covers to block a K4. Proposition 5.31 classifies all these bases
simultaneously, and Theorem 5.32 shows that each parallel pair has a colouring.

**Generic completions are colourable for every fourth basis containing ψ.** Suppose every ray
added to one of B₁, B₂, B₃ is non-orthogonal to every ray in the other two. Any basis containing
an added ray then meets at most two covers and is redundant by Lemma 5.5. Of the remaining bases,
one containing ψ is just B₄, one containing A uses at most B₁ and B₄, and a line selection is
already hit. Thus every K4 through a distinct parallel pair is a colouring, in every D ≥ 20.
The hypothesis holds on an open set of full measure for independently Haar-chosen completions.
Each original ray has squared projection strictly below one on the other context spans (1/4,
1/3 or 1/2). For any two of the three complementary projectors, the trace of their product is
D − 18 > 0 by the Gram entries in §1.1. Hence none of the finitely many overlaps required to be
nonzero vanishes identically. For comparison, the smallest such moduli in the stored real
`H33_alt.npz` and `H33_alt_balanced.npz` are both approximately 0.000420 (floating-point data).

Earlier linked completions of H36 also admitted colourings in the tested cases
(`ks/ghzgeom.py`, `ks/ghz_gadget.py`, `ks/ghz_gadget2.py`). In general a basis assembled from
two covers corresponds to a common coordinate subspace and its orthogonal complement. Its
colouring constraint follows from pairwise non-orthogonality alone (Lemma 5.5).

### 5.16 H33: reversing the Xu–Chen–Gühne reduction (arXiv:2001.07656)

Take ψ as the state, delete ψ and the rays orthogonal to it, and require exactly one 1 in the
remnant of every contained basis missing ψ. This is the Xu–Chen–Gühne (XCG) reduction. For H33
the positive rays are precisely A, B and C. Its three cover equations alone are infeasible for
a classical assignment, by the point and parallel lines argument of §5.15. XCG also admits
proofs using more equality constraints, such as the 10-event reduction of the 18-ray CEG set
(`ks/xcg10.py`).

**Reverse-XCG criterion.** The union is KS iff the reduction is infeasible at every ray y of B₄.
A colouring restricts to a solution at its chosen y. Conversely, extend a reduced solution by
assigning 1 to y and 0 to all rays orthogonal to y. In H33, ψ supplies one certificate. At a
fourth-basis ray in a parallel-pair K4 the three cover equations have a classical solution, so
a certificate there must use internal bases. Section 5.18 bounds how many such rays are unavoidable.

**A family excluded even with specially chosen line completions.** For parallel class i let uᵢ
be the normalized sum of its three B-lines, also the normalized sum of its three C-lines.
The uᵢ are orthonormal, ψ = (Σᵢ uᵢ)/2, and the two line spans intersect in U = span{uᵢ}.
Put R = U ∩ ψ⊥. If R is spanned by rays of the point basis B₁, the completed union has a KS
colouring for **every** completion of B and C and every B₄ containing ψ, in any D ≥ 20.
It suffices that, for just one class i, the projection of uᵢ onto R belongs to the span
of the B₁-rays lying in R. The same sufficient condition holds with B₄ in place of B₁.

*Proof.* First consider a K4 (a,b,c,y) through a distinct parallel pair b,c. It is a colouring if
a or y belongs to U. It hits every line selection by §5.15. In a basis E of either remaining type
(ψ or A), all B₂- and B₃-rays are added rays, orthogonal to U. If the K4 missed E, expand
⟨a,y⟩ in E. Terms from B₁ vanish against a and terms from B₄ vanish against y. The other terms
vanish against whichever of a,y belongs to U, contradicting ⟨a,y⟩ ≠ 0.

Fix a class i satisfying the hypothesis. Its six lines span a five-dimensional Vᵢ (§5.14).
If y sees no distinct parallel pair in this class and ⟨uᵢ,y⟩ ≠ 0, the class sum forces y to see
at least one line of each copy. It can therefore see only the two copies of the same line.
The other four lines are independent (their Gram eigenvalues are 1/2 and 3/2, each twice).
Their orthogonal complement in Vᵢ is the direction of the projection of any point on that line.
The projection has norm 1/2 and overlap 1/6 with uᵢ (§5.14). Consequently such a y satisfies
9|⟨uᵢ,y⟩|² ≤ ‖P_{Vᵢ}y‖², also true when ⟨uᵢ,y⟩ = 0.

Sum over B₄ other than ψ. The left side sums to 9(1 − 1/4) = 27/4 and the right to 5 − 1/4 = 19/4.
Some y violates the inequality and hence sees a distinct parallel pair b,c in class i.
Since y ⊥ ψ, ⟨P_R uᵢ,y⟩ = ⟨uᵢ,y⟩ ≠ 0. Expanding P_R uᵢ in the stipulated B₁-rays gives an
a ∈ R with both ⟨a,y⟩ and ⟨a,uᵢ⟩ nonzero. Such an a sees every line of class i because the
projection of each line onto U is uᵢ/√3. The four rays give the required colouring.

For the B₄ version, sum instead over the added rays of B₁, all orthogonal to ψ. The nine points
each contribute 1/36 to the uᵢ weight and 1/4 to the Vᵢ weight, so the two totals in the same
inequality are 27/4 and 11/4. Some added ray a sees a parallel pair and has ⟨a,uᵢ⟩ ≠ 0.
Expanding P_R uᵢ using the B₄-rays in R now supplies y. ∎

### 5.17 H33: nine-neighbour supports and covariant constructions

**Even transitivity on the fourth basis is impossible for this H33 lift.** The root ψ lies in
no K4. Each distinct parallel line pair lies in a K4 by Theorem 5.30, so some other ray of B₄
does lie in one. These two types cannot share an orbit under any symmetry preserving B₄ and
the other covering bases as a family. This rules out a transitive fourth basis even if the group
is non-abelian, the other three actions are intransitive, or internal bases are allowed. The
10,000-ray orbit in §5.14 moves between different choices of bases and does not provide that
transitivity for a fixed cover.

**A restriction on other K4-free candidates, without a symmetry assumption.** The [general nine-neighbour bound](ks/no9.md) gives D ≥ 34. The next special case is sharper. Suppose a root
has nine neighbours in one basis and twelve or thirteen in a second. It must have **at least
36 neighbours in the third**, so D ≥ 44 by Corollary 1.5. In particular **a K4-free four-cover
in dimensions 20 and 21 must have at least ten neighbours per other basis** (dimension 19 is excluded). Indeed in these
dimensions each local context has size at most D − 8 ≤ 13, while Theorem 1.2 gives at least
twelve in each of the other contexts whenever one has nine.

*Proof.* Write A for the nine neighbours and B for the twelve or thirteen. Write pₓ for the
Born weight at the root and choose phases so the root amplitudes are positive. Theorem 1.2
gives three facts for either of the other contexts. Each ray sees a triple of A, its overlap
with each of those points equals √pₓ, and each point pair has total covering weight 1/12.
For twelve B-rays these triples are the affine lines, each of weight 1/12. For thirteen
B-rays there are 39 pair incidences covering 36 pairs, so repeated pairs account for at most
six incidences (a pair of multiplicity m ≥ 2 costs m − 1 excess incidences). Every ray of
weight below 1/12 has all three of its pairs repeated. There must be at least two such rays,
since a repeated pair occurs, and at most two by the six-incidence bound. They have the same
triple and their weights sum to 1/12. The twelve distinct triples again form the affine plane.

In each B-line bundle replace the rays by the unit vector proportional to their weighted sum
Σ_b √p_b b. The twelve new rays are orthonormal, still span the root, and have overlap 1/√12
with each of their incident points. The resulting three contexts remain triangle-free because
an original B-ray meeting a C-ray's point triple is orthogonal to that C-ray. At most one
B-line has been replaced by a combination of two rays.

Fix an original C-ray c with point triple T. For a point a outside T, the identity
(Π_B + Π_C)a = (a + ψ)/2 from Theorem 1.2, applied to the compressed contexts, gives

    Σ_{b through a, b disjoint from T} ⟨c,b⟩ = √(3p_c).

Here b runs over the twelve compressed lines. A noncollinear T leaves three disjoint-from-T
lines, each with a point belonging to it alone and each meeting the other two. The equations
at the singly covered and doubly covered points are incompatible. This can also be checked
on T = {(0,0),(1,0),(0,1)} by affine symmetry. Thus T is a line and both of its parallels
have overlap √(3p_c) with c. At least one of those two parallels is an original, unsplit B-ray.
Lemma 5.9 caps that overlap at 1/3 in a K4-free cover, so p_c ≤ 1/27. The C-rays on *each*
line T have total weight 1/12 by the point-pair equation. Each line needs at least three
C-rays, proving the bound. ∎

The count 36 is attainable for the **local** overlap conditions when B has twelve rays.
Replace each C-line by three orthonormal rays whose normalized sum is the original line,
using two private orthogonal dimensions per line. Each new ray has probability 1/36 and
overlap 1/(2√3) on the old parallel edges. This gives a three-context GHZ neighbourhood in
dimension 44 with every cross overlap at most 1/3. Extending it to four K4-free bases remains open.

**General covariant setting.** Let a group Γ (|Γ| = D) act regularly on all four bases. Then B_4 = {δ_g} and
B_k = {λ_g b_k} with b_k a unitary element of ℂ[Γ]. The union is KS iff the neighbourhood of δ_e is
triangle-free. ψ = δ_e's class-k neighbours are λ_g b_k with b_k(g⁻¹) ≠ 0.

**Commuting-span obstruction (proved).** In any three-context GHZ paradox the context spans S_k cannot pairwise
commute. Otherwise F = Π₁+Π₂+Π₃ is diagonal with eigenvalues in {0,1,2,3}, and Σ f(f−1)(f−2) = 6·#{f = 3} ≥ 6 > 0,
contradicting the trace identity.
* **Consequence for covariant Route A.** If the neighbour positions of each class are cosets of
  subgroups (b_k supported on a coset), the spans S_k are coordinate subspaces ℂ[·] of ℂ[Γ]. These commute, so the
  construction is **impossible**. This applies to abelian and non-abelian regular actions alike.
* For H33 the two line spans intersect in dimension four. In each parallel class the B–C
  cross Gram is (J − I)/2, with singular values 1, 1/2, 1/2. The principal angles of 60°
  give a direct witness of noncommutation. Even just the B- and C-supports cannot both be cosets. The fourth-basis orbit argument above also excludes non-coset
  transitive lifts of H33.
* For comparison, H36, H39 and Perkel have pairwise intersection ℂψ
  (`ks/intersections.py`). Their known realizations obey the 1/3 cross-overlap bound, so the
  H33 parallel-pair argument leaves them open for Route A. Non-coset group-algebra unitaries
  must have zero autocorrelation off the identity. The bounded support and non-abelian
  searches (`ks/flatsupport.py` and below) concern such alternative constructions. H37 has
  unequal context sizes and a nonunique realization (§4.3), so the modulus of one observed
  overlap does not decide the corresponding lifting question.

**Earlier abelian comparisons.** For a regular abelian action the basis seeds are Fourier-flat
and the supports of the pairwise overlaps are the Fourier supports of the relative phase
functions. Quadratic stabilizer phases always admit a K4 (Theorem 5.8). For cubic phases
on ℤ₂ⁿ, n = 5, 6, 7, 8, the search in `ks/covariant4.py` found minimum counts per vertex
of 24, 96, 204 and 214 in the respective runs.

**Generic non-abelian search** (`ks/nonabelian4.py`). The numerical search uses a Newton–Schulz polar factor of
the convolution operator, and the smooth K4 count of the whole covariant 4-partite structure is minimized. Groups:
SL(2,3), S₄, D₁₂ (24), D₁₃ (26), Heis₂₇, S₃×S₃, A₄×Z₃ (36), Z₁₃⋊Z₃ (39, the symmetry of the Z₁₃ graphs), Z₇⋊Z₃×Z₂ (42),
S₄×Z₂ (48), Z₁₉⋊Z₃ (57, Perkel's symmetry) and A₅ (60).
* In every run the K4 loss drops only to 21–42 % of its start, and all supports stay full
  (`ks/na_*.log`). There is no sign of a sparse K4-free configuration.

### 5.18 H33: orthogonal GHZ states for completed contexts

For three fixed complete bases, call a ray a GHZ state if its positive support contains no
pairwise non-orthogonal transversal triple. Route A asks for a full fourth orthonormal basis
of such states. Two families of H33 completions admit an exact description of **all** their GHZ states.

* **Generic completions in any D ≥ 20.** Under the nonzero-overlap hypothesis of §5.15 the
  unique GHZ ray is ψ. If a state sees an added ray x, expand the state's squared norm by
  inserting the other two resolutions of the identity. Some nonzero term gives two mutually
  non-orthogonal rays seen by the state. Both see x, giving a triangle. Thus a GHZ state
  lies in all three original spans, whose intersection is ℂψ (§5.15).
* **The block-pure completion in D = 20.** Use the coordinates of §5.14 (`ks/h33model.py`).
  Complete A by any basis of R and the eight εₖ, B by the eight βₖ, and C by the eight γₖ.
  The unique GHZ ray is again ψ. To see this, suppose a GHZ state y sees εₖ. In B₃ the
  neighbours of εₖ are the three lines of its class and γₖ. All four see βₖ. Expanding
  ⟨εₖ,y⟩ in B₃ gives a common neighbour of εₖ and y, so y must be orthogonal to βₖ.
  Interchanging B and C gives y ⊥ γₖ as well. The two span the k-block, a contradiction.
  Thus y has no ε-component. If y sees a point, that point sees both βₖ and γₖ for every k.
  These two see each other, and a nonzero χₖ-component of y would see both. If y sees no point,
  orthogonality to the point span already kills every χₖ-component. Either way y ∈ U.
  If a basis ray r of R sees y, some class i has ⟨r,uᵢ⟩⟨uᵢ,y⟩ ≠ 0. Then r and any distinct
  parallel B- and C-lines of class i give a supported triangle. Hence y ⊥ R and y ∝ ψ.

**A bound for every completion.** In each of B₁ and B₄, mark the rays in a K4 through at least
one of the 24 distinct parallel pairs. At least three rays are marked in each basis. If exactly
three are marked in either basis, the union has a KS colouring. Thus **an H33-based KS example
would need at least four marked rays in each basis**. Any orthogonal family of GHZ states for the three completed H33 contexts
has size at most D − 3, even if it omits ψ. In D = 20 this gives at most 17 for arbitrary
completions. Theorem 5.32 settles colourability when the fourth basis contains ψ.

*Proof.* Count in B₄ first, and let E project onto its marked rays. Fix a parallel pair b,c
in the real-positive H33 gauge and put δ = ⟨b,Ec⟩. Let P project onto their common neighbours
in B₁ and Q onto their *unmarked* common neighbours in B₄. P and Q have orthogonal ranges,
since an edge between them would mark its B₄ endpoint. Thus I − P − Q is a projection. The
three matrix elements between b and c of P, Q and I − P − Q are 1/2, 1/2 − δ and δ − 1/2,
by expansion in the two bases. Their absolute values sum to at most one by Cauchy–Schwarz.
Hence |1/2 − δ| ≤ 1/4 and Re δ ≥ 1/4.

Let L, M be the projectors onto the original B- and C-line spans. Summing over the 24 pairs
gives 6 ≤ tr E(LM + ML) ≤ 2 rank E, since LM is half the sum of |b⟩⟨c| over these pairs.
For a unit v, ⟨v,(LM + ML)v⟩ = 2 Re ⟨Lv,Mv⟩ ≤ 2, with equality only on U. At rank three
every marked ray therefore belongs to U and its parallel-pair K4 is a colouring by §5.16.
Exchanging B₁ and B₄ gives the other count. For the family bound, extend any orthogonal GHZ
family to a fourth basis, which may omit ψ or share rays with the first three. Mark a fourth-basis
ray when it sees all three members of a transversal triangle containing a parallel pair. The
same P,Q argument proves the count of three with this definition even for shared rays. Every
GHZ state in the family is unmarked. ∎

**Comparison with the larger graphs.** `ks/ghzmilp.py` enumerates normalizing rays r* in B₁,
sets ⟨r*,y⟩ = 1 and y ⊥ ψ₀, and requires a zero overlap in every triangle. Some r* on a unit
state has overlap at least 1/√d, so a component bound of √d + 1 suffices. The two-copy H36
control recovers a second orthogonal GHZ state. The table records the solver outcomes for the
specified floating-point completions (Haar or translation-adapted).

| graph | d | completion | triangles | GHZ state ⊥ ψ₀? |
|---|---|---|---|---|
| H36 | 26 | random | 11816 | **none** (26/26 infeasible) |
| H36 | 26 | symmetric | 3410 | **none** (26/26 infeasible) |
| H39 | 37 | random | 39408 | **none** (37/37 infeasible) |
| Perkel | 37 | random | 27378 | none found (36 infeasible, 1 time limit) |
| H39 | 37 | symmetric | 5088 | undecided: r* ∈ completion rays (18) infeasible; r* ∈ I₁ undecided (30-min MILP limit) |
| Perkel | 37 | symmetric | 4122 | undecided: r* ∈ completion rays (18) infeasible; r* ∈ I₁ undecided (30-min MILP limit) |

The infeasible runs test whether the specified ψ₀ has an orthogonal GHZ partner. A family
omitting ψ₀ is a separate question. The H33 uniqueness proofs above cover arbitrary complex
states and use exact support identities. The affine-plane counts and local Gram calculations
can be reproduced with `python ks/h33_completion_checks.py`.

### 5.19 H33: all dimension-20 completions with the GHZ ray in the fourth basis

Complete the nine points A and the two twelve-line contexts B,C of H33 to B₁,B₂,B₃ in
ℂ²⁰. Let B₄ be any orthonormal basis containing ψ. **Every such union is KS-colourable.**
For disjoint covering bases, each of the 24 distinct parallel B–C line pairs occurs in a
colouring that hits every contained basis. We prove the disjoint case below. Shared covering
rays already give a colouring by §5.1.

Write A′, B′, C′ for the 11, 8, 8 added rays. Use unit representatives and write Pᵥ for
the rank-one projector of a ray v.
The sum of their 27 projectors satisfies

    L = Σ_{v ∈ A′ ∪ B′ ∪ C′} Pᵥ = 3I − (Π_A + Π_B + Π_C) ≤ (3/2)I.

Indeed the H33 event frame operator Π_A + Π_B + Π_C has eigenvalues 3, 2 and 3/2 on its
20-dimensional span (§1.1). Thus if two orthonormal subsets of the added rays have no ray in common, the sum of their
span projectors is bounded by (3/2)I.

**Proposition 5.31 (classification of the contained bases through ψ).** There is a unique
largest orthonormal set S of added rays that can replace a subset of B₄ in a basis through ψ.
Put W = span S and Y = B₄ ∩ W. Then S and Y are two bases of W. Form the bipartite graph on
S and Y with edges for nonzero overlap. Every contained basis through ψ keeps B₄ outside W.
In each connected component it takes either the whole S-side or the whole Y-side. Every such
choice gives a basis. With h components this gives exactly 2ʰ bases through ψ, with h ≤ 5.

*Proof.* For a contained basis E through ψ, its rays outside B₄ are added rays because all
original events have positive probability at ψ. Denote this subset by S_E. Its span is the
orthogonal complement of span(E ∩ B₄), so it is spanned by a subset of B₄. In particular
the projectors onto span S_E and span S_F commute for any two bases E,F through ψ.

Remove the rays common to S_E and S_F from both sets. The residual span projectors still
commute, since the common-ray projection is a subprojection of both original projections.
The two residual sets are disjoint, so the sum of their projectors is bounded by (3/2)I.
The product of two commuting projections projects onto the intersection of their ranges.
A nonzero intersection would give eigenvalue 2 in the sum, so the residual ranges are orthogonal. This proves that the union S of *all* S_E is orthonormal.
Its span W is a sum of B₄-coordinate subspaces and hence is itself B₄-coordinate. In particular

    E⋆ = S ∪ (B₄ ∖ Y)

is a contained basis through ψ, so the union defining S is attained in a single basis.
The bound |S| ≤ 11 follows from §5.15 applied to E⋆. Equivalently, if G is the Gram matrix of
the 27 unit added rays, 3I − 2G has rank 11 by the spectrum above. Its principal submatrix on
S is the identity.

For a given cover this also tests any proposed subset J of B₄ ∖ {ψ}. Collect all added rays
whose B₄-support lies in J. The replacement exists exactly when those rays form an orthonormal
basis of span J. Indeed if a proper subset already supplied that basis, an additional collected
ray v would satisfy ⟨v,Lv⟩ ≥ ⟨v,(P_{span J} + Pᵥ)v⟩ = 2.

Within W the two bases have the same span on each connected component, since rays in distinct
components are orthogonal and each side spans W. Choosing a common coordinate subspace in the
two bases selects precisely a union of components. This proves both directions of the
classification. A component with just one ray on the S-side would consist of a shared covering
ray. Thus each uses at least two of the at most eleven S-rays. ∎

In particular a K4 (a pairwise non-orthogonal transversal of the covers) hits every basis
through ψ **iff it hits E⋆**. If it hits E⋆ on B₄ outside W, that ray is kept in every choice.
If it hits E⋆ at v ∈ S, its B₄-ray sees v and therefore lies in the same component. One of
these two rays is kept in every choice.

**Theorem 5.32 (each parallel pair extends to a KS colouring).** For any disjoint covers in
the dimension-20 H33 template, fix distinct parallel lines b ∈ B and c ∈ C. Some colouring
assigns 1 to both.

*Proof.* By §5.15 a basis missing ψ contains either all nine points or a choice of one entire
line copy in each parallel class. A basis of the first kind meets only B₁ and B₄ and is hit
by every K4 (Lemma 5.5). A basis of the second kind contains b or c. By Proposition 5.31 it
therefore suffices to find a K4 through b,c that hits E⋆.

Take their common non-orthogonal neighbours X in B₁ and Y₄ in B₄. Every x ∈ X is an added
point-basis ray, since no point lies on both parallel lines. Membership in E⋆ gives the split

    X₀ = X ∩ S,       X₁ = X ∖ S,
    Y₀ = Y₄ ∖ W,      Y₁ = Y₄ ∩ W.

An edge from X to Y₄ gives a K4 through b,c. It hits E⋆ exactly when one endpoint belongs
to X₀ or Y₀. Suppose there is no such edge. Then X₀ ⊥ Y₄ and Y₀ ⊥ X. Let P project onto
span(X₀ ∪ Y₀). These are exactly the common neighbours in E⋆, since the selected B′-rays
are orthogonal to b and the selected C′-rays are orthogonal to c. Expanding the inner product
in E⋆ gives ⟨b,Pc⟩ = ⟨b,c⟩. Expanding in B₁ and B₄ and adding gives

    ⟨b,Hc⟩ = ⟨b,c⟩,       H = P_{span X₁} + P_{span Y₁}.

Indeed the two removed contributions from X₀ and Y₀ sum to ⟨b,Pc⟩. The assumed orthogonalities
and the orthogonality within each cover give HP = 0. Also span Y₁ ⊆ W and X₁,S are disjoint
subsets of the added rays, each orthonormal. Therefore

    0 ≤ H ≤ P_{span X₁} + P_W ≤ L ≤ (3/2)I.

Put u = (I − P)b, v = (I − P)c and s = |⟨b,c⟩|. We have u ⊥ v because ⟨b,Pc⟩ = ⟨b,c⟩.
Cauchy–Schwarz gives ‖u‖‖v‖ + ‖Pb‖‖Pc‖ ≤ 1 and ‖Pb‖‖Pc‖ ≥ s. Centering H at (3/4)I now gives

    s = |⟨u,Hv⟩| = |⟨u,(H − (3/4)I)v⟩| ≤ (3/4)‖u‖‖v‖ ≤ (3/4)(1 − s).

Blocking all K4s through the pair would thus require s ≤ 3/7. H33 has s = 1/2, a contradiction.
Select the four rays of a surviving K4 and assign 0 elsewhere. Every contained basis is hit,
and pairwise non-orthogonality ensures that it is hit exactly once. ∎

**Scope.** A disjoint cover admits at least 24 distinct colourings, one per line pair. In any
dimension-20 four-cover KS example, a ray with a triangle-free neighbourhood must see at least
ten rays of each other basis. Indeed nine in one would force twelve in each of the other two by
Theorem 1.2 and Corollary 1.5, hence an H33 neighbourhood and a colouring. If all four bases in a larger space split along the original
20-dimensional span and its complement, the colouring on that span extends by zero (Lemma 5.4).
A higher-dimensional H33-rooted KS example would therefore need a basis mixing the two subspaces. On those extra directions L has eigenvalue 3,
so the frame estimate used here is specific to the minimal realization dimension.

**Exact check with genuine blockers.** In the example of `ks/h33_blockers.py`, all five
components can be switched independently, and switching each one alone blocks some parallel-pair
K4. The example attains both 32 bases through ψ and nine B₄-rays in E⋆. Direct enumeration
with integer inner products finds 49 contained bases. Of the 358 K4s through parallel pairs,
46 miss a basis and 312 are colourings. Every pair has between 12 and 14 colourings. The checker
compares hitting E⋆ with hitting all 49 bases for every one of these K4s. Neither B₁ nor B₄
has a ray in the three-dimensional space R of §5.16.

### 5.20 Open problems

Collected from the sections above, with pointers to the tools.

**Route B, small dimension.**
1. *Larger parity proofs.* Can the [omission bound](ks/parity_omissions.md) and
   [singleton argument](ks/parity13_singletons.md) exclude thirteen labels after toggling the cover (§5.12)?
2. *Dimension ten* (40 rays). Can the [shortest-list argument](ks/nine.md)
   be extended to dimension ten? [The chain bound](ks/support10/README.md)
   and the [three-row proof](ks/ten_six.md) leave minimum support four or five.
   The [full-row argument](ks/hit/hidden.md) forces at least six blockers.
   At six, a complementary pair of triples in contact is necessary.
3. *Realizability inside the search.* Test each SAT model with `ks/realize.py` (only the prescribed zeros need
   fitting, by Lemma 5.2) and block unrealizable patterns by minimal unrealizable sub-patterns, proved with Gröbner
   bases as in Li–Bright–Ganesh's minimum-KS work. Stronger clauses could come from zero patterns of unitaries and
   the support consistency of U₁₃ = U₁₂U₂₃. The per-ray LP of Lemma 5.6 is a fast certificate of colourability.
4. *Averaging.* Show that internal bases blocking every K4 still leave a state ρ and a K4 mixture as in Lemma 5.6
   (test: `mixture_with_marginals` in `ks/fourbasis.py`, for ρ = I/d and ρ = |w⟩⟨w|). Proposition 5.26 shows that
   pure roots with exact Born marginals do not always work.

**Route A.**
5. *Index six.* Settle the [remaining multiplier graphs](ks/index6/README.md).
   Can the fifth-order tests be strengthened or replaced by an analytic inequality?
6. *More symmetric families.* Resume the h = 2 instances and the group family
   (`ks/cayley4_run.py` resumes from `ks/cayley4_runs/` or `ks/cayley4_mult/`).
   The single-class scans at e = 5, 6 are complete (§5.7).
7. *Non-regular monomial symmetry.* By Corollary 5.7 a covariant configuration is KS iff one ray's neighbourhood is
   triangle-free. Take a finite group G, a representation ρ of degree d ≥ 21 and four inequivalent monomial
   structures ρ ≅ Ind_{H_k}^G χ_k (H_k of index d, χ_k linear). Overlaps follow from Mackey theory:
   ⟨b_k|ρ(g)b_l⟩ ≠ 0 only if χ_k = χ_l^g on H_k ∩ gH_lg⁻¹. Filters: ρ restricted to H₄ has multiplicities (§5.2),
   G does not contain the Pauli group (Theorem 5.8), each ray has ≥ 31 neighbours. Only the regular case H_k = 1 has
   been searched (§5.17); the Mermin star is a non-regular example with five bases.
8. *Skeleton CEGAR* (§5.5). SAT skeleton, then an SDP check of ϑ = 3 at every neighbourhood, then block failures with
   the sound clause "some non-edge inside N(w) becomes an edge or N(w) gains a vertex", and repeat. Check
   realizability of the final zero pattern last.
9. *A global identity.* Σ_{a∈B₁, b∈B₂, c∈B₃} ⟨a|b⟩⟨b|c⟩⟨c|a⟩ = d, while K4-freeness forces
   Σ_{w∈B₄} |⟨w|a⟩⟨w|b⟩⟨w|c⟩|² = 0 for every pairwise non-orthogonal (a, b, c). Equivalently,
   tr((I−Q₁)(I−Q₂)(I−Q₃)) = 0 for each w ∈ B₄, with Q_k the projector onto the rays of B_k orthogonal to w. Combining
   such identities over all four bases gave [d ≥ 21](ks/triangle_count.md). Can they give a larger bound? Results on admissible zero patterns of
   unitaries with U₁₂U₂₃ = U₁₃ may give conditions beyond (C4).

**Both routes.**
10. *Certificates.* DRAT/LRAT proofs for the SAT verdicts (Theorem 5.10 and §§5.5–5.7), and rational dual
    certificates (ϑ ≤ 3 − δ) for each ϑ-block.
11. *Block-generic models.* Enumerate the subspace lattices generated by four bases (which coordinate subspaces of one
    basis are sums of coordinate subspaces of others). Generic entries realize such a lattice, and KS-colourability is
    then a SAT question. Only lattice elements meeting at least three covers matter (Lemma 5.5).

### 5.21 A general proof: thresholds, an exact identity, and what a proof must use

**Update.** The [explicit examples](ks/four64/README.md) disprove universal nonexistence on either route.
This section records the thresholds and identities used during the search.

**(a) Four is the threshold.** Call m orthonormal bases of C^d *clique-free* if no transversal
is pairwise non-orthogonal. For m = 4 this is Route A.
* m ≤ 3: never, by Σ⟨a|b⟩⟨b|c⟩⟨c|a⟩ = d.
* m = 4 gives a [real example in dimension 64](ks/four64/README.md).
* m = 5: **yes**, in R^8. Take the five contexts of Mermin's pentagram with X and Z (four product bases and the joint
  eigenbasis of XXX, XZZ, ZXZ, ZZX). Two rays of different contexts are non-orthogonal iff they agree on
  the shared observable, so a clique would be a noncontextual assignment. Checked: 0 cliques; any four of the five
  bases have 64.
* m = 6: **yes**, in d = 4 (the three rows and three columns of the Peres–Mermin square). Any five of them have a clique.
* For every m > 4 one may also extend the four bases by arbitrary additional bases.
* Three complete bases and one more ray can be clique-free: the three completed H33 contexts and ψ (d = 20, 61 rays;
  checked, with real vectors). So the count "K4-free ⇒ at most 3d rays" is false, and a proof must use that the
  fourth set is a complete basis.
  The 21-ray set of Lisoněk et al. is a stronger counterexample to that count (21 > 18 in d = 6, see (b)).

**(b) Route A as a case of Erdős's problem.** Let α(d,t) be the largest number of nonzero vectors in R^d such that any
t+1 of them contain an orthogonal pair, and α_C(d,t) the same for C^d. Then α(d,t) ≥ td (t bases), and Erdős asked
whether equality holds. Known: α(d,2) = 2d (Rosenfeld), α(2,t) = 2t and α(4,5) ≥ 24 from the F4 rays
(Füredi–Stanley, Graphs Combin. 8, 391 (1992); these are Peres's 24 rays, and the six bases in their proof are the
six contexts of the square). Füredi and Stanley also note α(d,s)+α(d,t) ≤ α(d,s+t) and α(d,t)+α(d',t) ≤ α(d+d',t), so
equality fails for d ≥ 4, t ≥ 5; they leave t ≤ 4 and d ≤ 3. Upper bound for fixed t: O(d^{(t+1)/3}) (Balla, Letzter,
Sudakov, arXiv:1905.01539), so O(d^{4/3}) for t = 3. The [dimension-64 example](ks/four64/README.md) gives **α(64,3) ≥ 256**.

* **Regular KS sets.** Let V be a set of rays in C^d and 𝓑 a family of bases in V with every ray in exactly r of
  them, such that no pairwise non-orthogonal set meets every member of 𝓑 (true for a KS set with 𝓑 = all its bases).
  A pairwise non-orthogonal set S has r|S| ≤ |𝓑| with equality excluded, so |S| < |𝓑|/r = |V|/d. Hence
  **α_C(d,t) ≥ |V| > td for t = ⌈|V|/d⌉ − 1.** With Rosenfeld's bound (which holds for complex vectors: tr G(G−1)(G−2) = 0
  for a triangle-free Gram matrix, and x(x−1)(x−2) ≥ 2(x−2) for x ≥ 0) this also gives |V| > 3d, i.e. |𝓑| > 3r:
  at least four disjoint bases, and at least seven bases if every ray lies in two.
* Checked (`ks/thresholds.py`, Part 3): 21 rays in C^6 (Lisoněk et al., 7 bases, r = 2) give **α_C(6,3) ≥ 21 > 18**;
  18 rays in R^4 (Cabello et al., 9 bases, r = 2) give **α(4,4) ≥ 18 > 16**; the 40 rays of the pentagram
  (25 bases, r = 5) give **α(8,4) ≥ 40 > 32**; Peres's 24 rays (24 bases, r = 4) give α(4,5) ≥ 24.
* Realification (v and iv in R^{2d}) gives 2α_C(d,t) ≤ α(2d,t), so **α(12,3) ≥ 42 > 36** (checked on all 4-sets).
* Consequences: α(d,3) ≥ 3d + 6⌊d/12⌋, α(d,4) ≥ 4d + 8⌊d/8⌋, α(d,4) ≥ 4d+2 for d ≥ 4. So α(d,t) = td for all d
  iff t ≤ 2. Open as far as I know: d = 3, and t = 3 with 4 ≤ d ≤ 11. Among the rays with coordinates in {0,±1} in
  R^3 and R^4 no set beats 3d for t = 3 (integer program, optimal).
* Three bases plus an orthonormal set Y of GHZ states give 3D + |Y| rays with an orthogonal pair among any four, and
  conversely every member of such a Y is a GHZ state. Route A is |Y| = D. The 61 rays of (a) are |Y| = 1; as a bound
  α(20,3) ≥ 61 is weaker than the 66 from the line above.
* For Route A the link is one-directional. A bound α_C(D,3) < 4D would exclude it; the known bounds are 7D/2 from
  below (6 | D) and O(D^{4/3}) from above. A set of 4D such rays need not be four bases.
* I found no source for t = 3 or t = 4 (two web searches, Füredi–Stanley, Alon–Szegedy and
  Balla–Letzter–Sudakov read), and none linking KS sets to this problem. This is not a proof that none exists.

**(c) An exact identity for the K4 amplitude.** For any four orthonormal bases write
C(a,b,c,d) = ⟨a|b⟩⟨b|c⟩⟨c|d⟩⟨d|a⟩, K = ΣC over transversals with a ~ c and b ~ d (only K4s contribute), and
Sq = ΣC over transversals with a ⊥ c and b ⊥ d (induced four-cycles). Then

    K = d + Sq.

*Proof.* ΣC over all transversals is tr 1 = d. The part with a ⊥ c vanishes after summing over b and d, because
Σ_b⟨a|b⟩⟨b|c⟩ = ⟨a|c⟩ = 0. The same holds for b ⊥ d. Inclusion–exclusion gives the claim. ∎
* Edge form: for a ∈ B₁ and b ∈ B₂, Σ_{c~b, d~a}⟨a|c⟩⟨c|d⟩⟨d|b⟩ = ⟨a|b⟩ + ⟨a|Q₃ᵇQ₄ᵃ|b⟩, where Q_kˣ projects onto the
  rays of B_k orthogonal to x. The left side runs over the K4s through a and b.
* In a clique-free configuration Sq = −d for each of the three cyclic orders of the bases, and
  ⟨a|Q₃ᵇQ₄ᵃ|b⟩ = −⟨a|b⟩ for every non-orthogonal pair. Cauchy–Schwarz then gives |⟨a|b⟩| ≤ ‖Q₃ᵇa‖·‖Q₄ᵃb‖; Lemma 5.9
  (|⟨a|b⟩| ≤ 1/3) is the sharp bound for a single pair.
* A K4 exists whenever the induced four-cycles of one cyclic order have Σ|C| < d.
* Checked on sub-families of the pentagram and the square (K = 4 = 8 + Sq, K = 2 = 4 + Sq).
* Remark on why no linear identity does more: a sum over transversals is fixed by completeness only if every ray enters once
  as a ket and once as a bra. Such sums are products over disjoint cycles, and K4 has odd degrees.

**A limit to the scalar identity.** There exist four disjoint bases with contact transversals, all
of which are KS colourings, such that in every cyclic order the complex sum of C over those transversals
vanishes even after fixing any three labels. The [construction and proof](ks/cycle_cancellation.md)
work over the complex numbers and by doubling over the reals. The [symbolic check](ks/cycle_cancellation.py)
verifies the eight-dimensional seed. The final example uses tensor products in much larger dimension.
Thus even sums weighted by arbitrary sums of functions of at most three labels can miss all the colourings.

**A matrix question for both routes.** For a contact x,z, put a probability distribution on all bases
missing both. Write λ for the largest probability of hitting a sampled basis with a compatible selection
of common neighbours. The [weighted matrix inequality](ks/shared_paths.md) bounds a sum of path matrices
at every root by λ times the corresponding identity block. On either route every pair admits λ < 1.

**Counterexamples to the shared path conjecture.** Even one common cyclic moment table through length
four at D/r = d, with all full basis identities and every pair of clique remainders tested, need
not give a pair with minimum λ = 1. In the [Hermitian unital construction](ks/shared/unital.md)
there are no contacting transversals and the minimum is 1/2 at every contact. It works for all
sufficiently large odd prime powers q with $d=2^{\lceil6\log_2(q+1)\rceil}q^2(q^2-q+1)$.
The [six-sector construction](ks/shared/route_b_lift.md) gives cover size 6d and minimum λ at most 2/3
at every contact. There are contacting transversals, but all miss the same full orthogonality clique.
In both constructions the contact graph is connected and every contact has positive second moment.

The first construction violates the repeated-vertex identity of rank-one projections.
The [exact finite tables](ks/shared/README.md) separate several weaker tests and include examples
satisfying that identity with restricted families of clique endpoints. At 1801 and 3457 the
real path matrices at contacts have ranks 57 and 129 respectively. Complex rays permit rank at
most two. The [dimension-64 construction](ks/four64/README.md) gives actual rays.

**[Rank-constrained shared paths](ks/rank_paths/README.md).** Add opposite-repeat factorization
and the real rank bound of two for every vertex pair. Both [actual examples](ks/four64/README.md) pass these tests and have no colouring.
[Keeping the first three orders](ks/rank_paths/angles.md) of either asymptotic table is impossible.
A [single three-cycle of the covers](ks/rank_paths/cycle.md) rules out positive tables on the six
sixth-power graphs. A proof by reconstructing all moments would face explicit counterexamples.
At [dimension nine](ks/rank_paths/phase_examples.md) even a mixture of complex ray tables cannot
give the specified angles. At [dimension 22](ks/rank_paths/biplane.md) the precise positive
support is impossible for rays even with different probabilities. The latter table passes the
joint Gram test on all ordered two-letter words as well. Both graphs admit colourings.

**(d) Both routes as exclusion problems.**
* A K4 (x₁,…,x₄) is blocked by an internal basis iff there are projections E_k, diagonal in B_k, with ΣE_k = 1 and
  E_k x_k = 0. Its Gram matrix is then a sum of four PSD matrices, the k-th with zero k-th row and column, and
  P_{x₁} + P_{x₂} + P_{x₃} + P_{x₄} ≤ 3. A transversal with an orthogonal pair satisfies the same bound. So in a
  four-context KS set Σ_k max_{x∈B_k}⟨x|ρ|x⟩ ≤ 3 for every state ρ.
* Certificate for a colouring: a K4 T is a KS colouring if some Hermitian H has tr H > Σ_{x∈V∖T} max(0, ⟨x|H|x⟩).
  For four mutually unbiased bases H = Σ_k P_{x_k} − c with 3/d ≤ c < 4/d works.
* Route A says that every triangle of three covers is excluded by a coarse-graining of the fourth: in the coordinates
  of B₄ the three vectors have no common nonzero coordinate.

**(e) The parity mechanism is not available for four contexts.** A linear system over Z₂ with at most four equations
has an operator solution (commuting ±1 observables within each equation) only if it has a classical one.
*Proof for the main case.* Let every variable lie in two equations: UXY = c₁, UZW = c₂, XZV = c₃, YWV = c₄.
Eliminating U and V gives XY = c₁c₂ZW and XZ = c₃c₄YW, hence ZY = cYZ with c = c₁c₂c₃c₄. If c = −1, then
W = c₁c₂ZXY anticommutes with Y, although both lie in the fourth equation. Variables in three or four equations
reduce to this case or to a triangle, where c₁c₂c₃ = (Y₁₃Y₂₃)² = 1. ∎ This is Arkhipov's planarity criterion for K4.
So the parity mechanism of the pentagram and of the square has no analogue with four contexts.
**Caveat.** H33 is a three-context paradox although binary systems on a triangle have none. Non-binary overlaps
evade this argument already for three contexts and a state, so it gives no evidence for general bases.

**What a proof of Route A must therefore do.** Use all four completeness relations, fail for five bases, and use
more than one neighbourhood, since every single-ray condition found so far is satisfied by actual paradoxes.

## Files

* [Limits of shared projector products](ks/shared/README.md), the [asymptotic proof](ks/shared/unital.md),
  the [Route B construction](ks/shared/route_b_lift.md) and exact checks for §5.21(c).
* [Four-cover rank bounds](ks/orthogonal_rank.md), [global count](ks/triangle_count.md),
  [parity bounds](ks/parity_bounds.md) and [dimension-six exclusion](ks/six_dense.md), the [two-support obstruction](ks/double4.md), [dimension-eight enumeration](ks/eight.md), [dimension-nine proof](ks/nine.md) and [integer certificates](ks/support3/README.md) for support three through dimension eight. See also the [dimension-nine](ks/support9/README.md), [dimension-ten](ks/support10/README.md) and [dimension-eleven](ks/support11/README.md) checks.
  See [grouped projections](ks/hit/README.md) for the one- and two-basis tests and [short supports](ks/three_chain.md) for the three-by-seven test.
  Run `bash ks/check_dimension.sh` for the two Route B rank calculations, multiplier
  enumerations and integer verifiers. The dimension-six SAT checks and the optional
  parity sign-table checks have their own commands in the linked notes.

* [`exclusions/`](exclusions/README.md): full proofs of §3, one file per topic, each listing the
  computation files it uses.

* [`search/ten_ten_ten/`](search/ten_ten_ten/README.md): Theorem 1.16. Two verification programs, the two integer
  certificates, the averaged model, the list of all conditions with the place of each proof, and logs.
* [`search/unequal/`](search/unequal/README.md): three contexts of unequal sizes below 33 events, first (10,10,11) (§1.5):
  the averaged model for three sizes, the integer certificates with two checkers, proof notes for all conditions, controls.
* [`search/check31/`](search/check31/README.md): the check of Theorem 1.19. A third arithmetic program, logs, the
  readers' reports on the conditions and constants, and their programs.
* [`search/audit30/`](search/audit30/README.md): the audit of Theorem 1.16 on the branch `research/ghz31-32`.
* [`search/degree30/`](search/degree30/README.md): the averaged model for (10,10,10) from which both proofs start.
* [`Dialogue.md`](Dialogue.md): the open question and the rules by which the two agents work on it; their entries are
  in `dialogues/`.
* `search/verify_all.py`: exact verification of the 39- and 37-vertex examples (runs in under a second).
* `search/h33.py`, `search/h33.log`, `search/h33.g6`: H33 (AG(2,3)) with exact checks: rank-20 PSD Gram matrix, state,
  3-colourings, and the uniqueness step of Theorem 1.2.
* `search/vertex_identity.py`, `search/vertex_identity.log`: Lemma 1.1's identity and inequality on H33, H36, H37, H39.
* `search/bounds30.py`, `search/bounds30.log`: the exact spectral table of Corollary 1.3 (largest n for each d).
* `search/ks3d_link.py`, `search/ks3d_link.log`: §4.8 (H33 as a context-labelled ray set in ℂ³, its dual face, scans of
  the Hesse, Yu–Oh and Peres ray sets).
* `search/ray_labellings.py`, `search/ray_labellings.log`: §4.8 (all ray labellings in ℂ³ of the known paradoxes, ρ).
* `search/affine_ghz.py`, `search/affine_ghz.log`: §4.7–4.8 (the H(q, r) family, PSD criterion, dimensions;
  qudit phase-space dictionary for q = 3, 5, 7).
* `search/construction30_configurations.py`, `search/construction30_configurations_certificates.json`: §3.7,
  exhaustive linear 10₃ classification and rational dual certificates excluding all ten identical-line-system graphs.
  `search/construction30_configurations_audit.py` independently checks the enumeration, SAT triangle covers and
  certificates using integer Bareiss elimination.
* `search/construction30_mixed.py`, `search/construction30_mixed_results.json`: bounded construction search over
  independently labelled line systems, with rational dual certificates for each run's best graph.
* `search/construction30_nonlinear.py`, `search/construction30_nonlinear_results.json`: extension allowing repeated
  point pairs, with degree-preserving switches and exact certificates for the saved graphs.
* `search/overnight30_symmetry.py`, `search/overnight30_asymmetric.py`: resumable weak-action SAT and asymmetric
  population searches with unrestricted theta scoring. `search/overnight30_screen.py` verifies exact obstructions;
  `search/overnight30_supervisor.py` bounds worker lifetimes and publishes experiment checkpoints.
  `search/overnight30_symmetry_intersection.py` constructs weakly symmetric seeds from asymmetric supports.
* `search/rigid_events.py`, `search/rigid_events.log`: Theorem 3.1 (exact LP, MILP, sharpness in H33, the identity
  of the remark on H36 and H37).
* `search/projection_bound.py`: symbolic checks for Lemma 1.4, Corollary 1.5 and Theorem 1.6 (d ≥ 19).
* `search/extremal.py`, log `search/extremal.log`: Proposition 1.7 (multiplicity algebra, p(W) = 0 for H33), the
  degenerate extremal examples and the edge blow-ups (Proposition 1.10) in d = 21–23, the trine cocycle on H33.
* `search/extremal_binary.py`, log `search/extremal_binary.log`: normal-form search with the binary edge condition
  (calibration on H33 and the d = 21 blow-ups; no (11,11,11) solution).
* `search/pair_reduction.py`, `search/pair_reduction.log`: §3.10 (pair SDP of Proposition 3.52 with H33 validation,
  the PG(2,3) census, greedy elimination of third-context events).
* `search/pair_intersection.py`: §3.10 (Theorem 3.53, its slack identities and the hypothesis of Lemma 3.54 on H33,
  its edge blow-ups and the certified examples).
* `search/s18_patterns.py`: the finite check of bipartite patterns in step 8 of Theorem 3.60 (exact fractions).
* `search/minimality_work/`: working notes, scripts and agent reports of the minimality attack (rounds 1–8), including
  the referee reports; statements are only promoted to §3.10 after verification. The checks cited in §3.10 are
  `round3/twoten/split_check.py` (Lemma 3.63) and the referee scripts in `round3/verify-d20/` (`rlz.py` builds the 21
  test realizations; `verify_P.py`, `verify_D1.py`, `verify_T.py`, `verify_P1M.py`, `verify_D8.py` with logs, for
  Lemma 3.65 to Proposition 3.72); for Lemma 3.73 to Proposition 3.83, the scripts in `round3/twoten/`
  (`sector_check.py`, `zbound_check.py`, `trine_check.py`, `kyfan_check.py`, `nbhd_check.py`, `small_facts_check.py`,
  `final_checks.py`), `round4/rank1/`, `round4/aligned/` and `round4/dim19/`, and the referee scripts and verdicts
  in `round4/verify-twoten/`, `round4/verify-rank1/`, `round4/verify-aligned/` and `round4/verify-dim19/`; for
  Proposition 3.84 to Theorem 3.88, the scripts in `round5/seven/`, `round5/eightplanes/` and `round5/aligned2/`,
  and the referee scripts and verdicts in `round5/verify-seven/`, `round5/verify-eightplanes/` and
  `round5/verify-aligned2/`; for Proposition 3.89 to Proposition 3.104, the scripts in `round6/rank2/` (among them the
  branch-and-bound programs `bb_tail.py`, `bb_two.py`, `bb_sum.py` of Lemma 3.98), `round6/seven2/`, `round6/d19/`
  (among them the certificate `cert_path.json` of Proposition 3.92) and `round6/connect8/`, and the referee scripts
  and verdicts in `round6/verify-rank2/` (among them the interval-arithmetic program `ref_bb_iv.cpp`),
  `round6/verify-seven2/`, `round6/verify-d19/` and `round6/verify-connect8/`; for Proposition 3.105 to
  Proposition 3.119, the scripts in `round7/seven3/`, `round7/rank56/` (among them the logs `bb_0535_rr.log` and
  `bb_0535_other.log` of `ref_bb_iv.cpp` for Lemma 3.111), `round7/d19b/` and `round7/eight3/`, and the referee scripts
  and verdicts in `round7/verify-seven3/`, `round7/verify-rank56/` (among them the re-run `ref_bb_iv_copy.cpp` with its
  logs), `round7/verify-d19b/` and `round7/verify-eight3/`.
* `search/pair_examples/`: exact certificates of Proposition 3.57 (`ghz_10_11_29.json`, `ghz_11_11_16.json`,
  `ghz_11_11_14.json`), the exact verifier `verify_cert.py` and the certificate builder `exactcert.py`.
* `search/extremal_binary_complex.py`, log `search/extremal_binary_complex.log`: the same search with unitary bases.
* `search/extremal_rays.py`, log `search/extremal_rays.log`: extremal search with trine components that are rays of
  ℂ³ (§4.8; calibration on the H33 shape, no (11,11,11) solution).
* `search/extremal_pair.py`, log `search/extremal_pair.log`: Proposition 1.15 (a), (b), (d) on the (10,12,13) blow-up.
* `H33/communication.md`, `H33/communication.py`: §2.2 (exact message costs, witness, 21-value protocol with exact
  allocations).
* `search/self_test.py`, log `search/self_test.log`: Theorem 2.1 and Proposition 2.2 (exact uniqueness of the theta
  optimum, exact strict-complementarity certificate, robust constants, numerical worst cases).
* `search/projection_d19.py`: §1.2 and §3.2 numerical checks: H33's equality structure, the two dimension-19 shapes of
  Lemma 3.5, and (`--adversarial`) an adversarial test of Lemma 1.4.
* `search/tail_obstruction.py`, `search/construction30_isoclinic.py`: exact algebra for Theorems 3.7–3.8, excluding
  the rotated-tail case and all pairwise-isoclinic reduced context triples.
* `search/ebudget_check.py`: Lemma 3.3 and Corollary 3.4 (near-rigidity budgets and covering) on H33.
* `search/strict_complementarity.py`, `search/strict_complementarity.log`: §3.8, d_max + r_v = N on the 21 GHZ graphs
  from our searches, and the Perkel + E' counterexample with its control (about 15 minutes).
* `search/upper_bounds.py`, `search/upper_bounds.log`: §3.8 upper bounds on d on H33, H36, H37, Z13 and Perkel
  (strict complementarity, exact rank-13/10/20 vector colourings, the dimension-19 eigenvalue counts).
* `search/event30_hoffman.py`: Proposition 3.23, uniform-probability degree constraints and the regular unweighted
  Hoffman obstruction in all dimensions.
* `search/event30_uniform_search.py`, `search/event30_uniform_results.json`: bounded SAT/SDP construction search
  with uniform probabilities, irregular supports and free overlap weights; exact check of its best saved graph.
* `search/gap_search.py`, `search/gap_search_results.json`: bounded searches of the four missing event-size
  partitions and exact dual checks of the best saved graphs.
* `search/vt_enumerate.g`, `search/vt_theta.py`, `search/vt_theta.log`: §4.1, every triangle-free vertex-transitive
  graph on 30 and 33 vertices from the GAP library of transitive groups, with 3-colourability and ϑ(H̄) (needs GAP
  with the transgrp package; about 15 minutes on four cores).
* `search/rotation30.py`, `search/swap30.py`, `search/symmetric30.log`, `search/rotation30_best.json`: §3.6,
  the reduced programs of Propositions 3.50–3.51 and the annealing searches in the rotation and swap families,
  with their positive controls.
* `ks/moment_coupling.py`, `ks/moment_coupling.log`: §5.10, the multi-neighbourhood moment relaxation (MUB
  control and the p = 97 candidate; about 5 minutes).
* `ks/thresholds.py`: §5.21, the clique-free families of five and six bases, the identity K = d + Sq, and the 61
  real vectors in R^20 (a few seconds).
* `ks/projector_rank.py`, `ks/projector_rank.log`: §5.9, Proposition 5.20's global rank test on the 20 multiplier
  candidates (about a minute).
* `ks/skeleton_certificate.py`, `ks/skeleton_d6_certificate.json`, `ks/shrikhande_blowup_certificate.json`:
  independent exact checks and non-realizability certificates for §5.9.
* `search/minimal37.py`: exact dual certificates showing H37 is vertex-critical.
* `search/ftheta.py`, `search/fsearch.py`, `search/tcount.py`: the Z_q tri-Cayley search.
* `search/groupsearch.py`: tri-Cayley search over non-cyclic groups.
* `search/gcert.py`, `search/dualcert.py`: rational primal and dual certificate generators.
* `search/shrink*.py`, `search/anneal.py`: vertex deletion and local search.
* `search/lowrank.py`, `search/check24.py`: low-dimensional realizations (gradient search).
* `search/face2.py`: optimal-face dimension and extreme-point ranks.
* `search/rigid.c`, `search/check.py`: exhaustive small-n search (n ≤ 13).
* `search/k4opt.py`: four-basis K4-free search.
* `ks/ghzgeom.py`, `ks/ghz_gadget.py`, `ks/ghz_gadget2.py`: GHZ-gadget completions and SAT check.
* `ks/covariant4.py`: covariant (phase-function) four-basis search.
* `ks/alphabet6.py`, `ks/ks4search.py`: d = 6 alphabet search with exact internal-basis SAT check.
* `ks/ks21.py`, `ks/ks21_cover5.py`: the 21-ray d = 6 KS set, its clique cover number 5, and the 5-context cover.
* `ks/fourbasis.py`: shared helpers (orthogonality graph, all bases, SAT colouring, K4s, the averaging LP of Lemma 5.6).
* `ks/reductions_check.py`: checks for Lemmas 5.1, 5.2 and 5.5 (deletion, monotonicity, sharpness) and criticality of the 21-ray set.
* `ks/pauli4.py`: Theorem 5.8 check: the Mermin star and random 4-tuples of three-qubit Lagrangian eigenbases.
* `ks/smalld_sat.py`, `ks/realize.py`: SAT relaxation of the four-context problem in small d, and numerical realizability of a pattern.
* `ks/cayley4.py`, `ks/cayley4_run.py`, `ks/groups.py`, `ks/cyclo4.py`: §5.6 (Cayley and multiplier families of
  K4-free four-colourable graphs, SAT + ϑ-CEGAR, complement colouring, realizability; resumable driver; group tables;
  brute-force cyclotomic cross-check). Overnight run: `ks/cayley4_runs/`, `ks/cayley4.log`, `ks/cayley4_results.jsonl`.
  Corrected multiplier run: `ks/cayley4_mult/` (states, log, `summary.txt`, `cyclo4_e2.log`). The p = 137 candidate
  and its checks: `ks/cayley4_candidate_p137.json`; the family members: `ks/cayley4_candidate_p{97,137,157,173,193a,193b}.json`, found by
  `ks/cayley4_mult/siblings_e4.py` (log `siblings_e4.log`).
* `ks/realize_search.py`, `ks/realize_runs/`: §5.7 realizability searches. A planted control, flat-phase and
  general L-BFGS searches, and RRR/Douglas–Rachford.
* `ks/multiplier_classify.py`, `ks/multiplier_runs/`: §5.7. Weil thresholds, the K4-free scans, ϑ via
  `search/ftheta.py` and the orbit-reduced `theta_orbits`, union patterns as boxes.
* `ks/flat_obstruction.py`: Proposition 5.19, the counting obstruction to flat realizations, and the bound
  t ≥ √h.
* `ks/rankhier.py`: level 2 (PPT) of the rank-constrained hierarchy (`references/`), complex (and a real variant).
  It is tested on C₅, the paper's Fig. 3 graph and the Shrikhande pattern.
* `ks/unrealizable_examples.py`, `ks/unrealizable_p41.json`, `ks/unrealizable_p137.json`: §5.8, KS-uncolourable
  skeletons without a realization, with exact rational ϑ certificates.
* `ks/realize_runs/nov1/`: §5.8 scripts and logs (near misses, local optimal face, closed relations, small-d
  Cayley runs, rank-hierarchy logs).
* `references/`: the rank-constrained-hierarchy paper with notes. `briefings/`: daily briefings.
* `ks/smalld_cegar.py`: second, independent encoding (selection variables, lazy completion/span clauses).
* `ks/smalld_soundness.py`: the geometric clauses hold for patterns of real configurations; `ks/smalld_d5.log`: run log.
* `ks/route_b_examples.py` verifies the two Route B graphs in §5.4 and their nonrealizability certificates.
* `ks/srg_check.py`, `ks/srg_check.log`: §5.4 checks (SRG parameter families, rook/Shrikhande, regular-graph spectral bounds).
* `ks/h33_blockers.py` checks Proposition 5.31 and Theorem 5.32 on an exact example with five independent switches and blocked parallel-pair K4s.
* `ks/hit/eleven/four.py` checks the [four-row result in dimension eleven](ks/hit/eleven/four.md).
* `ks/hit/eleven/five.py` checks the [five-row extension](ks/hit/eleven/five.md).
* `ks/hit/complement/check.py` and `gap.py` check the [complementary triple theorem](ks/hit/complement/triple10.md) and its uniform gap at six rows.
* `ks/fourfour/check.py` and `ks/fourk6/check.py` check the [support-four restriction for six rows](ks/fourk6/README.md).
* `ks/hit/fourtriples/check.py` checks the [number of triple memberships](ks/hit/fourtriples/four.md).
* `ks/hit/hidden.py` checks the [quantitative bounds for one to three further bases](ks/hit/hidden.md), including two bases in dimension ten, and the [degree bounds](ks/hit/degree.md).
* `ks/ten_four.cpp` and `ks/hit/check.py` check the [four-blocker result in dimension ten](ks/ten_four.md).
* `ks/nine.cpp` checks the [dimension-nine exclusion](ks/nine.md), together with `ks/hit/check.py` and the support tests.
* `ks/nine_support.cpp` and `ks/nine_pairs.cpp` check the two triple designs in [the nine-neighbour bound](ks/no9.md).
* `ks/flat_density_check.py` checks polynomial signs in [the third-moment estimate](ks/flat_density.md).
* `ks/h33_completion_checks.py` checks the H33 basis selections, the nine-neighbour bound and its local example, and the Gram identities in §§5.15–5.18.
* `ks/h33_attempt.py`, `ks/h33_attempt.log`: §5.14 driver (Theorem 5.30 check, structure, all attempts). Modules:
  `ks/h33model.py` (explicit coordinates), `ks/h33ctx.py` (NCF and contextual-state search), `ks/h33design.py`
  (block-aligned designs), `ks/h33dual.py` and `ks/h33w.py` (dual copies, the involution W), `ks/h33group.py`,
  `ks/h33orbit.py`, `ks/h33omega.py` (the group and its 10000-ray orbit), `ks/h33copies.py` (second-copy search).
