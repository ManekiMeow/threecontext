# Basic bounds: trace identity, per-event identity, nine-event contexts, rigid events

Full proofs for [RESULTS.md](../RESULTS.md) §1.2 and §3.1. Statement numbers are global and unchanged.
Section numbers inside the text (§N.M, Section N.M) refer to the layout of RESULTS.md before the
reorganisation of 7 December 2026; [README.md](README.md) maps them to the current layout.

**Statements:** Theorems 1, 2, 5, 21; Lemma 3; Corollaries 6, 22.

**Computation files used** (paths cited in the proofs below):

* `search/bounds30.py`
* `search/h33.py`
* `search/rigid.c`
* `search/rigid_events.log`
* `search/rigid_events.py`
* `search/vertex_identity.py`

---
**Setup.** Let `g_i` (`i ∈ V(H)`) be unit vectors with `g_i ⊥ g_j` for non-edges, let `ψ` be the state, and let
`I_1, I_2, I_3` be the colour classes. Each `I_k` is orthonormal and `Σ_{i∈I_k} |<ψ|g_i>|² = 1`, so `ψ ∈ S_k := span(I_k)`.

Let `Π_k` be the projector onto `S_k` and set `F = Π_1 + Π_2 + Π_3` on `span{g_i}` (dimension d). Then:

* `F = Σ_i g_i g_i†`, so `tr F = n`;
* `Fψ = 3ψ`;
* the spectrum of F lies in [0, 3].

**Lemma (triangle-free ⇒ cubic trace identity).** We have
`tr(Π_1Π_2Π_3) = Σ_{i∈I1, j∈I2, l∈I3} <g_i|g_j><g_j|g_l><g_l|g_i> = 0`. Every term vanishes, because a non-zero term would need a triangle.

Expanding `tr F³` over the 27 words in `Π_1, Π_2, Π_3` gives `tr F³ = 3 tr F² − 2 tr F`, that is,

    Σ_f f (f − 1)(f − 2) = 0   (sum over the eigenvalues f of F).

**Theorem 1 (n ≥ 27, and d ≥ 17).** Use the identity `f(f − 3/2)² = f(f−1)(f−2) + f/4`. Summing over the spectrum gives
`Σ_f f (f − 3/2)² = n/4`. The eigenvalue 3 (from ψ) contributes `27/4`, so

    n − 27 = 4 Σ_{f ≠ ψ} f (f − 3/2)²  ≥ 0.

For the dimension, the eigenvalue 3 contributes +6 to `Σ f(f−1)(f−2) = 0`. Every other eigenvalue contributes at
least `−2/(3√3)`, so at least `9√3 > 15.5` eigenvalues besides 3 are non-zero. Hence `d ≥ 17`.

**Theorem 2 (n = 27 is impossible, so n ≥ 28).** If n = 27, then every eigenvalue other than ψ's is 0 or 3/2, so
`F = 3/2·(1 + ψψ†)` on `C^d` (with d = 17).

* For `i ∈ I_1`, `F g_i = g_i + Π_2 g_i + Π_3 g_i`. So `Π_2 g_i + Π_3 g_i = g_i/2 + (3/2) a_i ψ`, where `a_i = <ψ|g_i>`.
* Pair this with `g_m` for an edge `i ~ m ∈ I_3`. The term `<g_m|Π_2 g_i>` vanishes (no common neighbour,
  by triangle-freeness). This gives `<g_m|g_i> = 3 a_i ā_m` for **every edge**.
* Expand `a_i` in the basis `I_3`: this gives `c(N_3(i)) = 1/3`, where `c_j = |a_j|²`. Any vertex with `a_i = 0` could be deleted,
  contradicting n ≥ 27, so all `a_i ≠ 0`.
* Then `<g_i|F g_i>` forces `c_i = 1/9` for all i. After rephasing so that every `a_i = 1/3`, the Gram matrix is
  exactly `I + A/3`, with A the 0/1 adjacency matrix of H.
* Its spectrum `{3, 3/2, 0}` means A has the eigenvalue 3/2. A rational non-integer cannot be an eigenvalue of an
  integer matrix. Contradiction. ∎

(Equivalently, H would have to be strongly regular with parameters (27, 6, 0, 3/2). This is consistent with the
paper's Theorem 3.)

(The numbering continues from Theorem 2 and skips 4, because §3 uses "Theorem 4" for the paper's Theorem 4.)

**Lemma 3 (one identity per event, so every event has probability ≤ 1/9).** Let `E = F − 3/2 − 3/2·ψψ†` and
`c_i = |<ψ|g_i>|²`. Then for every event i

    ||E g_i||² = (1 − 9 c_i) / 4.

*Proof.*
1. Let i ∈ I_1 and put p = Π_2 g_i and q = Π_3 g_i, so that F g_i = g_i + p + q.
2. The neighbours of i are pairwise non-adjacent (H is triangle-free), so their vectors are orthonormal and p ⊥ q.
3. We have `<g_i|p> = ||p||²` and `<g_i|q> = ||q||²`. Because ψ ∈ S_2 ∩ S_3, `<ψ|p> = <ψ|q> = <ψ|g_i>`.
4. Expand `||p + q − g_i/2 − (3/2)<ψ|g_i>ψ||²`. The terms in ||p||² and ||q||² cancel, and 1/4 − (9/4)c_i is left. ∎

Summing over i gives back `n − 27 = 4 Σ ||E g_i||²` (Theorem 1). Three consequences:

* `c_i ≤ 1/9`, so every context has at least 9 events of positive probability. This is the GHZ case of Lemma 14
  (§3.7), with a shorter proof.
* `c_i = 1/9` holds iff `F g_i = (3/2) g_i + (3/2)<ψ|g_i> ψ`.
* The Cauchy–Schwarz form of Lemma 14 gives more: `c_i (1/α + 1/β + 1/ρ) ≤ 1`, where α and β are the probabilities
  of the neighbourhood of i in the other two contexts and ρ = 1 − α − β.

`search/vertex_identity.py` checks the identity and the inequality on the realizations of H33, H36, H37 and H39. The
identity holds to within 2e-15. The maximum event probabilities are 1/9, 1/12, 0.094 and 1/13.

**Theorem 5 (a context with exactly 9 events).** Suppose a context A contains exactly 9 events of positive probability.
Then each of the other two contexts B and C contains at least 12 events of positive probability, and the realization
has dimension at least 20. If both B and C have exactly 12, the graph is H33 (§1.7) and its realization is unique up
to unitaries.

*Proof.* Delete the events of probability 0. This keeps a realization and can only lower the dimension. By Lemma 3
every a ∈ A has `c_a = 1/9`, so `F g_a = (3/2) g_a + (3/2)<ψ|g_a> ψ`. Rephase so that `<ψ|g_a> = 1/3`. Then
ψ = (1/3)Σ_A g_a.

1. *T = Π_2 + Π_3 on S_1.* `T g_a = F g_a − g_a = g_a/2 + ψ/2`. So S_1 is T-invariant, T = 1/2 on the 8-dimensional
   space S_1 ⊖ ψ, and Tψ = 2ψ.
2. *Two projections.* If Tv = λv with λ ≠ 1, then `<v|Π_2 v> = <v|Π_3 v> = λ||v||²/2`. (Expand
   `||Π_3 v||² = ||λv − Π_2 v||²`.) With λ = 1/2 and polarization, `<g_a|Π_2 g_a'> = δ_aa'/4 + 1/12`.
3. *Neighbours in A.* Take an edge a ~ b with b ∈ B.
   * Triangle-freeness gives `<g_b|Π_3 g_a> = 0`, so `<g_b|F g_a> = 2<g_b|g_a>`.
   * Comparing with `F g_a = (3/2) g_a + ψ/2` gives `<g_b|g_a> = <g_b|ψ>`.
   * Then `<g_b|ψ> = (1/3) Σ_A <g_b|g_a> = (|N_A(b)|/3) <g_b|ψ>`, so every b ∈ B has exactly 3 neighbours in A.
4. *Counting.* For a ≠ a', steps 2 and 3 give `Σ_{b ∈ N_B(a) ∩ N_B(a')} c_b = <g_a|Π_2 g_a'> = 1/12 > 0`.
   * So each of the 36 pairs of A has a common neighbour in B.
   * Each b ∈ B covers exactly 3 pairs, so |B| ≥ 12. The same holds for C.
5. *Dimension.*
   * Π_2 − Π_3 anticommutes with T − 1. So it maps the 1/2-eigenspace S_1 ⊖ ψ injectively into the 3/2-eigenspace of
     T.
   * That eigenspace is orthogonal to S_1. So Π_1 vanishes on it and F = 3/2 there, which gives 8 more dimensions.
   * The 17-dimensional sum is invariant under Π_2, and Π_2 has rank 1 + 8·(1/4) + 8·(3/4) = 9 on it.
   * The remaining |B| − 9 ≥ 3 dimensions of S_2 lie in its orthogonal complement. Hence d ≥ 17 + 3 = 20.
6. *Equality.* Suppose |B| = |C| = 12.
   * Each pair of A then has exactly one common neighbour in B. So the sets N_A(b) form a Steiner triple system on 9
     points, i.e. the 12 lines of AG(2,3), and step 4 gives `c_b = 1/12`. The same holds for C.
   * An edge b ~ c needs N_A(b) ∩ N_A(c) = ∅.
   * Rephase so that all `<g_b|ψ>, <g_c|ψ>` equal 1/√12. For a ∉ N_A(c), the non-edge (a, c) gives
     `Σ_{b ∈ N_B(a), N_A(b) ∩ N_A(c) = ∅} <g_c|g_b> = 1/2`.
   * These equations are solvable only if N_A(c) is a line of B's plane. The solution is then 1/2 on its two parallels
     (exact check over all 84 triples in `search/h33.py`).
   * So C's lines are B's lines, the B–C edges join distinct parallel lines with `<g_c|g_b> = 1/2`, and the Gram
     matrix is that of §1.7. ∎

**Corollary 6 (n ≥ 30 and d ≥ 18).** Every three-context GHZ graph has at least 30 vertices, and every realization
has dimension at least 18.

*Proof.* By Lemma 3 every context has ≥ 9 events of positive probability. If one context has exactly 9, Theorem 5 gives
n ≥ 33 and d ≥ 20. Otherwise every context has ≥ 10, so n ≥ 30.

For the dimension, the d − 1 eigenvalues f ≠ 3 satisfy `Σ f = n − 3` and `Σ f(f−1)(f−2) = −6`. (The eigenvalue 3 is
simple for d ≤ 33.) The convex envelope of `f(f−1)(f−2)` on [0, 3] is −f/4 on [0, 3/2] and `f(f−1)(f−2)` on
[3/2, 3]. So `(d−1)·env((n−3)/(d−1)) ≤ −6`. This allows the following n (`search/bounds30.py`, exact):

| d | 17 | 18 | 19 | 20 | 21 | 22 |
|---|---|---|---|---|---|---|
| largest n | 29 | 32 | 34 | 36 | 38 | 40 |

So d = 17 would need n ≤ 29, contradicting n ≥ 30. ∎

**Theorem 21 (rigid events).** Call an event *rigid* if its probability is exactly 1/9, i.e. E g = 0 (Lemma 3).
If a context A contains two rigid events, each other context contains at least 11 events. If A contains three, each
other context contains at least 12. A need not consist of rigid events; the counting in Theorem 5 is the case of nine.

*Proof.* Rephase every event x so that ⟨g_x|ψ⟩ = √c_x > 0, and let B be another context.
1. *Edges at a rigid event.* Step 3 of Theorem 5 uses only c_a = 1/9. So for every neighbour x of a rigid event a,
   ⟨g_x|g_a⟩ = ⟨g_x|ψ⟩ = √c_x. Expanding ⟨ψ|g_a⟩ in B then gives Σ_{b∼a} c_b = 1/3.
2. *Pairs of rigid events.* For rigid a, the vector g_a − ψ/3 is an eigenvector of T = Π₂ + Π₃ with eigenvalue 1/2.
   * The two-projection step of Theorem 5 needs only such eigenvectors, not a whole rigid context. So for rigid
     a ≠ a′ in A, ⟨g_a′|Π₂|g_a⟩ = 1/12.
   * By step 1 this reads Σ_{b∼a, a′} c_b = 1/12.
   * In particular, an event of B adjacent to two rigid events has probability at most 1/12.
3. *Counting.* Sort the events of B by the rigid events they are adjacent to. Every event has probability at most
   1/9 (Lemma 3).
   * Two rigid events a, a′: the classes "both", "only a", "only a′" and "neither" carry probability 1/12, 1/4, 1/4
     and 5/12. They need at least 1, 3, 3 and 4 events, so |B| ≥ 11.
   * Three rigid events: let t be the probability carried by the events adjacent to all three. The classes carry t,
     1/12 − t (each of the three pairs), 1/6 + t (each single) and 1/4 − t. Every t ∈ [0, 1/12] needs at least 12
     events; for example t = 0 gives 3 + 3·2 + 3. More rigid events only add constraints. ∎

Checks (`search/rigid_events.py`, log `search/rigid_events.log`):
* An exact LP and a MILP over the neighbourhood sets reproduce the minima: 11 for two rigid events, 12 for three to
  nine.
* The bound for three is sharp. In H33 every triple of points meets exactly 12 B-lines: 3 + 6 + 3 if the points are
  not collinear, 1 + 9 + 2 if they are.

**Corollary 22 (rigid and nearly rigid events below 33).** Suppose a realization has n ≤ 32 events of positive
probability, so every context has at least 10 events.
* No context contains three rigid events. A context with two rigid events forces n = 32 with context sizes 10, 11, 11.
  For n ≤ 31, every context contains at most one rigid event.
* *Stability.* There is an ε > 0 such that the same holds with "rigid" replaced by "probability above (1 − ε)/9".
  * For a fixed graph the realizations form a compact set, and there are finitely many graphs with at most 32
    vertices.
  * A sequence of counterexamples would therefore converge to a realization of the same graph in which those events
    are exactly rigid.
  * Theorem 21 applied to the limit gives the other contexts at least 11 (or 12) events of positive probability, and
    these stay positive along the sequence.
  * The ε is not explicit.

So the concentrated case, a context whose deficit sits on one or two events, is excluded. What is left is the
*spread* case: in every context, all events but at most one (two when n = 32) have probability at most (1 − ε)/9.
An example would be ten events of probability 1/10 each.

**Remark (towards the spread case).** For any events a, a′ of A, rigid or not, put w_a = g_a − ⟨ψ|g_a⟩ψ and
J = Π₂ − Π₃. Then exactly

    ⟨g_a′|Π₂|g_a⟩ = δ_aa′/4 + (3/4)⟨g_a′|ψ⟩⟨ψ|g_a⟩ + (1/2)⟨g_a′|E|g_a⟩ + (1/2)⟨w_a′|J|w_a⟩.

This follows from Π₂ = (T + J)/2 and from Ew = (T − 1/2)w on S₁ ⊖ ψ.
* |⟨g_a′|E|g_a⟩| ≤ (1/2)·min(√δ_a, √δ_a′), where δ = 1 − 9c is the deficit (Lemma 3).
* J maps the T-eigenvalue λ to 2 − λ, so |⟨w_a′|J|w_a⟩| ≤ √δ_a + √δ_a′ + √(δ_a δ_a′).
* Both corrections vanish for rigid pairs, which is step 2.
* The identity holds to 3·10⁻¹⁶ on H36 and H37, whose events are not rigid.

In principle this identity gives a quantitative Corollary 22, but the class probabilities in step 3 have slack of only about
1/36, so ε stays tiny. Excluding n = 30 and 31 this way would need ε > 1/9, because every 10-event context carries
total deficit 1. Excluding n = 32 would need ε > 1/8. The spread case needs a non-perturbative idea.

**Where minimality stands.** **n_min ∈ [30, 33] and d_min ∈ [19, 20]**, and H33 attains both upper bounds.
The dimension lower bound and the sharper restrictions below use Sections 2.1–2.2.

* By Theorem 5, a graph with fewer than 33 vertices has every context of size 10, 11 or 12, with n ∈ {30, 31, 32}.
* Dimension 18 is impossible. A realization in dimension 19, after deleting zero-probability events,
  must have exactly 30 events, with context sizes (10,10,10).
* By Lemma 3 such contexts are "near-rigid": `Σ_{i ∈ I_k} ||E g_i||² = (|I_k| − 9)/4 ≤ 3/4`.
* By Corollary 22 their deficits are spread: at most one (nearly) rigid event per context, two in the 10-event
  context when n = 32. By Corollary 32 (§2.2), contexts (10,10,10), (10,10,11) and (10,10,12) have no rigid event at
  all, and in (10,11,11) only the 10-event context can contain one.

The natural next step is the spread case: contexts of 10–12 events in which (almost) every event has
probability bounded away from 1/9. A plain
exhaustive search is not an option. The number of triangle-free graphs is already about 3·10^13 at 17 vertices (OEIS A006785),
and `search/rigid.c` handles only n ≤ 13.

**Rigidity and minimum degree (used for pruning).** In a vertex-minimal example every vertex has positive weight. By
the θ-argument (θ(H̄) = 3), every proper 3-colouring of H is a valid choice of contexts. Hence in **every** proper
3-colouring, every vertex has neighbours of both other colours. Otherwise moving it to another colour class would
force its weight to 0.

* In particular the minimum degree is at least 2, so vertices of degree 0 or 1 can be discarded.
* A vertex of degree 2 must have neighbours that receive different colours in every proper 3-colouring.
* By Lemma 3 such a vertex has small probability. With one neighbour in each other context, `c_i ≤ 7/135 ≈ 0.052`.
  In a context of 10 events the shortfalls 1/9 − c_i add up to only 1/9.
* No triangle-free graph on ≤ 11 vertices is rigid in this sense, and the rigid ones on 12–13 vertices have
  theta ≤ 2.5.
