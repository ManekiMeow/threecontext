# Symmetric supports

Full proofs for [RESULTS.md](../RESULTS.md) §3.6.
Statement numbers are those of RESULTS.md ([README.md](README.md#statement-numbers) maps the old ones).
Section numbers inside the text (§N.M, Section N.M) refer to the layout of RESULTS.md before the
reorganisation of 7 December 2026; [README.md](README.md) maps them to the current layout.

**Statements:** Proposition 3.37, Theorem 3.38, Theorem 3.39, Theorem 3.40, Theorem 3.41, Theorem 3.42, Lemma 3.34,
Theorem 3.35, Theorem 3.36.

**Computation files used** (paths cited in the proofs below):

* `search/aligned_d19.py`
* `search/c5_double_classification/2026-11-12/README.md`
* `search/c5_double_verify_all.py`
* `search/covariant_d19.py`
* `search/event30_c3square.py`
* `search/event30_c3square_aligned_certificates`
* `search/event30_c3square_aligned_certificates/`
* `search/event30_c3square_opposed.py`
* `search/event30_c5_quotient.py`
* `search/event30_degree9_group.py`
* `search/event30_orbits.py`
* `search/overnight30_c3square_search.py`
* `search/overnight30_general_phase_reviews/2026-11-05T0000/`
* `search/overnight30_phase_reviews/2026-11-05T0000/`
* `search/overnight30_probability_reviews/2026-11-04T2300/`
* `search/overnight30_quotient_reviews/2026-11-04T2300/summary.json`
* `search/overnight30_quotient_reviews/2026-11-04T2300/verify.py`
* `search/overnight30_saturation_reviews/2026-11-04T2300/verify.py`
* `search/symmetric_theta.py`
* `search/transfer_d19.py`
* `search/transitive_symmetry.py`

---
**Proposition 3.37 (one moving cycle per context).** Suppose an automorphism has exactly one p-cycle in each
context and fixes the other vertices, where p is prime. Write the three cyclic moving-to-moving support sets
as `S_AB,S_BC,S_CA ⊂ Z_p`, with the directions A→B→C→A, and put `T = S_AB+S_BC+S_CA`.
Then `0 ∉ T` and `T ∪ (−T) = Z_p \ {0}`. For p = 3, the nine moved vertices induce either C₉ or K₃,₃ with a
perfect matching subdivided. For p = 5, the three blocks cannot all be single matchings.

*Proof:* distinct rows and columns require each moving block to be nonempty and proper, since fixed vertices
cannot distinguish members of a moving orbit. A triangle corresponds precisely to a zero sum in T. A
length-three path joining two vertices in the same moving orbit cannot use a fixed internal vertex, since
invariance would close an original triangle. Its displacement is therefore in T or −T, proving the coverage
condition by Proposition 3.14. For p = 3, two blocks of size two already force a triangle with any nonempty
third block. Three single matchings give C₉; block sizes (2,1,1) give the subdivided-matching graph. For p = 5,
three single matchings give only two possible nonzero displacements, whereas all four are required. ∎

The standard-library checker `python search/event30_orbits.py` verifies the cycle-type enumeration and all
moving-block patterns for p = 2,3,5. For p = 5, it rejects 250 of the 1725 triangle-free labeled moving patterns
by the displacement test. The remaining 1475 patterns are not claimed to extend to GHZ graphs.

**Theorem 3.38 (large-orbit obstruction).** A thirty-event GHZ graph has no group of automorphisms preserving
each context whose orbit pattern in every context is `(m,1,...,1)`, for **m = 7, 8 or 9**. The group need not
be cyclic, and the realization need not inherit its symmetry. Consequently the group of context-preserving
automorphisms has no element of order 7 or 9, and its order is not divisible by 7.

*Proof:* all event probabilities satisfy `0 < c_i < 1/9` (Corollary 3.2). The pointwise Cauchy–Schwarz inequality
gives, for neighborhood probability α in one other context,

    c_i ≤ h(α) := α(1−α)/(1+3α).

Indeed the other two terms have total denominator mass 1−α and reciprocal sum at least `4/(1−α)`.
The function h increases up to α = 1/3 and decreases thereafter. A fixed vertex sees either all or none of
each moving orbit; no averaging of a Gram matrix is used.

* **m = 7.** Moving-orbit mass exceeds 2/3, so a fixed vertex touching one has probability below
  `h(2/3) = 2/27`. The three fixed vertices in each context have total probability greater than 2/9, so at least
  one is *heavy*, with probability greater than 2/27. Heavy vertices see only fixed vertices and need at least
  two neighbors in each other fixed triple: a singleton neighborhood has mass below 1/9 and
  `h(1/9) = 2/27`. Heavy vertices in different contexts cannot be adjacent, since their two-neighbor sets in
  the third fixed triple intersect. There is therefore exactly one heavy vertex per context; two in one context
  would leave a heavy vertex elsewhere at most one eligible neighbor. Its two neighborhood masses are each
  at most 4/27. The pointwise bound is increasing in both masses on this rectangle (the residual is at least
  19/27), so its probability is at most `1/(27/4+27/4+27/19) = 38/567 < 2/27`, a contradiction.
* **m = 8.** The fixed pair in each context has mass greater than 1/9, so it contains a heavy vertex of
  probability greater than 1/18. Touching a moving orbit bounds a fixed probability below
  `h(7/9) = 7/135 < 1/18`. Each heavy vertex thus sees only fixed vertices, and must see a heavy vertex in each
  other context: a sole nonheavy neighbor bounds its probability by `h(1/18) = 17/378 < 1/18`. A triangle-free
  tripartite graph with at most two vertices per part and a neighbor of each other color at every vertex must
  have two vertices in every part; a singleton part would force a triangle. All six fixed vertices are therefore
  heavy and have no moving neighbors. The support is disconnected, contrary to the thirty-event lower bound.
* **m = 9.** A fixed vertex's neighborhood in another context is either its moving orbit or its fixed singleton:
  it is an invariant nonempty proper subset. Moving-to-moving blocks are nonempty by Proposition 3.14, so no
  fixed vertex can touch both other moving orbits. The three fixed vertices consequently induce a triangle-free
  graph of minimum degree one, hence a path. Write its center as a and endpoints as b,c. Vertex b has
  neighborhood masses `c_a` and `1−c_c`, so its positive residual mass gives `c_a < c_c`. But c has a singleton
  neighborhood `{a}`, giving `c_c ≤ h(c_a) < c_a`, a contradiction.

Faithfulness on each context (Proposition 3.14) forces an order-7 or order-9 element to have the corresponding
orbit pattern on all three ten-vertex contexts. Cauchy's theorem then excludes a group order divisible by 7. ∎

**Theorem 3.39 (two nine-orbits and a fixed point).** A thirty-event GHZ graph has no context-preserving
automorphism group with orbit pattern `(9,1)` in two contexts and a fixed vertex in the third context.
The third context's other orbit sizes are unrestricted. In particular, this excludes C₃×C₃ actions with
two regular nine-orbits, including the mixed patterns `(9,1)/(9,1)/(3,3,3,1)`.

*Proof:* write a,b for the fixed vertices in the first two contexts. Proposition 3.14 makes every cross-context
neighborhood nonempty and proper and makes its neighborhood map injective. The moving-to-moving block is
therefore nonempty. If ab is an edge, any third-context fixed vertex c must see one singleton and the opposite
nine-orbit: the other two choices create triangles. Say its masses are c_a and 1−c_b. Its positive residual
mass gives c_b>c_a, whereas b's singleton neighborhood gives c_b<c_a, a contradiction.

If ab is absent, a sees the entire opposite nine-orbit, and similarly for b. Triangle-freeness forces every
third-context fixed vertex to see both a and b. Neither a nor b can touch a nonfixed third-context orbit:
all its vertices would then have the same opposite-context singleton neighborhood, contradicting injectivity.
Thus their third-context neighborhoods coincide with the fixed-point set, of mass s. At a, positive residual
mass gives c_b>s; the pointwise bound at b gives c_b<s. Contradiction. No averaging is used. ∎

**Theorem 3.40 (three distinct kernel lines).** No thirty-event GHZ graph admits a context-preserving C₃×C₃
action with context orbit types `R=(9,1)`, `T=(3,3,3,1)`, `T=(3,3,3,1)` when the three moving orbits in each
T-context have distinct kernel lines. This is an exclusion in every dimension, allowing nonuniform
probabilities and arbitrary complex overlap weights.

*Proof:* regard the regular orbit as F₃² and the three-orbits as its line quotients. The two T-contexts must
use the same kernel lines by neighborhood injectivity. Moving edges between different kernels are impossible:
their regular-orbit neighborhoods contain cosets of different lines, which intersect and create a triangle.
For each common kernel, the three cyclic support sizes u,v,s are in {1,2}, with u+v+s≤4. A three-orbit
cannot have cross-degree one: its probability mass would be below 2/9, while its seven-event complement
forces it above 2/9.

Write a,b,c for the fixed vertices. If b sees the regular nine-orbit, it sees only c in the third context,
and c sees only a in the regular context. Every same-kernel moving B–C block is then a six-cycle. Each one
touched by a is an entire pair component whose opposite side a misses; a bridges no B–C component, violating
Theorem 3.16. Thus ab=ac=1 and bc=0. Singleton-neighborhood bounds force a to touch moving orbits in both other
contexts. Its degree bound forces exactly one in each, of different kernels K₁,K₂; call the remaining
kernel K₀. Their K₁,K₂ blocks have sizes (1,1,2).

The B–C component containing b is group-invariant. Balanced component sizes modulo three force it to contain
c, so both fixed edges through K₀ are present. The edges b–C_{K₁} and c–B_{K₂} are also forced: otherwise an
isolated six-cycle contributes zero to a's state overlap, giving c_a≤c_b<c_a, or its symmetric counterpart.
Only the K₀ size triples `(1,1,2)`, `(1,1,1)`, `(2,1,1)`, `(1,2,1)` remain.

GL(2,3) identifies all ordered triples of distinct kernel lines. Independent translations of the six orbit
coordinates normalize the regular-to-three-orbit supports; simultaneous negation identifies the two matching
phases, and exchanging the two T-contexts identifies the wide cases. Exactly three canonical supports remain:

| K₀ type | Edges | Exact upper bound on θ |
|---|---:|---:|
| `(1,1,2)` | 92 | 14369/5000 = 2.8738 |
| `(1,1,1)` | 89 | 1761/625 = 2.8176 |
| `(2,1,1)` | 98 | 28501/10000 = 2.8501 |

All bounds are below three. The standard-library checker
`python search/event30_c3square.py --verify-certificates` verifies all 48 linear coordinate changes, the 45
local cyclic support triples, explicit global isomorphisms and the three rational dual certificates. The full
structural reduction is recorded in that file. The two-distinct-kernel case is treated in Theorem 3.41. ∎

**Theorem 3.41 (two-kernel affine-plane actions).** No thirty-event GHZ graph admits a context-preserving
C₃×C₃ action with orbit types `R=(9,1), T=(3,3,3,1), T=(3,3,3,1)` when the two T-contexts use two distinct
kernel lines. This includes both aligned multiplicities `(X,X,Y)/(X,X,Y)` and opposed multiplicities
`(X,X,Y)/(X,Y,Y)`, with X≠Y. Probabilities and complex overlap weights are unrestricted.

*Proof, opposed multiplicities:* different-kernel moving blocks vanish because their regular-orbit cosets
intersect. A fixed T-vertex seeing the regular nine-orbit would leave six events with only three distinct
degree-two neighborhoods in the opposite singleton-kernel orbit. Thus ab=ac=1 and bc=0. The fixed point a
selects one moving orbit in each T-context. Same-kernel selections leave an orbit without neighbors; selecting
both singleton-kernel orbits gives a closed B–C set with side counts 6:4, incompatible with balanced components.
Hence a selects an orbit in each repeated kernel. Their sole matching partners force degree-two cyclic blocks
and singleton regular-to-orbit supports. Each remaining repeated-kernel orbit has three possible local size
pairs `(1,2),(1,1),(2,1)`. The fixed edges to those remaining orbits are forced, and at least one of the two
other fixed-to-moving edges is required by component balance. Fiber translations and independent x/y sign
changes leave at most 27 canonical supports. All have exact dual bounds below three, the largest being
5511/2000. `python search/event30_c3square_opposed.py` checks all certificates and 54 phase isomorphisms.

*Proof, aligned multiplicities (finite certificate):* independent fiber translations normalize each of the
six regular-to-orbit supports to `{0}` or `{1,2}` without restricting the other edge orbits. The complete group
action has 54 cross-context edge orbits. Necessary triangle, degree, row-distinction and fixed-point conditions
give a reviewed SAT encoding. Exact structural certificates exclude 299 generated supports and all their
subgraphs. The other 65 assignments map explicitly to fourteen representatives, with rational dual bounds
below three (largest 1714/625). A separately checked LRAT proof derives the empty clause from the base CNF
and these 364 certified cuts, establishing complete coverage of the normalized family. No bounded-search
failure or numerical infeasibility is used.

The full proof bundle is `search/event30_c3square_aligned_certificates/`. Standard Python verifies all 313
exact certificates, the group action, orbit partition, vertex maps, clause bindings and 222 RUP proof steps:
`python search/overnight30_c3square_search.py --verify-coverage search/event30_c3square_aligned_certificates`.
The optional `--rebuild-base` additionally regenerates the reviewed base CNF using python-sat. ∎

**Theorem 3.42 (no nine-vertex symmetry orbit).** In a thirty-event GHZ graph, a group of automorphisms preserving
each context cannot have an orbit of size nine in even one context. The other contexts' orbit structures are
arbitrary. This does not exclude every group whose order is divisible by nine.

*Proof:* first exclude a C₃×C₃ subgroup acting regularly on nine events of a context. Faithfulness on every
context (Proposition 3.14) leaves only orbit types R=(9,1), T=(3,3,3,1), or D=(3,3,1,1,1,1), with distinct kernel
lines as needed for faithfulness. A second R is excluded by Theorem 3.39; D has four fixed vertices but only two
possible nonempty proper invariant neighborhoods in R, contradicting injectivity. Thus the other two contexts
are T. Their kernel-line sets coincide by neighborhood injectivity; Theorems 3.40 and 3.41 exclude respectively
three and two distinct lines.

Now let G have a nine-orbit in one context. Its action there is faithful. A Sylow 3-subgroup P is transitive
on that orbit: choose it to contain a Sylow 3-subgroup of a point stabilizer, and use the index nine. Conjugate
P into a Sylow subgroup `C₃ wr C₃` of S₉. Its intersection B with the base F₃³ is nonzero and invariant under
the cyclic block shift T. Since `(T−I)³=0`, B contains the nonzero diagonal shift z. A lift g of the block cycle
either has order nine, excluded by Theorem 3.38, or has order three and commutes with z. In the latter case
⟨g,z⟩ is a regular C₃×C₃ subgroup, already excluded. The exact checker
`python search/event30_degree9_group.py` independently enumerates all thirteen transitive subgroups of this
Sylow group and verifies the required regular subgroup in each. ∎

**Direct exclusion of six actions.** Supports invariant under Z10 or D5 (regular), A5 or S5 (on 2-subsets), F20 (on
its ten cosets of an involution) or Z2⁴ ⋊ Z5, acting in the same way on the three contexts, were first excluded
directly: all 1279 maximal invariant supports carry exact certificates, the largest bound being 2.867
(`search/symmetric_theta.py --certify`, about 5 minutes). Theorem 3.35 below includes these cases. Section 1.1 had
scanned the regular cases numerically (tri-Cayley graphs over groups of order ≤ 12).

```sh
python3 search/symmetric_theta.py --certify     # about 5 minutes
python3 search/covariant_d19.py
python3 search/aligned_d19.py
python3 search/transfer_d19.py
```

## Which symmetries can a 30-event GHZ graph have? (former §2.6)

Dimension 19 forces exactly 30 events in contexts (10,10,10) (Theorem 1.6). Every statement in this section is about
the support graph alone, so it holds in every dimension, and in particular in dimension 19. Let K be the group of
automorphisms of H that map each context to itself. Two facts from Section 1.10
(Proposition 3.14 and Corollary 3.15, from `research/ghz-gaps-four-context`, checked here) drive everything:
* (F1) K acts faithfully on each context. An automorphism fixing a context pointwise is the identity.
* (F2) For contexts A ≠ B, b ↦ N_A(b) is a K-equivariant injection of B into the nonempty proper subsets of A. In
  particular, if K has r orbits on A, it fixes at most 2^r − 2 vertices of B.

**Lemma 3.34 (minimal transitive groups of degree 10).** Every transitive permutation group of degree 10 contains a
transitive subgroup permutation-isomorphic to one of six groups:
* C10 or D5, acting regularly;
* F20 = AGL(1,5), on its ten cosets of an involution;
* A5, on the ten 2-subsets of {1,…,5};
* 2⁴:5, on Z5 × Z2: translations and even sign changes;
* 5²:8, on two blocks of five points: the two block rotations σ1, σ2 together with t of order 8, where
  tσ1t⁻¹ = σ2 and tσ2t⁻¹ = σ1², so that t² multiplies both blocks by 2.

*Proof.* Let T be a minimal transitive subgroup.
1. *Primitive.* The nine primitive groups of degree 10 are A5, S5, A6, PGL(2,9), M10, S6, PΓL(2,9), A10 and S10.
   * A5 and S5 act on the 2-subsets of five points.
   * The other seven contain A6, acting on the ten splittings of six points into two triples.
   * A point stabiliser A5 of A6 acts on these splittings as on 2-subsets.
2. *Blocks of size 2.* T has an element σ of order 5. It is a 5-cycle on the five blocks and has two point orbits.
   * Suppose T contains a nontrivial sign change k.
     * The σ-module generated by k is ⟨11111⟩, the even-weight code, or everything.
     * T therefore contains C10 or 2⁴:5.
   * Otherwise T embeds into the transitive subgroups of S5 of order divisible by 10.
     * D5 gives the regular D5.
     * F20 gives the coset action of F20.
     * S5 contains a transitive F20.
     * A5 is impossible: its block stabiliser A4 has no subgroup of index 2.
3. *Two blocks of size 5.* Let P be a Sylow 5-subgroup.
   * If |P| = 5, then P = ⟨σ⟩ acts with two 5-cycles. The Frattini argument gives a block-swapping 2-element t
     normalising P. According as t centralises, inverts or acts with order 4 on P, ⟨σ, t⟩ is C10, D5 or F20.
   * If |P| = 25 and some block-swapping t fixes a line through σ1^aσ2^b (a, b ≠ 0), the same argument applies to
     that line.
   * Otherwise t acts on P = F5² with L² = cI, c a non-square. Then t has order 8 and T = P⋊⟨t⟩ = 5²:8. It is
     minimal because no subgroup of order 5 is normalised by a block-swapping element. ∎

**Theorem 3.35 (no transitive symmetry).** No 30-event GHZ graph, in any dimension, has a context-preserving
automorphism group that is transitive on one of its contexts.

*Proof.* Suppose K is transitive on A. Let M ≤ K be minimal transitive on A; by Lemma 3.34 it is one of the six groups.
1. By (F1) and (F2) with r = 1, M acts faithfully and without fixed points on B and on C.
2. The orbit sizes of each group leave only these actions on ten points:
   * C10: regular only (the 5+5 and 2+2+2+2+2 actions are not faithful);
   * D5, F20, A5: the transitive action, or two copies of the natural action on five points;
   * 2⁴:5 and 5²:8: a transitive action with one of three point-stabiliser classes.
3. For every such triple of M-sets, the table lists all maximal triangle-free M-invariant supports.
   * Every one has ϑ(H̄) < 3.
   * One representative of every class (classes as defined below the table) carries a rational dual certificate
     with an exact PSD check.
4. ϑ is monotone, so every M-invariant support has ϑ(H̄) < 3. ∎

| minimal group M | actions on (A, B, C) | maximal invariant supports | classes | max ϑ(H̄) | largest certified bound |
|---|---|---|---|---|---|
| C10 | (10, 10, 10) | 50829 | 200 | 2.82847 | 5659/2000 |
| D5 | (10, 10, 10) | 35729 | 74 | 2.76659 | 6919/2500 |
| D5 | (10, 10, 5+5) | 20877 | 97 | 2.80754 | 5617/2000 |
| D5 | (10, 5+5, 5+5) | 24353 | 451 | 2.84853 | 5699/2000 |
| F20 | (10, 10, 10) | 519 | 83 | 2.86603 | 2867/1000 |
| F20 | (10, 10, 5+5) | 223 | 223 | 2.89072 | 28917/10000 |
| F20 | (10, 5+5, 5+5) | 287 | 287 | **2.91609** | 29171/10000 |
| A5 | (10, 10, 10) | 16 | 16 | 2.77227 | 27733/10000 |
| A5 | (10, 10, 5+5) | 19 | 19 | 2.68825 | 6723/2500 |
| A5 | (10, 5+5, 5+5) | 62 | 62 | 2.67517 | 13381/5000 |
| 2⁴:5 | one stabiliser class on all three (3 cases) | 653 each | 130 each | 2.76659 | 6919/2500 |
| 2⁴:5 | mixed stabiliser classes (15 cases) | 425 each | 221 each | 2.52102 | 1261/500 |
| 5²:8 | one stabiliser class on all three (3 cases) | 13 each | 13 each | 2.66644 | 13337/5000 |
| 5²:8 | mixed stabiliser classes (15 cases) | 4 each | 4 each | 2 | 2 |

Here "10" is a transitive action and "5+5" two copies of the natural action on five points. "Classes" counts
supports up to the relabellings induced by automorphisms of M and of the three M-sets. A computer check confirms
that 5²:8 has exactly three conjugacy classes of subgroups of index 10, all with faithful coset actions.

`python3 search/transitive_symmetry.py --certify` reproduces the table.

**Consequences.**
* *Vertex-transitive graphs.* §1.1 checked only the Cayley ones. Suppose the full automorphism group preserves the
  context partition and is transitive on all 30 vertices.
  * The stabiliser of A is transitive on A, and K has index at most 2 in it.
  * So K has orbits (10) or (5,5) on A, and Theorem 3.35 excludes (10).
  * In the (5,5) case K contains an element of order 5 with two 5-cycles on A. By (F2) it then has two 5-cycles on
    every context.
* *Elements of order 5.* An element of order 5 acts with two 5-cycles on all three contexts ("C5-double") or with a
  single 5-cycle on all three. By (F2), two 5-cycles on A allow at most two fixed points on B.

**Theorem 3.36 (complete C5-double exclusion, 12 Nov).** No thirty-event GHZ graph, in any dimension,
admits a context-preserving automorphism with two 5-cycles on each of its three contexts. No symmetry of the
realizing vectors, uniform event probabilities, or restriction to real realizations is assumed.

*Computer-assisted proof.* Label the six five-orbits by `A0,A1,B0,B1,C0,C1`. Each of the twelve cross-orbit
blocks is a shift subset of Z5, with cardinality between zero and five. Theorem 3.17's orbit/context probability
budgets, Theorem 3.19's Hall condition and Theorem 3.18's regularity restriction give necessary quotient filters.
For each nonempty triple of blocks, Cauchy-Davenport and triangle-freeness force the three cardinalities to
sum to at most six. The six-node quotient itself must contain a triangle, by Proposition 3.14. Exhausting all
block counts leaves **2,947,616 labelled quotients**, or **62,891 classes** under context permutations and
within-context orbit swaps. Independent C++ and Python implementations compare the entire labelled sets.

Average a state-weighted Gram matrix over the cyclic action. Its orbit probabilities satisfy
`4/45 < x_i < 1/9` and `x_(2k)+x_(2k+1)=1/5`. Thus every neighborhood mass lies in an exactly computable
rational interval. Maximizing the three-sector harmonic bound over the two-mass rectangle, with upward
rational rounding, excludes **62,198** quotient classes. Twelve exact saturation certificates and 169 exact
probability certificates exclude another 181, leaving **512 quotients**. This averaging is used only for a
rank-free obstruction and does not require an equivariant realization.

Each remaining quotient has a spanning tree of nonempty proper shift blocks. Fix the five relative orbit
translations on that tree and enumerate all triangle-free shift assignments. Independent C++ and Python
counts agree, quotient by quotient: **122,796** normalized assignments remain. Common nonzero multipliers
of Z5 leave **31,084 representatives** (not necessarily pairwise nonisomorphic). Every representative has
an exact exclusion: **10,192** have a same-context pair with no length-three path, so Proposition 3.14 applies;
the other **20,892** have rational theta-dual bounds at most **598932314483/200000000000 < 3**.
All certificates are graph-bound
and checked by two arithmetic implementations. Numerical optimization only discovers the dual candidates;
integer matrix products and diagonal-dominance bounds verify positivity. No representative is left unresolved. ∎

The full census, analytic derivation, certificates and reproduction instructions are in
`search/c5_double_classification/2026-11-12/README.md`. Run `python search/c5_double_verify_all.py` to rebuild
both coverage stages and replay every certificate, without an SDP solver. Existing theorem numbers are unchanged.

**Consequences and remaining symmetry.**
* Combining Theorems 3.35 and 3.36 excludes every vertex-transitive action that preserves the three-context
  partition: the context-preserving kernel would have one ten-orbit or two five-orbits on each context, and
  the latter case contains a C5-double element, as above.
* Every context-preserving element of order five must now have exactly one 5-cycle and five fixed vertices
  in each context. A Sylow 5-subgroup has order at most five: a subgroup of order 25 in S10 contains an element
  with two disjoint 5-cycles. Faithfulness on each context follows from Proposition 3.14.
* C5-double was **not** the only unexcluded intransitive symmetry. C2, C3 and C4 actions, and the single-5-cycle
  action with five fixed points per context, remain possible subject to the existing restrictions. This is not
  an exhaustive list of group actions. C7 and C9 elements were already excluded by Theorem 3.38; the previous
  frontier paragraph here incorrectly listed them as open.
* Automorphisms that permute contexts without a transitive action on all thirty vertices, and fully asymmetric
  graphs, are not settled by this theorem. The global bounds remain `30 <= n_min <= 33` and `19 <= d_min <= 20`.

## Automorphisms that permute the contexts (11 December)

The results above concern automorphisms that preserve every context. This section treats two families defined by an
automorphism that permutes the contexts, and the vertex-transitive graphs. The proposition is exact. The scans are
numerical: the vertex-transitive scan is exhaustive, the two family searches are heuristic and are recorded as
searches, not as exclusions.

**Proposition 3.50 (rotating automorphism).** Let H be a three-context GHZ graph with contexts of size m and an
automorphism σ of order 3 with σ(A) = B, σ(B) = C, σ(C) = A. Label the vertices (x, k), x ∈ {1,…,m}, k ∈ Z₃, so that
σ(x, k) = (x, k+1), and let D be the digraph on {1,…,m} with x → y iff (x,0) ~ (y,1).

1. H is triangle-free iff D has no loop and no directed triangle. Adding the arc x → y (x ≠ y) keeps this property iff
   D has no path y → z → x.
2. H has a realization whose Gram matrix is σ-invariant. For it, let N_xy = ⟨g_(x,0)|g_(y,1)⟩. Then N is a real m×m
   matrix supported on D with N√c = Nᵀ√c = √c, and
   `1 + N + Nᵀ ⪰ 0`, `1 + ωN + ω̄Nᵀ ⪰ 0` (ω = e^{2πi/3}).
   Equivalently, the numerical range of N lies in the triangle T with vertices 1, ω, ω̄, and N is the compression to
   the span of A of an orthogonal U with U³ = 1 and Uψ = ψ. Conversely every such N on a digraph as in 1 gives a
   realization.
3. `tr N = tr N³ = 0`. Every z ∈ T has `Re z³ ≥ −1/8`, with equality only at the midpoints −1/2, −ω/2, −ω̄/2 of the
   sides. Hence the m − 1 eigenvalues of N other than the eigenvalue 1 of √c satisfy
   `Σ (Re λ³ + 1/8) = (m − 9)/8`, with every term nonnegative.

*Proof.* 1. A triangle has one vertex in each context, (x,0), (y,1), (z,2), and its edges are the arcs x → y, y → z,
z → x. Such a closed walk is a loop or a directed triangle. A new arc x → y can only be used once in a closed 3-walk
without a loop, together with a path y → z → x.
2. Average the optimal Lovász matrix X over ⟨σ⟩. Positivity, the support, the trace and the objective are preserved,
so the average is optimal and is a realization with probabilities c_x independent of k. It is block-circulant with
blocks C = diag(c), Y, Yᵀ, and Y = C^{1/2} N C^{1/2}. The context sums give the row and column sums of Y, i.e.
N√c = Nᵀ√c = √c. The Fourier transform over Z₃ block-diagonalizes X into C + Y + Yᵀ and C + ωY + ω̄Yᵀ and its
conjugate. After normalization by C^{−1/2} (all c_x > 0; drop events of probability zero), positivity says
`Re(ω^{k}⟨v|N|v⟩) ≥ −1/2` for k = 0, 1, 2 and every unit v, and these three half-planes intersect in T. A σ-invariant
Gram matrix defines an orthogonal U on the span of the events with U g_(x,k) = g_(x,k+1); it fixes
ψ = Σ_x √c_x g_(x,k). Conversely the three positivity conditions make the block-circulant matrix positive
semidefinite with largest eigenvalue 3 on the vector √c ⊗ (1,1,1).
3. N_xx = 0 because D has no loop, and (N³)_xx = Σ N_xy N_yz N_zx = 0 because D has no closed 3-walk. Eigenvalues lie
in the numerical range. For z = r e^{iθ} ∈ T with Re z³ < 0, let φ be the angle between z and the nearest midpoint
direction; then |φ| < π/6, r ≤ 1/(2 cos φ) and Re z³ = −r³ cos 3φ ≥ −cos 3φ/(8 cos³φ) = −(4 − 3/cos²φ)/8 ≥ −1/8, with
equality iff φ = 0 and r = 1/2. The eigenvalue 1 contributes 9/8 to Σ (Re λ³ + 1/8) = m/8. ∎

For m = 9 all other eigenvalues would sit at the three midpoints. For m = 10 the total slack is 1/8, so the family is
almost rigid: two exact spectra are {1, (−1/2)⁵, λ², λ̄²} with λ = 3/8 + 5i/(8√3), which forces d = 19, and
{1, 0, (−1/2)⁴, (e^{±iπ/3}/2)²}, which forces d = 20; in both N is normal. For m = 13 the slack is 1/2.

**Search in the rotation family (heuristic).** `search/rotation30.py` anneals over maximal digraphs (add an arc,
break the directed triangles it creates, re-maximalize) and solves the reduced m×m Hermitian program of part 2 for
each support. Results (`search/symmetric30.log`):

| m (events) | chains × steps | best ϑ(H̄) per chain |
|---|---|---|
| 10 (30) | 12 × 20000 | 2.916007 in 11 chains, all with the same support up to isomorphism (32 arcs, 96 edges); 2.906164 in one |
| 11 (33) | 6 × 20000 | 2.940102, 2.938537, 2.934601, 2.934600, 2.930760, 2.922676 |
| 12 (36) | 4 × 20000 | 2.994678, 2.994676, 2.983086, 2.981444 |
| 13 (39) | 2 × 20000 | 3.000000 in both (irregular supports with 50 arcs, 150 edges) |

Every best support was re-solved with the full Lovász program on 3m vertices, with the same values. For m = 10 the
optimal matrix has rank 20 and positive weights, and 2.916 lies between the C₅-double leader (2.913) and the best
asymmetric support (2.937).

How much this says: the search is not exhaustive. H36 belongs to the family for m = 12 (it has a context-rotating
automorphism of order 3, found by a direct isomorphism search), and none of the four chains at m = 12 found it; they
stop at 2.9947. At m = 13 both chains reach 3, on irregular supports that are not the tri-Cayley graphs of §4.4. So
the search finds GHZ graphs where they are frequent and can miss an isolated, highly symmetric one. For m = 10 the
most symmetric candidates, vertex-transitive and context-transitive supports, are excluded independently (below and
Theorem 3.35). The agreement of eleven chains at m = 10 is evidence, not a proof, that the rotation family contains
no thirty-event GHZ graph. For m = 11 the chains do not agree, and the best value is 2.940.

**Proposition 3.51 (swap family).** Let H be a three-context GHZ graph with an involutive automorphism that fixes A
pointwise and exchanges B and C. Identify each vertex of B with its neighbourhood in A, a nonempty *block*. Then the
corresponding vertex of C has the same block, and a B-vertex and a C-vertex can only be adjacent if their blocks are
disjoint. With plans Y (points × blocks, supported on the incidences, marginals c_A and c_B) and Z (blocks × blocks,
symmetric, supported on adjacent pairs, marginals c_B), and the normalized matrices N = C_A^{−1/2} Y C_B^{−1/2},
Ẑ = C_B^{−1/2} Z C_B^{−1/2}, the Gram matrix is positive semidefinite iff

    2 NᵀN − 1 ⪯ Ẑ ⪯ 1.

*Proof.* A B-vertex with block L and a C-vertex with block M and a common point would form a triangle. In the basis
of symmetric and antisymmetric combinations of the two copies the invariant matrix X splits into
[[C_A, √2 Y], [√2 Yᵀ, C_B + Z]] and C_B − Z. The Schur complement of the first is C_B + Z − 2YᵀC_A^{−1}Y. ∎

For a net of order q with r classes, N = (incidence)/√(rq) and Ẑ = (parallel and distinct)/(q − 1). On vectors that
sum to zero on every parallel class the condition is 2/r − 1 ≤ −1/(q − 1), i.e. r(q − 2) ≥ 2(q − 1), which is
the condition of §4.7 for H(q,r). The swap family is therefore the generalization of H(q,r) from nets to arbitrary block
systems, with "parallel" replaced by "disjoint". It contains the linear 10₃ constructions of Theorem 3.43.

**Search in the swap family (heuristic).** `search/swap30.py` takes every pair of disjoint blocks as adjacent and
anneals over incidence matrices. Results (`search/symmetric30.log`):

| sizes (A; B = C) | chains × steps | best ϑ(H̄) per chain |
|---|---|---|
| (9; 12), control | 2 × 20000 | **3.000000** (twelve 3-point blocks, four through each point: H33 rediscovered), 2.933412 |
| (10; 10), 30 events | 4 × 15000 | 2.866025, 2.831523, 2.827272, 2.822374 |
| (11; 10), 31 events | 2 × 15000 | 2.866025, 2.830855 |
| (12; 10), 32 events | 2 × 15000 | 2.866025, 2.850163 |
| (10; 11), 32 events | 2 × 15000 | 2.843766, 2.832766 |

The value 2.866025 = 2 + √3/2 occurs with one block that contains all or nearly all points. The chains do not agree
with each other at 30–32 events, so these are lower bounds on the family maxima only; they are far below 3. Every
best support was re-solved with the full Lovász program.

**Vertex-transitive graphs with 30 and 33 vertices (exhaustive, numerical).** Theorems 3.35 and 3.36 exclude the
vertex-transitive graphs whose automorphism group preserves the partition into contexts. The remaining ones are
covered by a direct scan. Every vertex-transitive graph is a union of self-paired orbital classes of a transitive
permutation group, so `search/vt_enumerate.g` runs over the GAP library of all transitive groups of the given degree
(5712 groups of degree 30, 162 of degree 33) and lists every triangle-free union of degree at most n/3. The same
script without the triangle-free filter reproduces the known numbers 14, 9, 22 and 74 of vertex-transitive graphs
with 8, 9, 10 and 12 vertices. `search/vt_theta.py` then tests 3-colourability and solves the Lovász program for
every distinct labelled graph (`search/vt_theta.log`):

| n | labelled graphs | max ϑ(H̄) | 3-colourable | max ϑ(H̄) among them |
|---|---|---|---|---|
| 30 | 52053 | 2.845070 | 48603 | 2.806749 |
| 33 | 1375 | 2.835521 | 1105 | 2.554161 |

The overall maxima belong to graphs that are not 3-colourable. For n = 30 the maximum 2.8451 is attained by a
7-regular graph that is not a Cayley graph: none of its labelled copies arises from a regular group, and the smallest
transitive group that produces it has order 180. The largest value on the regular groups is 2.8393, in agreement with
the earlier Cayley scan (`search/cayvt.log`), and for n = 33 the two scans agree at 2.8355. So **no
vertex-transitive graph with fewer than 36 vertices is a three-context GHZ graph** (numerical, with margin 0.15),
Cayley or not. H36 is vertex-transitive.
