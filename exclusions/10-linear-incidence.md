# Balanced linear-incidence constructions on thirty events

Full proofs for [RESULTS.md](../RESULTS.md) §3.7.
Statement numbers are those of RESULTS.md ([README.md](README.md#statement-numbers) maps the old ones).
Section numbers inside the text (§N.M, Section N.M) refer to the layout of RESULTS.md before the
reorganisation of 7 December 2026; [README.md](README.md) maps them to the current layout.

**Statements:** Theorem 3.43.

**Computation files used** (paths cited in the proofs below):

* `search/construction30_configurations.py`
* `search/construction30_configurations_audit.py`
* `search/construction30_configurations_certificates.json`
* `search/construction30_mixed.py`
* `search/construction30_nonlinear.py`

---
## Testing a balanced incidence construction on thirty events (former §1.10)

A natural way to seek (10,10,10) is to replace H33's affine plane by a **linear 10₃ configuration**: ten points,
ten three-point lines, three lines through each point, and at most one line through any pair of points.
Let A be the points and B,C two copies of its lines. Join points to incident lines and B-lines to disjoint C-lines.
The resulting H has 30 vertices, is triangle-free and 6-regular, with three neighbours per other context.

**Theorem 3.43 (computer-assisted, exact certificates).** Every graph in this family satisfies
**θ(complement(H)) ≤ 11/4 < 3**. None is a three-context GHZ graph in any dimension, over ℝ or ℂ, regardless of
probabilities or overlap weights. Here B and C must be copies of the **same** labelled line system.

*Exhaustive reduction and certificate.*

1. Each point is collinear with six others. Its three noncollinear points form its neighbourhood in a simple cubic
   **leave graph** L on ten vertices. The ten lines decompose the edges of `K₁₀ − L` into triangles. Conversely every
   such decomposition gives a linear 10₃ configuration.
2. Enumerate all cubic L by filling the missing neighbours of one unfinished vertex at a time. Isomorphic partial
   graphs have the same completion classes, so exact isomorphism permits safe deduplication. This gives **21** cubic
   graphs (19 connected, two disconnected), without importing a catalogue. Graph hashes select comparison buckets;
   they never decide isomorphism.
3. Enumerating triangle exact covers of their complements gives **20** decompositions and **10** incidence-isomorphism
   classes. For each resulting H, store a rational symmetric matrix D with D_ii = 1 and D_ij = 1 on edges of H.
   Exact elimination verifies `(11/4)I − D ≻ 0`. The Lovász dual therefore gives the claimed bound.

The largest numerical theta value among the ten classes is approximately 2.744732, but the theorem uses only the
rational certificates and the finite enumeration. An independent audit used a different partial-graph completion
order, a SAT exact-cover encoding, and integer Bareiss determinants; it reproduced all 21 leaves and 20 covers and
verified all 300 leading principal minors across the ten certificates.

```sh
python search/construction30_configurations.py verify
python search/construction30_configurations_audit.py
```

This regenerates the complete classification, checks coverage by the saved representatives, and verifies all
rational duals. The first checker needs NetworkX; the independent audit also needs python-sat. Neither uses an SDP
solver. Data: `search/construction30_configurations_certificates.json`.
The `generate` mode additionally needs CVXPY/Clarabel to regenerate the rational witnesses.

**Scope.** This is stronger than excluding the constant-overlap Gram matrix `I+A/3`: it excludes every quantum
realization of these ten graphs. It does not exclude choosing **different** linear configurations for B and C on the
same point set, or arbitrary (10,10,10) graphs. Those are separate construction targets.

**Different B,C line systems (bounded construction search).** `search/construction30_mixed.py` independently
chooses the two incidence types and varies their relative point labelling, retaining every allowed disjoint-line
edge. Twenty runs, covering all ten B-types with two seeds each, made 1400 mutations. The best numerical theta
was **2.841082702**, with a saved exact upper bound **713/250 = 2.852** for that graph. All twenty saved best graphs
have rational dual certificates below 3. This is not an exhaustive exclusion of the mixed-line family.

```sh
python search/construction30_mixed.py verify
```

Verification needs only standard Python and excludes the saved graphs without assumptions on their event
probabilities or realization dimension.

**Allowing repeated point pairs (bounded construction search).** A further extension drops linearity: B and C each
still have ten distinct three-point lines and three lines through every point, but two lines may share two points.
Starting from the best mixed-linear graph, `search/construction30_nonlinear.py` made 1200 degree-preserving incidence
switch proposals over four seeds (344 accepted, 1167 SDP evaluations including the shared starting graph).
It found no improvement; all four saved best graphs remain the starting graph, with exact theta upper bound 713/250.
The nonlinear family is not exhausted or excluded. Its saved certificates can be checked with
`python search/construction30_nonlinear.py verify`.

Requiring distinct lines loses no 30-event GHZ example in this construction. Duplicate lines within B or C would
be nonadjacent vertices with identical neighbourhoods. In a primal theta Gram representation, replace their two
orthogonal vectors by their sum. This preserves positivity, trace, objective and every prescribed zero, producing
a triangle-free, three-colourable graph on 29 events with theta 3, contrary to Corollary 1.3.
