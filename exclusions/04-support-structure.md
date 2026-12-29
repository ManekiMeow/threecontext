# Support obstructions on thirty events

Full proofs for [RESULTS.md](../RESULTS.md) §3.3.
Statement numbers are those of RESULTS.md ([README.md](README.md#statement-numbers) maps the old ones).
Section numbers inside the text (§N.M, Section N.M) refer to the layout of RESULTS.md before the
reorganisation of 7 December 2026; [README.md](README.md) maps them to the current layout.

**Statements:** Proposition 3.14, Proposition 3.13, Corollary 3.15, Theorem 3.16, Theorem 3.17, Theorem 3.18, Theorem
3.19, Theorem 3.20, Theorem 3.21, Corollary 3.22.

**Computation files used** (paths cited in the proofs below):

* `search/event30_degree_two_cover.py`
* `search/event30_disjoint_probability.py`
* `search/event30_hall.py`
* `search/event30_one_sided_regular.py`
* `search/event30_orbit_degree.py`
* `search/event30_regular_blocks.py`
* `search/overnight30_disjoint_reviews/2026-11-05T0000/`

---
**Proposition 3.14 (event contraction and a weak involution).** In a thirty-event GHZ support graph, every two
vertices in the same context are endpoints of a length-three path whose internal vertices lie in the other two
contexts. More generally, no nontrivial identification of vertices within contexts can have a triangle-free
quotient. Each pair-support adjacency matrix therefore has distinct rows and columns, and the group of
automorphisms preserving each context acts faithfully on each context. If an automorphism exchanges exactly one pair
in each context and fixes all other vertices, its six moved vertices must induce a **six-cycle**.

*Proof:* use the state-weighted vectors `f_i = √c_i g_i`, whose sum in each context is ψ. Replace each identified
group by the sum of its vectors. Within-context orthogonality preserves both the total squared norm and the
context sums, and an absent quotient edge still imposes orthogonality. Thus a triangle-free quotient would be
a GHZ graph on fewer than thirty vertices, contrary to Corollary 1.3. Identifying just u,v can create a triangle
only from a path `u–b–c–v` through the other contexts, proving the first assertion.

If u,v have identical neighborhoods in either other context, either orientation of such a path would close an
original triangle. This proves the row/column assertion. An automorphism fixing one context pointwise gives each
vertex and its image the same neighbors there, so distinctness forces it to fix every vertex.

For the stated involution, apply that assertion to each exchanged pair. Neither internal path vertex can be
fixed: invariance would then give an original triangle. Hence all three blocks between the moved pairs are
nonempty. Each invariant block is a matching or K₂,₂. A K₂,₂ block, together with the other two nonempty blocks,
would contain a triangle. All three blocks are therefore matchings; their union is a six-cycle or two triangles,
and triangle-freeness leaves only the six-cycle. ∎

**Proposition 3.13 (context contractions below 33 events).** In a positive-event realization with
30–32 events, fix a context X. On X form a graph D joining distinct x,x′ when a length-three path
x–y–z–x′ exists, with internal vertices in the other two contexts in either order. Then χ(D) ≥ 10,
in every realization dimension. Consequently:

* On a ten-event context every pair is joined in D, including in the unequal sub-33 partitions.
* On an eleven-event context the missing edges of D form a subgraph of a star. In particular
  two disjoint missing pairs or a missing triangle exclude the support.
* On a twelve-event context a matching of three missing pairs, a missing four-clique, or a
  missing triangle disjoint from a missing pair excludes the support. These three tests together
  characterize χ(D) ≤ 9 on twelve vertices.

*Proof.* Suppose X can be partitioned into at most nine independent sets of D. Since |X| ≥ 10,
split classes until there are exactly nine. Merge each class by summing its state-weighted vectors
as in Proposition 3.14. The squared norm of each sum is the sum of its members' positive
probabilities. The normalized sums are mutually orthogonal and their span contains ψ.
Any triangle in the quotient would use a Y–Z edge and two X-members of the same class,
giving a forbidden path or an original triangle. The actual merged support is a subgraph of
this quotient. A nine-event context therefore has a GHZ realization with the original other
two context sizes. Theorem 1.2 requires both to be at least twelve, impossible with |X| ≥ 10
and at most 32 original events.

For eleven vertices, two disjoint missing pairs or a missing triangle save two colours.
A pairwise intersecting family of edges with no triangle lies in a star. For twelve vertices,
a partition into nine classes saves three colours, with non-singleton class sizes 4, 3+2,
or 2+2+2. Each class must be a clique of missing edges. ∎

**Corollary 3.15 (orbit-counting obstruction, strengthened at 22:00).** Let K be a group of automorphisms preserving
each context of a thirty-event GHZ graph. If K has r orbits on context A, then it fixes at most **2ʳ−2** vertices
in any other context B. More generally, B embeds equivariantly into the nonempty proper subsets of A.
In particular, no such graph admits a C₅ action with orbit decompositions **(5,5), (5,1,1,1,1,1),
(5,1,1,1,1,1)** (`c5_mixed`), in any dimension.

*Proof:* every event has a neighbor in each other context. Its A-neighborhood cannot equal all of A: a neighbor
in the third context would then miss A entirely by triangle-freeness. The neighborhood map is therefore an
equivariant map into nonempty proper subsets, and Proposition 3.14 makes it injective. A K-fixed vertex has a
neighborhood that is a union of K-orbits, with only 2ʳ−2 nonempty proper choices. The stated C₅ action would
give five fixed B-vertices but only two such neighborhoods. ∎

For cyclic actions, the stronger equivariant injection also compares the numbers of subset orbits of each
length. Exhausting the 42 cycle partitions of ten vertices leaves exactly four forbidden ordered type pairs
among pairs of equal permutation order: `(10) → (5,2,2,1)`, `(10) → (5,2,1,1,1)`,
`(6,4) → (4,3,1,1,1)`, and `(5,5) → (5,1,1,1,1,1)`. This enumerates obstructions from this particular
neighborhood-injection test, not all impossible symmetry types.


**Theorem 3.16 (pair-component bridge constraints).** Let (X,Y) be a component of the support between two
contexts, and let W consist of third-context vertices with neighbors in both X and Y. In any positive-event
GHZ realization,

    c(X) = c(Y) ≤ c(W).

Every third-context event must bridge at least one such component. No pair-support component can be a complete
bipartite graph. On thirty events, necessarily `|W| ≥ max(|X|,|Y|)`.

*Proof:* put `x = Σ_X √c_i g_i`, `y = Σ_Y √c_j g_j`. The equality of the full context sums gives
`x−y = −(Σ_{A\X} √c_i g_i − Σ_{B\Y} √c_j g_j)`. Pair-component orthogonality makes the two sides orthogonal,
so x = y = v. Thus `m := ||v||² = c(X) = c(Y) > 0` and `⟨ψ,v⟩ = m`. Every third-context vector outside W
is orthogonal to v, because it misses X or Y. Projection onto the third context, followed by Cauchy–Schwarz,
gives `m² ≤ c(W)||Π_C v||² ≤ c(W)m`. This does not assume that v lies in the third context span.
The component vectors sum to ψ, so a third-context event bridging none would have zero state probability.
A complete bipartite component has W empty by triangle-freeness, which is impossible. Finally, for thirty
events, `c(X) ≥ (|X|−1)/9`, whereas a nonempty W of size at most |X|−1 has `c(W) < |W|/9`; the empty case
is already excluded. Exchange X,Y for the other cardinality bound. ∎

**Theorem 3.17 (degree probability budget).** For each event let q≤r be its numbers of neighbors in the two
other contexts. Under the necessary conditions q≥1 and q+r≤10, put `a=(r−1)/9`, `b=(q−1)/9` and

    U(q,r) = 1/9,                                      if a ≤ 1/3;
             a(1−a)/(1+3a),                            if a > 1/3 and b ≤ (1−a)/2;
             1/(1/a + 1/b + 1/(1−a−b)),                otherwise.

Every thirty-event GHZ graph satisfies **Σ_{i∈I_k} U(q_i,r_i) > 1** in each context, without any symmetry or
uniform-probability assumption.

*Proof:* a proper neighborhood of size r has probability greater than (r−1)/9, because its complement has
10−r events, each below 1/9. Maximize the three-sector harmonic bound over the relaxed closed lower bounds
α≥a, β≥b. Strict convexity of `1/α+1/β+1/(1−α−β)` gives the three cases above: equal thirds, then
`(a,(1−a)/2,(1−a)/2)`, then `(a,b,1−a−b)`. In the first case Corollary 3.2 gives c_i<U. In the other cases an
active lower bound is strictly exceeded by the actual neighborhood mass, so again c_i<U. Sum over a context. ∎

This rejects the former screened asymmetric seed with numerical θ≈2.8876788: its A-context budget is exactly
**313/315 < 1**. The current C₅-double leader passes. `search/event30_orbit_degree.py` verifies the exact rational
bounds; summing over an automorphism orbit also yields necessary orbit-degree restrictions.

**Theorem 3.18 (regular pair-support restrictions).** In a thirty-event GHZ graph, if the supports A–B and A–C
are q- and r-regular bipartite graphs, then `(q,r)` is one of **(3,3), (3,4), (4,3)**. When all three pair supports are regular,
their degree triple is `(3,3,3)` or a permutation of `(3,3,4)`. Probabilities and complex overlaps remain free.

*Proof:* write `F(α,β,ρ)=1/(1/α+1/β+1/ρ)`. It is strictly concave on the positive probability simplex: the
variational formula `F=min_{s+t+u=1}(αs²+βt²+ρu²)` gives concavity, and equality requires proportional sector
vectors, hence identical vectors on the simplex. Regularity gives `Σ_A α=q`, `Σ_A β=r` and q+r<10, so Jensen yields
`1 ≤ 10F(q/10,r/10,1−(q+r)/10)`. Integer enumeration leaves the six pairs of Proposition 3.23. For (2,4),
(4,2) and (4,4), equality forces c_a=1/10 and sector masses q/10,r/10,1−(q+r)/10 at every A-event.

It suffices to exclude (2,4) and (4,4). Put E=Π_B, G=Π_C, `ρ=1−(q+r)/10`, `s=1+(q/10)/ρ`,
`t=1+(r/10)/ρ`, and L=sE+tG. Cauchy–Schwarz equality gives
`Lg_a = g_a + ψ/(√10·ρ)`, hence L=I on the reduced A-space orthogonal to ψ.
The projection identity

    s(LE+EL) = L²−tL+s(s+t)E

therefore makes the compression of E to that space the scalar `κ=(1−t)/(s(2−s−t))`: κ=4/9 for (2,4),
and κ=1/6 for (4,4). Since Eψ=ψ, distinct A-events have `⟨g_a|E|g_a′⟩=(1−κ)/10`. Equality also forces
`⟨g_a|g_b⟩=(√10/q)√c_b` on every A–B edge. Thus every pair of distinct A-events has common-B probability
mass `(1−κ)q²/100`, respectively 1/45 or 2/15. They need at least one or two common neighbors, respectively,
since each c_b<1/9. But the q-regular B-side supplies only `10·binom(q,2)` common-neighbor incidences:
10<45 in the first case, and 60<90 in the second. Contradiction. ∎

`python search/event30_regular_blocks.py` checks the operator identity using only projection idempotence,
the exact fractions, the incidence contradictions and the remaining degree triples.


**Theorem 3.19 (perfect matchings in every pair support).** Every bipartite pair support of a thirty-event GHZ
graph has a perfect matching, in every realization dimension.

*Proof:* let S be a nonempty subset of context A, and let N(S) be its allowed neighbors in context B.
Write P_S and P_N for the projections onto these orthonormal subsets. Since ψ belongs to the span of B and S
is orthogonal to B\\N(S), `P_S ψ = P_S P_N ψ`, hence `c(S) ≤ c(N(S))`. Suppose `|N(S)| ≤ |S|−1`.
For `1 ≤ |S| ≤ 9`, normalization and Corollary 3.2 give
`c(S) > (|S|−1)/9 ≥ c(N(S))`. If `|S|=10`, then `c(S)=1` while `c(N(S))<1`. Both are contradictions.
Hall's theorem supplies a perfect matching. This argument permits allowed edges with zero actual overlap
and complex realizations. Connectivity follows separately in every dimension by
[Proposition 3.82](13-pair-reduction.md). See also [Corollary 3.93z](49-matching-core.md). `python search/event30_hall.py` checks the certificate and boundary cases. ∎

*Consequence.* For an event x of context A, N_B(x) × N_C(x) is a zero block of the B–C support (triangle-freeness).
A 10×10 support with a perfect matching has no zero block with p + q > 10 (Frobenius–König), so
|N_B(x)| + |N_C(x)| ≤ 10.

**Theorem 3.20 (probability bounds for disjoint neighborhoods).** Let U be m events in one context of any
three-context GHZ realization. If their neighborhoods in another context are pairwise disjoint, their total
probability is strictly less than the following rational bound:

| m | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|
| bound | 7/32 | 5/16 | 2/5 | 15/32 | 21/40 | 23/40 | 49/80 | 13/20 | 27/40 |

These bounds allow unequal event probabilities, complex vectors and arbitrary realization dimension.
In particular, a thirty-event support cannot contain six such events. It also cannot partition a context
into such subsets of sizes (5,5), (5,4,1), or (5,3,2), allowing a different other context for each subset.
Singletons use the strict bound 1/9 from Corollary 3.2.

*Proof:* choose event phases with positive state overlaps and put `X_i=√c_i g_i`, `P_i=E X_i`, `Q_i=F X_i`,
where E,F project onto the other two context spans. Their Gram matrix together with ψ is positive semidefinite.
The X–X block is diagonal; disjoint neighborhoods make P–P diagonal. Projection idempotence gives X–P=P–P
and X–Q=Q–Q, while triangle-freeness makes every diagonal P–Q entry zero. Each state coupling is c_i.
Take the real part and average simultaneous permutations of the m indices. This preserves necessary linear
Gram conditions and does not assume any automorphism of the graph. Write c for mean probability, p,q for
mean P,Q squared norms, and r,t for mean off-diagonal Q–Q and P–Q entries. The standard and trivial
permutation subspaces give the positive semidefinite matrices

    S = [[c,p,q−r], [p,p,−t], [q−r,−t,q−r]],
    T = [[1,c,c,c],
         [c,c/m,p/m,(q+(m−1)r)/m],
         [c,p/m,p/m,(m−1)t/m],
         [c,(q+(m−1)r)/m,(m−1)t/m,(q+(m−1)r)/m]].

For each displayed m, the saved rational matrices Z_S,Z_T satisfy `Z_S ⪰ 0`, `Z_T ≻ 0` and the exact
coefficient identity `b_m/m − c = Tr(Z_S S)+Tr(Z_T T)`. Since T₀₀=1, the right side is strictly positive.
All identities and positivity checks use rational arithmetic in `search/event30_disjoint_probability.py`;
certificates are in `search/overnight30_disjoint_reviews/2026-11-05T0000/`.
Six events in a ten-event context have mass greater than 5/9, contradicting 21/40. Summing the bounds
over the stated context partitions gives respectively 15/16, 1411/1440, and 1, with strict inequality. ∎


**Theorem 3.21 (strict weighted-degree bounds and one-sided regularity).** For every ordered pair of contexts
A,B in a thirty-event GHZ graph,

    2 < Σ_{b∈B} c_b |N_A(b)| < 5.

Consequently, if all ten B vertices have the same A-degree q, then q is three or four. Neither the A-side
degrees nor the other pair supports need be regular. Every bipartite pair support has at least twenty edges.
These statements hold in every dimension and for complex realizations.

*Proof:* put `α_i=Σ_{b∈N_B(i)}c_b` for i∈A and `d̄=Σ_i α_i=Σ_b c_b |N_A(b)|`. The sector bound gives
`c_i≤h(α_i)`, where `h(a)=a(1−a)/(1+3a)` and `h″(a)=−8/(1+3a)³<0`. Jensen therefore gives
`1≤Σ_i h(α_i)≤10h(d̄/10)`, equivalently `(d̄−2)(d̄−5)≤0`.

At an endpoint q=2 or 5, equality forces every A probability to 1/10, every α_i=q/10, and the other two
sector masses to `β=ρ=(1−α)/2`. Saturation forces each allowed A–B overlap to `√(c_i c_b)/α`.
Expanding ψ in A then gives `√c_b=(|N_A(b)|/q)√c_b`; hence B is q-regular toward A.

Let E,F project onto B,C and put `s=(1+α)/(1−α)`, `L=sE+2F`. Cauchy equality makes L act as identity on
`span(A)∩ψ⊥`. The projection identity `s(LE+EL)=L²−2L+s(s+2)E` forces the compression of E there to be
`κI`, with `κ=1/s²`. Since Eψ=ψ, its compression in the A event basis is `κI+(1−κ)J/10`.
The saturated overlaps therefore force every pair of A events to have common-B probability mass
`q²(1−κ)/100`: this is 1/45 for q=2 and 2/9 for q=5. The first case requires a common neighbor for all
45 pairs, but ten degree-two B vertices supply only ten incidences. The second requires at least three
common neighbors per pair because every c_b<1/9, but ten degree-five B vertices supply only 100 incidences,
fewer than 135. Both endpoints are impossible. Allowed zero overlaps cause no problem: saturation itself
forces every incident allowed overlap to be nonzero.

For the edge bound, every B vertex has at least one A neighbor. If the degrees are constant, they are three
or four. Otherwise let δ≥1 be their minimum and e their sum. Then
`d̄=δ+Σ_b c_b(|N_A(b)|−δ)<δ+(e−10δ)/9=(e−δ)/9≤(e−1)/9`.
Since d̄>2, e≥20. `python search/event30_one_sided_regular.py self-test` checks the exact equality-case
arithmetic, projection identity and certificate controls. ∎


**Corollary 3.22 (closed small neighborhoods, arbitrary probabilities).** Let S be a subset of the thirty
events containing an entire context. Suppose each v∈S has at most two allowed neighbors in some other
context, and that its whole allowed neighborhood in that context lies in S. Then the support has no GHZ
realization, in any dimension and over complex vectors.

*Proof:* let M be the largest probability among events of S. For an event attaining M, its specified
neighbor mass is at most 2M. Since 0<M<1/9 and h is increasing through 2/9, the sector inequality gives
`M≤h(2M)=2M(1−2M)/(1+6M)`, hence M≤1/10. The full context A contained in S must therefore be uniform.
For each A event, equality forces its chosen small neighborhood to consist of exactly two events, each
of probability 1/10, with sector masses (1/5,2/5,2/5). Probabilities elsewhere need not be uniform.

Write I_B,I_C for the probability masses in intersections of two A events' B and C neighborhoods.
The same Cauchy-equality expansion used in Theorem 3.24 gives `3I_small+I_large=1/5` for equal small-side
orientations. Since I_small is a multiple of 1/10, it must vanish. Opposite orientations give
`3I_B+4I_C=2/5` and `4I_B+3I_C=2/5`, hence I_B=I_C=2/35. Each intersection lies inside one of the
two-element small neighborhoods, so its mass is a multiple of 1/10, a contradiction. Thus all ten A events
have the same orientation and pairwise disjoint two-element neighborhoods in a ten-event context. Impossible. ∎

Taking S to be all thirty events shows that **some event must have at least three allowed neighbors in
each of the other two contexts**. Triangle-freeness then gives a 3×3 zero rectangle in at least one context
pair, without any uniformity assumption. This does not force such a rectangle in each specified pair.
The closed subset is found by repeatedly removing vertices with no eligible whole neighborhood inside the
remaining set. Degrees are always measured in the original graph; deleting vertices never creates a new
eligible neighborhood. The certificate records the subset, contained context and chosen neighborhoods.
`python search/event30_degree_two_cover.py self-test` checks the exact arithmetic, full and proper closed
subsets, altered graphs, false certificates and the H₃₃/H₃₆ rational primal controls. The global
`degree_two_closure` method is used by both workers; symmetry cuts replay the same exact witness.
