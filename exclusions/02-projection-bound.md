# The three-projection bound and 31 events in dimension 19

Full proofs for [RESULTS.md](../RESULTS.md) §1.2. Statement numbers are global and unchanged.
Section numbers inside the text (§N.M, Section N.M) refer to the layout of RESULTS.md before the
reorganisation of 7 December 2026; [README.md](README.md) maps them to the current layout.

**Statements:** Lemma 29; Corollary 30; Theorem 31.

**Computation files used** (paths cited in the proofs below):

* `search/gap_search.py`
* `search/gap_search_results.json`
* `search/projection_bound.py`

---
## A stronger dimension bound from three projections (new, 4 Nov) (former §2.1)

*From the branch `research/ghz-gaps-four-context`. It was checked here by hand, by an adversarial numerical test of Lemma 29 (all rank
triples in D ≤ 6, 70 cases, 12 L-BFGS starts each: smallest slack 0, never negative), and on the H33 realization
(slack 0, ranks (8, 11, 11) in D = 19, E with eigenvalue 1/2 of multiplicity 3, and B–C principal cosines 1⁴ and (1/2)⁸).*

All statements in this subsection hold over **ℂ**, with no assumption of uniform probabilities, symmetry,
or uniqueness of the realization. Write d for the dimension of the span of the event vectors. The bound on n
below holds even with zero-probability events; delete those events before applying the subsequent case analysis.

**Lemma 29 (three-projection trace inequality).** For orthogonal projections A, B, C on a D-dimensional space,

    8 Re tr(ABC) ≥ rank A + rank B + rank C − 2D.

*Proof.* Put T = (BC + CB)/2. For fixed B,C, the minimum of `tr A(8T − I)` over projections A is the sum of the
negative eigenvalues of `8T − I`. Use the standard two-projection decomposition of B,C:

* On a one-dimensional joint eigenspace with eigenvalues b,c ∈ {0,1}, the contribution is at least
  `min(0, 8bc − 1) ≥ b + c − 2`.
* On a nontrivial two-dimensional block, B and C have rank one and overlap t ∈ (0,1). The eigenvalues of
  `8T − I` are `λ± = 4t² ± 4t − 1`. Their negative-part sum is at least −2, since
  `λ− + 2 = 4(t − 1/2)² ≥ 0` and `λ− + λ+ + 2 = 8t² ≥ 0`.
  This is precisely the required `rank B + rank C − 2·2 = −2` on that block.

Adding the blocks gives `tr A(8T − I) ≥ rank B + rank C − 2D`, proving the inequality. ∎

**Equality structure.** Equality forces an orthogonal direct sum of:

* two-dimensional blocks with three rank-one projections forming a trine: their sum is `(3/2)I` and
  `tr ABC = −1/8`;
* one-dimensional blocks on which exactly two of A,B,C are 1.

Indeed, on a nontrivial block equality requires t = 1/2 and A the negative eigenspace of `8T − I`.
On the joint eigenspaces, (b,c) = (0,0) cannot attain equality; the other cases force A = 1 − bc.
These minimizing eigenspaces are unique (no zero eigenvalues at equality), so A cannot mix the blocks.

**Corollary 30 (n ≤ 2d − 7, hence d ≥ 19).** Remove the common state ψ from the three context projections:
on `ψ⊥`, let `A_k = Π_k − |ψ⟩⟨ψ|`. Their ranks are `|I_k| − 1`, the ambient dimension is d − 1, and

    tr(A_1 A_2 A_3) = tr(Π_1 Π_2 Π_3) − 1 = −1.

Lemma 29 gives `−8 ≥ (n − 3) − 2(d − 1)`, or **n ≤ 2d − 7**. Combining this with n ≥ 30 excludes d = 18.
H33 attains equality, with n = 33 and d = 20. No assumption that the common state is unique is needed. ∎

The same decomposition also gives **d ≥ max_k |I_k| + 8**: each nontrivial block of `(A_2A_3 + A_3A_2)/2`
has one negative eigenvalue at least −1/8, so trace −1 needs at least eight blocks. Their number is at most
`(d−1) − max(rank A_2, rank A_3)`. Permute the contexts. H33 attains this bound too.

**Theorem 31 (31 positive-probability events in d = 19 are impossible).** Suppose such a realization exists,
with all 31 probabilities positive.

1. Equality in Lemma 29 gives exactly eight trine blocks, because their traces must add to −1. Together with ψ
   they account for 17 dimensions and rank 9 in each context. The two remaining dimensions belong to pair-intersection
   sectors. If their dimensions are x,y,z for pairs (1,2), (1,3), (2,3), then

       x + y + z = 2,   (|I_1|,|I_2|,|I_3|) = (9+x+y, 9+x+z, 9+y+z).

   A 9-event context would force n ≥ 33. Thus, up to permutation, (x,y,z) = (1,1,0), and the contexts have sizes
   (11,10,10). Call the two size-10 contexts B,C; their pair-intersection sector is zero.

2. Let Q project onto the two one-dimensional pair sectors. The frame operator is
   `F = (3/2)I + (3/2)|ψ⟩⟨ψ| + (1/2)Q`.
   Choose event phases with `⟨g_i|ψ⟩ = √c_i > 0`. For an edge b~c between B,C, triangle-freeness gives
   `⟨g_b|F|g_c⟩ = 2⟨g_b|g_c⟩`, while `⟨g_b|Q|g_c⟩ = 0`. Consequently

       ⟨g_b|g_c⟩ = 3√(c_b c_c),    Σ_{c∈N_C(b)} c_c = 1/3,

   and likewise with B,C reversed. The B–C overlap matrix has rank 9: its nonzero singular values are
   1 and eight copies of 1/2, from ψ and the eight trine blocks.

3. In either size-10 context, the deficits `δ_i = 1/9 − c_i ≥ 0` sum to 1/9. A subset of probability 1/3
   therefore contains either three events, all with δ_i = 0, or four events containing **all** events with δ_i > 0.
   (For a subset of size k, its deficit is `(k − 3)/9`, between 0 and 1/9.)
   Every deficient C-event has a neighbour in B, so all deficient C-events have identical B-neighbourhoods.
   Their columns in the overlap matrix are proportional. Rank 9 permits at most two such columns; positivity and
   total deficit 1/9 require at least two. Hence there are exactly two deficient events, of combined probability 1/9,
   and eight saturated events of probability 1/9. The same holds in B.

4. Choose two distinct saturated B-events b,b′. Lemma 3 gives Qg_b = Qg_b′ = 0. The trine decomposition then gives
   `⟨g_b|Π_C|g_b′⟩ = (1/4)⟨g_b|g_b′⟩ + (3/4)√(c_b c_b′) = 1/12`.
   On the other hand the edge formula in step 2 gives this entry as
   `9√(c_b c_b′) Σ_{c∈N_C(b)∩N_C(b′)} c_c`, whose prefactor is 1.
   The two deficient C-events are twins and occur together in this common neighbourhood. Its probability is
   therefore an integer multiple of 1/9, which cannot equal 1/12. Contradiction. ∎

**What remains.** After deleting zero-probability events, a dimension-19 example must have **n = 30 and contexts
(10,10,10)**. The event-number question still has four possible partitions below H33:
(10,10,10), (10,10,11), (10,10,12), and (10,11,11); all but the first require dimension at least 20.
Thus a 31- or 32-event example would improve the event record without improving the dimension record.

**Reproduction.** `python search/projection_bound.py` checks the block identities, equality shape enumeration, and
rational contradiction. The arguments above provide the proofs; no numerical optimizer is used in them.
`search/gap_search.py` performs a separate, bounded heuristic search over the four event-size partitions, starting
from modifications of H33. Its saved graphs and numerical values are in `search/gap_search_results.json`.
Three seeds and 150 mutations per seed were run for each partition (1800 mutations total):

| context sizes | best numerical θ | exact upper bound for that saved graph |
|---|---|---|
| (10,10,10) | 2.869169 | 14351/5000 = 2.8702 |
| (10,10,11) | 2.912789 | 14569/5000 = 2.9138 |
| (10,10,12) | 2.922369 | 14617/5000 = 2.9234 |
| (10,11,11) | 2.911353 | 7281/2500 = 2.9124 |

The last column comes from rational dual certificates verified by `dualcert.exact_upper`, reproduced with
`python search/gap_search.py --verify --output search/gap_search_results.json`. It excludes those four individual
graphs. **Failure to find θ = 3 in these runs does not exclude any of the four size partitions.**
