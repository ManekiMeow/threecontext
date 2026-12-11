# Further applications of three-context GHZ paradoxes

Follow-up to §2 of [`RESULTS.md`](../RESULTS.md) (self-testing and one-way communication). This note asks what
else H33 and the bounds of §1 are good for. Each item is marked **proved**, **computed** (numerical semidefinite
or linear program, not an exact certificate), **sketch**, or **dead end**.

Notation as in `RESULTS.md`: `H` is the non-orthogonality graph, `G` its complement (the exclusivity graph),
`S = Σ_i p_i` the sum of all event probabilities, with noncontextual bound 2 and quantum value 3.

| item | result | status |
|---|---|---|
| Randomness, any three-context paradox | every outcome of every context has probability ≤ 1/9, so ≥ log₂9 ≈ 3.17 bits per round against quantum side information | proved (§1.2) |
| Randomness, H33 | exactly log₂9 ≈ 3.17 bits (points) and log₂12 ≈ 3.58 bits (lines); KCBS in the same model gives 1.16 | computed (§1.3) |
| Randomness, larger rigid graphs | H(4,3): 4 bits; Perkel: log₂19 ≈ 4.25 bits | computed (§1.3) |
| Noise | any violation S > 2 certifies some randomness; for H33 that is visibility above 7/27 ≈ 0.26, and no inequality does better; KCBS stops at 0.585 | proved (§1.4); the curves are computed |
| Weak seeds | the quantum value equals the no-disturbance maximum, so arbitrarily weak setting randomness suffices, with three settings, the minimum possible | proved for ideal devices (§1.5) |
| Dimension-bounded model of arXiv:2510.12761 | reduces to the model above when the orthogonality tests are perfect | proved for ideal devices (§1.6) |
| Noise law | every three-context paradox in dimension d needs visibility > 7/(d+7); H33 and its blow-ups attain it | proved (§2.2) |
| Dimension witness | n nonzero events certify device dimension ≥ (n+7)/2 from three settings, for mixed states and any rank | proved (§2.3) |
| Communication | the classical bound is W = d + 1 in H33, H(4,3), Perkel and every extremal realization | proved (§2.5) |
| Three H33 settings at each of N sites | parity game wins with probability (2 + √3)/4 under a promise or 7/8 with all tuples sampled, against a local optimum of [1 + (2/3)^(N−1)]/2 | [proved](scaling.md#1-a-parity-game-using-all-three-h33-measurements) |
| Shallow circuits | a B-line and two C-lines implement the readouts of the 2D hidden linear function circuit | [proved](scaling.md#2-an-h33-readout-for-shallow-quantum-circuits) |
| Communication with k H33 systems | exact public-coin classical cost 21^k message values, quantum dimension at most 20^k | [proved](scaling.md#3-exact-communication-for-the-full-h33-table) |
| Stabilizer measurements | three stabilizer bases never give a three-context paradox, for any state | proved (§3.1) |

## 1. Semi-device-independent randomness

### 1.1 Setting, and how it relates to the literature

*Model E (exclusivity).* In each round the device receives a context k ∈ {A, B, C} and returns one event of that
context, or "none". Its events are projections P_i of any rank on a space of any dimension, acting on a state
shared with an adversary. The one assumption is the exclusivity structure: P_i P_j = 0 whenever i ≠ j are
non-adjacent in H. This is the model of Liu and Ramanathan (arXiv:2412.20126), "measurements are repeatable and
satisfy an intended compatibility structure", and of the robust self-testing of §2.1.

In this model the behaviours p are exactly the points of the theta body TH(G) (Cabello, Severini and Winter). So
the adversary's guessing probability is a semidefinite program, and it is tight. [`thetabody.py`](thetabody.py)
implements it: the adversary's measurement splits the behaviour into sub-normalized components, one per guess, each
in the cone over TH(G).

*What the two reference papers do.* Both use the five-event KCBS test on a qutrit and assume only the dimension.

* arXiv:2510.12761 (Meng et al., quantum-dot photons) adds preparations and measurements so that every KCBS
  event lies in a complete basis. A term S₁ tests the orthogonality relations and a term S₂ is the KCBS sum. With
  S₁ maximal, S₂ certifies 0.86 bits for a two-outcome measurement.
* arXiv:2601.08392 (Genzini et al., silicon chip) bounds the commutators by calibration and certifies 0.077 bits
  per round at the measured violation.

§1.6 shows that the first construction carries over to H33 unchanged.

*Closest prior work.* Liu and Ramanathan certify the maximum log₂d bits from a d-dimensional system with a graph
of 5d events, about 5d + 1 contexts. Certification with arbitrarily weak seeds needs the quantum value to reach
the no-disturbance maximum, which their family does only for d ≥ 9. They leave open which graphs with that
property have the fewest vertices and the fewest settings. Three-context GHZ graphs answer the second part: three
settings is the minimum for any contextuality (§1.5).

### 1.2 The 1/9 law (proved)

**Theorem A1.** In model E, suppose S = 3 is observed for a three-context GHZ graph. Then for every context, an
adversary holding quantum side information guesses the outcome with probability at most 1/9. So every context
yields at least log₂9 ≈ 3.17 bits of min-entropy per round.

*Proof.* The adversary's measurement decomposes the device's state into conditional states ρ_λ. Each has S ≤ 3,
and the average is 3, so each has S = 3. Purify ρ_λ to a vector ψ on a larger space, on which the events act as
P_i ⊗ 1. The unit vectors g_i = P_i ψ/‖P_i ψ‖, for the events with p_i > 0, satisfy the orthogonality relations of
G and have |⟨ψ|g_i⟩|² = p_i. They form a realization in the sense of §1.2 of `RESULTS.md`, so p_i ≤ 1/9 by Lemma 1.1. The "none"
outcome has probability 0. So the guessing probability is at most Σ_λ q_λ max_i p_i^λ ≤ 1/9. ∎

The bound is universal and is attained: the nine points of H33 have probability exactly 1/9. No such law holds
for GHZ-type paradoxes with more contexts. A context of Mermin's three-qubit paradox has four events of
probability 1/4, and a paradox can contain a context in which the state itself is an event.

Because d ≥ max|I_k| + 8 (Corollary 1.5), this method certifies at most log₂(d − 8) bits in dimension d. The line
contexts of H33 attain that limit: 12 = 20 − 8.

### 1.3 Exact values for the rigid graphs (computed)

`python3 applications/family.py` computes, for each graph, the range of every event's probability over all
realizations with S = 3.

| graph | n | contexts | d | certified bits per round | noise tolerated |
|---|---|---|---|---|---|
| H33 = H(3,4) | 33 | 9, 12, 12 | 20 | **3.170** (points), **3.585** (lines) | 0.741 |
| H(4,3) | 40 | 16, 12, 12 | 27 | **4.000** (points), 3.585 (lines) | 0.659 |
| Perkel | 57 | 19, 19, 19 | 37 | **4.248** (every context) | 0.685 |
| H(4,4), H(4,5) | 48, 56 | | 43, 50 | 3.170 (points), 3.40 (lines) | 0.53 |
| H(5,3), H(7,3) | 55, 91 | | 51, 87 | 3.87, 3.75 (points) | 0.52, 0.51 |
| KCBS (for comparison) | 5 | 5 pairs | 3 | 1.161 (three outcomes), 0.855 (two outcomes) | 0.415 |

In the first three rows the range of every event is a single point: the probabilities are the same in every
realization, and the context is uniform. For H33 this is Theorem 2.1. For H(4,3) and Perkel it is a numerical
statement. In the other affine graphs the events are not rigid, and only the largest value in a context counts;
the larger members of the family certify fewer bits than H(4,3). "Noise tolerated" is 1/(3 − n/d), the white-noise
fraction below which S > 2.

The two rigid affine graphs are exactly the two integer solutions of r(q − 2) = 2(q − 1), the boundary of the
positivity condition of §4.7 of `RESULTS.md`.

### 1.4 Robustness (computed)

`python3 applications/randomness.py` and `python3 applications/robust.py`. The state is mixed with white noise,
ρ = v|ψ⟩⟨ψ| + (1 − v)·1/d, and the events are ideal. "Score" means the adversary is constrained only by S;
"full" means by the whole behaviour. Entries are certified bits per round.

| visibility v | H33 points, score | H33 points, full | H33 lines, full | H(4,3) points, full | Perkel, full | KCBS, full |
|---|---|---|---|---|---|---|
| 1 (values of §1.3) | 3.170 | 3.170 | 3.585 | 4.000 | 4.248 | 1.161 |
| 0.999 | 2.936 | 2.983 | 3.316 | 3.708 | 3.891 | 1.083 |
| 0.99 | 2.494 | 2.592 | 2.816 | 3.139 | 3.287 | 0.932 |
| 0.98 | 2.261 | 2.370 | 2.547 | 2.834 | 2.953 | 0.851 |
| 0.95 | 1.855 | 1.965 | 2.076 | 2.305 | 2.380 | 0.685 |
| 0.90 | 1.470 | 1.563 | 1.626 | 1.805 | 1.846 | 0.496 |
| 0.80 | 1.022 | 1.078 | 1.103 | 1.225 | 1.234 | 0.263 |
| 0.70 | 0.737 | 0.764 | 0.770 | 0.834 | 0.847 | 0.115 |
| 0.60 | 0.528 | 0.533 | 0.529 | 0.536 | 0.564 | 0.012 |
| 0.50 | 0.352 | 0.352 | 0.337 | 0.297 | 0.339 | 0 |
| 0.40 | 0.195 | 0.195 | 0.177 | 0.100 | 0.146 | 0 |

* The loss near v = 1 is of order √(1 − v), as for every self-test of this kind (§2.1 of `RESULTS.md`). At 1% noise H33 still
  certifies 2.6 to 2.8 bits, about three times the ideal KCBS value.
* **Any violation gives randomness (proved).** If a conditional state returns one outcome of a context with
  certainty, its other events of positive probability are neighbours of that event, which are pairwise exclusive,
  so S ≤ 2. Hence S > 2 implies guessing probability below 1 in every context, for every three-context GHZ graph.
* H33 therefore certifies randomness for every v > 7/27, and no other inequality on the 33 events does better
  (proved; `python3 applications/noise.py` finds the same by linear programming). At v = 7/27 the behaviour is the
  mixture of the 72 incident point–line pairs with weight 2/243 each and the 24 pairs of distinct parallel lines
  of different copies with weight 11/648 each. With losses instead of noise the threshold is an efficiency of
  2/3, with weights 1/108 and 1/72.
* Knowing the full behaviour helps only a little, about 0.1 bit.

### 1.5 Weak seeds and the number of settings (proved for ideal devices)

*Three settings is the minimum.* If two cliques cover G, its complement is bipartite, so G is perfect and the
noncontextual, quantum and no-disturbance bounds coincide. Any contextuality therefore needs three contexts. With
three, the no-disturbance bound is at most 3 and the noncontextual bound at least 2. So three-context GHZ graphs
have the largest quantum-to-classical ratio possible with three settings, 3/2, and their quantum value equals the
no-disturbance maximum.

*Weak seeds.* Let the context be chosen by a source that the adversary partly controls: for every hidden state λ
of the adversary, each context has probability at least l > 0. Let e_k be the observed probability that context k
returns "none", and ē = Σ_k P(k) e_k. Since P(λ|k) ≥ P(λ) l / P(k),

    E_λ[3 − S_λ] ≤ ē / l .

For ideal devices ē = 0, so every λ has S_λ = 3 and Theorem A1 applies for every l > 0. The test condition, "an
event occurs in every context", does not depend on how the contexts are distributed. That is the feature of
all-versus-nothing proofs that randomness amplification needs. With noise and classical side information, the
score-only curve of §1.4 is concave and decreasing, so the guessing probability in a generation round with a
fixed context is at most its value at S = 3 − ē/l. Randomness survives as long as ē < l.

Each test round consumes log₂3 bits of seed. Generation rounds can use one fixed context.

### 1.6 The dimension-bounded prepare-and-measure model (proved for ideal devices)

*Model D.* A preparation device and a measurement device are black boxes limited to dimension 20, as in
arXiv:2510.12761 with dimension 3. Complete each context to an orthonormal basis of C²⁰, as `H33/H33.npz` does.
The preparations are the 60 basis vectors and ψ, and the measurements are the three bases.

**Proposition A2.** Suppose that (i) every basis vector, measured in its own basis, returns itself with certainty;
(ii) an event j never occurs on the preparation i when i and j are exclusive events of different contexts; (iii)
on ψ every context returns one of its events with certainty. Then each context's outcome on ψ has guessing
probability at most 1/9, for the points exactly 1/9 and for the lines exactly 1/12.

*Proof.* By (i), twenty states are perfectly discriminated by a twenty-outcome measurement in dimension 20. Their
supports are then orthogonal and one-dimensional, and the effects are the projections onto them. So each
measurement is a rank-one projective measurement whose eigenvectors are the preparations. Then (ii) says that
exclusive events are orthogonal projections. Conditions (i) and (ii) fix probabilities at 0 and 1, so they hold
for every value of any shared randomness. This is model E, and (iii) gives S = 3. ∎

In the language of arXiv:2510.12761, (i) and (ii) are the term S₁ and (iii) is S₂. That paper found its bound
trivial at the measured S₁. The same weakness is expected here: a robust version needs approximate orthogonality,
as in the ε-orthogonality of arXiv:2412.20126 or the commutator bound of arXiv:2601.08392. This is open.

### 1.7 Practical remarks

* **Generation needs no interferometer.** In the realization of `H33/h33.py`, context A is the computational
  basis and ψ is a uniform superposition of nine modes. A generation round detects which of nine modes the photon
  is in. Only the test rounds, contexts B and C, need a 20-mode transformation. The paradox certifies that the
  position is unpredictable, with the orthogonality relations as the only assumption about the measurement.
* **Comparison with source-independent generators.** A generator that measures a trusted pair of mutually unbiased
  bases in dimension 9 also certifies log₂9 bits, with two settings. It trusts the measurement fully. Model E
  trusts only which outcomes are exclusive.
* **The homodyne–FPGA experiment does not qualify as designed.** There the amplitudes are measured by homodyne
  detection and re-prepared, so a classical record of the state exists inside the device. The experiment can
  demonstrate the statistics of the paradox. A randomness claim needs a single photon, or another genuinely
  quantum carrier, that passes through the 20-mode transformation before any measurement.
* **Finite statistics.** The single-round bounds above enter entropy accumulation and a quantum-proof extractor in
  the usual way, as in arXiv:2601.08392. Not done here.

### 1.8 Open problems

1. A rigid family with unbounded context size. H33, H(4,3) and Perkel certify 3.17 to 4.25 bits. The larger
   affine graphs are not rigid. Taking k copies with one shared setting gives a three-context paradox again
   (§2.4), but it is not rigid either: only its "diagonal" events need positive probability.
2. Robust versions of Proposition A2 and of the weak-seed bound with approximate orthogonality.
3. An analytic curve for §1.4. The slope at v = 1 should follow from Proposition 2.2.
4. Key distribution. arXiv:2510.12761 builds a key-distribution protocol on the same structure. The analogue for
   H33 would use the three completed bases as signal states. I have not analysed it.

## 2. What scales, and what cannot

### 2.1 Limits of three contexts (proved)

* The ratio of quantum to noncontextual values of S is at most 3/2 (§1.5), in every dimension.
* The sender can sample an answer for each of the three contexts and send all three. So the classical message is
  at most about three times as long as the quantum one, and there is no exponential separation.
* The witness W of §2.2 of `RESULTS.md` equals (3n − tr F²)/2, where F is the frame operator. Since
  tr F² ≥ n²/d, W ≤ d·x(3 − x)/2 ≤ 9d/8 with x = n/d. The advantage measured by W is at most log₂(9/8) ≈ 0.17 bit.

These bounds apply to one device with three queries. Giving each of k systems its own query permits 3^k joint
settings. In this model H33 has an exponential ratio of Bell biases and a growing difference in fixed-length
one-way communication costs. [Games, circuits and communication](scaling.md)

### 2.2 Noise tolerance tends to one (proved)

**Proposition A3.** For every three-context GHZ paradox in dimension d, the maximally mixed state has
S = n/d ≤ 2 − 7/d. With white noise, S > 2 if and only if the visibility exceeds (2 − n/d)/(3 − n/d), and this
threshold is at least 7/(d + 7). Equality holds for H33 (7/27) and for its edge blow-ups in every dimension
d ≥ 21 (Proposition 1.10).

*Proof.* S on the maximally mixed state is tr F/d = n/d, and n ≤ 2d − 7 (Corollary 1.5). ∎

So the tolerated noise fraction d/(d + 7) tends to one, with three settings and the ratio fixed at 3/2. The bound
n ≤ 2d − 7 says exactly that this is optimal, and that no three-context test works on the maximally mixed state.
For comparison, the same threshold for KCBS is 0.585, and tests that work on every state need many contexts.

### 2.3 A dimension witness (proved)

In model E, if n of the projections are nonzero and S = 3, the device's Hilbert space has dimension at least
(n + 7)/2, and at least n_k + 8 for each context with n_k nonzero events. This holds for mixed states and any
rank: with Π_k the sum of the projections of context k and Q the projection onto the intersection of their
ranges (rank q ≥ 1), tr(Π₁Π₂Π₃) = 0, and Lemma 1.4 applied to Π_k − Q on the complement of Q gives
2D ≥ Σ rank Π_k + 7q. A single measurement with N outcomes
certifies dimension N. Three such measurements, with N events each, certify (3N + 7)/2.

### 2.4 Parallel repetition is exact (proved)

For k systems, two product events are exclusive if they are exclusive in some coordinate. The exclusivity graph is
the disjunctive product, for which both the independence number and the Lovász number are multiplicative. With all
3ᵏ product contexts the quantum value is 3ᵏ and the noncontextual bound is exactly 2ᵏ. A noncontextual model
passes a uniformly random product context with probability (2/3)ᵏ, and 2/3 is the smallest base that a GHZ-type
paradox allows. With visibility v per system the quantum value is (1.65 + 1.35v)ᵏ, so the separation is
exponential for every v > 7/27.

With one shared setting, the contexts Aᵏ, Bᵏ and Cᵏ alone form a three-context GHZ paradox with 9ᵏ + 2·12ᵏ events
in dimension 20ᵏ: a triangle would need a triangle in every coordinate.

### 2.5 The communication gap is always one (proved for the examples)

W − d = −1 + ½ Σ (λ − 1)(2 − λ) over the eigenvalues λ of F on ψ⊥. The sum is 4 in each rigid example. For
H(4,3) the spectrum is {3, 2², (5/3)⁹, (4/3)⁹, 1⁶} (§4.7 of `RESULTS.md`); for Perkel the Gram matrix is 1 + A/3
and the eigenvalues on ψ⊥ are the roots of λ² − 3λ + 19/9 = 0, each with (λ − 1)(2 − λ) = 1/9 and multiplicity 18.

| graph | d | W |
|---|---|---|
| H33 | 20 | 21 |
| H(4,3) | 27 | 28 |
| Perkel | 37 | 38 |

Equivalently Σ_{k<l} tr(Π_k Π_l) = n − d − 1. The same holds for every extremal realization, whose F has spectrum
{3, 2^(d−17), (3/2)^16}. It fails for the non-rigid affine graphs, where W < d (H(4,4): W = 104/3, d = 43). I expect it to hold for every
aligned triple (§3.2 of `RESULTS.md`) and have not proved it. Whether a (d + 1)-message protocol exists for
H(4,3) and Perkel, as it does for H33, is open.

## 3. Other directions

### 3.1 Three stabilizer bases never suffice (proved)

**Proposition A4.** Let B₁, B₂, B₃ be stabilizer bases of any number of qudits, the joint eigenbases of maximal
abelian Pauli subgroups G₁, G₂, G₃. For every state ψ there are b_k ∈ B_k with ⟨b_k|ψ⟩ ≠ 0 that are pairwise
non-orthogonal. So no state and no choice of events gives a three-context GHZ paradox.

*Proof.* Two stabilizer basis vectors b_k ∈ B_k and b_l ∈ B_l are non-orthogonal if and only if they have the same
eigenvalues on G_k ∩ G_l. The three intersections commute pairwise, because any two of them lie in a common G_k.
So they generate an abelian group T. Choose a joint eigenspace of T on which ψ has a component, with eigenvalues τ.
That eigenspace lies in the joint eigenspace of G₁ ∩ G₂ and G₁ ∩ G₃ with eigenvalues τ, which is spanned by
vectors of B₁. One of them, b₁, has ⟨b₁|ψ⟩ ≠ 0. Choose b₂ and b₃ in the same way. Any two of them agree with τ on
their common subgroup, so they are non-orthogonal. ∎

Four stabilizer bases can give a paradox (Mermin's three-qubit one), because two of the six intersections need not
commute. So a three-context paradox needs non-stabilizer measurements, and H33 cannot be simplified to Clifford
operations on qudits.

### 3.2 Smaller points

* **Hardy-type nonlocality (sketch).** Two parties share a maximally entangled state of C²⁰ ⊗ C²⁰. One measures
  the three complex-conjugated bases or tests for ψ*; the other measures the three bases. Perfect correlations and
  the exclusivity zeros force a local model never to herald ψ*. Quantum theory heralds it with probability 1/20.
  Weaker than Hardy's 9%.
* **Zero-error capacity (proved, minor).** For the channel with confusability graph G, one use sends 2 messages
  and two uses send exactly 5: H33 contains a five-cycle, and six would need K₆ to be the union of two
  triangle-free graphs. So the Shannon capacity lies between √5 and 3.

### 3.3 Dead ends

* **Entanglement-assisted zero-error communication.** The protocols of Cubitt, Leung, Matthews and Winter need
  every context to be complete on the sender's reduced state. The three context spans meet only in ψ, so the
  reduced state is pure and there is no entanglement.
* **Pseudo-telepathy.** The same obstruction, and three complete bases are never a Kochen–Specker set
  (§5.1 of `RESULTS.md`).
* **Unbounded randomness from the affine family.** The members beyond H(4,3) are not rigid (§1.3).

## 4. Suggested order of work

1. Done: Theorem A1, the table of §1.3 and the curve of §1.4 are the section "Certified randomness" of the PRA,
   with a paragraph in the PRL. §2 and §3.1 are its section "Limits and scaling".
2. Make §1.4 exact for H33 with dual certificates, as was done for the self-testing constant.
3. Work out the robust form of Proposition A2, which decides whether a dimension-only claim is realistic.

## Files

| file | content |
|---|---|
| `thetabody.py` | theta-body programs: range of an event, guessing probability, covariant reduction |
| `randomness.py` | H33 and KCBS: ideal values and noise curves |
| `family.py` | event ranges for the affine family and Perkel |
| `robust.py` | noise curves for H(4,3) and Perkel |
| `noise.py` | exact noncontextuality thresholds for H33 by linear programming |
