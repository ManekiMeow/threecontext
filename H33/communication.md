# One-way classical and quantum communication for H33

Alice receives one of the 33 event labels i. Bob independently receives one of the three contexts k.
Alice sends one message before learning k. Bob samples the basis outcome. For an event j in
context k the target is p(j|i,k) = |⟨g_j,g_i⟩|². The other outcomes may be combined into
one completion outcome per context, or individually reported in the canonical bases of H33.npz.
The preparation list here contains the 33 rays. The GHZ state is not an additional input.

The exact worst-case alphabet sizes are 33 classical values with only private coins, **21 classical
values with unlimited input-independent shared randomness**, and **20 dimensions for a quantum
message**, including protocols with shared randomness. Both models have one use of a noiseless
channel and no prior shared entanglement or other communication. These statements concern exact
sampling and message dimension. Both 20 and 21 round up to five in fixed-length binary encoding.

For $k$ input labels and $k$ separately chosen context queries, the exact shared-randomness classical cost is
$21^k$ message values even with joint encoding and decoding. Sending the product of the quantum states costs
dimension $20^k$. The first whole-bit difference occurs at three copies, with optimal costs of 14 classical bits and
13 qubits. [Product theorem and witness for imperfect data](../applications/scaling.md#3-exact-communication-for-the-full-h33-table)

## Private coins

Write P for the 33-by-33 table of event columns, with each column taken from its own measurement.
Its diagonal is one. The sums of its off-diagonal entries are 2/3 for a point row and 3/4 for a
line row. Strict row diagonal dominance gives rank 33. With m classical message values and private
randomness P factors through a nonnegative matrix with m columns, so m ≥ 33. Sending i attains 33.
This rank argument does not survive mixing factorizations with a shared seed.

## A linear bound with shared randomness

For arbitrary output statistics write p_ij = p(j|i,context(j)). Define

    W = Σ_i p_ii − (1/2) Σ_{i,j in different contexts} p_ij.

The second sum is ordered and includes all cross-context event outputs, even the ideally forbidden
ones. Any protocol using at most m classical values has W ≤ m.

Fix all random coins, including counterfactual coins for each input and message. Group the inputs
by their message. In one group let h be the number of inputs answered correctly in their own basis.
Those h inputs belong to distinct contexts since Bob returns one answer per context. Every pair of
correct inputs i,j in the group supplies both cross terms p_ij and p_ji equal to one. Thus the
group contributes at most h − h(h−1)/2 ≤ 1, including when some of its inputs are answered
incorrectly. Summing and averaging proves the bound, with no premise of exact zeros or perfect
diagonal entries. For H33 there are 72 unordered point–line edges of weight 1/12 and 24
line–line edges of weight 1/4. Hence W = 33 − 72/12 − 24/4 = 21.

## A 21-message protocol

Use the zero-based file ordering (points 0–8, B lines 9–20, C lines 21–32). Take the matching

    B–C: (13,26) (10,21) (9,22) (18,31) (15,29) (19,30)
    A–B: (6,16) (5,11) (3,17)
    A–C: (1,24) (4,25) (2,32).

The shared seed chooses a uniform affine transformation of the nine points over the field of three
elements, acting on both line copies. The resulting matching still has twelve edges. Number its
twelve pairs and nine singleton vertices in a fixed order known at both ends. Alice sends the group
containing i. In a context represented in that group Bob outputs its member, and otherwise returns
the completion outcome. Each incident point–line edge occurs with probability 3/36 = 1/12 in its
context pair, each distinct parallel B–C edge with probability 6/24 = 1/4, by affine transitivity.
This reproduces every event probability and hence every combined completion probability.

For separate completion bins, a matched pair e = {i,j} must use a common distribution for the third
context t. Allocate nonnegative masses x_er to its completion bins r with sum w_e (the edge
probability). At each endpoint i impose Σ_{e incident to i, missing t} x_er ≤ p(r|i,t).
On a matched pair missing t Bob uses probabilities x_er/w_e. For a singleton i and a context
other than its own he samples the residual completion probabilities after subtracting these
allocations and normalizing. Their sum equals the singleton probability: a match to a vertex in
the queried context already accounts for all its nonzero cross-event outputs, and every other
match used its allocated completion mass. This suffices simultaneously for all three queries.

Run `python H33/communication.py` from the repository root. It checks all 432 affine transformations.
For the canonical bases it computes the capacities exactly by Gram–Schmidt on the integer Gram
matrix of the rescaled rays. It proposes allocations by linear programming, converts them to
rationals and checks every capacity and equality exactly. The largest load-to-capacity ratios
for matched A–B, A–C and B–C edges are 21/26, 21/26 and 1 for the returned allocations.
For the balanced laboratory file it also checks allocations against its floating-point completion
probabilities reduced by 1e−8 and clipped at zero. This last result is conditional on an exact
H33 completion lying within that tolerance of the calculated probabilities. It is not a measurement
of apparatus error.

## Quantum lower bound

Let ρ_i be any encoding into dimension d, allowing mixed states, and let E_j be Bob's effect for
outcome j of its own context, allowing arbitrary POVMs. Exact p_jj = 1 forces E_j to equal the
identity on the support of ρ_j. In particular E_j ≥ ρ_j. For R = Σ_i ρ_i, Cauchy–Schwarz on its
eigenvalues gives

    33²/d ≤ tr(R²) = Σ_ij tr(ρ_i ρ_j) ≤ Σ_ij tr(ρ_i E_j) = 33 + 24 = 57.

Here the sum includes the same-context off-diagonal probabilities, which vanish. With shared coins
the diagonal is perfect almost surely for each input. Apply the inequalities at each seed, then
average the last sum to obtain the same bound. Thus d ≥ ceil(1089/57) = 20. The stored H33 rays
and bases achieve 20. This certifies message dimension in the stated communication model without
assuming rank-one instruments.

## Tolerance to experimental error

A lower confidence bound W > 20 excludes the entire shared-randomness classical 20-message model.
All terms can be collected with the 33 preparations and three queries. For each preparation the
score uses its success probability on its own query and the total event probability on each other
query. For uniform, independent input and query choices, an unbiased per-trial estimator gives
+99 for an own-query correct output, −99/2 for any cross-query event output, and zero otherwise.
A loss policy must be defined before interpreting postselected statistics as a channel.

For ideal measurements and input state depolarization ρ_i(v) = vρ_i + (1−v)I/20 the maximally
mixed score is 33/20 − 360/20 = −327/20. Therefore W > 20 for v > 727/747 (about 97.32%).
This is a sufficient visibility threshold for this witness. The critical visibility for simulability
could be lower. A physical implementation must enforce the message resource to claim a communication
advantage. The homodyne–FPGA amplitude record itself can carry more than 20 classical values.
