# Complete C5-double census, 12 November 2026

This work starts from `main` at `d657da8`. It covers the action consisting of
two 5-cycles on each of the three ten-event contexts, with arbitrary complex
realizations, probabilities and physical dimension. It does not cover all
intransitive symmetry, single-5-cycle actions, or asymmetric graphs.

## Finite reduction

Label the six orbits by `A0,A1,B0,B1,C0,C1`. The twelve cross-orbit blocks are
specified by subsets `S_ab` of Z5: `(a,i)` is adjacent to `(b,j)` exactly when
`j-i` belongs to `S_ab`. Thus the unrestricted universe has 60 binary choices.
The quotient `q_ab=|S_ab|` has twelve entries in `{0,...,5}`. A twelve-digit
key uses pairs in lexicographic order, omitting pairs in the same context.

The C++ census enumerates every pair-block and every triple of pair-blocks.
It applies only these necessary conditions:

1. Every cross-degree is positive and at most six. The upper bound follows
   from the five-event orbit bound in Theorem 44. A pair quotient has a perfect
   matching, by Theorem 52: without one, a union of five-vertex fibres violates
   Hall's condition in the full graph.
2. Each orbit obeys `5 U(q,r)>4/9`, and each context obeys
   `5(U(q0,r0)+U(q1,r1))>1`, with the exact fractions of Theorem 44.
3. Two regular pair supports obey Theorem 45.
4. If a triple of blocks is nonempty, its three cardinalities sum to at most
   six. Indeed, triangle-freeness gives `(S_ab+S_bc) intersect S_ac = empty`.
   Cauchy-Davenport gives `|S_ab+S_bc|>=min(5,|S_ab|+|S_bc|-1)`.
   This inequality is also checked directly for all 32^3 subset triples.
5. The six-node quotient contains a triangle. Otherwise merging whole fibres
   gives a triangle-free GHZ support on six events, contradicting Proposition 39.

There are 425 pair-blocks, 2,947,616 labelled quotient survivors and 62,891
classes under the 48 context permutations/orbit swaps. These are quotient
classes, not graph isomorphism classes. A separately implemented NumPy
enumerator compares the entire labelled set with all relabelings of the C++
output, and obtains exact equality; it uses integer/Boolean arrays only.

## Exact orbit-probability propagation

Average a state-weighted Gram matrix over C5. This is legitimate for a
rank-free obstruction; it does not assume that the original realization is
equivariant or has uniform event probabilities. Write `x_i` for the per-event
probability on orbit i. Then

    4/45 < x_i < 1/9,       x_(2k)+x_(2k+1)=1/5.

Given valid non-strict upper bounds `U_i`, the latter identity gives
`1/5-U_(2k+1) <= x_(2k) <= U_(2k)`. Every neighborhood mass is an affine
function of this one variable, so its extrema are rational endpoints. For
the two other-context masses alpha,beta, maximize

    F(alpha,beta)=alpha beta (1-alpha-beta)
                  / (alpha beta+alpha(1-alpha-beta)+beta(1-alpha-beta))

over the resulting closed rectangle in the simplex. Its only positive
interior stationary point is `(1/3,1/3)`; on each edge the other coordinate
is half the remaining mass, clamped to the edge interval. Constant intervals
are permitted. Round upper bounds upward on the 1/1,000,000 grid and update
synchronously. Reject only if an orbit bound is at most 4/45, or a context's
two upper bounds sum to **less than** 1/5. Equality in the latter test alone
is deliberately not rejected.

Ten rounds exclude 62,198 classes and leave 693 (all new exclusions occur
within six rounds). Existing exact saturation and disjoint-neighborhood
Farkas certificates exclude another 181: 12 saturation and 169 probability
proofs. Each proof is stored and independently replayable. **512 quotients
remain at this stage.**

## Complete shift coverage

Every one of the 512 quotients has a spanning tree of nonempty proper blocks.
Translation acts freely on each such subset of Z5. Taking its least translate
on each tree edge fixes all five relative orbit translations, removing exactly
`5^5` assignments. Exhaustive triangle pruning leaves **122,796** normalized
assignments; common nonzero multipliers and tree renormalization leave
**31,084 representatives**. The C++ count and the existing Python phase
enumerator agree for every quotient, including counts before triangle pruning.
These representatives may still include isomorphic graphs.

The census and analytic exclusions are complete reductions. A full C5-double
exclusion additionally requires an exact proof for every final representative.
Numerical solver failure never removes a representative.

## Reproduction

From the repository root:

```sh
c++ -O3 -std=c++17 search/c5_double_census.cpp -o /tmp/c5-census
/tmp/c5-census > /tmp/c5-quotients.txt 2> /tmp/c5-counts.json
python search/c5_double_census_audit.py /tmp/c5-quotients.txt
python search/c5_double_census.py /tmp/c5-quotients.txt --counts /tmp/c5-counts.json --output /tmp/c5-census.json
python search/c5_double_refine.py /tmp/c5-census.json search/c5_double_classification/2026-11-12/refinement.json.gz --verify
python search/c5_double_complete.py enumerate search/c5_double_classification/2026-11-12/phase_counts.jsonl /tmp/c5-phases.json.gz
```

The compressed quotient file is the exact stdout of the first command;
`census.json` binds it by SHA256. `independent_audit.json` records the complete
labelled-set comparison. `refinement.json.gz` contains all 181 proofs, with
their quotient keys. `phase_representatives.json.gz` contains the complete final
set, coverage counts and hashes; it is a deterministic output of enumeration.
