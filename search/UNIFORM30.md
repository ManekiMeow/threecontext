# Uniform-probability support enumeration

Target: thirty positive-probability events in three contexts of ten, all
probabilities 1/10, in dimension 19. This is a conditional subproblem of the
open dimension bound. Overlap weights are arbitrary complex numbers; graph
automorphisms and equal edge weights are not assumed.

## Exact reductions

Proposition 37 gives the six cross-degree types. Theorem 57's saturation
consequences restrict their multiplicities. Matching edge totals across pairs
leaves 51,588 context-labelled profile triples, or 8,854 under context
permutations. These count degree profiles, not graphs. The direct SAT encoding
also uses Proposition 39, Corollary 60, and Lemma 76. Connectivity is used only
because the target dimension is 19. Independent sets of eleven and failed
Hall conditions yield exact learned cuts. Numerical SDP output excludes a
support only after conversion to an integer factor certificate with upper
bound strictly below three.

The more efficient encoding fixes the A--B support. A C-event is an empty
rectangle S x T, where S and T are its A and B neighbours. Select ten distinct
rectangles. Repeated rectangles cannot occur by Proposition 39. Thus no C
labels or C permutation symmetry are needed. Lemma 76 requires saturated
rectangles to be maximal on both sides. A cubic A--B pair makes every A and
B event's C-degree three or four; C's degrees can be any of the six types.

There are 1,140 connected cubic bipartite A--B supports in the genbg catalog.
473 have a pair of identical neighbourhoods in one part and are excluded by
Proposition 39. The remaining 667 are a bounded batch target. This is a
complete catalog of **cubic pairs**, not of all possible A--B pairs.

## Pilot and resource limits

On a cloud container limited to four CPUs and 16 GiB RAM:

* Three direct-profile pilots ran for 120 seconds each. None exhausted its
  profile. The all-(3,3) pilot reached five models; one remained pending when
  its budget expired. A pending model is not a quantum realization.
* One fixed cubic pair was exhausted in 72.24 seconds before Lemma 76 and
  11.31 seconds after it. The latter used about 144 MiB parent-process peak
  RSS, 224 rectangle selectors, and 58,683 initial clauses. Its two surviving
  supports have exact theta bounds below 2.822. Both learned cuts and the
  final UNSAT trace have been checked independently.
* Twelve evenly spaced entries in the twin-free genbg catalog all exhausted
  their formulas in 6.18--30.94 seconds with three simultaneous workers.
  These were timing samples, not a claim about unsampled cases.

The full cubic-pair pass uses at most three workers and a 60-second discovery
budget per fresh case. A failed or timed-out case stays open. Checking a
completed proof takes additional time. Each case checkpoints separately;
rerunning the batch preserves existing audits. To retry an incomplete case,
use a new output directory and a larger budget. No unbounded cloud job is
started by these scripts.

## Reproduction and trust boundary

Python packages used: python-sat 1.9.dev22, networkx 3.7, cvxpy 1.9.3,
clarabel 0.11.1, numpy 2.3.5. Limit BLAS threads to one. Generate the pair
catalog with nauty 2.8.8:

```sh
genbg -c -d3 -D3 10 10 > cubic_pairs.g6
python search/uniform30_enumeration.py catalog degree_profiles.json
python search/uniform30_rectangles.py \
  search/uniform30_pilot/combinatorial_control.json /tmp/fixed-pair --seconds 120
```

The published catalog is `uniform30_pilot/cubic_pairs.g6`. genbg enumerates
with the two parts distinguished. Completeness depends on nauty's generator;
the batch checks the order, bipartition, degrees and connectedness of every
entry, and records an explicit twin witness for each immediate exclusion.

Independent SAT checker: upstream `marijnheule/drat-trim`, commit
`2e3b2dc0ecf938addbd779d42877b6ed69d9a985`, compiled with
`gcc -D_GNU_SOURCE -std=c99 -O2 drat-trim.c -o drat-trim`.

```sh
python search/uniform30_selftest.py --drat /path/to/drat-trim
python search/uniform30_verify.py search/uniform30_pilot/fixed_pair \
  --drat /path/to/drat-trim
python search/uniform30_cubic_batch.py search/uniform30_pilot/cubic_pairs.g6 \
  /tmp/uniform30-batch --drat /path/to/drat-trim --workers 3 --seconds 60
```

`uniform30_verify.py` reconstructs the base CNF, binds every learned cut to its
graph, verifies integer dual certificates or combinatorial witnesses, and
passes the resulting formula and proof to drat-trim. A solver's UNSAT status
alone is insufficient. The encoding itself is justified by the mathematical
reductions above; a positive combinatorial fixture guards against accidental
overconstraint but is **not** a quantum realization.

For batch cases, bulky CNF and DRAT files are omitted only after verification.
Exact cuts, summaries, audit hashes and checker logs remain. Use
`uniform30_verify.py CASE --drat /path/to/drat-trim --regenerate` to rebuild
the CNF, produce a fresh proof and independently check it again. Regeneration
needs no numerical SDP. The pilot includes its original proof as well.

Uniform-probability dimension 19 remains open until every necessary support
family is excluded; even that would leave nonuniform dimension 19 open.
