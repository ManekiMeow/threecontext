# threecontext
Follow-up work on arXiv:2208.07794 (three-context GHZ paradox, Perkel graph).

**Open question:** is 33 the smallest number of events of a three-context GHZ paradox? Known: at least 31 events, and the
smallest dimension is 20. [`Dialogue.md`](Dialogue.md) states the question and the rules by which two agents work on it.

**Four covering bases suffice for Kochen–Specker uncolourability.**
The [dimension-64 construction](ks/four64/README.md) has 256 real rays and no
pairwise nonorthogonal transversal. A [dimension-192 example](ks/four64/route_b.md)
has transversals, all missing one internal basis. Both proofs are analytic
and include independent exact checks. The [real Walsh family](ks/four64/dimension.md)
attains its minimum in dimension 64. The unrestricted Route A minimum
remains between 21 and 64. The [cross-basis counts](ks/density/README.md)
constrain the first two open dimensions.

* [`RESULTS.md`](RESULTS.md): H33 and the minimality bounds (§1), applications: self-testing and one-way
  communication (§2), exclusions (§3), other three-context GHZ examples (§4) and four-context Kochen–Specker sets (§5); code in `search/` and `ks/`.
* [`exclusions/`](exclusions/README.md): full proofs of the exclusions in RESULTS.md §3, one file per topic, each with
  the computation files it uses.
* `Perkel/`: the original paper materials (Mathematica notebooks, MATLAB port, data).
