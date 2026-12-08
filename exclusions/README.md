# Exclusions: full proofs

Condensed statements are in [RESULTS.md §3](../RESULTS.md#3-exclusions) (the minimality chain and extremal realizations are in §1.2–1.3).
Each file below contains the full proofs, their reproduction commands and a list of the computation files
they use. Statement numbers are global and were kept from earlier versions.

| file | topic | statements | condensed in |
|---|---|---|---|
| [01-basic-bounds](01-basic-bounds.md) | Basic bounds: trace identity, per-event identity, nine-event contexts, rigid events | Theorems 1, 2, 5, 21; Lemma 3; Corollaries 6, 22 | RESULTS.md §1.2 and §3.1 |
| [02-projection-bound](02-projection-bound.md) | The three-projection bound, 31 events in dimension 19, extremal realizations | Lemma 29; Corollary 30; Theorem 31; Propositions 83, 88; Theorem 84; Corollary 85; Lemmas 89–92; Theorem 93; Corollaries 94–95; Proposition 97 | RESULTS.md §1.2–1.3 |
| [03-dimension-19](03-dimension-19.md) | Geometry of dimension 19: shapes, the tail, isoclinic pairs | Corollary 32; Lemma 33; Proposition 34; Theorems 35, 36, 55, 58 | RESULTS.md §3.1 and §3.2 |
| [04-support-structure](04-support-structure.md) | Support obstructions on 30–32 events | Propositions 39, 96; Corollaries 40, 57b; Theorems 43, 44, 45, 52, 53, 56 | RESULTS.md §3.3 |
| [05-uniform-probabilities](05-uniform-probabilities.md) | Uniform probabilities | Proposition 37; Theorems 57, 77; Corollaries 57a, 77a; Lemma 76 | RESULTS.md §3.4 |
| [06-near-rigidity](06-near-rigidity.md) | Near-rigidity budgets | Lemma 59; Corollary 60; Remark 61 | RESULTS.md §3.1 and §3.2 |
| [07-transfer-aligned](07-transfer-aligned.md) | Transfer matrices, aligned triples and covariant configurations | Lemma 62; Propositions 63, 64 | RESULTS.md §3.2 |
| [08-scalar-defect](08-scalar-defect.md) | The scalar-defect case (E² scalar) | Lemmas 78, 80, 81, 82; Theorem 79 | RESULTS.md §3.5 |
| [09-symmetry](09-symmetry.md) | Symmetric supports | Propositions 41, 46, 49; Theorems 42, 47, 48, 50, 51, 54, 65, 67, 75; Lemma 66 | RESULTS.md §3.6 |
| [10-linear-incidence](10-linear-incidence.md) | Balanced linear-incidence constructions on thirty events | Theorem 38 | RESULTS.md §3.7 |
| [11-dimension-duality](11-dimension-duality.md) | Upper bounds on the dimension (vector colourings, inertia, strict complementarity) | Propositions 68, 70, 72; Corollary 69; Lemmas 71, 73 | RESULTS.md §3.8 |
| [12-search-campaigns](12-search-campaigns.md) | Bounded searches and checkpoint reviews (no global exclusions) | none (search logs; individual graphs are excluded by exact certificates) | RESULTS.md §3.9 |

## Old section numbers

The proofs were moved verbatim from RESULTS.md as it stood before 7 December 2026, so they still cite its
section numbers. So do the docstrings of the scripts in `search/` and `ks/` and the files in `briefings/`.
This table maps them to the current layout (on 8 December an applications section became §2, shifting the
exclusions to §3, the examples to §4 and the four-context part to §5):

| old section | now |
|---|---|
| §1.1–1.6, 1.8, 1.9 (examples) | RESULTS.md §4.1–4.8 |
| §1.7 (H33) | RESULTS.md §1.1 |
| §1.10 (linear incidence, campaigns, many exclusion theorems) | exclusions/04, 05, 09, 10, 12 and RESULTS.md §3.3–3.7 |
| §2 (opening: Theorems 1–6, 21, 22) | exclusions/01; RESULTS.md §1.2, §3.1 |
| §2.1 (Lemma 29 – Theorem 31) | exclusions/02; RESULTS.md §1.2 |
| §2.2 (dimension-19 shapes) | exclusions/03; RESULTS.md §3.2 |
| §2.3 (Theorems 35–36, Proposition 37) | exclusions/03, 05; RESULTS.md §3.2, §3.4 |
| §2.4 (near-rigidity budgets) | exclusions/06; RESULTS.md §3.1 |
| §2.5 (transfer, aligned, symmetric constructions, scalar case) | exclusions/07, 08, 09, 12; RESULTS.md §3.2, §3.5, §3.6 |
| §2.6 (symmetry) | exclusions/09; RESULTS.md §3.6 |
| §2.7 (upper bounds on d) | exclusions/11; RESULTS.md §3.8 |
| §3.1–3.16 (four-context KS sets) | RESULTS.md §5.1–5.16 |
